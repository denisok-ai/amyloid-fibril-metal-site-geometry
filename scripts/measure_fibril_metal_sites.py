#!/usr/bin/env python
"""R8: металл-сайты на поверхности амилоидных фибрилл — выборка без фильтра по слову.

Виток R7 собирал фибриллы по слову `fibril` в заголовке записи PDB, то есть по
редакторской привычке депонента. Здесь выборка строится иначе: берутся ВСЕ криоЭМ-записи
по accession, а фибрилла определяется **геометрией** — цепи с одинаковой
последовательностью, смещённые друг относительно друга одним и тем же вектором длиной
4,4–5,2 Å (шаг кросс-β-стопки).

Второе отличие от R7: ищется не только пара His+His, но и смешанные сайты
His + Asp/Glu/Cys/Met — именно так устроен главный цинковый сайт TTR
(`His108 + His110 + Glu112`), и в R7 «сайты других белков устроены иначе» осталось
догадкой, потому что не измерялось.

Предрегистрация (критерии, контроли, предсказания — ДО замера):
`docs/research/2026-12-25-r8-prereg-fibril-metal-sites.md`.

Запуск (чужие выгрузки — в отдельный каталог):

    python scripts/measure_fibril_metal_sites.py --work-dir /tmp/r8 \
        --out-json /tmp/r8/result.json

Зависимости: biopython (MMCIFParser, Bio.PDB.SASA.ShrakeRupley), numpy.
"""

from __future__ import annotations

import argparse
import json
import sys
import time
import urllib.error
import urllib.parse
import urllib.request
from dataclasses import dataclass, field
from pathlib import Path

UNIPROT_STREAM = "https://rest.uniprot.org/uniprotkb/stream"
RCSB_SEARCH = "https://search.rcsb.org/rcsbsearch/v2/query"
RCSB_ENTRY = "https://data.rcsb.org/rest/v1/core/entry/"
RCSB_FILE = "https://files.rcsb.org/download/"

AMYLOID_QUERY = "(keyword:KW-0034) AND (organism_id:9606) AND (reviewed:true)"
FIELDS = "accession,id,gene_primary,protein_name,sequence,length,ft_binding"

# Tien et al. 2013, theoretical maximum ASA в трипептиде Gly-X-Gly (Å²).
MAX_ASA = {
    "ALA": 129.0,
    "ARG": 274.0,
    "ASN": 195.0,
    "ASP": 193.0,
    "CYS": 167.0,
    "GLN": 225.0,
    "GLU": 223.0,
    "GLY": 104.0,
    "HIS": 224.0,
    "ILE": 197.0,
    "LEU": 201.0,
    "LYS": 236.0,
    "MET": 224.0,
    "PHE": 240.0,
    "PRO": 159.0,
    "SER": 155.0,
    "THR": 172.0,
    "TRP": 285.0,
    "TYR": 263.0,
    "VAL": 174.0,
}
THREE_TO_ONE = {
    "ALA": "A",
    "ARG": "R",
    "ASN": "N",
    "ASP": "D",
    "CYS": "C",
    "GLN": "Q",
    "GLU": "E",
    "GLY": "G",
    "HIS": "H",
    "ILE": "I",
    "LEU": "L",
    "LYS": "K",
    "MET": "M",
    "PHE": "F",
    "PRO": "P",
    "SER": "S",
    "THR": "T",
    "TRP": "W",
    "TYR": "Y",
    "VAL": "V",
}

# Пороги из предрегистрации R8. После начала замера не правятся.
EXPOSED_CUTOFF = 0.25
CUTOFF_CB = 7.0  # CB–CB; взят из структур TTR со связанным Zn (5,6–5,7 Å) + запас
STACK_MIN = 4.4  # шаг кросс-β-стопки, нижняя граница
STACK_MAX = 5.2  # верхняя граница
STACK_STD = 1.0  # СКО компонент вектора смещения: больше — это не трансляция
STACK_EDGES_MIN = 2  # соседств по стопке, то есть ≥3 цепей в стопке
DONORS = ("HIS", "ASP", "GLU", "CYS", "MET")


@dataclass
class Protein:
    accession: str
    gene: str
    name: str
    sequence: str
    his_positions: list[int] = field(default_factory=list)


def http_get(url: str, *, retries: int = 3) -> bytes:
    """GET с повтором. Ответ — чужие данные, разбор обязан быть защищён."""
    last: Exception | None = None
    for attempt in range(retries):
        try:
            req = urllib.request.Request(url, headers={"User-Agent": "research-script"})
            with urllib.request.urlopen(req, timeout=180) as resp:
                return resp.read()
        except (urllib.error.URLError, TimeoutError) as exc:  # noqa: PERF203
            last = exc
            time.sleep(2 * (attempt + 1))
    raise RuntimeError(f"не удалось скачать {url}: {last}")


def fetch_proteins(work: Path) -> list[Protein]:
    """24 амилоид-образующих белка человека (UniProt KW-0034, reviewed)."""
    tsv = work / "amyloid_human_reviewed.tsv"
    if not tsv.exists():
        params = urllib.parse.urlencode({"query": AMYLOID_QUERY, "format": "tsv", "fields": FIELDS})
        tsv.write_bytes(http_get(f"{UNIPROT_STREAM}?{params}"))
    rows = tsv.read_text(encoding="utf-8").splitlines()
    header = rows[0].split("\t")
    idx = {name: i for i, name in enumerate(header)}
    out: list[Protein] = []
    for row in rows[1:]:
        cells = row.split("\t")
        if len(cells) < len(header):
            continue
        seq = cells[idx["Sequence"]].strip().upper()
        if not seq:
            continue
        prot = Protein(
            accession=cells[idx["Entry"]],
            gene=cells[idx.get("Gene Names (primary)", 2)],
            name=cells[idx.get("Protein names", 3)],
            sequence=seq,
        )
        prot.his_positions = [i + 1 for i, aa in enumerate(seq) if aa == "H"]
        out.append(prot)
    return out


def rcsb_em_entries(accession: str, *, rows: int = 600) -> list[str]:
    """Все криоЭМ-записи по accession. Слово в заголовке НЕ участвует — в этом суть R8."""
    query = {
        "query": {
            "type": "group",
            "logical_operator": "and",
            "nodes": [
                {
                    "type": "terminal",
                    "service": "text",
                    "parameters": {
                        "attribute": "rcsb_polymer_entity_container_identifiers."
                        "reference_sequence_identifiers.database_accession",
                        "operator": "exact_match",
                        "value": accession,
                    },
                },
                {
                    "type": "terminal",
                    "service": "text",
                    "parameters": {
                        "attribute": "exptl.method",
                        "operator": "exact_match",
                        "value": "ELECTRON MICROSCOPY",
                    },
                },
            ],
        },
        "return_type": "entry",
        "request_options": {
            "paginate": {"start": 0, "rows": rows},
            "results_content_type": ["experimental"],
            "sort": [{"sort_by": "rcsb_accession_info.initial_release_date", "direction": "desc"}],
        },
    }
    url = f"{RCSB_SEARCH}?{urllib.parse.urlencode({'json': json.dumps(query)})}"
    try:
        raw = http_get(url)
    except RuntimeError:
        return []
    # Пустой результат RCSB отдаёт кодом 204 и ПУСТЫМ телом, а не нулём в JSON.
    if not raw.strip():
        return []
    payload = json.loads(raw)
    return [item["identifier"] for item in payload.get("result_set", [])]


def entry_meta(pdb_id: str, work: Path) -> dict:
    path = work / "meta" / f"{pdb_id}.json"
    path.parent.mkdir(parents=True, exist_ok=True)
    if not path.exists():
        path.write_bytes(http_get(RCSB_ENTRY + pdb_id))
    data = json.loads(path.read_text(encoding="utf-8"))
    return {
        "title": (data.get("struct") or {}).get("title", ""),
        "released": (data.get("rcsb_accession_info") or {}).get("initial_release_date", ""),
        "resolution": ((data.get("rcsb_entry_info") or {}).get("resolution_combined") or [None])[0],
    }


def fetch_cif(pdb_id: str, work: Path) -> Path:
    path = work / "cif" / f"{pdb_id}.cif"
    path.parent.mkdir(parents=True, exist_ok=True)
    if not path.exists():
        path.write_bytes(http_get(f"{RCSB_FILE}{pdb_id}.cif"))
    return path


def chain_residues(chain) -> list[tuple[int, str]]:
    """(номер остатка, трёхбуквенный код) для стандартных аминокислот цепи."""
    out = []
    for res in chain:
        if res.id[0] != " ":
            continue
        name = res.get_resname().upper()
        if name in THREE_TO_ONE:
            out.append((res.id[1], name))
    return out


def map_offset(observed: list[tuple[int, str]], sequence: str) -> int | None:
    """Смещение нумерации цепи относительно UniProt, по самому длинному сплошному куску.

    Требуется ЕДИНСТВЕННОЕ совпадение: неоднозначность — это отказ, а не догадка.
    Запасной путь по тождественности нужен для мутантных конструктов (A21G у Aβ и
    подобных), которые точного вхождения не дают.
    """
    if len(observed) < 6:
        return None
    segments: list[list[tuple[int, str]]] = [[observed[0]]]
    for prev, cur in zip(observed, observed[1:], strict=False):
        if cur[0] == prev[0] + 1:
            segments[-1].append(cur)
        else:
            segments.append([cur])
    segments.sort(key=len, reverse=True)
    for seg in segments:
        if len(seg) < 6:
            break
        text = "".join(THREE_TO_ONE[name] for _, name in seg)
        first = sequence.find(text)
        if first != -1 and sequence.find(text, first + 1) == -1:
            return (first + 1) - seg[0][0]
        scored = sorted(
            (
                (
                    sum(
                        a == b for a, b in zip(text, sequence[off : off + len(text)], strict=False)
                    ),
                    off,
                )
                for off in range(len(sequence) - len(text) + 1)
            ),
            reverse=True,
        )
        if not scored:
            continue
        best, off = scored[0]
        runner_up = scored[1][0] if len(scored) > 1 else 0
        if best / len(text) >= 0.85 and best - runner_up >= max(2, len(text) // 10):
            return (off + 1) - seg[0][0]
    return None


def classify_stack(model) -> dict:
    """Фибрилла или нет — по геометрии, а не по слову в заголовке.

    Критерий из предрегистрации: у пары цепей с одинаковой последовательностью ВСЕ
    эквивалентные CA смещены почти одним вектором (СКО компонент < 1,0 Å), и длина
    вектора — шаг кросс-β-стопки 4,4–5,2 Å. Фибриллой считается запись, где таких
    соседств ≥ 2, то есть в стопке не меньше трёх цепей.
    """
    import numpy as np

    ca: dict[str, dict[int, object]] = {}
    seqs: dict[str, str] = {}
    for chain in model:
        points = {}
        letters = []
        for res in chain:
            if res.id[0] != " ":
                continue
            name = res.get_resname().upper()
            if name not in THREE_TO_ONE or "CA" not in res:
                continue
            points[res.id[1]] = res["CA"].get_coord()
            letters.append(THREE_TO_ONE[name])
        if len(points) >= 10:
            ca[chain.id] = points
            seqs[chain.id] = "".join(letters)

    edges: list[dict] = []
    ids = sorted(ca)
    for i, a in enumerate(ids):
        for b in ids[i + 1 :]:
            if seqs[a] != seqs[b]:
                continue
            common = sorted(set(ca[a]) & set(ca[b]))
            if len(common) < 5:
                continue
            deltas = np.array([np.asarray(ca[b][p]) - np.asarray(ca[a][p]) for p in common])
            mean = deltas.mean(axis=0)
            std = float(np.linalg.norm(deltas.std(axis=0)))
            dist = float(np.linalg.norm(mean))
            if std < STACK_STD and STACK_MIN <= dist <= STACK_MAX:
                edges.append({"a": a, "b": b, "rise": round(dist, 2), "std": round(std, 2)})

    chains_in_stack = sorted({c for e in edges for c in (e["a"], e["b"])})
    return {
        "is_fibril": len(edges) >= STACK_EDGES_MIN,
        "stack_edges": len(edges),
        "chains_in_stack": len(chains_in_stack),
        "rise_values": sorted({e["rise"] for e in edges})[:6],
        "chains_total": len(list(model)),
    }


def load_model(cif: Path):
    """Модель 1 без воды. Вода закрывает поверхность и занижает SASA вчетверо (R7)."""
    from Bio.PDB.MMCIFParser import MMCIFParser

    parser = MMCIFParser(QUIET=True)
    structure = parser.get_structure(cif.stem, str(cif))
    try:
        model = next(structure.get_models())
    except StopIteration:
        return None, 0
    waters = 0
    for chain in model:
        drop = [
            res.id for res in chain if res.get_resname().strip().upper() in ("HOH", "DOD", "WAT")
        ]
        waters += len(drop)
        for rid in drop:
            chain.detach_child(rid)
    return model, waters


def measure_sites(model, protein: Protein, *, max_atoms: int) -> dict:
    """Доступные гистидины и их донорные партнёры по остову в пределах CB–CB ≤ 7 Å."""
    import numpy as np
    from Bio.PDB.SASA import ShrakeRupley

    atoms = [a for a in model.get_atoms() if a.element != "H"]
    if len(atoms) > max_atoms:
        return {"skipped": f"атомов {len(atoms)} > {max_atoms}"}

    chains = {}
    for chain in model:
        observed = chain_residues(chain)
        offset = map_offset(observed, protein.sequence)
        if offset is not None:
            chains[chain.id] = (observed, offset)
    if not chains:
        return {"skipped": "цепь не сопоставлена последовательности UniProt"}

    sr = ShrakeRupley()
    sr.compute(model, level="R")

    donors: list[dict] = []
    for chain_id, (observed, offset) in chains.items():
        by_pos = {pos: name for pos, name in observed}
        chain = model[chain_id]
        for pos, name in observed:
            if name not in DONORS:
                continue
            res = chain[(" ", pos, " ")]
            if not hasattr(res, "sasa"):
                continue
            uni = pos + offset
            # Окружение ±3 сверяется у КАЖДОГО остатка: химерные и слитые конструкты
            # сопоставляются целиком, но отдельный участок может попасть не туда.
            ctx_obs, ctx_ref = [], []
            for shift in range(-3, 4):
                near = by_pos.get(pos + shift)
                if near is None:
                    continue
                ref_idx = uni + shift - 1
                if 0 <= ref_idx < len(protein.sequence):
                    ctx_obs.append(THREE_TO_ONE[near])
                    ctx_ref.append(protein.sequence[ref_idx])
            context_ok = bool(ctx_obs) and sum(
                a == b for a, b in zip(ctx_obs, ctx_ref, strict=False)
            ) >= max(3, len(ctx_obs) - 1)
            cb = res["CB"].get_coord() if "CB" in res else None
            donors.append(
                {
                    "chain": chain_id,
                    "resname": name,
                    "auth_pos": pos,
                    "uniprot_pos": uni,
                    "context_ok": context_ok,
                    "rel_sasa": round(res.sasa / MAX_ASA[name], 3),
                    "cb": None if cb is None else [float(x) for x in cb],
                }
            )

    his = [d for d in donors if d["resname"] == "HIS"]
    exposed_his = [d for d in his if d["rel_sasa"] >= EXPOSED_CUTOFF and d["context_ok"]]
    pairs: list[dict] = []
    for h in exposed_his:
        if h["cb"] is None:
            continue
        for d in donors:
            if d["uniprot_pos"] == h["uniprot_pos"] or d["cb"] is None:
                continue
            if d["rel_sasa"] < EXPOSED_CUTOFF or not d["context_ok"]:
                continue
            dist = float(np.linalg.norm(np.asarray(h["cb"]) - np.asarray(d["cb"])))
            if dist > CUTOFF_CB:
                continue
            pairs.append(
                {
                    "his": h["uniprot_pos"],
                    "his_chain": h["chain"],
                    "partner": d["uniprot_pos"],
                    "partner_resname": d["resname"],
                    "partner_chain": d["chain"],
                    "cb_cb": round(dist, 2),
                    "his_rel_sasa": h["rel_sasa"],
                    "partner_rel_sasa": d["rel_sasa"],
                }
            )

    return {
        "chains_mapped": sorted(chains),
        "atoms": len(atoms),
        "donors_total": len(donors),
        "his_total": len(his),
        "his_exposed": len(exposed_his),
        "his_with_partner": len({p["his"] for p in pairs}),
        "pairs": pairs,
        "his_residues": [{k: v for k, v in d.items() if k != "cb"} for d in his],
    }


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--work-dir", required=True)
    ap.add_argument("--out-json", required=True)
    ap.add_argument("--max-atoms", type=int, default=150000)
    ap.add_argument("--limit-per-protein", type=int, default=0, help="0 — без ограничения")
    args = ap.parse_args()

    work = Path(args.work_dir)
    work.mkdir(parents=True, exist_ok=True)
    proteins = fetch_proteins(work)
    print(f"белков: {len(proteins)}", flush=True)

    entries_path = work / "em_entries.json"
    if entries_path.exists():
        entries = json.loads(entries_path.read_text(encoding="utf-8"))
    else:
        entries = {}
        for prot in proteins:
            ids = rcsb_em_entries(prot.accession)
            entries[prot.accession] = ids
            print(f"  {prot.accession} {prot.gene}: криоЭМ-записей {len(ids)}", flush=True)
            time.sleep(0.3)
        entries_path.write_text(json.dumps(entries, indent=1), encoding="utf-8")

    total = sum(len(v) for v in entries.values())
    print(f"всего криоЭМ-записей: {total}", flush=True)

    out: dict = {
        "generated_at": time.strftime("%Y-%m-%dT%H:%M:%S"),
        "criteria": {
            "exposed_cutoff": EXPOSED_CUTOFF,
            "cutoff_cb": CUTOFF_CB,
            "stack_rise": [STACK_MIN, STACK_MAX],
            "stack_std": STACK_STD,
            "stack_edges_min": STACK_EDGES_MIN,
            "donors": list(DONORS),
        },
        "proteins": [],
    }

    done = 0
    for prot in proteins:
        ids = entries.get(prot.accession, [])
        if args.limit_per_protein:
            ids = ids[: args.limit_per_protein]
        rec: dict = {
            "accession": prot.accession,
            "gene": prot.gene,
            "name": prot.name,
            "his_positions": prot.his_positions,
            "em_entries": len(ids),
            "structures": [],
        }
        for pdb_id in ids:
            done += 1
            try:
                cif = fetch_cif(pdb_id, work)
                model, waters = load_model(cif)
            except (RuntimeError, OSError, ValueError, KeyError) as exc:
                rec["structures"].append({"pdb_id": pdb_id, "error": str(exc)[:200]})
                continue
            if model is None:
                rec["structures"].append({"pdb_id": pdb_id, "error": "нет модели"})
                continue
            stack = classify_stack(model)
            item = {"pdb_id": pdb_id, "waters_removed": waters, **stack}
            if stack["is_fibril"]:
                try:
                    item.update(measure_sites(model, prot, max_atoms=args.max_atoms))
                except (ValueError, KeyError, IndexError) as exc:
                    item["error"] = f"замер: {str(exc)[:200]}"
            rec["structures"].append(item)
            if done % 10 == 0:
                print(f"  …обработано {done}/{total}", flush=True)
        fibrils = sum(1 for s in rec["structures"] if s.get("is_fibril"))
        rec["fibrils"] = fibrils
        print(
            f"{prot.accession} {prot.gene}: записей {len(ids)}, фибрилл {fibrils}",
            flush=True,
        )
        out["proteins"].append(rec)
        Path(args.out_json).write_text(
            json.dumps(out, ensure_ascii=False, indent=1), encoding="utf-8"
        )

    Path(args.out_json).write_text(json.dumps(out, ensure_ascii=False, indent=1), encoding="utf-8")
    print(f"готово: {args.out_json}", flush=True)
    return 0


if __name__ == "__main__":
    sys.exit(main())
