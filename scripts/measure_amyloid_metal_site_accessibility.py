#!/usr/bin/env python
"""R7: доступен ли гистидиновый (металл-связывающий) сайт в структуре амилоидной фибриллы.

**Вопрос.** Механизм HAEE — конкуренция за цинк-связывающий участок `11-EVHH-14`
бета-амилоида. Переносима ли стратегия на другие амилоидозы? Первое измеримое условие:
есть ли у других амилоид-образующих белков гистидиновая пара и **остаётся ли она
доступной растворителю в зрелой фибрилле**, то есть может ли до неё добраться
конкурирующий пептид.

Предрегистрация (критерии, контроли, числовые предсказания — зафиксированы ДО замера):
`docs/research/2026-12-25-r7-prereg-metal-site-accessibility.md`.

**Что считается и почему именно так.**

* Величина — относительная SASA боковой цепи остатка: SASA остатка / эталон Gly-X-Gly
  (Tien et al., 2013, theoretical maxima). Абсолютные Å² несравнимы между остатками.
* SASA считается на **сборке как депонирована** (все цепи модели 1). Одиночная цепь
  фибриллы даёт завышенную доступность: соседи по стопке закрывают ровно те
  поверхности, которые в агрегате закрыты. Поэтому печатаются ОБА числа — по сборке и
  по изолированной цепи, и их разница показывает вклад стопки.
* Остаток, которого нет в координатах, попадает в отдельное состояние `unresolved`.
  У Aβ-фибрилл N-конец 1–14 часто не разрешён, и записать его в «закрытые» означало бы
  получить отрицательный ответ из отсутствия данных.

🔴 **Положительный контроль встроен и обязателен**: `His13`/`His14` амилоида-β
(нумерация APP: 687/688). Механизм HAEE опирается на доступность этого сайта. Если
замер покажет его массово закрытым — первым подозреваемым становится замер, а не
биология.

Запуск (чужие выгрузки кладутся в отдельный каталог):

    python scripts/measure_amyloid_metal_site_accessibility.py \
        --work-dir /tmp/r7 --out-json /tmp/r7/result.json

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
FIELDS = "accession,id,gene_primary,protein_name,sequence,length,ft_binding,cc_subcellular_location"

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

EXPOSED_CUTOFF = 0.25  # из предрегистрации, дальше не правится
PAIR_GAP = 3  # His..His на расстоянии ≤3 остатков по цепи


# --------------------------------------------------------------------------- данные


@dataclass
class Protein:
    accession: str
    gene: str
    name: str
    sequence: str
    his_positions: list[int] = field(default_factory=list)
    pairs: list[tuple[int, int]] = field(default_factory=list)
    binding: str = ""
    location: str = ""


def http_get(url: str, *, data: bytes | None = None, retries: int = 3) -> bytes:
    """GET с повтором. Ответ — чужие данные, разбор обязан быть защищён."""
    last: Exception | None = None
    for attempt in range(retries):
        try:
            req = urllib.request.Request(url, data=data, headers={"User-Agent": "research-script"})
            with urllib.request.urlopen(req, timeout=120) as resp:
                return resp.read()
        except (urllib.error.URLError, TimeoutError) as exc:  # noqa: PERF203
            last = exc
            time.sleep(2 * (attempt + 1))
    raise RuntimeError(f"не удалось скачать {url}: {last}")


def fetch_proteins(work: Path) -> list[Protein]:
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
            binding=cells[idx["Binding site"]] if "Binding site" in idx else "",
            location=cells[idx["Subcellular location [CC]"]]
            if "Subcellular location [CC]" in idx
            else "",
        )
        prot.his_positions = [i + 1 for i, aa in enumerate(seq) if aa == "H"]
        prot.pairs = [
            (a, b)
            for i, a in enumerate(prot.his_positions)
            for b in prot.his_positions[i + 1 :]
            if b - a <= PAIR_GAP
        ]
        out.append(prot)
    return out


def rcsb_search(accession: str, *, fibril: bool, rows: int) -> tuple[int, list[str]]:
    """Записи PDB для accession: со словом `fibril` в заголовке или без него."""
    title_node = {
        "type": "terminal",
        "service": "text",
        "parameters": {
            "attribute": "struct.title",
            "operator": "contains_words",
            "value": "fibril",
        },
    }
    nodes: list[dict] = [
        {
            "type": "terminal",
            "service": "text",
            "parameters": {
                "attribute": "rcsb_polymer_entity_container_identifiers."
                "reference_sequence_identifiers.database_accession",
                "operator": "exact_match",
                "value": accession,
            },
        }
    ]
    if fibril:
        nodes.append(title_node)
    else:
        negated = json.loads(json.dumps(title_node))
        negated["parameters"]["negation"] = True
        nodes.append(negated)
    query = {
        "query": {"type": "group", "logical_operator": "and", "nodes": nodes},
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
        return 0, []
    # Пустой результат RCSB отдаёт кодом 204 и ПУСТЫМ телом, а не нулём в JSON.
    if not raw.strip():
        return 0, []
    payload = json.loads(raw)
    if not payload:
        return 0, []
    ids = [item["identifier"] for item in payload.get("result_set", [])]
    return int(payload.get("total_count", 0)), ids


def entry_meta(pdb_id: str, work: Path) -> dict:
    path = work / "meta" / f"{pdb_id}.json"
    path.parent.mkdir(parents=True, exist_ok=True)
    if not path.exists():
        path.write_bytes(http_get(RCSB_ENTRY + pdb_id))
    data = json.loads(path.read_text(encoding="utf-8"))
    return {
        "title": (data.get("struct") or {}).get("title", ""),
        "method": ",".join(m.get("method", "") for m in data.get("exptl", []) or []),
        "released": (data.get("rcsb_accession_info") or {}).get("initial_release_date", ""),
        "resolution": ((data.get("rcsb_entry_info") or {}).get("resolution_combined") or [None])[0],
    }


def fetch_cif(pdb_id: str, work: Path) -> Path:
    path = work / "cif" / f"{pdb_id}.cif"
    path.parent.mkdir(parents=True, exist_ok=True)
    if not path.exists():
        path.write_bytes(http_get(f"{RCSB_FILE}{pdb_id}.cif"))
    return path


# ------------------------------------------------------------------------- геометрия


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

    Требуется ЕДИНСТВЕННОЕ точное вхождение: неоднозначное совпадение — это отказ,
    а не догадка.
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
            return (first + 1) - seg[0][0]  # uniprot_pos = auth_pos + offset
        # Мутантные конструкты (A21G у Aβ и подобные) точного вхождения не дают.
        # Поэтому второй заход: лучшее совпадение по тождественности, и оно обязано
        # быть и высоким, и единственным — иначе отказ, а не догадка.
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


def measure_structure(cif: Path, protein: Protein, *, max_atoms: int) -> dict | None:
    from Bio.PDB.MMCIFParser import MMCIFParser
    from Bio.PDB.SASA import ShrakeRupley

    parser = MMCIFParser(QUIET=True)
    structure = parser.get_structure(cif.stem, str(cif))
    try:
        model = next(structure.get_models())
    except StopIteration:
        return None

    # чужие цепи (лиганды, другие белки) не удаляются: они ЗАКРЫВАЮТ поверхность
    # и обязаны участвовать в расчёте сборки.
    # 🔴 Вода закрывает поверхность и занижает доступность. Поймано сверкой с freesasa:
    # у кристаллического лизоцима 7XF6 His96 давал 35,9 Å² против 155,5 Å² у freesasa —
    # расхождение в 4 раза создавали молекулы воды, посчитанные как часть окружения.
    # В криоЭМ-фибриллах воды почти нет, поэтому там обе реализации сходились на 2 Å²,
    # и дефект был бы невидим, если мерить только фибриллы.
    waters = 0
    for chain in model:
        drop = [
            res.id for res in chain if res.get_resname().strip().upper() in ("HOH", "DOD", "WAT")
        ]
        waters += len(drop)
        for rid in drop:
            chain.detach_child(rid)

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
    assembly_sasa = {
        (chain.id, res.id[1]): res.sasa
        for chain in model
        for res in chain
        if res.id[0] == " " and hasattr(res, "sasa")
    }

    # вторая мерка: та же цепь в одиночку — разница показывает вклад стопки
    single_sasa: dict[tuple[str, int], float] = {}
    for chain_id in chains:
        import copy

        lone = copy.deepcopy(model[chain_id])
        lone.detach_parent()
        sr.compute(lone, level="R")
        for res in lone:
            if res.id[0] == " " and hasattr(res, "sasa"):
                single_sasa[(chain_id, res.id[1])] = res.sasa

    residues: list[dict] = []
    for chain_id, (observed, offset) in chains.items():
        by_pos = {pos: name for pos, name in observed}
        for pos, name in observed:
            if name != "HIS":
                continue
            uni = pos + offset
            sasa = assembly_sasa.get((chain_id, pos))
            if sasa is None:
                continue
            # Сопоставление цепи могло попасть не туда (химерные и слитые конструкты).
            # Поэтому у КАЖДОГО остатка отдельно сверяется окружение ±3: если контекст
            # не совпал с UniProt, строка помечается и в выводы не идёт.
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
            residues.append(
                {
                    "chain": chain_id,
                    "auth_pos": pos,
                    "uniprot_pos": uni,
                    "context_ok": context_ok,
                    "rel_sasa_assembly": round(sasa / MAX_ASA["HIS"], 3),
                    "rel_sasa_single_chain": round(
                        single_sasa.get((chain_id, pos), 0.0) / MAX_ASA["HIS"], 3
                    ),
                }
            )
    covered = {
        chain_id: sorted({pos + offset for pos, _ in observed})
        for chain_id, (observed, offset) in chains.items()
    }
    return {
        "chains_mapped": sorted(chains),
        "chains_total": len(list(model)),
        "atoms": len(atoms),
        "waters_removed": waters,
        "his_residues": residues,
        "covered_uniprot_positions": {c: [v[0], v[-1]] for c, v in covered.items() if v},
        "covered_set": sorted({p for v in covered.values() for p in v}),
    }


# ------------------------------------------------------------------------------ main


def main() -> int:
    ap = argparse.ArgumentParser(
        description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter
    )
    ap.add_argument("--work-dir", required=True, type=Path)
    ap.add_argument("--out-json", required=True, type=Path)
    ap.add_argument("--fibril-rows", type=int, default=8)
    ap.add_argument("--control-rows", type=int, default=3)
    ap.add_argument("--max-atoms", type=int, default=60000)
    ap.add_argument("--only", default="", help="через запятую: считать только эти accession")
    args = ap.parse_args()

    work: Path = args.work_dir
    work.mkdir(parents=True, exist_ok=True)

    proteins = fetch_proteins(work)
    if args.only:
        wanted = {a.strip() for a in args.only.split(",") if a.strip()}
        proteins = [p for p in proteins if p.accession in wanted]
    print(f"белков в выборке: {len(proteins)}", file=sys.stderr)

    result: dict = {
        "generated_at": time.strftime("%Y-%m-%dT%H:%M:%S%z"),
        "uniprot_query": AMYLOID_QUERY,
        "exposed_cutoff": EXPOSED_CUTOFF,
        "pair_gap": PAIR_GAP,
        "max_asa_source": "Tien et al. 2013, theoretical",
        "proteins": [],
    }

    for prot in proteins:
        entry: dict = {
            "accession": prot.accession,
            "gene": prot.gene,
            "name": prot.name,
            "length": len(prot.sequence),
            "his_count": len(prot.his_positions),
            "his_positions": prot.his_positions,
            "pairs": [list(p) for p in prot.pairs],
            "structures": {},
        }
        for kind, rows in (("fibril", args.fibril_rows), ("control", args.control_rows)):
            total, ids = rcsb_search(prot.accession, fibril=(kind == "fibril"), rows=rows)
            entry["structures"][kind] = {"total_count": total, "taken": ids, "entries": []}
            for pdb_id in ids:
                try:
                    meta = entry_meta(pdb_id, work)
                    cif = fetch_cif(pdb_id, work)
                    measured = measure_structure(cif, prot, max_atoms=args.max_atoms)
                except Exception as exc:  # чужие данные: разбор падать не должен
                    entry["structures"][kind]["entries"].append(
                        {"pdb_id": pdb_id, "error": str(exc)[:200]}
                    )
                    continue
                if measured is None:
                    measured = {"skipped": "модель не прочитана"}
                measured["pdb_id"] = pdb_id
                measured.update(meta)
                entry["structures"][kind]["entries"].append(measured)
                if "skipped" in measured:
                    note = "skip " + measured["skipped"]
                else:
                    note = f"{len(measured.get('his_residues', []))} His"
                print(f"  {prot.gene or prot.accession} {kind} {pdb_id}: {note}", file=sys.stderr)
        result["proteins"].append(entry)
        args.out_json.write_text(json.dumps(result, ensure_ascii=False, indent=1), encoding="utf-8")

    args.out_json.write_text(json.dumps(result, ensure_ascii=False, indent=1), encoding="utf-8")
    print(f"готово: {args.out_json}", file=sys.stderr)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
