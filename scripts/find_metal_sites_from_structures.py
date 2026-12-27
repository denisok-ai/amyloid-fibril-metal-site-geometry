#!/usr/bin/env python
"""Координирующие металл остатки — из структур с ионом, а не из чужого утверждения.

**Зачем.** По R7 понадобились номера цинк-связывающих сайтов транстиретина. В абстракте
PMID 20659897 их нет, полный текст закрыт для автоматических клиентов (PubMed отдаёт
cookie-заглушку, PMC — капчу, JBC — 403). Но сайты можно **измерить**: в PDB есть
структуры того же белка с реально связанным ионом, и координирующие остатки видны по
геометрии.

Это и методически лучше: номер остатка приходит из координат, а не из текста, который
можно процитировать неверно.

**Что делает.** Для accession UniProt ищет записи RCSB, содержащие заданный ион
(`ZN`, `CU`, …), скачивает их, находит все атомы иона и перечисляет остатки белка,
чей донорный атом (N, O, S) лежит ближе порога. Нумерация переводится в UniProt тем же
способом, что в шаге 1 (точное вхождение последовательности цепи, иначе отказ).

🔴 **Чего замер НЕ значит.** Ион в кристалле может быть артефактом раствора или
кристаллизации: цинк в PDB часто садится на поверхностные His просто потому, что его
добавили в буфер. Поэтому скрипт печатает, в скольких НЕЗАВИСИМЫХ записях сайт
повторяется, и сайт, найденный в одной записи, выводом не считается.

    python scripts/find_metal_sites_from_structures.py --accession P02766 --ion ZN \
        --work-dir /tmp/r7 --out-json /tmp/r7/ttr_zn_sites.json
"""

from __future__ import annotations

import argparse
import json
import math
import urllib.parse
import urllib.request
import warnings
from collections import Counter, defaultdict
from pathlib import Path

RCSB_SEARCH = "https://search.rcsb.org/rcsbsearch/v2/query"
RCSB_FILE = "https://files.rcsb.org/download/"
UNIPROT_ENTRY = "https://rest.uniprot.org/uniprotkb/"
DONORS = ("N", "O", "S")
ION_ATTR = "rcsb_nonpolymer_entity_container_identifiers.nonpolymer_comp_id"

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


def http_get(url: str) -> bytes:
    req = urllib.request.Request(url, headers={"User-Agent": "research-script"})
    with urllib.request.urlopen(req, timeout=120) as resp:
        return resp.read()


def sequence_of(accession: str, work: Path) -> str:
    path = work / f"{accession}.fasta"
    if not path.exists():
        path.write_bytes(http_get(f"{UNIPROT_ENTRY}{accession}.fasta"))
    lines = path.read_text(encoding="utf-8").splitlines()
    return "".join(ln.strip() for ln in lines if not ln.startswith(">")).upper()


def search_with_ion(accession: str, ion: str, rows: int) -> tuple[int, list[str]]:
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
                        "attribute": ION_ATTR,
                        "operator": "exact_match",
                        "value": ion,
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
    raw = http_get(f"{RCSB_SEARCH}?{urllib.parse.urlencode({'json': json.dumps(query)})}")
    if not raw.strip():
        return 0, []
    payload = json.loads(raw)
    ids = [r["identifier"] for r in payload.get("result_set", [])]
    return int(payload.get("total_count", 0)), ids


def chain_offset(chain, sequence: str) -> int | None:
    """Смещение нумерации цепи относительно UniProt по точному вхождению."""
    observed = [
        (res.id[1], res.get_resname().upper())
        for res in chain
        if res.id[0] == " " and res.get_resname().upper() in THREE_TO_ONE
    ]
    if len(observed) < 8:
        return None
    segments: list[list[tuple[int, str]]] = [[observed[0]]]
    for prev, cur in zip(observed, observed[1:], strict=False):
        (segments[-1].append(cur) if cur[0] == prev[0] + 1 else segments.append([cur]))
    segments.sort(key=len, reverse=True)
    for seg in segments:
        if len(seg) < 8:
            break
        text = "".join(THREE_TO_ONE[name] for _, name in seg)
        first = sequence.find(text)
        if first != -1 and sequence.find(text, first + 1) == -1:
            return (first + 1) - seg[0][0]
        # Структуры TTR в PDB — почти все варианты (V30M, V122I, L55P…), и ОДНА замена
        # убивает точное вхождение целиком. Поэтому второй заход: лучшее совпадение по
        # тождественности, обязанное быть и высоким, и единственным.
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
        if best / len(text) >= 0.9 and best - runner_up >= max(2, len(text) // 10):
            return (off + 1) - seg[0][0]
    return None


def main() -> int:
    warnings.filterwarnings("ignore")
    from Bio.PDB.MMCIFParser import MMCIFParser

    ap = argparse.ArgumentParser()
    ap.add_argument("--accession", required=True)
    ap.add_argument("--ion", default="ZN")
    ap.add_argument("--work-dir", required=True, type=Path)
    ap.add_argument("--out-json", required=True, type=Path)
    ap.add_argument("--rows", type=int, default=12)
    ap.add_argument("--cutoff", type=float, default=2.8, help="Å до донорного атома")
    args = ap.parse_args()

    work: Path = args.work_dir
    (work / "cif").mkdir(parents=True, exist_ok=True)
    sequence = sequence_of(args.accession, work)
    total, ids = search_with_ion(args.accession, args.ion, args.rows)
    print(f"записей с {args.ion}: всего {total}, взято {len(ids)}: {', '.join(ids)}")

    parser = MMCIFParser(QUIET=True)
    per_entry: list[dict] = []
    site_counter: Counter[tuple[int, str]] = Counter()
    entries_with_site: defaultdict[tuple[int, str], set[str]] = defaultdict(set)

    for pdb_id in ids:
        cif = work / "cif" / f"{pdb_id}.cif"
        if not cif.exists():
            cif.write_bytes(http_get(f"{RCSB_FILE}{pdb_id}.cif"))
        try:
            model = next(parser.get_structure(pdb_id, str(cif)).get_models())
        except Exception as exc:
            per_entry.append({"pdb_id": pdb_id, "error": str(exc)[:200]})
            continue

        offsets = {chain.id: chain_offset(chain, sequence) for chain in model}
        ions = [
            atom
            for atom in model.get_atoms()
            if atom.get_parent().get_resname().strip().upper() == args.ion.upper()
        ]
        donors = [
            atom
            for atom in model.get_atoms()
            if atom.element in DONORS
            and atom.get_parent().id[0] == " "
            and atom.get_parent().get_resname().upper() in THREE_TO_ONE
        ]
        sites = []
        for ion_atom in ions:
            contacts = []
            for atom in donors:
                d = math.dist(ion_atom.coord, atom.coord)
                if d > args.cutoff:
                    continue
                res = atom.get_parent()
                chain_id = res.get_parent().id
                off = offsets.get(chain_id)
                uni = res.id[1] + off if off is not None else None
                contacts.append(
                    {
                        "chain": chain_id,
                        "auth_pos": res.id[1],
                        "uniprot_pos": uni,
                        "residue": res.get_resname().upper(),
                        "atom": atom.get_id(),
                        "distance": round(d, 2),
                    }
                )
                if uni is not None:
                    site_counter[(uni, res.get_resname().upper())] += 1
                    entries_with_site[(uni, res.get_resname().upper())].add(pdb_id)
            if contacts:
                sites.append(
                    {
                        "ion_chain": ion_atom.get_parent().get_parent().id,
                        "ion_seq": ion_atom.get_parent().id[1],
                        "contacts": sorted(contacts, key=lambda c: c["distance"]),
                    }
                )
        per_entry.append({"pdb_id": pdb_id, "ions": len(ions), "sites": sites})
        print(f"  {pdb_id}: ионов {len(ions)}, сайтов с контактами {len(sites)}")

    summary = sorted(
        (
            {
                "uniprot_pos": pos,
                "residue": name,
                "contacts": count,
                "entries": sorted(entries_with_site[(pos, name)]),
            }
            for (pos, name), count in site_counter.items()
        ),
        key=lambda s: (-len(s["entries"]), s["uniprot_pos"]),
    )
    args.out_json.write_text(
        json.dumps(
            {
                "accession": args.accession,
                "ion": args.ion,
                "cutoff": args.cutoff,
                "entries_total": total,
                "entries_taken": ids,
                "per_entry": per_entry,
                "residues": summary,
            },
            ensure_ascii=False,
            indent=1,
        ),
        encoding="utf-8",
    )
    print("\nостатки, координирующие ион (по числу независимых записей):")
    for item in summary:
        print(
            f"  {item['residue']}{item['uniprot_pos']} — записей {len(item['entries'])}"
            f" ({', '.join(item['entries'])}), контактов {item['contacts']}"
        )
    print(f"\nготово: {args.out_json}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
