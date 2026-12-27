#!/usr/bin/env python
"""R17: присвоение укладок Aβ по опубликованным эталонам Type I и Type II.

R16 пытался угадать укладки кластеризацией и провалил контроль — но контроль был построен на
смешении двух разметок: в названиях записей стоят «class I/II» у одной пары структур и
«type I/II» у другой, а я считала это одной шкалой. Чтение первоисточников дало номенклатуру
области: Yang et al., Science 2022 (PMID 35025654) — Type I (укладка G9–A42) и Type II
(V12–A42), эталоны `7Q4B` и `7Q4M`, и оба уже есть в нашей выборке.

Здесь укладка не угадывается, а присваивается: СКО протомера до каждого эталона, ближайший
побеждает, запас — разница. Проверка идёт на опубликованных метках: названия записей берутся
из API RCSB, и там, где тип указан прямо, считается доля совпадений.

Предрегистрация: `docs/research/2026-12-25-r17-prereg-fold-assignment.md`.

Запуск:

    python scripts/assign_abeta_fold_type.py --work-dir /tmp/r8 --r8-result /tmp/r8/result.json \
        --out-json /tmp/r17/result.json
"""

from __future__ import annotations

import argparse
import importlib.util
import json
import re
import statistics
import sys
from collections import defaultdict
from pathlib import Path

SCRIPT_DIR = Path(__file__).resolve().parent

APP = "P05067"
REFERENCES = {"type_I": "7Q4B", "type_II": "7Q4M"}
MIN_OVERLAP = 25
MARGIN_CONFIDENT = 1.0
SEGMENT = range(690, 698)  # Aβ 19–26
EXPOSED_CUTOFF = 0.25
MIN_CHAINS_FOR_INTERIOR = 4
RCSB_ENTRY = "https://data.rcsb.org/rest/v1/core/entry/"

ARCTIC = {"8OL7", "8BFA", "8BFB", "31AM", "8J47"}
OTHER_MUTANTS = {"8OLG", "8OLN"}
MODIFIED = {"9JAZ", "9JB0", "9JB1", "9JB2"}
EXCLUDED = {"9FH4", "9FH5"}


def load_module():
    spec = importlib.util.spec_from_file_location(
        "r8_helpers", SCRIPT_DIR / "measure_fibril_metal_sites.py"
    )
    module = importlib.util.module_from_spec(spec)
    sys.modules["r8_helpers"] = module
    spec.loader.exec_module(module)
    return module


def group_of(pdb_id: str) -> str:
    if pdb_id in ARCTIC:
        return "arctic_e22g"
    if pdb_id in OTHER_MUTANTS:
        return "other_substitutions"
    if pdb_id in MODIFIED:
        return "d_asp"
    return "wild_type"


def published_label(title: str) -> str | None:
    """Метка типа из названия записи: только явное «type I/II», без догадок.

    «class I/II» намеренно НЕ считается меткой типа: это другая разметка, и смешение их двух
    и погубило контроль R16.
    """
    low = title.lower()
    if re.search(r"\btype\s+ii\b", low):
        return "type_II"
    if re.search(r"\btype\s+i\b", low):
        return "type_I"
    return None


def kabsch_rmsd(a, b) -> float:
    import numpy as np

    a = a - a.mean(axis=0)
    b = b - b.mean(axis=0)
    u, _, vt = np.linalg.svd(a.T @ b)
    d = np.sign(np.linalg.det(vt.T @ u.T))
    rot = vt.T @ np.diag([1.0, 1.0, d]) @ u.T
    return float(np.sqrt((((rot @ a.T).T - b) ** 2).sum() / len(a)))


def chain_ca(r8, chain, offset: int, sequence: str) -> dict[int, list]:
    coords = {}
    for pos, _name in r8.chain_residues(chain):
        try:
            res = chain[(" ", pos, " ")]
        except KeyError:
            continue
        if "CA" in res:
            coords[pos + offset] = res["CA"].get_coord()
    return coords


def mapped_chains(r8, model, sequence: str) -> dict[str, int]:
    out = {}
    for chain in model:
        offset = r8.map_offset(r8.chain_residues(chain), sequence)
        if offset is not None:
            out[chain.id] = offset
    return out


def edge_chains(model, chain_ids: list[str]) -> set[str]:
    import numpy as np

    centres = {}
    for chain_id in chain_ids:
        pts = [a.get_coord() for a in model[chain_id].get_atoms() if a.element != "H"]
        if pts:
            centres[chain_id] = np.mean(pts, axis=0)
    if len(centres) < MIN_CHAINS_FOR_INTERIOR:
        return set()
    ids = list(centres)
    matrix = np.array([centres[i] for i in ids])
    centred = matrix - matrix.mean(axis=0)
    axis = np.linalg.svd(centred, full_matrices=False)[2][0]
    order = np.argsort(centred @ axis)
    return {ids[int(order[0])], ids[int(order[-1])]}


def segment_exposure(r8, model, mapped: dict[str, int]) -> float | None:
    """Медианная доступность участка 19–26 по внутренним цепям (мерка R15)."""
    from Bio.PDB.SASA import ShrakeRupley

    ShrakeRupley().compute(model, level="R")
    edges = edge_chains(model, list(mapped))
    interior = [c for c in mapped if c not in edges] or list(mapped)
    per_chain = []
    for chain_id in interior:
        chain, offset = model[chain_id], mapped[chain_id]
        values = []
        for uni in SEGMENT:
            try:
                res = chain[(" ", uni - offset, " ")]
            except KeyError:
                continue
            name = res.get_resname().upper()
            if name in r8.MAX_ASA and hasattr(res, "sasa"):
                values.append(res.sasa / r8.MAX_ASA[name])
        if values:
            per_chain.append(statistics.mean(values))
    return round(statistics.median(per_chain), 3) if per_chain else None


def fetch_title(pdb_id: str, cache: Path) -> str:
    """Название записи из API RCSB, с кэшем на диске."""
    path = cache / f"{pdb_id}.json"
    if path.exists():
        return json.loads(path.read_text(encoding="utf-8")).get("title", "")
    from urllib.request import urlopen

    with urlopen(f"{RCSB_ENTRY}{pdb_id}", timeout=30) as response:
        data = json.loads(response.read().decode("utf-8"))
    title = (data.get("struct") or {}).get("title", "")
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(json.dumps({"title": title}, ensure_ascii=False), encoding="utf-8")
    return title


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--work-dir", required=True)
    ap.add_argument("--r8-result", required=True)
    ap.add_argument("--out-json", required=True)
    args = ap.parse_args()

    import numpy as np

    r8 = load_module()
    work = Path(args.work_dir)
    protein = {p.accession: p for p in r8.fetch_proteins(work)}[APP]
    sequence = protein.sequence
    data = json.loads(Path(args.r8_result).read_text(encoding="utf-8"))

    ids = sorted(
        {
            s["pdb_id"]
            for prot in data["proteins"]
            if prot["accession"] == APP
            for s in (prot.get("structures") or [])
            if s.get("is_fibril") and s.get("chains_mapped") and s["pdb_id"] not in EXCLUDED
        }
        | set(REFERENCES.values())
        | {"8J47"}
    )
    print(f"записей Aβ: {len(ids)}", flush=True)

    # Эталоны читаются первыми: без них мерить нечего.
    refs = {}
    for name, pdb_id in REFERENCES.items():
        model, _ = r8.load_model(r8.fetch_cif(pdb_id, work))
        mapped = mapped_chains(r8, model, sequence)
        chain_id = next(iter(mapped))
        refs[name] = chain_ca(r8, model[chain_id], mapped[chain_id], sequence)
        print(f"эталон {name} ({pdb_id}): {len(refs[name])} позиций CA", flush=True)

    rows = []
    for i, pdb_id in enumerate(ids, 1):
        cif = work / "cif" / f"{pdb_id}.cif"
        if not cif.exists():
            cif = r8.fetch_cif(pdb_id, work)
        model, _ = r8.load_model(cif)
        if model is None:
            continue
        mapped = mapped_chains(r8, model, sequence)
        if not mapped:
            continue
        chain_id = next(iter(mapped))
        coords = chain_ca(r8, model[chain_id], mapped[chain_id], sequence)
        if len(coords) < MIN_OVERLAP:
            continue

        distances = {}
        for name, ref in refs.items():
            common = sorted(set(coords) & set(ref))
            if len(common) < MIN_OVERLAP:
                continue
            distances[name] = round(
                kabsch_rmsd(
                    np.array([coords[p] for p in common]),
                    np.array([ref[p] for p in common]),
                ),
                3,
            )
        if len(distances) < 2:
            print(f"  {pdb_id}: мало общих позиций с эталонами — пропуск", flush=True)
            continue

        nearest = min(distances, key=distances.get)
        margin = round(abs(distances["type_I"] - distances["type_II"]), 3)
        title = fetch_title(pdb_id, work / "titles")
        rows.append(
            {
                "entry_id": pdb_id,
                "group": group_of(pdb_id),
                "rmsd": distances,
                "assigned": nearest,
                "margin": margin,
                "confident": margin >= MARGIN_CONFIDENT,
                "published_label": published_label(title),
                "title": title,
                "segment_mean": segment_exposure(r8, model, mapped),
                "n_positions": len(coords),
            }
        )
        if i % 20 == 0:
            print(f"  [{i}/{len(ids)}] присвоено", flush=True)

    labelled = [r for r in rows if r["published_label"]]
    agree = [r for r in labelled if r["published_label"] == r["assigned"]]
    control = {
        "labelled_entries": len(labelled),
        "agreement": len(agree),
        "agreement_share": (round(len(agree) / len(labelled), 3) if labelled else None),
        "disagreements": [
            {
                "entry_id": r["entry_id"],
                "label": r["published_label"],
                "assigned": r["assigned"],
                "margin": r["margin"],
            }
            for r in labelled
            if r["published_label"] != r["assigned"]
        ],
    }

    # Сравнение внутри присвоенного типа.
    by_type: dict[str, list[dict]] = defaultdict(list)
    for r in rows:
        by_type[r["assigned"]].append(r)
    within = {}
    for fold, members in by_type.items():
        wt = [m["segment_mean"] for m in members if m["group"] == "wild_type" and m["segment_mean"]]
        mut = [
            m["segment_mean"]
            for m in members
            if m["group"] != "wild_type" and m["segment_mean"] is not None
        ]
        within[fold] = {
            "entries": len(members),
            "wild_type": len(wt),
            "mutants": len(mut),
            "wt_median": round(statistics.median(wt), 3) if wt else None,
            "mut_median": round(statistics.median(mut), 3) if mut else None,
            "difference": (
                round(abs(statistics.median(wt) - statistics.median(mut)), 3)
                if wt and mut
                else None
            ),
        }

    out = Path(args.out_json)
    out.parent.mkdir(parents=True, exist_ok=True)
    out.write_text(
        json.dumps(
            {"entries": rows, "control": control, "within_fold": within},
            ensure_ascii=False,
            indent=2,
        ),
        encoding="utf-8",
    )

    print("\nконтроль на опубликованных метках:", flush=True)
    print(json.dumps(control, ensure_ascii=False, indent=2), flush=True)
    print("\nсравнение внутри типа:", flush=True)
    print(json.dumps(within, ensure_ascii=False, indent=2), flush=True)
    for key in ("7Q4B", "7Q4M", "9JB1", "9JB2", "8BFA", "8BFB", "31AM", "8OL7", "8J47"):
        row = next((r for r in rows if r["entry_id"] == key), None)
        if row:
            print(
                f"  {key}: {row['assigned']}, запас {row['margin']} Å, "
                f"метка {row['published_label']}",
                flush=True,
            )
    return 0


if __name__ == "__main__":
    sys.exit(main())
