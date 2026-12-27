#!/usr/bin/env python
"""R15: погружён ли участок 21–23 внутрь укладки у фибрилл Arctic (E22G).

Это вопрос 2 из свода для учёного — единственный, который команда экспертов не закрыла
(поиск остановил классификатор). От ответа зависит толкование R10: если участок 21–23 у
Arctic прячет сама укладка, то потеря кальциевого сайта — следствие полиморфа, а не химии
замены.

Меряется относительная доступность (эталон Gly-X-Gly, Tien et al. 2013) остатков 21, 22, 23
и средняя по участку 19–26, по каждой цепи, с разделением на все цепи и внутренние. Правило
внутренних цепей выбрано потому, что в области считают по центральной цепи достроенной
стопки (ответ эксперта на вопрос 3).

Предрегистрация: `docs/research/2026-12-25-r15-prereg-e22g-burial.md`.

Запуск:

    python scripts/measure_segment_exposure.py --work-dir /tmp/r8 \
        --r8-result /tmp/r8/result.json --out-json /tmp/r15/result.json
"""

from __future__ import annotations

import argparse
import importlib.util
import json
import statistics
import sys
from pathlib import Path

SCRIPT_DIR = Path(__file__).resolve().parent

APP = "P05067"
OFFSET_ABETA = 671  # Aβ 1 = APP 672, сверено по структурам в R10
POSITIONS = (692, 693, 694)  # Aβ 21, 22, 23
SEGMENT = range(690, 698)  # Aβ 19–26
EXPOSED_CUTOFF = 0.25
MIN_CHAINS_FOR_INTERIOR = 4
MAX_ATOMS = 220_000

ARCTIC = ["8OL7", "8BFA", "8BFB", "31AM", "8J47"]
OTHER_MUTANTS = ["8OLG", "8OLN"]  # Dutch E22Q + Iowa D23N
# Делеционные варианты исключены: участка нет, нумерация смещена (на этом R10 поймал артефакт).
EXCLUDED = ["9FH4", "9FH5"]


def load_module():
    spec = importlib.util.spec_from_file_location(
        "r8_helpers", SCRIPT_DIR / "measure_fibril_metal_sites.py"
    )
    module = importlib.util.module_from_spec(spec)
    sys.modules["r8_helpers"] = module
    spec.loader.exec_module(module)
    return module


def edge_chains(model, chain_ids: list[str]) -> set[str]:
    """Две крайние цепи стопки — по проекции центров масс на главную ось (как в R13–R14)."""
    import numpy as np

    centres = {}
    for chain_id in chain_ids:
        coords = [a.get_coord() for a in model[chain_id].get_atoms() if a.element != "H"]
        if coords:
            centres[chain_id] = np.mean(coords, axis=0)
    if len(centres) < MIN_CHAINS_FOR_INTERIOR:
        return set()
    ids = list(centres)
    matrix = np.array([centres[i] for i in ids])
    centred = matrix - matrix.mean(axis=0)
    axis = np.linalg.svd(centred, full_matrices=False)[2][0]
    projection = centred @ axis
    order = np.argsort(projection)
    return {ids[int(order[0])], ids[int(order[-1])]}


def measure_entry(r8, model, protein) -> dict | None:
    """Доступность позиций 21–23 и участка 19–26 по цепям; отдельно внутренние цепи."""
    from Bio.PDB.SASA import ShrakeRupley

    atoms = [a for a in model.get_atoms() if a.element != "H"]
    if len(atoms) > MAX_ATOMS:
        return None

    mapped = {}
    for chain in model:
        observed = r8.chain_residues(chain)
        offset = r8.map_offset(observed, protein.sequence)
        if offset is not None:
            mapped[chain.id] = offset
    if not mapped:
        return None

    ShrakeRupley().compute(model, level="R")
    edges = edge_chains(model, list(mapped))

    rows = []
    for chain_id, offset in mapped.items():
        chain = model[chain_id]
        per_pos, names = {}, {}
        for uni in POSITIONS:
            try:
                res = chain[(" ", uni - offset, " ")]
            except KeyError:
                continue
            name = res.get_resname().upper()
            if name not in r8.MAX_ASA or not hasattr(res, "sasa"):
                continue
            per_pos[uni] = round(res.sasa / r8.MAX_ASA[name], 3)
            names[uni] = name
        seg = []
        for uni in SEGMENT:
            try:
                res = chain[(" ", uni - offset, " ")]
            except KeyError:
                continue
            name = res.get_resname().upper()
            if name in r8.MAX_ASA and hasattr(res, "sasa"):
                seg.append(res.sasa / r8.MAX_ASA[name])
        if not per_pos and not seg:
            continue
        rows.append(
            {
                "chain": chain_id,
                "interior": chain_id not in edges,
                "names": names,
                "rel_sasa": per_pos,
                "segment_mean": round(statistics.mean(seg), 3) if seg else None,
                "segment_residues": len(seg),
            }
        )
    return {"chains": rows, "edges": sorted(edges)} if rows else None


def summarize(entries: list[dict], *, interior_only: bool) -> dict:
    """Сводка по группе: медианы доступности и доля записей с доступной позицией 22/23."""

    def chains(entry):
        got = [c for c in entry["chains"] if c["interior"]] if interior_only else entry["chains"]
        return got or ([] if interior_only else entry["chains"])

    pos_values: dict[int, list[float]] = {p: [] for p in POSITIONS}
    seg_values: list[float] = []
    entries_any_exposed = 0
    entries_counted = 0
    for entry in entries:
        got = chains(entry)
        if not got:
            continue
        entries_counted += 1
        exposed_here = False
        for c in got:
            for p in POSITIONS:
                if p in c["rel_sasa"]:
                    pos_values[p].append(c["rel_sasa"][p])
                    if p in (693, 694) and c["rel_sasa"][p] >= EXPOSED_CUTOFF:
                        exposed_here = True
            if c["segment_mean"] is not None:
                seg_values.append(c["segment_mean"])
        if exposed_here:
            entries_any_exposed += 1

    def med(values):
        return round(statistics.median(values), 3) if values else None

    return {
        "entries": entries_counted,
        "chains": sum(len(chains(e)) for e in entries),
        "median_rel_sasa": {str(p): med(pos_values[p]) for p in POSITIONS},
        "median_segment_19_26": med(seg_values),
        "entries_with_22_or_23_exposed": entries_any_exposed,
        "share_entries_exposed": (
            round(entries_any_exposed / entries_counted, 3) if entries_counted else None
        ),
    }


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--work-dir", required=True)
    ap.add_argument("--r8-result", required=True)
    ap.add_argument("--out-json", required=True)
    args = ap.parse_args()

    r8 = load_module()
    work = Path(args.work_dir)
    protein = {p.accession: p for p in r8.fetch_proteins(work)}[APP]
    data = json.loads(Path(args.r8_result).read_text(encoding="utf-8"))

    app_fibrils = [
        s["pdb_id"]
        for prot in data["proteins"]
        if prot["accession"] == APP
        for s in (prot.get("structures") or [])
        if s.get("is_fibril") and s.get("chains_mapped")
    ]
    wild = [p for p in app_fibrils if p not in ARCTIC + OTHER_MUTANTS + EXCLUDED]
    groups = {
        "arctic_e22g": ARCTIC,
        "other_substitutions": OTHER_MUTANTS,
        "wild_type": wild,
    }
    print(
        f"Arctic {len(ARCTIC)}, прочие замены {len(OTHER_MUTANTS)}, дикий тип {len(wild)}",
        flush=True,
    )

    measured: dict[str, list[dict]] = {}
    per_entry: list[dict] = []
    for group, ids in groups.items():
        rows = []
        for pdb_id in ids:
            cif = work / "cif" / f"{pdb_id}.cif"
            if not cif.exists():
                try:
                    # fetch_cif сам дописывает папку cif к рабочему каталогу.
                    cif = r8.fetch_cif(pdb_id, work)
                except Exception as exc:
                    print(f"  {pdb_id}: не скачалась ({exc})", flush=True)
                    continue
            model, _ = r8.load_model(cif)
            if model is None:
                continue
            res = measure_entry(r8, model, protein)
            if res is None:
                print(f"  {pdb_id}: цепи не сопоставлены — пропуск", flush=True)
                continue
            rows.append(res)
            inner = [c for c in res["chains"] if c["interior"]]
            sample = inner or res["chains"]
            seg = [c["segment_mean"] for c in sample if c["segment_mean"] is not None]
            per_entry.append(
                {
                    "entry_id": pdb_id,
                    "group": group,
                    "chains": len(res["chains"]),
                    "interior_chains": len(inner),
                    "segment_mean_interior": (round(statistics.median(seg), 3) if seg else None),
                    "names_at_693": sorted(
                        {c["names"].get(693, "—") for c in sample if c["names"]}
                    ),
                }
            )
            if group != "wild_type":
                print(
                    f"  {pdb_id} ({group}): цепей {len(res['chains'])}, внутренних {len(inner)}, "
                    f"участок 19–26 {per_entry[-1]['segment_mean_interior']}",
                    flush=True,
                )
        measured[group] = rows

    summary = {
        group: {
            "all_chains": summarize(rows, interior_only=False),
            "interior_chains": summarize(rows, interior_only=True),
        }
        for group, rows in measured.items()
    }

    out = Path(args.out_json)
    out.parent.mkdir(parents=True, exist_ok=True)
    out.write_text(
        json.dumps({"per_entry": per_entry, "summary": summary}, ensure_ascii=False, indent=2),
        encoding="utf-8",
    )
    print(json.dumps(summary, ensure_ascii=False, indent=2), flush=True)
    return 0


if __name__ == "__main__":
    sys.exit(main())
