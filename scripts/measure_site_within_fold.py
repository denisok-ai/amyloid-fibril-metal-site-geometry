#!/usr/bin/env python
"""R18: кальциевый сайт Glu22+Asp23 внутри присвоенной укладки Type I / Type II.

R17 дал законное присвоение укладок (контроль 90,9 % на метках депозиций). Здесь та же разбивка
применяется к мерке R9/R10 — самой кальциевой паре.

Важная оговорка, записанная в предрегистрации: у мутантов этого участка кислотного остатка нет
(`E22G` ставит глицин, `E22Q` — глутамин, `D23N` — аспарагин), поэтому пара там не может
собраться в принципе. Скрипт печатает, какие остатки реально стоят в позициях 693/694, чтобы
это было видно, а не предполагалось.

Считаются два правила: «правило R10» (запись засчитана, если пара есть хоть в одной цепи) и
доля внутренних протомеров, несущих пару.

Предрегистрация: `docs/research/2026-12-25-r18-prereg-site-within-fold.md`.

Запуск:

    python scripts/measure_site_within_fold.py --work-dir /tmp/r8 --r17 /tmp/r17/result.json \
        --out-json /tmp/r18/result.json
"""

from __future__ import annotations

import argparse
import importlib.util
import json
import statistics
import sys
from collections import defaultdict
from pathlib import Path

SCRIPT_DIR = Path(__file__).resolve().parent

APP = "P05067"
SITE = (693, 694)  # Aβ 22 и 23 в нумерации UniProt
ACIDIC = {"ASP": ("OD1", "OD2"), "GLU": ("OE1", "OE2")}
EXPOSED_CUTOFF = 0.25
CUTOFF_O = 6.0
MIN_CHAINS_FOR_INTERIOR = 4
MARGIN_CONFIDENT = 1.0


def load_r8():
    spec = importlib.util.spec_from_file_location(
        "r8_helpers", SCRIPT_DIR / "measure_fibril_metal_sites.py"
    )
    module = importlib.util.module_from_spec(spec)
    sys.modules["r8_helpers"] = module
    spec.loader.exec_module(module)
    return module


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


def measure(r8, model, sequence: str) -> dict:
    """Пара Glu22+Asp23 по цепям: правило R10 и доля внутренних протомеров."""
    import numpy as np
    from Bio.PDB.SASA import ShrakeRupley

    mapped = {}
    for chain in model:
        offset = r8.map_offset(r8.chain_residues(chain), sequence)
        if offset is not None:
            mapped[chain.id] = offset
    if not mapped:
        return {}

    ShrakeRupley().compute(model, level="R")
    edges = edge_chains(model, list(mapped))
    interior = [c for c in mapped if c not in edges] or list(mapped)

    residue_names: set[str] = set()
    any_chain_site = False
    interior_with_site = 0
    distances = []
    for chain_id, offset in mapped.items():
        chain = model[chain_id]
        pack = []
        for uni in SITE:
            try:
                res = chain[(" ", uni - offset, " ")]
            except KeyError:
                pack = []
                break
            name = res.get_resname().upper()
            residue_names.add(f"{uni}:{name}")
            if name not in ACIDIC or not hasattr(res, "sasa"):
                pack = []
                break
            if res.sasa / r8.MAX_ASA[name] < EXPOSED_CUTOFF:
                pack = []
                break
            pack.append([res[a].get_coord() for a in ACIDIC[name] if a in res])
        if len(pack) == 2 and all(pack):
            best = min(float(np.linalg.norm(x - y)) for x in pack[0] for y in pack[1])
            if best <= CUTOFF_O:
                any_chain_site = True
                distances.append(round(best, 2))
                if chain_id in interior:
                    interior_with_site += 1

    return {
        "chains": len(mapped),
        "interior_chains": len(interior),
        "site_by_r10_rule": any_chain_site,
        "interior_with_site": interior_with_site,
        "protomer_share": (round(interior_with_site / len(interior), 3) if interior else None),
        "median_o_o": round(statistics.median(distances), 2) if distances else None,
        "residues_at_site": sorted(residue_names),
    }


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--work-dir", required=True)
    ap.add_argument("--r17", required=True, help="результат R17 с присвоением укладок")
    ap.add_argument("--out-json", required=True)
    args = ap.parse_args()

    r8 = load_r8()
    work = Path(args.work_dir)
    protein = {p.accession: p for p in r8.fetch_proteins(work)}[APP]
    sequence = protein.sequence
    folds = {
        r["entry_id"]: r for r in json.loads(Path(args.r17).read_text(encoding="utf-8"))["entries"]
    }
    print(f"записей с присвоенной укладкой: {len(folds)}", flush=True)

    rows = []
    for i, (pdb_id, fold) in enumerate(sorted(folds.items()), 1):
        cif = work / "cif" / f"{pdb_id}.cif"
        if not cif.exists():
            cif = r8.fetch_cif(pdb_id, work)
        model, _ = r8.load_model(cif)
        if model is None:
            continue
        res = measure(r8, model, sequence)
        if not res:
            continue
        rows.append(
            {
                "entry_id": pdb_id,
                "group": fold["group"],
                "fold": fold["assigned"],
                "confident": fold["confident"],
                **res,
            }
        )
        if i % 20 == 0:
            print(f"  [{i}/{len(folds)}] измерено", flush=True)

    def summarize(items: list[dict]) -> dict:
        shares = [r["protomer_share"] for r in items if r["protomer_share"] is not None]
        with_site = [r for r in items if r["site_by_r10_rule"]]
        return {
            "entries": len(items),
            "entries_with_site_r10_rule": len(with_site),
            "share_entries_r10_rule": (round(len(with_site) / len(items), 3) if items else None),
            "median_protomer_share": round(statistics.median(shares), 3) if shares else None,
            "median_protomer_share_where_site": (
                round(
                    statistics.median(
                        [r["protomer_share"] for r in with_site if r["protomer_share"] is not None]
                    ),
                    3,
                )
                if with_site
                else None
            ),
        }

    confident = [r for r in rows if r["confident"]]
    summary = {
        "wild_type_all": summarize([r for r in rows if r["group"] == "wild_type"]),
        "wild_type_type_I": summarize(
            [r for r in confident if r["group"] == "wild_type" and r["fold"] == "type_I"]
        ),
        "wild_type_type_II": summarize(
            [r for r in confident if r["group"] == "wild_type" and r["fold"] == "type_II"]
        ),
        "mutants_all": summarize([r for r in rows if r["group"] != "wild_type"]),
        "unconfident_excluded": len(rows) - len(confident),
    }

    mutant_residues = {
        r["entry_id"]: r["residues_at_site"] for r in rows if r["group"] != "wild_type"
    }

    out = Path(args.out_json)
    out.parent.mkdir(parents=True, exist_ok=True)
    out.write_text(
        json.dumps(
            {"entries": rows, "summary": summary, "mutant_residues": mutant_residues},
            ensure_ascii=False,
            indent=2,
        ),
        encoding="utf-8",
    )

    print("\nсводка:", json.dumps(summary, ensure_ascii=False, indent=2), flush=True)
    print("\nчто реально стоит в позициях 693/694 у мутантов и модификаций:", flush=True)
    for pdb_id, names in sorted(mutant_residues.items()):
        print(f"  {pdb_id}: {', '.join(names)}", flush=True)

    by_fold: dict[str, list[str]] = defaultdict(list)
    for r in confident:
        by_fold[r["fold"]].append(r["entry_id"])
    print(
        "\nуверенно присвоено: " + ", ".join(f"{k} — {len(v)}" for k, v in sorted(by_fold.items())),
        flush=True,
    )
    return 0


if __name__ == "__main__":
    sys.exit(main())
