#!/usr/bin/env python
"""R23: отчего кальциевый сайт есть только у двух укладок тау — разбор по парам остатков.

R22 нашёл отсечку: кальциевый сайт есть у альцгеймеровской (0,650) и травматической (0,551)
укладок и РОВНО НОЛЬ у пяти остальных. Состав этого не объясняет: во всех семи укладках
упорядочены одни и те же семь кислотных позиций (314, 338, 342, 345, 348, 358, 372), а у
«нулевых» их даже больше. Значит дело в геометрии или доступности, и виток должен назвать, в чём.

Считается по каждой уверенно присвоенной фибрилле, по внутренним цепям: все пары кислотных
остатков с расстоянием между карбоксилатными кислородами и доступностью обоих; затем — какие
именно позиции дают сайт и что с этими же позициями у остальных укладок.

Предрегистрация: `docs/research/2026-12-26-r23-prereg-calcium-cutoff.md`.

Запуск:

    python scripts/dissect_calcium_cutoff.py --work-dir /tmp/r21/work --r22 /tmp/r22/result.json \
        --out-json /tmp/r23/result.json
"""

from __future__ import annotations

import argparse
import importlib.util
import json
import statistics
import sys
from collections import Counter, defaultdict
from pathlib import Path

SCRIPT_DIR = Path(__file__).resolve().parent

ACIDIC = {"ASP": ("OD1", "OD2"), "GLU": ("OE1", "OE2")}
CA_OO_NEW = 4.0  # исправленный порог R19
EXPOSED_CUTOFF = 0.25
TIGHT = 3.7  # наблюдаемый предел кальциевых сайтов (R19: медиана 3,30)
MIN_CHAINS_FOR_INTERIOR = 4


def load_r8():
    spec = importlib.util.spec_from_file_location(
        "r8_helpers", SCRIPT_DIR / "measure_fibril_metal_sites.py"
    )
    m = importlib.util.module_from_spec(spec)
    sys.modules["r8_helpers"] = m
    spec.loader.exec_module(m)
    return m


def edge_chains(model, chain_ids: list[str]) -> set[str]:
    import numpy as np

    centres = {}
    for cid in chain_ids:
        pts = [a.get_coord() for a in model[cid].get_atoms() if a.element != "H"]
        if pts:
            centres[cid] = np.mean(pts, axis=0)
    if len(centres) < MIN_CHAINS_FOR_INTERIOR:
        return set()
    ids = list(centres)
    matrix = np.array([centres[i] for i in ids])
    centred = matrix - matrix.mean(axis=0)
    axis = np.linalg.svd(centred, full_matrices=False)[2][0]
    order = np.argsort(centred @ axis)
    return {ids[int(order[0])], ids[int(order[-1])]}


def rel_sasa(r8, res) -> float | None:
    name = res.get_resname().upper()
    if not hasattr(res, "sasa") or name not in r8.MAX_ASA:
        return None
    return res.sasa / r8.MAX_ASA[name]


def pairs_in_chain(r8, pack: dict[int, object]) -> list[dict]:
    """Все пары кислотных остатков цепи: позиции, расстояние, доступность."""
    import numpy as np

    acids = sorted(p for p, r in pack.items() if r.get_resname().upper() in ACIDIC)
    out = []
    for i, p in enumerate(acids):
        for q in acids[i + 1 :]:
            a, b = pack[p], pack[q]
            xs = [a[x].get_coord() for x in ACIDIC[a.get_resname().upper()] if x in a]
            ys = [b[y].get_coord() for y in ACIDIC[b.get_resname().upper()] if y in b]
            if not xs or not ys:
                continue
            d = min(float(np.linalg.norm(x - y)) for x in xs for y in ys)
            ea, eb = rel_sasa(r8, a) or 0.0, rel_sasa(r8, b) or 0.0
            out.append(
                {
                    "pair": f"{p}-{q}",
                    "distance": round(d, 2),
                    "exposed_a": round(ea, 3),
                    "exposed_b": round(eb, 3),
                    "both_exposed": ea >= EXPOSED_CUTOFF and eb >= EXPOSED_CUTOFF,
                    "is_site": d <= CA_OO_NEW and ea >= EXPOSED_CUTOFF and eb >= EXPOSED_CUTOFF,
                }
            )
    return out


def main() -> int:
    from Bio.PDB.SASA import ShrakeRupley

    ap = argparse.ArgumentParser()
    ap.add_argument("--work-dir", required=True)
    ap.add_argument("--r22", required=True, help="результат R22 с присвоенными укладками")
    ap.add_argument("--out-json", required=True)
    args = ap.parse_args()

    r8 = load_r8()
    work = Path(args.work_dir)
    r22 = json.loads(Path(args.r22).read_text(encoding="utf-8"))["entries"]
    assigned = {r["entry_id"]: r["assigned"] for r in r22 if r["confident"]}
    print(f"уверенно присвоенных фибрилл: {len(assigned)}", flush=True)

    # pair_stats[fold][pair] -> список наблюдений по цепям
    pair_stats: dict[str, dict[str, list[dict]]] = defaultdict(lambda: defaultdict(list))
    entry_has_site: dict[str, dict[str, bool]] = defaultdict(dict)

    for n, (pdb_id, fold) in enumerate(sorted(assigned.items()), 1):
        try:
            cif = work / "cif" / f"{pdb_id}.cif"
            if not cif.exists():
                cif = r8.fetch_cif(pdb_id, work)
            model, _ = r8.load_model(cif)
            if model is None:
                continue
            ShrakeRupley().compute(model, level="R")
            by_chain = {}
            for chain in model:
                pack = {r.id[1]: r for r in chain if r.id[0] == " "}
                if pack:
                    by_chain[chain.id] = pack
            if not by_chain:
                continue
            edges = edge_chains(model, list(by_chain))
            interior = [c for c in by_chain if c not in edges] or list(by_chain)

            site_found = False
            for cid in interior:
                for rec in pairs_in_chain(r8, by_chain[cid]):
                    pair_stats[fold][rec["pair"]].append(rec)
                    if rec["is_site"]:
                        site_found = True
            entry_has_site[fold][pdb_id] = site_found
        except Exception as exc:  # noqa: BLE001
            print(f"  {pdb_id}: пропущена ({type(exc).__name__})", flush=True)
        if n % 25 == 0:
            print(f"  [{n}/{len(assigned)}] разобрано", flush=True)

    # ── контроль воспроизведения долей R22 ──────────────────────────────────
    reproduction = {
        fold: {
            "entries": len(d),
            "share_with_site": round(sum(1 for v in d.values() if v) / len(d), 3),
        }
        for fold, d in sorted(entry_has_site.items())
        if d
    }

    # ── какие пары дают сайт ────────────────────────────────────────────────
    def pair_summary(fold: str) -> list[dict]:
        rows = []
        for pair, recs in pair_stats[fold].items():
            sites = [r for r in recs if r["is_site"]]
            dists = [r["distance"] for r in recs]
            rows.append(
                {
                    "pair": pair,
                    "observations": len(recs),
                    "sites": len(sites),
                    "median_distance": round(statistics.median(dists), 2),
                    "min_distance": min(dists),
                    "share_both_exposed": round(
                        sum(1 for r in recs if r["both_exposed"]) / len(recs), 3
                    ),
                }
            )
        return sorted(rows, key=lambda r: -r["sites"])

    site_pairs = Counter()
    for fold in ("alzheimer", "cte"):
        for pair, recs in pair_stats[fold].items():
            site_pairs[pair] += sum(1 for r in recs if r["is_site"])
    responsible = [p for p, c in site_pairs.most_common() if c > 0]
    top3 = responsible[:3]
    total_sites = sum(site_pairs.values())
    top3_share = round(sum(site_pairs[p] for p in top3) / total_sites, 3) if total_sites else None

    # ── что с ответственными парами у «нулевых» укладок ─────────────────────
    zero_folds = [f for f in pair_stats if f not in ("alzheimer", "cte")]
    diagnosis = {}
    for pair in top3:
        per_fold = {}
        for fold in ("alzheimer", "cte", *sorted(zero_folds)):
            recs = pair_stats[fold].get(pair) or []
            if not recs:
                per_fold[fold] = {"observations": 0}
                continue
            far = sum(1 for r in recs if r["distance"] > CA_OO_NEW)
            hidden = sum(1 for r in recs if not r["both_exposed"])
            far_but_exposed = sum(
                1 for r in recs if r["distance"] > CA_OO_NEW and r["both_exposed"]
            )
            dists = [r["distance"] for r in recs]
            per_fold[fold] = {
                "observations": len(recs),
                "median_distance": round(statistics.median(dists), 2),
                "min_distance": min(dists),
                "share_far": round(far / len(recs), 3),
                "share_hidden": round(hidden / len(recs), 3),
                "share_far_but_exposed": round(far_but_exposed / len(recs), 3),
                "sites": sum(1 for r in recs if r["is_site"]),
            }
        diagnosis[pair] = per_fold

    summary = {
        "assigned_entries": len(assigned),
        "reproduction_vs_r22": reproduction,
        "site_pairs_in_ad_cte": dict(site_pairs.most_common(10)),
        "responsible_pairs": responsible,
        "top3_share_of_sites": top3_share,
        "total_sites_ad_cte": total_sites,
        "diagnosis": diagnosis,
        "pairs_alzheimer": pair_summary("alzheimer")[:8],
    }

    Path(args.out_json).parent.mkdir(parents=True, exist_ok=True)
    Path(args.out_json).write_text(
        json.dumps(
            {
                "summary": summary,
                "pair_stats": {f: {p: len(v) for p, v in d.items()} for f, d in pair_stats.items()},
            },
            ensure_ascii=False,
            indent=2,
        ),
        encoding="utf-8",
    )
    print("\nсводка:", json.dumps(summary, ensure_ascii=False, indent=2), flush=True)
    return 0


if __name__ == "__main__":
    sys.exit(main())
