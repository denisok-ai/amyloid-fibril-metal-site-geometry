#!/usr/bin/env python
"""R24: сводит ли укладка концы упорядоченного ядра — проверка приёма R23 на трёх белках.

R23 нашёл, что единственный кальциевый сайт корпуса тау (пара `Asp314` + `Glu372`) — это контакт
концов упорядоченного ядра. Виток проверяет, общее ли это правило: меряет расстояние между первым
и последним упорядоченным остатком ядра у Aβ42, транстиретина и тау и смотрит, связано ли оно с
наличием сайта.

Тау здесь — положительный контроль: по R23 у альцгеймеровской и травматической укладок концы
обязаны быть сведены, у пяти остальных — разнесены. Укладка берётся из **названия самой
депозиции** (published_label), а не из нашего присвоения: контроль должен быть независим от мерки,
которую проверяет.

Предрегистрация: `docs/research/2026-12-26-r24-prereg-core-termini.md`.

Запуск:

    python scripts/measure_core_termini.py --work-dir /tmp/r24 --out-json /tmp/r24/result.json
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

APP = "P05067"  # Aβ приходит из белка-предшественника APP
TTR = "P02766"
TAU = "P10636"
OFFSET_ABETA = 671  # Aβ 1 = APP 672

MIN_CHAINS_FOR_INTERIOR = 4

# Остатки сайтов, найденных серией; нумерация белка, как в PDB
SITE_RESIDUES = {
    "abeta": (22, 23),  # Glu22 + Asp23, кальциевая пара R9/R10
    "ttr": (88, 92),  # мотив HXHXE: His88 … Glu92
    "tau": (314, 372),  # пара R23
}


def load_module(name: str, filename: str):
    spec = importlib.util.spec_from_file_location(name, SCRIPT_DIR / filename)
    mod = importlib.util.module_from_spec(spec)
    sys.modules[name] = mod
    spec.loader.exec_module(mod)
    return mod


def entries_for(post, accession: str) -> list[str]:
    payload = {
        "query": {
            "type": "group",
            "logical_operator": "and",
            "nodes": [
                {
                    "type": "terminal",
                    "service": "text",
                    "parameters": {
                        "attribute": "rcsb_polymer_entity_container_identifiers"
                        ".reference_sequence_identifiers.database_accession",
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
        "request_options": {"paginate": {"start": 0, "rows": 400}},
    }
    return [r["identifier"] for r in post(payload).get("result_set") or []]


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


def termini_distance(pack: dict[int, object]) -> tuple[float, int, int, int] | None:
    """CA–CA между первым и последним упорядоченным остатком ядра."""
    import numpy as np

    nums = sorted(p for p, r in pack.items() if "CA" in r)
    if len(nums) < 10:
        return None
    first, last = nums[0], nums[-1]
    a = pack[first]["CA"].get_coord()
    b = pack[last]["CA"].get_coord()
    return float(np.linalg.norm(a - b)), first, last, len(nums)


def site_positions(pack: dict[int, object], residues: tuple[int, int]) -> dict | None:
    """Где остатки сайта стоят в ядре: доля длины от начала (0) до конца (1)."""
    nums = sorted(pack)
    if not nums:
        return None
    lo, hi = nums[0], nums[-1]
    span = hi - lo
    if span <= 0:
        return None
    out = {}
    for r in residues:
        out[str(r)] = round((r - lo) / span, 3) if lo <= r <= hi else None
    return out


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--work-dir", required=True)
    ap.add_argument("--out-json", required=True)
    ap.add_argument("--limit", type=int, default=0, help="взять не больше N записей на белок")
    args = ap.parse_args()

    r8 = load_module("r8", "measure_fibril_metal_sites.py")
    tau_mod = load_module("tau_sites", "measure_tau_metal_sites.py")
    fold_mod = load_module("tau_fold", "assign_tau_fold.py")
    # fetch_title живёт в скрипте присвоения укладок Aβ, а published_label — в скрипте тау
    title_mod = load_module("abeta_fold", "assign_abeta_fold_type.py")
    work = Path(args.work_dir)
    work.mkdir(parents=True, exist_ok=True)

    groups = {"abeta": APP, "ttr": TTR, "tau": TAU}
    rows: dict[str, list[dict]] = defaultdict(list)

    for group, accession in groups.items():
        ids = entries_for(tau_mod.post, accession)
        if args.limit:
            ids = ids[: args.limit]
        print(f"{group}: записей электронной микроскопии — {len(ids)}", flush=True)
        for n, pdb_id in enumerate(sorted(ids), 1):
            try:
                cif = work / "cif" / f"{pdb_id}.cif"
                if not cif.exists():
                    cif = r8.fetch_cif(pdb_id, work)
                model, _ = r8.load_model(cif)
                if model is None:
                    continue
                by_chain = {}
                for chain in model:
                    pack = {res.id[1]: res for res in chain if res.id[0] == " "}
                    if len(pack) >= 10:
                        by_chain[chain.id] = pack
                if not by_chain:
                    continue
                if not r8.classify_stack(model)["is_fibril"]:
                    continue
                edges = edge_chains(model, list(by_chain))
                interior = [c for c in by_chain if c not in edges] or list(by_chain)

                dists, cores, positions = [], [], None
                for cid in interior:
                    got = termini_distance(by_chain[cid])
                    if got is None:
                        continue
                    d, first, last, length = got
                    dists.append(d)
                    cores.append((first, last, length))
                    if positions is None:
                        positions = site_positions(by_chain[cid], SITE_RESIDUES[group])
                if not dists:
                    continue

                title = ""
                try:
                    title = title_mod.fetch_title(pdb_id, work / "titles")
                except Exception:  # noqa: BLE001
                    pass
                label = fold_mod.published_label(title) if group == "tau" and title else None

                rows[group].append(
                    {
                        "entry_id": pdb_id,
                        "median_termini_distance": round(statistics.median(dists), 2),
                        "min_termini_distance": round(min(dists), 2),
                        "core_first": cores[0][0],
                        "core_last": cores[0][1],
                        "core_length": cores[0][2],
                        "normalised": round(statistics.median(dists) / cores[0][2], 3),
                        "site_positions": positions,
                        "published_fold": label,
                    }
                )
            except Exception as exc:  # noqa: BLE001
                print(f"  {pdb_id}: пропущена ({type(exc).__name__})", flush=True)
            if n % 25 == 0:
                print(f"  [{n}/{len(ids)}] пройдено", flush=True)

    # ── сводка ──────────────────────────────────────────────────────────────
    def stats(items: list[dict]) -> dict:
        ds = [r["median_termini_distance"] for r in items]
        return {
            "entries": len(items),
            "median": round(statistics.median(ds), 2) if ds else None,
            "min": min(ds) if ds else None,
            "max": max(ds) if ds else None,
        }

    summary = {"by_protein": {g: stats(v) for g, v in rows.items()}}

    # контроль на тау: укладка из названия депозиции
    by_fold = defaultdict(list)
    for r in rows["tau"]:
        if r["published_fold"]:
            by_fold[r["published_fold"]].append(r)
    summary["tau_by_published_fold"] = {f: stats(v) for f, v in sorted(by_fold.items())}

    # где стоят остатки сайта
    summary["site_positions"] = {}
    for g, v in rows.items():
        got = [r["site_positions"] for r in v if r["site_positions"]]
        per_res = {}
        for res in map(str, SITE_RESIDUES[g]):
            vals = [p[res] for p in got if p.get(res) is not None]
            per_res[res] = {
                "ordered_in": len(vals),
                "median_position": round(statistics.median(vals), 3) if vals else None,
            }
        summary["site_positions"][g] = per_res

    Path(args.out_json).parent.mkdir(parents=True, exist_ok=True)
    Path(args.out_json).write_text(
        json.dumps({"summary": summary, "rows": rows}, ensure_ascii=False, indent=2),
        encoding="utf-8",
    )
    print("\nсводка:", json.dumps(summary, ensure_ascii=False, indent=2), flush=True)
    return 0


if __name__ == "__main__":
    sys.exit(main())
