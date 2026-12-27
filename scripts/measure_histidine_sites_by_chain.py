#!/usr/bin/env python
"""R14: пересчёт гистидиновых сайтов R8 строгим правилом счёта.

R8 считал мягко: пара засчитана, если собирается хоть где-то в сборке. R12 показал, что это
завышает доли, а R13 — что различие может исчезнуть целиком (у AL кальциевые сайты
обнулились). Две главные находки серии — `Glu11 + His13` у Aβ и `His108 + Glu109` у ATTR —
до сих пор стоят на мягком счёте, и здесь они проверяются тремя правилами плюс мерой, от
правил свободной: долей протомеров, несущих конкретную пару.

Критерии сайта не меняются (это пересчёт, а не новый замер): гистидин с rel.SASA ≥ 0,25 и
сверкой окружения ±3, доступный донорный партнёр, CB–CB ≤ 7 Å. Выборка — фибриллы R8 из
кэша структур.

Предрегистрация: `docs/research/2026-12-25-r14-prereg-histidine-recount.md`.

Запуск:

    python scripts/measure_histidine_sites_by_chain.py --work-dir /tmp/r8 \
        --r8-result /tmp/r8/result.json --out-json /tmp/r14/result.json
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

EXPOSED_CUTOFF = 0.25
CUTOFF_CB = 7.0
MAX_ATOMS = 220_000
MIN_CHAINS_FOR_INTERIOR = 4

# Пары, ради которых затеян пересчёт: позиции в нумерации UniProt.
WATCHED = {
    "P05067": (682, 684),  # Glu11 + His13 амилоида-β (APP 682/684)
    "P02766": (108, 109),  # His108 + Glu109 транстиретина
}
GROUPS = {
    "P02766": "TTR",
    "P05067": "APP",
    "P61769": "B2M",
    "P10997": "IAPP",
    "P37840": "SNCA",
    "P02647": "APOA1",
    "P01834": "IGKC",
}


def load_module():
    """Помощники R8 грузятся из его же файла: критерии обязаны совпасть буквально."""
    spec = importlib.util.spec_from_file_location(
        "r8_helpers", SCRIPT_DIR / "measure_fibril_metal_sites.py"
    )
    module = importlib.util.module_from_spec(spec)
    sys.modules["r8_helpers"] = module
    spec.loader.exec_module(module)
    return module


def edge_chains(model, chain_ids: list[str]) -> set[str]:
    """Две крайние цепи стопки — по проекции центров масс на главную ось (как в R13)."""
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


def measure(r8, model, protein, *, max_atoms: int) -> dict:
    """Гистидиновые сайты по цепям. Критерии буквально те же, что в R8.measure_sites."""
    import numpy as np
    from Bio.PDB.SASA import ShrakeRupley

    atoms = [a for a in model.get_atoms() if a.element != "H"]
    if len(atoms) > max_atoms:
        return {"skipped": f"атомов {len(atoms)} > {max_atoms}"}

    chains = {}
    for chain in model:
        observed = r8.chain_residues(chain)
        offset = r8.map_offset(observed, protein.sequence)
        if offset is not None:
            chains[chain.id] = (observed, offset)
    if not chains:
        return {"skipped": "цепь не сопоставлена последовательности UniProt"}

    ShrakeRupley().compute(model, level="R")

    donors: list[dict] = []
    per_chain_resolved: dict[str, int] = defaultdict(int)
    his_exposed_total = 0
    for chain_id, (observed, offset) in chains.items():
        by_pos = {pos: name for pos, name in observed}
        chain = model[chain_id]
        per_chain_resolved[chain_id] = len(observed)
        for pos, name in observed:
            if name not in r8.DONORS:
                continue
            res = chain[(" ", pos, " ")]
            if not hasattr(res, "sasa") or "CB" not in res:
                continue
            uni = pos + offset
            ctx_obs, ctx_ref = [], []
            for shift in range(-3, 4):
                near = by_pos.get(pos + shift)
                if near is None:
                    continue
                ref_idx = uni + shift - 1
                if 0 <= ref_idx < len(protein.sequence):
                    ctx_obs.append(r8.THREE_TO_ONE[near])
                    ctx_ref.append(protein.sequence[ref_idx])
            context_ok = bool(ctx_obs) and sum(
                a == b for a, b in zip(ctx_obs, ctx_ref, strict=False)
            ) >= max(3, len(ctx_obs) - 1)
            if not context_ok or res.sasa / r8.MAX_ASA[name] < EXPOSED_CUTOFF:
                continue
            if name == "HIS":
                his_exposed_total += 1
            donors.append(
                {
                    "chain": chain_id,
                    "resname": name,
                    "uni": uni,
                    "cb": res["CB"].get_coord(),
                }
            )

    pairs: list[tuple[str, int, str, int]] = []
    his_list = [d for d in donors if d["resname"] == "HIS"]
    for h in his_list:
        for d in donors:
            if d["uni"] == h["uni"]:
                continue
            if float(np.linalg.norm(h["cb"] - d["cb"])) > CUTOFF_CB:
                continue
            pairs.append((h["chain"], h["uni"], d["chain"], d["uni"]))

    chain_ids = list(per_chain_resolved)
    edges = edge_chains(model, chain_ids)
    interior = [c for c in chain_ids if c not in edges]

    unique_positions = {tuple(sorted((p[1], p[3]))) for p in pairs}
    per_chain_sites: dict[str, set] = defaultdict(set)
    for chain_a, pos_a, chain_b, pos_b in pairs:
        key = tuple(sorted((pos_a, pos_b)))
        per_chain_sites[chain_a].add(key)
        per_chain_sites[chain_b].add(key)
    counts = [len(per_chain_sites.get(c, ())) for c in chain_ids]
    counts_interior = [len(per_chain_sites.get(c, ())) for c in interior]

    # Мера, свободная от правила счёта: доля протомеров, несущих именно нашу пару.
    watched = WATCHED.get(protein.accession)
    watched_key = tuple(sorted(watched)) if watched else None
    watched_chains = (
        [c for c in chain_ids if watched_key in per_chain_sites.get(c, ())] if watched_key else []
    )
    watched_interior = [c for c in watched_chains if c not in edges]

    return {
        "chains": len(chain_ids),
        "edges": sorted(edges),
        "resolved_total": sum(per_chain_resolved.values()),
        "residues_per_chain": (
            statistics.median(per_chain_resolved.values()) if per_chain_resolved else 0
        ),
        "his_exposed": his_exposed_total,
        "his_with_partner": len({p[1] for p in pairs}),
        "sites_assembly": len(unique_positions),
        "sites_per_chain_median": statistics.median(counts) if counts else 0,
        "sites_per_chain_interior_median": (
            statistics.median(counts_interior) if counts_interior else None
        ),
        "chains_with_site": sum(1 for c in counts if c),
        "watched_pair": list(watched_key) if watched_key else None,
        "watched_chains": len(watched_chains),
        "watched_share": (round(len(watched_chains) / len(chain_ids), 3) if watched_key else None),
        "watched_interior_chains": len(watched_interior),
        "watched_interior_share": (
            round(len(watched_interior) / len(interior), 3) if watched_key and interior else None
        ),
    }


def densities(items: list[dict]) -> dict:
    """Три плотности на 100 остатков, как в R13 — чтобы меры были сравнимы между витками."""
    soft_sites = sum(i["sites_assembly"] for i in items)
    soft_res = sum(i["resolved_total"] for i in items)
    strict_pairs = [
        (i["sites_per_chain_median"], i["residues_per_chain"])
        for i in items
        if i["residues_per_chain"]
    ]
    inner_pairs = [
        (i["sites_per_chain_interior_median"], i["residues_per_chain"])
        for i in items
        if i["sites_per_chain_interior_median"] is not None and i["residues_per_chain"]
    ]

    def dens(pairs):
        if not pairs:
            return None
        return round(statistics.mean(100.0 * s / r for s, r in pairs), 3)

    return {
        "entries": len(items),
        "soft_density": round(100.0 * soft_sites / soft_res, 3) if soft_res else None,
        "strict_density": dens(strict_pairs),
        "interior_density": dens(inner_pairs),
        "entries_with_any_site": sum(1 for i in items if i["sites_assembly"]),
        "entries_with_site_strict": sum(1 for i in items if i["sites_per_chain_median"]),
        "entries_interior_measurable": len(inner_pairs),
    }


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--work-dir", required=True)
    ap.add_argument("--r8-result", required=True)
    ap.add_argument("--out-json", required=True)
    ap.add_argument("--max-atoms", type=int, default=MAX_ATOMS)
    args = ap.parse_args()

    r8 = load_module()
    work = Path(args.work_dir)
    proteins = {p.accession: p for p in r8.fetch_proteins(work)}
    r8_data = json.loads(Path(args.r8_result).read_text(encoding="utf-8"))

    # Формат R8: белки → структуры, поля плоские (pdb_id, is_fibril, chains_mapped).
    fibrils = [
        {"entry_id": s["pdb_id"], "accession": prot["accession"], "r8": s}
        for prot in r8_data["proteins"]
        for s in (prot.get("structures") or [])
        if s.get("is_fibril") and s.get("chains_mapped")
    ]
    print(f"фибрилл к пересчёту: {len(fibrils)}", flush=True)

    by_group: dict[str, list[dict]] = defaultdict(list)
    rows: list[dict] = []
    for i, entry in enumerate(fibrils, 1):
        acc = entry["accession"]
        protein = proteins.get(acc)
        if protein is None:
            continue
        cif = work / "cif" / f"{entry['entry_id']}.cif"
        if not cif.exists():
            print(f"  {entry['entry_id']}: структуры нет в кэше — пропуск", flush=True)
            continue
        try:
            model, _waters = r8.load_model(cif)
        except ImportError:
            # Широкий except однажды превратил отсутствующий Biopython в «429 нечитаемых
            # структур»: нехватка зависимости должна падать громко, а не копиться в счётчике.
            raise
        except Exception as exc:  # отдельная структура может быть битой — это не повод падать
            print(f"  {entry['entry_id']}: не читается ({exc})", flush=True)
            continue
        if model is None:
            print(f"  {entry['entry_id']}: в файле нет моделей — пропуск", flush=True)
            continue
        res = measure(r8, model, protein, max_atoms=args.max_atoms)
        if "skipped" in res:
            print(f"  {entry['entry_id']}: {res['skipped']}", flush=True)
            continue
        row = {
            "entry_id": entry["entry_id"],
            "accession": acc,
            "gene": protein.gene,
            "r8_his_exposed": entry["r8"].get("his_exposed", 0),
            "r8_his_with_partner": entry["r8"].get("his_with_partner", 0),
            **res,
        }
        rows.append(row)
        by_group[GROUPS.get(acc, protein.gene or acc)].append(res)
        if i % 10 == 0 or res.get("watched_share"):
            print(
                f"  [{i}/{len(fibrils)}] {entry['entry_id']} {protein.gene}: "
                f"сборка {res['sites_assembly']}, медиана/цепь {res['sites_per_chain_median']}, "
                f"наша пара у {res['watched_chains']}/{res['chains']} цепей",
                flush=True,
            )

    summary = {group: densities(items) for group, items in sorted(by_group.items())}

    # Доля протомеров для наблюдаемых пар — отдельно, это главная мера витка.
    watched_summary = {}
    for acc, pair in WATCHED.items():
        group = GROUPS.get(acc, acc)
        subset = [r for r in rows if r["accession"] == acc and r["watched_pair"]]
        with_soft = [r for r in subset if r["watched_chains"]]
        shares = [r["watched_share"] for r in with_soft]
        inner = [
            r["watched_interior_share"]
            for r in with_soft
            if r["watched_interior_share"] is not None
        ]
        watched_summary[group] = {
            "pair": list(pair),
            "entries": len(subset),
            "entries_with_pair": len(with_soft),
            "median_protomer_share": round(statistics.median(shares), 3) if shares else None,
            "min_protomer_share": round(min(shares), 3) if shares else None,
            "max_protomer_share": round(max(shares), 3) if shares else None,
            "entries_zeroed_by_interior": sum(1 for s in inner if s == 0),
            "median_interior_share": round(statistics.median(inner), 3) if inner else None,
        }

    out = Path(args.out_json)
    out.parent.mkdir(parents=True, exist_ok=True)
    out.write_text(
        json.dumps(
            {"entries": rows, "groups": summary, "watched": watched_summary},
            ensure_ascii=False,
            indent=2,
        ),
        encoding="utf-8",
    )
    print(f"\nзаписей пересчитано: {len(rows)}", flush=True)
    print(json.dumps(watched_summary, ensure_ascii=False, indent=2), flush=True)
    print(json.dumps(summary, ensure_ascii=False, indent=2), flush=True)
    return 0


if __name__ == "__main__":
    sys.exit(main())
