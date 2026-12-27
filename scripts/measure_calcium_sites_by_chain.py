#!/usr/bin/env python
"""R13: плотность кальциевых сайтов тремя правилами счёта — проверка главного вывода R9.

R9 нашёл, что у фибрилл ATTR доступных кальциевых сайтов в 2,1 раза больше, чем у AL.
R12 показал, что абсолютные доли зависят от правила счёта вдвое: краевые протомеры
короткой криоЭМ-стопки открыты с той стороны, которой в длинной фибрилле соприкасаются со
следующим слоем. Здесь то же различие считается тремя способами:

* **мягкое** — уникальные пары по всей сборке (как в R9), контроль переизмерения;
* **строгое** — медиана по цепям числа сайтов на одну цепь, нормированная на остатки цепи;
* **внутренние слои** — то же, но две крайние цепи стопки исключены (края определяются
  проекцией центров масс цепей на главную ось их расположения).

Предрегистрация: `docs/research/2026-12-25-r13-prereg-attr-al-recount.md`.

Запуск:

    python scripts/measure_calcium_sites_by_chain.py --work-dir /tmp/r8 --al-dir /tmp/r9 \
        --r8-result /tmp/r8/result.json --out-json /tmp/r13/result.json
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

ACIDIC = ("ASP", "GLU")
CARBOXYL_ATOMS = {"ASP": ("OD1", "OD2"), "GLU": ("OE1", "OE2")}
EXPOSED_CUTOFF = 0.25
CUTOFF_CB = 7.0
CUTOFF_O = 6.0
MAX_ATOMS = 220_000
MIN_CHAINS_FOR_INTERIOR = 4

GROUPS = {"P02766": "TTR", "P05067": "APP", "P61769": "B2M"}
AL_ENTRIES = ["9ELS", "9V91", "9X45", "8R47", "9EME", "7NSL", "6Z1I", "6Z1O", "6IC3"]


def load_module():
    spec = importlib.util.spec_from_file_location(
        "r8_helpers", SCRIPT_DIR / "measure_fibril_metal_sites.py"
    )
    module = importlib.util.module_from_spec(spec)
    sys.modules["r8_helpers"] = module
    spec.loader.exec_module(module)
    return module


def edge_chains(model, chain_ids: list[str]) -> set[str]:
    """Две крайние цепи стопки — по проекции центров масс на главную ось их расположения."""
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
    # Главная ось — первый сингулярный вектор: вдоль неё и выстроена стопка.
    axis = np.linalg.svd(centred, full_matrices=False)[2][0]
    projection = centred @ axis
    order = np.argsort(projection)
    return {ids[int(order[0])], ids[int(order[-1])]}


def measure(r8, model, *, max_atoms: int) -> dict:
    import numpy as np
    from Bio.PDB.SASA import ShrakeRupley

    atoms = [a for a in model.get_atoms() if a.element != "H"]
    if len(atoms) > max_atoms:
        return {"skipped": f"атомов {len(atoms)} > {max_atoms}"}

    ShrakeRupley().compute(model, level="R")

    residues: list[dict] = []
    per_chain_resolved: dict[str, int] = defaultdict(int)
    for chain in model:
        for res in chain:
            if res.id[0] != " ":
                continue
            name = res.get_resname().upper()
            if name not in r8.THREE_TO_ONE:
                continue
            per_chain_resolved[chain.id] += 1
            if name not in ACIDIC or not hasattr(res, "sasa") or "CB" not in res:
                continue
            if res.sasa / r8.MAX_ASA[name] < EXPOSED_CUTOFF:
                continue
            oxygens = [res[a] for a in CARBOXYL_ATOMS[name] if a in res]
            if oxygens:
                residues.append(
                    {
                        "chain": chain.id,
                        "pos": res.id[1],
                        "cb": res["CB"].get_coord(),
                        "ox": [a.get_coord() for a in oxygens],
                    }
                )

    pairs: list[tuple[str, int, str, int]] = []
    for i, a in enumerate(residues):
        for b in residues[i + 1 :]:
            if a["pos"] == b["pos"]:
                continue
            if float(np.linalg.norm(a["cb"] - b["cb"])) > CUTOFF_CB:
                continue
            o_o = min(float(np.linalg.norm(x - y)) for x in a["ox"] for y in b["ox"])
            if o_o <= CUTOFF_O:
                pairs.append((a["chain"], a["pos"], b["chain"], b["pos"]))

    chain_ids = list(per_chain_resolved)
    edges = edge_chains(model, chain_ids)
    resolved_total = sum(per_chain_resolved.values())
    residues_per_chain = statistics.median(per_chain_resolved.values()) if per_chain_resolved else 0

    # Мягкое правило — как в R9: уникальные пары позиций по всей сборке.
    unique_positions = {tuple(sorted((p[1], p[3]))) for p in pairs}

    # Строгое — сколько сайтов приходится на цепь (партнёр из любой цепи).
    per_chain_sites: dict[str, set] = defaultdict(set)
    for chain_a, pos_a, chain_b, pos_b in pairs:
        key = tuple(sorted((pos_a, pos_b)))
        per_chain_sites[chain_a].add(key)
        per_chain_sites[chain_b].add(key)
    counts = [len(per_chain_sites.get(c, ())) for c in chain_ids]
    interior = [c for c in chain_ids if c not in edges]
    counts_interior = [len(per_chain_sites.get(c, ())) for c in interior]

    return {
        "chains": len(chain_ids),
        "edges": sorted(edges),
        "resolved_total": resolved_total,
        "residues_per_chain": residues_per_chain,
        "sites_assembly": len(unique_positions),
        "sites_per_chain_median": statistics.median(counts) if counts else 0,
        "sites_per_chain_interior_median": (
            statistics.median(counts_interior) if counts_interior else None
        ),
        "chains_with_site": sum(1 for c in counts if c),
        "pairs_total": len(pairs),
    }


def densities(items: list[dict]) -> dict:
    """Три плотности на 100 остатков по группе записей."""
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

    def dens(pairs: list[tuple[float, float]]) -> float | None:
        if not pairs:
            return None
        # Каждая запись даёт свою плотность на 100 остатков цепи; берём среднее по записям,
        # чтобы крупные записи не перевешивали мелкие.
        return round(
            statistics.mean(100.0 * sites / res for sites, res in pairs),
            3,
        )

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
    ap.add_argument("--al-dir", required=True)
    ap.add_argument("--r8-result", required=True)
    ap.add_argument("--out-json", required=True)
    ap.add_argument("--max-atoms", type=int, default=MAX_ATOMS)
    args = ap.parse_args()

    r8 = load_module()
    work, al_dir = Path(args.work_dir), Path(args.al_dir)
    data = json.loads(Path(args.r8_result).read_text(encoding="utf-8"))

    plan: list[tuple[str, str, Path]] = []
    for prot in data["proteins"]:
        group = GROUPS.get(prot["accession"])
        if not group:
            continue
        for st in prot.get("structures", []):
            if st.get("is_fibril") and not st.get("skipped"):
                plan.append((group, st["pdb_id"], work))
    plan.extend(("AL", pdb_id, al_dir) for pdb_id in AL_ENTRIES)
    print(f"записей к разбору: {len(plan)}", flush=True)

    out: dict = {
        "criteria": {"exposed_cutoff": EXPOSED_CUTOFF, "cutoff_o": CUTOFF_O},
        "entries": [],
    }
    groups: dict[str, list[dict]] = defaultdict(list)
    for n, (group, pdb_id, cache) in enumerate(plan, 1):
        try:
            model, _ = r8.load_model(r8.fetch_cif(pdb_id, cache))
        except (RuntimeError, OSError, ValueError, KeyError) as exc:
            out["entries"].append({"pdb_id": pdb_id, "group": group, "error": str(exc)[:160]})
            continue
        if model is None:
            continue
        res = measure(r8, model, max_atoms=args.max_atoms)
        rec = {"pdb_id": pdb_id, "group": group, **res}
        out["entries"].append(rec)
        if "skipped" not in res:
            groups[group].append(rec)
        if n % 25 == 0 or group == "AL":
            print(
                f"  [{n}/{len(plan)}] {pdb_id} ({group}): цепей {res.get('chains')}, "
                f"сайтов в сборке {res.get('sites_assembly')}, на цепь "
                f"{res.get('sites_per_chain_median')}, внутри "
                f"{res.get('sites_per_chain_interior_median')}",
                flush=True,
            )

    print("\n== плотности на 100 остатков ==", flush=True)
    summary = {}
    for group, items in groups.items():
        summary[group] = densities(items)
        s = summary[group]
        print(
            f"{group}: записей {s['entries']} | мягкое {s['soft_density']} | строгое "
            f"{s['strict_density']} | внутренние слои {s['interior_density']} | записей с "
            f"сайтом: мягко {s['entries_with_any_site']}, строго "
            f"{s['entries_with_site_strict']}",
            flush=True,
        )
    if "TTR" in summary and "AL" in summary:
        print("\n== отношение ATTR / AL ==", flush=True)
        for rule in ("soft_density", "strict_density", "interior_density"):
            ttr, al = summary["TTR"][rule], summary["AL"][rule]
            if ttr and al:
                print(f"  {rule}: {ttr} / {al} = {ttr / al:.2f}", flush=True)
            else:
                print(f"  {rule}: {ttr} / {al} — отношение не считается", flush=True)
    out["summary"] = summary
    Path(args.out_json).parent.mkdir(parents=True, exist_ok=True)
    Path(args.out_json).write_text(json.dumps(out, ensure_ascii=False, indent=1), encoding="utf-8")
    print(f"\nготово: {args.out_json}", flush=True)
    return 0


if __name__ == "__main__":
    sys.exit(main())
