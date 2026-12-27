#!/usr/bin/env python
"""R28: наводимый сайт или разрушенный? Контроль на бесцинковом транстиретине.

Вывод 1 серии гласил, что агрегация разрушает нативный металл-связывающий сайт HXHXE
транстиретина: в фибриллах донорные атомы His88/His90/Glu92 разведены на 6,80 Å и больше,
тогда как в кристаллах со связанным цинком — на 3,19-3,58 Å.

Рецензия указала на пропущенный контроль, и он решающий. Источник серии
(PMID 22332999) называется «Transthyretin is a metallopeptidase with an INDUCIBLE active
site»: гистидины сходятся ПРИ связывании цинка. Значит сравнивать фибриллу надо не только
со связанной формой, но и с БЕСЦИНКОВЫМ нативным тетрамером. Если и там расстояния 6-9 Å,
то вывод надо переписать: сайт не разрушен агрегацией, он просто не наведён, а в укладке
фибриллы навестись не может.

Запуск:

    python scripts/check_apo_ttr_site.py --work-dir /root/r28work --out-json /root/r28_apo.json
"""

from __future__ import annotations

import argparse
import importlib.util
import json
import statistics
import sys
from pathlib import Path

SCRIPT_DIR = Path(__file__).resolve().parent

# Донорные атомы мотива HXHXE в нумерации зрелого белка
MOTIF = {88: ("ND1", "NE2"), 90: ("ND1", "NE2"), 92: ("OE1", "OE2")}
ION_NAMES = ("ZN", "CD", "MN", "CU", "NI", "CO")


def load_module(name: str, filename: str):
    spec = importlib.util.spec_from_file_location(name, SCRIPT_DIR / filename)
    mod = importlib.util.module_from_spec(spec)
    sys.modules[name] = mod
    spec.loader.exec_module(mod)
    return mod


def motif_distances(model) -> list[dict]:
    """Расстояния между донорными атомами мотива в каждой цепи, где он цел."""
    import numpy as np

    out = []
    for chain in model:
        pack = {res.id[1]: res for res in chain if res.id[0] == " "}
        if not all(num in pack for num in MOTIF):
            continue
        got = {}
        for num, atoms in MOTIF.items():
            res = pack[num]
            coords = [res[a].get_coord() for a in atoms if a in res]
            if not coords:
                got = {}
                break
            got[num] = (res, coords)
        if len(got) != len(MOTIF):
            continue

        def gap(x: int, y: int, g: dict = got) -> float:
            return min(float(np.linalg.norm(p - q)) for p in g[x][1] for q in g[y][1])

        def cb_gap(x: int, y: int, g: dict = got) -> float | None:
            ra, rb = g[x][0], g[y][0]
            if "CB" not in ra or "CB" not in rb:
                return None
            return float(np.linalg.norm(ra["CB"].get_coord() - rb["CB"].get_coord()))

        out.append(
            {
                "chain": chain.id,
                "donor_88_90": round(gap(88, 90), 2),
                "donor_88_92": round(gap(88, 92), 2),
                "donor_90_92": round(gap(90, 92), 2),
                "donor_min": round(min(gap(88, 90), gap(88, 92), gap(90, 92)), 2),
                # ротамер-независимая мерка: её рецензент просил вынести в выводы
                "cb_88_92": round(cb_gap(88, 92), 2) if cb_gap(88, 92) else None,
                "cb_88_90": round(cb_gap(88, 90), 2) if cb_gap(88, 90) else None,
            }
        )
    return out


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--work-dir", required=True)
    ap.add_argument("--out-json", required=True)
    args = ap.parse_args()

    r8 = load_module("r8", "measure_fibril_metal_sites.py")
    work = Path(args.work_dir)
    work.mkdir(parents=True, exist_ok=True)

    ids = r8.rcsb_em_entries("P02766")
    print(f"криоЭМ-записей транстиретина: {len(ids)}", flush=True)

    groups: dict[str, list[dict]] = {"фибрилла": [], "нативный с ионом": [], "нативный апо": []}
    per_entry = []
    for n, pdb_id in enumerate(sorted(ids), 1):
        try:
            cif = Path("/root/r25work/cif") / f"{pdb_id}.cif"
            if not cif.exists():
                cif = r8.fetch_cif(pdb_id, work)
            model, _ = r8.load_model(cif)
            if model is None:
                continue
            is_fibril = r8.classify_stack(model)["is_fibril"]
            has_ion = any(
                res.get_resname().strip().upper() in ION_NAMES
                for chain in model
                for res in chain
                if res.id[0] != " "
            )
            rows = motif_distances(model)
            if not rows:
                continue
            kind = "фибрилла" if is_fibril else ("нативный с ионом" if has_ion else "нативный апо")
            groups[kind].extend(rows)
            per_entry.append(
                {
                    "entry_id": pdb_id,
                    "kind": kind,
                    "chains_with_motif": len(rows),
                    "donor_min": min(r["donor_min"] for r in rows),
                    "cb_88_92_min": min(
                        (r["cb_88_92"] for r in rows if r["cb_88_92"]), default=None
                    ),
                }
            )
        except Exception as exc:  # noqa: BLE001
            print(f"  {pdb_id}: пропущена ({type(exc).__name__})", flush=True)
        if n % 20 == 0:
            print(f"  [{n}/{len(ids)}]", flush=True)

    summary = {}
    for kind, rows in groups.items():
        if not rows:
            summary[kind] = {"chains": 0}
            continue
        donor = [r["donor_min"] for r in rows]
        cb = [r["cb_88_92"] for r in rows if r["cb_88_92"]]
        summary[kind] = {
            "chains": len(rows),
            "donor_min_median": round(statistics.median(donor), 2),
            "donor_min_range": [round(min(donor), 2), round(max(donor), 2)],
            "cb_88_92_median": round(statistics.median(cb), 2) if cb else None,
            "cb_88_92_range": [round(min(cb), 2), round(max(cb), 2)] if cb else None,
        }

    apo = summary.get("нативный апо", {})
    fib = summary.get("фибрилла", {})
    bound = summary.get("нативный с ионом", {})
    if apo.get("chains") and bound.get("chains"):
        summary["вердикт"] = (
            "сайт НАВОДИМЫЙ: в апо-форме расстояния близки к фибрилльным"
            if apo["donor_min_median"] > 5.0
            else "сайт собран и в апо-форме: формулировка «агрегация разрушает» уместна"
        )
        summary["апо_против_фибриллы"] = (
            round(fib["donor_min_median"] - apo["donor_min_median"], 2)
            if fib.get("chains")
            else None
        )
    Path(args.out_json).write_text(
        json.dumps({"summary": summary, "entries": per_entry}, ensure_ascii=False, indent=2),
        encoding="utf-8",
    )
    print("\nитог:", json.dumps(summary, ensure_ascii=False, indent=2), flush=True)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
