#!/usr/bin/env python
"""R26: сравнение ATTR и AL, пересчитанное исправленным кальциевым порогом R19.

Пересчёт R25 охватил корпус по ключевому слову «амилоид», но AL туда не входит: фибриллы
иммуноглобулиновых лёгких цепей собраны отдельным списком по заголовку депозиции — вариабельные
домены пациентов не ложатся на один инвентарный номер UniProt. Поэтому вывод R9/R13 о различии
остался непроверенным калиброванной меркой.

**Главная мера — плотность на 100 остатков, а не число сайтов.** Цепь транстиретина около 110
остатков, вариабельный домен лёгкой цепи короче; R9 прямо отметил, что без нормировки сравнение
недействительно.

Предрегистрация: `docs/research/2026-12-27-r26-prereg-attr-al-recount.md`.

Запуск:

    python scripts/recount_attr_al.py --work-dir /root/r25work --out-json /root/r26.json
"""

from __future__ import annotations

import argparse
import importlib.util
import json
import statistics
import sys
from pathlib import Path

SCRIPT_DIR = Path(__file__).resolve().parent

TTR = "P02766"
# Выборка AL — та же, что в R9 и R13: собрана по заголовку депозиции
AL_ENTRIES = ["9ELS", "9V91", "9X45", "8R47", "9EME", "7NSL", "6Z1I", "6Z1O", "6IC3"]

CA_OLD, CA_NEW = 6.0, 4.0
EXPOSED = 0.25
CARBOXYL = {"ASP": ("OD1", "OD2"), "GLU": ("OE1", "OE2")}


def load_module(name: str, filename: str):
    spec = importlib.util.spec_from_file_location(name, SCRIPT_DIR / filename)
    mod = importlib.util.module_from_spec(spec)
    sys.modules[name] = mod
    spec.loader.exec_module(mod)
    return mod


def rel_sasa(r8, res) -> float:
    name = res.get_resname().upper()
    if not hasattr(res, "sasa") or name not in r8.MAX_ASA:
        return 0.0
    return res.sasa / r8.MAX_ASA[name]


def chain_measure(r8, pack: dict[int, object]) -> dict:
    """Число доступных кальциевых пар в цепи под обоими порогами и длина цепи."""
    import numpy as np

    acid = [
        r
        for r in pack.values()
        if r.get_resname().upper() in CARBOXYL and rel_sasa(r8, r) >= EXPOSED
    ]
    pairs_old = pairs_new = 0
    nearest = None
    for i, a in enumerate(acid):
        for b in acid[i + 1 :]:
            xs = [a[x].get_coord() for x in CARBOXYL[a.get_resname().upper()] if x in a]
            ys = [b[y].get_coord() for y in CARBOXYL[b.get_resname().upper()] if y in b]
            if not xs or not ys:
                continue
            d = min(float(np.linalg.norm(x - y)) for x in xs for y in ys)
            if nearest is None or d < nearest:
                nearest = d
            if d <= CA_OLD:
                pairs_old += 1
            if d <= CA_NEW:
                pairs_new += 1
    return {
        "length": len(pack),
        "pairs_old": pairs_old,
        "pairs_new": pairs_new,
        "site_old": nearest is not None and nearest <= CA_OLD,
        "site_new": nearest is not None and nearest <= CA_NEW,
    }


def measure_group(r8, mct, work: Path, ids: list[str], label: str) -> list[dict]:
    from Bio.PDB.SASA import ShrakeRupley

    rows = []
    for n, pdb_id in enumerate(sorted(ids), 1):
        try:
            cif = work / "cif" / f"{pdb_id}.cif"
            if not cif.exists():
                cif = r8.fetch_cif(pdb_id, work)
            model, _ = r8.load_model(cif)
            if model is None or not r8.classify_stack(model)["is_fibril"]:
                continue
            ShrakeRupley().compute(model, level="R")
            by_chain = {}
            for chain in model:
                pack = {res.id[1]: res for res in chain if res.id[0] == " "}
                if len(pack) >= 10:
                    by_chain[chain.id] = pack
            if not by_chain:
                continue
            edges = mct.edge_chains(model, list(by_chain))
            interior = [c for c in by_chain if c not in edges] or list(by_chain)
            per_chain = [chain_measure(r8, by_chain[c]) for c in interior]
            total_len = sum(c["length"] for c in per_chain)
            rows.append(
                {
                    "entry_id": pdb_id,
                    "chains": len(per_chain),
                    "residues": total_len,
                    # плотность на 100 остатков — основная мера, см. предрегистрацию § 2
                    "density_old": round(
                        100 * sum(c["pairs_old"] for c in per_chain) / total_len, 4
                    ),
                    "density_new": round(
                        100 * sum(c["pairs_new"] for c in per_chain) / total_len, 4
                    ),
                    "site_old": any(c["site_old"] for c in per_chain),
                    "site_new": any(c["site_new"] for c in per_chain),
                    "protomer_share_new": round(
                        sum(c["site_new"] for c in per_chain) / len(per_chain), 3
                    ),
                    "chains_with_site": sum(c["site_new"] for c in per_chain),
                }
            )
        except Exception as exc:  # noqa: BLE001
            print(f"  {label} {pdb_id}: пропущена ({type(exc).__name__})", flush=True)
        if n % 25 == 0:
            print(f"  {label} [{n}/{len(ids)}]", flush=True)
    return rows


def digest(rows: list[dict]) -> dict:
    if not rows:
        return {"fibrils": 0}
    return {
        "fibrils": len(rows),
        # медианы приводятся, но решают СРЕДНИЕ: при доле записей ниже 0,5 медиана
        # плотности равна нулю в обеих группах и сравнения не даёт (ограничение 5.7)
        "density_old_median": round(statistics.median([r["density_old"] for r in rows]), 4),
        "density_new_median": round(statistics.median([r["density_new"] for r in rows]), 4),
        "density_old": round(statistics.fmean([r["density_old"] for r in rows]), 4),
        "density_new": round(statistics.fmean([r["density_new"] for r in rows]), 4),
        "nonzero_new": sum(1 for r in rows if r["density_new"] > 0),
        "share_old": round(sum(1 for r in rows if r["site_old"]) / len(rows), 3),
        "share_new": round(sum(1 for r in rows if r["site_new"]) / len(rows), 3),
        # ИСТИННАЯ доля протомеров: цепи с сайтом / все цепи. Медиана внутризаписных
        # долей при доле записей ниже 0,5 обязана быть нулём по построению и ничего не
        # сообщает сверх соседнего столбца (находка рецензии).
        "protomer_share_new": round(
            sum(r["chains_with_site"] for r in rows) / sum(r["chains"] for r in rows), 4
        ),
        "protomer_share_median_of_records": round(
            statistics.median([r["protomer_share_new"] for r in rows]), 3
        ),
        "median_chain_length": round(
            statistics.median([r["residues"] / r["chains"] for r in rows]), 1
        ),
    }


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--work-dir", required=True)
    ap.add_argument("--out-json", required=True)
    args = ap.parse_args()

    r8 = load_module("r8", "measure_fibril_metal_sites.py")
    mct = load_module("mct", "measure_core_termini.py")
    work = Path(args.work_dir)
    work.mkdir(parents=True, exist_ok=True)

    attr_ids = r8.rcsb_em_entries(TTR)
    print(f"ATTR: записей {len(attr_ids)}; AL: записей {len(AL_ENTRIES)}", flush=True)
    attr = measure_group(r8, mct, work, attr_ids, "ATTR")
    al = measure_group(r8, mct, work, AL_ENTRIES, "AL")

    d_attr, d_al = digest(attr), digest(al)
    verdict = {"ATTR": d_attr, "AL": d_al}
    if d_al.get("fibrils") and d_al.get("density_new"):
        verdict["density_ratio_new"] = round(d_attr["density_new"] / d_al["density_new"], 2)
        verdict["density_ratio_old"] = (
            round(d_attr["density_old"] / d_al["density_old"], 2) if d_al["density_old"] else None
        )
    else:
        verdict["density_ratio_new"] = (
            "неопределимо: у AL плотность нулевая, делить не на что — "
            "различие качественное, а не количественное"
        )
    verdict["comparison_holds"] = d_attr.get("density_new", 0) > d_al.get("density_new", 0)

    Path(args.out_json).parent.mkdir(parents=True, exist_ok=True)
    Path(args.out_json).write_text(
        json.dumps({"verdict": verdict, "attr": attr, "al": al}, ensure_ascii=False, indent=2),
        encoding="utf-8",
    )
    print("\nитог:", json.dumps(verdict, ensure_ascii=False, indent=2), flush=True)
    return 0


if __name__ == "__main__":
    sys.exit(main())
