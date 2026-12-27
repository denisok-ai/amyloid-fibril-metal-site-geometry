#!/usr/bin/env python
"""R29: нулевая модель — перестановочный тест при сохранённой укладке и составе.

Главное возражение рецензии: «укладка определяет наличие сайта» формально неотличимо от
«укладка определяет частоту ложных срабатываний критерия», пока нет нулевой модели.

Здесь она строится так: остов и доступность каждой позиции сохраняются, число кислотных
остатков в цепи сохраняется, а ИХ РАСПОЛОЖЕНИЕ перемешивается. Если доля перестановок,
дающих сайт, близка к единице, то наличие сайта объясняется укладкой и составом, а не
расположением.

Перестановка меток не создаёт боковых цепей, поэтому мерка переносится на CB-CB, а порог
калибруется по совпадению решений с исходным критерием O-O (контроль П1 предрегистрации).

Предрегистрация: `docs/research/2026-12-27-r29-prereg-null-model.md`.

Запуск:

    python scripts/null_model_permutation.py --work-dir /root/r29work \\
        --out-json /root/r29.json --permutations 1000
"""

from __future__ import annotations

import argparse
import importlib.util
import json
import random
import statistics
import sys
from pathlib import Path

SCRIPT_DIR = Path(__file__).resolve().parent

EXPOSED = 0.25
CA_NEW = 4.0
CARBOXYL = {"ASP": ("OD1", "OD2"), "GLU": ("OE1", "OE2")}
# Белки, по которым считаем: тау отдельно (укладки), ATTR и AL для вывода 4
TAU = "P10636"
TTR = "P02766"
AL_ENTRIES = ["9ELS", "9V91", "9X45", "8R47", "9EME", "7NSL", "6Z1I", "6Z1O", "6IC3"]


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


def chain_positions(r8, pack: dict[int, object]) -> list[dict]:
    """Позиции цепи, годные как кандидаты: есть CB и измерена доступность."""
    out = []
    for num, res in sorted(pack.items()):
        if "CB" not in res:  # глицин выбывает: боковой цепи нет
            continue
        name = res.get_resname().upper()
        out.append(
            {
                "num": num,
                "name": name,
                "cb": res["CB"].get_coord(),
                "exposed": rel_sasa(r8, res) >= EXPOSED,
                "is_acid": name in CARBOXYL,
                "res": res,
            }
        )
    return out


def min_cb_gap(positions: list[dict], labels: list[bool]) -> float | None:
    """Минимальное CB-CB между помеченными и доступными позициями."""
    import numpy as np

    picked = [p for p, lab in zip(positions, labels, strict=True) if lab and p["exposed"]]
    if len(picked) < 2:
        return None
    best = None
    for i, a in enumerate(picked):
        for b in picked[i + 1 :]:
            d = float(np.linalg.norm(a["cb"] - b["cb"]))
            if best is None or d < best:
                best = d
    return best


def min_oo_gap(positions: list[dict]) -> float | None:
    """Исходная мерка: минимальное O-O между доступными кислотными остатками."""
    import numpy as np

    acid = [p for p in positions if p["is_acid"] and p["exposed"]]
    if len(acid) < 2:
        return None
    best = None
    for i, a in enumerate(acid):
        for b in acid[i + 1 :]:
            xs = [a["res"][x].get_coord() for x in CARBOXYL[a["name"]] if x in a["res"]]
            ys = [b["res"][y].get_coord() for y in CARBOXYL[b["name"]] if y in b["res"]]
            if not xs or not ys:
                continue
            d = min(float(np.linalg.norm(x - y)) for x in xs for y in ys)
            if best is None or d < best:
                best = d
    return best


def permutation_share(positions: list[dict], d_star: float, n_perm: int, rng) -> float:
    """Доля перестановок, дающих сайт при сохранённом числе кислот и укладке."""
    n_acid = sum(1 for p in positions if p["is_acid"])
    if n_acid < 2:
        return 0.0
    idx = list(range(len(positions)))
    hits = 0
    for _ in range(n_perm):
        chosen = set(rng.sample(idx, n_acid))
        labels = [i in chosen for i in idx]
        gap = min_cb_gap(positions, labels)
        if gap is not None and gap <= d_star:
            hits += 1
    return hits / n_perm


def main() -> int:
    from Bio.PDB.SASA import ShrakeRupley

    ap = argparse.ArgumentParser()
    ap.add_argument("--work-dir", required=True)
    ap.add_argument("--out-json", required=True)
    ap.add_argument("--permutations", type=int, default=1000)
    ap.add_argument("--seed", type=int, default=20261227)
    args = ap.parse_args()

    r8 = load_module("r8", "measure_fibril_metal_sites.py")
    mct = load_module("mct", "measure_core_termini.py")
    fold_mod = load_module("fold", "assign_tau_fold.py")
    title_mod = load_module("title", "assign_abeta_fold_type.py")
    rng = random.Random(args.seed)
    work = Path(args.work_dir)
    work.mkdir(parents=True, exist_ok=True)

    plan = [(TAU, pid, "тау") for pid in r8.rcsb_em_entries(TAU)]
    plan += [(TTR, pid, "ATTR") for pid in r8.rcsb_em_entries(TTR)]
    plan += [("AL", pid, "AL") for pid in AL_ENTRIES]
    print(f"записей в плане: {len(plan)}", flush=True)

    # Шаг 1: собрать пары для калибровки замены O-O -> CB-CB
    calib: list[tuple[float, float]] = []
    chains_data = []
    for n, (_acc, pdb_id, group) in enumerate(plan, 1):
        try:
            cif = Path("/root/r25work/cif") / f"{pdb_id}.cif"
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
            fold = None
            if group == "тау":
                # Укладка берётся из ЗАГОЛОВКА депозиции, а не присваивается по СКО:
                # присвоение не имеет абсолютного потолка и принудительно относит новую
                # укладку к ближайшему из семи эталонов (находка рецензии). Метка автора
                # депозиции надёжнее, хотя и покрывает не все записи.
                try:
                    title = title_mod.fetch_title(pdb_id, work / "titles")
                    fold = fold_mod.published_label(title)
                except Exception:  # noqa: BLE001
                    fold = None
            for cid in interior:
                positions = chain_positions(r8, by_chain[cid])
                oo = min_oo_gap(positions)
                cb = min_cb_gap(positions, [p["is_acid"] for p in positions])
                if oo is not None and cb is not None:
                    calib.append((oo, cb))
                chains_data.append(
                    {
                        "entry_id": pdb_id,
                        "group": group,
                        "fold": fold if isinstance(fold, str) else None,
                        "chain": cid,
                        "oo": oo,
                        "cb": cb,
                        "n_acid": sum(1 for p in positions if p["is_acid"]),
                        "n_positions": len(positions),
                        "positions": positions,
                    }
                )
        except Exception as exc:  # noqa: BLE001
            print(f"  {pdb_id}: пропущена ({type(exc).__name__})", flush=True)
        if n % 50 == 0:
            print(f"  [{n}/{len(plan)}] цепей собрано {len(chains_data)}", flush=True)

    # Шаг 2: калибровка порога замены — максимум согласия решений
    best_d, best_agree = None, -1.0
    for step in range(30, 121):
        d = step / 10.0
        agree = sum(1 for oo, cb in calib if (oo <= CA_NEW) == (cb <= d)) / len(calib)
        if agree > best_agree:
            best_d, best_agree = d, agree
    print(f"\nзамена O-O -> CB-CB: порог {best_d} Å, согласие решений {best_agree:.3f}", flush=True)
    if best_agree < 0.8:
        print("ЗАСЛОН: согласие ниже 0,8 — нулевая модель негодна, виток остановлен", flush=True)
        Path(args.out_json).write_text(
            json.dumps(
                {"halted": True, "d_star": best_d, "agreement": round(best_agree, 3)},
                ensure_ascii=False,
                indent=2,
            ),
            encoding="utf-8",
        )
        return 0

    # Шаг 3: перестановочный тест
    print("перестановочный тест...", flush=True)
    for n, row in enumerate(chains_data, 1):
        row["observed_site"] = row["oo"] is not None and row["oo"] <= CA_NEW
        row["null_share"] = permutation_share(row["positions"], best_d, args.permutations, rng)
        del row["positions"]
        if n % 200 == 0:
            print(f"  [{n}/{len(chains_data)}]", flush=True)

    def digest(rows: list[dict]) -> dict:
        if not rows:
            return {"chains": 0}
        return {
            "chains": len(rows),
            "observed_share": round(sum(1 for r in rows if r["observed_site"]) / len(rows), 3),
            "null_share_median": round(statistics.median([r["null_share"] for r in rows]), 3),
            "null_share_mean": round(statistics.fmean([r["null_share"] for r in rows]), 3),
            "median_n_acid": statistics.median([r["n_acid"] for r in rows]),
        }

    by_group = {
        g: digest([r for r in chains_data if r["group"] == g]) for g in ("тау", "ATTR", "AL")
    }
    folds = sorted({r["fold"] for r in chains_data if r["fold"]})
    by_fold = {f: digest([r for r in chains_data if r["fold"] == f]) for f in folds}

    summary = {
        "d_star": best_d,
        "substitution_agreement": round(best_agree, 3),
        "permutations": args.permutations,
        "chains_total": len(chains_data),
        "by_group": by_group,
        "by_fold": by_fold,
        "corpus": digest(chains_data),
    }
    Path(args.out_json).write_text(
        json.dumps({"summary": summary, "chains": chains_data}, ensure_ascii=False, indent=2),
        encoding="utf-8",
    )
    print("\nитог:", json.dumps(summary, ensure_ascii=False, indent=2), flush=True)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
