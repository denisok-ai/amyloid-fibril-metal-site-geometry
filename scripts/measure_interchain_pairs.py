#!/usr/bin/env python
"""R30: межцепочечная мерка кислотных пар и проверка краевого эффекта по слоям.

Второй круг рецензии нашёл, что «ноль доступных кальциевых пар у пяти укладок тау» —
артефакт поиска ТОЛЬКО ВНУТРИ ОДНОЙ ЦЕПИ. Здесь та же мерка (карбоксилатные O-O <= 4,0 Å,
тот же порог, что в прежних витках) считается между остатками РАЗНЫХ цепей, а заодно
проверяется, не сидят ли внутрицепочечные находки на предпоследних слоях стопки.

Единица наблюдения объявлена заранее — ДЕПОЗИЦИЯ, а не цепь: цепи внутри записи связаны
наложенной винтовой симметрией и наблюдениями не являются.

Нулевой модели здесь нет намеренно: суррогат CB-CB признан негодным. Поэтому никаких
утверждений вида «чаще/реже случая» этот скрипт не делает — он только описывает структуры.

Предрегистрация: `docs/research/2026-12-27-r30-prereg-interchain.md`.

Запуск:

    python scripts/measure_interchain_pairs.py --work-dir /root/r30work --out-json /root/r30.json
"""

from __future__ import annotations

import argparse
import importlib.util
import itertools
import json
import math
import re
import statistics
import sys
from collections import defaultdict
from pathlib import Path

SCRIPT_DIR = Path(__file__).resolve().parent

EXPOSED = 0.25
CA_CUT = 4.0
CARBOXYL = {"ASP": ("OD1", "OD2"), "GLU": ("OE1", "OE2")}
TAU = "P10636"
TTR = "P02766"
AL_ENTRIES = ["9ELS", "9V91", "9X45", "8R47", "9EME", "7NSL", "6Z1I", "6Z1O", "6IC3"]

# Прежние шаблоны не содержали слова «alzheimer» и теряли 871 цепь из 1453 (находка рецензии).
LABEL_PATTERNS = [
    ("alzheimer", r"paired helical|\bPHF\b|straight filament|\bSF\b|alzheimer"),
    ("cte", r"chronic traumatic|\bCTE\b"),
    ("pick", r"pick'?s? disease|\bPiD\b|pick filament"),
    ("cbd", r"corticobasal|\bCBD\b"),
    ("psp", r"progressive supranuclear|\bPSP\b"),
    ("agd", r"argyrophilic|\bAGD\b"),
    ("ggt", r"globular glial|\bGGT\b"),
]


def load_module(name: str, filename: str):
    spec = importlib.util.spec_from_file_location(name, SCRIPT_DIR / filename)
    mod = importlib.util.module_from_spec(spec)
    sys.modules[name] = mod
    spec.loader.exec_module(mod)
    return mod


def published_label(title: str) -> str | None:
    hits = {name for name, pat in LABEL_PATTERNS if re.search(pat, title, re.I)}
    return hits.pop() if len(hits) == 1 else None


def wilson(k: int, n: int) -> tuple[float, float]:
    """Доверительный интервал Уилсона, 95 %. Единица наблюдения — запись."""
    if n == 0:
        return (0.0, 0.0)
    z, p = 1.96, k / n
    d = 1 + z * z / n
    c = p + z * z / (2 * n)
    half = z * math.sqrt(p * (1 - p) / n + z * z / (4 * n * n))
    return (max(0.0, (c - half) / d), min(1.0, (c + half) / d))


def layer_order(model, chain_ids: list[str]) -> dict[str, int]:
    """Индекс слоя: проекция центра масс цепи на главную ось стопки (SVD), затем сортировка."""
    import numpy as np

    cents = {}
    for cid in chain_ids:
        pts = [a.get_coord() for a in model[cid].get_atoms()]
        if pts:
            cents[cid] = np.mean(pts, axis=0)
    if len(cents) < 2:
        return {cid: 0 for cid in cents}
    ids = list(cents)
    m = np.array([cents[c] for c in ids])
    axis = np.linalg.svd(m - m.mean(axis=0))[2][0]
    proj = {c: float((cents[c] - m.mean(axis=0)) @ axis) for c in ids}
    return {c: i for i, c in enumerate(sorted(ids, key=lambda x: proj[x]))}


def acid_residues(r8, pack: dict[int, object]) -> list[dict]:
    out = []
    for num, res in sorted(pack.items()):
        name = res.get_resname().upper()
        if name not in CARBOXYL:
            continue
        xs = [res[a].get_coord() for a in CARBOXYL[name] if a in res]
        if not xs:
            continue
        rel = res.sasa / r8.MAX_ASA[name] if hasattr(res, "sasa") else 0.0
        out.append({"num": num, "name": name, "oxy": xs, "exposed": rel >= EXPOSED})
    return out


def main() -> int:  # noqa: C901
    import numpy as np
    from Bio.PDB.SASA import ShrakeRupley

    ap = argparse.ArgumentParser()
    ap.add_argument("--work-dir", required=True)
    ap.add_argument("--out-json", required=True)
    args = ap.parse_args()

    r8 = load_module("r8", "measure_fibril_metal_sites.py")
    title_mod = load_module("title", "assign_abeta_fold_type.py")
    work = Path(args.work_dir)
    work.mkdir(parents=True, exist_ok=True)

    plan = [(pid, "тау") for pid in r8.rcsb_em_entries(TAU)]
    plan += [(pid, "ATTR") for pid in r8.rcsb_em_entries(TTR)]
    plan += [(pid, "AL") for pid in AL_ENTRIES]
    print(f"записей в плане: {len(plan)}", flush=True)

    records = []
    skipped = defaultdict(int)  # 25 записей в прошлый раз выпали бесследно — теперь считаем
    for n, (pdb_id, group) in enumerate(plan, 1):
        try:
            cif = Path("/root/r25work/cif") / f"{pdb_id}.cif"
            if not cif.exists():
                cif = r8.fetch_cif(pdb_id, work)
            model, _ = r8.load_model(cif)
            if model is None:
                skipped["модель не прочиталась"] += 1
                continue
            if not r8.classify_stack(model)["is_fibril"]:
                skipped["не фибрилла"] += 1
                continue
            ShrakeRupley().compute(model, level="R")
            by_chain = {}
            for chain in model:
                pack = {res.id[1]: res for res in chain if res.id[0] == " "}
                if len(pack) >= 10:
                    by_chain[chain.id] = pack
            if len(by_chain) < 2:
                skipped["меньше двух цепей"] += 1
                continue

            layers = layer_order(model, list(by_chain))
            n_layers = len(layers)
            acids = {cid: acid_residues(r8, pack) for cid, pack in by_chain.items()}

            inter, inter_exposed, ladders = [], [], 0
            for c1, c2 in itertools.combinations(sorted(by_chain), 2):
                dl = abs(layers[c1] - layers[c2])
                for a, b in itertools.product(acids[c1], acids[c2]):
                    d = min(float(np.linalg.norm(x - y)) for x in a["oxy"] for y in b["oxy"])
                    if d > CA_CUT:
                        continue
                    rec = {
                        "pos": sorted([a["num"], b["num"]]),
                        "d": round(d, 2),
                        "dl": dl,
                        "ladder": a["num"] == b["num"],
                        "both_exposed": bool(a["exposed"] and b["exposed"]),
                    }
                    inter.append(rec)
                    if rec["ladder"]:
                        ladders += 1
                    if rec["both_exposed"]:
                        inter_exposed.append(rec)

            # Внутрицепочечные находки — с индексом слоя, для проверки краевого эффекта (П4)
            intra_hits = []
            for cid, lst in acids.items():
                for a, b in itertools.combinations(lst, 2):
                    if not (a["exposed"] and b["exposed"]):
                        continue
                    d = min(float(np.linalg.norm(x - y)) for x in a["oxy"] for y in b["oxy"])
                    if d <= CA_CUT:
                        intra_hits.append(
                            {
                                "chain": cid,
                                "layer": layers[cid],
                                "edge": layers[cid] in (0, n_layers - 1),
                                "pos": sorted([a["num"], b["num"]]),
                                "d": round(d, 2),
                            }
                        )

            title = ""
            fold = None
            if group == "тау":
                try:
                    title = title_mod.fetch_title(pdb_id, work / "titles")
                    fold = published_label(title)
                except Exception:  # noqa: BLE001
                    skipped["заголовок не прочитался"] += 1

            records.append(
                {
                    "entry_id": pdb_id,
                    "group": group,
                    "fold": fold,
                    "chains": len(by_chain),
                    "layers": n_layers,
                    "edge_chains": sum(1 for v in layers.values() if v in (0, n_layers - 1)),
                    "inter_pairs": len(inter),
                    "inter_pairs_exposed": len(inter_exposed),
                    "inter_ladders": ladders,
                    "inter_positions": sorted({p for r in inter for p in r["pos"]}),
                    "inter_positions_exposed": sorted({p for r in inter_exposed for p in r["pos"]}),
                    "inter_min_d": min((r["d"] for r in inter), default=None),
                    "intra_hits": len(intra_hits),
                    "intra_hits_edge": sum(1 for h in intra_hits if h["edge"]),
                    "intra_positions": sorted({p for h in intra_hits for p in h["pos"]}),
                    "intra_layers": [h["layer"] for h in intra_hits],
                }
            )
        except Exception as exc:  # noqa: BLE001
            skipped[f"исключение {type(exc).__name__}"] += 1
            print(f"  {pdb_id}: пропущена ({type(exc).__name__}: {exc})", flush=True)
        if n % 50 == 0:
            print(f"  [{n}/{len(plan)}] записей собрано {len(records)}", flush=True)

    def digest(sel: list[dict], label: str) -> dict:
        if not sel:
            return {"label": label, "records": 0}
        k_inter = sum(1 for r in sel if r["inter_pairs"] > 0)
        k_inter_e = sum(1 for r in sel if r["inter_pairs_exposed"] > 0)
        k_intra = sum(1 for r in sel if r["intra_hits"] > 0)
        lo, hi = wilson(k_inter_e, len(sel))
        lo2, hi2 = wilson(k_intra, len(sel))
        all_pairs = sum(r["inter_pairs"] for r in sel)
        return {
            "label": label,
            "records": len(sel),
            "chains": sum(r["chains"] for r in sel),
            "share_inter_any": round(k_inter / len(sel), 3),
            "share_inter_exposed": round(k_inter_e / len(sel), 3),
            "ci_inter_exposed": [round(lo, 3), round(hi, 3)],
            "share_intra": round(k_intra / len(sel), 3),
            "ci_intra": [round(lo2, 3), round(hi2, 3)],
            "median_inter_pairs": statistics.median([r["inter_pairs"] for r in sel]),
            "ladder_share": round(sum(r["inter_ladders"] for r in sel) / all_pairs, 3)
            if all_pairs
            else None,
            "distinct_inter_positions": sorted({p for r in sel for p in r["inter_positions"]}),
            "distinct_intra_positions": sorted({p for r in sel for p in r["intra_positions"]}),
            "min_inter_d": min((r["inter_min_d"] for r in sel if r["inter_min_d"]), default=None),
        }

    folds = sorted({r["fold"] for r in records if r["fold"]})
    summary = {
        "by_fold": [digest([r for r in records if r["fold"] == f], f) for f in folds],
        "by_group": [
            digest([r for r in records if r["group"] == g], g) for g in ("тау", "ATTR", "AL")
        ],
        "corpus": digest(records, "КОРПУС"),
        "skipped": dict(skipped),
        "plan": len(plan),
    }

    # П4: краевой эффект. Доля внутрицепочечных попаданий на крайних слоях против
    # доли крайних слоёв среди всех цепей — обе величины считаются по одним и тем же записям.
    with_intra = [r for r in records if r["intra_hits"] > 0]
    hits = sum(r["intra_hits"] for r in with_intra)
    hits_edge = sum(r["intra_hits_edge"] for r in with_intra)
    ch = sum(r["chains"] for r in with_intra)
    ch_edge = sum(r["edge_chains"] for r in with_intra)
    summary["edge_test"] = {
        "records_with_intra": len(with_intra),
        "intra_hits": hits,
        "intra_hits_on_edge": hits_edge,
        "share_hits_on_edge": round(hits_edge / hits, 3) if hits else None,
        "chains": ch,
        "edge_chains": ch_edge,
        "share_chains_on_edge": round(ch_edge / ch, 3) if ch else None,
    }
    # П5: сверка с заявленными 0,950 у альцгеймеровской укладки
    ad = [r for r in records if r["fold"] == "alzheimer"]
    summary["ad_check"] = {
        "records": len(ad),
        "share_intra": round(sum(1 for r in ad if r["intra_hits"] > 0) / len(ad), 3)
        if ad
        else None,
        "5O3L": next(
            (
                {"intra_hits": r["intra_hits"], "inter_pairs": r["inter_pairs"]}
                for r in records
                if r["entry_id"] == "5O3L"
            ),
            None,
        ),
    }

    Path(args.out_json).write_text(
        json.dumps({"summary": summary, "records": records}, ensure_ascii=False, indent=2),
        encoding="utf-8",
    )
    print("\nитог:", json.dumps(summary, ensure_ascii=False, indent=2), flush=True)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
