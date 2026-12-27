#!/usr/bin/env python
"""R22: присвоение укладки фибриллам тау по опубликованным эталонам и сравнение внутри укладок.

R21 измерил 238 фибрилл тау, но все его числа групповые. Уроки R16/R17: пока записи не разобраны
по укладкам, доля «79,4 % фибрилл с цинковым сайтом» может быть средним по разным явлениям.

Номенклатура — структурная классификация таупатий (Shi et al., Nature 2021). Эталоны взяты из
самих депозиций и уже лежат в выборке.

ВАЖНАЯ ОГОВОРКА. Парный спиральный (PHF) и прямой (SF) филаменты — ОДНА укладка: они различаются
упаковкой протофиламентов, а не конформацией протомера. Мерка по одному протомеру их не различает
и не должна; при проверке совпадение с любой из форм считается совпадением. Подтипы Type I/II
внутри заболевания по той же причине не различаются. Именно на смешении таких меток провалился
контроль R16.

Предрегистрация: `docs/research/2026-12-26-r22-prereg-tau-folds.md`.

Запуск:

    python scripts/assign_tau_fold.py --work-dir /tmp/r21/work --r21 /tmp/r21/result.json \
        --titles /tmp/r22_titles.json --out-json /tmp/r22/result.json
"""

from __future__ import annotations

import argparse
import importlib.util
import json
import re
import statistics
import sys
from collections import Counter, defaultdict
from pathlib import Path

SCRIPT_DIR = Path(__file__).resolve().parent

REFERENCES = {
    "alzheimer": "5O3L",
    "cte": "6NWP",
    "pick": "6GX5",
    "cbd": "6TJO",
    "psp": "7P65",
    "agd": "7P6D",
    "ggt": "7P66",
}
# Эталоны in vitro (6QJH «змея», 6QJM «скрутка», 6QJP «зубец») в присвоение НЕ входят: их
# упорядоченные ядра вдвое короче мозговых (35–59 остатков против 73–115), и общее ядро всех
# десяти эталонов сжималось до 16 позиций. На таком ядре укладки не различить — это ровно тот
# промах, на котором провалился R16. Записи in vitro сравниваются отдельной группой, по метке в
# названии депозиции, без присвоения укладки.
INVITRO_PATTERN = r"heparin|in vitro|recombinant.*filament"
MARGIN_CONFIDENT = 1.0
CORE_COVERAGE = 0.90

# Метки в названиях депозиций. PHF и SF обе означают альцгеймеровскую укладку.
LABEL_PATTERNS = [
    ("alzheimer", r"paired helical filament|\bPHF\b|straight filament|\bSF\b"),
    ("cte", r"chronic traumatic|\bCTE\b"),
    ("pick", r"pick'?s? disease|\bPiD\b|pick filament"),
    ("cbd", r"corticobasal|\bCBD\b"),
    ("psp", r"progressive supranuclear|\bPSP\b"),
    ("agd", r"argyrophilic|\bAGD\b"),
    ("ggt", r"globular glial|\bGGT\b"),
]


def load_r8():
    spec = importlib.util.spec_from_file_location(
        "r8_helpers", SCRIPT_DIR / "measure_fibril_metal_sites.py"
    )
    m = importlib.util.module_from_spec(spec)
    sys.modules["r8_helpers"] = m
    spec.loader.exec_module(m)
    return m


def published_label(title: str) -> str | None:
    """Укладка, названная в самой депозиции; None — если не названа."""
    hits = {name for name, pat in LABEL_PATTERNS if re.search(pat, title, re.I)}
    # «Альцгеймеровская» + подтип другого заболевания означает, что метка неоднозначна
    return hits.pop() if len(hits) == 1 else None


def kabsch_rmsd(a, b) -> float:
    import numpy as np

    a = np.asarray(a, dtype=float)
    b = np.asarray(b, dtype=float)
    a = a - a.mean(axis=0)
    b = b - b.mean(axis=0)
    u, _, vt = np.linalg.svd(a.T @ b)
    d = np.sign(np.linalg.det(u @ vt))
    rot = u @ np.diag([1.0, 1.0, d]) @ vt
    diff = a @ rot - b
    return float(np.sqrt((diff**2).sum() / len(a)))


def protomer_backbone(model) -> dict[int, list] | None:
    """Остов самой полной цепи: позиция -> координаты N, CA, C."""
    best = None
    for chain in model:
        pack = {}
        for res in chain:
            if res.id[0] != " ":
                continue
            if all(a in res for a in ("N", "CA", "C")):
                pack[res.id[1]] = [res[a].get_coord() for a in ("N", "CA", "C")]
        if pack and (best is None or len(pack) > len(best)):
            best = pack
    return best


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--work-dir", required=True)
    ap.add_argument("--r21", required=True, help="результат R21 с мерками сайтов")
    ap.add_argument("--titles", required=True, help="названия депозиций")
    ap.add_argument("--out-json", required=True)
    args = ap.parse_args()

    r8 = load_r8()
    work = Path(args.work_dir)
    titles = json.loads(Path(args.titles).read_text(encoding="utf-8"))
    r21 = {
        r["entry_id"]: r for r in json.loads(Path(args.r21).read_text(encoding="utf-8"))["entries"]
    }
    print(f"фибрилл тау из R21: {len(r21)}", flush=True)

    def backbone(pdb_id):
        cif = work / "cif" / f"{pdb_id}.cif"
        if not cif.exists():
            cif = r8.fetch_cif(pdb_id, work)
        model, _ = r8.load_model(cif)
        return protomer_backbone(model) if model is not None else None

    # ── эталоны и общее ядро ────────────────────────────────────────────────
    refs = {}
    for fold, pdb_id in REFERENCES.items():
        bb = backbone(pdb_id)
        if bb is None:
            print(f"  эталон {pdb_id} ({fold}) не прочитан", flush=True)
            continue
        refs[fold] = bb
        print(f"  эталон {fold} = {pdb_id}: упорядочено {len(bb)} остатков", flush=True)

    core = set.intersection(*(set(bb) for bb in refs.values()))
    core = sorted(core)
    print(
        f"\nобщее ядро эталонов: {len(core)} позиций ({core[0]}–{core[-1]} с пропусками)",
        flush=True,
    )
    if len(core) < 20:
        print("ядро слишком мало для сравнения — замер остановлен", flush=True)
        return 1

    # ── присвоение ──────────────────────────────────────────────────────────
    rows = []
    skipped_coverage = 0
    for n, pdb_id in enumerate(sorted(r21), 1):
        try:
            bb = backbone(pdb_id)
            if bb is None:
                continue
            covered = [pos for pos in core if pos in bb]
            if len(covered) / len(core) < CORE_COVERAGE:
                skipped_coverage += 1
                continue
            pts = [c for pos in core if pos in bb for c in bb[pos]]
            dists = {}
            for fold in refs:
                ref_pts = [c for pos in core if pos in bb for c in refs[fold][pos]]
                dists[fold] = round(kabsch_rmsd(pts, ref_pts), 3)
            order = sorted(dists.items(), key=lambda kv: kv[1])
            best, second = order[0], order[1]
            margin = round(second[1] - best[1], 3)
            rows.append(
                {
                    "entry_id": pdb_id,
                    "assigned": best[0],
                    "rmsd": best[1],
                    "margin": margin,
                    "confident": margin >= MARGIN_CONFIDENT,
                    "label": published_label(titles.get(pdb_id, "")),
                    "distances": dists,
                }
            )
        except Exception as exc:  # noqa: BLE001
            print(f"  {pdb_id}: пропущена ({type(exc).__name__})", flush=True)
        if n % 25 == 0:
            print(f"  [{n}/{len(r21)}] присвоено {len(rows)}", flush=True)

    # ── контроль на опубликованных метках ───────────────────────────────────
    labelled = [r for r in rows if r["label"]]
    agree = [r for r in labelled if r["assigned"] == r["label"]]
    control = round(len(agree) / len(labelled), 3) if labelled else None
    print(
        f"\nконтроль: {len(agree)} из {len(labelled)} = "
        f"{control if control is None else f'{control * 100:.1f} %'}",
        flush=True,
    )
    mismatches = [
        {
            "entry_id": r["entry_id"],
            "label": r["label"],
            "assigned": r["assigned"],
            "margin": r["margin"],
        }
        for r in labelled
        if r["assigned"] != r["label"]
    ]

    # ── сравнение внутри укладок ────────────────────────────────────────────
    by_fold = defaultdict(list)
    for r in rows:
        if r["confident"]:
            by_fold[r["assigned"]].append(r["entry_id"])

    def fold_stats(entry_ids: list[str]) -> dict:
        items = [r21[e] for e in entry_ids if e in r21]
        if not items:
            return {}
        zn = [i["zn_new_protomer_share"] for i in items]
        ca = [i["ca_new_protomer_share"] for i in items]
        return {
            "entries": len(items),
            "zinc_share": round(sum(1 for i in items if i["zn_new_any"]) / len(items), 3),
            "calcium_share": round(sum(1 for i in items if i["ca_new_any"]) / len(items), 3),
            "zinc_protomer_median": round(statistics.median(zn), 3),
            "calcium_protomer_median": round(statistics.median(ca), 3),
            "lit_site_present": sum(1 for i in items if i["lit_site_present_chains"]),
            "lit_site_assembled": sum(1 for i in items if i["lit_site_assembled_chains"]),
        }

    per_fold = {fold: fold_stats(ids) for fold, ids in sorted(by_fold.items())}
    assigned_ids = {r["entry_id"] for r in rows}
    brain_ids = [e for ids in by_fold.values() for e in ids]
    invitro_ids = [e for e in r21 if re.search(INVITRO_PATTERN, titles.get(e, ""), re.I)]
    invitro_assigned = [e for e in invitro_ids if e in assigned_ids]

    summary = {
        "fibrils": len(r21),
        "assigned": len(rows),
        "skipped_low_coverage": skipped_coverage,
        "confident": sum(1 for r in rows if r["confident"]),
        "core_positions": len(core),
        "control_labelled": len(labelled),
        "control_agreement": control,
        "mismatches": mismatches,
        "per_fold": per_fold,
        "brain_assigned": fold_stats(brain_ids),
        "invitro_by_title": fold_stats(invitro_ids),
        "invitro_count": len(invitro_ids),
        "invitro_also_assigned_to_brain_fold": len(invitro_assigned),
    }

    Path(args.out_json).parent.mkdir(parents=True, exist_ok=True)
    Path(args.out_json).write_text(
        json.dumps({"summary": summary, "entries": rows}, ensure_ascii=False, indent=2),
        encoding="utf-8",
    )
    print("\nсводка:", json.dumps(summary, ensure_ascii=False, indent=2), flush=True)
    print(Counter(r["assigned"] for r in rows if r["confident"]), flush=True)
    return 0


if __name__ == "__main__":
    sys.exit(main())
