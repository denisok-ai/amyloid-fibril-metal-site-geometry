#!/usr/bin/env python
"""Сводка замера R7: из посчитанных SASA — три состояния, базовая частота и проверка предсказаний.

Вход — JSON от `measure_amyloid_metal_site_accessibility.py`. Выход — таблица для
отчёта и ответы на предрегистрированные предсказания П1–П4
(`docs/research/2026-12-25-r7-prereg-metal-site-accessibility.md`).

Правила, которые здесь закреплены, а не выбираются по ходу:

* порог `exposed` — 0,25 (из предрегистрации);
* пара считается доступной в структуре, если ОБА гистидина разрешены и у обоих
  максимум по цепям ≥ порога. Максимум, а не медиана: вопрос «может ли пептид
  добраться хотя бы до одного сайта в фибрилле», а в стопке протомеры неравноценны —
  торцевые открыты, средние закрыты;
* остаток, которого нет в координатах, идёт в `unresolved` и НИКОГДА не считается
  закрытым;
* строки с `context_ok=false` (сопоставление цепи сомнительно) исключаются и
  пересчитываются отдельной цифрой — молча их выбрасывать нельзя.
"""

from __future__ import annotations

import argparse
import json
import statistics as st
from pathlib import Path

CUTOFF = 0.25


def pair_state(entry: dict, pair: tuple[int, int]) -> tuple[str, float | None, float | None]:
    """Состояние пары в одной структуре: exposed / buried / unresolved."""
    best: dict[int, float] = {}
    for res in entry.get("his_residues", []):
        if not res.get("context_ok", True):
            continue
        if res["uniprot_pos"] in pair:
            pos = res["uniprot_pos"]
            best[pos] = max(best.get(pos, -1.0), res["rel_sasa_assembly"])
    if len(best) < 2:
        return "unresolved", best.get(pair[0]), best.get(pair[1])
    a, b = best[pair[0]], best[pair[1]]
    return ("exposed" if min(a, b) >= CUTOFF else "buried"), a, b


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--in-json", required=True, type=Path)
    ap.add_argument("--out-md", type=Path)
    args = ap.parse_args()

    data = json.loads(args.in_json.read_text(encoding="utf-8"))
    lines: list[str] = []
    pair_sasa: list[float] = []
    other_sasa: list[float] = []
    dropped_context = 0
    proteins_pair_exposed: list[str] = []
    proteins_with_pairs: list[str] = []
    rows: list[dict] = []

    for prot in data["proteins"]:
        pairs = [tuple(p) for p in prot["pairs"]]
        fib = prot["structures"]["fibril"]
        ctrl = prot["structures"]["control"]
        measured_fib = [e for e in fib["entries"] if "his_residues" in e]
        measured_ctrl = [e for e in ctrl["entries"] if "his_residues" in e]
        pair_positions = {p for pr in pairs for p in pr}

        for entry in measured_fib:
            for res in entry["his_residues"]:
                if not res.get("context_ok", True):
                    dropped_context += 1
                    continue
                (pair_sasa if res["uniprot_pos"] in pair_positions else other_sasa).append(
                    res["rel_sasa_assembly"]
                )

        if pairs:
            proteins_with_pairs.append(prot["gene"] or prot["accession"])

        per_pair = []
        for pair in pairs:
            states = [pair_state(e, pair) for e in measured_fib]
            states_ctrl = [pair_state(e, pair) for e in measured_ctrl]
            counts = {
                s: sum(1 for x, _, _ in states if x == s)
                for s in ("exposed", "buried", "unresolved")
            }
            counts_ctrl = {
                s: sum(1 for x, _, _ in states_ctrl if x == s)
                for s in ("exposed", "buried", "unresolved")
            }
            best = max(
                (
                    min(a, b)
                    for s, a, b in states
                    if s != "unresolved" and a is not None and b is not None
                ),
                default=None,
            )
            per_pair.append(
                {
                    "pair": list(pair),
                    "fibril": counts,
                    "control": counts_ctrl,
                    "best_min_rel_sasa": best,
                }
            )
            if counts["exposed"] > 0:
                name = prot["gene"] or prot["accession"]
                if name not in proteins_pair_exposed:
                    proteins_pair_exposed.append(name)

        rows.append(
            {
                "gene": prot["gene"] or prot["accession"],
                "accession": prot["accession"],
                "his": prot["his_count"],
                "pairs": per_pair,
                "fibril_total": fib["total_count"],
                "fibril_measured": len(measured_fib),
                "control_measured": len(measured_ctrl),
            }
        )

    lines.append(
        "| ген | accession | His | пары | фибрилл в PDB / измерено | состояние пары в фибриллах |"
    )
    lines.append("|---|---|---|---|---|---|")
    for row in rows:
        if row["pairs"]:
            state = "; ".join(
                f"{p['pair'][0]}/{p['pair'][1]}: exp {p['fibril']['exposed']}, "
                f"bur {p['fibril']['buried']}, unres {p['fibril']['unresolved']}"
                + (
                    f", best {p['best_min_rel_sasa']:.2f}"
                    if p["best_min_rel_sasa"] is not None
                    else ""
                )
                for p in row["pairs"]
            )
        else:
            state = "пар нет"
        lines.append(
            f"| {row['gene']} | {row['accession']} | {row['his']} | "
            f"{len(row['pairs'])} | {row['fibril_total']} / {row['fibril_measured']} | {state} |"
        )

    def med(xs: list[float]) -> float | None:
        return round(st.median(xs), 3) if xs else None

    summary = {
        "П1 белков с доступной парой в фибрилле": len(proteins_pair_exposed),
        "П1 кто именно": proteins_pair_exposed,
        "П4 белков с парой гистидинов": len(proteins_with_pairs),
        "П4 кто именно": proteins_with_pairs,
        "П3 медиана rel.SASA гистидинов из пар": med(pair_sasa),
        "П3 медиана rel.SASA прочих гистидинов": med(other_sasa),
        "П3 разница медиан": (
            None if not pair_sasa or not other_sasa else round(med(pair_sasa) - med(other_sasa), 3)
        ),
        "остатков в парах / прочих": [len(pair_sasa), len(other_sasa)],
        "доля доступных среди ВСЕХ гистидинов фибрилл (базовая частота)": (
            round(
                sum(1 for x in pair_sasa + other_sasa if x >= CUTOFF) / len(pair_sasa + other_sasa),
                3,
            )
            if pair_sasa or other_sasa
            else None
        ),
        "строк отброшено по context_ok": dropped_context,
    }

    text = (
        "\n".join(lines)
        + "\n\n```json\n"
        + json.dumps(summary, ensure_ascii=False, indent=1)
        + "\n```\n"
    )
    if args.out_md:
        args.out_md.write_text(text, encoding="utf-8")
    print(text)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
