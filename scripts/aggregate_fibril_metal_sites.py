#!/usr/bin/env python
"""R8: сводка по замеру металл-сайтов на поверхности фибрилл.

Читает `result.json` от `measure_fibril_metal_sites.py` и отвечает на предсказания
предрегистрации П1–П4 и П6 числами, а не словами. Каждый ответ печатается вместе с тем,
на скольких НЕЗАВИСИМЫХ записях он держится: сайт, найденный в одной записи, и сайт,
найденный в шести, — разные утверждения.

Запуск:

    python scripts/aggregate_fibril_metal_sites.py --result /tmp/r8/result.json \
        --out-md /tmp/r8/summary.md
"""

from __future__ import annotations

import argparse
import json
import sys
from collections import defaultdict
from pathlib import Path

EXPOSED_CUTOFF = 0.25


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--result", required=True)
    ap.add_argument("--out-md", required=True)
    args = ap.parse_args()

    data = json.loads(Path(args.result).read_text(encoding="utf-8"))
    proteins = data["proteins"]

    lines: list[str] = ["# R8 — сводка замера", ""]
    em_total = fibrils_total = 0
    measured = skipped = 0
    with_resolved_his = 0
    his_exposed_all = his_total_all = 0
    his_with_partner = 0
    pair_support: dict[str, dict[str, set[str]]] = defaultdict(lambda: defaultdict(set))
    hh_proteins: dict[str, set[str]] = defaultdict(set)
    mixed_proteins: dict[str, set[str]] = defaultdict(set)

    rows: list[tuple] = []
    for prot in proteins:
        gene = prot.get("gene") or prot["accession"]
        structures = prot.get("structures", [])
        em = len(structures)
        fib = [s for s in structures if s.get("is_fibril")]
        em_total += em
        fibrils_total += len(fib)
        p_his_total = p_his_exposed = p_with_partner = 0
        p_measured = p_skipped = 0
        for st in fib:
            if st.get("skipped") or st.get("error"):
                p_skipped += 1
                continue
            p_measured += 1
            p_his_total += st.get("his_total", 0)
            p_his_exposed += st.get("his_exposed", 0)
            p_with_partner += st.get("his_with_partner", 0)
            for pair in st.get("pairs", []):
                key = f"{pair['his']}+{pair['partner']}{pair['partner_resname'][:1]}"
                pair_support[gene][key].add(st["pdb_id"])
                if pair["partner_resname"] == "HIS":
                    hh_proteins[gene].add(st["pdb_id"])
                else:
                    mixed_proteins[gene].add(st["pdb_id"])
        measured += p_measured
        skipped += p_skipped
        his_total_all += p_his_total
        his_exposed_all += p_his_exposed
        his_with_partner += p_with_partner
        if p_his_total:
            with_resolved_his += 1
        rows.append(
            (
                gene,
                prot["accession"],
                em,
                len(fib),
                p_measured,
                p_his_total,
                p_his_exposed,
                p_with_partner,
            )
        )

    lines += [
        "## Выборка",
        "",
        f"* криоЭМ-записей всего: **{em_total}**",
        f"* из них прошли геометрический критерий фибриллы: **{fibrils_total}** "
        f"({fibrils_total / em_total:.1%})"
        if em_total
        else "",
        f"* измерено фибрилл: **{measured}**, пропущено по размеру или сопоставлению: {skipped}",
        f"* белков с хотя бы одной фибриллой с разрешёнными гистидинами: **{with_resolved_his}**",
        "",
        "## Таблица по белкам",
        "",
        "| Ген | Accession | криоЭМ | фибрилл | измерено | His всего | His доступны "
        "| His с партнёром |",
        "|---|---|---|---|---|---|---|---|",
    ]
    for row in sorted(rows, key=lambda r: (-r[3], r[0])):
        lines.append("| " + " | ".join(str(x) for x in row) + " |")

    lines += ["", "## Ответы на предсказания", ""]
    if em_total:
        lines.append(
            "* **П1** (доля фибрилл среди криоЭМ, ожидалось 35–75 %): "
            f"**{fibrils_total / em_total:.1%}**"
        )
    lines.append(f"* **П2** (белков с разрешёнными His, ожидалось 8–16): **{with_resolved_his}**")
    hh = {g: s for g, s in hh_proteins.items() if s}
    lines.append(
        f"* **П3** (белков с доступной парой His+His из разных позиций, ожидалось ≤2): "
        f"**{len(hh)}** — "
        + (", ".join(f"{g} ({len(s)} записей)" for g, s in sorted(hh.items())) or "нет")
    )
    mixed = {g: s for g, s in mixed_proteins.items() if s}
    lines.append(
        f"* **П4** (белков со смешанным сайтом His + Asp/Glu/Cys/Met, ожидалось ≥4): "
        f"**{len(mixed)}** — "
        + (", ".join(f"{g} ({len(s)})" for g, s in sorted(mixed.items())) or "нет")
    )
    if his_exposed_all:
        lines.append(
            f"* **П6** (базовая частота: доля доступных His хоть с каким-то партнёром, "
            f"ожидалось 20–60 %): **{his_with_partner / his_exposed_all:.1%}** "
            f"({his_with_partner} из {his_exposed_all})"
        )
    if his_total_all:
        lines.append(
            f"* справочно: доступных гистидинов {his_exposed_all} из {his_total_all} "
            f"({his_exposed_all / his_total_all:.1%}) при пороге {EXPOSED_CUTOFF}"
        )

    lines += ["", "## Найденные сайты (позиции UniProt, поддержка в независимых записях)", ""]
    for gene in sorted(pair_support):
        items = sorted(pair_support[gene].items(), key=lambda kv: (-len(kv[1]), kv[0]))
        shown = ", ".join(f"`{k}` ×{len(v)}" for k, v in items[:12])
        lines.append(f"* **{gene}**: {shown}")

    text = "\n".join(line for line in lines if line is not None)
    Path(args.out_md).write_text(text + "\n", encoding="utf-8")
    print(text)
    return 0


if __name__ == "__main__":
    sys.exit(main())
