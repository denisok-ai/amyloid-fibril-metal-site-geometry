#!/usr/bin/env python
"""Рисунок R9: плотность кальциевых сайтов-кандидатов на поверхности фибрилл.

Главная величина — сайтов на 100 разрешённых остатков: цепи фибрилл разной длины, и без
нормировки сравнивать ATTR с AL нельзя. Для каждой группы показаны две полосы: сайты
доступные (основная мерка) и все найденные по расстоянию (фильтр доступности снят).

Без внешних зависимостей: SVG собирается строками.

Запуск:

    python scripts/plot_calcium_site_density.py --result /tmp/r9/result.json \
        --out-svg docs/research/2026-12-25-r9-calcium-site-density.svg
"""

from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path

ROW = 30
LEFT, RIGHT, TOP, BOTTOM = 150, 150, 104, 66
MAIN = "#1f6feb"
ALL = "#9fb6d6"
HILITE = "#cf222e"


def esc(text: str) -> str:
    return text.replace("&", "&amp;").replace("<", "&lt;").replace(">", "&gt;")


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--result", required=True)
    ap.add_argument("--out-svg", required=True)
    ap.add_argument("--min-fibrils", type=int, default=1)
    args = ap.parse_args()

    data = json.loads(Path(args.result).read_text(encoding="utf-8"))
    groups = [
        (gene, rec)
        for gene, rec in data["groups"].items()
        if rec["fibrils"] >= args.min_fibrils and rec["resolved"]
    ]
    if not groups:
        print("нет групп для рисунка", file=sys.stderr)
        return 1
    groups.sort(key=lambda kv: -kv[1]["density_per_100_residues"])

    width = 1000
    height = TOP + ROW * len(groups) + BOTTOM
    plot_w = width - LEFT - RIGHT
    top_value = max(rec["density_all_per_100_residues"] for _, rec in groups) * 1.1 or 1.0

    def x_of(value: float) -> float:
        return LEFT + value / top_value * plot_w

    out: list[str] = [
        f'<svg xmlns="http://www.w3.org/2000/svg" width="{width}" height="{height}" '
        f'viewBox="0 0 {width} {height}" font-family="system-ui, sans-serif">',
        f'<rect width="{width}" height="{height}" fill="#ffffff"/>',
        '<text x="24" y="30" font-size="17" font-weight="600">'
        "Кальциевые сайты-кандидаты на поверхности фибрилл: плотность на 100 остатков"
        "</text>",
        '<text x="24" y="52" font-size="12.5" fill="#57606a">'
        "Пара Asp/Glu, карбоксилатные кислороды ближе 6 Å. Тёмная полоса — оба остатка "
        "доступны (основная мерка), светлая — фильтр доступности снят.</text>",
        '<text x="24" y="70" font-size="12.5" fill="#57606a">'
        "Нормировка обязательна: цепь ATTR около 110 остатков, цепь Aβ около 40.</text>",
        '<text x="24" y="88" font-size="12.5" fill="#57606a">'
        "Красным — группы, которые сравнивает гипотеза о костных трейсерах: ATTR против "
        "AL (PMID 39046441).</text>",
    ]

    for i, (gene, rec) in enumerate(groups):
        y = TOP + i * ROW
        accent = HILITE if gene in ("TTR", "AL") else "#24292f"
        out.append(
            f'<text x="{LEFT - 12}" y="{y + 19:.0f}" font-size="12.5" text-anchor="end" '
            f'fill="{accent}" font-weight="{600 if accent == HILITE else 400}">'
            f"{esc(gene)}</text>"
        )
        out.append(
            f'<rect x="{LEFT}" y="{y + 4:.0f}" '
            f'width="{x_of(rec["density_all_per_100_residues"]) - LEFT:.1f}" height="20" '
            f'fill="{ALL}" rx="3"/>'
        )
        out.append(
            f'<rect x="{LEFT}" y="{y + 4:.0f}" '
            f'width="{x_of(rec["density_per_100_residues"]) - LEFT:.1f}" height="20" '
            f'fill="{MAIN}" rx="3"/>'
        )
        out.append(
            f'<text x="{width - RIGHT + 10}" y="{y + 19:.0f}" font-size="11.5" '
            f'fill="#57606a">{rec["density_per_100_residues"]:.2f} / '
            f"{rec['density_all_per_100_residues']:.2f} · {rec['fibrils']} фибр.</text>"
        )

    for tick in range(0, int(top_value) + 1, max(1, int(top_value) // 6)):
        x = x_of(tick)
        out.append(
            f'<line x1="{x:.1f}" y1="{TOP - 6}" x2="{x:.1f}" y2="{height - BOTTOM + 4}" '
            'stroke="#eaeef2"/>'
        )
        out.append(
            f'<text x="{x:.1f}" y="{height - BOTTOM + 20}" font-size="11" fill="#57606a" '
            f'text-anchor="middle">{tick}</text>'
        )
    out.append(
        f'<text x="{LEFT + plot_w / 2:.0f}" y="{height - BOTTOM + 40}" font-size="12" '
        f'fill="#57606a" text-anchor="middle">сайтов на 100 разрешённых остатков</text>'
    )
    out.append("</svg>")

    Path(args.out_svg).write_text("\n".join(out), encoding="utf-8")
    print(f"готово: {args.out_svg} ({len(out)} элементов, групп {len(groups)})")
    return 0


if __name__ == "__main__":
    sys.exit(main())
