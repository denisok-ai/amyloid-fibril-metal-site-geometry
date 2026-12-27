#!/usr/bin/env python
"""Рисунок R12: исход сайта Aβ и то, как он зависит от правила счёта.

Верхняя полоса каждой группы — счёт «по лучшей цепи» (так считали витки R9–R11), нижняя —
«по большинству цепей». Разница между полосами и есть результат витка: краевые протомеры
короткой стопки торчат наружу и проходят порог доступности, которого внутри фибриллы нет.

Запуск:

    python scripts/plot_site_outcomes.py --result /tmp/r12/result.json \
        --out-svg docs/research/2026-12-25-r12-site-outcomes.svg
"""

from __future__ import annotations

import argparse
import json
import sys
from collections import Counter
from pathlib import Path

W = 1000
LEFT, TOP, GROUP_H, BAR_H = 250, 130, 78, 24
BAR_W = 520
COLOURS = {
    "сайт": "#1f6feb",
    "далеко": "#bf8700",
    "закрыто": "#cf222e",
    "карбоксилата нет": "#8c959f",
    "позиций нет в координатах": "#d0d7de",
    "нет данных": "#d0d7de",
}
ORDER = ["сайт", "далеко", "закрыто", "карбоксилата нет", "позиций нет в координатах", "нет данных"]
GROUPS = ["дикий тип", "D-Asp23", "мутант сайта", "мутант-сосед"]


def esc(text: str) -> str:
    return text.replace("&", "&amp;").replace("<", "&lt;").replace(">", "&gt;")


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--result", required=True)
    ap.add_argument("--out-svg", required=True)
    args = ap.parse_args()

    data = json.loads(Path(args.result).read_text(encoding="utf-8"))
    entries = [e for e in data["entries"] if "group" in e]
    groups = [g for g in GROUPS if any(e["group"] == g for e in entries)]
    height = TOP + GROUP_H * len(groups) + 96

    out: list[str] = [
        f'<svg xmlns="http://www.w3.org/2000/svg" width="{W}" height="{height}" '
        f'viewBox="0 0 {W} {height}" font-family="system-ui, sans-serif">',
        f'<rect width="{W}" height="{height}" fill="#ffffff"/>',
        '<text x="24" y="32" font-size="17" font-weight="600">'
        "Исход кальциевого сайта Aβ — и как он зависит от правила счёта</text>",
        '<text x="24" y="54" font-size="12.5" fill="#57606a">'
        "Верхняя полоса группы: «по лучшей цепи» — так считали витки R9–R11. Нижняя: «по "
        "большинству цепей» — типичный протомер.</text>",
        '<text x="24" y="72" font-size="12.5" fill="#57606a">'
        "Краевые протомеры короткой стопки торчат наружу и проходят порог доступности, "
        "которого внутри фибриллы нет. Отсюда вся разница.</text>",
        '<text x="24" y="90" font-size="12.5" fill="#57606a">'
        "«Закрыто» у дикого типа встречается и без всякой мутации — это и был вопрос "
        "витка.</text>",
    ]

    x = 24
    for name in ORDER:
        out.append(
            f'<rect x="{x}" y="{104}" width="12" height="12" fill="{COLOURS[name]}" rx="2"/>'
        )
        out.append(
            f'<text x="{x + 17}" y="{114}" font-size="11.5" fill="#57606a">{esc(name)}</text>'
        )
        x += 22 + len(name) * 7

    for i, group in enumerate(groups):
        items = [e for e in entries if e["group"] == group]
        y = TOP + i * GROUP_H
        out.append(
            f'<text x="{LEFT - 16}" y="{y + 20}" font-size="13" text-anchor="end" '
            f'font-weight="600">{esc(group)}</text>'
        )
        out.append(
            f'<text x="{LEFT - 16}" y="{y + 38}" font-size="11" text-anchor="end" '
            f'fill="#8c959f">{len(items)} записей</text>'
        )
        for row, key in enumerate(("outcome", "outcome_typical")):
            counts = Counter(e.get(key, e["outcome"]) for e in items)
            bar_y = y + row * (BAR_H + 6)
            cursor = LEFT
            for name in ORDER:
                n = counts.get(name, 0)
                if not n:
                    continue
                width = BAR_W * n / len(items)
                out.append(
                    f'<rect x="{cursor:.1f}" y="{bar_y}" width="{width:.1f}" height="{BAR_H}" '
                    f'fill="{COLOURS[name]}"/>'
                )
                if width > 26:
                    out.append(
                        f'<text x="{cursor + width / 2:.1f}" y="{bar_y + 17}" font-size="12" '
                        f'fill="#ffffff" text-anchor="middle" font-weight="600">{n}</text>'
                    )
                cursor += width
            label = "по лучшей цепи" if row == 0 else "по большинству цепей"
            out.append(
                f'<text x="{LEFT + BAR_W + 12}" y="{bar_y + 17}" font-size="11.5" '
                f'fill="#57606a">{label}</text>'
            )
    out.append("</svg>")
    Path(args.out_svg).write_text("\n".join(out), encoding="utf-8")
    print(f"готово: {args.out_svg} ({len(out)} элементов)")
    return 0


if __name__ == "__main__":
    sys.exit(main())
