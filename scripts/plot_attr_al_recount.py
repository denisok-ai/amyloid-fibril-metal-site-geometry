#!/usr/bin/env python
"""Рисунок R13: различие ATTR и AL тремя правилами счёта и мерой, свободной от правила.

Главная панель — доля протомеров записи, несущих сайт: она не зависит от того, по какой
цепи считать, потому что нормирована на число цепей. Ниже — три плотности, по которым
видно, что абсолютные значения между правилами несравнимы (у них разные знаменатели), а
сравнение групп внутри одного правила устойчиво.

Запуск:

    python scripts/plot_attr_al_recount.py --result /tmp/r13/result.json \
        --out-svg docs/research/2026-12-25-r13-attr-al-recount.svg
"""

from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path

W, H = 1000, 470
LEFT, TOP, ROW = 210, 140, 56
BAR_W = 420
BLUE = "#1f6feb"
LIGHT = "#9fb6d6"
RED = "#cf222e"
GREY = "#57606a"
ORDER = ["TTR", "AL", "APP", "B2M"]
TITLES = {
    "TTR": "ATTR (транстиретин)",
    "AL": "AL (лёгкие цепи)",
    "APP": "Aβ",
    "B2M": "β2-микроглобулин",
}


def esc(text: str) -> str:
    return text.replace("&", "&amp;").replace("<", "&lt;").replace(">", "&gt;")


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--result", required=True)
    ap.add_argument("--out-svg", required=True)
    args = ap.parse_args()

    data = json.loads(Path(args.result).read_text(encoding="utf-8"))
    s = data["summary"]
    groups = [g for g in ORDER if g in s]

    out: list[str] = [
        f'<svg xmlns="http://www.w3.org/2000/svg" width="{W}" height="{H}" '
        f'viewBox="0 0 {W} {H}" font-family="system-ui, sans-serif">',
        f'<rect width="{W}" height="{H}" fill="#ffffff"/>',
        '<text x="24" y="32" font-size="17" font-weight="600">'
        "Различие ATTR и AL устояло: доля протомеров, несущих кальциевый сайт</text>",
        '<text x="24" y="54" font-size="12.5" fill="#57606a">'
        "Мера не зависит от правила счёта — она нормирована на число цепей в записи. "
        "Тёмная полоса: медиана по всем записям группы.</text>",
        '<text x="24" y="72" font-size="12.5" fill="#57606a">'
        "Светлая: медиана только по записям, где сайт вообще есть. У AL даже там сайт "
        "несёт один протомер из шести — признак краевого артефакта.</text>",
        '<text x="24" y="90" font-size="12.5" fill="#57606a">'
        "Красным — группа, у которой при строгом счёте не осталось ни одного сайта: "
        "у β2-микроглобулина все восемь сайтов витка R9 были краевыми.</text>",
        f'<text x="24" y="118" font-size="12.5" fill="{GREY}" font-weight="600">'
        "Доля протомеров с сайтом</text>",
    ]

    for i, group in enumerate(groups):
        rec = s[group]
        y = TOP + i * ROW
        colour = RED if rec["strict_density"] == 0 else BLUE
        light = "#f0b4b4" if colour == RED else LIGHT
        out.append(
            f'<text x="{LEFT - 14}" y="{y + 16}" font-size="13" text-anchor="end" '
            f'font-weight="600">{esc(TITLES[group])}</text>'
        )
        out.append(
            f'<text x="{LEFT - 14}" y="{y + 32}" font-size="11" text-anchor="end" '
            f'fill="#8c959f">{rec["entries"]} записей</text>'
        )
        wide = BAR_W * rec["chain_share_median_with_site"]
        narrow = BAR_W * rec["chain_share_median"]
        out.append(
            f'<rect x="{LEFT}" y="{y + 2}" width="{wide:.1f}" height="24" fill="{light}" rx="3"/>'
        )
        out.append(
            f'<rect x="{LEFT}" y="{y + 2}" width="{narrow:.1f}" height="24" '
            f'fill="{colour}" rx="3"/>'
        )
        out.append(
            f'<text x="{LEFT + max(wide, narrow) + 12:.0f}" y="{y + 19}" font-size="12" '
            f'fill="#57606a">{rec["chain_share_median"] * 100:.0f} % · '
            f"{rec['chain_share_median_with_site'] * 100:.0f} % там, где сайт есть</text>"
        )

    base = TOP + ROW * len(groups) + 16
    out.append(
        f'<text x="24" y="{base}" font-size="12.5" fill="{GREY}" font-weight="600">'
        "Плотности на 100 остатков: внутри правила сравнивать можно, между правилами — нет "
        "(разные знаменатели)</text>"
    )
    cols = [
        ("мягкое (R9)", "soft_density"),
        ("строгое", "strict_density"),
        ("внутренние слои", "interior_density"),
    ]
    x0 = 210
    for j, (label, _) in enumerate(cols):
        out.append(
            f'<text x="{x0 + j * 180}" y="{base + 24}" font-size="12" fill="{GREY}" '
            f'text-anchor="middle">{esc(label)}</text>'
        )
    for i, group in enumerate(groups):
        y = base + 46 + i * 22
        out.append(
            f'<text x="{x0 - 110}" y="{y}" font-size="12" font-weight="600">{esc(group)}</text>'
        )
        for j, (_, key) in enumerate(cols):
            value = s[group][key]
            text = "—" if value is None else f"{value:.3f}"
            colour = RED if value == 0 else "#24292f"
            out.append(
                f'<text x="{x0 + j * 180}" y="{y}" font-size="12" fill="{colour}" '
                f'text-anchor="middle">{text}</text>'
            )
    out.append("</svg>")
    Path(args.out_svg).write_text("\n".join(out), encoding="utf-8")
    print(f"готово: {args.out_svg} ({len(out)} элементов)")
    return 0


if __name__ == "__main__":
    sys.exit(main())
