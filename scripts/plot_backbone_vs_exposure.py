#!/usr/bin/env python
"""Рисунок R11: остов не меняется, меняется доступность.

Слева — `CA–CA` между позициями 693 и 694 по записям (ось нарочно узкая, 3,6–4,0 Å:
на широкой оси различий не видно, потому что их нет). Справа — доля записей, где хотя бы
одна из двух позиций выставлена наружу.

Запуск:

    python scripts/plot_backbone_vs_exposure.py --result /tmp/r11/result.json \
        --out-svg docs/research/2026-12-25-r11-backbone-exposure.svg
"""

from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path

W, H = 1000, 380
LEFT, TOP, ROW = 230, 118, 52
AX_X, AX_W = 250, 350
BAR_X, BAR_W = 680, 200
BLUE = "#1f6feb"
RED = "#cf222e"
GREY = "#8c959f"

ORDER = ["дикий тип", "мутант-сосед", "D-Asp23", "мутант сайта"]
NOTE = {
    "дикий тип": "Glu22 + Asp23 на месте",
    "мутант-сосед": "A21G, пара цела",
    "D-Asp23": "возрастная изомеризация",
    "мутант сайта": "E22Q, E22G, D23N",
}


def esc(text: str) -> str:
    return text.replace("&", "&amp;").replace("<", "&lt;").replace(">", "&gt;")


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--result", required=True)
    ap.add_argument("--out-svg", required=True)
    args = ap.parse_args()

    data = json.loads(Path(args.result).read_text(encoding="utf-8"))
    entries = [e for e in data["entries"] if "group" in e]
    lo, hi = 3.6, 4.0

    def x_of(value: float) -> float:
        return AX_X + (value - lo) / (hi - lo) * AX_W

    out: list[str] = [
        f'<svg xmlns="http://www.w3.org/2000/svg" width="{W}" height="{H}" '
        f'viewBox="0 0 {W} {H}" font-family="system-ui, sans-serif">',
        f'<rect width="{W}" height="{H}" fill="#ffffff"/>',
        '<text x="24" y="30" font-size="17" font-weight="600">'
        "Остов Aβ не меняется — меняется то, наружу ли смотрят остатки</text>",
        '<text x="24" y="52" font-size="12.5" fill="#57606a">'
        "Слева: CA–CA между позициями 693 и 694, по точке на запись. Ось нарочно узкая "
        "(3,6–4,0 Å) — на широкой различий не видно, потому что их нет.</text>",
        '<text x="24" y="70" font-size="12.5" fill="#57606a">'
        "Справа: доля записей, где хотя бы одна из двух позиций доступна "
        "(rel.SASA не ниже 0,25). Вот здесь группы и расходятся.</text>",
        '<text x="24" y="88" font-size="12.5" fill="#57606a">'
        "Мерка CA–CA работает и на глицине, у которого нет атома CB, — в отличие от "
        "мерки предыдущего витка.</text>",
    ]

    for i, group in enumerate(ORDER):
        items = [e for e in entries if e["group"] == group]
        if not items:
            continue
        y = TOP + i * ROW
        colour = RED if group == "мутант сайта" else BLUE
        out.append(
            f'<text x="{LEFT - 16}" y="{y + 15}" font-size="13" text-anchor="end" '
            f'font-weight="600">{esc(group)}</text>'
        )
        out.append(
            f'<text x="{LEFT - 16}" y="{y + 31}" font-size="11" text-anchor="end" '
            f'fill="{GREY}">{esc(NOTE[group])} · {len(items)} зап.</text>'
        )
        for e in items:
            if e["ca_ca"] is None:
                continue
            out.append(
                f'<circle cx="{x_of(e["ca_ca"]):.1f}" cy="{y + 14}" r="4.5" '
                f'fill="{BLUE}" fill-opacity="0.4"/>'
            )
        share = data["summary"][group]["exposed_any_share"] or 0.0
        out.append(
            f'<rect x="{BAR_X}" y="{y + 3}" width="{BAR_W}" height="22" fill="#eaeef2" rx="3"/>'
        )
        out.append(
            f'<rect x="{BAR_X}" y="{y + 3}" width="{BAR_W * share:.1f}" height="22" '
            f'fill="{colour}" rx="3"/>'
        )
        out.append(
            f'<text x="{BAR_X + BAR_W + 10}" y="{y + 19}" font-size="12" fill="#57606a">'
            f"{share * 100:.0f} %</text>"
        )

    for tick in (3.6, 3.7, 3.8, 3.9, 4.0):
        out.append(
            f'<line x1="{x_of(tick):.1f}" y1="{TOP - 8}" x2="{x_of(tick):.1f}" '
            f'y2="{TOP + ROW * len(ORDER) - 16}" stroke="#eaeef2"/>'
        )
        out.append(
            f'<text x="{x_of(tick):.1f}" y="{TOP + ROW * len(ORDER) + 2}" font-size="11" '
            f'fill="{GREY}" text-anchor="middle">{tick:.1f}</text>'
        )
    out.append(
        f'<text x="{AX_X + AX_W / 2:.0f}" y="{TOP + ROW * len(ORDER) + 22}" font-size="12" '
        f'fill="{GREY}" text-anchor="middle">CA–CA, Å</text>'
    )
    out.append(
        f'<text x="{BAR_X + BAR_W / 2:.0f}" y="{TOP + ROW * len(ORDER) + 22}" font-size="12" '
        f'fill="{GREY}" text-anchor="middle">доля записей с доступной позицией</text>'
    )
    out.append("</svg>")
    Path(args.out_svg).write_text("\n".join(out), encoding="utf-8")
    print(f"готово: {args.out_svg} ({len(out)} элементов)")
    return 0


if __name__ == "__main__":
    sys.exit(main())
