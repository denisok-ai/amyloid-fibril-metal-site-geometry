#!/usr/bin/env python
"""Рисунок R10: что происходит с сайтом `Glu22 + Asp23` Aβ при изменениях этих позиций.

Слева — доля записей, где сайт найден; справа — расстояние между карбоксилатными
кислородами по записям (точками), с порогом 6 Å. Группы определены по координатам.

Запуск:

    python scripts/plot_mutant_site_fate.py --result /tmp/r10/result.json \
        --das /tmp/r10/das.json --out-svg docs/research/2026-12-25-r10-mutant-site.svg
"""

from __future__ import annotations

import argparse
import json
import statistics
import sys
from pathlib import Path

W, H = 1000, 430
LEFT, MID, TOP = 210, 470, 110
MAIN = "#1f6feb"
GONE = "#cf222e"
GREY = "#8c959f"
ROW = 54


def esc(text: str) -> str:
    return text.replace("&", "&amp;").replace("<", "&lt;").replace(">", "&gt;")


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--result", required=True)
    ap.add_argument("--das", required=True, help="JSON с замером записей D-Asp23")
    ap.add_argument("--out-svg", required=True)
    args = ap.parse_args()

    data = json.loads(Path(args.result).read_text(encoding="utf-8"))
    das = json.loads(Path(args.das).read_text(encoding="utf-8"))
    entries = [e for e in data["entries"] if "group" in e]

    def pick(group: str) -> list[dict]:
        return [e for e in entries if e["group"] == group]

    wt, mut, neigh = pick("дикий тип"), pick("мутант сайта"), pick("мутант-сосед")
    rows = [
        (
            "Дикий тип",
            len(wt),
            sum(1 for e in wt if e["site_pair_found"]),
            [e["site_pair_o_o"] for e in wt if e["site_pair_o_o"]],
            MAIN,
            "Glu22 + Asp23 на месте",
        ),
        (
            "Мутант-сосед (A21G)",
            len(neigh),
            sum(1 for e in neigh if e["site_pair_found"]),
            [e["site_pair_o_o"] for e in neigh if e["site_pair_o_o"]],
            MAIN,
            "пара цела, задет сосед",
        ),
        (
            "D-Asp23 (изомеризация)",
            len(das),
            0,
            [d["o_o"] for d in das],
            GONE,
            "химия та же, кислороды развёрнуты",
        ),
        (
            "Мутант сайта",
            len(mut),
            sum(1 for e in mut if e["site_pair_found"]),
            [],
            GONE,
            "E22Q, E22G, D23N, Δ19–24",
        ),
    ]

    plot_w = W - MID - 60
    top_d = 9.0

    def x_of(value: float) -> float:
        return MID + value / top_d * plot_w

    out: list[str] = [
        f'<svg xmlns="http://www.w3.org/2000/svg" width="{W}" height="{H}" '
        f'viewBox="0 0 {W} {H}" font-family="system-ui, sans-serif">',
        f'<rect width="{W}" height="{H}" fill="#ffffff"/>',
        '<text x="24" y="32" font-size="17" font-weight="600">'
        "Кальциевый сайт Aβ `Glu22 + Asp23` и то, что его ломает</text>",
        '<text x="24" y="54" font-size="12.5" fill="#57606a">'
        "Слева — в какой доле записей сайт найден. Справа — расстояние между "
        "карбоксилатными кислородами, по одной точке на запись.</text>",
        '<text x="24" y="72" font-size="12.5" fill="#57606a">'
        "Группы определены по координатам, а не по заголовку записи. Порог критерия — "
        "6 Å (пунктир).</text>",
        '<text x="24" y="90" font-size="12.5" fill="#57606a">'
        "Delta 19-24 (Uppsala) удаляет сам участок; у мутантов сайта пары нет вовсе, "
        "поэтому точек справа у них нет.</text>",
    ]

    for i, (name, total, found, dists, colour, note) in enumerate(rows):
        y = TOP + i * ROW
        out.append(
            f'<text x="{LEFT - 14}" y="{y + 16}" font-size="13" text-anchor="end" '
            f'font-weight="600" fill="#24292f">{esc(name)}</text>'
        )
        out.append(
            f'<text x="{LEFT - 14}" y="{y + 32}" font-size="11" text-anchor="end" '
            f'fill="{GREY}">{esc(note)}</text>'
        )
        bar_w = 220
        share = found / total if total else 0.0
        out.append(
            f'<rect x="{LEFT}" y="{y + 4}" width="{bar_w}" height="22" fill="#eaeef2" rx="3"/>'
        )
        if share:
            out.append(
                f'<rect x="{LEFT}" y="{y + 4}" width="{bar_w * share:.1f}" height="22" '
                f'fill="{colour}" rx="3"/>'
            )
        out.append(
            f'<text x="{LEFT + bar_w + 10}" y="{y + 20}" font-size="12" fill="#57606a">'
            f"{found} из {total} ({share * 100:.0f} %)</text>"
        )
        for d in dists:
            out.append(
                f'<circle cx="{x_of(d):.1f}" cy="{y + 15}" r="4.2" fill="{colour}" '
                f'fill-opacity="0.45"/>'
            )
        if dists:
            med = statistics.median(dists)
            out.append(
                f'<line x1="{x_of(med):.1f}" y1="{y + 3}" x2="{x_of(med):.1f}" '
                f'y2="{y + 27}" stroke="{colour}" stroke-width="2.5"/>'
            )
            out.append(
                f'<text x="{x_of(med):.1f}" y="{y + 40}" font-size="10.5" fill="{colour}" '
                f'text-anchor="middle">медиана {med:.1f} Å</text>'
            )
        else:
            out.append(
                f'<text x="{MID + 10}" y="{y + 20}" font-size="12" fill="{GREY}" '
                f'font-style="italic">кислотной пары нет ни одной</text>'
            )

    cut_x = x_of(6.0)
    out.append(
        f'<line x1="{cut_x:.1f}" y1="{TOP - 12}" x2="{cut_x:.1f}" y2="{TOP + ROW * 4 - 10}" '
        'stroke="#cf222e" stroke-width="1.4" stroke-dasharray="5 4"/>'
    )
    out.append(
        f'<text x="{cut_x:.1f}" y="{TOP - 18}" font-size="11" fill="#cf222e" '
        'text-anchor="middle">порог 6 Å</text>'
    )
    for tick in range(0, int(top_d) + 1, 2):
        out.append(
            f'<text x="{x_of(tick):.1f}" y="{TOP + ROW * 4 + 10}" font-size="11" '
            f'fill="{GREY}" text-anchor="middle">{tick}</text>'
        )
    out.append(
        f'<text x="{MID + plot_w / 2:.0f}" y="{TOP + ROW * 4 + 30}" font-size="12" '
        f'fill="{GREY}" text-anchor="middle">расстояние между карбоксилатными '
        f"кислородами, Å</text>"
    )
    out.append("</svg>")
    Path(args.out_svg).write_text("\n".join(out), encoding="utf-8")
    print(f"готово: {args.out_svg} ({len(out)} элементов)")
    return 0


if __name__ == "__main__":
    sys.exit(main())
