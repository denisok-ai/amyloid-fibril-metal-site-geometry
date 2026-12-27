#!/usr/bin/env python
"""Собирает документ Word для рассылки учёным из размеченного исходника.

Нужен затем, что рассылать учёным папку markdown-файлов нельзя: рецензент открывает один
файл, читает подряд и пишет замечания на полях. Поддерживается ровно то подмножество
разметки, которое нужно научному тексту: заголовки, абзацы, списки, таблицы, выделение
полужирным и моноширинным.

Запуск:

    python scripts/build_scientist_docx.py --source <файл.md> --out <файл.docx>
"""

from __future__ import annotations

import argparse
import re
from pathlib import Path

from docx import Document
from docx.enum.table import WD_TABLE_ALIGNMENT
from docx.enum.text import WD_ALIGN_PARAGRAPH
from docx.shared import Cm, Pt, RGBColor

BOLD = re.compile(r"\*\*(.+?)\*\*")
CODE = re.compile(r"`(.+?)`")
LINK = re.compile(r"\[(.+?)\]\((.+?)\)")


def styled_runs(par, text: str) -> None:
    """Раскладывает абзац на куски: полужирный, моноширинный, ссылка как текст+URL."""
    text = LINK.sub(
        lambda m: f"{m.group(1)} ({m.group(2)})" if m.group(2).startswith("http") else m.group(1),
        text,
    )
    pos = 0
    pattern = re.compile(r"\*\*(.+?)\*\*|`(.+?)`")
    for m in pattern.finditer(text):
        if m.start() > pos:
            par.add_run(text[pos : m.start()])
        if m.group(1) is not None:
            par.add_run(m.group(1)).bold = True
        else:
            run = par.add_run(m.group(2))
            run.font.name = "Consolas"
            run.font.size = Pt(9.5)
        pos = m.end()
    if pos < len(text):
        par.add_run(text[pos:])


def setup_styles(doc: Document) -> None:
    normal = doc.styles["Normal"]
    normal.font.name = "Georgia"
    normal.font.size = Pt(11)
    normal.paragraph_format.space_after = Pt(8)
    normal.paragraph_format.line_spacing = 1.25
    for level, size in ((1, 17), (2, 14), (3, 12)):
        st = doc.styles[f"Heading {level}"]
        st.font.name = "Georgia"
        st.font.size = Pt(size)
        st.font.color.rgb = RGBColor(0x1A, 0x1A, 0x1A)
        st.paragraph_format.space_before = Pt(16 if level == 1 else 12)
        st.paragraph_format.space_after = Pt(6)
    for section in doc.sections:
        section.left_margin = section.right_margin = Cm(2.5)
        section.top_margin = section.bottom_margin = Cm(2.2)


def add_table(doc: Document, rows: list[list[str]]) -> None:
    table = doc.add_table(rows=len(rows), cols=len(rows[0]))
    table.style = "Light Grid Accent 1"
    table.alignment = WD_TABLE_ALIGNMENT.CENTER
    for i, row in enumerate(rows):
        for j, cell_text in enumerate(row):
            if j >= len(rows[0]):
                continue
            cell = table.cell(i, j)
            cell.text = ""
            par = cell.paragraphs[0]
            styled_runs(par, cell_text)
            par.paragraph_format.space_after = Pt(2)
            for run in par.runs:
                run.font.size = Pt(9.5)
                if i == 0:
                    run.bold = True
    doc.add_paragraph()


def build(source: Path, out: Path) -> None:
    doc = Document()
    setup_styles(doc)
    lines = source.read_text(encoding="utf-8").splitlines()

    i = 0
    first_heading = True
    while i < len(lines):
        line = lines[i].rstrip()

        if not line:
            i += 1
            continue

        # таблица: собираем подряд идущие строки с вертикальной чертой
        if line.startswith("|"):
            rows = []
            while i < len(lines) and lines[i].startswith("|"):
                cells = [c.strip() for c in lines[i].strip().strip("|").split("|")]
                # строка-разделитель вида |---|---| в документ не идёт
                if not all(set(c) <= {"-", ":", " "} for c in cells if c):
                    rows.append(cells)
                i += 1
            if rows:
                width = max(len(r) for r in rows)
                add_table(doc, [r + [""] * (width - len(r)) for r in rows])
            continue

        if line.startswith("#"):
            level = len(line) - len(line.lstrip("#"))
            text = line.lstrip("#").strip()
            if first_heading and level == 1:
                par = doc.add_paragraph()
                par.alignment = WD_ALIGN_PARAGRAPH.CENTER
                run = par.add_run(text)
                run.bold = True
                run.font.size = Pt(20)
                run.font.name = "Georgia"
                first_heading = False
            else:
                doc.add_heading(text, level=min(level, 3))
            i += 1
            continue

        if line.startswith(("- ", "* ")):
            par = doc.add_paragraph(style="List Bullet")
            styled_runs(par, line[2:])
            i += 1
            continue

        if re.match(r"^\d+\. ", line):
            par = doc.add_paragraph(style="List Number")
            styled_runs(par, re.sub(r"^\d+\. ", "", line))
            i += 1
            continue

        if line.startswith("> "):
            par = doc.add_paragraph()
            par.paragraph_format.left_indent = Cm(1)
            styled_runs(par, line[2:])
            for run in par.runs:
                run.italic = True
            i += 1
            continue

        if line.strip() == "---":
            doc.add_paragraph("· · ·").alignment = WD_ALIGN_PARAGRAPH.CENTER
            i += 1
            continue

        # обычный абзац: склеиваем до пустой строки
        buf = [line]
        i += 1
        while (
            i < len(lines)
            and lines[i].strip()
            and not lines[i].startswith(("#", "|", "- ", "* ", "> ", "---"))
            and not re.match(r"^\d+\. ", lines[i])
        ):
            buf.append(lines[i].strip())
            i += 1
        par = doc.add_paragraph()
        par.alignment = WD_ALIGN_PARAGRAPH.JUSTIFY
        styled_runs(par, " ".join(buf))

    out.parent.mkdir(parents=True, exist_ok=True)
    doc.save(out)
    print(f"готово: {out} ({out.stat().st_size // 1024} КБ)")


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--source", required=True)
    ap.add_argument("--out", required=True)
    args = ap.parse_args()
    build(Path(args.source), Path(args.out))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
