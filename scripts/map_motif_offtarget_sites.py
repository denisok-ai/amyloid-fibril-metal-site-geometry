#!/usr/bin/env python
"""Карта потенциальных off-target сайтов: кто ещё несёт мотив и доступен ли этот сайт.

**Вопрос R4.** Механизм HAEE — конкуренция с участком `11-EVHH-14` бета-амилоида за ионы
цинка. Какие ДРУГИЕ белки человека несут тот же мотив, и может ли пептид, циркулирующий
во внеклеточной среде, до этого мотива добраться? Для молекулы, которую рассматривают как
лекарство, это обязательная часть доклиники, и в литературе по HAEE такой вопрос не
ставился.

**Почему присутствие мотива отбором НЕ является.** Мотив `VHH` (ядро цинкового сайта)
несут 159 белков человека. Само вхождение подстроки не означает ни доступности, ни
связывания, поэтому скрипт считает не носителей мотива, а три независимых условия и
показывает их по отдельности:

1. **Форма.** Лежит ли мотив в зрелой форме или внутри отрезаемого участка
   (`SIGNAL` / `PROPEP` / `TRANSIT`). Во втором случае в зрелом белке мотива нет вовсе —
   именно так снялся кадгерин-18, у которого мотив на позиции 46 попадает в пропептид
   25..53.
2. **Сторона.** В какой топологический домен попадает позиция: `Extracellular`,
   `Cytoplasmic`, `Lumenal`, внутрь трансмембранного участка. Для белка без топологии
   берётся словесная локализация (`SUBCELLULAR LOCATION`), и тогда это слабее: про
   «Cytoplasm» можно сказать, что внеклеточный пептид туда не попадает, а про
   «Secreted» — что попадает.
3. **Цинк.** Есть ли аннотированный сайт связывания `Zn(2+)`, и — главное — **совпадает
   ли он с самим мотивом**. Разница принципиальная: белок может связывать цинк в
   совершенно другом месте, и тогда «цинк в аннотации» к вопросу отношения не имеет.
   Прежний заход отбирал грубым поиском слова «zinc» по тексту записи и получал именно
   такие ложные совпадения.

🔴 **Положительный контроль обязателен, и он встроен.** Если среди носителей мотива есть
белок, про который механизм известен, он обязан пройти все три условия. Для `EVHH` это
APP (`P05067`): мотив на 682..685, аннотированные лиганды `Zn(2+)` на 677, 681, **684,
685** — то есть ровно два гистидина мотива, — топологический домен 18..701
`Extracellular`. Скрипт сообщает, прошёл ли контроль, и при провале отказывается считать
остальные строки осмысленными: условие, которое не находит известную мишень, не годится
для поиска неизвестных.

**Чего скрипт НЕ делает.** Не проверяет структурную доступность сайта: вывод идёт по
аннотации (компартмент, топология, разметка лигандов), а не по структуре и не по
растворимой поверхности. Не измеряет связывание. Не рассматривает близкие варианты
мотива (`DVHH`, `EIHH` и прочие), а цинковый сайт может быть толерантен к замене —
поэтому отрицательный ответ здесь всегда уже вопроса.

Выгрузка берётся тем же способом, что в `check_uniprot_motif_termini.py`:

    python scripts/check_uniprot_motif_termini.py --motif EVHH --out /tmp/uniprot/human.tsv
    python scripts/map_motif_offtarget_sites.py --motif EVHH --tsv /tmp/uniprot/human.tsv \\
        --positive-control P05067

Нужны поля `ft_transmem,ft_topo_dom,cc_subcellular_location,ft_binding,keyword` — см.
`FIELDS` ниже; без них скрипт откажется считать, а не посчитает молча хуже.
"""

from __future__ import annotations

import argparse
import csv
import re
import sys
import urllib.parse
import urllib.request
from dataclasses import dataclass, field
from pathlib import Path

STREAM_URL = "https://rest.uniprot.org/uniprotkb/stream"
FIELDS = (
    "accession,id,gene_primary,protein_name,sequence,ft_chain,ft_peptide,ft_propep,"
    "ft_signal,ft_transit,ft_transmem,ft_topo_dom,cc_subcellular_location,ft_binding,"
    "keyword,cc_tissue_specificity"
)
REQUIRED_COLUMNS = (
    "Entry",
    "Sequence",
    "Transmembrane",
    "Topological domain",
    "Subcellular location [CC]",
    "Binding site",
)
CLEAVED_COLUMNS = ("Signal peptide", "Propeptide", "Transit peptide")
CLEAVED_KINDS = frozenset({"SIGNAL", "PROPEP", "TRANSIT"})
RANGE = re.compile(r"\b(CHAIN|PEPTIDE|PROPEP|SIGNAL|TRANSIT|TRANSMEM|TOPO_DOM)\s+(\d+)\.\.(\d+)")
# BINDING может быть точкой (`BINDING 147`) или диапазоном (`BINDING 96..110`).
BINDING = re.compile(r"BINDING\s+(\d+)(?:\.\.(\d+))?;\s*/ligand=\"([^\"]+)\"")
NOTE = re.compile(r'/note="([^"]+)"')
# Внеклеточной средой для пептида плазмы считаются эти слова топологии и локализации.
OUTSIDE_WORDS = ("extracellular", "secreted", "lumenal, extracellular")


@dataclass
class Span:
    begin: int
    end: int
    kind: str
    note: str = ""


@dataclass
class Carrier:
    entry: str
    gene: str
    name: str
    position: int
    form: str
    side: str
    side_source: str
    zinc_at_motif: list[int] = field(default_factory=list)
    zinc_elsewhere: int = 0
    location: str = ""
    tissue: str = ""
    chains: list[str] = field(default_factory=list)


def download(destination: Path, organism: str) -> None:
    query = f"(organism_id:{organism}) AND (reviewed:true)"
    url = f"{STREAM_URL}?" + urllib.parse.urlencode(
        {"query": query, "format": "tsv", "fields": FIELDS}
    )
    destination.parent.mkdir(parents=True, exist_ok=True)
    request = urllib.request.Request(url, headers={"User-Agent": "peptimind-research/1.0"})
    with urllib.request.urlopen(request, timeout=900) as response:  # noqa: S310
        release = response.headers.get("X-UniProt-Release", "неизвестен")
        date = response.headers.get("X-UniProt-Release-Date", "неизвестна")
        destination.write_bytes(response.read())
    print(f"Выгружено в {destination}; выпуск UniProt {release} от {date}")


def _spans(text: str) -> list[Span]:
    """Диапазоны признаков вместе с их примечаниями.

    Примечание ищется в хвосте до следующего признака: именно в нём лежит сторона
    мембраны (`Extracellular` / `Cytoplasmic`), а без неё топология бесполезна.
    """
    spans: list[Span] = []
    matches = list(RANGE.finditer(text))
    for index, match in enumerate(matches):
        tail_end = matches[index + 1].start() if index + 1 < len(matches) else len(text)
        note = NOTE.search(text, match.end(), tail_end)
        spans.append(
            Span(
                int(match.group(2)),
                int(match.group(3)),
                match.group(1),
                note.group(1) if note else "",
            )
        )
    return spans


def _side(position: int, spans: list[Span], location: str) -> tuple[str, str]:
    """Сторона мембраны для позиции. Второе значение — откуда вывод (сила довода)."""
    for span in spans:
        if span.kind == "TOPO_DOM" and span.begin <= position <= span.end:
            return span.note or "топология без примечания", "топология"
    for span in spans:
        if span.kind == "TRANSMEM" and span.begin <= position <= span.end:
            return "внутри трансмембранного участка", "топология"
    first = location.replace("SUBCELLULAR LOCATION:", "").strip()
    first = re.sub(r"\{[^}]*\}", "", first).strip(" .;")
    # `.strip()` после обрезки обязателен: без него «Cytoplasm» и «Cytoplasm » становятся
    # разными строками и разъезжаются в две группы при сводке причин отказа.
    return (first.split(";")[0].split(".")[0][:60].strip() or "не аннотирована"), "локализация"


def _outside(side: str, source: str) -> bool:
    lowered = side.lower()
    if source == "топология":
        return "extracellular" in lowered
    return any(word in lowered for word in OUTSIDE_WORDS)


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--motif", required=True, help="Мотив, например EVHH.")
    parser.add_argument("--tsv", type=Path, default=None, help="Готовая выгрузка UniProt.")
    parser.add_argument("--out", type=Path, default=None, help="Куда скачать выгрузку.")
    parser.add_argument("--organism", default="9606")
    parser.add_argument(
        "--positive-control",
        default=None,
        help=(
            "Accession белка, про который доступность и цинковый сайт ИЗВЕСТНЫ. Он обязан "
            "пройти все три условия; иначе условия не годятся для поиска неизвестных."
        ),
    )
    parser.add_argument("--ligand", default="Zn", help="Подстрока лиганда, по умолчанию Zn.")
    args = parser.parse_args()

    motif = args.motif.strip().upper()
    path = args.tsv
    if path is None:
        if args.out is None:
            print("Нужен --tsv или --out.", file=sys.stderr)
            return 1
        download(args.out, args.organism)
        path = args.out
    if not path.exists():
        print(f"Нет файла: {path}", file=sys.stderr)
        return 1

    carriers: list[Carrier] = []
    proteins = 0
    with path.open(encoding="utf-8", newline="") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        missing = [name for name in REQUIRED_COLUMNS if name not in (reader.fieldnames or [])]
        if missing:
            print(
                "НЕ ИЗМЕРЕНО: в выгрузке нет столбцов " + ", ".join(missing) + ".\n"
                "Пересобери её с полями: " + FIELDS,
                file=sys.stderr,
            )
            return 2
        for row in reader:
            proteins += 1
            sequence = (row.get("Sequence") or "").strip().upper()
            if motif not in sequence:
                continue
            cleaved = _spans(" ".join(row.get(name) or "" for name in CLEAVED_COLUMNS))
            chain_spans = _spans((row.get("Chain") or "") + "; " + (row.get("Peptide") or ""))
            topology = _spans(
                (row.get("Topological domain") or "") + "; " + (row.get("Transmembrane") or "")
            )
            location = row.get("Subcellular location [CC]") or ""
            binding_text = row.get("Binding site") or ""
            zinc_positions: set[int] = set()
            for match in BINDING.finditer(binding_text):
                if args.ligand.lower() not in match.group(3).lower():
                    continue
                begin = int(match.group(1))
                end = int(match.group(2)) if match.group(2) else begin
                zinc_positions.update(range(begin, end + 1))

            for index in range(len(sequence) - len(motif) + 1):
                if not sequence.startswith(motif, index):
                    continue
                position = index + 1
                motif_range = set(range(position, position + len(motif)))
                inside = [
                    span
                    for span in cleaved
                    if span.kind in CLEAVED_KINDS and span.begin <= position <= span.end
                ]
                form = (
                    f"в отрезаемом {inside[0].kind} {inside[0].begin}..{inside[0].end}"
                    if inside
                    else "зрелая форма"
                )
                side, source = _side(position, topology, location)
                carriers.append(
                    Carrier(
                        entry=row.get("Entry", "?"),
                        gene=row.get("Gene Names (primary)") or "—",
                        name=(row.get("Protein names") or "")[:46],
                        position=position,
                        form=form,
                        side=side,
                        side_source=source,
                        zinc_at_motif=sorted(zinc_positions & motif_range),
                        zinc_elsewhere=len(zinc_positions - motif_range),
                        location=location,
                        chains=[
                            f"{span.begin}..{span.end} «{span.note}»"
                            for span in chain_spans
                            if span.begin <= position <= span.end and span.note
                        ],
                        tissue=re.sub(r"\{[^}]*\}", "", row.get("Tissue specificity") or "")
                        .replace("TISSUE SPECIFICITY:", "")
                        .strip(),
                    )
                )

    print(f"Мотив «{motif}», организм {args.organism}; белков прочитано {proteins}")
    print(f"Носителей мотива: {len({c.entry for c in carriers})} (вхождений {len(carriers)})")
    print()
    header = f"{'ген':12} {'accession':10} {'поз.':>6} {'форма':28} {'сторона':30} цинк на мотиве"
    print(header)
    print("-" * len(header))
    for carrier in sorted(carriers, key=lambda c: (c.gene, c.position)):
        zinc = (
            ", ".join(str(p) for p in carrier.zinc_at_motif)
            if carrier.zinc_at_motif
            else ("нет (есть в другом месте)" if carrier.zinc_elsewhere else "нет")
        )
        mark = "" if carrier.side_source == "топология" else " ~"
        print(
            f"{carrier.gene:12} {carrier.entry:10} {carrier.position:>6} {carrier.form:28} "
            f"{carrier.side[:29]:30}{mark} {zinc}"
        )
    print("~ — сторона выведена из словесной локализации, а не из топологии: довод слабее.")

    control_ok: bool | None = None
    if args.positive_control:
        matching = [c for c in carriers if c.entry == args.positive_control]
        print()
        print("=" * 72)
        print(f"ПОЛОЖИТЕЛЬНЫЙ КОНТРОЛЬ: {args.positive_control}")
        print("=" * 72)
        if not matching:
            print("🔴 контрольный белок не несёт мотива вовсе — контроль задан неверно.")
            control_ok = False
        else:
            for carrier in matching:
                passes = (
                    carrier.form == "зрелая форма"
                    and _outside(carrier.side, carrier.side_source)
                    and bool(carrier.zinc_at_motif)
                )
                control_ok = bool(passes) if control_ok is None else (control_ok and passes)
                print(
                    f"позиция {carrier.position}: форма «{carrier.form}», сторона "
                    f"«{carrier.side}» ({carrier.side_source}), цинк на мотиве "
                    f"{carrier.zinc_at_motif or 'нет'} → "
                    + ("ПРОШЁЛ все три условия" if passes else "НЕ прошёл")
                )
        if not control_ok:
            print(
                "\n🔴 НЕ ИЗМЕРЕНО: условия отбора не находят известную мишень, значит для "
                "поиска неизвестных они не годятся. Остальные строки читать нельзя.",
                file=sys.stderr,
            )
            return 3

    print()
    print("=" * 72)
    print("ОТБОР: мотив в зрелой форме И снаружи клетки")
    print("=" * 72)
    accessible = [
        c for c in carriers if c.form == "зрелая форма" and _outside(c.side, c.side_source)
    ]
    others = [c for c in carriers if c not in accessible]
    for carrier in accessible:
        zinc = ", ".join(str(p) for p in carrier.zinc_at_motif) or "нет"
        role = " — КОНТРОЛЬ (известная мишень)" if carrier.entry == args.positive_control else ""
        print(
            f"  {carrier.gene} ({carrier.entry}) поз. {carrier.position}: "
            f"цинк на мотиве {zinc}{role}"
        )
        # Четвёртая ось — где белок РЕАЛЬНО находится. Фильтром её делать нельзя:
        # это свободный текст, и порог по нему был бы подгонкой. Но без неё отбор
        # пропускает, например, обонятельный рецептор: компартмент у него
        # внеклеточный, а встретиться с пептидом плазмы он не может.
        print(f"      ткань: {carrier.tissue[:180] or 'не аннотирована'}")
        # Пятая ось, и она важнее четвёртой: мотив может попасть в отдельную
        # аннотированную цепь, которая отделяется от белка и УХОДИТ В РАСТВОР. Тогда
        # сайт оказывается в том же компартменте, где циркулирует пептид, — и это
        # сильнейший довод за off-target, какой даёт аннотация.
        if carrier.chains:
            print("      цепи, содержащие мотив: " + "; ".join(carrier.chains)[:300])
            soluble = [
                c
                for c in carrier.chains
                if "binding protein" in c.lower()
                or "soluble" in c.lower()
                or "fragment" in c.lower()
            ]
            if soluble:
                print(
                    "      🔴 среди них есть отделяемая/растворимая форма — проверь её "
                    "локализацию в записи UniProt (поле SUBCELLULAR LOCATION для molecule)"
                )
    if not accessible:
        print("  ни одного")
    print()
    print(f"Снято: {len(others)} вхождений.")
    reasons: dict[str, int] = {}
    for carrier in others:
        key = (
            "мотив в отрезаемом участке"
            if carrier.form != "зрелая форма"
            else f"сторона: {carrier.side[:34].strip()}"
        )
        reasons[key] = reasons.get(key, 0) + 1
    for reason, count in sorted(reasons.items(), key=lambda item: -item[1]):
        print(f"  {count:>3} — {reason}")

    new = [c for c in accessible if c.entry != args.positive_control]
    print()
    if new:
        print(
            "ВЫВОД: кроме контрольной мишени доступных сайтов найдено "
            f"{len(new)}: " + ", ".join(f"{c.gene} ({c.entry})" for c in new) + ".\n"
            "Каждый — кандидат в off-target, и каждый требует проверки СТРУКТУРОЙ: "
            "аннотация говорит о компартменте, а не о растворимой поверхности."
        )
    else:
        print(
            "ВЫВОД: доступным оказался только контрольный белок. На аннотации\n"
            "избирательность механизма поддерживается: остальные носители мотива либо\n"
            "в закрытых компартментах, либо теряют мотив при созревании.\n"
            "\n"
            "Чего это НЕ значит. Проверена аннотация, а не структура: растворимая\n"
            "поверхность сайта не считалась. Проверен ровно этот мотив, а цинковый сайт\n"
            "может быть толерантен к замене. И отсутствие аннотации цинка — не\n"
            "доказательство отсутствия связывания."
        )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
