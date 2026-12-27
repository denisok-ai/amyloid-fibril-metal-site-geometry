#!/usr/bin/env python
"""Есть ли у человека аннотированная форма белка, НАЧИНАЮЩАЯСЯ с заданного мотива.

**Зачем.** Две исследовательские линии проекта спрашивают почти одно и то же, и обе
ошибаются одинаково, если спросить небрежно.

* R1: у эндогенного `Ac-HAEE-NH₂` свободный N-конец ровно на `H`, значит у белка-
  предшественника должен быть N-конец, начинающийся с `HAEE`. Есть такой?
* R4: мотив `EVHH` (цинк-связывающий участок, за который HAEE конкурирует) встречается у
  многих белков, но важно не присутствие мотива, а его **доступность**. У CDH18 мотив
  оказался внутри отрезаемого препропептида — то есть в зрелой цепи его нет.

Общее у обоих вопросов: значение имеет не вхождение подстроки, а **граница формы**.
Поэтому скрипт считает не «сколько белков содержат мотив» (это число почти всегда
бесполезно), а четыре разных числа: вхождений всего, вхождений на начале аннотированной
формы, вхождений сразу после отрезаемого участка и вхождений внутри отрезаемого участка.

**Источник** — UniProtKB, только `reviewed` (Swiss-Prot), человек. Берётся потоковой
выгрузкой с аннотациями `CHAIN`, `PEPTIDE`, `PROPEP`, `SIGNAL`, `TRANSIT`. Это
курируемая аннотация, а не наблюдение: она говорит, что форма описана, а не что её
видели в опыте. Для наблюдений нужны наборы N-терминомики, и они отвечают на другой
вопрос — см. `docs/research/2026-11-19-research-proposals.md` § R1.

🔴 **Контроль, без которого ноль читать нельзя.** Ноль начал с мотивом может означать
две разные вещи: «таких начал нет» и «у этих белков вообще нет аннотаций форм». Скрипт
всегда печатает, у скольких найденных белков есть хоть одна аннотация формы, и сколько
начал форм он нашёл по всему протеому. Если второе число мало — сломан разбор, а не
биология.

🔴 **Неточные границы.** UniProt помечает неизвестную границу как `?`, `<`, `>`. Для
таких записей совпадение по номеру позиции ничего не доказывает, и они считаются
отдельно, а не молча включаются в ответ.

Запуск (выгрузка около 16 МБ, кладётся в отдельный каталог — это чужие данные):

    python scripts/check_uniprot_motif_termini.py --motif HAEE --out /tmp/uniprot/human.tsv
    python scripts/check_uniprot_motif_termini.py --motif EVHH --tsv /tmp/uniprot/human.tsv

Второй вызов использует уже скачанный файл: выгрузка не зависит от мотива.
"""

from __future__ import annotations

import argparse
import csv
import re
import sys
import urllib.parse
import urllib.request
from collections import Counter
from pathlib import Path

STREAM_URL = "https://rest.uniprot.org/uniprotkb/stream"
FIELDS = "accession,id,protein_name,sequence,ft_chain,ft_peptide,ft_propep,ft_signal,ft_transit"
FEATURE_COLUMNS = ("Chain", "Peptide", "Propeptide", "Signal peptide", "Transit peptide")
# Диапазон формы: `CHAIN 25..120`. Типы перечислены явно, чтобы случайно не захватить
# аннотацию другого смысла (например DOMAIN), у которой границы ничего не говорят о концах.
RANGE = re.compile(r"\b(CHAIN|PEPTIDE|PROPEP|SIGNAL|TRANSIT)\s+(\d+)\.\.(\d+)")
FUZZY = re.compile(r"\b(?:CHAIN|PEPTIDE|PROPEP|SIGNAL|TRANSIT)\s+[<>?]")
CLEAVED = frozenset({"SIGNAL", "PROPEP", "TRANSIT"})


def download(destination: Path, organism: str) -> None:
    """Потоковая выгрузка протеома. Отдельный каталог — требование к чужим данным."""
    query = f"(organism_id:{organism}) AND (reviewed:true)"
    url = f"{STREAM_URL}?" + urllib.parse.urlencode(
        {"query": query, "format": "tsv", "fields": FIELDS}
    )
    destination.parent.mkdir(parents=True, exist_ok=True)
    # Без заголовка с контактами: проект не раскрывает данные владельца внешним службам.
    request = urllib.request.Request(url, headers={"User-Agent": "peptimind-research/1.0"})
    with urllib.request.urlopen(request, timeout=600) as response:  # noqa: S310
        release = response.headers.get("X-UniProt-Release", "неизвестен")
        date = response.headers.get("X-UniProt-Release-Date", "неизвестна")
        destination.write_bytes(response.read())
    print(f"Выгружено в {destination}; выпуск UniProt {release} от {date}")


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--motif", required=True, help="Мотив, например HAEE или EVHH.")
    parser.add_argument("--tsv", type=Path, default=None, help="Уже скачанный файл выгрузки.")
    parser.add_argument("--out", type=Path, default=None, help="Куда скачать выгрузку.")
    parser.add_argument(
        "--organism", default="9606", help="Код организма UniProt (9606 — человек)."
    )
    args = parser.parse_args()

    motif = args.motif.strip().upper()
    if not motif.isalpha():
        print("Мотив должен быть буквами остатков.", file=sys.stderr)
        return 1

    path = args.tsv
    if path is None:
        if args.out is None:
            print("Нужен --tsv (готовый файл) или --out (куда скачать).", file=sys.stderr)
            return 1
        download(args.out, args.organism)
        path = args.out
    if not path.exists():
        print(f"Нет файла: {path}", file=sys.stderr)
        return 1

    proteins = 0
    with_motif = 0
    with_motif_and_features = 0
    occurrences = 0
    at_form_start = 0
    after_cleaved = 0
    inside_cleaved = 0
    fuzzy_proteins = 0
    starts_in_proteome = 0
    start_residue: Counter[str] = Counter()
    motif_prefix_starts = 0
    details: list[str] = []

    with path.open(encoding="utf-8", newline="") as handle:
        for row in csv.DictReader(handle, delimiter="\t"):
            proteins += 1
            sequence = (row.get("Sequence") or "").strip().upper()
            if not sequence:
                continue
            features = " ".join(row.get(name) or "" for name in FEATURE_COLUMNS)
            starts: dict[int, str] = {}
            ends: dict[int, str] = {}
            spans: list[tuple[int, int, str]] = []
            for match in RANGE.finditer(features):
                kind, begin, finish = match.group(1), int(match.group(2)), int(match.group(3))
                starts[begin] = kind
                ends[finish] = kind
                spans.append((begin, finish, kind))
            starts_in_proteome += len(starts)
            for begin in starts:
                if begin - 1 < len(sequence):
                    start_residue[sequence[begin - 1]] += 1
                    if sequence.startswith(motif[:2], begin - 1):
                        motif_prefix_starts += 1

            positions = [
                index + 1
                for index in range(len(sequence) - len(motif) + 1)
                if sequence.startswith(motif, index)
            ]
            if not positions:
                continue
            with_motif += 1
            occurrences += len(positions)
            if starts:
                with_motif_and_features += 1
            if FUZZY.search(features):
                fuzzy_proteins += 1

            entry = row.get("Entry", "?")
            name = row.get("Entry Name", "")
            for position in positions:
                if position in starts:
                    at_form_start += 1
                    details.append(
                        f"НАЧАЛО ФОРМЫ: {entry} ({name}) поз. {position}, {starts[position]}"
                    )
                elif (position - 1) in ends and ends[position - 1] in CLEAVED:
                    after_cleaved += 1
                    details.append(
                        f"после отрезаемого: {entry} ({name}) поз. {position}, {ends[position - 1]}"
                    )
                elif any(
                    begin <= position <= finish and kind in CLEAVED for begin, finish, kind in spans
                ):
                    inside_cleaved += 1

    print(f"Мотив: «{motif}», организм {args.organism}")
    print(f"Белков прочитано: {proteins}")
    print(f"Содержат мотив: {with_motif} (вхождений {occurrences})")
    print()
    print(f"  на НАЧАЛЕ аннотированной формы: {at_form_start}")
    print(f"  сразу после отрезаемого участка: {after_cleaved}")
    print(f"  внутри отрезаемого участка (в зрелой форме мотива НЕТ): {inside_cleaved}")
    for line in details[:40]:
        print(f"    {line}")
    print()
    print("КОНТРОЛЬ (без него ноль выше не читается):")
    print(
        f"  у скольких из {with_motif} белков с мотивом есть хоть одна аннотация формы: "
        f"{with_motif_and_features}"
    )
    print(f"  начал аннотированных форм найдено по всему протеому: {starts_in_proteome}")
    top = " · ".join(f"{residue} {count}" for residue, count in start_residue.most_common(8))
    print(f"  первый остаток у начал форм: {top}")
    print(f"  начал, совпавших с первыми двумя буквами мотива «{motif[:2]}»: {motif_prefix_starts}")
    print(f"  белков с неточными границами (?, <, >) среди содержащих мотив: {fuzzy_proteins}")
    if with_motif and not with_motif_and_features:
        print(
            "\n🔴 НЕ ИЗМЕРЕНО: ни у одного белка с мотивом нет аннотаций формы. Ноль выше "
            "означает отсутствие аннотаций, а не отсутствие таких N-концов.",
            file=sys.stderr,
        )
        return 2
    if starts_in_proteome < 1000:
        print(
            "\n🔴 НЕ ИЗМЕРЕНО: начал форм по протеому подозрительно мало — вероятно "
            "сломан разбор аннотаций или выгрузка пришла без нужных столбцов.",
            file=sys.stderr,
        )
        return 2
    print()
    if at_form_start or after_cleaved:
        print("ВЫВОД: аннотированный N-конец с этим мотивом ЕСТЬ — см. перечень выше.")
    else:
        print(
            "ВЫВОД: аннотированного N-конца, начинающегося с этого мотива, в курируемой\n"
            "аннотации НЕТ. Это утверждение об аннотации, а не о наблюдении: UniProt\n"
            "описывает формы, а не спектры. Наблюдательный ответ дают наборы\n"
            "N-терминомики, и у них своя граница по эпохе."
        )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
