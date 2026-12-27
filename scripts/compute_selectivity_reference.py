#!/usr/bin/env python
"""Эталонные числа селективности по ПОЛНОМУ протеому — источник фикстур для тестов.

**Зачем.** `app/ml/selectivity.py` считает off-target как число белков, разделяющих с
пептидом хотя бы один k-мер, и берёт их из графа Neo4j. Граф покрывает 5 474 белка с
последовательностью из ~20 000 протеома, то есть число описывает полноту графа, а не
молекулу. Чтобы это было видно, нужен эталон по полному протеому — его считает этот
скрипт. Числа из него стоят фикстурами в тестах сессии перестройки приложения
(`PROTEOME_REFERENCE`), поэтому менять логику счёта нельзя, не пересчитав эталон.

**Семантика повторяет продукт** буква в букву: пептид разбивается на все k-меры,
считается число белков, содержащих **хотя бы один** из них. Мишень не исключается, чтобы
число не зависело от её имени в графе. `I` и `L` не склеиваются.

🔴 **Три свойства метрики, измеренные 20.11.2026. Их надо знать, прежде чем читать
любое отдельное число.**

1. **Чувствительность к `k` нелинейна и огромна.** Для `HAEE` переход k=4 → k=3 меняет
   число с 84 на 4 522 — в 54 раза. Число без указанного `k` не читается вовсе.
2. **При k=4 метрика насыщается.** Любой пептид длиннее ~10 остатков даёт тысячи белков,
   и `1/(1+count)` схлопывается в четвёртый знак. Два аналога GLP-1, различающиеся одним
   остатком, дают 3 004 и 2 997 — разницу 0,2 %.
3. **И она переворачивает порядок.** По ней худшим выходит экзендин-4 (3 705 белков), хотя
   он самый чужой человеческому протеому: максимум общих k-меров у него 13 из 27, потому
   что это пептид ядозуба, а аналоги GLP-1 и Aβ(1-30) совпадают с человеческим белком
   почти целиком (27 и 25 из 27) — они и есть его фрагменты. Причина: «хотя бы один общий
   k-мер» — объединение, и оно растёт с ДЛИНОЙ пептида, а не с похожестью на протеом.

Поэтому режим `--thresholds` считает то, что не насыщается: сколько белков разделяют
не менее N k-меров, и максимум общих k-меров. При N ≥ 5 разделение чистое.

**Эталон — нижняя граница.** Канонические reviewed-последовательности: изоформы, варианты
и неревьюированные записи дали бы больше, модификации и контаминанты не входят вовсе.

Выгрузка берётся так же, как в `check_uniprot_motif_termini.py`:

    python scripts/check_uniprot_motif_termini.py --motif HAEE --out /tmp/uniprot/human.tsv
    python scripts/compute_selectivity_reference.py --tsv /tmp/uniprot/human.tsv
    python scripts/compute_selectivity_reference.py --tsv … --thresholds
    python scripts/compute_selectivity_reference.py --tsv … --peptide MYPEPTIDE --k 4
"""

from __future__ import annotations

import argparse
import csv
import sys
from pathlib import Path

# Случаи эталона. Короткие мотивы дают пол и потолок, длинные — режим насыщения.
REFERENCE: tuple[tuple[str, str], ...] = (
    ("HAEE", "молекула проекта"),
    ("EVHH", "цинк-связывающий сайт Aβ"),
    ("GGGG", "потолок: низкокомплексный"),
    ("WWWW", "пол: редкий"),
    ("HDSGYEVHHQK", "участок Aβ 6–16"),
    ("AEDVF", "фрагмент из эталона продукта"),
    ("ELREATS", "фрагмент из эталона продукта"),
    ("AVVVIG", "фрагмент из эталона продукта"),
    ("HGEGTFTSD", "фрагмент экзендина"),
    ("HVEQMAIDWLTG", "короткий кандидат"),
    ("DAEFRHDSGYEVHHQKLVFFAEDVGSNKGA", "Aβ(1-30)"),
    ("HAEGTFTSDVSSYLEGQAAKEFIAWLVKGR", "аналог GLP-1, A2"),
    ("HVEGTFTSDVSSYLEGQAAKEFIAWLVKGR", "аналог GLP-1, V2"),
    ("HGEGTFTSDLSKQMEEEAVRLFIEWLKNGG", "экзендин-4"),
)
THRESHOLD_CASES = (
    "HAEGTFTSDVSSYLEGQAAKEFIAWLVKGR",
    "HVEGTFTSDVSSYLEGQAAKEFIAWLVKGR",
    "HGEGTFTSDLSKQMEEEAVRLFIEWLKNGG",
    "DAEFRHDSGYEVHHQKLVFFAEDVGSNKGA",
)


def kmers(sequence: str, size: int) -> set[str]:
    """k-меры пептида. Пустое множество, если пептид короче k — это НЕ ноль совпадений.

    Разница принципиальна: в продукте пустое множество даёт `data_available=False`, и эта
    ветка обязана быть отличима от «просканировали и ничего не нашли».
    """
    if size <= 0 or len(sequence) < size:
        return set()
    return {sequence[index : index + size] for index in range(len(sequence) - size + 1)}


def load(path: Path) -> list[str]:
    sequences: list[str] = []
    with path.open(encoding="utf-8", newline="") as handle:
        for row in csv.DictReader(handle, delimiter="\t"):
            sequence = (row.get("Sequence") or "").strip().upper()
            if sequence:
                sequences.append(sequence)
    return sequences


def count_carriers(sequences: list[str], pieces: set[str]) -> int:
    return sum(1 for sequence in sequences if any(piece in sequence for piece in pieces))


def shared_counts(sequences: list[str], pieces: set[str]) -> tuple[list[int], int]:
    """Сколько k-меров разделяет каждый белок (только ненулевые) и максимум."""
    counts: list[int] = []
    best = 0
    for sequence in sequences:
        shared = sum(1 for piece in pieces if piece in sequence)
        if shared:
            counts.append(shared)
            best = max(best, shared)
    return counts, best


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--tsv", type=Path, required=True, help="Выгрузка UniProt (TSV).")
    parser.add_argument("--peptide", default=None, help="Посчитать один пептид вместо эталона.")
    parser.add_argument("--k", type=int, action="append", default=None, help="Размеры k-мера.")
    parser.add_argument(
        "--thresholds",
        action="store_true",
        help="Режим против насыщения: сколько белков разделяют ≥N k-меров и максимум общих.",
    )
    args = parser.parse_args()

    if not args.tsv.exists():
        print(f"Нет файла: {args.tsv}", file=sys.stderr)
        return 1
    sequences = load(args.tsv)
    if len(sequences) < 1000:
        print(
            f"НЕ ИЗМЕРЕНО: прочитано {len(sequences)} последовательностей — выгрузка "
            "неполная, эталон на ней считать нельзя.",
            file=sys.stderr,
        )
        return 2
    sizes = args.k or [4, 5]
    print(f"Белков: {len(sequences)}; остатков: {sum(len(s) for s in sequences)}")
    print("Канонические reviewed-последовательности — эталон является НИЖНЕЙ границей.")
    print()

    if args.thresholds:
        peptides = [args.peptide] if args.peptide else list(THRESHOLD_CASES)
        print("РЕЖИМ ПРОТИВ НАСЫЩЕНИЯ (k=4): сколько белков разделяют не менее N k-меров")
        header = f"{'пептид':32} {'≥1':>6} {'≥2':>6} {'≥3':>6} {'≥5':>6} {'≥10':>6} {'макс':>6}"
        print(header)
        print("-" * len(header))
        for peptide in peptides:
            pieces = kmers(peptide.upper(), 4)
            if not pieces:
                print(f"{peptide[:31]:32} пептид короче k — k-меров нет")
                continue
            counts, best = shared_counts(sequences, pieces)
            row = [sum(1 for c in counts if c >= t) for t in (1, 2, 3, 5, 10)]
            print(
                f"{peptide[:31]:32} {row[0]:>6} {row[1]:>6} {row[2]:>6} {row[3]:>6} "
                f"{row[4]:>6} {best:>6}"
            )
        print()
        print(
            "Как читать: столбец «≥1» — это текущая метрика продукта, и она насыщается.\n"
            "Столбцы с порогом и «макс» с длиной пептида не насыщаются; «макс» к тому же\n"
            "сразу отличает фрагмент человеческого белка от чужого пептида."
        )
        return 0

    cases = ((args.peptide.upper(), "задан аргументом"),) if args.peptide else REFERENCE
    header = (
        f"{'пептид':32} {'len':>4} {'k':>2} {'k-меров':>8} {'белков':>7} {'1/(1+n)':>9}  что это"
    )
    print(header)
    print("-" * len(header))
    for peptide, note in cases:
        for size in sizes:
            pieces = kmers(peptide, size)
            if not pieces:
                print(
                    f"{peptide[:31]:32} {len(peptide):>4} {size:>2} {0:>8} {'—':>7} "
                    f"{'n/a':>9}  {note}: короче k, data_available=False"
                )
                continue
            carriers = count_carriers(sequences, pieces)
            print(
                f"{peptide[:31]:32} {len(peptide):>4} {size:>2} {len(pieces):>8} "
                f"{carriers:>7} {1 / (1 + carriers):>9.4f}  {note}"
            )
    print()
    print(
        "🔴 Число без указанного k не читается: для HAEE k=4 даёт 84, k=3 — 4522.\n"
        "🔴 При k=4 метрика насыщается на пептидах длиннее ~10 остатков; для сравнения\n"
        "   таких пептидов нужен режим --thresholds."
    )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
