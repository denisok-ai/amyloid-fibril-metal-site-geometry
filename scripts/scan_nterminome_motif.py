#!/usr/bin/env python
"""Поиск N-конца, начинающегося с заданного мотива, в приложениях работ по N-терминомике.

**Зачем.** Вопрос R1: наблюдался ли когда-нибудь N-конец белка, начинающийся с `HAEE`.
Ответ «нет» получен на TopFIND 4.1 (охват литературы до 2015 года, см.
`docs/DATA_SOURCES.md`) и на двух первоисточниках 2014 и 2015 годов. Остаётся
непроверенным десятилетие 2016–2026, и закрывается оно только прогоном по приложениям
работ этого периода. Скрипт делает ровно это — и ничего больше.

🔴 **Нотация, из-за которой наивный поиск даёт число без смысла.** Пептид в таблицах
N-терминомики записывается как `M.n[43.02]AAAEAGGDDAR.C`:

* точками отделён **контекст соседних остатков белка** — они в пептид не входят;
* `n[…]` — модификация N-конца, `[…]` после остатка — модификация остатка.

Поиск подстроки `HAEE` по такой строке находит мотив в контексте и во внутренней части
пептида, то есть сообщает о событии, которого не было. Поэтому строка **разбирается**:
отрезается контекст, снимаются скобки, и проверяется только НАЧАЛО.

Второй формат — протеазная нотация: столбец `P1' to P10'` (остатки после разреза).
Наблюдённый N-конец начинается ровно с `P1'`, и смотреть надо тоже только первую букву.

**Что скрипт сообщает, кроме находок.** Сколько файлов он НЕ смог разобрать и почему.
Это обязательно: «ноль находок» при десяти неразобранных файлах — не результат, а
отсутствие проверки, и отличить одно от другого должен читатель, а не автор.

**Чего скрипт НЕ делает.** Не доказывает отсутствие явления. N-терминомика видит N-конец
белка или достаточно длинного протеолитического фрагмента; свободный короткий пептид в
такие списки не попадает никогда. Опровергается только узкое следствие «существует белок,
чей наблюдаемый N-конец начинается с мотива».

Лицензии приложений **разные** (CC BY, CC BY-NC-ND, закрытые). Скрипт скачивает их в
рабочий каталог для счёта; распространять содержимое нельзя без проверки условий
конкретной работы.

**Зависимость.** Для `.xlsx` нужен `openpyxl`, и в основной набор бэкенда он не входит
(тяжёлые разборщики чужих форматов там незачем). Скрипт самостоятельный — ничего из `app`
не импортирует, — поэтому его можно звать интерпретатором, где `openpyxl` есть. Без
`openpyxl` таблицы `.xlsx` попадут в список НЕразобранных, а не будут молча пропущены.

Запуск:

    python scripts/scan_nterminome_motif.py --motif HAEE --out /tmp/nterm \\
        --pmcid PMC3979129 --pmcid PMC4625376
"""

from __future__ import annotations

import argparse
import csv
import io
import re
import sys
import urllib.request
import zipfile
from collections import Counter
from dataclasses import dataclass, field
from pathlib import Path

SUPPL_URL = "https://www.ebi.ac.uk/europepmc/webservices/rest/{pmcid}/supplementaryFiles"
MODIFICATION = re.compile(r"\[[^\]]*\]")
NOT_RESIDUE = re.compile(r"[^A-Z]")
# Столбцы, в которых лежит последовательность пептида или N-конца. Проверяются по
# точному совпадению заголовка: подстрочный поиск («есть слово peptide») захватывает
# столбцы вроде «peptide count» и «# unique peptides», где лежат числа.
SEQUENCE_COLUMNS = {
    "peptide",
    "peptides",
    "modified peptide",
    "sequence",
    "input sequence",
    "p1' to p10'",
    "peptide sequence",
    "stripped sequence",
}
TEXT_SUFFIXES = {".csv", ".tsv", ".txt"}
# Рисунки и тексты статьи — это НЕ пропущенные данные. Разделение обязательно: прогон
# 20.11 напечатал «не разобрано файлов: 136», и число читалось как огромный пробел в
# проверке, тогда как 50 из них — gif, jpg, webp, mp4 и pdf, то есть иллюстрации. Вывод
# ослабляют только файлы, которые МОГЛИ содержать таблицы.
NOT_DATA_SUFFIXES = {
    ".pdf",
    ".png",
    ".jpg",
    ".jpeg",
    ".gif",
    ".tif",
    ".tiff",
    ".webp",
    ".doc",
    ".docx",
    ".mp4",
    ".avi",
    ".mov",
    ".eps",
    ".svg",
    ".ppt",
    ".pptx",
}
# Пределы по объёму. Введены после прогона 20.11: приложение одной работы оказалось
# 717 МБ с таблицами на 31 и 87 МБ, и разбор одной статьи занял больше времени, чем весь
# остальной пакет. Без предела стоимость прогона ничем не ограничена, а «висит» и
# «считает» снаружи не отличить. Превышение порога — это запись в НЕразобранные с
# названием и размером, а не молчаливый пропуск.
DEFAULT_MAX_ARCHIVE_MB = 250
DEFAULT_MAX_MEMBER_MB = 40


@dataclass
class Outcome:
    """Итог по одной работе: что посчитано и что посчитать не удалось."""

    pmcid: str
    sequences: int = 0
    distinct: int = 0
    starts_with_motif: list[str] = field(default_factory=list)
    first_residue: Counter[str] = field(default_factory=Counter)
    parsed_files: list[str] = field(default_factory=list)
    skipped_files: list[tuple[str, str]] = field(default_factory=list)
    """Файлы, которые МОГЛИ содержать данные, но разобраны не были. Только они ослабляют вывод."""
    not_data_files: int = 0
    """Рисунки, видео, PDF и тексты — не данные, вывода не ослабляют."""


def clean_peptide(raw: str) -> str:
    """Остатки пептида от его N-конца. Контекст и модификации снимаются."""
    text = raw.strip()
    parts = text.split(".")
    if len(parts) >= 3:
        # `X.ПЕПТИД.Y` — середина. Для `-.ПЕПТИД.Y` первый элемент пустой/дефис.
        text = ".".join(parts[1:-1])
    text = text.replace("n[", "[")
    text = MODIFICATION.sub("", text)
    return NOT_RESIDUE.sub("", text.upper())


def _rows_from_csv(data: bytes) -> list[list[str]]:
    text = data.decode("utf-8", errors="replace")
    sample = text[:4000]
    delimiter = "\t" if sample.count("\t") > sample.count(",") else ","
    return [row for row in csv.reader(io.StringIO(text), delimiter=delimiter)]


def _rows_from_xlsx(path: Path) -> list[list[str]]:
    try:
        import openpyxl
    except ImportError as error:  # pragma: no cover - окружение без openpyxl
        raise RuntimeError("нет openpyxl") from error
    rows: list[list[str]] = []
    workbook = openpyxl.load_workbook(path, read_only=True, data_only=True)
    for name in workbook.sheetnames:
        for row in workbook[name].iter_rows(values_only=True):
            rows.append(["" if cell is None else str(cell) for cell in row])
    return rows


def scan_rows(rows: list[list[str]], motif: str, outcome: Outcome, seen: set[str]) -> int:
    """Считает последовательности в столбцах с заголовками из `SEQUENCE_COLUMNS`."""
    counted = 0
    columns: list[int] = []
    for row in rows:
        lowered = [cell.strip().lower() for cell in row]
        header_hits = [i for i, cell in enumerate(lowered) if cell in SEQUENCE_COLUMNS]
        if header_hits:
            columns = header_hits
            continue
        for index in columns:
            if index >= len(row) or not row[index].strip():
                continue
            for piece in row[index].split():
                sequence = clean_peptide(piece)
                if len(sequence) < len(motif):
                    continue
                counted += 1
                outcome.first_residue[sequence[0]] += 1
                seen.add(sequence)
                if sequence.startswith(motif):
                    outcome.starts_with_motif.append(sequence)
    return counted


def process(
    pmcid: str,
    motif: str,
    workdir: Path,
    max_archive_mb: int = DEFAULT_MAX_ARCHIVE_MB,
    max_member_mb: int = DEFAULT_MAX_MEMBER_MB,
) -> Outcome:
    outcome = Outcome(pmcid=pmcid)
    folder = workdir / pmcid
    folder.mkdir(parents=True, exist_ok=True)
    archive = folder / "supplementaryFiles.zip"
    if not archive.exists():
        request = urllib.request.Request(
            SUPPL_URL.format(pmcid=pmcid), headers={"User-Agent": "peptimind-research/1.0"}
        )
        try:
            with urllib.request.urlopen(request, timeout=300) as response:  # noqa: S310
                archive.write_bytes(response.read())
        except Exception as error:  # noqa: BLE001
            outcome.skipped_files.append(("весь архив", f"не скачан: {type(error).__name__}"))
            return outcome
    if not zipfile.is_zipfile(archive):
        outcome.skipped_files.append(("весь архив", "ответ не является zip-архивом"))
        return outcome
    archive_mb = archive.stat().st_size / 1024 / 1024
    if archive_mb > max_archive_mb:
        outcome.skipped_files.append(
            ("весь архив", f"{archive_mb:.0f} МБ больше порога {max_archive_mb} МБ")
        )
        print(f"  {pmcid}: архив {archive_mb:.0f} МБ — пропущен по порогу", flush=True)
        return outcome
    print(f"  {pmcid}: архив {archive_mb:.0f} МБ, разбираю", flush=True)

    seen: set[str] = set()
    with zipfile.ZipFile(archive) as bundle:
        for info in bundle.infolist():
            suffix = Path(info.filename).suffix.lower()
            member_mb = info.file_size / 1024 / 1024
            if member_mb > max_member_mb:
                outcome.skipped_files.append(
                    (info.filename, f"{member_mb:.0f} МБ больше порога {max_member_mb} МБ")
                )
                continue
            if suffix in NOT_DATA_SUFFIXES:
                outcome.not_data_files += 1
                continue
            try:
                if suffix == ".xlsx":
                    extracted = folder / Path(info.filename).name
                    if not extracted.exists():
                        extracted.write_bytes(bundle.read(info))
                    rows = _rows_from_xlsx(extracted)
                elif suffix in TEXT_SUFFIXES:
                    rows = _rows_from_csv(bundle.read(info))
                elif suffix == ".zip":
                    outcome.skipped_files.append((info.filename, "вложенный архив не раскрывается"))
                    continue
                else:
                    outcome.skipped_files.append((info.filename, f"формат {suffix or '—'}"))
                    continue
            except Exception as error:  # noqa: BLE001
                outcome.skipped_files.append((info.filename, f"ошибка разбора: {error}"))
                continue
            counted = scan_rows(rows, motif, outcome, seen)
            print(f"    {info.filename}: последовательностей {counted}", flush=True)
            if counted:
                outcome.parsed_files.append(f"{info.filename} ({counted})")
                outcome.sequences += counted
            else:
                outcome.skipped_files.append(
                    (info.filename, "нет столбцов с известными заголовками последовательностей")
                )
    outcome.distinct = len(seen)
    return outcome


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--motif", required=True, help="Мотив, например HAEE.")
    parser.add_argument("--pmcid", action="append", required=True, help="PMC-идентификатор.")
    parser.add_argument("--out", type=Path, required=True, help="Каталог для приложений.")
    parser.add_argument(
        "--max-archive-mb",
        type=int,
        default=DEFAULT_MAX_ARCHIVE_MB,
        help="Предел на размер приложения целиком; превышение идёт в НЕразобранные.",
    )
    parser.add_argument(
        "--max-member-mb",
        type=int,
        default=DEFAULT_MAX_MEMBER_MB,
        help="Предел на размер одной таблицы внутри архива.",
    )
    args = parser.parse_args()

    motif = args.motif.strip().upper()
    outcomes = [
        process(pmcid, motif, args.out, args.max_archive_mb, args.max_member_mb)
        for pmcid in args.pmcid
    ]

    total_sequences = 0
    total_hits = 0
    unparsed = 0
    not_data = 0
    print(f"Мотив «{motif}»; работ: {len(outcomes)}")
    for outcome in outcomes:
        print()
        print("=" * 72)
        print(
            f"{outcome.pmcid}: последовательностей {outcome.sequences} "
            f"(различных {outcome.distinct})"
        )
        if outcome.parsed_files:
            print("  разобрано: " + "; ".join(outcome.parsed_files[:6]))
        print(f"  начинающихся с «{motif}»: {len(outcome.starts_with_motif)}")
        for sequence in outcome.starts_with_motif[:10]:
            print(f"    {sequence[:50]}")
        if outcome.first_residue:
            top = " · ".join(f"{r} {n}" for r, n in outcome.first_residue.most_common(8))
            print(f"  первый остаток: {top}")
            print(f"  начинающихся с His: {outcome.first_residue.get('H', 0)}")
        if outcome.not_data_files:
            print(f"  пропущено не-данных (рисунки, PDF, видео): {outcome.not_data_files}")
        if outcome.skipped_files:
            print(f"  🔴 МОГЛИ быть данными, но не разобраны: {len(outcome.skipped_files)}")
            for name, reason in outcome.skipped_files[:8]:
                print(f"    {name}: {reason}")
        total_sequences += outcome.sequences
        total_hits += len(outcome.starts_with_motif)
        unparsed += len(outcome.skipped_files)
        not_data += outcome.not_data_files

    print()
    print("=" * 72)
    print(f"ИТОГО: последовательностей {total_sequences}, с мотивом в начале {total_hits}")
    print(f"Файлов, которые МОГЛИ быть данными и не разобраны: {unparsed}")
    print(f"Пропущено не-данных (рисунки, PDF, видео): {not_data}")
    if total_sequences == 0:
        print(
            "\nНЕ ИЗМЕРЕНО: ни одной последовательности не прочитано. «Ноль находок» здесь "
            "означает отсутствие проверки, а не отсутствие явления.",
            file=sys.stderr,
        )
        return 2
    print(
        "\nКак это читать. Ноль находок при большом числе неразобранных файлов — слабое\n"
        "утверждение: проверено лишь то, что разобрано. И даже полный разбор опровергает\n"
        "только узкое следствие «есть белок, чей наблюдаемый N-конец начинается с мотива»:\n"
        "свободный короткий пептид в такие списки не попадает никогда."
    )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
