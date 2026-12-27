#!/usr/bin/env python
"""Геометрия цинк-связывающего мотива в структуре: может ли сайт координировать ион.

**Откуда вопрос.** Отбор по 23 носителям мотива `EVHH` (R4) оставил три не-амилоидных
кандидата в off-target, и самый серьёзный — `GHR`: его мотив на позиции 71 лежит в цепи
19..256 «Growth hormone-binding protein», которая аннотирована как `Secreted`, то есть
сайт оказывается в том же компартменте, где циркулирует пептид. Но у `GHR`
**аннотированной координации цинка нет вовсе**, а вопрос именно в том, может ли сайт её
обеспечить. Аннотация на это не отвечает — отвечает геометрия.

🔴 **Почему здесь НЕ докинг.** Докинг пептида отвечает на вопрос «как садится лиганд в
готовый карман». У `GHR` в структуре иона цинка нет, и докинг в апо-сайт ответил бы на
другой, более слабый вопрос. Нужный вопрос — способен ли сайт координировать ион, а это
задача о расположении остатков.

**Что измеряется и почему именно это.** В сайте, где цинк держат два гистидина,
координацию обеспечивают азоты имидазола (`ND1`/`NE2`) на расстоянии около 2,0–2,2 Å от
иона. Но боковые цепи гистидина **вращаются**, поэтому расстояние между азотами в
апо-структуре ничего не доказывает: оно меняется при повороте. Жёстче задана **основная
цепь**, поэтому меряется:

* `CB`–`CB` между двумя гистидинами мотива. 🔴 **Для СОСЕДНЕЙ пары (i, i+1) эта
  величина критерием не является, и это установлено замером, а не рассуждением:** по
  четырём белкам с мотивом `EVHH` вышло 5,26 · 5,56 · 5,98 · 6,25 Å при эталонном
  цинковом сайте 5,35 Å. У пары i, i+1 расстояние задано геометрией пептидной связи, а
  не укладкой, поэтому ориентир она проходит всегда — то есть «заслон», пропускающий
  всё. Для несоседних остатков величина осмысленна и печатается с ориентиром;
* `CA`–`CA` — то же, ещё грубее и ещё жёстче;
* расстояния азотов имидазола до иона металла, если ион в структуре есть;
* грубая оценка зарытости: сколько тяжёлых атомов белка лежит в радиусе 8 Å от азотов.
  Чем больше — тем сайт глубже внутри. Это **не** площадь доступной поверхности, и так и
  подписано: настоящий расчёт требует DSSP/Shrake-Rupley, которых здесь нет.

**Эталон обязателен.** Числа «CB–CB 6,2 Å» сами по себе ничего не значат. Поэтому тот же
замер делается на структуре, где цинк действительно связан этим мотивом, и сравнение
идёт с ней. Для `EVHH` это `1ZE9` — «Zinc-binding domain of Alzheimer's disease amyloid
beta-peptide complexed with a zinc (II) cation».

**Чего скрипт НЕ делает.** Не предсказывает связывание и не считает энергию. Не учитывает
воду, pH и партнёров. Не учитывает подвижность основной цепи: вывод «геометрия не
подходит» верен для взятой структуры, а не для всех состояний белка. Для ЯМР-ансамбля
берётся одна модель, и это сказано в выводе.

Запуск:

    python scripts/measure_motif_site_geometry.py --pdb 1ZE9 --motif EVHH --metal ZN
    python scripts/measure_motif_site_geometry.py --pdb 1AXI --motif EVHH --chain B
"""

from __future__ import annotations

import argparse
import math
import statistics
import sys
import urllib.request
from dataclasses import dataclass, field
from pathlib import Path

RCSB_URL = "https://files.rcsb.org/download/{pdb}.pdb"
THREE_TO_ONE = {
    "ALA": "A",
    "ARG": "R",
    "ASN": "N",
    "ASP": "D",
    "CYS": "C",
    "GLN": "Q",
    "GLU": "E",
    "GLY": "G",
    "HIS": "H",
    "ILE": "I",
    "LEU": "L",
    "LYS": "K",
    "MET": "M",
    "PHE": "F",
    "PRO": "P",
    "SER": "S",
    "THR": "T",
    "TRP": "W",
    "TYR": "Y",
    "VAL": "V",
    "MSE": "M",
    "HID": "H",
    "HIE": "H",
    "HIP": "H",
}
IMIDAZOLE_NITROGENS = ("ND1", "NE2")
# Ориентиры для сайта, где цинк держат два гистидина. Выведены из геометрии координации:
# Zn–N около 2,1 Å, угол N–Zn–N в тетраэдре около 100–110°, отсюда N···N около 3,2–3,5 Å,
# а CB–CB у реальных His2-сайтов лежит в районе 5–8 Å. Это ОРИЕНТИР для чтения чисел, а
# не порог для вердикта: вердикт даёт сравнение с эталонной структурой.
CB_CB_HINT = (4.5, 8.5)


@dataclass
class Residue:
    chain: str
    number: int
    insertion: str
    name: str
    atoms: dict[str, tuple[float, float, float]] = field(default_factory=dict)

    @property
    def label(self) -> str:
        return f"{self.name}{self.number}{self.insertion.strip()}{self.chain}"


def _plddt_if_predicted(path: Path) -> dict[int, float]:
    """pLDDT по остаткам, если файл — модель AlphaFold. Иначе пустой словарь.

    Признак предсказанной модели — строка `ALPHAFOLD` в заголовке. Брать B-фактор без
    этой проверки нельзя: у кристаллической структуры там настоящий B-фактор, и
    печатать его как «уверенность» значило бы выдать одно за другое.
    """
    text = path.read_text(encoding="utf-8", errors="replace")
    head = text[:4000].upper()
    if "ALPHAFOLD" not in head:
        return {}
    values: dict[int, float] = {}
    for line in text.splitlines():
        if line.startswith("ATOM") and line[12:16].strip() == "CA":
            try:
                values[int(line[22:26])] = float(line[60:66])
            except ValueError:
                continue
    return values


def fetch_pdb(pdb_id: str, workdir: Path) -> Path:
    destination = workdir / f"{pdb_id.upper()}.pdb"
    if destination.exists():
        return destination
    workdir.mkdir(parents=True, exist_ok=True)
    url = RCSB_URL.format(pdb=pdb_id.upper())
    request = urllib.request.Request(url, headers={"User-Agent": "peptimind-research/1.0"})
    with urllib.request.urlopen(request, timeout=120) as response:  # noqa: S310
        destination.write_bytes(response.read())
    return destination


def parse(path: Path) -> tuple[list[Residue], list[Residue], int]:
    """Остатки полимера, гетероатомы и число моделей. Берётся ПЕРВАЯ модель.

    Первая, а не усреднение: усреднять координаты ЯМР-ансамбля нельзя — получится
    молекула, которой не существует ни в одном состоянии.
    """
    residues: dict[tuple[str, int, str], Residue] = {}
    hetero: dict[tuple[str, int, str], Residue] = {}
    models = 0
    stop = False
    for line in path.read_text(encoding="utf-8", errors="replace").splitlines():
        if line.startswith("MODEL"):
            models += 1
            if models > 1:
                stop = True
        if stop:
            continue
        if not line.startswith(("ATOM", "HETATM")):
            continue
        name = line[17:20].strip()
        atom = line[12:16].strip()
        chain = line[21:22]
        try:
            number = int(line[22:26])
            x, y, z = float(line[30:38]), float(line[38:46]), float(line[46:54])
        except ValueError:
            continue
        insertion = line[26:27]
        key = (chain, number, insertion)
        bucket = residues if (line.startswith("ATOM") or name in THREE_TO_ONE) else hetero
        target = bucket.setdefault(key, Residue(chain, number, insertion, name))
        # Альтернативные локации: берётся первая встреченная, чтобы не смешивать
        # координаты двух конформаций одного атома в одно расстояние.
        target.atoms.setdefault(atom, (x, y, z))
    ordered = sorted(residues.values(), key=lambda r: (r.chain, r.number, r.insertion))
    return ordered, list(hetero.values()), max(models, 1)


def distance(a: tuple[float, float, float], b: tuple[float, float, float]) -> float:
    return math.sqrt(sum((p - q) ** 2 for p, q in zip(a, b, strict=True)))


def find_motif(residues: list[Residue], motif: str, chain: str | None) -> list[list[Residue]]:
    """Все вхождения мотива в НАБЛЮДАЕМОЙ последовательности, по цепям.

    Именно в наблюдаемой: в кристалле часть остатков не видна, и искать мотив в SEQRES
    значило бы найти его там, где координат нет.
    """
    found: list[list[Residue]] = []
    by_chain: dict[str, list[Residue]] = {}
    for residue in residues:
        if chain and residue.chain != chain:
            continue
        by_chain.setdefault(residue.chain, []).append(residue)
    for items in by_chain.values():
        letters = "".join(THREE_TO_ONE.get(r.name, "X") for r in items)
        start = letters.find(motif)
        while start != -1:
            found.append(items[start : start + len(motif)])
            start = letters.find(motif, start + 1)
    return found


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--pdb", default=None, help="Код PDB, например 1ZE9.")
    parser.add_argument(
        "--file",
        type=Path,
        default=None,
        help=(
            "Локальная структура вместо скачивания из RCSB — например модель AlphaFold. "
            "Для предсказанной модели обязательно смотри pLDDT (колонка B-фактора): "
            "геометрия участка с низкой уверенностью доводом не является."
        ),
    )
    parser.add_argument("--motif", required=True, help="Мотив, например EVHH.")
    parser.add_argument("--chain", default=None, help="Ограничить одной цепью.")
    parser.add_argument("--metal", default=None, help="Код иона, например ZN.")
    parser.add_argument("--workdir", type=Path, default=Path("/tmp/pdb_cache"))
    args = parser.parse_args()

    motif = args.motif.strip().upper()
    if args.file is None and args.pdb is None:
        print("Нужен --pdb (скачать из RCSB) или --file (локальная структура).", file=sys.stderr)
        return 1
    path = args.file if args.file is not None else fetch_pdb(args.pdb, args.workdir)
    if not path.exists():
        print(f"Нет файла: {path}", file=sys.stderr)
        return 1
    source = args.pdb.upper() if args.file is None else path.name
    residues, hetero, models = parse(path)
    print(
        f"Структура {source}: остатков с координатами {len(residues)}, "
        f"гетерогрупп {len(hetero)}, моделей в файле {models}"
    )
    plddt = _plddt_if_predicted(path)
    if plddt:
        print(
            "  ⚠️ это ПРЕДСКАЗАННАЯ модель (в колонке B-фактора pLDDT, медиана "
            f"{statistics.median(list(plddt.values())):.1f}). Геометрия участка с низкой "
            "уверенностью доводом не является."
        )
    if models > 1:
        print("  ⚠️ взята ПЕРВАЯ модель ансамбля; геометрия в других моделях может отличаться.")

    metals = [h for h in hetero if args.metal and h.name.upper() == args.metal.upper()]
    if args.metal:
        print(f"  ионов {args.metal.upper()} в структуре: {len(metals)}")

    occurrences = find_motif(residues, motif, args.chain)
    print(f"  вхождений мотива «{motif}» в наблюдаемой последовательности: {len(occurrences)}")
    if not occurrences:
        print(
            "\nНЕ ИЗМЕРЕНО: мотива нет среди остатков с координатами. Возможные причины: "
            "участок не разрешён в структуре, другая цепь, другой диапазон.",
            file=sys.stderr,
        )
        return 2

    verdicts: list[tuple[str, float | None]] = []
    for index, window in enumerate(occurrences, start=1):
        histidines = [r for r in window if r.name in {"HIS", "HID", "HIE", "HIP"}]
        span = " · ".join(r.label for r in window)
        print()
        print("=" * 72)
        print(f"Вхождение {index}: {span}")
        print("=" * 72)
        if len(histidines) < 2:
            print(f"  гистидинов в мотиве меньше двух ({len(histidines)}) — пара не образуется")
            verdicts.append((span, None))
            continue
        first, second = histidines[0], histidines[1]

        cb_cb = None
        adjacent = abs(first.number - second.number) == 1 and first.chain == second.chain
        if "CB" in first.atoms and "CB" in second.atoms:
            cb_cb = distance(first.atoms["CB"], second.atoms["CB"])
            low, high = CB_CB_HINT
            inside = low <= cb_cb <= high
            print(f"  CB–CB между {first.label} и {second.label}: {cb_cb:.2f} Å")
            if adjacent:
                # 🔴 Замер 20.11 отозвал эту величину как критерий для СОСЕДНИХ
                # гистидинов. У пары i, i+1 расстояние CB–CB задано геометрией
                # пептидной связи, а не укладкой: по четырём белкам с мотивом EVHH
                # вышло 5,26 · 5,56 · 5,98 · 6,25 Å при эталонном сайте 5,35 Å. Величина
                # лежит в ориентире ВСЕГДА и потому не различает ничего. Печатать её с
                # пометкой «в ориентире» значило бы выдать заслон, который пропускает всё.
                print(
                    "    🔴 гистидины СОСЕДНИЕ (i, i+1): для такой пары CB–CB задано "
                    "геометрией пептидной связи, а не укладкой, и критерием НЕ является. "
                    f"Ориентир {low}–{high} Å такая пара проходит всегда."
                )
            else:
                print(
                    f"    {'в ориентире' if inside else 'ВНЕ ориентира'} {low}–{high} Å "
                    "(ориентир осмыслен только для несоседних остатков)"
                )
        else:
            print("  CB хотя бы у одного гистидина не разрешён — главную величину не считаем")
        if "CA" in first.atoms and "CA" in second.atoms:
            print(f"  CA–CA: {distance(first.atoms['CA'], second.atoms['CA']):.2f} Å")

        pairs = []
        for name_a in IMIDAZOLE_NITROGENS:
            for name_b in IMIDAZOLE_NITROGENS:
                if name_a in first.atoms and name_b in second.atoms:
                    pairs.append(
                        (
                            f"{first.label}:{name_a} — {second.label}:{name_b}",
                            distance(first.atoms[name_a], second.atoms[name_b]),
                        )
                    )
        if pairs:
            closest = min(pairs, key=lambda item: item[1])
            print(f"  ближайшая пара азотов имидазола: {closest[0]} = {closest[1]:.2f} Å")
            print(
                "    (величина зависит от поворота боковых цепей и доводом сама по себе "
                "не является"
                + (
                    "; CB–CB для соседней пары тоже не довод, см. выше)"
                    if adjacent
                    else "; читать вместе с CB–CB)"
                )
            )

        for metal in metals:
            metal_atom = next(iter(metal.atoms.values()))
            contacts = [
                (f"{residue.label}:{atom}", distance(coords, metal_atom))
                for residue in (first, second)
                for atom, coords in residue.atoms.items()
                if atom in IMIDAZOLE_NITROGENS
            ]
            if contacts:
                nearest = min(contacts, key=lambda item: item[1])
                print(f"  до иона {metal.label}: ближайший азот {nearest[0]} = {nearest[1]:.2f} Å")
                coordinating = [c for c in contacts if c[1] <= 2.6]
                print(
                    f"    координирующих азотов (≤2,6 Å): {len(coordinating)}"
                    + (
                        " — " + ", ".join(f"{n} {d:.2f}" for n, d in coordinating)
                        if coordinating
                        else ""
                    )
                )

        # Грубая зарытость: соседи в радиусе 8 Å. Не SASA, и так подписано.
        probes = [
            coords
            for residue in (first, second)
            for atom, coords in residue.atoms.items()
            if atom in IMIDAZOLE_NITROGENS
        ]
        if not probes:
            # 🔴 Без этой ветки печаталось «0 атомов в радиусе 8 Å», и это читалось как
            # «сайт полностью открыт». На самом деле ноль означал, что зондов нет вовсе:
            # боковые цепи гистидинов в структуре не разрешены. Число есть, смысла нет —
            # ровно тот класс дефекта, который в проекте ловится отдельно.
            print("  зарытость НЕ ИЗМЕРЕНА: азоты имидазола не разрешены в структуре")
            for residue in (first, second):
                absent = sorted(set(IMIDAZOLE_NITROGENS) - set(residue.atoms))
                present = ", ".join(sorted(residue.atoms)) or "ни одного"
                print(f"    {residue.label}: нет {', '.join(absent)}; разрешены: {present}")
            print(
                "    Это не «сайт открыт» и не «сайт закрыт» — это отсутствие данных. "
                "Участок неупорядочен, и статического вердикта по нему быть не может."
            )
        else:
            neighbours = 0
            own = {id(first), id(second)}
            for residue in residues:
                if id(residue) in own:
                    continue
                for coords in residue.atoms.values():
                    if any(distance(coords, probe) <= 8.0 for probe in probes):
                        neighbours += 1
            print(f"  тяжёлых атомов белка в радиусе 8 Å от азотов имидазола: {neighbours}")
            print(
                "    (грубая оценка зарытости, НЕ площадь доступной поверхности: настоящий "
                "расчёт требует DSSP или Шрейка–Рупли)"
            )
        if plddt:
            confidences = [plddt.get(r.number) for r in window]
            shown = " · ".join("—" if v is None else f"{v:.1f}" for v in confidences)
            print(f"  pLDDT по остаткам мотива: {shown}")
            unreliable = [v for v in confidences if v is not None and v < 70]
            if unreliable:
                print(
                    "    🔴 часть остатков ниже 70 — для этого участка модель не является "
                    "основанием ни «за», ни «против»."
                )
        verdicts.append((span, cb_cb))

    print()
    print("=" * 72)
    print("КАК ЭТО ЧИТАТЬ")
    print("=" * 72)
    print(
        "Числа сравниваются с ЭТАЛОННОЙ структурой, где цинк действительно связан этим\n"
        "мотивом, а не с ориентиром в коде: ориентир нужен, чтобы заметить явно\n"
        "несовместимую геометрию, а не чтобы выносить вердикт. Прогон без эталона —\n"
        "это один столбец таблицы, и выводов по нему делать нельзя."
    )
    measured = [value for _, value in verdicts if value is not None]
    if measured:
        print("\nCB–CB по вхождениям: " + ", ".join(f"{v:.2f} Å" for v in measured))
        print(
            "Для мотивов с ДВУМЯ СОСЕДНИМИ гистидинами (как EVHH) это число не\n"
            "различает сайты: оно задано основной цепью. Различать пробуй зарытостью\n"
            "и расстояниями до иона, если ион в структуре есть."
        )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
