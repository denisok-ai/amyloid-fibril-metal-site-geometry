#!/usr/bin/env python
"""R31: сверка положений карбоксилатных кислородов с плотностью карт EMDB.

Главный невыполненный долг серии: все её числа держатся на положениях боковых цепей при
2,4-4,0 Å, а при разрешении 2,3-3,4 Å карта таких положений не определяет - их ставит
уточнение. Прямое свидетельство: 5O3L и 5O3T, два полиморфа одной работы на одном
материале при одном разрешении, дают для Asp314-Glu372 4,98 и 2,61 Å.

Библиотеки чтения карт (mrcfile, gemmi) в окружении нет, поэтому формат MRC/CCP4
разбирается здесь напрямую. Разбор проверяется заслоном, который МОЖЕТ упасть: среднее и
СКО массива должны совпасть с объявленными в заголовке, а медиана z по атомам CA - быть не
ниже пятикратной медианы z по фону. При неверном преобразовании координат атомы попали бы
в шум, и второе условие упало бы.

Предрегистрация: `docs/research/2026-12-27-r31-prereg-map-density.md`.

Запуск:

    python scripts/measure_map_density.py --work-dir /root/r31work --out-json /root/r31.json
"""

from __future__ import annotations

import argparse
import gzip
import json
import socket
import statistics
import struct
import time
import urllib.request
from pathlib import Path

# Записи с укладками, где внутрицепочечная пара 314/372 есть (альцгеймеровская,
# травматическая), и «нулевые» укладки для сравнения. EMDB и разрешение взяты из RCSB.
ENTRIES = [
    ("5O3L", "EMD-3741", 3.4, "alzheimer", "ПГФ, Fitzpatrick 2017 — O–O 4,98 Å, порог НЕ проходит"),
    ("5O3T", "EMD-3743", 3.4, "alzheimer", "ПФ, та же работа, тот же материал — O–O 2,61 Å"),
    ("6HRE", "EMD-0259", 3.2, "alzheimer", "O–O 3,65 Å"),
    ("6HRF", "EMD-0260", 3.3, "alzheimer", "O–O 3,10 Å"),
    ("6NWP", "EMD-0527", 2.3, "cte", "ХТЭ тип I — лучшее разрешение корпуса"),
    ("6NWQ", "EMD-0528", 3.4, "cte", "ХТЭ тип II — O–O 2,92 Å"),
    ("6GX5", "EMD-0077", 3.2, "pick", "болезнь Пика — внутрицепочечной пары нет"),
    ("6TJO", "EMD-10512", 3.2, "cbd", "кортикобазальная — внутрицепочечной пары нет"),
    ("7P65", "EMD-13218", 2.7, "psp", "надъядерный паралич"),
    ("7P66", "EMD-13219", 3.0, "ggt", "глобулярная глиальная"),
    ("7P6D", "EMD-13226", 3.3, "agd", "аргирофильные зёрна"),
]

PAIR = {314: ("OD1", "OD2"), 372: ("OE1", "OE2")}
BACKBONE = ("N", "CA", "C", "O")
# files.wwpdb.org отдаёт карты со скоростью ~128 Б/с при коде 200 (проверено 27.12): закачка
# выглядит зависанием и оставляет огрызок. Зеркало EBI отдаёт те же файлы на 1,3 МБ/с.
EMDB_URL = "https://ftp.ebi.ac.uk/pub/databases/emdb/structures/{e}/map/{f}.map.gz"


def fetch(url: str, dest: Path) -> Path:
    """Качаем во временный файл и переименовываем только после успеха.

    Иначе оборванная закачка оставляет файл-огрызок, который при следующем запуске
    переиспользуется как готовый (так и вышло на первом прогоне: EOFError в gzip).
    """
    if dest.exists() and dest.stat().st_size > 0:
        return dest
    dest.parent.mkdir(parents=True, exist_ok=True)
    part = dest.with_suffix(dest.suffix + ".part")
    last = None
    for attempt in range(1, 4):  # карты по 15-17 МБ рвались на первой попытке
        try:
            urllib.request.urlretrieve(url, part)
            if part.stat().st_size == 0:
                raise OSError("пустая закачка")
            part.rename(dest)
            return dest
        except Exception as exc:  # noqa: BLE001
            last = exc
            part.unlink(missing_ok=True)
            print(f"    попытка {attempt} не удалась: {type(exc).__name__}", flush=True)
            time.sleep(5 * attempt)
    raise OSError(f"закачка не удалась после трёх попыток: {url} ({last})")


class Map:
    """Минимальный разбор MRC/CCP4. Заголовок — 1024 байта, далее расширенный и данные."""

    def __init__(self, path: Path):
        import numpy as np

        raw = gzip.open(path, "rb").read() if path.suffix == ".gz" else path.read_bytes()
        h = raw[:1024]
        ints = struct.unpack("<10i", h[0:40])
        self.nx, self.ny, self.nz, self.mode = ints[0], ints[1], ints[2], ints[3]
        self.nstart = (ints[4], ints[5], ints[6])
        self.m = (ints[7], ints[8], ints[9])
        self.cella = struct.unpack("<3f", h[40:52])
        self.mapc, self.mapr, self.maps = struct.unpack("<3i", h[64:76])
        self.dmin, self.dmax, self.dmean = struct.unpack("<3f", h[76:88])
        self.nsymbt = struct.unpack("<i", h[92:96])[0]
        self.origin = struct.unpack("<3f", h[196:208])
        self.rms = struct.unpack("<f", h[216:220])[0]

        dtype = {0: np.int8, 1: np.int16, 2: np.float32, 6: np.uint16}.get(self.mode)
        if dtype is None:
            raise ValueError(f"неподдерживаемый MODE={self.mode}")
        body = raw[1024 + self.nsymbt :]
        n = self.nx * self.ny * self.nz
        arr = np.frombuffer(body[: n * np.dtype(dtype).itemsize], dtype=dtype).astype(np.float32)
        # Данные идут как [секции][строки][столбцы]; оси столбцов/строк/секций задаёт MAPC/MAPR/MAPS
        self.data = arr.reshape(self.nz, self.ny, self.nx)
        self.voxel = tuple(self.cella[i] / self.m[i] if self.m[i] else 1.0 for i in range(3))
        # Начало координат: ORIGIN (MRC2000), иначе NSTART * размер вокселя
        axes = (self.mapc - 1, self.mapr - 1, self.maps - 1)
        if any(abs(v) > 1e-6 for v in self.origin):
            self.org = self.origin
        else:
            org = [0.0, 0.0, 0.0]
            for i, ax in enumerate(axes):
                org[ax] = self.nstart[i] * self.voxel[ax]
            self.org = tuple(org)
        self.axes = axes

    def value(self, xyz) -> float:
        """Трилинейная интерполяция значения карты в декартовой точке."""
        import numpy as np

        # Индексы вдоль осей карты (столбец, строка, секция) в порядке MAPC/MAPR/MAPS
        g = []
        for i, ax in enumerate(self.axes):
            g.append(float((xyz[ax] - self.org[ax]) / self.voxel[ax] - self.nstart[i]))
        c, r, s = g
        dims = (self.nx, self.ny, self.nz)
        if not all(0 <= v <= dims[i] - 1 for i, v in enumerate((c, r, s))):
            return float("nan")
        c0, r0, s0 = int(c), int(r), int(s)
        fc, fr, fs = c - c0, r - r0, s - s0
        c1 = min(c0 + 1, self.nx - 1)
        r1 = min(r0 + 1, self.ny - 1)
        s1 = min(s0 + 1, self.nz - 1)
        d = self.data
        out = 0.0
        for si, ws in ((s0, 1 - fs), (s1, fs)):
            for ri, wr in ((r0, 1 - fr), (r1, fr)):
                for ci, wc in ((c0, 1 - fc), (c1, fc)):
                    out += float(d[si, ri, ci]) * ws * wr * wc
        return float(out) if not np.isnan(out) else float("nan")


def main() -> int:  # noqa: C901
    import numpy as np
    from Bio.PDB import MMCIFParser

    ap = argparse.ArgumentParser()
    ap.add_argument("--work-dir", required=True)
    ap.add_argument("--out-json", required=True)
    ap.add_argument("--background-points", type=int, default=20000)
    args = ap.parse_args()

    socket.setdefaulttimeout(120)  # иначе медленный источник вешает прогон без следа
    work = Path(args.work_dir)
    rng = np.random.default_rng(20261227)
    results, halted = [], []

    for pdb_id, emdb, res, fold, note in ENTRIES:
        try:
            cif = Path("/root/r25work/cif") / f"{pdb_id}.cif"
            if not cif.exists():
                cif = fetch(f"https://files.rcsb.org/download/{pdb_id}.cif", work / f"{pdb_id}.cif")
            mp = fetch(
                EMDB_URL.format(e=emdb, f="emd_" + emdb.split("-")[1]),
                work / f"{emdb}.map.gz",
            )
            m = Map(mp)
            model = next(iter(MMCIFParser(QUIET=True).get_structure(pdb_id, str(cif))))

            # --- заслон 1: массив против заголовка
            a_mean, a_rms = float(m.data.mean()), float(m.data.std())
            ok_header = (
                abs(a_mean - m.dmean) <= 0.01 * max(abs(m.dmean), 1e-9) + 1e-6
                and abs(a_rms - m.rms) <= 0.01 * max(abs(m.rms), 1e-9) + 1e-6
            )

            atoms = [a for a in model.get_atoms() if a.element != "H"]
            coords = np.array([a.get_coord() for a in atoms])

            # --- фон: случайные точки бокса дальше 5 Å от любого атома модели
            lo = coords.min(axis=0) - 10.0
            hi = coords.max(axis=0) + 10.0
            pts = rng.uniform(lo, hi, size=(args.background_points, 3))
            keep = []
            for p in pts:
                if np.min(np.linalg.norm(coords - p, axis=1)) > 5.0:
                    v = m.value(p)
                    if not np.isnan(v):
                        keep.append(v)
            if len(keep) < 200:
                halted.append({"entry_id": pdb_id, "why": f"фоновых точек всего {len(keep)}"})
                continue
            bg_mean, bg_sd = statistics.fmean(keep), statistics.stdev(keep)
            if bg_sd < 0.02 * abs(m.rms):
                halted.append(
                    {
                        "entry_id": pdb_id,
                        "why": "ЗАСЛОН: карта маскирована — фон вне модели обнулён, z не определён",
                        "background_sd": round(bg_sd, 8),
                        "header_rms": round(m.rms, 6),
                    }
                )
                continue

            def zf(v, mu=bg_mean, sd=bg_sd):
                return (v - mu) / sd if sd else float("nan")

            # --- эталон: все CA
            ca_z = [
                zf(m.value(a.get_coord()))
                for a in atoms
                if a.get_id() == "CA" and not np.isnan(m.value(a.get_coord()))
            ]
            bg_z = [zf(v) for v in keep]
            med_ca = statistics.median(ca_z) if ca_z else float("nan")
            med_bg = statistics.median([abs(v) for v in bg_z])
            # --- заслон 2: атомы модели должны быть много выше шума
            ok_atoms = bool(ca_z) and med_ca >= 5.0 * max(med_bg, 1e-9)

            if not (ok_header and ok_atoms):
                halted.append(
                    {
                        "entry_id": pdb_id,
                        "why": "ЗАСЛОН: разбор карты не подтверждён",
                        "header_ok": bool(ok_header),
                        "atoms_ok": bool(ok_atoms),
                        "array_mean": round(a_mean, 6),
                        "header_dmean": round(m.dmean, 6),
                        "array_rms": round(a_rms, 6),
                        "header_rms": round(m.rms, 6),
                        "median_z_CA": round(med_ca, 2),
                        "median_abs_z_background": round(med_bg, 3),
                    }
                )
                continue

            # --- сами замеры: остов и карбоксилаты остатков 314 и 372
            bb_z, ox_z, mids, found = [], [], [], 0
            for chain in model:
                picked = {}
                for num in PAIR:
                    try:
                        picked[num] = chain[(" ", num, " ")]
                    except KeyError:
                        pass
                if len(picked) < 2:
                    continue
                found += 1
                for num, residue in picked.items():
                    for nm in BACKBONE:
                        if nm in residue:
                            v = zf(m.value(residue[nm].get_coord()))
                            if not np.isnan(v):
                                bb_z.append(v)
                    for nm in PAIR[num]:
                        if nm in residue:
                            v = zf(m.value(residue[nm].get_coord()))
                            if not np.isnan(v):
                                ox_z.append(v)
                # середина ближайшей пары кислородов — проверка на мостиковую плотность
                xs = [picked[314][n].get_coord() for n in PAIR[314] if n in picked[314]]
                ys = [picked[372][n].get_coord() for n in PAIR[372] if n in picked[372]]
                if xs and ys:
                    best = min(
                        ((x, y, float(np.linalg.norm(x - y))) for x in xs for y in ys),
                        key=lambda t: t[2],
                    )
                    v = zf(m.value((best[0] + best[1]) / 2.0))
                    if not np.isnan(v):
                        mids.append({"z": round(v, 2), "oo": round(best[2], 2)})

            results.append(
                {
                    "entry_id": pdb_id,
                    "emdb": emdb,
                    "resolution": res,
                    "fold": fold,
                    "note": note,
                    "chains_with_both": found,
                    "median_z_CA": round(med_ca, 2),
                    "median_abs_z_background": round(med_bg, 3),
                    "median_z_backbone_314_372": round(statistics.median(bb_z), 2)
                    if bb_z
                    else None,
                    "median_z_carboxyl_O": round(statistics.median(ox_z), 2) if ox_z else None,
                    "n_backbone": len(bb_z),
                    "n_carboxyl": len(ox_z),
                    "median_z_midpoint": round(statistics.median([x["z"] for x in mids]), 2)
                    if mids
                    else None,
                    "median_oo": round(statistics.median([x["oo"] for x in mids]), 2)
                    if mids
                    else None,
                }
            )
            print(
                "  {:<6} {:<10} {} Å  CA z={:<6} остов z={:<7} O z={:<7} середина z={}".format(
                    pdb_id,
                    emdb,
                    res,
                    results[-1]["median_z_CA"],
                    results[-1]["median_z_backbone_314_372"],
                    results[-1]["median_z_carboxyl_O"],
                    results[-1]["median_z_midpoint"],
                ),
                flush=True,
            )
        except Exception as exc:  # noqa: BLE001
            halted.append({"entry_id": pdb_id, "why": f"{type(exc).__name__}: {exc}"})
            print(f"  {pdb_id}: НЕ ИЗМЕРЕНА ({type(exc).__name__}: {exc})", flush=True)

    Path(args.out_json).write_text(
        json.dumps({"results": results, "halted": halted}, ensure_ascii=False, indent=2),
        encoding="utf-8",
    )
    print(f"\nизмерено {len(results)}, не измерено {len(halted)}", flush=True)
    if halted:
        print(json.dumps(halted, ensure_ascii=False, indent=2), flush=True)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
