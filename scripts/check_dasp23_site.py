"""Апостериорная добавка R10: выживает ли сайт при D-изомеризации Asp23.

Остаток записан гетероатомом `DAS` (D-аспартат), поэтому читатель стандартных остатков
его не видит. Здесь он разбирается отдельно: атомы те же (OD1/OD2), меняется только
хиральность Cα.
"""

import importlib.util
import os
import sys
import tempfile
from pathlib import Path

import numpy as np
from Bio.PDB.SASA import ShrakeRupley

SCRIPT_DIR = Path(__file__).resolve().parent

spec = importlib.util.spec_from_file_location("r8", SCRIPT_DIR / "measure_fibril_metal_sites.py")
r8 = importlib.util.module_from_spec(spec)
sys.modules["r8"] = r8
spec.loader.exec_module(r8)

# Рабочая папка для скачанных структур: переопределяется переменной окружения, иначе
# временный каталог. Зашивать сюда домашний каталог автора нельзя — в проекте стоит
# заслон `tests/test_no_author_specific_paths.py`, и он ловит это падением набора.
WORK = Path(os.environ.get("PEPTIMIND_WORK_DIR") or Path(tempfile.gettempdir()) / "pm-r8")

for pid in ("9JAZ", "9JB0", "9JB1", "9JB2"):
    model, _ = r8.load_model(r8.fetch_cif(pid, WORK))
    sr = ShrakeRupley()
    sr.compute(model, level="R")
    best = None
    for chain in model:
        glu = das = None
        for res in chain:
            name = res.get_resname().upper()
            if name == "GLU" and res.id[1] == 22:
                glu = res
            if name == "DAS" and res.id[1] == 23:
                das = res
        if glu is None or das is None:
            continue
        ox_g = [glu[a] for a in ("OE1", "OE2") if a in glu]
        ox_d = [das[a] for a in ("OD1", "OD2") if a in das]
        if not ox_g or not ox_d:
            continue
        oo = min(float(np.linalg.norm(x.get_coord() - y.get_coord())) for x in ox_g for y in ox_d)
        cb = (
            float(np.linalg.norm(glu["CB"].get_coord() - das["CB"].get_coord()))
            if "CB" in glu and "CB" in das
            else None
        )
        rel_g = glu.sasa / r8.MAX_ASA["GLU"]
        rel_d = das.sasa / r8.MAX_ASA["ASP"]
        cand = (oo, cb, rel_g, rel_d, chain.id)
        if best is None or cand[0] < best[0]:
            best = cand
    if best:
        oo, cb, rg, rd, ch = best
        ok = oo <= 6.0 and min(rg, rd) >= 0.25
        print(
            f"{pid} цепь {ch}: O–O {oo:.2f} Å, CB–CB {cb:.2f} Å, rel.SASA Glu22 {rg:.2f} / "
            f"D-Asp23 {rd:.2f} → сайт {'ЕСТЬ' if ok else 'нет'}"
        )
    else:
        print(f"{pid}: пара не собрана (нет Glu22 или DAS23 с нужными атомами)")
