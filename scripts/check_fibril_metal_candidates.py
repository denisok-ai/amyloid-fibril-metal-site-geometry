"""Часть А строго: каждая запись-кандидат с металлом проверяется НАШИМ критерием фибриллы.

Названия не читаются: решает геометрия стопки (эквивалентные цепи, шаг 4,4-5,2 A, СКО < 1,0 A) —
тот же критерий, которым серия отбирала фибриллы в R8.
"""

import importlib.util
import json
import sys
from pathlib import Path

SCRIPT_DIR = Path(__file__).resolve().parent


def load_r8():
    spec = importlib.util.spec_from_file_location(
        "r8_helpers", SCRIPT_DIR / "measure_fibril_metal_sites.py"
    )
    m = importlib.util.module_from_spec(spec)
    sys.modules["r8_helpers"] = m
    spec.loader.exec_module(m)
    return m


r8 = load_r8()
work = Path(sys.argv[1])
cands = json.loads(Path(sys.argv[2]).read_text(encoding="utf-8"))
ids = sorted(cands)
print(f"кандидатов с металлом: {len(ids)}", flush=True)

rows = []
fibrils = []
for n, pdb_id in enumerate(ids, 1):
    try:
        cif = work / "cif" / f"{pdb_id}.cif"
        if not cif.exists():
            cif = r8.fetch_cif(pdb_id, work)
        model, _ = r8.load_model(cif)
        if model is None:
            continue
        stack = r8.classify_stack(model)
        row = {
            "entry_id": pdb_id,
            "metals": cands[pdb_id],
            "is_fibril": stack["is_fibril"],
            "stack_edges": stack["stack_edges"],
            "chains_in_stack": stack["chains_in_stack"],
            "rise": stack["rise_values"],
        }
        rows.append(row)
        if row["is_fibril"]:
            fibrils.append(row)
            print(f"  !!! {pdb_id} ПРОШЛА критерий фибриллы: {row}", flush=True)
    except Exception as exc:  # noqa: BLE001
        print(f"  {pdb_id}: пропущена ({type(exc).__name__})", flush=True)
    if n % 25 == 0:
        print(f"  [{n}/{len(ids)}] проверено, фибрилл пока {len(fibrils)}", flush=True)

print(f"\nпроверено записей: {len(rows)}", flush=True)
print(f"ПРОШЛИ критерий фибриллы И содержат металл: {len(fibrils)}", flush=True)
Path(sys.argv[3]).write_text(
    json.dumps({"checked": rows, "fibrils_with_metal": fibrils}, ensure_ascii=False, indent=2),
    encoding="utf-8",
)
