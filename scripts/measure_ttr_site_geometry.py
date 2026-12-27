#!/usr/bin/env python
"""R8-C: геометрия цинковых сайтов транстиретина в трёх состояниях.

Виток R7 показал по главному сайту (`His108 + His110 + Glu112`): в кристалле со
связанным цинком остов преднастроен (CB–CB 5,6–5,7 Å), без иона чуть шире (6,2 Å), а в
фибрилле ATTR разведён (8,6–8,9 Å) — то есть агрегация сайт разрушает. Здесь та же
мерка прикладывается ко **второму** по частоте сайту `Cys30 + His76` и к третьему
`His51 + Glu92 + Asp94` (нумерация UniProt; зрелая = UniProt − 20).

Состояние записи определяется **по координатам, а не по заголовку**: ион цинка ищется
в пределах 3,0 Å от донорных атомов самих остатков пары. Так запись, депонированная как
«TTR в комплексе с чем-то», не попадёт в «без иона» по ошибке.

Запуск:

    python scripts/measure_ttr_site_geometry.py --work-dir /tmp/r8 \
        --out-json /tmp/r8/ttr_sites.json
"""

from __future__ import annotations

import argparse
import importlib.util
import json
import sys
from pathlib import Path

SCRIPT_DIR = Path(__file__).resolve().parent

# Пары остатков, измеряемые по остову (нумерация UniProt).
PAIRS: list[tuple[int, int, str]] = [
    (108, 110, "главный сайт, His+His"),
    (108, 112, "главный сайт, His+Glu"),
    (30, 76, "второй сайт, Cys+His"),
    (51, 92, "третий сайт, His+Glu"),
    (51, 94, "третий сайт, His+Asp"),
]

# Записи берутся тремя наборами, но ГРУППА определяется потом — по наличию иона.
ZN_CANDIDATES = ["3SSG", "3GPS", "3GRB", "3GRG", "3DGD", "3DID"]
FIBRIL_CANDIDATES = ["9ZLD", "9NNN", "9HYW", "9HX3", "9BDM", "9BDR"]
APO_CANDIDATES = ["1F41", "1TTA", "1ICT", "5CN3", "4TLT", "1DVQ"]

ION_NAMES = ("ZN", "ZN2", "CD", "CU", "CU1")
DONOR_ELEMENTS = ("N", "O", "S")
ION_CONTACT = 3.0


def load_module():
    """Общие помощники (скачивание, снятие воды, сопоставление нумерации) — из R8."""
    spec = importlib.util.spec_from_file_location(
        "r8_helpers", SCRIPT_DIR / "measure_fibril_metal_sites.py"
    )
    module = importlib.util.module_from_spec(spec)
    sys.modules["r8_helpers"] = module
    spec.loader.exec_module(module)
    return module


def measure_entry(r8, pdb_id: str, sequence: str, work: Path) -> dict:
    import numpy as np

    cif = r8.fetch_cif(pdb_id, work)
    model, _ = r8.load_model(cif)
    if model is None:
        return {"pdb_id": pdb_id, "error": "нет модели"}

    ions = [
        atom
        for chain in model
        for res in chain
        if res.get_resname().strip().upper() in ION_NAMES
        for atom in res
    ]

    rows: list[dict] = []
    for chain in model:
        observed = r8.chain_residues(chain)
        offset = r8.map_offset(observed, sequence)
        if offset is None:
            continue
        by_uni = {pos + offset: pos for pos, _ in observed}
        for first, second, label in PAIRS:
            if first not in by_uni or second not in by_uni:
                continue
            res_a = chain[(" ", by_uni[first], " ")]
            res_b = chain[(" ", by_uni[second], " ")]
            if "CB" not in res_a or "CB" not in res_b:
                continue
            cb = float(np.linalg.norm(res_a["CB"].get_coord() - res_b["CB"].get_coord()))
            # Ближайший ион к донорным атомам пары — так состояние читается из координат.
            donors = [
                atom
                for res in (res_a, res_b)
                for atom in res
                if (atom.element or "").upper() in DONOR_ELEMENTS
            ]
            ion_dist = None
            if ions and donors:
                ion_dist = min(
                    float(np.linalg.norm(atom.get_coord() - ion.get_coord()))
                    for atom in donors
                    for ion in ions
                )
            rows.append(
                {
                    "chain": chain.id,
                    "pair": f"{first}-{second}",
                    "label": label,
                    "cb_cb": round(cb, 2),
                    "ion_distance": None if ion_dist is None else round(ion_dist, 2),
                    "ion_bound": bool(ion_dist is not None and ion_dist <= ION_CONTACT),
                }
            )
    return {"pdb_id": pdb_id, "ions_in_entry": len(ions), "rows": rows}


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--work-dir", required=True)
    ap.add_argument("--out-json", required=True)
    args = ap.parse_args()

    work = Path(args.work_dir)
    work.mkdir(parents=True, exist_ok=True)
    r8 = load_module()
    proteins = {p.accession: p for p in r8.fetch_proteins(work)}
    ttr = proteins.get("P02766")
    if ttr is None:
        print("TTR не найден в выгрузке UniProt", file=sys.stderr)
        return 1

    out: dict = {"pairs": [f"{a}-{b}: {t}" for a, b, t in PAIRS], "entries": []}
    for group, ids in (
        ("кандидаты с ионом", ZN_CANDIDATES),
        ("кандидаты без иона", APO_CANDIDATES),
        ("фибриллы", FIBRIL_CANDIDATES),
    ):
        for pdb_id in ids:
            try:
                rec = measure_entry(r8, pdb_id, ttr.sequence, work)
            except (RuntimeError, OSError, ValueError, KeyError) as exc:
                rec = {"pdb_id": pdb_id, "error": str(exc)[:200]}
            rec["candidate_group"] = group
            out["entries"].append(rec)
            rows = rec.get("rows", [])
            bound = sum(1 for r in rows if r["ion_bound"])
            print(
                f"{pdb_id} [{group}]: строк {len(rows)}, с ионом в контакте {bound}, "
                f"ионов в записи {rec.get('ions_in_entry', 0)}",
                flush=True,
            )
    Path(args.out_json).write_text(json.dumps(out, ensure_ascii=False, indent=1), encoding="utf-8")

    print("\n== сводка по парам: CB–CB, Å ==", flush=True)
    for first, second, label in PAIRS:
        key = f"{first}-{second}"
        buckets: dict[str, list[float]] = {"с ионом": [], "без иона": [], "фибрилла": []}
        for entry in out["entries"]:
            for row in entry.get("rows", []):
                if row["pair"] != key:
                    continue
                if entry["candidate_group"] == "фибриллы":
                    buckets["фибрилла"].append(row["cb_cb"])
                elif row["ion_bound"]:
                    buckets["с ионом"].append(row["cb_cb"])
                else:
                    buckets["без иона"].append(row["cb_cb"])
        parts = []
        for name, values in buckets.items():
            if values:
                parts.append(f"{name}: {min(values):.2f}–{max(values):.2f} (n={len(values)})")
            else:
                parts.append(f"{name}: нет данных")
        print(f"{key} ({label}) → " + "; ".join(parts), flush=True)
    return 0


if __name__ == "__main__":
    sys.exit(main())
