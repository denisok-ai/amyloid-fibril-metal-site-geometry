#!/usr/bin/env python
"""Проверка литературного цинкового мотива TTR (HXHXE) в фибриллах ATTR.

Повод: R8 назвал сайтом пару `His108 + Glu109` (зрелая нумерация `His88 + Glu89`). Эксперт по
транстиретину указал, что известный цинковый сайт — иной: `His88 + His90 + Glu92`, мотив
**HXHXE**, подтверждённый мутагенезом (Liz et al., Biochem J 2012, PMID 22332999, дословно:
«The side chain of His88 is shifted near His90 and Glu92 establishing a Zn2+-chelating
pattern HXHXE»). Glu89 среди координирующих остатков не значится.

Поэтому здесь на тех же структурах меряются обе тройки/пары в нумерации предшественника
(зрелая + 20): наша пара `108+109` и литературная тройка `108+110+112`. Меряются донорные
атомы, а не CB: `ND1/NE2` у гистидинов, `OE1/OE2` у глутамата.

Запуск:

    python scripts/measure_ttr_hxhxe.py --work-dir /tmp/r8 --r8-result /tmp/r8/result.json \
        --out-json /tmp/r14/hxhxe.json
"""

from __future__ import annotations

import argparse
import importlib.util
import json
import statistics
import sys
from pathlib import Path

SCRIPT_DIR = Path(__file__).resolve().parent

TTR = "P02766"
OFFSET_TO_PRECURSOR = 20  # зрелая нумерация + сигнальный пептид
HIS88, GLU89, HIS90, GLU92 = 108, 109, 110, 112
HIS_ATOMS = ("ND1", "NE2")
GLU_ATOMS = ("OE1", "OE2")


def load_module():
    spec = importlib.util.spec_from_file_location(
        "r8_helpers", SCRIPT_DIR / "measure_fibril_metal_sites.py"
    )
    module = importlib.util.module_from_spec(spec)
    sys.modules["r8_helpers"] = module
    spec.loader.exec_module(module)
    return module


def min_atom_distance(res_a, atoms_a, res_b, atoms_b) -> float | None:
    """Наименьшее расстояние между донорными атомами двух остатков."""
    import numpy as np

    first = [res_a[a] for a in atoms_a if a in res_a]
    second = [res_b[b] for b in atoms_b if b in res_b]
    if not first or not second:
        return None
    return min(float(np.linalg.norm(x.get_coord() - y.get_coord())) for x in first for y in second)


def measure_entry(r8, model, protein) -> dict | None:
    """Расстояния внутри нашей пары и литературной тройки, по каждой цепи."""
    rows = []
    for chain in model:
        observed = r8.chain_residues(chain)
        offset = r8.map_offset(observed, protein.sequence)
        if offset is None:
            continue
        # Позиция в файле = позиция UniProt - offset.
        wanted = {}
        for uni in (HIS88, GLU89, HIS90, GLU92):
            auth = uni - offset
            try:
                res = chain[(" ", auth, " ")]
            except KeyError:
                continue
            wanted[uni] = res
        if HIS88 not in wanted:
            continue
        his88 = wanted[HIS88]
        pair = (
            min_atom_distance(his88, HIS_ATOMS, wanted[GLU89], GLU_ATOMS)
            if GLU89 in wanted
            else None
        )
        his90 = (
            min_atom_distance(his88, HIS_ATOMS, wanted[HIS90], HIS_ATOMS)
            if HIS90 in wanted
            else None
        )
        glu92 = (
            min_atom_distance(his88, HIS_ATOMS, wanted[GLU92], GLU_ATOMS)
            if GLU92 in wanted
            else None
        )
        rows.append(
            {
                "chain": chain.id,
                "resolved": sorted(wanted),
                "his88_glu89": None if pair is None else round(pair, 2),
                "his88_his90": None if his90 is None else round(his90, 2),
                "his88_glu92": None if glu92 is None else round(glu92, 2),
            }
        )
    return {"chains": rows} if rows else None


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--work-dir", required=True)
    ap.add_argument("--r8-result", required=True)
    ap.add_argument("--out-json", required=True)
    args = ap.parse_args()

    r8 = load_module()
    work = Path(args.work_dir)
    proteins = {p.accession: p for p in r8.fetch_proteins(work)}
    protein = proteins[TTR]
    data = json.loads(Path(args.r8_result).read_text(encoding="utf-8"))

    fibrils = [
        s["pdb_id"]
        for prot in data["proteins"]
        if prot["accession"] == TTR
        for s in (prot.get("structures") or [])
        if s.get("is_fibril") and s.get("chains_mapped")
    ]
    print(f"фибрилл ATTR: {len(fibrils)}", flush=True)

    entries = []
    for pdb_id in fibrils:
        cif = work / "cif" / f"{pdb_id}.cif"
        if not cif.exists():
            continue
        model, _ = r8.load_model(cif)
        if model is None:
            continue
        res = measure_entry(r8, model, protein)
        if res:
            entries.append({"entry_id": pdb_id, **res})

    def collect(key: str) -> list[float]:
        return [c[key] for e in entries for c in e["chains"] if c[key] is not None]

    summary = {}
    for key, label in (
        ("his88_glu89", "наша пара His88+Glu89 (R8)"),
        ("his88_his90", "литературная His88+His90"),
        ("his88_glu92", "литературная His88+Glu92"),
    ):
        values = collect(key)
        summary[key] = {
            "label": label,
            "chains_measured": len(values),
            "median": round(statistics.median(values), 2) if values else None,
            "min": round(min(values), 2) if values else None,
            "max": round(max(values), 2) if values else None,
            # Для цинка донорные атомы сходятся ближе 6 Å: грубая граница пригодности.
            "share_under_6A": (
                round(sum(1 for v in values if v <= 6.0) / len(values), 3) if values else None
            ),
        }

    out = Path(args.out_json)
    out.parent.mkdir(parents=True, exist_ok=True)
    out.write_text(
        json.dumps({"entries": entries, "summary": summary}, ensure_ascii=False, indent=2),
        encoding="utf-8",
    )
    print(f"записей измерено: {len(entries)}", flush=True)
    print(json.dumps(summary, ensure_ascii=False, indent=2), flush=True)
    return 0


if __name__ == "__main__":
    sys.exit(main())
