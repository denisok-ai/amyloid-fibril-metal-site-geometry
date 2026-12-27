#!/usr/bin/env python
"""R8-D: проверка найденных сайтов по РЕАЛЬНЫМ донорным атомам, а не по остову.

Зачем. Критерий R7/R8 мерит `CB–CB`: он не зависит от ротамера и поэтому годится как
отбор. Но у пары соседних по цепи остатков (`i`, `i+1`) в β-тяже боковые цепи смотрят в
ПРОТИВОПОЛОЖНЫЕ стороны — остов их сближает, а один ион они держать не могут. Ядро
амилоидной фибриллы — это β-тяжи, значит среди находок такие пары заведомо есть, и их
надо отделить.

Проверка (апостериорная, помечена как таковая в отчёте): для каждой найденной пары
считается

* минимальное расстояние между донорными атомами (His: ND1/NE2; Asp: OD1/OD2;
  Glu: OE1/OE2; Cys: SG; Met: SD) — сколько есть при ТОЙ укладке боковых цепей, что
  депонирована;
* угол между векторами `CA→CB` обоих остатков: у противоположно смотрящих боковых цепей
  он тупой, близкий к 180°.

Сайт называется **геометрически согласованным**, если донорные атомы ближе 6,0 Å и угол
меньше 120°. Оба порога объявлены здесь и не двигаются после просмотра чисел.

Запуск:

    python scripts/verify_site_donor_geometry.py --result /tmp/r8/result.json \
        --work-dir /tmp/r8 --out-json /tmp/r8/donor_check.json
"""

from __future__ import annotations

import argparse
import importlib.util
import json
import math
import sys
from collections import defaultdict
from pathlib import Path

SCRIPT_DIR = Path(__file__).resolve().parent

DONOR_ATOMS = {
    "HIS": ("ND1", "NE2"),
    "ASP": ("OD1", "OD2"),
    "GLU": ("OE1", "OE2"),
    "CYS": ("SG",),
    "MET": ("SD",),
}
DONOR_MAX = 6.0  # Å между донорными атомами
ANGLE_MAX = 120.0  # градусов между CA→CB
ENTRIES_PER_SITE = 8  # сколько записей на сайт проверять (ускорение, не отбор)


def load_module():
    spec = importlib.util.spec_from_file_location(
        "r8_helpers", SCRIPT_DIR / "measure_fibril_metal_sites.py"
    )
    module = importlib.util.module_from_spec(spec)
    sys.modules["r8_helpers"] = module
    spec.loader.exec_module(module)
    return module


def pair_geometry(res_a, res_b) -> dict | None:
    import numpy as np

    name_a = res_a.get_resname().upper()
    name_b = res_b.get_resname().upper()
    atoms_a = [res_a[n] for n in DONOR_ATOMS.get(name_a, ()) if n in res_a]
    atoms_b = [res_b[n] for n in DONOR_ATOMS.get(name_b, ()) if n in res_b]
    if not atoms_a or not atoms_b:
        return None
    donor = min(
        float(np.linalg.norm(a.get_coord() - b.get_coord())) for a in atoms_a for b in atoms_b
    )
    angle = None
    if all(n in res for n, res in (("CA", res_a), ("CB", res_a), ("CA", res_b), ("CB", res_b))):
        v1 = res_a["CB"].get_coord() - res_a["CA"].get_coord()
        v2 = res_b["CB"].get_coord() - res_b["CA"].get_coord()
        cos = float(np.dot(v1, v2) / (np.linalg.norm(v1) * np.linalg.norm(v2) + 1e-9))
        angle = math.degrees(math.acos(max(-1.0, min(1.0, cos))))
    return {
        "donor_distance": round(donor, 2),
        "cb_angle": None if angle is None else round(angle, 1),
    }


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--result", required=True)
    ap.add_argument("--work-dir", required=True)
    ap.add_argument("--out-json", required=True)
    args = ap.parse_args()

    r8 = load_module()
    work = Path(args.work_dir)
    proteins_seq = {p.accession: p for p in r8.fetch_proteins(work)}
    data = json.loads(Path(args.result).read_text(encoding="utf-8"))

    # Какие сайты в каких записях найдены — вместе с ЦЕПЯМИ каждой пары.
    # 🔴 Цепи обязательны: пара бывает межцепочечной (соседние протомеры стопки), и
    # проверка, искавшая оба остатка в одной цепи, давала «доноры в 63 Å» — число,
    # которое невозможно ни для какого сайта. Поймано этим самым числом.
    sites: dict[tuple[str, int, int, str], list[tuple[str, str, str]]] = defaultdict(list)
    for prot in data["proteins"]:
        gene = prot.get("gene") or prot["accession"]
        for st in prot.get("structures", []):
            if not st.get("is_fibril") or st.get("skipped"):
                continue
            for pair in st.get("pairs", []):
                a = (pair["his"], "HIS", pair["his_chain"])
                b = (pair["partner"], pair["partner_resname"], pair["partner_chain"])
                first, second = sorted([a, b])
                key = (
                    f"{gene}|{prot['accession']}",
                    first[0],
                    second[0],
                    f"{first[1]}-{second[1]}",
                )
                sites[key].append((st["pdb_id"], first[2], second[2]))

    out: dict = {
        "criteria": {"donor_max": DONOR_MAX, "angle_max": ANGLE_MAX},
        "sites": [],
    }
    for key, occurrences in sorted(sites.items(), key=lambda kv: -len({o[0] for o in kv[1]})):
        tag, pos_a, pos_b, kinds = key
        gene, accession = tag.split("|")
        protein = proteins_seq.get(accession)
        if protein is None:
            continue
        ids = sorted({o[0] for o in occurrences})
        rows: list[dict] = []
        for pdb_id in ids[:ENTRIES_PER_SITE]:
            try:
                model, _ = r8.load_model(r8.fetch_cif(pdb_id, work))
            except (RuntimeError, OSError, ValueError, KeyError):
                continue
            if model is None:
                continue
            offsets: dict[str, dict[int, int]] = {}
            for chain in model:
                observed = r8.chain_residues(chain)
                offset = r8.map_offset(observed, protein.sequence)
                if offset is not None:
                    offsets[chain.id] = {pos + offset: pos for pos, _ in observed}
            # Берётся первое вхождение пары В ЭТОЙ записи, с её собственными цепями.
            for entry_id, chain_a, chain_b in occurrences:
                if entry_id != pdb_id:
                    continue
                if chain_a not in offsets or chain_b not in offsets:
                    continue
                if pos_a not in offsets[chain_a] or pos_b not in offsets[chain_b]:
                    continue
                res_a = model[chain_a][(" ", offsets[chain_a][pos_a], " ")]
                res_b = model[chain_b][(" ", offsets[chain_b][pos_b], " ")]
                geom = pair_geometry(res_a, res_b)
                if geom:
                    rows.append(
                        {
                            "pdb_id": pdb_id,
                            "chains": f"{chain_a}/{chain_b}",
                            "inter_chain": chain_a != chain_b,
                            **geom,
                        }
                    )
                break
        if not rows:
            continue
        donors = [r["donor_distance"] for r in rows]
        angles = [r["cb_angle"] for r in rows if r["cb_angle"] is not None]
        coherent = [
            r
            for r in rows
            if r["donor_distance"] <= DONOR_MAX
            and (r["cb_angle"] is None or r["cb_angle"] <= ANGLE_MAX)
        ]
        rec = {
            "gene": gene,
            "site": f"{pos_a}+{pos_b}",
            "kinds": kinds,
            "adjacent": abs(pos_a - pos_b) == 1,
            "entries_found": len(ids),
            "entries_checked": len({r["pdb_id"] for r in rows}),
            "donor_min": min(donors),
            "donor_max": max(donors),
            "angle_min": min(angles) if angles else None,
            "angle_max": max(angles) if angles else None,
            "coherent_rows": len(coherent),
            "inter_chain_rows": sum(1 for r in rows if r["inter_chain"]),
            "rows": len(rows),
        }
        out["sites"].append(rec)
        inter = f", межцепочечных {rec['inter_chain_rows']}" if rec["inter_chain_rows"] else ""
        print(
            f"{gene} {rec['site']} ({kinds}{', соседние' if rec['adjacent'] else ''}): "
            f"записей {rec['entries_found']}, донор–донор {rec['donor_min']}–{rec['donor_max']} Å, "
            f"угол CA→CB {rec['angle_min']}–{rec['angle_max']}°, "
            f"согласованных {rec['coherent_rows']}/{rec['rows']}{inter}",
            flush=True,
        )

    Path(args.out_json).write_text(json.dumps(out, ensure_ascii=False, indent=1), encoding="utf-8")
    kept = [s for s in out["sites"] if s["coherent_rows"] > 0]
    print(
        f"\nсайтов всего {len(out['sites'])}, геометрически согласованных {len(kept)}: "
        + ", ".join(f"{s['gene']} {s['site']}" for s in kept),
        flush=True,
    )
    return 0


if __name__ == "__main__":
    sys.exit(main())
