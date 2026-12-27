#!/usr/bin/env python
"""R21: металл-связывающие сайты в фибриллах тау — корпус, который серия пропустила.

У тау в PDB 330 структур (253 электронной микроскопией) — крупнейший корпус амилоида, и ни один
из витков R7–R20 его не измерял: список белков собирался иначе (R19).

Критерии взяты ИСПРАВЛЕННЫЕ (R19 + R20): цинк — CB–CB ≤ 8,0 Å, кальций — карбоксилатные
кислороды ≤ 4,0 Å, судить по ближайшей паре. Для сопоставимости с прежними витками всё считается
и старыми порогами (7,0 и 6,0 Å).

Отдельно проверяется литературный сайт тау: His299 + His330 + Cys322 + Asp295 (Chemical Science
2026) и мостик Cys291–Cys322 (PMC2787327, PMID 27890528).

Нумерация — зрелого белка 2N4R, как в записях PDB; контроль нумерации встроен в замер.

Предрегистрация: `docs/research/2026-12-26-r21-prereg-tau-sites.md`.

Запуск:

    python scripts/measure_tau_metal_sites.py --work-dir /tmp/r21 --out-json /tmp/r21/result.json
"""

from __future__ import annotations

import argparse
import importlib.util
import json
import statistics
import sys
import time
import urllib.error
import urllib.request
from collections import Counter
from pathlib import Path

SCRIPT_DIR = Path(__file__).resolve().parent
SEARCH = "https://search.rcsb.org/rcsbsearch/v2/query"
TAU = "P10636"

# Литературный сайт и мостик, в нумерации 2N4R
LIT_SITE = {295: "ASP", 299: "HIS", 322: "CYS", 330: "HIS"}
BRIDGE = (291, 322)
NUMBERING_CHECK = {291: "CYS", 299: "HIS", 322: "CYS", 329: "HIS", 330: "HIS"}

DONORS = {
    "HIS": ("ND1", "NE2"),
    "ASP": ("OD1", "OD2"),
    "GLU": ("OE1", "OE2"),
    "CYS": ("SG",),
    "MET": ("SD",),
}
ACIDIC = {"ASP": ("OD1", "OD2"), "GLU": ("OE1", "OE2")}
EXPOSED_CUTOFF = 0.25
ZN_CB_OLD, ZN_CB_NEW = 7.0, 8.0
CA_OO_OLD, CA_OO_NEW = 6.0, 4.0
ASSEMBLED_DONOR = 3.7  # наблюдаемый предел собранного сайта (эталон R20)
BRIDGE_NEEDED = 4.0
MIN_CHAINS_FOR_INTERIOR = 4


def load_r8():
    spec = importlib.util.spec_from_file_location(
        "r8_helpers", SCRIPT_DIR / "measure_fibril_metal_sites.py"
    )
    m = importlib.util.module_from_spec(spec)
    sys.modules["r8_helpers"] = m
    spec.loader.exec_module(m)
    return m


def post(payload, tries=4):
    for attempt in range(tries):
        try:
            req = urllib.request.Request(
                SEARCH,
                data=json.dumps(payload).encode(),
                headers={"Content-Type": "application/json", "User-Agent": "research-script"},
            )
            raw = urllib.request.urlopen(req, timeout=180).read()
            return json.loads(raw) if raw.strip() else {}
        except urllib.error.HTTPError as e:
            if e.code == 204 or attempt == tries - 1:
                return {}
        except Exception:  # noqa: BLE001 — обрыв связи не роняет замер
            if attempt == tries - 1:
                return {}
        time.sleep(4)
    return {}


def tau_em_entries() -> list[str]:
    payload = {
        "query": {
            "type": "group",
            "logical_operator": "and",
            "nodes": [
                {
                    "type": "terminal",
                    "service": "text",
                    "parameters": {
                        "attribute": "rcsb_polymer_entity_container_identifiers"
                        ".reference_sequence_identifiers.database_accession",
                        "operator": "exact_match",
                        "value": TAU,
                    },
                },
                {
                    "type": "terminal",
                    "service": "text",
                    "parameters": {
                        "attribute": "exptl.method",
                        "operator": "exact_match",
                        "value": "ELECTRON MICROSCOPY",
                    },
                },
            ],
        },
        "return_type": "entry",
        "request_options": {"paginate": {"start": 0, "rows": 400}},
    }
    return [r["identifier"] for r in post(payload).get("result_set") or []]


def edge_chains(model, chain_ids: list[str]) -> set[str]:
    import numpy as np

    centres = {}
    for cid in chain_ids:
        pts = [a.get_coord() for a in model[cid].get_atoms() if a.element != "H"]
        if pts:
            centres[cid] = np.mean(pts, axis=0)
    if len(centres) < MIN_CHAINS_FOR_INTERIOR:
        return set()
    ids = list(centres)
    matrix = np.array([centres[i] for i in ids])
    centred = matrix - matrix.mean(axis=0)
    axis = np.linalg.svd(centred, full_matrices=False)[2][0]
    order = np.argsort(centred @ axis)
    return {ids[int(order[0])], ids[int(order[-1])]}


def rel_sasa(r8, res) -> float | None:
    name = res.get_resname().upper()
    if not hasattr(res, "sasa") or name not in r8.MAX_ASA:
        return None
    return res.sasa / r8.MAX_ASA[name]


def min_donor_distance(a, b) -> float | None:
    import numpy as np

    na, nb = a.get_resname().upper(), b.get_resname().upper()
    if na not in DONORS or nb not in DONORS:
        return None
    xs = [a[x].get_coord() for x in DONORS[na] if x in a]
    ys = [b[y].get_coord() for y in DONORS[nb] if y in b]
    if not xs or not ys:
        return None
    return min(float(np.linalg.norm(x - y)) for x in xs for y in ys)


def cb_dist(a, b) -> float | None:
    import numpy as np

    if "CB" not in a or "CB" not in b:
        return None
    return float(np.linalg.norm(a["CB"].get_coord() - b["CB"].get_coord()))


def measure_entry(r8, model) -> dict:
    """Все мерки витка для одной записи."""
    import numpy as np

    residues_by_chain: dict[str, dict[int, object]] = {}
    for chain in model:
        pack = {}
        for res in chain:
            if res.id[0] == " ":
                pack[res.id[1]] = res
        if pack:
            residues_by_chain[chain.id] = pack
    if not residues_by_chain:
        return {}

    edges = edge_chains(model, list(residues_by_chain))
    interior = [c for c in residues_by_chain if c not in edges] or list(residues_by_chain)

    # контроль нумерации
    numbering = Counter()
    for pack in residues_by_chain.values():
        for pos, expected in NUMBERING_CHECK.items():
            if pos in pack:
                numbering["ok" if pack[pos].get_resname().upper() == expected else "bad"] += 1

    # литературный сайт
    lit_present = 0
    lit_assembled = 0
    lit_distances = []
    for cid in interior:
        pack = residues_by_chain[cid]
        if not all(
            pos in pack and pack[pos].get_resname().upper() == name
            for pos, name in LIT_SITE.items()
        ):
            continue
        lit_present += 1
        positions = sorted(LIT_SITE)
        pairs = []
        for i, p in enumerate(positions):
            for qp in positions[i + 1 :]:
                d = min_donor_distance(pack[p], pack[qp])
                if d is not None:
                    pairs.append((f"{p}-{qp}", round(d, 2)))
        if pairs:
            lit_distances.append(dict(pairs))
            if min(d for _, d in pairs) <= ASSEMBLED_DONOR:
                lit_assembled += 1

    # мостик между цистеинами
    bridge = []
    for cid in interior:
        pack = residues_by_chain[cid]
        a, b = BRIDGE
        if a in pack and b in pack:
            ra, rb = pack[a], pack[b]
            if ra.get_resname().upper() == "CYS" and rb.get_resname().upper() == "CYS":
                if "SG" in ra and "SG" in rb:
                    bridge.append(
                        round(float(np.linalg.norm(ra["SG"].get_coord() - rb["SG"].get_coord())), 2)
                    )

    # общая перепись: сайты цинка и кальция, старым и новым порогом
    def census(cid: str) -> dict:
        pack = residues_by_chain[cid]
        items = [r for r in pack.values() if r.get_resname().upper() in DONORS]
        exposed = [r for r in items if (rel_sasa(r8, r) or 0) >= EXPOSED_CUTOFF]
        his = [r for r in exposed if r.get_resname().upper() == "HIS" and "CB" in r]
        zn_old = zn_new = 0
        for h in his:
            best = None
            for o in exposed:
                if o is h or "CB" not in o:
                    continue
                d = cb_dist(h, o)
                if d is not None:
                    best = d if best is None else min(best, d)
            if best is not None:
                zn_old += int(best <= ZN_CB_OLD)
                zn_new += int(best <= ZN_CB_NEW)
        acids = [r for r in exposed if r.get_resname().upper() in ACIDIC]
        ca_old = ca_new = 0
        for i, a in enumerate(acids):
            for b in acids[i + 1 :]:
                xs = [a[x].get_coord() for x in ACIDIC[a.get_resname().upper()] if x in a]
                ys = [b[y].get_coord() for y in ACIDIC[b.get_resname().upper()] if y in b]
                if not xs or not ys:
                    continue
                d = min(float(np.linalg.norm(x - y)) for x in xs for y in ys)
                ca_old += int(d <= CA_OO_OLD)
                ca_new += int(d <= CA_OO_NEW)
        return {"zn_old": zn_old, "zn_new": zn_new, "ca_old": ca_old, "ca_new": ca_new}

    per_chain = {cid: census(cid) for cid in interior}

    def share(key: str) -> float:
        return sum(1 for c in per_chain.values() if c[key] > 0) / len(per_chain)

    return {
        "chains": len(residues_by_chain),
        "interior_chains": len(interior),
        "numbering_ok": numbering["ok"],
        "numbering_bad": numbering["bad"],
        "lit_site_present_chains": lit_present,
        "lit_site_assembled_chains": lit_assembled,
        "lit_distances": lit_distances[:2],
        "bridge_sg_sg": bridge,
        "zn_old_any": any(c["zn_old"] for c in per_chain.values()),
        "zn_new_any": any(c["zn_new"] for c in per_chain.values()),
        "ca_old_any": any(c["ca_old"] for c in per_chain.values()),
        "ca_new_any": any(c["ca_new"] for c in per_chain.values()),
        "zn_new_protomer_share": round(share("zn_new"), 3),
        "ca_new_protomer_share": round(share("ca_new"), 3),
        "zn_old_protomer_share": round(share("zn_old"), 3),
        "ca_old_protomer_share": round(share("ca_old"), 3),
    }


def main() -> int:
    from Bio.PDB.SASA import ShrakeRupley

    ap = argparse.ArgumentParser()
    ap.add_argument("--work-dir", required=True)
    ap.add_argument("--out-json", required=True)
    args = ap.parse_args()

    r8 = load_r8()
    work = Path(args.work_dir)
    work.mkdir(parents=True, exist_ok=True)

    ids = tau_em_entries()
    print(f"записей тау методом ЭМ: {len(ids)}", flush=True)

    rows = []
    not_fibril = 0
    for n, pdb_id in enumerate(sorted(ids), 1):
        try:
            cif = work / "cif" / f"{pdb_id}.cif"
            if not cif.exists():
                cif = r8.fetch_cif(pdb_id, work)
            model, _ = r8.load_model(cif)
            if model is None:
                continue
            stack = r8.classify_stack(model)
            if not stack["is_fibril"]:
                not_fibril += 1
                continue
            ShrakeRupley().compute(model, level="R")
            res = measure_entry(r8, model)
            if res:
                rows.append({"entry_id": pdb_id, **res})
        except Exception as exc:  # noqa: BLE001
            print(f"  {pdb_id}: пропущена ({type(exc).__name__})", flush=True)
        if n % 25 == 0:
            print(f"  [{n}/{len(ids)}] просмотрено, фибрилл {len(rows)}", flush=True)

    def share(key: str) -> float | None:
        return round(sum(1 for r in rows if r[key]) / len(rows), 3) if rows else None

    def med(key: str) -> float | None:
        vals = [r[key] for r in rows if r.get(key) is not None]
        return round(statistics.median(vals), 3) if vals else None

    bridges = [d for r in rows for d in r["bridge_sg_sg"]]
    summary = {
        "entries_em": len(ids),
        "fibrils": len(rows),
        "not_fibril": not_fibril,
        "numbering_ok": sum(r["numbering_ok"] for r in rows),
        "numbering_bad": sum(r["numbering_bad"] for r in rows),
        "lit_site_entries_present": sum(1 for r in rows if r["lit_site_present_chains"]),
        "lit_site_entries_assembled": sum(1 for r in rows if r["lit_site_assembled_chains"]),
        "bridge_observations": len(bridges),
        "bridge_min": min(bridges) if bridges else None,
        "bridge_median": round(statistics.median(bridges), 2) if bridges else None,
        "zinc_share_old_cutoff": share("zn_old_any"),
        "zinc_share_new_cutoff": share("zn_new_any"),
        "calcium_share_old_cutoff": share("ca_old_any"),
        "calcium_share_new_cutoff": share("ca_new_any"),
        "zinc_protomer_share_median_new": med("zn_new_protomer_share"),
        "calcium_protomer_share_median_new": med("ca_new_protomer_share"),
        "zinc_protomer_share_median_old": med("zn_old_protomer_share"),
        "calcium_protomer_share_median_old": med("ca_old_protomer_share"),
    }

    Path(args.out_json).parent.mkdir(parents=True, exist_ok=True)
    Path(args.out_json).write_text(
        json.dumps({"summary": summary, "entries": rows}, ensure_ascii=False, indent=2),
        encoding="utf-8",
    )
    print("\nсводка:", json.dumps(summary, ensure_ascii=False, indent=2), flush=True)
    return 0


if __name__ == "__main__":
    sys.exit(main())
