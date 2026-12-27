#!/usr/bin/env python
"""R20: перепроверка вывода R14 о мотиве HXHXE против НАБЛЮДАЕМОГО эталона.

R14 сравнивал геометрию мотива в фибриллах с порогом, который мы назначили сами, а R19 показал,
что порог был калиброван слишком туго. Здесь мерка другая: геометрия тех структур транстиретина,
где цинк действительно связан.

Эталон — шесть кристаллических структур TTR с цинком. Фибриллы — записи TTR, прошедшие наш
геометрический критерий стопки.

Нумерация: в записях PDB транстиретин нумеруется зрелым белком, поэтому мотив — His88, His90,
Glu92 (в нумерации UniProt, которой пользовался R14, это 108, 110, 112).

Предрегистрация: `docs/research/2026-12-26-r20-prereg-hxhxe-recheck.md`.

Запуск:

    python scripts/recheck_hxhxe_vs_reference.py --work-dir /tmp/r20 --out-json /tmp/r20/result.json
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
from pathlib import Path

SCRIPT_DIR = Path(__file__).resolve().parent
SEARCH = "https://search.rcsb.org/rcsbsearch/v2/query"

TTR = "P02766"
REFERENCE = ["3DGD", "3DID", "3GPS", "3GRB", "3GRG", "3SSG"]
# мотив в нумерации зрелого белка
HIS88, HIS90, GLU92 = 88, 90, 92
HIS_ATOMS = ("ND1", "NE2")
GLU_ATOMS = ("OE1", "OE2")
COORD_ZN = 2.8
EXPOSED_CUTOFF = 0.25
CB_CUTOFF_OLD = 7.0
CB_CUTOFF_NEW = 8.0  # исправленный порог из R19
MIN_CHAINS_FOR_INTERIOR = 4


def load_r8():
    spec = importlib.util.spec_from_file_location(
        "r8_helpers", SCRIPT_DIR / "measure_fibril_metal_sites.py"
    )
    m = importlib.util.module_from_spec(spec)
    sys.modules["r8_helpers"] = m
    spec.loader.exec_module(m)
    return m


def post(url, payload, tries=4):
    for attempt in range(tries):
        try:
            req = urllib.request.Request(
                url,
                data=json.dumps(payload).encode(),
                headers={"Content-Type": "application/json", "User-Agent": "research-script"},
            )
            raw = urllib.request.urlopen(req, timeout=180).read()
            return json.loads(raw) if raw.strip() else {}
        except urllib.error.HTTPError as e:
            if e.code == 204 or attempt == tries - 1:
                return {}
        except Exception:  # noqa: BLE001 — обрыв связи не должен ронять замер
            if attempt == tries - 1:
                return {}
        time.sleep(4)
    return {}


def ttr_em_entries() -> list[str]:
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
                        "value": TTR,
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
    data = post(SEARCH, payload)
    return [r["identifier"] for r in data.get("result_set") or []]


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


def motif_residues(chain):
    """Три остатка мотива в одной цепи, если все на месте."""
    out = {}
    for pos in (HIS88, HIS90, GLU92):
        try:
            res = chain[(" ", pos, " ")]
        except KeyError:
            return None
        out[pos] = res
    if out[HIS88].get_resname().upper() != "HIS":
        return None
    if out[HIS90].get_resname().upper() != "HIS":
        return None
    if out[GLU92].get_resname().upper() != "GLU":
        return None
    return out


def donor_distance(a, b, atoms_a, atoms_b) -> float | None:
    import numpy as np

    xs = [a[x].get_coord() for x in atoms_a if x in a]
    ys = [b[y].get_coord() for y in atoms_b if y in b]
    if not xs or not ys:
        return None
    return min(float(np.linalg.norm(x - y)) for x in xs for y in ys)


def cb_distance(a, b) -> float | None:
    import numpy as np

    if "CB" not in a or "CB" not in b:
        return None
    return float(np.linalg.norm(a["CB"].get_coord() - b["CB"].get_coord()))


def measure_chain(r8, motif) -> dict:
    h88, h90, e92 = motif[HIS88], motif[HIS90], motif[GLU92]
    rel = {}
    for tag, res in (("his88", h88), ("his90", h90), ("glu92", e92)):
        name = res.get_resname().upper()
        rel[tag] = (
            round(res.sasa / r8.MAX_ASA[name], 3)
            if hasattr(res, "sasa") and name in r8.MAX_ASA
            else None
        )
    return {
        "donor_his88_his90": donor_distance(h88, h90, HIS_ATOMS, HIS_ATOMS),
        "donor_his88_glu92": donor_distance(h88, e92, HIS_ATOMS, GLU_ATOMS),
        "donor_his90_glu92": donor_distance(h90, e92, HIS_ATOMS, GLU_ATOMS),
        "cb_his88_his90": cb_distance(h88, h90),
        "cb_his88_glu92": cb_distance(h88, e92),
        "cb_his90_glu92": cb_distance(h90, e92),
        "exposure": rel,
    }


def zinc_coordination(model, motif_by_chain) -> list[dict]:
    """Какие ионы цинка координированы остатками мотива."""
    import numpy as np

    out = []
    zincs = [
        (ch.id, res.id[1], atom)
        for ch in model
        for res in ch
        if res.id[0] != " " and res.get_resname().strip().upper() == "ZN"
        for atom in res
        if atom.element.upper() == "ZN"
    ]
    for cid, rnum, atom in zincs:
        pos = atom.get_coord()
        touching = []
        for chain_id, motif in motif_by_chain.items():
            for tag, res in (
                ("his88", motif[HIS88]),
                ("his90", motif[HIS90]),
                ("glu92", motif[GLU92]),
            ):
                atoms = HIS_ATOMS if tag.startswith("his") else GLU_ATOMS
                for a in atoms:
                    if a in res and float(np.linalg.norm(res[a].get_coord() - pos)) <= COORD_ZN:
                        touching.append(f"{tag}/{chain_id}")
                        break
        if touching:
            out.append({"zn": f"{cid}/{rnum}", "motif_contacts": sorted(set(touching))})
    return out


def main() -> int:
    from Bio.PDB.SASA import ShrakeRupley

    ap = argparse.ArgumentParser()
    ap.add_argument("--work-dir", required=True)
    ap.add_argument("--out-json", required=True)
    args = ap.parse_args()

    r8 = load_r8()
    work = Path(args.work_dir)
    work.mkdir(parents=True, exist_ok=True)

    def load(pdb_id):
        cif = work / "cif" / f"{pdb_id}.cif"
        if not cif.exists():
            cif = r8.fetch_cif(pdb_id, work)
        return r8.load_model(cif)[0]

    # ── эталон: TTR со связанным цинком ──────────────────────────────────────
    reference = []
    print("=== эталон: структуры TTR с цинком", flush=True)
    for pdb_id in REFERENCE:
        try:
            model = load(pdb_id)
            if model is None:
                continue
            ShrakeRupley().compute(model, level="R")
            motifs = {}
            for chain in model:
                m = motif_residues(chain)
                if m:
                    motifs[chain.id] = m
            if not motifs:
                print(f"  {pdb_id}: мотив не найден", flush=True)
                continue
            coord = zinc_coordination(model, motifs)
            rows = [dict(chain=cid, **measure_chain(r8, m)) for cid, m in motifs.items()]
            reference.append({"entry_id": pdb_id, "chains": rows, "zinc_on_motif": coord})
            short = [
                f"{r['chain']}: H88-H90 {r['donor_his88_his90']:.2f}"
                if r["donor_his88_his90"]
                else f"{r['chain']}: —"
                for r in rows
            ]
            print(
                f"  {pdb_id}: цепей с мотивом {len(rows)}, цинк на мотиве "
                f"{len(coord)} — {'; '.join(short[:4])}",
                flush=True,
            )
        except Exception as exc:  # noqa: BLE001
            print(f"  {pdb_id}: пропущена ({type(exc).__name__}: {exc})", flush=True)

    # ── фибриллы ─────────────────────────────────────────────────────────────
    ids = ttr_em_entries()
    print(f"\n=== записей TTR методом ЭМ: {len(ids)}", flush=True)
    fibrils = []
    for n, pdb_id in enumerate(sorted(ids), 1):
        try:
            model = load(pdb_id)
            if model is None:
                continue
            stack = r8.classify_stack(model)
            if not stack["is_fibril"]:
                continue
            ShrakeRupley().compute(model, level="R")
            motifs = {}
            for chain in model:
                m = motif_residues(chain)
                if m:
                    motifs[chain.id] = m
            if not motifs:
                continue
            edges = edge_chains(model, list(motifs))
            interior = [c for c in motifs if c not in edges] or list(motifs)
            rows = [
                dict(chain=cid, interior=cid in interior, **measure_chain(r8, motifs[cid]))
                for cid in motifs
            ]
            fibrils.append({"entry_id": pdb_id, "chains": rows})
            if n % 25 == 0:
                print(f"  [{n}/{len(ids)}] просмотрено, фибрилл {len(fibrils)}", flush=True)
        except Exception as exc:  # noqa: BLE001
            print(f"  {pdb_id}: пропущена ({type(exc).__name__})", flush=True)

    def collect(groups, key, *, interior_only=False):
        vals = []
        for g in groups:
            for ch in g["chains"]:
                if interior_only and not ch.get("interior", True):
                    continue
                v = ch.get(key)
                if v is not None:
                    vals.append(v)
        return vals

    def stats(vals):
        if not vals:
            return None
        s = sorted(vals)
        return {
            "n": len(s),
            "min": round(s[0], 2),
            "median": round(statistics.median(s), 2),
            "max": round(s[-1], 2),
        }

    keys = [
        "donor_his88_his90",
        "donor_his88_glu92",
        "donor_his90_glu92",
        "cb_his88_his90",
        "cb_his88_glu92",
        "cb_his90_glu92",
    ]
    summary = {
        "reference_entries": len(reference),
        "fibril_entries": len(fibrils),
        "reference": {k: stats(collect(reference, k)) for k in keys},
        "fibrils_interior": {k: stats(collect(fibrils, k, interior_only=True)) for k in keys},
    }

    # доля фибрилл, проходящих критерий цинка старым и новым порогом
    def passes(cut):
        ok = 0
        for g in fibrils:
            for ch in g["chains"]:
                if not ch.get("interior", True):
                    continue
                d = ch.get("cb_his88_glu92")
                if d is not None and d <= cut:
                    ok += 1
                    break
        return ok

    summary["fibrils_passing_old_cutoff"] = passes(CB_CUTOFF_OLD)
    summary["fibrils_passing_new_cutoff"] = passes(CB_CUTOFF_NEW)

    # Эталонный диапазон считается ТОЛЬКО по цепям, где цинк держат все три остатка мотива.
    # Брать максимум по всем цепям нельзя: в 3SSG ион касается одного His90, и это одиночный
    # контакт, а не сайт — его 9,67 A завышали диапазон почти втрое.
    bound_chains = set()
    for ref in reference:
        for z in ref["zinc_on_motif"]:
            tags = {c.split("/")[0] for c in z["motif_contacts"]}
            if tags == {"his88", "his90", "glu92"}:
                for c in z["motif_contacts"]:
                    bound_chains.add((ref["entry_id"], c.split("/")[1]))
    ref_bound = [
        {
            "entry_id": r["entry_id"],
            "chains": [ch for ch in r["chains"] if (r["entry_id"], ch["chain"]) in bound_chains],
        }
        for r in reference
    ]
    summary["reference_tripartite_chains"] = len(bound_chains)
    summary["reference_tripartite"] = {k: stats(collect(ref_bound, k)) for k in keys}

    # П5: доступны ли оба гистидина И стоят ли в эталонном диапазоне
    ref_max = (summary["reference_tripartite"]["donor_his88_his90"] or {}).get("max")
    both_exposed_in_range = 0
    for g in fibrils:
        for ch in g["chains"]:
            if not ch.get("interior", True):
                continue
            ex = ch["exposure"]
            d = ch.get("donor_his88_his90")
            if (
                d is not None
                and ref_max is not None
                and d <= ref_max
                and (ex.get("his88") or 0) >= EXPOSED_CUTOFF
                and (ex.get("his90") or 0) >= EXPOSED_CUTOFF
            ):
                both_exposed_in_range += 1
                break
    summary["fibrils_both_exposed_in_reference_range"] = both_exposed_in_range
    summary["reference_range_used"] = ref_max

    out = {"summary": summary, "reference": reference, "fibrils": fibrils}
    Path(args.out_json).parent.mkdir(parents=True, exist_ok=True)
    Path(args.out_json).write_text(json.dumps(out, ensure_ascii=False, indent=2), encoding="utf-8")
    print("\nсводка:", json.dumps(summary, ensure_ascii=False, indent=2), flush=True)
    return 0


if __name__ == "__main__":
    sys.exit(main())
