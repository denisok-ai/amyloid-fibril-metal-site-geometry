#!/usr/bin/env python
"""R27: искатель металл-связывающих сайтов по ОСТОВУ — проверка последней слепоты метода.

Вся серия R7-R26 ищет сайты по боковым цепям. Между тем единственная фибрилла банка со связанным
ионом (`7QK5`, калий) координирует его карбонильным кислородом и амидным азотом ОСТОВА, причём из
разных цепей и в практически недоступном месте. Критерий здесь построен по этому наблюдению:
пара "карбонил остова + амид остова" из разных цепей на 4,5-7,0 Å (наблюдено 5,79 Å).

Предрегистрация: `docs/research/2026-12-27-r27-prereg-backbone-sites.md`.

Запуск:

    python scripts/find_backbone_sites.py --cif-dir /root/r25work/cif --out-json /root/r27.json
"""

from __future__ import annotations

import argparse
import importlib.util
import json
import statistics
import sys
from pathlib import Path

SCRIPT_DIR = Path(__file__).resolve().parent

# Промежуток между координирующими атомами остова: охватывает наблюдённые в 7QK5 5,79 Å
PAIR_MIN, PAIR_MAX = 4.5, 7.0
# Ион считается стоящим в кармане, если он в пределах этого радиуса от середины пары
ION_RADIUS = 3.5
EXPOSED = 0.25
IONS = ("K", "NA", "CA", "ZN", "MG", "FE", "CU", "MN")


def load_module(name: str, filename: str):
    spec = importlib.util.spec_from_file_location(name, SCRIPT_DIR / filename)
    mod = importlib.util.module_from_spec(spec)
    sys.modules[name] = mod
    spec.loader.exec_module(mod)
    return mod


def rel_sasa(r8, res) -> float:
    name = res.get_resname().upper()
    if not hasattr(res, "sasa") or name not in r8.MAX_ASA:
        return 0.0
    return res.sasa / r8.MAX_ASA[name]


def backbone_candidates(r8, model) -> tuple[list[dict], int]:
    """Пары «карбонил остова + амид остова» из РАЗНЫХ цепей в заданном промежутке."""
    import numpy as np
    from Bio.PDB import NeighborSearch

    oxygens, nitrogens = [], []
    for chain in model:
        for res in chain:
            if res.id[0] != " ":
                continue
            if "O" in res:
                oxygens.append((chain.id, res, res["O"]))
            if "N" in res:
                nitrogens.append((chain.id, res, res["N"]))
    if not oxygens or not nitrogens:
        return [], 0

    search = NeighborSearch([n[2] for n in nitrogens])
    by_atom = {id(n[2]): n for n in nitrogens}
    cands = []
    for ocid, ores, oatom in oxygens:
        for natom in search.search(oatom.get_coord(), PAIR_MAX):
            ncid, nres, _ = by_atom[id(natom)]
            # сайт создаётся укладкой стопки: атомы обязаны быть из разных цепей
            if ncid == ocid:
                continue
            d = float(np.linalg.norm(oatom.get_coord() - natom.get_coord()))
            if not (PAIR_MIN <= d <= PAIR_MAX):
                continue
            cands.append(
                {
                    "o_chain": ocid,
                    "o_res": f"{ores.get_resname()}{ores.id[1]}",
                    "n_chain": ncid,
                    "n_res": f"{nres.get_resname()}{nres.id[1]}",
                    "pair_distance": round(d, 2),
                    # bool() обязателен: numpy возвращает свой булев тип, json его не пишет
                    "exposed": bool(
                        rel_sasa(r8, ores) >= EXPOSED and rel_sasa(r8, nres) >= EXPOSED
                    ),
                    "centre": ((oatom.get_coord() + natom.get_coord()) / 2).tolist(),
                }
            )
    n_chains = len({c.id for c in model})
    return cands, n_chains


def ions_in_model(model) -> list:
    out = []
    for chain in model:
        for res in chain:
            if res.id[0].startswith("H_"):
                for atom in res:
                    if atom.element and atom.element.upper() in IONS:
                        out.append(atom)
    return out


def main() -> int:
    import numpy as np
    from Bio.PDB.SASA import ShrakeRupley

    ap = argparse.ArgumentParser()
    ap.add_argument("--cif-dir", required=True)
    ap.add_argument("--out-json", required=True)
    ap.add_argument("--limit", type=int, default=0)
    args = ap.parse_args()

    r8 = load_module("r8", "measure_fibril_metal_sites.py")
    files = sorted(Path(args.cif_dir).glob("*.cif"))
    if args.limit:
        files = files[: args.limit]
    print(f"структур в кэше: {len(files)}", flush=True)

    rows, control = [], None
    for n, cif in enumerate(files, 1):
        try:
            model, _ = r8.load_model(cif)
            if model is None or not r8.classify_stack(model)["is_fibril"]:
                continue
            ShrakeRupley().compute(model, level="R")
            cands, n_chains = backbone_candidates(r8, model)
            if not n_chains:
                continue
            ions = ions_in_model(model)
            occupied = 0
            for c in cands:
                centre = np.array(c["centre"])
                c["has_ion"] = bool(
                    any(float(np.linalg.norm(i.get_coord() - centre)) <= ION_RADIUS for i in ions)
                )
                occupied += c["has_ion"]
            rows.append(
                {
                    "entry_id": cif.stem.upper(),
                    "chains": n_chains,
                    "candidates": len(cands),
                    "per_chain": round(len(cands) / n_chains, 2),
                    "exposed": sum(1 for c in cands if c["exposed"]),
                    "ions": len(ions),
                    "occupied": occupied,
                }
            )
            if cif.stem.upper() == "7QK5":
                # контроль исполнения: найдена ли настоящая пара Gly335.N + Gly355.O
                hit = [
                    c
                    for c in cands
                    if c["o_res"].startswith("GLY355") and c["n_res"].startswith("GLY335")
                ]
                control = {
                    "candidates": len(cands),
                    "ions": len(ions),
                    "occupied": occupied,
                    "real_site_found": bool(hit),
                    "exposed_at_real_site": [bool(h["exposed"]) for h in hit[:2]],
                    "real_site": hit[:2],
                    "precision": round(occupied / len(cands), 5) if cands else None,
                }
        except Exception as exc:  # noqa: BLE001
            print(f"  {cif.stem}: пропущена ({type(exc).__name__})", flush=True)
        if n % 100 == 0:
            print(f"  [{n}/{len(files)}] фибрилл отобрано {len(rows)}", flush=True)

    per_chain = [r["per_chain"] for r in rows]
    total_c = sum(r["candidates"] for r in rows)
    summary = {
        "fibrils": len(rows),
        "median_per_chain": round(statistics.median(per_chain), 2) if per_chain else None,
        "share_with_candidate": round(sum(1 for r in rows if r["candidates"]) / len(rows), 3)
        if rows
        else None,
        "exposed_share": round(sum(r["exposed"] for r in rows) / total_c, 4) if total_c else None,
        "candidates_total": total_c,
        "control_7qk5": control,
    }
    Path(args.out_json).write_text(
        json.dumps({"summary": summary, "rows": rows}, ensure_ascii=False, indent=2),
        encoding="utf-8",
    )
    print("\nитог:", json.dumps(summary, ensure_ascii=False, indent=2), flush=True)
    return 0


if __name__ == "__main__":
    sys.exit(main())
