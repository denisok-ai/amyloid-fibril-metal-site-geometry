#!/usr/bin/env python
"""R28: проверка критериев на ЗАНЯТЫХ сайтах фибрилл — положительный контроль серии.

Протокол до версии 1.5 утверждал, что во всём банке есть одна фибрилла со связанным ионом
(`7QK5`), и потому связывание проверить не на чем. Это неверно, и ошибка найдена рецензией:
поиск шёл по слову «металл», а заполнитель `UNX` («неизвестный атом или ион») металлом не
назван. Между тем мозговые филаменты Aβ42 несут по десять `UNX` каждый, и в корпусе есть
записи с кальцием, цинком, магнием и калием.

Здесь критерии серии проверяются там, где ион действительно стоит: измеряется, узнаёт ли
критерий занятое место, и по каким именно донорам ион координирован.

Ключевой вопрос, ради которого виток затеян: сайты, занятые ионом, — внутрицепочечные или
МЕЖцепочечные? Вся серия искала пары внутри одной цепи, а наблюдение в `7QK5` и в `7Q4B`
указывает на пары между соседними протомерами стопки.

Запуск:

    python scripts/validate_on_occupied_sites.py --cif-dir /root/r25work/cif \
        --out-json /root/r28_occupied.json
"""

from __future__ import annotations

import argparse
import importlib.util
import json
import statistics
import sys
from pathlib import Path

SCRIPT_DIR = Path(__file__).resolve().parent

EXPOSED = 0.25
CARBOXYL = {"ASP": ("OD1", "OD2"), "GLU": ("OE1", "OE2")}
# Радиусы координации: по измерениям в эталонных структурах Ca-O 2,1-2,6 Å, Zn-N/O 1,9-2,4 Å.
# Для одновалентных и UNX берём 3,2 Å — калий в 7QK5 координирован карбонилом на 2,60 Å.
COORD = {"CA": 3.0, "ZN": 2.8, "MG": 2.6, "K": 3.2, "NA": 3.0, "MN": 2.8, "UNX": 3.2}
IONS = tuple(COORD)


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


def describe_ion(r8, model, ion_atom, kind: str) -> dict:
    """Чем координирован ион: какие доноры, из скольких цепей, насколько доступны."""
    import numpy as np

    radius = COORD.get(kind, 3.0)
    pos = ion_atom.get_coord()
    donors, chains, counter_ions = [], set(), []
    for chain in model:
        for res in chain:
            if res.id[0] != " ":
                # противоион рядом — признак того, что в полость села соль целиком
                for atom in res:
                    if atom.element and atom.element.upper() in ("CL", "BR", "I"):
                        d = float(np.linalg.norm(atom.get_coord() - pos))
                        if d <= 3.6:
                            counter_ions.append(round(d, 2))
                continue
            for atom in res:
                if atom.element == "H" or atom.element is None:
                    continue
                # лигандом катиона может быть кислород, азот имидазола или сера
                if atom.element.upper() not in ("O", "N", "S"):
                    continue
                d = float(np.linalg.norm(atom.get_coord() - pos))
                if d <= radius:
                    is_backbone = atom.get_id() in ("N", "O")
                    # амидный азот остова лигандом катиона не бывает: его неподелённая
                    # пара делокализована в карбонил, к иону обращён водород
                    if atom.get_id() == "N":
                        continue
                    donors.append(
                        {
                            "chain": chain.id,
                            "residue": f"{res.get_resname()}{res.id[1]}",
                            "atom": atom.get_id(),
                            "distance": round(d, 2),
                            "backbone": is_backbone,
                            "rel_sasa": round(rel_sasa(r8, res), 3),
                        }
                    )
                    chains.add(chain.id)
    side_acid = [d for d in donors if not d["backbone"] and d["residue"][:3].upper() in CARBOXYL]
    return {
        "kind": kind,
        "donors": sorted(donors, key=lambda d: d["distance"]),
        "n_donors": len(donors),
        "n_chains": len(chains),
        "inter_chain": len(chains) >= 2,
        "n_backbone_donors": sum(1 for d in donors if d["backbone"]),
        "n_sidechain_acid": len(side_acid),
        "counter_ions": sorted(counter_ions),
        # прошёл бы этот сайт фильтр доступности серии?
        "passes_exposure_filter": bool(donors) and all(d["rel_sasa"] >= EXPOSED for d in donors),
        "max_donor_rel_sasa": max((d["rel_sasa"] for d in donors), default=0.0),
    }


def main() -> int:
    from Bio.PDB.SASA import ShrakeRupley

    ap = argparse.ArgumentParser()
    ap.add_argument("--cif-dir", required=True)
    ap.add_argument("--out-json", required=True)
    args = ap.parse_args()

    r8 = load_module("r8", "measure_fibril_metal_sites.py")
    files = sorted(Path(args.cif_dir).glob("*.cif"))
    print(f"структур в кэше: {len(files)}", flush=True)

    entries, skipped_not_fibril = [], []
    for n, cif in enumerate(files, 1):
        try:
            model, _ = r8.load_model(cif)
            if model is None:
                continue
            ions = []
            for chain in model:
                for res in chain:
                    if res.id[0].startswith("H_") or res.id[0].strip() not in ("", "W"):
                        name = res.get_resname().strip().upper()
                        if name in IONS:
                            for atom in res:
                                if atom.element and atom.element.upper() != "H":
                                    ions.append((name, atom))
            if not ions:
                continue
            stack = r8.classify_stack(model)
            if not stack["is_fibril"]:
                skipped_not_fibril.append({"entry_id": cif.stem.upper(), "ions": len(ions)})
                continue
            ShrakeRupley().compute(model, level="R")
            described = [describe_ion(r8, model, atom, kind) for kind, atom in ions]
            coordinated = [d for d in described if d["n_donors"] > 0]
            entries.append(
                {
                    "entry_id": cif.stem.upper(),
                    "chains": stack["chains_total"],
                    "ions_total": len(ions),
                    "ions_coordinated": len(coordinated),
                    "sites": coordinated,
                }
            )
            print(
                f"  {cif.stem.upper()}: фибрилла, ионов {len(ions)}, с донорами {len(coordinated)}",
                flush=True,
            )
        except Exception as exc:  # noqa: BLE001
            print(f"  {cif.stem}: пропущена ({type(exc).__name__})", flush=True)
        if n % 200 == 0:
            print(f"  [{n}/{len(files)}]", flush=True)

    sites = [s for e in entries for s in e["sites"]]
    summary = {
        "fibrils_with_ions": len(entries),
        "entries_rejected_as_not_fibril": len(skipped_not_fibril),
        "rejected_list": skipped_not_fibril,
        "coordinated_sites": len(sites),
        "inter_chain_share": round(sum(1 for s in sites if s["inter_chain"]) / len(sites), 3)
        if sites
        else None,
        "passes_exposure_filter_share": round(
            sum(1 for s in sites if s["passes_exposure_filter"]) / len(sites), 3
        )
        if sites
        else None,
        "median_donors": statistics.median([s["n_donors"] for s in sites]) if sites else None,
        "sites_with_counter_ion": sum(1 for s in sites if s["counter_ions"]),
        "by_kind": {
            k: sum(1 for s in sites if s["kind"] == k) for k in sorted({s["kind"] for s in sites})
        },
    }
    Path(args.out_json).write_text(
        json.dumps({"summary": summary, "entries": entries}, ensure_ascii=False, indent=2),
        encoding="utf-8",
    )
    print("\nитог:", json.dumps(summary, ensure_ascii=False, indent=2)[:1800], flush=True)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
