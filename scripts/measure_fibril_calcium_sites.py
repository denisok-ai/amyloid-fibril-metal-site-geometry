#!/usr/bin/env python
"""R9: кальциевые сайты на поверхности амилоидных фибрилл — пары кислотных остатков.

Кальций координируется не гистидинами, а **парами кислотных остатков** (`Asp`, `Glu`).
Это клинически значимо: костные трейсеры `99mTc-PYP/DPD` захватываются отложениями ATTR,
но обычно не AL, и предложено объяснение через хелатирование поверхностного `Ca²⁺`
(PMID 39046441). Здесь проверяется структурная часть этой гипотезы — независимо, потому
что полный текст работы автоматике недоступен.

Предрегистрация (критерии, контроли, предсказания — ДО замера):
`docs/research/2026-12-25-r9-prereg-calcium-sites.md`.

Главная величина — **плотность**: сайтов на 100 разрешённых остатков цепи. Без
нормировки сравнивать ATTR (цепь ~110 остатков) и AL нельзя.

Запуск:

    python scripts/measure_fibril_calcium_sites.py --work-dir /tmp/r8 \
        --al-dir /tmp/r9 --out-json /tmp/r9/result.json

Зависимости: biopython, numpy. Структуры берутся из кеша R8, где он есть.
"""

from __future__ import annotations

import argparse
import importlib.util
import json
import sys
from collections import defaultdict
from pathlib import Path

SCRIPT_DIR = Path(__file__).resolve().parent

ACIDIC = ("ASP", "GLU")
CARBOXYL_ATOMS = {"ASP": ("OD1", "OD2"), "GLU": ("OE1", "OE2")}
EXPOSED_CUTOFF = 0.25
CUTOFF_CB = 7.0
CUTOFF_O = 6.0
ION_CONTACT = 3.0

# Записи AL-фибрилл (найдены по заголовку: вариабельные домены пациентов не ложатся
# на accession UniProt). Фибриллой каждая признаётся геометрией, а не словом.
AL_ENTRIES = ["9ELS", "9V91", "9X45", "8R47", "9EME", "7NSL", "6Z1I", "6Z1O", "6IC3"]
# Положительный контроль искателя: кальмодулин, четыре EF-руки со связанным Ca.
CONTROL_ENTRIES = ["1CLL"]


def load_module():
    spec = importlib.util.spec_from_file_location(
        "r8_helpers", SCRIPT_DIR / "measure_fibril_metal_sites.py"
    )
    module = importlib.util.module_from_spec(spec)
    sys.modules["r8_helpers"] = module
    spec.loader.exec_module(module)
    return module


def acidic_pairs(r8, model, *, max_atoms: int, require_exposed: bool = True) -> dict:
    """Пары доступных кислотных остатков с карбоксилатами ближе 6 Å.

    Нумерация здесь НЕ сопоставляется UniProt: в выборке AL вариабельные домены
    пациентов, которым соответствия нет. Поэтому позиции печатаются авторские, а
    сравнение идёт по плотности, а не по номерам. Для ATTR номера сверяются отдельно.
    """
    import numpy as np
    from Bio.PDB.SASA import ShrakeRupley

    atoms = [a for a in model.get_atoms() if a.element != "H"]
    if len(atoms) > max_atoms:
        return {"skipped": f"атомов {len(atoms)} > {max_atoms}"}

    sr = ShrakeRupley()
    sr.compute(model, level="R")

    ions = [
        atom
        for chain in model
        for res in chain
        if res.get_resname().strip().upper() == "CA"
        for atom in res
    ]

    residues: list[dict] = []
    resolved = 0
    for chain in model:
        for res in chain:
            if res.id[0] != " ":
                continue
            name = res.get_resname().upper()
            if name not in r8.THREE_TO_ONE:
                continue
            resolved += 1
            if name not in ACIDIC or not hasattr(res, "sasa"):
                continue
            rel = res.sasa / r8.MAX_ASA[name]
            if require_exposed and rel < EXPOSED_CUTOFF:
                continue
            if "CB" not in res:
                continue
            oxygens = [res[a] for a in CARBOXYL_ATOMS[name] if a in res]
            if not oxygens:
                continue
            residues.append(
                {
                    "chain": chain.id,
                    "resname": name,
                    "pos": res.id[1],
                    "rel_sasa": round(rel, 3),
                    "cb": res["CB"].get_coord(),
                    "ox": [a.get_coord() for a in oxygens],
                }
            )

    pairs: list[dict] = []
    for i, a in enumerate(residues):
        for b in residues[i + 1 :]:
            if a["pos"] == b["pos"] and a["chain"] == b["chain"]:
                continue
            if a["pos"] == b["pos"]:
                # один и тот же остаток соседних протомеров — «лестница» стопки,
                # отброшена по тем же причинам, что в R7/R8
                continue
            cb = float(np.linalg.norm(a["cb"] - b["cb"]))
            if cb > CUTOFF_CB:
                continue
            o_dist = min(float(np.linalg.norm(x - y)) for x in a["ox"] for y in b["ox"])
            if o_dist > CUTOFF_O:
                continue
            ion_dist = None
            if ions:
                ion_dist = min(
                    float(np.linalg.norm(x - ion.get_coord()))
                    for x in (a["ox"] + b["ox"])
                    for ion in ions
                )
            pairs.append(
                {
                    "a": f"{a['resname']}{a['pos']}",
                    "b": f"{b['resname']}{b['pos']}",
                    "chains": f"{a['chain']}/{b['chain']}",
                    "inter_chain": a["chain"] != b["chain"],
                    "cb_cb": round(cb, 2),
                    "o_o": round(o_dist, 2),
                    "ion_distance": None if ion_dist is None else round(ion_dist, 2),
                    "ion_bound": bool(ion_dist is not None and ion_dist <= ION_CONTACT),
                    "min_rel_sasa": min(a["rel_sasa"], b["rel_sasa"]),
                }
            )

    # уникальные сайты по позициям (в разных цепях — один и тот же сайт)
    unique = {tuple(sorted((p["a"], p["b"]))) for p in pairs}
    return {
        "resolved_residues": resolved,
        "acidic_exposed": len(residues),
        "pairs": pairs,
        "unique_sites": len(unique),
        "ions_in_entry": len(ions),
    }


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--work-dir", required=True, help="кеш структур R8")
    ap.add_argument("--al-dir", required=True, help="куда класть структуры AL и контролей")
    ap.add_argument("--r8-result", required=True, help="result.json витка R8 — список фибрилл")
    ap.add_argument("--out-json", required=True)
    ap.add_argument("--max-atoms", type=int, default=150000)
    args = ap.parse_args()

    r8 = load_module()
    work = Path(args.work_dir)
    al_dir = Path(args.al_dir)
    al_dir.mkdir(parents=True, exist_ok=True)

    out: dict = {
        "criteria": {
            "exposed_cutoff": EXPOSED_CUTOFF,
            "cutoff_cb": CUTOFF_CB,
            "cutoff_o": CUTOFF_O,
            "ion_contact": ION_CONTACT,
        },
        "control": [],
        "groups": {},
    }

    # --- положительный контроль искателя: кальмодулин со связанным Ca
    for pdb_id in CONTROL_ENTRIES:
        model, _ = r8.load_model(r8.fetch_cif(pdb_id, al_dir))
        if model is None:
            continue
        res = acidic_pairs(r8, model, max_atoms=args.max_atoms)
        bound = [p for p in res.get("pairs", []) if p["ion_bound"]]
        out["control"].append(
            {
                "pdb_id": pdb_id,
                "pairs": res.get("unique_sites", 0),
                "pairs_with_ion": len({tuple(sorted((p["a"], p["b"]))) for p in bound}),
                "ions": res.get("ions_in_entry", 0),
                "examples": [
                    f"{p['a']}+{p['b']} (O–O {p['o_o']} Å, ион {p['ion_distance']} Å)"
                    for p in bound[:6]
                ],
            }
        )
        print(
            f"КОНТРОЛЬ {pdb_id}: пар {res.get('unique_sites')}, из них с ионом "
            f"{out['control'][-1]['pairs_with_ion']}, ионов в записи {res.get('ions_in_entry')}",
            flush=True,
        )
        for line in out["control"][-1]["examples"]:
            print(f"    {line}", flush=True)

    # --- фибриллы: берутся из результата R8 (там уже решено, что фибрилла)
    r8_data = json.loads(Path(args.r8_result).read_text(encoding="utf-8"))
    targets: list[tuple[str, str, Path]] = []
    for prot in r8_data["proteins"]:
        gene = prot.get("gene") or prot["accession"]
        for st in prot.get("structures", []):
            if st.get("is_fibril") and not st.get("skipped"):
                targets.append((gene, st["pdb_id"], work))
    for pdb_id in AL_ENTRIES:
        targets.append(("AL", pdb_id, al_dir))

    stats: dict[str, dict] = defaultdict(
        lambda: {
            "entries": 0,
            "fibrils": 0,
            "resolved": 0,
            "acidic_exposed": 0,
            "sites": 0,
            "sites_all": 0,
            "acidic_with_partner": 0,
            "inter_chain": 0,
            "site_support": defaultdict(set),
            "skipped": 0,
        }
    )
    done = 0
    for gene, pdb_id, cache in targets:
        done += 1
        rec = stats[gene]
        rec["entries"] += 1
        try:
            model, _ = r8.load_model(r8.fetch_cif(pdb_id, cache))
        except (RuntimeError, OSError, ValueError, KeyError):
            rec["skipped"] += 1
            continue
        if model is None:
            rec["skipped"] += 1
            continue
        if gene == "AL":
            # группа AL собрана по заголовку — фибриллу подтверждает геометрия
            stack = r8.classify_stack(model)
            if not stack["is_fibril"]:
                rec["skipped"] += 1
                print(f"  {pdb_id}: не фибрилла по геометрии — отброшена", flush=True)
                continue
        res = acidic_pairs(r8, model, max_atoms=args.max_atoms, require_exposed=False)
        if res.get("skipped"):
            rec["skipped"] += 1
            continue
        rec["fibrils"] += 1
        rec["resolved"] += res["resolved_residues"]
        rec["acidic_exposed"] += res["acidic_exposed"]
        # Две величины сразу. Контроль на кальмодулине показал: по расстоянию искатель
        # находит все четыре EF-руки, а теряет их ФИЛЬТР ДОСТУПНОСТИ — связанный ион сам
        # закрывает свои лиганды (2 сайта из 4 с фильтром против 4 из 4 без него).
        # Поэтому основная величина — доступные сайты (конкурент до них дотянется), а
        # рядом печатается число без фильтра.
        exposed_pairs = [p for p in res["pairs"] if p["min_rel_sasa"] >= EXPOSED_CUTOFF]
        rec["sites_all"] += len({tuple(sorted((p["a"], p["b"]))) for p in res["pairs"]})
        rec["sites"] += len({tuple(sorted((p["a"], p["b"]))) for p in exposed_pairs})
        rec["inter_chain"] += sum(1 for p in exposed_pairs if p["inter_chain"])
        # Ключ сайта канонический: иначе «Glu22+Asp23» и «Asp23+Glu22» считаются
        # раздельно, и поддержка сайта делится надвое.
        for pair in exposed_pairs:
            first, second = sorted((pair["a"], pair["b"]))
            rec["site_support"][f"{first}+{second}"].add(pdb_id)
        rec["acidic_with_partner"] += len(
            {(p["chains"].split("/")[0], p["a"]) for p in exposed_pairs}
            | {(p["chains"].split("/")[1], p["b"]) for p in exposed_pairs}
        )
        if done % 25 == 0:
            print(f"  …обработано {done}/{len(targets)}", flush=True)

    for gene, rec in stats.items():
        support = {k: sorted(v) for k, v in rec.pop("site_support").items()}
        top = sorted(support.items(), key=lambda kv: -len(kv[1]))[:8]
        density = 100 * rec["sites"] / rec["resolved"] if rec["resolved"] else 0.0
        density_all = 100 * rec["sites_all"] / rec["resolved"] if rec["resolved"] else 0.0
        base_rate = (
            rec["acidic_with_partner"] / rec["acidic_exposed"] if rec["acidic_exposed"] else 0.0
        )
        out["groups"][gene] = {
            **rec,
            "base_rate_partner": round(base_rate, 4),
            "density_per_100_residues": round(density, 3),
            "density_all_per_100_residues": round(density_all, 3),
            "top_sites": [
                {"site": k, "entries": len(v), "share": round(len(v) / max(rec["fibrils"], 1), 3)}
                for k, v in top
            ],
        }
        print(
            f"{gene}: фибрилл {rec['fibrils']}, остатков {rec['resolved']}, "
            f"кислотных доступных {rec['acidic_exposed']}, сайтов {rec['sites']} "
            f"(без фильтра {rec['sites_all']}), плотность {density:.2f} "
            f"(без фильтра {density_all:.2f}) на 100 остатков",
            flush=True,
        )

    Path(args.out_json).write_text(json.dumps(out, ensure_ascii=False, indent=1), encoding="utf-8")
    print(f"готово: {args.out_json}", flush=True)
    return 0


if __name__ == "__main__":
    sys.exit(main())
