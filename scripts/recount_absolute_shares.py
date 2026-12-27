#!/usr/bin/env python
"""R25: пересчёт абсолютных долей ранних витков исправленными порогами R19.

Витки R7–R18 считали назначенными порогами, а R19 измерил их по структурам со связанным ионом и
нашёл смещёнными в разные стороны: цинковый слишком тугим (7,0 Å при наблюдаемом максимуме 8,59),
кальциевый вдвое шире нужного (6,0 Å при медиане 3,30). Здесь обе доли считаются **под обоими
порогами рядом**, по одной и той же выборке и одним и тем же правилом счёта.

Расширение цинкового порога не может убрать сайт, поэтому цинковая доля обязана вырасти или
остаться равной. Это внутренняя проверка правильности счёта (предсказание П3), а не содержательный
результат.

Предрегистрация: `docs/research/2026-12-26-r25-prereg-recount-shares.md`.

Запуск:

    python scripts/recount_absolute_shares.py --work-dir /root/r25work --out-json /root/r25.json
"""

from __future__ import annotations

import argparse
import importlib.util
import json
import statistics
import sys
from pathlib import Path

SCRIPT_DIR = Path(__file__).resolve().parent

ZN_OLD, ZN_NEW = 7.0, 8.0  # CB–CB пары гистидинов
CA_OLD, CA_NEW = 6.0, 4.0  # O–O карбоксилатов
EXPOSED = 0.25

CARBOXYL = {"ASP": ("OD1", "OD2"), "GLU": ("OE1", "OE2")}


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


def nearest_pair(residues: list, atoms_of) -> float | None:
    """Ближайшая пара среди данных остатков по указанным атомам — как велит R19."""
    import numpy as np

    best = None
    for i, a in enumerate(residues):
        for b in residues[i + 1 :]:
            xs = [a[x].get_coord() for x in atoms_of(a) if x in a]
            ys = [b[y].get_coord() for y in atoms_of(b) if y in b]
            if not xs or not ys:
                continue
            d = min(float(np.linalg.norm(x - y)) for x in xs for y in ys)
            if best is None or d < best:
                best = d
    return best


def chain_sites(r8, pack: dict[int, object]) -> dict:
    """Ближайшие расстояния цинковой и кальциевой пар среди ПОВЕРХНОСТНЫХ остатков цепи."""
    his = [
        r for r in pack.values() if r.get_resname().upper() == "HIS" and rel_sasa(r8, r) >= EXPOSED
    ]
    acid = [
        r
        for r in pack.values()
        if r.get_resname().upper() in CARBOXYL and rel_sasa(r8, r) >= EXPOSED
    ]
    zn = nearest_pair(his, lambda r: ("CB",)) if len(his) >= 2 else None
    # Базовая частота считается ПО ОСТАТКАМ: сколько поверхностных гистидинов имеют
    # партнёра в пороге. Прежняя версия делила число ЦЕПЕЙ с парой на число остатков —
    # величины разной природы, и «базовой частотой» это не было (находка рецензии).
    import numpy as np

    his_with_partner_old = his_with_partner_new = 0
    for r in his:
        others = [o for o in his if o is not r]
        nearest_for_r = None
        if "CB" in r:
            for o in others:
                if "CB" in o:
                    gap = float(np.linalg.norm(r["CB"].get_coord() - o["CB"].get_coord()))
                    if nearest_for_r is None or gap < nearest_for_r:
                        nearest_for_r = gap
        if nearest_for_r is not None:
            his_with_partner_old += nearest_for_r <= ZN_OLD
            his_with_partner_new += nearest_for_r <= ZN_NEW
    ca = nearest_pair(acid, lambda r: CARBOXYL[r.get_resname().upper()]) if len(acid) >= 2 else None
    exposed_his = sum(
        1 for r in pack.values() if r.get_resname().upper() == "HIS" and rel_sasa(r8, r) >= EXPOSED
    )
    return {
        "zn": zn,
        "ca": ca,
        "zn_old": zn is not None and zn <= ZN_OLD,
        "zn_new": zn is not None and zn <= ZN_NEW,
        "ca_old": ca is not None and ca <= CA_OLD,
        "ca_new": ca is not None and ca <= CA_NEW,
        "exposed_his": exposed_his,
        "his_with_partner_old": his_with_partner_old,
        "his_with_partner_new": his_with_partner_new,
        "his_total": sum(1 for r in pack.values() if r.get_resname().upper() == "HIS"),
    }


def main() -> int:
    from Bio.PDB.SASA import ShrakeRupley

    ap = argparse.ArgumentParser()
    ap.add_argument("--work-dir", required=True)
    ap.add_argument("--out-json", required=True)
    ap.add_argument("--ids-file", help="заранее собранные идентификаторы, по строке на запись")
    args = ap.parse_args()

    r8 = load_module("r8", "measure_fibril_metal_sites.py")
    mct = load_module("mct", "measure_core_termini.py")
    work = Path(args.work_dir)
    work.mkdir(parents=True, exist_ok=True)

    proteins = r8.fetch_proteins(work)
    print(f"белков в корпусе: {len(proteins)}", flush=True)

    by_protein: dict[str, dict] = {}
    for prot in proteins:
        ids = r8.rcsb_em_entries(prot.accession)
        if not ids:
            continue
        rows = []
        for n, pdb_id in enumerate(sorted(ids), 1):
            try:
                cif = work / "cif" / f"{pdb_id}.cif"
                if not cif.exists():
                    cif = r8.fetch_cif(pdb_id, work)
                model, _ = r8.load_model(cif)
                if model is None or not r8.classify_stack(model)["is_fibril"]:
                    continue
                ShrakeRupley().compute(model, level="R")
                by_chain = {}
                for chain in model:
                    pack = {res.id[1]: res for res in chain if res.id[0] == " "}
                    if len(pack) >= 10:
                        by_chain[chain.id] = pack
                if not by_chain:
                    continue
                edges = mct.edge_chains(model, list(by_chain))
                interior = [c for c in by_chain if c not in edges] or list(by_chain)
                per_chain = [chain_sites(r8, by_chain[c]) for c in interior]
                rows.append(
                    {
                        "entry_id": pdb_id,
                        "chains": len(per_chain),
                        "zn_old": any(c["zn_old"] for c in per_chain),
                        "zn_new": any(c["zn_new"] for c in per_chain),
                        "ca_old": any(c["ca_old"] for c in per_chain),
                        "ca_new": any(c["ca_new"] for c in per_chain),
                        "zn_new_share": round(
                            sum(c["zn_new"] for c in per_chain) / len(per_chain), 3
                        ),
                        "ca_new_share": round(
                            sum(c["ca_new"] for c in per_chain) / len(per_chain), 3
                        ),
                        "exposed_his": sum(c["exposed_his"] for c in per_chain),
                        "his_total": sum(c["his_total"] for c in per_chain),
                        "his_with_partner_old": sum(c["his_with_partner_old"] for c in per_chain),
                        "his_with_partner_new": sum(c["his_with_partner_new"] for c in per_chain),
                        # цепи с сайтом и всего цепей — для ИСТИННОЙ доли протомеров
                        "zn_chains": sum(c["zn_new"] for c in per_chain),
                        "ca_chains": sum(c["ca_new"] for c in per_chain),
                    }
                )
            except Exception as exc:  # noqa: BLE001
                print(f"  {pdb_id}: пропущена ({type(exc).__name__})", flush=True)
            if n % 25 == 0:
                print(f"  {prot.accession} [{n}/{len(ids)}]", flush=True)
        if not rows:
            continue

        def share(key: str, entries: list[dict] = rows) -> float:
            return round(sum(1 for r in entries if r[key]) / len(entries), 3)

        by_protein[prot.accession] = {
            "gene": prot.gene,
            "fibrils": len(rows),
            "zn_share_old": share("zn_old"),
            "zn_share_new": share("zn_new"),
            "ca_share_old": share("ca_old"),
            "ca_share_new": share("ca_new"),
            # ИСТИННАЯ доля протомеров: цепи с сайтом / все цепи корпуса этого белка.
            # Прежняя версия брала медиану внутризаписных долей, а та при доле записей
            # ниже 0,5 обязана быть нулём по построению — то есть ничего не сообщала
            # сверх соседнего столбца (находка рецензии).
            "chains_total": sum(r["chains"] for r in rows),
            "zn_protomer_share": round(
                sum(r["zn_chains"] for r in rows) / sum(r["chains"] for r in rows), 3
            ),
            "ca_protomer_share": round(
                sum(r["ca_chains"] for r in rows) / sum(r["chains"] for r in rows), 3
            ),
            "ca_protomer_share_median_of_records": round(
                statistics.median([r["ca_new_share"] for r in rows]), 3
            ),
            "exposed_his": sum(r["exposed_his"] for r in rows),
            "his_with_partner_old": sum(r["his_with_partner_old"] for r in rows),
            "his_with_partner_new": sum(r["his_with_partner_new"] for r in rows),
        }
        print(
            f"{prot.accession} {prot.gene}: фибрилл {len(rows)}, "
            f"Zn {share('zn_old')}→{share('zn_new')}, Ca {share('ca_old')}→{share('ca_new')}",
            flush=True,
        )

    # базовая частота: доля поверхностных гистидинов, у которых есть партнёр в пороге
    total_exposed = sum(v["exposed_his"] for v in by_protein.values())
    base_old = sum(v["his_with_partner_old"] for v in by_protein.values())
    base_new = sum(v["his_with_partner_new"] for v in by_protein.values())

    # проверка П3: расширение порога не может убрать сайт
    violations = [a for a, v in by_protein.items() if v["zn_share_new"] < v["zn_share_old"]]
    # Отношение падения. Прежняя версия брала медиану только там, где ОБЕ доли
    # ненулевые, то есть выбрасывала шесть белков, упавших до нуля, — именно самые
    # сильные случаи завышения (находка рецензии). Теперь они считаны отдельно.
    had_site = [v for v in by_protein.values() if v["ca_share_old"] > 0]
    fell_to_zero = [v for v in had_site if v["ca_share_new"] == 0]
    ratios = [v["ca_share_old"] / v["ca_share_new"] for v in had_site if v["ca_share_new"] > 0]

    summary = {
        "proteins": len(by_protein),
        "base_frequency_old": round(base_old / total_exposed, 4) if total_exposed else None,
        "base_frequency_new": round(base_new / total_exposed, 4) if total_exposed else None,
        "zinc_share_decreases_anywhere": violations,
        "calcium_had_site_old": len(had_site),
        "calcium_fell_to_zero": len(fell_to_zero),
        "calcium_fall_ratio_median_finite": round(statistics.median(ratios), 2) if ratios else None,
        "calcium_protomer_share_corpus": None,  # заполняется ниже
        "by_protein": by_protein,
    }
    # доля протомеров по всему корпусу, а не по белкам
    all_chains = sum(v["chains_total"] for v in by_protein.values())
    if all_chains:
        summary["calcium_protomer_share_corpus"] = round(
            sum(v["ca_protomer_share"] * v["chains_total"] for v in by_protein.values())
            / all_chains,
            4,
        )
    Path(args.out_json).parent.mkdir(parents=True, exist_ok=True)
    Path(args.out_json).write_text(
        json.dumps(summary, ensure_ascii=False, indent=2), encoding="utf-8"
    )
    print("\nсводка:", json.dumps(summary, ensure_ascii=False, indent=2)[:3000], flush=True)
    return 0


if __name__ == "__main__":
    sys.exit(main())
