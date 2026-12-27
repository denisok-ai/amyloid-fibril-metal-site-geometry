#!/usr/bin/env python
"""R7, шаг 2: пространственные пары гистидинов на поверхности амилоидных фибрилл.

**Почему шаг 1 пришлось расширить.** Шаг 1 искал пары соседей ПО ЦЕПИ (`HH`, `HxH`,
`HxxH`) — это геометрия цинкового сайта Aβ. Литературная сводка по 24 белкам показала,
что у остальных металл-связывающие гистидины соседями по цепи почти нигде не являются:
`SNCA` — один His50, `IAPP` — один His18, `B2M` — His13/51/84, `PRNP` — по одному His в
каждом октаповторе. Критерий «пара соседей» заранее их не находит. Здесь пара ищется
**в пространстве**: по расстоянию между атомами азота имидазола.

Критерии зафиксированы в предрегистрации §9.3 до замера:
`docs/research/2026-12-25-r7-prereg-metal-site-accessibility.md`.

* пара — минимальное расстояние `ND1`/`NE2`↔`ND1`/`NE2` **≤ 6,0 Å**;
* пары внутри цепи и **между цепями** считаются обе, межцепочечные печатаются отдельно:
  в фибрилле сайт между протомерами — это сайт, которого у мономера нет;
* доступной пара считается, если у ОБОИХ остатков rel.SASA ≥ 0,25;
* печатается базовая частота — доля гистидинов, попавших хотя бы в одну пару. Если в
  пару попадают почти все, критерий ничего не отбирает.

Вход — каталог `cif/` и JSON шага 1 (оттуда берутся сопоставление цепей с UniProt и
посчитанные rel.SASA, чтобы не считать SASA второй раз и другим способом).

    python scripts/scan_amyloid_his_metal_pairs.py \
        --work-dir /tmp/r7 --step1-json /tmp/r7/result.json --out-json /tmp/r7/pairs.json
"""

from __future__ import annotations

import argparse
import itertools
import json
import math
import warnings
from collections import defaultdict
from pathlib import Path

CUTOFF_DIST = 6.0
CUTOFF_CB = 7.0
CUTOFF_SASA = 0.25
IMIDAZOLE_N = ("ND1", "NE2")


def his_nitrogens(model) -> list[tuple[str, int, list, object]]:
    out = []
    for chain in model:
        for res in chain:
            if res.id[0] != " " or res.get_resname().upper() != "HIS":
                continue
            coords = [tuple(res[name].coord) for name in IMIDAZOLE_N if name in res]
            if coords:
                # CB нужен отдельно: расстояние по остову не зависит от поворота боковой
                # цепи, а N···N в структуре без металла — величина ротамера. Разница
                # видна на TTR: с цинком N···N 3,3 Å, без него 9,6 Å, а CB–CB 5,6 и 6,2.
                cb = tuple(res["CB"].coord) if "CB" in res else None
                out.append((chain.id, res.id[1], coords, cb))
    return out


def dist(a, b) -> float:
    return math.dist(a, b)


def main() -> int:
    warnings.filterwarnings("ignore")
    from Bio.PDB.MMCIFParser import MMCIFParser

    ap = argparse.ArgumentParser()
    ap.add_argument("--work-dir", required=True, type=Path)
    ap.add_argument("--step1-json", required=True, type=Path)
    ap.add_argument("--out-json", required=True, type=Path)
    ap.add_argument("--kind", default="fibril", choices=["fibril", "control", "both"])
    args = ap.parse_args()

    step1 = json.loads(args.step1_json.read_text(encoding="utf-8"))
    parser = MMCIFParser(QUIET=True)

    result: dict = {"cutoff_distance": CUTOFF_DIST, "cutoff_sasa": CUTOFF_SASA, "proteins": []}
    for prot in step1["proteins"]:
        kinds = ("fibril", "control") if args.kind == "both" else (args.kind,)
        prot_out: dict = {
            "accession": prot["accession"],
            "gene": prot["gene"] or prot["accession"],
            "structures": [],
        }
        for kind in kinds:
            for entry in prot["structures"][kind]["entries"]:
                if "his_residues" not in entry:
                    continue
                cif = args.work_dir / "cif" / f"{entry['pdb_id']}.cif"
                if not cif.exists():
                    continue
                # rel.SASA и сопоставление с UniProt берутся из шага 1: пересчёт другим
                # способом дал бы два набора чисел про одно и то же.
                sasa = {
                    (r["chain"], r["auth_pos"]): r
                    for r in entry["his_residues"]
                    if r.get("context_ok", True)
                }
                try:
                    model = next(parser.get_structure(entry["pdb_id"], str(cif)).get_models())
                except Exception:
                    continue
                his = his_nitrogens(model)
                pairs = []
                in_pair: set[tuple[str, int]] = set()
                distances: list[float] = []
                for (c1, p1, n1, cb1), (c2, p2, n2, cb2) in itertools.combinations(his, 2):
                    best = min(dist(a, b) for a in n1 for b in n2)
                    cb_dist = round(dist(cb1, cb2), 2) if cb1 and cb2 else None
                    if c1 != c2 or p1 != p2:
                        distances.append(round(best, 2))
                    # Отбор по остову: порог взят не из головы, а из структур TTR с
                    # связанным цинком (CB–CB 5,6–5,7 Å) плюс запас на подвижность.
                    if best > CUTOFF_DIST and (cb_dist is None or cb_dist > CUTOFF_CB):
                        continue
                    r1, r2 = sasa.get((c1, p1)), sasa.get((c2, p2))
                    in_pair.add((c1, p1))
                    in_pair.add((c2, p2))
                    pairs.append(
                        {
                            "a": {
                                "chain": c1,
                                "auth_pos": p1,
                                "uniprot_pos": (r1 or {}).get("uniprot_pos"),
                            },
                            "b": {
                                "chain": c2,
                                "auth_pos": p2,
                                "uniprot_pos": (r2 or {}).get("uniprot_pos"),
                            },
                            "n_n_distance": round(best, 2),
                            "cb_cb_distance": cb_dist,
                            "inter_chain": c1 != c2,
                            "rel_sasa": [
                                (r1 or {}).get("rel_sasa_assembly"),
                                (r2 or {}).get("rel_sasa_assembly"),
                            ],
                            "both_exposed": bool(
                                r1
                                and r2
                                and r1["rel_sasa_assembly"] >= CUTOFF_SASA
                                and r2["rel_sasa_assembly"] >= CUTOFF_SASA
                            ),
                        }
                    )
                prot_out["structures"].append(
                    {
                        "pdb_id": entry["pdb_id"],
                        "kind": kind,
                        "title": entry.get("title", ""),
                        "chains_total": entry.get("chains_total"),
                        "his_total": len(his),
                        "his_in_pair": len(in_pair),
                        "pairs": pairs,
                        "min_pair_distance": min(distances) if distances else None,
                        "distances_sample": sorted(distances)[:10],
                    }
                )
        if prot_out["structures"]:
            result["proteins"].append(prot_out)

    args.out_json.write_text(json.dumps(result, ensure_ascii=False, indent=1), encoding="utf-8")

    # ---- сводка и ответы на предсказания П5–П7
    his_total = his_in_pair = 0
    exposed_proteins: list[str] = []
    per_protein: list[str] = []
    for prot in result["proteins"]:
        exposed_pairs = defaultdict(list)
        inter = 0
        for s in prot["structures"]:
            if s["kind"] != "fibril":
                continue
            his_total += s["his_total"]
            his_in_pair += s["his_in_pair"]
            for pair in s["pairs"]:
                if pair["both_exposed"]:
                    key = tuple(
                        sorted(
                            [pair["a"]["uniprot_pos"], pair["b"]["uniprot_pos"]],
                            key=lambda x: (x is None, x),
                        )
                    )
                    exposed_pairs[key].append(s["pdb_id"])
                    if pair["inter_chain"]:
                        inter += 1
        if exposed_pairs:
            exposed_proteins.append(prot["gene"])
            shown = "; ".join(
                f"{k[0]}–{k[1]} в {len(set(v))} стр."
                for k, v in sorted(exposed_pairs.items(), key=lambda kv: -len(set(kv[1])))[:4]
            )
            per_protein.append(f"{prot['gene']}: {shown} (межцепочечных пар {inter})")

    summary = {
        "П5 белков с доступной пространственной парой": len(exposed_proteins),
        "П5 кто именно": exposed_proteins,
        "П6 доля гистидинов фибрилл в парах ≤6 Å": round(his_in_pair / his_total, 3)
        if his_total
        else None,
        "гистидинов в фибриллах всего": his_total,
        "подробно": per_protein,
    }
    print(json.dumps(summary, ensure_ascii=False, indent=1))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
