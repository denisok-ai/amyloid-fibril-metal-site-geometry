#!/usr/bin/env python
"""R12: исход сайта `Glu22 + Asp23` по каждой Aβ-фибрилле — сайт, далеко, закрыто.

Прежние витки записывали расстояние между карбоксилатами **только когда сайт найден**.
Здесь оно меряется всегда, без отбора, и каждая запись получает один из четырёх исходов.
Вопрос витка: существует ли «закрытый» полиморф без всякой мутации — ведь 20 записей
дикого типа сайта тоже не имеют.

Предрегистрация: `docs/research/2026-12-25-r12-prereg-wild-type-no-site.md`
(с оговоркой: часть величин была измерена в R10/R11 ещё до предсказаний).

Запуск:

    python scripts/measure_abeta_site_outcome.py --work-dir /tmp/r8 \
        --r8-result /tmp/r8/result.json --out-json /tmp/r12/result.json
"""

from __future__ import annotations

import argparse
import importlib.util
import json
import statistics
import sys
from collections import Counter, defaultdict
from pathlib import Path

SCRIPT_DIR = Path(__file__).resolve().parent

SITE = (693, 694)
NEIGHBOUR = 692
EXPOSED_CUTOFF = 0.25
CUTOFF_O = 6.0
SIDE_OXYGENS = {
    "GLU": ("OE1", "OE2"),
    "ASP": ("OD1", "OD2"),
    "DAS": ("OD1", "OD2"),
    "ASN": ("OD1",),
    "GLN": ("OE1",),
}
ASA_ALIAS = {"DAS": "ASP"}
DELETION_ENTRIES = {"9FH4", "9FH5"}

KNOWN = {
    (693, "GLN"): "Dutch E22Q",
    (693, "GLY"): "Arctic E22G",
    (693, "LYS"): "Italian E22K",
    (694, "ASN"): "Iowa D23N",
    (694, "DAS"): "D-Asp23 (возрастная изомеризация)",
    (692, "GLY"): "Flemish A21G",
}


def load_module():
    spec = importlib.util.spec_from_file_location(
        "r8_helpers", SCRIPT_DIR / "measure_fibril_metal_sites.py"
    )
    module = importlib.util.module_from_spec(spec)
    sys.modules["r8_helpers"] = module
    spec.loader.exec_module(module)
    return module


def residues_of(chain) -> list:
    return [res for res in chain if res.id[0] == " " or res.get_resname().upper() == "DAS"]


def analyse(r8, model, sequence: str) -> dict | None:
    import numpy as np
    from Bio.PDB.SASA import ShrakeRupley

    mapped = {}
    for chain in model:
        offset = r8.map_offset(r8.chain_residues(chain), sequence)
        if offset is not None:
            mapped[chain.id] = offset
    if not mapped:
        return None

    ShrakeRupley().compute(model, level="R")

    def rel_of(res) -> float | None:
        name = res.get_resname().upper()
        ref = r8.MAX_ASA.get(ASA_ALIAS.get(name, name))
        return res.sasa / ref if ref and hasattr(res, "sasa") else None

    def oxygens(res) -> list:
        return [res[at] for at in SIDE_OXYGENS.get(res.get_resname().upper(), ()) if at in res]

    identity: dict[int, str] = {}
    at_693: list = []
    at_694: list = []
    for chain_id, offset in mapped.items():
        by_uni = {res.id[1] + offset: res for res in residues_of(model[chain_id])}
        for uni in (NEIGHBOUR, *SITE):
            res = by_uni.get(uni)
            if res is not None:
                identity.setdefault(uni, res.get_resname().upper())
        if (a := by_uni.get(SITE[0])) is not None:
            at_693.append((chain_id, a))
        if (b := by_uni.get(SITE[1])) is not None:
            at_694.append((chain_id, b))

    # 🔴 Пары берутся ПО ВСЕМ парам цепей, а не внутри одной: у Aβ сайт чаще всего
    # собирается между соседними протомерами стопки (R8 насчитал 149 межцепочечных пар
    # против 52 уникальных сайтов). Первая реализация искала внутри цепи и дала медиану
    # 4,47 Å вместо 3,85 Å из R10 — контроль реализации это поймал.
    per_pair: list[dict] = []
    for chain_a, a in at_693:
        ox_a = oxygens(a)
        for chain_b, b in at_694:
            ox_b = oxygens(b)
            o_o = (
                min(
                    float(np.linalg.norm(x.get_coord() - y.get_coord())) for x in ox_a for y in ox_b
                )
                if ox_a and ox_b
                else None
            )
            per_pair.append(
                {
                    "chains": f"{chain_a}/{chain_b}",
                    "o_o": o_o,
                    "rel_a": rel_of(a),
                    "rel_b": rel_of(b),
                    "has_carboxyl": bool(ox_a and ox_b),
                }
            )

    if not per_pair:
        return {
            "identity": {str(k): v for k, v in sorted(identity.items())},
            "outcome": "позиций нет в координатах",
        }
    if not any(p["has_carboxyl"] for p in per_pair):
        # Глицин и подобные: карбоксилата нет вовсе, мерить нечего — это не «нет данных».
        rels_only = [r for p in per_pair for r in (p["rel_a"], p["rel_b"]) if r is not None]
        return {
            "identity": {str(k): v for k, v in sorted(identity.items())},
            "outcome": "карбоксилата нет",
            "o_o_best": None,
            "o_o_median": None,
            "rel_max": round(max(rels_only), 2) if rels_only else None,
            "rel_median": round(statistics.median(rels_only), 2) if rels_only else None,
            "chains": len(per_pair),
        }

    def rank(rec: dict) -> tuple[int, float]:
        rel_ok = (
            rec["rel_a"] is not None
            and rec["rel_b"] is not None
            and min(rec["rel_a"], rec["rel_b"]) >= EXPOSED_CUTOFF
        )
        if rec["o_o"] is None:
            return (3, 99.0)
        if not rel_ok:
            return (2, rec["o_o"])
        return (0 if rec["o_o"] <= CUTOFF_O else 1, rec["o_o"])

    names = {0: "сайт", 1: "далеко", 2: "закрыто", 3: "нет данных"}
    best = min(per_pair, key=rank)
    tier = rank(best)[0]
    outcome = names[tier]

    # 🔴 Два правила вместо одного. «По лучшей цепи» (outcome) завышает доступность:
    # краевые протомеры короткой стопки торчат наружу и проходят порог, хотя внутри
    # фибриллы такого края нет. «По большинству цепей» (outcome_typical) описывает
    # типичный протомер и согласуется с витком R11, где бралась медиана по цепям.
    # Расхождение этих двух правил само по себе результат и называется в отчёте.
    by_chain: dict[str, list[dict]] = defaultdict(list)
    for rec in per_pair:
        by_chain[rec["chains"].split("/")[0]].append(rec)
    chain_tiers = [rank(min(recs, key=rank))[0] for recs in by_chain.values()]
    if chain_tiers:
        counts_t = Counter(chain_tiers)
        top = max(counts_t.values())
        # При равенстве берём ХУДШИЙ исход: осторожнее ошибиться в эту сторону.
        tier_typical = max(k for k, v in counts_t.items() if v == top)
        outcome_typical = names[tier_typical]
        share_typical = round(counts_t[tier_typical] / len(chain_tiers), 3)
    else:
        outcome_typical, share_typical = outcome, None
    rels = [r for rec in per_pair for r in (rec["rel_a"], rec["rel_b"]) if r is not None]
    oos = [rec["o_o"] for rec in per_pair if rec["o_o"] is not None]
    return {
        "identity": {str(k): v for k, v in sorted(identity.items())},
        "outcome": outcome,
        "outcome_typical": outcome_typical,
        "typical_share": share_typical,
        "o_o_best": round(best["o_o"], 2) if best["o_o"] is not None else None,
        "o_o_median": round(statistics.median(oos), 2) if oos else None,
        "rel_max": round(max(rels), 2) if rels else None,
        "rel_median": round(statistics.median(rels), 2) if rels else None,
        "chains": len(per_pair),
    }


def classify(pdb_id: str, identity: dict[str, str]) -> tuple[str, str]:
    if pdb_id in DELETION_ENTRIES:
        return "делеция Uppsala", "Δ19–24"
    changed = []
    for pos, expected in ((693, "GLU"), (694, "ASP")):
        actual = identity.get(str(pos))
        if actual and actual != expected:
            changed.append(KNOWN.get((pos, actual), f"{pos}:{expected}→{actual}"))
    if any("D-Asp23" in c for c in changed):
        return "D-Asp23", ", ".join(changed)
    if changed:
        return "мутант сайта", ", ".join(changed)
    neighbour = identity.get(str(NEIGHBOUR))
    if neighbour and neighbour != "ALA":
        return "мутант-сосед", KNOWN.get((692, neighbour), f"692:ALA→{neighbour}")
    if identity.get("693") == "GLU" and identity.get("694") == "ASP":
        return "дикий тип", ""
    return "позиции не разрешены", ""


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--work-dir", required=True)
    ap.add_argument("--r8-result", required=True)
    ap.add_argument("--out-json", required=True)
    args = ap.parse_args()

    r8 = load_module()
    work = Path(args.work_dir)
    app = {p.accession: p for p in r8.fetch_proteins(work)}["P05067"]
    data = json.loads(Path(args.r8_result).read_text(encoding="utf-8"))
    entries = [
        st["pdb_id"]
        for prot in data["proteins"]
        if prot["accession"] == "P05067"
        for st in prot.get("structures", [])
        if st.get("is_fibril") and not st.get("skipped")
    ]
    print(f"Aβ-фибрилл к разбору: {len(entries)}", flush=True)

    out: dict = {
        "criteria": {"exposed_cutoff": EXPOSED_CUTOFF, "cutoff_o": CUTOFF_O},
        "entries": [],
    }
    groups: dict[str, list[dict]] = defaultdict(list)
    for pdb_id in entries:
        try:
            model, _ = r8.load_model(r8.fetch_cif(pdb_id, work))
        except (RuntimeError, OSError, ValueError, KeyError) as exc:
            out["entries"].append({"pdb_id": pdb_id, "error": str(exc)[:160]})
            continue
        if model is None:
            continue
        res = analyse(r8, model, app.sequence)
        if res is None:
            out["entries"].append({"pdb_id": pdb_id, "error": "цепь не сопоставлена"})
            continue
        group, label = classify(pdb_id, res["identity"])
        rec = {"pdb_id": pdb_id, "group": group, "label": label, **res}
        out["entries"].append(rec)
        groups[group].append(rec)
        print(
            f"{pdb_id}: {group}{' — ' + label if label else ''} | исход {res['outcome']} | "
            f"O–O {res.get('o_o_best')} Å | rel.SASA макс {res.get('rel_max')}",
            flush=True,
        )

    print("\n== исходы по группам ==", flush=True)
    summary = {}
    for group, items in groups.items():
        counts = Counter(i["outcome"] for i in items)
        counts_typical = Counter(i.get("outcome_typical", i["outcome"]) for i in items)
        with_site = [i["o_o_best"] for i in items if i["outcome"] == "сайт" and i["o_o_best"]]
        far = [i["o_o_best"] for i in items if i["outcome"] == "далеко" and i["o_o_best"]]
        no_site = [i for i in items if i["outcome"] in ("далеко", "закрыто")]
        closed_share = (
            round(sum(1 for i in no_site if i["outcome"] == "закрыто") / len(no_site), 3)
            if no_site
            else None
        )
        summary[group] = {
            "entries": len(items),
            "outcomes": dict(counts),
            "outcomes_typical": dict(counts_typical),
            "closed_share_among_no_site": closed_share,
            "o_o_median_with_site": round(statistics.median(with_site), 2) if with_site else None,
            "o_o_median_far": round(statistics.median(far), 2) if far else None,
            "o_o_range_far": [round(min(far), 2), round(max(far), 2)] if far else None,
        }
        s = summary[group]
        print(
            f"{group}: записей {len(items)}\n   по лучшей цепи: {dict(counts)}\n"
            f"   по большинству цепей: {dict(counts_typical)}\n   доля «закрыто» среди "
            f"записей без сайта {s['closed_share_among_no_site']} | O–O с сайтом "
            f"{s['o_o_median_with_site']} | O–O «далеко» {s['o_o_median_far']} "
            f"(размах {s['o_o_range_far']})",
            flush=True,
        )
    out["summary"] = summary
    Path(args.out_json).parent.mkdir(parents=True, exist_ok=True)
    Path(args.out_json).write_text(json.dumps(out, ensure_ascii=False, indent=1), encoding="utf-8")
    print(f"\nготово: {args.out_json}", flush=True)
    return 0


if __name__ == "__main__":
    sys.exit(main())
