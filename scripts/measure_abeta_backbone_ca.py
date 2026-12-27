#!/usr/bin/env python
"""R11: остов пары `693–694` амилоида-β по `CA–CA` и доступность самих позиций.

Чинит ошибку витка R10 (остов мерился по `CB–CB`, а у глицина атома `CB` нет — то есть
мерка не работала как раз на мутантах `E22G`) и отвечает на оставленный там вопрос: сайт
`Glu22 + Asp23` у мутантов **исчез химически** или **стал недоступен** из-за другой
укладки. Для этого считается rel.SASA самих позиций по эталону того остатка, который там
реально стоит.

Предрегистрация: `docs/research/2026-12-25-r11-prereg-backbone-ca.md`.

Запуск:

    python scripts/measure_abeta_backbone_ca.py --work-dir /tmp/r8 \
        --r8-result /tmp/r8/result.json --out-json /tmp/r11/result.json
"""

from __future__ import annotations

import argparse
import importlib.util
import json
import statistics
import sys
from collections import defaultdict
from pathlib import Path

SCRIPT_DIR = Path(__file__).resolve().parent

SITE = (693, 694)
NEIGHBOUR = 692
EXPOSED_CUTOFF = 0.25
ACIDIC = ("ASP", "GLU", "DAS")
# D-аспартат записан гетероатомом и эталона своего не имеет: берём эталон Asp — атомы те
# же, отличается только хиральность Cα.
ASA_ALIAS = {"DAS": "ASP"}
DELETION_ENTRIES = {"9FH4", "9FH5"}  # Uppsala Δ19–24: нумерация смещена, идут отдельно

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
    """Все аминокислотные остатки цепи, включая нестандартные вроде `DAS`."""
    return [res for res in chain if res.id[0] == " " or res.get_resname().upper() == "DAS"]


def analyse(r8, model, sequence: str) -> dict | None:
    import numpy as np
    from Bio.PDB.SASA import ShrakeRupley

    mapped: dict[str, int] = {}
    for chain in model:
        offset = r8.map_offset(r8.chain_residues(chain), sequence)
        if offset is not None:
            mapped[chain.id] = offset
    if not mapped:
        return None

    sr = ShrakeRupley()
    sr.compute(model, level="R")

    ca_ca: list[float] = []
    cb_cb: list[float] = []
    rel: dict[int, list[float]] = {SITE[0]: [], SITE[1]: []}
    identity: dict[int, str] = {}
    acidic_total = 0
    acidic_exposed = 0

    for chain_id, offset in mapped.items():
        by_uni = {}
        for res in residues_of(model[chain_id]):
            by_uni[res.id[1] + offset] = res
            name = res.get_resname().upper()
            if name in ACIDIC:
                acidic_total += 1
                ref = r8.MAX_ASA[ASA_ALIAS.get(name, name)]
                if hasattr(res, "sasa") and res.sasa / ref >= EXPOSED_CUTOFF:
                    acidic_exposed += 1

        for uni in (NEIGHBOUR, *SITE):
            res = by_uni.get(uni)
            if res is not None:
                identity.setdefault(uni, res.get_resname().upper())

        a, b = by_uni.get(SITE[0]), by_uni.get(SITE[1])
        if a is None or b is None:
            continue
        if "CA" in a and "CA" in b:
            ca_ca.append(float(np.linalg.norm(a["CA"].get_coord() - b["CA"].get_coord())))
        if "CB" in a and "CB" in b:
            cb_cb.append(float(np.linalg.norm(a["CB"].get_coord() - b["CB"].get_coord())))
        for uni, res in ((SITE[0], a), (SITE[1], b)):
            name = res.get_resname().upper()
            ref = r8.MAX_ASA.get(ASA_ALIAS.get(name, name))
            if ref and hasattr(res, "sasa"):
                rel[uni].append(res.sasa / ref)

    def med(values: list[float]) -> float | None:
        return round(statistics.median(values), 2) if values else None

    exposed_any = None
    if rel[SITE[0]] or rel[SITE[1]]:
        best = max(
            (med(rel[SITE[0]]) or 0.0),
            (med(rel[SITE[1]]) or 0.0),
        )
        # bool() обязателен: numpy-сравнение возвращает numpy.bool_, а json его не пишет.
        exposed_any = bool(best >= EXPOSED_CUTOFF)

    return {
        "identity": {str(k): v for k, v in sorted(identity.items())},
        "ca_ca": med(ca_ca),
        "cb_cb": med(cb_cb),
        "cb_measurable": bool(cb_cb),
        "rel_693": med(rel[SITE[0]]),
        "rel_694": med(rel[SITE[1]]),
        "exposed_any": exposed_any,
        "acidic_total": acidic_total,
        "acidic_exposed": acidic_exposed,
        "chains_mapped": len(mapped),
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

    out: dict = {"criteria": {"exposed_cutoff": EXPOSED_CUTOFF}, "entries": []}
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
            f"{pdb_id}: {group}{' — ' + label if label else ''} | CA–CA {res['ca_ca']} | "
            f"CB–CB {res['cb_cb'] if res['cb_measurable'] else 'нечем мерить'} | "
            f"rel.SASA {res['rel_693']}/{res['rel_694']} | "
            f"снаружи: {'да' if res['exposed_any'] else 'нет'}",
            flush=True,
        )

    print("\n== сводка по группам ==", flush=True)
    summary = {}
    for group, items in groups.items():
        ca = [i["ca_ca"] for i in items if i["ca_ca"] is not None]
        cb = [i["cb_cb"] for i in items if i["cb_cb"] is not None]
        exposed = [i for i in items if i["exposed_any"] is not None]
        acid_t = sum(i["acidic_total"] for i in items)
        acid_e = sum(i["acidic_exposed"] for i in items)
        quart = (
            round(statistics.quantiles(ca, n=4)[2] - statistics.quantiles(ca, n=4)[0], 2)
            if len(ca) >= 4
            else None
        )
        summary[group] = {
            "entries": len(items),
            "ca_ca_median": round(statistics.median(ca), 2) if ca else None,
            "ca_ca_iqr": quart,
            "ca_ca_range": [round(min(ca), 2), round(max(ca), 2)] if ca else None,
            "cb_measurable": sum(1 for i in items if i["cb_measurable"]),
            "cb_ca_median": round(statistics.median(cb), 2) if cb else None,
            "exposed_any_share": (
                round(sum(1 for i in exposed if i["exposed_any"]) / len(exposed), 3)
                if exposed
                else None
            ),
            "acidic_exposed_share": round(acid_e / acid_t, 3) if acid_t else None,
            "labels": sorted({i["label"] for i in items if i["label"]}),
        }
        s = summary[group]
        share = s["exposed_any_share"]
        share_text = "нет данных" if share is None else f"{share * 100:.0f} %"
        print(
            f"{group}: записей {len(items)} | CA–CA медиана {s['ca_ca_median']} "
            f"(размах {s['ca_ca_range']}, МКР {s['ca_ca_iqr']}) | CB измерим в "
            f"{s['cb_measurable']} | хоть одна позиция снаружи: {share_text}"
            f" | доля доступных кислотных {s['acidic_exposed_share']}"
            + (f" | {', '.join(s['labels'])}" if s["labels"] else ""),
            flush=True,
        )
    out["summary"] = summary
    Path(args.out_json).parent.mkdir(parents=True, exist_ok=True)
    Path(args.out_json).write_text(json.dumps(out, ensure_ascii=False, indent=1), encoding="utf-8")
    print(f"\nготово: {args.out_json}", flush=True)
    return 0


if __name__ == "__main__":
    sys.exit(main())
