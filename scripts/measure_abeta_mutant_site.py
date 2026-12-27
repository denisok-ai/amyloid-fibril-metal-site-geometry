#!/usr/bin/env python
"""R10: исчезает ли кальциевый сайт `Glu22 + Asp23` амилоида-β в мутантных фибриллах.

Виток R9 нашёл этот сайт в 60 % Aβ-фибрилл и заметил, что позиции совпадают с
наследственными мутациями (Dutch `E22Q`, Arctic `E22G`, Italian `E22K`, Iowa `D23N`,
Osaka `E22Δ`). Здесь совпадение проверяется прямо.

**Мутант определяется по координатам, а не по заголовку:** читается, какой остаток
реально стоит в позициях UniProt 692/693/694 (= Aβ 21/22/23). Заголовок используется
только для сверки распознавания — и это сверка, а не отбор.

Предрегистрация: `docs/research/2026-12-25-r10-prereg-mutant-site.md`.

Запуск:

    python scripts/measure_abeta_mutant_site.py --work-dir /tmp/r8 \
        --r8-result /tmp/r8/result.json --out-json /tmp/r10/result.json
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

ABETA_OFFSET = 671  # UniProt = номер в Aβ + 671
SITE = (693, 694)  # Glu22 + Asp23 в нумерации UniProt
NEIGHBOUR = 692  # Ala21 — контрольная группа «мутант-сосед» (Flemish A21G)
ACIDIC = ("ASP", "GLU")
CARBOXYL_ATOMS = {"ASP": ("OD1", "OD2"), "GLU": ("OE1", "OE2")}
EXPOSED_CUTOFF = 0.25
CUTOFF_CB = 7.0
CUTOFF_O = 6.0
SUBSTITUTE_RADIUS = 8.0  # где искать замену утраченному сайту

# Известные замены, чтобы называть группы по-человечески.
KNOWN = {
    (693, "GLN"): "Dutch E22Q",
    (693, "GLY"): "Arctic E22G",
    (693, "LYS"): "Italian E22K",
    (694, "ASN"): "Iowa D23N",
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


def analyse_entry(r8, model, sequence: str) -> dict | None:
    """Что стоит в позициях сайта, есть ли сама пара и есть ли ей замена рядом."""
    import numpy as np
    from Bio.PDB.SASA import ShrakeRupley

    chains: dict[str, tuple[list, int]] = {}
    for chain in model:
        observed = r8.chain_residues(chain)
        offset = r8.map_offset(observed, sequence)
        if offset is not None:
            chains[chain.id] = (observed, offset)
    if not chains:
        return None

    sr = ShrakeRupley()
    sr.compute(model, level="R")

    identity: dict[int, str] = {}
    acidic: list[dict] = []
    site_atoms: list[tuple[str, object]] = []
    for chain_id, (observed, offset) in chains.items():
        chain = model[chain_id]
        for pos, name in observed:
            uni = pos + offset
            if uni in (NEIGHBOUR, *SITE):
                identity.setdefault(uni, name)
                res = chain[(" ", pos, " ")]
                if "CB" in res:
                    site_atoms.append((f"{chain_id}:{uni}", res["CB"].get_coord()))
            if name not in ACIDIC:
                continue
            res = chain[(" ", pos, " ")]
            if not hasattr(res, "sasa") or "CB" not in res:
                continue
            oxy = [res[a] for a in CARBOXYL_ATOMS[name] if a in res]
            if not oxy:
                continue
            acidic.append(
                {
                    "chain": chain_id,
                    "uni": uni,
                    "resname": name,
                    "rel_sasa": res.sasa / r8.MAX_ASA[name],
                    "cb": res["CB"].get_coord(),
                    "ox": [a.get_coord() for a in oxy],
                }
            )

    def pairs_of(residues: list[dict]) -> list[tuple[int, int, float, float]]:
        found = []
        for i, a in enumerate(residues):
            for b in residues[i + 1 :]:
                if a["uni"] == b["uni"]:
                    continue
                if min(a["rel_sasa"], b["rel_sasa"]) < EXPOSED_CUTOFF:
                    continue
                cb = float(np.linalg.norm(a["cb"] - b["cb"]))
                if cb > CUTOFF_CB:
                    continue
                o_dist = min(float(np.linalg.norm(x - y)) for x in a["ox"] for y in b["ox"])
                if o_dist > CUTOFF_O:
                    continue
                found.append((min(a["uni"], b["uni"]), max(a["uni"], b["uni"]), cb, o_dist))
        return found

    all_pairs = pairs_of(acidic)
    site_pair = [p for p in all_pairs if (p[0], p[1]) == SITE]

    # замена: любая кислотная пара, хотя бы один остаток которой рядом с позицией 693
    anchor = [c for key, c in site_atoms if key.endswith(f":{SITE[0]}")]
    substitutes = []
    if anchor:
        near_uni = {
            res["uni"]
            for res in acidic
            if min(float(np.linalg.norm(res["cb"] - a)) for a in anchor) <= SUBSTITUTE_RADIUS
        }
        substitutes = [
            p for p in all_pairs if (p[0], p[1]) != SITE and (p[0] in near_uni or p[1] in near_uni)
        ]

    # геометрия остова самой пары — независимо от того, кислотные там остатки или нет
    backbone = []
    for chain_id, (observed, offset) in chains.items():
        chain = model[chain_id]
        by_uni = {pos + offset: pos for pos, _ in observed}
        if SITE[0] in by_uni and SITE[1] in by_uni:
            res_a = chain[(" ", by_uni[SITE[0]], " ")]
            res_b = chain[(" ", by_uni[SITE[1]], " ")]
            if "CB" in res_a and "CB" in res_b:
                backbone.append(
                    float(np.linalg.norm(res_a["CB"].get_coord() - res_b["CB"].get_coord()))
                )

    return {
        "identity": {str(k): v for k, v in sorted(identity.items())},
        "site_pair_found": bool(site_pair),
        "site_pair_o_o": round(min(p[3] for p in site_pair), 2) if site_pair else None,
        "substitute_pairs": sorted({(p[0], p[1]) for p in substitutes}),
        "acidic_pairs_total": len({(p[0], p[1]) for p in all_pairs}),
        "backbone_cb_cb": round(statistics.median(backbone), 2) if backbone else None,
        "chains_mapped": len(chains),
    }


def classify(identity: dict[str, str]) -> tuple[str, str]:
    """Группа записи и человеческое имя замены — по координатам."""
    site_changed = []
    for pos, expected in ((693, "GLU"), (694, "ASP")):
        actual = identity.get(str(pos))
        if actual and actual != expected:
            site_changed.append(KNOWN.get((pos, actual), f"{pos}:{expected}→{actual}"))
    neighbour = identity.get(str(NEIGHBOUR))
    if site_changed:
        return "мутант сайта", ", ".join(site_changed)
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
    proteins = {p.accession: p for p in r8.fetch_proteins(work)}
    app = proteins["P05067"]

    data = json.loads(Path(args.r8_result).read_text(encoding="utf-8"))
    entries: list[str] = []
    for prot in data["proteins"]:
        if prot["accession"] != "P05067":
            continue
        for st in prot.get("structures", []):
            if st.get("is_fibril") and not st.get("skipped"):
                entries.append(st["pdb_id"])
    print(f"Aβ-фибрилл к разбору: {len(entries)}", flush=True)

    out: dict = {
        "criteria": {
            "exposed_cutoff": EXPOSED_CUTOFF,
            "cutoff_o": CUTOFF_O,
            "substitute_radius": SUBSTITUTE_RADIUS,
        },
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
        res = analyse_entry(r8, model, app.sequence)
        if res is None:
            out["entries"].append({"pdb_id": pdb_id, "error": "цепь не сопоставлена"})
            continue
        group, label = classify(res["identity"])
        meta = r8.entry_meta(pdb_id, work)
        rec = {"pdb_id": pdb_id, "group": group, "label": label, "title": meta["title"], **res}
        out["entries"].append(rec)
        groups[group].append(rec)
        print(
            f"{pdb_id}: {group}{' — ' + label if label else ''} | позиции "
            f"{res['identity']} | сайт {'есть' if res['site_pair_found'] else 'нет'}"
            f"{' (O–O ' + str(res['site_pair_o_o']) + ' Å)' if res['site_pair_found'] else ''}"
            f" | замен рядом {len(res['substitute_pairs'])}",
            flush=True,
        )

    print("\n== сводка по группам ==", flush=True)
    summary = {}
    for group, items in groups.items():
        found = sum(1 for i in items if i["site_pair_found"])
        subs = sum(1 for i in items if i["substitute_pairs"])
        backbones = [i["backbone_cb_cb"] for i in items if i["backbone_cb_cb"] is not None]
        summary[group] = {
            "entries": len(items),
            "site_found": found,
            "site_share": round(found / len(items), 3),
            "entries_with_substitute": subs,
            "backbone_median": round(statistics.median(backbones), 2) if backbones else None,
            "labels": sorted({i["label"] for i in items if i["label"]}),
        }
        print(
            f"{group}: записей {len(items)}, сайт найден в {found} "
            f"({found / len(items) * 100:.0f} %), с заменой рядом {subs}, "
            f"остов (медиана) {summary[group]['backbone_median']} Å"
            + (f" | {', '.join(summary[group]['labels'])}" if summary[group]["labels"] else ""),
            flush=True,
        )
    out["summary"] = summary
    Path(args.out_json).parent.mkdir(parents=True, exist_ok=True)
    Path(args.out_json).write_text(json.dumps(out, ensure_ascii=False, indent=1), encoding="utf-8")
    print(f"\nготово: {args.out_json}", flush=True)
    return 0


if __name__ == "__main__":
    sys.exit(main())
