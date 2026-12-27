#!/usr/bin/env python
"""R16: разделение укладок амилоида-β и сравнение внутри укладки.

Главный долг серии. R15 показал, что разброс внутри группы Arctic вдвое больше различия между
группами, а эксперт по D-Asp23 сказал то же про модификации: групповое сравнение приписывает
замене то, что сделала укладка. Пока записи не разобраны по укладкам, групповое число
неинтерпретируемо.

Как считается: от каждой записи берётся один протомер, его остов (`CA`) в нумерации UniProt;
для пары записей берётся пересечение позиций, координаты совмещаются алгоритмом Кабша,
считается СКО. По матрице СКО — иерархическая кластеризация (средняя связь). Затем в
кластерах, где есть и дикий тип, и мутант, заново сравниваются доступность участка 19–26 и
кальциевая пара `Glu22 + Asp23`.

Предрегистрация: `docs/research/2026-12-25-r16-prereg-fold-clustering.md`.

Запуск:

    python scripts/cluster_abeta_folds.py --work-dir /tmp/r8 --r8-result /tmp/r8/result.json \
        --out-json /tmp/r16/result.json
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

APP = "P05067"
MIN_OVERLAP = 25
CORE_PRESENCE = 0.70  # позиция входит в ядро, если разрешена в такой доле записей
CORE_COVERAGE = 0.90  # запись участвует, если покрывает такую долю ядра
SAME_LAYER_A = 3.0  # цепи одного слоя: смещение вдоль оси стопки меньше этого
THRESHOLDS = (1.5, 2.0, 2.5)
MAIN_THRESHOLD = 2.0
SEGMENT = range(690, 698)  # Aβ 19–26
SITE = (693, 694)  # Glu22 + Asp23
EXPOSED_CUTOFF = 0.25
CUTOFF_O = 6.0
CARBOXYL = {"ASP": ("OD1", "OD2"), "GLU": ("OE1", "OE2"), "ASN": (), "GLN": (), "GLY": ()}
MIN_CHAINS_FOR_INTERIOR = 4

ARCTIC = {"8OL7", "8BFA", "8BFB", "31AM", "8J47"}
OTHER_MUTANTS = {"8OLG", "8OLN"}
MODIFIED = {"9JAZ", "9JB0", "9JB1", "9JB2"}  # D-Asp
EXCLUDED = {"9FH4", "9FH5"}  # делеция: нумерация смещена
# Классы, назначенные авторами (PMID 40090459) — основа контроля П1.
AUTHOR_CLASS = {"9JAZ": "I", "9JB1": "I", "9JB0": "II", "9JB2": "II"}


def load_module():
    spec = importlib.util.spec_from_file_location(
        "r8_helpers", SCRIPT_DIR / "measure_fibril_metal_sites.py"
    )
    module = importlib.util.module_from_spec(spec)
    sys.modules["r8_helpers"] = module
    spec.loader.exec_module(module)
    return module


def group_of(pdb_id: str) -> str:
    if pdb_id in ARCTIC:
        return "arctic_e22g"
    if pdb_id in OTHER_MUTANTS:
        return "other_substitutions"
    if pdb_id in MODIFIED:
        return "d_asp"
    return "wild_type"


def kabsch_rmsd(a, b) -> float:
    """СКО после оптимального совмещения (алгоритм Кабша)."""
    import numpy as np

    a = a - a.mean(axis=0)
    b = b - b.mean(axis=0)
    u, _, vt = np.linalg.svd(a.T @ b)
    d = np.sign(np.linalg.det(vt.T @ u.T))
    rot = vt.T @ np.diag([1.0, 1.0, d]) @ u.T
    diff = (rot @ a.T).T - b
    return float(np.sqrt((diff**2).sum() / len(a)))


def chain_ca(r8, chain, offset: int) -> dict[int, list]:
    """Координаты CA цепи по позициям UniProt."""
    coords = {}
    for pos, _name in r8.chain_residues(chain):
        try:
            res = chain[(" ", pos, " ")]
        except KeyError:
            continue
        if "CA" in res:
            coords[pos + offset] = res["CA"].get_coord()
    return coords


def protomer_backbone(r8, model) -> dict | None:
    """Остов одного протомера и, если есть, его партнёра по соседнему протофиламенту."""
    mapped = {}
    for chain in model:
        observed = r8.chain_residues(chain)
        offset = r8.map_offset(observed, model_sequence)
        if offset is not None:
            mapped[chain.id] = offset
    for chain_id, offset in mapped.items():
        coords = chain_ca(r8, model[chain_id], offset)
        if len(coords) < MIN_OVERLAP:
            continue
        partner_id = layer_partner(model, mapped, chain_id)
        partner = chain_ca(r8, model[partner_id], mapped[partner_id]) if partner_id else None
        return {
            "chain": chain_id,
            "protomer": coords,
            "partner_chain": partner_id,
            "partner": partner,
        }
    return None


def layer_partner(model, mapped: dict[str, int], reference: str) -> str | None:
    """Ближайшая цепь ТОГО ЖЕ слоя — то есть соседний протофиламент, а не следующее звено.

    Классы укладок авторы различают по упаковке протофиламентов, а один протомер её не видит:
    именно на этом провалился контроль первой попытки. Слой определяется проекцией центров
    масс на главную ось стопки: цепи одного слоя смещены вдоль неё меньше чем на 3 Å.
    """
    import numpy as np

    centres = {}
    for chain_id in mapped:
        pts = [a.get_coord() for a in model[chain_id].get_atoms() if a.element != "H"]
        if pts:
            centres[chain_id] = np.mean(pts, axis=0)
    if reference not in centres or len(centres) < 2:
        return None
    ids = list(centres)
    matrix = np.array([centres[i] for i in ids])
    centred = matrix - matrix.mean(axis=0)
    axis = np.linalg.svd(centred, full_matrices=False)[2][0]
    projection = {i: float(c @ axis) for i, c in zip(ids, centred, strict=True)}
    same_layer = [
        i
        for i in ids
        if i != reference and abs(projection[i] - projection[reference]) < SAME_LAYER_A
    ]
    if not same_layer:
        return None
    return min(
        same_layer,
        key=lambda i: float(np.linalg.norm(centres[i] - centres[reference])),
    )


def edge_chains(model, chain_ids: list[str]) -> set[str]:
    import numpy as np

    centres = {}
    for chain_id in chain_ids:
        pts = [a.get_coord() for a in model[chain_id].get_atoms() if a.element != "H"]
        if pts:
            centres[chain_id] = np.mean(pts, axis=0)
    if len(centres) < MIN_CHAINS_FOR_INTERIOR:
        return set()
    ids = list(centres)
    matrix = np.array([centres[i] for i in ids])
    centred = matrix - matrix.mean(axis=0)
    axis = np.linalg.svd(centred, full_matrices=False)[2][0]
    projection = centred @ axis
    order = np.argsort(projection)
    return {ids[int(order[0])], ids[int(order[-1])]}


def measure_entry(r8, model) -> dict:
    """Доступность участка 19–26 и кальциевая пара — по внутренним цепям."""
    import numpy as np
    from Bio.PDB.SASA import ShrakeRupley

    mapped = {}
    for chain in model:
        observed = r8.chain_residues(chain)
        offset = r8.map_offset(observed, model_sequence)
        if offset is not None:
            mapped[chain.id] = offset
    if not mapped:
        return {}

    ShrakeRupley().compute(model, level="R")
    edges = edge_chains(model, list(mapped))
    interior = [c for c in mapped if c not in edges] or list(mapped)

    seg_values, site_chains = [], 0
    for chain_id in interior:
        chain, offset = model[chain_id], mapped[chain_id]
        values = []
        for uni in SEGMENT:
            try:
                res = chain[(" ", uni - offset, " ")]
            except KeyError:
                continue
            name = res.get_resname().upper()
            if name in r8.MAX_ASA and hasattr(res, "sasa"):
                values.append(res.sasa / r8.MAX_ASA[name])
        if values:
            seg_values.append(statistics.mean(values))

        # Кальциевая пара: оба остатка кислотные, доступные, кислороды ближе 6 Å.
        oxygens = []
        for uni in SITE:
            try:
                res = chain[(" ", uni - offset, " ")]
            except KeyError:
                oxygens = []
                break
            name = res.get_resname().upper()
            atoms = CARBOXYL.get(name, ())
            if not atoms or not hasattr(res, "sasa"):
                oxygens = []
                break
            if res.sasa / r8.MAX_ASA[name] < EXPOSED_CUTOFF:
                oxygens = []
                break
            oxygens.append([res[a].get_coord() for a in atoms if a in res])
        if len(oxygens) == 2 and all(oxygens):
            best = min(float(np.linalg.norm(x - y)) for x in oxygens[0] for y in oxygens[1])
            if best <= CUTOFF_O:
                site_chains += 1

    return {
        "interior_chains": len(interior),
        "segment_mean": round(statistics.median(seg_values), 3) if seg_values else None,
        "site_chains": site_chains,
        "site_share": round(site_chains / len(interior), 3) if interior else None,
    }


def cluster(ids: list[str], matrix, threshold: float) -> dict[str, int]:
    """Иерархическая кластеризация по матрице СКО, средняя связь."""
    import numpy as np
    from scipy.cluster.hierarchy import fcluster, linkage
    from scipy.spatial.distance import squareform

    condensed = squareform(np.array(matrix), checks=False)
    labels = fcluster(linkage(condensed, method="average"), t=threshold, criterion="distance")
    return {pdb_id: int(label) for pdb_id, label in zip(ids, labels, strict=True)}


def main() -> int:
    global model_sequence
    ap = argparse.ArgumentParser()
    ap.add_argument("--work-dir", required=True)
    ap.add_argument("--r8-result", required=True)
    ap.add_argument("--out-json", required=True)
    args = ap.parse_args()

    import numpy as np

    r8 = load_module()
    work = Path(args.work_dir)
    protein = {p.accession: p for p in r8.fetch_proteins(work)}[APP]
    model_sequence = protein.sequence
    data = json.loads(Path(args.r8_result).read_text(encoding="utf-8"))

    ids = [
        s["pdb_id"]
        for prot in data["proteins"]
        if prot["accession"] == APP
        for s in (prot.get("structures") or [])
        if s.get("is_fibril") and s.get("chains_mapped") and s["pdb_id"] not in EXCLUDED
    ]
    for extra in ("8J47",):
        if extra not in ids:
            ids.append(extra)
    print(f"записей Aβ: {len(ids)}", flush=True)

    backbones: dict[str, dict[int, list]] = {}
    measures: dict[str, dict] = {}
    for i, pdb_id in enumerate(ids, 1):
        cif = work / "cif" / f"{pdb_id}.cif"
        if not cif.exists():
            cif = r8.fetch_cif(pdb_id, work)
        model, _ = r8.load_model(cif)
        if model is None:
            continue
        got = protomer_backbone(r8, model)
        if got is None:
            print(f"  {pdb_id}: протомер не сопоставлен — пропуск", flush=True)
            continue
        backbones[pdb_id] = got
        measures[pdb_id] = measure_entry(r8, model)
        if i % 20 == 0:
            print(f"  [{i}/{len(ids)}] прочитано", flush=True)

    kept = sorted(backbones)
    print(f"протомеров получено: {len(kept)}", flush=True)

    # Ядро позиций: то, что разрешено у большинства записей. Без него расстояние меряется на
    # разных участках у разных пар, и дробление отражает покрытие, а не укладку.
    presence: dict[int, int] = defaultdict(int)
    for info in backbones.values():
        for pos in info["protomer"]:
            presence[pos] += 1
    need = CORE_PRESENCE * len(backbones)
    core = sorted(p for p, n in presence.items() if n >= need)
    print(f"ядро: {len(core)} позиций ({core[0]}–{core[-1]} UniProt)", flush=True)

    covered = {
        pdb_id: info
        for pdb_id, info in backbones.items()
        if len(set(info["protomer"]) & set(core)) >= CORE_COVERAGE * len(core)
    }
    dropped = sorted(set(backbones) - set(covered))
    if dropped:
        print(f"не покрывают ядро и выбыли: {', '.join(dropped)}", flush=True)
    backbones = covered
    kept = sorted(backbones)
    for pdb_id in dropped:
        measures.pop(pdb_id, None)

    size = len(kept)
    matrix = [[0.0] * size for _ in range(size)]
    pair_level = 0
    for i in range(size):
        for j in range(i + 1, size):
            a, b = backbones[kept[i]], backbones[kept[j]]
            common = [p for p in core if p in a["protomer"] and p in b["protomer"]]
            first = np.array([a["protomer"][p] for p in common])
            second = np.array([b["protomer"][p] for p in common])
            # Если у обеих записей есть сосед по слою, меряем пару протофиламентов целиком:
            # именно во взаимном расположении протофиламентов и состоит различие классов.
            if a["partner"] and b["partner"]:
                shared = [p for p in common if p in a["partner"] and p in b["partner"]]
                if len(shared) >= MIN_OVERLAP:
                    first = np.vstack(
                        [
                            np.array([a["protomer"][p] for p in shared]),
                            np.array([a["partner"][p] for p in shared]),
                        ]
                    )
                    second = np.vstack(
                        [
                            np.array([b["protomer"][p] for p in shared]),
                            np.array([b["partner"][p] for p in shared]),
                        ]
                    )
                    pair_level += 1
            matrix[i][j] = matrix[j][i] = round(kabsch_rmsd(first, second), 3)
    print(
        f"пар, сравнённых на уровне двух протофиламентов: {pair_level} из {size * (size - 1) // 2}",
        flush=True,
    )

    assignments = {str(t): cluster(kept, matrix, t) for t in THRESHOLDS}
    main_assign = assignments[str(MAIN_THRESHOLD)]

    clusters: dict[int, list[str]] = defaultdict(list)
    for pdb_id, label in main_assign.items():
        clusters[label].append(pdb_id)

    # Контроль П1: ближе ли 9JAZ к 9JB1 (оба класс I), чем к 9JB0 (класс II).
    index = {pdb_id: i for i, pdb_id in enumerate(kept)}

    def rmsd(a: str, b: str) -> float | None:
        if a in index and b in index:
            return matrix[index[a]][index[b]]
        return None

    control = {
        "9JAZ-9JB1 (оба I)": rmsd("9JAZ", "9JB1"),
        "9JAZ-9JB0 (I против II)": rmsd("9JAZ", "9JB0"),
        "9JB0-9JB2 (оба II)": rmsd("9JB0", "9JB2"),
        "9JB2-9JB1 (II против I)": rmsd("9JB2", "9JB1"),
        "классы авторов": {k: AUTHOR_CLASS[k] for k in AUTHOR_CLASS if k in index},
    }

    # Сравнение внутри укладки: кластеры, где есть и дикий тип, и мутант/модификация.
    mixed = []
    for label, members in sorted(clusters.items()):
        groups = {group_of(m) for m in members}
        if "wild_type" in groups and len(groups) > 1:
            rows = [
                {
                    "entry_id": m,
                    "group": group_of(m),
                    "segment_mean": measures.get(m, {}).get("segment_mean"),
                    "site_share": measures.get(m, {}).get("site_share"),
                }
                for m in sorted(members)
            ]
            wt = [
                r["segment_mean"]
                for r in rows
                if r["group"] == "wild_type" and r["segment_mean"] is not None
            ]
            mut = [
                r["segment_mean"]
                for r in rows
                if r["group"] != "wild_type" and r["segment_mean"] is not None
            ]
            mixed.append(
                {
                    "cluster": label,
                    "size": len(members),
                    "groups": sorted(groups),
                    "entries": rows,
                    "wt_segment_median": round(statistics.median(wt), 3) if wt else None,
                    "mut_segment_median": round(statistics.median(mut), 3) if mut else None,
                    "difference": (
                        round(abs(statistics.median(wt) - statistics.median(mut)), 3)
                        if wt and mut
                        else None
                    ),
                }
            )

    out = Path(args.out_json)
    out.parent.mkdir(parents=True, exist_ok=True)
    out.write_text(
        json.dumps(
            {
                "entries": kept,
                "matrix": matrix,
                "assignments": assignments,
                "clusters": {str(k): sorted(v) for k, v in sorted(clusters.items())},
                "control": control,
                "mixed_clusters": mixed,
                "measures": measures,
            },
            ensure_ascii=False,
            indent=2,
        ),
        encoding="utf-8",
    )

    print(f"\nукладок при пороге {MAIN_THRESHOLD} Å: {len(clusters)}", flush=True)
    for t in THRESHOLDS:
        print(f"  порог {t} Å: {len(set(assignments[str(t)].values()))} кластеров", flush=True)
    print("\nконтроль П1:", json.dumps(control, ensure_ascii=False, indent=2), flush=True)
    print(f"\nсмешанных кластеров: {len(mixed)}", flush=True)
    for m in mixed:
        print(
            f"  кластер {m['cluster']}: {m['size']} записей, группы {m['groups']}, "
            f"дикий {m['wt_segment_median']} против мутантов {m['mut_segment_median']}, "
            f"разница {m['difference']}",
            flush=True,
        )
    return 0


if __name__ == "__main__":
    sys.exit(main())
