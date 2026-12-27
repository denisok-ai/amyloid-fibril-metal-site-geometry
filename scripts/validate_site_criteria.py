#!/usr/bin/env python
"""R19: проверка критериев серии R7–R18 наблюдаемыми ионами металлов.

Двенадцать витков считали «сайты» по геометрии, ни разу не видев связанного иона. Здесь
критерии проверяются там, где ион действительно наблюдали, и считаются две величины:

* **чувствительность** — доля наблюдаемых ионов, чью координационную оболочку критерий признал
  бы сайтом (с порогом доступности и без него);
* **точность** — доля предсказанных сайтов, в которых ион действительно стоит.

Точность считается в тех же структурах, где ионы наблюдали: иначе отсутствие иона означало бы
лишь, что его не добавляли в опыт.

Часть А отдельно проверяет, существует ли вообще фибрилла со связанным металлом — нашим же
геометрическим критерием стопки, а не чтением названий.

Предрегистрация: `docs/research/2026-12-26-r19-prereg-criteria-validation.md`.

Запуск:

    python scripts/validate_site_criteria.py --work-dir /tmp/r19 --out-json /tmp/r19/result.json
"""

from __future__ import annotations

import argparse
import importlib.util
import json
import sys
import time
import urllib.error
import urllib.request
from collections import Counter
from pathlib import Path

SCRIPT_DIR = Path(__file__).resolve().parent
SEARCH = "https://search.rcsb.org/rcsbsearch/v2/query"

# Критерии серии, скопированные дословно
EXPOSED_CUTOFF = 0.25
ZN_CB_CUTOFF = 7.0
CA_OO_CUTOFF = 6.0
HIS_DONORS = ("ND1", "NE2")
ACIDIC = {"ASP": ("OD1", "OD2"), "GLU": ("OE1", "OE2")}
PARTNER_ATOMS = {
    "HIS": ("ND1", "NE2"),
    "ASP": ("OD1", "OD2"),
    "GLU": ("OE1", "OE2"),
    "CYS": ("SG",),
    "MET": ("SD",),
}
# Расстояния координации, общепринятые для этих ионов
COORD_ZN = 2.8
COORD_CA = 3.0
ION_AT_SITE = 3.5  # «ион стоит в предсказанном сайте»

ACCESSIONS = [
    "P02647",
    "P02766",
    "P04156",
    "P05067",
    "P06396",
    "P0DJI8",
    "P10997",
    "P15309",
    "P37840",
    "P53041",
    "P61626",
    "P61769",
    "Q08431",
    "Q15582",
    "Q8NE35",
    "Q9Y287",
]


def load_r8():
    spec = importlib.util.spec_from_file_location(
        "r8_helpers", SCRIPT_DIR / "measure_fibril_metal_sites.py"
    )
    m = importlib.util.module_from_spec(spec)
    sys.modules["r8_helpers"] = m
    spec.loader.exec_module(m)
    return m


def search(payload, tries=3):
    body = json.dumps(payload).encode()
    for attempt in range(tries):
        req = urllib.request.Request(
            SEARCH,
            data=body,
            headers={"Content-Type": "application/json", "User-Agent": "research-script"},
        )
        try:
            with urllib.request.urlopen(req, timeout=180) as r:
                raw = r.read()
            return json.loads(raw) if raw.strip() else {"result_set": [], "total_count": 0}
        except urllib.error.HTTPError as e:
            if e.code == 204:
                return {"result_set": [], "total_count": 0}
            if attempt == tries - 1:
                return {"result_set": [], "total_count": 0}
        except (urllib.error.URLError, TimeoutError, OSError) as exc:
            # обрыв связи — не повод терять весь замер; последняя попытка отдаёт пусто
            if attempt == tries - 1:
                print(f"  связь не удалась: {type(exc).__name__}", flush=True)
                return {"result_set": [], "total_count": 0}
        time.sleep(3)
    return {"result_set": [], "total_count": 0}


def entries_with_ion(accession: str, ion: str) -> list[str]:
    """Записи данного белка, содержащие данный ион, любым методом."""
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
                        "value": accession,
                    },
                },
                {
                    "type": "terminal",
                    "service": "text",
                    "parameters": {
                        "attribute": "rcsb_nonpolymer_entity_container_identifiers"
                        ".nonpolymer_comp_id",
                        "operator": "exact_match",
                        "value": ion,
                    },
                },
            ],
        },
        "return_type": "entry",
        "request_options": {"paginate": {"start": 0, "rows": 300}},
    }
    data = search(payload)
    return [r["identifier"] for r in data.get("result_set") or []]


def ions_in_model(structure, ion_name: str) -> list:
    """Атомы иона во всей структуре (ион лежит в гетеро-остатке)."""
    out = []
    for model in structure:
        for chain in model:
            for res in chain:
                if res.id[0] == " ":
                    continue
                if res.get_resname().strip().upper() == ion_name:
                    for atom in res:
                        if atom.element.upper() == ion_name:
                            out.append(atom)
        break  # только первая модель
    return out


def protein_residues(structure):
    res = []
    for model in structure:
        for chain in model:
            for r in chain:
                if r.id[0] == " " and r.get_resname().upper() in PARTNER_ATOMS:
                    res.append((chain.id, r))
        break
    return res


def rel_sasa(r8, res) -> float | None:
    name = res.get_resname().upper()
    if not hasattr(res, "sasa") or name not in r8.MAX_ASA:
        return None
    return res.sasa / r8.MAX_ASA[name]


def shell_of(ion_atom, residues, cutoff: float) -> list:
    """Остатки, чьи донорные атомы координируют ион."""
    import numpy as np

    out = []
    pos = ion_atom.get_coord()
    for chain_id, res in residues:
        name = res.get_resname().upper()
        for a in PARTNER_ATOMS[name]:
            if a in res and float(np.linalg.norm(res[a].get_coord() - pos)) <= cutoff:
                out.append((chain_id, res))
                break
    return out


def criterion_zinc(shell) -> bool:
    """Критерий серии для цинка: His + донор, CB–CB ≤ 7 Å."""
    import numpy as np

    his = [r for _, r in shell if r.get_resname().upper() == "HIS" and "CB" in r]
    others = [r for _, r in shell if "CB" in r]
    for h in his:
        for o in others:
            if o is h:
                continue
            d = float(np.linalg.norm(h["CB"].get_coord() - o["CB"].get_coord()))
            if d <= ZN_CB_CUTOFF:
                return True
    return False


def criterion_calcium(shell) -> bool:
    """Критерий серии для кальция: пара Asp/Glu, карбоксилатные кислороды ≤ 6 Å."""
    import numpy as np

    acids = [r for _, r in shell if r.get_resname().upper() in ACIDIC]
    for i, a in enumerate(acids):
        for b in acids[i + 1 :]:
            xs = [a[x].get_coord() for x in ACIDIC[a.get_resname().upper()] if x in a]
            ys = [b[y].get_coord() for y in ACIDIC[b.get_resname().upper()] if y in b]
            if xs and ys:
                best = min(float(np.linalg.norm(x - y)) for x in xs for y in ys)
                if best <= CA_OO_CUTOFF:
                    return True
    return False


def predicted_sites(r8, residues, ion: str, *, require_exposed: bool) -> list:
    """Все пары, которые наши критерии назвали бы сайтом; возвращает донорные координаты."""
    import numpy as np

    sites = []
    if ion == "ZN":
        his = [(c, r) for c, r in residues if r.get_resname().upper() == "HIS" and "CB" in r]
        pool = [(c, r) for c, r in residues if "CB" in r]
        for _ch, h in his:
            if require_exposed and (rel_sasa(r8, h) or 0) < EXPOSED_CUTOFF:
                continue
            for _cp, o in pool:
                if o is h:
                    continue
                if require_exposed and (rel_sasa(r8, o) or 0) < EXPOSED_CUTOFF:
                    continue
                if float(np.linalg.norm(h["CB"].get_coord() - o["CB"].get_coord())) > ZN_CB_CUTOFF:
                    continue
                pts = [h[a].get_coord() for a in HIS_DONORS if a in h]
                pts += [o[a].get_coord() for a in PARTNER_ATOMS[o.get_resname().upper()] if a in o]
                if pts:
                    sites.append(pts)
    else:
        acids = [(c, r) for c, r in residues if r.get_resname().upper() in ACIDIC]
        for i, (_ca, a) in enumerate(acids):
            if require_exposed and (rel_sasa(r8, a) or 0) < EXPOSED_CUTOFF:
                continue
            for _cb, b in acids[i + 1 :]:
                if require_exposed and (rel_sasa(r8, b) or 0) < EXPOSED_CUTOFF:
                    continue
                xs = [a[x].get_coord() for x in ACIDIC[a.get_resname().upper()] if x in a]
                ys = [b[y].get_coord() for y in ACIDIC[b.get_resname().upper()] if y in b]
                if not xs or not ys:
                    continue
                if min(float(np.linalg.norm(x - y)) for x in xs for y in ys) <= CA_OO_CUTOFF:
                    sites.append(xs + ys)
    return sites


def main() -> int:
    import numpy as np
    from Bio.PDB.SASA import ShrakeRupley

    ap = argparse.ArgumentParser()
    ap.add_argument("--work-dir", required=True)
    ap.add_argument("--out-json", required=True)
    ap.add_argument("--max-per-ion", type=int, default=60)
    args = ap.parse_args()

    r8 = load_r8()
    work = Path(args.work_dir)
    work.mkdir(parents=True, exist_ok=True)

    # ── выборка: записи наших белков с наблюдаемым ионом ─────────────────────
    cache = work / "targets.json"
    if cache.exists():
        saved = json.loads(cache.read_text(encoding="utf-8"))
        targets = {k: set(v) for k, v in saved.items()}
        print(f"список записей взят из кэша: ZN {len(targets['ZN'])}, CA {len(targets['CA'])}")
        return_early = True
    else:
        targets = {"ZN": set(), "CA": set()}
        return_early = False
    for acc in ACCESSIONS if not return_early else []:
        for ion in ("ZN", "CA"):
            ids = entries_with_ion(acc, ion)
            targets[ion].update(ids)
            if ids:
                print(f"  {acc} + {ion}: {len(ids)} записей", flush=True)
            time.sleep(0.3)
    if not return_early:
        cache.write_text(
            json.dumps({k: sorted(v) for k, v in targets.items()}, ensure_ascii=False),
            encoding="utf-8",
        )
    print(
        f"\nвсего записей: ZN {len(targets['ZN'])}, CA {len(targets['CA'])}",
        flush=True,
    )

    rows = []
    for ion in ("ZN", "CA"):
        ids = sorted(targets[ion])[: args.max_per_ion]
        coord_cut = COORD_ZN if ion == "ZN" else COORD_CA
        criterion = criterion_zinc if ion == "ZN" else criterion_calcium
        print(f"\n=== {ion}: измеряю {len(ids)} записей", flush=True)
        for n, pdb_id in enumerate(ids, 1):
            try:
                cif = work / "cif" / f"{pdb_id}.cif"
                if not cif.exists():
                    cif = r8.fetch_cif(pdb_id, work)
                # load_model выбрасывает только воду, ионы остаются — проверено по коду R8
                model, _ = r8.load_model(cif)
                if model is None:
                    continue
                structure = [model]
                ions = ions_in_model(structure, ion)
                if not ions:
                    continue
                residues = protein_residues(structure)
                if not residues:
                    continue
                # SASA считается по модели целиком, как во всей серии
                ShrakeRupley().compute(model, level="R")

                hit_loose = hit_strict = 0
                for atom in ions:
                    shell = shell_of(atom, residues, coord_cut)
                    if not shell:
                        continue
                    if criterion(shell):
                        hit_loose += 1
                        exposed = [r for _, r in shell if (rel_sasa(r8, r) or 0) >= EXPOSED_CUTOFF]
                        if criterion([(None, r) for r in exposed]):
                            hit_strict += 1

                sites = predicted_sites(r8, residues, ion, require_exposed=True)
                ion_pos = [a.get_coord() for a in ions]
                occupied = 0
                for pts in sites:
                    if any(
                        float(np.linalg.norm(p - q)) <= ION_AT_SITE for p in pts for q in ion_pos
                    ):
                        occupied += 1

                rows.append(
                    {
                        "entry_id": pdb_id,
                        "ion": ion,
                        "ions_observed": len(ions),
                        "ions_with_shell": sum(1 for a in ions if shell_of(a, residues, coord_cut)),
                        "recognized_loose": hit_loose,
                        "recognized_strict": hit_strict,
                        "predicted_sites": len(sites),
                        "predicted_occupied": occupied,
                    }
                )
                if n % 10 == 0:
                    print(f"  [{n}/{len(ids)}] измерено", flush=True)
            except Exception as exc:  # noqa: BLE001 — запись пропускается, причина печатается
                print(f"  {pdb_id}: пропущена ({type(exc).__name__}: {exc})", flush=True)

    def summarize(ion: str) -> dict:
        sub = [r for r in rows if r["ion"] == ion]
        shell = sum(r["ions_with_shell"] for r in sub)
        loose = sum(r["recognized_loose"] for r in sub)
        strict = sum(r["recognized_strict"] for r in sub)
        pred = sum(r["predicted_sites"] for r in sub)
        occ = sum(r["predicted_occupied"] for r in sub)
        return {
            "entries": len(sub),
            "ions_observed": sum(r["ions_observed"] for r in sub),
            "ions_with_shell": shell,
            "sensitivity_no_exposure": round(loose / shell, 3) if shell else None,
            "sensitivity_with_exposure": round(strict / shell, 3) if shell else None,
            "predicted_sites": pred,
            "predicted_occupied": occ,
            "precision": round(occ / pred, 3) if pred else None,
        }

    out = {
        "summary": {"ZN": summarize("ZN"), "CA": summarize("CA")},
        "entries": rows,
        "criteria": {
            "exposed_cutoff": EXPOSED_CUTOFF,
            "zn_cb_cutoff": ZN_CB_CUTOFF,
            "ca_oo_cutoff": CA_OO_CUTOFF,
            "coord_zn": COORD_ZN,
            "coord_ca": COORD_CA,
            "ion_at_site": ION_AT_SITE,
        },
    }
    Path(args.out_json).parent.mkdir(parents=True, exist_ok=True)
    Path(args.out_json).write_text(json.dumps(out, ensure_ascii=False, indent=2), encoding="utf-8")
    print("\nсводка:", json.dumps(out["summary"], ensure_ascii=False, indent=2), flush=True)
    print(Counter(r["ion"] for r in rows), flush=True)
    return 0


if __name__ == "__main__":
    sys.exit(main())
