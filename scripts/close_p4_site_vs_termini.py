#!/usr/bin/env python
"""Закрытие П4 витка R24: связано ли наличие сайта с контактом концов ядра.

Предсказание П4 требовало сравнить медиану расстояния между концами упорядоченного ядра **у
записей с сайтом и без него** — различие ожидалось меньше 5 Å. Скрипт витка R24 определял, где
стоят остатки сайта, но не собран ли он, поэтому П4 остался неизмеренным. Здесь обе величины
считаются по одной и той же записи.

Сайты берутся те, что найдены серией, с исправленными порогами R19:

* **Aβ42** — кальциевая пара `Glu22` + `Asp23`: карбоксилатные кислороды ближе 4,0 Å, оба остатка
  поверхностны (rel.SASA ≥ 0,25);
* **транстиретин** — нативный цинковый мотив `HXHXE`: `His88` + `His90` + `Glu92`, судя по
  ближайшей паре донорных остатков, порог CB–CB 8,0 Å, оба поверхностны.

По R14 и R20 у транстиретина мотив не собран ни в одной фибрилле. Если это воспроизведётся, для
него П4 **неопределимо**: двух групп для сравнения нет. Это не уклонение от проверки, а её
результат, и он печатается явно.

Запуск:

    python scripts/close_p4_site_vs_termini.py --work-dir /root/r24work --out-json /root/p4.json
"""

from __future__ import annotations

import argparse
import importlib.util
import json
import statistics
import sys
from pathlib import Path

SCRIPT_DIR = Path(__file__).resolve().parent

APP = "P05067"
TTR = "P02766"

CA_OO = 4.0  # исправленный порог R19 для кальциевой пары
ZN_CB = 8.0  # исправленный порог R19 для цинковой пары
EXPOSED = 0.25

CARBOXYL = {"ASP": ("OD1", "OD2"), "GLU": ("OE1", "OE2")}


def load_module(name: str, filename: str):
    spec = importlib.util.spec_from_file_location(name, SCRIPT_DIR / filename)
    mod = importlib.util.module_from_spec(spec)
    sys.modules[name] = mod
    spec.loader.exec_module(mod)
    return mod


def exposed(r8, res) -> float:
    name = res.get_resname().upper()
    if not hasattr(res, "sasa") or name not in r8.MAX_ASA:
        return 0.0
    return res.sasa / r8.MAX_ASA[name]


def abeta_site(r8, pack: dict[int, object]) -> bool:
    """Кальциевая пара Glu22 + Asp23: ближайшие карбоксилатные кислороды и доступность обоих."""
    import numpy as np

    a, b = pack.get(22), pack.get(23)
    if a is None or b is None:
        return False
    na, nb = a.get_resname().upper(), b.get_resname().upper()
    if na not in CARBOXYL or nb not in CARBOXYL:
        return False  # у мутантов карбоксилата нет — это состав, а не геометрия
    xs = [a[x].get_coord() for x in CARBOXYL[na] if x in a]
    ys = [b[y].get_coord() for y in CARBOXYL[nb] if y in b]
    if not xs or not ys:
        return False
    d = min(float(np.linalg.norm(x - y)) for x in xs for y in ys)
    return d <= CA_OO and exposed(r8, a) >= EXPOSED and exposed(r8, b) >= EXPOSED


def ttr_site(r8, pack: dict[int, object]) -> bool:
    """Мотив HXHXE: обе донорные пары в пределах порога и остатки поверхностны."""
    import numpy as np

    h88, h90, e92 = pack.get(88), pack.get(90), pack.get(92)
    if not (h88 and h90 and e92):
        return False
    names = [h88.get_resname().upper(), h90.get_resname().upper(), e92.get_resname().upper()]
    if names != ["HIS", "HIS", "GLU"]:
        return False
    try:
        cb = [r["CB"].get_coord() for r in (h88, h90, e92)]
    except KeyError:
        return False
    d_hh = float(np.linalg.norm(cb[0] - cb[1]))
    d_he = float(np.linalg.norm(cb[0] - cb[2]))
    if max(d_hh, d_he) > ZN_CB:
        return False
    return all(exposed(r8, r) >= EXPOSED for r in (h88, h90, e92))


def main() -> int:
    from Bio.PDB.SASA import ShrakeRupley

    ap = argparse.ArgumentParser()
    ap.add_argument("--work-dir", required=True)
    ap.add_argument("--out-json", required=True)
    args = ap.parse_args()

    r8 = load_module("r8", "measure_fibril_metal_sites.py")
    tau_mod = load_module("tau_sites", "measure_tau_metal_sites.py")
    mct = load_module("mct", "measure_core_termini.py")
    work = Path(args.work_dir)

    checks = {"abeta": (APP, abeta_site), "ttr": (TTR, ttr_site)}
    out: dict[str, dict] = {}

    for group, (accession, has_site) in checks.items():
        ids = mct.entries_for(tau_mod.post, accession)
        print(f"{group}: записей — {len(ids)}", flush=True)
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

                dists, flags = [], []
                for cid in interior:
                    got = mct.termini_distance(by_chain[cid])
                    if got is None:
                        continue
                    dists.append(got[0])
                    flags.append(has_site(r8, by_chain[cid]))
                if not dists:
                    continue
                rows.append(
                    {
                        "entry_id": pdb_id,
                        "termini_distance": round(statistics.median(dists), 2),
                        "site_soft": any(flags),  # мягкое правило: сайт хоть в одной цепи
                        "protomer_share": round(sum(flags) / len(flags), 3),
                    }
                )
            except Exception as exc:  # noqa: BLE001
                print(f"  {pdb_id}: пропущена ({type(exc).__name__})", flush=True)
            if n % 25 == 0:
                print(f"  [{n}/{len(ids)}] пройдено", flush=True)

        with_site = [r["termini_distance"] for r in rows if r["site_soft"]]
        without = [r["termini_distance"] for r in rows if not r["site_soft"]]
        verdict: dict = {
            "entries": len(rows),
            "with_site": len(with_site),
            "without_site": len(without),
            "share_with_site": round(len(with_site) / len(rows), 3) if rows else None,
        }
        if with_site and without:
            m1, m2 = statistics.median(with_site), statistics.median(without)
            verdict.update(
                {
                    "median_with_site": round(m1, 2),
                    "median_without_site": round(m2, 2),
                    "difference": round(abs(m1 - m2), 2),
                    "p4_fulfilled": abs(m1 - m2) < 5.0,
                }
            )
        else:
            verdict["p4"] = (
                "неопределимо: одна из групп пуста, сравнивать не с чем "
                f"(с сайтом {len(with_site)}, без сайта {len(without)})"
            )
        out[group] = {"verdict": verdict, "rows": rows}
        print(f"{group}: {json.dumps(verdict, ensure_ascii=False)}", flush=True)

    Path(args.out_json).parent.mkdir(parents=True, exist_ok=True)
    Path(args.out_json).write_text(json.dumps(out, ensure_ascii=False, indent=2), encoding="utf-8")
    return 0


if __name__ == "__main__":
    sys.exit(main())
