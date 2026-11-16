"""Validate run_lll.run against the report CSVs (variant by variant, both truncations).

Output: validation_lll.csv with columns
  setting_id, M, truncation, variant, cnot_port, cnot_report, match,
  toffoli_port, toffoli_report, rot_port, rot_report, anc_port, anc_report, fid_port, clean_port, seconds
One extra row per (setting, M, truncation) has variant 'min-CNOT (benchmark value)': the port's
min-CNOT variant against the method's column of dados/atlas_results_40_settings.csv.
`seconds` is the wall time of one run(P, A, n, simulate=True) call (same on every row of that run).
When the two truncations give the identical support (Hubbard sets) the run is done once and reused.

Usage: python validate_lll.py [--settings hub16:16,64 rand20:1024 ...] [--out FILE] [--no-sim]
"""
import argparse
import csv
import os
import sys
import time

import numpy as np
import pandas as pd

import _bootstrap  # noqa: F401
from settings import REPORT_CONJUNTO, load_support, family_of, n_of
import run_lll as R

KEY = "lll"
REPORT_SMALL = "luo_li_li_sqsp_benchmark.csv"
REPORT_LARGE = "luo_li_li_sqsp_n_grande.csv"
ATLAS_COL = "Luo-Li-Li (original)"
DEFAULT_SETTINGS = [("hub16", (16, 64, 256, 1024)), ("hub20", (16, 64, 256, 1024)),
                    ("rand20", (16, 64, 256, 1024)), ("hub32", (16, 64)), ("rand32", (16, 64))]
DETERMINISM_CHECK = ("rand20", 64, "firstM")

HERE = os.path.dirname(os.path.abspath(__file__))
PKG = os.path.normpath(os.path.join(HERE, "..", "..", "..", "..", "reference", "ATLAS_final_completo"))
COLS = ["setting_id", "M", "truncation", "variant", "cnot_port", "cnot_report", "match",
        "toffoli_port", "toffoli_report", "rot_port", "rot_report", "anc_port", "anc_report",
        "fid_port", "clean_port", "seconds"]


def _num(x):
    return None if x is None or (isinstance(x, float) and np.isnan(x)) else int(x)


def load_report():
    rep = pd.concat([pd.read_csv(os.path.join(PKG, "resultados_concorrentes", f)) for f in (REPORT_SMALL, REPORT_LARGE)])
    atlas = pd.read_csv(os.path.join(PKG, "dados", "atlas_results_40_settings.csv"))
    return rep, atlas


def report_rows(rep, sid, M):
    sub = rep[(rep.conjunto == REPORT_CONJUNTO[sid]) & (rep.M == M)]
    return {r.metodo: r for r in sub.itertuples()}


def atlas_value(atlas, sid, M):
    sub = atlas[(atlas["type"] == family_of(sid)) & (atlas["n"] == n_of(sid)) & (atlas["M"] == M)]
    return _num(sub[ATLAS_COL].iloc[0]) if len(sub) == 1 else None


def parse_settings(args):
    if not args:
        return DEFAULT_SETTINGS
    out = []
    for a in args:
        sid, ms = a.split(":")
        out.append((sid, tuple(int(x) for x in ms.split(","))))
    return out


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--settings", nargs="*")
    ap.add_argument("--out", default=os.path.join(HERE, f"validation_{KEY}.csv"))
    ap.add_argument("--no-sim", action="store_true")
    ap.add_argument("--skip-determinism", action="store_true")
    a = ap.parse_args()
    simulate = not a.no_sim
    rep, atlas = load_report()
    out = []
    for sid, Ms in parse_settings(a.settings):
        for M in Ms:
            rrows = report_rows(rep, sid, M)
            cache = {}
            for tr in ("topM", "firstM"):
                P, A, n = load_support(sid, M, tr)
                key = (tuple(P), A.tobytes())
                if key in cache:
                    rows, sec = cache[key]
                else:
                    t0 = time.perf_counter()
                    rows = R.run(P, A, n, simulate=simulate)
                    sec = time.perf_counter() - t0
                    cache[key] = (rows, sec)
                for r in rows:
                    rr = rrows.get(r["report_variant"])
                    cr = _num(rr.cnot) if rr is not None else None
                    out.append(dict(setting_id=sid, M=M, truncation=tr, variant=r["variant"], cnot_port=r["cnot"],
                                    cnot_report=cr, match=(cr is not None and cr == r["cnot"]),
                                    toffoli_port=r["toffoli"], toffoli_report=_num(rr.toffoli) if rr is not None else None,
                                    rot_port=r["rot"], rot_report=_num(rr.rot) if rr is not None else None,
                                    anc_port=r["anc"], anc_report=_num(rr.anc) if rr is not None else None,
                                    fid_port=r["fid"], clean_port=r["clean"], seconds=round(sec, 2)))
                best = R.min_cnot(rows)
                av = atlas_value(atlas, sid, M)
                out.append(dict(setting_id=sid, M=M, truncation=tr, variant="min-CNOT (benchmark value)",
                                cnot_port=best["cnot"], cnot_report=av, match=(av is not None and av == best["cnot"]),
                                toffoli_port=best["toffoli"], toffoli_report=None, rot_port=best["rot"], rot_report=None,
                                anc_port=best["anc"], anc_report=None, fid_port=best["fid"], clean_port=best["clean"],
                                seconds=round(sec, 2)))
                last = out[-1]
                print(f"{sid} M={M} {tr}: {sum(o['match'] for o in out if o['setting_id'] == sid and o['M'] == M and o['truncation'] == tr)}"
                      f"/{len(rows) + 1} match, min-CNOT {last['cnot_port']} vs atlas {av}, {sec:.1f}s", flush=True)
            with open(a.out, "w", newline="") as fh:   # rewritten after every setting (partial results survive a kill)
                w = csv.DictWriter(fh, fieldnames=COLS)
                w.writeheader()
                w.writerows(out)
    if not a.skip_determinism:
        sid, M, tr = DETERMINISM_CHECK
        P, A, n = load_support(sid, M, tr)
        r1 = R.run(P, A, n, simulate=simulate)
        r2 = R.run(P, A, n, simulate=simulate)
        print(f"determinism check {sid} M={M} {tr}: {'identical' if r1 == r2 else 'DIFFERENT'}", flush=True)
    print(f"wrote {a.out}: {sum(o['match'] for o in out)}/{len(out)} rows match")
    return 0


if __name__ == "__main__":
    sys.exit(main())
