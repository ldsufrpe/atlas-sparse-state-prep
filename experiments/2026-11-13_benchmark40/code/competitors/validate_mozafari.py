"""Validate run_mozafari.py against dd_mozafari_benchmark.csv and atlas_results_40_settings.csv.

Writes validation_mozafari.csv (setting_id, M, truncation, variant, cnot_port, cnot_report, match, + extra columns).
Sections:
  1. published form: the three variants, both truncations, on the validation settings of INTERFACE.md;
  2. order-search scan (only with --scan40): for every one of the 40 settings, report truncation
     (firstM), the paper-variant CNOT of the best order after k = 0..n-1 adjacent-transposition
     evaluations (paper cost only: no simulation, no pruning). It shows which deterministic cap
     reproduces the report's wall-clock-limited search (column k_reproducing);
  3. determinism (run twice) on one setting; CSV-only check of the 40-setting table column.
Usage: python validate_mozafari.py [--scan40]
"""
import csv
import os
import sys
import time

import _bootstrap  # noqa: F401
import numpy as np

import dd_mozafari as dd
import run_mozafari
from settings import load_support, REPORT_CONJUNTO, DATASET_BY_ID, all_settings

HERE = os.path.dirname(os.path.abspath(__file__))
REPDIR = os.path.normpath(os.path.join(HERE, "..", "..", "..", "..", "reference", "ATLAS_final_completo"))
RC = os.path.join(REPDIR, "resultados_concorrentes")
OUT = os.path.join(HERE, "validation_mozafari.csv")

SETTINGS = [(s, M) for s in ("hub16", "hub20", "rand20") for M in (16, 64, 256, 1024)] + \
           [(s, M) for s in ("hub32", "rand32") for M in (16, 64)]
TRUNCS = ("topM", "firstM")


def report():
    with open(os.path.join(RC, "dd_mozafari_benchmark.csv"), encoding="utf8") as f:
        return {(r["conjunto"], int(r["M"]), r["metodo"]): r for r in csv.DictReader(f)}


def trajectory(keys, amps, n):
    """Replays dd.best_order step by step: (candidate name, cost after k swaps for k=0..n-1, order name per k)."""
    keys = [int(k) for k in keys]; amps = np.asarray(amps, float); amps = amps / np.linalg.norm(amps)
    res = {name: (dd.paper_cost_for_order(keys, amps, n, o)[0], o) for name, o in dd.candidate_orders(keys, amps, n).items()}
    bname = min(res, key=lambda k: res[k][0]); bc, bo = res[bname][0], list(res[bname][1])
    costs = [bc]; names = [bname]
    for i in range(n - 1):
        o2 = bo[:]; o2[i], o2[i + 1] = o2[i + 1], o2[i]
        c2 = dd.paper_cost_for_order(keys, amps, n, o2)[0]
        if c2 < bc:
            bc, bo = c2, o2
        costs.append(bc); names.append(bname + ("+swap" if bo != list(res[bname][1]) else ""))
    return costs, names


def main(scan40=False):
    rep = report(); rows = []; cache = {}
    for sid, M in SETTINGS:
        lab = REPORT_CONJUNTO[sid]
        for tr in TRUNCS:
            P, A, n = load_support(sid, M, tr)
            key = (sid, M, tuple(P)); reused = key in cache
            if not reused:
                t0 = time.time(); res = run_mozafari.run(P, A, n, simulate=True); cache[key] = (res, time.time() - t0)
            res, secs = cache[key]
            for r in res:
                rr = rep.get((lab, M, run_mozafari.REPORT_LABEL[r["variant"]]))
                cr = int(rr["cnot"]) if rr else None
                order = r["notes"].split(";")[0].replace("order=", "")
                rorder = rr["notes"].split(";")[0].replace("ordem=", "") if rr else ""
                rows.append(dict(setting_id=sid, M=M, truncation=tr, variant=r["variant"], cnot_port=r["cnot"], cnot_report=cr,
                                 match=(cr == r["cnot"]) if cr is not None else None,
                                 toffoli_port=r["toffoli"], toffoli_report=int(rr["toffoli"]) if rr else None,
                                 anc_port=r["anc"], anc_report=int(rr["anc"]) if rr else None, fid=r["fid"], clean=r["clean"],
                                 secs=round(secs, 2), check=f"published; order port={order}, report={rorder}"
                                 + ("; same support as topM, result reused" if reused else "")))
            print(sid, M, tr, [(r["variant"], r["cnot"]) for r in res], f"{secs:.1f}s", flush=True)

    if scan40:
        for sid, M in all_settings():
            P, A, n = load_support(sid, M, "firstM")
            t0 = time.time(); costs, names = trajectory(P, A, n); secs = time.time() - t0
            rr = rep[(REPORT_CONJUNTO[sid], M, "DD-Mozafari (melhor ordem)")]
            rc = int(rr["cnot"]); rorder = rr["notes"].split(";")[0].replace("ordem=", "")
            ks = [k for k, (c, nm) in enumerate(zip(costs, names)) if c == rc and nm == rorder]
            rows.append(dict(setting_id=sid, M=M, truncation="firstM", variant="DD best order (order-search scan, paper cost)",
                             cnot_port=costs[-1], cnot_report=rc, match=costs[-1] == rc, secs=round(secs, 2),
                             k_reproducing=(f"{ks[0]}..{ks[-1]}" if ks else "none"), n_minus_1=n - 1,
                             check=f"full pass ({n - 1} swaps) cost={costs[-1]} order={names[-1]}; report order={rorder}; "
                                   f"cost after k swaps: k=0:{costs[0]}"))
            print("scan", sid, M, "full", costs[-1], "report", rc, "k reproducing", rows[-1]["k_reproducing"], "of", n - 1,
                  f"{secs:.1f}s", flush=True)

    P, A, n = load_support("rand20", 64, "firstM")
    same = run_mozafari.run(P, A, n) == run_mozafari.run(P, A, n)
    print("determinism run twice identical:", same)
    rows.append(dict(setting_id="rand20", M=64, truncation="firstM", variant="check: run() twice identical",
                     cnot_port=int(same), cnot_report=1, match=same, check="determinism"))

    with open(os.path.join(REPDIR, "dados", "atlas_results_40_settings.csv"), encoding="utf8") as f:
        T40 = list(csv.DictReader(f))
    lab40 = {DATASET_BY_ID[s][5].replace("²", "^2").replace("T2", "T_2"): s for s in DATASET_BY_ID}
    cnt = {k: 0 for k in REPORT_LABEL_KEYS}
    for r in T40:
        sid = lab40[r["dataset"]]; M = int(r["M"]); v = int(r["Mozafari DD (original)"])
        for k in REPORT_LABEL_KEYS:
            cnt[k] += v == int(rep[(REPORT_CONJUNTO[sid], M, k)]["cnot"])
    print("40-setting table column 'Mozafari DD (original)' equals:", cnt)
    for k, c in cnt.items():
        rows.append(dict(setting_id="all40", M="", truncation="", variant=f"check: table column == {k}", cnot_port=c,
                         cnot_report=len(T40), match=c == len(T40), check="CSV-only cross-check"))

    cols = ["setting_id", "M", "truncation", "variant", "cnot_port", "cnot_report", "match", "toffoli_port", "toffoli_report",
            "anc_port", "anc_report", "fid", "clean", "secs", "k_reproducing", "n_minus_1", "check"]
    with open(OUT, "w", newline="", encoding="utf8") as f:
        w = csv.DictWriter(f, fieldnames=cols); w.writeheader()
        for r in rows:
            w.writerow({k: r.get(k, "") for k in cols})
    print("wrote", OUT)


REPORT_LABEL_KEYS = ("DD-Mozafari (ordem natural)", "DD-Mozafari (melhor ordem)", "DD-Mozafari + poda de controles")

if __name__ == "__main__":
    main(scan40="--scan40" in sys.argv)
