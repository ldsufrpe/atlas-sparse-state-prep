"""Validate run_qw.py against gonzales_quantum_walks_resultados.csv, gonzales_qw_afim_v2.csv and
atlas_results_40_settings.csv.

Writes validation_qw.csv (setting_id, M, truncation, variant, cnot_port, cnot_report, match, + extra columns).
Sections:
  1. published form: the variants of report_run_qw.py, both truncations, on the validation settings
     (n=16, 20 for M <= 256: M=1024 takes >2 min per run here; plus M=16, 64 for hub32 and rand32);
  2. plug-in: cost(P) on the untransformed support, and cost(T(P)) + |T| on the report's transformed
     support (T from the notes of gonzales_qw_afim_v2.csv, M=16 only; GC at M=64 costs ~4 min per call);
  3. determinism (run twice) and cost == build['cnot'] on one setting; CSV-only check of the table column.
Usage:
  python validate_qw.py --part W/N    # run the W-th of N slices of section 1 (parallel workers)
  python validate_qw.py --final       # sections 2-3, then merge all part files into validation_qw.csv
"""
import csv
import glob
import os
import sys
import time

import _bootstrap  # noqa: F401
import numpy as np

import run_qw
from settings import load_support, REPORT_CONJUNTO, DATASET_BY_ID

HERE = os.path.dirname(os.path.abspath(__file__))
REPDIR = os.path.normpath(os.path.join(HERE, "..", "..", "..", "..", "reference", "ATLAS_final_completo"))
RC = os.path.join(REPDIR, "resultados_concorrentes")
OUT = os.path.join(HERE, "validation_qw.csv")
COLS = ["setting_id", "M", "truncation", "variant", "cnot_port", "cnot_report", "match", "toffoli_port", "toffoli_report",
        "anc_port", "anc_report", "fid", "secs", "check"]

# (setting, M, truncations); expensive tasks first so that slices balance
TASKS = [("rand20", 64, ("firstM",)), ("rand20", 64, ("topM",)), ("rand32", 64, ("firstM",)), ("rand32", 64, ("topM",)),
         ("hub16", 64, ("topM", "firstM")), ("hub20", 64, ("topM", "firstM")), ("hub32", 64, ("topM", "firstM")),
         ("hub16", 256, ("topM", "firstM")), ("hub20", 256, ("topM", "firstM")),
         ("rand20", 256, ("firstM",)), ("rand20", 256, ("topM",))] + \
        [(s, 16, ("topM", "firstM")) for s in ("hub16", "hub20", "rand20", "hub32", "rand32")]


def read(name, d=RC):
    with open(os.path.join(d, name), encoding="utf8") as f:
        return list(csv.DictReader(f))


def write(path, rows):
    with open(path, "w", newline="", encoding="utf8") as f:
        w = csv.DictWriter(f, fieldnames=COLS); w.writeheader()
        for r in rows:
            w.writerow({k: r.get(k, "") for k in COLS})


def published(part, nparts):
    rep = {(r["conjunto"], int(r["M"]), r["metodo"]): r for r in read("gonzales_quantum_walks_resultados.csv")}
    rows = []
    for ti, (sid, M, truncs) in enumerate(TASKS):
        if ti % nparts != part:
            continue
        lab = REPORT_CONJUNTO[sid]; cache = {}
        for tr in truncs:
            P, A, n = load_support(sid, M, tr); key = tuple(P); reused = key in cache
            if not reused:
                t0 = time.time(); cache[key] = (run_qw.run(P, A, n, simulate=True), time.time() - t0)
            res, secs = cache[key]
            for r in res:
                rr = rep.get((lab, M, r["variant"])); cr = int(rr["cnot"]) if rr else None
                rows.append(dict(setting_id=sid, M=M, truncation=tr, variant=r["variant"], cnot_port=r["cnot"], cnot_report=cr,
                                 match=(cr == r["cnot"]) if cr is not None else None,
                                 toffoli_port=r["toffoli"], toffoli_report=int(rr["toffoli"]) if rr else None,
                                 anc_port=r["anc"], anc_report=int(rr["anc"]) if rr else None, fid=r["fid"],
                                 secs=round(secs, 1), check="published" + ("; same support as topM, result reused" if reused else "")))
            mn = run_qw.competitor_value(res); mr = min(int(rep[(lab, M, r["variant"])]["cnot"]) for r in res)
            rows.append(dict(setting_id=sid, M=M, truncation=tr, variant="competitor value (min over variants)", cnot_port=mn,
                             cnot_report=mr, match=mn == mr, secs=round(secs, 1), check="published"))
            print(sid, M, tr, [(r["variant"][3:], r["cnot"]) for r in res], f"{secs:.1f}s", flush=True)
    write(os.path.join(HERE, f"validation_qw.part{part}.csv"), rows)


def final():
    rows = []
    # 2. plug-in on untransformed / transformed supports (report truncation firstM), M=16
    v2 = {(r["conjunto"], int(r["M"])): r for r in read("gonzales_qw_afim_v2.csv")}
    for sid in ("hub16", "hub20", "rand20", "hub32", "rand32"):
        r = v2[(REPORT_CONJUNTO[sid], 16)]
        P, A, n = load_support(sid, 16, "firstM")
        t0 = time.time(); c0 = run_qw.cost(P, n); s0 = time.time() - t0
        rows.append(dict(setting_id=sid, M=16, truncation="firstM", variant="plug-in cost, untransformed", cnot_port=c0,
                         cnot_report=int(r["best_sem"]), match=c0 == int(r["best_sem"]), secs=round(s0, 1),
                         check="plug-in vs gonzales_qw_afim_v2 best_sem"))
        notes = r["notes"]
        if "T=" in notes:
            Ts =notes.split("T=")[1].split("; ")[0].split(";")
            T = [tuple(int(x) for x in ct.split(">")) for ct in Ts if ct]
            S = list(P)
            for c, t in T:
                S = [x ^ (((x >> c) & 1) << t) for x in S]
            t0 = time.time(); c1 = run_qw.cost(S, n) + len(T); s1 = time.time() - t0
            rep_v = int(r["best_com"]) if len(T) == int(r["cnots_transf"]) else None
            rows.append(dict(setting_id=sid, M=16, truncation="firstM", variant="plug-in cost(T(P))+|T|", cnot_port=c1,
                             cnot_report=rep_v, match=(c1 == rep_v) if rep_v is not None else None, secs=round(s1, 1),
                             check=f"plug-in on report transform T={T} (report variant: {r['variante_com']}; "
                                   f"port <= report expected since the plug-in takes the min over NL2 and GC)"))
        print("plug-in", sid, rows[-1]["cnot_port"], rows[-1]["cnot_report"], flush=True)

    # 3. determinism and cost == build
    P, A, n = load_support("hub16", 16, "topM")
    same = run_qw.run(P, A, n) == run_qw.run(P, A, n)
    b = run_qw.build(P, A, n); c = run_qw.cost(P, n)
    print("determinism:", same, "| cost == build:", c, b["cnot"], "fid", b["fid"])
    rows.append(dict(setting_id="hub16", M=16, truncation="topM", variant="check: run() twice identical", cnot_port=int(same),
                     cnot_report=1, match=same, check="determinism"))
    rows.append(dict(setting_id="hub16", M=16, truncation="topM", variant="check: cost == build['cnot']", cnot_port=c,
                     cnot_report=b["cnot"], match=c == b["cnot"], fid=b["fid"], check="plug-in consistency"))

    # CSV-only: table column == min over the report variants; untransformed plug-in column == the same
    rep = read("gonzales_quantum_walks_resultados.csv")
    T40 = read("atlas_results_40_settings.csv", os.path.join(REPDIR, "dados"))
    lab40 = {DATASET_BY_ID[s][5].replace("²", "^2").replace("T2", "T_2"): s for s in DATASET_BY_ID}
    col_pl = [k for k in T40[0] if k.startswith("Quantum walks (untransformed")][0]
    ok_min = ok_pl = lin_wins = 0
    for r in T40:
        sid = lab40[r["dataset"]]; M = int(r["M"])
        vs = {x["metodo"]: int(x["cnot"]) for x in rep if x["conjunto"] == REPORT_CONJUNTO[sid] and int(x["M"]) == M}
        ok_min += int(r["Quantum walks (original)"]) == min(vs.values())
        ok_pl += int(r[col_pl]) == int(r["Quantum walks (original)"])
        lin_wins += vs["QW MHS Linear"] < min(v for k, v in vs.items() if k != "QW MHS Linear")
    print("table: original == min variants:", ok_min, "/40; untransformed plug-in == original:", ok_pl,
          "/40; MHS Linear strictly best:", lin_wins)
    rows.append(dict(setting_id="all40", variant="check: table column == min over report variants", cnot_port=ok_min,
                     cnot_report=40, match=ok_min == 40, check="CSV-only cross-check"))
    rows.append(dict(setting_id="all40", variant="check: MHS Linear strictly best (settings)", cnot_port=lin_wins,
                     cnot_report=0, match=lin_wins == 0, check="CSV-only: plug-in rule equals competitor value if 0"))

    parts = sorted(glob.glob(os.path.join(HERE, "validation_qw.part*.csv")))
    allrows = []
    for p in parts:
        with open(p, encoding="utf8") as f:
            allrows += list(csv.DictReader(f))
    order = {(s, M): i for i, (s, M, _) in enumerate(sorted(TASKS, key=lambda t: (t[0], t[1])))}
    allrows.sort(key=lambda r: (order.get((r["setting_id"], int(r["M"])), 0), r["truncation"] != "topM"))
    write(OUT, allrows + rows)
    for p in parts:
        os.remove(p)
    print("wrote", OUT, "from", len(parts), "part files")


if __name__ == "__main__":
    if "--final" in sys.argv:
        final()
    else:
        w, nw = map(int, sys.argv[sys.argv.index("--part") + 1].split("/"))
        published(w, nw)
