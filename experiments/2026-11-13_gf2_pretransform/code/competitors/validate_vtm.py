"""Validate run_vtm.py against the report CSVs (vilmart_ty_mang_benchmark.csv, vilmart_ty_mang_n_grande.csv,
vtm_unitario_afim_benchmark.csv, vtm_afim_benchmark.csv, atlas_results_40_settings.csv).

Writes validation_vtm.csv (setting_id, M, truncation, variant, cnot_port, cnot_report, match, + extra columns).
Sections:
  1. published form: both variants, both truncations, on the validation settings of INTERFACE.md;
  2. plug-in: cost(P) on the untransformed support and cost(T(P)) + |T| on the report's transformed
     support (T read from the notes of vtm_unitario_afim_benchmark.csv), report truncation (firstM);
  3. cost == build['cnot'] and determinism (run twice) on one setting;
  4. CSV-only cross-check of which variant the 40-setting table uses (no computation).
Usage: python validate_vtm.py
"""
import ast
import csv
import os
import re
import time

import _bootstrap  # noqa: F401
import numpy as np

import run_vtm
from settings import load_support, REPORT_CONJUNTO, DATASET_BY_ID

HERE = os.path.dirname(os.path.abspath(__file__))
REPDIR = os.path.normpath(os.path.join(HERE, "..", "..", "..", "..", "reference", "ATLAS_final_completo"))
RC = os.path.join(REPDIR, "resultados_concorrentes")
OUT = os.path.join(HERE, "validation_vtm.csv")

SETTINGS = [(s, M) for s in ("hub16", "hub20", "rand20") for M in (16, 64, 256, 1024)] + \
           [(s, M) for s in ("hub32", "rand32") for M in (16, 64)]
TRUNCS = ("topM", "firstM")


def read(name):
    with open(os.path.join(RC, name), encoding="utf8") as f:
        return list(csv.DictReader(f))


def report_published():
    rep = {}
    for r in read("vilmart_ty_mang_benchmark.csv") + read("vilmart_ty_mang_n_grande.csv"):
        rep[(r["conjunto"], int(r["M"]), r["metodo"])] = r
    return rep


COLS = ["setting_id", "M", "truncation", "variant", "cnot_port", "cnot_report", "match",
        "toffoli_port", "toffoli_report", "anc_port", "anc_report", "fid", "clean", "secs", "check"]


def write(rows):
    with open(OUT, "w", newline="", encoding="utf8") as f:
        w = csv.DictWriter(f, fieldnames=COLS); w.writeheader()
        for r in rows:
            w.writerow({k: r.get(k, "") for k in COLS})


def main():
    rep = report_published()
    inv = {v: k for k, v in run_vtm.REPORT_LABEL.items()}
    rows = []; cache = {}
    for sid, M in SETTINGS:
        lab = REPORT_CONJUNTO[sid]
        for tr in TRUNCS:
            P, A, n = load_support(sid, M, tr)
            key = (sid, M, tuple(P))
            t0 = time.time()
            if key in cache:
                res, secs, reused = cache[key][0], cache[key][1], True
            else:
                res = run_vtm.run(P, A, n, simulate=True); secs = time.time() - t0; reused = False
                cache[key] = (res, secs)
            for r in res:
                rr = rep.get((lab, M, run_vtm.REPORT_LABEL[r["variant"]]))
                cr = int(rr["cnot"]) if rr else None
                rows.append(dict(setting_id=sid, M=M, truncation=tr, variant=r["variant"], cnot_port=r["cnot"],
                                 cnot_report=cr, match=(cr == r["cnot"]) if cr is not None else None,
                                 toffoli_port=r["toffoli"], toffoli_report=int(rr["toffoli"]) if rr else None,
                                 anc_port=r["anc"], anc_report=int(rr["anc"]) if rr else None,
                                 fid=r["fid"], clean=r["clean"], secs=round(secs, 2),
                                 check="published" + ("; same support as topM, result reused" if reused else "")))
            print(sid, M, tr, [(r["variant"][17:], r["cnot"]) for r in res], f"{secs:.1f}s", flush=True)
            write(rows)  # incremental, so a timeout keeps the finished settings

    # 2. plug-in on untransformed and transformed supports (report truncation firstM)
    af = {(r["conjunto"], int(r["M"])): r for r in read("vtm_unitario_afim_benchmark.csv")}
    for sid, M in SETTINGS:
        r = af.get((REPORT_CONJUNTO[sid], M))
        if r is None:
            continue
        P, A, n = load_support(sid, M, "firstM")
        t0 = time.time(); c0 = run_vtm.cost(P, n); s0 = time.time() - t0
        rows.append(dict(setting_id=sid, M=M, truncation="firstM", variant="plug-in cost, untransformed",
                         cnot_port=c0, cnot_report=int(r["cnot_sem_transf"]), match=c0 == int(r["cnot_sem_transf"]),
                         secs=round(s0, 2), check="plug-in vs vtm_unitario_afim cnot_sem_transf"))
        T = ast.literal_eval(re.search(r"T=(\[.*\])", r["notes"]).group(1))
        if T:
            S = list(P)
            for c, t in T:
                S = [x ^ (((x >> c) & 1) << t) for x in S]
            t0 = time.time(); c1 = run_vtm.cost(S, n) + len(T); s1 = time.time() - t0
            rows.append(dict(setting_id=sid, M=M, truncation="firstM", variant="plug-in cost(T(P))+|T|",
                             cnot_port=c1, cnot_report=int(r["cnot_com_transf"]), match=c1 == int(r["cnot_com_transf"]),
                             secs=round(s1, 2), check=f"plug-in on report transform T={T}"))
        print("plug-in", sid, M, rows[-1]["cnot_port"], rows[-1]["cnot_report"], flush=True)
        write(rows)

    # 3. cost == build, determinism
    P, A, n = load_support("rand20", 64, "firstM")
    r1 = run_vtm.run(P, A, n); r2 = run_vtm.run(P, A, n)
    b = run_vtm.build(P, A, n); c = run_vtm.cost(P, n)
    print("determinism run twice identical:", r1 == r2, "| cost == build:", c == b["cnot"], c, b["cnot"], "fid", b["fid"])
    rows.append(dict(setting_id="rand20", M=64, truncation="firstM", variant="check: run() twice identical",
                     cnot_port=int(r1 == r2), cnot_report=1, match=r1 == r2, check="determinism"))
    rows.append(dict(setting_id="rand20", M=64, truncation="firstM", variant="check: cost == build['cnot']",
                     cnot_port=c, cnot_report=b["cnot"], match=c == b["cnot"], check="plug-in consistency"))

    # 4. CSV-only cross-check of the 40-setting table
    with open(os.path.join(REPDIR, "dados", "atlas_results_40_settings.csv"), encoding="utf8") as f:
        T40 = list(csv.DictReader(f))
    lab40 = {DATASET_BY_ID[s][5].replace("²", "^2").replace("T2", "T_2"): s for s in DATASET_BY_ID}
    pub = report_published(); uaf = {(r["conjunto"], int(r["M"])): r for r in read("vtm_unitario_afim_benchmark.csv")}
    aaf = {(r["conjunto"], int(r["M"])): r for r in read("vtm_afim_benchmark.csv")}
    col_af = [k for k in T40[0] if k.startswith("VTM + affine")][0]
    cnt = dict(orig_uni=0, orig_ada=0, af_uni=0, af_ada=0, n=0)
    for r in T40:
        sid = lab40[r["dataset"]]; M = int(r["M"]); lab = REPORT_CONJUNTO[sid]; cnt["n"] += 1
        o = int(r["Vilmart-Ty-Mang (original)"]); a = int(r[col_af])
        cnt["orig_uni"] += o == int(pub[(lab, M, "Vilmart-Ty-Mang (unitario)")]["cnot"])
        cnt["orig_ada"] += o == int(pub[(lab, M, "Vilmart-Ty-Mang (Toffoli adaptativo)")]["cnot"])
        cnt["af_uni"] += a == int(uaf[(lab, M)]["cnot_com_transf"])
        cnt["af_ada"] += a == int(aaf[(lab, M)]["cnot_com_transf"])
    print("40-setting table cross-check:", cnt)
    for k in ("orig_uni", "orig_ada", "af_uni", "af_ada"):
        rows.append(dict(setting_id="all40", M="", truncation="", variant=f"check: table column == {k}",
                         cnot_port=cnt[k], cnot_report=cnt["n"], match=cnt[k] == cnt["n"], check="CSV-only cross-check"))

    write(rows)
    print("wrote", OUT)


if __name__ == "__main__":
    main()
