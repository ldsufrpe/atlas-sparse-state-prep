"""Validate run_rw against the report CSVs (rw26_benchmark.csv for n<=20,
rw26_benchmark_n_grande.csv for n>=24) and, for the plug-in variant A, against the report's
re-run resultados_fronteira_dn_gf2/rw_40_metrics.csv. Writes validation_rw.csv.

Usage: python validate_rw.py [setting_id:M ...]      (default: the short validation set)
       python validate_rw.py --affine                 (patched plug-in search rw_affine.instance vs
                                                       rw26_afim.csv for the M <= 64 validation settings;
                                                       rows appended to validation_rw.csv)
"""
import os, sys, time

import _bootstrap  # noqa: F401
import numpy as np
import pandas as pd

import run_rw as R
from settings import REPORT_CONJUNTO, load_support, n_of
from sparse_sp_benchmark import fidelity

HERE = os.path.dirname(os.path.abspath(__file__))
REPORT = os.path.normpath(os.path.join(HERE, "..", "..", "..", "..", "reference", "ATLAS_final_completo"))
CSV_SMALL = os.path.join(REPORT, "resultados_concorrentes", "rw26_benchmark.csv")
CSV_LARGE = os.path.join(REPORT, "resultados_concorrentes", "rw26_benchmark_n_grande.csv")
CSV_RERUN = os.path.join(REPORT, "resultados_fronteira_dn_gf2", "rw_40_metrics.csv")
DEFAULT = ([(s, M) for s in ("hub16", "hub20", "rand20") for M in (16, 64, 256, 1024)]
           + [("hub32", 16), ("hub32", 64), ("rand32", 16), ("rand32", 64)])
BUILD_MAX_M = 256          # build() (simulated plug-in) is checked for M <= this


def report_rows():
    rep = pd.concat([pd.read_csv(CSV_SMALL).assign(_file="rw26_benchmark.csv"),
                     pd.read_csv(CSV_LARGE).assign(_file="rw26_benchmark_n_grande.csv")], ignore_index=True)
    rerun = pd.read_csv(CSV_RERUN).assign(_file="rw_40_metrics.csv")
    return rep, rerun


def main(settings):
    rep, rerun = report_rows()
    out = []; cache = {}
    for sid, M in settings:
        conj = REPORT_CONJUNTO[sid]
        for tr in ("topM", "firstM"):
            P, A, n = load_support(sid, M, tr)
            key = (tuple(P), A.tobytes())
            if key in cache:
                rows, secs, cst, bld, same = cache[key] + (True,)
            else:
                t0 = time.time(); rows = R.run(P, A, n, simulate=True); secs = time.time() - t0
                cst = R.cost(P, n)
                bld = None
                if M <= BUILD_MAX_M:
                    b = R.build(P, A, n, simulate=True)
                    bld = (b["cnot"], float(fidelity(b["state"], P, A, n)))
                cache[key] = (rows, secs, cst, bld); same = False
            for d in rows:
                v = next(k for k, lab in R.LABEL.items() if lab == d["variant"])
                r = rep[(rep.conjunto == conj) & (rep.M == M) & (rep.metodo == R.REPORT_LABEL[v])]
                crep = int(r.cnot.iloc[0]) if len(r) else None
                rec = dict(setting_id=sid, M=M, truncation=tr, variant=d["variant"], cnot_port=d["cnot"],
                           cnot_report=crep, match=(None if crep is None else bool(d["cnot"] == crep)),
                           toffoli_port=d["toffoli"], toffoli_report=(int(r.toffoli.iloc[0]) if len(r) else None),
                           rot_port=d["rot"], rot_report=(int(r.rot.iloc[0]) if len(r) else None),
                           anc_port=d["anc"], anc_report=(int(r.anc.iloc[0]) if len(r) else None),
                           fid=d["fid"], clean=d["clean"], report_file=(r._file.iloc[0] if len(r) else "none (variant not run)"),
                           seconds_all_variants=round(secs, 1),
                           note=("support identical to the other truncation (same order and amplitudes): result reused"
                                 if same else ""))
                if d["variant"] == R.PLUGIN_VARIANT:
                    rec["cost_fn"] = cst
                    rec["cost_build_agree"] = bool(cst == d["cnot"] and (bld is None or bld[0] == cst))
                    rec["build_fid"] = None if bld is None else bld[1]
                out.append(rec)
                if d["variant"] == R.PLUGIN_VARIANT:   # also against the report's re-run of variant A
                    q = rerun[(rerun.dataset == conj) & (rerun.M == M)]
                    if len(q):
                        out.append(dict(rec, cnot_report=int(q.cx.iloc[0]), match=bool(d["cnot"] == int(q.cx.iloc[0])),
                                        toffoli_report=int(q.andg.iloc[0]), rot_report=int(q.rot.iloc[0]),
                                        anc_report=int(q.anc.iloc[0]), report_file="rw_40_metrics.csv (re-run)"))
                print(sid, M, tr, d["variant"], d["cnot"], crep, d["fid"], f"{secs:.1f}s", flush=True)
    df = pd.DataFrame(out)
    path = os.path.join(HERE, "validation_rw.csv")
    if len(sys.argv) > 1 and os.path.exists(path):      # extra settings: append to the existing file
        old = pd.read_csv(path)
        keys = set(zip(df.setting_id, df.M))
        old = old[[k not in keys for k in zip(old.setting_id, old.M)]]
        df = pd.concat([old, df], ignore_index=True)
    df.to_csv(path, index=False)

    # determinism: two runs of run() on one setting must give identical dicts
    P, A, n = load_support("hub16", 64, "firstM")
    a, b = R.run(P, A, n), R.run(P, A, n)
    print("determinism (hub16, M=64, run twice):", "identical" if a == b else "DIFFERENT")


def affine_check(settings):
    """rw_affine.instance (deterministic cap) on the M <= 64 settings; appends rows to validation_rw.csv."""
    import rw_affine
    aff = pd.read_csv(os.path.join(REPORT, "resultados_concorrentes", "rw26_afim.csv"))
    out = []
    for sid, M in settings:
        if M > 64:
            continue
        conj = REPORT_CONJUNTO[sid]
        for tr in ("topM", "firstM"):
            P, A, n = load_support(sid, M, tr)
            t0 = time.time(); r = rw_affine.instance((conj, n, M, P, A)); sa = time.time() - t0
            q = aff[(aff.conjunto == conj) & (aff.M == M)]
            crep = int(q.cnot_com_transf.iloc[0]) if len(q) else None
            out.append(dict(setting_id=sid, M=M, truncation=tr, variant="RW26 Alg.1 + UCRy + affine (incl. transform CNOTs)",
                            cnot_port=int(r["cnot_com_transf"]), cnot_report=crep,
                            match=(None if crep is None else bool(r["cnot_com_transf"] == crep)),
                            fid=float(r["fidelidade"]), clean=bool(r["ancillas_limpas"]), report_file="rw26_afim.csv",
                            seconds_all_variants=round(sa, 1), note=r["notes"]))
            print(sid, M, tr, "affine", r["cnot_com_transf"], crep, f"{sa:.1f}s", flush=True)
    path = os.path.join(HERE, "validation_rw.csv")
    old = pd.read_csv(path)
    old = old[~old.variant.astype(str).str.contains("affine")]
    pd.concat([old, pd.DataFrame(out)], ignore_index=True).to_csv(path, index=False)


if __name__ == "__main__":
    if sys.argv[1:] == ["--affine"]:
        affine_check(DEFAULT); sys.exit(0)
    sets = [(a.split(":")[0], int(a.split(":")[1])) for a in sys.argv[1:]] or DEFAULT
    main(sets)
