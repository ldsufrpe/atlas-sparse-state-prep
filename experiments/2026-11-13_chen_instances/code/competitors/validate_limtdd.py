"""Validate run_limtdd against the report CSV limtdd_benchmark.csv (three variants), and check the
patched affine search (greedy_affine: deterministic cap) against limtdd_afim_benchmark.csv for
M <= 64. Writes validation_limtdd.csv.

Usage: python validate_limtdd.py [setting_id:M ...]      (default: the short validation set)
"""
import os, sys, time

import _bootstrap  # noqa: F401
import numpy as np
import pandas as pd

import limtdd_sp as L
import run_limtdd as R
from settings import REPORT_CONJUNTO, load_support
from sparse_sp_benchmark import fidelity

HERE = os.path.dirname(os.path.abspath(__file__))
REPORT = os.path.normpath(os.path.join(HERE, "..", "..", "..", "..", "reference", "ATLAS_final_completo"))
CSV = os.path.join(REPORT, "resultados_concorrentes", "limtdd_benchmark.csv")
CSV_AFF = os.path.join(REPORT, "resultados_concorrentes", "limtdd_afim_benchmark.csv")
DEFAULT = ([(s, M) for s in ("hub16", "hub20", "rand20") for M in (16, 64, 256, 1024)]
           + [("hub32", 16), ("hub32", 64), ("rand32", 16), ("rand32", 64)])
AFFINE_MAX_M = 64


def main(settings):
    rep = pd.read_csv(CSV); aff = pd.read_csv(CSV_AFF)
    out = []; cache = {}
    for sid, M in settings:
        conj = REPORT_CONJUNTO[sid]
        for tr in ("topM", "firstM"):
            P, A, n = load_support(sid, M, tr)
            key = (tuple(P), A.tobytes())
            if key in cache:
                rows, secs, cst, bld = cache[key]; same = True
            else:
                t0 = time.time(); rows = R.run(P, A, n, simulate=True); secs = time.time() - t0
                cst = R.cost(P, n, A); b = R.build(P, A, n, simulate=True)
                bld = (b["cnot"], float(fidelity(b["state"], P, A, n)))
                cache[key] = (rows, secs, cst, bld); same = False
            note = "support identical to the other truncation (same order and amplitudes): result reused" if same else ""
            for d in rows:
                r = rep[(rep.conjunto == conj) & (rep.M == M) & (rep.metodo == R.REPORT_LABEL[d["variant"]])]
                crep = int(r.cnot.iloc[0]) if len(r) else None
                rec = dict(setting_id=sid, M=M, truncation=tr, variant=d["variant"], cnot_port=d["cnot"],
                           cnot_report=crep, match=(None if crep is None else bool(d["cnot"] == crep)),
                           toffoli_port=d["toffoli"], toffoli_report=(int(r.toffoli.iloc[0]) if len(r) else None),
                           rot_port=d["rot"], rot_report=(int(r.rot.iloc[0]) if len(r) else None),
                           anc_port=d["anc"], anc_report=(int(r.anc.iloc[0]) if len(r) else None),
                           fid=d["fid"], clean=d["clean"], order=d["order"], report_file="limtdd_benchmark.csv",
                           seconds_all_variants=round(secs, 2), note=note)
                if d["variant"] == R.PLUGIN_VARIANT:
                    rec.update(cost_fn=cst, cost_build_agree=bool(cst == d["cnot"] == bld[0]), build_fid=bld[1])
                out.append(rec)
                print(sid, M, tr, d["variant"], d["cnot"], crep, d["fid"], f"{secs:.2f}s", flush=True)
            if M <= AFFINE_MAX_M:   # patched affine search, report: k=8 (k=4 for M=1024), B = support S'
                t0 = time.time()
                g = L.greedy_affine(P, list(A), n, k=(4 if M == 1024 else 8), max_evals=200, variant="multi_ancila")
                sa = time.time() - t0
                q = aff[(aff.conjunto == conj) & (aff.M == M)]
                crep = int(q.cnot_com_transf.iloc[0]) if len(q) else None
                out.append(dict(setting_id=sid, M=M, truncation=tr, variant="LimTDD multi-ancilla + affine (incl. transform CNOTs)",
                                cnot_port=int(g["best"]), cnot_report=crep,
                                match=(None if crep is None else bool(g["best"] == crep)),
                                report_file="limtdd_afim_benchmark.csv", seconds_all_variants=round(sa, 2),
                                note=f"T={g['T']}; {g['evals']} exact evaluations; deterministic cap hit={g['hit']}"))
                print(sid, M, tr, "affine", g["best"], crep, g["T"], g["evals"], flush=True)
    df = pd.DataFrame(out)
    path = os.path.join(HERE, "validation_limtdd.csv")
    if len(sys.argv) > 1 and os.path.exists(path):
        old = pd.read_csv(path); keys = set(zip(df.setting_id, df.M))
        df = pd.concat([old[[k not in keys for k in zip(old.setting_id, old.M)]], df], ignore_index=True)
    df.to_csv(path, index=False)

    P, A, n = load_support("hub16", 64, "firstM")
    a, b = R.run(P, A, n), R.run(P, A, n)
    print("determinism (hub16, M=64, run twice):", "identical" if a == b else "DIFFERENT")
    for sid, M in (("hub16", 256), ("rand20", 256)):
        P, A, n = load_support(sid, M, "firstM")
        perm = np.random.default_rng(7).permutation(len(P))
        print(f"order sensitivity ({sid}, M={M}, firstM vs randomly permuted support): cost",
              R.cost(P, n, A), "vs", R.cost([P[i] for i in perm], n, A[perm]))


if __name__ == "__main__":
    sets = [(a.split(":")[0], int(a.split(":")[1])) for a in sys.argv[1:]] or DEFAULT
    main(sets)
