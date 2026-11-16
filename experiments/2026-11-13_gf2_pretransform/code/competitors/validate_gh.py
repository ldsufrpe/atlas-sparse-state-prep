"""Validate run_gh against the report CSV gleinig_hoefler_resultados.csv (both variants), against the
"untransformed, plug-in run" column of dados/atlas_results_40_settings.csv, and check the patched
affine search (affine_greedy: deterministic cap + stable sort) against gh_afim_resultados.csv for
M <= 64. Writes validation_gh.csv.

Usage: python validate_gh.py [setting_id:M ...]      (default: the short validation set)
"""
import os, sys, time

import _bootstrap  # noqa: F401
import numpy as np
import pandas as pd

import gleinig_hoefler as G
import run_gh as R
from settings import DATASET_BY_ID, REPORT_CONJUNTO, load_support
from sparse_sp_benchmark import fidelity

HERE = os.path.dirname(os.path.abspath(__file__))
REPORT = os.path.normpath(os.path.join(HERE, "..", "..", "..", "..", "reference", "ATLAS_final_completo"))
CSV = os.path.join(REPORT, "resultados_concorrentes", "gleinig_hoefler_resultados.csv")
CSV_AFF = os.path.join(REPORT, "resultados_concorrentes", "gh_afim_resultados.csv")
CSV_40 = os.path.join(REPORT, "dados", "atlas_results_40_settings.csv")
DEFAULT = ([(s, M) for s in ("hub16", "hub20", "rand20") for M in (16, 64, 256, 1024)]
           + [("hub32", 16), ("hub32", 64), ("rand32", 16), ("rand32", 64)])
AFFINE_MAX_M = 64


def check_8_of_40():
    """The report states a GH re-run changed 8/40 counts by up to 7.5 %. Compare the competitor column
    (min over the two variants) and the plug-in-run column with the two variant columns of the CSV."""
    rep = pd.read_csv(CSV); t40 = pd.read_csv(CSV_40)
    fam_n = {(DATASET_BY_ID[s][1], DATASET_BY_ID[s][2]): REPORT_CONJUNTO[s] for s in DATASET_BY_ID}
    ndiff = nplug = nmin = 0
    for _, r in t40.iterrows():
        conj = fam_n[(r["type"], int(r["n"]))]
        q = rep[(rep.conjunto == conj) & (rep.M == r["M"])]
        art = int(q[q.metodo == "GH (artigo)"].cnot.iloc[0]); opt = int(q[q.metodo == "GH (dif otimizado)"].cnot.iloc[0])
        comp, plug = int(r["Gleinig-Hoefler (original)"]), int(r["Gleinig-Hoefler (untransformed, plug-in run)"])
        nmin += comp == min(art, opt); nplug += plug == opt
        if comp != plug:
            ndiff += 1
            print(f"  {conj} M={r['M']}: competitor column {comp} (paper={art}, opt={opt}) vs plug-in run {plug} "
                  f"({100 * (plug - comp) / comp:+.1f} %)")
    print(f"check 8/40: competitor column == min(paper, opt) in {nmin}/40; plug-in run == opt in {nplug}/40; "
          f"competitor != plug-in run in {ndiff}/40")


def main(settings):
    check_8_of_40()
    rep = pd.read_csv(CSV); aff = pd.read_csv(CSV_AFF); t40 = pd.read_csv(CSV_40)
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
                cst = R.cost(P, n); b = R.build(P, A, n, simulate=True)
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
                           fid=d["fid"], report_file="gleinig_hoefler_resultados.csv",
                           seconds_all_variants=round(secs, 2), note=note)
                if d["variant"] == R.PLUGIN_VARIANT:
                    rec.update(cost_fn=cst, cost_build_agree=bool(cst == d["cnot"] == bld[0]), build_fid=bld[1])
                out.append(rec)
                if d["variant"] == R.PLUGIN_VARIANT:
                    q = t40[(t40.type == DATASET_BY_ID[sid][1]) & (t40.n == n) & (t40.M == M)]
                    pr = int(q["Gleinig-Hoefler (untransformed, plug-in run)"].iloc[0])
                    out.append(dict(rec, cnot_report=pr, match=bool(d["cnot"] == pr), toffoli_report=None, rot_report=None,
                                    anc_report=None, report_file="atlas_results_40_settings.csv (untransformed, plug-in run)"))
                print(sid, M, tr, d["variant"], d["cnot"], crep, d["fid"], f"{secs:.2f}s", flush=True)
            # patched affine search (plug-in variant), report: k=8 (k=4 for M=1024), B = support S'
            if M <= AFFINE_MAX_M:
                q = aff[(aff.conjunto == conj) & (aff.M == M)]
                crep = int(q.cnot_com_transf.iloc[0]) if len(q) else None
                nrep = q.notes.iloc[0].split(" avalia")[0].split("; ")[-1] if len(q) else "?"
                for kind in ("stable", "heapsort"):
                    t0 = time.time()
                    T, Sp, base, best, hit, nev = G.affine_greedy(P, A, n, k=(4 if M == 1024 else 8), max_evals=200,
                                                                  opt=True, sort_kind=kind)
                    sa = time.time() - t0
                    out.append(dict(setting_id=sid, M=M, truncation=tr,
                                    variant=f"GH (optimized dif) + affine (incl. transform CNOTs), sort_kind={kind}",
                                    cnot_port=int(best), cnot_report=crep, match=(None if crep is None else bool(best == crep)),
                                    report_file="gh_afim_resultados.csv", seconds_all_variants=round(sa, 2),
                                    note=f"T={T}; {nev} exact evaluations (report: {nrep}); deterministic cap hit={hit}"))
                    print(sid, M, tr, "affine", kind, best, crep, T, nev, nrep, flush=True)
    df = pd.DataFrame(out)
    path = os.path.join(HERE, "validation_gh.csv")
    if len(sys.argv) > 1 and os.path.exists(path):
        old = pd.read_csv(path); keys = set(zip(df.setting_id, df.M))
        df = pd.concat([old[[k not in keys for k in zip(old.setting_id, old.M)]], df], ignore_index=True)
    df.to_csv(path, index=False)

    P, A, n = load_support("hub16", 64, "firstM")
    a, b = R.run(P, A, n), R.run(P, A, n)
    print("determinism (hub16, M=64, run twice):", "identical" if a == b else "DIFFERENT")
    perm = np.random.default_rng(7).permutation(len(P))
    c2 = R.cost([P[i] for i in perm], n)
    print("order invariance (hub16, M=64, permuted support): cost", R.cost(P, n), "vs", c2)


if __name__ == "__main__":
    sets = [(a.split(":")[0], int(a.split(":")[1])) for a in sys.argv[1:]] or DEFAULT
    main(sets)
