"""E5 job: GF(2) pre-transforms in front of TQ-L and Rupprecht-Wolk on one instance.

Usage: python gf2_job.py <instance_spec> [--out DIR]
  instance_spec: hub<n>_M<M> (a 2026-11-13_benchmark40 setting, vendored loader) or
                 rand_n<NN>_s<seed> (a Chen et al. random d = n instance, from
                 ../../2026-11-13_chen_instances/data/instances.json, read-only)

Variants per loader L in {TQL, RW}:
  none        L(S)
  greedy      Algorithm 1 (weight objective, majority mask, k = 12) on L's exact cost
  rank        Chen et al.'s rank reduction (XOR best reference, zero the dependent columns) -> L
  rank+greedy Algorithm 1 started from the rank-reduced support (its CNOTs count from the start)
  rref        full column-reduced echelon map L_e (with/without XOR of the best reference);
              cost = L(S') + CNOTs of the best synthesis of L_e^{-1} (linsynth.best_synthesis)
  rref_k      partial echelon forms (k pivots, k = r/4, r/2, 3r/4), RW only
Every reported variant is simulated against the original support (fidelity).
"""
import argparse
import datetime as _dt
import json
import os
import resource
import sys
import time
import traceback

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import run_job as R  # noqa: E402  vendored E1 job module (paths for atlaslib, competitors)
import numpy as np  # noqa: E402

import gf2maps as G  # noqa: E402
import linsynth as LS  # noqa: E402
from settings import load_support, support_hash  # noqa: E402
from sparse_sp_benchmark import fidelity, from_bits, to_bits  # noqa: E402
import tql_loader as tl  # noqa: E402
from transform import propose_capped  # noqa: E402

CHEN = os.path.normpath(os.path.join(HERE, "..", "..", "2026-11-13_chen_instances", "data", "instances.json"))
MAX_EVALS = 400


def load(spec):
    if spec.startswith("hub") or spec.startswith("rand") and "_M" in spec:
        sid, M = spec.split("_M")
        return load_support(sid, int(M))
    I = {x["inst_id"]: x for x in json.load(open(CHEN))}[spec]
    return [int(x) for x in I["P"]], np.asarray(I["A"], float), int(I["n"])


def undo_circuit(st, circ):
    for c, t in circ:
        st = {(k ^ (1 << t) if (k >> c) & 1 else k): v for k, v in st.items()}
    return st


def xor_all(st, b):
    return {k ^ b: v for k, v in st.items()}


def propose_from(Q, n, cost, init_len, max_try=12, max_evals=MAX_EVALS):
    """Algorithm 1 without mask, started from support Q that already carries init_len CNOTs."""
    B = to_bits(Q, n)
    ops = []
    best = cost(from_bits(B)) + init_len
    evals = 1
    while True:
        N = B.T @ B
        Nc = np.diag(N)
        dW = Nc[:, None] - 2 * N
        np.fill_diagonal(dW, 1)
        cand = np.argwhere(dW < 0)
        cand = cand[np.argsort(dW[cand[:, 0], cand[:, 1]], kind="stable")][:max_try]
        acc = False
        for c, t in cand:
            if evals >= max_evals:
                break
            B2 = B.copy()
            B2[:, t] ^= B2[:, c]
            cst = cost(from_bits(B2)) + init_len + len(ops) + 1
            evals += 1
            if cst < best:
                B, best, acc = B2, cst, True
                ops.append((int(c), int(t)))
                break
        if not acc:
            break
    return from_bits(B), ops, best


def loaders(n):
    import run_rw
    return {
        "TQL": (lambda Q: tl.tql_best(Q, n)[1].cx,
                lambda Q, A: (lambda m: tl.tql(Q, A, n, m, simulate=True))(tl.tql_best(Q, n)[0])),
        "RW": (lambda Q: run_rw.cost(Q, n),
               lambda Q, A: (lambda d: (d["cnot"], d["state"], d))(run_rw.build(Q, A, n, simulate=True))),
    }


def run_variant(name, Lname, cost, build, P, A, n, Q, pre_circ_len, undo, extra=None):
    """Build L on Q, undo the pre-transform on the state, record counts and fidelity."""
    out = build(Q, A)
    if Lname == "TQL":
        c, st = out
        cn, rot, tof, anc = c.cx, c.rot, c.andg, c.anc
    else:
        cn, st, d = out
        rot, tof, anc = d["rot"], d["toffoli"], d["anc"]
    fid = float(fidelity(undo(st), P, A, n))
    rec = dict(variant=name, loader=Lname, cnot=int(cn) + int(pre_circ_len), cnot_loader=int(cn),
               transform_cnot=int(pre_circ_len), rot=int(rot), toffoli=int(tof), anc=int(anc), fid=fid)
    if extra:
        rec.update(extra)
    return rec


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("spec")
    ap.add_argument("--out", default=os.path.join(HERE, "..", "results", "raw"))
    a = ap.parse_args()
    P, A, n = load(a.spec)
    entry = dict(job_id=a.spec, spec=a.spec, n=n, M=len(P), support_sha256=support_hash(P, A),
                 code_sha256=R.code_hashes("pub:rw"), timestamp_start=R._now(), seed=None,
                 seed_note="greedy synthesis restarts use np.random.default_rng(0)")
    t0 = time.time()
    recs = []
    try:
        Ls = loaders(n)
        for Lname, (cost, build) in Ls.items():
            ident = lambda st: st  # noqa: E731
            recs.append(run_variant("none", Lname, cost, build, P, A, n, P, 0, ident))
            Pt, b, ops, best, info = propose_capped(P, n, cost, max_evals=MAX_EVALS)
            bm = int(sum(int(v) << i for i, v in enumerate(b)))
            recs.append(run_variant("greedy", Lname, cost, build, P, A, n, Pt, len(ops),
                                    lambda st, ops=ops, bm=bm: xor_all(undo_circuit(st, list(reversed(ops))), bm),
                                    dict(search_capped=info["capped"])))
            Q, ref, T, rinfo = G.rank_reduction(P, n)
            recs.append(run_variant("rank", Lname, cost, build, P, A, n, Q, len(T),
                                    lambda st, T=T, ref=ref: xor_all(undo_circuit(st, list(reversed(T))), ref),
                                    dict(rank=rinfo["rank"], dependent=rinfo["dependent"])))
            Q2, ops2, best2 = propose_from(Q, n, cost, len(T))
            recs.append(run_variant("rank+greedy", Lname, cost, build, P, A, n, Q2, len(T) + len(ops2),
                                    lambda st, T=T, ops2=ops2, ref=ref: xor_all(undo_circuit(undo_circuit(st, list(reversed(ops2))), list(reversed(T))), ref),
                                    dict(rank=rinfo["rank"])))
            for xr in (False, True):
                Qe, refe, Le, einfo = G.rref_map(P, n, None, xor_ref=xr)
                lab, circ, allv = LS.best_synthesis(LS.gf2_inv(Le))
                recs.append(run_variant(f"rref{'_xref' if xr else ''}", Lname, cost, build, P, A, n, Qe, len(circ),
                                        lambda st, circ=circ, refe=refe: xor_all(undo_circuit(st, circ), refe),
                                        dict(pivots=einfo["pivots"], synth=lab, synth_all=allv,
                                             loader_on_echelon=None)))
            if Lname == "RW" and n >= 16:
                r = rinfo["rank"]
                for k in sorted({max(1, r // 4), max(1, r // 2), max(1, 3 * r // 4)}):
                    Qe, refe, Le, einfo = G.rref_map(P, n, k, xor_ref=False)
                    lab, circ, allv = LS.best_synthesis(LS.gf2_inv(Le))
                    recs.append(run_variant(f"rref_k{k}", Lname, cost, build, P, A, n, Qe, len(circ),
                                            lambda st, circ=circ: undo_circuit(st, circ),
                                            dict(pivots=einfo["pivots"], synth=lab)))
        bad = [r["variant"] + "/" + r["loader"] for r in recs if r["fid"] < 1 - 1e-8]
        entry.update(status="failure" if bad else "success", records=recs, notes=",".join(bad))
    except Exception as e:
        entry.update(status="failure", records=recs, error=repr(e), traceback=traceback.format_exc())
    entry["wallclock_seconds"] = round(time.time() - t0, 3)
    entry["peak_memory_mb"] = round(resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 1024, 1)
    entry["timestamp_end"] = R._now()
    os.makedirs(a.out, exist_ok=True)
    tmp = os.path.join(a.out, a.spec + ".json.tmp")
    json.dump(entry, open(tmp, "w"), indent=1, default=str)
    os.replace(tmp, os.path.join(a.out, a.spec + ".json"))
    print(a.spec, entry["status"], entry["wallclock_seconds"], flush=True)


if __name__ == "__main__":
    main()
