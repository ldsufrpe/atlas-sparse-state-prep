"""One ATLAS-v2 job: the six TQ-L candidates of one instance-setting, guard off and on, each with
and without the mask flip, every circuit simulated against the original support.

Usage: python run_job.py <set> <instance_id> <M> [--out DIR] [--no-sim]
  set: bench  (40 settings of 2026-11-13_benchmark40; instance_id = hub16 ... rand60)
       rep    (64 settings of 2026-11-13_random_replicates; instance_id = rand<n>_s<seed>)
       chen   (66 instances of 2026-11-13_chen_instances; M = d of the instance)
       c4     (benchmark settings at AND cost (3,1), measurement-based uncompute simulated)
       c5     (benchmark settings at AND cost (3,2), measurement-based uncompute simulated; phase C)
       c6     (benchmark settings at AND cost (3,3), unitary class; phase C)
Writes results/raw/<set>_<instance_id>_<M>.json (the driver derives the same job id).
"""
from __future__ import annotations

import os
import sys

_AND = {"c4": "3,1", "c5": "3,2", "c6": "3,3"}        # AND pair as in 2026-11-13_cost_sensitivity
if len(sys.argv) > 1 and sys.argv[1] in _AND:       # the AND cost is read at import time
    os.environ["ATLAS_AND"] = _AND[sys.argv[1]]
elif len(sys.argv) > 1:
    os.environ["ATLAS_AND"] = "4,4"

import argparse  # noqa: E402
import datetime as _dt  # noqa: E402
import glob  # noqa: E402
import hashlib  # noqa: E402
import json  # noqa: E402
import resource  # noqa: E402
import time  # noqa: E402
import traceback  # noqa: E402

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.normpath(os.path.join(HERE, ".."))
sys.path.insert(0, os.path.join(HERE, "atlaslib"))

import numpy as np  # noqa: E402

import gf2maps as G  # noqa: E402
import own2  # noqa: E402
import sparse_sp_benchmark as ssb  # noqa: E402
from tql2 import tql2  # noqa: E402

FID_TOL = 1e-8
MBU_RUNS = [("zeros", 0), ("ones", 0), ("random", 0), ("random", 1), ("random", 2)]


def _now():
    return _dt.datetime.now().astimezone().isoformat(timespec="seconds")


def load_instance(set_, inst, M):
    if set_ in ("bench", "c4", "c5", "c6"):
        import settings as S
        P, A, n = S.load_support(inst, M)
        return P, A, n, S.family_of(inst)
    if set_ == "rep":
        import settings_rep as S
        P, A, n = S.load_support(inst, M)
        return P, A, n, "Random"
    if set_ == "chen":
        I = {x["inst_id"]: x for x in json.load(open(os.path.join(ROOT, "data", "instances.json")))}[inst]
        P, A, n = [int(x) for x in I["P"]], np.asarray(I["A"], float), int(I["n"])
        assert len(P) == M, (len(P), M)
        return P, A, n, I["source"]
    raise ValueError(set_)


def support_hash(P, A):
    h = hashlib.sha256()
    h.update(np.asarray(P, dtype=np.uint64).tobytes())
    h.update(np.asarray(A, dtype=np.float64).tobytes())
    return h.hexdigest()


def code_hashes():
    files = sorted(glob.glob(os.path.join(HERE, "atlaslib", "*.py"))) + [os.path.abspath(__file__)]
    return {os.path.relpath(f, ROOT): hashlib.sha256(open(f, "rb").read()).hexdigest() for f in files}


def best_circuits(recs):
    """Distinct (guard, candidate, flip) circuits that are the cheapest TQ-L circuit under some
    configuration (guard x pool x flip); ties keep pool order and the unflipped circuit."""
    out = set()
    for g in (False, True):
        for pool in (own2.OLD_POOL, own2.OLD_POOL + own2.NEW_POOL):
            for fl in (False, True):
                best = None
                for r in recs:
                    if r["guard"] != g or r["candidate"] not in pool:
                        continue
                    c = r["cnot"] if fl else r["cnot_noflip"]
                    use_flip = fl and r["flip_used"]
                    if best is None or c < best[0]:
                        best = (c, r["candidate"], use_flip)
                out.add((g, best[1], best[2]))
    return sorted(out)


def mbu_checks(P, A, n, recs, finals_by_guard):
    """Measurement-based uncompute of each configuration-best TQ-L circuit (c4, c5)."""
    res = []
    for g, name, use_flip in best_circuits(recs):
        r = next(x for x in recs if x["guard"] == g and x["candidate"] == name)
        T, m = finals_by_guard[g][name]
        bmaj = own2.majority_mask(P, n)
        mm = (m ^ (m if m else bmaj)) if use_flip else m
        mode = r["mode_flip"] if use_flip else r["mode_noflip"]
        Q = own2.apply_T([x ^ mm for x in P], T)
        ref_c = (r["flip"] if use_flip else r["noflip"])["cnot"] - len(T)
        fids = {}
        for oc, sd in MBU_RUNS:
            c2, st = tql2(Q, A, n, mode, simulate=True, guard=g, mbu=(oc, sd, False))
            assert c2.cx == ref_c, (name, c2.cx, ref_c)
            fids[f"{oc}{sd if oc == 'random' else ''}"] = float(ssb.fidelity(own2.undo_T(st, T, mm), P, A, n))
        res.append(dict(guard=g, candidate=name, flip=use_flip, mbu_fid=fids, mbu_min_fid=min(fids.values()),
                        mbu_measurements=int(c2.info["n_meas"])))
    return res


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("set", choices=["bench", "rep", "chen", "c4", "c5", "c6"])
    ap.add_argument("instance_id")
    ap.add_argument("M", type=int)
    ap.add_argument("--out", default=os.path.join(ROOT, "results", "raw"))
    ap.add_argument("--no-sim", action="store_true")
    a = ap.parse_args()
    job_id = f"{a.set}_{a.instance_id}_{a.M}"
    P, A, n, fam = load_instance(a.set, a.instance_id, a.M)
    entry = dict(job_id=job_id, set=a.set, instance_id=a.instance_id, family=fam, n=n, M=len(P),
                 and_compute=ssb.AND_C, and_uncompute=ssb.AND_U, simulate=not a.no_sim,
                 support_sha256=support_hash(P, A), code_sha256=code_hashes(), timestamp_start=_now(),
                 seed=None, seed_note="deterministic searches; greedy synthesis restarts use np.random.default_rng(0); "
                                      "MBU outcome seeds 0,1,2 plus all-zeros and all-ones (c4, c5)")
    t0 = time.time()
    try:
        rank = G.rank_reduction(P, n)
        synth = own2.echelon_synthesis(P, n)
        recs, finals = [], {}
        for g in (False, True):
            r, f = own2.tql_candidates(P, A, n, g, simulate=not a.no_sim, synth=synth, rank=rank)
            recs += r
            finals[g] = f
        entry["diag_guarded_on_unguarded_supports"] = own2.guarded_on_supports(P, n, finals[False])
        entry["echelon"] = synth[3]
        entry["rank"] = dict(rank=rank[3]["rank"], dependent=rank[3]["dependent"], cnots=len(rank[2]))
        if a.set in ("c4", "c5") and not a.no_sim:
            entry["mbu"] = mbu_checks(P, A, n, recs, finals)
        bad = []
        if not a.no_sim:
            bad = [f"{r['candidate']}/g{int(r['guard'])}" for r in recs
                   if min(r["fid_noflip"], r["fid_flip"]) < 1 - FID_TOL]
            bad += [f"mbu:{x['candidate']}/g{int(x['guard'])}" for x in entry.get("mbu", []) if x["mbu_min_fid"] < 1 - FID_TOL]
        entry.update(status="failure" if bad else "success", records=recs,
                     notes=("fidelity below 1-1e-8: " + ",".join(bad)) if bad else "")
        code = 0
    except Exception as e:  # logged, not retried
        entry.update(status="failure", records=[], error=repr(e), traceback=traceback.format_exc())
        code = 1
    entry["wallclock_seconds"] = round(time.time() - t0, 3)
    entry["peak_memory_mb"] = round(resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 1024, 1)
    entry["timestamp_end"] = _now()
    os.makedirs(a.out, exist_ok=True)
    tmp = os.path.join(a.out, job_id + ".json.tmp")
    with open(tmp, "w") as f:
        json.dump(entry, f, indent=1, default=lambda o: o.item() if hasattr(o, "item") else str(o))
    os.replace(tmp, os.path.join(a.out, job_id + ".json"))
    print(job_id, entry["status"], entry["wallclock_seconds"], flush=True)
    return code


if __name__ == "__main__":
    sys.exit(main())
