"""E4 job: own candidate pool of ATLAS under a given AND cost (compute, uncompute), plus the
measurement-based-uncompute simulation (MR3) of the selected tree-loader candidates.

Usage: ATLAS_AND=3,2 python run_job.py <setting_id> <M> [--out DIR]
"""
import argparse
import datetime as _dt
import glob
import hashlib
import json
import os
import resource
import sys
import time
import traceback

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "atlaslib"))
import numpy as np  # noqa: E402

from settings import family_of, load_support, support_hash  # noqa: E402
import sparse_sp_benchmark as ssb  # noqa: E402
from own import own_pool  # noqa: E402
import tql_mbu as tm  # noqa: E402

MBU_SEEDS = (0, 1, 2)


def _now():
    return _dt.datetime.now().astimezone().isoformat(timespec="seconds")


def _apply(P, ops, xmask):
    Q = [x ^ xmask for x in P]
    for c, t in ops:
        Q = [x ^ (1 << t) if (x >> c) & 1 else x for x in Q]
    return Q


def _undo(st, ops, xmask):
    for c, t in reversed(ops):
        st = {(k ^ (1 << t) if (k >> c) & 1 else k): v for k, v in st.items()}
    return {k ^ xmask: v for k, v in st.items()}


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("setting_id")
    ap.add_argument("M", type=int)
    ap.add_argument("--out", default=os.path.join(HERE, "..", "results", "raw"))
    a = ap.parse_args()
    tag = f"{ssb.AND_C}{ssb.AND_U}"
    job_id = f"{a.setting_id}_M{a.M}_and{tag}"
    P, A, n = load_support(a.setting_id, a.M)
    files = sorted(glob.glob(os.path.join(HERE, "atlaslib", "*.py"))) + [os.path.abspath(__file__)]
    entry = dict(job_id=job_id, setting_id=a.setting_id, family=family_of(a.setting_id), n=n, M=a.M,
                 and_compute=ssb.AND_C, and_uncompute=ssb.AND_U, and_pair=ssb.PAIR,
                 support_sha256=support_hash(P, A),
                 code_sha256={os.path.relpath(f, os.path.join(HERE, "..")): hashlib.sha256(open(f, "rb").read()).hexdigest() for f in files},
                 timestamp_start=_now(), seed=None, seed_note=f"MBU outcome seeds {MBU_SEEDS} plus all-zeros and all-ones")
    t0 = time.time()
    try:
        recs = own_pool(P, A, n, simulate=True)
        for r in recs:
            r.pop("state", None)
            if r["candidate"] in ("TQL+w", "TQL+f"):
                Q = _apply(P, [tuple(o) for o in r["transform"]], r["xmask"])
                fids = {}
                for oc, sd in [("zeros", 0), ("ones", 0)] + [("random", s) for s in MBU_SEEDS]:
                    c2, st, nm = tm.tql_mbu(Q, A, n, r["mode"], outcomes=oc, seed=sd)
                    assert c2.cx == r["cnot_loader"], (c2.cx, r["cnot_loader"])
                    fids[f"{oc}{'' if oc != 'random' else sd}"] = float(ssb.fidelity(_undo(st, [tuple(o) for o in r["transform"]], r["xmask"]), P, A, n))
                r["mbu_fid"] = fids
                r["mbu_min_fid"] = min(fids.values())
                r["mbu_measurements"] = nm
        bad = [r["candidate"] for r in recs if r["fid"] < 1 - 1e-8 or r.get("mbu_min_fid", 1) < 1 - 1e-8]
        entry.update(status="failure" if bad else "success", records=recs, notes=",".join(bad))
    except Exception as e:
        entry.update(status="failure", records=[], error=repr(e), traceback=traceback.format_exc())
    entry["wallclock_seconds"] = round(time.time() - t0, 3)
    entry["peak_memory_mb"] = round(resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 1024, 1)
    entry["timestamp_end"] = _now()
    os.makedirs(a.out, exist_ok=True)
    tmp = os.path.join(a.out, job_id + ".json.tmp")
    json.dump(entry, open(tmp, "w"), indent=1)
    os.replace(tmp, os.path.join(a.out, job_id + ".json"))
    print(job_id, entry["status"], entry["wallclock_seconds"], flush=True)


if __name__ == "__main__":
    main()
