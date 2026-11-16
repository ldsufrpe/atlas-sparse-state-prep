"""E3 job: one instance of Chen et al. (data/instances.json) through the ATLAS candidate pool.

Usage: python chen_job.py <inst_id> <method> [--out DIR]
  method: own | plug:<key> | pub:<key>   (same meaning as 2026-11-13_benchmark40/code/run_job.py,
  whose functions are vendored in this folder unchanged: run_job.py, atlaslib/, competitors/)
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
import run_job as R  # noqa: E402  (vendored E1 job module: puts atlaslib and competitors on sys.path)
import numpy as np  # noqa: E402
from settings import support_hash  # noqa: E402

INST = os.path.join(HERE, "..", "data", "instances.json")


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("inst_id")
    ap.add_argument("method")
    ap.add_argument("--out", default=os.path.join(HERE, "..", "results", "raw"))
    a = ap.parse_args()
    I = {x["inst_id"]: x for x in json.load(open(INST))}[a.inst_id]
    P, A, n = [int(x) for x in I["P"]], np.asarray(I["A"], float), int(I["n"])
    job_id = f"{a.inst_id}_{a.method.replace(':', '-')}"
    entry = dict(job_id=job_id, inst_id=a.inst_id, source=I["source"], molecule=I["molecule"], n=n, M=len(P),
                 d=len(P), seed=I["seed"], method=a.method, support_sha256=support_hash(P, A),
                 code_sha256=R.code_hashes(a.method), timestamp_start=R._now())
    t0 = time.time()
    try:
        if a.method == "own":
            from own import own_pool
            recs = [R._clean(r) for r in own_pool(P, A, n, simulate=True)]
        elif a.method.startswith("pub:"):
            recs = R.run_published(a.method[4:], P, A, n, True)
        elif a.method.startswith("plug:"):
            recs = R.run_plugin(a.method[5:], P, A, n, True)
        else:
            raise ValueError(a.method)
        bad = [r for r in recs if r.get("simulated") and (r.get("fid") is None or r["fid"] < 1 - 1e-8)]
        entry.update(status="failure" if bad else "success", records=recs,
                     notes=",".join(str(r.get("candidate", r.get("variant"))) for r in bad))
    except Exception as e:
        entry.update(status="failure", records=[], error=repr(e), traceback=traceback.format_exc())
    entry["wallclock_seconds"] = round(time.time() - t0, 3)
    entry["peak_memory_mb"] = round(resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 1024, 1)
    entry["timestamp_end"] = R._now()
    os.makedirs(a.out, exist_ok=True)
    tmp = os.path.join(a.out, job_id + ".json.tmp")
    json.dump(entry, open(tmp, "w"), indent=1)
    os.replace(tmp, os.path.join(a.out, job_id + ".json"))
    print(job_id, entry["status"], entry["wallclock_seconds"], flush=True)


if __name__ == "__main__":
    main()
