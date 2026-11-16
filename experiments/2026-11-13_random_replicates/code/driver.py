"""Run the benchmark jobs in parallel subprocesses and append one run entry per job to
experiment_log.json (append-only; the main process is the only writer).

Usage:
  python driver.py --methods own,pub:rw,... [--settings all|hub16,rand20] [--Ms 16,64]
                   [--workers 3] [--timeout 14400] [--dry]

A job whose raw JSON already exists with status "success" is skipped (checkpoint/resume).
Failures and timeouts are logged and not retried.
"""
from __future__ import annotations

import argparse
import concurrent.futures as cf
import datetime as _dt
import json
import os
import subprocess
import sys
import threading

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.normpath(os.path.join(HERE, ".."))
RAW = os.path.join(ROOT, "results", "raw")
LOG = os.path.join(ROOT, "experiment_log.json")
PY = sys.executable
sys.path.insert(0, os.path.join(HERE, "atlaslib"))
from settings import MS, all_settings  # noqa: E402

_lock = threading.Lock()


def _now():
    return _dt.datetime.now().astimezone().isoformat(timespec="seconds")


def load_log():
    with open(LOG) as f:
        return json.load(f)


def append_run(entry):
    """Append under a thread lock and an inter-process file lock. Drivers started while another
    driver is writing experiment_log.json write to a shard (--log experiment_log.shardK.json);
    shards are merged into experiment_log.json by merge_shards.py after all drivers stop."""
    import fcntl
    with _lock, open(LOG + ".lock", "w") as lk:
        fcntl.flock(lk, fcntl.LOCK_EX)
        if not os.path.exists(LOG):
            base = json.load(open(os.path.join(ROOT, "experiment_log.json")))
            base["runs"] = []
            base["shard_of"] = "experiment_log.json"
            json.dump(base, open(LOG, "w"), indent=1)
        log = load_log()
        rid = f"r{len(log['runs']) + 1:05d}"
        entry = dict(run_id=rid, **entry)
        log["runs"].append(entry)
        tmp = LOG + ".tmp"
        with open(tmp, "w") as f:
            json.dump(log, f, indent=1)
        os.replace(tmp, LOG)
        return rid


def job_id(sid, M, method):
    return f"{sid}_M{M}_{method.replace(':', '-')}"


def run_one(sid, M, method, timeout, extra):
    jid = job_id(sid, M, method)
    out_json = os.path.join(RAW, jid + ".json")
    logdir = os.path.join(ROOT, "results", "logs")
    os.makedirs(logdir, exist_ok=True)
    so, se = os.path.join(logdir, jid + ".stdout.txt"), os.path.join(logdir, jid + ".stderr.txt")
    env = dict(os.environ, OMP_NUM_THREADS="1", OPENBLAS_NUM_THREADS="1", MKL_NUM_THREADS="1")
    t_start = _now()
    status, code = None, None
    with open(so, "w") as fo, open(se, "w") as fe:
        try:
            p = subprocess.run([PY, os.path.join(HERE, "run_job.py"), sid, str(M), method] + extra,
                               stdout=fo, stderr=fe, timeout=timeout, env=env, cwd=HERE)
            code = p.returncode
        except subprocess.TimeoutExpired:
            status, code = "timeout", None
    if status == "timeout" or not os.path.exists(out_json):
        res = dict(job_id=jid, setting_id=sid, M=M, method=method,
                   status=status or "failure", exit_code=code, timestamp_start=t_start, timestamp_end=_now(),
                   wallclock_seconds=None, peak_memory_mb=None, seed=None, parameters=dict(extra=extra),
                   notes=f"no result file; timeout={timeout}s" if status == "timeout" else "no result file")
    else:
        with open(out_json) as f:
            r = json.load(f)
        res = dict(job_id=jid, setting_id=sid, M=M, method=method, status=r["status"], exit_code=code,
                   timestamp_start=r["timestamp_start"], timestamp_end=r["timestamp_end"],
                   wallclock_seconds=r["wallclock_seconds"], peak_memory_mb=r["peak_memory_mb"],
                   seed=r.get("seed"),
                   parameters=dict(n=r["n"], family=r["family"], truncation=r["truncation"],
                                   simulate=r["simulate"], extra=extra),
                   inputs=dict(support_sha256=r["support_sha256"], code_sha256=r.get("code_sha256")),
                   outputs=dict(result_files=[os.path.relpath(out_json, ROOT)],
                                scalar_results={"min_cnot": min((x["cnot"] for x in r["records"]), default=None),
                                                "n_records": len(r["records"])}),
                   notes=r.get("notes", "") or r.get("error", ""))
    res["stdout_path"] = os.path.relpath(so, ROOT)
    res["stderr_path"] = os.path.relpath(se, ROOT)
    rid = append_run(res)
    print(rid, jid, res["status"], res.get("wallclock_seconds"), flush=True)
    return res


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--methods", required=True)
    ap.add_argument("--settings", default="all")
    ap.add_argument("--Ms", default=",".join(map(str, MS)))
    ap.add_argument("--workers", type=int, default=3)
    ap.add_argument("--timeout", type=int, default=4 * 3600)
    ap.add_argument("--extra", default="")
    ap.add_argument("--dry", action="store_true")
    ap.add_argument("--largest-first", action="store_true")
    ap.add_argument("--log", default="experiment_log.json")
    a = ap.parse_args()
    global LOG
    LOG = os.path.join(ROOT, a.log)
    methods = a.methods.split(",")
    Ms = [int(x) for x in a.Ms.split(",")]
    sets = [s for s in all_settings() if (a.settings == "all" or s[0] in a.settings.split(",")) and s[1] in Ms]
    jobs = []
    for sid, M in sets:
        for m in methods:
            jid = job_id(sid, M, m)
            pj = os.path.join(RAW, jid + ".json")
            if os.path.exists(pj):
                with open(pj) as f:
                    if json.load(f).get("status") == "success":
                        continue
            jobs.append((sid, M, m))
    if a.largest_first:
        jobs.sort(key=lambda j: (-j[1], -int(j[0][-2:])))
    print(f"{len(jobs)} jobs", flush=True)
    if a.dry:
        for j in jobs:
            print(j)
        return
    extra = a.extra.split() if a.extra else []
    with cf.ThreadPoolExecutor(max_workers=a.workers) as ex:
        futs = [ex.submit(run_one, sid, M, m, a.timeout, extra) for sid, M, m in jobs]
        for f in cf.as_completed(futs):
            f.result()


if __name__ == "__main__":
    main()
