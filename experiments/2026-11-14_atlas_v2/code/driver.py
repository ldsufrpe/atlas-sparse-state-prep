"""Generic job driver (vendored from 2026-11-13_gf2_pretransform/code/driver.py; [atlas_v2] jobs run
under `nice -n 19`): runs `<script> <args...>`
for each job in parallel subprocesses, one thread each, and appends one run entry per job to
experiment_log.json (the main process is the only writer). A job whose result JSON exists with
status "success" is skipped. Failures and timeouts are logged, not retried.

Usage: python driver.py --script run_job.py --jobs jobs_A.txt [--workers 3] [--timeout 14400]
  jobs.txt: one job per line, whitespace-separated arguments; job id = args joined by '_'
  (':' replaced by '-'), which must match the result file name written by the script.
"""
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
_lock = threading.Lock()


def _now():
    return _dt.datetime.now().astimezone().isoformat(timespec="seconds")


def append_run(entry):
    with _lock:
        log = json.load(open(LOG))
        rid = f"r{len(log['runs']) + 1:05d}"
        log["runs"].append(dict(run_id=rid, **entry))
        json.dump(log, open(LOG + ".tmp", "w"), indent=1)
        os.replace(LOG + ".tmp", LOG)
        return rid


def jid(args):
    return "_".join(a.replace(":", "-") for a in args)


def run_one(script, args, timeout):
    j = jid(args)
    out = os.path.join(RAW, j + ".json")
    logdir = os.path.join(ROOT, "results", "logs")
    os.makedirs(logdir, exist_ok=True)
    so, se = os.path.join(logdir, j + ".stdout.txt"), os.path.join(logdir, j + ".stderr.txt")
    env = dict(os.environ, OMP_NUM_THREADS="1", OPENBLAS_NUM_THREADS="1", MKL_NUM_THREADS="1")
    t0, status, code = _now(), None, None
    with open(so, "w") as fo, open(se, "w") as fe:
        try:
            code = subprocess.run(["nice", "-n", "19", sys.executable, os.path.join(HERE, script)] + args, stdout=fo, stderr=fe,
                                  timeout=timeout, env=env, cwd=HERE).returncode
        except subprocess.TimeoutExpired:
            status = "timeout"
    if status == "timeout" or not os.path.exists(out):
        res = dict(job_id=j, status=status or "failure", exit_code=code, timestamp_start=t0, timestamp_end=_now(),
                   wallclock_seconds=None, peak_memory_mb=None, seed=None, parameters=dict(args=args),
                   notes=f"no result file{'; timeout=%ss' % timeout if status else ''}")
    else:
        r = json.load(open(out))
        res = dict(job_id=j, status=r["status"], exit_code=code, timestamp_start=r["timestamp_start"],
                   timestamp_end=r["timestamp_end"], wallclock_seconds=r["wallclock_seconds"],
                   peak_memory_mb=r["peak_memory_mb"], seed=r.get("seed"),
                   parameters=dict(args=args, n=r.get("n"), M=r.get("M")),
                   inputs=dict(support_sha256=r.get("support_sha256"), code_sha256=r.get("code_sha256")),
                   outputs=dict(result_files=[os.path.relpath(out, ROOT)],
                                scalar_results={"min_cnot": min((x["cnot"] for x in r.get("records", [])), default=None),
                                                "n_records": len(r.get("records", []))}),
                   notes=r.get("notes", "") or r.get("error", ""))
    res["stdout_path"] = os.path.relpath(so, ROOT)
    res["stderr_path"] = os.path.relpath(se, ROOT)
    rid = append_run(res)
    print(rid, j, res["status"], res.get("wallclock_seconds"), flush=True)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--script", required=True)
    ap.add_argument("--jobs", required=True)
    ap.add_argument("--workers", type=int, default=2)
    ap.add_argument("--timeout", type=int, default=4 * 3600)
    a = ap.parse_args()
    jobs = []
    for line in open(a.jobs):
        args = line.split()
        if not args or args[0].startswith("#"):
            continue
        p = os.path.join(RAW, jid(args) + ".json")
        if os.path.exists(p) and json.load(open(p)).get("status") == "success":
            continue
        jobs.append(args)
    print(len(jobs), "jobs", flush=True)
    with cf.ThreadPoolExecutor(max_workers=a.workers) as ex:
        for f in cf.as_completed([ex.submit(run_one, a.script, j, a.timeout) for j in jobs]):
            f.result()


if __name__ == "__main__":
    main()
