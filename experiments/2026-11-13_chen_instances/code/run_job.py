"""Run one benchmark job (setting, M, method) and write results/raw/<job_id>.json.

Usage: python run_job.py <setting_id> <M> <method> [--truncation topM] [--no-sim] [--out DIR]

Methods
  own                       own candidate pool (atlaslib/own.py)
  pub:<key>                 published method in published form; key in PUBLISHED
  plug:<key>                published method as ATLAS plug-in: untransformed run + greedy affine
                            transform (Algorithm 1, weight objective, k=12) on the plug-in's exact
                            cost oracle, final circuit simulated against the ORIGINAL support
"""
from __future__ import annotations

import argparse
import datetime as _dt
import importlib
import json
import os
import resource
import sys
import time
import traceback

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "atlaslib"))
sys.path.insert(0, os.path.join(HERE, "competitors"))

import numpy as np  # noqa: E402

from settings import family_of, load_support, support_hash  # noqa: E402
from sparse_sp_benchmark import fidelity, undo_transform  # noqa: E402

# published methods: key -> (module, function, flag qubits not counted in the module's `anc`)
PUBLISHED = {
    "cvoqram": ("run_cvoqram", "run", 1),
    "mts": ("run_mts", "run", 1),            # BE-QRAM and LT-QRAM (flag qubit at bit n)
    "rw": ("run_rw", "run", 0),
    "gh": ("run_gh", "run", 0),
    "limtdd": ("run_limtdd", "run", 0),
    "qw": ("run_qw", "run", 0),
    "vtm": ("run_vtm", "run", 0),
    "mozafari": ("run_mozafari", "run", 0),
    "lilu": ("run_lilu", "run", 0),
    "lll": ("run_lll", "run", 0),
    "luoli": ("run_luoli", "run", 0),
    "sgr": ("gr", "SGR", 0),
    "mgr": ("gr", "MGR", 0),
    "pgr": ("gr", "PGR", 0),
}
PLUGINS = ("rw", "gh", "limtdd", "qw", "vtm", "sgr", "mgr", "pgr")

# Deterministic cap on exact-cost evaluations in the plug-in transform search (replaces the
# report's 120–300 s wall-clock caps). Chosen so that a search on the slowest oracle stays within
# a few hours on one core; settings that hit the cap are flagged `capped` (cost is an upper bound).
PLUGIN_MAX_EVALS = 400
# Per-(plug-in, M) caps for the oracles that take minutes per evaluation on this laptop (one cost()
# call: VTM 117-225 s at M=1024; QW Nonlinear 58 s at M=256 and ~25 min at M=1024, QW Greedy-combined
# ~640 s at M=64). Fixed table, not measured at run time, so the runs stay deterministic. The QW
# plug-in is not run at M=1024 (the driver does not schedule it; stated in the README).
PLUGIN_CAPS = {("vtm", 256): 100, ("vtm", 1024): 25, ("qw", 64): 100, ("qw", 256): 50}
# [E3 2026-11-13] the Chen instances have d = 2..60, not M in {16, 64, 256, 1024}: the QW proxy and
# caps apply by range (16 < d <= 64 -> the M=64 rule). Identical to benchmark40 on its M values.
def _cap_key(key, M):
    if key == "qw" and 16 < M <= 64:
        return ("qw", 64)
    return (key, M)


def _now():
    return _dt.datetime.now().astimezone().isoformat(timespec="seconds")


def code_hashes(method):
    """sha256 of every source file a job depends on (the working tree is uncommitted, so the
    per-run code state is pinned by content hashes)."""
    import glob
    import hashlib
    files = sorted(glob.glob(os.path.join(HERE, "atlaslib", "*.py"))) + [os.path.join(HERE, "run_job.py")]
    key = method.split(":", 1)[-1]
    if method.startswith(("pub:", "plug:")) and key in PUBLISHED and PUBLISHED[key][0] != "gr":
        files += [os.path.join(HERE, "competitors", PUBLISHED[key][0] + ".py"),
                  os.path.join(HERE, "competitors", "ref.py"), os.path.join(HERE, "competitors", "_bootstrap.py")]
        files += sorted(glob.glob(os.path.join(HERE, "competitors", "[a-z]*_*.py")))
    out = {}
    for f in files:
        if os.path.exists(f):
            out[os.path.relpath(f, os.path.join(HERE, ".."))] = hashlib.sha256(open(f, "rb").read()).hexdigest()
    return out


def _clean(d):
    """JSON-safe copy of a record (drop simulator states, cast numpy scalars)."""
    out = {}
    for k, v in d.items():
        if k == "state":
            continue
        if isinstance(v, (np.integer,)):
            v = int(v)
        elif isinstance(v, (np.floating,)):
            v = float(v)
        elif isinstance(v, (np.bool_,)):
            v = bool(v)
        out[k] = v
    return out


def run_published(key, P, A, n, simulate):
    mod, fn, flag = PUBLISHED[key]
    if mod == "gr":
        import gr_family as G
        recs = [G.run(fn, P, A, n, simulate=simulate)]
    else:
        m = importlib.import_module(mod)
        recs = getattr(m, fn)(P, A, n, simulate=simulate)
    out = []
    for r in recs:
        r = _clean(r)
        r["anc_total"] = int(r.get("anc", 0)) + flag
        r["nc"] = int(r.get("rot", 0)) + int(r.get("toffoli", 0))
        out.append(r)
    return out


def _plugin_api(key):
    """Return (cost(P), build(P, A, simulate) -> dict, label, flag)."""
    if key in ("sgr", "mgr", "pgr"):
        import gr_family as G
        K = key.upper()
        return K, G, 0
    mod, _, flag = PUBLISHED[key]
    return None, importlib.import_module(mod), flag


def run_plugin(key, P, A, n, simulate, max_evals=PLUGIN_MAX_EVALS):
    from transform import propose_capped
    K, mod, flag = _plugin_api(key)
    proxy = False
    t0 = time.time()
    if K is not None:                                  # GR family: fix the free choice first
        base = mod.run(K, P, A, n, simulate=simulate)
        choices = mod.choice_dict(K, P, n, base["choice"])
        oracle = lambda Q: mod.cost(K, Q, n, A, choices=choices)  # noqa: E731
        build = lambda Q, sim: mod.run(K, Q, A, n, simulate=sim, choices=choices)  # noqa: E731
        label = mod.LABELS[K]
    else:
        import inspect
        base = mod.build(P, A, n, simulate=simulate)
        if key == "qw" and 16 < len(P) <= 64:
            # QW plug-in at M=64 = min(Nonlinear x2, Greedy-combined); Greedy-combined dominates the
            # run time, so the search ranks with the Nonlinear candidates only (proxy, as for RW) and
            # the final count uses the full plug-in rule; the fallback keeps Theorem 1.
            oracle = lambda Q: int(mod._plugin_select(Q, n, gc_max_m=0)[0]["cnot"])  # noqa: E731
            proxy = True
        elif key == "rw":
            # report rule (rw_affine.cost_A): the search ranks with the 4 fast orderings, the final
            # count uses all 16 (cost on the fast orderings >= the 16-ordering cost); the fallback to
            # the untransformed circuit keeps Theorem 1.
            oracle = lambda Q: mod.cost(Q, n, A, order_names=mod.FAST_ORDERS)  # noqa: E731
            proxy = True
        elif "A" in inspect.signature(mod.cost).parameters:
            oracle = lambda Q: mod.cost(Q, n, A)  # noqa: E731  (LimTDD's count depends on amplitudes)
        else:
            oracle = lambda Q: mod.cost(Q, n)  # noqa: E731
        build = lambda Q, sim: mod.build(Q, A, n, simulate=sim)  # noqa: E731
        label = mod.PLUGIN_VARIANT
    t_base = time.time() - t0
    base_c = int(base["cnot"])
    if not proxy:
        assert oracle(P) == base_c, (key, oracle(P), base_c)
    t1 = time.time()
    max_evals = PLUGIN_CAPS.get(_cap_key(key, len(P)), max_evals)
    Pt, b, ops, best, info = propose_capped(P, n, oracle, max_try=12, max_evals=max_evals)
    t_search = time.time() - t1
    tr = build(Pt, simulate)
    assert proxy or int(tr["cnot"]) + len(ops) == best or not ops, (key, tr["cnot"], len(ops), best)
    fid_t = None
    if simulate and tr.get("state") is not None:
        fid_t = float(fidelity(undo_transform(tr["state"], b, ops, n), P, A, n))
    rec_base = _clean(base)
    rec_base.update(variant=label, candidate=f"{key}0", transform=[], T=0, cnot_loader=base_c,
                    anc_total=int(base.get("anc", 0)) + flag,
                    nc=int(base.get("rot", 0)) + int(base.get("toffoli", 0)), wall_s=round(t_base, 3))
    rec_t = _clean(tr)
    rec_t.update(variant=label + " + affine", candidate=f"{key}+w", transform=[list(o) for o in ops],
                 xmask=int(sum(int(v) << i for i, v in enumerate(b))), T=len(ops),
                 cnot_loader=int(tr["cnot"]), cnot=int(tr["cnot"]) + len(ops), fid=fid_t,
                 anc_total=int(tr.get("anc", 0)) + flag,
                 nc=int(tr.get("rot", 0)) + int(tr.get("toffoli", 0)),
                 search_evals=info["evals"], search_capped=info["capped"], search_s=round(t_search, 3),
                 search_oracle=("4 fast orderings (report rule)" if key == "rw" else "Nonlinear candidates only")
                 if proxy else "exact cost", search_best=int(best), search_max_evals=max_evals)
    return [rec_base, rec_t]


def main(argv=None):
    ap = argparse.ArgumentParser()
    ap.add_argument("setting_id")
    ap.add_argument("M", type=int)
    ap.add_argument("method")
    ap.add_argument("--truncation", default="topM")
    ap.add_argument("--no-sim", action="store_true")
    ap.add_argument("--out", default=os.path.join(HERE, "..", "results", "raw"))
    ap.add_argument("--max-evals", type=int, default=PLUGIN_MAX_EVALS)
    a = ap.parse_args(argv)
    os.makedirs(a.out, exist_ok=True)
    job_id = f"{a.setting_id}_M{a.M}_{a.method.replace(':', '-')}"
    P, A, n = load_support(a.setting_id, a.M, a.truncation)
    entry = dict(job_id=job_id, setting_id=a.setting_id, family=family_of(a.setting_id), n=n, M=a.M,
                 method=a.method, truncation=a.truncation, simulate=not a.no_sim,
                 support_sha256=support_hash(P, A), code_sha256=code_hashes(a.method),
                 timestamp_start=_now(), seed=None,
                 seed_note="deterministic algorithms; fixed seeds inside the methods are listed in the port notes")
    t0 = time.time()
    try:
        if a.method == "own":
            from own import own_pool
            recs = [_clean(r) for r in own_pool(P, A, n, simulate=not a.no_sim)]
        elif a.method.startswith("pub:"):
            recs = run_published(a.method[4:], P, A, n, not a.no_sim)
        elif a.method.startswith("plug:"):
            recs = run_plugin(a.method[5:], P, A, n, not a.no_sim, a.max_evals)
        else:
            raise ValueError(a.method)
        bad = [r for r in recs if r.get("simulated") and (r.get("fid") is None or r["fid"] < 1 - 1e-8)]
        entry.update(status="failure" if bad else "success", records=recs,
                     notes=("fidelity below 1-1e-8: " + ",".join(str(r.get("candidate", r.get("variant"))) for r in bad)) if bad else "")
        code = 0
    except Exception as e:  # logged, not retried
        entry.update(status="failure", records=[], error=repr(e), traceback=traceback.format_exc())
        code = 1
    entry["wallclock_seconds"] = round(time.time() - t0, 3)
    entry["peak_memory_mb"] = round(resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 1024, 1)
    entry["timestamp_end"] = _now()
    tmp = os.path.join(a.out, job_id + ".json.tmp")
    with open(tmp, "w") as f:
        json.dump(entry, f, indent=1)
    os.replace(tmp, os.path.join(a.out, job_id + ".json"))
    print(job_id, entry["status"], entry["wallclock_seconds"], flush=True)
    return code


if __name__ == "__main__":
    sys.exit(main())
