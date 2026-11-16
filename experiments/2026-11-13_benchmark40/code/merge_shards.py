"""Merge experiment_log.shard*.json into experiment_log.json (append-only; run in Stage 4 after
every driver has stopped). Shard entries are appended in timestamp_end order with new run ids;
the shard file and shard run id are kept in each entry. Merged shards are renamed *.merged."""
import glob
import json
import os

ROOT = os.path.normpath(os.path.join(os.path.dirname(os.path.abspath(__file__)), ".."))
LOG = os.path.join(ROOT, "experiment_log.json")


def main():
    log = json.load(open(LOG))
    add = []
    for f in sorted(glob.glob(os.path.join(ROOT, "experiment_log.shard*.json"))):
        for r in json.load(open(f))["runs"]:
            r = dict(r)
            r["shard"] = os.path.basename(f)
            r["shard_run_id"] = r.pop("run_id")
            add.append(r)
    add.sort(key=lambda r: (r.get("timestamp_end") or "", r["job_id"]))
    for r in add:
        log["runs"].append(dict(run_id=f"r{len(log['runs']) + 1:05d}", **r))
    json.dump(log, open(LOG + ".tmp", "w"), indent=1)
    os.replace(LOG + ".tmp", LOG)
    for f in glob.glob(os.path.join(ROOT, "experiment_log.shard*.json")):
        os.replace(f, f + ".merged")
    print(f"merged {len(add)} entries; total {len(log['runs'])}")


if __name__ == "__main__":
    main()
