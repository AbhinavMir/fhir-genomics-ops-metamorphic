"""Run the generated mutants in parallel, each worker with its own MongoDB container.

  .venv-server/bin/python -m local.run_mutants <workers> [first-id last-id]
Each mutant runs three modes: suite (relations and known-answer oracle), panel (answers of the
panel, for stored-answer comparison) and replay (stored answers on the relation requests).
A mode that already has an output file is skipped, so the run can be repeated.
"""
import concurrent.futures
import json
import os
import subprocess
import sys
import time

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
OUT = os.path.join(ROOT, "results", "local")
BASE_PORT = 27100
MODES = ("suite", "panel", "replay")


def worker(slot, ids):
    port = BASE_PORT + slot
    env = dict(os.environ, MONGO_URL=f"mongodb://127.0.0.1:{port}")
    status = []
    for mid in ids:
        started = time.time()
        row = {"id": mid, "slot": slot}
        for mode in MODES:
            if os.path.exists(os.path.join(OUT, f"{mode}_{mid}.json")):
                row[mode] = "present"
                continue
            try:
                r = subprocess.run([sys.executable, "-m", "local.harness", mode, mid], cwd=ROOT, env=env,
                                   capture_output=True, text=True, timeout=1800)
                row[mode] = "ok" if r.returncode == 0 else "error: " + r.stderr.strip().splitlines()[-1][:200]
            except subprocess.TimeoutExpired:
                row[mode] = "timeout"
            if row[mode] != "ok":
                break
        row["seconds"] = round(time.time() - started)
        with open(os.path.join(ROOT, "results", "mutants", "status.jsonl"), "a") as f:
            f.write(json.dumps(row) + "\n")
        print(row, flush=True)
        status.append(row)
    return status


def main():
    workers = int(sys.argv[1])
    ids = ["A000"] + [m["id"] for m in json.load(open(os.path.join(ROOT, "results", "mutants", "list.json")))]
    if len(sys.argv) == 4:
        ids = [i for i in ids if sys.argv[2] <= i <= sys.argv[3]]
    os.makedirs(os.path.join(ROOT, "results", "mutants"), exist_ok=True)
    chunks = [ids[i::workers] for i in range(workers)]
    with concurrent.futures.ThreadPoolExecutor(workers) as pool:
        list(pool.map(lambda a: worker(*a), enumerate(chunks)))


if __name__ == "__main__":
    main()
