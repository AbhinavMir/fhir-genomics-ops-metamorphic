"""Score the generated mutants with the four methods. Writes results/mutants/summary.json."""
import collections
import json
import os

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
L = os.path.join(ROOT, "results", "local")
M = os.path.join(ROOT, "results", "mutants")


def load(path):
    return json.load(open(os.path.join(L, path)))


def failing(res):
    return {r for r, v in res["relations"].items() if v.get("fail")}


def main():
    fixed = load("suite_fixed.json")
    base = failing(fixed)
    fixed_panel = load("panel_fixed.json")["digests"]
    listing = {m["id"]: m for m in json.load(open(os.path.join(M, "list.json")))}
    status = {}
    for line in open(os.path.join(M, "status.jsonl")):
        row = json.loads(line)
        status[row["id"]] = row
    rows, unrun = [], []
    for mid, m in listing.items():
        if not all(os.path.exists(os.path.join(L, f"{k}_{mid}.json")) for k in ("suite", "panel", "replay")):
            unrun.append({"id": mid, "status": status.get(mid)})
            continue
        suite = load(f"suite_{mid}.json")
        rel = sorted(failing(suite) - base)
        stored_panel = sum(a != b for a, b in zip(fixed_panel, load(f"panel_{mid}.json")["digests"]))
        stored_rel = load(f"replay_{mid}.json")["differ"]
        oracle = len(suite["known_answer_wrong"])
        rows.append(dict(m, relations=rel, stored_panel=stored_panel, stored_relation_requests=stored_rel,
                         oracle=oracle))
    killed = lambda r: bool(r["relations"] or r["stored_panel"] or r["stored_relation_requests"] or r["oracle"])
    summary = {
        "mutants_generated": len(listing), "mutants_run": len(rows), "not_run": unrun,
        "control_A000": next(({"relations": r["relations"], "stored_panel": r["stored_panel"]} for r in
                              []), None),
        "killed_any": sum(killed(r) for r in rows),
        "killed_relations": sum(bool(r["relations"]) for r in rows),
        "killed_stored_relation_requests": sum(bool(r["stored_relation_requests"]) for r in rows),
        "killed_stored_panel": sum(bool(r["stored_panel"]) for r in rows),
        "killed_oracle": sum(bool(r["oracle"]) for r in rows),
        "relations_only": [r["id"] for r in rows if r["relations"] and not (r["stored_panel"] or r["oracle"] or r["stored_relation_requests"])],
        "survived_all": sum(not killed(r) for r in rows),
        "by_operator": {op: {"n": sum(r["operator"] == op for r in rows),
                             "killed_any": sum(killed(r) for r in rows if r["operator"] == op),
                             "killed_relations": sum(bool(r["relations"]) for r in rows if r["operator"] == op)}
                        for op in sorted({r["operator"] for r in rows})},
        "relation_counts": collections.Counter(x for r in rows for x in r["relations"]),
        "rows": rows,
    }
    control = [os.path.join(L, f"{k}_A000.json") for k in ("suite", "panel", "replay")]
    if all(os.path.exists(p) for p in control):
        s = load("suite_A000.json")
        summary["control_A000"] = {"relations": sorted(failing(s) - base),
                                   "stored_panel": sum(a != b for a, b in zip(fixed_panel, load("panel_A000.json")["digests"])),
                                   "oracle": len(s["known_answer_wrong"]), "stored_relation_requests": load("replay_A000.json")["differ"]}
    json.dump(summary, open(os.path.join(M, "summary.json"), "w"), indent=1)
    print(json.dumps({k: v for k, v in summary.items() if k not in ("rows", "not_run", "relation_counts")}, indent=1))


if __name__ == "__main__":
    main()
