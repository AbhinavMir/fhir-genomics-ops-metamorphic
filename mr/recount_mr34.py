"""Recount MR34 with the corrected definition, from stored answers only (no request is sent).

The first version of MR34 took the position from the exact-start component of the variant.
For an insertion or deletion that component is one base before the SPDI position. The
corrected relation uses the SPDI position and excludes insertions. The variants are the
same ones that the first version sampled; each needed answer is in the cache.
"""
import json
import re

from mr.core import Client, range_answers

SRC = "results/mr/verdicts_variants_before_mr34_fix.jsonl"
OUT = "results/mr/verdicts_variants.jsonl"

c = Client("results/mr/cache.jsonl")
rows = [json.loads(line) for line in open(SRC)]
out = []
for row in rows:
    if not row["relation"].startswith("MR34"):
        out.append(row)
        continue
    acc, p, ref, alt = row["case"]["variant"].split(":")
    p, k = int(p), len(ref)
    kind = "insertion" if len(alt) > k else ("deletion" if len(alt) < k else "replacement")
    old_low = int(re.search(r"ranges=[^:]+:(\d+)-", row["urls"][0]).group(1))
    start = old_low - (k - 1)
    case = dict(row["case"], kind=kind, reported_start=start)
    if kind == "insertion":
        out.append({"relation": "MR34x-insertion-excluded", "verdict": "excluded", "case": case, "detail": {}, "urls": []})
        continue
    params = {"subject": case["subject"], "ranges": f"{acc}:{p + k - 1}-{p + k}", "includeVariants": "true"}
    url = c.url_of("variants", params)
    if url not in c.cache:
        raise SystemExit(f"not in cache: {url}")
    hit = c.cache[url]
    ids = set()
    for item in range_answers(hit["body"]).values():
        ids |= {v["spdi"] for v in item["variants"].values()}
    found = row["case"]["variant"] in ids
    out.append({"relation": "MR34-span", "verdict": "pass" if found else "fail", "case": case,
                "detail": {} if found else {"found_at_last_base": False}, "urls": [url]})
with open(OUT, "w") as f:
    for row in out:
        f.write(json.dumps(row, sort_keys=True) + "\n")
for row in out:
    if row["relation"].startswith("MR34"):
        print(row["relation"], row["verdict"], row["case"]["variant"][:60], row["case"]["kind"],
              "start-minus-spdi:", row["case"]["reported_start"] - int(row["case"]["variant"].split(":")[1]))
