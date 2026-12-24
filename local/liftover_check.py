"""Compare the position conversions of the oracle (pyliftover, UCSC chain files) with the
assembly mapping of Ensembl (REST service /map), which is a separate source.

Sends only window coordinates to Ensembl. Writes results/local/liftover_check.json.
"""
import json
import time
import urllib.request

from local import synth
from local.harness import N_PATIENTS, SEED

PAD = 200_000


def segments(chrom, lo, hi, src):
    url = (f"https://rest.ensembl.org/map/human/{src}/{chrom}:{lo + 1}..{hi}:1/{synth.other(src)}"
           "?content-type=application/json")
    with urllib.request.urlopen(url, timeout=60) as r:
        data = json.load(r)
    time.sleep(1)
    return [(m["original"]["start"] - 1, m["original"]["end"] - 1, m["mapped"]["start"] - 1,
             m["mapped"]["strand"], m["mapped"]["seq_region_name"]) for m in data["mappings"]]


def convert(segs, chrom, pos):
    out = [start_b + pos - a for a, b, start_b, strand, name in segs if a <= pos <= b and strand == 1 and name == chrom]
    return out[0] if len(out) == 1 else None


def main():
    world = synth.World(SEED)
    world.populate(N_PATIENTS)
    points = {}
    for v in world.variants.values():
        chrom, build = v["CHROM"][3:], v["genomicBuild"]
        end = v["END"] if "SVTYPE" in v else v["POS"] + len(v["REF"])
        points.setdefault((chrom, build), set()).update([v["POS"], end])
    for chrom, lo, hi in synth.WINDOWS:
        points.setdefault((chrom, "GRCh38"), set()).update([lo, hi])
        points.setdefault((chrom, "GRCh37"), set()).update(
            [synth.lift(chrom, lo, "GRCh38"), synth.lift(chrom, hi, "GRCh38")])
    total, differ = 0, []
    for (chrom, build), ps in sorted(points.items()):
        segs = segments(chrom, min(ps) - PAD, max(ps) + PAD, build)
        for p in sorted(ps):
            mine, theirs = synth.lift(chrom, p, build), convert(segs, chrom, p)
            total += 1
            if mine != theirs:
                differ.append({"chrom": chrom, "from": build, "pos": p, "pyliftover": mine, "ensembl": theirs})
    result = {"variants": len(world.variants), "positions": total, "different": len(differ), "examples": differ[:20]}
    with open("results/local/liftover_check.json", "w") as f:
        json.dump(result, f, indent=1)
    print(json.dumps(result, indent=1))


if __name__ == "__main__":
    main()
