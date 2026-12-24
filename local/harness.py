"""Run the relations against a local, in-process copy of the reference server.

Parent mode builds a source tree (upstream code plus optional patches) and starts a child:
  .venv-server/bin/python -m local.harness build <variant-name>
Child mode (cwd = the source tree) runs one experiment:
  suite   relations + known-answer check + a fixed query panel (for golden-file comparison)
  events  the change-event sequence with the evolution relations
No upstream file is changed. The database address is redirected by a patch of
pymongo.MongoClient made before the server code is imported.
"""
import json
import os
import random
import shutil
import subprocess
import sys

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
UPSTREAM = os.path.join(ROOT, "upstream", "genomics-operations")
BUILD_DIR = os.path.join(ROOT, "local", "build")
OUT_DIR = os.path.join(ROOT, "results", "local")
SEED = 20261116
N_PATIENTS = 30
N_PANEL = 300
N_EVENTS = 40

# ---- patches ---------------------------------------------------------------------

FIX_HELPER = '''

def pair_builds(query, chrom):
    """Fix: test each stored variant only against the interval of its own genome build."""
    clause = query["$and"][2]
    key = "$or" if "$or" in clause else "$and"
    items = clause[key]
    alts = [{"$and": [{"genomicBuild": chrom["PGB"]["BUILD"]}, {key: items[:2]}]}]
    if chrom["OGB"] is not None:
        alts.append({"$and": [{"genomicBuild": chrom["OGB"]["BUILD"]}, {key: items[2:]}]})
    query["$and"][2] = {"$or": alts}
'''

BUILD_LINE = '        query["genomicBuild"] = {"$in": genomic_builds}\n'

# The fix. Each entry: file, old text, new text, expected number of occurrences.
FIX = [
    ("app/common.py", "\ndef get_date(dateRange):", FIX_HELPER + "\n\ndef get_date(dateRange):", 1),
    ("app/endpoints.py", BUILD_LINE, BUILD_LINE + "        common.pair_builds(query, chrom)\n", 3),
    # One convention (half-open ranges) for both builds in the subject structural intersecting query
    # (first occurrence only; the population operation is not changed).
    ("app/endpoints.py", '''                    {"POS": {"$lte": chrom["PGB"]["L"]}},
                    {"END": {"$gte": chrom["PGB"]["L"]}}''', '''                    {"POS": {"$lte": chrom["PGB"]["L"]}},
                    {"END": {"$gt": chrom["PGB"]["L"]}}''', 1),
    ("app/endpoints.py", '''                    {"POS": {"$gte": chrom["PGB"]["L"]}},
                    {"POS": {"$lte": chrom["PGB"]["H"]}}''', '''                    {"POS": {"$gte": chrom["PGB"]["L"]}},
                    {"POS": {"$lt": chrom["PGB"]["H"]}}''', 1),
]

SNV_UPPER = '''                    {"POS": {"$gte": chrom["PGB"]["L"]}},
                    {"POS": {"$lt": chrom["PGB"]["H"]}}'''
SNV_SPAN = '''                    {"POS": {"$lte": chrom["PGB"]["L"]}},
                    {"$expr": {"$gt": [{"$add": [{"$strLenCP": "$REF"}, "$POS"]}, chrom["PGB"]["L"]]}}'''

# Seeded faults, applied on top of the fix. Each: id, description, file, old, new, count (first N occurrences).
MUTANTS = [
    ("M01", "range end inclusive (POS <= H) in the simple-variant query", "app/endpoints.py",
     SNV_UPPER, SNV_UPPER.replace('"$lt"', '"$lte"'), 1),
    ("M02", "range start exclusive (POS > L)", "app/endpoints.py",
     SNV_UPPER, SNV_UPPER.replace('"$gte"', '"$gt"'), 1),
    ("M03", "variants that start before the range are lost", "app/endpoints.py",
     SNV_SPAN, SNV_SPAN.replace('{"$strLenCP": "$REF"}', "0"), 1),
    ("M04", "a variant that ends at the range start is included (>= in place of >)", "app/endpoints.py",
     SNV_SPAN, SNV_SPAN.replace('{"$expr": {"$gt"', '{"$expr": {"$gte"'), 1),
    ("M05", "chromosome filter removed", "app/endpoints.py",
     '        query["$and"].append({"CHROM": {"$eq": chrom["CHROM"]}})\n\n        if chrom["OGB"] is not None:\n            query["$and"][2]["$or"].extend(\n                [{\n                    "$and": [\n                        {"POS": {"$lte": chrom["OGB"]["L"]}},\n                        {"$expr"',
     '        query["$and"].append({"POS": {"$gte": 0}})\n\n        if chrom["OGB"] is not None:\n            query["$and"][2]["$or"].extend(\n                [{\n                    "$and": [\n                        {"POS": {"$lte": chrom["OGB"]["L"]}},\n                        {"$expr"', 1),
    ("M06", "converted range collapses to its start", "app/common.py",
     '        if new_start > new_end:\n            return None\n        else:\n            return {"refSeq": new_ref_seq, "start": new_start, "end": new_end}\n\n    # convert build38 to build37',
     '        if new_start > new_end:\n            return None\n        else:\n            return {"refSeq": new_ref_seq, "start": new_start, "end": new_start}\n\n    # convert build38 to build37', 1),
    ("M07", "converted range end off by one (GRCh38 to GRCh37)", "app/common.py",
     '            return {"refSeq": new_ref_seq, "start": new_start, "end": new_end}\n    else:\n        return None',
     '            return {"refSeq": new_ref_seq, "start": new_start, "end": new_end + 1}\n    else:\n        return None', 1),
    ("M08", "other-build data never searched", "app/common.py",
     "            if (genomics_build_presence is None or genomics_build_presence[other_genomic_build]):",
     "            if False:", 1),
    ("M09", "genomic source class filter ignored", "app/endpoints.py",
     '        query["genomicSourceClass"] = {"$eq": genomicSourceClass}', "        pass", 1),
    ("M10", "test identifier filter inverted", "app/endpoints.py",
     '        query["testID"] = {"$in": testIdentifiers}', '        query["testID"] = {"$nin": testIdentifiers}', 1),
    ("M11", "presence flag inverted", "app/endpoints.py",
     "        present = bool(variant_q)", "        present = not bool(variant_q)", 1),
    ("M12", "only the first range of a request is processed", "app/endpoints.py",
     "    for chrom in chromosome_to_ranges:\n        parameter = OrderedDict()",
     "    for chrom in chromosome_to_ranges[:1]:\n        parameter = OrderedDict()", 1),
    ("M13", "answer cut to the first 25 variants", "app/endpoints.py",
     "                for record in variant_q:\n                    ref_seq", "                for record in variant_q[:25]:\n                    ref_seq", 1),
    ("M14", "the last variant of each answer is dropped", "app/endpoints.py",
     "            variant_q = list(variant_q)\n", "            variant_q = list(variant_q)[:-1]\n", 1),
    ("M15", "range start shifted by one at parse time", "app/common.py",
     "    _range = {'L': _range[0], 'H': _range[1]}", "    _range = {'L': _range[0] + 1, 'H': _range[1]}", 1),
    ("M16", "date operator ge treated as gt", "app/common.py", "    'ge': '$gte',", "    'ge': '$gt',", 1),
    ("M17", "date operator lt treated as le", "app/common.py", "    'lt': '$lt',", "    'lt': '$lte',", 1),
    ("M18", "patient filter removed", "app/endpoints.py",
     '    query["patientID"] = {"$eq": subject}', '    query["patientID"] = {"$exists": True}', 1),
    ("M19", "structural variants returned by the simple-variant query", "app/endpoints.py",
     '        query["$and"].append({"SVTYPE": {"$exists": False}})', '        query["$and"].append({"POS": {"$gte": 0}})', 1),
    ("M20", "structural intersecting: variants that start before the range are lost", "app/endpoints.py",
     '''                    {"POS": {"$lte": chrom["PGB"]["L"]}},
                    {"END": {"$gt": chrom["PGB"]["L"]}}''', '''                    {"POS": {"$lte": chrom["PGB"]["L"]}},
                    {"END": {"$lt": chrom["PGB"]["L"]}}''', 1),
    ("M21", "structural subsuming: start test inverted", "app/endpoints.py",
     '''        query["$and"].append({"$and": [
            {"POS": {"$lte": chrom["PGB"]["L"]}},''', '''        query["$and"].append({"$and": [
            {"POS": {"$gte": chrom["PGB"]["L"]}},''', 1),
    ("M22", "structural subsuming: end test uses the range start", "app/endpoints.py",
     '''            {"END": {"$gte": chrom["PGB"]["H"]}}
        ]
        })''', '''            {"END": {"$gte": chrom["PGB"]["L"]}}
        ]
        })''', 1),
    ("M23", "simple-variant answers not sorted and reversed", "app/endpoints.py",
     "                    variant_fhir_profiles = sorted(variant_fhir_profiles, key=lambda d: d['id'])",
     "                    variant_fhir_profiles = variant_fhir_profiles[::-1]", 1),
    ("M24", "wrong reference sequence label on returned variants", "app/endpoints.py",
     "                    ref_seq = common.get_ref_seq_by_chrom_and_build(record['genomicBuild'], record['CHROM'])",
     "                    ref_seq = common.get_ref_seq_by_chrom_and_build('GRCh38', record['CHROM'])", 1),
]


def apply(src, patches):
    for path, old, new, count in patches:
        full = os.path.join(src, path)
        text = open(full).read()
        found = text.count(old)
        if found < count:
            raise SystemExit(f"patch does not apply: {path}: wanted {count}, found {found}: {old[:60]!r}")
        open(full, "w").write(text.replace(old, new, count))


def build(name):
    """Make the source tree for one program version. Return its folder."""
    src = os.path.join(BUILD_DIR, name)
    shutil.rmtree(src, ignore_errors=True)
    os.makedirs(src)
    for d in ("app", "utilities"):
        shutil.copytree(os.path.join(UPSTREAM, d), os.path.join(src, d))
    shutil.copy(os.path.join(UPSTREAM, ".env"), src)
    os.symlink(os.path.join(UPSTREAM, "data"), os.path.join(src, "data"))
    if name != "original":
        apply(src, FIX)
    generated = os.path.join(ROOT, "local", "mutants", name)
    if os.path.isdir(generated):
        for d in ("app",):
            for f in os.listdir(os.path.join(generated, d)):
                shutil.copy(os.path.join(generated, d, f), os.path.join(src, d, f))
    for mid, _, path, old, new, count in MUTANTS:
        if mid == name:
            apply(src, [(path, old, new, count)])
    return src


def child(name, mode):
    src = build(name)
    env = dict(os.environ, PYTHONPATH=ROOT)
    out = os.path.join(OUT_DIR, f"{mode}_{name}.json")
    subprocess.run([sys.executable, "-m", "local.harness", "_child", mode, name, out], cwd=src, env=env, check=True)
    return json.load(open(out))


# ---- child process -----------------------------------------------------------------

def make_client():
    import pymongo
    real = pymongo.MongoClient
    from local.synth import MONGO_URL
    pymongo.MongoClient = lambda *a, **k: real(MONGO_URL)
    sys.path.insert(0, os.getcwd())
    from app import create_app
    return create_app().test_client()


def run_child(mode, name, out):
    from mr.core import Client, Log, Resp, range_answers
    from mr.run_other import Stage as OtherStage
    from local import synth

    flask_client = make_client()

    import hashlib

    def canon(d):
        """Keys and lists sorted, as the comparison function of the project tests."""
        if isinstance(d, dict):
            return {k: canon(v) for k, v in sorted(d.items())}
        if isinstance(d, list):
            return sorted((canon(v) for v in d), key=lambda x: json.dumps(x, sort_keys=True))
        return d

    class LocalClient:
        cache = {}
        digests = {}
        sent = 0
        url_of = staticmethod(Client.url_of)

        def get(self, op, params, fresh=False):
            url = self.url_of(op, params)
            r = flask_client.get(url)
            self.sent += 1
            try:
                body = r.get_json()
            except Exception:
                body = None
            self.digests[url] = hashlib.sha256(
                json.dumps([r.status_code, canon(body)], sort_keys=True).encode()).hexdigest()
            return Resp(r.status_code, body if body is not None else r.get_data(as_text=True)[:300], url)

    class LocalStage(OtherStage):
        NAME_RELATIONS = False

        def __init__(self, log_path):
            self.c = LocalClient()
            self.log = Log(log_path)
            open(log_path, "w").close()
            self.rng = random.Random(SEED)
            self.lift, self.tests = {}, {}
            self.genes = synth.regions()
            self.refseq = {"GRCh37": {}, "GRCh38": {}}
            self.build_of = {}
            for c in synth.CHROMS:
                for b in ("GRCh37", "GRCh38"):
                    a = synth.acc(c, b)
                    self.refseq[b][a.split(".")[0]] = a
                    self.build_of[a] = b

    world = synth.World(SEED)
    world.populate(N_PATIENTS)
    db = world.load()
    stage = LocalStage(out.replace(".json", "_verdicts.jsonl"))
    c = stage.c

    def ids(op, subject, text, **extra):
        r = c.get(op, dict({"subject": subject, "ranges": text, "includeVariants": "true"}, **extra))
        if r.status != 200 or not isinstance(r.body, dict):
            return None
        ans = range_answers(r.body)
        item = ans.get(text) or (next(iter(ans.values())) if ans else None)
        return sorted(item["variants"]) if item else []

    def answers_of(op, subject, texts, **extra):
        """Sorted variant ids for each range of one request (None when the request fails)."""
        r = c.get(op, dict({"subject": subject, "ranges": ",".join(texts), "includeVariants": "true"}, **extra))
        if r.status != 200 or not isinstance(r.body, dict):
            return None
        ans = range_answers(r.body)
        return [sorted(ans[t]["variants"]) if t in ans else [] for t in texts]

    def panel_queries(rng, n):
        """Random requests. Half of the ranges are drawn near a stored variant of the patient,
        so that most answers have content. Simple requests can have a source-class, test or
        date filter, or two ranges."""
        patient_variants = {}
        for v in world.variants.values():
            patient_variants.setdefault((v["patientID"], "SVTYPE" in v), []).append(v)

        def one_range(s, op, b):
            mine = patient_variants.get((s, op != "variants"), [])
            if mine and rng.random() < 0.5:
                v = rng.choice(mine)
                chrom = v["CHROM"][3:]
                start = v["POS"]
                end = v["END"] if "SVTYPE" in v else v["POS"] + len(v["REF"])
                if v["genomicBuild"] != b:
                    start, end = synth.lift(chrom, start, v["genomicBuild"]), synth.lift(chrom, end, v["genomicBuild"])
                if start is not None and end is not None and start < end:
                    a = synth.acc(chrom, b)
                    if op == "sv_subsume":
                        x = rng.randrange(start, end)
                        y = min(end, x + rng.choice([1, 10, 500]))
                    else:
                        x = max(0, start + rng.choice([-3, -1, 0, 0, 1]))
                        y = x + rng.choice([1, 2, 10, 500])
                    return f"{a}:{x}-{y}"
            w = rng.choice(sorted(stage.genes))
            a, lo, hi = stage.genes[w][b].split(":")[0], *map(int, stage.genes[w][b].split(":")[1].split("-"))
            x = rng.randrange(lo, hi - 1)
            y = min(hi, x + rng.choice([1, 10, 500, 5000, 50_000]))
            return f"{a}:{x}-{y}"

        qs = []
        for _ in range(n):
            s = rng.choice(world.patients[:N_PATIENTS])
            b = rng.choice(["GRCh37", "GRCh38"])
            op = rng.choices(["variants", "sv_intersect", "sv_subsume"], [60, 20, 20])[0]
            texts = [one_range(s, op, b)]
            extra = {}
            if op == "variants":
                kind = rng.choices(["none", "class", "test", "date", "two"], [50, 10, 10, 15, 15])[0]
                tests = sorted(t for t, d in world.tests.items() if d["patientID"] == s)
                if kind == "class":
                    extra = {"genomicSourceClass": rng.choice(["germline", "somatic"])}
                elif kind == "test":
                    extra = {"testIdentifiers": rng.choice(tests)}
                elif kind == "date":
                    d = world.tests[rng.choice(tests)]["testDate"].strftime("%Y-%m-%d")
                    extra = {"testDateRange": rng.choice(["ge", "lt"]) + d}
                elif kind == "two":
                    texts.append(one_range(s, op, b))
            qs.append((op, s, texts, extra))
        return qs

    def expected_of(op, s, texts, extra):
        out = []
        for text in texts:
            a, span = text.split(":")
            lo, hi = map(int, span.split("-"))
            out.append(sorted(world.expected(
                s, a, lo, hi, structural=(op != "variants"), subsume=(op == "sv_subsume"),
                tests=[extra["testIdentifiers"]] if "testIdentifiers" in extra else None,
                source_class=extra.get("genomicSourceClass"), date=extra.get("testDateRange"))))
        return out

    result = {"name": name, "mode": mode}

    if mode == "suite":
        # 1. metamorphic relations
        for s in world.patients:
            stage.load_tests(s)
            for w in stage.rng.sample(sorted(stage.genes), 2):
                stage.run_case(s, w)
                stage.sv_case(s, stage.genes[w][stage.rng.choice(["GRCh37", "GRCh38"])])
            # Structural relations on a range inside a structural variant of the patient,
            # so that the subsuming answers have content. The range is in the stored build
            # of the variant; MR23 asks the other build form.
            svs = sorted((v for v in world.variants.values() if v["patientID"] == s and "SVTYPE" in v),
                         key=lambda v: v["_id"])
            for v in stage.rng.sample(svs, min(2, len(svs))):
                q = (v["END"] - v["POS"]) // 4
                stage.sv_case(s, f"{synth.acc(v['CHROM'][3:], v['genomicBuild'])}:{v['POS'] + q}-{v['END'] - q}")
        summary = {}
        for (rel, verdict), n in sorted(stage.log.counts.items()):
            summary.setdefault(rel, {})[verdict] = n
        result["relations"] = summary
        # Full answers to each request of the relations (for golden files on the same inputs).
        result["relation_request_digests"] = dict(c.digests)
        # 2. fixed query panel: answers (for golden-file comparison) and known-answer check
        rng = random.Random(SEED + 7)
        answers, wrong, kinds = [], [], []
        for op, s, texts, extra in panel_queries(rng, N_PANEL):
            got = answers_of(op, s, texts, **extra)
            answers.append(got)
            want = expected_of(op, s, texts, extra)
            kinds.append({"op": op, "filter": sorted(extra), "ranges": len(texts),
                          "expected_nonempty": any(want)})
            if got != want:
                g = set(x for r_ in (got or []) for x in r_)
                w_ = set(x for r_ in want for x in r_)
                wrong.append({"op": op, "subject": s, "range": texts, "extra": extra,
                              "missing": len(w_ - g), "extra_ids": len(g - w_)})
        result["panel_kinds"] = kinds
        result["panel"] = answers
        result["known_answer_checked"] = N_PANEL
        result["known_answer_wrong"] = wrong

    if mode == "panel":
        # Full answers of the panel, compared in the way of the project tests:
        # the whole body, with keys and lists sorted.
        digests = []
        for op, s, texts, extra in panel_queries(random.Random(SEED + 7), N_PANEL):
            r = c.get(op, dict({"subject": s, "ranges": ",".join(texts), "includeVariants": "true"}, **extra))
            digests.append(hashlib.sha256(json.dumps([r.status, canon(r.body)], sort_keys=True).encode()).hexdigest())
        result["digests"] = digests

    if mode == "replay":
        # Golden files on the inputs of the relations: each request that the relations sent to the
        # repaired server is sent again, and the full answer is compared with the stored one.
        golden = json.load(open(os.path.join(OUT_DIR, "suite_fixed.json")))["relation_request_digests"]
        differ = 0
        for url in sorted(golden):
            r = flask_client.get(url)
            try:
                body = r.get_json()
            except Exception:
                body = None
            d = hashlib.sha256(json.dumps([r.status_code, canon(body)], sort_keys=True).encode()).hexdigest()
            differ += d != golden[url]
        result.update(requests=len(golden), differ=differ)

    if mode == "events":
        rng = random.Random(SEED + 11)
        panel = panel_queries(random.Random(SEED + 7), N_PANEL)[:100]
        golden = [answers_of(op, s, texts, **extra) for op, s, texts, extra in panel]
        windows = sorted(stage.genes)

        def snapshot(subject, **extra):
            snap = set()
            for w in windows:
                text = stage.genes[w]["GRCh38"]
                snap |= set(ids("variants", subject, text, **extra) or [])
                if not extra:
                    snap |= set(ids("sv_intersect", subject, text) or [])
            return snap

        def listed_tests(subject):
            r = c.get("metadata", {"subject": subject})
            out_ = set()
            if r.status == 200 and isinstance(r.body, dict):
                for p in r.body.get("parameter", []):
                    for part in p.get("part", []):
                        if part["name"] == "testID":
                            out_.add(part["valueString"])
            return out_

        steps = []
        counts = {}

        def verdict(rel, ok, detail=None):
            key = "pass" if ok else "fail"
            counts.setdefault(rel, {"pass": 0, "fail": 0})[key] += 1
            if not ok:
                steps[-1].setdefault("failures", []).append({"relation": rel, "detail": detail})

        before = {p: snapshot(p) for p in world.patients}
        before_tests = {p: listed_tests(p) for p in world.patients}
        for i in range(N_EVENTS):
            control_pool = list(world.patients)
            ev = world.event(db)
            steps.append({"step": i + 1, "event": ev["event"], "test": ev["test"], "patient": ev["patient"],
                          "added": len(ev["added"]), "removed": len(ev["removed"])})
            p = ev["patient"]
            added = {"dv-" + x for x in ev["added"]}
            removed = {"dv-" + x for x in ev["removed"]}
            after = snapshot(p)
            old = before.get(p, set())
            # E1 isolation: no other patient changes.
            others = [q for q in control_pool if q != p]
            changed = [q for q in rng.sample(others, min(5, len(others))) if snapshot(q) != before[q]]
            verdict("E1-other-patients-unchanged", not changed, changed)
            # E2 delta: the answer changes by exactly the event.
            verdict("E2-answer-delta", after == (old - removed) | added,
                    {"unexpected_new": len(after - old - added), "not_removed": len(after & removed),
                     "added_missing": len(added - after), "lost": len((old - removed) - after)})
            # E3 the other tests of the patient keep their answers.
            other_tests = sorted(t for t, d in world.tests.items() if d["patientID"] == p and t != ev["test"]
                                 and world.state[t] != "withdrawn")
            if other_tests:
                t = rng.choice(other_tests)
                want = {"dv-" + v["_id"] for v in world.variants.values() if v["testID"] == t and "SVTYPE" not in v}
                verdict("E3-other-test-unchanged", snapshot(p, testIdentifiers=t) == want)
            # E4 the metadata operation lists the test if and only if it is not withdrawn.
            now_listed = listed_tests(p)
            should = world.state[ev["test"]] != "withdrawn"
            verdict("E4-metadata-follows-state", (ev["test"] in now_listed) == should and
                    now_listed - {ev["test"]} == before_tests.get(p, set()) - {ev["test"]},
                    {"listed": ev["test"] in now_listed, "state": world.state[ev["test"]]})
            # E5 a withdrawn test gives no variants.
            if ev["event"] == "withdraw":
                verdict("E5-withdrawn-test-empty", not snapshot(p, testIdentifiers=ev["test"]))
            before[p] = after
            before_tests[p] = now_listed
            # Golden files made before the first event: how many panel answers differ now?
            now = [answers_of(op, s, texts, **extra) for op, s, texts, extra in panel]
            steps[-1]["golden_mismatch"] = sum(1 for a_, b_ in zip(golden, now) if a_ != b_)
            # The known-answer check stays valid because the generator knows the new data.
            bad = 0
            for (op, s, texts, extra), got in zip(panel, now):
                bad += got != expected_of(op, s, texts, extra)
            steps[-1]["known_answer_wrong"] = bad
        # Relations after the whole sequence, on the changed data.
        for s in world.patients[:10]:
            stage.load_tests(s)
            w = stage.rng.choice(windows)
            stage.run_case(s, w)
        summary = {}
        for (rel, v), n in sorted(stage.log.counts.items()):
            summary.setdefault(rel, {})[v] = n
        result.update(steps=steps, evolution=counts, relations_after=summary, panel_size=len(panel))

    json.dump(result, open(out, "w"), indent=1)


if __name__ == "__main__":
    if sys.argv[1] == "_child":
        run_child(sys.argv[2], sys.argv[3], sys.argv[4])
    else:
        os.makedirs(OUT_DIR, exist_ok=True)
        mode, names = sys.argv[1], sys.argv[2:]
        for n in names:
            res = child(n, mode)
            if mode == "suite":
                fails = {k: v.get("fail", 0) for k, v in res["relations"].items() if v.get("fail")}
                print(n, "relations failed:", fails, "| known-answer wrong:", len(res["known_answer_wrong"]),
                      "of", res["known_answer_checked"], flush=True)
            elif mode == "replay":
                print(n, "golden answers that differ:", res["differ"], "of", res["requests"], flush=True)
            elif mode == "panel":
                print(n, "panel answers:", len(res["digests"]), flush=True)
            else:
                print(n, res["evolution"], "golden mismatch at end:", res["steps"][-1]["golden_mismatch"],
                      "of", res["panel_size"], flush=True)
