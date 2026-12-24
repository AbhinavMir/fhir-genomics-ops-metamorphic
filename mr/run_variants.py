"""Stage 1: metamorphic relations on $find-subject-variants and
$find-subject-specific-variants.

Run: .venv/bin/python -m mr.run_variants
All answers go to results/mr/cache.jsonl. A second run reads the cache.
"""
import json
import random
import sys

from pyliftover import LiftOver

from .core import Client, Log, range_answers

SEED = 20261116
SUBJECTS = ["HG00403", "HG00406", "HG02657", "NA18498", "NA18499", "NA18870", "NA18871",
            "NA19190", "NA19210", "NA19238", "NA19239", "NA19240", "huC30902", "CA12345",
            "HCC1143", "NB6TK329", "L2345"]
GENES = ["LDLR", "BRCA1", "BRCA2", "APOB", "TP53", "MLH1", "MSH2", "PCSK9", "RYR1", "CYP2C19",
         "EGFR", "KRAS", "APC", "MYH7", "SCN5A", "CFTR", "LMNA", "PTEN", "RB1", "MET"]
N_CASES = int(sys.argv[1]) if len(sys.argv) > 1 and sys.argv[1].isdigit() else 40
BASES = "ACGT"


def parse_range(text):
    ref_seq, span = text.split(":")
    low, high = span.split("-")
    return ref_seq, int(low), int(high)


def fmt(ref_seq, low, high):
    return f"{ref_seq}:{low}-{high}"


class Stage:
    NAME_RELATIONS = True   # MR07 to MR09 need the NCBI service behind the server

    def __init__(self):
        self.c = Client("results/mr/cache.jsonl")
        self.log = Log("results/mr/verdicts_variants.jsonl")
        open(self.log.path, "w").close()
        self.rng = random.Random(SEED)
        self.lift = {}
        self.genes = {}
        self.refseq = {"GRCh37": {}, "GRCh38": {}}   # chromosome number -> accession
        self.build_of = {}
        self.tests = {}

    # ---- setup -----------------------------------------------------------
    def load_genes(self):
        for g in GENES:
            r = self.c.get("feature", {"gene": g})
            if not r.ok or not r.body:
                continue
            row = r.body[0]
            b37, b38 = row.get("build37Coordinates"), row.get("build38Coordinates")
            if not b37 or not b38:
                continue
            self.genes[g] = {"GRCh37": b37, "GRCh38": b38}
            for build, text in (("GRCh37", b37), ("GRCh38", b38)):
                acc = parse_range(text)[0]
                chrom = acc.split(".")[0]
                self.refseq[build][chrom] = acc
                self.build_of[acc] = build

    def load_tests(self, subject):
        r = self.c.get("metadata", {"subject": subject})
        tests = []
        if r.ok:
            for p in r.body.get("parameter", []):
                t = {}
                for part in p["part"]:
                    if part["name"] in ("testID", "testDate"):
                        t[part["name"]] = part.get("valueString")
                tests.append(t)
        self.tests[subject] = tests

    def other(self, acc):
        build = self.build_of[acc]
        other_build = "GRCh38" if build == "GRCh37" else "GRCh37"
        return self.refseq[other_build].get(acc.split(".")[0]), other_build

    def lift_pos(self, acc, pos):
        """Our own conversion of one 0-based position to the other build."""
        build = self.build_of[acc]
        key = ("hg19", "hg38") if build == "GRCh37" else ("hg38", "hg19")
        if key not in self.lift:
            self.lift[key] = LiftOver(*key)
        chrom = "chr" + str(int(acc.split(".")[0].split("_")[1]))
        chrom = {"chr23": "chrX", "chr24": "chrY"}.get(chrom, chrom)
        out = self.lift[key].convert_coordinate(chrom, pos, "+")
        if not out or len(out) != 1 or out[0][0] != chrom:
            return None
        return out[0][1]

    # ---- query helpers ---------------------------------------------------
    def variants(self, subject, ranges, include=True, fresh=False, **extra):
        params = {"subject": subject, "ranges": ",".join(ranges)}
        if include:
            params["includeVariants"] = "true"
        params.update(extra)
        return self.c.get("variants", params, fresh=fresh)

    def vset(self, subject, rng_text, **extra):
        r = self.variants(subject, [rng_text], **extra)
        if not r.ok:
            return r, None
        ans = range_answers(r.body)
        item = ans.get(rng_text.strip())
        if item is None and len(ans) == 1:
            item = next(iter(ans.values()))
        return r, (item["variants"] if item else {})

    def check_sets(self, relation, case, pairs, test):
        """pairs: list of (Resp, set-or-None). test: function of the sets -> detail or None."""
        urls = [r.url for r, _ in pairs]
        statuses = [r.status for r, _ in pairs]
        if any(r.no_answer for r, _ in pairs):
            self.log.add(relation, "inconclusive", case, {"statuses": statuses}, urls)
            return
        if any(s != 200 for s in statuses):
            self.log.add(relation, "fail", case, {"kind": "status", "statuses": statuses,
                                                  "bodies": [r.body for r, _ in pairs if r.status != 200]}, urls)
            return
        detail = test(*[s for _, s in pairs])
        self.log.add(relation, "fail" if detail else "pass", case, detail, urls)

    @staticmethod
    def describe(variants, ids):
        return sorted((variants[i]["spdi"] or i) for i in ids)

    # ---- relations -------------------------------------------------------
    def overlap_check(self, case, text, resp, got):
        q_acc, q_low, q_high = parse_range(text)

        def t_overlap(got):
            outside, far = [], 0
            for v in got.values():
                if v["start"] is None or not v["spdi"] or v["ref_seq"] not in self.build_of:
                    continue
                length = max(1, len(v["spdi"].split(":")[2]))
                a = v["start"] if v["ref_seq"] == q_acc else self.lift_pos(v["ref_seq"], v["start"])
                if a is None:
                    continue
                if not (a < q_high and a + length > q_low):
                    outside.append(v["spdi"])
                    far = max(far, q_low - a if a < q_low else a - q_high)
            if outside:
                return {"n_outside": len(outside), "n_returned": len(got), "max_distance": far, "outside": sorted(outside)[:20]}
        self.check_sets("MR35-returned-variant-overlaps", dict(case, range=text, n=len(got) if got is not None else None),
                        [(resp, got)], t_overlap)

    def run_case(self, subject, gene):
        case = {"subject": subject, "gene": gene}
        rng = self.rng
        home37, home38 = self.genes[gene]["GRCh37"], self.genes[gene]["GRCh38"]
        r37, s37 = self.vset(subject, home37)
        r38, s38 = self.vset(subject, home38)

        # MR3 build equivalence: the same gene in GRCh37 and GRCh38 coordinates.
        def t_build(a, b):
            if set(a) != set(b):
                return {"only_GRCh37_query": self.describe(a, set(a) - set(b)),
                        "only_GRCh38_query": self.describe(b, set(b) - set(a))}
        self.check_sets("MR03-build-equivalence", case, [(r37, s37), (r38, s38)], t_build)

        # MR35 each returned variant, converted to the build of the query, overlaps the range.
        for text, resp, got in ((home37, r37, s37), (home38, r38, s38)):
            self.overlap_check(dict(case, kind="gene"), text, resp, got)

        if s37 is None and s38 is None:
            return
        # Work in the build of the stored data when there are variants.
        full_text, full_resp, full = home37, r37, s37
        if s37 is None or (s38 and not s37):
            full_text, full_resp, full = home38, r38, s38
        if full:
            stored = {v["ref_seq"] for v in full.values() if v["ref_seq"]}
            if len(stored) == 1 and next(iter(stored)) in self.build_of:
                acc_stored = next(iter(stored))
                if self.build_of[acc_stored] == "GRCh38":
                    full_text, full_resp, full = home38, r38, s38
                else:
                    full_text, full_resp, full = home37, r37, s37
        if full is None:
            return
        acc, low, high = parse_range(full_text)
        case = dict(case, range=full_text, n=len(full))
        own = [v for v in full.values() if v["ref_seq"] == acc and v["start"] is not None and v["spdi"]]

        # MR1 partition: R = R1 + R2 at a random point and at a variant start.
        cuts = [("random", rng.randrange(low + 1, high))]
        if own:
            cuts.append(("variant-start", rng.choice(own)["start"]))
            cuts.append(("variant-start+1", rng.choice(own)["start"] + 1))
        for kind, m in cuts:
            if not low < m < high:
                continue
            ra, a = self.vset(subject, fmt(acc, low, m))
            rb, b = self.vset(subject, fmt(acc, m, high))

            def t_part(f, a, b):
                union = set(a) | set(b)
                if union != set(f):
                    both = dict(a, **b)
                    return {"missing_from_parts": self.describe(f, set(f) - union),
                            "extra_in_parts": self.describe(both, union - set(f))}
            self.check_sets("MR01-partition", dict(case, cut=m, cut_kind=kind),
                            [(full_resp, full), (ra, a), (rb, b)], t_part)

        # MR2 sub-range: answers are monotone, and no variant inside the sub-range is lost.
        a0 = rng.randrange(low, high - 1)
        b0 = rng.randrange(a0 + 1, high)
        rs, sub = self.vset(subject, fmt(acc, a0, b0))

        def t_sub(f, s):
            extra = set(s) - set(f)
            lost = {v["id"] for v in own if a0 <= v["start"] < b0} - set(s)
            if extra or lost:
                return {"extra_in_subrange": self.describe(s, extra),
                        "lost_in_subrange": self.describe(f, lost)}
        self.check_sets("MR02-subrange", dict(case, sub=fmt(acc, a0, b0)), [(full_resp, full), (rs, sub)], t_sub)
        self.overlap_check(dict(subject=subject, gene=gene, kind="sub-range"), fmt(acc, a0, b0), rs, sub)
        # The same sub-range numbers on the other build's reference sequence (a different place).
        o_acc, _ = self.other(acc)
        if o_acc:
            ro, osub = self.vset(subject, fmt(o_acc, a0, b0))
            self.overlap_check(dict(subject=subject, gene=gene, kind="sub-range-other-accession"), fmt(o_acc, a0, b0), ro, osub)

        # MR4 several ranges in one request = the single requests; order does not matter.
        mid = (low + high) // 2
        ra, a = self.vset(subject, fmt(acc, low, mid))
        rb, b = self.vset(subject, fmt(acc, mid, high))
        for order in ([fmt(acc, low, mid), fmt(acc, mid, high)], [fmt(acc, mid, high), fmt(acc, low, mid)]):
            rm = self.variants(subject, order)
            ans = range_answers(rm.body) if rm.ok else None

            def t_multi(a, b, ans):
                got_a = ans.get(fmt(acc, low, mid))
                got_b = ans.get(fmt(acc, mid, high))
                if got_a is None or got_b is None:
                    return {"range_items": sorted(ans)}
                if set(got_a["variants"]) != set(a) or set(got_b["variants"]) != set(b):
                    return {"first_differs": set(got_a["variants"]) != set(a),
                            "second_differs": set(got_b["variants"]) != set(b)}
            self.check_sets("MR04-multi-range", dict(case, order=order), [(ra, a), (rb, b), (rm, ans)], t_multi)

        # MR5 the presence flag agrees with the variant list.
        rp = self.variants(subject, [full_text], include=False)
        ans = range_answers(rp.body) if rp.ok else None

        def t_flag(f, ans):
            item = ans.get(full_text) or (next(iter(ans.values())) if ans else None)
            presence = item["presence"] if item else None
            if presence != bool(f):
                return {"presence": presence, "n_variants": len(f)}
        self.check_sets("MR05-presence-flag", case, [(full_resp, full), (rp, ans)], t_flag)

        # MR6 filters split the answer.
        tests = self.tests.get(subject, [])
        ids = [t["testID"] for t in tests if t.get("testID")]
        if ids:
            parts = [self.vset(subject, full_text, testIdentifiers=i) for i in ids]

            def t_tests(f, *subs):
                union = set().union(*[set(s) for s in subs])
                if union != set(f):
                    return {"missing": self.describe(f, set(f) - union), "extra": len(union - set(f))}
            self.check_sets("MR06a-test-id-union", dict(case, tests=ids), [(full_resp, full)] + parts, t_tests)
        rg, germ = self.vset(subject, full_text, genomicSourceClass="germline")
        rso, som = self.vset(subject, full_text, genomicSourceClass="somatic")

        def t_class(f, g, s):
            extra = (set(g) | set(s)) - set(f)
            both = set(g) & set(s)
            if extra or both:
                return {"extra": len(extra), "in_both_classes": len(both)}
        self.check_sets("MR06b-source-class", case, [(full_resp, full), (rg, germ), (rso, som)], t_class)
        dates = sorted({t["testDate"][:10] for t in tests if t.get("testDate")})
        if dates:
            d = rng.choice(dates)
            rge, ge = self.vset(subject, full_text, testDateRange="ge" + d)
            rlt, lt = self.vset(subject, full_text, testDateRange="lt" + d)

            def t_date(f, ge, lt):
                union = set(ge) | set(lt)
                if union != set(f) or set(ge) & set(lt):
                    return {"missing": self.describe(f, set(f) - union), "extra": len(union - set(f)),
                            "in_both": len(set(ge) & set(lt))}
            self.check_sets("MR06c-date-split", dict(case, date=d), [(full_resp, full), (rge, ge), (rlt, lt)], t_date)

        # MR13 format: spaces around the range do not change the answer.
        rsp, spaced = self.vset(subject, " " + full_text + " ")
        self.check_sets("MR13a-whitespace", case, [(full_resp, full), (rsp, spaced)],
                        lambda f, s: None if set(f) == set(s) else {"differs": True})
        # The API pattern permits a lower-case accession prefix.
        rlc, lower = self.vset(subject, full_text.replace("NC_", "nc_"))
        self.check_sets("MR13b-lowercase-accession", case, [(full_resp, full), (rlc, lower)],
                        lambda f, s: None if set(f) == set(s) else {"differs": True})

        # MR14 the same request gives the same answer.
        rr = self.variants(subject, [full_text], fresh=True)
        again = range_answers(rr.body) if rr.ok else None
        self.check_sets("MR14-repeat", case, [(full_resp, full), (rr, again)],
                        lambda f, ans: None if ans and set(next(iter(ans.values()))["variants"]) == set(f) else {"differs": True})

        # MR34 a variant whose SPDI name removes or replaces k >= 2 bases at p is found at the last base p+k-1.
        # Insertions are excluded: the guide states that an insertion before a range does not overlap it.
        rng34 = random.Random(f"{SEED}-34-{subject}-{gene}")
        long_ones = [v for v in own if len(v["spdi"].split(":")) == 4 and len(v["spdi"].split(":")[2]) >= 2]
        for v in rng34.sample(long_ones, min(2, len(long_ones))):
            _, p34, ref34, alt34 = v["spdi"].split(":")
            p34, k = int(p34), len(ref34)
            kind = "insertion" if len(alt34) > k else ("deletion" if len(alt34) < k else "replacement")
            if kind == "insertion":
                continue
            r1, s1 = self.vset(subject, fmt(acc, p34 + k - 1, p34 + k))
            self.check_sets("MR34-span", dict(case, variant=v["spdi"], kind=kind, reported_start=v["start"]), [(r1, s1)],
                            lambda s: None if v["id"] in s else {"found_at_last_base": False})

        # Relations on single variants.
        snvs = [v for v in own if len(v["spdi"].split(":")) == 4
                and len(v["spdi"].split(":")[2]) == 1 and len(v["spdi"].split(":")[3]) == 1]
        for v in rng.sample(snvs, min(2, len(snvs))):
            _, pos, ref, alt = v["spdi"].split(":")
            pos = int(pos)
            vcase = dict(case, variant=v["spdi"])

            # MR10 a one-base range at the variant contains it; the neighbours do not.
            pattern = {}
            resps = []
            for name, (a1, b1) in {"at": (pos, pos + 1), "before": (pos - 1, pos), "after": (pos + 1, pos + 2)}.items():
                r1, s1 = self.vset(subject, fmt(acc, a1, b1))
                resps.append((r1, s1))
                pattern[name] = None if s1 is None else (v["id"] in s1)
            self.check_sets("MR10-point-range", vcase, resps,
                            lambda *_: None if pattern == {"at": True, "before": False, "after": False} else {"pattern": pattern})

            # MR11 and MR12 use our own position conversion.
            other_acc, _ = self.other(acc)
            lifted = self.lift_pos(acc, pos)
            if other_acc and lifted is not None:
                r1, s1 = self.vset(subject, fmt(other_acc, lifted, lifted + 1))
                self.check_sets("MR11-point-other-build", dict(vcase, other=fmt(other_acc, lifted, lifted + 1)),
                                [(r1, s1)], lambda s: None if v["id"] in s else {"variant_missing": True})
                if lifted != pos:
                    # The stored position number, read as a position of the other build, is a different place.
                    r2, s2 = self.vset(subject, fmt(other_acc, pos, pos + 1))
                    self.check_sets("MR12-wrong-build-number", dict(vcase, query=fmt(other_acc, pos, pos + 1), shift=lifted - pos),
                                    [(r2, s2)], lambda s: {"variant_returned": True} if v["id"] in s else None)

            if not self.NAME_RELATIONS:
                continue

            # MR7 a variant found by range is found by name.
            def presence_of(resp):
                if not resp.ok:
                    return None
                for p in resp.body.get("parameter", []):
                    for part in p.get("part", []):
                        if part["name"] == "presence":
                            return part["valueBoolean"]
                return None
            rs1 = self.c.get("specific", {"subject": subject, "variants": v["spdi"]})
            self.check_sets("MR07-specific-by-spdi", vcase, [(rs1, presence_of(rs1))],
                            lambda p: None if p is True else {"presence": p})
            # MR8 the HGVS name of the same variant gives the same answer.
            hgvs = f"{acc}:g.{pos + 1}{ref}>{alt}"
            rs2 = self.c.get("specific", {"subject": subject, "variants": hgvs})
            self.check_sets("MR08-hgvs-equals-spdi", dict(vcase, hgvs=hgvs), [(rs1, presence_of(rs1)), (rs2, presence_of(rs2))],
                            lambda p, q: None if p == q else {"spdi": p, "hgvs": q})
            # MR9 a different allele at the same place is absent, unless the range answer has it.
            others = [b for b in BASES if b not in (ref, alt)]
            alt2 = rng.choice(others)
            changed = f"{acc}:{pos}:{ref}:{alt2}"
            if changed not in {x["spdi"] for x in full.values()}:
                rs3 = self.c.get("specific", {"subject": subject, "variants": changed})
                self.check_sets("MR09-changed-allele-absent", dict(vcase, changed=changed), [(rs3, presence_of(rs3))],
                                lambda p: None if p is False else {"presence": p})

    def run(self):
        self.load_genes()
        print("genes:", len(self.genes), flush=True)
        for s in SUBJECTS:
            self.load_tests(s)
        # Random order: each prefix of the case list is a random sample of subject and gene pairs.
        cases = [(s, g) for s in SUBJECTS for g in sorted(self.genes)]
        random.Random(SEED).shuffle(cases)
        cases = cases[:N_CASES]
        for i, (s, g) in enumerate(cases):
            self.rng = random.Random(f"{SEED}-{s}-{g}")
            self.run_case(s, g)
            print(i + 1, len(cases), s, g, "sent", self.c.sent, flush=True)
        summary = {}
        for (rel, verdict), n in sorted(self.log.counts.items()):
            summary.setdefault(rel, {})[verdict] = n
        json.dump(summary, open("results/mr/summary_variants.json", "w"), indent=1)
        for rel, v in summary.items():
            print(rel, v)


if __name__ == "__main__":
    Stage().run()
