"""Stage 2: metamorphic relations on the phenotype, structural-variant, haplotype,
and population operations.

Run after stage 1: .venv/bin/python -m mr.run_other
"""
import json
import random

from .core import Client, Log, range_answers, resource_ids
from .run_variants import Stage as VariantStage, SUBJECTS, fmt, parse_range, SEED

PHENO_CASES = 12
POP_CASES = 16
SV_SEEDS = [
    ("ABC789", "NC_000002.12:179400709-179483218"),
    ("ABC789", "NC_000022.10:42522500-42526812"),
    ("ABC123", "NC_000002.12:179400709-179483218"),
    ("ABC456", "NC_000022.10:42522500-42526812"),
    ("HCC1143", "NC_000007.14:116672195-116798386"),
    ("HCC1143", "NC_000007.14:55019016-55211628"),
    ("HCC1143", "NC_000017.11:43044294-43125364"),
    ("HCC1143", "NC_000013.11:32315507-32400268"),
    ("NA18870", "NC_000007.14:55019016-55211628"),
]
HAPLO_SUBJECTS = ["NB6TK328", "NB6TK329", "XYZ123", "XYZ234", "XYZ345", "HG00403", "NA19240", "L2345"]
HAPLO_GENES = ["CYP2C19", "CYP2D6", "CYP2C9", "HLA-A", "HLA-B", "TPMT", "CYP3A5", "SLCO1B1"]
GROUPS = ["germline-whole-exome-sequencing", "pharmacogenomic-testing"]


class Stage(VariantStage):
    def __init__(self):
        self.c = Client("results/mr/cache.jsonl")
        self.log = Log("results/mr/verdicts_other.jsonl")
        open(self.log.path, "w").close()
        self.rng = random.Random(SEED + 1)
        self.lift, self.genes, self.tests = {}, {}, {}
        self.refseq = {"GRCh37": {}, "GRCh38": {}}
        self.build_of = {}

    def ids(self, op, subject, rng_text, names):
        r = self.c.get(op, {"subject": subject, "ranges": rng_text})
        if not r.ok:
            return r, None
        return r, {i for n, i in resource_ids(r.body) if n in names}

    # ---- phenotype operations ---------------------------------------------
    def phenotype(self):
        picked = []
        order = [(s, g) for s in SUBJECTS for g in sorted(self.genes)]
        self.rng.shuffle(order)
        for s, g in order:
            if len(picked) >= PHENO_CASES:
                break
            url = self.c.url_of("variants", {"subject": s, "ranges": self.genes[g]["GRCh37"], "includeVariants": "true"})
            if url not in self.c.cache:
                continue           # only cases that stage 1 asked
            r, full = self.vset(s, self.genes[g]["GRCh37"])
            if full:
                picked.append((s, g, full))
        for s, g, full in picked:
            r37, r38 = self.genes[g]["GRCh37"], self.genes[g]["GRCh38"]
            acc, low, high = parse_range(r37)
            mid = (low + high) // 2
            for op, name in (("dx", "implication"), ("molcon", "consequence"), ("tx", "implication")):
                case = {"subject": s, "gene": g, "op": op, "range": r37}
                ra, a = self.ids(op, s, r37, {name})
                rb, b = self.ids(op, s, fmt(acc, low, mid), {name})
                rc, c = self.ids(op, s, fmt(acc, mid, high), {name})
                rd, d = self.ids(op, s, r38, {name})
                self.check_sets("MR15-phenotype-partition", case, [(ra, a), (rb, b), (rc, c)],
                                lambda a, b, c: None if a == (b | c) else
                                {"n_full": len(a), "n_parts": len(b | c), "missing": len(a - (b | c)), "extra": len((b | c) - a)})
                self.check_sets("MR16-phenotype-build", dict(case, other=r38), [(ra, a), (rd, d)],
                                lambda a, d: None if a == d else
                                {"n_GRCh37_query": len(a), "n_GRCh38_query": len(d), "only_37": len(a - d), "only_38": len(d - a)})
                # MR17 each returned variant is a variant of the range answer.
                rv, v = self.ids(op, s, r37, {"variant"})
                self.check_sets("MR17-phenotype-variants-in-range", case, [(rv, v)],
                                lambda v: None if v <= set(full) else {"not_in_range_answer": len(v - set(full)), "n": len(v)})

    # ---- structural variants ----------------------------------------------
    def sv(self, op, subject, rng_text):
        r = self.c.get(op, {"subject": subject, "ranges": rng_text, "includeVariants": "true"})
        if not r.ok:
            return r, None
        ans = range_answers(r.body)
        item = ans.get(rng_text) or (next(iter(ans.values())) if ans else None)
        return r, (set(item["variants"]) if item else set())

    def structural(self):
        for s, text in SV_SEEDS:
            self.sv_case(s, text)

    def sv_case(self, s, text):
        if True:
            acc, low, high = parse_range(text)
            if acc not in self.build_of:
                self.build_of[acc] = "GRCh38" if acc.split(".")[1] in ("11", "12", "14") and acc not in self.refseq["GRCh37"].values() else "GRCh37"
            case = {"subject": s, "range": text}
            ri, inter = self.sv("sv_intersect", s, text)
            rs, subs = self.sv("sv_subsume", s, text)
            self.check_sets("MR18-subsuming-in-intersecting", case, [(ri, inter), (rs, subs)],
                            lambda i, u: None if u <= i else {"subsuming_not_intersecting": len(u - i)})
            q = (high - low) // 4
            inner = fmt(acc, low + q, high - q)
            rii, inner_i = self.sv("sv_intersect", s, inner)
            rsi, inner_s = self.sv("sv_subsume", s, inner)
            self.check_sets("MR19-intersecting-monotone", dict(case, inner=inner), [(ri, inter), (rii, inner_i)],
                            lambda i, j: None if j <= i else {"extra_in_inner": len(j - i)})
            self.check_sets("MR20-subsuming-antitone", dict(case, inner=inner), [(rs, subs), (rsi, inner_s)],
                            lambda u, w: None if u <= w else {"lost_in_inner": len(u - w)})
            mid = (low + high) // 2
            ra, a = self.sv("sv_intersect", s, fmt(acc, low, mid))
            rb, b = self.sv("sv_intersect", s, fmt(acc, mid, high))
            self.check_sets("MR21-intersecting-partition", dict(case, cut=mid), [(ri, inter), (ra, a), (rb, b)],
                            lambda i, a, b: None if i == (a | b) else {"missing": len(i - (a | b)), "extra": len((a | b) - i)})
            rv, simple = self.vset(s, text)
            self.check_sets("MR22-simple-and-structural-disjoint", case, [(ri, inter), (rv, simple)],
                            lambda i, v: None if not (i & set(v)) else {"in_both": len(i & set(v))})
            chrom = acc.split(".")[0]
            other_acc = None
            for build in ("GRCh37", "GRCh38"):
                cand = self.refseq[build].get(chrom)
                if cand and cand != acc:
                    other_acc = cand
            if other_acc and acc in self.build_of:
                lo2, hi2 = self.lift_pos(acc, low), self.lift_pos(acc, high)
                if lo2 is not None and hi2 is not None and lo2 < hi2:
                    other = fmt(other_acc, lo2, hi2)
                    for op, base_r, base in (("sv_intersect", ri, inter), ("sv_subsume", rs, subs)):
                        ro, o = self.sv(op, s, other)
                        self.check_sets("MR23-structural-build", dict(case, op=op, other=other), [(base_r, base), (ro, o)],
                                        lambda x, y: None if x == y else {"only_first": len(x - y), "only_other": len(y - x)})

    # ---- haplotypes ---------------------------------------------------------
    @staticmethod
    def genotypes(body):
        out = {}
        for n, rid in resource_ids(body):
            pass
        for p in body.get("parameter", []):
            for part in p.get("part", []):
                res = part.get("resource")
                if part["name"] in ("genotype", "haplotype") and res:
                    code = res.get("valueCodeableConcept", {}).get("coding", [{}])[0].get("code")
                    hgnc = None
                    for comp in res.get("component", []):
                        for cd in comp.get("valueCodeableConcept", {}).get("coding", []):
                            if cd.get("code", "").startswith("HGNC:"):
                                hgnc = cd["code"]
                    out[res["id"]] = {"kind": part["name"], "code": code, "hgnc": hgnc}
        return out

    def haplotypes(self):
        for s in HAPLO_SUBJECTS:
            singles, resps = {}, []
            for g in HAPLO_GENES:
                r = self.c.get("haplotypes", {"subject": s, "genes": g})
                resps.append(r)
                singles[g] = self.genotypes(r.body) if r.ok else None
            found = [g for g in HAPLO_GENES if singles[g]]
            if any(r.no_answer for r in resps):
                self.log.add("MR24-multi-gene", "inconclusive", {"subject": s}, {}, [r.url for r in resps])
                continue
            if len(found) >= 2:
                pair = found[:2]
                rm = self.c.get("haplotypes", {"subject": s, "genes": ",".join(pair)})
                got = self.genotypes(rm.body) if rm.ok else None
                want = set(singles[pair[0]]) | set(singles[pair[1]])
                self.check_sets("MR24-multi-gene", {"subject": s, "genes": pair}, [(rm, got)],
                                lambda g: None if set(g) == want else {"missing": len(want - set(g)), "extra": len(set(g) - want)})
            for g in found:
                for rid, info in sorted(singles[g].items()):
                    case = {"subject": s, "gene": g, "kind": info["kind"], "code": info["code"]}
                    # MR25 the server finds the genotype that it returned.
                    text = info["code"].split("#")[-1] if info["code"] else None
                    if text:
                        rr = self.c.get("specific_haplotypes", {"subject": s, "haplotypes": text})
                        presence = None
                        if rr.ok:
                            for p in rr.body.get("parameter", []):
                                for part in p.get("part", []):
                                    if part["name"] == "presence":
                                        presence = part["valueBoolean"]
                        self.check_sets("MR25-haplotype-round-trip", dict(case, asked=text), [(rr, presence)],
                                        lambda p: None if p is True else {"presence": p})
                    # MR26 a gene symbol and its HGNC code give the same answer.
                    if info["hgnc"]:
                        rh = self.c.get("haplotypes", {"subject": s, "genes": "http://www.genenames.org/geneId|" + info["hgnc"]})
                        got = self.genotypes(rh.body) if rh.ok else None
                        self.check_sets("MR26-gene-symbol-equals-code", dict(case, hgnc=info["hgnc"]), [(rh, got)],
                                        lambda x, want=set(singles[g]): None if set(x) == want else {"n_symbol": len(want), "n_code": len(x)})
                        break

    # ---- population ---------------------------------------------------------
    @staticmethod
    def pop(body):
        num, den, subjects = None, None, []
        for p in body.get("parameter", []):
            for part in p.get("part", []):
                if part["name"] == "numerator":
                    num = part["valueQuantity"]["value"]
                elif part["name"] == "denominator":
                    den = part["valueQuantity"]["value"]
                elif part["name"] == "subject":
                    subjects.append(part["valueString"])
        return {"numerator": num, "denominator": den, "subjects": subjects}

    def specific_presence(self, subject, variant):
        r = self.c.get("specific", {"subject": subject, "variants": variant})
        presence = None
        if r.ok:
            for p in r.body.get("parameter", []):
                for part in p.get("part", []):
                    if part["name"] == "presence":
                        presence = part["valueBoolean"]
        return r, presence

    def population(self):
        pairs = []
        with open("results/mr/verdicts_variants.jsonl") as f:
            for line in f:
                row = json.loads(line)
                if row["relation"] == "MR07-specific-by-spdi" and row["verdict"] == "pass":
                    pairs.append((row["case"]["subject"], row["case"]["variant"]))
        self.rng.shuffle(pairs)
        seen, chosen = set(), []
        for s, v in pairs:
            if v not in seen and len(chosen) < POP_CASES:
                seen.add(v)
                chosen.append((s, v))
        for s, v in chosen:
            case = {"subject": s, "variant": v}
            rl = self.c.get("pop_specific", {"variants": v, "includePatientList": "true"})
            pl = self.pop(rl.body) if rl.ok else None
            self.check_sets("MR27-subject-in-population", case, [(rl, pl)],
                            lambda p: None if s in p["subjects"] else {"subjects": p["subjects"][:20]})
            self.check_sets("MR28-numerator-equals-list", case, [(rl, pl)],
                            lambda p: None if p["numerator"] == len(set(p["subjects"])) else
                            {"numerator": p["numerator"], "list": len(p["subjects"])})
            rn = self.c.get("pop_specific", {"variants": v})
            pn = self.pop(rn.body) if rn.ok else None
            self.check_sets("MR29-list-flag-keeps-counts", case, [(rl, pl), (rn, pn)],
                            lambda p, q: None if (p["numerator"], p["denominator"]) == (q["numerator"], q["denominator"]) else
                            {"with_list": [p["numerator"], p["denominator"]], "without": [q["numerator"], q["denominator"]]})
            if pl:
                others = [x for x in pl["subjects"] if x != s]
                if others:
                    o = self.rng.choice(others)
                    ro, po = self.specific_presence(o, v)
                    self.check_sets("MR30-listed-patient-has-variant", dict(case, other=o), [(ro, po)],
                                    lambda p: None if p is True else {"presence": p})
                outside = [x for x in SUBJECTS if x not in pl["subjects"]]
                if outside:
                    o = self.rng.choice(outside)
                    ro, po = self.specific_presence(o, v)
                    self.check_sets("MR31-unlisted-patient-lacks-variant", dict(case, other=o), [(ro, po)],
                                    lambda p: None if p is False else {"presence": p})
            acc, pos, ref, alt = v.split(":")
            hgvs = f"{acc}:g.{int(pos) + 1}{ref}>{alt}"
            rh = self.c.get("pop_specific", {"variants": hgvs, "includePatientList": "true"})
            ph = self.pop(rh.body) if rh.ok else None
            self.check_sets("MR32-population-hgvs-equals-spdi", dict(case, hgvs=hgvs), [(rl, pl), (rh, ph)],
                            lambda p, q: None if sorted(p["subjects"]) == sorted(q["subjects"]) else
                            {"spdi": p["numerator"], "hgvs": q["numerator"]})
            for grp in GROUPS:
                rg = self.c.get("pop_specific", {"variants": v, "includePatientList": "true", "group": grp})
                pg = self.pop(rg.body) if rg.ok else None
                self.check_sets("MR33-group-restricts", dict(case, group=grp), [(rl, pl), (rg, pg)],
                                lambda p, q: None if set(q["subjects"]) <= set(p["subjects"]) and q["numerator"] <= p["numerator"]
                                and q["denominator"] <= p["denominator"] else
                                {"all": [p["numerator"], p["denominator"]], "group": [q["numerator"], q["denominator"]]})

    def run(self, parts):
        self.load_genes()
        for s in SUBJECTS:
            self.load_tests(s)
        for part in parts:
            getattr(self, part)()
            print("done", part, "sent", self.c.sent, flush=True)
        summary = {}
        for (rel, verdict), n in sorted(self.log.counts.items()):
            summary.setdefault(rel, {})[verdict] = n
        json.dump(summary, open("results/mr/summary_other.json", "w"), indent=1)
        for rel, v in summary.items():
            print(rel, v)


if __name__ == "__main__":
    import sys
    Stage().run(sys.argv[1:] or ["structural", "haplotypes", "population", "phenotype"])
