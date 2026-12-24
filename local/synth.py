"""Synthetic data for a local copy of the reference server.

All patients and variants here are invented. Variant positions are random; REF and ALT
letters are random and do not agree with the human reference genome. The data is fit
only for operations that do not read the reference genome (range and structural queries).

The module also holds the event model (how a stored result changes) and an independent
oracle that computes the expected answer of a range query from the generated data.
"""
import datetime
import os
import random
import uuid

import pymongo
from pyliftover import LiftOver

MONGO_URL = os.environ.get("MONGO_URL", "mongodb://127.0.0.1:27018")

# NCBI RefSeq accessions of the two genome builds (public facts).
CHROMS = {
    "1": (10, 11), "2": (11, 12), "3": (11, 12), "4": (11, 12), "5": (9, 10), "6": (11, 12),
    "7": (13, 14), "8": (10, 11), "9": (11, 12), "10": (10, 11), "11": (9, 10), "12": (11, 12),
    "13": (10, 11), "14": (8, 9), "15": (9, 10), "16": (9, 10), "17": (10, 11), "18": (9, 10),
    "19": (9, 10), "20": (10, 11), "21": (8, 9), "22": (10, 11), "X": (10, 11), "Y": (9, 10),
}
NUM = {**{str(i): i for i in range(1, 23)}, "X": 23, "Y": 24}

# Windows (GRCh38, 0-based) in which variants are generated. Arbitrary places on 6 chromosomes.
WINDOWS = [("19", 11_080_000, 11_140_000), ("17", 43_040_000, 43_130_000), ("13", 32_310_000, 32_405_000),
           ("7", 55_010_000, 55_215_000), ("2", 21_000_000, 21_050_000), ("1", 55_035_000, 55_070_000)]


def acc(chrom, build):
    v37, v38 = CHROMS[chrom]
    return f"NC_{NUM[chrom]:06d}.{v37 if build == 'GRCh37' else v38}"


_LIFT = {}


def lift(chrom, pos, src):
    """Convert one 0-based position to the other build. None when there is no single image."""
    key = ("hg38", "hg19") if src == "GRCh38" else ("hg19", "hg38")
    if key not in _LIFT:
        _LIFT[key] = LiftOver(*key)
    out = _LIFT[key].convert_coordinate("chr" + chrom, pos, "+")
    if not out or len(out) != 1 or out[0][0] != "chr" + chrom:
        return None
    return out[0][1]


def other(build):
    return "GRCh37" if build == "GRCh38" else "GRCh38"


class World:
    """The generator state: what the database must contain."""

    def __init__(self, seed):
        self.rng = random.Random(seed)
        self.patients = []
        self.tests = {}        # testID -> test document
        self.variants = {}     # _id -> variant document
        self.state = {}        # testID -> lifecycle state
        self.n_tests = 0

    # ---- generation ------------------------------------------------------
    def seq(self, n):
        return "".join(self.rng.choice("ACGT") for _ in range(n))

    def make_variant(self, test, sv=False):
        rng = self.rng
        chrom, lo, hi = rng.choice(WINDOWS)
        build = test["genomicBuild"]
        for _ in range(50):
            p38 = rng.randrange(lo, hi)
            kind = rng.choices(["snv", "del", "ins", "mnv"], [70, 12, 10, 8])[0]
            ref_len = {"snv": 1, "del": rng.randint(2, 30), "ins": 1, "mnv": rng.randint(2, 4)}[kind]
            if sv:
                ref_len = 1
            length = rng.randint(500, 40_000) if sv else ref_len
            if build == "GRCh38":
                pos, end = p38, p38 + length
            else:
                pos, end = lift(chrom, p38, "GRCh38"), lift(chrom, p38 + length, "GRCh38")
                if pos is None or end is None or end - pos != length:
                    continue
            # Keep only variants whose two ends convert back without change.
            src = build
            if lift(chrom, pos, src) is None or lift(chrom, end, src) is None:
                continue
            break
        else:
            raise RuntimeError("no position found")
        ref = self.seq(ref_len)
        alt = {"snv": rng.choice([b for b in "ACGT" if b != ref[0]]), "del": ref[0],
               "ins": ref[0] + self.seq(rng.randint(1, 12)), "mnv": self.seq(ref_len)}[kind]
        doc = {"_id": uuid.UUID(int=rng.getrandbits(128)).hex, "patientID": test["patientID"],
               "testDate": test["testDate"], "testID": test["testID"], "specimenID": test["specimenID"],
               "genomicBuild": build, "CHROM": "chr" + chrom, "POS": pos, "REF": ref, "ALT": alt,
               "END": end, "FILTER": "PASS", "GT": rng.choice(["0/1", "1/1"]),
               "allelicFrequency": 0.5, "genomicSourceClass": test["class"]}
        doc["allelicState"] = "heterozygous" if doc["GT"] == "0/1" else "homozygous"
        if sv:
            doc["SVTYPE"] = rng.choice(["DEL", "DUP", "INV"])
            doc["ALT"] = f"<{doc['SVTYPE']}>"
            doc["CN"] = 1
        else:
            doc["SPDI"] = f"{acc(chrom, build)}:{pos}:{ref}:{alt}"
        return doc

    def new_test(self, patient, n_variants=None, n_sv=None):
        rng = self.rng
        self.n_tests += 1
        tid = f"{patient}-T{self.n_tests}"
        date = datetime.datetime(2015, 1, 1) + datetime.timedelta(days=rng.randrange(0, 3650))
        test = {"patientID": patient, "testDate": date, "testID": tid, "specimenID": f"{patient}-Sp{self.n_tests}",
                "genomicBuild": rng.choice(["GRCh37", "GRCh38"]), "class": rng.choice(["germline", "germline", "somatic"]),
                "dnaChangeType": ["SNV", "MNV", "DEL", "INS"]}
        self.tests[tid] = test
        self.state[tid] = "reported"
        n_variants = rng.randint(20, 120) if n_variants is None else n_variants
        n_sv = rng.randint(0, 6) if n_sv is None else n_sv
        docs = [self.make_variant(test) for _ in range(n_variants)] + [self.make_variant(test, sv=True) for _ in range(n_sv)]
        for d in docs:
            self.variants[d["_id"]] = d
        return tid, docs

    def populate(self, n_patients):
        for i in range(n_patients):
            p = f"SYN{i:03d}"
            self.patients.append(p)
            for _ in range(self.rng.randint(1, 3)):
                self.new_test(p)

    # ---- lifecycle events ------------------------------------------------
    # States of one test result: reported -> amended (any number of times) -> withdrawn.
    TRANSITIONS = {"absent": ["report"], "reported": ["amend", "withdraw"], "amended": ["amend", "withdraw"],
                   "withdrawn": []}

    def event(self, db):
        """Apply one random permitted event to the world and to the database. Return its record."""
        rng = self.rng
        kind = rng.choices(["report", "amend", "withdraw", "new_patient"], [35, 35, 20, 10])[0]
        live = [t for t, s in self.state.items() if s in ("reported", "amended")]
        if kind in ("amend", "withdraw") and not live:
            kind = "report"
        if kind == "new_patient":
            p = f"SYN{len(self.patients):03d}"
            self.patients.append(p)
            db.Patients.insert_one({"patientID": p})
            tid, docs = self.new_test(p)
            self._insert_test(db, tid, docs)
            return {"event": "new_patient", "patient": p, "test": tid, "added": [d["_id"] for d in docs], "removed": []}
        if kind == "report":
            p = rng.choice(self.patients)
            tid, docs = self.new_test(p)
            self._insert_test(db, tid, docs)
            return {"event": "report", "patient": p, "test": tid, "added": [d["_id"] for d in docs], "removed": []}
        tid = rng.choice(live)
        test = self.tests[tid]
        mine = [v for v in self.variants.values() if v["testID"] == tid]
        if kind == "withdraw":
            removed = [v["_id"] for v in mine]
            for i in removed:
                del self.variants[i]
            db.Variants.delete_many({"testID": tid})
            db.Tests.delete_one({"testID": tid})
            self.state[tid] = "withdrawn"
            return {"event": "withdraw", "patient": test["patientID"], "test": tid, "added": [], "removed": removed}
        # amend: some variants are retracted and some are added.
        drop = rng.sample(mine, min(len(mine), rng.randint(1, 5)))
        add = [self.make_variant(test) for _ in range(rng.randint(1, 5))]
        for v in drop:
            del self.variants[v["_id"]]
        for v in add:
            self.variants[v["_id"]] = v
        db.Variants.delete_many({"_id": {"$in": [v["_id"] for v in drop]}})
        db.Variants.insert_many([dict(v) for v in add])
        self.state[tid] = "amended"
        return {"event": "amend", "patient": test["patientID"], "test": tid,
                "added": [v["_id"] for v in add], "removed": [v["_id"] for v in drop]}

    def _insert_test(self, db, tid, docs):
        t = dict(self.tests[tid])
        t.pop("class")
        db.Tests.insert_one(t)
        if docs:
            db.Variants.insert_many([dict(d) for d in docs])

    # ---- database --------------------------------------------------------
    def load(self):
        client = pymongo.MongoClient(MONGO_URL)
        client.drop_database("FHIRGenomicsData")
        client.drop_database("UtilitiesData")
        util = client.UtilitiesData
        util.Chromosomes.insert_many([{"chr": "chr" + c, "build37RefSeq": acc(c, "GRCh37"),
                                       "build38RefSeq": acc(c, "GRCh38")} for c in CHROMS])
        db = client.FHIRGenomicsData
        db.Patients.insert_many([{"patientID": p} for p in self.patients])
        tests = []
        for t in self.tests.values():
            t = dict(t)
            t.pop("class")
            tests.append(t)
        db.Tests.insert_many(tests)
        db.Variants.insert_many([dict(v) for v in self.variants.values()])
        db.Variants.create_index([("patientID", 1), ("CHROM", 1), ("POS", 1)])
        return db

    # ---- oracle ----------------------------------------------------------
    def expected(self, subject, accession, low, high, structural=False, tests=None, source_class=None, subsume=False,
                 date=None):
        """Ids of the variants of `subject` that overlap the half-open range [low, high) of `accession`.

        A variant stored in the other build is first converted to the build of the query,
        one variant at a time. The server converts the range instead; the two ways agree
        when the conversion keeps order and distance near the range ends."""
        chrom = next(c for c in CHROMS if acc(c, "GRCh37") == accession or acc(c, "GRCh38") == accession)
        build = "GRCh37" if acc(chrom, "GRCh37") == accession else "GRCh38"
        out = set()
        for v in self.variants.values():
            if v["patientID"] != subject or v["CHROM"] != "chr" + chrom or ("SVTYPE" in v) != structural:
                continue
            if tests is not None and v["testID"] not in tests:
                continue
            if source_class is not None and v["genomicSourceClass"] != source_class:
                continue
            if date is not None:
                limit = datetime.datetime.strptime(date[2:], "%Y-%m-%d")
                keep = {"ge": v["testDate"] >= limit, "lt": v["testDate"] < limit}[date[:2]]
                if not keep:
                    continue
            start = v["POS"]
            end = v["END"] if structural else v["POS"] + len(v["REF"])
            if v["genomicBuild"] != build:
                start, end = lift(chrom, start, v["genomicBuild"]), lift(chrom, end, v["genomicBuild"])
                if start is None or end is None:
                    continue
            hit = (start <= low and end >= high) if subsume else (start < high and end > low)
            if hit:
                out.add("dv-" + v["_id"])
        return out


def regions():
    """The generation windows as query ranges in both builds."""
    out = {}
    for chrom, lo, hi in WINDOWS:
        lo37, hi37 = lift(chrom, lo, "GRCh38"), lift(chrom, hi, "GRCh38")
        out[f"W{chrom}"] = {"GRCh38": f"{acc(chrom, 'GRCh38')}:{lo}-{hi}",
                            "GRCh37": f"{acc(chrom, 'GRCh37')}:{lo37}-{hi37}"}
    return out
