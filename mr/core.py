"""Shared parts of the metamorphic test harness: HTTP client with a disk cache,
answer parsers, and the verdict log."""
import json
import os
import time
import urllib.parse

import requests

BASE_URL = os.environ.get("FHIRGEN_BASE_URL", "https://fhir-gen-ops.herokuapp.com").rstrip("/")
DELAY_S = float(os.environ.get("FHIRGEN_DELAY_S", "0.3"))
TIMEOUT_S = float(os.environ.get("FHIRGEN_TIMEOUT_S", "45"))

SUBJ_GENO = "/subject-operations/genotype-operations/"
SUBJ_PHENO = "/subject-operations/phenotype-operations/"
POP_GENO = "/population-operations/genotype-operations/"
OPS = {
    "variants": SUBJ_GENO + "$find-subject-variants",
    "specific": SUBJ_GENO + "$find-subject-specific-variants",
    "sv_intersect": SUBJ_GENO + "$find-subject-structural-intersecting-variants",
    "sv_subsume": SUBJ_GENO + "$find-subject-structural-subsuming-variants",
    "haplotypes": SUBJ_GENO + "$find-subject-haplotypes",
    "specific_haplotypes": SUBJ_GENO + "$find-subject-specific-haplotypes",
    "dx": SUBJ_PHENO + "$find-subject-dx-implications",
    "tx": SUBJ_PHENO + "$find-subject-tx-implications",
    "molcon": SUBJ_PHENO + "$find-subject-molecular-consequences",
    "metadata": "/subject-operations/metadata-operations/$find-study-metadata",
    "pop_specific": POP_GENO + "$find-population-specific-variants",
    "feature": "/utilities/get-feature-coordinates",
}


class Resp:
    def __init__(self, status, body, url):
        self.status = status
        self.body = body
        self.url = url

    @property
    def ok(self):
        return self.status == 200 and isinstance(self.body, (dict, list))

    @property
    def no_answer(self):
        """True when the server gave no usable answer (timeout or 5xx)."""
        return self.status == 0 or self.status >= 500


class Client:
    def __init__(self, cache_path):
        self.cache_path = cache_path
        self.cache = {}
        self.sent = 0
        if os.path.exists(cache_path):
            with open(cache_path) as f:
                for line in f:
                    row = json.loads(line)
                    self.cache[row["url"]] = row
        self.session = requests.Session()
        self.session.headers["User-Agent"] = "fhirgen-test-client"

    @staticmethod
    def url_of(op, params):
        query = urllib.parse.urlencode(sorted(params.items()), safe=":,|*/$")
        return OPS[op] + "?" + query

    def get(self, op, params, fresh=False):
        url = self.url_of(op, params)
        if not fresh and url in self.cache:
            row = self.cache[url]
            return Resp(row["status"], row["body"], url)
        time.sleep(DELAY_S)
        t0 = time.time()
        try:
            r = self.session.get(BASE_URL + url, timeout=TIMEOUT_S)
            status = r.status_code
            try:
                body = r.json()
            except ValueError:
                body = r.text[:500]
        except requests.RequestException as e:
            status, body = 0, type(e).__name__
        self.sent += 1
        row = {"url": url, "status": status, "body": body,
               "seconds": round(time.time() - t0, 3),
               "time": time.strftime("%Y-%m-%dT%H:%M:%S")}
        if not fresh:
            self.cache[url] = row
        with open(self.cache_path, "a") as f:
            f.write(json.dumps(row) + "\n")
        return Resp(status, body, url)


def component(resource, loinc):
    for c in resource.get("component", []):
        if any(cd.get("code") == loinc for cd in c.get("code", {}).get("coding", [])):
            return c
    return None


def variant_info(resource):
    """Id, SPDI, reference sequence, and 0-based start of one Variant resource."""
    spdi_c = component(resource, "81252-9")
    spdi = spdi_c["valueCodeableConcept"]["coding"][0]["code"] if spdi_c else None
    ref_c = component(resource, "48013-7")
    ref_seq = ref_c["valueCodeableConcept"]["coding"][0]["code"] if ref_c else None
    pos_c = component(resource, "81254-5")
    start = pos_c["valueRange"]["low"]["value"] if pos_c and "valueRange" in pos_c else None
    return {"id": resource.get("id"), "spdi": spdi, "ref_seq": ref_seq, "start": start}


def range_answers(body):
    """Parse an answer of a range operation: rangeItem -> presence and variants."""
    out = {}
    for p in body.get("parameter", []) if isinstance(body, dict) else []:
        item, presence, variants = None, None, {}
        for part in p.get("part", []):
            if part["name"] == "rangeItem":
                item = part["valueString"]
            elif part["name"] == "presence":
                presence = part["valueBoolean"]
            elif part["name"] == "variant":
                info = variant_info(part["resource"])
                variants[info["id"]] = info
        out[item] = {"presence": presence, "variants": variants}
    return out


def resource_ids(body):
    """All (part name, resource id) pairs in an answer, at any depth."""
    found = set()

    def walk(node):
        if isinstance(node, dict):
            if "name" in node and isinstance(node.get("resource"), dict):
                found.add((node["name"], node["resource"].get("id")))
            for v in node.values():
                walk(v)
        elif isinstance(node, list):
            for v in node:
                walk(v)

    walk(body)
    return found


class Log:
    def __init__(self, path):
        self.path = path
        self.counts = {}

    def add(self, relation, verdict, case, detail=None, urls=None):
        """verdict: pass, fail, or inconclusive (the server gave no answer)."""
        row = {"relation": relation, "verdict": verdict, "case": case,
               "detail": detail or {}, "urls": urls or []}
        with open(self.path, "a") as f:
            f.write(json.dumps(row, sort_keys=True, default=sorted) + "\n")
        key = (relation, verdict)
        self.counts[key] = self.counts.get(key, 0) + 1
