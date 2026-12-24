"""pytest plugin: a `client` fixture that sends requests to a hosted FHIR Genomics
Operations server over HTTP. It replaces the upstream Flask test client, which
needs the private MongoDB password.

Use: run pytest in the upstream repository with
  --noconftest -p remote_client   (and PYTHONPATH set to this folder)
Environment: FHIRGEN_BASE_URL (required), FHIRGEN_DELAY_S (default 0.3).
"""
import json
import os
import time

import pytest
import requests

BASE_URL = os.environ["FHIRGEN_BASE_URL"].rstrip("/")
DELAY_S = float(os.environ.get("FHIRGEN_DELAY_S", "0.3"))
LOG_PATH = os.environ.get("FHIRGEN_LOG")


class Response:
    def __init__(self, r):
        self.status_code = r.status_code
        self.data = r.content
        self._r = r

    @property
    def json(self):
        return self._r.json()


class RemoteClient:
    def __init__(self):
        self.session = requests.Session()
        self.session.headers["User-Agent"] = "fhirgen-test-client"

    def get(self, url):
        time.sleep(DELAY_S)
        t0 = time.time()
        r = self.session.get(BASE_URL + url, timeout=120)
        if LOG_PATH:
            with open(LOG_PATH, "a") as f:
                f.write(json.dumps({"url": url, "status": r.status_code,
                                    "bytes": len(r.content),
                                    "seconds": round(time.time() - t0, 3)}) + "\n")
        return Response(r)


@pytest.fixture(scope="module")
def client():
    yield RemoteClient()


DIFF_PATH = os.environ.get("FHIRGEN_DIFF_LOG")


def pytest_configure(config):
    """Record, for each golden-file comparison, the paths that differ."""
    if not DIFF_PATH:
        return
    import tests.utilities as tu
    from deepdiff import DeepDiff
    original = tu.compare_actual_and_expected_output

    def compare(filename, actual_json):
        with open(filename) as f:
            expected = tu.sort_json_data(json.load(f))
        diff = DeepDiff(expected, tu.sort_json_data(actual_json))
        with open(DIFF_PATH, "a") as f:
            f.write(json.dumps({"golden": filename, "equal": diff == {},
                                "diff": json.loads(diff.to_json())}) + "\n")
        return original(filename, actual_json)

    tu.compare_actual_and_expected_output = compare
