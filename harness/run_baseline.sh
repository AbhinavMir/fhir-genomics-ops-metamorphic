#!/bin/sh
# Run the upstream integration tests against the public hosted reference server.
# The upstream golden files are compared with live answers. No file is overwritten.
set -eu
HERE="$(cd "$(dirname "$0")" && pwd)"
ROOT="$(dirname "$HERE")"
UP="$ROOT/upstream/genomics-operations"
[ -d "$UP" ] || git clone https://github.com/FHIR/genomics-operations "$UP"
[ -d "$ROOT/.venv" ] || uv venv --python 3.11 "$ROOT/.venv"
uv pip install --quiet --python "$ROOT/.venv/bin/python" pytest==7.1.1 deepdiff==6.7.1 requests==2.28.1
unset OVERWRITE_TEST_EXPECTED_DATA
export FHIRGEN_BASE_URL="${FHIRGEN_BASE_URL:-https://fhir-gen-ops.herokuapp.com}"
export FHIRGEN_LOG="$ROOT/results/baseline_requests.jsonl"
: > "$FHIRGEN_LOG"
cd "$UP"
git rev-parse HEAD > "$ROOT/results/upstream_commit.txt"
PYTHONPATH="$HERE" "$ROOT/.venv/bin/python" -m pytest --noconftest -p remote_client \
  -q -rfE --tb=line --junitxml="$ROOT/results/baseline_junit.xml" tests/integration_tests \
  > "$ROOT/results/baseline_pytest.txt" 2>&1 || true
tail -n 60 "$ROOT/results/baseline_pytest.txt"
