# Metamorphic tests for the HL7 FHIR Genomics Operations reference server

Code and data for the paper "Metamorphic Testing of the Reference Server for the HL7 FHIR Genomics Operations" (HEALTHINF 2027).

The reference server is https://github.com/FHIR/genomics-operations (commit a193f01). Its public copy is https://fhir-gen-ops.herokuapp.com. This repository holds no copy of the server. The patches and faults in `local/harness.py` quote short parts of its code.

## Contents

- `mr/` : the 38 relations (`run_variants.py`, `run_other.py`), the HTTP client, parsers and verdict log (`core.py`), and the recount of MR34 (`recount_mr34.py`).
- `harness/` : the client that runs the project tests against the public server (`remote_client.py`, `run_baseline.sh`).
- `local/` : the local copy. `synth.py` makes the synthetic data (seed 20261116, 30 patients) and has the oracle. `harness.py` has the panel, the repair and the 24 hand-written faults. `mutate.py`, `run_mutants.py` and `analyze_mutants.py` make and run the 246 generated mutants. `liftover_check.py` compares pyliftover with the Ensembl REST service.
- `results/mr/` : the request log (`cache.jsonl`), the verdict of every check on the public server (16 November 2026), a repeat of six failed requests (`repeat_500.jsonl`, 20 November 2026) and the summaries. `recount_mr34.py` corrects MR34 from the stored answers: it reads `verdicts_variants_before_mr34_fix.jsonl` and writes `verdicts_variants.jsonl`. `run_variants.log` has the MR34 counts from before the correction.
- `results/mutants/` : the list of generated mutants and the summary per method.
- `results/local/` : results of the local runs (`suite_*`, `panel_*`, `replay_*`, `events_*`), the verdicts of the relations (`*_verdicts.jsonl.gz`) and the liftover check. The names `original` and `fixed` are the unchanged and the repaired server, `M01` to `M24` the hand-written faults, `A001` to `A246` the generated mutants and `A000` the control.
- `results/baseline_*`, `results/population_*`, `results/upstream_*` : the run of the project tests and its differences.

## Run

Run all commands from the root of this repository.

- Public server: `python -m mr.run_variants 40` and `python -m mr.run_other` need Python 3.11, `requests` and `pyliftover`. They read stored answers from `results/mr/cache.jsonl` and send a request only if no answer is stored. MR14 repeats a request, so it always sends 40 new ones. They write the verdict files again; `run_variants.py` has the corrected MR34. Keep the request rate low.
- Project tests: `harness/run_baseline.sh` runs them against the public server and needs no database password. It clones the current upstream code; check out commit a193f01 first to repeat the run of the paper.
- Local copy: clone the server at commit a193f01 into `upstream/genomics-operations`, unpack its data files (`fetch_utilities_data.sh`), and install its `requirements.txt`. Start MongoDB 7 on port 27018, or set `MONGO_URL`. Then run `python -m local.harness suite original fixed M01`, and the same with `panel` and `replay`.
- Generated mutants: `python -m local.mutate`, then `python -m local.run_mutants <workers>`, then `python -m local.analyze_mutants`. Each worker needs a MongoDB; the ports start at 27100. A mutant that has a result file in `results/local/` is skipped, so move those files away to run it again.

## Data

The project describes the data of the public server as synthetic, or public and anonymized. All data of the local copy are synthetic.

## Licence

MIT for the code of this repository, see `LICENSE`. The quoted parts of the server are under the Apache License 2.0, see `LICENSE-APACHE-2.0.md`. The stored answers in `results/` contain data of the upstream project.
