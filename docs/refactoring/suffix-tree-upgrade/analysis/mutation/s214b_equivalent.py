# Mutants of the audit of S2.14b (make_s214b_mutants.py) that no test kills, argued (id -> argument). Quoted in PROGRESS-S2.md (S2 2026-12-04 S2.14b agent hand-off); the verdicts of all are in results_s214b_mutants.tsv (join_s214b_results.py).
# Two kinds: EQUIVALENT (no input changes an observable: the changed code computes the same value another way, or its difference is one that no caller and no platform of the tests can see) and SECOND LINE (the changed check is made again, on every path, by another).
EQUIVALENT = {}
SECOND_LINE = {}
