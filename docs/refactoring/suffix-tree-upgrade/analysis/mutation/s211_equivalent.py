# Mutants of the audit of S2.11 (make_s211_mutants.py) that no test kills, argued (id -> argument). Quoted in PROGRESS-S2.md (S2 2026-12-04 S2.11 agent hand-off); the verdicts of all are in results_s211_mutants.tsv (join_s211_results.py).
# Two kinds: EQUIVALENT (no input changes an observable: the changed code computes the same value another way, or its difference is one that no caller and no platform of the tests can see) and SECOND LINE (the changed check is made again, on every path, by another).
EQUIVALENT = {}
SECOND_LINE = {}
