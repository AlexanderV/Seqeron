# S3.7 - collections 2: `CollectionIndex`, the query layer over a collection container

Rows and design: `PROGRESS-S3.md`, "S3.7 pre-registered rows" (the first commit of the package) and "S3.7 agent hand-off". Production code (all new files): `src/SuffixTree/Algorithms/SuffixTree.Esa/CollectionIndex*.cs`,
`CollectionHit.cs`, `CollectionMatch.cs`, `KCommonSubstrings.cs`, `DocumentCounts.cs`, `DocumentLocator.cs`. Tests: `tests/SuffixTree/SuffixTree.Esa.Tests/S3/CollectionIndex/` (namespace `SuffixTree.Esa.Tests.S3.CollectionQueries`).

| file | what it is | how to run |
|---|---|---|
| `probe/` | the plain console program (not a test host) that runs the measurement code of the package: modes `list`, `count`, `memory`, `kcommon`, `walk` | `build_probe.sh`, then `run_cost.sh` |
| `run_cost.sh`, `aggregate.py` | rows R3, R4 and R18: one cell of the probe in 3 fresh processes (a result file each, resumable), then the medians with min and max | `run_cost.sh <out dir> <list\|memory\|kcommon\|walk> <n> <r> [processes]`, `python3 -I aggregate.py <out dir>` |
| `mutants_s37.py`, `run_s37_mutants.py` | row R9: the hand-made single-site mutants of the new code and their runner (a worktree, one replacement, the product built with the analyzers, the tests, restore) | `run_s37_mutants.py --worktree DIR --out table.tsv [--only A,B] [--stages 1,3] [--check]` |
| `equivalent_s37.tsv`, `merge_audit.py` | row R9: the argument of every mutant that survived the tests as EQUIVALENT, and the merge of the tables of the attempts into one verdict per mutant | `python3 -I merge_audit.py <dir with attemptN*.tsv>` |
| `scope_s37.sh`, `privacy_scan.sh` | rows R12 and R13 | `scope_s37.sh`, `privacy_scan.sh 5c9f1594d` |
| `results/` | the outputs that the rows cite (small files only): `red_head.txt`, `cost/` (the per-process files and the clocks), `host/` (the figures of the explicit tests in the test host), `aggregate_cost.txt`, `audit/`, `policy/`, `fix_round/` (the fix round of the separator letter: `red_tests.txt` the failures on the unchanged product, `exhaustive_run.txt`, `default_sum.txt`, `build_record.txt`) | |

The explicit tests (`[Explicit]`, listed in `skips.tsv`): `CollectionCostTests` (listing per occurrence, the colour-counting pass per symbol), `CollectionMemoryTests` (RssAnon of the pass, the k-common pass reported) and
`CollectionIndexExhaustiveTests` (`Category=Exhaustive`: the 10^5-case versions of the five named correctness tests, the allocation test at 10^5 calls, the 10^4 round trip of containers, the collection of 60,000 documents against `FindLongestCommonSubstrings`, a collection of
more than 4,194,304 documents) and `CollectionConcurrencyExhaustiveTests` (a tree disposed while the counting pass or the k-common pass runs).
