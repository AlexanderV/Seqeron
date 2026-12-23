# S3.6 - collections 1: the separator, the `COLLECTION` section, `DocumentMap`, the container

Rows and design: `PROGRESS-S3.md`, "S3.6 pre-registered rows" (the first commit of the package) and "S3.6 agent hand-off". Production code: `src/SuffixTree/Algorithms/SuffixTree.Esa/DocumentMap.cs`,
`External/Sesa/CollectionSection.cs` and small additive edits of eleven existing files (listed with their lines in the hand-off). Tests: `tests/SuffixTree/SuffixTree.Esa.Tests/S3/Collections/`.
The frozen S2 reader and builder: `tests/SuffixTree/SuffixTree.Esa.FrozenS2/` (every file of `Esa/` is byte for byte the file of commit `ff6d7a1e7`; `MANIFEST.sha256`).

| file | what it is | how to run |
|---|---|---|
| `collection_section.py` | the independent Python parser of the `COLLECTION` section and of what it promises about the text (the CRC-32C by the definition, the header page, the table, DOCMAP, the packed TEXT); no line of the product | `python3 -I collection_section.py CONTAINER` prints one JSON object |
| `oracle_batch.py` | runs `analysis/bench/gen/fasta_oracle.py` (now with `--separator`) over a directory of `*.fa` files | used by `FastaSeparatorTests.TheIngest_EqualsTheIndependentPythonOracle` |
| `probe/` | the plain console program (not a test host) that runs the measurement code: `memory`, `cost`, `docof` | `build_probe.sh`, then `run_cost.sh`, `run_memory.sh` |
| `run_cost.sh`, `aggregate_cost.py` | row R4: the build of a collection against the separator-free build, one cell in 3 fresh processes, the null beside | `run_cost.sh <out> <n> <r>` |
| `run_memory.sh` | row R5: RssAnon of the build, of the open at Structure and of 10^6 document queries, in a plain process | `run_memory.sh <out> <n> <r>` |
| `reference_hashes.sh` | row R2 (a): the 12 reference containers of the S1 hand-off built by the head's Bench app | `reference_hashes.sh <work dir> [result file]` |
| `mutants_s36.py`, `run_s36_mutants.py` | row R9: the hand-made single-site mutants and their runner | `run_s36_mutants.py --worktree DIR --out table.tsv [--worker K --workers N]` |
| `scope_s36.sh`, `privacy_scan.sh` | rows R12 and R13 | `scope_s36.sh`, `privacy_scan.sh ea5881de9` |
| `results/` | the outputs that the rows cite (small files only) | |

The explicit tests (`[Explicit]`, listed in `skips.tsv`): `DocumentMapTests.DocumentOf_AtMost130ns_AtR100000`, `CollectionBuildCostTests`, `CollectionMemoryTests`, `CollectionExhaustiveTests`
(`Category=Exhaustive`) and `CollectionContainerTests.Generated10000Collections_RoundTrip` (`Category=Exhaustive`).
