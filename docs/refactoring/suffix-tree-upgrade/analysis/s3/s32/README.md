# analysis/s3/s32: the strand layer (work package S3.2)

Record: [PROGRESS-S3.md](../../../PROGRESS-S3.md) (the registered rows R1 - R16, the hand-off). Product code: `src/SuffixTree/Algorithms/SuffixTree.Esa/` (new files `Strand.cs`, `StrandHit.cs`, `StrandMatch.cs`, `StrandAlphabet.cs`, `StrandSearch.cs`, `StrandSearch.Matches.cs`; namespace `SuffixTree.Esa`). Tests: `tests/SuffixTree/SuffixTree.Esa.Tests/S3/Strands/` (namespace `SuffixTree.Esa.Tests.S3.Strands`); they call the oracles of S3.1 (`S3/Definitions`, `S3/Twins`, `S3/Corpus`, `S3/Generators`) and copy none.

| file | what |
|---|---|
| `run_cost.sh`, `aggregate_cost.py` | row R3: the `[Explicit]` test `StrandCostTests` in 3 fresh processes, the median of the process medians (min and max beside) |
| `run_memory.sh` | row R5: the `[Explicit]` test `StrandMemoryTests` (a peak sampler of RssAnon every 10 ms over a container of 10^8 symbols) in fresh processes |
| `mutants_s32.py`, `run_s32_mutants.py` | row R7: the hand-made mutants of the new code and their runner (the method of `analysis/s3/s31/run_s31_mutants.py`) |
| `privacy_scan.sh` | row R11: the scan of the added lines for private names (the patterns are built at run time) |
| `results/` | the small result files of the rows: `red_head.txt` (R1), `build_release_*.txt` (R8), `cost_attempt1..3/` (R3), `memory_attempt1..2/` (R5), the mutant tables (R7), the stage seconds and the reports of the runs (R9), the scans (R11). The checkout path in a raw log is replaced by `<repo>` |

## How to rerun

```
export PATH="$PATH:<the dotnet directory>" DOTNET_CLI_TELEMETRY_OPTOUT=1 DOTNET_NOLOGO=1 SEQERON_BENCH_DIR=<bench directory with data/dna_10m.txt and data/dna_100m.txt>
dotnet build tests/SuffixTree/SuffixTree.Esa.Tests/SuffixTree.Esa.Tests.csproj -c Release                         # row R8: 0 warnings, 0 errors
dotnet test tests/SuffixTree/SuffixTree.Esa.Tests/SuffixTree.Esa.Tests.csproj -c Release --no-build \
    --filter "FullyQualifiedName~SuffixTree.Esa.Tests.S3.Strands" --logger "console;verbosity=detailed"             # the default stage of the package; lines S32-REPORT
dotnet test <the same project> -c Release --no-build --filter "FullyQualifiedName~StrandExhaustiveTests" --logger "console;verbosity=detailed"   # the Exhaustive category of the package (10^5 cases per alphabet)
bash run_cost.sh <results dir> 3                                                                                    # row R3 (build the test project first; nothing else running)
bash run_memory.sh <results dir> <container path> 3                                                                 # row R5 (the container is built once at the path)
git worktree add --detach <dir> <commit>; python3 -I run_s32_mutants.py --worktree <dir> --out table.tsv           # row R7; --check only verifies that every old text occurs once
bash privacy_scan.sh <start commit>                                                                                  # row R11
```
