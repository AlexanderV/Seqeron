# analysis/s3/s33: the 64-bit copies of MEM, MUM, the anchors and the LCS family (work package S3.3)

Everything here is outside the product; the product is the new files `Wide*.cs`, `MatchStream.cs` and `StrandSearch.Wide.cs` of `src/SuffixTree/Algorithms/SuffixTree.Esa`, the tests are `tests/SuffixTree/SuffixTree.Esa.Tests/S3/Wide`. The record is the section "S3.3 agent hand-off" of `PROGRESS-S3.md`.

| file | what |
|---|---|
| `results/red_head.txt` | the build of the test project at the red commit (row R1): 90 errors, all naming a missing type |
| `mutants_s33.py`, `run_s33_mutants.py` | row R7: the list of the hand-made mutants (306, with the arguments of the equivalent ones) and the runner (a worktree per worker; stage 1 the default tests of the package, stage 2 the Exhaustive fixture (not for a mutant that only narrows a number), stage 3 the `Large` cells that the mutant names, one `dotnet test` per cell, the first failing cell kills; a test that runs longer than a bound is a hang and kills: `--blame-hang-timeout`) |
| `results/` | the results kept: the red build, the bench and Exhaustive equality, the Large and long-edge cells, R4 attempt 1 (exploratory) and attempt 2, R5, the builds of R8, the audit tables, the policy stages |
| `run_cost.sh`, `aggregate_cost.py` | row R4 (and the strand span form of R16): 3 fresh processes of `WideCostTests`, the median of the ratios |
| `run_memory.sh` | row R5: RssAnon peak of the chunked walk over the containers of 10^8 and 5 x 10^8 symbols |
| `privacy_scan.sh` | row R11, the script of S3.2 taken over for the title `ST-S3: S3.3` |
| `scope_s33.sh` | rows R6 and R10: the scope of the own commits by path and by commit |

Reproduction (a built test project, `SEQERON_BENCH_DIR` with the benchmark inputs, `S33_REF_DIR` with the 12 reference containers, `S33_CONTAINER_1E8` / `S33_CONTAINER_5E8` with the containers of the memory row):

```
dotnet test tests/SuffixTree/SuffixTree.Esa.Tests/SuffixTree.Esa.Tests.csproj -c Release --filter "FullyQualifiedName~SuffixTree.Esa.Tests.S3.Wide&Category!=Exhaustive&Category!=Large&Category!=Measurement&Category!=Wide"   # the default stage of the package
dotnet test ... --filter "FullyQualifiedName~WideBenchTests"           # R2 (a), (b): the bench inputs and the 12 reference containers
dotnet test ... --filter "FullyQualifiedName~SuffixTree.Esa.Tests.S3.Wide.WideExhaustiveTests"   # R2 (c): 10^5 cases per definition
dotnet test ... --filter "FullyQualifiedName~WideLargeTests|FullyQualifiedName~WideChainLargeTests"   # R3: the closed forms above 2^31 symbols
analysis/s3/s33/run_cost.sh <dir> 3 7                                  # R4
analysis/s3/s33/run_memory.sh <dir> <container 1e8> <container 5e8> 3  # R5
python3 -I analysis/s3/s33/run_s33_mutants.py --worktree <worktree> --out <table> --worker 0 --workers 3   # R7
```

The reference containers are built by `apps/SuffixTree.Esa.Bench` (`sesa build --input <text> --work <dir> --psi true --keep true`) from the inputs of `analysis/s1b-handoff/s1b_gen.py` and `SuffixTree.EmProto e8-gen`; the SHA-256 of every input and of every container equals its row of `analysis/s1b-handoff/reference_hashes.tsv`.
