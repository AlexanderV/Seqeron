# S3.9 analysis: chaining of anchors (`MatchChaining.Cluster`)

Work package S3.9 of the S3 stage: the clustering of anchors (maximal exact matches or maximal unique matches) by diagonal, gap and length, the `mgaps` model of MUMmer 3/4 (nucmer defaults `-c` 65, `-g` 90, `-d` 0.12, `-D` 5) without the extension and the alignment of nucmer. The record of the package is the section "S3.9 agent hand-off" of `../../../PROGRESS-S3.md` (the rows are registered in the section "S3.9 pre-registered rows" of the same file); this folder holds what the rows cite.

| file | what |
|---|---|
| `run_cost.sh` | row R7 (G3): one fresh process per shape and repeat of the [Explicit] test `MatchChainingCostTests.Time_AtMost2xGenomics_On1e6Anchors`, a result file per process |
| `run_memory_plain.sh`, `probe/` | row R12 (a), the figure of a plain process (no test host): `probe/S39Probe.csproj` compiles `ChainMemoryProbe.cs` of the test project (the code of the explicit test), one fresh process per cell and repeat |
| `run_memory.sh` | row R12 (a): one fresh process per cell and repeat of the [Explicit] test `MatchChainingMemoryTests.RssAnon_PeakSampler_AtMost320MB_At1e7Anchors` |
| `mutants_s39.py`, `run_s39_mutants.py`, `equivalent_s39.tsv`, `results/audit/` | the hand-made mutants of the new code, the runner, the arguments for the equivalent ones and the verdict of each mutant (row R14) |
| `results/audit_summary.tsv`, `results/audit/*.json`, `results/audit/pass1/` | the verdict of each of the 158 mutants (the tests that killed it); `pass1` holds the first-pass records of the 31 mutants that were run again after tests were added (the allocation tests were made robust against the noise of the thread counter under load, and tests were added for the survivors) |
| `results/measurements_summary.txt` | the lines of the timing (R7) and memory (R12) runs, one per process |
| `results/package_end/` | the package-end list on the final head (row R16): `summary_stages.txt`, `chain_times.txt`, `large_units.tsv`, `large_classes.txt`, `harness_reports.txt`, `skips_*.txt`, `chaining_durations.txt`, and `a1_investigation.txt` (the five red cases of the S2 fixture and the variants that were run to find the cause) |
| `results/release_build.txt`, `results/genomics_r22.txt`, `results/scope_s39.txt` | rows R15, R22 and R17 |
| `scope_s39.sh`, `privacy_scan.sh` | the scope and the privacy scan of the package's commits (rows R17 and R18) |
| `results/` | `red_head.txt` (the red suite: the build of the test project against the head without the code), the measurements, the policy stages |

The test project references the Genomics project (`Seqeron.Genomics.Chromosome`) for the oracle only: the test code reaches the private `MgapsClusterer` and `FindNucmerClusters` of `GenomeAssemblyAnalyzer` by reflection; the product project does not reference Genomics, and Genomics is not changed.
