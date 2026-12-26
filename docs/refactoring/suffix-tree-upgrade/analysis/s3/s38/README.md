# S3.8 analysis: derived document sections (`DOCARRAY`, `DOCCOUNT`, `DOCBITS`)

Work package S3.8 of the S3 stage: the three optional sections of a separated collection container, written by the builder when asked (`EsaBuildOptions.IncludeDocArray`, `IncludeDocCount`, `IncludeDocBits`) or added in place to a finished container (`EsaDerivedSections`), read in place by `CollectionIndex` and `DocumentMap`. The record of the package is the section "S3.8 agent hand-off" of `../../../PROGRESS-S3.md`; this folder holds what the rows of that record cite.

| file | what |
|---|---|
| `probe/` | the plain console program (not a test host) that compiles the measurement code of the test project (`DerivedSectionProbe.cs`) and runs it in a fresh process: modes `build`, `list`, `docof`, `count`, `memory` |
| `build_probe.sh` | builds the probe |
| `run_cost.sh`, `batch_timed.sh` | one cell of the probe in fresh processes with a result file per process (a finished file is skipped: the run resumes after a restart of the machine); the whole timed batch with the calibration of S3.6 before and after; `aggregate.py` reads the result files |
| `compare_s37_head.sh`, `HeadHashWriter.cs.txt` | the hashes of 1,000 generated builds at the S3.7 head (written in a second worktree), kept in `results/s37_head_hashes.tsv` |
| `mutants_s38.py`, `run_s38_mutants.py`, `equivalent_s38.tsv`, `results/audit/` | the hand-made mutants of the new code, the runner, the arguments for the equivalent ones and the verdict of each mutant |
| `scope_s38.sh`, `privacy_scan.sh` | the scope and the privacy scan of the package's commits (rows R12 and R13) |
| `results/` | `red_head.txt` (the red suite), the Exhaustive report, the timed cells, the policy stages |

Layouts (all little endian, entries optional with a CRC, codec 1): `DOCARRAY` n + 1 entries of `max(1, ceil(log2 r))` bits packed from bit 0 upward and one zero word, `Rank(SA[rank]) - 1` for every rank; `DOCCOUNT` n + 1 entries of `ceil(log2 (r + 1))` bits, the output of the colour-counting pass of S3.7 at the first l-index of each interval; `DOCBITS` the rank bit vector of the starts over the positions 0 to n + 1 in blocks of 512 bits (64 bytes) followed by the counts of the ones before each block. The three are sections of format 1.2, need `COLLECTION`, and are ignored by a reader that does not know them.
