**STATUS: DOABLE-AWAITING-USER (created 2026-12-26 by B09 WP116): run `./run.sh`, send back `returned/R15-16-msa-scorers-out.zip`.**

# TEMPORARY hand-off package R15-16-msa-scorers (for the user's Mac)

**Why.** B09 worklist row R15-16 (accuracy of a multiple alignment against a reference). `BaliScore.Score` (bali_score 3.01: SP and TC) and `BaliScore.ColumnScore` (bali_score 4.0: `bali_score`, `bali_score_reliable`, `bali_score_block`) were written
after the behaviour of the programs, and `MsaAccuracy.Compare` gives the measures of FastSP. The unit tests hold hand-counted values only: the sandbox may not compile or execute downloaded material, there is no Debian package of bali_score or FastSP,
and it has no Docker daemon. This package runs the real programs so that their output can be compared byte for byte.

**What it does.** Builds a `linux/amd64` image (Debian 12): downloads `BAliBASE_R1-5.tar.gz` (bali_score 3.01), `BAliBASE_R10_bali_score.tar.gz` (4.0) from bigest-icube.fr and `FastSP.jar` from github.com/smirarab/FastSP (SHA-256 pinned), compiles bali_score
against the system expat (the prebuilt binaries of the archive are deleted first) and checks each program on an example before anything else runs. Then, without network access, `make_inputs.py` writes 1050 cases (fixed seed, synthetic sequences only:
300 runs of bali_score 3.01 with XML references with and without core blocks and GCG references, with `-v`; 200 reference/test pairs for each of the three 4.0 programs with BLOCK, LBLOCK, SEQERR and DISORDER features and MSF or FASTA test files;
150 FastSP runs with `-ml` / `-mlr`, lower case and `?` gaps; some test files that do not match their reference) and `run_cases.py` records return code, standard output and standard error of every run in `out/results.jsonl`.
No account data, no secrets, no e-mail or name anywhere; no BAliBASE data is put into the results.

## Run it (Apple Silicon: the image is emulated; about 10 - 20 minutes)

```bash
git pull
cd docs/Validation/review-2026-09/handoff/R15-16-msa-scorers
./run.sh
ls -l returned/          # R15-16-msa-scorers-out.zip : commit it under docs/Validation/review-2026-09/handoff/R15-16-msa-scorers/returned/
```
`python3 selftest.py` checks the package itself without Docker and without network.

## How the next session integrates it

1. Unzip into an empty scratch directory (data only, `python3 -I`); commit `results.jsonl` compressed as `tests/Seqeron/Seqeron.Genomics.Tests/TestData/Alignment/msa_scorers_oracle.jsonl.gz`.
2. A test `MsaScorers_Returned_Oracle_Tests` runs every case: `BaliScore.Score` / `ColumnScore` must give the program's standard output byte for byte and fail with its message where it fails; `MsaAccuracy.Compare`
   must give the values FastSP prints (SP-Score, Modeler, SPFN, SPFP, Compression, TC) and the counts of its standard error. A difference is a defect of the port (fixed), unless the program itself reads memory it never set
   (then the case is refused with the evidence, as for the other oracles).
3. Set this STATUS line, update B09.md (WP116 leftovers) and ALIGN-MULTI-001.
