**STATUS: DOABLE-AWAITING-USER (created 2026-12-21 by B09 WP114j, row R15-14k; result to be returned as `returned/R15-14j-accession-scans-out.zip`).** The package is checked on the audit machine (pre-flight and self-test pass natively; the Docker image itself is NOT built there: no Docker daemon). Nothing is returned yet.

# TEMPORARY hand-off package R15-14j-accession-scans (for the user's Mac)

**What it is for.** The accession table of `blastp -parse_deflines` (`BlastAccessionSpecials.bin`) is measured from the installed BLAST+ 2.12.0. WP114j scanned EVERY number of the 116 (prefix, digits) pairs that the public NCBI sources name as special, all
6-letter WGS prefixes of head `C` at three numbers each, and every number of every EMBL pair as a `tpe|ACCESSION|` identifier. This package is the belt-and-braces scan that assumes NOTHING from those sources: it measures **every number of every other prefix of
the formats whose ranges can hide a narrow special range**, with the program, and returns the segments of the TYPE of each pair. A pair that gives one segment has no special range (its type is that of its format, which the table already holds); a pair with
two or more segments is a special range the table does not hold yet, and the next session merges it (`--merge-state`).

| group | pairs | numbers per pair | probes | job count |
|---|---|---|---|---|
| A | 1 letter + 5 digits | 10^5 | 1.5 x 10^6 | 15 |
| B | 2 letters + 6 digits | 10^6 | 6.3 x 10^8 | 633 |
| C | 3 letters + 5 digits | 10^5 | 1.75 x 10^9 | 17 519 |
| D | 3 letters + 7 digits, head `C` | 10^7 | 6.7 x 10^9 | 671 |
| E | 3 letters + 7 digits, any other head | 10^7 | 1.69 x 10^11 | 16 900 |

(**Group A was also run in the audit sandbox by WP114j: all 15 pairs, every one of the 10^5 numbers, 1.5 x 10^6 probes, one segment each, so there is no special range in group A; it stays in the list as a cross-check of the package (about 2.5 minutes).**) (the pairs of `generate_blast_accession_table.py` `CANDIDATES` and `LN:6` are already scanned exhaustively and are not in the list; `inputs/jobs.tsv` is the list, group by group; it was made from the engine's table of the formats: every (prefix, digits)
of 1 - 3 letters and 5 - 7 digits that the table identifies.) The audit machine scans about 25 000 numbers per second on 4 cores (group B about 7 hours, C about 20 hours, D about 75 hours; E is about 80 days on 4 cores: it is meant to be SHARDED over
every core and machine that is available, and may be run for as long as the user wants: every finished pair is kept, the state of a run is the set of `out/state/*.json`). The image is x86-64; on Apple Silicon it is emulated (several times slower).

**What it does NOT do (no private data).** No account data, no secrets, no e-mail, no host name is read or sent: the build downloads the public BLAST+ 2.12.0 archive from `ftp.ncbi.nlm.nih.gov` with the User-Agent `Seqeron-review/1.0`
and checks it against the `.md5` file next to it; the scans run with `--network none`; the reference program gets an environment of `PATH` and `LC_ALL` only (no `HOME`, no `MODE`, nothing of the host).

## Run it

```bash
git pull
cd docs/Validation/review-2026-09/handoff/R15-14j-accession-scans
ACCSCAN_PREFLIGHT_ONLY=1 ./run.sh          # the check of the package: builds the image, then the network-free pre-flight (about 3 minutes plus the build)
ACCSCAN_GROUPS=A,B ./run.sh                # the small groups first (about 7 hours native)
ACCSCAN_GROUPS=C ACCSCAN_SHARD=0/4 ./run.sh   # a quarter of group C (start 1/4, 2/4, 3/4 in other copies of this folder or on other machines)
ACCSCAN_GROUPS=D ACCSCAN_MAX_HOURS=8 ./run.sh # stop after the job that is running at 8 hours; run the same command again to continue
ls -l returned/                            # R15-14j-accession-scans-out.zip : commit it under docs/Validation/review-2026-09/handoff/R15-14j-accession-scans/returned/
```
Default `ACCSCAN_GROUPS` is `A,B,C,D` (E only when named). `ACCSCAN_LIMIT=N` is a trial run of N jobs. `run.sh` zips `out/` into `returned/` whatever happens (an error, Ctrl-C, the limit); `out/state/` keeps every finished pair, so a later run (also after a
restart of Docker) continues where the last one stopped. **Pre-flight (fail fast):** the program must report `blastp: 2.12.0+`, python3 >= 3.8, 2 GiB free, `inputs/jobs.tsv` complete, and six small ranges (boundaries of the table: `CAD:5`, `LN:6`, `CAG:7`, `X:5`, `AJ:6`) must give
EXACTLY the segments that the audit machine measured (`inputs/selftest_expected.json`); on any difference the container stops before the first scan (exit code 2, `out/preflight.log`).

## How the next session integrates it (mechanical)

1. Unzip `returned/R15-14j-accession-scans-out.zip` into a NEW EMPTY directory (nothing is executed from it); `python3 -I scripts/alignment/generate_blast_accession_table.py x.cs NEW.bin --merge-state DIR/out/state` (after copying
   `BlastAccessionSpecials.bin` to `NEW.bin`) merges every pair with more than one segment (the flags of every new segment are measured by the same script) and lists the single-segment pairs (nothing to store).
2. The 5 `identifier_acc_*` groups of `generate_blastp_identifier_oracle.py` are regenerated with the new ranges in `SPECIALS`, `BlastAccessionGuide` tests get a record per new range.
3. `docs/Validation/review-2026-09/B09.md` closes row R15-14k for every group that came back (A - E), registers the rest.
