**STATUS (B09 WP100, F391, 2026-12-06): LIB RUN ANALYSED AND INTEGRATED AS WHAT IT IS; THE NEXT RUN (`./run.sh lib2`) IS DOABLE-AWAITING-USER.** Diagnosis (data of `returned/A2-12b-s7-lib-out.zip` and of the full copy with the raw runs): the lib run is deterministic but did NOT reach the structure aligners: in all 248 DaliLite calls (124 of the full runs, 124 of the `-lib_only` runs, 20 sets) the extracts `pdb1.pdb` / `pdb2.pdb` that t_coffee hands over had 1 byte (DaliLite: "pdb1.pdb is list not a PDB file", exit 255, no `index.html`) and t_coffee's own TMalign failed with a Fortran "End of file" (9 `TMalign_pair` sets); the first run's 272 calls had files of at least 3793 bytes and exit 0. The REFERENCE check of the merge was correct (it compared what it should); the "0 of 20" is a real difference of inputs, not a defect of the comparison. The input files of the generator are identical in both runs (same structures, the generator's own TMalign texts equal), so t_coffee's extraction produced empty files in the lib run; whether `-out_lib`, the switches `OUT_LIB` / `ONLY` that the generator left in t_coffee's environment, or the container caused it is NOT decidable from the data (no control run, the head of t_coffee's standard error was cut). **The WP98 oracle (60 sets) STANDS: nothing in the lib run contradicts it, and the lib run is itself reproduced by the port (below).** Integrated: `tcoffee_dali_shim_library_oracle.tsv.gz` (20 sets, labelled NOT the success path) and `SequenceAligner_TCoffeeDaliShimLibrary_Tests`: the port fed with the failing structure aligners equals the 11 alignments and 9 stops of the lib run, and `TCoffeeAligner.TCoffeeProgramLibraryEntries` (new, the library builder of the program run, shared with the alignment) equals all 22 library files t_coffee wrote (6832 entries; the 9 stopping sets wrote none in 18 runs); the 11 `dali_pair`-only sets equal run 10 (DaliLite without stdout alignment = DaliLite failing). **STILL WAITING: the library of the SUCCESS path (library entries made from a DaliLite alignment) - `./run.sh lib2` below.**

**STATUS (superseded by the WP100 line above): LIB RUN RETURNED 2026-12-06 (`returned/A2-12b-s7-lib-out.zip`, stored WITHOUT `out/liba/` and `out/libb/`, the two raw runs): MERGE: 20 sets, 20 equal in both runs (11 alignments, 9 stops), 0 nondeterministic; REFERENCE check against the first s7 oracle: 0 of 20 equal (final alignment with `-out_lib` differs, set 37 shim output differs, several `FAIL:1`). NOT INTEGRATED: B09 WP100 (F391) analyses the discrepancy first (cache effect, DaliLite non-determinism or a defect of mode lib / --reference).**

**STATUS: DOABLE-AWAITING-USER (created 2026-12-04 by B09 WP99, F390; owner: NOT optional): the LIBRARY of the success path of `dali_pair` (the library entries made from the DaliLite alignments, which the first run did not record because it ran without `-out_lib`). Mode `lib` of this package, self-tested without network (`python3 -I selftest_shim.py` -> SELFTEST OK); the Docker build and the run cannot be done in the audit sandbox. Commands: `git pull`, `cd docs/Validation/review-2026-09/handoff/A2-12b-s7-dali-shim`, `./run.sh lib`. Duration about 15 - 20 minutes if the image of the first run (`seqeron-a2-12b:s7-dali-shim`) is still cached (20 sets x 2 runs x 2 t_coffee runs, about 10 s each in the first run; 120 set-runs of the first run took about 21 minutes), about 45 minutes with a fresh build. Return `returned/A2-12b-s7-lib-out.zip` (the script prints the file name; `out/`, `out.before-lib/`, `build/` and `reference_s7_oracle.tsv.gz` are never committed; the lead stores the zip). Integration = the next WP (see "Library mode" below and `integration/`).**

**STATUS: INTEGRATED (B09 WP98, F389, 2026-12-04): `tcoffee_dali_shim_oracle.tsv.gz` (converter `scripts/alignment/convert_tcoffee_dali_shim_returned.py`, byte-identical from the stored zip and from the full copy) and `SequenceAligner_TCoffeeDaliShim_Tests`: the port fed with the shim standard output of every call equals 60 / 60 rows (48 alignments byte for byte, 12 stops) after one fix of the port (`DaliPair` case of `TcPairJobEntries`); 17 sets with a block (48 of 272 calls), 3 stops of run 10 now align (18, 29, 38). Verified: the real t_coffee glue with real DaliLite 3.3 results moved to stdout by the owner-approved shim; limit: no real DaliLite release prints `Query` / `Sbjct` to stdout. Nothing is awaited from the user.**

**STATUS: RUN RETURNED 2026-12-04 (`returned/A2-12b-s7-out.zip`, stored WITHOUT `out/s7a/`, `out/s7b/` (the two raw runs, equal to the merged `out/s7/`) and `out/smoke/log/`): MERGE: 60 sets, 60 equal in both runs (48 alignments, 12 stops), 0 nondeterministic (run 10 without the shim: 45 alignments, 15 stops); smoke rc=0 with 24 Query and 24 Sbjct lines; t_coffee 13.41.0.28bdc39, DaliLite 3.3 tarball sha256 85f6dd8d..., shim sha256 39ad83cd.... INTEGRATION = B09 WP98.**

**STATUS: DOABLE-AWAITING-USER (created 2026-12-04 by B09 WP96, F387). Package complete and self-tested without network (`python3 -I selftest_shim.py` -> SELFTEST OK); the Docker build and the run cannot be done in the audit sandbox. Nothing is integrated yet: there is NO oracle for the success path of `dali_pair` until the user's run is returned. Command: `git pull`, `cd docs/Validation/review-2026-09/handoff/A2-12b-s7-dali-shim`, `./run.sh` (about 45 minutes; about 35 if the image of `../A2-12b-s5-stderr` is still cached). Return `returned/A2-12b-s7-out.zip`.**

# TEMPORARY hand-off package A2-12b-s7-dali-shim (for the user's Mac): drive the REAL success path of `dali_pair` with a shim (`./run.sh` = the 60 sets, integrated; `./run.sh lib` = their library, WP99)

## Why this package exists

`dali_pair` of T-Coffee 13.41 runs `tc_generic_method.pl` (`seq2pdb_pair`): `safe_system("DaliLite -pairwise pdb1.pdb pdb2.pdb >tmp1")`, then it reads ONLY `tmp1` (standard output) with `/Query\s+(\S+)/` and `/Sbjct\s+(\S+)/`, turns `.` into `-` and writes
`result.aln` only when both rows are non-empty. The real DaliLite 3.3 never prints `Query` / `Sbjct` to standard output (0 of 272 logged calls of run 10, B09 F322); it writes the alignment into `molXA.html` / `index.html` (48 real blocks). Every release since 2.3 writes HTML
(its CHANGES), v4 / v5 have no `DaliLite -pairwise`. So the SUCCESS path of the real glue (alignment found -> library entries -> final alignment) has never been run against our port: the 60 equal rows of F322 are 45 alignments made WITHOUT any DaliLite alignment plus 15 stops.

**Decision of the owner (2026-12-04, with the lead): we do not hunt for an older release; we drive the real glue with a shim.** The question "does any older DaliLite print the alignment to standard output" stays UNPROVEN (the snapshot runs of `../A2-12b-s6b-dalilite-snapshots`
found no archive older than 3.3 and no page that says so) and is now IRRELEVANT for the success path - it is not stated as BLOCKED.

## The shim (`dali_shim.py`, about 50 lines of Python code and its doc text, our own file; DaliLite is only downloaded and used inside the container)

Installed in the image as `/opt/dalilite3/shim/DaliLite` (named exactly `DaliLite`, first in the PATH of the run, and t_coffee's plugin directory of every job links `DaliLite` to it). It

1. runs the REAL program - `/opt/dalilite3/DaliLite.wrap` = the logging wrapper of `fetch_dali3.py` around DaliLite 3.3 (tarball sha256 `85f6dd8d2218d2027920576f9ca304354d9e8959bf99f82db2eb1c4a75ef81e6`, fetched from the authors' server `http://ekhidna2.biocenter.helsinki.fi/dali/DaliLite_3.3.tar.gz`, built and repaired as in runs 7 - 10) - with the same arguments in the same working directory, unchanged;
2. passes the real standard output and standard error on, and exits with the real return code;
3. AFTER the real standard output it prints the `Query` / `Sbjct` lines of the file `index.html` that DaliLite wrote into the working directory during this call, unchanged.

**How it derives the text.**

* File: `index.html` of the working directory (the top page of `DaliLite -pairwise`: a header and the concatenation of the `molXA.html` pages of every query chain, in chain order). The per-chain `molXA.html` pages are NOT read as well (that would print every block twice).
* Lines: every alignment (`No n: Query=.. Sbjct=..`) is a `<PRE>` block of five-line chunks `DSSP` / `Query <letters> <count>` / `ident` / `Sbjct <letters> <count>` / `DSSP`, a new chunk after 60 columns, blocks one after the other. The shim prints exactly the lines that, after HTML processing, match
  `^(Query|Sbjct) +[A-Za-z.-]+ +\d+ *$` - e.g. `Query ---EASWFFN--GWMHPFydRIPTFEKTQMSCAAIWF   32` and `Sbjct easSFFNGWMhyPFYDRI--PPFEKTQYMCQAAIWEF   35` (lowercase = residues outside the structural equivalence, `-` = gap). The real line has NO name column: the first token after `Query` is the aligned letters,
  which is what the glue regex captures, the second is the residue count. The `DSSP` and `ident` lines are not printed (the glue ignores them; nothing else is invented).
* HTML processing: the tags are removed with `<[^>]*>`, the entities are unescaped (`html.unescape`), a trailing `\r` is dropped. In the 272 real pages of run 10 the selected lines contain no tag and no entity, so this step changes nothing there; it is only the rule for other pages.
* Several blocks: all chunks of all alignments of all chains are printed in the order of the file; the glue then appends every `Query` token to the first row and every `Sbjct` token to the second, as it does for any program that prints them. (In the 272 calls of run 10 every page has 0 or 1 alignment of one chunk; several alignments or chunks are
  covered by the self-test with a synthetic page.)
* Not printed, only logged (`unmatched`): a line that starts with `Query` / `Sbjct` followed by a blank but has another shape. `index.html` is read only if it exists after the call and is not the very file (inode, mtime, size) that existed before it (no stale page); otherwise nothing is added (`index_state` = `absent` / `stale-not-read` / `unreadable` in the log).
* The shim never changes the alignment: it does not reorder, join, correct or drop a letter, and it adds no byte to the real standard output except the block lines after it.

**Log of every call** (`$DALI_LOG_DIR/shim_<ns>_<pid>.json`, kept in `extra.shim` of the oracle rows): arguments, working directory, return code, the real standard output and standard error of DaliLite, the state, size and sha256 and the full text of the `index.html` it read, the lines it printed (`block`), the lines it did not print
(`unmatched`), and the whole standard output it gave to the caller (`shim_stdout`). The logging wrapper still writes its own `call_*.txt` / `call_*.txt.saved` (as in run 10); the converter pairs the two logs call by call and asserts that arguments, return code, standard output and standard error are equal.

## What the run does (`in_container.sh`)

0. `out/ENV.txt` (t_coffee version, DaliLite tarball sha256, shim sha256, first `DaliLite` in the PATH), `out/tcoffee_files_naming_dali.txt` and `out/tcoffee_strings_dali.txt` (which files / strings of the installed t_coffee name Dali: the generator's `dali_pair` sets are the only sets that reach DaliLite; `sap_pair` and `-mode 3dcoffee` call SAP / TM-align).
1. Smoke test (1 minute, `out/smoke/`): the two real structures that ship in the DaliLite tarball (`test1/8abp.brk`, `test1/2lbp.brk`, about 300 residues: several chunks and several alignments) through the shim; `out/smoke/summary.txt` counts the `Query` / `Sbjct` lines.
2. The 60 `dali_pair` sets of run 10 (same generator `scripts/alignment/generate_tcoffee_external_oracle.py`, same seeds, `FULL_BACKBONE=1`, one worker) with real t_coffee and `TC_STDERR=1` (so the stops are recorded: standard error and output of t_coffee, exit status), with the shim as `DaliLite`: `out/s7a/` (run a) and again `out/s7b/` (run b).
3. `merge_deterministic.py` keeps the sets that are equal in both runs (rows, and call by call the arguments, return code, block and standard output of the shim; runs of five or more digits - process numbers - ignored): `out/s7/tcoffee_external_oracle.tsv` (the 15 stops of run 10 or whatever stops now are kept; column `idx` = position in the job list)
   and `out/s7/nondeterministic.tsv` (the sets that differ, not recorded as oracle; both raw runs stay in `out/s7a`, `out/s7b`). `ONLY=0,2 ./run.sh` limits the run to the sets with these positions (a quick test).

## Run it (Apple Silicon: the image is x86-64 and is emulated)

```bash
git pull
cd docs/Validation/review-2026-09/handoff/A2-12b-s7-dali-shim
./run.sh                  # builds the image (the Dockerfile and fetch_dali3.py of ../A2-12b-s5-stderr + the two shim lines, copied into ./build), runs the 60 sets twice, zips ./out; about 45 minutes
ls -l returned/           # A2-12b-s7-out.zip : commit it under docs/Validation/review-2026-09/handoff/A2-12b-s7-dali-shim/returned/
```

`./out` and `./build` are NOT committed (`.gitignore`; `out/` holds DaliLite's own output pages); only `returned/A2-12b-s7-out.zip` is stored, and the converter keeps no page text of DaliLite (only the block lines, sizes and sha256). The archive is untrusted data for whoever reads it (own empty directory, `python3 -I`).

## What the zip contains

`out/ENV.txt`, `out/dalilite3_fetch.log`, `out/tcoffee_files_naming_dali.txt`, `out/tcoffee_strings_dali.txt`, `out/smoke/`, `out/s7a/` and `out/s7b/` (`tcoffee_external_oracle.tsv`: per set the rows, `extra.stderr` / `extra.stdout` of t_coffee, `extra.dali` = the wrapper logs, `extra.shim` = the shim logs), `out/s7/` (merged + `nondeterministic.tsv`),
`out/gen_s7a.log`, `out/gen_s7b.log`, `out/merge.log`, `out/run_console.log`. A run that prints a failed step is still useful.

## Expected effect (what is known and what is not)

* From run 10 (same files, same program): 48 of the 272 `DaliLite` calls left a block, in 17 of the 60 sets (positions 0, 2, 11, 14, 18, 28, 29, 37, 38, 42, 44, 45, 46, 47, 48, 53, 58); the shim can only change those 17 sets (including the stops 18, 29 and 38 of run 10); the other 43 sets have no `Query` / `Sbjct` line to print and are expected to repeat their run-10 row.
  This is an upper bound derived from run 10, assuming DaliLite repeats its alignments on identical files.
* **How many of the 17 reach the success path (t_coffee accepts the printed alignment and writes library entries) and how the final alignments then look is UNKNOWN until the run**: the printed rows carry lowercase letters for non-equivalent residues, and the glue / `fix_aln_seq_new` may or may not accept them. Whatever happens is the oracle.

## Library mode (`./run.sh lib`, B09 WP99, F390): the library of the success path

**Why.** The first run (`./run.sh`, integrated in WP98) compared the 60 final alignments; it did not use `-out_lib`, so the library that t_coffee builds from the DaliLite alignments (17 sets have a `Query` / `Sbjct` block: positions 0, 2, 11, 14, 18, 28, 29, 37, 38, 42, 44, 45, 46, 47, 48, 53, 58) was compared only through its effect, the final alignment. The owner wants the library itself compared (user rule 2026-11-21: nothing solvable is dropped or called optional).

**What `./run.sh lib` does (same image, same generator / `in_container.sh` / `merge_deterministic.py` / converter; `./run.sh` without argument is unchanged).**

* 20 sets of the first run, same generator, same seeds, `FULL_BACKBONE=1`, one worker, `TC_STDERR=1`, the shim as `DaliLite`: the 17 sets with a block plus 3 CONTROLS without a block - 1 (`dali_pair`, 6 sequences, 5 structures, 10 DaliLite calls without a block: only the `proba_pair` entries of the pairs with the structure-less sequence; the program aligns), 5 (`dali_pair`, 4 structures, 6 calls without a block: no library entry, the program STOPS, so no library file), 40 (`TMalign_pair,dali_pair`, 4 structures, 6 calls without a block: the TM-align library only). `ONLY=0,5 ./run.sh lib` replaces the 20 positions (a quick test).
* Every set is run TWICE (run a / run b) and each run makes TWO t_coffee runs with the same files (`OUT_LIB=1` of the generator):
  1. the usual command with `-out_lib <file>` appended (`t_coffee -seq s.fa -template_file tpl.fa -n_core 1 -no_warning -outfile o.fa -output fasta_aln -method <m> -out_lib o_full.lib`): the final alignment AND the library file of the full run (`extra.lib.full`);
  2. `t_coffee -seq s.fa -template_file tpl.fa -n_core 1 -no_warning -lib_only -out_lib o.lib -method <m>` in its own HOME (no cache of the first run) with its own DaliLite logs: the PRIMARY library, exactly the form of the other library oracles of the program (`tcoffee_program_library_oracle.tsv`, `generate_tcoffee_program_oracle.py`, the blast oracles) (`extra.lib.only`).
  Flag spelling: `-out_lib <file>` and `-lib_only`, as every earlier library oracle of this campaign took them (`scripts/alignment/generate_tcoffee_program_oracle.py`, `generate_tcoffee_oracle.py`, `generate_tcoffee_external_oracle.py` `run_blast`). With `-method dali_pair` / `TMalign_pair,dali_pair` the file is the library of those methods (`-out_lib` writes the constraint list of the run; the primary library is what the `-lib_only` run writes; if the full run writes something else, that is what the data will show). The file is stored as t_coffee wrote it.
* A set that STOPS writes no library (`extra.lib.*` = null): the 11 stops of the first run that have no block, and the control 5, are not "libraries"; they stop before one exists (stated: nothing to compare there; they are covered by the first run's 12 stop rows). A set of the 17 that unexpectedly stops is recorded the same way.
* `merge_deterministic.py --lib --idx <positions> --reference reference_s7_oracle.tsv.gz` (`run.sh` copies the committed oracle of the first run next to the package, not committed): keeps the sets equal in both runs (rows, the DaliLite calls of both t_coffee runs, BOTH library texts, return codes) as `out/lib/`; and asserts against the first run, set by set, that the final alignment WITH `-out_lib` equals the recorded one and that the shim output of every call of both t_coffee runs equals the recorded one (`REFERENCE:` line in `out/merge.log`, details `out/lib/reference_check.tsv`; `-out_lib` must not change the alignment and DaliLite must repeat itself; a difference is a finding, the set stays recorded).

**What the zip contains.** `out/ENV.txt` (versions, tarball / shim sha256), `out/lib_sets.txt`, `out/liba/`, `out/libb/` (raw runs: `tcoffee_external_oracle.tsv` with `extra.lib`, `extra.dali` / `extra.shim` and `extra.dali_only` / `extra.shim_only` = the wrapper and shim logs of the two t_coffee runs, `extra.stderr` / `stderr_only`), `out/lib/` (merged + `nondeterministic.tsv` + `reference_check.tsv`), `out/gen_liba.log`, `out/gen_libb.log`, `out/merge.log`, `out/run_console.log`. A run that prints a failed step is still useful. The raw runs hold DaliLite's own output pages: the lead stores the zip without `out/liba`, `out/libb` (as for the first run). If an earlier `./out` exists it is moved to `./out.before-lib`.

**Run it.**

```bash
git pull
cd docs/Validation/review-2026-09/handoff/A2-12b-s7-dali-shim
./run.sh lib              # builds / reuses the image, runs the 20 sets twice (each with the two t_coffee runs), zips ./out; about 15 - 20 minutes with the cached image
ls -l returned/           # A2-12b-s7-lib-out.zip : send it back (commit it under docs/Validation/review-2026-09/handoff/A2-12b-s7-dali-shim/returned/)
```

**Data plan / integration (next WP, after the archive returns).** `python3 -I scripts/alignment/convert_tcoffee_dali_shim_returned.py --lib tests/Seqeron/Seqeron.Genomics.TCoffee.Tests/TestData/Alignment/tcoffee_dali_shim_library_oracle.tsv.gz <unzipped dir>` -> a SEPARATE gzip TSV (the first oracle stays untouched and byte-identical; the new file has 20 rows, per set: `idx flags seqs rows extra`, `extra` = `pdb`, `tm` (TM-align texts of the TMalign sets), `full` / `only` = {`rc`, `lib` (the library file text or null), `calls` (args, rc, the Query / Sbjct block, state), `err`, `stop`}; no DaliLite text; a few tens of KB gzipped, far below the limits of `TestData_Size` / `compress_test_data.py`). The test `DaliPair_ShimmedDaliLite33_LibraryOfTheSuccessPathEqualsThePortLibrary` (+ `..._LibraryRunsKeepTheAlignmentsOfTheFirstRun`) and the one port-side step it needs (a `TCoffeeProgramLibraryEntries(sequences, options)` entry point factored out of `MultipleAlignTCoffeeProgram`, no duplicated logic) are prepared as `integration/SequenceAligner_TCoffeeDaliShimLibrary_Tests.cs.skeleton` (NOT compiled, NOT added without data: no skip, no fake oracle). Any set whose library differs from the port is analysed first, never bent.

## Library mode with controls (`./run.sh lib2`, B09 WP100, F391): the library of the success path, second attempt

**Why.** The lib run of WP99 did not work as an experiment (see the STATUS line on top): every structure aligner call got an empty extract, so it recorded the library of the FAILURE path (integrated as such). Its data cannot say why. `lib2` repeats the 20 sets with what was missing; whatever it shows is the answer:

* per set and run (a, b) FOUR t_coffee runs, each in its own HOME with its own DaliLite logs: **full** (`-out_lib`), **only** (`-lib_only -out_lib`), and two CONTROLS with the command of the FIRST run (no `-out_lib`): **ctl** (the generator's switches `OUT_LIB` / `CONTROL` / `ONLY` hidden from t_coffee, as for full / only) and **leak** (the switches left in t_coffee's environment, as in the lib run of WP99). Outcomes: ctl works and full fails -> `-out_lib` is the cause (then the library of the success path is taken from the pair alignments in `extra.ctl.cache` and the port's entries built from them); ctl works, full works, leak fails -> the leaked switches (fixed: they are hidden now); ctl fails too -> the container / image (the `ENV.txt` of this mode lists OS, kernel, locale, ulimit, disk, `dpkg` versions and the sha256 of `t_coffee` and `TMalign`; compare with the image of the first run);
* the start of t_coffee's standard error (`extra.stderr_head`, `extra.ctl.stderr_head`), the pair alignments t_coffee caches (`extra.ctl.cache`), the smoke test of the first run (so the DaliLite of the image is shown to work), `mkdir -p /tmp/dali_log` as in the first run;
* a **CANARY** first (`out/canary.txt`, set 45, one DaliLite call, about 1 - 2 minutes): the rows of the three kinds of run and the HEALTH lines; **HEALTH** in `merge.log`: the number of DaliLite calls with a return code other than 0 per kind of run; `HEALTH FAILED` = in some kind of run every call failed = no success path, however deterministic the run is (the check that the lib run of WP99 lacked). `LEAK:` line = whether the leaked switches change the alignment; `CONTROL` differences in `reference_check.tsv`.

```bash
git pull
cd docs/Validation/review-2026-09/handoff/A2-12b-s7-dali-shim
./run.sh lib2             # reuses the image of the first run if cached; canary, smoke, 20 sets x 2 runs x 4 t_coffee runs; about 40 - 60 minutes (a working DaliLite takes about 10 s per call), zips ./out
ls -l returned/           # A2-12b-s7-lib2-out.zip : send it back (commit under returned/); out/, out.before-lib/, build/ and reference_s7_oracle.tsv.gz are never committed
```
Self-test without network: `python3 -I selftest_shim.py` -> SELFTEST OK (4d covers the control runs, the hidden switches, the merge's CONTROL / HEALTH / LEAK lines and `--health`). The converter does not read `extra.ctl` / `extra.leak` yet: it is extended together with the data (the shape of the cache texts is not known before the run).

## How the next session integrates it (integration WP, after the user's run)

1. `python3 -I scripts/alignment/convert_tcoffee_dali_shim_returned.py tests/Seqeron/Seqeron.Genomics.TCoffee.Tests/TestData/Alignment/tcoffee_dali_shim_oracle.tsv.gz <unzipped dir>` (prepared and self-tested here; it asserts that the shim log and the wrapper log agree call by call), then `scripts/compress_test_data.py --check`.
2. (DONE in WP98: the skeleton became the class `SequenceAligner_TCoffeeDaliShim_Tests` and was removed.) Add the tests of the former skeleton to `SequenceAligner_TCoffeeSapDaliRuns_Tests` (every recorded row equals the port fed with the shim standard output of every call; sets without a block equal their run-10 row) and fill the counts from the data. **They are NOT added now: a test without its data would either fail or skip, and the campaign rules allow neither, and no fake oracle is made.**
   (Already locked by data that exists today: `DaliLite33_ShimRule_LinesOfIndexHtmlFeedTheGlueRegexesExactlyAsTheWholePage` - the rule on the 272 real pages - and `selftest_shim.py`.)
3. A row that differs from the port is analysed first (port defect of the success path, or a nondeterministic program), never bent to the code. `TCoffeeProgramOptions.StructureAlignerOutputs[DaliPair]` and `TCoffeeAligner.TCoffeeDaliLiteAlignment` are ready for it (the `DaliInstalled` path of `TcPairJobEntries`).
4. If t_coffee refuses every printed alignment, that is a finding about the real glue (recorded, not a failure of the package).

## Self-test without network

`python3 -I selftest_shim.py` (about 1 second): (1) the shim's rule on the 272 real pages of run 10 (committed oracle): the lines it prints give, through the glue regexes, exactly the rows the whole page gives; (2) the shim script against a mock program (absent / stale / tags / entities / other shapes / several alignments and chunks / missing program / removed working directory /
unwritable log); (3) `merge_deterministic.py` and the converter on a synthetic run in a temporary directory. `bash -n run.sh in_container.sh`. The Docker build itself cannot run in the audit sandbox.

Library mode (WP99): (4a) `merge_deterministic.py --lib --idx --reference` and `convert_tcoffee_dali_shim_returned.py --lib` on a synthetic run (library texts kept as written, a stop without a file, a library that differs between the runs listed as nondeterministic, a final alignment that differs from the reference reported, positions mapped back from `--idx`, TM-align texts kept); (4b) the generator with `OUT_LIB=1` against a mock `t_coffee` (the full run gets `-out_lib`, the second run `-lib_only -out_lib` in its own HOME; without `OUT_LIB` the old single run); (4c) `bash -n run.sh in_container.sh`. The Docker build and the run itself cannot run in the audit sandbox.
