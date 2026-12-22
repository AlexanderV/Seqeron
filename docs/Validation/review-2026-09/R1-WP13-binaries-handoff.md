# R1-WP13 hand-off: parity runs against the real TRF 4.10 and MUMmer 4 `mgaps` binaries (A12-7)

**Status (R16-WP1):** section 1 (`mgaps`) is superseded: apt `mummer` 3.23 provides a real `mgaps` that the review runs directly (B10.md F903, A23-3); the TRF part ran against the apt build TRF 4.09.1 (F900, 432/432 rows). Still container-only: TRF 4.10 (apt has 4.09.1). The text below is kept as written for the commands.

**For:** a human in an environment where building and running a downloaded C/C++ tool is allowed.
**Why a hand-off:** the review sandbox refused to build the cloned TRF and MUMmer sources (twice: B10 U3 for TRF, U4 for `mgaps`),
and the instructions for this WP forbid retrying or working around that. Until this package is executed, TRF and `mgaps` parity of
`GenomeAssemblyAnalyzer.FindTandemRepeats` (via `RepeatFinder.FindApproximateTandemRepeats`) and `FindSyntenicBlocks`
(`MgapsClusterer`) rests on **literal ports of the published source** plus the independent oracles listed in the Evidence files
(`ASSEMBLY-REPEAT-001-Evidence.md`, `ASSEMBLY-COMPARE-001-Evidence.md`). Nothing below has been run by the review.

Everything runs through one helper, `tools/review/oracles/B10/binaries_handoff_compare.py` (Python 3, standard library only; run with
`python3 -I`). It reuses the deterministic generators of the existing oracles (`compare_oracle.py`, `repeat_trf_wdp_oracle.py`).

## 1. MUMmer 4 `mgaps`

Build (MUMmer 4.0.x release tarball or the `mummer4/mummer` repository, tag of your choice; record it):

```bash
git clone https://github.com/mummer4/mummer.git && cd mummer && git rev-parse HEAD   # record the commit
autoreconf -fi && ./configure --prefix="$PWD/_inst" && make -j4 && make install
ls _inst/libexec/mummer/mgaps        # mgaps is a pkglibexec program (Makefile.am: pkglibexec_PROGRAMS += mgaps ...)
```

(With a release tarball `mummer-4.0.x.tar.gz`: `./configure --prefix=... && make && make install`; `mgaps` is then in
`<prefix>/libexec/mummer/`.)

Options as nucmer passes them (`scripts/nucmer_ori.pl` line 347: `mgaps -l $clus -s $gap -d $ddiff -f $dfrac`; the C++ driver
`src/umd/nucmer_main.cc` maps `-c`→min_output_score, `-g`→max_separation, `-D`→fixed_separation, `-d`→separation_factor):
`mgaps -l 65 -s 90 -d 5 -f 0.12` (nucmer defaults `-c 65 -g 90 -D 5 -d 0.12`, `Use_Extents` false = no `-e`).

Inputs (deterministic, SEED 5, N 200; brute-force MUMs of length >= 12 between a random sequence and a mutated / inserted copy,
written in `mummer` output format: `> label` then `refStart queryStart length`, **1-based**):

```bash
OUT=/path/to/work/mgaps_parity
python3 -I tools/review/oracles/B10/binaries_handoff_compare.py mgaps-gen 5 200 "$OUT"
python3 -I tools/review/oracles/B10/binaries_handoff_compare.py mgaps-run "$OUT" /path/to/_inst/libexec/mummer/mgaps
python3 -I tools/review/oracles/B10/binaries_handoff_compare.py mgaps-cmp "$OUT"
```

Expected output (success): `mgaps cases identical 200 different 0`. The comparison parses the binary's printed clusters
(`Print_Cluster` prints `Start1+Simple_Adj`, `Start2+Simple_Adj`, `Len-Simple_Adj`, first match unadjusted) and compares them, as
ordered lists per cluster, with `compare_oracle.mgaps` (the literal Python port that the C# `MgapsClusterer` is checked against on
600/600 cases). A `DIFF case i expected ... got ...` line identifies a case; send that `mgaps_in_i.txt` and the binary output back.
Repeat with other seeds (e.g. 6..10) and optionally `mgaps -e` / other `-l -s -d -f` to widen coverage (edit `MGAPS_ARGS` and the
`co.mgaps(...)` call in `mgaps_gen` accordingly; `-e` has no oracle switch, so skip it).

Optional end-to-end check with the real `nucmer --mumreference -l 20 -c 65 --noextend` on `compare_oracle.py gen N SEED > cases.json`
(each case: `a1` = reference records, `a2` = query records, `minBlock`, `l`; write FASTA files, run nucmer, convert the delta
anchors with `show-coords -r -T -H`) is expected to reproduce `cases[i]['blocks']` only when the reference has no `N` (nucmer 4
replaces `n` in the reference by random bases, `src/umd/nucmer.cc` `replace_n_random_letter`; the library never matches non-ACGT, as
`mummer -n`). `--noextend` blocks are the cluster spans (first anchor start .. last anchor end).

## 2. TRF 4.10

Build (Benson-Genomics-Lab/TRF, release 4.10.0; record the tag / commit):

```bash
git clone https://github.com/Benson-Genomics-Lab/TRF.git && cd TRF && git checkout v4.10.0 && git rev-parse HEAD
mkdir build && cd build && ../configure && make -j4        # produces src/trf (binary name may be trf or trf410.*)
```

(The release page also lists the source tarball; use whichever builds on your platform. Command line, TRF 4.10 README:
`trf File Match Mismatch Delta PM PI Minscore MaxPeriod [options]`; `-d` writes the data file `File.M.X.G.PM.PI.Minscore.MaxPeriod.dat`,
`-h` suppresses HTML, `-r` keeps redundant repeats; the library's default is the redundancy-eliminated output, i.e. no `-r`.)

Inputs: 300 deterministic flanked repeat arrays with the six non-default Match/Mismatch/Delta sets of the R1-WP10 oracle
(`repeat_trf_wdp_oracle.gen_params`), PM 80, PI 10, Minscore 50, MaxPeriod 500:

```bash
OUT=/path/to/work/trf_parity
python3 -I tools/review/oracles/B10/binaries_handoff_compare.py trf-gen 11 300 "$OUT"      # trf_<i>.fa + trf_cases.json
python3 -I tools/review/oracles/B10/binaries_handoff_compare.py trf-run "$OUT" /path/to/TRF/build/src/trf
```

Seqeron side (produces `got.json`): for each case `i` run `GenomeAssemblyAnalyzer.FindTandemRepeats` (C#) or the MCP tool
`find_tandem_repeats` with the case's own parameters (`trf_cases.json[i]`: `M` = `match`, `X` = `mismatch`, `G` = `indel`;
`matchProbability` 80, `indelProbability` 10, `minScore` 50, `maxUnitLength` 500, `minUnitLength` 2, `minCopies` 0 = TRF's own output,
`keepRedundant` false) on `seqs[0]`, and write one JSON list per case, in case order, of rows
`[start0, end0, consensus, copies, purity, score]` (0-based inclusive `Start`/`End`, `Unit`, `Copies`, `Purity`, `Score`; the score is
the WDP alignment score; if the public record does not expose it, compute it with `repeat_trf_wdp_oracle.wdp_score` or use
`RepeatFinder.FindApproximateTandemRepeats` directly, which returns the TRF row fields):

```bash
python3 -I tools/review/oracles/B10/binaries_handoff_compare.py trf-cmp "$OUT" got.json
```

Expected output format: `TRF rows <n> reproduced <m>` plus one `case i TRF row not reproduced: {...}` line per unmatched row
(row = TRF `.dat` columns start-1, end-1, period, copies, consensus, PM, PI, score). Success criterion (the previous compiled-TRF
parity, REP-APPROX-001, was 99.8-100 % of rows identical on 700 random sequences at the default 2/7/7): >= 99 % reproduced
(consensus compared up to rotation), with any misses having consensus size > 20 (TRF's narrow-band WDP) or listed individually.
Please return: the TRF commit/tag, `trf` version banner, the counts, and the `not reproduced` lines (if any).

## 3. Integration after execution

If the counts match: add a dated "binary parity" addendum to `docs/Evidence/ASSEMBLY-REPEAT-001-Evidence.md` and
`ASSEMBLY-COMPARE-001-Evidence.md` (tool commit, counts, seeds) and drop the "rests on the literal port" sentences. If a mismatch
shows, open a finding with the reproducing case (`mgaps_in_i.txt` / `trf_i.fa` + parameters) before changing any code.
