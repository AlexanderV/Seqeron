# RepeatMasker oracle for `RepeatLibraryAnnotator` (ANNOT-REPEATLIB-001)

Runs real RepeatMasker (RMBlast engine, with a library you supply) next to Seqeron's `RepeatLibraryAnnotator` on the same
FASTA and prints how well they agree: base-level agreement, hit-level agreement, boundary error, class/family label
agreement, and (for the planted-copy benchmark) recall and precision against the known truth.

Nothing licensed is stored in this repository. The `Dockerfile` downloads every tool from its upstream release URL when you
build the image; the library file (`Dfam-RepeatMasker.lib`) is downloaded by you.

## Licences and redistribution

| Component | Licence | Obtained from |
|---|---|---|
| RepeatMasker 4.1.9 | Open Software License 2.1 | https://www.repeatmasker.org/RepeatMasker/ |
| RMBlast 2.17.1 | public domain (NCBI BLAST+ with the RepeatMasker patch) | https://www.repeatmasker.org/rmblast/ |
| TRF 4.09.1 (Tandem Repeats Finder) | AGPL-3.0 | https://github.com/Benson-Genomics-Lab/TRF |
| HMMER 3.4 | BSD-3-Clause | Ubuntu package `hmmer` |
| Dfam / `Dfam-RepeatMasker.lib` | CC0 1.0 | https://www.dfam.org/releases/current/families/ |

The built image contains OSL-2.1 and AGPL-3.0 software. It is **for your own use**; do not push it to a public registry or
redistribute it. Only RepeatMasker's *output tables* for our own test sequences are committed in this repository
(`docs/Evidence/ANNOT-REPEATLIB-001/repeatmasker/`), never RepeatMasker code or library data.

## What you need

Docker (any recent Engine/Desktop, ~3 GB disk for the image), internet at build time, and the library:

```bash
curl -LO https://www.dfam.org/releases/current/families/Dfam-RepeatMasker.lib.gz   # 15.8 MB
gunzip Dfam-RepeatMasker.lib.gz                                                     # plain FASTA (gzip is also accepted by Seqeron, not by RepeatMasker)
```

## Build and run

From the repository root:

```bash
tools/repeatmasker-oracle/run.sh build                      # builds image seqeron-repeatmasker-oracle:4.1.9 (target 'compare')

# 1. the F69 planted-copy benchmark (90 mutated Dfam fragments in ~120 kb random sequence), seed 1 or 2
tools/repeatmasker-oracle/run.sh compare Dfam-RepeatMasker.lib --planted-seed 1 out_seed1

# 2. any FASTA of your own (one sequence per FASTA: hits are compared by position only)
tools/repeatmasker-oracle/run.sh compare Dfam-RepeatMasker.lib my_region.fa out_region

# RepeatMasker alone (no .NET): writes out_rm/my_region.fa.out
tools/repeatmasker-oracle/run.sh rm Dfam-RepeatMasker.lib my_region.fa out_rm
```

`run.sh compare` mounts the repository at `/repo`, builds `docs/Evidence/ANNOT-REPEATLIB-001/repeatlib_driver` inside the
container (`dotnet build -c Release`; writes ignored `bin/`/`obj/` there), runs RepeatMasker
(`-engine rmblast -lib <lib> -nolow -no_is`) and the driver, and writes `out_*/comparison.json`, `out_*/rm/*.out` and
`out_*/hits_seqeron.tsv`; the same summary is printed. Extra `compare.py` options are passed through, e.g.
`--rm-extra "-s"` (RepeatMasker slow search), `--threads 8`, `--rm-out <existing .out>`, `--seqeron-tsv <existing tsv>`.

Without Docker you can use the harness directly against any local RepeatMasker install:

```bash
python3 tools/repeatmasker-oracle/compare.py --lib Dfam-RepeatMasker.lib --fasta my_region.fa --workdir out --rm /path/to/RepeatMasker
python3 tools/repeatmasker-oracle/compare.py --lib Dfam-RepeatMasker.lib --fasta my_region.fa --workdir out --rm-out my_region.fa.out   # compare to a precomputed table
python3 tools/repeatmasker-oracle/mask_compare.py soft_masked.txt RM=run.out Seqeron=hits_seqeron.tsv                                   # vs a soft-masked reference
```

`-nolow` is used so RepeatMasker does not report simple repeats / low complexity, which `RepeatLibraryAnnotator` does not
annotate. `-no_is` skips bacterial insertion-sequence screening.

## Output (what the numbers mean)

* `base_level_repeatmasker_as_reference`: masked bases of RepeatMasker are the reference; `test_precision` is the share of
  Seqeron's masked bases that RepeatMasker also masks, `test_recall` the share of RepeatMasker's masked bases Seqeron masks.
* `base_label_agreement_best_hit_per_base`: on bases covered by both, the best-scoring hit of each engine carries the same
  class/family label / top-level class / family name.
* `hit_level_*`: for each hit of the reference engine, the other engine's hit with the largest overlap (>= 50 % of the
  reference hit): number matched, label / name / strand agreement, median and p90 absolute start/end difference (bp).
* `vs_truth` (planted benchmark only): recall (hit coverage >= 50 % of the planted copy), recall by divergence, base
  precision, hits outside the truth, best-hit label / name correct, boundary errors, for both engines.

## What was actually executed (2026-12-22, build container: Ubuntu 24.04, no Docker daemon)

Executed: the download URLs of every component resolve and the files download; TRF 4.09.1 was built from source with
`./configure && make`; RMBlast 2.17.1, RepeatMasker 4.1.9 were unpacked and `perl configure -trf_prgm ... -rmblast_dir ...
-hmmer_dir /usr/bin -default_search_engine rmblast` was run exactly as in the Dockerfile; `RepeatMasker -v` printed `4.1.9`;
RepeatMasker was run on both planted benchmarks and the BRCA1 region (numbers: `docs/Evidence/ANNOT-REPEATLIB-001-Evidence.md` §7);
`compare.py` ran end to end on those inputs (it reproduced the F69 Seqeron numbers 73/90 and 76/90 exactly); `bash -n` and
`shellcheck` pass on `run.sh`, `hadolint` reports only warnings (unpinned apt versions, `cd` in `RUN`) on the `Dockerfile`.

**Not executed:** `docker build` and `docker run` (no Docker daemon in the build container), therefore the image itself,
the `compare` target (`COPY --from=mcr.microsoft.com/dotnet/sdk:10.0` of the .NET SDK into Ubuntu 24.04, `libicu74`/`libssl3`)
and `run.sh compare` / `run.sh rm` with containers are untested. The install steps in the Dockerfile were run by hand
on the same OS (Ubuntu 24.04, perl 5.38.2) as the base image, so the `repeatmasker` target is expected to build; the
`compare` target is the part most likely to need a small fix. Please report the first error you see.
