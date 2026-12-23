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

# RepeatMasker alone (no .NET): writes out_rm/query.fa.out; extra RepeatMasker arguments may follow, e.g. -nolow -s
tools/repeatmasker-oracle/run.sh rm Dfam-RepeatMasker.lib my_region.fa out_rm
```

`run.sh compare` mounts the repository at `/repo`, builds `docs/Evidence/ANNOT-REPEATLIB-001/repeatlib_driver` inside the
container (`dotnet build -c Release`; writes ignored `bin/`/`obj/` there), runs RepeatMasker
(`-engine rmblast -lib <lib> -nolow -no_is`; `--low` drops `-nolow`) and the driver, and writes `out_*/comparison.json`, `out_*/rm/*.out` and
`out_*/hits_seqeron.tsv`; the same summary is printed. Extra `compare.py` options are passed through, e.g.
`--rm-extra "-s"` (RepeatMasker slow search), `--threads 8`, `--rm-out <existing .out>`, `--seqeron-tsv <existing tsv>`.

Without Docker you can use the harness directly against any local RepeatMasker install:

```bash
python3 tools/repeatmasker-oracle/compare.py --lib Dfam-RepeatMasker.lib --fasta my_region.fa --workdir out --rm /path/to/RepeatMasker
python3 tools/repeatmasker-oracle/compare.py --lib Dfam-RepeatMasker.lib --fasta my_region.fa --workdir out --rm-out my_region.fa.out   # compare to a precomputed table
python3 tools/repeatmasker-oracle/mask_compare.py soft_masked.txt RM=run.out Seqeron=hits_seqeron.tsv                                   # vs a soft-masked reference
```

`-nolow` is used so RepeatMasker does not report simple repeats / low complexity, which `RepeatLibraryAnnotator` does not
annotate (measured in F74: the default masking changes the BRCA1 comparison by about 0.1 point). `-no_is` skips bacterial insertion-sequence screening.

## Output (what the numbers mean)

* `base_level_repeatmasker_as_reference`: masked bases of RepeatMasker are the reference; `test_precision` is the share of
  Seqeron's masked bases that RepeatMasker also masks, `test_recall` the share of RepeatMasker's masked bases Seqeron masks.
* `base_label_agreement_best_hit_per_base`: on bases covered by both, the best-scoring hit of each engine carries the same
  class/family label / top-level class / family name.
* `hit_level_*`: for each hit of the reference engine, the other engine's hit with the largest overlap (>= 50 % of the
  reference hit): number matched, label / name / strand agreement, median and p90 absolute start/end difference (bp).
* `vs_truth` (planted benchmark only): recall (hit coverage >= 50 % of the planted copy), recall by divergence, base
  precision, hits outside the truth, best-hit label / name correct, boundary errors, for both engines.

## What was actually executed

**2026-12-23 (F74), Docker daemon started inside the build container** (`dockerd --storage-driver=vfs --iptables=false --bridge=none`, builds with `--network=host`; the host's egress proxy needed `HTTPS_PROXY`, its CA file and an `https://` apt mirror, which were injected through a scratch copy of the Dockerfile that differs from this one only by a proxy/CA preamble; no other difference):

* `docker build --target repeatmasker` and `--target compare`: both succeeded (TRF compiles with warnings only; RMBlast and RepeatMasker download, `perl configure` and `RepeatMasker -v` pass; `COPY --from=mcr.microsoft.com/dotnet/sdk:10.0` plus `libicu74`/`libssl3` work, `dotnet build` of the driver inside the container works). No Dockerfile defect was found, so the Dockerfile is unchanged.
* `run.sh compare <lib> --planted-seed 1|2` and `run.sh compare <lib> brca1.fa`: ran in the container (`--user`, `HOME=/tmp`, repo mounted at `/repo`); the resulting `comparison.json` equals the committed F73 file in hits, base level, label agreement, hit level and vs-truth sections (seed 1: RepeatMasker 88/90, Seqeron 73/90; seed 2: 88/90, 76/90). `run.sh rm <lib> q.fa dir [RM args]` ran; its output file is `<dir>/query.fa.out` (the query is mounted as `/data/query.fa`).
* Fixes in F74: `run.sh` gained `SEQERON_RM_DOCKER_ARGS` (extra `docker run` arguments, e.g. `--network=host` or proxy variables) and extra RepeatMasker arguments after `run.sh rm <lib> <fa> <dir>`; `compare.py` gained `--low` (omit `-nolow`).
* Without a container: RepeatMasker 4.1.9 installed by hand as in the Dockerfile and run with `-s`, `-q`, default masking and `-species Metazoa` / `-species human` (results: `docs/Evidence/ANNOT-REPEATLIB-001-Evidence.md` §7.4). `mask_compare.py` must be run with `python3 mask_compare.py` (not `python3 -I`, which hides its sibling `compare.py`).

**Still not verified:** `./run.sh build` itself (plain `docker build` of the unmodified Dockerfile on a host with direct internet access; only the proxy-preamble variant was built); `-species human` and any taxon partition run (FamDB partition 7 is ~8.9 GB; the image contains only the root partition, and `-lib` cannot be combined with `-species`; to try it, add `famdb` partitions to the image yourself); multi-arch / Docker Desktop on macOS or Windows; building on a non-x86_64 host (the RMBlast tarball is x64-linux only).

**2026-12-22 (F73), earlier, no daemon:** the download URLs, the TRF build, the RMBlast/RepeatMasker configure and the RepeatMasker runs of the first comparison (`-nolow -no_is`); `bash -n` and `shellcheck` pass on `run.sh`, `hadolint` reports only warnings (unpinned apt versions, `cd` in `RUN`).
