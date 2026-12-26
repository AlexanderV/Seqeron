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
| Dfam FamDB partitions (`dfam39_full.N.h5`, only for `-species` runs) | CC0 1.0 | https://www.dfam.org/releases/Dfam_3.9/families/FamDB/ (downloaded by `run.sh fetch-dfam`) |

The built image contains OSL-2.1 and AGPL-3.0 software. It is **for your own use**; do not push it to a public registry or
redistribute it. Only RepeatMasker's *output tables* for our own test sequences are committed in this repository
(`docs/Evidence/ANNOT-REPEATLIB-001/repeatmasker/`), never RepeatMasker code or library data.

## What you need

Docker (any recent Engine/Desktop, ~3 GB disk for the image; a vfs-storage daemon needs about 17 GB), internet at build time, and the library (`-species` runs need FamDB partitions in addition, see below; the image does not contain them):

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

## `-species` / taxon comparison: FamDB partitions downloaded on demand

RepeatMasker refuses `-lib` together with `-species`, so a species run does not use `Dfam-RepeatMasker.lib`: it builds its library
from the Dfam FamDB partitions. The image contains only the small **root** partition (`dfam39_full.0.h5`, 77 MB; it holds the
families of Metazoa, Vertebrata, Tetrapoda, Amniota and above). Everything below Amniota lives in other partitions, e.g.
partition 7 = Mammalia (so `-species human`), 12 = Vertebrata clades, 2 = Archelosauria, 5 = rosids ... (full list:
`Libraries/famdb` README at https://www.dfam.org/releases/Dfam_3.9/families/FamDB/README.txt). **Partitions are never baked into the
image**; `fetch-dfam` downloads them into a directory of your choice, and that directory is mounted over the container's
`/opt/RepeatMasker/Libraries/famdb`:

```bash
# what would be downloaded (sizes, md5, free-space check); nothing big is fetched
tools/repeatmasker-oracle/run.sh fetch-dfam human famdb_cache --dry-run
# download + md5-verify + decompress partition 7 (Mammalia, the one `-species human` needs); > 1 GB needs --yes
tools/repeatmasker-oracle/run.sh fetch-dfam human famdb_cache --yes          # a taxon name / NCBI id, or a partition number: ... fetch-dfam 7 famdb_cache --yes

# RepeatMasker -species human vs Seqeron (which still uses the 26,292-consensus library)
tools/repeatmasker-oracle/run.sh compare Dfam-RepeatMasker.lib --planted-seed 1 out_s1_human --famdb famdb_cache --species human
tools/repeatmasker-oracle/run.sh compare Dfam-RepeatMasker.lib brca1.fa out_brca_human --famdb famdb_cache --species human --rm-extra "-s"
tools/repeatmasker-oracle/run.sh rm-species human famdb_cache my_region.fa out_rm_human      # RepeatMasker only
rm -rf famdb_cache                                                                            # when done: give the disk back
```

What `fetch-dfam <partition|taxon> <cache-dir>` does: reads the Dfam release from the root partition of the installed RepeatMasker
(`dfam39_full.0.h5` -> `Dfam_3.9`; override with `--release`); downloads the root partition first (17 MB; needed for the taxonomy and
because the mount hides the image's copy); for a taxon runs the root partition's `famdb.py lineage -a -f semicolon <taxon>`, which prints
`<taxid>(<partition>): root;...;<taxon>`, so the partition number is looked up, not hard-coded; prints, per partition, the download size
(HTTP `Content-Length`), the unpacked size (estimated from the gzip trailer) and the published md5, and **stops with an error for anything
above 1 GB unless `--yes` is given** (`--dry-run` only prints); refuses when the free disk space in the cache directory cannot hold
download + unpacked file (`--ignore-space` overrides); downloads with `curl -C -` (**resumable**: run the same command again after an
interruption; the partial file is `<name>.gz.part`), retries, verifies the **md5 from the published `.md5` file**, decompresses with
`unpack_gz.py` (gzip CRC and size are checked) to `<name>.h5`, deletes the `.gz` and writes `<name>.h5.ok` (a finished partition is skipped next time).
It uses the User-Agent `Seqeron-review/1.0` and `HTTPS_PROXY` / the CA variables of your environment (curl). Without Docker built yet use
`SEQERON_RM_HOME=/path/to/RepeatMasker` to take `famdb.py` and the release from a local install.

Disk needs for Dfam 3.9 (measured in F75). The root partition is 17 MB packed / 77 MB unpacked. The other partitions are 3.8-10.8 GB packed
(1 = 7.8, 2 = 9.4, 3 = 7.1, 4 = 7.4, 5 = 6.6, 6 = 7.1, 7 = 8.9, 8 = 5.2, 9 = 7.1, 10 = 6.1, 11 = 8.3, 12 = 10.8, 13 = 4.7, 14 = 4.6, 15 = 8.5, 16 = 3.8 GB)
and unpack to **4x-10x** that: partition 16 (3.76 GB) became a 37.3 GB HDF5 file (9.9x); partition 7 (Mammalia, 8,899,650,659 bytes = 8.29 GiB) needs about
**60.3 GB (56.2 GiB)** unpacked (gzip stores the size only modulo 4 GiB: 185,808,264 + 14 x 2^32 = 60,315,350,408 bytes, 6.8x, measured with `gzip -dc | wc -c` in F77; F75 had counted 13 x 2^32 and wrote 56 GB; the unpacking of partition 7 ran out of disk
at 54 GB written in F75, and completed in F77 with 2.3 GB to spare). The HDF5 files are not sparse (the sparse writer saved nothing on partition 16). So plan for **about 56 GiB free for
`-species human` after the download (about 65 GiB while the `.gz` and the `.h5` coexist)**. `fetch-dfam` therefore: before the download it only knows a wide range
(3x-12x) and refuses to start when even the lower end cannot fit; after the download and the md5 check it measures the exact unpacked size (`gzip -dc | wc -c`, writes
nothing, about 4 min for 9 GB), and if the `.gz` and `.h5` cannot coexist but the `.h5` fits, it unpacks with `unpack_gz.py --punch`, which releases the already unpacked
part of the md5-verified `.gz` as it goes (peak about the unpacked size; a failure then means downloading it again). If the unpacked file cannot fit at all it stops with
the `.gz` kept, before writing anything. (The first version of this tool assumed 4.4x and tried to unpack partition 7 into 36 GiB: two attempts ended with "No space left on device".)
Download speed is limited per connection by the proxy / server (about 0.6-1 MB/s here, i.e. 2.5-4 h for partition 7; eight parallel range requests reached about 7 MB/s,
which `fetch-dfam` does not do by itself: it is one resumable stream).

**What `compare --species` compares.** RepeatMasker runs with `-species <name>` (FamDB families of that taxon, its ancestors and, for
a higher taxon, its descendants; no `-lib`), Seqeron runs with the library you pass. **The two tools therefore use different family
sets** (the FamDB species-limited set vs the 26,292-consensus library of all taxa); `comparison.json` carries a `family_sets_note` saying
so and a `family_sets` block (how many distinct RepeatMasker hit names exist in the library), and the console repeats the note. Differences in
recall, precision, family names and class labels mix the algorithm difference with the family-set difference, so family-level differences are
expected. On the planted benchmark the copies come from the 26,292-consensus library, some of which a human FamDB set does not contain, so
RepeatMasker's recall against that truth is not a sensitivity measure there. RepeatMasker is the reference tool, not ground truth.
Note: with a taxon whose descendants live in missing partitions (e.g. `-species Metazoa` with only the root partition) `famdb.py` prints a
`TypeError` traceback to stderr and RepeatMasker carries on with the families it has; for `-species human` with partition 7 present this does not occur.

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

**2026-12-23 (F75), `fetch-dfam` / `--species`:** executed here (native `SEQERON_RM_HOME` mode and, for the mount, the F74 image `rmo:compare` in a vfs `dockerd`, stopped afterwards):

* `fetch-dfam 7 <dir> --dry-run`, the `--yes` gate (refuses without it), the taxon lookup (`human` -> `9606(7)`, `Metazoa` -> `33208(0)`, unknown taxon -> error), root partition download + md5 (identical to the file in the RepeatMasker tarball), the md5 of partition 7 (8,899,650,659 bytes, `b913d578...`, verified twice), `curl -C -` resume (a 25 s interrupted download continued from 31.8 MB to 82.4 MB), the free-space gates, partition 16 (3.76 GB) end to end (download, md5, exact size 37,293,992,576 bytes, unpack 2.5 min, `famdb.py info` lists it, `lineage Fungi` reports 35,815 entries in partitions 0 and 16, `RepeatMasker -species "Saccharomyces cerevisiae"` ran on it).
* Docker volume: `run.sh compare <lib> brca1.fa out --famdb <dir> --species Metazoa` inside the container mounted `<dir>` over `/opt/RepeatMasker/Libraries/famdb`, RepeatMasker read it ("Using Master RepeatMasker Database", 358 hits, 25,908 masked bp, identical to the F74 native run) and `compare.py` wrote the `family_sets_note`. The `famdb.py` `TypeError` traceback for `-species Metazoa` with missing descendant partitions is stderr noise.
* Not completed in F75: **`-species human`** (unpacked partition 7 did not fit in that sandbox). **Done in F77 (2026-12-26)** with a native install of the same versions (RepeatMasker 4.1.9, RMBlast 2.17.1, TRF 4.09.1, HMMER 3.4; no Docker; partition downloaded with eight parallel range requests, unpacked with `unpack_gz.py --punch`, everything deleted afterwards): see `docs/Evidence/ANNOT-REPEATLIB-001-Evidence.md` section 7.5.

**Still not verified:** `./run.sh build` itself (plain `docker build` of the unmodified Dockerfile on a host with direct internet access; only the proxy-preamble variant was built; the Dockerfile only gained comments in F75); the `-species human` comparison through the Docker image (F77 ran the same RepeatMasker versions natively; the mount path was validated with `-species Metazoa`); multi-arch / Docker Desktop on macOS or Windows; building on a non-x86_64 host (the RMBlast tarball is x64-linux only).
