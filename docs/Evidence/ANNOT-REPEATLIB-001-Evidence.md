# ANNOT-REPEATLIB-001 — Evidence: repeat-library parsing and library-based repeat annotation

**Test Unit ID:** ANNOT-REPEATLIB-001 (B11 F69, owner decision 2026-12-21: Dfam is *not* embedded; the caller passes a local `Dfam-RepeatMasker.lib` / Dfam EMBL path)
**Date:** 2026-12-21

## 1. Sources opened

| Source | What was read |
|---|---|
| https://www.dfam.org/releases/current/relnotes.txt §11 | Dfam is CC0 1.0 ("no copyright"); file list (`Dfam-curated_only-1.embl.gz`, …) |
| https://www.dfam.org/releases/current/families/ (directory listing + `README.txt`) | `Dfam-RepeatMasker.lib.gz` 15,809,808 bytes (Dfam 3.9 version, "deprecated support file"), `Dfam-curated_only-1.embl.gz` 30.9 MB, `Dfam-1.embl.gz` 4.5 GB (not downloaded), HMM files (not used) |
| `Dfam-RepeatMasker.lib.gz` (downloaded for local testing only, **not committed**) | 26,292 records, 51,089,915 bp, longest 33,619 bp, 10,920 headers with `[S:…]`; headers `>5S#rRNA @Vertebrata_vertebrates [S:40,50]`, `>7SLRNA#SINE/Alu @Vertebrata_vertebrates [S:35,40,50,85]`, `>MarMar-5.1098#LTR @Marmota_marmota [S:40,50]`, 5,889 `Unknown`, 2,815 `LTR/ERV1`, 1,945 `LINE/L1` |
| First 60 kB of `Dfam-curated_only-1.embl.gz` (HTTP range request) | `CC` licence block (CC0, release Dfam_4.0 2026-05-22), then records `ID DF000000001; SV 4; linear; DNA; STD; UNC; 262 BP.`, `NM MIR`, `AC DF000000001;`, `DE`, `KW SINE/MIR.`, `OS Mammalia`, `OC`, `RN/RA/RT/RL`, `CC … RepeatMasker Annotations: Type: SINE SubType: MIR …`, `SQ Sequence 262 BP; …` + 60-column blocks with trailing counts, `//` |
| `userman.txt` | EMBL field list of the Dfam flat files |
| RepeatMasker 4.x `RepeatMasker` script (raw GitHub) | `-cutoff` default 225 for `-lib`; `general_search_parameters`: `minscore 225`, `minmatch 8/9/11/13`, matrix `20p##g`, `gap_initValue −30`, `ins/del_gap_ext −6/−5`, `bandwidth 14`, `masklevel 90`; `Matrices/ncbi/nt/20p43g.matrix` (diagonal +9…+10, transitions −2…−8, transversions −15…−17) |
| phrap / cross_match documentation | `-masklevel 80`: "a match is reported only if at least (100 − masklevel)% of the bases in its domain are not contained within the domain of any higher-scoring match" |

## 2. Reference tools

| Tool | Status |
|---|---|
| RepeatMasker 4.1.9 + RMBlast 2.17.1 + TRF 4.09.1 + HMMER 3.4 | **Obtained and run (F73, 2026-12-22)** from the upstream release URLs (www.repeatmasker.org tarballs, TRF source tag from github.com, `apt hmmer`, `libtext-soundex-perl`, `pip h5py`), installed under a scratch directory; `-engine rmblast -lib Dfam-RepeatMasker.lib -nolow -no_is`. Results in §7. (F69 originally could not install it: it was looked for as an apt/conda package; the tarballs were reachable.) |
| NCBI BLAST+ 2.12.0 `blastn` | `apt install ncbi-blast+`; run as `-task blastn -word_size 11 -reward 2 -penalty -3 -gapopen 5 -gapextend 2 -dust no -evalue 1e-5` against the same library (`makeblastdb`). |
| Biopython 1.88 `PairwiseAligner` (local, match 9, mismatch −12, open −30, extend −5 = `GapOpen + k·GapExtend`) | Exhaustive Smith-Waterman oracle for each planted copy (true consensus, both strands, ±300 bp window). |
| Ensembl REST soft-masked GRCh38 chr17:43,044,295–43,144,295 (BRCA1 locus) | Ensembl's own repeat mask (RepeatMasker + dust/TRF; other library release than Dfam 3.9). |

## 3. Planted-copy benchmark (`repeatlib_compare.py`, full 26,292-consensus library)

90 copies per run (45 random library consensuses × 2 divergences, fragments 150–1,200 bp, random strand, substitutions ts:tv 2:1 + indels at d/8, divergence 5–30 %), planted in ~120 kb random background (GC 41 %). A copy counts as recovered when ≥ 50 % of its span is covered by hits. Results: `ANNOT-REPEATLIB-001/result_planted_seed1.json`, `…seed2.json`.

| | seed 1 | seed 2 |
|---|---|---|
| query | 127,782 bp | 119,612 bp |
| **recall**, Seqeron seeded (default k = 11, prune) | **73/90** | **76/90** |
| recall by divergence 5/10/15/20/25/30 % | 10/10, 13/13, 13/13, 18/18, 15/24, 4/12 | 14/14, 14/14, 17/17, 11/13, 10/16, 10/16 |
| recall, blastn (word 11, E ≤ 1e-5) | 83/90 | 83/90 |
| copies a full Smith-Waterman scan detects (oracle score ≥ 225 in the ±300 bp window) | 89/90 | 89/90 |
| recall of those 89 | 73/89 | 76/89 |
| base precision (hit bases inside planted copies) | 99.49 % (0 hits outside) | 99.56 % (0 outside) |
| best-hit **class/family label** correct among recovered | 73/73 | 75/76 |
| best-hit exact family **name** correct (sibling subfamilies are near-identical consensuses) | 57/73 prune, 66/73 no prune; blastn 74/83 | 63/76 prune, 69/76 no prune; blastn 79/83 |
| median / p90 \|start error\| (bp) | 1 / 12 | 2 / 26 |
| median / p90 \|end error\| (bp) | 1 / 37 | 1 / 22 |
| hit score = Biopython SW score of the same family | 49/57 equal, 8 lower (max −668) | 56/64 equal, 8 lower (max −2013) |
| time, Seqeron prune / no prune / blastn | 6.8 s / 21.1 s / 0.8 s | 7.0 s / 14.4 s / 0.8 s |

Reading: precision is ≈ 99.5 %, boundaries are within ~1 bp at the median; recall equals the Smith-Waterman oracle up to ≈ 20 % divergence and falls at 25–30 % because the 11-mer seeding (≥ 2 seeds, ≥ 25 seeded bases) never nominates the region (blastn with word 11 and a different scoring recovers 83). The 8 hits scoring below the Biopython score are alignments cut where seeds are sparse (flanks / gaps beyond the doubled-window expansion). The cost of `PruneDominated` is the naming of sibling subfamilies, not the class/family label.

Seed-length sweep (`repeatlib_sweep.py`, seed 1, MinSeedHits 2–3, prune margin 3): k = 11 → 73/90 in 6.4 s; k = 10 → 77/90 in 19 s; k = 9 → 81/90 in 473 s. The default stays k = 11 (speed); `SeedLength` is a parameter.

## 4. Real human sequence (100 kb, Alu/L1-rich, BRCA1 locus) vs Ensembl's mask

Base level, the Ensembl soft-mask (54,772 of 100,001 bp; includes simple repeats and low complexity, which this method does not annotate) taken as the reference:

| | masked bp | TP | FP | FN | precision | recall |
|---|---|---|---|---|---|---|
| Seqeron (default, 225 hits) | 45,794 | 45,344 | 450 | 9,428 | 99.0 % | 82.8 % |
| blastn (same library, E ≤ 1e-5) | 47,965 | 46,950 | 1,015 | 7,822 | 97.9 % | 85.7 % |

Seqeron and blastn masks overlap in 45,092 bp (Seqeron-only 702, blastn-only 2,873). Without pruning (measured before the window-expansion step, so approximate): 251 hits, 46,688 bp masked, TP 45,653 (FP 1,035), 152 s versus 25–30 s with pruning. This is agreement with a different tool and library release, not a validation of RepeatMasker equivalence.

## 5. What could not be verified

- ~~Equivalence with RepeatMasker~~: measured in §7 (F73) on the same benchmark; not claimed as identical (GC-dependent matrices, CpG adjustment and iterative excision are not implemented), the agreement numbers are in §7. Not measured: RepeatMasker with a Dfam FamDB taxon partition (`-species`), only the supplied `Dfam-RepeatMasker.lib`; the Docker image of `tools/repeatmasker-oracle/` was written but not built (no Docker daemon in the build container).
- `Dfam-curated_only-1.embl` was parsed only from its first 60 kB (the two sample records and the licence block are the unit-test shape); the full file (30.9 MB gz) was not downloaded.
- Sensitivity at > 25 % divergence (see above), and any library other than the Dfam 3.9 RepeatMasker library.

## 6. Reproduction

```
python3 docs/Evidence/ANNOT-REPEATLIB-001/repeatlib_compare.py <Dfam-RepeatMasker.lib> <workdir> <repeatlib_driver.dll> <seed>
python3 docs/Evidence/ANNOT-REPEATLIB-001/repeatlib_sweep.py <lib> <workdir> <driver.dll> "11,2,3" "10,2,3"
```
`repeatlib_driver/` is a small console project (not in `Seqeron.sln`) calling `RepeatLibrary.Load` + `RepeatLibraryAnnotator.AnnotateRepeats`. The library file is never committed.

## 7. RepeatMasker comparison (F73, 2026-12-22)

Tool: RepeatMasker 4.1.9, RMBlast 2.17.1, TRF 4.09.1, library `Dfam-RepeatMasker.lib` (the same 26,292 consensuses), `RepeatMasker -engine rmblast -lib <lib> -pa 4 -nolow -no_is` (default cutoff 225, default scoring, no `-s`). Harness: `tools/repeatmasker-oracle/compare.py`; RepeatMasker's own output tables (our test sequences only) are committed in `ANNOT-REPEATLIB-001/repeatmasker/` (`*.rm.out`, `comparison_*.json`). The harness reproduced the F69 Seqeron results exactly (73/90 seed 1, 76/90 seed 2, 45,794 masked bp on BRCA1).

### 7.1 Planted-copy benchmark (same seeds and sequences as §3)

| | seed 1 | seed 2 |
|---|---|---|
| hits RepeatMasker / Seqeron | 90 / 75 | 92 / 80 |
| **recall vs truth** RepeatMasker / Seqeron | **88/90** / 73/90 | **88/90** / 76/90 |
| recall at 25 % / 30 % divergence, RepeatMasker | 24/24, 10/12 | 16/16, 14/16 |
| recall at 25 % / 30 % divergence, Seqeron | 15/24, 4/12 | 10/16, 10/16 |
| recall up to 20 % divergence, RepeatMasker / Seqeron | 100 % / 100 % | 100 % / 11/13 at 20 %, else 100 % |
| base precision vs truth, RepeatMasker / Seqeron | 99.11 % / 99.49 % | 98.60 % / 99.56 % |
| hits outside the planted copies, RepeatMasker / Seqeron | 0 / 0 | 2 / 0 |
| best-hit class/family label correct, RepeatMasker / Seqeron | 86/88 / 73/73 | 88/88 / 75/76 |
| best-hit exact family name correct, RepeatMasker / Seqeron | 73/88 / 57/73 | 84/88 / 63/76 |
| median \|start\|,\|end\| error vs truth, RepeatMasker / Seqeron (bp) | 1,1 / 1,1 | 1,1 / 2,1 |
| **Seqeron vs RepeatMasker, base level** (RepeatMasker = reference) | precision 99.85 %, recall 83.95 %, Jaccard 0.838 | precision 99.76 %, recall 82.75 %, Jaccard 0.826 |
| Seqeron hits matched by a RepeatMasker hit (overlap >= 50 %) | 75/75 | 79/80 |
| RepeatMasker hits matched by a Seqeron hit | 75/90 | 77/92 |
| class/family label agreement of matched hits (Seqeron as reference) | 75/75 | 77/79 |
| best hit per shared base: same class/family label / same top-level class / same family name | 99.96 % / 100 % / 71.8 % | 99.11 % / 99.41 % / 84.0 % |
| boundary difference of matched hits, median start/end; p90 start/end (bp) | 0/0; 31/30 (Seqeron ref.) | 0/0; 96/28 |
| time (4 threads RepeatMasker, 1 thread Seqeron) | 30.5 s / 7.7 s | 19.9 s / 6.3 s |

### 7.2 Real sequence: BRCA1 locus, GRCh38 chr17:43,044,295-43,144,295 (100,001 bp)

| | masked bp | precision | recall | vs |
|---|---|---|---|---|
| Seqeron vs RepeatMasker (`-nolow`, 54,347 bp, 343 hits) | 45,794 (224 hits) | 99.17 % | 83.56 % | RepeatMasker mask |
| RepeatMasker `-nolow` vs Ensembl soft-mask (54,772 bp) | 54,347 | 94.15 % | 93.42 % | Ensembl mask |
| RepeatMasker default (with simple/low complexity, 19 such lines) vs Ensembl | 54,543 | 94.35 % | 93.95 % | Ensembl mask |
| Seqeron vs Ensembl (reproduces §4) | 45,794 | 99.02 % | 82.79 % | Ensembl mask |

Hit level (343 RepeatMasker hits; 224 Seqeron hits): 270 RepeatMasker hits have a Seqeron hit over >= 50 % of their length; matched hits: strand agree 219/270, class/family label agree 136/270, family name agree 66/270, median boundary difference 18.5 bp (p90 192 / 155) with RepeatMasker as reference; per shared base the best-scoring hits carry the same class/family label on 83.9 %, the same top-level class on 86.2 %, the same family name on 37.7 %. The hit-level label figure is low because RepeatMasker reports many nested and fragmentary hits of one element (Alu/L1 pieces) where Seqeron reports one resolved hit; a base-level reading is the fairer one.

The bases RepeatMasker masks and Seqeron does not (8.5 kb of 54.3 kb) sit in diverged copies: by RepeatMasker's own divergence column, 3.2 % of the bases of hits at <= 15 % divergence are missed by Seqeron, 17.1 % at 15-25 %, 40.8 % at > 25 %. That matches the planted benchmark: the 11-mer seeding, not the alignment, is the loss.

### 7.3 Reading

* Agreement: where both engines find a copy they agree on the position (median boundary difference 0 bp; p90 30-100 bp, mostly flank trimming), the strand (74/75, 75/75, 79/79), and the class/family (99-100 % of shared bases on the planted data); Seqeron's base precision against RepeatMasker is 99.2-99.9 %.
* Not equivalent: RepeatMasker finds more. Recall on planted copies is 88/90 against 73/90 and 76/90, the gap being all at >= 20-30 % divergence (RMBlast seeds and scores differently from our k = 11 seeding with a flat match/mismatch matrix; the §3 sweep shows seed length drives our recall; the cause inside RepeatMasker was not dissected). On real human DNA Seqeron recovers 83.6 % of RepeatMasker's masked bases at 99.2 % precision.
* Family names differ more often than classes (sibling subfamilies with near-identical consensuses; RepeatMasker also has 15 of 88 wrong names on seed 1), so a family *name* comparison is not a meaningful oracle, the class/family label is.
* Scope not compared in F73 (done in F74, §7.4, except as stated there): simple repeats and low complexity, `-species`, `-s` / `-q`; still not compared: divergence (Kimura) output, RepeatMasker's GC-adjusted matrix choice, a `-species human` run with the Dfam taxon partition (not fetchable, §7.4).

### 7.4 F74 (2026-12-23): Docker build/run, `-s` / `-q`, default simple-repeat masking, `-species`

All variants use the same library (`-lib Dfam-RepeatMasker.lib`), `-engine rmblast -no_is -pa 4`, the same planted sequences (seeds 1, 2) and BRCA1 region; Seqeron's hits are unchanged (§7.1-7.2). RepeatMasker is the reference, not ground truth; nothing in `RepeatLibraryAnnotator` was tuned to it. Tables: `docs/Evidence/ANNOT-REPEATLIB-001/repeatmasker/*.rm_{low,s,q}.out`, `*.rm_species_Metazoa.out`, `comparison_variants_F74.json`.

| RepeatMasker run | seed 1: RM recall vs truth / RM base precision / hits outside truth | seed 2: same | BRCA1: RM masked bp | Seqeron recall / precision vs that RM mask (seed 1, seed 2, BRCA1) | RM vs Ensembl soft-mask (BRCA1): recall / precision |
|---|---|---|---|---|---|
| `-nolow` (F73) | 88/90, 99.11 %, 0 | 88/90, 98.60 %, 2 | 54,347 | 83.95 / 99.85, 82.75 / 99.76, 83.56 / 99.17 % | 93.42 / 94.15 % |
| default (no `-nolow`: simple repeats + low complexity) | 88/90, 99.11 %, 0 | 88/90, 98.61 %, 2 | 54,543 (+19 simple/low lines, 828 bp) | 83.95 / 99.85, 82.78 / 99.96, 83.48 / 99.43 % | 93.95 / 94.35 % |
| `-q` (quick) | 86/90, 99.19 %, 0 | 86/90, 98.63 %, 2 | 52,966 | 85.00 / 99.81, 83.58 / 99.76, 85.61 / 99.02 % | 92.09 / 95.23 % |
| `-s` (slow) | **90/90**, 98.94 %, 1 | **90/90**, 98.48 %, 3 | 55,182 | 82.69 / 99.85, 82.05 / 99.91, 82.32 / 99.20 % | 94.30 / 93.60 % |
| Seqeron (for reference) | 73/90, 99.49 % | 76/90, 99.56 % | 45,794 | - | 82.79 / 99.02 % |

* Simple repeats / low complexity (default masking): on the planted data (random sequence) RepeatMasker adds no hit on seed 1 (90 hits, as `-nolow`) and one on seed 2 (93 vs 92); on BRCA1 they add 19 lines / 828 bp, of which only ~200 bp are not already inside a repeat hit. Seqeron's recall against the default mask is 83.48 % (vs 83.56 % with `-nolow`), so the "not annotated" simple/low-complexity part explains about 0.1 percentage point of the gap, not the 16-17 %; and RepeatMasker's default mask agrees with Ensembl's soft-mask slightly better (93.95 / 94.35 %) than `-nolow` does (93.42 / 94.15 %). The gap is overwhelmingly diverged copies, as in §7.2.
* Sensitivity: `-s` recovers the two planted copies at 30 % divergence per seed that default RepeatMasker misses (90/90 on both seeds) at the cost of 1 extra outside-truth hit on each seed and about 1.5x time; `-q` loses 2 copies (86/90) and 3 % of the masked bases on BRCA1. Seqeron's recall against RepeatMasker moves with RepeatMasker's sensitivity (82.1-85.6 %), i.e. Seqeron is closest to `-q`, further from `-s`. Label agreement of shared bases (best hit per base) on BRCA1: 86.5 % (`-q`), 81.5 % (default), 81.9 % (`-s`); planted: 98.9-100 % for all.
* Label disagreement on BRCA1 (7,178 shared bases with a different top-level class): the largest groups are RepeatMasker's best-scoring hit being `SVA_A`/`SVA_C` (Retroposon/SVA) over an Alu-like stretch where Seqeron's resolved best hit is an Alu (about 2,500 bp), plus fragmentary ERVK / satellite hits over short Alu-like segments. The SVA element contains an Alu-like domain, so this is an overlap-resolution difference between two homologous labels, not a mislabelled copy; no sourced defect was found in `RepeatLibraryAnnotator` (no code change in F74).
* `-species`: RepeatMasker 4.1.9 refuses `-lib` together with `-species` ("The custom library (-lib) option may not be combined with the species (-species) option"), so a species run uses FamDB, not the Dfam-RepeatMasker.lib file. `-species human` needs FamDB partition 7 (`dfam39_full.7.h5.gz`, 8,899,650,659 bytes by HTTP HEAD; not downloaded); the tarball only contains partition 0 (root, 237 consensi), and RepeatMasker stops with "Taxon "human" is in partition 7 ... this partition is absent". Measured instead with the available partition: `-species Metazoa -nolow` (root-partition families only): no repeats in either planted sequence (their copies come from the 26,292-consensus library, not the root partition); on BRCA1 25,908 bp masked (47.3 % of Ensembl's mask, precision 99.9 %), 354 of the 360 hits being `7SLRNA` (srpRNA), i.e. Alu elements labelled by their 7SL ancestor because the primate Alu families live in the missing partition. A full-taxon comparison (human-specific families, taxon-restricted search) is therefore **not done**; it needs a ~9 GB download.
* Docker (executed, see `tools/repeatmasker-oracle/README.md`): both targets built with `docker build`; `run.sh compare` on planted seeds 1 and 2 and on BRCA1 inside the container reproduced the F73 comparison JSON exactly (hits, base level, label, hit level, vs truth); `run.sh rm` ran. Timing inside the container: RepeatMasker 4 threads ~14 s (seed 1), Seqeron driver 7.3 s.


### 7.5 F75 (2026-12-23): on-demand FamDB partitions (`fetch-dfam`), `--species` comparison mode, `-species human` NOT completed

Owner decision: do the `-species human` / taxon-partition comparison, but never bake gigabytes into the image; download on demand into a host-mounted cache directory.

**Tooling (`tools/repeatmasker-oracle/`).** `run.sh fetch-dfam <partition|taxon> <cache-dir> [--yes] [--dry-run]`: the Dfam release comes from the installed RepeatMasker's root partition (`dfam39_full.0.h5` -> `https://www.dfam.org/releases/Dfam_3.9/families/FamDB/`); a taxon is resolved to its partition with the root partition's `famdb.py lineage -a -f semicolon` (human -> `9606(7)`; Metazoa -> `33208(0)`), nothing is hard-coded; sizes, published md5 (`.md5` companion) shown first; more than 1 GB needs `--yes`; `curl -C -` resume; md5 check; unpack with CRC check; free-space gates; User-Agent `Seqeron-review/1.0`. `run.sh compare ... --famdb <dir> --species <name>` and `run.sh rm-species` mount `<dir>` over `/opt/RepeatMasker/Libraries/famdb` (the directory RepeatMasker reads; `rmlib.config` there is only used by `configure`). The image stays root-partition-only (the Dockerfile gained comments only). `compare.py --species <name>` runs RepeatMasker with `-species` (no `-lib`: the two options are mutually exclusive) and Seqeron with the user-supplied `Dfam-RepeatMasker.lib`; `comparison.json` carries `family_sets_note` and `family_sets`: the two tools use **different family sets** (the FamDB set of that taxon vs the 26,292-consensus library), so family-level differences are expected and the numbers mix the algorithm difference with the family-set difference.

**What ran.** (1) Mount: in the F74 image, `run.sh compare <lib> brca1.fa out --famdb <dir holding only the root partition> --species Metazoa` read the mounted directory (358 hits, 25,908 masked bp = the F74 native `-species Metazoa` figure; Seqeron vs it: precision 55.7 %, recall 98.4 %, because the root-only set holds almost only 7SLRNA). (2) `fetch-dfam`: dry-run, the `--yes` gate, taxon lookups, root partition (identical to the tarball file), `curl -C -` resume (25 s runs: 31.8 MB -> 82.4 MB), partition 7 md5 (`b913d57860125713ad268bc92edc49fa`, 8,899,650,659 bytes, verified twice), partition 16 end to end (3,761,635,144 bytes packed, 37,293,992,576 unpacked; `famdb.py` reads it; 35,815 Fungi entries; `RepeatMasker -species "Saccharomyces cerevisiae"` ran). (3) Download of partition 7: single stream 0.6-1 MB/s (about 3.5 h), eight parallel range requests about 7 MB/s (about 20 min); the file was fetched this way once for the unpack attempts, md5 correct each time.

**Not completed: `-species human`.** The unpacked partition 7 is about **56 GB** (gzip trailer: 185,808,264 + 13 x 2^32 = 56.03e9 bytes; ratio 6.3x), not the 36 GiB first estimated from a 4.4x ratio (the root partition's ratio; partition 16 is 9.9x). This sandbox has about 50 GiB that can be made free (disk quota about 70 GiB, about 19 GiB used by other work): two unpack attempts failed with "No space left on device" (one with the `.gz` kept at 43.8 GB written, one releasing the `.gz` with hole punching at about 54 GB written). The partition and the cache were deleted; **no `-species human` number exists**. Therefore no recall / precision / family agreement of Seqeron vs RepeatMasker-species-human, vs truth or vs the Ensembl soft-mask is reported; the earlier sections (7.1-7.4, `-lib` with all 26,292 consensuses) remain the only RepeatMasker comparison. Defect search in `RepeatLibraryAnnotator`: none, nothing tuned, no C# change.

**Fixes found while doing this** (tooling only): the free-space estimate of the first `fetch-dfam` assumed a 4.4x unpack ratio; it now only uses a 3x-12x range before the download, measures the exact size after the md5 check (`gzip -dc | wc -c`), and unpacks with `unpack_gz.py` (CRC check; `--punch` releases the md5-verified `.gz` while unpacking when `.gz` + `.h5` do not fit; all-zero 64 KiB blocks are written as holes, which saved nothing on partition 16).

**What the owner must do** (needs about 52 GiB free after the download, 61 GiB while `.gz` and `.h5` coexist, on a host with the Docker image built):

```bash
tools/repeatmasker-oracle/run.sh fetch-dfam human famdb_cache --yes            # partition 7 (+ root), md5-verified, resumable
for s in 1 2; do tools/repeatmasker-oracle/run.sh compare Dfam-RepeatMasker.lib --planted-seed $s out_s${s}_human --famdb famdb_cache --species human; done
tools/repeatmasker-oracle/run.sh compare Dfam-RepeatMasker.lib brca1.fa out_brca_human --famdb famdb_cache --species human
tools/repeatmasker-oracle/run.sh compare Dfam-RepeatMasker.lib brca1.fa out_brca_human_s --famdb famdb_cache --species human --rm-extra "-s"   # optional
python3 tools/repeatmasker-oracle/mask_compare.py soft_masked.txt RM=out_brca_human/rm/query.fa.out Seqeron=out_brca_human/hits_seqeron.tsv   # vs the Ensembl mask
rm -rf famdb_cache
```

Note for reading the planted-copy result: the copies are mutated fragments of the 26,292-consensus library, not all of which are in the human FamDB set, so RepeatMasker-species-human's recall against that truth is not a sensitivity measure.

Reproduction: `tools/repeatmasker-oracle/README.md` (Docker image + harness; built and run in F74).
