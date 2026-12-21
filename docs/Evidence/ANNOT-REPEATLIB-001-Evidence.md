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
| RepeatMasker / cross_match / RMBlast | **Not installable here** (no `repeatmasker` apt package, no conda; RepeatMasker needs RMBlast + libraries). Equivalence with RepeatMasker is **not** claimed and was **not** measured. |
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

- Equivalence with RepeatMasker / cross_match (not installable; GC-dependent matrices, CpG adjustment and the iterative excision are not implemented).
- `Dfam-curated_only-1.embl` was parsed only from its first 60 kB (the two sample records and the licence block are the unit-test shape); the full file (30.9 MB gz) was not downloaded.
- Sensitivity at > 25 % divergence (see above), and any library other than the Dfam 3.9 RepeatMasker library.

## 6. Reproduction

```
python3 docs/Evidence/ANNOT-REPEATLIB-001/repeatlib_compare.py <Dfam-RepeatMasker.lib> <workdir> <repeatlib_driver.dll> <seed>
python3 docs/Evidence/ANNOT-REPEATLIB-001/repeatlib_sweep.py <lib> <workdir> <driver.dll> "11,2,3" "10,2,3"
```
`repeatlib_driver/` is a small console project (not in `Seqeron.sln`) calling `RepeatLibrary.Load` + `RepeatLibraryAnnotator.AnnotateRepeats`. The library file is never committed.
