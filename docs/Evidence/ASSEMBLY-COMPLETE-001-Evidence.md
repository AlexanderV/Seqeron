# Evidence Artifact: ASSEMBLY-COMPLETE-001

**Test Unit ID:** ASSEMBLY-COMPLETE-001
**Algorithm:** Assembly completeness — BUSCO-like marker search (`GenomeAssemblyAnalyzer.AssessCompleteness`, `FindMarkerHits`) and k-mer spectrum evaluation (`EstimateCompletenessFromKmers`: Merqury completeness / QV, GenomeScope error rate / genome size); MCP `assess_completeness`, `estimate_completeness_from_kmers`
**Date Collected:** 2026-11-25 (B10 sweep U2)

---

## Online Sources

All fetched with a neutral User-Agent (`Seqeron-review/1.0`) and read in full where cited.

### BUSCO — `src/busco/busco_tools/hmmer.py` (ezlab/busco, GitLab master)

**URL:** https://gitlab.com/ezlab/busco/-/raw/master/src/busco/busco_tools/hmmer.py
**Authority rank:** 3 (reference implementation of Simão et al. 2015; Manni et al. 2021)

1. `_sort_matches`: matches above the profile score cut-off are complete (odb10: −2 ≤ (mean length − size)/σ ≤ 2; odb12: lower ≤ size ≤ 1.5·median), very large (counted complete) or fragment (shorter).
2. `_get_busco_percentages`: `s_percent = round(single_copy / total_buscos * 100, 1)`, `d_percent = round(multi_copy / total_buscos * 100, 1)`, `f_percent`, `complete_percent = round((single_copy + multi_copy) / total_buscos * 100, 1)`, `missing_percent` — **every class over n**; missing = n − S − D − F.
3. `record_results`: one-line summary `"C:{}%[S:{}%,D:{}%],F:{}%,M:{}%,n:{}"`.

### compleasm — `compleasm.py` (huangnengCSU/compleasm, tag v0.2.6 and main)

**URL:** https://raw.githubusercontent.com/huangnengCSU/compleasm/v0.2.6/compleasm.py (and `main`)
**Authority rank:** 3 (Huang & Li 2023, Bioinformatics 39:btad595 — BUSCO-compatible classifier over genome alignments)

1. Records: `Protein_mapped_rate = (Protein_End − Protein_Start) / Protein_length` (PAF 0-based half-open); `Identity` from miniprot.
2. Valid hits (lite mode): `(Protein_mapped_rate >= min_length_percent) | (Identity >= min_identity)`; defaults `--min_identity 0.4`, `--min_length_percent 0.6`, `--min_complete 0.9` ("The length threshold for complete gene").
3. `record_1st_gene_label(by_length=False)`: none → Missing; one record → Single if rate ≥ min_complete else Fragmented; several → complete regions = rate ≥ min_complete; 0 → Fragmented, 1 → Single, > 1 → Duplicated if on different contigs, else `get_region_clusters` (sorted by start, merge when `last.start <= start <= last.stop`) → 1 cluster Single, else Duplicated.
4. Summary percentages over the total (`len(single_genes) / total_genes * 100`).
5. main (2025+) deprecates `--min_complete` in favour of lineage length cut-offs (`_is_complete`: without a cut-off `size >= 0.8 * qlen`); Seqeron keeps the aligned-fraction mode because nucleotide markers carry no lineage length table.

### BLAST+ defaults (word size / scoring)

`blastn` default task is megablast with `word_size 28`; the blastn task uses reward 2, penalty −3, gap open 5, gap extend 2 — already encoded and sourced in `SequenceAligner.BlastDna` (BLAST+ User Manual, application options).

### Merqury — `eval/qv.sh`, `eval/spectra-cn.sh`, `build/filt.sh`, `eval/kmerHistToPloidyDepth.jar` (marbl/merqury master)

**URL:** https://raw.githubusercontent.com/marbl/merqury/master/… ; jar source `javax/arang/kmer/HistToPloidyDepth.java` read from the jar in a shallow clone.
**Authority rank:** 3 (Rhie et al. 2020, Genome Biol 21:245)

1. `qv.sh` / `spectra-cn.sh`: `meryl difference output $asm.0.meryl $asm.meryl $read` (full read db), `ASM_ONLY` and `TOTAL` = `meryl statistics … head -n4 | tail -n1` (the "present" = instance count), `ERROR = 1-(1-ASM_ONLY/TOTAL)^(1/k)`, `QV = -10*log(ERROR)/log(10)`.
2. `spectra-cn.sh`: `meryl intersect output $asm.solid.meryl $asm.meryl $read_solid`; completeness = `100 * distinct(asm.solid) / distinct(read_solid)` (`head -n3` = distinct).
3. `filt.sh`: `filt` = line 2 last field of `kmerHistToPloidyDepth.jar` output = `effectiveMinDepth`; `meryl greater-than $filt` → solid = count > filt.
4. `HistToPloidyDepth.getPloidyDepthTable`: first line: `prevD = count − Double.MAX_VALUE`; each next line `d = count − prevCount`; `if (d * prevD < 0 && d > prevD)` the first time → `effectiveMinDepth = depth − 1`; default 0.
5. meryl counts canonical k-mers; windows with a non-ACGT base are not counted.

### GenomeScope 1.0 — `genomescope.R` (schatzlab/genomescope master)

**URL:** https://raw.githubusercontent.com/schatzlab/genomescope/master/genomescope.R
**Authority rank:** 3 (Vurture et al. 2017, Bioinformatics 33:2202)

1. `total_kmers = sum(as.numeric(x*y))`, `total_error_kmers = sum(error_kmers * x[1:error_xcutoff_ind])`.
2. Error rate: `uniroot` of `f1(x) = sum_{i=1..k} (1−x)^(k−i) x^i choose(k,i) * total_kmers − total_error_kmers` — whose closed form is `1 − (1 − E/T)^(1/k)` (the same form as Merqury's ERROR).
3. `total_len = (total_kmers − total_error_kmers) / (2*kcov)`; `bp_format` uses R `round`.
4. The error k-mers and `kcov` come from a negative-binomial mixture fit (`nlsLM`, 4-peak model, up to `NUM_ROUNDS` coverage trims) — not reproduced at this stage (superseded by the A11-4 / R2-WP7 / R2-WP8 addenda below: `FitGenomeScopeModel` implements the fit, and `GenomeScopeOptimizer.Minpack` ports what `nlsLM` runs, namely `lmdif` because `jac = NULL`, F331).

---

## Reference numbers (oracle `tools/review/oracles/B10/completeness_oracle.py`, `python3 -I`)

### Marker hits / classification (Biopython 1.88 `PairwiseAligner` local, +2/−3, open −7, extend −2; masking for further hits; 28-bp exact-word requirement)

300-bp marker G, 100-bp flanks L/R (oracle seed 41):

| Scenario | Oracle hits (id strand start–end identity coverage) | Class |
|---|---|---|
| L+G+R | c1 + 100–399 1.0 1.0 | Single |
| L+RC(G)+R | c1 − 100–399 1.0 1.0 | Single |
| two contigs | c1 + 100–399; c2 + 50–349 | Duplicated |
| L+G+G+R (abutting) | c1 + 100–399; c1 + 400–699 | **Single** (compleasm merges [100,400) and [400,700)) |
| L+G+80bp+G+R | c1 + 100–399; c1 + 480–779 | Duplicated |
| G and RC(G) on one contig | c1 + 100–399; c1 − 480–779 | Duplicated |
| 70 % fragment | c1 + 100–309 1.0 0.7 | Fragmented |
| 40 % fragment | c1 + 100–223 0.991935 0.413333 | Fragmented (identity ≥ 0.9) |
| absent | — | Missing |
| 1-bp deletion | c1 + 100–398 0.996667 1.0 | Single |
| complete + 40 % fragment | c1 + 100–399; c2 + 40–159 1.0 0.4 | Single |
| 3 substitutions | c1 + 100–399 0.99 1.0 | Single |
| substitution every 20 bp | — (no 28-bp exact word) | Missing |
| lower case, one N | c1 + 100–399 0.996667 1.0 | Single |
| RC(G[100..199]) | c1 − 100–202 102/103 103/300 | Fragmented |

Thresholds on the 40 % fragment: identity 1.0 → Missing; identity 1.0 + min_length 0.4 → Fragmented. 70 % fragment with coverageThreshold 0.7 → Single (inclusive).
Multi-marker (g1 single, g2 two contigs, g3 = reversed G absent, g4 48.4 % fragment): S1 D1 F1 M1, C% 50, D% 25 (old D/C = 50), notation `C:50.0%[S:25.0%,D:25.0%],F:25.0%,M:25.0%,n:4`.
BUSCO notation (Python `round(x, 1)` of `count / n * 100`): (n4 S2 D1 M1) `C:75.0%[S:50.0%,D:25.0%],F:0.0%,M:25.0%,n:4`; (n3 S1 F2) `C:33.3%[S:33.3%,D:0.0%],F:66.7%,M:0.0%,n:3`; (n2000 S199) `C:10.0%…` (199/2000·100 = 9.950000000000001); (n2000 D1) `C:0.1%[S:0.0%,D:0.1%]…` (round(0.05, 1) = 0.1).

**Random cross-check:** 400 random marker/assembly sets (seed 2026; markers 60–240 bp; exact / partial / 1–3 % mutated / reverse-complement copies, spacers 0–80 bp, 1–3 contigs; labels S111 D184 F29 M76): C# classification = oracle **400/400**. Planted-copy fuzz test (`AssemblyCompletenessFuzzTests`, 150 cases) locked.

### k-mer evaluation

| Spectrum (+ assembly) | filt | peak | T | E | error rate | size | solid | asm∩solid | completeness | TOTAL | ASM_ONLY | QV |
|---|---|---|---|---|---|---|---|---|---|---|---|---|
| 20 canonical 3-mers 1:5,2:2,3:1,4:3,5:6,6:3 + `ACGTTGCAAC`,`GGNNCATTAC` (canonical) | 3 | 5 | 72 | 12 | 0.05896397111897156 | 12 | 12 | 2 | 2/12 | 12 | 4 | 8.981858105339732 |
| same, canonical = false | 3 | 5 | 72 | 12 | same | 12 | 12 | 1 | 1/12 | 12 | 9 | 4.317519438166913 |
| same, expectedCoverage 4, no assembly | 3 | 4 | 72 | 12 | same | 15 | 12 | — | NaN | | | |
| same + `AAACC` | | | | | | | | 0 | 0 | 3 | 0 | +∞ |
| plateau 1:3,2:1,3:1,4:3 | 0 (zero slope) | 1 | 20 | 0 | 0 | 20 | 8 | | | | | |
| rising 2:1,3:2 | 2 | 3 | 8 | 2 | 0.09143970358393017 | 2 | 2 | | | | | |
| AAA4,CCC4,GGG2,TTT1 | 0 | 4 | 11 | 0 | 0 | 3 (old 2) | 4 | | | | | |
| same, expectedCoverage 2 | | 2 | | | | 6 = round(5.5) (old 5) | | | | | | |
| 100 6-mers ×1 + 1000 ×30 | 29 | 30 | 30100 | 100 | 5.544779023926213e-4 | 1000 | 1000 | | | | | |

GenomeScope `uniroot` (scipy `brentq`) vs closed form: max |Δ| 2.3e-16 over the random set.

**Random cross-check:** 400 random read sets (seed 2027; k ∈ {3,4,5,7,11}; genome 30–400 bp; 50-bp reads at 4–25×, half with a 1 % error, both strands; meryl-style canonical counting re-implemented in Python; assembly = genome halves with 2 % mutations; 333 with a valley filt > 0): every field (k, filt, peak, T, E, error rate, size, solid, asm∩solid, completeness, TOTAL, ASM_ONLY, Merqury E, QV) C# = oracle **400/400**. A naive in-test reference is locked as `AssemblyCompletenessFuzzTests` (400 cases).

---

## Findings (B10 F41–F47)

- **F41** `FindMarkerHits` was not an alignment: forward strand only (a marker on the reverse strand → Missing), coverage = assembly k-mer occurrences / distinct marker k-mers (can exceed 1; a contig with two copies gave one hit), `identity = min(1, coverage·1.1)` fabricated, hits kept at `coverage ≥ 0.5·threshold` / `identity ≥ 0.8·threshold` (unsourced). → seeded (28-bp megablast word) Smith-Waterman-Gotoh local alignment on both strands with BLAST blastn scoring via canonical `SequenceAligner.LocalAlignAffine` / `CalculateStatistics`; new public `FindMarkerHits` + `MarkerHit` (0-based inclusive coordinates).
- **F42** Classification: complete copies on one contig were never Duplicated (one hit per contig) and fragments used the relaxed magic thresholds → compleasm `pass_tids` filter + `record_1st_gene_label` incl. region clustering; new `minLengthFraction` (compleasm `min_length_percent`, 0.6).
- **F43** `DuplicationPercent` was D/C·100; BUSCO D% = D/n·100. Added `SingleCopyPercent`, `FragmentedPercent`, `MissingPercent`, `BuscoNotation` (BUSCO evaluation order and Python rounding).
- **F44** `EstimateCompletenessFromKmers` completeness = (#k-mers ≥ peak/2)/(distinct − singletons) — unsourced and computable without an assembly. → Merqury k-mer completeness with an assembly (new overload + `KmerCompletenessEstimate`, Merqury QV); without an assembly NaN (MCP `null`).
- **F45** Error rate was singletons / distinct k-mers (not a per-base rate; e.g. 0.25 for {4,4,2,1}). → GenomeScope/Merqury `1 − (1 − E/T)^(1/k)` with E = k-mers at or below Merqury's solid threshold.
- **F46** Genome size = all k-mers (errors included) / mode-excluding-count-1, integer division; peak ignored the error valley. → (T − E)/peak with the peak = mode above Merqury `filt`, R `round`.
- **F47** Validation: null inputs threw NullReferenceException; mixed k-mer lengths, duplicates and counts ≤ 0 were accepted; thresholds unchecked in the library; empty markers silently Missing → ArgumentNullException / ArgumentOutOfRangeException / ArgumentException. MCP docs/schemas rewritten (old "k-mer based" / "clean spectrum completeness 1").

## Deviations / limitations kept (documented)

- **Not BUSCO's search:** BUSCO/compleasm align lineage protein HMM profiles (HMMER score and length cut-offs, gene predictors / miniprot); nucleotide markers given by the caller are aligned directly — no introns/frameshifts, no profile score cut-off; significance is the exact seed (default 28 = megablast; `seedWordSize` 11 = blastn task) plus the opt-in Karlin-Altschul `maxEValue` filter (R1-WP12), so with the default seed markers diverged enough to lose every exact 28-mer are Missing (as megablast). The lineage datasets and HMM search are out of scope (multi-GB data, separate tools) — **LIMITATIONS proposal**.
- **(superseded by A11-4 / F230 and R2-WP7/WP8: the NB-mixture fit is implemented as `FitGenomeScopeModel`, `nlsLM` = MINPACK `lmdif` per F331; the text below is the original deviation.)** **Genome size without GenomeScope's model fit:** the NB-mixture (heterozygosity, duplication, 4 peaks, `nlsLM` rounds) is not fitted; the observed mode above the Merqury valley stands for 2·kcov. For heterozygous genomes whose het peak is highest, the size is ~2× too large unless `expectedCoverage` is the homozygous peak — **LIMITATIONS proposal**.
- Merqury quirks reproduced faithfully: a zero slope never marks the valley (plateau → filt 0); a histogram rising from its first line gives filt = second depth − 1.
- compleasm quirk reproduced: abutting complete copies (half-open stop = next start) merge into one cluster → Single.
- `identityThreshold` default kept at 0.9 (compleasm's protein default is 0.4).

## R1-WP1 addendum (2026-11-25): ASCII fold (A15-7, A11-6)

Sources opened: `Infrastructure/SequenceCase.cs` remarks (ASCII-only fold; B01 F21), `SequenceExtensions.IsValidDna` (IUPAC-IUB unambiguous DNA = Biopython `unambiguous_dna_letters`). `IsAcgt(span)` vs `IsValidDna(span)` differ only for lower-case input, which `FindRepetitiveRegions` has already upper-cased. Non-ACGT (incl. non-ASCII) symbols make a WindowMasker unit invalid exactly as `N` does (tests compare the result with the `N` variant). Note: `CalculateLocalQuality` passes the window to `SequenceComplexity.CalculateLinguisticComplexity`, which folds with `ToUpperInvariant` itself (B04 file, left as is; cross-batch note in the WP report).


## R1-WP12 addendum (2026-12-03): seed word size, Karlin-Altschul E-value, positional seed index (A11-3a, A11-5)

**Sources opened.** NCBI C++ toolkit `src/algo/blast/core/blast_stat.c` (raw.githubusercontent.com, master): `blastn_values_*` tables (columns gap existence, extension, λ, K, H, α, β, θ; the 2/−3 + gap 5/2 row = λ 0.625, K 0.41, H 0.78, α 0.8, β −2), `s_GetNuclValuesArray` (round-down flag for 2/−3, 2/−5, 2/−7, 3/−4: "can only be applied to even scores"), `Blast_GetNuclAlphaBeta`, `BLAST_ComputeLengthAdjustment`; `blast_setup.c` `BLAST_CalcEffLengths` (alpha/Lambda passed as `alpha_d_lambda`; effective search space = (n − N·ℓ)(m − ℓ)). Karlin & Altschul 1990 PNAS 87:2264; Altschul et al. 1997 NAR 25:3389. No existing BLAST statistics in the repository (grep for Karlin / E-value / bit score) -> new `Alignment/BlastStatistics.cs` (60 table rows generated from `blast_stat.c`, `ComputeLengthAdjustment` ported verbatim, `EValue`, `BitScore`).
**Oracle:** `tools/review/oracles/B10/blastn_evalue_oracle.py` (formula port) checked against the real NCBI BLAST+ 2.12.0 `blastn -task blastn -reward 2 -penalty -3 -gapopen 5 -gapextend 2 -word_size 11` on 10 random synthetic subjects (planted 12 %-mutated copy + chance hits, 2 subject sequences, 65 000 letters): every E-value (2 significant digits) and bit score (blastn truncates >= 100 to integers) agrees (10/10 seeds; ~20 hits each); odd raw scores are rounded down to even for the E-value only (raw 25 -> E of 24) — found by the oracle comparison, now implemented.
**Pure-formula reference values** (`--table`): (m 1000, n 5e6, N 3, S 100) ℓ 25, E 1.4366363252266888e-18, 91.4547 bits; (300, 1e6, 1, 60) ℓ 21, E 5.920193044471963e-09; (500, 1e7, 20, 120) ℓ 25, E 5.2163846508470754e-24; (100, 1e5, 2, 40) ℓ 17, E 4.724460434366192e-05 — locked in `BlastStatistics_Tests`.
**End-to-end:** marker G (300 bp) vs `L + G(15 substitutions, every 20 bp) + R` (500 bp): BLAST+ `-word_size 11`: 1–300 / 101–400, score 525, 474 bits, E = 3.38e-138; word 28: no hit. C# `FindMarkerHits(seedWordSize: 11)`: 100–399, identity 285/300, E 3.3818422313752646e-138, 474.67 bits (formula-exact); `FindMarkerHits` default (28) empty. Locked: `FindMarkerHits_SeedWord11_AnchorsDivergedMarker_WithBlastnEValue`.
**Behaviour:** new `seedWordSize` (default 28, >= 4 as BLAST+ blastn, no upper limit now) and `maxEValue` (default null = no filter, backward compatible; BLAST+ blastn default 10, BUSCO tblastn 1e-3) on `FindMarkerHits` / `AssessCompleteness` / MCP `assess_completeness`; `MarkerHit` gained `BitScore` and `EValue` (m = marker length, n = total assembly length, N = #sequences). Default results unchanged.
**A11-5 (positional k-mer index):** the private 2-bit machinery (`EnumerateSeedWords`, 2-bit `BuildSeedIndex`/`CollectSeedDiagonals`, <= 31-bp limit) is replaced by the canonical `KmerEnumerator` (Core, additive `Position` property) with string-keyed span (`GetAlternateLookup<ReadOnlySpan<char>>`) lookup; non-ACGT windows skipped. Differential test before deleting the old code: 150 random cases (markers 5–120 bp, 1–3 sequences, exact/mutated/lower-case/N-flanked, both strands; 164 hits) old vs new output byte-identical (all hit fields). Words of 31–1000 bp give the same hit (`FindMarkerHits_SeedWordLongerThanTwoBitLimit_FindsSameHit`).
**Limits kept:** E-value only for scoring systems tabulated by NCBI (BlastDna is); no gcd rescaling, no composition-based stats (not used by blastn).

## R1-WP28 addendum (2026-12-03): MCP surface audit (A16-1, A16-2, A16-3)

New wrapper `find_marker_hits` (`GenomeAssemblyAnalyzer.FindMarkerHits`) exposes the per-marker hit table behind `assess_completeness`. Asserted through the wrapper: a 74-bp marker embedded at [3, 76] of a lower-case assembly gives one `+` hit with identity 1, coverage 1, bit score 134.7356 (= (0.625 * 148 - ln 0.41) / ln 2 for the ungapped +2/-3 score 148), E-value 1.35e-37 (search space 74 x 80 with BLAST length adjustment); the reverse complement gives a `-` hit with the same forward coordinates; the 300-bp marker with 15 substitutions has no 28-mer seed but E = 3.38e-138 with seed word 11 (value recorded above; `blastn_evalue_oracle.py`).

## R1-WP22 addendum (2026-12-04): translated protein marker search (A11-2)

**Implemented:** `GenomeAssemblyAnalyzer.FindProteinMarkerHits` / `AssessProteinCompleteness` (`GenomeAssemblyAnalyzer.ProteinMarkers.cs`), new `Alignment/ProteinAligner.cs` (BLOSUM62 Smith-Waterman-Gotoh, gap 11 + k), `BlastStatistics` BLOSUM62 table + `SpougeEValue`; MCP `find_protein_marker_hits`, `assess_protein_completeness`.
**Sources opened (raw.githubusercontent.com, neutral User-Agent):** NCBI C++ toolkit `blast_stat.c` (`blosum62_values` 12 rows, 11/1 = λ 0.267, K 0.041, H 0.14, α 1.9, β −30, α_v 42.6028, σ 43.6362; `Blast_GumbelBlkLoadFromTables`: a, b = 2G(a_un − a), Alpha, Beta, Sigma, Tau = 2G(Alpha_un − Sigma), G = open + extend; `BLAST_SpougeStoE`), `blast_hits.c` (`Blast_HSPListGetEvalues`: Spouge FSC whenever `sbp->gbp` exists, so gapped protein E-values are NOT K·m'·n'·e^(−λS)), `blast_setup.c` (`BLAST_CalcEffLengths`: translated subject `db_length/3`; `gbp->db_length = dbl/3`), `blast_traceback.c` (`stat_length` = translated frame length used as n); BUSCO `busco_tools/hmmer.py` (read for A11-1, see remaining note). Boost `erfc` replaced by a double-precision series/continued fraction.
**Oracle:** `tools/review/oracles/B10/tblastn_protein_oracle.py` runs real NCBI BLAST+ 2.12.0 `tblastn -comp_based_stats 0 -seg no -sum_stats false -evalue 10` (makeblastdb) on 120 random planted copies (marker 60–220 aa, 0/10/25/40 % substitutions, optional indel, either strand, 1–3 contigs) and Biopython 1.88 `PairwiseAligner` (BLOSUM62, open −12, extend −1). Biopython six-frame best local score = tblastn best raw score on 120/120 (40/40 in the first draw); the C# best hit equals tblastn on raw score, contig, strand, 1-based subject and query coordinates, identities/length, bit score (±0.5, 1-decimal print) and E-value (±5 %, tblastn prints 2–3 significant digits; the Spouge formula reproduces e.g. 456 → 6.13e-62 / 1.31e-46 where the plain Karlin-Altschul formula is 12 orders of magnitude off). Frozen in `TestData/Assembly/tblastn_protein_oracle.jsonl`.
**Known BLAST behaviour not modelled (documented):** HSP sum statistics (default `-sum_stats true` links consistent HSPs of one subject and lowers their E-value; the oracle runs with it off), composition-based statistics, SEG masking, X-drop ungapped extension (seeds trigger a full local alignment of the diagonal cluster), spliced alignment (A11-3b).
**Not done (A11-1):** profile-HMM (HMMER) lineage completeness — see the hand-off note in the report: `Plan7ProfileHmm.FindDomains` exposes envelope coordinates but not HMM coordinates (`hmm_from/hmm_to`, needed for BUSCO's `hmm_matched_length` length rule), and `pip install pyhmmer` (real hmmsearch oracle) was refused by the environment, so no independent HMMER oracle was available.

## R1-WP23 addendum (2026-12-04): GenomeScope 2.0 fit (A11-4), spliced protein alignment (A11-3b)

**A11-4 implemented:** `GenomeAssemblyAnalyzer.FitGenomeScopeModel` (`GenomeAssemblyAnalyzer.GenomeScopeFit.cs` + generated `GenomeAssemblyAnalyzer.GenomeScopeModels.cs`), MCP `fit_genomescope_model`. **Sources opened (raw.githubusercontent.com / git clone, neutral User-Agent, read only, nothing executed):** `tbenavi1/genomescope2.0` commit 8f25e3a2: `genomescope.R` (round loop, `NUM_ROUNDS` 4, `START_SHIFT` 5, `TYPICAL_ERROR` 15, `SCORE_CLOSE` 0.20, best-container rule), `R/estimate_genome_peak.R` (kmercov x_max/i, i = 1..p), `R/nls_peak.R` (`nlsLM` formula x·y ~ x·length·predictP_t, bounds, six r start vectors, d0 0.1, bias0 0.5, SE-based 2σ intervals), `R/eval_model.R`, `R/score_model.R`, `R/report_results.R` (error k-mers up to the first peak, `total_len = (T − E)/(p·kcov)`, unique/repeat length, error rate), `R/model_functions.R` (`predict1_1`, `predict2_1`, `predict3_1`, `predict4_0` … `predict6_0` and their `_unique` variants: the alpha coefficients are machine-transcribed by `tools/review/oracles/B10/genomescope_models_gen.py` into C# and Python). **Oracle:** `tools/review/oracles/B10/genomescope_fit_oracle.py` (independent Python driver, `scipy.optimize.least_squares` bounded trust-region instead of `nlsLM`, `scipy.stats.nbinom`), 6 simulated spectra (Poisson noise + error k-mers): planted vs oracle: diploid L 2e6 het 0.002 d 0.05 kcov 30 -> het 0.00201, d 0.04978, kcov 29.9947, length 1.9986e6; het 0.015 d 0.1 kcov 40 -> 0.01498 / 0.09982 / 39.994; d 0.25 -> 0.25018; haploid d 0.08 kcov 35 -> 0.0803 / 34.999; triploid het 0.004+0.006 -> 0.00394+0.00603; tetraploid 4 rates recovered to 1e-3. **Numerical difference:** R `nlsLM` = MINPACK `lmdif`; the C# optimiser is a bounded Levenberg-Marquardt (Marquardt scaling, active set, central-difference Jacobian) on the same objective; agreement with the scipy fit is to the optimiser tolerance (tests: kmercov 2e-4 rel., genome size 1e-3 rel., het 2e-4 abs.). Not ported: topologies >= 1, `transform_exp` != 1, plots. The closed-form `EstimateCompletenessFromKmers` is unchanged (its docs point to the fit).

**A11-3b implemented:** `FindSplicedProteinHits`, `AssessSplicedProteinCompleteness`, `AlignProteinToWindow` (`GenomeAssemblyAnalyzer.SplicedProteinAlignment.cs`), MCP `find_spliced_protein_hits`, `assess_spliced_protein_completeness`. **Sources opened:** `lh3/miniprot` master: `nasw.h` (CIGAR ops N/U/V/F/G, `ns_opt_t`), `nasw-sse.c` (`ns_prep_seq` donor/acceptor penalty tables, `ns_prep_nas`, `NS_GEN_PREPARE`/`NS_GEN_INIT1/2` initial conditions, the `ns_global_gs16b` recurrences I, D, A, B, C, F/G and traceback codes, `ns_log2`), `nasw-tab.c` (`ns_opt_init`: go 11, ge 1, io 29, fs 17, `ns_opt_set_sp` generic = 8,15,21,30,0,0, mammal = 8,15,21,30,4,4; BLOSUM62 + codon tables), `options.c` (`mp_mapopt_init`: fs 23, io 29, io_end 19, sp_model GENERIC, `ns_set_stop_sc(fs)`), `align.c` (`mp_map2ns_opt`, `mp_extra_cal` split-codon scoring), `miniprot.h`, `README.md`. **Oracle:** `tools/review/oracles/B10/spliced_protein_oracle.py` (independent Python DP from the same recurrences with Biopython BLOSUM62/CodonTable, back-pointer traceback) on 24 planted genes (0-3 introns, all phases, GT-AG/GC-AG/AT-AC, both strands): e.g. case 1 (minus strand, 2 exons, GT-AG) score 507 exons [93..255 | 356..486] residues [0..54 | 54..97]; the planted exon coordinates are recovered. **Not verified against real miniprot:** building or running downloaded third-party code is not allowed in this environment; the DP is checked against an independent transcription of its recurrences. **Known differences:** local free ends in one seed-defined window instead of chained anchors + X-drop extension; `minIntron` (default 30) instead of `ns_fix_tiny_UV`; no E-value; the miniprot DP gives a residue split by an intron score 0 (kept).


## R1-WP22b addendum (2026-12-04): profile-HMM (BUSCO-style) completeness (A11-1)

**Implemented:** `Plan7ProfileHmm` made `partial` (additive; new `Plan7ProfileHmm.DomainAlignment.cs`: `FindDomainHits` = envelopes of `FindDomains` plus the optimal-accuracy alignment with `HmmFrom/HmmTo`, `AlignmentStart/End`, state path and aligned target; `SearchSequence` = hmmsearch sequence score with the `sum_score` rule; `FindDomains` now delegates to a private `FindDomainsCore`, behaviour unchanged), `GenomeAssemblyAnalyzer.ProfileCompleteness.cs` (`FindOrfSegments`, `AssessProfileCompleteness` x2, `ClassifyProfileDomainRows`, cut-off parsers), MCP `assess_profile_completeness`.
**Sources opened (raw.githubusercontent.com / gitlab raw, neutral User-Agent):** HMMER3 `generic_optacc.c` (`p7_GOptimalAccuracy` recurrences with `TSCDELTA` = FLT_MIN for impossible transitions; `p7_GOATrace` and `select_*`), `p7_domaindef.c` (`rescore_isolated_domain`: unihit Forward/Backward over the envelope, `p7_Decoding`, `p7_OptimalAccuracy` + `p7_OATrace`), `p7_alidisplay.c` (`hmmfrom/hmmto = tr->k[z1], tr->k[z2]` with z1 = first and z2 = last M state between B and E; `sqfrom/sqto` likewise), `p7_pipeline.c` (`seq_score`, `sum_score` rule, domain reporting); BUSCO `busco_tools/hmmer.py` master (`parse_hmmer_output`, `sort_hmmer_results`, `sum_hmm_len`, `_sort_matches` odb10, `_remove_duplicates`, `_remove_low_scoring_matches`, `consolidate_busco_lists`, `_load_length` odb10 sd = column 3, mean = column 4, sd 0 -> 1, `_load_score`).
**Oracle:** `tools/review/oracles/B10/profile_hmm_completeness_oracle.py` (pure Python, no pyhmmer / HMMER binary: unihit Forward/Backward + posterior + OA fill/traceback re-derived from the HMMER3 text of PF00018 SH3_1, and a dict-based transcription of hmmer.py). 16 planted SH3 domains (full length, 5 % deletions + 4 % insertions, partial 5..40, partial 1..30 with 10 % deletions): C# and oracle agree on hmm from/to, ali from/to and the state path on 16/16 (e.g. hmm 1-47, 9-35, 5-39, 16-24, 2-48, 7-41). 60 random BUSCO scenarios (1-4 profiles, shared gene ids, 20 % proteins mode): per-profile Single / Duplicated / Fragmented / Missing equal on 60/60. Planted simulations: 12 genomes (random DNA, stop-bounded back-translated consensus on a random strand; 1 copy, 2 copies on opposite strands, residues 6..28 only, none) classified as planted.
**Differences from real BUSCO (documented):** (a) genes are ORF segments of the six-frame translation, not Augustus / miniprot gene models (no intron model; the strand-agnostic BUSCO overlap rule applies to segment coordinates, so two copies whose ORF segments overlap in nucleotide space count once); (b) hmmsearch pre-filters: only Forward P <= 1e-5 on the uncorrected score (a superset of MSV/Viterbi/bias-filtered hmmsearch); (c) the per-sequence score reproduces `p7_pipeline.c` but the null2 of stochastic-traceback clustered domains uses the per-envelope expectation (existing `FindDomains` behaviour); (d) the OA traceback treats unihit J as unreachable (B only from N; HMMER float quirk of FLT_MIN-weighted J ties not reproduced); (e) odb10 length rule only (odb12 / odb12.2 rules, miniprot internal-stop preference not ported); (f) real hmmsearch output was NOT available as oracle (pip install pyhmmer was refused earlier; binaries cannot be built), the oracle is an independent re-derivation from the sources.


## R2-WP2 addendum (2026-12-04)

Duplication sweep F270-F274: see the R2-WP2 addendum in `ASSEMBLY-DBG-001-Evidence.md` (scipy reference numbers for `StatisticsHelper.LogGamma/Erfc/RegularizedGammaP/Q/GammaDensity`, canonical k-mer / span k-mer helpers, ASCII folds, shared IUPAC helpers). Touches this unit: GenomeScope fit `LogGamma`.


## R2-WP5 addendum (2026-12-04): genetic code of the protein / spliced / profile-ORF searches (A19-17)

Sources opened: NCBI gc.prt tables 1, 2, 4, 11 via Biopython 1.88 `Bio.Data.CodonTable.unambiguous_dna_by_id`; NCBI BLAST+ `tblastn -db_gencode N` (installed binary, `-comp_based_stats 0 -seg no -evalue 10`); Biopython `PairwiseAligner` BLOSUM62 11/1 over `Seq.translate(table=N)`.
Oracle `tools/review/oracles/B10/protein_gencode_oracle.py 31` -> `TestData/Assembly/protein_gencode_oracle.jsonl` (96 cases: 48 tblastn best-hit cases (12 per table 1/2/4/11), 24 six-frame ORF-segment cases (Biopython split at `*`), 24 planted two-exon spliced genes with GT..AG intron under tables 2/4/11). Planted genes back-translated with the table's own codons (TGA = W in tables 2 and 4, ATA = M in table 2).
Reference numbers: tblastn best raw score with `-db_gencode N` == Biopython best score in all 48 cases (e.g. table 2: 1023, 673, 502; table 4: 721, 736); the same genes under `-db_gencode 1` score lower (table 2: 864, 511, 408; table 4: 586, 646) while table 11 and table 1 scores are identical (967, 1131) - Standard TGA = stop is the failure the parameter fixes. Seeds, E-value, coordinates and identity of the C# top hit equal tblastn.
Change: `geneticCode` (GeneticCode?, default Standard) on `FindProteinMarkerHits`, `AssessProteinCompleteness`, `FindSplicedProteinHits`, `AssessSplicedProteinCompleteness`, `AlignProteinToWindow`, `AssessProfileCompleteness` (2 overloads), `FindOrfSegments`; spliced codon table `CodonAminoAcidsFor(code)` (stop = '*' of the chosen table drives the miniprot stop penalty; donor/acceptor model unchanged; miniprot itself has no start-codon term, so start semantics do not enter). MCP `geneticCode` table number (unknown -> ArgumentOutOfRange). Tests: `GenomeAssemblyAnalyzer_GeneticCode_Tests`.

## R2-WP5 addendum: QUAST `--ambiguity-usage` and the > 100-alignment speed-up (A19-18)

Sources opened (raw.githubusercontent.com/ablab/quast/master): `quast_libs/ca_utils/analyze_contigs.py` (none/one/all branches, `ambiguous_contigs_extra_bases`), `best_set_selection.py` (PSA solid alignments, `cur_solid_idx` DP pruning, "Ambiguity ... not checked for speed up", `BSS_MAX_SETS_NUMBER` 10, `too_much_best_sets`), `qconfig.py` (`ambiguity_usage = 'one'`, `ambiguity_score = 0.99`, `BSS_critical_number_of_aligns = 100`), `ca_utils/save_results.py` (duplication ratio = (aligned + extra + internal overlap) / covered reference).
Oracle `quast_misassembly_oracle.py genamb 21 108` (108 cases: 36 top-alignment ambiguity, 36 equally good sets, 36 contigs with 101-135 alignments; none/one/all, ambiguity score 0.9/0.95/0.99) -> `TestData/Assembly/quast_ambiguity_oracle.jsonl`; C# equals the port on every field (counts, ambiguous length, extra bases, aligned bases, blocks, NA/NGA, genome fraction, duplication ratio). Change: `QuastOptions.AmbiguityUsage` (`QuastAmbiguityUsage`), `ReferenceMisassemblyReport.AmbiguousContigsLength/AmbiguousExtraBases`, duplication ratio includes the extra bases; MCP `ambiguityUsage`, `ambiguityScore`. Tests: `GenomeAssemblyAnalyzer_QuastAmbiguity_Tests`, fuzz `AssemblyQuastAmbiguityFuzzTests`.

## R2-WP6 addendum (2026-12-04): exact SpougeEValue / EDNAFULL values (A19-24) — F311, F312

Sources opened (raw.githubusercontent.com, neutral User-Agent, read as text): NCBI C++ toolkit `src/algo/blast/core/blast_stat.c` (`blosum62_values` 12 rows incl. the ungapped row a 0.7916, alpha_v 4.96466; `Blast_GumbelBlkLoadFromTables`: b = 2G(a_un - a), Beta = 2G(Alpha_un - Alpha), Tau = 2G(Alpha_un - Sigma), G = open + extend; `BLAST_SpougeStoE`, lines 5177-5232) and `kimrutherford/EMBOSS` `emboss/data/EDNAFULL` (Todd Lowe 12/10/92, 16 x 16 incl. U). Oracle `tools/review/oracles/B10/spouge_oracle.py` = independent Python transcription of the two functions with the table parsed from the fetched text (math.erfc); values e.g. 11/1: lambda 0.267, K 0.041, a 1.9, b -26.6016, alpha_v 42.6028, beta_v -903.31536, sigma 43.6362, tau -928.11696; E(S=60, m=150, n=300, db=1e6) = 0.22802839606631362, E(S=120, 300, 450, 5e6) = 1.6072186886953043e-07, E(S=456, 250, 5000, 2e7) = 2.2149520905924758e-51. The C# values agree to <= 1e-12 relative for all 11 parameter rows and 15 E-value cases (no defect found; tests added, no code change). EDNAFULL: all 256 cells of `OverlapAlignment.EdnaFullScore` equal the data file (no defect). Test generator `tools/review/oracles/B10/gen_wp6_exact_tests.py`.

## R2-WP7 addendum (2026-12-04): GenomeScope topologies >= 1 (A19-19, F323)

**Sources actually opened (raw.githubusercontent.com `tbenavi1/genomescope2.0` master, neutral User-Agent, read only):** `R/model_functions.R` (all `predict{p}_{t}` and `_unique` functions: p = 1..3 topology 0 calls topology 1; p = 4 topologies 0-2; p = 5 topologies 0-5; p = 6 topologies 0-16), `R/nls_peak.R` (`p_to_num_r = c(0,1,2,4,6,10)` for top 0 else `c(0,1,2,3,4,5)`; formula `predict{p}_{top}`), `R/estimate_genome_peak.R` (`topology == -1` -> `p_to_num_topologies = c(1,1,1,2,5,16)`, each topology fitted and chosen by `eval_model`), `R/report_results.R` (`predict{p}_{top}_unique` argument counts: 3 / 4 / 5 rates for p = 4 / 5 / 6 with top ≥ 1, class names per topology), `genomescope.R` (`-t`). The commit read earlier (8f25e3a2) and master give identical topology-0 functions: the regenerated topology-0 tables equal the previous ones on 2400/2400 random inputs.
**Implemented:** `genomescope_models_gen.py` extended to all (ploidy, topology) (58 generated functions, guards now keep the full `||` condition including `d > 1`); `GenomeAssemblyAnalyzer.GenomeScopeModels.cs` regenerated; `FitGenomeScopeModel(..., topology)` threads the topology through `FitGenomeScopeOnce` (rate count, bounds, six start vectors), the curve, score and report (`predict{p}_{top}_unique`), `-1` loops topologies like `estimate_Genome_peakp`; `GenomeScopeEstimate.Topology`; new public `GenomeScopeMixtureCoefficients`. **Independent invariant:** Σ_j j·α_j = p(1 + d) for the full model and p(1 − d) for the unique part holds to 2e-15 for all 31 (ploidy, topology) pairs (derivation: each of the p haplotype copies contributes one k-mer position, repeated copies count twice).
**Oracle:** `genomescope_fit_oracle.py <out> topology` (scipy bounded trust-region; 8 simulated spectra: p2-top1, p3-top1, p4-top1, p4-top2, p5-top1, p5-top3, p6-top1, p4 `-1` planted topology 1): e.g. p4-top1 planted het 0.004/0.006/0.008, d 0.05, kmercov 15 -> 0.00389/0.00606/0.00797, 0.04998, 14.99; `-1` picks topology 1 (deviance 2.094e9 vs topology 2). For ploidy 5 individual rates are weakly identifiable (p5-top3 planted 0.005/0.004/0.006/0.007 -> 0.00688/0.00218/0.00418/0.00896, same total 0.0222): the tests compare totals, not individual rates, for ploidy ≥ 5. **Remaining (DOABLE):** MINPACK `lmdif`/`lmpar` port as `GenomeScopeOptimizer.Minpack`.


## R2-WP8 addendum (2026-12-04): MINPACK port for GenomeScope (A19-19 remainder, F331)

**Sources actually opened (raw.githubusercontent.com `cran/minpack.lm` master, neutral User-Agent, read only, nothing compiled):** `src/lmdif.f`, `src/lmder.f`, `src/fdjac2.f`, `src/lmpar.f`, `src/qrfac.f`, `src/qrsolv.f`, `src/enorm.f`, `src/dpmpar.f`, `src/nls_lm.c`, `src/fcn_lmdif.c`, `src/fcn_lmder.c`, `R/nls.lm.R`, `R/nlsLM.R`; GenomeScope `nls_peak.R` (call), `genomescope.R` (`MAX_ITERATIONS = 200`).
**Finding (corrects the R2-WP7 plan):** `nlsLM(…, jac = NULL)` passes no Jacobian, so `nls_lm.c` calls **`lmdif`** (finite-difference `fdjac2`), not `lmder`; GenomeScope's call does not pass `jac`. `lmder` is the same routine with the Jacobian callback, so the port implements both (`jacobian` argument). Control as run by GenomeScope: `factor = 0.1`, `maxiter = 200` (`minFactor` is ignored by `nls.lm`), `ftol = ptol = √ε = 1.49e-8`, `gtol = 0`, `epsfcn = 0`, `maxfev = 100(n+1)`. `dpmpar(1)` of minpack.lm is the truncated decimal 2.22044604926e-16 (kept). Bounds: `fcn_lmdif.c` clamps the vector it is given in place (so lmdif continues from the clamped point; the perturbed point of `fdjac2` is clamped too, giving a zero derivative towards an active bound) and sets `iflag = -1` (info −1) once the callback's iteration counter (incremented at each `iflag = 0` call, one per Jacobian) equals `maxiter`; the returned parameters are the clamped ones.
**Implemented:** `GenomeAssemblyAnalyzer.Minpack.cs`: `MinpackLeastSquares(residual, start, lower, upper, control, jacobian)` → `MinpackFit`, `MinpackControl`, `GenomeScopeOptimizer {BoundedLevenbergMarquardt (default), Minpack}`; `FitGenomeScopeModel(…, optimizer)`; MCP `fit_genomescope_model.optimizer`. In `Minpack` mode: residual = x·y − model (`lhs − rhs`), start not shifted into the bounds, deviance = Σ residual² at the clamped solution, SE = `summary.nls` on the forward-difference `numericDeriv` gradient (δ = √ε·|x|), non-finite/singular → start skipped (R `try`). **Default decision:** `Minpack` is NOT the default: the existing oracle-locked tests (scipy bounded trust-region) are different-algorithm numbers and would have to be re-sourced; on the clean test spectra both optimisers reach the same optimum (151-bin diploid: kmercov 30.00958490878 vs 30.00958490772), the default keeps the historical path unchanged and `Minpack` is the sourced reference path.
**Oracle:** `tools/review/oracles/B10/minpack_oracle.py`: (1) scipy `optimize.leastsq` (wraps MINPACK lmdif/lmder) on 175 unbounded problems (exponential, Gaussian, logistic, Rosenbrock, Powell singular, polynomial; analytic and finite-difference Jacobians) with identical ftol/xtol/gtol/maxfev/factor/epsfcn: the numpy transcription of lmdif/lmder equals it on x (≤ 6e-7 relative), ‖fvec‖, info and nfev for 142 cases that are also insensitive to a 1e-12 perturbation of the start (the other 33 are Powell-singular / exact-fit / borderline problems whose termination test is decided at the last ulp); (2) 187 bounded cases (174 stable under a 1e-12 start perturbation; the C# port equals them on nfev, ‖fvec‖ and x, info codes 1-3 interchangeable) (random active bounds, factor 100 / 0.1, maxiter 3-200) from the transcription of lmdif + the `nls_lm.c` clamping driver — scipy cannot serve there because it cannot clamp the optimiser's own vector in place; (3) `genomescope_minpack_oracle.py`: the GenomeScope driver with that optimiser on 6 simulated spectra (ploidy 1-4, `genomescope_minpack_oracle.jsonl`). The C# port equals (1) and (2) on the stable rows: nfev, ‖fvec‖ and x (1e-6 / 1e-5 relative), info (the codes 1-3 are decided by 1e-8 tests that can sit at the last ulp, 2 of 316 stable rows swap among them).

## R3-WP1 addendum (2026-12-04): shared normal pdf / negative-binomial log pmf (A20-18, F360/F361)

Reference: scipy 1.18.1 `stats.norm.pdf(x, loc, scale)` and `stats.nbinom.logpmf(k, n, p)`; oracle script `tools/review/oracles/B10/statshelper_normal_nb_oracle.py` (25 values each, e.g. `norm.pdf(1,0,1) = 0.24197072451914337`, `norm.pdf(100,100,15) = 0.02659615202676218`, `nbinom.logpmf(5, 2.5, 0.3) = -2.331117107004734`, `nbinom.logpmf(1000, 300, 0.25) = -6.411277397764991`). C# `StatisticsHelper.NormalPDF` / `NegativeBinomialLogPmf` agree to 1e-12 relative. GenomeScope parameterisation of `nls_peak.R` `dnbinom(x, size = kmercov*j/bias, mu or prob)`: size = kcov*j/bias, prob = 1/(1+bias), so ln pmf = lnG(x+size) - lnG(x+1) - lnG(size) + size ln p + x ln(1-p). The delegation changes only the evaluation order (one rounding, ~1e-16); the GenomeScope oracle tests, the 79 topology tests (ploidy 5-6 included) and the Minpack tests pass unchanged. Not changed on purpose: `Pebble.cs` `Norm` (Velvet's literal 0.4 constant, not a pdf) and the Quake variance-form pdf with its `e > 746` guard.
