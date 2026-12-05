# Assembly Completeness (Marker-Gene Search and k-mer Spectrum Evaluation)

| Field | Value |
|-------|-------|
| Algorithm Group | Assembly |
| Test Unit ID | ASSEMBLY-COMPLETE-001 |
| Related Projects | Seqeron.Genomics.Chromosome (uses Seqeron.Genomics.Alignment: `SequenceAligner`, `BlastStatistics`) |
| Implementation Status | Production for the implemented models; **not BUSCO itself** (see §6.2) |
| Last Reviewed | 2026-12-03 |

## 1. Overview

Two independent completeness measures:

1. **Marker-gene completeness (BUSCO-like).** Caller-supplied nucleotide marker genes are aligned to the assembly on both strands (seeded Smith-Waterman-Gotoh with BLAST blastn scoring, Karlin-Altschul E-values) and each marker is classified Complete single-copy, Complete duplicated, Fragmented or Missing with the compleasm rules; percentages follow BUSCO [1][2].
2. **k-mer completeness.** From a read k-mer count spectrum (and optionally an assembly): the Merqury solid-k-mer threshold, GenomeScope read error rate and genome size, Merqury k-mer completeness and QV [3][4].

## 2. Scientific / Formal Basis

### 2.1 Marker search and classification

- **Seeds.** Exact ACGT words of `seedWordSize` (default 28 = BLAST+ megablast `word_size`; 11 = blastn task; ≥ 4; a marker shorter than the word is seeded whole) shared by the marker (or its reverse complement) and an assembly sequence give diagonals `d = seqPos − markerPos`. Sorted diagonals split where consecutive values differ by more than half the marker length; each cluster is aligned in the window `[d_min − w, d_max + len + w)` [5].
- **Alignment.** `SequenceAligner.LocalAlignAffine` with `BlastDna` scoring (+2/−3, gap open 5, extend 2). A hit reports identity (identical / alignment columns), coverage (aligned marker span / marker length), bit score and Karlin-Altschul E-value `E = K·m'·n'·e^(−λS)` with m = marker length, n = total assembly length, N = number of sequences (`BlastStatistics`, tables from NCBI `blast_stat.c`) [5][6].
- **Classification (compleasm `record_1st_gene_label`, v0.2.6).** Valid hits: coverage ≥ `minLengthFraction` (0.6) **or** identity ≥ `identityThreshold` (0.9); none → Missing. Complete hits: coverage ≥ `coverageThreshold` (0.9); none → Fragmented; one → Single; several → Duplicated if on different sequences or in more than one cluster of overlapping regions (`get_region_clusters`: overlap when `last.start ≤ start ≤ last.stop` on half-open coordinates), else Single [2].
- **Percentages (BUSCO `_get_busco_percentages`).** Every class over n: `C% = (S+D)/n·100`, `D% = D/n·100`, `S%`, `F%`, `M%`; `BuscoNotation` prints `C:x%[S:x%,D:x%],F:x%,M:x%,n:N` with one-decimal rounding [1].

### 2.2 k-mer evaluation

- **Histogram** h(c) = number of distinct spectrum k-mers with count c (ascending counts).
- **Solid threshold (Merqury `kmerHistToPloidyDepth` `effectiveMinDepth`).** Walk the histogram with slope `d = h_i − h_{i−1}` (first line: `h_0 − Double.MAX_VALUE`); the first line where the slope turns from negative to positive gives `filt = c_i − 1`; none → `filt = 0`. Solid k-mers have count > filt [3].
- **Error rate (GenomeScope).** `E = Σ_{c≤filt} c·h(c)`, `T = Σ c·h(c)`; `error = 1 − (1 − E/T)^(1/k)` (closed form of GenomeScope's `uniroot`) [4].
- **Genome size.** `round((T − E)/peak)` (GenomeScope `total_len = (total_kmers − total_error_kmers)/(2·kcov)`), peak = histogram mode above `filt`, or `expectedCoverage` [4].
- **With an assembly (Merqury `spectra-cn.sh`, `qv.sh`).** Assembly k-mers are counted per sequence by `KmerAnalyzer.CountKmers` (ACGT-only windows; canonical by default as meryl). Completeness = |distinct asm k-mers ∩ solid read k-mers| / |solid read k-mers|; `QV = −10·log10(1 − (1 − ASM_ONLY/TOTAL)^(1/k))`, TOTAL = all assembly k-mer instances, ASM_ONLY = those absent from the full read spectrum [3].

### 2.3 Invariants

| ID | Invariant |
|----|-----------|
| INV-1 | `S + D + F + M = n`; `C = S + D`; all percentages over n |
| INV-2 | A marker present on the reverse strand is found with strand `-` and forward-strand sequence coordinates |
| INV-3 | A classification threshold is inclusive (coverage 0.7 with `coverageThreshold` 0.7 is complete) |
| INV-4 | Without an assembly k-mer completeness is NaN (MCP null); no assembly-only k-mer → QV = +∞ |

## 3. Contract

### 3.1 Inputs and Parameters

| Name | Type | Default | Description | Constraints |
|------|------|---------|-------------|-------------|
| `assembly` | `(Id, Sequence)` list | required | Case-insensitive | non-null; null sequence → `ArgumentException` |
| `markerGenes` | `(GeneId, Sequence)` list | required | One nucleotide marker per entry | non-empty sequences; empty list → all-zero result |
| `identityThreshold` | `double` | 0.9 | compleasm `min_identity` analogue (compleasm's protein default is 0.4) | [0,1] |
| `coverageThreshold` | `double` | 0.9 | compleasm `min_complete` | [0,1] |
| `minLengthFraction` | `double` | 0.6 | compleasm `min_length_percent` | [0,1] |
| `seedWordSize` | `int` | 28 | Exact seed length | ≥ 4 (BLAST+ minimum), no upper limit |
| `maxEValue` | `double?` | null | Discard hits with E above it (BLAST+ `-evalue`; BUSCO tblastn 1e-3); null = keep all | > 0 |
| `readKmerSpectrum` | `(Kmer, Count)` list | required | Each k-mer once, same length k, count ≥ 1 | non-empty; with an assembly + `canonical`, k-mers must be ACGT and canonical |
| `expectedCoverage` | `int` | 0 | Peak to use (0 = detect) | ≥ 0 |
| `canonical` | `bool` | true | Count assembly k-mers canonically (meryl) | |

### 3.2 Output

`CompletenessResult(TotalGenes, Complete, CompleteSingleCopy, CompleteDuplicated, Fragmented, Missing, CompletenessPercent, DuplicationPercent)` plus `SingleCopyPercent`, `FragmentedPercent`, `MissingPercent`, `BuscoNotation`. `MarkerHit(SequenceId, Strand, Start, End, MarkerStart, MarkerEnd, Identity, Coverage, BitScore, EValue)` (0-based inclusive). `KmerCompletenessEstimate(K, SolidThreshold, PeakCoverage, TotalKmers, ErrorKmers, ErrorRate, EstimatedGenomeSize, SolidKmers, AssemblySolidKmers, Completeness, AssemblyKmers, AssemblyOnlyKmers, AssemblyErrorRate, QualityValue)`; the 3-value tuple overload returns `(Completeness, ErrorRate, EstimatedGenomeSize)`.

## 4. Algorithm and Complexity

1. Upper-case the assembly (`SequenceCase.ToUpperAscii`); per marker, build the positional seed index (canonical `KmerEnumerator`, span-keyed lookup; non-ACGT windows skipped) for the forward and reverse-complement marker; collect diagonals, cluster, align each cluster window, drop duplicate hits from overlapping windows, compute bit score / E-value, apply `maxEValue`.
2. Classify with the compleasm rules (§2.1) and accumulate S/D/F/M.
3. k-mer path: histogram → `filt` → E, T, error rate, peak, size → (optional) assembly k-mer counts, intersection, TOTAL / ASM_ONLY → completeness, QV.

Time per marker: seed scan O(total assembly length + marker length) plus one Smith-Waterman-Gotoh alignment O(marker × window) per seed cluster; k-mer path O(spectrum size + assembly length). Not benchmarked at genome scale.

## 5. Implementation Notes

**Location:** [GenomeAssemblyAnalyzer.cs](../../../src/Seqeron/Algorithms/Seqeron.Genomics.Chromosome/GenomeAssemblyAnalyzer.cs) (`AssessCompleteness`, `FindMarkerHits`, `EstimateCompletenessFromKmers`); statistics in `Alignment/BlastStatistics.cs`. MCP: `assess_completeness`, `estimate_completeness_from_kmers`.

**Canonical reuse:** alignment and scoring (`SequenceAligner`, `BlastDna`), k-mer counting (`KmerAnalyzer`), reverse complement (Core), seed enumeration (`KmerEnumerator`).

**Quirks reproduced on purpose.** Merqury: a zero slope never marks the valley (a plateau gives `filt = 0`); a histogram rising from its first line gives `filt = second depth − 1`. compleasm: abutting complete copies (half-open stop = next start) merge into one cluster and count as Single.

**Verification.** 400/400 random marker/assembly sets equal the oracle (Biopython `PairwiseAligner` local alignment + compleasm logic); 400/400 random spectra equal the Merqury/GenomeScope oracle (all fields); E-values equal NCBI BLAST+ 2.12 `blastn` on 10/10 synthetic subjects (e.g. m 300, n 1e6, N 1, S 60 → ℓ 21, E 5.92e-09). Reference values: spectrum 1:5,2:2,3:1,4:3,5:6,6:3 → filt 3, peak 5, T 72, E 12, error 0.05896397, size 12; 4,4,2,1 k-mer counts → size 3 (rounded).

## 6. Edge Cases and Limitations

### 6.1 Edge Cases

| Case | Behaviour |
|------|-----------|
| Marker on the reverse strand | found, strand `-` |
| Two copies on different contigs; or on one contig with a gap between | Duplicated |
| Two abutting copies on one contig | Single (compleasm region merge) |
| 40 % fragment, identity ≥ 0.9 | valid hit, Fragmented; identity 1.0 threshold → Missing |
| Substitution every 20 bp with seed 28 | no exact 28-mer → Missing (as megablast); `seedWordSize` 11 finds it |
| No markers | all-zero result |
| Assembly shorter than k | QV/E NaN ("asm has no kmers") |

### 6.2 Limitations (not implemented)

- **HMMER lineage-profile search (implemented, A11-1).** `AssessProfileCompleteness` searches BUSCO profile HMMs (HMMER3 text + `scores_cutoff` / odb10 `lengths_cutoff`) with `Plan7ProfileHmm` against the stop-delimited ORF segments of the six-frame translation (BUSCO genome mode uses Augustus proteins, compleasm uses miniprot; the ORF-segment route has no intron model, so a multi-exon gene is typically Fragmented) and classifies the domain table with a port of BUSCO `hmmer.py` (score >= cut-off, overlap rule, matched HMM length vs mean +/- 2 sigma, duplicate removal, 0.85 x best-score filter). HMM coordinates come from the optimal-accuracy alignment of each envelope (`Plan7ProfileHmm.FindDomainHits`: first / last match state, HMMER `p7_alidisplay`). Not ported: odb12 length rules, MSV/Viterbi/bias pre-filters (the Forward filter P <= 1e-5 is a superset), the miniprot internal-stop preference, genome-mode rerun with augustus; lineage datasets are not bundled (caller supplies profiles and cut-off files).
- **Spliced alignment.** `FindProteinMarkerHits` stays tblastn-style (any number of HSPs per diagonal with the default BLAST X-drop extension, one alignment per diagonal cluster only with `extension: Exhaustive`; one frame per HSP, introns split a marker into fragments); spliced alignment of a marker is the separate `FindSplicedProteinHits` / `AssessSplicedProteinCompleteness` (section 6.5). HSP sum statistics are the default (F370); composition-based statistics (`compositionBasedStatistics`, tblastn `-comp_based_stats`, default Mode2 with `BlastXDrop`, section 6.7). The extension mode is selectable: `extension: BlastXDrop` (default since R3-WP11, F462: the tblastn two-hit ungapped / gapped X-drop pipeline, F390, section 6.6) or `extension: Exhaustive` (explicit; one Smith-Waterman per cluster).
- **miniprot stop accounting (implemented, R3-WP6b, F400).** The spliced alignment reports miniprot's `n_stop` (in-frame stop codons in match columns, deleted codons and joined phase-1/2 codons, `align.c` `mp_extra_cal`), `dist_stop` (`mp_extra_stop`) and the terminal `stop_codon` feature (`format.c` `mp_write_gff`: `qe == qlen` and `dist_stop == 0`). miniprot's classification-relevant preference between hits does not exist in the consumer: compleasm v0.2.6 (`compleasm.py`) parses only `Identity`, `Positive`, the frameshift events of `cg` and the CDS coordinates (the `StopCodon=` attribute and the `stop_codon` rows are ignored), so stops are reported but do not change Complete / Fragmented / Missing.
- The E-value is available only for scoring systems tabulated by NCBI (`BlastDna` is); the protein search implements tblastn's composition-based statistics (`-comp_based_stats` 1/2/3, default 2, section 6.7) with the `BlastXDrop` extension and, like the other tblastn modes, no query SEG (tblastn's default is `-seg no`; the subject-window SEG of the kappa realignment is part of the port). The explicit `Exhaustive` extension aligns each diagonal cluster with one Smith-Waterman, so same-frame exons bridged by a gap are not separated into BLAST's HSPs; the default `extension: BlastXDrop` (section 6.6) segments them like tblastn.
- `identityThreshold` default 0.9 is a nucleotide convention, not compleasm's 0.4 protein default.

### 6.3 Translated protein marker search (tblastn-style)

`AssessProteinCompleteness` / `FindProteinMarkerHits` (MCP `assess_protein_completeness`, `find_protein_marker_hits`) search protein markers in the six-frame translation of the assembly (`Translator.TranslateSixFrames`; optional `geneticCode` — NCBI table, default Standard = tblastn `-db_gencode 1`; MCP `geneticCode` table number, unknown number = ArgumentOutOfRange; the same parameter on `FindSplicedProteinHits` / `AssessSplicedProteinCompleteness` (stops and sense codons of the chosen table in the spliced DP; donor/acceptor model unchanged) and on `AssessProfileCompleteness` / `FindOrfSegments` (stops of the table delimit ORF segments); verified against `tblastn -db_gencode` and Biopython CodonTable ids 1, 2, 4, 11 by `protein_gencode_oracle.py`):

- **Seeding (BLAST+ tblastn).** Word size 3; each marker word's neighbourhood = all 20³ words with BLOSUM62 score ≥ T (default 13, `neighborhoodThreshold`); two non-overlapping word hits on one diagonal within A = 40 residues (`twoHitWindow`; 0 = one-hit) trigger the diagonal. Words with B/Z/X/`*` are not seeded.
- **Alignment.** With the default `extension: BlastXDrop` every trigger is extended by the BLAST+ X-drop engine (section 6.6), which gives any number of HSPs per diagonal. With `extension: Exhaustive` triggered diagonals are clustered (split where they differ by more than half the marker length) and each cluster is aligned by `ProteinAligner.LocalAlignAffine` (MCP `protein_local_align`): Smith-Waterman-Gotoh, NCBI BLOSUM62, gap of length k costs 11 + k (BLAST existence 11, extension 1); `*` scores −4.
- **Statistics.** Bit score (0.267·S − ln 0.041)/ln 2 (NCBI `blosum62_values` 11/1: λ 0.267, K 0.041, H 0.14, α 1.9, β −30, also the 10 other tabulated gap pairs via `BlastStatistics.GetBlosum62GappedParameters`); E-value by Spouge's finite-size correction exactly as BLAST+ reports gapped protein hits (`BlastStatistics.SpougeEValue`, `BLAST_SpougeStoE`): m = marker length, n = translated frame length, scaled by (assembly length / 3) / n. Default cut-off `maxEValue` 1e-3 (BUSCO tblastn; BLAST+ default 10); `null` disables it. **HSP sum statistics (F370, tblastn default `-sum_stats true`, `sumStatistics` parameter, default true).** Consistent HSPs of one contig (same strand, query gap ≤ 40 / overlap ≤ 9, subject gap ≤ (122−2)/3 = 40 residues; `BlastSumStatistics.LinkUnevenGap` = `s_BlastUnevenGapLinkHSPs`) get the E-value of `BLAST_UnevenGapSumE` (decay 0.1); each individual HSP E-value is Spouge's with n = ⌊frame length / 3⌋ (BLAST divides the traceback's frame length by 3 a second time) divided by the gap decay divisor 0.9, so the default E-values differ from the plain mode (`sumStatistics: false`, `-sum_stats false`). `MarkerHit.LinkedHsps` is the set size. Oracle `tblastn_sumstats_oracle.py` (150 cases): 121 cases with the complete HSP list, 187 HSPs (50 in linked sets) equal tblastn within 5 % E-value.
- **Classification.** The compleasm rules of §2 (identity default 0.4 for proteins, `min_complete` 0.9, `min_length_percent` 0.6) on hits whose `Coverage` is the aligned marker fraction; hit coordinates are forward-strand nucleotide positions (0-based inclusive), `Strand` '-' for frames −1..−3.
- **Verification.** `tools/review/oracles/B10/tblastn_protein_oracle.py`: 120 random planted/mutated markers; raw score identical to real NCBI BLAST+ 2.12.0 `tblastn -comp_based_stats 0 -seg no -sum_stats false` and to Biopython `PairwiseAligner` (BLOSUM62, open −12, extend −1) over the six frames; coordinates, identities and E-values (2–3 printed significant digits, ±5 %) agree (Evidence ASSEMBLY-COMPLETE-001).

## 7. Examples and Related Material

```csharp
var r = GenomeAssemblyAnalyzer.AssessCompleteness(assembly, markers);
Console.WriteLine(r.BuscoNotation);          // C:50.0%[S:25.0%,D:25.0%],F:25.0%,M:25.0%,n:4
var hits = GenomeAssemblyAnalyzer.FindMarkerHits(markerSeq, assembly, seedWordSize: 11, maxEValue: 1e-3);
var k = GenomeAssemblyAnalyzer.EstimateCompletenessFromKmers(spectrum, assembly); // Merqury completeness + QV
```

- Tests: [GenomeAssemblyAnalyzer_Completeness_Tests.cs](../../../tests/Seqeron/Seqeron.Genomics.Tests/Unit/Chromosome/GenomeAssemblyAnalyzer_Completeness_Tests.cs); MCP `AssessCompletenessTests`.
- Evidence: [ASSEMBLY-COMPLETE-001-Evidence.md](../../../docs/Evidence/ASSEMBLY-COMPLETE-001-Evidence.md); TestSpec: [ASSEMBLY-COMPLETE-001.md](../../../tests/TestSpecs/ASSEMBLY-COMPLETE-001.md).

### 6.4 GenomeScope 2.0 k-mer spectrum model fit

`FitGenomeScopeModel` (MCP `fit_genomescope_model`; file `GenomeAssemblyAnalyzer.GenomeScopeFit.cs`, coefficients in the generated `GenomeAssemblyAnalyzer.GenomeScopeModels.cs`) ports the GenomeScope 2.0 driver [7]: the k-mer histogram of a ploidy-p genome is y(x) = length · Σ_j α_j(r, d, k) · NB(x; size = j·kmercov/bias, mean = j·kmercov), with α_j the combinatorial probabilities that a k-mer occurs j times (unique and duplicated copies d, heterozygosity classes r; topology 0; 0, 1, 2, 4, 6, 10 rates for p = 1..6). The α_j are machine-transcribed from `R/model_functions.R` (`tools/review/oracles/B10/genomescope_models_gen.py`). Fit target x·y; bounds d ∈ [0,1], r ∈ [1e-5,1], kmercov, bias, length ≥ 0; six `nls_peak` start vectors; peak-multiple start coverage x_max/i (i = 1..p); `eval_model`/`score_model` choice between fits (similar score → lower heterozygosity wins); four rounds with the first 5 bins trimmed more each round; `report_results` formulas: error k-mers = unexplained k-mers up to the first peak, **genome size** = (T − E)/(p·kcov), repeat length = (T − unique − E)/(p·kcov), **error rate** = 1 − (1 − E/T)^(1/k), **heterozygosity** = Σ r.

**Optimiser (R2-WP8).** `FitGenomeScopeModel(…, optimizer)` (MCP `optimizer`): `BoundedLevenbergMarquardt` (default, below) or `Minpack` = a transcription of what GenomeScope runs: `minpack.lm::nlsLM` with `jac = NULL` calls MINPACK **`lmdif`** (forward-difference Jacobian `fdjac2`; not `lmder` — nlsLM passes no analytic Jacobian, `nls_lm.c` `isNull(jac)`), bounds are applied by **clamping the trial point in place inside the callback** (`fcn_lmdif.c`; not an active set), control `factor = 0.1` / `maxiter = 200` from `nls_peak.R` / `genomescope.R`, `ftol = ptol = √ε`, `gtol = 0`, `maxfev = 100(n+1)`; deviance and standard errors from `nlsModel` / `summary.nls` with the forward-difference `numericDeriv` gradient; singular gradient → start skipped (R `try`). Public `GenomeAssemblyAnalyzer.MinpackLeastSquares` exposes the port (lmdif, or lmder with an analytic Jacobian) with the `nls.lm.control()` defaults. Why `Minpack` is not the default: the existing 6+8 oracle-locked fits (scipy bounded trust-region least squares) would have to be re-sourced; the numbers agree (a 151-bin diploid spectrum: kmercov 30.00958 both, genome size 546310.09 both), so the default stays the historical one and `Minpack` is the opt-in reference path. Verification: `minpack_oracle.py` — scipy `leastsq` (MINPACK) on 175 unbounded problems (x, ‖fvec‖, info, nfev equal on the 142 rows that are stable under a 1e-12 start perturbation; the other 33 are Powell-singular / exact-fit / borderline problems decided at the last ulp), the numpy transcription of lmdif + the clamping driver (187 bounded cases incl. maxiter stops and active bounds) and `genomescope_minpack_oracle.py` (6 simulated spectra, ploidy 1-4).

**Numerical difference to the reference (default optimiser).** With the default `BoundedLevenbergMarquardt`, R's `minpack.lm::nlsLM` (`jac = NULL` → MINPACK `lmdif`, clamped bounds; F331) is replaced by a deterministic bounded Levenberg–Marquardt (Marquardt-scaled damping, active-set bounds, central-difference Jacobian) minimising the same sum of squares; iteration paths and stopping tolerances differ, so results agree with a bounded trust-region least-squares fit to the optimiser tolerance, not bit for bit. Standard errors (used only for the 2σ-lower coverage that sets the error cut-off) are σ²(JᵀJ)⁻¹ as `summary.nls`. Topologies ≥ 1 (R2-WP7, A19-19; `FitGenomeScopeModel(…, topology)`, MCP `topology`): ploidy 1–3 topology 1 (= the default model), ploidy 4 topologies 1–2, ploidy 5 topologies 1–5, ploidy 6 topologies 1–16 — restricted genotype-class models with `p − 1` rates (`nls_peak.R` `p_to_num_r` = 0, 1, 2, 3, 4, 5), α_j regenerated from `model_functions.R` by the same generator; `topology = -1` fits every topology of the ploidy and keeps the better by `eval_model` (`estimate_genome_peak.R`); the chosen topology is reported (`GenomeScopeEstimate.Topology`). Not ported: `transform_exp` ≠ 1, plots/testing output. The MINPACK optimiser (`lmdif` with `lmpar`/`fdjac2`, F331) is available as `optimizer = Minpack` (see the Optimiser paragraph above).

**Verification.** Oracle `tools/review/oracles/B10/genomescope_fit_oracle.py` (independent Python transcription of the driver with `scipy.optimize.least_squares` and `scipy.stats.nbinom`) on 6 simulated spectra (Poisson noise, error k-mers): C# equals the oracle to kmercov 2e-4, genome size 1e-3, heterozygosity 2e-4 (absolute); planted parameters are recovered (diploid het 0.002 → 0.00201, 0.015 → 0.01498, d 0.25 → 0.2502, kmercov 30 → 29.995; triploid, tetraploid, haploid likewise).

**Topology verification (R2-WP7).** Mass conservation of the regenerated tables: Σ_j j·α_j = p(1 + d) (full) and p(1 − d) (unique part) for all 31 (ploidy, topology) pairs; topology 0 reproduces the previous generation on 2400/2400 random inputs. Oracle `genomescope_fit_oracle.py … topology` on 8 simulated spectra (ploidy 2–6, topologies 1–3 and `-1`; `TestData/Assembly/genomescope_topology_oracle.jsonl`): planted rates recovered for ploidy ≤ 4 (e.g. p = 4 topology 1 planted 0.004/0.006/0.008 → 0.00389/0.00606/0.00797), summed heterozygosity, k-mer coverage, d and length to 1e-3 for ploidy 5–6, and `-1` selects the planted topology.

### 6.5 Spliced protein-to-genome alignment (miniprot model)

`FindSplicedProteinHits` / `AssessSplicedProteinCompleteness` (MCP `find_spliced_protein_hits`, `assess_spliced_protein_completeness`; `GenomeAssemblyAnalyzer.SplicedProteinAlignment.cs`) align a protein marker to the assembly with splicing [8]. **Scoring** (miniprot `mp_mapopt_init` / `ns_opt_init` defaults, transcribed from `nasw-sse.c` / `nasw-tab.c`): BLOSUM62 residue–codon matches (a stop against another residue −23), protein gap 11 + k (I), in-frame codon deletion 11 + k (D; deleting a stop codon costs 23), frameshift 23 (1 or 2 nt, with or without a residue), introns in phase 0 / 1 / 2 (A / B / C states) at cost intron-open 29 + donor + acceptor, where donor (last exon nucleotide `n`, intron `GT`): 0 with context `n=G` and a following A/G, 8 otherwise; `GC` with `n=G` 15; `AT` 21; any other signal 30; acceptor: `AG` 0 after a pyrimidine, 8 otherwise; `AC` 21; other 30 (generic model `sp = {8,15,21,30,0,0}`). As in miniprot's DP the residue of a codon split by an intron scores 0 in the alignment score (its identity is counted from the joined codon).

**Search**: tblastn-style seed hits (E ≤ `seedMaxEValue`, section 6.3) are clustered per contig and strand (gap ≤ `maxIntron`); each cluster defines a window (+3 nt per unaligned marker residue + `maxIntron`, at most `SplicedMaxWindowCells` = 6e6 nucleotide × residue cells), reverse-complemented on the minus strand, aligned by the local spliced DP. The output has exons (contig coordinates, marker residue ranges), intron signals, score, identity and coverage; completeness uses the compleasm rules of 6.1 on the spliced hits (a gene with introns = one Complete hit).

**Stop accounting (miniprot `align.c` / `format.c`, R3-WP6b).** `SplicedProteinHit.StopCodons` = `n_stop` of `mp_extra_cal`: in-frame stop codons of the genetic code counted in match columns (also when the residue is a `*`), in every deleted codon of a D column, and in the joined codon of a residue split by a phase-1 / phase-2 intron (frameshift columns and codons containing N, which miniprot maps to X, are not counted); `ExonStopCodons` is the per-CDS `StopCodon=` count (the split codon belongs to the upstream exon). `DistStop` = `mp_extra_stop`: from the first nucleotide after the alignment, codons `[j, j+2]` for `j = ve, ve+3, ...` while `j+2 < ae` (here the end of the alignment window; miniprot's `ae` is its extension window) -> the distance of the first stop codon, -1 if none. `TerminalStop` = the `stop_codon` feature: when `qe == qlen` and `dist_stop == 0` (miniprot GFF3 appends it to the last CDS, GTF keeps it separate), the three nucleotides after the last exon in contig coordinates; `Hit` and `Exons` exclude it. Verified against the oracle (stops mode of `spliced_protein_oracle.py`, 48 genes with 0-2 planted internal stops, terminal stop present / absent / marker tail not in the gene, 0-3 introns, both strands). compleasm ignores all of it (section 6.2).

**Differences to miniprot (not simplifications of the scoring model)**: (a) miniprot chains k-mer anchors and aligns globally between them with X-drop extension at the ends; here the locus is found with the existing tblastn seeding and aligned with free (local) ends in one window, so a gene whose exons are all too short to seed (E > `seedMaxEValue`) is missed and the window size is bounded (`SplicedMaxWindowCells`); (b) a minimum intron length (`minIntron`, default 30) replaces miniprot's clean-up of tiny phase-1/2 introns (`ns_fix_tiny_UV`); (c) no per-locus E-value; (d) the genetic code is selectable (`geneticCode`), the donor/acceptor model is unchanged; (e) no external splice-site score track (`--spsc`, `ss[]`).

**Verification.** Oracle `tools/review/oracles/B10/spliced_protein_oracle.py`: independent Python DP (Biopython BLOSUM62 and standard codon table, back-pointer traceback) on 24 genes planted into random DNA with 0-3 introns of every phase (GT-AG, GC-AG, AT-AC), both strands, 0 / 10 % marker substitutions; C# equals the oracle on score, exons, intron signals, identities and frameshifts on all cases, and the planted exon structure is recovered end to end through `FindSplicedProteinHits`. The real `miniprot` binary was not built or run (third-party code is not executed in this environment), so the DP is validated against an independent transcription of its recurrences, not against miniprot output.

## 8. References

1. Manni M et al. 2021. BUSCO update. Mol Biol Evol 38(10):4647-4654; `busco_tools/hmmer.py`. https://gitlab.com/ezlab/busco
2. Huang N, Li H. 2023. compleasm. Bioinformatics 39(10):btad595; `compleasm.py` v0.2.6. https://github.com/huangnengCSU/compleasm
3. Rhie A et al. 2020. Merqury. Genome Biol 21:245; `eval/qv.sh`, `eval/spectra-cn.sh`, `build/filt.sh`. https://github.com/marbl/merqury
4. Vurture GW et al. 2017. GenomeScope. Bioinformatics 33(14):2202-2204; `genomescope.R`. https://github.com/schatzlab/genomescope
5. Camacho C et al. 2009. BLAST+. BMC Bioinformatics 10:421 (blastn `word_size`, scoring).
6. Karlin S, Altschul SF. 1990. PNAS 87:2264-2268; Altschul SF et al. 1997. Nucleic Acids Res 25:3389-3402; NCBI `blast_stat.c`.
7. Ranallo-Benavidez TR, Jaron KS, Schatz MC. 2020. GenomeScope 2.0. Nat Commun 11:1432; `genomescope.R`, `R/model_functions.R`, `R/nls_peak.R`, `R/estimate_genome_peak.R`, `R/eval_model.R`, `R/score_model.R`, `R/report_results.R` (commit 8f25e3a2). https://github.com/tbenavi1/genomescope2.0
8. Li H. 2023. Protein-to-genome alignment with miniprot. Bioinformatics 39(1):btad014; `align.c`, `nasw.h`, `nasw-sse.c`, `nasw-tab.c`, `options.c` (github.com/lh3/miniprot, master).

### 6.6 BLAST X-drop extension (default since R3-WP11, F390/F462)

`FindProteinMarkerHits(...)` / `AssessProteinCompleteness(...)` (default `extension: ProteinExtension.BlastXDrop`; `Exhaustive` explicit) run the NCBI BLAST+ protein HSP pipeline implemented in `BlastProteinExtension` (Alignment project), per translated frame:

1. **Two-hit ungapped extension** (`aa_ungapped.c` `s_BlastAaWordFinder_TwoHit`, `s_BlastAaExtendTwoHit`): per-diagonal last-hit/flag array of size 2^k >= query length + window (diagonals alias exactly as in BLAST), non-overlapping hits within the window (40), left extension from the second hit must reach the first hit, then right extension; X-drop = ceil(7 ln 2 / lambda_u) and gap trigger (Int4)((22 ln 2 + ln K_u)/lambda_u) use the QUERY-SPECIFIC ungapped Karlin-Altschul block of `BlastUngappedKarlin` (`Blast_ScoreBlkKbpUngappedCalc`: lambda, K, H of the score distribution of the marker's own residue composition against the Robinson-Robinson background; standard composition: 0.3176 / 0.134 / 0.401, X-drop 16, trigger 41; a biased marker has e.g. 15-19), the HSP is kept at the cut-off min(gap trigger, `BLAST_SpougeEtoS(evalue, m, n = 3, db = total/3)` = the largest non-significant score at the constant subject length 3, F460). Seeding: the lookup table holds the neighbouring words (BLOSUM62 score >= T = 13) over the whole subject alphabet incl. `*` and `X`, plus every exact query word even when its self-score is below T.
2. **Preliminary gapped extension** (`blast_gapalign.c` `BLAST_GetGappedScore`, `s_BlastProtGappedAlignment`, `Blast_SemiGappedAlign`): ungapped HSPs sorted by score, those contained in an earlier gapped HSP of the HSP tree skipped (`s_HSPIsContained`; the tree drops an HSP sharing its start or end point with a better one, `BlastIntervalTreeAddHSP`, F461), seed = centre of the best 11-residue window (`BlastGetStartForGappedAlignment`), affine X-drop DP (`ALIGN_EX` recurrence, gap 11 + k, X-drop (Int4)(15 ln 2 / 0.267) = 38), HSP kept when its score reaches the hit cut-off (`BLAST_SpougeEtoS` at n = 3; with sum statistics `BLAST_Cutoffs` with search space 9 lowers it to 1, the E-value reaps decide), common-endpoint purge per frame.
3. **Traceback phase** (`blast_traceback.c` `Blast_TracebackFromHSPList`): all frames' HSPs sorted by score, containment test (frame sign only, frame-local coordinates, as in `s_HSPIsContained`), realignment with traceback from the preliminary seed with the final X-drop 64 (25 bits), `Blast_HSPListPurgeHSPsWithCommonEndpoints`, final containment pass. `Blast_HSPReevaluateWithAmbiguitiesGapped` is not reached for protein programs (purge is forced, `extra_start == hspcnt`).
4. E-values / sum statistics are the existing code (F370).

**Measured agreement with real tblastn 2.12.0** (`-comp_based_stats 0 -seg no -evalue 10`; R3-WP11 state): the complete HSP list including all weak (raw 13-40) HSPs is identical in 150/150 (100 %) and 130/130 (100 %) cases of the first two corpora with and without sum statistics, and in 109/110 (99.1 %) cases of the composition-biased / repeat-rich corpus (`tblastn_cbs_oracle.jsonl`, sum statistics on = `cbs0`, off = `cbs0_nosum`); the exhaustive mode reproduces 12/150. Because that is >= 95 % on all three corpora, `BlastXDrop` is the default extension (F462); the engine runs at the requested `maxEValue` like `tblastn -evalue` (F464) (cut-off scores and both E-value reaps depend on it), and the lists stay identical at other E-values (150/150 at 0.001, 1, 10, 100; 130/130 at 0.001, 1, 10; 110/110 on the biased corpus at 0.001 and 1, 109/110 at 10; sum statistics on and off). Two origins were found in R3-WP11 and ported: (1) F460 - the hit-saving / ungapped cut-off of tblastn 2.12.0 is `BLAST_SpougeEtoS(evalue, m, n, db)` (the largest non-significant score, no offset) with the CONSTANT subject length n = 3 (not the minimum subject length): the lowest `-evalue` at which a weak HSP of score U is reported equals `Spouge(U + 1; m, 3, db = total/3)` for 13 measured HSPs over 14 databases (error 0.3 %, the bisection resolution), independent of the number and length of the contigs; the empirical "+1 offset" of R3-WP8 was the shadow of this (E_c is steeper than E at the real subject length, so it matters only below raw ~21); sum statistics cut-off: `BLAST_Cutoffs` with search space min(m, 3) x 3 = 9 gives 1, so the E-value reaps alone decide; (3) F463 - the tie-break of `Blast_HSPListPurgeHSPsWithCommonEndpoints` (`s_QueryOffsetCompareHSPs`: equal start and score: the LONGER query/subject end first, so the longer of two equal-score HSPs with a common start is kept; the comment of the C text says the opposite) - 4 further biased cases; (2) F461 - `BlastIntervalTreeAddHSP` (`eQueryAndSubject`) does not add an HSP that shares its start or end point (query and subject offset) with a better HSP of the tree and removes a worse one (`s_IntervalTreeHasHSPEndpoint`, `s_HSPsHaveCommonEndpoint`: higher score, then shorter query extent, then shorter subject extent, a tie keeps the tree HSP); the HSP list keeps every saved HSP, so lower-scoring ungapped HSPs inside a dominated gapped HSP are still extended (this was the tandem-repeat case 61 of the biased corpus and 16 further cases). What remains: biased-corpus case 41 (one extra weak HSP, raw 22, that tblastn does not report at any `-evalue`); and composition-based statistics (tblastn's default `-comp_based_stats 2`, not ported).

### 6.7 Composition-based statistics (`-comp_based_stats 1/2/3`, default Mode2 since R3-WP12, F470-F477)

`CompositionBasedStatistics { None, Mode1, Mode2, Mode3 }` on `FindProteinMarkerHits` / `AssessProteinCompleteness` (MCP `compositionBasedStatistics`: none | mode1 | mode2 | mode3 or 0-3; omitted = Mode2 with the BLAST X-drop extension, None with `Exhaustive`; an explicit mode other than None with `Exhaustive` is an `ArgumentException`). `None` is tblastn `-comp_based_stats 0` (sections above).

With a mode 1-3 tblastn does not run `Blast_TracebackFromHSPList`; `Blast_RedoAlignmentCore_MT` (`blast_kappa.c`) re-scores every preliminary HSP that survived the preliminary E-value reap (modes 2/3: the preliminary cut-off score and reap use 5 x the E-value, `BlastHitSavingParametersUpdate` `cbs_stretch`) and replaces the HSP list. Port (`BlastCompositionRedo`, `BlastCompositionAdjustment`, `BlastSeg`, Alignment project):

1. **Scaled system:** `SCALING_FACTOR` 32: the BLOSUM62 frequency-ratio matrix is rounded at `lambda_ideal / 32`, gap costs become 352 / 32, lambda 0.267 / 32, the final X-drop `(int)(25 ln2 / lambda_scaled)`; scores are divided by 32 and rounded at the end (`s_HSPListNormalizeScores`), E-values use the scaled integer score (Spouge with lambda/32, `BLAST_SpougeStoE`) and, with sum statistics, `BLAST_LinkHsps` with the nucleotide subject length.
2. **Windows (`Blast_RedoOneMatch`):** every HSP gets the window [begin - 200, end + 200) of its frame; windows of one frame that touch are joined, alignments inside a window sorted by score; per window the subject range is translated and **SEG-filtered** (`BlastSeg`: window 10, locut 1.8, hicut 2.1; masked residues become X) unless the alignment is near identical (`s_preliminaryTestNearIdentical`: at least min(query length, 50) residues and >= 1.74 bits per position, then `s_TestNearIdentical`: > 96 % identities with 8-residue shifts).
3. **Composition (`Blast_ReadAaComposition`, `Blast_GetCompositionRange`):** the query composition (20 standard residues, U counted as C) and the subject composition of the alignment region extended up to 20 residues beyond the nearest stop codons.
4. **Matrix (`Blast_AdjustScores`):** Mode1 `Blast_CompositionBasedStats` (observed lambda of the start matrix under the pair composition, ratio clamped to [0.5, 1], frequency ratios rescaled); Mode3 always, Mode2 when `Blast_ChooseMatrixAdjustRule` finds it useful (distance > 0.16, length ratio > 3 and angle > 70 degrees keep the scaled old matrix; compositions whose two top residues exceed 0.4 force the adjustment), `Blast_CompositionMatrixAdj`: target frequencies from `Blast_OptimizeTargetFrequencies` (Newton on the Lagrange system, relative entropy 0.44, 20 pseudocounts, Cholesky `Nlm_*` solver), scores `log(x / (r c)) / lambda_scaled` with X/B/Z/J/U/O rows, stop row from the start matrix.
5. **Realignment (`s_RedoOneAlignment`):** `BLAST_GappedAlignmentWithTraceback` from the preliminary gapped start with the adjusted matrix; kept when the scaled score reaches `cutoff_score_min x 32`; `s_WithDistinctEnds` removes alignments of the same frame that share an end; `s_HitlistReapContained`; E-values; HSPs with E above the cut-off dropped.

Limits: BLOSUM62 only; no unified p-values (blastp/blastx only: `s_HitlistEvaluateAndPurge`), no Smith-Waterman traceback (`-use_sw_tback`). The near-identical fraction constant is 0.96 (the master text has 0.95; the installed 2.12.0 behaves as 0.96, Evidence R3-WP12).

**Measured agreement with real tblastn 2.12.0** (`-seg no`): modes 1, 2 and 3 reproduce the complete HSP list, scores and E-values in 110/110 composition-biased and 160/160 unbiased / near-identical cases at `-evalue` 10 (modes 1, 2, 3), 1 and 0.001 (modes 1, 2); the adjusted matrices equal an independent numpy/scipy computation in 48/48 pairs (784 cells each), SEG equals `segmasker` in 150/150 proteins. Mode 0 stays at 109/110 biased (case 41: one extra weak HSP, not isolated) and 160/160 unbiased. The default flip (Mode2) follows the >= 95 % rule (100 %).

**MCP helpers (R4-WP3, F493).** `blast_evalue` (`BlastStatistics`: BLOSUM62 Karlin-Altschul parameters, bit score, length adjustment, E-value, Spouge E-value), `blast_karlin_p_to_e` (`BLAST_KarlinPtoE`), `protein_local_align`, `parse_busco_score_cutoffs` / `parse_busco_length_cutoffs` (BUSCO cut-off file text).
