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

- **HMMER lineage-profile search.** BUSCO / compleasm search protein HMM profiles with lineage score and length cut-offs through gene predictors or miniprot. Here the caller's nucleotide markers are aligned directly: no profile score cut-off, no lineage datasets (multi-GB data and external tools).
- **Spliced alignment.** `FindProteinMarkerHits` is tblastn-style (one alignment per diagonal cluster in one frame): there is no miniprot-style spliced protein-to-genome alignment, so introns and frameshifts split a marker into separate hits (Fragmented) instead of one Complete gene (A11-3b). No composition-based statistics and no HSP sum statistics.
- **GenomeScope negative-binomial mixture fit.** Heterozygosity, duplication and the four-peak `nlsLM` model are not fitted; the observed mode above the Merqury valley stands for 2·kcov. For a heterozygous genome whose heterozygous peak is highest the size is about twice too large unless `expectedCoverage` is the homozygous peak.
- The E-value is available only for scoring systems tabulated by NCBI (`BlastDna` is); no composition-based statistics.
- `identityThreshold` default 0.9 is a nucleotide convention, not compleasm's 0.4 protein default.

### 6.3 Translated protein marker search (tblastn-style)

`AssessProteinCompleteness` / `FindProteinMarkerHits` (MCP `assess_protein_completeness`, `find_protein_marker_hits`) search protein markers in the six-frame translation of the assembly (`Translator.TranslateSixFrames`, standard code):

- **Seeding (BLAST+ tblastn).** Word size 3; each marker word's neighbourhood = all 20³ words with BLOSUM62 score ≥ T (default 13, `neighborhoodThreshold`); two non-overlapping word hits on one diagonal within A = 40 residues (`twoHitWindow`; 0 = one-hit) trigger the diagonal. Words with B/Z/X/`*` are not seeded.
- **Alignment.** Triggered diagonals are clustered (split where they differ by more than half the marker length) and each cluster is aligned by `ProteinAligner.LocalAlignAffine`: Smith-Waterman-Gotoh, NCBI BLOSUM62, gap of length k costs 11 + k (BLAST existence 11, extension 1); `*` scores −4.
- **Statistics.** Bit score (0.267·S − ln 0.041)/ln 2 (NCBI `blosum62_values` 11/1: λ 0.267, K 0.041, H 0.14, α 1.9, β −30, also the 10 other tabulated gap pairs via `BlastStatistics.GetBlosum62GappedParameters`); E-value by Spouge's finite-size correction exactly as BLAST+ reports gapped protein hits (`BlastStatistics.SpougeEValue`, `BLAST_SpougeStoE`): m = marker length, n = translated frame length, scaled by (assembly length / 3) / n. Default cut-off `maxEValue` 1e-3 (BUSCO tblastn; BLAST+ default 10); `null` disables it.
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

## 8. References

1. Manni M et al. 2021. BUSCO update. Mol Biol Evol 38(10):4647-4654; `busco_tools/hmmer.py`. https://gitlab.com/ezlab/busco
2. Huang N, Li H. 2023. compleasm. Bioinformatics 39(10):btad595; `compleasm.py` v0.2.6. https://github.com/huangnengCSU/compleasm
3. Rhie A et al. 2020. Merqury. Genome Biol 21:245; `eval/qv.sh`, `eval/spectra-cn.sh`, `build/filt.sh`. https://github.com/marbl/merqury
4. Vurture GW et al. 2017. GenomeScope. Bioinformatics 33(14):2202-2204; `genomescope.R`. https://github.com/schatzlab/genomescope
5. Camacho C et al. 2009. BLAST+. BMC Bioinformatics 10:421 (blastn `word_size`, scoring).
6. Karlin S, Altschul SF. 1990. PNAS 87:2264-2268; Altschul SF et al. 1997. Nucleic Acids Res 25:3389-3402; NCBI `blast_stat.c`.
