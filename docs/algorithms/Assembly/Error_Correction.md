# K-mer Spectrum Read Error Correction

| Field | Value |
|-------|-------|
| Algorithm Group | Assembly |
| Test Unit ID | ASSEMBLY-CORRECT-001 |
| Related Projects | Seqeron.Genomics.Alignment |
| Implementation Status | Complete (Musket 1.1 port; see §5.4 deviations) |
| Last Reviewed | 2026-11-25 |

## 1. Overview

K-mer spectrum error correction repairs substitution errors in sequencing reads by exploiting the fact that, at sufficient depth, a correct k-mer recurs many times across reads while a k-mer carrying a sequencing error is rare. The algorithm classifies k-mers as *trusted* (multiplicity ≥ a coverage cut-off) or *untrusted*, then changes bases that are covered only by untrusted k-mers [1][2]. Seqeron implements Musket [1] (port of musket-1.1 `ParaCorrect`): stage 1 is the conservative two-sided correction (unique alternative, ≤1 error per k-mer, ambiguity ⇒ unchanged); the opt-in full corrector adds Musket's aggressive one-sided stage and voting stage and counts canonical (both-strand) k-mers. It is a deterministic heuristic, not a maximum-likelihood corrector.

## 2. Scientific / Formal Basis

### 2.1 Domain Context

High-throughput sequencing reads contain base-call errors (predominantly substitutions for Illumina). For a genome sequenced to coverage *c*, a k-mer from the true genome appears with multiplicity centred on a high value, whereas a k-mer produced by a base-call error appears rarely. Plotting k-mer multiplicities yields a histogram with a high-coverage mode (genomic k-mers) separated by a valley from a low-coverage mode (error k-mers); the valley defines the coverage cut-off [1][2].

### 2.2 Core Model

Let *S* be the multiset of all length-*k* substrings (k-mers) over all reads, and let `mult(x)` be the multiplicity of k-mer *x* in *S*. Given a cut-off *t*:

- A k-mer *x* is **trusted** (solid) iff `mult(x) ≥ t`, and **untrusted** (weak) otherwise [1][3].
- A read position *i* is **trusted** iff some k-mer covering *i* is trusted; bases inside trusted k-mers are assumed correct and are not modified [1][2].
- For an untrusted position *i*, the **two-sided correction** seeks a base *b* that makes the **leftmost and the rightmost** k-mer covering *i* trusted (Musket: "evaluates both the leftmost and the rightmost k-mers that cover position i"; musket-1.1 `paraCorrectCoreTwoSides`). The correction is applied only if such *b* is **unique**; if zero or more than one candidate qualifies, the base is left unchanged (ambiguity) [1]. Each iteration applies only the first such correction (left to right) and recomputes the trusted bases.
- With `CountReverseComplement`, `mult(x)` = occurrences of *x* plus occurrences of its reverse complement (Musket counts the canonical representative; a palindromic k-mer once per occurrence).

Corrections are single-base substitutions; the rule conservatively assumes at most one substitution error per k-mer [1]. Quake frames the same operation as a search for a set of single-base edits that makes all k-mers in the error region trusted [2].

### 2.3 Modeling Assumptions

| ID | Assumption | Consequence if Violated |
|----|------------|--------------------------|
| ASM-01 | Errors are substitutions (no indels) | Indel errors are not corrected and may shift k-mers, defeating correction [1][2] |
| ASM-02 | At most one error per k-mer | Multiple close errors in one k-mer may be uncorrectable [1] |
| ASM-03 | The cut-off separates genomic from error k-mers | Too-low/high cut-off mislabels k-mers (a solid k-mer may carry an error; a weak k-mer may be error-free) [2][3] |

### 2.4 Properties and Invariants

| ID | Invariant | Holds because |
|----|-----------|---------------|
| INV-01 | Output read count = input read count | Each read maps to exactly one corrected read [1][2] |
| INV-02 | Each output read length = its input length | Only substitutions are applied (no indels) [1][2] |
| INV-03 | A position covered by a trusted k-mer is never modified | Trusted-base rule [1][2] |
| INV-04 | In the two-sided stage a base changes only to the unique base making its leftmost and rightmost covering k-mers trusted | Two-sided unique-alternative rule [1] |
| INV-05 | Deterministic output | Spectrum built once; Musket candidate order and libstdc++ region-heap order reproduced |

INV-03/INV-04 hold for the two-sided stage (the three-argument overload, `MaxErrorsPerKmer = 0`); Musket's voting stage (stage 3) may change a trusted base.

## 3. Contract

### 3.1 Inputs and Parameters

| Name | Type | Default | Description | Constraints |
|------|------|---------|-------------|-------------|
| reads | `IReadOnlyList<string>` | required | Reads to correct (ASCII case-insensitive) | non-null; no null element |
| kmerSize | `int` | 21 | k-mer length *k* (Musket `option.cpp`: default `-k` 21) | ≥ 1 |
| minKmerFrequency | `int?` | `null` = automatic | Trusted cut-off *t* (Musket `-minmulti`). `null` (default, as Musket's `-minmulti -1`, `option.cpp` `threshold = -1`) estimates it from the k-mer multiplicity histogram valley (`EstimateKmerCutoff`, port of `main.cpp findWatershed`; the estimate is always ≥ 3). **Default flipped in R1-WP8 from the constant 3** (3 is only the smallest value the estimator can return) | ≥ 1 (0 allowed with `VerbatimMusket11`) |
| options | `ErrorCorrectionOptions` | (3-arg overload: `Musket` preset = all three stages, `-maxiter 2 -maxerr 4`, since R3-WP2 A20-3; `TwoSided` = stage 1 only is the explicit opt-out) | `CountReverseComplement` (Musket: true), `MaxIterations` (`-maxiter`, Musket 2, ≥ 1), `MaxErrorsPerKmer` (`-maxerr`, Musket 4, 0 = stage 1 only, ≥ 0); `ErrorCorrectionOptions.Musket` = Musket 1.1 defaults; `TwoSidedForwardStrand` = explicit forward-strand-only opt-out; `VerbatimMusket11` / `MusketExact` = reproduce musket-1.1 exactly (§5.4) | non-null |

### 3.2 Output / Return Value

| Field | Type | Description |
|-------|------|-------------|
| (return) | `IReadOnlyList<string>` | Corrected reads, upper-cased, in input order; count and per-read length preserved |

### 3.3 Preconditions and Validation

Null `reads`/`options` → `ArgumentNullException`; null read element → `ArgumentException`; `kmerSize < 1`, `minKmerFrequency < 1` (a cut-off of 0 would trust absent k-mers; accepted only with `VerbatimMusket11`, where it reproduces Musket's `-minmulti 0`, and `< 0` always rejected), `MaxIterations < 1`, `MaxErrorsPerKmer < 0` → `ArgumentOutOfRangeException`. Reads are ASCII upper-cased. A read shorter than *k* contributes no k-mers and is returned unchanged (upper-cased; Musket skips it). The k-mer spectrum (Core `SequenceExtensions.CountKmersSpan`) is built once from the original reads and is not updated during correction. Substitution candidates are A, C, G, T; non-ACGT symbols are never produced. **Non-ACGT symbols (A2-5)** follow Musket's 2-bit encoding (`kmer.cpp` `Kmer::encode`: every entry other than A/C/G/T and a/c/g/t is 0 = A): the spectrum and every k-mer lookup see the read upper-cased with each non-ACGT symbol (N, IUPAC code, U, any other character) replaced by A, so a k-mer containing an N counts as the same k-mer with an A there; a base that no correction stage assigns keeps its (upper-cased) input symbol, so an N at a base whose folded k-mers are all trusted survives, and an N whose folded k-mers are untrusted is replaced by the unique trusted alternative like any substitution error (the original code of such a base is A, so A is not offered as an alternative). Oracle: `tools/review/oracles/B10/wp4_oracle.py` (`musket_fold_correct` over the Musket stage 1-3 transcription); 375 random cases x 7 seeds with N/IUPAC/U/lower-case noise equal the C# output.

## 4. Algorithm

### 4.1 High-Level Steps

1. Build the k-mer spectrum: count every overlapping length-*k* substring across all reads (Core `CountKmersSpan`); with `CountReverseComplement` merge each k-mer with its reverse complement (Core `TryGetReverseComplement`).
2. For each read (musket-1.1 `ParaCorrect`):
   - **Stage 1** (≤ `MaxIterations` iterations): if every base is trusted, stop. Otherwise scan left to right; at the first untrusted position *i* whose leftmost and rightmost covering k-mers have exactly one common trusted alternative, substitute it and start the next iteration; if none exists, leave stage 1.
   - **Stage 2** (for e = 1..`MaxErrorsPerKmer`, ≤ `MaxIterations` iterations each, regions alternately longest-first / shortest-first): extend every maximal run of trusted k-mers to the right and to the left. An untrusted k-mer is fixed at its new end base by the unique trusted alternative, else by the first alternative of strictly highest multiplicity whose following (preceding) `MaxErrorsPerKmer − e + 1` k-mers are trusted; stop at the first unfixable k-mer or at a trusted base; more than e corrections within k bases are discarded.
   - **Stage 3** (after each e): each untrusted k-mer votes for every single substitution that makes it trusted; if the maximum vote is ≥ 3, each base whose maximum is reached by exactly one alternative is replaced. An error-free read stops all stages.
3. Return the corrected reads in input order.

### 4.2 Decision Rules, Scoring, Reference Tables, or Data Structures

- **Trusted cut-off** *t* (`minKmerFrequency`): `mult(x) ≥ t ⇒ trusted` [1].
- **Candidate alphabet:** `{A, C, G, T}`, enumerated as Musket does: on the representative strand (`km < twin ? km : twin` under Musket's packed 2-bit `memcmp` order), cyclically after the original base. The order only decides stage-2 ties of equal multiplicity.
- **Spectrum:** a hash map `k-mer → multiplicity` (ordinal string keys, span lookups).
- **Stage-3 minimum vote:** 3 (musket-1.1 `fixErroneousBase(.., 3, ..)`).

### 4.3 Complexity

| Operation | Time | Space | Notes |
|-----------|------|-------|-------|
| Build spectrum | O(N·L·k) | O(distinct k-mers · k) | N reads of length L; substring of length k per position |
| Stage 1 (one iteration) | O(L · k) | O(L + k) | solids + two probes of ≤3 alternatives per untrusted position; ≤ L iterations to convergence |
| Stages 2–3 | O(L · k²) per iteration | O(L) | look-ahead ≤ `MaxErrorsPerKmer` k-mers; voting 3k alternatives per untrusted k-mer |
| Total (3-arg) | O(N·L·k + Σ iterations · L · k) | O(distinct k-mers · k) | |

## 5. Implementation Notes

### 5.1 Location and Entry Points

**Implementation location:** [SequenceAssembler.cs](../../../src/Seqeron/Algorithms/Seqeron.Genomics.Alignment/SequenceAssembler.cs)

- `SequenceAssembler.ErrorCorrectReads(reads, kmerSize, minKmerFrequency)`: two-sided stage to convergence over a canonical spectrum (= `ErrorCorrectionOptions.TwoSided`); `ErrorCorrectionOptions.TwoSidedForwardStrand` is the explicit forward-only opt-out.
- `SequenceAssembler.ErrorCorrectReads(reads, kmerSize, minKmerFrequency, ErrorCorrectionOptions)`: Musket corrector; `ErrorCorrectionOptions.Musket` = Musket 1.1 defaults (also what the 3-argument overload uses).
- Private: `BuildKmerSpectrum` (Core `CountKmersSpan`), `MusketCorrector` (`TwoSided` = `paraCorrectCoreTwoSides`, `OneSided` = `paraCorrectCore`, `SelectAllMutations`, `Successor`, `Predecessor`, `VoteAndFix`), `LibstdcxxSort.PushHeap`/`PopHeap` (shared libstdc++ heap order).
- `SequenceAssembler.EstimateKmerCutoff(reads, kmerSize, canonical)` / `EstimateKmerCutoff(histogram)` / `BuildKmerMultiplicityHistogram(reads, kmerSize, canonical)`: Musket's automatic cut-off (`main.cpp findWatershed`) and the histogram it scans (`thread.cpp excludeunique` + the stage-4 merge: bins for multiplicity ≥ 2, one worker thread = Musket's default, top multiplicity bin dropped as in `j < maxMulti`, 512-bin table).
- MCP: `error_correct_reads` (`minKmerFrequency` optional = automatic, `musket`, `countReverseComplement`, `maxIterations`, `maxErrorsPerKmer`, `musketExact`, `maxTrim`, `multiKmerSizes`).

### 5.2 Current Behavior

The spectrum is computed once from the original reads and held fixed (as Musket). Stage 1 applies one correction per iteration and recomputes the trusted bases from the corrected read. Verified against a line-by-line Python transcription of musket-1.1 on 3000 random cases (Evidence). Search reuse: the repository suffix tree was **not** used — this is a frequency-table (hash-map) computation, not exact substring occurrence enumeration in one text; a suffix tree offers no advantage for counting overlapping k-mers across many short reads.

### 5.3 Conformance to Theory / Spec

**Implemented (verbatim from the cited theory/spec):**

- Trusted/untrusted classification by multiplicity cut-off [1][2].
- Trusted-base rule: a base covered by any trusted k-mer is not modified [1][2].
- Two-sided correction: change a base to the unique alternative making its leftmost and rightmost covering k-mers trusted, one correction per iteration [1].
- Ambiguity rule: >1 valid alternative ⇒ leave unchanged [1].
- Canonical k-mer counting, aggressive one-sided stage and voting stage (opt-in, `ErrorCorrectionOptions.Musket`) [1].
- Musket `-maxtrim` (`ErrorCorrectionOptions.MaxTrim`, default 0 = off): a read still not error-free after correction (ParaCorrect returned false; a maximum vote of 0 also counts as error-free, as in Musket) is cut to its longest run of trusted k-mers (+ k) when at most `MaxTrim` bases are removed; uses the first k-mer size's spectrum (`isTrimmable`). This is the only option that changes read length (INV-02 holds for `MaxTrim = 0`).
- Musket `-multik` (`ErrorCorrectionOptions.MultiKmerSizes`, default null = off): the k-mer sizes (listed order; Musket's CLI uses explicit sizes largest first, default 21 then 23) are applied to each read in turn, the corrected read feeding the next size, until one reports the read error-free; each size uses its own estimated cut-off (the explicit `minKmerFrequency` is ignored, as Musket's multik mode sets every watershed to -1). Oracle `tools/review/oracles/B10/wp21_musket_trim_multik_oracle.py`, 3000/3000 random cases equal.
- Single-base substitution model (no indels) [1][2].

**Intentionally simplified:**

- k selection: fixed Musket default k = 21 (as Musket without `-k`); **consequence:** caller should pass *k* suited to the genome size and depth [2].

**Not implemented:** none of the Quake options; `--gc` and `--int` are available as opt-in modes of `ErrorCorrectReadsQuake` (R4-WP11a, A21-38):

- `QuakeOptions.PerAtCutoffs` (`quake.py --gc`; `cov_model.py model_q_gc_cutoffs`): the q-mer counts are split by the number of A/T in the canonical k-mer, the `cov_model_qmer.r` model is fitted per AT count 1..k-1 (`GcModelSampleSize` counts per bin, `quake.py` uses 15000) and the result is the k+1 cut-offs of `cutoffs.gc.txt` (index = AT count; the bins 1 and k-1 are repeated for 0 and k; each value is printed with R's `cat`, i.e. 7 significant digits); `bithash::tab_file_load(vector)` then trusts a k-mer when `count >= cutoffs[AT]`. `QuakeOptions.AtCutoffs` = the `correct -a` file given explicitly; `EstimateQuakeCutoffPerAt` = the model alone; `QuakeResult.AtCutoffs`.
- `QuakeOptions.IntegerCounts` (`quake.py --int`): `CountKmersQuake` (`count-kmers.cpp`: weight 1 per occurrence, canonical key, non-ACGT skipped) and `EstimateQuakeCutoffInteger` (`cov_model.r`: Pareto(1, shape) error component on integer bins, zeta copy number x Normal true component, five parameters, start (3, .9, 3, est.cov, 5 est.cov), histogram-weighted likelihood, `optim` BFGS `maxit = 5000`, cut-off = the smallest integer in 1..40 whose error/true ratio is below the goal). As in the R script `est.cov` returns the *row index* of the non-empty-bin histogram and has no peak-height check; where R would fail (no bin after the first valley, NA ratio when the histogram ends before coverage 40, no ratio below the goal, non-finite likelihood) an `InvalidOperationException` is thrown. The two modes cannot be combined (Quake's `--gc` branch reads a `cutoffs.gc.txt` that `--int` never writes).
- Verification (oracle `quake_gc_int_oracle.py`, independent transcription; R's BFGS, the zeta function and the correction engine are shared with `quake_oracle.py`): 24 integer-counting cases, 40 integer-model histograms (26 fits + 14 R failures; the 20 well-posed fits equal the oracle to 6 significant digits; on the degenerate surface where BFGS leaves p.e in (0, 1) both transcriptions end in different points of a flat valley with the same cut-off), 14 per-AT spectra (k = 7), 60 per-AT and 40 integer-count correction runs read by read.


**Quake q-mer corrector (opt-in, `SequenceAssembler.ErrorCorrectReadsQuake`, audit A9-6, R1-WP21b)** — separate method; the Musket path above is unchanged. Source: Kelley, Schatz & Salzberg 2010 [2] and the Quake code (`count-qmers.cpp`, `cov_model_qmer.r`, `correct.cpp`, `Read.cpp`, `edit.cpp`) ported function by function:

- *MCP* (R2-WP6): `CountQmers` → tool `count_qmers`, `EstimateQuakeCutoff` → tool `estimate_quake_cutoff` (Alignment server).
- *q-mer counts* (`CountQmers`): a k-mer occurrence counts the product over its k bases of `max(0.25, 1 − 10^(−Q/10))`; canonical keys; occurrences with an N or weight ≤ 1e-4 are skipped; counts rounded to six decimals (Quake's `%f` counts file).
- *Cut-off* (`EstimateQuakeCutoff`): explicit (`QuakeOptions.Cutoff`, Quake `-c`) or the Quake mixture model: error component gamma(shape.e, scale.e) discretised to integer bins with weight p.e, true q-mers with zeta(zp.copy) copy number c ≤ 30 and Normal(c·u.v, c·var.v); the six parameters are fitted by R `optim(method = "BFGS")` — a port of R's `vmmin` with the finite-difference gradient (reproduces R's documented Rosenbrock result, Evidence), start (2, .9, .8, .5, c0, 3c0), c0 = `est.cov`; the cut-off is the count on a .01 grid in [argmax gamma density, 25] whose error/true ratio is closest to `Ratio` (200). The numerical optimiser is therefore implemented, not left out; the only deviation is that `random.sample` of 30000 counts is replaced by a deterministic evenly spaced subsample.
- *Correction*: per read BWA 3' trim (`-t 3`); untrusted k-mers → overlapping components; per component the chopped error region (adjacent trusted k-mers remove bases), else the whole region; substitutions are enumerated best-first by likelihood ∏ (1 − p_q)·P(obs | actual, q)·P(actual) / (p_q·P(obs)) with the learned quality-dependent error model (strict first pass, Gaussian kernel σ = 2 over quality), `float` likelihood arithmetic as the C++; the most likely set that makes all affected k-mers trusted is accepted unless another within ratio .1 exists (ambiguous → trim before the region); thresholds .000001 / .001 / .05 by the number of low-quality (< .99) bases in the region (`correct_cc`); reads shorter than `MinReadLength` (`-l 30`) are removed (`KeepUncorrected` = `-u`). Corrected bases get Phred 2.
- *Deviations (all documented in the XML remarks)*: counts from the `count-qmers` algorithm not Jellyfish; one in-order learning pass (Quake's OpenMP chunk schedule is thread dependent); a nucleotide never seen as a correction target keeps 1/3 (Quake divides 0/0); FIFO tie order in the likelihood queue (libstdc++ heap order unspecified); no 200 bp read limit (Quake's `bitset`); reads limited to ACGTN and Phred < 60 (Quake `max_qual`).
- Oracle: `tools/review/oracles/B10/quake_oracle.py` (Python transcription, numpy float32); 40 correction cases and 3 model fits embedded as jsonl; nothing of Quake was compiled or run.

### 5.4 Deviations and Assumptions

| # | Item | Type | Impact | Status | Notes |
|---|------|------|--------|--------|-------|
| 1 | k default 21 (Musket without `-k`); cut-off automatic by default, explicit value accepted | Resolved (R1-WP8 A9-3) | `EstimateKmerCutoff` = `findWatershed` on Musket's histogram; where the scan runs off the histogram (no rise; Musket reads past its `std::vector`, formally undefined) the never-written bins read 0 and the estimate is the histogram length (≥ 3) | resolved | oracle `musket_cutoff_oracle.py`; tests `EstimateKmerCutoff_*`, `ErrorCorrectReads_NullCutoff_*` |
| 2 | 3-arg overload counts canonical k-mers as Musket (default flipped from forward-only, audit A9-1) | Resolved | forward-only counting miscorrects reads from the opposite strand (test `ErrorCorrectReads_ReverseStrandReads_*`) | resolved | explicit opt-out `ErrorCorrectionOptions.TwoSidedForwardStrand` / `CountReverseComplement = false` |
| 3 | Reads shorter than 2k − 1: stage 1 probes the true leftmost covering k-mer | Deviation from musket-1.1 code (follows the paper) | musket-1.1 advances its left k-mer from position 0 and probes a spliced k-mer | opt-in exact: `VerbatimMusket11` | oracle `fix_quirks`; test `MusketExact_StageOneLeftKmerIsSplicedForShortReads` |
| 4 | Stage-2 left look-ahead tests the k-mers really preceding the corrected k-mer | Deviation from musket-1.1 code | musket-1.1 `predecessor(seq, ipos - 1, ..)` skips base ipos − 1 | opt-in exact: `VerbatimMusket11` | tests `ErrorCorrectReads_AggressiveStage_LookAheadUsesTruePrecedingKmers`, `MusketExact_StageTwoPredecessorSkipsABase` |
| 5 | Cut-off 1 honoured (and 0 rejected) | Deviation | Musket drops singleton k-mers (`main.cpp` stage 3 "Remove unique k-mers": multiplicity 1 → absent), so cut-off 1 acts as 2 and `-minmulti 0` trusts every k-mer; reads over 255 bases (`option.h MAX_SEQ_LENGTH`) are neither counted nor corrected | opt-in exact: `VerbatimMusket11` | tests `MusketExact_SingletonKmersAreDropped_*`, `MusketExact_ReadsOverTwoFiftyFiveBases_*`, `MusketExact_CutoffValidation_*` |
| 6 | Output fully upper-cased | **Not a deviation** (R1-WP8, source-checked) | the earlier claim that Musket keeps the input case of uncorrected bases is wrong for the program: `kseq.cpp kseq_read` applies `toupper` to every sequence character on input; only `-lowercase` writes corrected bases in lower case (not implemented) | matches Musket | test `MusketExact_LowerCaseInput_IsUpperCased_AsMuskets_Reader` |

**`ErrorCorrectionOptions.MusketExact`** (`Musket` + `VerbatimMusket11`, MCP `musketExact`; default unchanged) reproduces exactly: (1) singleton k-mers absent from the spectrum (effective cut-off ≥ 2; explicit cut-off 0 accepted = trust everything), (2) reads longer than 255 bases not counted and returned upper-cased uncorrected, (3) the stage-1 left-k-mer splice for reads shorter than 2k − 1 and (4) the stage-2 `predecessor(seq, ipos − 1, …)` skip. Counting is exact in Musket too (the Bloom filter only decides which k-mers get a hash-table entry; every occurrence is then counted), so no Bloom false-positive effect exists to reproduce. Oracle: `musket_cutoff_oracle.py` + `musket_oracle.py` (`exact=True`, `fix_quirks=False`).

## 6. Edge Cases and Limitations

### 6.1 Edge Cases

| Case | Expected Behavior | Rationale |
|------|-------------------|-----------|
| Null reads / options | `ArgumentNullException` | Contract validation |
| Null read element | `ArgumentException` | Contract validation |
| `kmerSize < 1`, `minKmerFrequency < 1`, `MaxIterations < 1`, `MaxErrorsPerKmer < 0` | `ArgumentOutOfRangeException` | |
| Read shorter than *k* | Returned unchanged (upper-cased) | No k-mers cover any position |
| All reads identical/error-free | Unchanged | Every position covered by a trusted k-mer (INV-03) |
| Ambiguous position | Unchanged | >1 valid alternative (INV-04) |
| No valid alternative | Unchanged | No substitution makes covering k-mers trusted |

### 6.2 Limitations

Corrects substitutions only; indel errors are unsupported and may degrade nearby correction (ASM-01). Stage 1 assumes ≤1 error per k-mer (ASM-02); stages 2–3 (opt-in) handle up to `MaxErrorsPerKmer`. Effectiveness depends on a cut-off that genuinely separates genomic from error k-mers; at low coverage or in repeats the cut-off mislabels k-mers (ASM-03). It is a greedy heuristic, not an optimal maximum-likelihood corrector (Quake's quality-aware likelihood search is the opt-in `ErrorCorrectReadsQuake`).

## 7. Examples and Related Material

### 7.1 Worked Example

**Numerical walk-through (k=3, cut-off=2):** reads `ACGTACGT` ×3 (true) and `ACGTTCGT` ×1 (substitution A→T at index 4).

Spectrum: `ACG=7, CGT=8, GTA=3, TAC=3, GTT=1, TTC=1, TCG=1`. Trusted (≥2): ACG, CGT, GTA, TAC. In `ACGTTCGT`, only index 4 is covered solely by untrusted k-mers (GTT, TTC, TCG). Leftmost covering k-mer GTT@2 (index 2): `A`→GTA(3) trusted, GTC/GTG absent; rightmost TCG@4 (index 0): `A`→ACG(7) trusted, CCG/GCG absent. The unique common base is `A`, so index 4 is corrected, yielding `ACGTACGT`. All four outputs are `ACGTACGT`.

**API usage example:**

```csharp
var reads = new[] { "ACGTACGT", "ACGTACGT", "ACGTACGT", "ACGTTCGT" };
IReadOnlyList<string> corrected =
    SequenceAssembler.ErrorCorrectReads(reads, kmerSize: 3, minKmerFrequency: 2);
// corrected[3] == "ACGTACGT"
```

**Performance baseline (O(N·L·k²), above O(n²) — recorded here per Definition of Done):** measured in the test suite, the property test `ErrorCorrectReads_RandomReads_PreservesLengthAndTrustedPositions` corrects 60 reads of length 40 (k=7) and the fixture completes in milliseconds. The dominant cost is the one-time spectrum build (O(N·L·k)); per-read correction adds O(L·k²) per read.

### 7.2 Applications and Use Cases

- **Pre-assembly cleanup:** running k-spectrum correction before OLC/de Bruijn assembly reduces spurious branches and tips caused by substitution errors, improving contig contiguity [1][2].

### 7.3 Related Tests, Evidence, or Documents

- Tests: [SequenceAssembler_ErrorCorrectReads_Tests.cs](../../../tests/Seqeron/Seqeron.Genomics.Tests/Unit/Alignment/SequenceAssembler_ErrorCorrectReads_Tests.cs) — covers `INV-01`–`INV-05`
- Evidence: [ASSEMBLY-CORRECT-001-Evidence.md](../../../docs/Evidence/ASSEMBLY-CORRECT-001-Evidence.md)
- Related algorithms: [Quality_Trimming](Quality_Trimming.md), [De_Bruijn_Graph_Assembly](De_Bruijn_Graph_Assembly.md)

## 8. References

1. Liu Y, Schmidt B, Maskell DL. 2013. Musket: a multistage k-mer spectrum-based error corrector for Illumina sequence data. *Bioinformatics* 29(3):308-315. https://doi.org/10.1093/bioinformatics/bts690
2. Kelley DR, Schatz MC, Salzberg SL. 2010. Quake: quality-aware detection and correction of sequencing errors. *Genome Biology* 11:R116. https://doi.org/10.1186/gb-2010-11-11-r116
3. Song L, Florea L. 2018. Mining statistically-solid k-mers for accurate NGS error correction. PMC6311904. https://pmc.ncbi.nlm.nih.gov/articles/PMC6311904/
