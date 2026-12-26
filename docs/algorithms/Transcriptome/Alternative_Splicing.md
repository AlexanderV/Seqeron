# Alternative Splicing — Event Classification and Percent Spliced In (PSI)

| Field | Value |
|-------|-------|
| Algorithm Group | Transcriptome |
| Test Unit ID | TRANS-SPLICE-001 |
| Related Projects | Seqeron.Genomics.Annotation |
| Implementation Status | Production |
| Last Reviewed | 2026-12-23 |

## 1. Overview

Alternative splicing produces multiple mRNA isoforms from one gene by including or excluding specific RNA segments. This unit provides:

- `CalculatePSI` / `FindSkippedExonEvents`: the inclusion level (Percent Spliced In, Ψ) from inclusion and skipping read counts;
- `FindAlternativeSplicingEvents` / `DetectAlternativeSplicing`: the local splicing events between the annotated isoforms of a gene, with Ψ from the isoform expression, by the definitions of SUPPA [6];
- `TestDifferentialSplicing`: the replicate-based empirical test of SUPPA2 [5]; `TestDifferentialSplicingByRank`: its classical test; `TestDifferentialSplicingByLikelihoodRatio`: a test on read counts by the model of the rMATS paper [3]; `DetectDifferentialSplicing`: a plain ΔΨ filter;
- `FindDominantIsoforms` / `DetectIsoformSwitching`: isoform fractions within a gene and their change; `TestIsoformSwitching`: the same with replicates and p-values.

## 2. Scientific / Formal Basis

### 2.1 Domain Context

A splicing event is defined relative to two isoforms of the same gene that differ in exon structure. The canonical taxonomy recognizes five event classes: skipped exon (SE, also "cassette exon"), intron retention (RI), alternative 5′ splice site (A5SS), alternative 3′ splice site (A3SS), and mutually exclusive exons (MXE). [1][4] SUPPA adds alternative first (AF) and last (AL) exons. [6]

### 2.2 Core Model

**Percent Spliced In (unnormalized):** Ψ is the expression of inclusion isoforms as a fraction of total expression: Ψ = I / (I + S), where I is the inclusion read count and S the skipping (exclusion) read count. Equivalently μ̃ = γᵢ/(γᵢ+γₑ) for normalized junction expressions γᵢ, γₑ. [2]

**Percent Spliced In (length-normalized, rMATS):** ψ̂ = (I/lᵢ) / (I/lᵢ + S/lₛ), where lᵢ and lₛ are the effective lengths (number of unique isoform-specific read positions) of the inclusion and skipping isoforms. This corrects the bias toward the longer isoform when lᵢ ≠ lₛ. [3]

**Event definitions (SUPPA `generateEvents`, strict boundaries) [6].** e = exon end, s = start of the next exon, on the forward axis. The two forms must share every splice site that flanks the variable part.

| Class | Inclusion form | Other form |
|---|---|---|
| SE | consecutive exons with introns e1–s2 and e2–s3 | intron e1–s3 |
| RI | exon from s1 to e2 | exons (s1, e1), (s2, e2) |
| A5SS (+) / A3SS (−) | intron e1–s2, exon (s1, e1) | intron e1′–s2 with s1 < e1′ < e1 |
| A3SS (+) / A5SS (−) | intron e1–s2, exon (s2, e2) | intron e1–s2′ with s2 < s2′ < e2 |
| MXE | introns e1–s2, e2–s4 | introns e1–s3, e3–s4 with e2 < s3 |
| AF (+) / AL (−) | leftmost exon (s1, e1) spliced to s3 | leftmost exon (s2, e2) spliced to s3, e1 < s2 |
| AL (+) / AF (−) | rightmost exon (s2, e2) after e1 | rightmost exon (s3, e3) after e1, e2 < s3 |

rMATS uses the same flanking-exon conditions for its five classes [4]. An event is defined once per gene; its forms are the sets of all transcripts that show them.

**Variable boundaries (SUPPA `generateEvents -b V`) [6].** A5SS/A3SS need only two exon ends (or starts), one inside the other transcript's exon; RI needs an exon that contains the intron. Then an event also takes the transcripts of the events of its class that agree in the first group of coordinates and differ by at most the tolerance (default 10) in each of the second:

| Class | Must be equal | May differ |
|---|---|---|
| A5SS, A3SS | splice site of the longer exon | the other splice site |
| RI | – | both ends of the intron |
| SE | skipped exon | flanking sites |
| MXE | both exons | flanking sites |
| AF, AL | inner end of both exons | outer ends, shared site |

**Ψ from transcripts [6]:** summed expression of the inclusion transcripts over that of both forms.

**Differential splicing with replicates [5]:** ΔΨ = mean Ψ₂ − mean Ψ₁. The null distribution holds the ΔΨ of all pairs of replicates within a condition, with their mean log10 expression, over all events. An event is compared with the 1000 differences of closest expression: p = (1 − ECDF(|ΔΨ|))/2, then Benjamini–Hochberg.

**Rank test [5]:** Mann–Whitney U on the Ψ values of the replicates, or Wilcoxon signed-rank when they are paired, each event on its own; exact for small samples (rules of scipy).

**Isoform switch [5][7]:** isoform fraction = isoform expression / gene expression. The empirical test above is applied to the fractions, with the gene expression as expression. A gene switches when the mean fraction of one isoform falls and that of another rises by more than the threshold.

**Likelihood-ratio test on read counts [3]:** I_jk ~ Binomial(I_jk + S_jk, f(ψ_jk)) with f(ψ) = lᵢψ / (lᵢψ + lₛ(1 − ψ)), and logit ψ_jk ~ Normal(logit ψ_j, σ_j²) for replicate k of condition j; paired replicates are bivariate normal with correlation ρ. H₀: |ψ₁ − ψ₂| ≤ c. The statistic 2(ln L̂ − ln L̂₀) is compared with χ²₁. As logit f(ψ) = logit ψ + ln(lᵢ/lₛ), the model is a logistic mixed model with an offset.

### 2.4 Properties and Invariants

| ID | Invariant | Holds because |
|----|-----------|---------------|
| INV-01 | 0 ≤ Ψ ≤ 1 when I,S ≥ 0 and I+S > 0 | Ψ is a part/whole ratio of non-negative counts [2] |
| INV-02 | I+S = 0 ⇒ Ψ = NaN (undefined) | 0/0 is undefined; rMATS/MISO add pseudo-counts to avoid it [2][3] |
| INV-03 | S=0,I>0 ⇒ Ψ=1 ; I=0,S>0 ⇒ Ψ=0 | direct from Ψ = I/(I+S) [2] |
| INV-04 | both lengths > 0 ⇒ Ψ = (I/lᵢ)/(I/lᵢ+S/lₛ) | rMATS length-normalization function [3] |
| INV-05 | both forms of an event have at least one transcript of the same gene, sequence and strand; the forms are disjoint | event definitions [6] |
| INV-06 | the events do not depend on the order of isoforms or exons, and none is reported twice | the event identifier holds all defining coordinates [6] |

## 3. Contract

### 3.1 Inputs and Parameters

| Name | Type | Default | Description | Constraints |
|------|------|---------|-------------|-------------|
| inclusionReads | double | required | Reads supporting the inclusion isoform (I) | ≥ 0 |
| exclusionReads | double | required | Reads supporting the skipping isoform (S) | ≥ 0 |
| inclusionEffectiveLength | double | 0 | Effective length of inclusion isoform (lᵢ) | ≥ 0; >0 with lₛ>0 enables normalization |
| exclusionEffectiveLength | double | 0 | Effective length of skipping isoform (lₛ) | ≥ 0 |
| isoforms | IEnumerable&lt;TranscriptIsoform&gt; | required | Isoforms with gene id, exon coordinates, expression, optional `Strand` (default +) and `SequenceName` | Start ≤ End; expression ≥ 0 |
| boundary, boundaryTolerance | enum, int | Strict, 10 | `FindAlternativeSplicingEvents`: see §2.2 | ≥ 0 |
| paired, useMedian, maximumMissingFraction | bool, bool, double | false, false, 0 | `TestDifferentialSplicingByRank` | fraction in [0, 1] |
| events, threshold, paired | SplicingReadCounts, double, bool | –, 0.05, false | `TestDifferentialSplicingByLikelihoodRatio`: counts, effective lengths, c | counts ≥ 0; lengths > 0; c in [0, 1) |
| minimumDeltaPsi, window | double, int | 0, 1000 | `TestDifferentialSplicing`: ΔΨ below which p = 1; size of the local null distribution | ≥ 0; ≥ 1 |

### 3.2 Output / Return Value

| Field | Type | Description |
|-------|------|-------------|
| (CalculatePSI) | double | Ψ in [0,1]; NaN when no supporting reads |
| (FindAlternativeSplicingEvents) | IEnumerable&lt;AlternativeSplicingEvent&gt; | identifier, class, coordinates, transcripts of both forms, Ψ |
| (DetectAlternativeSplicing) | IEnumerable&lt;SplicingEvent&gt; | the same events in the short record; `EventType` is the class name |
| (TestDifferentialSplicingByRank) | IReadOnlyList&lt;SplicingRankTestResult&gt; | ΔΨ, p, adjusted p; NaN when not testable |
| (TestDifferentialSplicingByLikelihoodRatio) | IReadOnlyList&lt;SplicingLikelihoodRatioResult&gt; | group means Ψ₁, Ψ₂, standard deviations and correlation on the logit scale, statistic, p, adjusted p |
| (TestIsoformSwitching) | IReadOnlyList&lt;IsoformSwitch&gt; | the two isoforms of each switching gene, their change in fraction, p and adjusted p |
| (TestDifferentialSplicing) | IReadOnlyList&lt;DifferentialSplicingResult&gt; | ΔΨ, mean log10 expression, p, adjusted p; NaN when not testable |

### 3.3 Preconditions and Validation

`CalculatePSI` throws `ArgumentOutOfRangeException` if a read count or length is negative or not finite; returns NaN for the documented 0/0 undefined case. Length normalization is applied only when both effective lengths are strictly positive; otherwise the unnormalized ratio is used. `DetectAlternativeSplicing` treats null input as an empty sequence; an invalid strand, an exon with End < Start and an invalid expression throw. Exon coordinates are inclusive [Start, End] on the forward axis for both strands. Ψ values outside [0, 1] throw; NaN marks an undefined Ψ.

## 4. Algorithm

### 4.1 High-Level Steps

1. **PSI:** validate read counts; if both effective lengths > 0 compute rate-normalized ratio (rMATS), else compute I/(I+S); return NaN if the denominator is 0.
2. **Detection:** group isoforms by gene, sequence and strand; index their exons, introns, middle exons and terminal exons.
3. For every exon and intron, look up the partners of the definitions in §2.2 and collect the transcripts per event.
4. **Differential test:** collect the replicate differences of all testable events, sort them by expression, compare each event with its window.
5. **Likelihood-ratio test:** integrate the replicate values out by the trapezoidal rule around the peak (step below its width, shorter where the binomial likelihood of a replicate changes, terms down to e⁻³²), maximize by BFGS with exact gradients from several starting points, once freely and once on the boundary |ψ₁ − ψ₂| = c.

### 4.2 Decision Rules

The definitions of §2.2. One pair of isoforms can give several events. `Start`/`End` of an event are those of the skipped exon, the exon with the retained intron, the longer exon of an alternative splice site, or the span of the two alternative exons.

### 4.3 Complexity

| Operation | Time | Space | Notes |
|-----------|------|-------|-------|
| CalculatePSI | O(1) | O(1) | arithmetic |
| DetectAlternativeSplicing | O(k·e·v) per gene | O(k·e) | k isoforms, e exons/isoform, v variants per splice site |
| TestDifferentialSplicing | O(d log d + n·w) | O(d) | d replicate differences, n events, window w |
| TestDifferentialSplicingByLikelihoodRatio | about 4 ms per unpaired and 30 ms per paired event | O(1) | release build, 2–6 replicates; events run in parallel |

## 5. Implementation Notes

### 5.1 Location and Entry Points

**Implementation location:** [TranscriptomeAnalyzer.cs](../../../src/Seqeron/Algorithms/Seqeron.Genomics.Annotation/TranscriptomeAnalyzer.cs)

- `TranscriptomeAnalyzer.CalculatePSI(inclusionReads, exclusionReads, inclusionEffectiveLength, exclusionEffectiveLength)`: computes Ψ.
- `TranscriptomeAnalyzer.FindSkippedExonEvents`, `.DetectDifferentialSplicing`, `.FindDominantIsoforms`, `.DetectIsoformSwitching`.

[TranscriptomeAnalyzer.SplicingEvents.cs](../../../src/Seqeron/Algorithms/Seqeron.Genomics.Annotation/TranscriptomeAnalyzer.SplicingEvents.cs):

- `TranscriptomeAnalyzer.FindAlternativeSplicingEvents(isoforms)` (short form `DetectAlternativeSplicing`), `.CalculateEventPSI`, `.TestDifferentialSplicing`.

[TranscriptomeAnalyzer.SplicingRankTest.cs](../../../src/Seqeron/Algorithms/Seqeron.Genomics.Annotation/TranscriptomeAnalyzer.SplicingRankTest.cs), [TranscriptomeAnalyzer.SplicingLikelihoodRatio.cs](../../../src/Seqeron/Algorithms/Seqeron.Genomics.Annotation/TranscriptomeAnalyzer.SplicingLikelihoodRatio.cs): the two other tests. The rank statistics themselves are `StatisticsHelper.MannWhitneyUTest` and `.WilcoxonSignedRankTest`.

### 5.2 Current Behavior

Classification compares exon coordinate sets rather than searching sequence text, so the repository suffix tree is **not** applicable (no substring/occurrence search is involved). PSI defaults to the unnormalized read-count ratio (the definition shared by [1][2] and SUPPA2 [5]); supplying both effective lengths switches to the rMATS length-normalized form [3]. Detected events carry the Ψ computed from the isoform expression. The classic read-count Ψ overestimates inclusion when the inclusion form has more read positions (two junctions against one); pass effective lengths to correct for it.

### 5.3 Conformance to Theory / Spec

**Implemented (verbatim from the cited theory/spec):**

- Ψ = I/(I+S) [2]; rMATS ψ̂ = (I/lᵢ)/(I/lᵢ+S/lₛ) [3].
- SUPPA strict event definitions, transcript-based Ψ, SUPPA2 empirical test [5][6]. Checked against the original code: 8426 of 8426 events of 3000 random loci with the same transcripts and Ψ; 4500 differential tests with ΔΨ, p and adjusted p within 1e-15.
- SUPPA variable boundaries: 38,918 events of 3000 random loci, tolerance 0–25. Original code gives the same transcripts and Ψ for 37,809; the other 1,109 depend on its merging order (see below) and agree once that is removed.
- SUPPA2 classical test: 6000 events in 12 designs, p within 5e-15. Transcript usage test: 655 switches of 3000 genes, p within 1e-15.
- Likelihood-ratio test: 80 unpaired events against the scipy implementation (nested one-dimensional searches, `scipy.integrate.quad`): statistic within 2e-6, p within 4e-8; 30 paired events (Nelder-Mead on a grid): within 1e-6 for all but one, where the grid step of 0.1 is too coarse (4e-4, gone with step 0.04); group means and standard deviations of 200 unpaired events against `lme4::glmer` (offset, 60 quadrature points): within 4e-6.

**Differences from the SUPPA code:**

- MXE: SUPPA compares the *sum* of the two flanking splice sites, so it also pairs exons with different flanks, e.g. (100, 500) and (150, 450). Here both flanks must be equal (13 such SUPPA events in the 3000 loci).
- When the null distribution is not much larger than the window, SUPPA's slice near the high-expression end keeps only part of the available differences (negative start index). Here the window always holds min(window, all) differences.
- Variable boundaries: SUPPA merges events in place, so an event can also receive the transcripts of a neighbour's neighbour, depending on the order of the transcripts. Here only direct neighbours are merged.
- Classical test: SUPPA counts events with too many missing values as p = 1 in the correction. Here they are left out.
- The adjusted p-value is always given over all events; SUPPA applies it per gene, on request.

**Not implemented:**

- The rMATS program. `TestDifferentialSplicingByLikelihoodRatio` implements the model and hypothesis of the paper [3]; its supplement with the fitting procedure could not be obtained, and the program's licence is non-commercial, so its code was neither read nor run. The p-values therefore differ from those rMATS prints.
- `DetectDifferentialSplicing` and `DetectIsoformSwitching` are effect-size filters without a p-value; use the tests above when there are replicates.
- Read-level isoform assignment from alignments; **users should rely on:** an upstream aligner/quantifier (rMATS, SUPPA2) to produce the read counts fed to `CalculatePSI`.

## 6. Edge Cases and Limitations

### 6.1 Edge Cases

| Case | Expected Behavior | Rationale |
|------|-------------------|-----------|
| I+S = 0 | Ψ = NaN | 0/0 undefined [2] |
| S = 0, I > 0 | Ψ = 1 | full inclusion [2] |
| negative or non-finite reads | ArgumentOutOfRangeException | counts are non-negative |
| different transcript start or end within the same terminal exon | no event | not a splice site; neither SUPPA nor rMATS reports it |
| two or more consecutive exons skipped together | no event | the SE definition needs one skipped exon [6] |
| gene not expressed | Ψ = NaN; dominance ratio 0; no switch | 0/0 |
| < 2 isoforms for a gene | no event | event needs two isoforms [1] |
| identical isoforms | no event | no structural difference |
| null isoforms | empty result | tolerant input contract |

### 6.2 Limitations

Strict boundaries: forms whose flanking splice sites differ are not joined into one event; use variable boundaries for that. The rank test cannot reach p < 0.1 with 3 against 3 replicates. The likelihood-ratio test uses the large-sample χ² distribution: with equal means (2000 simulated events each, σ = 0.4, about 80 reads) p < 0.05 occurred in 7.9 % at 3 + 3 replicates, 8.1 % at 5 + 5, 6.2 % at 10 + 10 and 5.9 % at 20 + 20. The empirical test needs many events and at least two replicates in a condition; its smallest p-value is 0 when no replicate difference in the window is larger. Strand is taken from the input, not inferred.

## 7. Examples and Related Material

### 7.1 Worked Example

**API usage example:**

```csharp
// PSI from read counts: 80 inclusion, 20 skipping → 0.80
double psi = TranscriptomeAnalyzer.CalculatePSI(80, 20);

// rMATS length-normalized: I=80,S=20,l_I=200,l_S=100 → 0.6667
double psiN = TranscriptomeAnalyzer.CalculatePSI(80, 20, 200, 100);

// Classify a skipped-exon isoform pair
var events = TranscriptomeAnalyzer.DetectAlternativeSplicing(isoforms).ToList();
```

### 7.3 Related Tests, Evidence, or Documents

- Tests: [TranscriptomeAnalyzer_SplicingLikelihoodRatio_Tests.cs](../../../tests/Seqeron/Seqeron.Genomics.Tests/Unit/Annotation/TranscriptomeAnalyzer_SplicingLikelihoodRatio_Tests.cs), [TranscriptomeAnalyzer_AlternativeSplicing_Tests.cs](../../../tests/Seqeron/Seqeron.Genomics.Tests/Unit/Annotation/TranscriptomeAnalyzer_AlternativeSplicing_Tests.cs) — covers INV-01..INV-05; [TranscriptomeAnalyzer_SplicingEvents_Tests.cs](../../../tests/Seqeron/Seqeron.Genomics.Tests/Unit/Annotation/TranscriptomeAnalyzer_SplicingEvents_Tests.cs) — SUPPA reference values
- Evidence: [TRANS-SPLICE-001-Evidence.md](../../../docs/Evidence/TRANS-SPLICE-001-Evidence.md)
- Related algorithms: [Expression_Quantification](Expression_Quantification.md)

## 8. References

1. Wang ET, Sandberg R, Luo S, Khrebtukova I, Zhang L, Mayr C, Kingsmore SF, Schroth GP, Burge CB. 2008. Alternative isoform regulation in human tissue transcriptomes. Nature 456(7221):470–476. https://doi.org/10.1038/nature07509
2. Challenges in estimating percent inclusion of alternatively spliced junctions from RNA-seq data. 2012. BMC Bioinformatics 13(Suppl 6):S11. https://pmc.ncbi.nlm.nih.gov/articles/PMC3330053/
3. Shen S, Park JW, Lu ZX, Lin L, Henry MD, Wu YN, Zhou Q, Xing Y. 2014. rMATS: robust and flexible detection of differential alternative splicing from replicate RNA-Seq data. PNAS 111(51):E5593–E5601. https://doi.org/10.1073/pnas.1419161111
4. rMATS project documentation. https://rmats.sourceforge.io/
5. Trincado JL, Entizne JC, Hysenaj G, Singh B, Skalic M, Elliott DJ, Eyras E. 2018. SUPPA2: fast, accurate, and uncertainty-aware differential splicing analysis across multiple conditions. Genome Biology 19:40. https://pubmed.ncbi.nlm.nih.gov/29571299/
6. Alamancos GP, Pagès A, Trincado JL, Bellora N, Eyras E. 2015. Leveraging transcript quantification for fast computation of alternative splicing profiles. RNA 21(9):1521–1531. Code: https://github.com/comprna/SUPPA (MIT licence).
7. Vitting-Seerup K, Sandelin A. 2017. The landscape of isoform switches in human cancers. Molecular Cancer Research 15(9):1206–1220. IsoformSwitchAnalyzeR vignette: https://bioconductor.org/packages/release/bioc/vignettes/IsoformSwitchAnalyzeR/inst/doc/IsoformSwitchAnalyzeR.html
