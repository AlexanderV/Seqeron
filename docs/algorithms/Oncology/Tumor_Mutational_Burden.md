# Tumor Mutational Burden (TMB)

| Field | Value |
|-------|-------|
| Algorithm Group | Oncology |
| Test Unit ID | ONCO-TMB-001 |
| Related Projects | Seqeron.Genomics.Oncology |
| Implementation Status | Production |
| Last Reviewed | 2026-12-23 |

## 1. Overview

Tumor mutational burden (TMB) is the number of somatic coding mutations per megabase of sequenced
genomic region, reported in mutations/megabase (mut/Mb) [1]. It is a predictive biomarker for response
to immune-checkpoint inhibitors: the FDA approved pembrolizumab for solid tumors with TMB ≥ 10 mut/Mb [2].
This unit computes TMB as an exact ratio (`count / targetRegionMb`), optionally applying the published
variant-counting filters to annotated variants, and classifies the result against the FDA TMB-High cutoff
or the Foundation Medicine three-tier groups.

## 2. Scientific / Formal Basis

### 2.1 Domain Context

A high somatic mutation count generates more neoantigens and correlates with immunotherapy response [1][3].
To make counts comparable across assays of different panel sizes, the raw mutation count is normalized to
the megabases of coding sequence interrogated, giving mut/Mb [1][3]. Foundation Medicine's comprehensive
genomic profiling counts "all base substitutions and indels in the coding region of targeted genes,
including synonymous alterations" before filtering out known driver and germline alterations [1].

### 2.2 Core Model

TMB is defined as the number of somatic, coding mutations per megabase of genome examined [1]:

```
TMB = mutationCount / targetRegionMb        (mut/Mb)
```

The FoundationOne 315-gene panel uses a denominator of **1.1 Mb** of coding genome [1]. Classification uses
the FDA-approved cutoff [2]:

```
TMB-High  ⇔  TMB ≥ 10 mut/Mb   (inclusive)
TMB-Low   ⇔  TMB < 10 mut/Mb
```

Foundation Medicine report groups [4]: Low (< 6; published as 1–5), Intermediate (6–19, here 6 ≤ TMB < 20),
High (≥ 20). Chalmers [1] instead designates "above 20" as high.

Counting rules for annotated variants (germline and non-coding variants are excluded under all of them):

| Rule set | Synonymous | Known/likely drivers | Minimum VAF | Source |
|----------|-----------|----------------------|-------------|--------|
| `FoundationOneCdx` (denominator 0.793 Mb) | counted | excluded | 5% | [5] |
| `Chalmers2017` | counted | excluded (COSMIC known somatic, TSG truncations) | none stated | [1] |
| `NonSynonymousExome` | not counted | counted | none | [2] |

### 2.4 Properties and Invariants

| ID | Invariant | Holds because |
|----|-----------|---------------|
| INV-01 | `CalculateTMB(n, r) = n / r` for r > 0 | direct definition [1] |
| INV-02 | TMB ≥ 0 for n ≥ 0, r > 0 | quotient of non-negatives |
| INV-03 | TMB is non-decreasing in count (fixed r) and non-increasing in r (fixed count) | division monotonicity |
| INV-04 | `ClassifyTMB(tmb) = High ⇔ tmb ≥ 10` | FDA inclusive cutoff [2] |
| INV-05 | `ClassifyTmbTier` changes only at 6 and 20 (both inclusive) | report groups [4] |

### 2.5 Comparison with Related Methods

| Aspect | TMB (this unit) | MSI (ONCO-MSI-001) |
|--------|-----------------|--------------------|
| Quantity | somatic mutations per Mb | fraction of unstable microsatellite loci |
| Cutoff | FDA TMB-High ≥ 10 mut/Mb [2] | MSS / MSI-L / MSI-H |

## 3. Contract

### 3.1 Inputs and Parameters

| Name | Type | Default | Description | Constraints |
|------|------|---------|-------------|-------------|
| mutationCount | int | required | counted somatic coding mutations | ≥ 0 |
| targetRegionMb | double | required | sequenced coding region in megabases | finite, > 0 |
| calls | IEnumerable&lt;SomaticCall&gt; | required (overload) | classified somatic calls; only Somatic counted | non-null |
| tmb | double | required | TMB value to classify | finite, ≥ 0 |
| variants | IEnumerable&lt;TmbVariant&gt; | required (overload) | effect, tumor VAF, germline flag, driver flag | non-null, VAF in [0,1] |
| rules | TmbCountingRules | required (overload) | minimum VAF, synonymous, driver exclusion | non-null |

### 3.2 Output / Return Value

| Field | Type | Description |
|-------|------|-------------|
| (CalculateTMB) | double | TMB in mut/Mb (≥ 0) |
| (ClassifyTMB) | TmbStatus | `High` (tmb ≥ 10) or `Low` (tmb < 10) |
| (ClassifyTmbTier) | TmbTier | `Low` (< 6), `Intermediate` (< 20), `High` (≥ 20) |

### 3.3 Preconditions and Validation

`CalculateTMB(int, double)` throws `ArgumentOutOfRangeException` when `mutationCount < 0` or when
`targetRegionMb` is NaN, infinite, or ≤ 0 (TMB is undefined when the megabase denominator is 0). The
`SomaticCall` overload throws `ArgumentNullException` on a null collection, then delegates. `ClassifyTMB`
throws `ArgumentOutOfRangeException` for negative or non-finite TMB. Counts are integers; the region is a
positive real in megabases.

## 4. Algorithm

### 4.1 High-Level Steps

1. Validate `mutationCount ≥ 0` and `targetRegionMb` finite and > 0.
2. Return `mutationCount / targetRegionMb`.
3. (Overload) Count `Somatic`-status calls, then apply steps 1–2.
4. `ClassifyTMB`: return `High` if `tmb ≥ 10`, else `Low`.

### 4.2 Decision Rules, Scoring, Reference Tables

| Constant | Value | Source |
|----------|-------|--------|
| TMB-High cutoff | 10.0 mut/Mb (inclusive ≥) | FDA pembrolizumab approval / FoundationOne CDx [2] |
| Reference panel denominator (example) | 1.1 Mb (315-gene panel) | Chalmers 2017 [1] |

### 4.3 Complexity

| Operation | Time | Space | Notes |
|-----------|------|-------|-------|
| CalculateTMB(int, double) | O(1) | O(1) | single division |
| CalculateCodingTargetSizeMb | O(n log n) | O(n) | three interval merges |
| CalculateTMB(calls, double) | O(n) | O(1) | one pass to count Somatic calls |
| CalculateTMB(variants, double, rules) | O(n) | O(1) | one filtering pass |
| ClassifyTMB | O(1) | O(1) | single comparison |

## 5. Implementation Notes

### 5.1 Location and Entry Points

**Implementation location:** [OncologyAnalyzer.TmbMsi.cs](../../../src/Seqeron/Algorithms/Seqeron.Genomics.Oncology/OncologyAnalyzer.TmbMsi.cs)

- `OncologyAnalyzer.CalculateTMB(int, double)`: TMB = count / Mb.
- `OncologyAnalyzer.CalculateCodingTargetSizeMb(targets, cds)`: denominator from BED intervals (§5.2).
- `OncologyAnalyzer.CalculateTMB(IEnumerable<SomaticCall>, double)`: counts Somatic calls, delegates.
- `OncologyAnalyzer.CalculateTMB(IEnumerable<TmbVariant>, double, TmbCountingRules)`: filters, delegates.
- `OncologyAnalyzer.ClassifyTMB(double)`: TMB-High when tmb ≥ 10.
- `OncologyAnalyzer.ClassifyTmbTier(double)`: three-tier group.

### 5.2 Current Behavior

This is not a search/matching unit, so the repository suffix tree is not applicable (N/A) — the algorithm
is an arithmetic ratio and an O(n) count, with no substring/occurrence search. The `SomaticCall` overload has
no coding or driver annotation and counts every `Somatic` call, so it expects coding calls only. The
`TmbVariant` overload applies the filters; the annotation itself (effect, germline and driver status) is
supplied by the caller.

`CalculateCodingTargetSizeMb` takes target and CDS intervals (`BedParser.BedRecord`, 0-based half-open) and
returns |union(targets) ∩ union(CDS)| / 10⁶, so overlapping targets, overlapping transcripts and both strands
count a base once. It uses `BedParser.MergeOverlapping` (bedtools `merge`) through
|T ∩ C| = |T| + |C| − |T ∪ C|. Chromosome names are compared exactly; no overlap gives 0, which `CalculateTMB`
rejects. A zero-length interval covers no base (bedtools widens it instead). The caller chooses the CDS set
and the assembly.

### 5.3 Conformance to Theory / Spec

**Implemented (verbatim from the cited theory/spec):**

- TMB = somatic mutations per megabase of examined region (`count / Mb`) [1].
- TMB-High classification at the FDA-approved inclusive cutoff of ≥ 10 mut/Mb [2].

- Three-tier report groups at 6 and 20 mut/Mb [4].
- Published counting filters on annotated variants [1][2][5].
- Coding target size (Mb) from target ∩ CDS intervals (the coding region of targeted genes [1][5]).

**Intentionally simplified:** none.

**Not implemented:**

- Database lookups (COSMIC, dbSNP, ExAC) and the somatic-germline-zygosity model; the caller supplies the
  resulting germline / driver flags.
- Cross-assay calibration to whole-exome TMB (Friends of Cancer Research calibration tool, fitted per assay).

### 5.4 Deviations and Assumptions

| # | Item | Type | Impact | Status | Notes |
|---|------|------|--------|--------|-------|
| 1 | Published tiers are whole numbers (1–5, 6–19, ≥20) | Assumption | fractional values and 0 | accepted | a value joins the group whose lower bound it has reached; 0 is Low |

## 6. Edge Cases and Limitations

### 6.1 Edge Cases

| Case | Expected Behavior | Rationale |
|------|-------------------|-----------|
| targetRegionMb = 0 | throws ArgumentOutOfRangeException | division by zero; TMB undefined [1] |
| mutationCount = 0 | TMB = 0 | quotient of 0 |
| tmb = 10.0 | High | inclusive cutoff [2] |
| Panel < 0.5 Mb | value still computed (no throw) | mathematically defined; instability documented, not an error [1] |

### 6.2 Limitations

Below ~0.5 Mb of sequenced region, panel-based TMB deviates substantially from whole-exome TMB and is
unreliable as a clinical estimate [1] — the value is returned but should be interpreted with caution. The
count and `SomaticCall` overloads do not filter beyond somatic status; the unit cannot verify the caller's
annotations.

## 7. Examples and Related Material

### 7.1 Worked Example

**API usage example:**

```csharp
double tmb = OncologyAnalyzer.CalculateTMB(mutationCount: 11, targetRegionMb: 1.1); // 10.0 mut/Mb
OncologyAnalyzer.TmbStatus status = OncologyAnalyzer.ClassifyTMB(tmb);              // High (>= 10)
```

**Numerical walk-through:** 11 somatic mutations over the 315-gene 1.1 Mb panel [1] gives
11 / 1.1 = 10.0 mut/Mb, which is exactly the FDA TMB-High cutoff [2], so the tumor is TMB-High.

### 7.3 Related Tests, Evidence, or Documents

- Tests: [OncologyAnalyzer_CalculateTMB_Tests.cs](../../../tests/Seqeron/Seqeron.Genomics.Tests/Unit/Oncology/OncologyAnalyzer_CalculateTMB_Tests.cs) — covers `INV-01`–`INV-04`
- Evidence: [ONCO-TMB-001-Evidence.md](../../../docs/Evidence/ONCO-TMB-001-Evidence.md)

## 8. References

1. Chalmers ZR, Connelly CF, Fabrizio D, et al. 2017. Analysis of 100,000 human cancer genomes reveals the landscape of tumor mutational burden. Genome Medicine 9:34. https://doi.org/10.1186/s13073-017-0424-2 (full text: https://pmc.ncbi.nlm.nih.gov/articles/PMC5395719)
2. Marcus L, Fashoyin-Aje LA, Donoghue M, et al. 2021. FDA Approval Summary: Pembrolizumab for the Treatment of Tumor Mutational Burden–High Solid Tumors. Clinical Cancer Research 27(17):4685–4689. https://doi.org/10.1158/1078-0432.CCR-21-0327 (full text: https://pmc.ncbi.nlm.nih.gov/articles/PMC8416776/)
3. Fancello L, Gandini S, Pelicci PG, Mazzarella L; Friends of Cancer Research TMB Harmonization Project (Merino DM, McShane LM, et al. 2020, J Immunother Cancer 8:e000147). Tumor Mutational Burden as a Predictive Biomarker in Solid Tumors. https://pmc.ncbi.nlm.nih.gov/articles/PMC7710563/
4. Goodman AM, Kato S, Bazhenova L, et al. 2017. Tumor Mutational Burden as an Independent Predictor of Response to Immunotherapy in Diverse Cancers. Molecular Cancer Therapeutics 16(11):2598–2608. https://pmc.ncbi.nlm.nih.gov/articles/PMC5670009/
5. FDA Summary of Safety and Effectiveness Data, PMA P170019/S016 (FoundationOne CDx). https://www.accessdata.fda.gov/cdrh_docs/pdf17/P170019S016B.pdf
