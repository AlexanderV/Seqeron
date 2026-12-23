# Indel Detection

| Field | Value |
|-------|-------|
| Algorithm Group | Variants |
| Test Unit ID | VARIANT-INDEL-001 |
| Related Projects | Seqeron.Genomics.Annotation, Seqeron.Genomics.Alignment |
| Implementation Status | Production |
| Last Reviewed | 2026-12-22 |

## 1. Overview

Indel detection identifies insertions and deletions between a reference DNA sequence and a query sequence. The reference and query are globally aligned with affine gap costs (Gotoh), then each contiguous run of columns where the same side carries a gap is reported as one length-changing event: a reference-side gap is an insertion in the query, a query-side gap is a deletion in the query [1]. The repository exposes `VariantCaller.FindInsertions` and `VariantCaller.FindDeletions`, which filter the column-based variant caller to one indel class. Detection is specification-driven (VCF variant classes [1]) over a deterministic optimal alignment; a k-base indel is one variant with a k-base allele.

## 2. Scientific / Formal Basis

### 2.1 Domain Context

The Variant Call Format (VCF) distinguishes three simple variant classes: substitutions (SNPs), insertions, and deletions [1]. An insertion adds bases present in the query but absent from the reference; a deletion removes bases present in the reference but absent from the query. In VCF these are length-changing events, in contrast to a SNP which preserves length [1].

### 2.2 Core Model

A pairwise global alignment places the reference and query into equal-length gapped strings. Each maximal run of gap columns on one side is one event; per column `i`:

- reference gap (`-`) opposite a query base ⇒ **insertion** of that base in the query;
- query gap (`-`) opposite a reference base ⇒ **deletion** of that reference base in the query;
- two non-gap bases that differ ⇒ SNP (out of scope for this unit);
- equal bases ⇒ match [1].

In VCF the directional length convention is: an insertion has ALT longer than REF ("A single base insertion of A after position 3 becomes REF=C, ALT=CA") and a deletion has REF longer than ALT ("A single base deletion of C at position 3 becomes REF=TC, ALT=T") [1]. For a *serialized* VCF record a pure indel must carry a left anchor (padding) base "which must be reflected in the POS field" [1]; the in-memory model in this repository instead marks the absent allele with the `-` gap sentinel (see ASM-01).

### 2.3 Modeling Assumptions

| ID | Assumption | Consequence if Violated |
|----|------------|--------------------------|
| ASM-01 | In-memory indels use the `-` gap sentinel for the absent allele rather than the VCF left-anchored padded allele. | The in-memory `Variant` is not a literal VCF record; padded, 1-based VCF is produced only by `ToVcfLines`. Detection (counts/types) is unaffected. |
| ASM-02 | A single indel is left-aligned by the aligner traceback [2]; several nearby differences are placed by the alignment score, with no post-hoc renormalization. | With several events close together another equally scoring representation may exist. |

### 2.4 Properties and Invariants

| ID | Invariant | Holds because |
|----|-----------|---------------|
| INV-01 | Identical sequences produce no insertions and no deletions. | An indel is a length-changing difference; identical input has none [1]. |
| INV-02 | Every variant from `FindInsertions` has `Type == Insertion`; every variant from `FindDeletions` has `Type == Deletion`. | The methods filter `CallVariants` by `VariantType` (insertion/deletion are distinct classes [1]). |
| INV-03 | An insertion has `ReferenceAllele == "-"` and the whole inserted block as `AlternateAllele`. | Insertion ⇒ ALT longer than REF [1]. |
| INV-04 | A deletion has `AlternateAllele == "-"` and the whole deleted block as `ReferenceAllele`. | Deletion ⇒ REF longer than ALT [1], [3]. |
| INV-05 | A contiguous inserted (deleted) block of `k` bases yields one variant with a `k`-base allele. | VCF: one allele per indel ("a deletion of 2 bases (TC)") [1]; GATK `EventMap` [4]. |
| INV-06 | Every reported indel `Position` lies in `[0, reference.Length]`. | Reference-coordinate bookkeeping advances `refPos` only on reference-consuming columns. |

## 3. Contract

### 3.1 Inputs and Parameters

| Name | Type | Default | Description | Constraints |
|------|------|---------|-------------|-------------|
| `reference` | `DnaSequence` | required | Reference DNA sequence. | Non-null; A/C/G/T (upper-cased by `DnaSequence`). |
| `query` | `DnaSequence` | required | Query DNA sequence to compare. | Non-null. |

### 3.2 Output / Return Value

| Field | Type | Description |
|-------|------|-------------|
| return | `IEnumerable<Variant>` | Insertions only (`FindInsertions`) or deletions only (`FindDeletions`). |
| `Variant.Position` | `int` | 0-based reference position: first deleted base, or the base before which the block is inserted. |
| `Variant.ReferenceAllele` | `string` | Deleted bases, or `"-"` for an insertion (ASM-01). |
| `Variant.AlternateAllele` | `string` | Inserted bases, or `"-"` for a deletion (ASM-01). |
| `Variant.Type` | `VariantType` | `Insertion` or `Deletion`. |
| `Variant.QueryPosition` | `int` | 0-based query position of the event. |

### 3.3 Preconditions and Validation

A null `reference` or `query` throws `ArgumentNullException`. Two empty sequences yield no variants. Positions are 0-based; 1-based VCF POS is produced by `ToVcfLines`.

## 4. Algorithm

### 4.1 High-Level Steps

1. Globally align `reference` and `query` with `SequenceAligner.GlobalAlignAffine` (Gotoh 1982).
2. Walk the aligned columns, maintaining `refPos` and `queryPos`.
3. Collect each maximal run of reference-gap columns into one `Insertion` (`ReferenceAllele = "-"`, `Position` = `refPos` at the run start).
4. Collect each maximal run of query-gap columns into one `Deletion` (`AlternateAllele = "-"`).
5. `FindInsertions` / `FindDeletions` / `FindIndels` filter by type.

### 4.2 Decision Rules, Scoring, Reference Tables, or Data Structures

`VariantCaller.HaplotypeToReferenceScoring` = GATK `NEW_SW_PARAMETERS`, the HaplotypeCaller haplotype-to-reference set: match 200, mismatch −150, gap open −260, extend −11 (gap of length k = −260 − 11(k−1)) [4]. The former linear `SimpleDna` scoring (gap = mismatch) scattered multi-base deletions: in 652 of 1000 random 3–6 bp deletions from 30-mers the gap was split into several runs.

`PredictEffect` applies the Ensembl VEP consequence rules (see Variant_Annotation.md): a length change that is not a multiple of 3 is `Frameshift` (never in-frame, SO:0001589), otherwise `InframeInsertion` / `InframeDeletion` (SO:0001821, SO:0001822); an indel that creates a stop is `Nonsense`, and a lost initiation codon is `StartLost`.

`ToVcfLines(variants, reference)` pads an indel with the base before it (after it at position 1) and combines records whose REF spans overlap, as GATK `EventMap.makeCompoundEvents` [4], and trims the combined allele to its parsimonious form [2]. The overload without a reference accepts only variants with non-empty alleles.

### 4.3 Complexity

| Operation | Time | Space | Notes |
|-----------|------|-------|-------|
| `FindInsertions` / `FindDeletions` | O(n × m) | O(n × m) | Affine-gap DP; the column walk is O(n + m). |

## 5. Implementation Notes

### 5.1 Location and Entry Points

**Implementation location:** [VariantCaller.cs](../../../src/Seqeron/Algorithms/Seqeron.Genomics.Annotation/VariantCaller.cs)

- `VariantCaller.FindInsertions(reference, query)`: `CallVariants` filtered to `VariantType.Insertion`.
- `VariantCaller.FindDeletions(reference, query)`: `CallVariants` filtered to `VariantType.Deletion`.
- `VariantCaller.FindIndels(reference, query)`: union of insertions and deletions (delegate).
- `VariantCaller.CallVariantsFromAlignment(...)`: the shared column walk.
- `VariantCaller.ToVcfLines(variants, reference, chromosome, sampleName)`: padded VCF output.

### 5.2 Current Behavior

Detection is alignment-based: `CallVariants` calls `SequenceAligner.GlobalAlignAffine` and then `CallVariantsFromAlignment`. The absent allele uses the `-` sentinel (ASM-01). `CalculateStatistics` therefore counts indel events, as `bcftools stats` counts records.

**Search-reuse decision (suffix tree):** not applicable. Indel detection is scoring-based optimal alignment (dynamic programming with gaps), not exact substring matching; the repository suffix tree (exact-occurrence enumeration) does not fit this problem, so it is not used. The shared `SequenceAligner` is reused instead.

### 5.3 Conformance to Theory / Spec

**Implemented:**

- Insertion vs deletion by gap side and the VCF length convention [1]; one event per contiguous gap run [1], [4].
- Left-alignment of single indels [2]; VCF padding [1].

**Reference cross-check** (bcftools via pysam): 3000 random reference/query pairs (uniform and repeat-rich; 1500 with a single 1-8 bp indel, 1500 with 1-5 mixed events). The 5349 records written by `ToVcfLines(variants, reference)` pass `bcftools norm --check-ref e` with 0 records changed, `bcftools consensus` rebuilds the query in 3000/3000, and each of the 1500 single indels is one left-aligned record.

### 5.4 Deviations and Assumptions

| # | Item | Type | Impact | Status | Notes |
|---|------|------|--------|--------|-------|
| 1 | Gap-sentinel in-memory alleles | Assumption | In-memory `Variant` ≠ literal VCF record | accepted | ASM-01; VCF padding produced by `ToVcfLines` |
| 2 | No post-hoc normalization | Assumption | only relevant for nearby multiple events | accepted | ASM-02; [2] |

## 6. Edge Cases and Limitations

### 6.1 Edge Cases

| Case | Expected Behavior | Rationale |
|------|-------------------|-----------|
| Identical sequences | No insertions, no deletions | No length-changing difference [1] (INV-01). |
| Null reference / null query | `ArgumentNullException` | Input validation propagated from `CallVariants`. |
| Substitution-only input (equal length) | No insertions / deletions | A substitution is length-preserving, not an indel [1]. |
| Multi-base indel | One variant with the whole block as allele | One allele per indel [1] (INV-05). |

### 6.2 Limitations

Global (end-to-end) alignment: unaligned flanks are reported as terminal indels. O(n × m) memory bounds sequence length.

## 7. Examples and Related Material

### 7.1 Worked Example

**API usage example:**

```csharp
var reference = new DnaSequence("ATGCAT");
var query = new DnaSequence("ATGTCAT"); // a T inserted after index 2

var insertions = VariantCaller.FindInsertions(reference, query).ToList();
// insertions[0]: Type = Insertion, ReferenceAllele = "-", AlternateAllele = "T", Position = 3
```

### 7.3 Related Tests, Evidence, or Documents

- Tests: [VariantCaller_FindIndels_Tests.cs](../../../tests/Seqeron/Seqeron.Genomics.Tests/Unit/Annotation/VariantCaller_FindIndels_Tests.cs) — covers INV-01..INV-06
- Evidence: [VARIANT-INDEL-001-Evidence.md](../../../docs/Evidence/VARIANT-INDEL-001-Evidence.md)
- GATK parameters and event model: see reference 4.
- Related algorithms: [Variant_Detection](../Variants/Variant_Detection.md), [SNP_Detection](../Variants/SNP_Detection.md)

### 7.4 Change History

| Date | Version | Changes |
|------|---------|---------|
| 2026-06-13 | 1.0 | Initial documentation (VARIANT-INDEL-001). |
| 2026-12-22 | 2.0 | B21 review: affine alignment, one event per indel, in-frame effects, padded VCF. |

## 8. References

1. The SAM/BCF/VCF working group. 2024. The Variant Call Format Specification VCFv4.3. samtools/hts-specs. https://raw.githubusercontent.com/samtools/hts-specs/master/VCFv4.3.tex
2. Tan A, Abecasis GR, Kang HM. 2015. Unified representation of genetic variants. *Bioinformatics* 31(13):2202–2204. https://doi.org/10.1093/bioinformatics/btv112
3. Minikel E. minimal_representation: find the minimal representation of a variant (implements Tan et al. 2015 normalization). https://raw.githubusercontent.com/ericminikel/minimal_representation/master/normalize.py
4. GATK, broadinstitute/gatk master: `SmithWatermanAlignmentConstants.java`, `utils/haplotype/EventMap.java`. https://github.com/broadinstitute/gatk (accessed 2026-12-22)
