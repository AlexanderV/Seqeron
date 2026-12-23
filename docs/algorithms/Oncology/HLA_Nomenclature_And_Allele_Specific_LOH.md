# HLA Allele Nomenclature Parsing and Allele-Specific HLA LOH

| Field | Value |
|-------|-------|
| Algorithm Group | Oncology |
| Test Unit ID | ONCO-HLA-001 |
| Related Projects | Seqeron.Genomics.Oncology |
| Implementation Status | Production |
| Last Reviewed | 2026-12-23 |

## 1. Overview

This unit provides (1) parsing and validation of allele names (`HLA-A*02:01`) and of P / G group codes against the WHO HLA nomenclature [1][2][5][6], and (2) allele-specific HLA loss of heterozygosity (LOH) by LOHHLA steps 3–5 [3][4]: mismatch positions between the two alleles, allele-specific logR, BAF and copy number from coverage, the paired t-test for allelic imbalance, and the LOH rule. LOHHLA steps 1–2 (extracting HLA reads from BAM files, aligning them to the patient's alleles, filtering the alignments) are not part of this unit; its input is per-position coverage of each allele. Research use only.

## 2. Scientific / Formal Basis

### 2.1 Domain Context

The HLA (human leukocyte antigen) genes are the most polymorphic in the human genome. The WHO Nomenclature Committee for Factors of the HLA System assigns each allele a name of the form `HLA-<Gene>*Field1:Field2[:Field3[:Field4]]` with an optional expression-status suffix [1][2]. In cancer, tumors can lose one HLA haplotype (allele-specific HLA LOH), removing the ability to present a subset of neoantigens; LOHHLA quantifies this from sequencing by estimating the copy number of each homologous HLA allele [3].

### 2.2 Core Model

**Nomenclature grammar** [1][2]: an allele name is `HLA-` + gene + `*` + 2–4 colon-separated numeric fields + optional suffix. Field 1 is the type/allele group, Field 2 the specific HLA protein, Field 3 synonymous coding substitutions, Field 4 non-coding (intron / UTR) differences [1]. "All alleles receive at least a four digit name … the first two sets of digits" → minimum two fields, maximum four [1][2]. "A single leading zero must be added to all fields containing the values 1–9, but beyond that no leading zeros are allowed" [2] → fields have at least two digits and only 01–09 start with a zero. The expression suffix ∈ {N, L, S, C, A, Q} [1]. MICA, MICB and HFE names have a three-digit first field that may stand alone (`MICA*005`); these genes and TAP1/TAP2 carry no `HLA-` prefix [7]. The IPD-IMGT/HLA files list the other genes without the prefix as well (`A*02:01`); the official name is `HLA-A*02:01` [1][7].

**Group codes** [5][6]: `P` after two fields = same protein sequence of the peptide-binding domains; `G` after three fields = same nucleotide sequence of the exons encoding them (exons 2 and 3 for class I, exon 2 for class II). They designate a set of alleles, not an allele.

**Allele copy number** [3][4]. Per position, N and T are the normal and tumour depth of the reads aligned to one allele; positions with N > 30 are used. M = uniquely mapped reads normal / tumour. ρ = purity, ψ = tumour ploidy.

- logR = log2(T/N·M) for each allele; at a mismatch site BAF = T₁/(T₁ + T₂).
- Bins of 150 bp: combined logR = log2((median T₁ + median T₂)/(median N₁ + median N₂)·M).
- n₁ = (ρ − 1 + BAF·2^logR·(2(1 − ρ) + ρψ))/ρ, n₂ = (ρ − 1 + (1 − BAF)·2^logR·(2(1 − ρ) + ρψ))/ρ (ASCAT with γ = 1), with the bin logR and the site BAF.
- One value per bin, then the median over the bins. An allele without tumour reads has (ρ − 1)/ρ ≤ 0 copies; values are not clamped.
- Without BAF: n = ((1 − ρ + ρψ/2)·2^logR − (1 − ρ))/ρ from the allele's own logR.

**Allelic imbalance** [3][4]: paired t-test between the alleles of log2((T/N + 0.0001)·M) over the mismatch sites, where T and N count each read at one mismatch only and carry a pseudocount of 1.

**HLA LOH decision rule** [3]: for each HLA gene, LOHHLA infers the allele-specific copy number of both homologous alleles. "A copy number < 0.5, is classified as subject to loss, and thereby indicative of LOH." [3]. To avoid over-calling, "Allelic imbalance is determined if p < 0.01 using the paired Student's t-Test." [3]. Thus HLA LOH is called iff one allele has CN < 0.5 **and** the allelic-imbalance p value is < 0.01.

### 2.3 Modeling Assumptions

| ID | Assumption | Consequence if Violated |
|----|------------|--------------------------|
| ASM-01 | Both alleles CN < 0.5 is reported as homozygous loss (`Both`), not allele-specific LOH, at any p value: the source defines a lost allele by CN < 0.5 and applies p < 0.01 only to avoid over-calling LOH [3]. | A genuine homozygous deletion would otherwise be mislabeled as allele-specific LOH. |

### 2.4 Properties and Invariants

| ID | Invariant | Holds because |
|----|-----------|---------------|
| INV-01 | A parsed allele has 2 ≤ field count ≤ 4 (1–4 for MICA, MICB, HFE) | Validator rejects other counts per [1][2][7]. |
| INV-02 | The normalized `Name` round-trips the parsed gene/fields/suffix; two parses of one name are equal | `Name` is reconstructed from the parsed components; equality compares them by value. |
| INV-03 | HLA LOH called ⇔ (exactly one allele CN < 0.5) ∧ (imbalance p < 0.01) | Direct encoding of the two LOHHLA thresholds [3]. |
| INV-04 | When LOH is called, the lost allele is the one with CN < 0.5 | The branch selects the sub-threshold allele [3]. |
| INV-06 | n₁ + n₂ depends on logR only; swapping the alleles swaps the per-site results | BAF₂ = 1 − BAF₁ in the copy-number formula. |
| INV-05 | CN = 0.5 is retained, p = 0.01 is not significant | Both comparisons are strict (`< 0.5`, `< 0.01`) per the verbatim source wording [3]. |

## 3. Contract

### 3.1 Inputs and Parameters

| Name | Type | Default | Description | Constraints |
|------|------|---------|-------------|-------------|
| alleleName | string | required | HLA allele name to parse | `HLA-` prefix (optional for genes of the IPD-IMGT/HLA database); `*` gene/field separator; 2–4 digit fields; optional N/L/S/C/A/Q suffix |
| groupName | string | required | P or G group code | 2 fields + `P`, or 3 fields + `G` (upper case) |
| alleleCopyNumber | HlaAlleleCopyNumber | required | Per-allele raw CN + imbalance p | CN finite (may be negative); p ∈ [0, 1] |
| allele1, allele2 | HlaAlleleCoverage | required | Depth per position and unique-read counts at the mismatch positions | depths ≥ 0, no repeated position |
| mismatchSites | IReadOnlyList&lt;HlaMismatchSite&gt; | required | Differing positions, from `FindHlaMismatchSites` | 1-based |
| options | HlaAlleleLossOptions | defaults | purity ρ and ploidy ψ (both or neither), M = 1, normal depth > 30, bin 150 bp, `BinSummary` = `FirstSite`, `HasMatchedNormal` = true | ρ ∈ (0, 1]; ψ, M > 0 |

### 3.2 Output / Return Value

| Field | Type | Description |
|-------|------|-------------|
| HlaAllele | record | Gene (upper-cased), Fields (digit strings), Suffix; `Name` = normalized string |
| HlaAlleleGroup | record | Gene, Fields, Kind ∈ {P, G}; `Name` = normalized string |
| HlaAlleleLossEstimate | record | Assessment, warnings, covered mismatch sites, supporting-site percentage, median logR and four copy-number estimates (median, 95 % CI) per allele, four p values, `Loh` |
| HlaLohResult | record | IsLoh, LostAllele ∈ {None, Allele1, Allele2, Both}, AllelicImbalanceSignificant |

### 3.3 Preconditions and Validation

`ParseHlaAllele` / `ParseHlaAlleleGroup` throw `ArgumentNullException` for null, `ArgumentException` for empty/whitespace, and `FormatException` for any grammar violation; the `TryParse…` forms return false. Gene, prefix and expression suffix are matched case-insensitively; the group letter is upper case only. The `HLA-` prefix may be left out for the 41 HLA genes of IPD-IMGT/HLA 3.66.0 and is restored in `Name`; any other gene needs it (`CYP2D6*04:01` is not an HLA name). For MICA, MICB, TAP1, TAP2 and HFE it is optional and dropped from `Name`. The same holds for group codes. `DetectHlaLoh` throws `ArgumentException` for a non-finite copy number or a p value outside [0, 1]. `EstimateHlaAlleleLoss` throws `ArgumentException` for invalid options, negative depths or repeated positions; a locus that cannot be assessed (homozygous, no covered mismatch) returns the reason in `Assessment`.

## 4. Algorithm

### 4.1 High-Level Steps

1. **Parse:** trim; split gene from fields at `*`; check gene symbol and prefix; strip an optional trailing letter; split the rest on `:`; check padding and count of the fields.
2. **Mismatch sites:** local affine alignment of the two allele sequences (match +2, mismatch −1, gap of length k: −2 − 4k; `SequenceAligner.LocalAlignAffine` with `ScoringMatrix(2, -1, -2, -4)`), then `FindHlaMismatchSites`.
3. **Unique reads:** `CountHlaUniqueReads` assigns each read to the first mismatch position it covers.
4. **Estimate:** `EstimateHlaAlleleLoss` applies §2.2.
5. **LOH:** `DetectHlaLoh`: allele CN < 0.5 and p < 0.01.

### 4.2 Decision Rules, Scoring, Reference Tables, or Data Structures

- Field-count bounds: min 2 (MICA, MICB, HFE: 1), max 4 [1][2][7].
- Expression suffix map: N→Null, L→Low, S→Secreted, C→Cytoplasm, A→Aberrant, Q→Questionable [1].
- LOH thresholds: allele CN < 0.5 (strict) [3]; allelic-imbalance paired t-test p < 0.01 (strict) [3].

### 4.3 Complexity

| Operation | Time | Space | Notes |
|-----------|------|-------|-------|
| ParseHlaAllele | O(n) | O(f) | n = name length, f = field count (≤ 4). |
| EstimateHlaAlleleLoss | O(P log P + B·P) | O(P) | P = positions, B = bins with a mismatch site. |
| DetectHlaLoh | O(1) | O(1) | Constant-time threshold rule. |

## 5. Implementation Notes

### 5.1 Location and Entry Points

**Implementation location:** [OncologyAnalyzer.ClinicalMisc.cs](../../../src/Seqeron/Algorithms/Seqeron.Genomics.Oncology/OncologyAnalyzer.ClinicalMisc.cs)

- `OncologyAnalyzer.ParseHlaAllele(string)`: parse + validate a WHO HLA nomenclature name.
- `OncologyAnalyzer.TryParseHlaAllele(string?, out HlaAllele)`: non-throwing wrapper.
- `OncologyAnalyzer.ParseHlaAlleleGroup(string)` / `TryParseHlaAlleleGroup`: P and G group codes.
- `OncologyAnalyzer.FindHlaMismatchSites(AlignmentResult)`, `CountHlaUniqueReads(reads, positions)`: LOHHLA step 3.
- `OncologyAnalyzer.EstimateHlaAlleleLoss(allele1, allele2, sites, options)`: LOHHLA steps 3–5.
- `OncologyAnalyzer.DetectHlaLoh(HlaAlleleCopyNumber)`: LOHHLA allele-specific LOH classification.

### 5.2 Current Behavior

The copy-number formulas call the ASCAT helpers of `OncologyAnalyzer.CopyNumberPloidy.cs`; medians, t-tests and the t quantile come from `StatisticsHelper`. Without purity and ploidy only the imbalance is tested. Without a matched normal every listed position gets the normal depth 31 (minimum + 1) and M = 1, as in LOHHLA.

### 5.3 Conformance to Theory / Spec

**Implemented (verbatim from the cited theory/spec):**

- Nomenclature grammar `HLA-<Gene>*F1:F2[:F3[:F4]][suffix]`, 2–4 fields, suffix set {N,L,S,C,A,Q} [1][2].
- HLA LOH rule: allele CN < 0.5 AND allelic-imbalance paired-t-test p < 0.01 [3].

**Not implemented here:**

- LOHHLA steps 1–2 (BAM extraction, alignment to the patient's alleles, removal of reads with more than one mismatch/indel event or a mate on the other allele) and HLA typing: units ONCO-LOHHLA-001 / HLA-TYPE-I-001 of batch B29, which need the BAM reader (IO-BAM-001).

### 5.4 Deviations and Assumptions

| # | Item | Type | Impact | Status | Notes |
|---|------|------|--------|--------|-------|
| 2 | One copy number per bin | Paper and code differ | Published example: 1.436 / 0.122 (code) against 1.503 / 0.057 (paper wording) | accepted | The paper takes the median over the sites of a bin, the released code the first site. Default `FirstSite` reproduces LOHHLA's output; `SiteMedian` is the paper's procedure |
| 3 | Mismatch coordinates | Defect of the released code not reproduced | Positions differ when the local alignment is trimmed at the 5′ end | accepted | LOHHLA numbers from the start of the aligned segment; here from the start of the sequence, as the reads do |
| 4 | Degenerate loci | LOHHLA stops with an R error | null instead of an error | accepted | Constant values (no t-test, no CI); locus shorter than one bin = one bin |
| 1 | Both alleles CN < 0.5 → homozygous loss label | Assumption | Distinguishes homozygous deletion from allele-specific LOH | accepted | ASM-01; thresholds unchanged |

## 6. Edge Cases and Limitations

### 6.1 Edge Cases

| Case | Expected Behavior | Rationale |
|------|-------------------|-----------|
| `HLA-A*02` (single field) | FormatException | Two-field minimum [1][2] |
| `HLA-A*02:01:01:01:01` (five fields) | FormatException | Four-field maximum [1][2] |
| `HLA-A*02:01X` | FormatException | X ∉ {N,L,S,C,A,Q} [1] |
| `A*02:01`, `A*01:01P` | valid, `Name` = `HLA-A*02:01`, `HLA-A*01:01P` | Spelling of the release files [7] |
| `CYP2D6*04:01` | FormatException | No prefix and not a gene of the database [7] |
| `HLA-A*2:01`, `HLA-A*002:01`, `HLA-A*0201` | FormatException | Padding rule [2] |
| `HLA-Cw*07:02` | FormatException | Gene symbol `C` since April 2010 [2] |
| `MICA*005` | valid | One three-digit field [7] |
| `HLA-A*01:01P` as an allele | FormatException | Group code; use `ParseHlaAlleleGroup` [5] |
| CN < 0 | Lost | Raw estimate of an allele without tumour reads [4] |
| CN exactly 0.5 | Not lost | Strict `< 0.5` [3] |
| Imbalance p exactly 0.01 | Not significant → no LOH | Strict `< 0.01` [3] |
| Low CN but p ≥ 0.01 | No LOH | Over-calling guard [3] |
| Both CN < 0.5, any p | `Both`, no LOH | ASM-01 |

### 6.2 Limitations

The nomenclature validator checks the grammar, not membership in the IPD-IMGT/HLA database (a well-formed but non-existent allele is accepted). Homozygous loci cannot be assessed for allele-specific loss [3]. The estimate inherits the errors of the purity, ploidy and HLA typing it is given. LOHHLA is distributed under its own non-commercial licence and is subject to patent application PCT/GB2018/052004 (README of [4]); this implementation contains none of its code, but users who need a commercial setting should check the patent situation.

## 7. Examples and Related Material

### 7.1 Worked Example

**API usage example:**

```csharp
var allele = OncologyAnalyzer.ParseHlaAllele("HLA-A*24:02:01:02L");
// allele.Gene == "A"; allele.Fields == ["24","02","01","02"]; allele.Suffix == HlaExpressionSuffix.Low

var loh = OncologyAnalyzer.DetectHlaLoh(
    new OncologyAnalyzer.HlaAlleleCopyNumber("HLA-A*02:01", 1.8, "HLA-A*11:01", 0.30, 0.001));
// loh.IsLoh == true; loh.LostAllele == HlaLostAllele.Allele2
```

### 7.3 Related Tests, Evidence, or Documents

- Tests: [OncologyAnalyzer_HlaAnalysis_Tests.cs](../../../tests/Seqeron/Seqeron.Genomics.Tests/Unit/Oncology/OncologyAnalyzer_HlaAnalysis_Tests.cs) — covers `INV-01`…`INV-05`; [OncologyAnalyzer_HlaAlleleLoss_Tests.cs](../../../tests/Seqeron/Seqeron.Genomics.Tests/Unit/Oncology/OncologyAnalyzer_HlaAlleleLoss_Tests.cs) — coverage-based estimate against the original LOHHLA code
- Evidence: [ONCO-HLA-001-Evidence.md](../../../docs/Evidence/ONCO-HLA-001-Evidence.md)
- Search reuse: the repository suffix tree was evaluated and is **not used** — this unit performs no substring/pattern search (nomenclature parsing is a single linear validation; LOH is a constant-time threshold rule).

## 8. References

1. WHO Nomenclature Committee for Factors of the HLA System. Naming Alleles. IPD-IMGT/HLA. https://hla.alleles.org/pages/nomenclature/naming_alleles/
2. Marsh SGE, Albert ED, Bodmer WF, et al. 2010. Nomenclature for factors of the HLA system, 2010. Tissue Antigens 75(4):291–455. https://onlinelibrary.wiley.com/doi/abs/10.1111/j.1399-0039.2010.01466.x
3. McGranahan N, Rosenthal R, Hiley CT, et al. 2017. Allele-Specific HLA Loss and Immune Escape in Lung Cancer Evolution. Cell 171(6):1259–1271. https://pmc.ncbi.nlm.nih.gov/articles/PMC5720478/
4. mskcc/lohhla. LOHHLAscript.R (reference implementation). https://raw.githubusercontent.com/mskcc/lohhla/master/LOHHLAscript.R
5. IPD-IMGT/HLA. P Groups. https://hla.alleles.org/pages/p&g_groups/p_groups/
6. IPD-IMGT/HLA. G Groups. https://hla.alleles.org/pages/p&g_groups/g_groups/
7. IPD-IMGT/HLA release 3.66.0 (2026-10), `Allelelist.txt`, `wmda/hla_nom_p.txt`, `wmda/hla_nom_g.txt`. https://github.com/ANHIG/IMGTHLA
