# Clonal Hematopoiesis (CHIP) Filtering for cfDNA Liquid Biopsy

| Field | Value |
|-------|-------|
| Algorithm Group | Oncology |
| Test Unit ID | ONCO-CHIP-001 |
| Related Projects | Seqeron.Genomics.Oncology |
| Implementation Status | Implemented (plasma noise parameters are caller-supplied) |
| Last Reviewed | 2026-12-23 |

## 1. Overview

In plasma cell-free DNA (cfDNA) liquid biopsy, somatic variants arise not only from the tumour but also from clonal hematopoiesis (CH) — expanded blood-cell clones carrying driver mutations. CH is the dominant non-tumour confounder of cfDNA variant calls [3]. This algorithm flags candidate clonal-hematopoiesis-of-indeterminate-potential (CHIP) variants by a gene + variant-allele-fraction (VAF) heuristic [1] and removes CH confounders from a cfDNA call set by matched white-blood-cell (WBC) subtraction, leaving candidate tumour-derived variants. The origin of a plasma variant is called with the published procedure of Razavi et al. (2019) [3]: a joint cfDNA–WBC posterior [7] followed by the paper's label rules. Driver mutations are recognised by gene [1] or by the mutation-level criteria of the WHO classification, 5th edition [8].

## 2. Scientific / Formal Basis

### 2.1 Domain Context

CHIP is "the presence of detectable somatic clonal mutations in genes recurrently mutated in hematologic malignancies" in individuals who "lack a known hematologic malignancy or other clonal disorder", with "the mutant allele fraction must be ≥2% in the peripheral blood" [1]. CH variants account for 81.6% of cfDNA mutations in controls and 53.2% in cancer patients [3], so distinguishing them from tumour signal is essential for liquid-biopsy interpretation.

### 2.2 Core Model

Let a cfDNA variant be `v = (locus, gene, VAF)` where `locus = (chromosome, position, ref, alt)`.

**CHIP candidate flag (gene + VAF heuristic):**

`isCHIP(v) ⟺ gene(v) ∈ G  ∧  VAF(v) ≥ τ`

where `G` is the CHIP driver-gene panel and `τ = 0.02` (≥ 2%) [1]; for a gene on X in a male `τ = 0.04` ("≥4% for X-linked gene mutations in males" [8]). The thresholds are inclusive.

**WHO driver criteria (`ClassifyWhoChipDriver`, `IdentifyWhoChipDrivers`) [8]:** Supplemental Table S1 lists, for 55 genes, which mutations count as CH drivers (e.g. DNMT3A: truncating, or missense in residues 292–350, 482–614, 634–912; ASXL1: truncating in exons 11–12; JAK2: V617F, or missense/indel in 536–547). A variant meets the WHO definition when its mutation meets the criterion and its VAF meets `τ`.

**Matched-WBC subtraction (`FilterCHIP`):** a cfDNA variant whose locus is present in the matched WBC sample (≥ `minWbcAltReads` alt reads) is removed, *regardless of gene*. If the WBC does not settle the origin, `isCHIP(v)` is the fallback. A locus genotyped negative in the WBC (0 alt reads, VAF 0) is settled: the variant is retained whatever its gene, because the origin labels of [3] use the WBC and never the gene. The rule ignores the depths; with depths, use the next procedure.

**Plasma origin (`CallCfDnaVariantOrigin`, `CallCfDnaCohortOrigin`) [3][7]:** with alt reads `a` and depth `D` in cfDNA (`c`) and WBC (`w`), each sample has `a ~ Poisson(D·AF) + NB(mean m·D, size r)` with independent uniform priors on AF, and

`P = P(AF_c ≥ k·AF_w | data) = ∫ f_w(y)·(1 − F_c(k·y)) dy`

`k` rises linearly with the observed WBC AF from 1.9 (breast, prostate) or 1.7 (lung) at 0 to 3 at 1/3, and is 3 above [7, Fig. 13]. The labels are applied in this order (`label_bio_source`, code of [3]):

| Condition | Label in [3] | `CfDnaOrigin` |
|---|---|---|
| read-end artefact (annotation) | edge (noise) | `ReadEdge` |
| `D_c < 200` | low_depth (noise) | `LowDepth` |
| quality score < 60 (annotation) | low_qual (noise) | `LowQuality` |
| `f = a_w/(D_w + 0.5) > 0.15` and `q < 0.005`, `q` = squared distance of `f` from the nearest of 0, 0.5, 1 | germline | `Germline` |
| `f > 0.15` otherwise | germlineish | `GermlineAtypical` |
| variant with `P < 0.8` in > 5% of the patients (cohort) | artifact (noise) | `Artifact` |
| synonymous (annotation) | SSV | `Synonymous` |
| `P < 0.8` and `a_w > 0` | blood (WBC_matched) | `WbcMatchedJoint` |
| `P < 0.8` and `a_w = 0` | bloodish | `Ambiguous` |
| `a_w/√(a_w + 2) > 2` and `(a_c + 2)(D_w + 4)/((a_w + 2)(D_c + 4)) < 4` | bloodier (WBC_matched) | `WbcMatchedRatio` |
| otherwise | somatic | `Somatic` |

Quality, read-end, effect and biopsy data are optional (`CfDnaVariantAnnotation`); a rule without its input does not apply. In a cohort, `q` is the mean over the patients that have the variant, and the recurrence counts every observation whatever its other labels, divided by the number of patients in the input. One observation already exceeds 5% when there are fewer than 20 patients, so the cohort method is not for small cohorts (or set `MaxWbcFilteredRecurrence`).

The source (`CfDnaSource`) follows from the label: noise, germline, WBC-matched, somatic of unknown source (VUSo) or other. A variant called in the matched biopsy is biopsy-matched. The paper's code has two versions: in the analysis scripts (default) the biopsy call decides first, a biopsy call absent from plasma is biopsy-only and a somatic variant with > 2 alternate biopsy reads is supported by the biopsy reads; in `label_bio_source` the noise, germline and WBC labels rank above the biopsy call (`CfDnaSourceRule`).

The tissue-specific thresholds on `P` are 0.79 (breast, prostate) and 0.82 (lung). The paper's text gives > 20% for the germline step; its code uses 0.15, which is the default here.

**Tumour-biopsy origin (`CallVariantOrigin`) [6]:** this rule is for variants of a *solid tumour biopsy*, where leukocytes are a contaminant. It must not be used for plasma: a CH variant has about the same VAF in plasma and WBC, so the fold condition fails and it would be called tumour. A variant `v` with tumour VAF `f_t` is called **CHIP / WBC origin** when a matched-WBC observation at the same locus has WBC VAF `f_w` and `r_w` supporting reads satisfying ALL of:

`f_w ≥ τ_w  ∧  r_w ≥ ρ  ∧  f_w ≥ φ · f_t`

where `τ_w = 0.02` (WBC VAF ≥ 2%), `ρ = 10` supporting reads, and `φ = 2.0` (WBC VAF at least twice the tumour VAF; `φ = 1.5` for a lymph-node biopsy site) [6]. A variant that passes the rule but has a gnomAD population frequency above 0.005 is called **germline** [6]. Otherwise `v` is called **tumour / somatic**. Unlike `FilterCHIP`, this mode does NOT apply the gene+VAF fallback, so a CH-driver-gene variant genuinely absent from the matched WBC is called tumour (not over-removed).

Default panel `G` = the 19 genes of [1, Fig. 2A]: DNMT3A, TET2, JAK2, SF3B1, ASXL1, TP53, CBL, GNB1, BCOR, U2AF1, CREBBP, CUX1, SRSF2, MLL2 (= KMT2D), SETD2, SETDB1, GNAS, PPM1D, BCORL1. `RazaviChipGenes` (15 genes, code of [3]) and `WhoChipGenes` (55 genes [8]) are also available. "Four genes (DNMT3A, TET2, ASXL1, and PPM1D) had disproportionately high numbers of somatic mutations" with recurrent JAK2 V617F and SF3B1 K700E [2]; the three most prevalent are DNMT3A, TET2, ASXL1 [4].

### 2.4 Properties and Invariants

| ID | Invariant | Holds because |
|----|-----------|---------------|
| INV-01 | `isCHIP(v)` ⟺ gene ∈ panel ∧ VAF ≥ τ | direct from the CHIP definition [1] |
| INV-02 | VAF threshold inclusive at 0.02 (≥) | "≥2%" [1] |
| INV-03 | `FilterCHIP` output ⊆ input, input order preserved | filter iterates once, keeps subset |
| INV-04 | A cfDNA variant present in matched WBC is removed regardless of gene | matched-WBC origin test [3] |
| INV-05 | A cfDNA variant genotyped negative in the matched WBC is retained whatever its gene; one with no WBC evidence is retained unless it meets the heuristic | origin labels use the WBC, not the gene [3] |
| INV-06 | `CallVariantOrigin` calls CHIP ⟺ f_w ≥ τ_w ∧ r_w ≥ ρ ∧ f_w ≥ φ·f_t at the matched locus | strict matched-WBC rule [6] |
| INV-07 | `CallVariantOrigin` calls tumour when the locus is absent from the matched WBC | no WBC evidence ⇒ tumour [6] |
| INV-08 | `CallVariantOrigin` and `CallCfDnaVariantOrigin` emit one call per input variant, input order preserved | single pass over variants |
| INV-09 | `P(AF_c ≥ k·AF_w)` ∈ [0, 1], non-decreasing in `a_c`, non-increasing in `a_w` | likelihood ratio order of the posteriors; `k` is non-decreasing in the WBC AF |
| INV-10 | Without noise and truncation, `P = I_z(a_w + 1, a_c + 1)`, `z = D_w/(D_w + k·D_c)` | both posteriors are gamma distributions |

### 2.5 Comparison with Related Methods (Optional)

| Aspect | Matched-WBC evidence (this) | Gene+VAF heuristic alone |
|--------|-------------------------------|--------------------------|
| Origin test | definitive (per-locus WBC evidence) [3] | candidate flag only [4] |
| Requires matched WBC | yes (rule a) | no (rule b) |

## 3. Contract

### 3.1 Inputs and Parameters

| Name | Type | Default | Description | Constraints |
|------|------|---------|-------------|-------------|
| variants | `IEnumerable<ChipVariant>` | required | cfDNA variants to screen / filter / call origin | non-null |
| whiteBloodCellVariants | `IEnumerable<ChipVariant>` | required (FilterCHIP) | matched WBC variants | non-null |
| whiteBloodCellObservations | `IEnumerable<WbcObservation>` | required (CallVariantOrigin) | matched-WBC per-locus VAF + alt reads | non-null |
| chipGenes | `IReadOnlyCollection<string>?` | `DefaultChipGenes` | CHIP driver panel (HGNC symbols) | case-insensitive |
| minVaf | `double` | `0.02` | CHIP VAF threshold (gene+VAF heuristic) | (0, 1] |
| minWbcAltReads | `int` | `1` (FilterCHIP) / `10` (CallVariantOrigin) | WBC alt-read cutoff | ≥ 1 |
| isMale | `bool` | `false` (required in `IdentifyWhoChipDrivers`) | male patient: X-chromosome VAF threshold 4% | — |
| wbcVafFold | `double` | `2.0` (`1.5` lymph node) | min WBC-to-tumour VAF ratio for a WBC call | ≥ 1 |
| variants (`CallCfDnaVariantOrigin`) | `IEnumerable<CfDnaWbcCounts>` | required | alt reads and depth in cfDNA and WBC, optional `Annotation` | 0 ≤ alt ≤ depth |
| variants (`CallCfDnaCohortOrigin`) | `IEnumerable<CfDnaCohortVariant>` | required | the same with a patient identifier | one row per patient and variant |
| model | `CfDnaOriginModel?` | k 1.9→3, P ≥ 0.8, no noise | presets `BreastProstate`, `Lung`; noise rates and dispersions | see XML docs |
| chipMinWbcVaf | `double` | `0.02` | min WBC VAF for a WBC call | (0, 1] |

### 3.2 Output / Return Value

| Field | Type | Description |
|-------|------|-------------|
| IdentifyCHIPVariants | `IReadOnlyList<ChipVariant>` | candidate CHIP variants, input order |
| FilterCHIP | `IReadOnlyList<ChipVariant>` | retained candidate tumour variants, input order |
| CallVariantOrigin | `IReadOnlyList<VariantOriginCall>` | per-variant origin (Chip/Germline/Tumor) + WBC VAF/reads, input order |
| CallCfDnaVariantOrigin | `IReadOnlyList<CfDnaOriginCall>` | origin, source, posterior, smoothed ratio, WBC score, input order |
| CallCfDnaCohortOrigin | `IReadOnlyList<CfDnaCohortCall>` | the same with the cohort statistics `q` and recurrence |
| CfDnaExceedsWbcProbability | `double` | the posterior alone |
| ClassifyWhoChipDriver | `ChipDriverStatus` | Driver / NotDriver / Undetermined (a needed residue or exon is missing) |
| IdentifyWhoChipDrivers | `IReadOnlyList<ChipVariant>` | variants meeting the WHO definition, input order |
| IsCanonicalChipGene | `bool` | gene ∈ panel (case-insensitive) |

### 3.3 Preconditions and Validation

Null `variants` / `whiteBloodCellVariants` / `whiteBloodCellObservations` → `ArgumentNullException`. `minVaf ∉ (0, 1]` or `chipMinWbcVaf ∉ (0, 1]` → `ArgumentOutOfRangeException`. `minWbcAltReads < 1` or `wbcVafFold < 1` → `ArgumentOutOfRangeException`. Alt reads outside [0, depth] or a model parameter out of range → `ArgumentException`. Gene comparison is case-insensitive (HGNC symbols are upper-case); a null/empty gene is not a CHIP gene. Locus identity is exact on (chromosome, 1-based position, ref, alt). Empty inputs are valid (empty result / heuristic-only filtering).

## 4. Algorithm

### 4.1 High-Level Steps

1. `IdentifyCHIPVariants`: for each variant, flag when gene ∈ panel and VAF ≥ minVaf.
2. `FilterCHIP`: build a set of WBC loci with ≥ minWbcAltReads alt reads; for each cfDNA variant, drop it if its locus is in that set; keep it if the WBC genotype is negative; otherwise drop it when it meets the gene+VAF heuristic.
3. `CallVariantOrigin`: index matched-WBC observations by locus (per locus: observations with enough reads first, then the highest VAF); for each variant, look up its locus and call CHIP when `f_w ≥ chipMinWbcVaf ∧ r_w ≥ minWbcAltReads ∧ f_w ≥ wbcVafFold·f_t` (germline if its population frequency exceeds 0.005), else tumour.
4. `CallCfDnaVariantOrigin`: compute the posterior, ratio and score, then apply the label table of §2.2 in order. The posterior density is a mixture of gamma densities over the number of signal reads; its CDF is exact (regularised incomplete gamma) and the outer integral uses 8-point Gauss–Legendre panels cut to the width of the two densities.

### 4.2 Decision Rules, Scoring, Reference Tables, or Data Structures (Optional)

- CHIP VAF threshold `τ = 0.02` (≥) [1].
- Default panel: the 19 genes of [1, Fig. 2A] (§2.2).
- WBC presence cutoff = 1 alt read (configurable, `FilterCHIP`).
- Strict origin (`CallVariantOrigin`) thresholds: WBC VAF `τ_w = 0.02`, supporting reads `ρ = 10`, VAF fold `φ = 2.0` (`1.5` lymph node) [6].
- `HashSet<(string,int,string,string)>` of WBC loci for O(1) membership (`FilterCHIP`); `Dictionary` of locus→best WBC observation (`CallVariantOrigin`).

### 4.3 Complexity

| Operation | Time | Space | Notes |
|-----------|------|-------|-------|
| IdentifyCHIPVariants | O(n·g) | O(n) | n variants, g panel size (small constant) |
| FilterCHIP | O(n + w) | O(w) | w WBC loci hashed once; n cfDNA lookups O(1) |
| CallVariantOrigin | O(n + w) | O(n + w) | w WBC observations indexed once; n variant lookups O(1); n calls |

## 5. Implementation Notes

### 5.1 Location and Entry Points

**Implementation location:** [OncologyAnalyzer.Clonality.cs](../../../src/Seqeron/Algorithms/Seqeron.Genomics.Oncology/OncologyAnalyzer.Clonality.cs) (gene, `FilterCHIP`, `CallVariantOrigin`) and [OncologyAnalyzer.CtdnaMrdChip.cs](../../../src/Seqeron/Algorithms/Seqeron.Genomics.Oncology/OncologyAnalyzer.CtdnaMrdChip.cs) (plasma origin, WHO criteria)

- `OncologyAnalyzer.IdentifyCHIPVariants(...)`: gene+VAF candidate-CHIP flag.
- `OncologyAnalyzer.FilterCHIP(...)`: matched-WBC subtraction + gene+VAF fallback.
- `OncologyAnalyzer.CallVariantOrigin(...)`: blood/tumour-biopsy origin call from per-variant WBC observations.
- `OncologyAnalyzer.CallCfDnaVariantOrigin(...)`, `CallCfDnaCohortOrigin(...)`, `CfDnaExceedsWbcProbability(...)`: plasma origin call and its posterior.
- `OncologyAnalyzer.ClassifyWhoChipDriver(...)`, `IdentifyWhoChipDrivers(...)`: WHO driver criteria and definition.
- `OncologyAnalyzer.IsCanonicalChipGene(...)`: case-insensitive panel membership.

### 5.2 Current Behavior

The CHIP panel is the published list [1] and callers may override it. In `FilterCHIP`, matched-WBC presence is decided by alt-read evidence at an exact locus key. No substring/pattern search is performed (locus equality + gene membership), so the repository suffix tree is **not used** (it does not fit set-membership / exact-key lookups).

### 5.3 Conformance to Theory / Spec

**Implemented (verbatim from the cited theory/spec):**

- CHIP = driver-gene somatic mutation at VAF ≥ 0.02, inclusive [1].
- Default gene panel: the full list of [1, Fig. 2A].
- WHO VAF thresholds and mutation-level driver criteria [8].
- Plasma origin: joint model [7] and label rules [3]; the labels equal those of the original R code on 22 cases of counts, 22 annotated cases and a cohort of 25 patients.
- Biopsy origin (`CallVariantOrigin`): WBC VAF ≥ 2% AND ≥ 10 supporting reads AND WBC VAF ≥ 2× (1.5× lymph node) tumour VAF, gnomAD ≤ 0.005 ⇒ CHIP [6].

**Intentionally simplified:**

- `FilterCHIP` WBC presence is an alt-read cutoff without depths; **consequence:** one stray WBC read removes a high-VAF tumour variant that [3] calls somatic (cfDNA 250/5000, WBC 1/5000). Use `CallCfDnaVariantOrigin` when depths are known.

**Not implemented:**

- Trained plasma/WBC noise parameters (`m`, `r`) of the GRAIL assay: not published; they are caller inputs, default no noise. The patent's optional quality-dependent term of `k` relies on an unpublished minimum error probability.
- The scores behind the annotations of [3]: the read-end artefact flag, the quality score and the variant effect come from upstream tools.
- Hematologic-malignancy exclusion (cytopenia / morphology / diagnostic criteria) [1]; **users should rely on:** upstream clinical phenotyping — this assay operates on blood/plasma variant evidence only.

### 5.4 Deviations and Assumptions (Optional)

| # | Item | Type | Impact | Status | Notes |
|---|------|------|--------|--------|-------|
| 1 | WBC presence in `FilterCHIP` = ≥ 1 alt read at locus | Assumption | affects subtraction sensitivity | accepted | configurable `minWbcAltReads` |
| 2 | Intercepts of `k` (1.9, 1.7) are read from the drawing [7, Fig. 13] | Assumption | ± 0.01 in `k` | accepted | pixel measurement 1.896 and 1.697; configurable |
| 4 | Missing quality score | Deviation | the original labels such a variant "other" unless a WBC rule applies | accepted | here a missing input switches the rule off |
| 3 | `k` for other tissues | Assumption | not published | accepted | default 1.9 (the stricter curve) with the paper's fixed threshold 0.8 |

## 6. Edge Cases and Limitations

### 6.1 Edge Cases

| Case | Expected Behavior | Rationale |
|------|-------------------|-----------|
| VAF exactly 0.02 | flagged CHIP | inclusive ≥ [1] |
| Non-CHIP gene, high VAF | not CHIP | driver-gene requirement [1] |
| Variant in matched WBC, non-CHIP gene | removed | matched-WBC origin [3] |
| Empty WBC set | only gene+VAF heuristic applies | nothing to subtract |
| CHIP gene, WBC genotyped with 0 alt reads | retained | not blood-derived [3] |
| Gene on X, male, VAF 0.03 | not CHIP | ≥ 4% in males [8] |
| `CallCfDnaVariantOrigin`: cfDNA 250/5000, WBC 240/5000 | WBC-matched | same VAF in both [3] |
| `CallCfDnaVariantOrigin`: cfDNA 5/3000, WBC 0/800 | ambiguous | WBC depth too low to exclude blood origin [3] |
| `CallCfDnaCohortOrigin`: cfDNA 250/5000, WBC 240/5000 in 1 of 19 / 1 of 20 patients | artefact / WBC-matched | limit > 5% [3] |
| null/empty gene | not a CHIP gene | undefined symbol |
| `CallVariantOrigin`: WBC VAF ≥ 2%, ≥ 10 reads, ≥ 2× tumour VAF | CHIP | strict matched-WBC rule [6] |
| `CallVariantOrigin`: locus absent from WBC (CH driver gene, high VAF) | tumour | no WBC evidence ⇒ not over-removed [6] |
| `CallVariantOrigin`: WBC reads 9 (< 10) | tumour | read floor inclusive at 10 [6] |

### 6.2 Limitations

Does not assess hematologic-malignancy diagnostic criteria or copy-number/structural CH; the gene+VAF heuristic (`FilterCHIP` fallback) is a candidate flag, not an origin call. Both origin calls require matched-WBC data [3][4][6]. WHO Table S1 gives no coordinates for ZBTB33 ("functional domains"), so its missense mutations are `Undetermined`.

## 7. Examples and Related Material (Optional)

### 7.1 Worked Example

**API usage example:**

```csharp
var cfDna = new[]
{
    new OncologyAnalyzer.ChipVariant("2", 25234374, "C", "T", "DNMT3A", 0.06),  // CH driver
    new OncologyAnalyzer.ChipVariant("7", 55259515, "T", "G", "EGFR", 0.30),    // tumour candidate
};
var wbc = Array.Empty<OncologyAnalyzer.ChipVariant>();
var tumourCandidates = OncologyAnalyzer.FilterCHIP(cfDna, wbc); // -> only the EGFR variant
```

**Plasma origin with the Razavi et al. procedure [3][7]:**

```csharp
var counts = new[]
{
    new OncologyAnalyzer.CfDnaWbcCounts("2", 25234374, "C", "T", "DNMT3A", 250, 5000, 240, 5000),
    new OncologyAnalyzer.CfDnaWbcCounts("17", 7674220, "C", "T", "TP53", 250, 5000, 1, 5000),
};
var plasma = OncologyAnalyzer.CallCfDnaVariantOrigin(counts, OncologyAnalyzer.CfDnaOriginModel.Lung);
// DNMT3A -> WbcMatchedJoint (P ≈ 0); TP53 -> Somatic (P ≈ 1)
```

**Tumour-biopsy origin calling [6]:**

```csharp
var variants = new[]
{
    new OncologyAnalyzer.ChipVariant("2", 25234374, "C", "T", "DNMT3A", 0.10), // tumour VAF 0.10
    new OncologyAnalyzer.ChipVariant("7", 55259515, "T", "G", "EGFR", 0.20),
};
var wbcObs = new[]
{
    new OncologyAnalyzer.WbcObservation("2", 25234374, "C", "T", 0.30, 40),    // WBC VAF 0.30, 40 reads
};
var origins = OncologyAnalyzer.CallVariantOrigin(variants, wbcObs);
// DNMT3A -> Chip (0.30 >= 2% and 40 >= 10 and 0.30 >= 2x0.10); EGFR -> Tumor (absent from WBC)
```

### 7.3 Related Tests, Evidence, or Documents

- Tests: [OncologyAnalyzer_FilterCHIP_Tests.cs](../../../tests/Seqeron/Seqeron.Genomics.Tests/Unit/Oncology/OncologyAnalyzer_FilterCHIP_Tests.cs) — covers `INV-01`..`INV-10`
- Evidence: [ONCO-CHIP-001-Evidence.md](../../../docs/Evidence/ONCO-CHIP-001-Evidence.md)

## 8. References

1. Steensma DP, Bejar R, Jaiswal S, et al. 2015. Clonal hematopoiesis of indeterminate potential and its distinction from myelodysplastic syndromes. *Blood* 126(1):9–16. https://doi.org/10.1182/blood-2015-03-631747
2. Genovese G, Kähler AK, Handsaker RE, et al. 2014. Clonal Hematopoiesis and Blood-Cancer Risk Inferred from Blood DNA Sequence. *N Engl J Med* 371(26):2477–2487. https://doi.org/10.1056/NEJMoa1409405
3. Razavi P, Li BT, Brown DN, et al. 2019. High-intensity sequencing reveals the sources of plasma circulating cell-free DNA variants. *Nat Med* 25:1928–1937. https://doi.org/10.1038/s41591-019-0652-7
4. Arango-Argoty G, et al. 2025. An artificial intelligence-based model for prediction of clonal hematopoiesis variants in cell-free DNA samples. *NPJ Precis Oncol* 9:147. https://doi.org/10.1038/s41698-025-00921-w
5. Wan JCM, Heider K, Gale D, et al. 2020. ctDNA monitoring using patient-specific sequencing and integration of variant reads. *Sci Transl Med* 12(548):eaaz8084. https://doi.org/10.1126/scitranslmed.aaz8084
6. Bolton KL, Ptashkin RN, Gao T, et al. 2020. Cancer therapy shapes the fitness landscape of clonal hematopoiesis. *Nat Genet* 52(11):1219–1226. https://doi.org/10.1038/s41588-020-00710-0 (PMC7891089)
7. GRAIL, Inc. 2024. Models for targeted sequencing. US Patent 11,961,589 B2, section VI and Fig. 13. https://patents.google.com/patent/US11961589B2/en
8. Khoury JD, Solary E, Abla O, et al. 2022. The 5th edition of the World Health Organization Classification of Haematolymphoid Tumours: Myeloid and Histiocytic/Dendritic Neoplasms. *Leukemia* 36:1703–1719, Supplemental Table S1. https://doi.org/10.1038/s41375-022-01613-1
