# Driver Mutation Detection (20/20 Rule)

| Field | Value |
|-------|-------|
| Algorithm Group | Oncology |
| Test Unit ID | ONCO-DRIVER-001 |
| Related Projects | Seqeron.Genomics.Oncology |
| Implementation Status | Framework |
| Last Reviewed | 2026-12-23 |

## 1. Overview

Driver mutation detection separates the few mutations that "drive" tumorigenesis from the many neutral passenger mutations. This unit implements the **20/20 rule** of Vogelstein et al. (2013) [1]: a gene is a **tumor suppressor** or **oncogene** according to the fractions of its mutations that are inactivating or recurrent [1][5]. A *mutation* is a driver only if it makes up that score (driver genes also carry passengers [1]) or lies at a caller-supplied known hotspot. It is a deterministic ratiometric rule, not a trained pathogenicity model.

## 2. Scientific / Formal Basis

### 2.1 Domain Context

Across cancer genomes a small number of genes are altered in many tumors ("mountains") while most are altered rarely ("hills") [1]. Oncogenes are activated by gain-of-function mutations that recur at specific amino-acid positions (hotspots); tumor suppressors are inactivated by loss-of-function (truncating) mutations dispersed along the gene [1][3]. The 20/20 rule formalizes this asymmetry into a position/consequence test.

### 2.2 Core Model

For a gene with `N` recorded coding mutations:

- **Oncogene score** `f_OG` = (missense + in-frame indel mutations at recurrent codons) / `N`; a codon is *recurrent* when it carries at least 2 such mutations [4][5].
- **TSG score** `f_TSG` = (inactivating mutations) / `N`; inactivating = nonsense / stop-loss, frameshift, splice site, translation start site [3][5][6].

Rule [1] ("we simply require that >20% of the recorded mutations in the gene are at recurrent positions and are missense … we analogously require that >20% … are inactivating"), with the table S2A tie-break as reproduced by [5][6]:

| `f_OG` | `f_TSG` | Role |
|--------|---------|------|
| > 0.20 | ≤ 0.05 | Oncogene |
| > 0.20 | > 0.05 | TumorSuppressor ("oncogenes rarely harbour inactivating mutations" [5]) |
| ≤ 0.20 | > 0.20 | TumorSuppressor |
| ≤ 0.20 | ≤ 0.20 | Ambiguous |

**Count floors (optional).** For the COSMIC-wide analysis (404,863 mutations) at least 10 recurrent mutations were required for an oncogene and 7 inactivating for a TSG [6][7]. `DriverGeneRuleOptions.VogelsteinCountThresholds` applies them as `vogelstein_classifier.py` does; the default applies none (main-text rule), because these floors are calibrated to that database size.

**Driver mutations.** "Driver genes may also contain passenger gene mutations" [1]. Following the "functional mutations" definition of [5]: oncogene → recurrent mutations; TSG → inactivating mutations; a TSG that also passes the oncogene criterion (the TP53 pattern, for which [5] considers both) → both. "Passes the oncogene criterion" means `f_OG > 0.20` and, when count floors are set, at least `MinOncogeneRecurrentMutations` recurrent mutations, as in the classification itself.

### 2.3 Modeling Assumptions

| ID | Assumption | Consequence if Violated |
|----|------------|--------------------------|
| ASM-01 | The submitted mutations are a representative somatic spectrum of the gene | Skewed sampling inflates/deflates either fraction and can misclassify the gene |
| ASM-02 | Truncating mutations indicate loss of function | Passenger truncations from drift can falsely raise `f_TSG` in oncogenes [2] |
| ASM-03 | Recurrence at a position reflects positive selection | Mutational-process hotspots (not selection) can falsely raise `f_OG` |

### 2.4 Properties and Invariants

| ID | Invariant | Holds because |
|----|-----------|---------------|
| INV-01 | Returned driver mutations ⊆ input mutations | `IdentifyDriverMutations` only filters the input list, never synthesizes entries |
| INV-02 | Oncogene ⟺ `f_OG > 0.20` and `f_TSG ≤ 0.05` (default options) | §2.2 [1][5][6] |
| INV-03 | TumorSuppressor ⟺ (`f_OG > 0.20` and `f_TSG > 0.05`) or (`f_OG ≤ 0.20` and `f_TSG > 0.20`) | §2.2 |
| INV-04 | `0 ≤ ScoreDriverPotential ≤ 1` | It is `max` of two fractions of counts over `N` |
| INV-05 | A recurrent codon requires ≥ 2 missense / in-frame mutations | [4][5] |

## 3. Contract

### 3.1 Inputs and Parameters

| Name | Type | Default | Description | Constraints |
|------|------|---------|-------------|-------------|
| `mutations` | `IEnumerable<GeneMutation>` | required | Coding mutations (gene, 1-based protein position, consequence) | non-null; for `ClassifyGene` should be one gene's mutations |
| `knownHotspots` | `IReadOnlySet<(string,int)>?` | null (→ empty) | Caller-supplied (gene, position) hotspot catalog | null treated as empty |
| `options` | `DriverGeneRuleOptions` | `Default` | Count floors (0/0; preset 10/7) and recurrent-codon minimum (2) | floors ≥ 0, recurrence ≥ 2 |

### 3.2 Output / Return Value

| Field | Type | Description |
|-------|------|-------------|
| `DriverGeneClassification.Role` | `DriverGeneRole` | Oncogene / TumorSuppressor / Ambiguous |
| `DriverGeneClassification.TruncatingFraction` | `double` | `f_TSG` in [0, 1] |
| `DriverGeneClassification.RecurrentMissenseFraction` | `double` | `f_OG` in [0, 1] |
| `ScoreDriverPotential` | `double` | `max(f_TSG, f_OG)` in [0, 1] |
| `IdentifyDriverMutations` | `IReadOnlyList<GeneMutation>` | Score-forming mutations of driver genes, plus non-`Other` mutations at known hotspots, in input order |

### 3.3 Preconditions and Validation

Null `mutations` / `options` (and a null hotspot set in `MatchCancerHotspots`) throw `ArgumentNullException`. `ClassifyGene` / `ScoreDriverPotential` throw `ArgumentException` for mutations of more than one gene. Empty mutation list → `Ambiguous` with both fractions 0. Protein position is 1-based and used only for recurrence/hotspot equality. Gene symbols are matched with ordinal (case-sensitive) comparison.

## 4. Algorithm

### 4.1 High-Level Steps

1. Group mutations by gene.
2. Find recurrent codons; compute `f_OG` and `f_TSG`.
3. Apply the table in §2.2 (plus count floors when configured).
4. Select driver mutations (§2.2) and add non-`Other` mutations at known hotspots.

### 4.2 Decision Rules, Scoring, Reference Tables, or Data Structures

| Constant | Value | Source |
|----------|-------|--------|
| Driver fraction threshold (strict `>`) | 0.20 | Vogelstein 2013 [1] |
| Max inactivating fraction for an oncogene (`≤`) | 0.05 | [5][6] |
| Recurrent-codon min count | 2 | [4][5] |
| Count floors (preset only) | 10 oncogene / 7 TSG | [6][7] |
| Inactivating consequences | Nonsense, Frameshift, SpliceSite, TranslationStartSite | [3][5][6] |

### 4.3 Complexity

| Operation | Time | Space | Notes |
|-----------|------|-------|-------|
| `ClassifyGene` | O(N) | O(P) | N mutations, P distinct missense positions |
| `IdentifyDriverMutations` | O(N) | O(G + H) | G genes, H hotspots; group + hash lookups |

## 5. Implementation Notes

### 5.1 Location and Entry Points

**Implementation location:** [OncologyAnalyzer.DriversArtifactsAnnotation.cs](../../../src/Seqeron/Algorithms/Seqeron.Genomics.Oncology/OncologyAnalyzer.DriversArtifactsAnnotation.cs)

- `OncologyAnalyzer.ClassifyGene(mutations[, options])`: 20/20-rule role + criterion fractions for one gene.
- `OncologyAnalyzer.ScoreDriverPotential(mutations)`: `max(f_TSG, f_OG)` driver-signal score.
- `OncologyAnalyzer.MatchCancerHotspots(mutation, knownHotspots)`: caller-supplied hotspot membership.
- `OncologyAnalyzer.IdentifyDriverMutations(mutations, knownHotspots[, options])`: per-gene classification + hotspot match → driver mutations.

### 5.2 Current Behavior

Recurrence is detected by grouping missense / in-frame mutations per codon. `MatchCancerHotspots` is a position-only set lookup; `IdentifyDriverMutations` additionally ignores `Other` (silent etc.) mutations at hotspot codons. **Search reuse:** there is no substring search here; the repository suffix tree is not applicable.

### 5.3 Conformance to Theory / Spec

**Implemented:** the §2.2 rule, optional count floors, and driver-mutation selection.

**Not implemented:**

- The manual curation Vogelstein et al. applied to genes with few mutations (noted in [6]); not reproducible.
- Gene-specific knowledge such as "only APC truncations in the N-terminal 1600 residues are drivers" [1].
- 20/20+ (random forest on external features such as VEST and conservation scores) [2], MutSigCV, OncodriveFML, CADD/SIFT/PolyPhen: use the external tools. `ScoreDriverPotential` returns `max(f_OG, f_TSG)`, the rule's own evidence strength.
- Curated hotspot catalogs: supply `knownHotspots`.

### 5.4 Deviations and Assumptions

| # | Item | Type | Impact | Status | Notes |
|---|------|------|--------|--------|-------|
| 1 | Strict `>` 0.20 | Source choice | Genes at exactly 20% | accepted | Main text ">20%" [1]; [3][6][7] use `≥` |
| 2 | 5% ceiling, count floors | Secondary sources | Table S2A of [1] could not be opened; values are those reproduced by [5][6][7] | accepted | — |
| 3 | TP53-pattern driver selection | Generalisation | A TSG passing both criteria keeps recurrent mutations too | accepted | [5] states it for TP53 |

## 6. Edge Cases and Limitations

### 6.1 Edge Cases

| Case | Expected Behavior | Rationale |
|------|-------------------|-----------|
| Empty mutation list | Ambiguous, fractions 0 | No evidence to classify |
| Truncating fraction exactly 0.20 | Not a TumorSuppressor | Strict `>` per "more than 20%" [1] |
| TSG score exactly 0.05 with `f_OG > 0.20` | Oncogene | [5][6] |
| Singleton missense in a driver gene | Not a driver mutation | [1][5] |
| Single missense at a position | Not recurrent (`f_OG` unaffected) | Recurrence needs ≥ 2 [4] |
| Null inputs | `ArgumentNullException` | Contract |

### 6.2 Limitations

The 20/20 rule misses lowly recurrent drivers [3] and can be misled by drift-induced truncations in oncogenes [2]; it requires a reasonable number of mutations to be stable. It is a classification heuristic, not a significance test, and does not model copy-number, fusion, or non-coding drivers.

## 7. Examples and Related Material

### 7.1 Worked Example

**API usage example:**

```csharp
using static Seqeron.Genomics.Oncology.OncologyAnalyzer;

// IDH1: ten missense, all at codon 132 → recurrent-missense fraction 1.0 → Oncogene.
var idh1 = Enumerable.Range(0, 10)
    .Select(_ => new GeneMutation("IDH1", 132, MutationConsequence.Missense));
DriverGeneClassification c = ClassifyGene(idh1);
// c.Role == DriverGeneRole.Oncogene; c.RecurrentMissenseFraction == 1.0
```

**Numerical walk-through:** IDH1 with 10 missense at codon 132: position 132 carries 10 ≥ 2 missense, so recurrent-missense count = 10, `f_OG = 10/10 = 1.0 > 0.20` → Oncogene; `f_TSG = 0/10 = 0` [1][4].

### 7.3 Related Tests, Evidence, or Documents

- Tests: [OncologyAnalyzer_IdentifyDriverMutations_Tests.cs](../../../tests/Seqeron/Seqeron.Genomics.Tests/Unit/Oncology/OncologyAnalyzer_IdentifyDriverMutations_Tests.cs) — covers `INV-01`–`INV-05`
- Evidence: [ONCO-DRIVER-001-Evidence.md](../../../docs/Evidence/ONCO-DRIVER-001-Evidence.md)

## 8. References

1. Vogelstein B, Papadopoulos N, Velculescu VE, Zhou S, Diaz LA Jr, Kinzler KW. 2013. Cancer Genome Landscapes. Science 339(6127):1546–1558. https://doi.org/10.1126/science.1235122
2. Tokheim C, Karchin R. 2020. Somatic selection distinguishes oncogenes and tumor suppressor genes. Bioinformatics 36(6):1712–1719. https://doi.org/10.1093/bioinformatics/btz759
3. Schroeder MP, Rubio-Perez C, Tamborero D, Gonzalez-Perez A, Lopez-Bigas N. 2014. OncodriveROLE classifies cancer driver genes in loss of function and activating mode of action. Bioinformatics 30(17):i549–i555. https://doi.org/10.1093/bioinformatics/btu467
4. Miller ML, Reznik E, Gauthier NP, et al. 2017. Identification and analysis of mutational hotspots in oncogenes and tumour suppressors. Oncotarget 8(20):33321–33333. https://doi.org/10.18632/oncotarget.15514
5. Pereira B, et al. 2016. The somatic mutation profiles of 2,433 breast cancers refine their genomic and transcriptomic landscapes. Nat Commun 7:11479. https://doi.org/10.1038/ncomms11479
6. KarchinLab/2020plus, `src/classify/python/vogelstein_classifier.py` and `src/features/python/feature_utils.py`. https://github.com/KarchinLab/2020plus
7. Van den Eynden J, Fierro AC, Verbeke LPC, Marchal K. 2015. SomInaClust. BMC Bioinformatics 16:125. https://doi.org/10.1186/s12859-015-0555-7
