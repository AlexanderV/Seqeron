# Clinical Actionability Assessment (OncoKB Therapeutic Levels of Evidence)

| Field | Value |
|-------|-------|
| Algorithm Group | Oncology |
| Test Unit ID | ONCO-ACTION-001 |
| Related Projects | Seqeron.Genomics.Oncology |
| Implementation Status | Framework |
| Last Reviewed | 2026-12-23 |

## 1. Overview

This algorithm classifies the *therapeutic actionability* of a somatic variant by reducing the variant's
curated biomarker–drug associations to their highest OncoKB therapeutic level of evidence. OncoKB stratifies
treatment implications into an ordered set of levels — sensitivity Levels 1, 2, 3A, 3B, 4 and resistance
Levels R1, R2 — by how strongly an alteration predicts response (or resistance) to a therapy [1][2]. The
operation is a specification-driven ranking: it deterministically selects the maximum level under a fixed
precedence order. It is distinct from AMP/ASCO/CAP variant tiering (ONCO-ANNOT-001), which classifies
clinical significance rather than therapeutic actionability. The OncoKB knowledgebase content itself is
caller-supplied; this library does not embed the curated database. Two entry levels exist: ranking of associations
that already carry the level in the patient's tumor type, and the OncoKB rules that derive that level from curated
evidence rows and an OncoTree tumor type [5].

## 2. Scientific / Formal Basis

### 2.1 Domain Context

Precision oncology matches tumor alterations to targeted therapies. OncoKB (the Precision Oncology Knowledge
Base, Memorial Sloan Kettering) annotates somatic alterations and stratifies their treatment implications
"by the level of evidence that a specific molecular alteration is predictive of drug response on the basis of
US Food and Drug Administration labeling, National Comprehensive Cancer Network guidelines, disease-focused
expert group recommendations, and scientific literature" [1].

### 2.2 Core Model

OncoKB defines seven therapeutic levels (verbatim definitions [2]):

| Level | Category | Definition |
|-------|----------|------------|
| 1 | Standard Care | FDA-recognized biomarker predictive of response to an FDA-approved drug in this indication |
| 2 | Standard Care | Standard care biomarker recommended by the NCCN or other professional guidelines predictive of response to an FDA-approved drug in this indication |
| 3A | Investigational | Compelling clinical evidence supports the biomarker as being predictive of response to a drug in this indication |
| 3B | Investigational | Standard care or investigational biomarker predictive of response to an FDA-approved or investigational drug in another indication |
| 4 | Hypothetical | Compelling biological evidence supports the biomarker as being predictive of response to a drug |
| R1 | Standard Care Resistance | Standard care biomarker predictive of resistance to an FDA-approved drug in this indication |
| R2 | Investigational Resistance | Compelling clinical evidence supports the biomarker as being predictive of resistance to a drug |

The *actionability* of a variant is the maximum level over its associations under the combined precedence
order **R1 > 1 > 2 > 3A > 3B > 4 > R2** [4]. Two single-axis maxima are also defined: highest sensitivity
level uses **1 > 2 > 3A > 3B > 4**, and highest resistance level uses **R1 > R2** [4]. Levels 1, 2, R1 are
"standard care"; Levels 3A, 3B, 4, R2 are investigational/hypothetical [3].

#### Level in the patient's tumor type [5]

1. **Match.** Evidence curated for a main type covers all its subtypes; evidence for a subtype covers its OncoTree
   descendants (a child counts when its main type equals that of its own parent); "All Solid Tumors", "All Liquid
   Tumors" and "All Tumors" cover their groups. Excluded tumor types are removed. A covered tumor keeps the curated level.
2. **Propagation ("in another indication").** Otherwise sensitivity evidence takes its curated propagation level for a
   solid or liquid tumor (3B, 4 or none). The OncoKB default is 1, 2, 3A → 3B from solid to solid, and nothing in all
   other cases. Excluded types and resistance evidence are never propagated.
3. **One level per therapy.** Rows curated for exactly the assessed type, and resistance rows, are preferred; then the
   highest level stays (combined order), and R2 is kept beside it. Level 1–4 evidence for the exact alteration wins
   over R1 evidence for a broader alteration only.
4. **Several rows at 3B** are ranked by curated level, then by the tumor type most frequent among the applicable rows.
5. **Order**: level, then curated priority, then name.
6. **KRAS/NRAS "wildtype"** (the name asked for contains the word, any letter case): therapies only when the tumor belongs to the main type
   Colorectal Cancer; in another or no tumor type none is reported.

Diagnostic (Dx1 > Dx2 > Dx3) and prognostic (Px1 > Px2 > Px3) evidence uses rule 1 only. FDA levels: 1, 2, R1 → FDA
Level 2; 3A, 3B, 4, R2 → FDA Level 3. For a sample, each axis takes the highest level over all variants [4]. The sample also lists
its oncogenic (oncogenic, likely, predicted), germline pathogenic (pathogenic, likely) and resistance variants, one entry
per input row; these labels come from the caller.

### 2.4 Properties and Invariants

| ID | Invariant | Holds because |
|----|-----------|---------------|
| INV-01 | Highest combined level = max of associations under R1 > 1 > 2 > 3A > 3B > 4 > R2 | OncoKB HIGHEST_LEVEL order [4] |
| INV-02 | Highest sensitive level uses 1 > 2 > 3A > 3B > 4, ignoring R1/R2 | OncoKB HIGHEST_SENSITIVE_LEVEL [4] |
| INV-03 | Highest resistance level uses R1 > R2, ignoring sensitivity levels | OncoKB HIGHEST_RESISTANCE_LEVEL [4] |
| INV-04 | Zero leveled associations ⇒ None on all axes (not actionable) | Annotator leaves HIGHEST_LEVEL empty [4]; see 5.4 |
| INV-05 | One assessment per input variant, input order preserved | Implementation contract |
| INV-06 | Associations of equal level keep the input order | Annotator columns keep the order of treatments [4] |
| INV-07 | A resolved level is the curated level (covered tumor) or the propagation level; resistance is never propagated | Rules 1–2 [5] |
| INV-08 | Each therapy is listed once, except at R2 | Rule 3 [5] |

### 2.5 Comparison with Related Methods

| Aspect | OncoKB therapeutic levels (this) | AMP/ASCO/CAP tiers (ONCO-ANNOT-001) |
|--------|----------------------------------|--------------------------------------|
| Axis classified | Therapeutic actionability (drug response/resistance) | Clinical significance (Tier I–IV) |
| Output | Level 1/2/3A/3B/4/R1/R2 or None | Tier I/II/III/IV |
| Source | Chakravarty 2017 [1] | Li 2017 |

## 3. Contract

### 3.1 Inputs and Parameters

| Name | Type | Default | Description | Constraints |
|------|------|---------|-------------|-------------|
| variant | `VariantActionabilityInput` | required | Gene/protein change + caller-supplied leveled drug associations | `Associations` non-null (may be empty) |
| variants | `IEnumerable<VariantActionabilityInput>` | required | Batch of variants for `AssessActionability` | non-null |
| level | `OncoKbLevel` | required | A single level (for `IsStandardCare`) | an undefined value ranks as None |
| evidence | `IEnumerable<CuratedTherapyEvidence>` | required | Curated rows for the alteration (`AssessTumorTypeActionability`) | level ≠ 3B; propagation level 3B, 4 or None |
| tumorType | `OncoTreeTumorType?` | required | Assessed type; `OncoTree.AllTumors` when unknown, null = no tumor-type resolution | from the same `OncoTree` as the rows |

### 3.2 Output / Return Value

| Field | Type | Description |
|-------|------|-------------|
| HighestSensitiveLevel | `OncoKbLevel` | Max sensitivity level (1 > 2 > 3A > 3B > 4) or None |
| HighestResistanceLevel | `OncoKbLevel` | Max resistance level (R1 > R2) or None |
| HighestCombinedLevel | `OncoKbLevel` | Max over both axes (R1 > 1 > 2 > 3A > 3B > 4 > R2) or None |
| IsActionable | `bool` | True iff HighestCombinedLevel ≠ None |

### 3.3 Preconditions and Validation

`AssessActionability(null)` and `ClassifyActionabilityLevel`/`GetTherapyRecommendations` on a variant whose
`Associations` is null throw `ArgumentNullException`. `VariantActionabilityInput` rejects a null
`associations` list at construction. An empty association list is valid and yields `None`/`NotActionable`.
The classifier is case- and content-agnostic about drug names; it ranks only the supplied `OncoKbLevel`
values.

## 4. Algorithm

### 4.1 High-Level Steps

1. For each variant, scan its caller-supplied associations.
2. Track the maximum level under the combined order (for `HighestCombinedLevel`).
3. Track the maximum among sensitivity levels and among resistance levels separately.
4. A variant with no leveled association yields `None` on every axis (not actionable).

### 4.2 Decision Rules, Scoring, Reference Tables, or Data Structures

The combined precedence order **R1 > 1 > 2 > 3A > 3B > 4 > R2** [4] is encoded directly in the integer order
of the `OncoKbLevel` enum (None lowest … R1 highest), so `CompareLevels` is an integer comparison of enum
values. Sensitivity-set {1,2,3A,3B,4} and resistance-set {R1,R2} are the membership filters for the
single-axis maxima [4]; standard-care set {1,2,R1} is from the SOP grouping [3].

#### Matching an alteration to curated alterations [5]

1. **Own entry**: by name, display name or abbreviation; a deletion, missense change or frameshift also in another notation; a fusion also with swapped partners. A related consequence is required. If the entry is curated as not oncogenic, nothing else applies.
2. **Missense**: substitutions the replacement consists of, alternative alleles, overlapping ranges, the residue (V600). **Other consequences**: entries with the same consequence that share a residue, by overlap, then length.
3. **Groups**: Fusions (else Truncating Mutations), Deletion (else Truncating Mutations), ranges of any variant; for a truncating variant in an oncogene no range of another consequence.
4. **Effect**: curated; else likely oncogenic from an oncogenic alternative allele; else the highest effect of the other relevant entries; else likely oncogenic on a hotspot. An uncurated hotspot variant is at most likely oncogenic.
5. **Categories**: Oncogenic Mutations if the effect is oncogenic (not for Amplification), Pathogenic Variants, the function categories, Variants of Unknown Significance. Entries whose clause excludes the alteration are removed.
6. **Effect on the protein function** (`FunctionEffect`), over the relevant entries that are not only of unknown significance:
   - the curated effect, unless it is unknown;
   - else the alternative alleles, when all their known effects have the same "likely" form: likely gain, loss or switch of function. Neutral and inconclusive effects are not taken over, and a residue (V600) takes nothing from its alleles;
   - else the first other relevant entry with a conclusive effect (neutral counts as conclusive), unchanged; when there is none, the last of these entries decides between inconclusive and unknown.
   - A hotspot alone leaves the effect unknown. A germline alteration has only its own curated effect.
7. **Therapy evidence** uses the list without alternative alleles: evidence for V600K does not apply to V600E.

### 4.3 Complexity

| Operation | Time | Space | Notes |
|-----------|------|-------|-------|
| `ClassifyActionabilityLevel` | O(k) | O(1) | k = associations on the variant |
| `AssessActionability` | O(n·k) | O(n) | n variants; matches Registry "O(n × k)" |
| `GetTherapyRecommendations` | O(k log k) | O(k) | stable sort by level |
| `MatchAlteration` | O(c log c + m²) | O(c) | c = curated alterations of the gene, m = relevant ones |
| `AssessTumorTypeActionability` | O(r·T + r log r) | O(r + T) | r = evidence rows, T = tumor types |

## 5. Implementation Notes

### 5.1 Location and Entry Points

**Implementation location:** [OncologyAnalyzer.ClinicalMisc.cs](../../../src/Seqeron/Algorithms/Seqeron.Genomics.Oncology/OncologyAnalyzer.ClinicalMisc.cs), [OncologyAnalyzer.Actionability.cs](../../../src/Seqeron/Algorithms/Seqeron.Genomics.Oncology/OncologyAnalyzer.Actionability.cs), [OncoTree.cs](../../../src/Seqeron/Algorithms/Seqeron.Genomics.Oncology/OncoTree.cs)

- `OncologyAnalyzer.AssessActionability(...)`: batch per-variant assessment (combined/sensitive/resistance).
- `OncologyAnalyzer.ClassifyActionabilityLevel(...)`: single-variant highest combined level.
- `OncologyAnalyzer.GetTherapyRecommendations(...)`: associations ordered most-actionable first.
- `OncologyAnalyzer.CompareLevels(...)`: combined-order comparator.
- `OncologyAnalyzer.IsStandardCare(...)`: standard-care grouping predicate.
- `OncologyAnalyzer.AssessTumorTypeActionability(...)`: levels in one tumor type from curated rows (rules 1–5).
- `OncologyAnalyzer.GetDefaultPropagationLevel(...)`, `ToFdaEvidenceLevel(...)`: single rules of §2.2.
- `OncologyAnalyzer.AssessDiagnosticImplications(...)`, `AssessPrognosticImplications(...)`: Dx / Px axes.
- `OncologyAnalyzer.AssessSampleActionability(...)`: all variants of a sample, with the lists of oncogenic, germline pathogenic and resistance variants.
- `OncologyAnalyzer.GetStructuralVariantName(...)`: "A-B fusion" or "A intragenic deletion" for these lists [4].
- `OncologyAnalyzer.ParseProteinAlteration(...)`, `NormalizeFusionName(...)`, `GetExcludedAlterations(...)`: alteration names ([OncologyAnalyzer.ProteinAlterations.cs](../../../src/Seqeron/Algorithms/Seqeron.Genomics.Oncology/OncologyAnalyzer.ProteinAlterations.cs)).
- `OncologyAnalyzer.MatchAlteration(...)`: the curated alterations that apply, with the inferred effect; `FindCategoryMembers(...)`, `SelectEvidence(...)` ([OncologyAnalyzer.AlterationRelevance.cs](../../../src/Seqeron/Algorithms/Seqeron.Genomics.Oncology/OncologyAnalyzer.AlterationRelevance.cs)).
- `OncologyAnalyzer.IsCancerHotspot(...)` ([OncologyAnalyzer.AlterationMatching.cs](../../../src/Seqeron/Algorithms/Seqeron.Genomics.Oncology/OncologyAnalyzer.AlterationMatching.cs)).
- `OncoTree.Parse(...)`: loads a published OncoTree version (CC BY 4.0, not embedded).

### 5.2 Current Behavior

The ranking is a single linear scan per variant. No substring/pattern search is involved, so the repository
suffix tree is **not** applicable (it is for sequence occurrence search, not enum ranking). The knowledgebase
is caller-supplied; the library performs no database lookup.

### 5.3 Conformance to Theory / Spec

**Implemented (verbatim from the cited theory/spec):**

- All seven levels (1, 2, 3A, 3B, 4, R1, R2) with verbatim definitions from OncoKB Levels V2 [2].
- Combined order R1 > 1 > 2 > 3A > 3B > 4 > R2; sensitive order 1 > 2 > 3A > 3B > 4; resistance order R1 > R2 [4].
- Standard-care grouping {1, 2, R1} [3].

**Intentionally simplified:**

- (none)

**Not implemented:**

- Validation of a protein change against the transcript, and all texts (summaries, descriptions of a mutation effect, the KRAS/NRAS "wildtype" texts) [5]; **users should rely on:** oncokb.org.
- Reading HGVS genomic or coding changes for the match; **users should rely on:** a protein change from variant annotation.
- The curated OncoKB content itself (biomarker→level lookup); **users should rely on:** caller-supplied associations (framework boundary).

### 5.4 Deviations and Assumptions

| # | Item | Type | Impact | Status | Notes |
|---|------|------|--------|--------|-------|
| 1 | No-association ⇒ `None` (NotActionable) | Assumption | Behavior for a variant with no leveled drug match | accepted | Matches annotator empty HIGHEST_LEVEL [4]; name is ours (A1). |
| 2 | Caller-supplied knowledgebase | Assumption | Library ranks levels, does not curate | accepted | Framework boundary (A2). |
| 3 | Sensitivity rows beside R2 where OncoKB takes one row in hash order | Deviation | All rows of the highest level are kept; only the reported source row can differ | accepted | The reference is not deterministic there. |
| 4 | A therapy with an R2 row and sensitivity rows curated for a broader or another tumor type is reported at R2 only | Reference behaviour | The sensitivity level disappears | accepted | Follows `keepHighestLevelForSameTreatments`; its comment only speaks of keeping resistance evidence. |
| 5 | KIT inhibitors listed before other KIT therapies of the same level | Convention | Order only | accepted | The reference comparator leaves combinations unordered. |
| 6 | Order of residue entries and function categories; which entry a deletion in another notation matches | Deviation | Order; the matched entry only when several deletions qualify | accepted | The reference takes them in hash order. Here: curated order; same range, then largest overlap. |
| 7 | Evidence for Oncogenic Mutations added by the hotspot rule is resolved with the other rows | Deviation | A therapy present in both is listed once | accepted | The reference resolves the two groups separately. |
| 8 | All alternative alleles curated as "unknown" function | Deviation | The alleles say nothing; the other entries decide | accepted | The reference fails with a null reference there. |
| 9 | The last non-conclusive entry decides between inconclusive and unknown function | Reference behaviour | {inconclusive, unknown} gives unknown, the other order inconclusive | accepted | Follows the loop of `getMutationEffect`. |
| 10 | A name without reference residue ("600E") ends at its start | Deviation | End 600 instead of 599 | accepted | The reference computes start + 0 − 1. |

## 6. Edge Cases and Limitations

### 6.1 Edge Cases

| Case | Expected Behavior | Rationale |
|------|-------------------|-----------|
| No leveled associations | `None` on all axes; `IsActionable=false` | INV-04 [4] |
| Both sensitive and resistance associations | each axis reported; combined = max | separate axes [3][4] |
| {1, R1} | combined = R1 (R1 > 1) | combined order [4] |
| Null `variants` / null `Associations` | `ArgumentNullException` | validation contract |

### 6.2 Limitations

Does not curate biomarkers: `MatchAlteration` needs the curated alterations, effects and hotspots of the gene from the caller. `AssessActionability`,
`ClassifyActionabilityLevel` and `GetTherapyRecommendations` rank the levels as supplied; pass curated rows of other
tumor types through `AssessTumorTypeActionability` first. Conflicting curated data is out of scope; per
the SOP, Levels 1/2/R1 are fixed by guideline inclusion [3].

## 7. Examples and Related Material

### 7.1 Worked Example

**API usage example:**

```csharp
var variant = new OncologyAnalyzer.VariantActionabilityInput(
    "BRAF", "p.V600E",
    new[]
    {
        new OncologyAnalyzer.TherapyAssociation("Dabrafenib", OncologyAnalyzer.OncoKbLevel.Level1),
        new OncologyAnalyzer.TherapyAssociation("OtherDrug",  OncologyAnalyzer.OncoKbLevel.Level3A),
    });

var level = OncologyAnalyzer.ClassifyActionabilityLevel(variant); // Level1 (1 > 3A)
```

**Level in a tumor type:**

```csharp
var tree = OncoTree.Parse(File.ReadAllText("oncotree_2025_10_03.json"));
var rows = new[]
{
    new OncologyAnalyzer.CuratedTherapyEvidence(
        OncologyAnalyzer.OncoKbLevel.Level1, new[] { tree.FindMainType("Non-Small Cell Lung Cancer")! },
        new OncologyAnalyzer.CuratedTherapy("DrugA")),
};
OncologyAnalyzer.AssessTumorTypeActionability("GENE", "V600E", rows, tree.FindByName("LUAD")); // Level 1
OncologyAnalyzer.AssessTumorTypeActionability("GENE", "V600E", rows, tree.FindByName("SKCM")); // Level 3B
OncologyAnalyzer.AssessTumorTypeActionability("GENE", "V600E", rows, tree.FindByName("CML"));  // none (liquid)
```

### 7.3 Related Tests, Evidence, or Documents

- Tests: [OncologyAnalyzer_AssessActionability_Tests.cs](../../../tests/Seqeron/Seqeron.Genomics.Tests/Unit/Oncology/OncologyAnalyzer_AssessActionability_Tests.cs) — covers `INV-01`..`INV-06`
- Tests: [OncologyAnalyzer_TumorTypeActionability_Tests.cs](../../../tests/Seqeron/Seqeron.Genomics.Tests/Unit/Oncology/OncologyAnalyzer_TumorTypeActionability_Tests.cs) — covers `INV-07`, `INV-08`
- Tests: [OncologyAnalyzer_ProteinAlterations_Tests.cs](../../../tests/Seqeron/Seqeron.Genomics.Tests/Unit/Oncology/OncologyAnalyzer_ProteinAlterations_Tests.cs), [OncologyAnalyzer_AlterationMatching_Tests.cs](../../../tests/Seqeron/Seqeron.Genomics.Tests/Unit/Oncology/OncologyAnalyzer_AlterationMatching_Tests.cs) — names and matching
- Evidence: [ONCO-ACTION-001-Evidence.md](../../../docs/Evidence/ONCO-ACTION-001-Evidence.md)
- Related algorithms: [Cancer_Variant_Annotation](Cancer_Variant_Annotation.md)

## 8. References

1. Chakravarty D, Gao J, Phillips SM, et al. 2017. OncoKB: A Precision Oncology Knowledge Base. JCO Precision Oncology 2017:1-16. https://doi.org/10.1200/PO.17.00011
2. OncoKB. Therapeutic Levels of Evidence (V2). Memorial Sloan Kettering Cancer Center. https://www.oncokb.org/content/files/levelOfEvidence/V2/LevelsOfEvidence.pdf
3. OncoKB. Curation Standard Operating Procedure v3. https://sop.oncokb.org/static/sop/OncoKB_Curation_Standard_Operating_Procedure_v3.pdf
4. oncokb-annotator. README — annotation columns HIGHEST_LEVEL / HIGHEST_SENSITIVE_LEVEL / HIGHEST_RESISTANCE_LEVEL. GitHub. https://github.com/oncokb/oncokb-annotator
5. OncoKB server source (AGPL-3.0; rules restated, no code copied), commit d9ef66396efef913d5ab4028444caa6d86d73a28: LevelUtils, EvidenceUtils, IndicatorUtils, TumorTypeUtils, FdaAlterationUtils, ProteinChangeParser, AlterationUtils, AlterationBoImpl, HotspotUtils, TagEvidenceMatcher. GitHub. https://github.com/oncokb/oncokb
6. Kundra R, Zhang H, Sheridan R, et al. 2021. OncoTree: A Cancer Classification System for Precision Oncology. JCO Clinical Cancer Informatics 5:221-230. Data: https://github.com/cBioPortal/oncotree (CC BY 4.0)
