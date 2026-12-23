# Evidence Artifact: ONCO-ACTION-001

**Test Unit ID:** ONCO-ACTION-001
**Algorithm:** Clinical Actionability Assessment (OncoKB Therapeutic Levels of Evidence)
**Date Collected:** 2026-06-15

---

## Online Sources

### OncoKB: A Precision Oncology Knowledge Base (Chakravarty et al. 2017)

**URL:** https://ascopubs.org/doi/10.1200/PO.17.00011
**Accessed:** 2026-06-15
**Authority rank:** 1 (peer-reviewed paper, JCO Precision Oncology)
**Retrieved how:** WebSearch query "Chakravarty OncoKB Precision Oncology Knowledge Base levels of evidence JCO Precision Oncology 2017" returned the article landing page; direct WebFetch of the DOI URL returned HTTP 403 (publisher paywall), so the level-of-evidence text was obtained from the official OncoKB Levels-of-Evidence PDF and the OncoKB SOP v3 PDF (below), which restate the same Chakravarty 2017 system.

**Key Extracted Points:**

1. **System purpose:** OncoKB "annotates the biologic and oncogenic effects and prognostic and predictive significance of somatic molecular alterations. Potential treatment implications are stratified by the level of evidence that a specific molecular alteration is predictive of drug response on the basis of US Food and Drug Administration labeling, National Comprehensive Cancer Network guidelines, disease-focused expert group recommendations, and scientific literature." (search-result abstract of PO.17.00011).
2. **Levels are an ordered evidence hierarchy:** treatment implications are stratified by an ordered level of evidence (this is the actionability axis ONCO-ACTION-001 classifies).

### OncoKB Therapeutic Levels of Evidence (official PDF, V2)

**URL:** https://www.oncokb.org/content/files/levelOfEvidence/V2/LevelsOfEvidence.pdf
**Accessed:** 2026-06-15
**Authority rank:** 3 (canonical project documentation / official knowledgebase)
**Retrieved how:** WebSearch query "OncoKB levels of evidence Level 1 Level 2 Level 3A 3B Level 4 R1 R2 definitions therapeutic actionable" surfaced this PDF; downloaded via `curl` (WebFetch saved the 3.8 MB binary locally) and text extracted with `pypdf`.

**Key Extracted Points (verbatim level definitions extracted from the PDF text):**

1. **Level 1 (Standard Care):** "FDA-recognized biomarker predictive of response to an FDA-approved drug in this indication".
2. **Level 2 (Standard Care):** "Standard care biomarker recommended by the NCCN or other professional guidelines predictive of response to an FDA-approved drug in this indication".
3. **Level 3A (Investigational):** "Compelling clinical evidence supports the biomarker as being predictive of response to a drug in this indication".
4. **Level 3B (Investigational):** "Standard care or investigational biomarker predictive of response to an FDA-approved or investigational drug in another indication".
5. **Level 4 (Hypothetical):** "Compelling biological evidence supports the biomarker as being predictive of response to a drug".
6. **Level R1 (Standard Care Resistance):** "Standard care biomarker predictive of resistance to an FDA-approved drug in this indication".
7. **Level R2 (Investigational Resistance):** "Compelling clinical evidence supports the biomarker as being predictive of resistance to a drug".

### OncoKB Curation Standard Operating Procedure v3 (official SOP PDF)

**URL:** https://sop.oncokb.org/static/sop/OncoKB_Curation_Standard_Operating_Procedure_v3.pdf
**Accessed:** 2026-06-15
**Authority rank:** 3 (canonical project documentation)
**Retrieved how:** WebSearch (same query as above) surfaced the SOP; downloaded via `curl` (17 MB) and text extracted with `pypdf`; the relevant passages were located by substring search.

**Key Extracted Points (closely paraphrased from extracted SOP text):**

1. **Highest-vs-investigational grouping:** "The highest levels of evidence, Levels 1 and 2, refer to the standard implications for sensitivity to an FDA-approved drug. Additionally, Level R1 refers to the standard implications for resistance to an FDA-approved drug. Levels 3A, 3B and 4 refer to the investigational implications for sensitivity to either an FDA-approved or investigational drug (in the off-label setting, Level 3B) or an investigational drug (Levels 3A and 4). Level R2 includes investigational implications for resistance to either an FDA-approved or investigational drug."
2. **Provenance / consistency:** the level system "was developed to rank the therapeutic implications associated with an alteration found in a patient tumor sample by the relative weight of the evidence (Chakravarty et al., 2017), and are consistent with the Joint Consensus Recommendation by AMP, ASCO and CAP (Li et al., 2017)".
3. **3A above 3B:** "this system was refined to deprioritize the significance of standard care biomarkers when present in indications outside of the FDA-approved/NCCN listed indication" — i.e. Level 3A (compelling clinical evidence in-indication) ranks above Level 3B (standard care in another indication).

### oncokb-annotator (reference implementation, GitHub)

**URL:** https://raw.githubusercontent.com/oncokb/oncokb-annotator/master/README.md
**Accessed:** 2026-06-15
**Authority rank:** 3 (reference implementation maintained by OncoKB)
**Retrieved how:** WebSearch surfaced the repo; `curl` of the raw README and `grep -nE "LEVEL_R1|LEVEL_1|..."` extracted the column-definition rows.

**Key Extracted Points (verbatim from README annotation-column table):**

1. **HIGHEST_LEVEL order:** "Order: LEVEL_R1 > LEVEL_1 > LEVEL_2 > LEVEL_3A > LEVEL_3B > LEVEL_4 > LEVEL_R2".
2. **HIGHEST_SENSITIVE_LEVEL order:** "Order: LEVEL_1 > LEVEL_2 > LEVEL_3A > LEVEL_3B > LEVEL_4".
3. **HIGHEST_RESISTANCE_LEVEL order:** "Order: LEVEL_R1 > LEVEL_R2".
4. **Highest-level definition:** HIGHEST_LEVEL is "The highest level of evidence for therapeutic implications." — i.e. for a variant with several leveled drug associations, the actionable level is the maximum under the order above.

### OncoKB server source and OncoTree (added 2026-12-23)

**URL:** https://github.com/oncokb/oncokb (commit d9ef66396efef913d5ab4028444caa6d86d73a28, AGPL-3.0); https://github.com/cBioPortal/oncotree (commit 5d84ef0fd1dc8388f8bccb4f00baa5047f61d56a, data CC BY 4.0)
**Accessed:** 2026-12-23
**Authority rank:** 3 (reference implementation maintained by OncoKB)
**Retrieved how:** shallow `git clone`; sources read, not built or run. No OncoKB code is copied into this repository. oncokb.org and sop.oncokb.org were not reachable on this date.

**Key Extracted Points:**

1. **Order** (`LevelUtils.PUBLIC_LEVELS`, `compareLevel`, `LevelUtilsTest`): R1 > 1 > 2 > 3A > 3B > 4 > R2; a value outside the list ranks last.
2. **Tumor-type match** (`TumorTypeUtils`): evidence covers its tumor types and their descendants, minus the excluded types.
3. **Propagation** (`EvidenceUtils.filterEvidence`, `getPropagationLevel`, `LevelUtils.getDefaultPropagationLevelByTumorForm`): allowed 3B, 4, none; default 1/2/3A → 3B solid to solid only; not for excluded types; resistance evidence is fetched by tumor type and so never propagated.
4. **Same therapy** (`keepHighestLevelForSameTreatments`, `getOnlyHighestLevelEvidences`): exact tumor type and resistance rows first, then the highest level, R2 beside it (`INFO_LEVELS`); sensitivity for the exact alteration beats R1 for a broader one; 3B ties by curated level, then most frequent tumor type.
5. **FDA** (`FdaAlterationUtils.convertToFdaLevel`): 1, 2, R1 → Fda2; 3A, 3B, 4, R2 → Fda3.
6. **Dx / Px definitions** (`LevelOfEvidence`): quoted in the XML documentation of the enums.
7. **Sample** (`oncokb-annotator` `process_clinical_data`): highest level per axis over all variants; therapy counts over distinct variants, other counts over rows. SOMATIC_ONCOGENIC, GERMLINE_PATHOGENIC and RESISTANCE_MUTATIONS hold one entry per row, without merging; a structural variant is named by its FUSION column, else "A-B fusion" / "A intragenic deletion". Checked by running the unmodified function (commit 77521cd2) with `tools/review/oracles/B25/action_annotator_sample_oracle.py`.
8. **Alteration names** (`ProteinChangeParser`, `annotateAlteration`): a name is tried as delins/ins/del, splice, range (mis, trunc, mut, dup, fs), frameshift, residue event, extension, silent, substitution, in this order; anything else has no position and consequence "NA". A supplied consequence wins unless it is "any", "protein_altering_variant", or missense for a residue without a variant.
9. **Matching to curated alterations** (`AlterationBoImpl.findRelevantAlterationsSub`, `IndicatorUtils`): rules in §4.2 of the algorithm document. `FindRelevantAlterationsTest` needs the licensed database, so its 67 distinct rows are run on catalogues rebuilt from the names in the rows; the oncogenic effects are those the rows state or imply.
10. **Mutation effect** (`IndicatorUtils.getMutationEffect`, `MainUtils.getMutationEffectFromAlternativeAlleles`, `setToAlternativeAlleleMutationEffect`, `HotspotUtils.getMutationEffect`): own effect; else the common "likely" form of the alleles (`MainUtilsTest`: neutral, likely neutral, inconclusive → nothing; gain, likely gain → likely gain); else the first conclusive relevant entry. The hotspot fallback sets "Unknown" and only adds a text. Germline (`processQueryGermline`): the curated effect only.
11. **KRAS/NRAS wildtype** (`IndicatorUtils.processQuerySomatic`): treatments and both highest levels are removed unless the upward tumor types contain the main type Colorectal Cancer. The reference leaves its separate FDA-level field set; here the FDA level belongs to a therapy and goes with it. No published test.

---

## Documented Corner Cases and Failure Modes

### From oncokb-annotator README

1. **No leveled association (VUS-like):** the annotator HIGHEST_LEVEL columns are populated only for variants that carry a therapeutic implication; a variant with no leveled drug association has no highest level (empty). For ONCO-ACTION-001 this maps to "not actionable" (no level assigned).

### From OncoKB SOP v3

1. **Resistance is not the same axis as sensitivity:** R1/R2 (resistance) and the sensitivity levels are separate implication types; the combined HIGHEST_LEVEL order interleaves them (R1 above 1; R2 below 4) but a separate HIGHEST_SENSITIVE_LEVEL / HIGHEST_RESISTANCE_LEVEL is reported. This means a variant can have both a sensitive and a resistance level.
2. **Conflicting data within Level 1/2/R1:** the SOP notes these are "categorized by their inclusion in either the FDA or NCCN guidelines, and therefore conflicting data is not relevant" — i.e. the level is fixed by guideline inclusion, not by literature vote.

---

## Test Datasets

### Dataset: OncoKB level-ordering examples (oncokb-annotator README)

**Source:** oncokb-annotator README, HIGHEST_LEVEL / HIGHEST_SENSITIVE_LEVEL / HIGHEST_RESISTANCE_LEVEL column definitions.

| Parameter | Value |
|-----------|-------|
| Combined order (highest→lowest) | R1 > 1 > 2 > 3A > 3B > 4 > R2 |
| Sensitive order (highest→lowest) | 1 > 2 > 3A > 3B > 4 |
| Resistance order (highest→lowest) | R1 > R2 |
| Variant with {2, 3A} sensitive associations → highest sensitive | Level 2 |
| Variant with {3A, 3B, 4} sensitive associations → highest sensitive | Level 3A |
| Variant with {1, R1} associations → highest combined | R1 (R1 > 1) |
| Variant with {1} only → highest combined / highest sensitive | Level 1 |
| Variant with {4, R2} → highest combined | Level 4 (4 > R2) |
| Variant with no associations → highest | none (not actionable) |

### Dataset: Level definitions (OncoKB Levels-of-Evidence PDF)

**Source:** OncoKB Therapeutic Levels of Evidence PDF (V2).

| Parameter | Value |
|-----------|-------|
| Level 1 category | Standard Care (sensitivity), FDA-recognized, in-indication |
| Level 2 category | Standard Care (sensitivity), NCCN/guideline, in-indication |
| Level 3A category | Investigational (sensitivity), compelling clinical evidence, in-indication |
| Level 3B category | Investigational (sensitivity), standard/investigational in another indication |
| Level 4 category | Hypothetical (sensitivity), compelling biological evidence |
| Level R1 category | Standard Care Resistance, FDA-approved drug, in-indication |
| Level R2 category | Investigational Resistance, compelling clinical evidence |

### Dataset: published OncoKB unit tests

**Source:** oncokb/oncokb `core/src/test` at the commit above; expected values copied into `OncologyAnalyzer_TumorTypeActionability_Tests`.

| Test | Expected |
|------|----------|
| EvidenceUtilsTest, same drug {1, R1}, {2, R1} | R1 row only |
| EvidenceUtilsTest, same drug {2, R2}, {4, R2} | both rows |
| EvidenceUtilsTest, 3A in another type, 4 in the queried type | Level 4 row |
| IndicatorUtilsTest, KRAS Q61K, Colorectal Cancer | sensitive 3B, resistance R1 |
| TumorTypeUtilsTest, upward and evidence-relevant types | lists for LIPO, DDLS, NSCLC, SCLC, CML BCR-ABL1+, MEL, Melanoma |
| TumorTypeUtilsTest, size of All / All Liquid / All Solid Tumors | 1020 / 252 / 769 |

One-off checks on 2026-12-23, not stored: the three sizes were reproduced exactly from `oncotree_2025_10_03.json`; 20 000
random cases (22 tumor types, 6 main types and 3 groups; 1–7 rows) gave the same therapies and levels as an independent Python
transcription of the reference methods (0 differences).

### Dataset: mutation effect, all combinations

**Source:** `tools/review/oracles/B25/action_mutation_effect_oracle.py`, an independent transcription of the reference rules (declared oracle: the original Java was not run). Input: `tools/review/oracles/B25/mutation_effect`.

BRAF V600E and V600, each with five curated entries (itself, V600G, V600K, two ranges) in 13 states (absent, not curated, unknown
significance, ten effects): 2 × 371 293 cases, 0 differences; in 4 732 of them the reference fails (all alleles "unknown") and nothing is compared.

---

## Assumptions

1. **ASSUMPTION: VUS / no-association → NotActionable** — The OncoKB sources define levels only for variants that carry a therapeutic implication; they do not define a named level for a variant with zero leveled drug associations. We model this as a distinct `NotActionable` outcome (no level). Justification: the annotator leaves HIGHEST_LEVEL empty for such variants, so "no level" is the documented observable behavior, but the explicit name `NotActionable` is ours.
2. **ASSUMPTION: caller supplies the knowledgebase** — Per the unit scope, drug–gene–level associations are caller-supplied evidence inputs; the library does not embed or reproduce the OncoKB curated database (3,000+ alterations across 418 genes). The classifier ranks caller-supplied levels; it does not look up biomarkers. This is a framework boundary, not an algorithm parameter.

---

## Recommendations for Test Coverage

1. **MUST Test:** Each of Levels 1, 2, 3A, 3B, 4, R1, R2 is parsed/recognized and ranks in the exact order R1 > 1 > 2 > 3A > 3B > 4 > R2 — Evidence: oncokb-annotator README HIGHEST_LEVEL order.
2. **MUST Test:** Highest *sensitive* level of {1,2,3A,3B,4} subsets equals the max under 1 > 2 > 3A > 3B > 4 (e.g. {2,3A}→2; {3A,3B,4}→3A) — Evidence: README HIGHEST_SENSITIVE_LEVEL order.
3. **MUST Test:** Highest *resistance* level of {R1,R2} equals R1 — Evidence: README HIGHEST_RESISTANCE_LEVEL order.
4. **MUST Test:** A variant with both sensitive and resistance associations reports the correct max on each axis and the correct combined max (e.g. {1, R1}→combined R1, sensitive 1, resistance R1) — Evidence: README orders + SOP separate-axis statement.
5. **MUST Test:** A variant with no associations is NotActionable (no level) — Evidence: ASSUMPTION (annotator empty HIGHEST_LEVEL).
6. **SHOULD Test:** Null inputs throw `ArgumentNullException`; the per-variant outputs preserve input order — Rationale: library convention (mirrors `AnnotateCancerVariants`).
7. **COULD Test:** Standard-care vs investigational grouping (1,2,R1 standard; 3A,3B,4,R2 investigational) — Rationale: SOP grouping statement.

---

## References

1. Chakravarty D, Gao J, Phillips SM, et al. (2017). OncoKB: A Precision Oncology Knowledge Base. JCO Precision Oncology 2017:1-16. https://doi.org/10.1200/PO.17.00011
2. OncoKB. Therapeutic Levels of Evidence (V2). Memorial Sloan Kettering Cancer Center. https://www.oncokb.org/content/files/levelOfEvidence/V2/LevelsOfEvidence.pdf (accessed 2026-06-15)
3. OncoKB. Curation Standard Operating Procedure v3. https://sop.oncokb.org/static/sop/OncoKB_Curation_Standard_Operating_Procedure_v3.pdf (accessed 2026-06-15)
4. oncokb-annotator. README (annotation columns: HIGHEST_LEVEL / HIGHEST_SENSITIVE_LEVEL / HIGHEST_RESISTANCE_LEVEL). GitHub. https://github.com/oncokb/oncokb-annotator (accessed 2026-06-15)

---

## Change History

- **2026-06-15**: Initial documentation.
- **2026-12-23**: OncoKB server rules (tumor type, propagation, same therapy), Dx/Px, FDA, sample level, OncoTree.
- **2026-12-23** (audit A10): sample variant lists and structural-variant names.
- **2026-12-23** (audit A11): alteration names, matching to curated alterations.
- **2026-12-23** (audit R2-B1, R2-B2): inferred mutation effect, KRAS/NRAS wildtype.
