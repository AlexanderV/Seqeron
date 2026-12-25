# seqeron-mirna — tool map (40 MiRNA tools)

Server: **annotation**. One backing class: `MiRnaAnalyzer.*`.
This skill is **not** in `domain-map.json`, so it has **no** generated `_generated/tools.md` —
**this curated map is the index.** Verify schemas in `docs/mcp/tools/annotation/<tool>.md`.

> Coordinates: site/target positions are **0-based inclusive** into the mRNA. The seed is
> **positions 2–8** (0-based `Substring(1,7)`, so `seedStart=1`, `seedEnd=7`). Free energies are
> **kcal/mol at 37 °C**, Turner 2004 nearest-neighbour. Inputs are case-insensitive; DNA `T` is
> treated as RNA `U`. Always confirm exact I/O in the tool doc.

## miRNA record / seed

| Tool | Method ID | Purpose | Doc |
|---|---|---|---|
| `create_mirna` | `MiRnaAnalyzer.CreateMiRna` | Build a `MiRna` record: upper-case + T→U normalise, extract seed 2–8 (`seedStart=1`, `seedEnd=7`). | `create_mirna.md` |
| `mirna_seed_sequence` | `MiRnaAnalyzer.GetSeedSequence` | Seed only (positions 2–8, upper-cased). Requires ≥ 8 nt; `""` if shorter. | `mirna_seed_sequence.md` |
| `rna_reverse_complement` | `MiRnaAnalyzer.GetReverseComplement` | RNA reverse complement (A↔U, G↔C; T→A; IUPAC codes complemented R↔Y, K↔M, B↔V, D↔H; S, W, N unchanged; other characters pass through). Derives a seed's target pattern (`GAGGUAG`→`CUACCUC`). | `rna_reverse_complement.md` |

## Target-site prediction (⚠ MIRNA-TARGET-001)

| Tool | Method ID | Purpose | Doc |
|---|---|---|---|
| `find_mirna_target_sites` | `MiRnaAnalyzer.FindTargetSites` | Scan mRNA (T→U internal) for canonical sites keyed on seed RC; classify Bartel/TargetScan hierarchy (8mer / 7mer-m8 / 7mer-A1 / 6mer / offset-6mer), score ≥ `minScore` (default 0). `score = max(0, -ContextScore)` of the TargetScan 5.0 / Grimson 2007 model (site type + 3' pairing + AU + position); ⚠ **not** context++. | `find_mirna_target_sites.md` |
| `analyze_target_context` | `MiRnaAnalyzer.AnalyzeTargetContext` | AU content of a flanking window + near-start/near-end flags → `contextScore` = UTR-context part (local AU + position) of the Grimson 2007 / TargetScan 5.0 score, log2 units, negative = repression (optional C# `siteType`). ⚠ not the full score, not context++. | `analyze_target_context.md` |
| `site_accessibility` | `MiRnaAnalyzer.CalculateSiteAccessibility` | Probability that the whole site is unpaired: windowed RNAplfold (`-W 80 -L 40 -u` = site length, Turner-2004 McCaskill; sites > 80 nt fall back to the whole-sequence partition function) → `accessibility∈[0,1]`. Higher = more open/targetable. (Not itself guarded.) | `site_accessibility.md` |
| `align_mirna_to_target` | `MiRnaAnalyzer.AlignMiRnaToTarget` | Antiparallel ungapped duplex: miRNA `i` vs `target[len−1−i]`; per-position `|` WC / `:` G-U / ` ` mismatch; `matches`, `guWobbles`, Turner `freeEnergy`. (Not guarded.) | `align_mirna_to_target.md` |

## Seed families / similarity / variants (not guarded)

| Tool | Method ID | Purpose | Doc |
|---|---|---|---|
| `group_by_seed_family` | `MiRnaAnalyzer.GroupBySeedFamily` | Partition miRNAs into families by **exact** seed equality → `families[{seedFamily,members}]`. | `group_by_seed_family.md` |
| `compare_seed_regions` | `MiRnaAnalyzer.CompareSeedRegions` | Position-wise seed compare → `matches`, `mismatches` (Hamming + length diff), `isSameFamily` (seeds identical). | `compare_seed_regions.md` |
| `find_similar_mirnas` | `MiRnaAnalyzer.FindSimilarMiRnas` | Database miRNAs within `maxMismatches` (default 1) seed Hamming distance; query excluded by name. | `find_similar_mirnas.md` |
| `generate_seed_variants` | `MiRnaAnalyzer.GenerateSeedVariants` | Original seed + every single-position A/C/G/U substitution → `1 + 3L` sequences. (the former `includeWobble` parameter was removed.) | `generate_seed_variants.md` |

## Pre-miRNA hairpins (⚠ MIRNA-PRECURSOR-001)

| Tool | Method ID | Purpose | Doc |
|---|---|---|---|
| `find_pre_mirna_hairpins` | `MiRnaAnalyzer.FindPreMiRnaHairpins` | Scan for stem-loop windows (loop 3–25 nt, total in `[minHairpinLength=55, maxHairpinLength=120]`, `matureLength=22`) → span, mature/star arm, dot-bracket, Turner energy. MFE fold per window by default (bulged real pre-miRNAs found; `useConsecutiveScreen` = opt-in consecutive-pairing screen); star by the miRDeep2 overhang rule. ⚠ **no** read-support score. | `find_pre_mirna_hairpins.md` |

## Base pairing (miRNA copies — distinct from `RnaSecondaryStructure.*`)

| Tool | Method ID | Purpose | Doc |
|---|---|---|---|
| `can_pair` | `MiRnaAnalyzer.CanPair` | `true` for A-U, G-C, or G-U wobble (case-insensitive; T→U). | `can_pair.md` |
| `is_wobble_pair` | `MiRnaAnalyzer.IsWobblePair` | `true` only for G-U / U-G (Watson-Crick → `false`). | `is_wobble_pair.md` |

## Envelope — one runtime-guarded unit (MIRNA-TARGET-001) plus documented-only MIRNA-PRECURSOR-001; MIRNA-CLEAVAGE-001 retired

Authoritative: [`docs/Validation/LIMITATIONS.md`](../../../../docs/Validation/LIMITATIONS.md).

- **MIRNA-TARGET-001** (MinimumMode `Permissive`, guarded) — context++ is partial only when PCT evidence or the ORF sequence is missing
  (TA/SPS table, PCT parameters/trees and SA are computed/bundled). Supply them (`score_targetscan_conservation`,
  `OrfSequence`) or cite TargetScan. See STOP rule in [`../SKILL.md`](../SKILL.md).
- **MIRNA-CLEAVAGE-001** — no longer guarded (see SKILL.md): fold-based Drosha/Dicer cut, 3p on the opposite arm.
- **MIRNA-PRECURSOR-001** (documented-only, no runtime guard) — miRDeep2 read-stacking / read-support
  score not implemented; `find_pre_mirna_hairpins` yields a structural candidate only. Use miRDeep2
  with the caller's reads for read support.

## Not a tool here (route elsewhere)

- **General RNA folding / MFE / stem-loops / pseudoknots / dot-bracket** → [`seqeron-rna-structure`](../../seqeron-rna-structure/SKILL.md)
  (`RnaSecondaryStructure.*`). The `can_pair`/`is_wobble_pair` here are the **miRNA** copies.
- **mRNA 3'UTR / ORFs / gene structure / splicing** → [`bio-annotation`](../../bio-annotation/SKILL.md).
- **PCT evidence and the ORF sequence** → caller inputs (TargetScan tables are bundled); **small-RNA-seq read support** → out of
  scope (use the named external tool — see Envelope).

## Additional tools (added by the B13 review, 2026-12)

| Tool | Method ID | Purpose |
|---|---|---|
| `fold_mirna_duplex` | `MiRnaAnalyzer.FoldMiRnaDuplex` | Gapped miRNA·target duplex MFE (RNAduplex model, Turner 2004) |
| `predict_drosha_dicer_cleavage` | `MiRnaAnalyzer.PredictDroshaDicerCleavage` | Fold-based Drosha/Dicer cut (11 bp basal / 22 bp apical ruler), 3p on the opposite arm; flags CNNC, basal UG and apical UGU/GUG (P22-P24 from the 5p cut) |
| `analyze_hairpindex` | `MiRnaAnalyzer.AnalyzeHairpIndex` | HairpIndex hairpin annotation (Roden 2017): stem base / basal junction, apical UGUG/UGU, basal UG, CNNC |
| `find_centered_sites` | `MiRnaAnalyzer.FindCenteredSites` | Centered sites (Shin 2010) |
| `find_three_prime_compensatory_sites` | `MiRnaAnalyzer.FindThreePrimeCompensatorySites` (+ `CreateAlignedSiteBranchLengthScorer`) | 3'-compensatory sites (Friedman 2009 Table 1: one G:U / mismatch opposite nt 2-7, 3'-pairing score >= 6.0 / 7.0); optional conservation filter (alignedUtrs + tree, branch length >= 1.0 is Friedman's tree, other trees differ in scale) |
| `score_target_site_grimson` | `MiRnaAnalyzer.ScoreTargetSiteGrimson` | TargetScan 5.0 context score of one site |
| `score_target_site_context_plus_plus`, `compute_ta_3utr` | `ScoreTargetSiteContextPlusPlus`, `ComputeTa3Utr` | TargetScan 7 context++ (TA/SPS table, ORF sequence, RNAplfold SA bundled/computed) |
| `find_targetscan_site_groups`, `score_targetscan_conservation`, `assign_targetscan_utr_bin`, `compute_branch_length_score`, `pct_from_branch_length`, `is_conserved_by_branch_length`, `get_targetscan_parameters`, `count_targetscan_orf_8mer_sites` | `FindTargetScanSiteGroups`, `ScoreTargetScanConservation`, … | TargetScan 7 BL/PCT from a UTR alignment (kit-exact) |
| `calculate_randfold_pvalue`, `classify_pre_mirna`, `classify_pre_mirna_triplet_svm`, `classify_pre_mirna_mipred`, `classify_pre_mirna_micropred`, `compute_mipred_features`, `compute_triplet_features`, `triplet_svm_decision_value`, `score_pre_mirna_features` | `CalculateRandfoldPValue`, `ClassifyPreMiRna*`, … | Pre-miRNA classifiers (in-repo model, Triplet-SVM Xue 2005, MiPred Jiang 2007, microPred Batuwita & Palade 2009 — authors' models, see docs/THIRD_PARTY_DATA.md; randfold p-value) |
| `assess_hairpin_by_mfe`, `find_pre_mirna_hairpins_by_mfe`, `calculate_mfe_index`, `dinucleotide_shuffle` | `AssessHairpinByMfe`, `FindPreMiRnaHairpinsByMfe`, `CalculateMfeIndex`, `DinucleotideShuffle` | MFE-based precursor assessment, MFEI (Zhang 2006), uShuffle-exact shuffle |
