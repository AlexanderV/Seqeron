# MIRNA-TARGET-001: Target Site Prediction — Test Specification

## Test Unit
- **ID**: MIRNA-TARGET-001
- **Area**: MiRNA
- **Canonical methods**: `FindTargetSites(mRna, miRna, minScore)`, `Score` = TargetScan 5.0 context score (`ScoreTargetSiteGrimson`, F37); `ScoreTargetSiteContextPlusPlus(mRna, miRna, site, ContextPlusPlusInputs)` (opt-in TargetScan context++, Agarwal 2015 — miRNA+3'UTR-derivable features incl. 3P_score/Min_dist/Len_3UTR/Off6m/SA, with TA/SPS bundled (TargetScan 7.0 table), Len_ORF/ORF8m from `OrfSequence`, and PCT from a multi-species alignment via `ScoreTargetScanConservation`, bundled b0..b3 + trees; caller values override); `ComputeBranchLengthScore(tree, speciesWithSite)` and `PctFromBranchLength(bls, sigmoidParams)` (b0..b3 bundled via `TryGetTargetScanPctParameters`) (Friedman 2009 PCT, opt-in); `ComputeTa3Utr(miRna, threePrimeUtrs)` / `CountSeedSites3Utr(miRna, threePrimeUtrs)` (TA_3UTR = log10 of non-overlapping 8mer+7mer-m8+7mer-A1 site count across a 3'UTR set — Garcia 2011, opt-in)
- **Supporting**: `AlignMiRnaToTarget`, `CreateTargetSite` (internal)

## Canonical Test File
`MiRnaAnalyzer_TargetPrediction_Tests.cs`

## Reference Data
- hsa-let-7a-5p: `UGAGGUAGUAGGUUGUAUAGUU`, seed `GAGGUAG`, seed RC `CUACCUC`
- hsa-miR-21-5p: `UAGCUUAUCAGACUGAUGUUGA`, seed `AGCUUAU`, seed RC `AUAAGCU`

---

## Must Tests (evidence-backed)

### M-001: FindTargetSites — 8mer site detected and scored highest
**Evidence**: Bartel (2009) — 8mer = seed match positions 2-8 + A opposite position 1
- Construct mRNA with exact 8mer site (`CUACCUCA` for let-7a) with 40-nt A flanks (beyond TargetScan's 15-nt stop-codon guard)
- Assert: site found, Type = Seed8mer, SeedMatchLength = 8, `Score == −ContextScore` and `Score > 0.5` (TargetScan 5.0 / Grimson 2007 score, F37; the original `≥ 0.9` was the unfitted heuristic scale)

### M-002: FindTargetSites — 7mer-m8 site detected
**Evidence**: Bartel (2009) — 7mer-m8 = match to positions 2-8
- Construct mRNA with full seed RC (pos 2-8) but no trailing A (`CUACCUCG`)
- Assert: site found, Type = Seed7merM8, SeedMatchLength = 7

### M-003: FindTargetSites — 7mer-A1 site detected
**Evidence**: Bartel (2009) — 7mer-A1 = positions 2-7 + A opposite position 1
- Construct mRNA with 6mer core (pos 2-7 RC = `UACCUC`) + downstream A (`UACCUCA`)
- Assert: site found, Type = Seed7merA1, SeedMatchLength = 7

### M-004: FindTargetSites — 6mer site detected
**Evidence**: Bartel (2009) — 6mer = match to positions 2-7 only
- Construct mRNA where only 6-mer (pos 2-7 RC) matches, no A context
- Assert: site found, Type = Seed6mer, SeedMatchLength = 6

### M-005: Score monotonicity — 8mer > 7mer-m8 > 7mer-A1 > 6mer
**Evidence**: Grimson (2007) — efficacy hierarchy is well-established
- Create four mRNAs, each with exactly one site type
- Identical 40-nt A flanks; assert score(8mer) = 0.6452 (hand-checked TS5 terms) > score(7mer-m8) > score(7mer-A1) > score(6mer) = 0 (no TS5 coefficients for a 6mer)

### M-006: FindTargetSites — empty/null inputs return empty
**Evidence**: Defensive API contract
- Empty mRNA → empty, null miRNA sequence → empty

### M-007: FindTargetSites — no match returns empty
**Evidence**: Trivial correctness
- mRNA with no seed RC occurrence → empty result

### M-008: FindTargetSites — multiple sites found independently
**Evidence**: Bartel (2009) — each seed match site functions independently
- mRNA with 3 copies of seed RC separated by spacers
- Assert: Count == 3 sites, all classified as 7mer-m8

### M-009: Score is non-negative and bounded for the tested sites
**Evidence**: `Score = max(0, −ContextScore)` (F37) has no fixed ceiling; the realised scores of these constructed sites (≤ 0.65) stay in [0, 1], which the test asserts as a regression bound only
- For all 5 site types (8mer, 7mer-m8, 7mer-A1, 6mer, offset 6mer), assert 0 ≤ score ≤ 1

### M-010: FindTargetSites — minScore filtering works
**Evidence**: API contract
- A 6mer (Score 0, no TS5 coefficients) is kept at minScore 0 and filtered by any positive threshold (0.01); the original 0.99 threshold belonged to the unfitted [0, 1] scale

### M-011: AlignMiRnaToTarget — perfect complementary yields all matches
**Evidence**: Watson-Crick pairing definition
- miRNA = "AAAA", target = "UUUU" → 4 matches, 0 mismatches

### M-012: AlignMiRnaToTarget — G:U wobble detected
**Evidence**: Wobble pair definition (Crick 1966)
- GGGG vs UUUU → 4 wobbles

### M-013: AlignMiRnaToTarget — mismatches counted
**Evidence**: Trivial correctness
- AAAA vs AAAA → 4 mismatches (same bases don't pair)

### M-014: AlignMiRnaToTarget — empty input returns empty duplex
**Evidence**: Defensive API contract

### M-015: Free energy is negative for well-paired duplex
**Evidence**: Thermodynamic principle; Bartel (2009)
- Perfect complement pairing → negative free energy

### M-016: Target site includes alignment string
**Evidence**: API contract
- Found site has non-empty Alignment field

### M-017: DNA input (T) handled equivalently to RNA (U)
**Evidence**: Implementation design — T→U conversion
- mRNA with T bases, same result as U

---

## Should Tests

### S-001: Offset 6mer detected
- mRNA with match to positions 3-8 RC (`CUACCU` for let-7a) → Type = Offset6mer

### S-002: TargetSite record fields populated correctly
- All fields (Start, End, TargetSequence, MiRnaName, Type, Score, FreeEnergy, Alignment) populated

### S-003: Real miRNA (let-7a, miR-21) against constructed targets
- let-7a against 3'UTR-like mRNA → exactly 1 site, 8mer
- miR-21 against constructed 8mer target → exactly 1 site, 8mer

---

### CTX-001..CTX-011: TargetScan context++ scoring (Agarwal et al. 2015) — opt-in `ScoreTargetSiteContextPlusPlus`

**Source (retrieved verbatim this session):** `Agarwal_2015_parameters.txt` (fitted coefficients) and `targetscan_70_context_scores.pl` (feature computation/scaling: `getAgarwalContribution`, `getLocalAU_contribution`, `get_sRNA1_8_contributions`, `getSite8_contribution`, `get3primePairingContribution` + `extractSubseqForAlignment`/`modifySubseqForAlignment`, `getMinDist_weighted_contribution`, `get_len3UTR_weighted_contribution`, `getOffset6merSites`/`getOffset6mer_weighted_contribution`), TargetScan distribution; peer-reviewed model Agarwal V et al. (2015) eLife 4:e05005, doi:10.7554/eLife.05005. Each expected value is hand-derived from the retrieved coefficients × feature values (3P_score raw values cross-checked against the reference perl); a wrong coefficient/formula fails the test.

- **CTX-001 (MUST):** 8mer, let-7a, all-G flanks (len 18) → `ContextScorePartial == -0.6031574254937664` (B13 F33: −0.7561913315126536 + bundled TA 0.08265957446808503 + SPS 0.07037433155080215) with per-feature: Intercept=-0.589, Local_AU=+0.154608695652174, sRNA8G(8mer)=+0.015, 3P_score=+0.016 (raw 0), Min_dist=-0.049759446106213065, Len_3UTR=-0.2830405810586145, Off6m=-0.020 (one 'CUACCU'). Exact, `Within(1e-9)`.
- **CTX-002 (MUST):** 7mer-m8, let-7a (len 16) → `ContextScorePartial == -0.3087858306402126`; 3P_score=+0.022, Min_dist=-0.031015975380457392, Len_3UTR=-0.15385698397262643, Off6m=-0.011.
- **CTX-003 (MUST):** 7mer-A1, let-7a, Site8 'G' (len 16) → `ContextScorePartial == -0.2673816755691017`; 3P_score=+0.024, Min_dist=-0.022124733327545488, Len_3UTR=-0.12813929518273268, Off6m=0.
- **CTX-004 (MUST):** 6mer, miR-21, mixed flanks (len 16), Site8 'C' → `ContextScorePartial == -0.12128221179295548`; 3P_score=+0.0096, Min_dist=-0.017194033053347654, Len_3UTR=-0.04447703767941017, Off6m=0.
- **CTX-005 (MUST):** sRNA1 non-U branch — synthetic miRNA nt1=G, nt8=G, 8mer → `SRna1Contribution == 0.060` and `SRna8Contribution == 0.015`.
- **CTX-006 (MUST):** non-seed-match site type (Offset6mer) → throws `ArgumentException`.
- **CTX-007 (MUST):** no optional inputs on a SHORT layout (the 14-nt SA window does not fit: `windowStart0 = Start+7-13 < 0`) → `OmittedFeatures` contains `SA` (off-end), `PCT`, `Len_ORF, ORF8m`, and does NOT contain `SPS, TA_3UTR` (bundled TargetScan table, B13 F33), `3P_score, Min_dist, Len_3UTR, Off6m`; `SaContribution == 0`.
- **CTX-008 (MUST):** 8mer with real 3' supplementary pairing (raw 3P=6, perl-verified) → `ThreePrimePairingContribution == -0.080` (= -0.040×((6-1)/2.5)).
- **CTX-009 (MUST):** 3P raw scores across site types reproduce the perl reference: 7mer-m8 raw 4.5 → contribution -0.040×((4.5-1)/2.5); 7mer-A1 raw 6 → -0.060×((6-1)/2.5).
- **CTX-010 (MUST):** UTR with two 'CUACCU' offset-6mers → `Off6mContribution == -0.040` (raw count 2 × -0.020).
- **CTX-011 (MUST):** caller-supplied `ContextPlusPlusInputs(Sps=-8.0, Ta=3.5, OrfLength=1000, Orf8mCount=2)` on 8mer (UTR `AAAAAACAACCUAACUACCUCAGGG`, where the 14-nt SA window FITS: `windowStart0 = 8`) → SPS=+0.11716577540106952, TA=+0.11424734042553189, Len_ORF=+0.04503626943005184, ORF8m=-0.236; those four drop from `OmittedFeatures`; SA is now **computed** (`SaContribution != 0`, not in `OmittedFeatures`); only `PCT` remains residual.

### MCC-001..MCC-006 + CTX-SA-001: Turner-2004 McCaskill partition function + SA accessibility (new capability; SA is RNAplfold since WP-R5-1)

**Source (retrieved verbatim this session):** McCaskill JS (1990) Biopolymers 29:1105 (PMID 1695107); Lorenz et al. (2011) Algorithms Mol Biol 6:26 + ViennaRNA pf_fold refman; RNAplfold man page + Bernhart et al. (2006) Bioinformatics 22:614; `targetscan_70_context_scores.pl` `getSA_contribution`/`runRNAplfold_all_UTRs` (`RNAplfold -L 40 -W 80 -u 20`; row `utrStart+7`, column `L=14`, `log10`, min-max scaled by the SA row); Agarwal et al. (2015) eLife 4:e05005 Fig 4A ("log10 value of the unpaired probability for a 14-nt region centered on the match to miRNA nucleotides 7 and 8").

- **MCC-001 (MUST):** `CalculateUnpairedProbabilities("GAAAC")` → `Z = 1 + exp(-5.4/RT)`, `P(0,4) = exp(-5.4/RT)/Z`, `p_unpaired(0)=p_unpaired(4)=1-P(0,4)`, `p_unpaired(2)=1`, `ΔG_ensemble = -RT·ln Z`, all `Within(1e-12)` (ΔG_hairpin = `CalculateHairpinLoopEnergy("AAA",'G','C',false) = 5.4`, G-C ⇒ no AU penalty).
- **MCC-002 (MUST):** the same as exact verbatim numerics `Z=1.0001565052764922`, `P(0,4)=0.00015648078642340854`, `p_unpaired(0)=0.9998435192135765` (`Within(1e-15)`) — would fail an MFE-as-PF implementation.
- **MCC-003 (MUST):** invariants on {hairpin, multiloop, GC-rich, mixed} sequences — `Z>0`; `P(i,j)∈[0,1]`; `Σ_j P(i,j)≤1`; `p_unpaired(i)=1-Σ_j P(i,j)∈[0,1]` (`Within(1e-6)`).
- **MCC-004 (MUST):** `ΔG_ensemble = -RT·ln Z ≤ MFE` on the same sequences (same Turner-2004 model).
- **MCC-005 (MUST):** `CalculateRegionUnpairedProbability("GAAAC",4,5) == 1/Z` (`Within(1e-12)`) — only the open chain leaves the whole window unpaired (`Z_open=1`).
- **MCC-006 (MUST):** accessibility ∈ [0,1]; `1.0` when no pair can form; out-of-range / zero-length window throws `ArgumentOutOfRangeException`.
- **CTX-SA-001 (MUST):** 8mer let-7a site in a 48-nt structured UTR → `SaContribution == coeff(SA,8mer) × (log10(plfold) - (-4.356))/((-0.661)-(-4.356))` with `plfold = RnaSecondaryStructure.CalculateWindowedUnpairedProbabilities(subSequence, 80, 40, 14)[y][13]` (RNAplfold `-L 40 -W 80 -u 20`, column l=14; F50) recomputed independently (before F50, 2026-12-09: whole-window `CalculateRegionUnpairedProbability(localContext,…,14)`) (`Within(1e-12)`); `SaContribution != 0`; SA not in `OmittedFeatures`; `ContextScorePartial` includes the SA term.

### CTX-PCT-001..006: Friedman 2009 branch-length score (Bls) + PCT wired into context++ (new capability)

**Source (retrieved verbatim this session):** Friedman et al. (2009) Genome Res 19:92 (doi:10.1101/gr.082701.108; PMC2612969) — Bls = total branch length connecting the species with the site perfectly aligned; `PCT = E[(S−B)/S]`; `targetscan.org/docs/pct.html` (PCT ≈ (S/B−1)/(S/B)); `targetscan_70_BL_PCT.pl` `calculatePCTthisBL` (`PCT = b0 + b1/(1+e^(−b2·BL+b3))`, truncated at 0); `targetscan_70_context_scores.pl` `getPCT_contribution` (min-max scaled like the other scaled features); `Agarwal_2015_parameters.txt` PCT row. Worked tree `((A:1.0,B:2.0):0.5,(C:1.5,D:3.0):4.0);`.

- **CTX-PCT-001 (MUST):** `ComputeBranchLengthScore` on the worked tree: Bls({A,B})=3.0, Bls({A,C})=7.0, Bls({A,B,C,D})=12.0, Bls({A})=0.0 (`Within(1e-9)`; hand-derived from the minimal connecting-subtree definition).
- **CTX-PCT-002 (MUST):** empty species set → Bls 0; null species / null tree → `ArgumentNullException`.
- **CTX-PCT-003 (MUST):** `PctFromBranchLength(3.0, {0,1,1,0}) == 0.9526` = `sprintf("%.4f", 1/(1+e^-3))` (perl run of `targetscan_70_BL_PCT.pl`: 3.0000 ⇒ 0.9526; B13 F20).
- **CTX-PCT-004 (MUST):** negative logistic output truncated to 0 (`{-0.5,0.3,1,5}`, Bls=1 → raw ≈ -0.4945 → 0).
- **CTX-PCT-005 (MUST):** 8mer + `Conservation` (worked tree, {A,B}, sigmoid {0,1,1,0}) → `BranchLengthScore==3.0`; `Pct==0.9526`; `PctContribution == -0.103×(0.9526/0.816) == -0.12024240196078431`; `PCT` drops from `OmittedFeatures`; `ContextScorePartial` includes the PCT term.
- **CTX-PCT-006 (MUST):** 7mer-m8 + `Conservation` ({A,C}, Bls=7.0) → `Pct==0.9991`; `PctContribution == -0.048×(0.9991/0.364) == -0.13174945054945056` — verifies the per-site-type PCT parameters.
- **CTX-PCT-007 (MUST):** 7mer-A1 ({A,B}) → `Pct==0.9526`, contribution `-0.1018369710467706`; 6mer → `Pct==0`, contribution 0 (`getPCT`: 6mer ⇒ "0.0"; B13 F19), PCT not listed as omitted.
- **CTX-PCT-008/009/010:** see `tests/TestSpecs/MIRNA-PCT-001.md` (PCT-specific spec; TargetScan parity).

### CTX-TA-001..008: TA_3UTR computed from a 3'UTR set (new capability) — `ComputeTa3Utr` / `CountSeedSites3Utr`

**Source (retrieved verbatim this session):** Garcia et al. (2011) Nat Struct Mol Biol 18:1139 (doi:10.1038/nsmb.2115; PMC3190056) Online Methods — *"TA in the human transcriptome was calculated as the number of non-overlapping 3′UTR 8mer, 7mer-m8, and 7mer-A1 sites in the reference mRNAs."* + Results (*"each additional CG dinucleotide imparted an additional log10 reduction in TA"*); Agarwal 2015 eLife Table 1 (TA_3UTR = "Number of sites in all annotated 3′ UTRs"); TargetScan `TA_SPS_by_seed_region.txt` (TA column ≈ 1.64–4.37 = log10 of count) fed as-is to `getAgarwalContribution` (`targetscan_70_context_scores.pl`). ⇒ **TA = log10(N)**, N = total non-overlapping 8mer+7mer-m8+7mer-A1 sites of the seed across the supplied 3'UTRs.

- **CTX-TA-001 (MUST):** hand-controlled synthetic seed `ACGUACG` (core `GUACGU`, pos8 `C`) over `{CGUACGUA, GGUACGUG, CGUACGUGAAAGUACGUC}` → `CountSeedSites3Utr == 2` (8mer + 7mer-m8; bare 6mers excluded), `ComputeTa3Utr == log10(2) == 0.301029995663981` (`Within(1e-12)`); independently derived.
- **CTX-TA-002 (MUST):** real let-7a (core `UACCUC`, pos8 `C`) over five UTRs (8mer / 7mer-m8 / 7mer-A1 / bare-6mer-excluded / 8mer+7mer-m8) → `N == 5`, `ComputeTa3Utr == log10(5) == 0.698970004336019` (`Within(1e-12)`).
- **CTX-TA-003 (MUST):** computed TA feeds context++: `Ta = ComputeTa3Utr(...)=log10(5)` on an 8mer → `TaContribution == 0.222×((log10(5)-3.113)/(3.865-3.113))` (`Within(1e-12)`); `TA_3UTR` drops from `OmittedFeatures`.
- **CTX-TA-004 (MUST):** per-site-type TA scaling: same computed TA on a 7mer-m8 site → `TaContribution == 0.139×((log10(2)-3.067)/(3.887-3.067))` (`Within(1e-12)`).
- **CTX-TA-005 (MUST):** empty UTR set → `N == 0`, `ComputeTa3Utr == 0.0` (log10(1) floor); a set of only empty/null UTRs with no site → `0.0`.
- **CTX-TA-006 (MUST):** DNA UTR `GGCTACCTCAGG` (T→U) → `N == 1` (DNA handled as RNA).
- **CTX-TA-007 (MUST):** seed shorter than 7 nt → `N == 0`, `ComputeTa3Utr == 0.0` (defensive).
- **CTX-TA-008 (MUST):** null UTR enumerable → `ArgumentNullException` (both methods).

---

### REG-001..004 / CTXA-001..007 / ACC-001..007: B13 review 2026-09 (duplex register, context, accessibility)

| ID | Test | Evidence |
|----|------|----------|
| REG-001 | `FindTargetSites_8mer_DuplexRegisteredOnSeed` — TargetSequence `GGGGGCUACCUCA`, Alignment `||||||||:   :`, Score 0 / ContextScore null (start 6 < 15, TargetScan `too_close`; WP-6, was 0.97 from the unfitted weights) | Bartel 2009 Fig 1; TargetScan `extractSubseqForAlignment` (utrStart−16..utrEnd) |
| REG-002 | `FindTargetSites_7merM8_Nt1Unpaired_SeedPaired` | same |
| REG-003 | `FindTargetSites_6merFlushWithMrnaEnd_Nt1PaddedUnpaired` | same |
| REG-004 | `FindTargetSites_OffsetSixmer_Nt3To8Paired` | same |
| CTXA-001..007 | `MiRnaAnalyzerMutationTests.AnalyzeTargetContext_*` — weighted local AU `(H10−1)/H10`, 15-nt stop-codon boundary (0-based 13 vs 14), end > middle, invalid coords | Grimson 2007; `getLocalAU_contribution`; `$MIN_DIST_TO_CDS` |
| ACC-001..007 | `MiRnaAnalyzerMutationTests.CalculateSiteAccessibility_*` — RNAplfold `-W 80 -L 40 -u` semantics (WP-R5-1): ViennaRNA 2.8 `pfl_fold_up` within 0.005 (0.976954, 0.970119; locked 0.975749, 0.967373), helix-locked 1.28e-4, 200-nt site 0.3707 (Vienna 0.4193; old single-window 0.0989) equal to the whole-sequence windowed result (1e-9), site > 80 nt = canonical `CalculateRegionUnpairedProbability`, exactly-80-nt site windowed, MCP `SiteAccessibilityTests` | McCaskill 1990; RNAplfold -W 80 -L 40 -u (Bernhart 2006); ViennaRNA 2.8 `pfl_fold_up` |

Property/metamorphic oracles (`MiRnaProperties.ExtendedWindow`, `BuildClean8mer`, `MiRnaMetamorphicTests.Pairing_PrependFlank_ShiftsSites`) were corrected to the upstream duplex window; they previously encoded the downstream-window bug.

---

### Seed-counting kernels (08_DIFFERENTIAL)
`MiRnaAnalyzer_SeedCountingKernels_Tests.cs` (categories MIRNA-TARGET-001 / MIRNA-PCT-001): closed-form killers with hand-derived expected values for non-overlapping seed-site counting (`CountSeedSitesInUtr`: 8mer / 7mer-m8 / 7mer-A1, bare 6mer not counted; Garcia 2011 TA), the TA log10, the LocalAU flank-length boundary, the offset-6mer pass of `FindTargetSites`, and dot-bracket edge guards.

## Could Tests

### C-001: Context (AU-rich) may influence scoring indirectly via supplementary pairing bonuses

---

## Coverage Classification

**Date**: 2026-03-16
**Test file**: `MiRnaAnalyzer_TargetPrediction_Tests.cs`
**Tests**: 27 (17 Must + 4 Should + 6 parametric variants)
**Result**: 0 missing, 0 weak, 0 duplicate

| Spec | Test Method | Status | Notes |
|------|-----------|--------|-------|
| M-001 | FindTargetSites_8merSite_DetectedAndScoredHighest | ✅ Covered | Exact type + seedMatchLength + score threshold |
| M-002 | FindTargetSites_7merM8Site_Detected | ✅ Covered | Exact type + seedMatchLength |
| M-003 | FindTargetSites_7merA1Site_Detected | ✅ Covered | Exact type + seedMatchLength |
| M-004 | FindTargetSites_6merSite_Detected | ✅ Covered | Exact type + seedMatchLength |
| M-005 | FindTargetSites_ScoreMonotonicity_8mer_GT_7merM8_GT_7merA1_GT_6mer | ✅ Covered | Strict inequality chain |
| M-006 | FindTargetSites_EmptyMrna_ReturnsEmpty + EmptyMiRnaSequence | ✅ Covered | Two tests |
| M-007 | FindTargetSites_NoSeedMatch_ReturnsEmpty | ✅ Covered | |
| M-008 | FindTargetSites_MultipleSites_AllFound | ✅ Covered | Exact count == 3, all 7mer-m8 |
| M-009 | FindTargetSites_AllSites_ScoreInRange (×5) | ✅ Covered | All 5 site types: 8mer, 7mer-m8, 7mer-A1, 6mer, offset 6mer |
| M-010 | FindTargetSites_HighMinScore_FiltersLowScoringSites | ✅ Covered | |
| M-011 | AlignMiRnaToTarget_PerfectComplement_AllMatches | ✅ Covered | Exact counts: 4 matches, 0 mismatches, 0 wobbles |
| M-012 | AlignMiRnaToTarget_GUWobblePairs_Detected | ✅ Covered | Exact counts: 4 wobbles, 0 matches |
| M-013 | AlignMiRnaToTarget_SameBases_AllMismatches | ✅ Covered | Exact count: 4 mismatches |
| M-014 | AlignMiRnaToTarget_EmptyMiRna + EmptyTarget | ✅ Covered | Two tests |
| M-015 | AlignMiRnaToTarget_WellPairedDuplex_NegativeFreeEnergy | ✅ Covered | Thermodynamic principle: ΔG < 0 |
| M-016 | FindTargetSites_FoundSite_HasNonEmptyAlignment | ✅ Covered | |
| M-017 | FindTargetSites_DnaInput_ConvertedToRnaAndMatched | ✅ Covered | Same type + score within 0.001 |
| S-001 | FindTargetSites_Offset6merSite_Detected | ✅ Covered | Exact type + seedMatchLength |
| S-002 | FindTargetSites_FoundSite_AllFieldsPopulated | ✅ Covered | All 8 fields verified |
| S-003 | FindTargetSites_Let7a_RealTargetSequence + MiR21_8merTarget | ✅ Covered | Exact type + count for both |
| CTX-001 | ScoreTargetSiteContextPlusPlus_8merLet7a_GcFlanks_MatchesHandDerivedScore | ✅ Covered | Exact partial CS -0.6031574254937664 (incl. bundled TA/SPS, B13 F33), Within(1e-9); full per-feature breakdown (incl. 3P/Min_dist/Len_3UTR/Off6m) asserted |
| CTX-002 | ScoreTargetSiteContextPlusPlus_7merM8Let7a_MatchesHandDerivedScore | ✅ Covered | Exact partial CS -0.3087858306402126 + new features |
| CTX-003 | ScoreTargetSiteContextPlusPlus_7merA1Let7a_Site8G_MatchesHandDerivedScore | ✅ Covered | Exact partial CS -0.2673816755691017; Site8 path + new features |
| CTX-004 | ScoreTargetSiteContextPlusPlus_6merMiR21_MixedFlanks_MatchesHandDerivedScore | ✅ Covered | Exact partial CS -0.12128221179295548; non-zero local-AU + new features |
| CTX-005 | ScoreTargetSiteContextPlusPlus_SRna1G_8mer_AddsSRna1GCoefficient | ✅ Covered | sRNA1 non-U branch: sRNA1G=0.060, sRNA8G=0.015 |
| CTX-006 | ScoreTargetSiteContextPlusPlus_NonSeedSiteType_Throws | ✅ Covered | ArgumentException for Offset6mer |
| CTX-007 | ScoreTargetSiteContextPlusPlus_NoOptionalInputs_ReportsResidualFeatures | ✅ Covered | Short layout: SA off-end (SA=0) + PCT/Len_ORF/ORF8m residual; SPS/TA (bundled, F33), 3P/Min_dist/Len_3UTR/Off6m NOT residual |
| CTX-008 | ScoreTargetSiteContextPlusPlus_3PrimeSupplementaryPairing_8mer_MatchesScaledRawScore | ✅ Covered | 3P raw 6 (perl-verified) → -0.080 |
| CTX-009 | ScoreTargetSiteContextPlusPlus_3PrimeRawScore_PerlReference | ✅ Covered | 3P raw 4.5 (7m8) and 6 (7A1) → scaled contributions |
| CTX-010 | ScoreTargetSiteContextPlusPlus_TwoOffset6mers_CountedRaw | ✅ Covered | Off6m raw count 2 → -0.040 |
| CTX-011 | ScoreTargetSiteContextPlusPlus_SuppliedInputs_8mer_MatchHandDerivedAndDropFromResidual | ✅ Covered | SPS/TA/Len_ORF/ORF8m supplied → exact contributions + drop from residual; SA computed (window fits); only PCT residual |
| MCC-001 | CalculateUnpairedProbabilities_GAAAC_MatchesAnalyticPartitionFunction | ✅ Covered | Z, P(0,4), p_unpaired, ΔG_ens exact on the analytic tiny case |
| MCC-002 | CalculateUnpairedProbabilities_GAAAC_ExactNumericValues | ✅ Covered | verbatim numerics within 1e-15 |
| MCC-003 | CalculateUnpairedProbabilities_Invariants_Hold | ✅ Covered | bp/unpaired invariants + consistency on 5 sequences |
| MCC-004 | CalculateUnpairedProbabilities_EnsembleFreeEnergy_AtMostMfe | ✅ Covered | -RT·ln Z ≤ MFE |
| MCC-005 | CalculateRegionUnpairedProbability_GAAAC_WholeWindow_EqualsInverseZ | ✅ Covered | accessibility = 1/Z |
| MCC-006 | CalculateRegionUnpairedProbability_Bounds / _WindowOutOfRange_Throws / edge tests | ✅ Covered | bounds, no-pair=1.0, OOR throws, null/empty/short, temp≤0 |
| CTX-SA-001 | ScoreTargetSiteContextPlusPlus_SA_8mer_MatchesHandDerivedAccessibility | ✅ Covered | SA = coeff×scaled(log10 plfold) with plfold = RNAplfold -L 40 -W 80 -u 20 col 14 (whole-UTR windowed result; Vienna 1.82e-10, library 2.18e-10); SA in partial sum; not residual |
| CTX-PCT-001 | ComputeBranchLengthScore_WorkedTree_MatchesHandDerivedBls | ✅ Covered | Bls {A,B}=3.0, {A,C}=7.0, all=12.0, {A}=0.0 |
| CTX-PCT-002 | ComputeBranchLengthScore_NoSpecies_IsZero | ✅ Covered | empty→0; null tree/species→ArgumentNullException |
| CTX-PCT-003 | PctFromBranchLength_SimpleSigmoid_MatchesHandDerivedValue | ✅ Covered | PCT(3.0)=1/(1+e^-3) |
| CTX-PCT-004 | PctFromBranchLength_NegativeRaw_TruncatedToZero | ✅ Covered | negative logistic output→0 |
| CTX-PCT-005 | ScoreTargetSiteContextPlusPlus_ConservationSupplied_8mer_PctEntersScoreAndDropsResidual | ✅ Covered | Bls→PCT→ -0.120239136106263; PCT drops from residual; in partial sum |
| CTX-PCT-006 | ScoreTargetSiteContextPlusPlus_Conservation_7merM8_UsesSiteTypePctParameters | ✅ Covered | 7mer-m8 PCT params: -0.131747993249090 |
| CTX-TA-001 | ComputeTa3Utr_HandControlledSet_EqualsLog10OfSiteCount | ✅ Covered | N==2, TA==log10(2)==0.301029995663981 |
| CTX-TA-002 | ComputeTa3Utr_RealMiRna_CountsAllThreeSiteTypesNotBare6mers | ✅ Covered | N==5 (8mer+7mer-m8+7mer-A1; bare 6mer excluded), TA==log10(5) |
| CTX-TA-003 | ComputeTa3Utr_FeedsContextPlusPlus_WithBundledAgarwalTaCoefficient | ✅ Covered | 8mer TaContribution from computed TA; TA_3UTR drops from residual |
| CTX-TA-004 | ComputeTa3Utr_FeedsContextPlusPlus_UsesSiteTypeTaParameters_7merM8 | ✅ Covered | 7mer-m8 TA row coeff 0.139, min 3.067, max 3.887 |
| CTX-TA-005 | ComputeTa3Utr_NoSites_ReturnsZero | ✅ Covered | empty / only-empty UTRs → 0 |
| CTX-TA-006 | ComputeTa3Utr_DnaUtrs_TreatedAsRna | ✅ Covered | DNA T→U; N==1 |
| CTX-TA-007 | ComputeTa3Utr_ShortSeed_ReturnsZero | ✅ Covered | seed < 7 nt → 0 |
| CTX-TA-008 | ComputeTa3Utr_NullEnumerable_Throws | ✅ Covered | ArgumentNullException both methods |

### Resolved Issues (this cycle)

| Issue | Resolution |
|-------|-----------|
| M-008 weak: `Count >= 3` | Strengthened to `Count == 3` + all sites confirmed as 7mer-m8 |
| M-009 weak: only 2 of 5 site types | Added 3 TestCases: 7mer-A1, 6mer, offset 6mer |
| S-003 weak: `Is.Not.Empty` + `Any(type)` | Strengthened to exact `Count == 1` + `Type == Seed8mer` |
| Duplicate: `MiRnaProperties.FindTargetSites_Score_InRange` | Removed (→ M-009) |
| Duplicate: `MiRnaProperties.FindTargetSites_Positions_WithinBounds` | Removed (→ S-002) |

### Audit Trail (previous cycles)

| Test (old MiRnaAnalyzerTests.cs) | Decision | Resolved |
|------|----------|----------|
| FindTargetSites_PerfectSeedMatch_FindsSite | Replaced with M-001 | ✅ |
| FindTargetSites_8mer_HighestScore | Replaced with M-005 | ✅ |
| FindTargetSites_NoMatch_ReturnsEmpty | Migrated as M-007 | ✅ |
| FindTargetSites_MultipleSites_FindsAll | Migrated as M-008 | ✅ |
| FindTargetSites_EmptySequences_ReturnsEmpty | Migrated as M-006 | ✅ |
| FindTargetSites_IncludesAlignment | Replaced with M-016 | ✅ |
| AlignMiRnaToTarget_PerfectMatch_AllMatches | Migrated as M-011 | ✅ |
| AlignMiRnaToTarget_AllMismatches_NoMatches | Migrated as M-013 | ✅ |
| AlignMiRnaToTarget_WobblePairs_Detected | Migrated as M-012 | ✅ |
| AlignMiRnaToTarget_EmptySequences_ReturnsEmptyDuplex | Migrated as M-014 | ✅ |
| AlignMiRnaToTarget_CalculatesFreeEnergy | Replaced with M-015 | ✅ |
| FullWorkflow_PredictTargets | Replaced with S-003 | ✅ |
| TargetSite_HasAllFields | Replaced with S-002 | ✅ |

---

## Deviations and Assumptions

### Resolved (no remaining deviations from external sources)

All site type definitions and classification logic verified against:
- **Bartel (2009)**: Seed positions 2-8; 8mer/7mer-m8/7mer-A1/6mer hierarchy; A opposite position 1 is downstream on mRNA
- **Grimson (2007)**: Scoring weights 8mer=0.310, 7mer-m8=0.161, 7mer-A1=0.099
- **TargetScan 8.0**: Centered sites removed; offset 6mer (positions 3-8) included as marginal type
- **Agarwal (2015)**: 6mer and offset 6mer have minimal but detectable efficacy

### Resolved former simplifications

All rows below were once documented engineering simplifications; every one is now resolved (status in the Simplification column):

| # | Area | Simplification | External Source Reference | Impact |
|---|------|---------------|--------------------------|--------|
| 1 | Energy calculation | Resolved (MIRNA-PAIR-001 F11, 2026-11-25): TargetSite.FreeEnergy is the full NNDB Turner 2004 energy of the fixed-register duplex (ViennaRNA eval cross-checked) | Turner & Mathews (2010) | Does not affect site type classification or Score |
| 2 | Alignment | Resolved (MIRNA-TARGET-001 F5, 2026-11): the duplex window is taken upstream of the seed match (miRNA 3′ end pairs upstream) and aligned antiparallel in register; gapped duplexes are available via `FoldMiRnaDuplex` (MIRNA-PAIR-001 F12) | Bartel (2009); TargetScan `extractSubseqForAlignment` | none |
| 3 | Default context scoring | Resolved (MIRNA-TARGET-001 F37): `TargetSite.Score` = −(TargetScan 5.0 / Grimson 2007 context score) (site type + 3′ pairing + local AU + position, TS5 coefficients; 400/401 kit rows); 6mer / offset-6mer / too_close sites have no TS5 coefficients (`ContextScore` null, `Score` 0). `ScoreTargetSiteContextPlusPlus` is the TargetScan 7 context++ model | Grimson (2007); Agarwal (2015) | 6mer ranking not provided (no sourced coefficients) |
| 4 | Score scale | Resolved (F37): `Score = max(0, −ContextScore)`; the former [0,1] heuristic normalisation was removed | Grimson (2007) | `minScore` default 0.0 |

### Previously Fixed Issues (audit trail)

| Issue | Root Cause | Fix | Verified Against |
|-------|-----------|-----|-----------------|
| 6mer and offset 6mer patterns were swapped | `seedRC[0:6]` used for 6mer instead of `seedRC[1:7]` | Corrected: 6mer core = seedRC[1:7] (pos 2-7), offset = seedRC[0:6] (pos 3-8) | Bartel (2009), TargetScan 8.0 |
| 7mer-A1 checked preceding A instead of trailing A | `mrna[pos-1] == 'A'` instead of downstream check | Corrected: A opposite position 1 is downstream on mRNA at `mrna[i+6]` | Bartel (2009) |
| 7mer-A1 used wrong seed substring | Used offset pattern (pos 3-8) instead of 6mer core (pos 2-7) | Corrected: uses 6mer core seedRC[1:7] | Bartel (2009) |
| Scoring weights were arbitrary | 1.0/0.9/0.85/0.7/0.6 with no source | Superseded (WP-6, 2026-11-25): the 1.0/0.52/0.32/0.15/0.10 weights were unfitted; `Score` is now the fitted TargetScan 5.0 / Grimson (2007) context score | Grimson (2007); `targetscan_50_context_scores.pl` |
| Guard condition too restrictive | `pos + 8 > mrna.Length` rejected valid 6mer sites | Corrected: scan uses `i <= mrna.Length - 6` | N/A (logic error) |
| Tests fitted to buggy code | mRNA constructions matched wrong patterns | All tests rewritten with correct biological patterns | Bartel (2009) |

## WP-6 addendum (2026-11-25): Grimson 2007 / TargetScan 5.0 context score

| ID | Test | Oracle |
|----|------|--------|
| G-001 | `MiRnaAnalyzer_GrimsonContext_Tests.KitRows_AllContributionsAndContextScore_EqualTargetScan50` | all 400 kit rows (UTR start >= 32) of `targetscan_50_context_scores.pl` re-run on its sample files: 3' pairing, local AU, position, context score to 1e-9 |
| G-002 | `KitRow_NearUtrStart_ClipsInsteadOfNegativeSubstr` | the one row with UTR start 21 (perl negative-substr defect, printed AU -0.095): independent python derivation -0.147 |
| G-003 | `WorkedExample_8merPolyG_HandDerived`, `AnalyzeTargetContext_*` | hand derivation from the TargetScan 5.0 constants |
| G-004 | `FindTargetSites_Score_IsNegatedContextScore_ClampedAtZero_UnscoredTypesZero`, `_MinScore_FiltersOnPredictedRepression` | Score = max(0, -ContextScore); 6mer / offset 6mer / too_close: 0 and ContextScore null |
| G-001b | `ScoreTargetSiteGrimson` (public API, named row; MCP `score_target_site_grimson`) | covered by G-001..G-003 (`KitRows_*`, `KitRows_SiteTypeContributions_Are_Minus0310_0161_0099`, `SiteWithin15NtOfStopCodon_TooClose_*`, `UnsupportedTypesAndBadInput_ReturnNull` for Seed6mer / Offset6mer / Centered); R2-A4: `TargetSiteType.Supplementary` removed from the enum (never emitted; Grimson 2007 3' pairing is an additive term, not a site class) |
| G-005 | `FindCenteredSites_*` | Shin 2010 definition (>= 11 contiguous WC pairs at miRNA nt 4-14 / 5-15 / 4-15, seed nt 2-7 not all paired): hand constructions; no reference implementation exists |
| G-005b | `FindThreePrimeCompensatorySites_*`, `FindCenteredSites_ExcludesThreePrimeCompensatory_Unless_Disabled`, heavy `B13HeavyProperties.FindThreePrimeCompensatorySites_EverySite_*` | Friedman 2009 definition (one G:U / mismatch opposite nt 2-7, 7mer/8mer shape, 3'-pairing score >= 6.0 / 7.0): hand constructions from the definition; no reference implementation or site list retrievable (Table 1 is an image) |
| G-005c | `MiRnaAnalyzer_CompensatoryConservation_Tests` (F63: scorer = connecting subtree of the species whose aligned letters spell the site, threshold inclusive / exclusive, DNA and lower-case rows, gap column, mismatching and extra-letter rows, invalid inputs), MCP `FindThreePrimeCompensatorySitesTests`, `MiRnaToolDelegationTests` | conservation filter of Friedman 2009 Table 1 ("branch length >= 1.0"): hand-derived edge sums of small Newick trees (0.3+0.4+0.2+0.1+0.6+0.1 = 1.7; with F 1.9). The default 1.0 is defined for Friedman's own tree (UCSC 28-genome alignments, DNAML), the bundled TargetScan trees have another scale, so the threshold is a caller parameter; Table 1 rows are an image (no site-list oracle); the legend attaches the criterion to the G:U list, applied here to all sites (documented choice) |
| G-006 | `OffsetSixmerSuppression_DoesNotDependOnMinScore` | structural: every 6mer-core site claims its positions whether or not emitted |
| P-001 | `MiRnaProperties.FindTargetSites_Score_MatchesDocFormula` | independent oracle for site type + AU + position, 3' pairing from the public record |
