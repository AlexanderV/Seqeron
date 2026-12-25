---
type: concept
title: "miRNA target-site prediction (site-type classification + context++ scoring)"
tags: [mirna, algorithm]
mcp_tools:
  - analyze_target_context
  - find_mirna_target_sites
  - score_target_site_grimson
  - score_target_site_context_plus_plus
  - fold_mirna_duplex
  - parse_newick
  - site_accessibility
sources:
  - docs/Evidence/MIRNA-TARGET-001-Evidence.md
  - docs/algorithms/MiRNA/Target_Site_Prediction.md
  - docs/Validation/reports/MIRNA-TARGET-001.md
  - tests/TestSpecs/MIRNA-TARGET-001.md
source_commit: 460ba105db28dc003c8ed2f92aea5db67a6b6c7a
created: 2026-07-09
updated: 2026-12-25
graph:
  relationships:
    - predicate: relates_to
      object: concept:test-unit-registry
      source: mirna-target-001-evidence
      evidence: "Test Unit ID: MIRNA-TARGET-001 ... Algorithm Group: MiRNA ... Target Site Prediction (FindTargetSites)"
      confidence: high
      status: current
    - predicate: depends_on
      object: concept:seed-sequence-analysis
      source: mirna-target-001-evidence
      evidence: "The seed region is positions 2-8 ... The reverse complement of the seed is sought in the mRNA — the seed extracted by MIRNA-SEED-001 is the INPUT that determines targeting"
      confidence: high
      status: current
    - predicate: depends_on
      object: concept:rna-base-pairing
      source: mirna-target-001-evidence
      evidence: "FindTargetSites uses GetReverseComplement (seed → target motif) and AlignMiRnaToTarget (antiparallel duplex, | WC / : G:U wobble); Watson-Crick A:U,G:C + G:U wobble pairing"
      confidence: high
      status: current
---

# miRNA target-site prediction (site-type classification + context++ scoring)

Finding **mRNA target sites** for a mature miRNA and classifying each into the standard animal-miRNA
**site-type hierarchy** — then scoring efficacy. This is the **fourth and final ingested unit of the
MiRNA family** (test unit **MIRNA-TARGET-001**, `MiRnaAnalyzer.FindTargetSites`), **completing** the
family: the record is [[mirna-target-001-evidence]], [[test-unit-registry]] tracks the unit, and
[[algorithm-validation-evidence]] describes the artifact pattern. It is the consumer end of the family
— it **depends on** [[seed-sequence-analysis]] (the extracted 2-8 seed **is** the targeting
determinant) and on [[rna-base-pairing]] (`GetReverseComplement` builds the target motif;
`AlignMiRnaToTarget` builds the antiparallel duplex). The sibling precursor unit is
[[pre-mirna-hairpin-detection]].

The core biology (Bartel 2009; Lewis et al. 2005): an animal miRNA recognises targets by antiparallel
pairing between its 5' **seed** and complementary sites (chiefly in 3'UTRs). The **reverse complement
of the seed (positions 2-8) is sought on the mRNA**; miRNA position 1 sits at the **3' end** of the
target site.

## 1. Site-type hierarchy (Bartel 2009 / TargetScan)

Sites are ranked by efficacy (8mer strongest). Let `seedRC = revcomp(m₂…m₈)`; the finder derives the
**6mer core** `seedRC[2..7]` and the **offset-6mer pattern** `seedRC[1..6]`:

| Type | Pairing rule | SeedMatchLength |
|------|--------------|-----------------|
| **8mer** | miRNA pos 2-8 match **+** `A` opposite pos 1 | 8 |
| **7mer-m8** | miRNA pos 2-8 match | 7 |
| **7mer-A1** | miRNA pos 2-7 match **+** `A` opposite pos 1 | 7 |
| **6mer** | miRNA pos 2-7 match | 6 |
| **Offset 6mer** | miRNA pos 3-8 match (marginal efficacy) | 6 |

Worked oracle (**hsa-let-7a-5p**, seed `GAGGUAG` → `seedRC = CUACCUC`): 8mer `…CUACCUCA…`,
7mer-m8 `…CUACCUC…`, 7mer-A1 `…UACCUCA…`, 6mer `…UACCUC…`. `FindTargetSites` never emits
Centered sites (TargetScan 8 drops them); the opt-in `FindCenteredSites` does (Shin 2010; drops candidates that are also 3'-compensatory by default). The opt-in `FindThreePrimeCompensatorySites` emits `ThreePrimeCompensatory` sites per Friedman 2009 (one G:U wobble / mismatch opposite nt 2-7 of a 7mer/8mer, 3'-pairing score >= 6.0 / 7.0; B13 F61); an optional conservation filter (Friedman Table 1 "branch length >= 1.0", per-site score from an alignment + tree via `CreateAlignedSiteBranchLengthScorer`, threshold a caller parameter because 1.0 belongs to Friedman's own tree, B13 F63; MCP `find_three_prime_compensatory_sites`). The
`Supplementary` member was deleted: 3' pairing is a context term of seed sites, not a class (B13 F38/F45).

## 2. The finder — `FindTargetSites(mRnaSequence, miRna, minScore = 0.0)`

Two-pass, deterministic, `T`→`U`-normalised, case-insensitive, coordinates **0-based inclusive**:

1. **Pass 1** scans for exact 6mer-core matches and **upgrades** each hit: upstream position-8 base
   present **and** downstream A1 present → 8mer; only position-8 → 7mer-m8; only A1 → 7mer-A1; else 6mer.
2. Each pass-1 hit gets a full antiparallel duplex (`AlignMiRnaToTarget`) and the Grimson context score; kept if
   `Score ≥ minScore`, and its coordinates are marked covered.
3. **Pass 2** scans for offset-6mer matches, **skipping** any that overlap a retained pass-1 site or that
   would form a full seed match at the same location — so **higher-priority canonical classes suppress
   overlapping offset-6mer calls** (INV-04).

**Score and window (B13 F5, F37, F39).** `Score = max(0, -ContextScore)` where `ContextScore` is the
TargetScan 5.0 context score of Grimson 2007 (site type + 3' pairing + local AU + position), `null`
(Score 0) for 6mer / offset-6mer sites and for sites starting before nt 15 of the UTR (`too_close`);
`minScore` defaults to 0.0. The duplex window now lies **upstream** of the seed match, where the miRNA 3'
end actually pairs. Offset-6mer suppression no longer depends on `minScore`. `FreeEnergy` is the full
NNDB Turner 2004 duplex energy of the in-register structure ([[rna-base-pairing]]); the gapped MFE
duplex is `FoldMiRnaDuplex` (RNAduplex model). Details and verification: [[targetscan-context-scoring]].

## 3. context++ (Agarwal 2015)

`ScoreTargetSiteContextPlusPlus` is the source-fitted regression with a coefficient set per site type;
score = sum of `coeff x scaled feature` (`getAgarwalContribution`, verbatim `Agarwal_2015_parameters.txt`,
logic ported from `targetscan_70_context_scores.pl`). Continuous features are min-max scaled per site
type, binary indicators used raw, intercept added once. Since the review **every feature is computed or
bundled**, not caller-supplied:

- Local_AU, sRNA1/sRNA8, Site8, 3P_score, Min_dist, Len_3UTR, Off6m from the miRNA and the UTR;
- **TA_3UTR / SPS** from the bundled TargetScan table (`TryGetTargetScanTaSps`); `ComputeTa3Utr`
  (log10 of non-overlapping 8mer + 7mer-m8 + 7mer-A1 counts, Garcia 2011) remains for a custom UTR set;
- **Len_ORF / ORF8m** from the ORF sequence (`CountTargetScanOrf8merSites`);
- **SA** = real RNAplfold -W 80 -L 40 -u (B12 windowed McCaskill, `WindowedRegionUnpairedProbability`),
  also behind `CalculateSiteAccessibility` (u = site length; a site > 80 nt, beyond RNAplfold's `-u <= W`, uses the whole-sequence McCaskill region probability); the `site_accessibility` MCP description and the `seqeron-mirna` skill text (both copies) say the same since WP4; an exact RNAplfold value can still be passed;
- **PCT** from bundled b0..b3, bin trees and a UTR alignment (Friedman 2009 Bls, `getPCT` rules; "NA"
  outside the 111 PCT families).

The reported `ContextScore` follows TargetScan (3-dp contributions, site-type ceiling, `too_close` null).
Against the kit output: TA/SPS 675/675, SA within 0.03, PCT 161/161. `OmittedFeatures` is now empty unless
a seed has no TA/SPS row.

## Invariants and edge cases

- **INV:** every reported site has `Score ≥ 0` (no longer capped at 1); `SeedMatchLength ∈ {8,7,6}`; `Start`/`End` 0-based
  inclusive; duplex is antiparallel; pass-1 canonical sites suppress overlapping offset-6mer.
- Empty/null mRNA, empty `miRna.Sequence`, or seed RC shorter than 7 nt → **no sites** (non-throwing).
- DNA target → `T` treated as `U`. `minScore ≤ 0` → every scored
  candidate emitted. Multiple/overlapping seed-RC occurrences are each reported.

## Scope and limitations

A [[scientific-rigor|research-grade]] reference for canonical seed-site discovery, site-type
classification and TargetScan-faithful efficacy scoring. Out of scope or blocked (B13.md): bulged and
noncanonical sites; a numeric criterion for Shin's "no substantial pairing to either end"
(descriptive only; 3'-compensatory sites are defined by Friedman 2009 and implemented, F61); transcript isoforms (single-isoform UTR length).
Bundled TargetScan tables are free for research with citation, cited in the generated headers.
**No source contradictions** among Bartel 2009, Lewis 2005, Grimson 2007, Agarwal 2015, Garcia 2011,
Friedman 2009 and TargetScan.

The original validation verdict is recorded in [[mirna-target-001-report]] (Stage A/B PASS); the
post-review state is Stage B FAIL then FIXED (B13 F5-F7, F37-F39, F50). The findings that changed numbers
are F5 (window), F6 (context), F7/F50 (accessibility), F37 (score).
