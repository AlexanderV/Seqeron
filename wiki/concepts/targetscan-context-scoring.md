---
type: concept
title: "TargetScan context scoring (Grimson 2007 score, context++, PCT)"
tags: [mirna, algorithm]
mcp_tools:
  - score_target_site_grimson
  - score_target_site_context_plus_plus
  - get_targetscan_parameters
  - compute_ta_3utr
  - count_targetscan_orf_8mer_sites
  - find_targetscan_site_groups
  - assign_targetscan_utr_bin
  - score_targetscan_conservation
  - compute_branch_length_score
  - pct_from_branch_length
  - is_conserved_by_branch_length
  - site_accessibility
sources:
  - docs/algorithms/MiRNA/Target_Site_Prediction.md
  - docs/Evidence/MIRNA-TARGET-001-Evidence.md
  - docs/Validation/review-2026-09/B13.md
  - tests/TestSpecs/MIRNA-CONTEXT-001.md
  - tests/TestSpecs/MIRNA-PCT-001.md
source_commit: 9c0c33338bbdfc5949820229eb1a6938a8e30020
created: 2026-12-21
updated: 2026-12-22
graph:
  relationships:
    - predicate: relates_to
      object: concept:mirna-target-site-prediction
      source: targetscan-context-scoring
      evidence: "B13 F37/F32-F36/F50: FindTargetSites.Score and the context++ inputs are now TargetScan-sourced, parameter tables bundled"
      confidence: high
      status: current
    - predicate: depends_on
      object: concept:turner-mccaskill-partition-function
      source: targetscan-context-scoring
      evidence: "SA = RNAplfold -W 80 -L 40 -u via RnaSecondaryStructure.CalculateWindowedUnpairedProbabilities (B13 F50)"
      confidence: high
      status: current
---

# TargetScan context scoring (Grimson 2007 score, context++, PCT)

How the miRNA target-site scores in [[mirna-target-site-prediction]] are computed after the B13 review
(`docs/Validation/review-2026-09/B13.md`, F5-F7, F15-F22, F32-F38, F50). The earlier heuristic score
and the caller-supplied-feature design are gone; every number below is checked against the real
TargetScan perl scripts run on the official kits. Seed and duplex inputs come from
[[seed-sequence-analysis]] and [[rna-base-pairing]].

## 1. Site `Score` = TargetScan 5.0 context score (Grimson 2007)

`FindTargetSites` reports `ContextScore` (`double?`) and `Score = max(0, -ContextScore)`;
`ScoreTargetSiteGrimson` exposes the parts (site-type term, 3' pairing, local AU, position). The
`minScore` default is now 0.0 (the old 0.5 meant "8mer only" on the old scale). The context score is
`null` for a site starting before nt 15 of the UTR (`too_close`); 6mer and offset-6mer sites carry
Score 0 because TargetScan 5.0 has no coefficients for them (use context++). Oracle: TS5 perl on the kit
sample files, 400/401 rows equal to 1e-9 (the 401st is a perl negative-`substr` defect fixed upstream in
5.3). The duplex window sits **upstream** of the seed match (miRNA 3' end pairs upstream, F5), and
local AU is the inverse-distance-weighted AU excluding the site (F6).

## 2. context++ (Agarwal 2015) with bundled TargetScan tables

`ScoreTargetSiteContextPlusPlus` sums per-feature contributions (see
[[mirna-target-site-prediction]] section 3). The previously caller-only inputs are now derived or
bundled, each verified against the kit output:

| Input | Source of the value | Check |
|-------|--------------------|-------|
| TA_3UTR, SPS | bundled `TA_SPS_by_seed_region.txt` (16384 seed rows); `ComputeTa3Utr` kept for from-scratch TA | 675/675 kit rows |
| Len_ORF, ORF8m | derived from the ORF sequence (`CountTargetScanOrf8merSites`) | perl count script byte-identical |
| SA | real RNAplfold -W 80 -L 40 -u via B12 `CalculateWindowedUnpairedProbabilities` on a 2-nt-margin sub-sequence (exact vs whole-UTR, 2.4e-14) | 675 kit rows, max abs SA difference 0.0276 |
| PCT | bundled b0..b3 (111 seed families x 3 site types) + TargetScan alignment to Bls to PCT | 161/161 PCT, 52/52 NA |
| Off6m | non-overlapping count (F18) | perl semantics documented |

Reported score follows `readTargets`: contributions rounded to 3 dp, sum capped by the site-type
ceiling, `null` when `too_close`; `ContextScorePartial` stays the unrounded sum. SA can still be
supplied (`PlfoldUnpairedProbability`) to override.

## 3. Conservation: alignment to Bls to PCT (F19-F22, F35, F36)

`FindTargetScanSiteGroups` ports `targetscan_70.pl` site grouping from a multi-species UTR alignment
(213/213 kit rows, perl quirks copied). `AssignTargetScanUtrBin` + bundled bin trees pick the tree;
`ScoreTargetScanConservation` runs end to end (Bls to 4 dp, `getPCT` rules, "NA" for seeds outside the
111 families, `Conserved` call). `ParseNewick` reads the raw multi-line kit trees since B13 F52 (whitespace between tokens and single-quoted labels accepted; the `parse_newick` MCP description and `Newick_Format.md` say so).

## 4. Centered sites (Shin 2010)

`FindCenteredSites` is opt-in (12/11-nt contiguous Watson-Crick runs, no perfect seed; hand-built
oracle, no reference implementation). `Supplementary` was removed from the site-type enum: 3'
pairing is a context term of seed sites, not a site class (F38, F45).

## Limits and licence

Blocked, with proof in B13.md: a numeric "no substantial pairing" criterion and 3'-compensatory
classes (Bartel 2009 / Shin 2010 are descriptive only). Parameter tables are TargetScan data, free for
research with citation (TargetScan FAQ); the generated headers cite the sources and SHA-256. Owner
decision (option A): keep them bundled.
