---
type: source
title: "Evidence: MIRNA-TARGET-001 (miRNA target-site prediction — site-type classification + context++ scoring)"
tags: [validation, mirna]
doc_path: docs/Evidence/MIRNA-TARGET-001-Evidence.md
sources:
  - docs/Evidence/MIRNA-TARGET-001-Evidence.md
source_commit: b7c9921fdac9c53de64e0abd0521d930addf9995
ingested: 2026-07-09
created: 2026-07-09
updated: 2026-12-22
---

# Evidence: MIRNA-TARGET-001

The validation-evidence artifact for test unit **MIRNA-TARGET-001** — **Target Site Prediction**,
canonical seed-based target-site discovery, site-type classification, and the opt-in TargetScan
context++ score (`MiRnaAnalyzer.FindTargetSites` / `ScoreTargetSiteContextPlusPlus` and helpers).
This is the **fourth and final ingested unit of the MiRNA family**, completing it, and one instance of
the templated per-algorithm [[algorithm-validation-evidence|evidence artifact]] pattern; the
synthesizing concept is [[mirna-target-site-prediction]]. [[test-unit-registry]] tracks the unit.

The unit validates the **antiparallel seed-complement scan** (the reverse complement of the miRNA seed
positions 2-8 is sought on the mRNA), classification into the **Bartel/TargetScan hierarchy**
(8mer > 7mer-m8 > 7mer-A1 > 6mer, plus offset 6mer), and the fully source-traced **context++**
regression scorer.

> Review update (B13 F5-F7, F37-F39, F50): the heuristic score is replaced by the TargetScan 5.0 (Grimson 2007) context score (400/401 kit rows), the duplex window is upstream of the seed, accessibility is real RNAplfold -W 80 -L 40 -u, and the bundled TargetScan tables (TA/SPS, PCT) remove the caller-supplied context++ inputs. The simplification entries below are superseded; see [[mirna-target-site-prediction]] and [[targetscan-context-scoring]]. A closing section (2026-12-22) cross-references the F50 numbers (675 kit rows, ViennaRNA `pfl_fold_up` cross-check, 2-nt-margin sub-sequence proof) and states that they also serve MIRNA-CONTEXT-001.

## What this file records

- **Online sources (primary literature + TargetScan distribution), retrieved verbatim this session:**
  - **Bartel (2009)** *Cell* (PMID 19167326) — seed-site hierarchy 8mer > 7mer-m8 > 7mer-A1 > 6mer;
    seed positions 2-8; antiparallel binding.
  - **Lewis et al. (2005)** *Cell* (PMID 15652477) — "conserved seed pairing, often flanked by
    adenosines"; an adenosine opposite position 1 correlates with efficacy.
  - **Grimson et al. (2007)** *Mol Cell* (PMID 17612493) — site-type efficacy weights; AU-rich context
    favors targeting.
  - **Agarwal et al. (2015)** *eLife* 4:e05005 (PMID 26267216) — the **context++** model: one multiple
    linear regression **per site type**; verbatim fitted coefficients from `Agarwal_2015_parameters.txt`
    and feature/scaling logic from `targetscan_70_context_scores.pl` (both `curl`'d from the nsoranzo
    TargetScan mirror).
  - **TargetScan 8.0 FAQ** — centered sites removed as not reliably functional; 3 canonical + offset 6mer.
  - **Friedman et al. (2009)** (PMID 18955434) — PCT (probability of conserved targeting); branch-length
    score (Bls); most mammalian mRNAs are miRNA targets. PCT sigmoid via `targetscan_70_BL_PCT.pl`.
  - **Garcia et al. (2011)** *Nat Struct Mol Biol* 18:1139 — TA_3UTR = number of non-overlapping 3'UTR
    8mer/7mer-m8/7mer-A1 sites; stored as **log10(count)** in `TA_SPS_by_seed_region.txt`.
  - **McCaskill (1990)** + **Lorenz et al. (2011)** ViennaRNA + RNAplfold man page — partition-function
    unpaired-probability basis for the SA (structural accessibility) feature.
  - **miRBase** — authoritative miRNA sequences for the fixtures (hsa-let-7a-5p, hsa-miR-122-5p, hsa-miR-21-5p).

- **Key definitions captured:** the five site types (8mer = pos 2-8 + A opposite pos 1; 7mer-m8 = 2-8;
  7mer-A1 = 2-7 + A opposite pos 1; 6mer = 2-7; offset 6mer = 3-8); antiparallel orientation (miRNA
  3'→5' vs mRNA 5'→3', pos 1 at the 3' end of the target site); the alignment glyphs `|` WC / `:` G:U
  wobble / space mismatch.

- **Reference oracles:** hsa-let-7a-5p seed `GAGGUAG` → seed RC `CUACCUC`; 8mer site `...CUACCUCA...`,
  7mer-m8 `...CUACCUC...`, 7mer-A1 `...UACCUCA...`, 6mer `...UACCUC...`. Score ordering (TargetScan 5.0 site-type terms −0.310 / −0.161 / −0.099; 6mer and offset 6mer unscored)
  `8mer ≥ 7mer-m8 ≥ 7mer-A1 ≥ 6mer = offset 6mer = 0` for equal flanks. Hand-derived context++ contributions (all-G-flank
  8mer/7mer-m8/7mer-A1 partial CS, the miR-21 6mer case, TA = log10(5) = 0.698970004336019, the SA
  partition-function `GAAAC`/`Z = 1 + e^(−5.4/RT)` pin, the PCT branch-length worked tree
  `((A:1.0,B:2.0):0.5,(C:1.5,D:3.0):4.0);` → Bls {A,B}=3.0 / {A,C}=7.0 / {A,B,C,D}=12.0 / {A}=0.0).

- **Documented edge cases:** empty/null → no sites; mRNA shorter than seed → no sites; multiple and
  overlapping sites each reported; DNA `T`→`U` normalization; case-insensitive; `minScore` filter
  (above the largest Score suppresses all, `<= 0` admits all; no fixed ceiling since F37); at one position 8mer outranks 7mer-m8; `Score = max(0, −ContextScore) ≥ 0`; well-paired duplex FreeEnergy negative; SeedMatchLength 8/7/6.

## Deviations and assumptions

**Documented differences and boundaries** (B13-corrected; the 2026-06 "intentionally simplified" items are superseded):

- The default `Score` is the fitted **TargetScan 5.0 / Grimson 2007 context score**, negated and floored at 0
  (`Score = max(0, −ContextScore)`; site-type −0.310 / −0.161 / −0.099 + 3' pairing + local AU + position; 400/401 kit rows
  reproduced, F37). The earlier unfitted heuristic (1.0 / 0.52 / 0.32 / 0.15 / 0.10, clamp `[0,1]`) is gone. `FreeEnergy` is
  the full NNDB Turner 2004 duplex energy of the fixed-register duplex (F11); the duplex window lies upstream of the
  seed match (F5). 6mer / offset-6mer / `too_close` sites have no TS5 coefficients (Score 0, `ContextScore` null).
- `TargetSiteType.Supplementary` was removed (3' pairing is a context term of a seed site, F45); `Centered` sites come only from
  the opt-in `FindCenteredSites` (Shin 2010, F38; excludes 3'-compensatory candidates by default, F61); 3'-compensatory sites come from the opt-in `FindThreePrimeCompensatorySites` (Friedman 2009 Fig. 3/4 + Table 1 numbers, F61).
- The opt-in **context++** score bundles the TargetScan 7.0 tables (PCT `b0..b3`, TA/SPS, bin trees; F32-F36), derives `Len_ORF`/`ORF8m`
  from an ORF sequence (F34) and computes SA by the windowed RNAplfold (F50). The only inputs the library cannot derive are the
  transcript ORF and the multi-species alignment; whatever is missing is listed in `OmittedFeatures`.

**No source contradictions** — Bartel 2009, Lewis 2005, Grimson 2007, Agarwal 2015, Garcia 2011,
Friedman 2009, TargetScan, and miRBase are mutually consistent on the site ladder and the context++ model.
