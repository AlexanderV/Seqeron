# MIRNA-TARGET-001 Evidence: Target Site Prediction

## Sources

| Source | Key Finding | URL / Reference |
|--------|-------------|-----------------|
| Bartel (2009) | Defines seed site hierarchy: 8mer > 7mer-m8 > 7mer-A1 > 6mer; seed positions 2–8; antiparallel binding | PMID: 19167326, doi:10.1016/j.cell.2009.01.002 |
| Lewis et al. (2005) | "Conserved seed pairing, often flanked by adenosines" — adenosine at position 1 opposite correlates with efficacy | PMID: 15652477, doi:10.1016/j.cell.2004.12.035 |
| Grimson et al. (2007) | Context scores: site-type efficacy weights (8mer=0.31, 7mer-m8=0.161, 7mer-A1=0.099); AU-rich context favors targeting | PMID: 17612493, doi:10.1016/j.molcel.2007.06.017 |
| Agarwal et al. (2015) | TargetScan 7: context++ model; 6mer has minimal but detectable efficacy | PMID: 26267216, doi:10.7554/eLife.05005 |
| TargetScan 8.0 FAQ | Centered sites removed (not reliably functional); 3 canonical + offset 6mer | https://www.targetscan.org/vert_80/docs/help.html |
| Wikipedia: MicroRNA | Seed region = positions 2–7/8; target recognition in 3' UTR; antiparallel Watson-Crick+ G:U wobble | https://en.wikipedia.org/wiki/MicroRNA |
| miRBase | Authoritative miRNA sequences for test data | https://mirbase.org/ |
| Friedman et al. (2009) | Probability of conserved targeting (PCT); most mammalian mRNAs are miRNA targets | PMID: 18955434 |

## Seed Site Type Definitions (Bartel 2009, TargetScan)

Target sites are on the mRNA and pair **antiparallel** to the miRNA. The seed region is positions 2–8 (1-indexed from 5' end of miRNA). The reverse complement of the seed is sought in the mRNA (5'→3').

### Site Types (decreasing efficacy)

| Type | Definition | miRNA Positions | Additional Requirement |
|------|-----------|-----------------|----------------------|
| **8mer** | Match to miRNA positions 2-8 + A opposite position 1 | 2–8 + pos 1 | 'A' on mRNA at position opposite miRNA pos 1 |
| **7mer-m8** | Match to miRNA positions 2-8 | 2–8 | None |
| **7mer-A1** | Match to miRNA positions 2-7 + A opposite position 1 | 2–7 + pos 1 | 'A' on mRNA at position opposite miRNA pos 1 |
| **6mer** | Match to miRNA positions 2-7 | 2–7 | None |
| **Offset 6mer** | Match to miRNA positions 3-8 | 3–8 | None (marginal efficacy) |

### Orientation Details
- miRNA binds 3'→5' to mRNA 5'→3' (antiparallel)
- The "reverse complement" of the miRNA seed is what appears on the mRNA target
- Position 1 of miRNA is at the 3' end of the target site on mRNA

### Scoring Hierarchy (Grimson 2007)
From experimental data in mammalian cells:
- 8mer most effective (largest median fold repression)
- 7mer-m8 intermediate-high
- 7mer-A1 intermediate
- 6mer weak but detectable
- Offset 6mer marginal

## Worked Example: hsa-let-7a-5p

**miRNA**: `UGAGGUAGUAGGUUGUAUAGUU`
**Seed (pos 2-8)**: `GAGGUAG`
**Reverse complement of seed**: `CUACCUC`

For an 8mer site on mRNA: `...CUACCUCA...` (the 'A' at the 3' end corresponds to position 1 of miRNA)
For a 7mer-m8 site: `...CUACCUC...` (match to pos 2-8 only)
For a 7mer-A1 site: `...UACCUCA...` (match to pos 2-7 + 'A' at pos 1 position)
For a 6mer site: `...UACCUC...` (match to pos 2-7 only)

## Alignment Conventions
- miRNA aligns from 5'→3' (left to right)
- Target aligns from 3'→5' (left to right, i.e., reverse of mRNA direction)
- Watson-Crick pairs: A:U, G:C → '|'
- Wobble pairs: G:U → ':'
- Mismatches: ' '

## Edge Cases & Boundary Conditions

1. **Empty/null inputs**: FindTargetSites returns empty collection
2. **mRNA shorter than seed**: No possible matches, return empty
3. **Multiple sites in same mRNA**: All should be found independently
4. **Overlapping sites**: Same seed RC at positions that overlap — each should be reported
5. **DNA input (T instead of U)**: Implementation converts T→U before matching
6. **Case insensitivity**: Normalized to uppercase
7. **minScore threshold**: Sites below threshold are filtered out
8. **Score range**: `Score = max(0, −ContextScore)` ≥ 0 with no fixed ceiling (TargetScan 5.0 / Grimson 2007 score, F37; the former `[0, 1]` clamp of the unfitted heuristic was removed); 6mer / offset-6mer sites and sites starting within the first 15 nt score 0
9. **8mer vs 7mer-m8 at same position**: 8mer should be reported (higher rank)

## Known Numerical Properties
- Site-type contributions of the TargetScan 5.0 score: 8mer −0.310 < 7mer-m8 −0.161 < 7mer-A1 −0.099 (more repressive = more negative); `Score` of a given flank context is ordered 8mer ≥ 7mer-m8 ≥ 7mer-A1 ≥ 6mer = offset 6mer = 0 (the last two have no TS5 coefficients). The earlier unconditional ordering of the unfitted heuristic scores no longer applies across different flanks.
- FreeEnergy for well-paired duplex should be negative
- SeedMatchLength: 8 for 8mer, 7 for 7mer types, 6 for 6mer types

---

## TargetScan context++ Scoring (Agarwal et al. 2015) — opt-in

### Online Sources (retrieved verbatim this session)

| Source | How retrieved | Key fact extracted |
|--------|---------------|--------------------|
| `Agarwal_2015_parameters.txt` (TargetScan distribution) | `curl https://raw.githubusercontent.com/nsoranzo/targetscan/main/Agarwal_2015_parameters.txt` (2026-06-24) | Plaintext fitted coefficients (coeff/min/max) for 21 feature rows + Intercept, one column **per site type** (column order: 8mer / 7mer-m8 / 7mer-A1 / 6mer). |
| `targetscan_70_context_scores.pl` (TargetScan distribution) | `curl https://raw.githubusercontent.com/nsoranzo/targetscan/main/targetscan_70_context_scores.pl` (2026-06-24) | `getAgarwalContribution` (l.1678), `getLocalAU_contribution` (l.1081), `get_sRNA1_8_contributions`, `getSite8_contribution`, `get3primePairingContribution` (l.1234) + `extractSubseqForAlignment` (l.936) + `modifySubseqForAlignment` (l.1026), `getMinDist_weighted_contribution` (l.1182), `get_len3UTR_weighted_contribution` (l.1912), `getOffset6merSites` (l.2185) + `getOffset6mer_weighted_contribution` (l.2046), CS sum (l.404–411). Defines feature computation + scaling. 3P_score raw values reproduced by running these subs on test fixtures. |
| Agarwal V, Bell GW, Nam JW, Bartel DP (2015) eLife 4:e05005 | WebFetch https://pmc.ncbi.nlm.nih.gov/articles/PMC4532895/ (2026-06-24) | "Using the 14 robustly selected features, we trained multiple linear regression models on all of the data. The resulting models, **one for each of the four site types**, were collectively called the context++ model." Continuous features scaled to comparable ranges; nucleotide-identity features categorical. doi:10.7554/eLife.05005 |
| hsa-miR-122-5p | WebFetch https://mirbase.org/mature/MIMAT0000421 (2026-06-24) | Mature sequence `UGGAGUGUGACAAUGGUGUUUG` (cross-check of nt1/nt8 handling). |
| Garcia DM et al. (2011) Nat Struct Mol Biol 18:1139 | WebFetch https://pmc.ncbi.nlm.nih.gov/articles/PMC3190056/ (2026-06-26) | Online Methods: *"TA in the human transcriptome was calculated as the number of non-overlapping 3′UTR 8mer, 7mer-m8, and 7mer-A1 sites in the reference mRNAs."* Results: *"each additional CG dinucleotide imparted an additional log10 reduction in TA"* ⇒ TA is log10-scaled. doi:10.1038/nsmb.2115 |
| `TA_SPS_by_seed_region.txt` (TargetScan distribution) | WebFetch https://raw.githubusercontent.com/nsoranzo/targetscan/main/TA_SPS_by_seed_region.txt (2026-06-26) | Header `Seed region \t SPS (8mer and 7mer-m8) \t SPS (7mer-1a and 6mer) \t TA`; one row per 7-nt seed; TA column (col 4) ≈ 1.64–4.37 (e.g. `AAAAAAA … 4.371`) ⇒ log10(site count). |
| `targetscan_70_context_scores.pl` — TA usage | WebFetch https://raw.githubusercontent.com/nsoranzo/targetscan/main/targetscan_70_context_scores.pl (2026-06-26) | `$garcia{$seedRegion}{"TA"} = $TA` (4th column) and `getAgarwalContribution($siteType,"TA_3UTR",$garcia{$seedRegion}{"TA"})` — TA value used **as-is** (already log10) into the min-max scaling branch. |
| Agarwal et al. (2015) eLife Table 1 — TA_3UTR | WebFetch PDF https://rcastoragev2.blob.core.windows.net/.../PMC4532895.pdf (2026-06-26) | TA_3UTR = "Number of sites in all annotated 3′ UTRs (Arvey et al., 2010; Garcia et al., 2011)"; listed among the `context+` features (`min_dist, local_AU, 3P_score, SPS, and TA`) inherited from Garcia 2011. |
| Arvey A et al. (2010) Mol Syst Biol 6:363 | WebSearch + https://www.ncbi.nlm.nih.gov/pmc/articles/PMC2872614/ (2026-06-26) | Original "target abundance dilutes microRNA/siRNA activity": regulation depends on total concentration of available target transcripts (rationale for the abundance feature). doi:10.1038/msb.2010.24 |

### context++ model (Agarwal 2015)

The context++ score (CS) of a site is the **sum of per-feature contributions** of a multiple-linear-regression model fit **separately per site type** (8mer, 7mer-m8, 7mer-A1, 6mer). Each feature contribution = `coeff × scaledScore` (`getAgarwalContribution`):

- **Continuous features** (`TA_3UTR, SPS, Local_AU, 3P_score, SA, Len_ORF, Len_3UTR, Min_dist, PCT`) are **min-max scaled**: `scaled = (raw − min) / (max − min)`, using the per-site-type min/max from the parameter file.
- **Binary indicator features** (`sRNA1A/C/G, sRNA8A/C/G, Site8A/C/G, Off6m, ORF8m`) are **used raw** (the indicator is 1 for the matching nucleotide, else 0).
- **Intercept** (the site-type term) is the raw coefficient, added once.

### Fitted coefficients (verbatim, parameter-file column order 8mer / 7mer-m8 / 7mer-A1 / 6mer)

| Feature | 8mer | 7mer-m8 | 7mer-A1 | 6mer | min (per type) | max (per type) |
|---------|------|---------|---------|------|----------------|----------------|
| Intercept | -0.589 | -0.224 | -0.195 | -0.079 | — | — |
| Local_AU | -0.254 | -0.177 | -0.075 | -0.040 | 0.308 / 0.277 / 0.342 / 0.295 | 0.814 / 0.782 / 0.801 / 0.772 |
| sRNA1A | -0.018 | 0.010 | -0.025 | -0.002 | 0 | 1 |
| sRNA1C | -0.021 | 0.014 | -0.021 | 0.004 | 0 | 1 |
| sRNA1G | 0.060 | 0.062 | 0.030 | 0.018 | 0 | 1 |
| sRNA8A | 0.022 | 0.004 | -0.049 | -0.015 | 0 | 1 |
| sRNA8C | 0.012 | -0.031 | 0.033 | 0.016 | 0 | 1 |
| sRNA8G | 0.015 | -0.008 | -0.017 | 0.006 | 0 | 1 |
| Site8A | (n/a) | (n/a) | 0.000 | -0.002 | 0 | 1 |
| Site8C | (n/a) | (n/a) | 0.036 | 0.015 | 0 | 1 |
| Site8G | (n/a) | (n/a) | 0.015 | 0.012 | 0 | 1 |
| 3P_score | -0.040 | -0.055 | -0.060 | -0.024 | 1 / 1 / 1 / 1 | 3.5 / 3.5 / 3.5 / 3.5 |
| Min_dist | 0.118 | 0.056 | 0.045 | 0.036 | 1.415 / 1.491 / 1.431 / 1.477 | 3.113 / 3.096 / 3.117 / 3.106 |
| Len_3UTR | 0.310 | 0.154 | 0.129 | 0.045 | 2.392 / 2.409 / 2.413 / 2.405 | 3.637 / 3.615 / 3.630 / 3.620 |
| Off6m | -0.020 | -0.011 | -0.020 | -0.010 | 0 (used raw) | — |
| SPS | 0.210 | 0.135 | 0.095 | 0.035 | -11.13 / -11.13 / -8.41 / -8.57 | -5.52 / -5.49 / -3.33 / -3.33 |
| TA_3UTR | 0.222 | 0.139 | 0.117 | 0.058 | 3.113 / 3.067 / 3.145 / 3.113 | 3.865 / 3.887 / 3.887 / 3.887 |
| Len_ORF | 0.205 | 0.100 | 0.063 | 0.029 | 2.788 / 2.773 / 2.773 / 2.775 | 3.753 / 3.729 / 3.730 / 3.731 |
| ORF8m | -0.118 | -0.044 | -0.058 | -0.060 | 0 (used raw) | — |
| SA | -0.115 | -0.134 | -0.077 | -0.028 | -4.356 / -5.218 / -4.230 / -5.082 | -0.661 / -0.725 / -0.588 / -0.666 |
| PCT | -0.103 | -0.048 | -0.048 | 0.005 | 0 | 0.816 / 0.364 / 0.449 / 0.193 |

Site8 features are computed by the perl **only for 7mer-A1 (siteType 1) and 6mer (siteType 4)**; the parameter file leaves the 8mer/7mer-m8 cells blank. (Verbatim from `Agarwal_2015_parameters.txt`, column order 8mer / 7mer-m8 / 7mer-A1 / 6mer.)

### 3P_score — 3' supplementary pairing (verbatim from `get3primePairingContribution`)

The UTR subsequence and reversed mature miRNA are built by `extractSubseqForAlignment` (UTR window from `utrStart−16` to `utrEnd(+1)`, padded to `$DESIRED_UTR_ALIGNMENT_LENGTH = 23` with N's) and `modifySubseqForAlignment`. `get3primePairingContribution` then reverses both, drops the seed-paired prefix using per-site-type `seedinfo{utrstart}` / `mirnastart` / `overhang`, and for every single-gap offset (in both the UTR and the miRNA strand) sums, over each contiguous run of ≥2 base pairs, `+1.0` when the offset-adjusted position `(i+offset−overhang)` (top) or `(i−overhang)` (bottom) is in `4..7`, else `+0.5`; base pairs are A:U/U:A (`code product = 2`) or G:C/C:G (`= 12`). The per-offset run score has `max(0,(offset−2)/2)` subtracted; the raw 3P score is the maximum over all offsets/orientations. Then `getAgarwalContribution(type,"3P_score",raw)` min-max scales with min=1, max=3.5.

### Min_dist (verbatim from `getMinDist_weighted_contribution`)

Single-isoform: `distTo5primeEndOfUTR = siteStart − 1`, `distTo3primeEndOfUTR = AIR_end − siteEnd` (AIR_end = UTR length), `distToNearestEndOfUTR = min(...)`; transformed `log10(dist)` (0 when dist=0), then min-max scaled by the per-site-type Min_dist coeff.

### Len_3UTR (verbatim from `get_len3UTR_weighted_contribution`)

Single-isoform: `utrLength = AIR_end` (UTR length); `log10(utrLength)`, then min-max scaled by the per-site-type Len_3UTR coeff.

### Off6m (verbatim from `getOffset6merSites` + `getOffset6mer_weighted_contribution`)

`siteToFind = substr(reverse_complement(seedRegion), 0, 6)` where `seedRegion = miRNA nt 2–8`; Off6m = number of (case-insensitive) occurrences of that 6mer in the UTR (single-isoform). Used **raw** (Off6m is not in the min-max regex): contribution = `coeff × count`.

### TA_3UTR — target-site abundance, now computed from a 3'UTR set (Garcia 2011 / Agarwal 2015)

**Definition (verbatim, retrieved this session).** Garcia et al. (2011) *Nat Struct Mol Biol* 18:1139, Online Methods (WebFetch https://pmc.ncbi.nlm.nih.gov/articles/PMC3190056/, 2026-06-26): *"TA in the human transcriptome was calculated as the **number of non-overlapping 3′UTR 8mer, 7mer-m8, and 7mer-A1 sites in the reference mRNAs**."* Agarwal et al. (2015) eLife Table 1 (WebFetch PDF, 2026-06-26) names the context++ feature **`TA_3UTR` = "Number of sites in all annotated 3′ UTRs (Arvey et al., 2010; Garcia et al., 2011)"**.

**Log10 transformation (verbatim, retrieved this session).** TargetScan stores **one TA value per 7-nt seed region** in `TA_SPS_by_seed_region.txt`. Its header (WebFetch https://raw.githubusercontent.com/nsoranzo/targetscan/main/TA_SPS_by_seed_region.txt, 2026-06-26) is `Seed region \t SPS (8mer and 7mer-m8) \t SPS (7mer-1a and 6mer) \t TA`; the TA column (col 4) ranges **≈ 1.64 – 4.37** (e.g. `AAAAAAA … 4.371`). `targetscan_70_context_scores.pl` reads `$garcia{$seedRegion}{"TA"}` and feeds it **as-is** to `getAgarwalContribution($siteType,"TA_3UTR", …)`; the regression min/max for TA are ≈ 3.07–3.89. A raw count of ~10³–10⁴ matching the 3.07–3.89 scaling window, plus Garcia 2011's statement that *"each additional CG dinucleotide imparted an additional **log10** reduction in TA"*, establish that the stored TA value is **log10(count)**. Therefore:

> **TA = log10(N)**, where **N** = total number of non-overlapping **8mer + 7mer-m8 + 7mer-A1** sites of the seed summed over every 3'UTR in the set.

**Implementation.** `ComputeTa3Utr(MiRna, IEnumerable<3'UTR>)` (with `CountSeedSites3Utr` exposing the raw `N`) counts, in each 3'UTR, every occurrence of the 6mer core (reverse complement of miRNA positions 2-7) that additionally has the position-8 match (7mer-m8 / 8mer) and/or an A opposite miRNA position 1 (7mer-A1 / 8mer) — exactly the three Garcia site types — and returns `log10` of the total (0 when the count is 0; log10(0) is undefined and TargetScan never emits a no-site seed). Site definitions match `FindTargetSites`. The result feeds `ScoreTargetSiteContextPlusPlus` via `ContextPlusPlusInputs.Ta`, which applies the bundled per-site-type Agarwal TA coefficient + min-max scaling. **Hand-derived cross-check** (encoded in CTX-TA-002): for hsa-let-7a-5p (seed `GAGGUAG`, 6mer core `UACCUC`, pos8 base `C`) over the five UTRs `GGCUACCUCAGG` (8mer), `GGCUACCUCGGG` (7mer-m8), `GGGUACCUCAGG` (7mer-A1), `GGGUACCUCGGG` (bare 6mer, excluded), `CUACCUCACUACCUCG` (8mer + 7mer-m8) ⇒ N = 1+1+1+0+2 = 5 ⇒ TA = log10(5) = 0.698970004336019, reproduced exactly by `ComputeTa3Utr`.

### Formerly caller-supplied features — SPS / Len_ORF / ORF8m (superseded: all bundled or derived, F32-F34; PCT sigmoid params bundled since 2026-11-25)

> **Update 2026-11-25 (B13 WP-4/5, F33/F34).** None of SPS / TA / Len_ORF / ORF8m is caller-only any more. `TA_SPS_by_seed_region.txt` has **16 384** rows (every 7-mer over ACGU; the "4096" below was wrong), is identical in the official kit `TargetScan7_context_scores.zip` (www.targetscan.org/vert_70/vert_70_data_download/, SHA-256 bc79560d…118e) and the nsoranzo mirror (file SHA-256 d39a045c…8620), and is bundled verbatim (`MiRnaAnalyzer.TargetScanTaSps.cs`, `TryGetTargetScanTaSps`); it is the default for SPS and TA (caller values override). Len_ORF / ORF8m are derived from `ContextPlusPlusInputs.OrfSequence` exactly as the kit's `targetscan_count_8mers.pl` (gaps `-`/`.` removed, T→U, case-insensitive non-overlapping count of `reverse_complement(seed)+"A"`). Oracles: kit output (675 rows) TA/SPS columns; kit ORF lengths/8mer counts and the Len_ORF/ORF8m columns of 91 output rows; worked-example perl run with count-script ORF files. The paragraph below is kept as the earlier record.

These cannot be derived from a 3'UTR set alone: **SPS** is a lookup in the Garcia et al. (2011) `TA_SPS_by_seed_region.txt` table (16 384 seed regions — "4096" was wrong, see the update above; not a closed-form formula), **Len_ORF** needs the transcript ORF length, **ORF8m** needs a precomputed ORF 8mer count, and the **PCT per-family sigmoid parameters** `b0..b3` live in TargetScan's BL/PCT kit tables (Friedman 2009 does not publish them as numbers) — **update 2026-11-25 (B13 WP-2, F32):** those tables are now bundled (see the PCT section). The implementation accepts each as an OPTIONAL caller-supplied value and applies the exact `getAgarwalContribution` math (SPS/Len_ORF min-max scaled — Len_ORF after `log10`; ORF8m used raw); when not supplied they stay residual.

### SA — structural accessibility (2026-06-25 text below: single McCaskill window; SUPERSEDED by the windowed RNAplfold since F50, see "WP-R5-1 update")

> **Superseded 2026-12-09 (B13 F50):** the "Implementation" paragraph below (one 80-nt centred window, `CalculateRegionUnpairedProbability`) and the "Worked SA contribution" values are the 2026-06-25 state; the library now uses `RnaSecondaryStructure.CalculateWindowedUnpairedProbabilities(seq, 80, 40, u)` (RNAplfold `-W 80 -L 40 -u`). The perl facts quoted here are unchanged.

**Definition (verbatim, retrieved this session).** `getSA_contribution($transcriptID,$speciesID,$utrStart,$siteType)` in `targetscan_70_context_scores.pl`:

```perl
if ($siteType == 1 || $siteType == 5) { $utrStart--; }
$plfold = (split /\t/, `grep -A7 -P '^$utrStart\t' $RNAplfold_outfile | tail -1 | cut -f 2-`)[13];
...
if (isNonzeroNumber($plfold)) { $log10_plfold = log($plfold) / log(10); } else { $log10_plfold = 0; }
$SA_contribution = getAgarwalContribution($siteType, "SA", $log10_plfold);
```

- Site-type integers (verbatim): `7mer-1a → 1`, `7mer-m8 → 2`, `8mer-1a → 3`, `6mer → 4`. So `$utrStart--` applies to **7mer-A1 only** (the `|| == 5` branch is dead legacy code; type 5 does not exist).
- `$utrStart` = the **1-based 5' start of the seed match** in the UTR. The `_lunp` row read is **7 nt downstream** (`grep -A7 … tail -1`), and `cut -f 2-` drops the position column so **index 13 = the 14th unpaired-probability column = L = 14**: the probability that the **14-nt stretch ending at that row is unpaired** (RNAplfold man page; the `_lunp` row `i`, column `L`, is "the probability that `[i−L+1..i]` is unpaired").
- The `_lunp` file is generated by `runRNAplfold_all_UTRs`: **`RNAplfold -L 40 -W 80 -u 20`** (window `W=80`, max base-pair span `L=40`, unpaired lengths up to 20).
- Then `log10(plfold)` (0 if not a nonzero number), passed to `getAgarwalContribution(type,"SA",log10_plfold)` → min-max scaled `(log10_plfold − min)/(max − min)` × `coeff` (SA row above).
- **Agarwal et al. (2015) eLife Fig 4A (verbatim):** SA is "scored as proportional to the **log10 value of the unpaired probability for a 14-nt region centered on the match to miRNA nucleotides 7 and 8**." This matches `row = utrStart+7`, `L = 14`.

**McCaskill partition-function sources (retrieved this session).**

| Source | How retrieved | Key fact |
|--------|---------------|----------|
| McCaskill JS (1990) Biopolymers 29:1105–1119 | WebSearch (PMID 1695107; ViennaRNA refman cites it) | Partition function `Z = Σ_P exp(−E(P)/RT)` over nested structures; base-pair probability `P^bp_{i,j} = Σ_{P∋(i,j)} exp(−E(P)/RT) / Z`; O(N³)/O(N²) inside/outside DP. |
| Lorenz et al. (2011) ViennaRNA Package 2.0, Algorithms Mol Biol 6:26 | WebSearch + ViennaRNA refman `pf_fold.html` (WebFetch 2026-06-25) | Boltzmann ensemble `Z = Σ_{s∈Ω} e^{−βE(s)}`, `p(s) = e^{−βE(s)}/Z`, β = 1/(kT), k ≈ 1.987e−3 kcal/(mol·K); per-base unpaired probability `p_unpaired(i) = 1 − Σ_j p_ij`; partition-function methods consider the entire equilibrium ensemble (ensemble FE `−RT ln Z` ≤ MFE). |
| RNAplfold man page (`tbi.univie.ac.at/RNA/RNAplfold.1.html`) | WebFetch (2026-06-25) | `-u` "mean probability that regions of length 1 to a given length are unpaired … saved in a `_lunp` file"; row `i`, column `L` = P(`[i−L+1..i]` unpaired). `-W` window-averaging size, `-L` max base-pair span. |

**Implementation.** The library now computes the 14-nt window unpaired probability EXACTLY from the **Turner-2004 McCaskill partition function** (`RnaSecondaryStructure.CalculateRegionUnpairedProbability`): `P(window unpaired) = Z_open / Z`, where `Z_open` is the partition function over structures in which every base of the window is unpaired (computed by forbidding any pair incident to the window — exactly Σ over window-unpaired structures). The fold is performed over a local context of up to `W = 80` nt centred on the window (mirroring RNAplfold's local-folding intent; a base can pair only within ±`L = 40` nt). The result is `log10`-transformed and min-max scaled by the SA row coefficients exactly as `getSA_contribution`/`getAgarwalContribution` do. SA is reported in `OmittedFeatures` only when the 14-nt window cannot be placed within the 3'UTR (matching the perl's "missing `_lunp` row → plfold = 0 → return 0"). **PCT** (probability of conserved targeting) remains an honest residual (needs a multiple-species alignment / branch length).

**Analytic verification of the partition function (the solid pin).** For `GAAAC` (the only admissible pair is G(0)–C(4), closing a 3-nt hairpin "AAA"), the Turner hairpin energy is `CalculateHairpinLoopEnergy("AAA",'G','C',false) = 5.4` kcal/mol (G–C, no terminal-AU penalty). With `RT = 1.987·310.15/1000 = 0.61626805` kcal/mol and `w = exp(−5.4/RT)`:
- `Z = 1 + w = 1.0001565052764922` (engine: exact match).
- `P(0,4) = w/Z = 0.00015648078642340854` (engine: exact match).
- `p_unpaired(0) = p_unpaired(4) = 1 − P(0,4) = 0.9998435192135765`; `p_unpaired(2) = 1` (interior loop base, never pairs).
- Ensemble FE `= −RT·ln Z = −9.64416549414892e−05` ≤ MFE = 0.
- `CalculateRegionUnpairedProbability("GAAAC", windowEnd=4, length=5) = 1/Z = 0.9998435192135765` (only the open chain leaves the whole window unpaired, `Z_open = 1`).

**Worked SA contribution (hand-derived, used as a test expectation).** For an 8mer let-7a site at `Start=20` in the 48-nt UTR `GGGGCCCCGGGGCCCCGGGG`+`CUACCUCA`+`GGGGCCCCGGGGCCCCGGGG` (8mer ⇒ no `utrStart--`), `windowEnd0 = Start+7 = 27`, window `[14..27]`. With the SA coeff/min/max for 8mer (`−0.115 / −4.356 / −0.661`): `SaContribution = −0.115·((log10 pu) − (−4.356))/((−0.661) − (−4.356))`, which the engine reproduces from `pu = CalculateRegionUnpairedProbability(localContext, …, 14)` to `1e−12` (`SaContribution == coeff·(log10 pu − min)/(max − min)`).

### Local_AU computation (verbatim from `getLocalAU_contribution`)

- `utrUp` = up to 30 nt immediately 5' of the site; `utrDown` = up to 30 nt immediately 3' of the site.
- Upstream position weight: `1/(i+1)` for 8mer & 7mer-m8, else `1/(i+2)` (i=0 at the base adjacent to the site).
- Downstream position weight: `1/(i+2)` for 8mer & 7mer-A1, else `1/(i+1)`.
- For each position, A or U contributes its weight to the score; every position contributes its weight to the denominator. `fraction = score/denominator`; then min-max scaled × Local_AU coeff.
- (The perl rounds intermediate contributions to 3 decimals for output; the implementation keeps full precision — a more-accurate, documented choice.)

### sRNA1 / sRNA8 / Site8 (verbatim)

- `sRNA1_nt = miRNA[1]`, `sRNA8_nt = miRNA[8]` (1-based). sRNA1 contributions are scored **only when nt1 ≠ U**; sRNA8 only when nt8 ≠ U.
- Site8 contributions are scored **only when the target site-position-8 base ≠ U**, and only for 7mer-A1 / 6mer; the relevant base is the nucleotide opposite miRNA position 8 (in this repo's geometry: the base immediately 5' of the 6mer core, `mRNA[site.Start − 1]`).

### Worked examples (hand-derived; used as exact test expectations)

| Case | miRNA / layout | Realised contributions | Partial CS |
|------|----------------|------------------------|-----------|
| 8mer | let-7a (nt1=U,nt8=G); `GGGGG+CUACCUCA+GGGGG`; all-G flanks ⇒ fraction 0 | Int=-0.589; Local_AU=-0.254×((0-0.308)/(0.814-0.308))=+0.154608695652174; sRNA8G=+0.015 | **-0.419391304347826** |
| 7mer-m8 | let-7a; `GGGGG+CUACCUC+GGGG`; fraction 0 | Int=-0.224; Local_AU=-0.177×((0-0.277)/(0.782-0.277))=+0.097087128712871; sRNA8G=-0.008 | **-0.134912871287129** |
| 7mer-A1 | let-7a; `GGGGG+UACCUC+A+GGGG`; Site8 base 'G'; fraction 0 | Int=-0.195; Local_AU=-0.075×((0-0.342)/(0.801-0.342))=+0.055882352941176; sRNA8G=-0.017; Site8G=+0.015 | **-0.141117647058824** |
| 6mer | miR-21 (nt1=U,nt8=U); `GGGGC+UAAGCU+UGAGG`; Site8 base 'C'; fraction 0.357142857142857 | Int=-0.079; Local_AU=-0.040×((0.357142857142857-0.295)/(0.772-0.295))=-0.005211141060198; Site8C=+0.015 | **-0.069211141060198** |

## PCT — probability of conserved targeting (Friedman et al. 2009)

### Online Sources (retrieved verbatim this session)

- **Friedman RC, Farh KKH, Burge CB, Bartel DP. 2009. "Most mammalian mRNAs are conserved targets of microRNAs." Genome Research 19(1):92-105. doi:10.1101/gr.082701.108.** Retrieved via `WebFetch` of `https://pmc.ncbi.nlm.nih.gov/articles/PMC2612969/`. Methods (verbatim): *"The conservation of a given sequence (e.g., an 8mer miR-1 site in a particular 3′UTR) was then assessed by summing the total branch length in the phylogenetic tree connecting the subset of species having the sequence perfectly aligned…"* and *"the P_CT was defined as E[(S − B)/S] where B, the background estimate, is a constant, and S is a random variable."*
- **TargetScan PCT documentation.** Retrieved via `WebFetch` of `https://www.targetscan.org/docs/pct.html`: PCT *"is approximately equal to (S/B − 1)/(S/B) (or near zero, for sites with S/B < 1)"*; aggregate PCT `= 1 − Π(1 − PCT_site_i)`.
- **`targetscan_70_BL_PCT.pl`** (`calculatePCTthisBL`). Retrieved via `WebFetch` of `https://raw.githubusercontent.com/nsoranzo/targetscan/main/targetscan_70_BL_PCT.pl`. Verbatim: `my $pct = $b0 + ( $b1 / (1 + $eConstant ** ( (0 - $b2) * $BL + $b3)));` with `$eConstant = 2.71828182845904523536;` and `if ($pct < 0) { $pct = "0.0"; }`. Branch length ≤ 0 ⇒ PCT 0; the four coefficients are retrieved **per miRNA family and site type** from the compiled `8mer_PCT_parameters.txt` / `7mer_m8_PCT_parameters.txt` / `7mer_1a_PCT_parameters.txt` (column 1 = miRNA family, columns 2–5 = `b0,b1,b2,b3`).
- **`targetscan_70_context_scores.pl`** (`getPCT_contribution` → `getAgarwalContribution`). Retrieved this session: PCT matches the min-max-scaling regex branch `/^TA_3UTR$|^SPS$|^Local_AU$|^3P_score$|^SA$|^Len_ORF$|^Len_3UTR$|^Min_dist$|^PCT$/`, so its context++ contribution is `coeff × (pct − min)/(max − min)` exactly like the other scaled features.

### Bls definition used in the implementation

**Bls = total branch length of the minimal subtree of the phylogenetic tree connecting the species in which the seed match is perfectly aligned** (Friedman 2009). An edge belongs to that connecting subtree iff at least one conserved species lies on each side of the edge. A single conserved species (or none) ⇒ Bls = 0 (consistent with the perl's `branchLength == 0 ⇒ PCT 0`).

### PCT formula (parameterised; parameters bundled from the TargetScan 7.0 kit, caller rows override)

`PCT(Bls) = b0 + b1 / (1 + e^(−b2·Bls + b3))`, truncated at 0. **Licence/sourcing note:** Friedman 2009 publishes the Bls definition and `PCT = E[(S−B)/S]` but does **not** publish the fitted `b0..b3` as numbers; those live in TargetScan's compiled, citation-required `*_PCT_parameters.txt` tables (per miRNA family). Per the stop-rule, the `b0..b3` were first **caller-supplied** (`PctSigmoidParameters`) — not invented. **Update 2026-11-25 (B13 WP-2, F32):** the tables are downloadable in TargetScan's BL/PCT kit (`targetscan_70_BL_PCT.zip`, `PCT_parameters/{8mer,7mer_m8,7mer_1a}_PCT_parameters.txt`, 111 seed families each) and the TargetScan FAQ allows reuse for research with a TargetScan citation; they are now bundled verbatim (`MiRnaAnalyzer.TargetScanPctParameters.cs`, generated, SHA-256 of the sources in its header), keyed by the 7-nt seed region as `targetscan_70_BL_PCT.pl` keys them (`TryGetTargetScanPctParameters`), and used when no caller row is given. With them the library reproduces all 161 PCT values of the kit's `targetscan_70_output.BL_PCT.txt`.

### Worked examples (hand-derived; used as exact test expectations)

Worked tree (Newick): `((A:1.0,B:2.0):0.5,(C:1.5,D:3.0):4.0);`

| Conserved species | Bls (hand-derived) | Reasoning |
|-------------------|--------------------|-----------|
| {A, B} | **3.0** | A(1.0)+B(2.0); the (A,B)→root edge (0.5) is not counted (no conserved species outside the {A,B} subtree) |
| {A, C} | **7.0** | A(1.0)+(A,B)→root(0.5)+(C,D)→root(4.0)+C(1.5) |
| {A, B, C, D} | **12.0** | all four leaf edges (1+2+1.5+3) + both internal edges (0.5+4.0) |
| {A} | **0.0** | a single conserved species — no connecting subtree |

PCT with the simple sigmoid `b0=0, b1=1, b2=1, b3=0` (so PCT = 1/(1+e^(−Bls))):
- `PCT(3.0) = 1/(1+e^-3) = 0.952574126822433`.
- `PCT(7.0) = 1/(1+e^-7) = 0.999088948805599`.
- Negative-truncation case `b0=-0.5, b1=0.3, b2=1, b3=5`, `Bls=0`: raw `= -0.5 + 0.3/(1+e^5) ≈ -0.498 < 0 ⇒ 0`.

context++ PCT contribution (verbatim PCT row of `Agarwal_2015_parameters.txt`, min 0):
- 8mer (coeff -0.103, max 0.816), PCT(3.0): `-0.103 × (0.952574126822433/0.816) = -0.120239136106263`.
- 7mer-m8 (coeff -0.048, max 0.364), PCT(7.0): `-0.048 × (0.999088948805599/0.364) = -0.131747993249090`.

## Review 2026-09 (B13) — duplex register, site context, site accessibility

Sources actually opened this session:
- `targetscan_70.pl` (raw.githubusercontent.com/nsoranzo/targetscan): `get_seeds` (7mer-m8 = revcomp(seed 2–8); 6mer = 7mer-m8 minus first position; 7mer-1a/8mer-1a = + A), `findRemoveMatchSubsets` (8mer subsumes 7mer-m8/7mer-1a/6mer) — FindTargetSites classification and subsumption agree.
- `targetscan_70_context_scores.pl`: `extractSubseqForAlignment` (pairing subsequence = `utrStart − 16 .. utrEnd`, i.e. UPSTREAM of the seed match), `getLocalAU_contribution` (30 nt per flank, weight `1/(i+1)` or `1/(i+2)` outward, site excluded), `$MIN_DIST_TO_CDS = 15` with `if ($utrStart < $MIN_DIST_TO_CDS)` ⇒ "too_close", no context score.
- Grimson et al. 2007 (WebSearch snippets of the abstract/text; publisher PDF blocked): five context features — AU-rich flanks, cooperative spacing, 3' pairing to nt 13–16, **≥ 15 nt downstream of the stop codon**, **away from the centre of long UTRs** (positional least-squares model assumes equal effects from both ends).
- ViennaRNA 2.x (`import RNA`): `fold_compound.pf()` with `hc_add_up` over the site ⇒ Z_c/Z, dangles 0 and 2.

Defects & reference numbers:
1. **Duplex register** (FindTargetSites/CreateTargetSite): window was `mrna[Start .. Start+L−1]` (downstream), so miRNA nt 1 was aligned to the last base of that window. let-7a vs `GGGGGCUACCUCAGGGGG`: old window `CUACCUCAGGGGG`, seed reported unpaired; fixed window `GGGGGCUACCUCA`, alignment `||||||||:   :` (nt 1–8 paired), Score 0.97 (1.0 − 3×0.01), FreeEnergy −17.96 (stacking-only sum at the time; since MIRNA-PAIR-001 F11 the full Turner 2004 duplex energy: −11.67, ViennaRNA 2.8 eval_structure −11.4).
2. **AnalyzeTargetContext**: +0.3 bonus for mid-sequence sites (inverse of Grimson), unweighted AU count including the site, 15 %-of-length start threshold. Fixed to TargetScan weighted local AU, 15-nt stop-codon rule, end-proximity positional term (weights declared unfitted).
3. **CalculateSiteAccessibility**: Watson-Crick pair-density heuristic returned 0 for every test sequence (incl. sites ViennaRNA puts at 97–99 % unpaired). Now McCaskill Z_open/Z via `RnaSecondaryStructure.CalculateRegionUnpairedProbability` (W = 80 local context):

| Sequence | Site | Vienna d0 | Vienna d2 | Seqeron | Old heuristic |
|---|---|---|---|---|---|
| GGGGGCUACCUCAGGGGG | 5..12 | 1.872e-3 | 1.28e-4 | 1.282e-4 (3.225e-4 before B12 F4/F7) | 0 |
| GGGAAACCCAAAGGGUUUCCCAAGCUACCUCAAA | 23..30 | 0.993777 | 0.976954 | 0.975759 (0.972098) | 0 |
| AUGCUACCUCAAAAAAAAAAAAAAAAA | 3..10 | 0.993008 | 0.970119 | 0.967387 (0.963046) | 0 |

## WP-R5-1 update (2026-12-09): SA and `CalculateSiteAccessibility` are RNAplfold (B12 F28 landed)

Sources opened: `targetscan_70_context_scores.pl` `getSA_contribution` / `runRNAplfold_all_UTRs` (`RNAplfold -L 40 -W 80 -u 20`, row `utrStart + 7`, column 14); the kit's real RNAplfold input/output `TargetScan7_context_scores/RNAplfold_in_out/*.fa` and `*_lunp` (52 files, 2015) with the kit output `targetscan_70_context_scores_output.txt` (675 rows, `SA contribution` column); ViennaRNA 2.8 `RNA.pfl_fold_up(seq, u, W, L)` (python module); B12's `RnaSecondaryStructure.CalculateWindowedUnpairedProbabilities` (`pf_window.c` port, B12 F28).

**Change.** Context++ SA without a supplied value and `CalculateSiteAccessibility` use `CalculateWindowedUnpairedProbabilities(seq, 80, 40, u)[end][u − 1]` (W 80, L 40; library call u = 14; RNAplfold `-u 20` column l=14, for SA, the site length ≤ 80 for the public method; longer sites fall back to the whole-sequence canonical `CalculateRegionUnpairedProbability` because RNAplfold's `-u` cannot exceed W). Only the sub-sequence `[end − 79 − 2 .. end + 80 − u + 2]` is folded (the windows holding the region start in `[end − 79, end − u + 1]`; a window's partition function reads 2 nt outside a pair): equal to the whole-UTR result to 2e-14 on 1228 (site, UTR) cases (random UTRs 20/30/50/79/80/81/100/150/300/600/1200/1500 nt incl. rows 1..14 and the last rows; margin 0 → 3e-2, margin 1 → 1e-5). Cost: ≈ 10 ms per site (≈ 150 nt) versus 0.47 s for folding a 3-kb UTR whole.

**Numbers.**

| Case | Old (one 80-nt window) | New | ViennaRNA 2.8 `pfl_fold_up` / TargetScan RNAplfold |
|---|---|---|---|
| 181-nt UTR 8mer 31, log10 p | −0.86 | −1.975 | −2.010 |
| 295-nt UTR 8mer 268, log10 p | −0.67 | −3.21 | −3.19 |
| 295-nt UTR 8mer 41 / 6mer 85 / 7mer-m8 122 / 7mer-A1 176, p | (log10 −2.43 / −6.04 / −1.42 / −3.02) | 7.03e-3 / 6.39e-5 / 3.98e-3 / 2.13e-3 | 1.04e-2 / 6.39e-5 / 4.56e-3 / 2.75e-3 |
| `GGGGGCUACCUCAGGGGG` 5..12 (u 8) | 1.282e-4 | 1.284e-4 | 1.284e-4 |
| `GGGAAACCCAAAGGGUUUCCCAAGCUACCUCAAA` 23..30 | 0.975749 | 0.975749 | 0.976954 |
| `AUGCUACCUCAAAAAAAAAAAAAAAAA` 3..10 | 0.967373 | 0.967373 | 0.970119 |
| 200-nt random, site 100..107 | 0.098888 | 0.370703 | 0.419271 |
| `GAAAAUAAAC` 2..7 | — | — | 0.999703 |

**Real TargetScan RNAplfold output, all 675 kit rows** (library `SaContribution` with no supplied value, whole kit UTRs of 278-4587 nt, vs the kit's printed SA column): max |ΔSA| 0.0276, 266 rows equal to the printed 3 decimals; unpaired probability log10 difference |lib − kit|: median 0.049, p90 0.21, max 0.94 (the old estimate was up to 3). With the kit's own `_lunp` value supplied, every printed SA equals the kit (rounding to 3 dp). The residual difference is attributed (B12 F28 reports ≤ 0.0066 absolute against an NNDB-precision ViennaRNA) to ViennaRNA's default 0.1-rounded parameter file and the 2015 ViennaRNA version versus the library's NNDB-precision Turner tables; this attribution was not isolated here.

## WP-6 update (2026-11-25): fitted Grimson (2007) context score

`TargetSite.Score` / `AnalyzeTargetContext.ContextScore` no longer use the unfitted 1.0/0.52/0.32/0.15/0.10 weights and the 0.5/0.5 combination. Source: Grimson et al. 2007 Mol Cell 27:91 (WebSearch snippets: 3' pairing score = 1 point per contiguous pair at miRNA nt 13-16, 1/2 point elsewhere, -1/2 per nt offset beyond 2) and the TargetScan 5.0 code `targetscan_50_context_scores.pl` (kit `targetscan_50_context_scores.zip`, `www.targetscan.org/vert_50/vert_50_data_download/`, SHA-256 72e95029e7ea547d436619c778256327ceae1d2cb6c8c9ce7c644d5be8990c6c; terms as the other TargetScan kits): constants site type -0.310 / -0.161 / -0.099; local AU slope/intercept -0.64/0.365, -0.5/0.269, -0.42/0.236; position 0.000172/-0.07, 0.000091/-0.037, 0.000072/-0.032 (distance capped 1500); 3' pairing -0.0041/0.011, -0.031/0.067, -0.0211/0.046. The TargetScan 5.3 / 6.0 / 6.1 scripts were also read: 5.3 corrected the 5.0 AU defects (8mer coordinates incl. A1, short upstream window clipped); 6.x replaced the coefficients by Garcia 2011 and, in its own header, calls the 6mer values "probably wrong". Centered sites: Shin et al. 2010 Mol Cell 38:789 (abstract / reprint wording via WebSearch; the full text was not opened): lack perfect seed pairing and 3'-compensatory pairing, 11-12 contiguous WC pairs to the miRNA centre (nt 4-14 / 5-15 / 4-15 in the reprint wording).


---

## B13 F61 (2026-12-25): 3'-compensatory sites and the centered-site exclusion

Sources opened: Friedman et al. 2009 Genome Res 19:92 (PMC2612969; Results "Selective maintenance of 3'-compensatory sites", Fig. 3/4 and Table 1 legends, Methods 3'-pairing score): "A mismatch or G:U wobble must occur opposite miRNA seed nucleotides 2-7"; Table 1 = all 7mer and 8mer G:U wobble sites with 3'-pairing score >= 6.0 and branch length >= 1.0, mismatched 7mer/8mer with human score >= 7.0; enrichment analysis cut-off 4.0; "all experimentally validated examples ... centers on miRNA nucleotides 13-17 and extends to at least 9 contiguous Watson-Crick pairs ... corresponds to a 3'-pairing score >= 6.5"; bulged sites not conserved (excluded). Shin et al. 2010 (PMC2942757): class "lacks both perfect seed pairing and 3'-compensatory pairing". Agarwal 2015 eLife 05005 (PDF text): 3'-compensatory and centered sites both predicted by TargetScan 7 (data level). Not obtainable: Table 1 rows (image), TargetScan code for either class, Shin supplement.

---

## B13 F50 cross-reference (2026-12-22)

F50 (context++ SA and `CalculateSiteAccessibility` = windowed RNAplfold `-W 80 -L 40 -u`, B12 F28) is documented in the section "WP-R5-1 update (2026-12-09)" above, including the 675-row TargetScan kit oracle (max |dSA| 0.0276; 266/675 equal to the printed 3 dp), the ViennaRNA 2.8 `pfl_fold_up` cross-check (1228 cases, max |dp| 0.25, median log10 0.05) and the sub-sequence equivalence proof (margin 2 nt, max |d| 2.4e-14). It also applies to MIRNA-CONTEXT-001 (SA feature of the context++ score). Residual vs RNAplfold is attributed to the NNDB-only terms ViennaRNA lacks (B12 df404c71e; decomposed on the partition function, not re-run on the windowed unpaired probabilities).

## B13 F63 (2026-12-25): conservation filter of the 3'-compensatory finder and MCP wrappers

Source (re-opened for the numbers, PMC2612969 full text): Friedman et al. 2009 Table 1 legend, verbatim: "Listed are all 7mer and 8mer G:U wobble sites with 3'-pairing score >= 6.0 and branch length >= 1.0." Methods: the average phylogeny uses the branching structure of the UCSC 28-genome vertebrate alignments with branch lengths estimated by DNAML; Results: the 3'UTR analysis used the 22 non-fish genomes ("we extracted the human 3'UTRs and homologous regions from the 22 non-fish genomes"). Branch-length score = total branch length connecting the species with the sequence perfectly aligned (Methods; `ComputeBranchLengthScore`, F35).

Implemented (opt-in, default unchanged): `FindThreePrimeCompensatorySites(..., Func<TargetSite,double>? branchLengthScore, double minBranchLength = 1.0)` keeps sites with score >= threshold; `CreateAlignedSiteBranchLengthScorer` derives the score from an alignment + tree (reuses `ComputeBranchLengthScore`; no duplicate tree code). MCP: `find_three_prime_compensatory_sites` (alignment + newick / targetScanBin) and `analyze_hairpindex` (wrapper of F62, no logic).

Honest limits: (1) 1.0 belongs to Friedman's tree, which is not bundled; the TargetScan trees have another scale, so the threshold is a parameter. (2) The legend names the branch-length criterion for the G:U list; applying it to the mismatch list is our choice. (3) No Table 1 site list is retrievable (image), so the filter is validated by hand-derived edge sums, not against the paper's sites. (4) "Perfectly aligned" is read as the aligned letters spelling the site exactly (gaps between letters tolerated as in TargetScan's regex); no 14-nt masking.

