# Validation Report: MIRNA-CONTEXT-001 — TargetScan context++ Scoring

- **Validated:** 2026-06-25   **Area:** MiRNA
- **Canonical method(s):** `MiRnaAnalyzer.ScoreTargetSiteContextPlusPlus` (+ SA wiring via the windowed RNAplfold `-W 80 -L 40 -u` partition function (F50); PCT via Friedman 2009 Bls + sigmoid)
- **Stage A verdict:** ✅ PASS (2026-06-25) → 🟡 PASS-WITH-NOTES (B13 re-review 2026-11-25)
- **Stage B verdict:** ✅ PASS (2026-06-25) → FAIL→FIXED (B13 re-review 2026-11-25, F15–F18; see the last section)
- **State:** ✅ CLEAN (SA without a supplied value is the real windowed RNAplfold -W 80 -L 40 -u since F50; kit SA within 0.03 on 675/675 rows; exact value via `PlfoldUnpairedProbability`)

> **SUPERSEDED (2026-12-22, B13).** The sections from here to "Verdict & follow-ups" are the 2026-06-25 record: "Findings / defects: none", "No defect logged", "Stage B ✅ PASS · CLEAN", the 2026-06-25 SA (one McCaskill window, `CalculateRegionUnpairedProbability`), and the caller-supplied SPS / TA / Len_ORF / ORF8m / PCT parameters are history. B13 found and fixed F15-F18 (rounding / ceiling / `too_close`, Local_AU rounding, SA zero and 3'-end rules, Off6m non-overlap), then F32-F36 (TargetScan 7.0 PCT / TA / SPS tables bundled; ORF features and species-with-site derived) and F50 (windowed RNAplfold SA). Current state: see the B13 re-review sections at the end and `docs/algorithms/MiRNA/Target_Site_Prediction.md`.

## Authoritative sources opened THIS session

| # | Source | Retrieval |
|---|--------|-----------|
| 1 | Agarwal V, Bell GW, Nam JW, Bartel DP (2015) eLife 4:e05005, "Predicting effective microRNA target sites in mammalian mRNAs" (the context++ model: one MLR per site type; features site-type intercept, Local_AU, Min_dist, 3P_score, SA, sRNA1/sRNA8, PCT …). doi:10.7554/eLife.05005 | peer-reviewed model |
| 2 | `Agarwal_2015_parameters.txt` (TargetScan distribution) — the fitted coefficients + min/max per site type. `https://raw.githubusercontent.com/nsoranzo/targetscan/main/Agarwal_2015_parameters.txt` | curl, verbatim |
| 3 | `targetscan_70_context_scores.pl` — reference implementation: `getAgarwalContribution`, `getLocalAU_contribution`, `get_sRNA1_8_contributions`, `getSite8_contribution`, `getSA_contribution`, `get3primePairingContribution`, `getMinDist_weighted_contribution`, `get_len3UTR_weighted_contribution`, `getOffset6mer_weighted_contribution`/`getOffset6merSites`, `runRNAplfold_all_UTRs`. `https://raw.githubusercontent.com/nsoranzo/targetscan/main/targetscan_70_context_scores.pl` | curl, verbatim |
| 4 | `targetscan_70_BL_PCT.pl` — `calculatePCTthisBL` (Bls→PCT logistic). Same mirror. | curl, verbatim |
| 5 | Friedman RC, Farh KK, Burge CB, Bartel DP (2009) Genome Res 19:92 — branch-length score (Bls) definition. | model |

## Stage A — Description

**The context++ model.** Agarwal 2015 fits a separate multiple-linear-regression model for each
of the four canonical seed-match site types (8mer / 7mer-m8 / 7mer-A1 / 6mer). The score is the
SUM of an intercept plus per-feature `coeff × value` terms. `targetscan_70_context_scores.pl`
`getAgarwalContribution` confirms the exact arithmetic: features in
`{TA_3UTR, SPS, Local_AU, 3P_score, SA, Len_ORF, Len_3UTR, Min_dist, PCT}` are min-max scaled
`scaled = (raw − min)/(max − min)` then multiplied by the per-site-type coefficient; the indicator
features (`sRNA1A/C/G`, `sRNA8A/C/G`, `Site8A/C/G`) and the count features (`Off6m`, `ORF8m`) are
used **raw** (not scaled). Scaled values are **not** clamped to [0,1].

**Feature definitions confirmed against the perl:**
- *Intercept* — raw per-site-type term.
- *Local_AU* — `getLocalAU_contribution`: position-weighted A/U fraction over the 30 nt up- and
  downstream of the site; upstream weight `1/(i+1)` for 8mer(3)/7mer-m8(2), else `1/(i+2)`;
  downstream weight `1/(i+2)` for 8mer(3)/7mer-A1(1), else `1/(i+1)`; then min-max scaled.
- *sRNA1/sRNA8* — `get_sRNA1_8_contributions`: only scored when miRNA nt1 (resp. nt8) ≠ U; the
  indicator for the actual A/C/G is the coefficient (others 0).
- *Site8* — `getSite8_contribution`: only for 7mer-A1 and 6mer; identity of the target base
  opposite miRNA position 8 (`substr(subseqForAlignment,14,1)`; 0 when U).
- *SA* — `getSA_contribution`: `log10` of the unpaired probability of the 14-nt RNAplfold window
  (`-u` column 14) of the row 7 nt 3′ of the seed-match start → the 14-nt region centred on the
  match to miRNA nt 7–8 (eLife Fig 4A), then min-max scaled. Missing/zero plfold ⇒ contribution 0.
  **Update 2026-12-09 (B13 F50):** without a supplied value the library computes it with
  `RnaSecondaryStructure.CalculateWindowedUnpairedProbabilities(sub, 80, 40, 14)` (RNAplfold `-W 80 -L 40 -u`, B12 F28).
- *3P_score* — `get3primePairingContribution`: best single-gap-offset 3′-supplementary pairing run
  score (1.0 per pair in offset-adjusted positions 4–7, else 0.5; only runs ≥2; minus
  `max(0,(offset−2)/2)`), min-max scaled (min 1, max 3.5).
- *Min_dist* — `log10` of distance to the nearest 3′UTR end, min-max scaled.
- *Len_3UTR* — `log10` of the 3′UTR length, min-max scaled.
- *Off6m* — count of `first-6-of-revcomp(seed nt2-8)` occurrences in the 3′UTR, used raw.
- *SPS / TA_3UTR / Len_ORF / ORF8m* — require a seed-stability table / transcriptome / the ORF,
  i.e. data the library cannot derive from the miRNA+3′UTR alone. Caller-supplied (documented
  boundary), each computed FAITHFULLY (verbatim coeff × scaling) when supplied. **Update 2026-11-25
  (B13 WP-4/5, F33/F34):** TA/SPS now default to the bundled TargetScan `TA_SPS_by_seed_region.txt`
  (the table `targetscan_70_context_scores.pl` itself reads); Len_ORF/ORF8m are derived from an ORF
  sequence (`ContextPlusPlusInputs.OrfSequence`) as `targetscan_count_8mers.pl` does; **since then** the
  species with the site derive from an alignment (F35/F36) and SA from the windowed RNAplfold (F50, 2026-12-09), so only the ORF
  and the alignment remain inputs. See the section at the end.
- *PCT* — Friedman 2009 branch-length score (Bls) of the minimal subtree connecting the conserved
  species → PCT via `calculatePCTthisBL` `pct = b0 + b1/(1 + e^((0−b2)·BL + b3))` (truncate at 0),
  then min-max scaled by the Agarwal PCT coefficient. The per-family b0..b3 are in TargetScan's
  BL/PCT kit (`PCT_parameters/*_PCT_parameters.txt`, 111 seed families × 3 site types). **Update
  2026-11-25 (B13 WP-2, F32):** bundled verbatim (`MiRnaAnalyzer.TargetScanPctParameters.cs`) and used
  by default when the caller gives no row; a seed outside the table ⇒ PCT "NA" ⇒ contribution 0 (as
  TargetScan). The bin tree and the species-with-site list were still caller inputs at that date (F35/F36 later derive them from a UTR alignment and bundle the TargetScan trees).

**Coefficient byte-check (every row of `Agarwal_2015_parameters.txt` vs the C# constants):** all
22 rows match exactly — Intercept (−0.589 / −0.224 / −0.195 / −0.079), 3P_score, Len_3UTR, Len_ORF,
Local_AU, Min_dist, Off6m, ORF8m, PCT (−0.103/−0.048/−0.048/0.005, min 0, max 0.816/0.364/0.449/0.193),
SA (−0.115/−0.134/−0.077/−0.028, mins −4.356/−5.218/−4.23/−5.082, maxs −0.661/−0.725/−0.588/−0.666),
Site8A/C/G (7mer-A1 & 6mer only), SPS, sRNA1A/C/G, sRNA8A/C/G, TA_3UTR. Column order 8mer / 7mer-m8 /
7mer-A1 / 6mer in both. No coefficient transcription error.

**Independent cross-check (hand computation, recorded numbers):**
- 8mer all-G flanks: Local_AU = −0.254×((0−0.308)/(0.814−0.308)) = **0.154608695652174**;
  Min_dist (min 5) = 0.118×((log10 5 −1.415)/(3.113−1.415)) = **−0.049759446106213065**;
  Len_3UTR (len 18) = 0.310×((log10 18 −2.392)/(3.637−2.392)) = **−0.2830405810586145**;
  3P raw 0 = −0.040×((0−1)/2.5) = **+0.016**; Off6m 1× = **−0.020**; sRNA8G(8mer) = **+0.015**;
  intercept −0.589 ⇒ partial = **−0.7561913315126536** (since F33 + bundled TA 0.08265957446808503 and
  SPS 0.07037433155080215 ⇒ −0.6031574254937664).
- 6mer (miR-21 fixture) downstream-only A/U: fraction = **0.357142857142857**, Local_AU = **−0.005211141060198**.
- Supplied inputs (8mer): SPS(−8) = **0.11716577540106952**, TA(3.5) = **0.11424734042553189**,
  Len_ORF(1000) = **0.04503626943005184**, ORF8m(2) raw = **−0.236**.
- PCT: Bls{A,B}=3.0 → PCT = 1/(1+e⁻³) = **0.952574126822433**; 8mer contribution
  −0.103×(PCT/0.816) = **−0.120239136106263**. 7mer-m8 Bls{A,C}=7.0 → PCT = **0.999088948805599**,
  contribution −0.048×(PCT/0.364) = **−0.131747993249090**.

Every hand-computed number reproduced the corresponding test expectation EXACTLY. The min-max
scaling and "scale-these-only" feature set in `getAgarwalContribution` match the C#
`ScaledContribution`. The sigmoid in `calculatePCTthisBL` matches `PctFromBranchLength`.

Stage A **PASS** — feature definitions, coefficients, scaling, and site-type handling are all
confirmed against the eLife model + the parameter file + the perl reference.

## Stage B — Implementation

Code path: `src/.../MiRnaAnalyzer.cs` lines 486–1527 (`ScoreTargetSiteContextPlusPlus` and the
per-feature helpers).

- **Coefficients** (lines 619–709) match `Agarwal_2015_parameters.txt` byte-exact (verified above).
- **`ScaledContribution`** (1049) = `coeff×((raw−min)/(max−min))` (or `coeff×raw` when min==max),
  unclamped — matches the perl `getAgarwalContribution` scaled branch; the non-scaled features
  (sRNA1/8, Site8, Off6m, ORF8m) pass the value raw, matching the perl `else` branch.
- **Local_AU** (872): upstream/downstream walk, A/U test, the `1/(i+1)` vs `1/(i+2)` weight split
  per site type, division by `maxRaw`, then min-max scale — faithful port; 0/1-based coordinate
  mapping verified (utrUpStart = utrStart−31 ⇒ idx siteStart−1−i; utrDownStart = utrEnd ⇒ idx siteEnd+1+i).
- **sRNA1/sRNA8** (929/947): U-gate then A/C/G indicator → coefficient — matches the perl `ne "U"` gate.
- **Site8** (968): only 7mer-A1/6mer; reads the base opposite miRNA pos 8 (`mrna[Start−1]`); U-gate.
- **SA** (1000; superseded by F50, see below: the default is now the windowed RNAplfold, the text here describes the 2026-06-25 state):
  window-fit check; **plfold = `RnaSecondaryStructure.CalculateRegionUnpairedProbability`**,
  which is `Z_open/Z` from the Turner-2004 **McCaskill partition function** (`FillPartitionDp` with the
  window's bases forbidden from pairing) — **not** an MFE approximation (verified by reading
  RnaSecondaryStructure.cs §2645–2719). `log10`, then min-max scale. Window mapping (utrStart+7 row,
  L=14) matches `getSA_contribution`; out-of-fit ⇒ 0 + reported omitted (perl: missing plfold ⇒ 0).
- **3P_score** (1063): full port of `extractSubseqForAlignment`/`modifySubseqForAlignment`/
  `get3primePairingContribution` (reverse, base-code product Watson-Crick test, run scoring,
  offset penalty), min-max scaled. Two raw scores (4.5, 6) and the 8mer raw=6 fixture are
  documented as cross-checked against the perl run; the contribution arithmetic verified.
- **Min_dist / Len_3UTR / Off6m** (1277/1304/1324): single-isoform (AIR=1) ports; log10/raw + scale.
  Off6m pattern = first 6 nt of `reverse_complement(seed nt2-8)` (T→U) counted over the UTR — matches
  `getOffset6merSites`.
- **PCT** (1435/1506/1517): `ComputeBranchLengthScore` (Friedman 2009 connecting-subtree branch-length
  sum), `PctFromBranchLength` (verbatim sigmoid, truncate at 0), `PctContribution` (min-max scale).
- **Partial sum** (818) sums exactly the 15 realised contributions; `BuildOmittedFeatures` reports
  the honest residual (SA when window doesn't fit; PCT/SPS/TA/Len_ORF/ORF8m when not supplied).
- **Contract**: non-seed site types throw `ArgumentException` (770).

**Test-quality audit** (`MiRnaAnalyzer_TargetPrediction_Tests.cs` CTX-001…CTX-PCT-006, ~15 cases):
expected values are hand-derived from the parameter file + perl logic (per-test derivation comments),
not code echoes — I independently reproduced CTX-001/004/011 and all PCT cases and they match to the
last digit. Coverage: all four site types; intercept; Local_AU (zero-fraction and mixed-flank);
sRNA1 non-U branch; sRNA8 U-gate; Site8 (7mer-A1/6mer only); 3P_score (perl-verified raws);
Min_dist; Len_3UTR; Off6m (raw count, 1× and 2×); caller-supplied SPS/TA/Len_ORF/ORF8m and their
removal from the residual; SA computed from McCaskill (independent recompute, asserts ≠0 and not in
residual, and presence in the partial sum — so it would fail a wrong coefficient/window or an MFE
implementation); PCT (Bls on a worked tree, sigmoid, negative-truncation, per-site-type params,
removal from residual); invalid-site-type throw; honest-residual reporting. No green-washing
(no bare "no-throw"/tautology assertions on the numeric paths).

**Cross-verification:** see Stage-A numbers; all recomputed values equal the test expectations and
the parameter file.

**Findings / defects (2026-06-25):** none — **SUPERSEDED: B13 F15-F18 below found four defects in the very surface this section called verified.**

## Verdict & follow-ups

- **2026-06-25: Stage A ✅ PASS · Stage B ✅ PASS · State: ✅ CLEAN (Stage B SUPERSEDED: FAIL→FIXED by B13 F15-F18, F32-F36, F50).**
- The score is, by design, a PARTIAL context++ (the locally-computable subset + faithfully-computed
  caller-supplied features) as of the 2026-06-25 review. **History:** TA/SPS (F33), PCT b0..b3 / bin trees (F32/F36), Len_ORF/ORF8m from `OrfSequence` (F34), the
  species with the site from a multi-species alignment (F35) and the windowed RNAplfold SA (F50, 2026-12-09) were later bundled or derived. **State now:** the library cannot derive only
  the transcript ORF (or its two numbers) and the multi-species alignment / PCT evidence; whatever is missing is reported in
  `OmittedFeatures` — an explicit, documented boundary, **NOT** a limitation. The computable-subset coefficients + feature
  math verify byte-exact against Agarwal 2015 / the perl reference.
- SA derives from the validated McCaskill partition function (RNA-ACCESS-001), confirmed by source
  read — not an MFE proxy. Since F50 the default is the windowed RNAplfold (`CalculateWindowedUnpairedProbabilities`, -W 80 -L 40 -u).
- Full unfiltered `dotnet test Seqeron.sln -c Debug` green: Seqeron.Genomics.Tests 18762 passed /
  0 failed (all other projects pass; the empty Annotation.Tests project reports "no test available").
- No defect logged (2026-06-25; B13 logged F15-F18 etc.).

## Re-review 2026-11-25 (review campaign B13, F15–F18)

The 2026-06-25 pass compared formulas by reading the perl. This pass RAN it.

**Reference run.** `targetscan_70.pl` and `targetscan_70_context_scores.pl` (nsoranzo/targetscan main,
opened 2026-11-25) with perl 5.38.2. RNAplfold is not installed; a stub `RNAplfold` wrote the `_lunp`
file from ViennaRNA 2.8.0 `RNA.pfl_fold_up(seq, 20, 80, 40)` (end-indexed, checked: `up[i][l]` is the
stretch ending at i). Inputs: let-7a (`UGAGGUAGUAGGUUGUAUAGUU`), ORF length 1500, ORF 8mer count 1, AIR
100 over the whole UTR, PCT NA; TA/SPS from `TA_SPS_by_seed_region.txt` row GAGGUAG (−9.250 / −6.720 /
3.393). Two UTRs: a 295-nt one (8mer 41, 6mer 85, 7mer-m8 122, 7mer-A1 176, 8mer 268; 4 × CUACCU) and a
181-nt one (8mer 31, 6mer 82, 7mer-A1 125; 1 × CUACCU).

**Result.** With the RNAplfold value supplied (`ContextPlusPlusInputs.PlfoldUnpairedProbability`), every
printed contribution and the score of the 181-nt UTR equal the perl (8mer −0.742, 6mer −0.118, 7mer-A1
−0.257); `MiRnaAnalyzer_ContextPlusPlusTargetScanParity_Tests` locks all 14 columns. On the 295-nt UTR
the only differences are the two reference defects below (Off6m −0.080 vs −0.020; 6mer Site8 0.012 vs
0.015); with Off6m fixed in a copy of the perl (2 lines) the four non-6mer scores agree exactly
(−0.559, −0.355, −0.293, −0.675).

**Findings.**
- **F15** — no TargetScan score. The perl rounds every contribution to 3 decimals, rounds the sum,
  caps it at `$maxContextScore` (8mer −0.03, 7mer-m8 −0.02, 7mer-A1 −0.01, 6mer 0) and prints
  `too_close` for `utrStart < 15`. The library returned only the unrounded, uncapped sum. Fix: additive
  `ContextPlusPlusScore.ContextScore` (`double?`). Example: 7mer-A1 125 unrounded −0.2580, TargetScan −0.257.
- **F16** — Local_AU fraction not rounded. `getLocalAU_contribution` applies `sprintf("%.3f")` to the
  fraction before scaling. Fixed (up to 2.5e-4 per site); two tests re-locked by hand derivation.
- **F17** — SA. (a) The estimate (one 80-nt McCaskill window, no span limit) is not RNAplfold
  (`-L 40 -W 80` averages every 80-nt window holding the region, 40-nt span). log10 p, estimate vs
  RNAplfold: 8mer 31 −0.86 vs −2.01, 6mer 85 −6.04 vs −4.19, 7mer-m8 122 −1.42 vs −2.34, 8mer 268 −0.67
  vs −3.19. A window average with span 40 reproduces RNAplfold to ≤ 0.07 log10 (ViennaRNA), but the
  canonical partition function has no span limit (RNA-STRUCT request); the canonical partition function
  also differs from ViennaRNA on 80-nt windows by factors up to 30. Fix: opt-in
  `PlfoldUnpairedProbability` (exact TargetScan SA); estimate documented as an approximation. (b) A zero
  probability now contributes 0 (perl `! $plfold`). (c) A site within 7 nt of the 3' end reads the last
  `_lunp` row (`grep -A7 | tail -1`) instead of being omitted.
  **(a) superseded by F50 (2026-12-09):** B12 F28 added the span-limited windowed partition function; the default SA is now
  `CalculateWindowedUnpairedProbabilities(sub, 80, 40, 14)` (the "estimate" and the "RNA-STRUCT request" above are closed; see
  `docs/Validation/review-2026-09/B13.md` F50). Kit SA within 0.03 on 675/675 rows.
- **F18** — Off6m counted overlapping occurrences; the perl `/g` regex counts non-overlapping ones
  (`ACACACACACAC` → 2, not 4). Fixed. Reference defect, not reproduced: the public perl matches against
  `$utr_seq{$transcriptID}` (a hash reference) and stores the list in scalar context, so its Off6m is 1
  for every site.
- Reference defect, not reproduced (no finding): Site8 for 6mer sites reads `substr($subseq, 14, 1)` of a
  22-nt subsequence padded with two N's, i.e. the base two positions 5' of the one opposite miRNA nt 8;
  the library reads the base Agarwal 2015 defines.

Coefficients re-checked against `Agarwal_2015_parameters.txt` (all 22 rows equal). Unchanged and
confirmed by the run: intercept, 3P_score (5/5 sites), Min_dist, Len_3UTR, sRNA1/8, Site8 (7mer-A1),
TA, SPS, Len_ORF, ORF8m.

## Re-review 2026-11-25, WP-4/5 (B13 F33, F34): TA/SPS bundled, ORF features from the ORF sequence

**Sources opened.** Official kit `TargetScan7_context_scores.zip` (www.targetscan.org/vert_70/vert_70_data_download/,
linked from the vert_70 data-download page; SHA-256 bc79560d…118e): `TA_SPS_by_seed_region.txt` (identical to the
nsoranzo mirror, SHA-256 d39a045c…8620, 16 384 rows = every 7-mer over ACGU in A<C<G<U order),
`targetscan_count_8mers.pl` (also on nsoranzo main), `targetscan_70_context_scores.pl` 7.02 (adds only `uc()` of the
mature miRNA vs the mirror), `README_CONTEXT_SCORES_70.txt`, ORF sample files and the sample output
`targetscan_70_context_scores_output.txt` (675 rows).

**How TargetScan keys them.** `read_TA_SPS`: column 1 = seed region, `$garcia{3|2}{seed}{SPS}` = column 2 (8mer,
7mer-m8), `$garcia{1|4}{seed}{SPS}` = column 3 (7mer-1a, 6mer), `$garcia{seed}{TA}` = column 4; `readTargets` looks
them up with `substr($matureMiRNA, 1, 7)` and uses 0 when the row is missing. `targetscan_count_8mers.pl`: per ORF
row, gaps `-` and `.` removed, T→U, length = `length $sequence`; site = `reverse_complement(seed) . "A"`, counted with
`while ($sequence =~ /$site/gi)` (case-insensitive, non-overlapping, sense strand); the context script uses log10 of
the length (0 for 0) and the raw count (0 when absent).

**Fix.** Generated `MiRnaAnalyzer.TargetScanTaSps.cs` (script `gen_ta_sps_table.py`: three column strings of the
exact decimal text, parsed once; header with URL, rows, SHA-256, citations). `TryGetTargetScanTaSps` (+
`TargetScanTaSpsSeedRegionCount`) and `ScoreTargetSiteContextPlusPlus` use it when `Sps`/`Ta` are null (caller value
overrides per feature). New `ContextPlusPlusInputs.OrfSequence` (additive, last positional parameter) and public
`CountTargetScanOrf8merSites`; `OrfLength`/`Orf8mCount` still override. Off6m and ORF8m share one non-overlapping
counter. `ComputeTa3Utr` unchanged (Garcia's from-scratch TA).

**Oracle.** (1) Kit output, all 675 rows (158 distinct miRNA × site type): TA and SPS contributions from the bundled
table equal the printed columns. (2) Kit ORF rows (FNDC3A 9031, LPHN1 9606/10090/9031, CDC2L6 9606; aligned, gapped,
lower case): lengths and 8mer counts equal the shipped `*.lengths.txt` / `ORF_8mer_counts_sample.txt` (re-running the
count script reproduces both files byte-for-byte) for all 14 family seeds; the Len_ORF / ORF8m columns of all 91
distinct output rows of those genes are reproduced. (3) Worked example (181-nt UTR): count script on a synthetic gapped
ORF → 1500 nt / 1 8mer; the perl context run on those files prints the same rows as before; the library with only
`OrfSequence` + the RNAplfold value (no TA/SPS/ORF numbers) reproduces all 14 columns and −0.742 / −0.118 / −0.257.
A second ORF (2535 nt, 3 8mers) → perl Len_ORF/ORF8m 0.131/−0.354, 0.019/−0.180, 0.042/−0.174, scores −0.929,
−0.231, −0.358: equal. Non-overlap: AUUUUUUA in `…AUUUUUUAUUUUUUA…auuuuuua…ATTTTTTAG` → 3 (script) = library.

**Remaining caller inputs (state at WP-4/5; later narrowed by F35/F36 and F50: the species with the site and the bin tree derive from a UTR alignment, the SA is computed by default).** Only the PCT alignment evidence (bin tree + species with the site) and, for TargetScan's
exact SA, the RNAplfold value (optional since F50: the default is the windowed RNAplfold -W 80 -L 40 -u; see F17/F50). With an
ORF sequence, the RNAplfold value and a conservation input, `OmittedFeatures` is empty.
**Update 2026-12-09 (F50):** the span-limited partition function is no longer blocked (B12 F28 landed); without a supplied value the
library's SA is the windowed RNAplfold (all 675 kit rows: max |dSA| 0.0276, 266/675 equal to the printed 3 dp; log10 p median 0.049);
`PlfoldUnpairedProbability` stays as the exact-TargetScan override.

