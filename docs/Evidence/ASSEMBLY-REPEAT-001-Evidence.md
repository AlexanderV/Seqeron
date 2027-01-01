# Evidence Artifact: ASSEMBLY-REPEAT-001

**Test Unit ID:** ASSEMBLY-REPEAT-001
**Algorithm:** Assembly repeat analysis (`GenomeAssemblyAnalyzer.FindRepetitiveRegions`, `FindTandemRepeats`, `CalculateRepeatContent`, `RepeatAnnotation`; MCP `find_repetitive_regions`, `find_tandem_repeats`, `repeat_content`) and the linguistic-complexity routing of `CalculateLocalQuality`
**Date Collected:** 2026-11-25 (B10 sweep U3)

---

## Online Sources

### NCBI C++ Toolkit — WindowMasker (`src/algo/winmask`, ncbi/ncbi-cxx-toolkit-public master)

**URL:** https://raw.githubusercontent.com/ncbi/ncbi-cxx-toolkit-public/master/src/algo/winmask/{seq_masker.cpp, seq_masker_window.cpp, seq_masker_score_mean.cpp, win_mask_gen_counts.cpp} and `include/algo/winmask/seq_masker_window.hpp`
**Accessed:** 2026-11-25 (curl, neutral User-Agent; files read in full)
**Authority rank:** 3 (reference implementation of Morgulis et al. 2006, Bioinformatics 22:134; the paper itself was not opened)

**Key Extracted Points:**

1. `CSeqMaskerWindow::FillWindow`: a window of `window_size` letters must consist of A/C/G/T only (`LOOKUP` 1..4; any other letter, including lower case and N, resets `iter`); `Advance` refills when it meets such a letter → only all-ACGT windows are scored.
2. `CSeqMaskerScoreMean`: score = `sum / num` over the window's `num = window_size − unit_size + 1` units (unsigned integer division).
3. `CSeqMasker::DoMask` (first pass; trigger = mean, so `ts = s`): `s < textend` closes an open interval when `window.Start() > cend`; `s ≥ textend` and `ts < cutoff` keeps the interval connected (`Start() > cend + 1` closes it, else `cend = window.End()`); `ts ≥ cutoff` opens or extends it (`start = Start()`, `cend = end = End()`). Intervals are `[start, end]` inclusive, 0-based.
4. `win_mask_gen_counts.cpp`: counting walks each sequence, resets on an ambiguous letter, and increments `counts[unit]` when `unit ≤ runit` and `counts[runit]` when `runit ≤ unit` → canonical (both-strand) counts; a self-complementary unit satisfies both tests and is incremented twice per occurrence.
5. `T_threshold` / `T_extend` are taken from percentiles of the unit-count distribution; the merge pass (`merge_pass`) and discontiguous units are optional extras (both implemented opt-in, R1-WP10 / R1-WP11).

### RepeatMasker — `ProcessRepeats` (rmhubley/RepeatMasker master)

**URL:** https://raw.githubusercontent.com/rmhubley/RepeatMasker/master/ProcessRepeats
**Accessed:** 2026-11-25 (curl; `generateTableOutput` and the aggregate-statistics loop read)
**Authority rank:** 3

1. `.tbl` header: "bases masked: n bp (p %)", `p = maskedlength / totseqlen · 100`; `maskedlength` is the length of the masked sequence (`maskSequence`) or the aggregated `annotatedlength`.
2. Aggregation loop comment: "Define length of coverage based on possibly overlapping fragments": annotations are walked in query order; an annotation overlapping the previous one on the same sequence contributes only the bases beyond the previous end (`length = End − Start + 1 − (pastEnd − Start + 1)`), a contained one contributes no bases ("Allow it to contribute to annotation count but don't count it's bases"); the length is added to the annotation's class (`totlength{class}`) and to `annotatedlength` → every base counted once, class lengths add up to the total.

### Tandem Repeats Finder — Benson 1999 (NAR 27:573) / TRF 4.10.0

Opened earlier in this project: docs/Evidence/REP-APPROX-001-Evidence.md (TRF 4.10.0 README + compiled TRF parity: 99.8–100 % of rows identical on 700 random sequences). `RepeatFinder.FindApproximateTandemRepeats` is that implementation; **the TRF source was not rebuilt in this session** (the sandbox refused to build the cloned AGPL source), so TRF-level parity is inherited from REP-APPROX-001 and complemented by an independent scorer below.
TRF's definitions used: consensus pattern, copy number (aligned consensus columns / consensus size), "percent matches between adjacent copies", alignment score (match 2, mismatch −7, indel −7), Minscore 50, MaxPeriod ≤ 2000.

### Linguistic complexity — canonical `SequenceComplexity` (Troyanskaya et al. 2002; Orlov & Potapov 2004; Rosalind LING)

Defined in docs/Evidence of the complexity unit; LC = Σ V_i / Σ min(a^i, N − i + 1), m = 10, a = 4 extended by any other symbol (e.g. N). The private routine removed here (distinct 4-mers / min(valid 4-mers, 256), N-words skipped) is not a published measure.

---

## Reference numbers (oracles in `tools/review/oracles/B10/`, `python3 -I`)

### WindowMasker port (`repeat_windowmasker_oracle.py`)

Literal port of `FillWindow`/`Advance`, the mean score, `DoMask` first pass and the canonical counting of `win_mask_gen_counts.cpp` (double increment of palindromes). 3000 random cases (seed 1; k ∈ {3..8, 15}; W = k..k+40; T_threshold 1–6, T_extend 1..T; 1–3 sequences with planted repeat motifs and reverse-complement copies, N/R/Y/n symbols, lower case; forward-only and both-strand counting) → 9391 regions, C# `FindRepetitiveRegions` identical on **3000/3000** cases. 14 of them are locked as `WindowMaskerOracle` fixtures.
Hand values: (CAG)×200, k 6, T 3, W 60 → [0, 599], copies 199; ACGTACGT×100, k 8, W 50 → [0, 799], copies 398 (self-complementary unit: 199 × 2 strands); ACGTG, ACGTG, CACGT with k = W = 5 → no region forward-only, three regions with copies 3 on both strands.

### TRF alignment score (`repeat_trf_wdp_oracle.py`)

Independent cyclic wraparound DP (local alignment of the sequence against unlimited copies of the reported consensus, 2/−7/−7). 400 random flanked arrays (period 2–25, 4–25 copies, substitution 0–15 %, indel 0–5 %): 348 reported by TRF; the best repeat's alignment score equals the independent score in **346/348**; the two others have consensus size 21 and 24 (> 20: TRF's narrow-band WDP, expected to be ≤ the full DP: 265 vs 269, 229 vs 233).
Hand values (all reproduced): (AT)×30 → [0, 59], AT, 30 copies, 100 %, score 120; (CAG)×30 → score 180; (ATG)×7·ATC·(ATG)×7 → [0, 44], 15 copies, 40/42 = 95.238 % matches, score 2·44 − 7 = 81; ACGTGCATTG·(CAG)×9·TGCATC → [9, 36] GCA, 28/3 copies, score 56; (CAG)×15 + 12 N + (CAG)×15 bridged into one repeat (−84 < +90), with 40 N split into [0, 44] and [85, 129].

### Linguistic complexity

300 random windows (A, AC, ACGT, ACGTN alphabets, length 1–200): independent Python Σ V_i / Σ min(a^i, N−i+1) equals `SequenceComplexity.CalculateLinguisticComplexity` on **300/300** (tolerance 1e-12). Hand: "ACGTACGT" → 26/32 = 0.8125 (old private 0.8); poly(A) 500 → 10/3301 (old 1/256); "ACNGT" → 1.

### Repeat content

Per-base marking oracle (annotation first in (start, input order) owns the base): 2000 random annotation sets (1–3 sequences, 3 classes, overlaps and containment) → total, percentage, class lengths and class sum identical (in-test oracle `CalculateRepeatContent_RandomAnnotations_MatchPerBaseOracle`).

---

## Findings (B10 F48–F53)

- **F48** `FindRepetitiveRegions`: unsourced window heuristic (window step `windowSize/10`, "more than `windowSize/(2k)` high-copy k-mers", region end = start of the first non-repetitive window − 1, so ends overshot/undershot the evidence) replaced by the WindowMasker masking model (source 1–3). `bothStrands` (default, WindowMasker) and `extendCopies` options.
- **F49** `FindRepetitiveRegions` N rule: private loops skipped only windows containing `N` — a window with R/Y/other IUPAC or `-` was counted as a distinct k-mer. Now `KmerAnalyzer.CountKmers` with `AcgtOnly` (Jellyfish / WindowMasker rule): any non-ACGT symbol excludes the unit and the window (B06 request, DUP_MAP).
- **F50** `FindTandemRepeats`: unsourced model (first copy as the unit, ≥ 80 % identity per following copy, substitutions only, no scoring, integer copies, 8-bp (AT)×4 reported) replaced by Tandem Repeats Finder via `RepeatFinder.FindApproximateTandemRepeats`; B04's "legitimately different" is not borne out — the 80 % rule has no source (TRF reports by alignment score ≥ 50 with indels allowed). `Copies` is now `double` (TRF copy number), `Unit` the TRF consensus, `Purity` TRF percent matches / 100, new `minScore`.
- **F51** `CalculateRepeatContent`: overlapping/contained annotations were summed twice (repeat content could exceed 100 %); now RepeatMasker's once-per-base accounting; negative/inverted intervals, negative genome length and more masked bases than genome bases rejected; null throws `ArgumentNullException`.
- **F52** `CalculateLinguisticComplexity` (private, backing `CalculateLocalQuality.Complexity`): unsourced single-k ratio replaced by canonical `SequenceComplexity.CalculateLinguisticComplexity` (m = 10, N as an extra symbol). Behaviour change: window complexity values (and thus `FindSuspiciousRegions` low-complexity scores, sweep U5) change; locked tests updated with oracle values.
- **F53** `FindRepetitiveRegions` with `windowSize` < 10 never advanced (`i += windowSize / 10` = 0): infinite loop. Gone with the rewrite; `windowSize` ≥ `kmerSize` is validated eagerly.

## Deviations kept (documented)

WindowMasker: discontiguous units opt-in since R1-WP11 (own counting rule, see the R1-WP11 addendum); the merge pass is opt-in since R1-WP10 (T_threshold / T_extend counts remain the default; percentile derivation and T_low/T_high are opt-in since R1-WP9, below). TRF: `minCopies` is an additional library filter (TRF itself reports ≥ 1.9 copies; 0 or 1 = no extra filter, TRF's own output, R1-WP10). Repeat content: RepeatMasker's order is (start asc, end desc, score desc); `RepeatAnnotation` has no score, so only exact (start, end) ties fall back to input order (R1-WP9).

## R1-WP1 addendum (2026-11-25): ASCII fold (A15-7, A11-6)

Sources opened: `Infrastructure/SequenceCase.cs` remarks (ASCII-only fold; B01 F21), `SequenceExtensions.IsValidDna` (IUPAC-IUB unambiguous DNA = Biopython `unambiguous_dna_letters`). `IsAcgt(span)` vs `IsValidDna(span)` differ only for lower-case input, which `FindRepetitiveRegions` has already upper-cased. Non-ACGT (incl. non-ASCII) symbols make a WindowMasker unit invalid exactly as `N` does (tests compare the result with the `N` variant). Note: `CalculateLocalQuality` passes the window to `SequenceComplexity.CalculateLinguisticComplexity`, which folds with `ToUpperInvariant` itself (B04 file, left as is; cross-batch note in the WP report).


## R1-WP9 addendum (2026-12-02): WindowMasker percentile thresholds + T_low/T_high (A12-1), class-overlap rule (A12-5)

### Sources opened (raw.githubusercontent.com, neutral User-Agent, read in full for the quoted parts)
- ncbi/ncbi-cxx-toolkit-public master `src/algo/winmask/win_mask_gen_counts.cpp` (`operator()`, `process`), `seq_masker_ostat.cpp`, `seq_masker_ostat_opt.cpp`, `seq_masker_istat_ascii.cpp` (`at`, parameter parsing), `seq_masker_istat.hpp`, `win_mask_config.cpp` (`th( "90,99,99.5,99.8" )`, options `t_*_pct`, `set_t_low/high`), `seq_masker.cpp`, `seq_masker_score_mean.cpp`.
  1. Distribution: `process()` counts canonical units; per distinct unit `ecodes += (u == rc(u)) ? 1 : 2`; `score_counts[min(count, max_count=500) - 1] += same weight` (counts >= 500 share the last bin; `min_count` = 1 in the first pass so offset = 0).
  2. Percentiles: after cumulating, `current = 100.0 * (score_counts[i-1] + offset) / total_ecodes` for i = 1..500 and `if (previous < th[j] && current >= th[j]) index[j] = i` for th = "90,99,99.5,99.8" -> `t_low, t_extend, t_threshold, t_high` (written by `setParam`).
  3. Unit score (`CSeqMaskerIstatAscii::at`): `res = count; if (res == 0 || res < t_low) return use_min_count; return res > t_high ? use_max_count : res;` with `use_min_count = (t_low + 1) / 2` and `use_max_count = t_high` unless `-set_t_low` / `-set_t_high` give them. `DoMask` is unchanged: its window score is the mean of these unit scores.
- Dfam-consortium/RepeatMasker master `ProcessRepeats`: `_sortByNameBeginEndrevSWrev` (name, start ascending, end **descending**, score descending) and the `generateOutput` coverage loop ("Define length of coverage based on possibly overlapping fragments": `pastAnnot` = last non-contained annotation; length rules as in F51; `$CN =~ s/\?$//` before `totlength{$CN} += $length`).

### Oracles (`tools/review/oracles/B10/`, `python3 -I`)
- `repeat_windowmasker_pct_oracle.py` (imports the first-pass port): literal transcription of 1-3 above. 5 seeds x 3000 random multi-sequence cases (k 3-8/15, planted forward/reverse-complement repeats, N/R/Y, lower case, random sorted percentile sets incl. the NCBI defaults, optional use_min/use_max overrides, clamp on/off): derived thresholds identical on **15000/15000**, masked regions + copies identical on **15000/15000** (about 41000 regions; 4 cases without any countable k-mer -> `InvalidOperationException` from the helper, empty result from `FindRepetitiveRegions`). 8 fixtures (seed 11) locked in `GenomeAssemblyAnalyzer_WindowMaskerPercentiles_Tests.PercentileThresholds_AndScoreClamping_MatchWindowMaskerOracle`.
  Hand values: histogram {1:90, 2:5, 5:5} -> (t_low 1, t_extend 5, t_threshold 5, t_high 5), percentiles 50/95/96/100 -> (1, 2, 5, 5); {1:1, 700:1} -> 500 for the defaults; k = 4 "AAAC" + "ACGT" (units AAAC, GTTT count 1; palindrome ACGT count 2, weight 1) -> {1:2, 2:1}: percentiles 50/60/66/70 -> (1, 1, 1, 2) (66.67 % reached at 1); (CAG)x200, k 6 -> 198 for percentiles 10..40.
- `repeat_content_oracle.py`: transcription of the `ProcessRepeats` sort + coverage loop (+ optional `?` stripping): **9000/9000** random annotation sets (seeds 7, 2, 3; 1-3 sequences, classes LINE/SINE/LTR/LINE?/DNA, overlap/containment/equal starts) — total and per-class lengths identical to `CalculateRepeatContent`.

### Findings
- **A12-1 implemented (opt-in):** `WindowMaskerOptions` (percentile T_threshold/T_extend/T_low/T_high, explicit T_low/T_high counts, use_min/use_max), `FindRepetitiveRegions(..., options)`, public helpers `ComputeWindowMaskerThresholds(sequences, k, percentiles...)` and `ComputeWindowMaskerThresholds(histogram, percentiles...)`, `WindowMaskerThresholds`, `WindowMaskerOptions.NcbiDefaults`. Default behaviour unchanged (options null = counts as before). With `bothStrands = false` the distribution is that of the forward k-mers (one entry each; extension, WindowMasker is canonical only). Counts are those of the input itself (WindowMasker builds them in a separate `-mk_counts` run, normally on a whole genome).
- **A12-5 aligned to the source:** the old rule credited an overlap to the first annotation in (start, input order); RepeatMasker sorts (start, **end descending**, score): at equal starts the longer annotation is credited and the shorter, contained one gets 0 (e.g. LINE 0-9 then SINE 0-99 -> old LINE 10 / SINE 90, now SINE 100 / LINE 0; totals were always identical). New opt-in `groupUncertainClasses` (`X?` counted as `X`). `RepeatAnnotation` carries no score, so exact (start, end) ties keep input order (RepeatMasker: higher score first).


## R1-WP10 addendum (2026-12-03): WindowMasker merge pass (A12-2), TRF parameters (A12-4), per-position Substring (A12-6)

### Sources opened (raw.githubusercontent.com, neutral User-Agent)
- ncbi/ncbi-cxx-toolkit-public master `src/algo/winmask/seq_masker.cpp` (`CSeqMasker::DoMask` merge block, read in full: `mitem` construction, the `count`/`ii`/`j`/`k`/`l` iterator loop with `can_go_left/right`, `ravg >= lavg`, `Merge`, unconditional `abs_merge_cutoff_dist` loop), `win_mask_config.cpp` (`merge_pass( false )`, `merge_cutoff_score( 50 )`, `abs_merge_cutoff_dist( 8 )`, `mean_merge_cutoff_dist( 50 )`, `merge_unit_step( 1 )`); `seq_masker_score_mean_glob.cpp`, `seq_masker_window_ambig.cpp`, `seq_masker_istat_ascii.cpp` (ambiguity unit = smallest count) as transcribed by the previous session into the oracle.
- TRF 4.10.0 README / Benson 1999 (already recorded for REP-APPROX-001): command line `trf File Match Mismatch Delta PM PI Minscore MaxPeriod`, recommended `2 7 7 80 10 50 500`; PM 80 or 75.

### A12-2 merge pass
`WindowMaskerOptions.MergePass` (default false as `merge_pass`), `MergeCutoffScore` 50, `AbsMergeCutoffDistance` 8, `MeanMergeCutoffDistance` 50, `MergeUnitStep` 1 (1..255). Rule (`DoMask`): masked intervals and the gaps between them (`[end - unit + 2, next.start + unit - 2]`) get an average unit score (`mitem`: running mean of the unit scores of a window sliding to the interval end, truncated to an integer; unit with a non-ACGT base = ambiguity unit = score of the rarest unit); `MergeAvg` weights masked/gap/masked by their unit counts; neighbours within `mean_merge_cutoff_dist` merge when the average is >= `merge_cutoff_score` (better side first, chains through `count`); then intervals with `end + abs_merge_cutoff_dist >= next.start` merge unconditionally.
Oracle `tools/review/oracles/B10/repeat_windowmasker_merge_oracle.py` (literal port, std::list iterator semantics emulated): **1800 random cases (6 seeds x 300; k 3-8, windows k..k+20, N/R/Y/lower case, both strands, T_low/T_high clamps, merge_cutoff 1-50, abs 0-20, mean 0-120, unit step 1-3; 7860 regions, about 60 % of the cases changed by the merge) -> 0 mismatches vs C#**. Default-off result identical to before (existing 3000-case parity unchanged). Locked rows: `FindRepetitiveRegions_MergePass_MatchesWindowMaskerOracle` (6 rows, NCBI defaults in the first three, unit step 2 and 3).

### A12-4 TRF parameters
`FindTandemRepeats(..., TandemRepeatsFinderParameters? trfParameters = null)`; MCP `match`, `mismatch`, `indel`, `matchProbability` (PM 80/75), `indelProbability` (PI 1..100), `minScore`, `maxUnitLength` (= MaxPeriod), `keepRedundant`. Validation = `TandemRepeatsFinderParameters.Validate` (TRF limits). Oracle `repeat_trf_wdp_oracle.py gen|verify`: 300 random arrays x non-default (Match/Mismatch/Delta) sets 2/3/3, 2/5/5, 1/3/3, 3/7/7, 2/7/7, 2/4/6: **237/237 reported repeats (consensus <= 20) have the oracle WDP score under the same parameters**. No compiled TRF binary is available in this environment (the REP-APPROX-001 binary parity was done in an earlier session); the C# path is a pure delegation, locked by `FindTandemRepeats_TrfParameters_MatchRepeatFinderWithSameParameters` (4 sets incl. PM 75 / PI 20). `minCopies` semantics: filter `Copies >= minCopies`; 0 and 1 are identical (no TRF repeat has < 1 copy) = TRF's own output.

### A12-6
`FindRepetitiveRegionsCore` has no per-position `Substring` (grep: the remaining `Substring` calls are in unrelated methods; fixed in R1-WP1, F63).

## R1-WP11 addendum (2026-12-03): WindowMasker discontiguous units (A12-3)

### Sources opened (raw.githubusercontent.com ncbi/ncbi-cxx-toolkit-public master, neutral User-Agent, read in full)
`src/algo/winmask/seq_masker_window_pattern.cpp` + `include/algo/winmask/seq_masker_window_pattern.hpp`, `seq_masker_window_pattern_ambig.cpp`, `seq_masker_window.cpp`, `seq_masker_window_ambig.cpp`, `seq_masker.cpp` (constructor `arg_discontig`/`arg_pattern`, `DoMask` first pass and merge block, `mitem`), `seq_masker_util.cpp` (`BitCount`), `win_mask_config.cpp`, `win_mask_gen_counts.cpp`, `seq_masker_istat_ascii.cpp`, `seq_masker_ostat*.cpp`, `win_mask_counts_converter.cpp`.
1. `CSeqMaskerWindowPattern::MakeUnit(ustart)`: for i = 0..unit_size-1 and bit i of `pattern` **clear**, letter = `LOOKUP[data[ustart+i]]`; a non-ACGT letter at such a kept position makes the unit invalid; `result = ((result<<2)&unit_mask) + letter-1` (first kept position most significant); `unit_mask` covers `unit_size - BitCount(pattern)` letters. So bit i set = position i of the span is skipped.
2. `FillWindow`: `NumUnits() = (window_size - unit_size)/unit_step + 1` units from consecutive span starts; an invalid unit restarts the window at `wstart + window_step`; `end = last unit end`, `start = end - window_size + 1`; `Advance(step)` = `FillWindow(start + step)`.
3. `CSeqMasker::DoMask`: `nbits = discontig ? BitCount(pattern) : 0; unit_size = ustat->UnitSize() + nbits` (UnitSize = letters kept = the count-table unit size), used for the window, the merge block (`nstart = end - unit_size + 2`, `MergeAvg`) and `mitem`; first-pass scoring/masking unchanged. `mitem` uses `CSeqMaskerWindowPatternAmbig` (invalid unit -> `ambig_unit`, loop `end < data.size()`).
4. **Not in the toolkit:** `win_mask_config.cpp` hard-codes `discontig( false ), pattern( 0 )` (no command-line option) and `win_mask_gen_counts.cpp` / `seq_masker_ostat*` contain no pattern handling; the pattern API of `CSeqMasker` is only reachable programmatically with an externally built count table. The count rule for pattern units is therefore Seqeron's declared extension: strand-pooled counts (windows of the forward strand + windows of the reverse-complement strand), one entry per distinct observed unit in the percentile distribution. For a mask without `0` this equals the toolkit's canonical `F(u)+F(rc u)` and ecode weights (oracle `selfcheck`, 1500 random contiguous cases: regions and thresholds identical to the earlier oracles).
5. `CSeqMaskerWindowPatternAmbig::FillWindow` computes `end -= unit_step; end += (window_size - unit_size) % unit_step; start = end - window_size + 1` after filling `iter < NumUnits && end < data.size()` units; with `merge_unit_step > 1` a window cut by the end of the data gets a `start` smaller than the previous one, so `Advance(step) = FillWindow(start + step)` returns to the same state and `while( window->End() < end )` of `mitem` never terminates (the contiguous `CSeqMaskerWindowAmbig` does not have this defect). The oracle detects it as a non-terminating loop; `FindRepetitiveRegions` throws `InvalidOperationException` in exactly these cases (identical on every random case).

### Implementation
`WindowMaskerOptions.Pattern` (string, `1` used / `0` skipped; the toolkit bit set is the inverse, `WindowMaskerOptions.FromNcbiPattern(uint, unitSize)` converts), used by `FindRepetitiveRegions` (the `kmerSize` argument is ignored when given), `ComputeWindowMaskerThresholds(sequences, k, ..., pattern)` and MCP `find_repetitive_regions` parameter `pattern`. A mask without `0` is routed to the contiguous implementation. Private: `UnitShape`/`UnitModel` (span, per-sequence unit scores, histogram, minimum count), `CountPatternUnits` (span-based dictionary lookup, no per-position strings), `PatternUnitScores`, `PatternItemAvg` (literal `PatternAmbig` + `CSeqMaskerScoreMeanGlob`, uint32 arithmetic). The contiguous path is unchanged (all earlier oracles/tests unchanged).

### Oracle
`tools/review/oracles/B10/repeat_windowmasker_pattern_oracle.py` (literal transcription of 1-3 and 5; imports the first-pass/merge/percentile oracles for the shared logic): `gen` -> cases/expected JSON, `selfcheck` -> all-ones pattern equals the contiguous oracles. Random cases: pattern length 2-12 with at least one skipped position, W = span..span+25, planted (approximate, strand-flipped) motif copies, N/R/Y, lower case, both strands on/off, percentile sets / T_low-T_high clamps, merge pass with cutoff 1-50, abs 0-20, mean 0-120, unit step 1-3. **5200/5200 cases identical** (regions, copies, derived thresholds; 13 seeds x 400, about 50 % with merge pass); 87 of 3200 in the last 8 seeds are toolkit-non-terminating merge windows (oracle: loop does not end; C#: InvalidOperationException; equal in every case). A temporary bulk harness (JSON -> `FindRepetitiveRegions`) was used, not kept. Hand value: ACGTACTTACAT, pattern 1101, W 4, one strand, T_threshold 3 -> units ACT,CGA,GTC,TAT,ACT,CTA,TTC,TAA,ACT (ACT x3) -> one region [0, 11], copies 3 (the contiguous 4-mers are all distinct).

## R1-WP28 addendum (2026-12-03): MCP surface audit (A16-1, A16-2, A16-3)

New wrapper `window_masker_thresholds` (`ComputeWindowMaskerThresholds`) exposes the `win_mask_gen_counts.cpp` percentile thresholds that `find_repetitive_regions` derives. Asserted values are cases of `repeat_windowmasker_pct_oracle.py` recorded above: k = 4, percentiles 90/95/95/99.8 over the two oracle sequences -> (T_low, T_extend, T_threshold, T_high) = (4, 4, 4, 6); k = 15 single sequence -> (1, 1, 1, 1); k = 4 with 10/50/95/100 -> (1, 1, 6, 14). A16-2: `find_repetitive_regions` no longer rejects `kmerSize <= 0` when a `pattern` is given (the core ignores it then).

## R3-WP3 addendum (2026-12-04): defaults flipped to the published reference defaults (A20-6, A20-7, A20-20)

Sources opened (raw text, not run): Benson-Genomics-Lab/TRF `src/trf.c` and `README.md`; ncbi-cxx-toolkit-public `src/algo/winmask/seq_masker.cpp`.

- **A20-6 `FindTandemRepeats`.** TRF 4.10 has **no built-in defaults** for its positional parameters: `trf.c` usage text (line 36 `Please use: %s File Match Mismatch Delta PM PI Minscore MaxPeriod [options]`, line 45 `MaxPeriod = maximum period size to report. Must be between 1 and 2000, inclusive`) and the argument parser (lines 254-257: `maxperiod > 2000 || maxperiod == 0` is an error). The README states the program finds periods 1..2000 (line 200) and recommends `trf yoursequence.txt 2 7 7 80 10 50 500 -f -d -m` (line 213). TRF has no copy-number filter (it reports alignments scoring >= Minscore, copies down to ~1.9). New defaults: `minUnitLength` 1 (was 2), `maxUnitLength` 500 (was 50), `minCopies` 0 (was 3), Minscore 50 (unchanged); the old narrower filters are an explicit mode (`FindTandemRepeats(seqs, 2, 50, 3)`). Reference numbers: the default result equals `RepeatFinder.FindApproximateTandemRepeats(seq, {MaxPeriod 500, MinScore 50}, 1)` row for row.
- **A20-7 `FindRepetitiveRegions`.** `seq_masker.cpp:119`: `if( window_size == 0 ) window_size = ustat->UnitSize() + 4;`. `windowSize` is now `int?`; null = unit span + 4 (k + 4 = 19 for the default k 15; pattern span + 4 for a discontiguous unit, `WindowMaskerDefaultWindowExtra`). `minCopies` 3 stays: WindowMasker has no count default (thresholds come from the counts file / percentiles).
- **A20-20 `FindSuspiciousRegions`.** No source defines "suspicious" GC or N content (QUAST `basic_stats.py` / `analyze_contigs.py`, Merqury, NCBI FCS-GX, GC-skew texts give no cut-off); 0.15 / 0.1 / 500 are documented as unsourced convenience defaults, the oracle tests pass them explicitly. Only DUST 2.0 = dustmasker `-level 20` is sourced.

## R4-WP2 addendum (2026-12-05): `FindRepetitiveRegions` default thresholds = WindowMasker percentile set; binary parity (F480)

Sources opened as text: NCBI C++ Toolkit `src/algo/winmask/win_mask_config.cpp` (`th( "90,99,99.5,99.8" )` line 377; `-t_thres_pct`/`-t_extend_pct` lines 148-166) and the installed `/usr/bin/windowmasker` (BLAST+ 2.12.0, run as an oracle; no third-party code built). `minCopies` is now `int?`: `null` (and `options` null) = `WindowMaskerOptions.NcbiDefaults`; `minCopies` or `extendCopies` given = explicit count mode (raw counts, the former `minCopies = 3` behaviour, an unsourced convenience); options without any threshold are completed with the percentile set; `windowSize` null (F352) unchanged.

Oracle `tools/review/oracles/B10/windowmasker_binary_parity.py` (+ `windowmasker_binary_parity_harness.cs.txt`): 5 seeded corpora x 40 sequences (random 300-900 bp, mutated 300-bp repeat families, microsatellites; ~61 kb each): `windowmasker -mk_counts` (unit 7 chosen by the binary from the genome size) then `-ustat` with the binary's own defaults vs `FindRepetitiveRegions(seqs, 7)`. Result: T_low / T_high of the binary's counts header equal ours (13/39, 16/38, 15/35, 16/44, 17/36), the binary's effective default T_threshold (31 for seed 20261205, found by scanning `-t_thres`: 30 gives 100 intervals, 31 the default 69) equals our 31; masked intervals identical **336/336** (69, 62, 74, 120, 11). `-checkdup true`: 336/336 (no duplicate sequences, so no effect). `-genome_size 20000000` (the binary then uses unit 11): **788/788** identical (145, 131, 227, 87, 198), with ours at `kmerSize = 11`. This installed version stores only `t_low`/`t_high` in the ascii counts header (no `-th`/`-t_thres_pct` options in 2.12.0); the percentile T_extend/T_threshold are recomputed from the counts at `-ustat` time, as ours. Agreement is exact on every measured corpus; counts-file reader/writer, `-ustat` import of an external database, `-genome_size`/`-checkdup` as library options and pattern-count extension remain R4-WP4. Tests: `FindRepetitiveRegions_DefaultThresholds_AreWindowMaskerPercentileSet` (library + MCP).

## R4-WP4 addendum (2026-12-05): counts generation / four file formats / `-convert` / `-ustat` import; pattern and `-checkdup` verdicts (F500-F505)

Sources opened as text (raw.githubusercontent.com/ncbi/ncbi-cxx-toolkit-public/master/src/algo/winmask/, never built or run): `win_mask_gen_counts.cpp` (full), `win_mask_counts_converter.cpp`, `seq_masker_ostat.cpp`, `seq_masker_ostat_ascii.cpp`, `seq_masker_ostat_bin.cpp`, `seq_masker_ostat_opt.cpp`, `seq_masker_ostat_opt_ascii.cpp`, `seq_masker_ostat_opt_bin.cpp`, `seq_masker_ostat_factory.cpp`, `seq_masker_istat_ascii.cpp`, `seq_masker_istat_bin.cpp`, `seq_masker_istat_oascii.cpp`, `seq_masker_istat_obinary.cpp`, `seq_masker_istat_factory.cpp`, `seq_masker_uset_hash.cpp`, `seq_masker_util.cpp` + `include/.../seq_masker_util.hpp` (`hash_code`), `seq_masker_cache_boost.cpp`, `seq_masker.cpp` (`DoMask`), `win_mask_config.cpp`, `win_mask_dup_table.cpp`. The master sources are newer than the installed binary: master writes format version 1.1.0 and `##pct:` lines, the installed BLAST+ 2.12.0 binary writes `1.0.0` and none (and has no `-th`); the implementation follows the binary (the reader skips any `##` header line).

Binary oracle (`/usr/bin/windowmasker`, BLAST+ 2.12.0, run as a black box; `tools/review/oracles/B10/windowmasker_counts_parity.py` + `windowmasker_counts_harness.cs.txt`; 14 corpora = 4 genome sequences of 400-900 bp with three 120-260 bp repeat families mutated at 4 %, microsatellites, N/R/lower-case; plans: unit 4-11, auto unit via genome size, `-genome_size 20000000` (unit 11), `-t_low 3`, `-t_high 40`, both, `-smem 1/2/16/512`, `-meta`, `-checkdup true`):
- **Counts files.** `-mk_counts -sformat ascii|binary|oascii|obinary`: our files byte-identical on 14/14 corpora x 4 formats (header e.g. unit 6 t_low 4 t_high 22; unit 11 t_low 2 t_high 4); `-convert` (ascii -> binary/oascii/obinary and obinary -> ascii) byte-identical 14/14 x 4; our reader reads all four formats back to the same unit/count set and header on 14/14.
- **`-ustat`.** 140 random option sets (`-window`, `-t_thres`, `-t_extend`, `-t_low`, `-t_high`, `-set_t_low`, `-set_t_high`) x 4 formats = 560 runs, masked intervals identical (2291 intervals in the ascii runs). Measured on the binary and differing from the master sources: `-t_low` larger than the file's t_low raises the effective t_low (default rare-unit score (t_low+1)/2 of the effective value), a smaller one changes nothing; and `-ustat` on an `obinary` file skips the windows that `CSeqMaskerCacheBoost` skips (cache bit = stored count >= the file's t_extend), which differs from the other formats whenever `-set_t_low` or a lowered `-t_extend` makes a bit-0 unit reach t_extend: implemented as `CacheBoostAdvance` and locked with the binary's own obinary intervals.
- **F504 pattern counts.** `windowmasker -help` of 2.12.0 has no `-pattern`/`-discontig` option (and `win_mask_config.cpp` sets `pattern( 0 )`, `discontig( false )`; `seq_masker.cpp` uses `pattern` only through the `CSeqMasker` constructor, which the application never passes): there is no `-mk_counts` extension for patterns to implement or verify. Library semantics are implemented for `-ustat`-style masking (`FindRepetitiveRegions(counts:, options.Pattern)`: kept bases form the unit looked up in a contiguous counts table of that unit size). The discontiguous counting of `FindRepetitiveRegions` without a table remains Seqeron's own rule (declared deviation 2).
- **`-checkdup`.** `win_mask_dup_table.cpp` `CheckDuplicates` only logs "Possible duplication of sequences" via `LOG_POST` (no throw, no exclusion; only sequences >= 50000 bases, 100-base samples every 10000); `-checkdup true` leaves the counts file byte-identical (corpus 12 was generated with it). The log diagnostics are not reproduced (no effect on any result).


## R10-WP11 (2026-12-15): real trf 4.09.1 (F900)

Distro package trf 4.09.1-6 (`trf file M X D PM PI Minscore MaxPeriod -h -d`; the port is TRF 4.10.0). 360 generated sequences (units of 1-300 bases, 0-25 % divergence, flanks, N runs, lowercase) under nine parameter sets (`2 7 7 80 10 50 500` and variants incl. PM 75, PI 20, Minscore 30-60, MaxPeriod 100-2000, `1 3 3`, `2 5 5`, `3 7 7`): all 432 data rows of the real `.dat` files (indices, period, copies, consensus size, % matches, % indels, score, A/C/G/T, entropy, consensus, repeat text) are produced by `FindApproximateTandemRepeats` + `FormatTrfDatLines` identically, and no extra row (360 sequences; the frozen corpus has 240 sequences / 263 rows). One order difference: in one sequence (period 45, 136, 449 arrays starting at the same base) 4.09.1 lists the period-45 array first, the port (4.10.0 order) last - the sort between rows of equal start is a version difference, not scored (`orderOnly <= 1` in the test). Oracle `tools/review/oracles/B10/trf_real_oracle.py`. The hand-off wish for TRF 4.10 stays with the owner (4.09.1 is what the distro ships).

## R33a (2026-12-25): WindowMasker counts of unit 13-16 and large -smem (F3000-F3003)

Oracle: the installed `/usr/bin/windowmasker` (BLAST+ 2.12.0, apt `ncbi-blast+`); sources read as text: `src/algo/winmask/seq_masker_ostat_opt.cpp`, `seq_masker_istat_oascii.cpp`, `seq_masker_istat_obinary.cpp`, `win_mask_counts_converter.cpp`, `win_mask_config.cpp`.

- Hash parameters the binary chooses (6 x 3 kb corpus, M k roff bc): unit 13 `8 25 0 2`, 14 `8 26 0 2`, 15 `21 26 1 2`, 16 `23 26 3 2` (smem 512); unit 15 smem 4096 `2 29 0 2`, unit 16 smem 4096 `6 29 2 2`. The toolkit has no 28-bit limit.
- `-smem 66048` behaves as 512 and `-smem 65536` fails with "insufficient memory": the value is kept in a `Uint2`.
- `tools/review/oracles/B10/windowmasker_large_units.py` (+ `windowmasker_large_units_harness.cs.txt`): units 13-16 `-mk_counts` x 4 formats, `-convert` oascii/obinary x 4 formats, `-ustat` x 4 formats (6 intervals each), and `-smem` 2048/4096/66048 (files to 1.6 GB): byte / interval identical.
- Default-tier lock hashes (units 13 smem 4, 14 smem 16) in `GenomeAssemblyAnalyzer_WindowMaskerLargeUnits_Tests`.
- Not run: keys of 30-31 bits (unit 16, smem > 4096), which need an 8-16 GB table.

## F4150 (2026-12-30): unit-16 keys of 30-31 bits run; offset + key = 32 bits

Oracle: installed `/usr/bin/windowmasker` (BLAST+ 2.12.0); source read as text: `include/algo/winmask/seq_masker_util.hpp` (`hash_code`), `seq_masker_ostat_opt.cpp`, `seq_masker_uset_hash.cpp`. Machine: 15 GB RAM, shared with other jobs; one heavy process at a time.

- Defect F4150: `hash_code` shifts a `Uint4` unit by `roff + k`; at 32 the x86 binary shifts by 0, the library (64-bit shift) used 0 as the high part. Found at `-unit 16 -smem 8192` (`k=31 roff=1`): 18017 differing bytes of 9126805700, all secondary keys. Also at the default `-smem 512` (`k=27 roff=5`, `M=0`) and `-smem 129` (`k=25 roff=7`, `M=2`) on corpora whose units differ only in the first or last base. Fixed; all byte-identical.
- 30 bits (`-smem 4097`, `k=30 roff=1 bc=2 M=4`, obinary 4831838412 bytes): `-mk_counts` identical, `-ustat` identical (6 intervals). Real tool 40 s, 4.52 GiB peak; library 23 s, 4.05 GiB.
- 31 bits, no colliding units (`-smem 8192`, `k=31 roff=1 bc=1 M=0`, obinary 9126805700 bytes): `-mk_counts` identical, `-ustat` identical (6 intervals), `-convert` to binary identical. Real tool 48 s, 8.52 GiB peak; library 34-41 s, 8.04 GiB.
- 31 bits with 2 collision bits (`-smem 8200`, `k=31 roff=0 bc=2 M=2`, 9126805704 bytes): the tool writes the file and `-ustat` fails with "shift must be in [1, 32 - hash_key_size]"; the library reader rejects it under the same rule.
- 31 -> 31 bits (run 2026-12-30, machine otherwise idle, 6 GB temporary swap for the tool): `-convert -sformat obinary -smem 8192` and `-sformat oascii -smem 8192` of the 31-bit obinary file, output streamed to `sha256sum`: identical (`b17501234685064326b120efddc72199784fdd85dea7863cda8cd90994ca88af` obinary, `65041cd64e42974abffdbccdeac929402042438ae52b6587a4e25663aa460ab1` oascii). Real tool 116 s / 198 s with 13.4 / 12.2 GiB resident-plus-swap peak; library 92 s / 74 s (working set about 9 GB, no swap needed) when the caller drops the input table before writing (`DOTNET_TieredCompilation=0` and a not-inlined loader in the harness; while the input stays referenced, both 8 GiB tables are needed and the 15 GB machine runs out of memory). The tool's `-convert` output contains the cache bit array, i.e. it equals the library's `bitArray: true` (the default).
- Memory: the writer now shrinks the first table when the key length drops, instead of allocating a second one (8 + 4 GiB).
- Tests: `OffsetPlusKeyOf32Bits_SmallSmem_MatchesWindowMasker` (real-tool SHA-256, 89 units written, 88 read back) and `[Explicit] OffsetPlusKeyOf32Bits_DefaultSmem_MatchesWindowMasker`.

## F4710 - WindowMasker `-dust` (B10 R39)

Sources (ncbi-cxx-toolkit, read as text): `app/winmasker/win_mask_app.cpp`, `app/winmasker/win_mask_sdust_masker.cpp`, `algo/winmask/win_mask_config.cpp` (window 64, linker 1, `dust_level` 20),
`algo/winmask/seq_masker.cpp` (`MergeMaskInfo`), `algo/dustmask/symdust.cpp`. Oracle: apt `windowmasker` 2.12.0, `tools/review/oracles/B10/windowmasker_dust_real.py`:
400 rows, 1399 sequences, unit 7-10, `-dust_level` default / 2 / 10 / 15 / 30 / 40 / 64, `-window` default / unit+4 / unit+20 / 90; 302 rows differ between with and without `-dust`; the port equals the binary on all, both ways.

## F5702 - `windowmasker -t_extend 0` and a counts genome without a countable unit

Oracle: apt `windowmasker` 2.12.0, `tools/review/oracles/B10/windowmasker_zero_real_oracle.py` (38 rows, `windowmasker_zero_f5702_real.jsonl.gz`).

- `-t_extend 0` gives the same mask as leaving the option out; negative values are rejected by the argument parser. The port threw for 0.
- `-mk_counts` on records without a countable unit (all N, shorter than the unit) writes a table without units and t_low = t_extend = t_threshold = t_high = 0 (`0 ecodes`, percentages `-nan`); without any residue it stops ("No residues given"). The port threw.
- `-ustat` / `-convert` with that table: ascii - "bad parameter value" for every threshold still 0 after `-t_thres` / `-t_extend` / `-t_high` / `-t_low`; binary - used as it is (no option: the whole sequence is masked); oascii / obinary - the tool cannot read its own file ("shift must be in [1, 32 - hash_key_size]"). The port now does the same; the empty tables are byte-identical in all four formats and the four `-convert` targets of the binary one too.
- Differential: 1000 random `-mk_counts` + `-ustat` jobs, 500 with `-t_extend 0`, 1500 with an uncountable counts genome: no mismatch.
