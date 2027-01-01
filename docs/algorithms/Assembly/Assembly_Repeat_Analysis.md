# Assembly Repeat Analysis (WindowMasker Regions, TRF Tandem Repeats, RepeatMasker Content)

| Field | Value |
|-------|-------|
| Algorithm Group | Assembly |
| Test Unit ID | ASSEMBLY-REPEAT-001 |
| Related Projects | Seqeron.Genomics.Chromosome (uses `KmerAnalyzer`, `RepeatFinder`) |
| Implementation Status | Production (literal ports; reference binaries not rebuilt, see §5) |
| Last Reviewed | 2026-12-03 |

## 1. Overview

Three assembly-level repeat measures, each following a named reference program:

1. `FindRepetitiveRegions`: k-mer-count masking of NCBI **WindowMasker** (Morgulis et al. 2006) [1].
2. `FindTandemRepeats`: interrupted tandem repeats with **Tandem Repeats Finder** (Benson 1999), delegated to `RepeatFinder.FindApproximateTandemRepeats` [2].
3. `CalculateRepeatContent`: the masked-base table of **RepeatMasker** `ProcessRepeats`, every base counted once [3].

(`CalculateLocalQuality`'s window complexity uses the canonical linguistic complexity; see [Assembly_Quality_Screening.md](Assembly_Quality_Screening.md).)

## 2. Scientific / Formal Basis

### 2.1 WindowMasker model (`CSeqMasker::DoMask`)

- **Counting.** Every k-mer ("unit") of all input sequences is counted over the whole input. A window with a non-ACGT symbol contributes no unit. With `bothStrands` (default) a unit and its reverse complement share one count `F(u)+F(rc u)`; a self-complementary unit counts its forward occurrences twice (`win_mask_gen_counts.cpp`) [1].
- **Scoring.** A window of `windowSize` bases (step 1; all-ACGT windows only) has `W − k + 1` units; its score is the **integer mean** of the unit scores (`CSeqMaskerScoreMean`). A unit's score is its count, or, with T_low / T_high set, the `CSeqMaskerIstatAscii::at` score (count 0 or < T_low → `use_min_count = (T_low+1)/2`; count > T_high → `use_max_count = T_high`).
- **Masking (first pass of `DoMask`).** Window score ≥ T_threshold (`minCopies`) starts or extends an interval; score < T_extend (`extendCopies`, default T_threshold) closes it unless the window starts inside it; scores in [T_extend, T_threshold) keep an open interval connected. Intervals are 0-based inclusive; `Copies` is the largest unit score inside.
- **Optional, opt-in (`WindowMaskerOptions`).** Percentile thresholds (`win_mask_gen_counts.cpp`: smallest count whose cumulative percentage of the distinct-unit distribution reaches the percentile; counts ≥ 500 share the last bin; `NcbiDefaults` = 90/99/99.5/99.8), T_low/T_high clamps, the **merge pass** (`mitem`/`MergeAvg`/`Merge`; `merge_cutoff_score` 50, `abs_merge_cutoff_dist` 8, `mean_merge_cutoff_dist` 50, `merge_unit_step` 1; off by default as in `win_mask_config.cpp`), and **discontiguous units** (`Pattern`, e.g. `"1101"`; `CSeqMaskerWindowPattern`).

### 2.2 Tandem repeats (TRF)

Reported by alignment score ≥ `minScore` (TRF Minscore, 50 recommended) with TRF's recommended Match 2, Mismatch 7, Delta 7, PM 80, PI 10; `Unit` = TRF consensus, `Copies` = aligned consensus columns / consensus size (fractional), `Purity` = TRF "percent matches between adjacent copies" / 100, `Start`/`End` 0-based inclusive [2]. `trfParameters` accepts the full TRF parameter set (`2 7 7 80 10 50 500`), validated as TRF does (PM 80 or 75, PI 1..100, Minscore ≥ 1, MaxPeriod 1..2000).

### 2.3 Repeat content (RepeatMasker `ProcessRepeats`)

Annotations are walked per sequence in `_sortByNameBeginEndrevSWrev` order (start ascending, end **descending**); an annotation contributes only the bases beyond the previous non-contained annotation's end (contained → 0, disjoint → all), credited to its own class. `RepeatPercentage = masked / genomeLength · 100`. `groupUncertainClasses` drops a trailing `?` from class names (`$CN =~ s/\?$//`) [3].

### 2.4 Invariants

| ID | Invariant |
|----|-----------|
| INV-1 | Only all-ACGT windows are scored; a non-ACGT symbol (any, not only N) invalidates the unit exactly as `N` does |
| INV-2 | Masked regions are `[first base of first triggering window, last base of last one]`, inclusive |
| INV-3 | Repeat-content class lengths sum to the total; total ≤ genome length (else `ArgumentOutOfRangeException`) |
| INV-4 | `minCopies` 0 or 1 in `FindTandemRepeats` applies no extra filter (TRF's own output) |

## 3. Contract

| Method | Key parameters (defaults) | Result |
|--------|---------------------------|--------|
| `FindRepetitiveRegions(seqs, kmerSize 15, minCopies null (= NcbiDefaults percentiles), windowSize null (= unit span + 4), bothStrands true, extendCopies null, options null)` | `kmerSize ≥ 1` (ignored with `Pattern`), `minCopies ≥ 1` when given, `windowSize ≥ unit span`, `1 ≤ extendCopies ≤ minCopies` (0 = not given, as `-t_extend 0`; F5702) | `(SequenceId, Start, End, Copies)` |
| `FindRepetitiveRegions(…, counts: WindowMaskerCounts)` (`windowmasker -ustat`) | a precomputed table: unit size, t_threshold/t_extend/t_low/t_high from its header (`minCopies`/`extendCopies` = `-t_thres`/`-t_extend`; `options.TLow` raises t_low (the larger applies), `THigh` replaces t_high, `UseMinCount`/`UseMaxCount` = `-set_t_low`/`-set_t_high`); `kmerSize`/`bothStrands` ignored; percentile options rejected; a `Pattern` needs `#kept bases` = table unit size; a threshold still 0 after the overrides is an error for an ascii (or in-memory) table and is used as it is for a binary one (F5702) | as above |
| `GenerateWindowMaskerCounts(seqs, unitSize?, genomeSize?, tLow?, tHigh?, percentiles?, metadata?)` (`-mk_counts`) | unit 1..16 (null = `-genome_size` rule: largest k ≤ 15 with size/4^k ≥ 5, plus one), four percentiles (90, 99, 99.5, 99.8) | `WindowMaskerCounts` (`ToAscii`, `ToBinary`, `ToOAscii(smem)`, `ToOBinary(smem)`, `Entries`, `Count`) |
| `ParseWindowMaskerCounts(text or bytes)`, `ConvertWindowMaskerCounts(counts, metadata?)` (`-convert`) | any of the four formats (discovered like `CSeqMaskerIstatFactory::DiscoverStatType`) | `WindowMaskerCounts` |
| `ComputeWindowMaskerThresholds(seqs or histogram, percentiles…)` | percentiles in (0,100], ordered low ≤ extend ≤ threshold ≤ high | `WindowMaskerThresholds(TLow, TExtend, TThreshold, THigh)` |
| `FindTandemRepeats(seqs, minUnitLength 1, maxUnitLength 500, minCopies 0, minScore 50, trfParameters null)` | period 1..2000, copies ≥ 0, score ≥ 1 | `(SequenceId, Start, End, Unit, Copies, Purity)` |
| `CalculateRepeatContent(repeats, genomeLength, groupUncertainClasses false)` | `Start ≥ 0`, `End ≥ Start`, `genomeLength ≥ 0` | `(TotalRepeatLength, RepeatPercentage, RepeatClassLengths)`; empty list or length 0 → zeros |

`RepeatAnnotation(SequenceId, Start, End, RepeatClass, RepeatFamily, DivergencePercent, Strand)` carries no score.

## 4. Algorithm and Complexity

`FindRepetitiveRegions`: count units (canonical k-mer counter, span lookup, no per-position strings) → per-sequence unit scores → prefix sums of scores and of invalid-unit flags → one pass over window starts applying the `DoMask` branches (O(1) per window) → optional merge pass. Time O(L) for L total bases after counting; space O(L). `FindTandemRepeats`: cost of `RepeatFinder.FindApproximateTandemRepeats` (TRF wraparound DP), per sequence. `CalculateRepeatContent`: O(a log a) for a annotations (sort).

## 5. Implementation Notes

**Location:** [GenomeAssemblyAnalyzer.cs](../../../src/Seqeron/Algorithms/Seqeron.Genomics.Chromosome/GenomeAssemblyAnalyzer.cs), region "Repeat Analysis". MCP: `find_repetitive_regions`, `find_tandem_repeats`, `repeat_content`.

**Declared deviations.**
1. By default the genome-wide counts are those of the input itself; WindowMasker builds them in a separate `-mk_counts` run, normally on a whole genome. **Since R4-WP4 (F500–F505)** a precomputed table (`GenerateWindowMaskerCounts` / `ParseWindowMaskerCounts` → `FindRepetitiveRegions(counts: …)`, MCP `windowmasker_counts` + `countsText`/`countsBase64`) reproduces the real two-step workflow, byte- and interval-identical to the BLAST+ 2.12.0 binary. The default thresholds are the tool's percentile set (deviation 5).
2. Discontiguous units have no toolkit count generator and no command-line option: `windowmasker` 2.12.0 `-help` lists no `-pattern`, and `win_mask_config.cpp` fixes `pattern( 0 )` / `discontig( false )` (R4-WP4, F504). The library `CSeqMasker` pattern ctor looks the kept bases up in an ordinary contiguous counts table of that unit size; this is what `FindRepetitiveRegions(counts:, options.Pattern)` does. The counting rule for pattern units (strand-pooled window counts, one distribution entry per observed unit) is Seqeron's extension. With the merge pass and `MergeUnitStep` > 1 the toolkit's `CSeqMaskerWindowPatternAmbig` never terminates; that case throws `InvalidOperationException`.
3. `FindTandemRepeats` defaults are TRF's (A20-6): TRF 4.10 has no built-in parameter defaults (`trf.c` usage text lines 36–45, MaxPeriod 1..2000 checked at lines 254–257); the README (line 213) recommends `2 7 7 80 10 50 500`, so periods 1..500, Minscore 50, and no copy-number filter (TRF reports copy numbers down to about 1.9). `minCopies` is an opt-in library filter (default 0).
4. `windowSize` defaults to the WindowMasker rule (A20-7): `seq_masker.cpp:119` `if( window_size == 0 ) window_size = ustat->UnitSize() + 4;` (19 for k = 15; pattern span + 4 with a discontiguous pattern). 
5. **Thresholds default to the WindowMasker percentile set (A21-11, R4-WP2).** `minCopies` and `options` omitted ⇒ `WindowMaskerOptions.NcbiDefaults` (`-th 90,99,99.5,99.8`, `win_mask_config.cpp`): T_low/T_extend/T_threshold/T_high come from the input's own pooled count distribution. Giving `minCopies` or `extendCopies` is the explicit fixed-count mode (raw counts, no T_low/T_high; the former default `minCopies` 3 is an unsourced convenience and stays available as an explicit value). Options that set no threshold (merge pass / pattern only) are completed with the percentile set; options that shape any threshold keep the rest unset (T_threshold falls back to the count 3). Verified against the installed `windowmasker` (BLAST+ 2.12.0): `-mk_counts` + `-ustat` on 5 corpora × 40 sequences gives 336/336 identical masked intervals (unit 7) and 788/788 with `-genome_size 20000000` (unit 11); `-checkdup true` changes nothing on duplicate-free input (336/336). T_low/T_high/T_threshold/T_extend of both sides are equal; oracle `tools/review/oracles/B10/windowmasker_binary_parity.py`. Counts-file I/O and `-ustat` import: R4-WP4 (F500-F505), see deviation 1.
4. `RepeatAnnotation` has no score, so exact (start, end) ties keep input order (RepeatMasker: higher score first).

**Verification (R4-WP4, F500-F505).** Against the installed `/usr/bin/windowmasker` (BLAST+ 2.12.0, run as an oracle): `-mk_counts -sformat ascii/binary/oascii/obinary` files byte-identical on 14 corpora × 4 formats (units 4-11; `-unit`, `-genome_size`, `-t_low`, `-t_high`, `-smem` 1/2/16/512, `-meta`, `-checkdup`), `-convert` byte-identical to every format, our reader reads every format back to the same units/counts, and `-ustat` masked intervals identical on 140/140 option sets × 4 formats (2291 intervals; `-window`, `-t_thres`, `-t_extend`, `-t_low`, `-t_high`, `-set_t_low`, `-set_t_high`; the `obinary` file's cache bit array `CSeqMaskerCacheBoost` reproduced). Oracle `tools/review/oracles/B10/windowmasker_counts_parity.py`; locked as `TestData/Assembly/windowmasker_counts_oracle.jsonl.gz`. WindowMasker first pass: 3000/3000 random cases identical to a literal Python port; percentile thresholds + clamps 15000/15000; merge pass 1800/1800; discontiguous units 5200/5200. TRF alignment score: the independent wraparound DP equals the best repeat score in 346/348 random arrays (the two others have consensus > 20 where TRF's narrow-band DP differs); non-default parameter sets 237/237. Repeat content: 9000/9000 random annotation sets equal the `ProcessRepeats` transcription. **No compiled TRF or WindowMasker binary was run** (the environment refused to build the cloned sources); a hand-off package is in `docs/Validation/review-2026-09/R1-WP13-binaries-handoff.md` (superseded by `docs/Validation/review-2026-09/B10-binaries-handoff.md`, one container for all binaries), so parity rests on the ports and independent oracles.

**Unit sizes 13-16 and large `-smem` (R33a).** The optimised formats use a hash key of up to 31 bits (`CSeqMaskerOstatOpt::doFinalize`: `k` starts at 2*unit-1 and only shrinks to fit `-smem`; the readers accept any `k <= 2*unit-1`), so every unit size 1-16 can be written, read, converted and used for `-ustat`; hash-only tables are enumerated from their entries. `-smem` is kept in 16 bits as by the tool. `WindowMaskerCounts.WriteTo(Stream)` and `ReadWindowMaskerCounts(Stream)` handle files above 2 GB. `windowmasker_large_units.py` (real binary): `-mk_counts` x 4 formats, `-convert` of both optimised formats into all 4 and `-ustat` for units 13-16, and `-smem` 2048/4096/66048 (keys of 27-29 bits, files up to 1 GB), all byte/interval-identical. `--huge` runs keys of 30 and 31 bits (tables of 4 and 8 GiB, about 8.5 GiB peak per process): `-mk_counts`, `-ustat` and `-convert` from the 31-bit file, including 31 bits to 31 bits (the toolkit holds both tables, about 13.5 GiB; the library needs about 9 GB once the input table is no longer referenced). A 31-bit file is readable only with 1 collision bit (`bc <= 32 - k`, i.e. no two stored units share a key); with more, the tool writes a file that its own reader rejects, and so does the library.

**Offset + key length = 32 bits (F4150, unit 16 only).** `CSeqMaskerUtil::hash_code` computes the secondary key from `unit >> (roff + k)` on a 32-bit unit. At `roff + k = 32` this is undefined in C++, and the x86 binary shifts by 0: the secondary key is the low byte of `(unit << roff) + (unit & mask)`. The library does the same (writer, reader and unit enumeration), so the files are identical; this happens at any `-smem`, including the default 512. A consequence of the tool, kept: in a collision bucket only 7 bits of the secondary key are stored, so such a unit whose 8th bit is set is not found again (`-convert` drops it).

**DUST in the masking stage (B10 R39, F4710; `WindowMaskerOptions.Dust` / `DustLevel`, MCP `dust` / `dustLevel`; `windowmasker -dust` / `-dust_level`).** `win_mask_app.cpp` builds `CSDustMasker(64, dust_level, 1)`: `CSymDustMasker` (the port of `SequenceComplexity`'s dustmasker engine, not a copy) runs on the parts of each sequence outside the WindowMasker intervals longer than 64 bases, entering them by up to 64 (`win_mask_sdust_masker.cpp`), and `CSeqMasker::MergeMaskInfo` joins the two lists (overlapping and adjacent). The random bases that replace `N` continue from sequence to sequence. `DustLevel` outside 2..64 is rejected (the tool silently uses 20). Real binary: `windowmasker_dust_real.py`, 400 generated inputs (1399 sequences, 302 rows where DUST changes the mask), intervals identical.

## 6. Edge Cases and Limitations

| Case | Behaviour |
|------|-----------|
| `(CAG)×200`, k 6, T 3, W 60 | `[0, 599]`, copies 199 |
| `ACGTACGT×100`, k 8, W 50 | `[0, 799]`, copies 398 (self-complementary unit counted on both strands) |
| `(AT)×30` tandem | `[0,59]`, unit `AT`, 30 copies, purity 1, score 120 |
| Sequence shorter than the window | no regions (with `Dust`: its DUST intervals) |
| No countable k-mer (all N, records shorter than the unit) | counting the input itself: no regions. `ComputeWindowMaskerThresholds` returns 0/0/0/0 and `GenerateWindowMaskerCounts` writes the tool's table without units (all four formats byte-identical), F5702; no residue at all is an error |
| Overlapping annotations of two classes | the one starting first (at equal starts the longer) is credited with the overlap |
| Annotations cover more than the genome | `ArgumentOutOfRangeException` |

**Limitations.** Regions are k-mer-frequency masks of the input; there is no library of known repeats (no RepeatMasker/Dfam/RepBase family search, no divergence estimate, no interspersed-repeat classification) — `RepeatContent` only aggregates annotations the caller supplies. TRF binary-level parity is not demonstrated (§5); TRF's narrow-band WDP differs from the full DP for consensus sizes above 20 in rare arrays.

## 7. Examples and Related Material

```csharp
var regions = GenomeAssemblyAnalyzer.FindRepetitiveRegions(seqs, kmerSize: 15);   // NcbiDefaults percentile thresholds
var counted = GenomeAssemblyAnalyzer.FindRepetitiveRegions(seqs, kmerSize: 15, minCopies: 3);   // explicit count mode
var tandem = GenomeAssemblyAnalyzer.FindTandemRepeats(seqs, minCopies: 0);   // TRF's own output
var (total, pct, byClass) = GenomeAssemblyAnalyzer.CalculateRepeatContent(annotations, genomeLength);
```

- Tests: [GenomeAssemblyAnalyzer_RepeatAnalysis_Tests.cs](../../../tests/Seqeron/Seqeron.Genomics.Tests/Unit/Chromosome/GenomeAssemblyAnalyzer_RepeatAnalysis_Tests.cs), [..._WindowMaskerPercentiles_Tests.cs](../../../tests/Seqeron/Seqeron.Genomics.Tests/Unit/Chromosome/GenomeAssemblyAnalyzer_WindowMaskerPercentiles_Tests.cs), [..._WindowMaskerPattern_Tests.cs](../../../tests/Seqeron/Seqeron.Genomics.Tests/Unit/Chromosome/GenomeAssemblyAnalyzer_WindowMaskerPattern_Tests.cs).
- Evidence: [ASSEMBLY-REPEAT-001-Evidence.md](../../../docs/Evidence/ASSEMBLY-REPEAT-001-Evidence.md); TestSpec: [ASSEMBLY-REPEAT-001.md](../../../tests/TestSpecs/ASSEMBLY-REPEAT-001.md).

## 8. References

1. Morgulis A, Gertz EM, Schäffer AA, Agarwala R. 2006. WindowMasker. Bioinformatics 22(2):134-141; NCBI C++ Toolkit `src/algo/winmask`. https://github.com/ncbi/ncbi-cxx-toolkit-public
2. Benson G. 1999. Tandem repeats finder. Nucleic Acids Res 27(2):573-580. https://doi.org/10.1093/nar/27.2.573
3. Smit AFA, Hubley R, Green P. RepeatMasker; `ProcessRepeats`. https://github.com/Dfam-consortium/RepeatMasker
