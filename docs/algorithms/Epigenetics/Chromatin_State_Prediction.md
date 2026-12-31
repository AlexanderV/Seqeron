# Chromatin State Prediction

| Field | Value |
|-------|-------|
| Algorithm Group | Epigenetics |
| Test Unit ID | EPIGEN-CHROM-001 |
| Related Projects | Seqeron.Genomics.Annotation |
| Implementation Status | Reference |
| Last Reviewed | 2026-10-16 (B15 review) |

## 1. Overview

Chromatin state prediction labels a genomic locus as a regulatory element class
(active promoter, enhancer, transcribed gene body, Polycomb-repressed, heterochromatin,
bivalent, or quiescent) from the combination of histone-modification signals present at
that locus. The unit has three layers:

1. **The published ChromHMM model** [1][2] (`ChromHmmModel`): the Roadmap Epigenomics 15-state and 18-state
   joint models [3] (initial, transition and per-mark Bernoulli emission probabilities) are embedded verbatim;
   posterior decoding (forward-backward), maximum-posterior segmentation (`SegmentChromatinStates`),
   the single-locus Roadmap call (`PredictRoadmapChromatinState`) and ChromHMM's Poisson-background
   binarization (`BinarizeReadCounts`) reproduce `ChromHMM.jar` v1.28 exactly (oracle-tested).
2. **`PredictChromatinState` / `AnnotateHistoneModifications`** take a `ChromatinStateMethod`: the default
   **`Roadmap18`** binarizes each mark at a fixed threshold and returns the single-locus argmax of the published
   18-state model (`PredictRoadmapChromatinState`, stationary prior) collapsed to the nine-class `ChromatinState`;
   `Roadmap15` does the same with the 15-state core-marks model (`PredictRoadmap15ChromatinState`, H3K27ac unused);
   (The unsourced hand-written `SignatureTable` rule, which agreed with the 18-state model on only 39 of the 64 binary patterns,
   was deleted in R2-A7.3.)
   Verified over all 64 (18-state) / 32 (15-state) patterns against an independent numpy decode of the model files.
3. **Accessibility peaks and imprinting screens** (`FindAccessibleRegions` = MACS3 `bdgpeakcall`;
   `PredictImprintedGenes[FromAlleleCounts]`), see 5.2.

## 2. Scientific / Formal Basis

### 2.1 Domain Context

Post-translational histone modifications mark functionally distinct chromatin. The
canonical marks and their meanings: H3K4me3 marks active promoters / transcription start
sites [4]; H3K4me1 marks enhancers [5]; H3K27ac marks active (vs poised) enhancers [6];
H3K36me3 marks transcribed gene bodies [9]; H3K27me3 is the Polycomb repressive mark [7];
H3K9me3 marks constitutive heterochromatin [8]. Recurring *combinations* of these marks
define chromatin states [1].

### 2.2 Core Model

ChromHMM "explicitly models the presence or absence of each chromatin mark" [1]; raw
signal is binarized before state learning (the `BinarizeBed`/`BinarizeBam` step, implemented here as `BinarizeBed`/`BinarizeBam`, section 5.3) [2]. A
state is the combinatorial pattern of present marks. The Roadmap Epigenomics 15-state core
model uses H3K4me3, H3K4me1, H3K36me3, H3K27me3, H3K9me3; the 18-state expanded model adds
H3K27ac [3]. The canonical mark-set → state mapping used here [3]:

| Present marks | State (Roadmap mnemonic) |
|---------------|--------------------------|
| H3K4me3 + H3K27me3 | BivalentPromoter (TssBiv) |
| H3K4me1 + H3K27me3 | BivalentEnhancer (EnhBiv) |
| H3K4me3 (± H3K4me1) | ActivePromoter (TssA) |
| H3K4me1 + H3K27ac | ActiveEnhancer (active Enh) |
| H3K4me1, no H3K27ac | WeakEnhancer (Enh) |
| H3K36me3 | Transcribed (Tx) |
| H3K27me3 (alone) | Repressed (ReprPC) |
| H3K9me3 (alone) | Heterochromatin (Het) |
| none | LowSignal (Quies) |

### 2.4 Properties and Invariants

| ID | Invariant | Holds because |
|----|-----------|---------------|
| INV-01 | State depends only on the present/absent mark pattern; equal patterns ⇒ equal state | binary mark model [1][2] |
| INV-02 | No mark present ⇒ `LowSignal` | Roadmap Quies state [3] |
| INV-03 | H3K4me3 ∧ H3K27me3 ⇒ `BivalentPromoter` (overrides plain active/repressed) | Roadmap TssBiv [3] |
| INV-04 | Return value is always a defined `ChromatinState` (total function) | exhaustive rules end in `LowSignal` |

### 2.5 Comparison with Related Methods (Optional)

| Aspect | `ChromHmmModel` / `Roadmap18`, `Roadmap15` methods |
|--------|-----------------|
| Parameters | the Roadmap 15/18-state emission/transition probabilities (learned on 127 epigenomes, embedded) |
| Spatial context | HMM transitions across the genome (`Posterior`, `SegmentChromatinStates`); a single locus uses prior × emissions |
| Determinism | deterministic given the model; `LearnChromHmmModel` training is deterministic given the seed |

H3K9me3 alone is a near tie in the 18-state model (ZNF/Rpts 0.4412 vs Het 0.4156). The retired `SignatureTable` (R2-A7.3) disagreed
with the model on 25 of the 64 patterns (e.g. any H3K9me3 with H3K36me3/H3K4me3 → ZNF/Rpts, H3K27ac alone → EnhA2), which is why a
hand-written table is not offered as a decoder.

## 3. Contract

### 3.1 Inputs and Parameters

| Name | Type | Default | Description | Constraints |
|------|------|---------|-------------|-------------|
| h3k4me3 | double | required | H3K4me3 signal | normalized enrichment, typ. [0,1] |
| h3k4me1 | double | required | H3K4me1 signal | as above |
| h3k27ac | double | required | H3K27ac signal | as above |
| h3k36me3 | double | required | H3K36me3 signal | as above |
| h3k27me3 | double | required | H3K27me3 signal | as above |
| h3k9me3 | double | required | H3K9me3 signal | as above |
| presenceThreshold | double | required | inclusive present call (`signal >= threshold`; ChromHMM `-g signalthresh` semantics); no default (R3-A7.2) | caller's scale |

### 3.2 Output / Return Value

| Field | Type | Description |
|-------|------|-------------|
| (return) | ChromatinState | predicted state for the locus |

### 3.3 Preconditions and Validation

Total function: any six `double` inputs yield a defined `ChromatinState`. Signals below
`presenceThreshold` (including 0 and negatives) are treated as absent; an all-absent input
returns `LowSignal`. No nulls (value-type parameters). `AnnotateHistoneModifications`
matches mark names case-insensitively; unrecognised marks map to `LowSignal`.

## 4. Algorithm

### 4.1 High-Level Steps

1. Binarize each of the six marks to present/absent at `presenceThreshold` [1][2].
2. If an active mark co-occurs with H3K27me3, return the matching bivalent state [3].
3. Otherwise apply the canonical signature priority: promoter (H3K4me3) → enhancer
   (H3K4me1, active if H3K27ac present) → transcribed (H3K36me3) → repressed (H3K27me3) →
   heterochromatin (H3K9me3) → low signal [3].

### 4.2 Decision Rules, Scoring, Reference Tables, or Data Structures (Optional)

The mark→state table in §2.2 is the reference table; every row is sourced from the Roadmap
state definitions [3] and per-mark primaries [4]–[9]. Promoter precedence over enhancer
when both H3K4me3 and H3K4me1 are present reflects the Roadmap TSS-above-Enh ordering
(recorded as an assumption — see §5.4).

### 4.3 Complexity

| Operation | Time | Space | Notes |
|-----------|------|-------|-------|
| PredictChromatinState | O(1) | O(1) | constant six-mark decision |
| AnnotateHistoneModifications | O(n) | O(1) streamed | n = number of regions |
| FindAccessibleRegions | O(n log n) | O(n) | dominated by sorting positions |
| ChromHmmModel.Posterior / DecodeStates | O(T·S²) | O(T·S) | T bins, S states |
| BinarizeReadCounts | O(T log c) | O(T) | one Poisson-threshold search per bin (O(1) without control) |

## 5. Implementation Notes

### 5.1 Location and Entry Points

**Implementation location:** [EpigeneticsAnalyzer.cs](../../../src/Seqeron/Algorithms/Seqeron.Genomics.Annotation/EpigeneticsAnalyzer.cs)

- `EpigeneticsAnalyzer.PredictChromatinState(...)`: six-mark signature → `ChromatinState`.
- `EpigeneticsAnalyzer.AnnotateHistoneModifications(...)`: labels each region by its single mark's state.
- `EpigeneticsAnalyzer.FindAccessibleRegions(...)`: MACS3 `bdgpeakcall` narrow-peak calling over a score track (see 5.2).
- `EpigeneticsAnalyzer.CallPeaks(...)`: MACS3 `callpeak` from read intervals ([EpigeneticsAnalyzer.PeakCalling.cs](../../../src/Seqeron/Algorithms/Seqeron.Genomics.Annotation/EpigeneticsAnalyzer.PeakCalling.cs)).
- `EpigeneticsAnalyzer.ChromHmmModel`, `SegmentChromatinStates`, `PredictRoadmapChromatinState`, `CollapseRoadmap18Mnemonic`, `BinarizeReadCounts`: the ChromHMM model layer ([EpigeneticsAnalyzer.ChromHmm.cs](../../../src/Seqeron/Algorithms/Seqeron.Genomics.Annotation/EpigeneticsAnalyzer.ChromHmm.cs)).
- `EpigeneticsAnalyzer.PredictImprintedGenes` / `PredictImprintedGenesFromAlleleCounts`: allelic-methylation screens.

### 5.2 Current Behavior

`presenceThreshold` has **no default** (audit R3-A7.2): ChromHMM's own numeric call on a signal track is the caller-chosen `-g signalthresh` ("met or exceeded"; its default 0 means "not used") and its read-count call is the Poisson tail of `BinarizeReadCounts`, so no value is sourced for an arbitrary normalized scale; the former default 0.5 ("midpoint of the normalized scale") was removed and callers state the call. It is an inclusive call
(`signal >= threshold`). `FindAccessibleRegions` follows MACS3 `bdgpeakcall` (`BedGraph.call_peaks`) including its defaults `threshold = 5` (`-c`), `minWidth = 200` (`-l`), `maxGap = 30` (`-g`) (`macs3 bdgpeakcall --help`; run without options on a 12,382-sample track it equals the default call, audit R3-A7.1; the former 0.5/100/50 had no source): a sample is a bedGraph bin
`[position, position + binWidth)` (default 1 bp); bins with `signal >= threshold` are merged while the gap
(next start − previous end) is `<= maxGap`; a peak is kept when `lastEnd − firstStart >= minWidth`; `Start` is the first bin
start and `End` the last covered base (the MACS bed end is `End + 1`); the score is the maximum signal and
`SummitPosition` the MACS summit (the middle of the runs of equal adjacent bins tied for the maximum, a run being
represented by its midpoint, because MACS merges equal adjacent bedGraph rows). Verified against `macs3 bdgpeakcall` 3.1.0
over 10 parameter sets. As MACS stores bedGraph values and the cutoff as float32, scores and `threshold` are rounded to
single precision before every comparison (verified on 10 more cases with values one ulp around the cutoff); the reported
`AccessibilityScore` keeps the supplied double. `PeakType` is the constant `narrowPeak` (the MACS output class; the earlier unsourced Strong/Moderate/Weak score tiers
were removed); `NearbyGenes` is empty unless the overload taking `GeneAnnotation` intervals is used, which lists the
features overlapping the peak with the `AnnotateDMRs` rule (`peak.Start < f.End && f.Start <= peak.End`). The repository suffix tree is **not** applicable (numeric peak calling). For aligned reads use `CallPeaks`.

**Peak calling from reads.** `CallPeaks(treatment, control, PeakCallingOptions)` is MACS3 3.1.0 `callpeak` [12] on read or
fragment intervals: duplicate filtering (`--keep-dup` N/auto/all), the paired-peak fragment-size model or `NoModel` extension
(`--shift`, BEDPE fragments), treatment pileup, local λ = max(background, d, slocal, llocal control windows), Poisson −log10 p,
Benjamini–Hochberg −log10 q over the genome, narrow peaks with fold enrichment and summit; `IncludeTrack` returns the pileup/λ/p/q
segments (`-B`). Float32 and the integer truncations of MACS are reproduced. Verified against `macs3 callpeak` on 21 parameter
sets (peaks, d, tag totals, alternative d, and the two `-B` tracks of three cases).

*Remaining `callpeak` modes (R2-A3).* `CallSummits` splits a region at the maxima of its Savitzky-Golay smoothed pileup
(`__close_peak_with_subpeaks`; names `4a`, `4b`, ... with a shared start/end). `Broad` (+ `BroadCutoff`) is `bdgbroadcall`: strong
regions at the −log10 q (or p) cut-off, weak regions at `-log10(broad-cutoff)` with 4 × the max-gap, linked as in MACS3 and returned
as `BroadPeak` (broadPeak fields; `ThickStart/ThickEnd`, `BlockSizes/BlockStarts` = gappedPeak). `CutoffAnalysis` returns the table
of 0.3-step p-score cut-offs (`CutoffAnalysisRow`). `DownSample` + `Seed` scale the larger library down with numpy `RandomState` parity
(`NumPyRandom.Shuffle`; single-end uses `RandomState(seed)`, paired-end `RandomState(MT19937(SeedSequence(seed)))`, including MACS3's
zero-padding when the doubled control is the larger library). `ParseBedReads`, `ParseBedpeFragments` and `ParseSamReads` read the
text formats (tag size from the first 10 reads). Verified against 27 `macs3 callpeak` runs (narrowPeak, broadPeak, gappedPeak,
cutoff_analysis files) and 6 parser runs. `ScalingRatio` (`--ratio`) replaces the library-size ratio (treatment sum / control sum of the pileup lengths) that
scales the control lambda to the treatment or the treatment to the control (`PeakDetect.__call_peaks_w_control`: `if opt.ratio != 1.0: ratio_treat2control = opt.ratio`);
which side is scaled and the background lambda still follow the library sizes, and it has no effect without a control. MACS3 3.1.0 prints `--ratio` as "obsolete ...
won't have any effect" in `--help`, but the code applies it and the output changes (checked: `--ratio 2` and `0.5` change peaks and tracks), so the code and the output
are the reference. `Spmr` (`--SPMR`) divides the treatment and lambda values of the returned `-B` track by the depth in millions of the library both tracks were scaled to
(the control when the treatment was scaled down to it, i.e. `treat_scaling_factor != 1` in float32, else the treatment); peaks, p- and q-scores keep the raw pileup, as
in MACS3, and the SPMR bedGraphs fed to `CompareBedGraphs(..., scalingFactor: depth)` (`macs3 bdgcmp -S`) give back the ppois track. Verified against 32 further
`macs3 callpeak -B` runs (19 with `--ratio`, 16 with `--SPMR`; single-end and paired-end, with and without control, `--scale-to large`, `--down-sample`, `--nolambda`,
`-p`, `--shift`, a float32-rounding ratio) and 12 `bdgcmp -S` round trips. Alignment text formats: `-f BED/BEDPE/SAM/ELAND/ELANDMULTI/ELANDEXPORT/BOWTIE` and the `-f BAMPE` rule on SAM text (`ParseBedReads`, `ParseBedpeFragments`, `ParseSamReads`, `ParseElandReads`, `ParseElandMultiReads`, `ParseElandExportReads`, `ParseBowtieReads`, `ParseSamFragments`; ELAND/ELANDEXPORT/BOWTIE/BAMPE checked against `macs3 callpeak -f` peaks, tag sizes and `filterdup` 5' ends on eight simulated inputs; MACS3 3.1.0 cannot parse ELANDMULTI at all and aborts on BOWTIE names containing `.fa`, so ELANDMULTI is checked through its BED parser on the file the documented format denotes and `.fa` is cut as in the other parsers). Binary `-f BAM` / `-f BAMPE` files are read by `ParseBamReads` / `ParseBamFragments` (`BamReader` of the IO library; checked against `macs3 callpeak -f BAM|BAMPE` peaks, tag size, totals and `filterdup` 5' ends on seven `samtools` BAM files; the BAM rules differ from the SAM text parser in the tag size (`BAMParser.tsize`: mean `l_seq` of the first 10 records, kept or not), no `.fa` cut and kept reads without sequence); fragment files (`-f FRAG`) are read by `ParseFragFragments` (hmmratac, below).

*Output files (R5-A5).* `PeakCallingResult.OutputFiles(name, run, trackLine, madeOn)` returns the text of every file `macs3 callpeak -n NAME` 3.1.0 writes, byte for byte: `NAME_peaks.xls`
(`FormatPeaksXls` = header block of `callpeak_cmd.py` / `OptValidator.argtxt`: version, command line, argument list with `%.2e` cut-offs and genome size, a blank line, tag or fragment size, library sizes before and after the duplicate
filter with the maximum duplicates (`--keep-dup auto` computes it by the binomial rule) and the redundant rate `%.2f`, the shift, `d`, the alternative fragment sizes, `--nolambda` note; then the table with 1-based start / summit,
the pileup rounded to 2 digits and `%.6g` scores, no `abs_summit` column for broad regions), `NAME_peaks.narrowPeak` (`FormatNarrowPeak`: `int(10 x score)` score, `.`, fold, -log10 p, -log10 q, summit offset; the score column is
-log10 p with `-p`, else -log10 q) and `NAME_summits.bed` (`FormatSummitsBed`, summit .. summit + 1, `%.6g` score) or, with `Broad`, `NAME_peaks.broadPeak` and `NAME_peaks.gappedPeak` (`FormatBroadPeak`, `FormatGappedPeak`: BED12+3 with
the block sizes and starts and 0 for thick start, thick end and colour), `NAME_model.r` (`FormatModelScript`: the R script with the two strand profiles in percent and the cross-correlation, its lags and the alternative lags as Python `str()`
of the numbers), `NAME_treat_pileup.bdg` / `NAME_control_lambda.bdg` (`FormatTreatmentPileup`, `FormatControlLambda`, with `IncludeTrack`: rows closed when the value moves by more than 1e-5, `%.5f`) and `NAME_cutoff_analysis.txt`
(`FormatCutoffAnalysis`). `--trackline` is the `trackLine` argument (the `track type=narrowPeak ...` lines; the bedGraph track line carries MACS3's `b'NAME'` text of a bytes object, reproduced; the summits line carries the run date
`strftime("%x")`, a parameter). Numbers are formatted with `PerlNumberFormat.General` (`%.6g`, exact value, ties to even: .NET `G6` would round 1234.125 to 1234.13) and `PythonNumberFormat.Repr` (shortest round-trip `repr`/`str` of
a float, also of `numpy.float64`); the xls header lists are `PythonNumberFormat.Repr(list)`. What the algorithm does not know (command line, input file names, `-f` format) is the `PeakCallingRunInfo` argument.
`_model.r` carries `ycorr`, the smoothed cross-correlation, to full precision, and its last digits are a property of the CPU that ran NumPy: `numpy.correlate` sums every lag with the OpenBLAS `ddot` kernel of the host, and the same
`macs3` run gives 598 different `ycorr` values of 1200 under `OPENBLAS_CORETYPE=Haswell` than under `SkylakeX` (checked). `PeakCallingOptions.ModelDotKernel` therefore reproduces both kernels from the OpenBLAS 0.3 sources
(`kernel/x86_64/ddot.c`, `ddot_microk_skylakex-2.c` AVX-512 branch, `ddot_microk_haswell-2.c`; `Avx512` default, `Avx2` = HASWELL / ZEN): `n & -16` elements through the kernel (four accumulators, FMA), the tail with FMA (SkylakeX)
or without (Haswell); numpy's pairwise summation (`DOUBLE_pairwise_sum`) gives the mean and standard deviation of the strand profiles. Verified against the files of 90 `macs3 callpeak` runs (80 simulated runs of the
earlier oracles + 7 `--trackline` variants + 3 Haswell-kernel `_model.r`): 307 files, 3 811 515 bytes, 0 differing. Not reproduced: other OpenBLAS kernels (Sandybridge, Nehalem, Bulldozer, ...: last digits of `ycorr` only; `d`
and the alternative sizes are the same), `--outdir` / file I/O (the caller writes the texts), `bdg` files for results without `IncludeTrack`.

*Sibling sub-commands.* `CompareBedGraphs` is `macs3 bdgcmp` (ppois, qpois, subtract, logFE, FE, logLR, slogLR, max; pseudocount and
scaling factor; float32) and `RefinePeakSummits` is `macs3 refinepeak` (SPP strand-balance summit). Both are checked row by row
against the macs3 3.1.0 output files.

*Sibling sub-commands (R3-A3).* `FilterDuplicateReads` (+ `FormatReadsAsBed`) is `macs3 filterdup` (`--keep-dup auto|all|N`; single-end tags keep the first element of
every strand array even at 0, fragments the first of every run; MACS3 3.1.0 ignores `-p` in the auto rule, this API honours it), `RandomSampleReads` is `macs3 randsample`
(`-p` / `-n`, numpy `RandomState` parity, one shared sampler with `callpeak --down-sample`), `PredictFragmentSize` is `macs3 predictd` (the `callpeak` model without
duplicate filtering; paired-end: mean fragment length), `PileupReads` is `macs3 pileup` (`--extsize`, `-B`, fragments), `OperateBedGraph` is `macs3 bdgopt`
(multiply, add, max, min, p2q), `CombineBedGraphReplicates` is `macs3 cmbreps` (fisher through `StatisticsHelper.Macs3ChiSquareEvenLogPValue`, max, mean) and
`CallDifferentialPeaks` (+ `FormatDifferentialPeaks`) is `macs3 bdgdiff` (three log10 likelihood ratios in float32, the same helpers as `bdgcmp`). `CreateParsedReads` wraps
intervals that did not come from a parser. All are checked against the files macs3 3.1.0 wrote on 102 simulated runs (`macs3_commands_oracle.jsonl.gz`). **MACS3 3.1.0
regression:** `BedGraph.p2q` (also in the 3.0.3 and master sources) has the rank update `# k += l` commented out, so `bdgopt -m p2q` returns p - log10(N) instead of the
Benjamini-Hochberg q-value; the implementation keeps the rank (MACS2 2.2.9.1 and MACS3 3.0.0-3.0.2, verified on MACS3 3.0.2). `bdgdiff` reproduces MACS3's pairing of a flagged
row with the preceding segment (also in MACS2). MCP: `filter_duplicate_reads`, `random_sample_reads`, `predict_fragment_size`, `pileup_reads`, `bedgraph_operate`,
`combine_bedgraph_replicates`, `differential_peaks`. *callvar (R3-A3.5).* `CallVariantsInPeaks` is `macs3 callvar --fermi auto|on|off` (SAPPER) on coordinate-sorted SAM text with MD tags (`AddMdTags` computes them from reference sequences exactly as `samtools calmd`): per peak the reads overlapping it (FLAG 4/256/512/2048 dropped, paired reads need FLAG 2 without 8, MAPQ 0/255 dropped, at most `-D` identical consecutive reads, top 5 % by edit count removed) rebuild the reference from CIGAR + MD, every position collects treatment and control allele counts with Phred base qualities (`-Q`), the two top alleles are scored by four binomial-quality likelihood models (homozygous major / minor, heterozygous without / with allele preference by greedy EM) with a BIC penalty, and the best model's genotype is reported if its genotype quality passes `-g` / `-G`; neighbouring deletions are merged and anchored as `fix_indels` does (including its `str(bytes)` anchor quirk). `FormatVariantsAsVcf` writes the macs3 VCF. Checked against macs3 3.1.0 on 74 simulated `--fermi off` runs (`macs3_callvar_oracle.jsonl.gz`) and 130 `--fermi auto|on` runs (`macs3_callvar_fermi_oracle.jsonl.gz`). *Local assembly (R3-A3.9).* `--fermi auto` (default) assembles a peak whose first-pass calls contain an indel or a reference-biased 0/1 call (allele ratio >= 0.85, reference on top); `on` always assembles. `FermiLiteAssembler` is a C# port of fermi-lite (`MAG_F_NO_SIMPL`, as MACS3 passes): bfc error correction, FMD-index unitigs, merge / tip-edge removal / simple bubble popping; its unitigs equal those of the C code on 28 read sets (`fermi_lite_oracle.jsonl.gz`). The passes MACS3 leaves off are optional (all off by default, R4-A10): `AggressiveTipTrimming` (`MAG_F_AGGRESSIVE` 0x20), `OpenBubblePopping` (`MAG_F_POPOPEN` 0x40), `SimplifyBubbles` (no `MAG_F_NO_SIMPL`), `TrimLength`/`TrimDepth` (`mag_g_trim_open`); 560 further assemblies equal the C code (`fermi_lite_aggressive_oracle.jsonl.gz`). The unitigs (or their reverse complements, kept unless the forward score is higher) are aligned to the reference of the peak with the `swalign.c` Smith-Waterman (2 / -3 / -10 / -2), those below 1.5 score per column are dropped, reads that are substrings of a unitig are mapped to it, the unmapped reads are re-assembled with `--fermi-overlap` and half of it (a float handed to a Cython int, truncated), and variants are called from the unitig columns; `auto` without an indel revisits only the biased positions, with an indel it calls the whole peak from the unitigs. A peak with no unitig under `on` crashes macs3 (TypeError; the port throws `InvalidOperationException`). MACS3 defects not copied: the BAM reader returns reads of neighbouring chromosomes from a shared BGZF block (the port reads the peak's chromosome only), and N-operation reads that shorten the rebuilt reference crash macs3 (the port throws `FormatException`). MCP: `call_variants_in_peaks`. Not provided: binary BAM input (B27); fermi-lite flags macs3 never sets (aggressive trimming, open-bubble popping, bubble simplification).

*HMMRATAC (R2-A3.6).* `CallHmmRatac` is `macs3 hmmratac` (Tarbell & Liu 2019, NAR 47:e91) on BEDPE fragments (`ReadInterval` / `ParsedReads`) or fragment-file
records (`ParseFragFragments`, count-weighted `PETrackII`, `Barcodes`, `MaxCount`). Steps, each equal to MACS3 3.1.0: `--remove-dup` and blacklist
(`-e`) filters; EM of the mono-/di-/tri-nucleosomal fragment-length means and stddevs on a seeded 10 % sample (`HMMR_EM`, float32, one-decimal rounding);
fragment-length weights (`pnorm2`, `--min-frag-p`) and the four digested signals (short, mono, di, tri); fold-change track (`pileup / mean`, or the short
signal with `PileupShort`); training regions between `-l` and `-u` (`call_peaks`, Python-`random` pick of `--maxTrain`, flanking and merging) or `-t`;
a three-state hmmlearn `GaussianHMM` (full covariance, k-means++ start from `RandomState(MT19937(SeedSequence(seed)))`, Baum-Welch 10 iterations,
tol 1e-2) or `PoissonHMM` on the 10 bp bins; labels by the sum of the state means (open = largest, background = smallest); posteriors of the candidate regions
(pre-scan at `-c`, flanking, merging, chunks of `--decoding-steps`) through the six-decimal text round trip; state path; nucleosome-open-nucleosome runs
longer than `--minlen`, refined on the fold-change signal into the narrowPeak regions (`HmmRatacResult.ToNarrowPeak()`); model JSON
(`HmmRatacModel.ToJson/FromJson`, `Model` skips training); `HmmRatacCutoffAnalysis` (`--cutoff-analysis-only`). The numeric engines are in
`Seqeron.Genomics.Infrastructure`: `KMeansClustering` (scikit-learn), `GaussianHmm` / `PoissonHmm` over `BaumWelchHmm` (hmmlearn), `PythonRandom`,
and `NumPyRandom.Dirichlet/Gamma/Shuffle(Generator)`. Verified against 14 `macs3 hmmratac` runs (every output file) plus 2 cutoff-analysis runs
and against hmmlearn / scikit-learn / numpy / CPython values. MACS3 behaviours that are kept (and locked by the oracle): the blacklist walk never tests
the last fragment of a chromosome, decoding chunks list chromosomes in reverse order, the last accessible region is not reported, and with `PileupShort`
the digested short signal is divided by the mean in place before the HMM reads it. `--remove-dup` with FRAG is rejected (MACS3 raises `AttributeError`). Binary `-f BAMPE` input is `ParseBamFragments` (R6-A1; `macs3 hmmratac -f BAMPE` on the BAM of the BEDPE oracle fragments gives the same 14 accessible regions). The EM reads chromosomes in name order where MACS3 iterates a hash-ordered set; this can change the last
float32 bit of an EM mean only.

**Imprinting.** `PredictImprintedGenesByCriterion` applies a published allelic-DMR criterion to maternal/paternal
methylation fractions: `Court2014` (average |Δβ| > 0.3 over ≥ 3 informative probes; optional normal-tissue conditions
β between the parental values and within 0.25–0.75; Court et al. 2014, Genome Res 24:554, Methods, PMC3975056 — the Limma
P < 0.05 leg needs per-probe data and is not evaluated) or `Akbari2022Delta` (|Δ| > 0.20; the p < 0.001 leg needs read
counts, see below). `ImprintingScore` is |Δ| and `HasDMR` the criterion outcome. `PredictImprintedGenes(genes)` is the `Akbari2022Delta` call
(R2-A7.2); the former default (`minDifference` 0.4, relative score, `HasDMR = |Δ| > 0.5`; library policy) and its `[Obsolete]`
`PredictImprintedGenesLegacy` were deleted (R3-A8.1). `PredictImprintedGenesFromAlleleCounts` adds the statistical version (Fisher exact +
Benjamini–Hochberg, Akbari 2022 defaults). Sequence-feature imprint classifiers (Luedi 2005/2007) are not implemented: the
final models are RBF-kernel SVMs/SMLR models whose support vectors, kernel width, intercept and feature scaling are not published
(only the feature-selection weights, Supplemental Tables 4–5, are) and their inputs need a genome-scale RepeatMasker/RGSiteScan
feature pipeline (audit A19 and R4-A11 / F171, retrieval attempted at every reachable source: see the EPIGEN-CHROM-001 Evidence) — not implemented, BLOCKED with proof.

**AIMER allele-specific methylated regions (R2-A1; Luo et al. 2024, Comput Struct Biotechnol J 23:566–576).** The SNP-independent
imprinting-like AMR caller is implemented from the published text and supplement (`EpigeneticsAnalyzer.AlleleSpecificMethylation.cs`):
`FitAimerBinMixture` / `CallAimerBin` (get_bin: two-group Bernoulli mixture over per-read CpG counts, E-step Q = α_j p(x|j)/p(x),
M-step m_j = ΣQM/ΣQl, α1 = mean Q, ≤ 100 cycles; per-read calls from `CallAimerReadCpGs` through the Bismark-conformant caller),
`ExtendAimerBins` (bin_extension: valid bin |m1−m2| > 0.85 and minor fraction > 0.3, valid bins chained at gap ≤ 700 bp with the bins in
between, region kept when mean diff > 0.9, max CpG > 10, mean minor fraction > 0.4, longest region per chromosome) and
`ScoreAimerRegions` (get_amr: logistic probability on diff score, length, CpG count and minor fraction, TSS ± 3 kb gene annotation, known-DMR
overlap, tissue-specific gene annotation / exclusion). **Open (DOABLE, halted, owner-run reference execution H2; proof in the EPIGEN-CHROM-001 Evidence and `B15-oracle-runs-handoff.md`):** the five logistic
coefficients of get_amr, the way the 300-bp window slides and reads are assigned to a bin, the EM start and stopping tolerance, and the
extension rule for bins at the region ends are not stated in the paper or supplement (the reference package ships them only inside compiled
modules, which are not inspected, by the campaign rule against reverse-engineering binaries); the coefficients are therefore a caller-supplied `AimerLogisticModel`, the window/read assignment is the
caller's, the EM start is a parameter. On the shipped example `bin.bed → extended.bed` the implementation reproduces 6 of the 9 shipped regions
exactly.

### 5.3 Conformance to Theory / Spec

**Implemented (verbatim from the cited theory/spec):**

- Present/absent (binary) treatment of each mark [1][2].
- Canonical mark-set → state mapping from the Roadmap 15/18-state models [3].
- Bivalent state detection for H3K4me3+H3K27me3 and H3K4me1+H3K27me3 [3].

**Also implemented (B15 review, oracle-checked against `ChromHMM.jar` v1.28):** the Roadmap 15/18-state models
(`ChromHmmModel.Roadmap15CoreMarks` / `Roadmap18CoreK27ac`, verbatim model files), forward-backward posteriors, ChromHMM
segmentation (each bin takes its maximum-posterior state — `MakeSegmentation` writes the argmax of `-printposterior`, not the
Viterbi path), single-locus 18-state calls with a stationary/initial/uniform prior, the Poisson-background binarization of
read counts (`BinarizeReadCounts`: present iff count ≥ max{t : P(X ≥ t) ≥ p}, never for count 0; control scaling
λ_i = mean · s_i / mean(s) with s_i = Σ_{|k−i|≤w}(control_k+u)/(2w+1); `-f`, `-g`, `-strictthresh`, missing = 2).

**Intentionally simplified (declared):**

- `PredictChromatinState`/`AnnotateHistoneModifications` are context-free single-locus calls over a caller-supplied presence threshold (no default, R3-A7.2): by default the Roadmap model argmax with the stationary prior (no transition context); the hand-written `SignatureTable` was deleted (R2-A7.3). Whole-chromosome decoding with the transition matrix is `SegmentChromatinStates`; read counts are binarized with `BinarizeReadCounts`.
- The collapse of the 15-/18-state mnemonics to the nine-class `ChromatinState` is an API-level summary and **not a result of the model** (audit R3-A7.3): the Roadmap release (`labelmap_/colormap_*.tab`, checked against the Kundaje-lab visualizer copy of the 18-state table) publishes only state number, mnemonic, description and colour per state, no nine-class grouping, so the table cannot be derived from the release files; use `RoadmapStateCall.Mnemonic` for the published states; the 15-state model has no H3K27ac, so its enhancers are all `WeakEnhancer`.

**Also implemented (audit A9/A10), oracle-checked against `ChromHMM.jar` v1.28:**

- `LearnChromHmmModel` — ChromHMM `LearnModel`: Baum-Welch training with the information, random (`java.util.Random`
  replicated) and load initialisations, incremental (default) or standard (`-p`) EM, pseudocounts, `-z` transition
  elimination, `-d`/`-r` stopping and the emission / transition / fixed state orderings. Initial, transition and emission
  probabilities agree with the jar to 1e-9 on ten option sets; `ChromHmmModel.Write` writes the jar's model file format.
- `OverlapEnrichment`, `NeighborhoodEnrichment`, `CompareModels`, `ReorderStates` / `ReorderSegments`,
  `ToBrowserDenseBed` / `ToBrowserExpandedBed` (with the Roadmap 15/18-state colormaps).
- MCP: `learn_chromatin_model`, `reorder_chromatin_model`, `compare_chromatin_models`, `chromatin_overlap_enrichment`,
  `chromatin_neighborhood_enrichment`, `chromatin_browser_bed`.

**Also implemented (audit R2-A4), byte-equal to `ChromHMM.jar` v1.28 on synthetic inputs (`TestData/Epigenetics/ChromHmmPrep`):**

- `BinarizeBed` / `BinarizeBam` (`EpigeneticsAnalyzer.BinarizeBed`, `BinarizeBam`, `BinarizeReads`): BED text and SAM text (BAM binary is the
  IO-BAM reader's job) to the jar's per-cell, per-chromosome binary, `-t` signal and `-o` control-signal files. Options: `-b -n -s -e -p -f -g
  -strictthresh -w -u -center -peaks -addchr -stacked -colfields -paired -mixed -splitcols -k -m -splitrows -j -i`, a single control for all marks or a
  control per mark, the missing-mark value 2 and signal -1. The count threshold is the existing Poisson rule (`PoissonPresenceCount`).
- `MergeBinary` (`-t binary|signal`, row splitting) and `ConvertGeneTable` (RefSeq-style and bigGenePred tables; TSS, TES, Gene, Exon, TSS window files
  and TSS/TES anchors; `-w`, `-nobin`, `-noheader`, `-biggenepred`; the chromosome-length table is an explicit argument).
- `StatePruning` (Euclidean or `-correlation`; nested `elim_N_<model>` initialization files, `Double.toString` number format) and `EvalSubset` (hard
  states, segments or posterior input; the confusion file with `NumberFormat` rounding). `ChromHmmEvalSubsetOptions` maps the jar's numerical switches to
  its code paths: `Many` (`-many`: emission products rescaled to maximum 1 after every mark, backward emission terms divided by their maximum),
  `ScaleBeta` (`-scalebeta`: backward variables normalised by their sum, alpha/beta floored at 1e-300) and `LowMemory` (`-lowmem`: one sequence's table of
  emission rows at a time, as `makeSegmentationConfusionWithLoad`; the numbers are those of the default path). Without options `EvalSubset` follows the jar's
  default path (emission products used directly, floored at 1e-300 when no state reaches it), which differs from `-many` only when the products underflow
  (hundreds of marks): `ChromHmmModel.Posterior(bins, scaleEmissions, scaleBeta)` is the one engine (`EmissionRow` + `ScaledForwardBackward`, shared with `LearnModel`);
  `Posterior(bins)`, `DecodeStates(bins)` and `SegmentChromatinStates(model, bins, binSize)` use the jar's default path, and the overloads with `scaleEmissions`/`scaleBeta`
  are `MakeSegmentation -many` / `-scalebeta` (MCP `segment_chromatin_states` `many`, `scaleBeta`; `eval_chromatin_subset` `many`, `scaleBeta`, `lowMemory`).
- MCP: `binarize_chromatin_reads`, `merge_chromatin_binary`, `convert_gene_table`, `prune_chromatin_states`, `eval_chromatin_subset`.

**Declared differences from the jar (none changes a result):** model files for `StatePruning` are passed in list order, which is the jar's directory-listing order; the jar's plain-text `MergeBinary -splitrows` writes only the first row of every split (data loss, verified) while its `-gzip` branch writes all rows,
and the library writes all rows; the jar keeps `bpresentcontrol` from the previous cell when a cell has no control row, the library resets it per cell;
with `-splitcols` and `-t` the jar writes the signal files to the wrong directory; its tokenizer misreads empty gene-table fields, which are rejected here.

**File layer (R4-A9, equal to the jar).** `ReadChromHmmText` / `ReadChromHmmFile` / `ReadChromHmmDirectory` read inputs as `Util.getBufferedReader` does (a name ending in `.gz` is gzip, anything else plain text; a `.gz` name that is not gzip is an `InvalidDataException`); `WriteChromHmmFiles(files, directory, gzip)` and `ChromHmmTextFile.GzipName/ToBytes(gzip)` write the `-gzip` outputs (`<name>.gz`, also the `-t` signal, `-o` control and `-splitrows` files); `ReadChromHmmFileSets(directory, type)` walks a `MergeBinary` input directory (non-hidden sub-directories sorted by name; in each the non-hidden files whose name contains `_<type>`), and `LoadChromHmmBinaryData` / `LoadChromHmmBinaryDirectory` load the `LearnModel` input directory (`loadDataFileStubs`: files containing `_binary`, not starting with a dot, sorted by name; first line `cell TAB chromosome`, the mark header, 0/1/2 per mark separated by tab or space, the jar's checks and its header-mismatch warning) into the `sequences` / `markNames` that `LearnChromHmmModel` takes. Compared with the jar on gzip inputs with decoys (hidden file and directory, unrelated files, a file beside the sub-directories): `BinarizeBed -gzip` (binary, signal, control, `-splitrows -j 7`), `MergeBinary -gzip` (also `-splitrows -j 9`) and `LearnModel` on a directory of `.gz` files give the jar's file names, the same decompressed text and the same model (`jar_layout_oracle.txt`, built from the public Java source). MCP: `binarize_chromatin_reads` and `merge_chromatin_binary` (`gzip`, `.gz` inputs as `base64`), `load_chromatin_binary_files`.

**Outside this API:** ChromHMM's image and web-page output and the BAM binary container (the table and options of every command are parameters, the files are named text or bytes).

### 5.4 Deviations and Assumptions (Optional)

| # | Item | Type | Impact | Status | Notes |
|---|------|------|--------|--------|-------|
| 1 | presence-call threshold value (signature table only; `BinarizeReadCounts` is ChromHMM's Poisson rule) | Assumption | controls binarization; state logic itself is sourced | resolved (R3-A7.2) | no default: the caller supplies `presenceThreshold` (ChromHMM `-g` semantics); tests pass 0.5 explicitly |
| 2 | H3K4me3 precedence over H3K4me1 at one locus | Assumption | classification when both active marks co-occur | accepted | Roadmap ranks TSS above Enh [3] |

## 6. Edge Cases and Limitations

### 6.1 Edge Cases

| Case | Expected Behavior | Rationale |
|------|-------------------|-----------|
| No mark ≥ threshold | `LowSignal` | Roadmap Quies [3] (INV-02) |
| H3K4me3 + H3K27me3 | `BivalentPromoter` | Roadmap TssBiv [3] (INV-03) |
| H3K4me3 + H3K4me1 (no repressive) | `ActivePromoter` | TSS ranks above Enh [3] |
| Negative / zero signals | treated as absent | below presence call |
| Mark exactly at threshold | counts as present | inclusive `>=` |

### 6.2 Limitations

`PredictChromatinState` is per-locus only and assumes pre-normalized (or ChromHMM-binarized) signals (use `ChromHmmModel`/`BinarizeReadCounts` for the
model with spatial context); the single-locus 18-state posterior depends on
the chosen prior and is near-tied for some patterns (H3K9me3 alone: ZNF/Rpts 0.441 vs Het 0.416).

## 7. Examples and Related Material (Optional)

### 7.1 Worked Example

**API usage example:**

```csharp
// H3K4me3 present with H3K27me3 present → bivalent/poised promoter (Roadmap TssBiv).
var state = EpigeneticsAnalyzer.PredictChromatinState(
    h3k4me3: 0.9, h3k4me1: 0.0, h3k27ac: 0.0,
    h3k36me3: 0.0, h3k27me3: 0.8, h3k9me3: 0.0);
// state == ChromatinState.BivalentPromoter
```

### 7.3 Related Tests, Evidence, or Documents

- Tests: [EpigeneticsAnalyzer_ChromatinState_Tests.cs](../../../tests/Seqeron/Seqeron.Genomics.Tests/Unit/Annotation/EpigeneticsAnalyzer_ChromatinState_Tests.cs) — covers `INV-01`–`INV-04`
- Evidence: [EPIGEN-CHROM-001-Evidence.md](../../../docs/Evidence/EPIGEN-CHROM-001-Evidence.md)
- Related algorithms: [CpG_Site_Detection](./CpG_Site_Detection.md)

## 8. References

1. Ernst J, Kellis M. 2012. ChromHMM: automating chromatin-state discovery and characterization. Nature Methods 9(3):215–216. https://doi.org/10.1038/nmeth.1906
2. Ernst J, Kellis M. ChromHMM software and manual (binarization into present/absent marks). http://compbio.mit.edu/ChromHMM/
3. Roadmap Epigenomics Consortium. Chromatin state learning (15-state core and 18-state expanded models). https://egg2.wustl.edu/roadmap/web_portal/chr_state_learning.html
4. Liang G et al. 2004. Distinct localization of histone H3 acetylation and H3-K4 methylation to the transcription start sites in the human genome. PNAS 101(19):7357–7362. https://doi.org/10.1073/pnas.0401866101
5. Rada-Iglesias A. 2018. Is H3K4me1 at enhancers correlative or causative? Nature Genetics 50(1):4–5. https://doi.org/10.1038/s41588-017-0018-3
6. Creyghton MP et al. 2010. Histone H3K27ac separates active from poised enhancers and predicts developmental state. PNAS 107(50):21931–21936. https://doi.org/10.1073/pnas.1016071107
7. Ferrari KJ et al. 2014. Polycomb-dependent H3K27me1 and H3K27me2 regulate active transcription and enhancer fidelity. Molecular Cell 53(1):49–62. https://doi.org/10.1016/j.molcel.2013.10.030
8. Nicetto D et al. 2019. H3K9me3-heterochromatin loss at protein-coding genes enables developmental lineage specification. Science 363(6424):294–297. https://doi.org/10.1126/science.aau0583
9. Kimura H. 2013. Histone modifications for human epigenome analysis. Journal of Human Genetics 58(7):439–445. https://doi.org/10.1038/jhg.2013.66
10. Roadmap Epigenomics Consortium et al. 2015. Integrative analysis of 111 reference human epigenomes. Nature 518:317–330; model files `model_15_coreMarks.txt`, `model_18_core_K27ac.txt`, https://egg2.wustl.edu/roadmap/data/byFileType/chromhmmSegmentations/ChmmModels/
11. Ernst J, Kellis M. 2017. Chromatin-state discovery and genome annotation with ChromHMM. Nature Protocols 12:2478–2492 (binarization, `ChromHMM.jar` v1.28 manual).
12. Zhang Y et al. 2008. Model-based analysis of ChIP-Seq (MACS). Genome Biology 9:R137; MACS3 3.1.0 `bdgpeakcall` (`MACS3/Signal/BedGraph.py`) and `callpeak` (`PeakDetect.py`, `CallPeakUnit.py`, `PileupV2.py`, `PeakModel.py`, `PairedEndTrack.py`).
13. Akbari V et al. 2022. Genome-wide detection of imprinted differentially methylated regions using nanopore sequencing. eLife 11:e77898 (allelic DMR p < 0.001, |Δ| > 0.20).
14. Court F et al. 2014. Genome-wide parent-of-origin DNA methylation analysis reveals the intricacies of human imprinting. Genome Research 24:554–569.

## MCP exposure

MCP (peak calling): `find_accessible_regions`, `call_peaks`, `call_hmmratac`; sibling MACS3 commands: `filter_duplicate_reads`, `random_sample_reads`, `predict_fragment_size`, `pileup_reads`, `bedgraph_operate`, `combine_bedgraph_replicates`, `differential_peaks`, `call_variants_in_peaks` (with `parse_alignment_reads`, `compare_bedgraphs`, `refine_peak_summits`).

MCP (model layer and imprinting): `predict_roadmap_chromatin_state`, `segment_chromatin_states`, `binarize_read_counts`, `predict_imprinted_genes_from_allele_counts`.

MCP (AIMER): `aimer_get_bin`, `aimer_bin_extension`, `aimer_get_amr`.

**Non-finite thresholds (audit R4-A4).** `presenceThreshold` (`PredictChromatinState`, `PredictRoadmap*ChromatinState`, `AnnotateHistoneModifications`), the ChromHMM `BinarizeReadCounts` / `BinarizeReads` thresholds and the accessibility `threshold` of `FindAccessibleRegions` must be finite: NaN or infinity raises `ArgumentOutOfRangeException` at the call instead of silently calling every mark absent / every region empty.
