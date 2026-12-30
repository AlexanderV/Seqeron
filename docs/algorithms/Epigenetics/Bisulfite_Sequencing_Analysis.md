# Bisulfite Sequencing Analysis

| Field | Value |
|-------|-------|
| Algorithm Group | Epigenetics |
| Test Unit ID | EPIGEN-BISULF-001 |
| Related Projects | Seqeron.Genomics.Annotation |
| Implementation Status | Production |
| Last Reviewed | 2026-12-23 (campaign review B15, audit R2-A5) |

## 1. Overview

Bisulfite sequencing analysis turns the chemistry of sodium-bisulfite treatment into
base-level DNA methylation calls. Sodium bisulfite converts unmethylated cytosine to
uracil (read as thymine) while leaving 5-methylcytosine unchanged, so methylation becomes
visible as a C↔T difference between a read and the reference [1]. This unit provides
specification-driven operations: an in-silico conversion simulator (top or bottom strand, complete
or — with a seeded random stream — incomplete conversion), a Bismark-style methylation caller from
aligned reads (every cytosine context, both strands), estimation of the non-conversion rate from an
unmethylated control, merging of the two strands of a symmetric CpG site into one unit, and a profile
aggregator that summarizes per-context methylation. Calling, estimation, merging and profiling are
deterministic functions of the input counts; the only random element is the optional incomplete-conversion
simulation, whose random stream is fixed by an explicit seed (§4.2).

## 2. Scientific / Formal Basis

### 2.1 Domain Context

DNA methylation in animals occurs predominantly at the 5-position of cytosine in the CpG
dinucleotide; plants additionally methylate CHG and CHH contexts (H = A, C, or T). Frommer
et al. (1992) introduced bisulfite genomic sequencing, which "yields a positive display of
5-methylcytosine residues": after treatment, a remaining cytosine marks a methylated
position, and a thymine marks an originally-unmethylated cytosine [1].

### 2.2 Core Model

**Conversion (Frommer 1992) [1].** For each base b at position i of a single strand:
- b is an unprotected cytosine → thymine (uracil, read as T);
- b is a protected (5-methyl) cytosine → cytosine (unchanged);
- otherwise → b unchanged.

**Methylation call (Krueger & Andrews 2011, Bismark) [2][5].** At a reference cytosine, a read
base C = methylated, a read base T = unmethylated (top strand, Bismark `CT` read conversion). On the
bottom strand the cytosine is the forward `G` and the read shows `G` = methylated, `A` = unmethylated
(Bismark `GA` read conversion, read shown in forward orientation); the context is read 5'→3' on the strand of the cytosine
(CpG: next base G; CHG: H then G; CHH: H, H; H = A/C/T). Any other read base and every cytosine whose
context contains an `N` is not a call. The methylation level (fraction)
is the Bismark percentage expressed in [0,1]:

```
level = methylated / (methylated + unmethylated)      [3]
```

**Non-conversion rate (methylpy [6], Schultz 2012 [4]).** On an unmethylated control (lambda
spike-in, chloroplast, chrM) every read C is an unconverted cytosine, so the background rate is
`r = Σ methylated reads / Σ (methylated + unmethylated reads)` pooled over the control's cytosines
(all contexts, both strands); `1 − r` is the conversion efficiency. `r` is the background of the binomial gate of
`GenerateMethylationProfile(sites, r, fdr)` (Schultz Box 1) and may be subtracted from the levels (Schultz: "the estimated
non-conversion rate can be subtracted from the mean or weighted methylation levels").

**Strand merging (Schultz 2012 [4]; Bismark `coverage2cytosine --merge_CpG` [7]; methylKit `destrand`).** CpG is symmetric: the top
`C` at *p* and the bottom `C` opposite the `G` at *p*+1 are one CpG. Their read counts are pooled,
`m = m₁ + m₂`, `n = n₁ + n₂`, `level = m/n`, reported at *p*; a strand measured alone keeps its counts, a unit without
coverage is dropped, and a pair whose measured strands differ by more than `--discordance` percentage points (levels rounded to
6 decimals) is held back. CHG sites made of CAG/CTG pair the same way at *p*+2 (opt-in extension; the opposite strand of CCG reads
CGG, a CpG, and is not paired as CHG).

**Per-context profile (Schultz 2012) [4].** For a set of cytosines of one context, the
weighted methylation level is the read-pooled fraction:

```
weighted level = Σ(methylated reads) / Σ(methylated + unmethylated reads)
              = Σ(levelᵢ · coverageᵢ) / Σ(coverageᵢ)                       [4]
```

### 2.4 Properties and Invariants

| ID | Invariant | Holds because |
|----|-----------|---------------|
| INV-01 | Conversion output length = input length | Per-base substitution only [1] |
| INV-02 | Protected cytosines stay C; unprotected C→T (case preserved) | Frommer conversion rule [1] |
| INV-03 | Non-cytosine bases are unchanged | Only cytosine reacts with bisulfite [1] |
| INV-04 | Each reported level ∈ [0,1], coverage ≥ 1 | level = meth/(meth+unmeth), denominator > 0 [3] |
| INV-05 | Per-context profile level = Σ(level·coverage)/Σ(coverage) | Weighted methylation definition [4] |
| INV-06 | Zero-coverage CpG sites are excluded from calling output | Percentage undefined when denominator = 0 [3] |
| INV-07 | Bottom-strand conversion of *s* = reverse complement of the top-strand conversion of revcomp(*s*) (protected indices mirrored) | Complementary strands [1] |
| INV-08 | With non-conversion rate *r*, each unprotected cytosine escapes iff its draw *u* < *r*; for a fixed seed the escaped set grows with *r* | Seeding contract (§4.2) |
| INV-09 | Merged unit counts = sum of the strand counts; merged coverage ≥ 1 | Pooling [4][7] |

## 3. Contract

### 3.1 Inputs and Parameters

| Name | Type | Default | Description | Constraints |
|------|------|---------|-------------|-------------|
| `sequence` | `string` | required | Strand to convert | Null/empty → `""`; case preserved |
| `methylatedPositions` | `IReadOnlySet<int>?` | `null` | 0-based protected cytosine indices | Null = none protected |
| `referenceSequence` | `string` | required | Reference for calling | Null/empty → no sites; ASCII-uppercased internally (non-ASCII letters are not folded) |
| `bisulfiteReads` | `IEnumerable<(string ReadSequence, int StartPosition)>` | required | Aligned top-strand reads, CpG calling | 0-based start; bases outside reference ignored; null → `ArgumentNullException` (eager) |
| `bisulfiteReads` (new overload) | `IEnumerable<BisulfiteRead(Sequence, StartPosition, ReverseStrand)>` | required | Aligned reads with their strand | `ReverseStrand` = bottom-strand read (G→A in forward orientation) |
| `contexts` | `IReadOnlySet<MethylationType>?` | `null` = CpG, CHG, CHH | Contexts reported by the new overload | |
| `nonConversionRate` (simulation) | `double` | 0 | Probability that an unprotected cytosine escapes conversion | in [0, 1] |
| `methylatedConversionRate` (simulation) | `double` | 0 | Probability that a protected (5-methyl)cytosine is converted anyway (over-conversion; caller-supplied) | in [0, 1] |
| `seed` / `random` (simulation) | `int` / `Random` | – | Random stream of the incomplete conversion | §4.2 |
| `reverseStrand` (simulation) | `bool` | `false` | Convert the bottom strand (forward G→A) | protected index = forward index of the G |
| `includeChg`, `maxDiscordance` (`MergeStrands`) | `bool`, `double?` | `false`, `null` | Pair CHG sites; hold back discordant CpGs (fraction of 1) | |
| `sites` | `IEnumerable<MethylationSite>` | required | Measured sites for the profile | Empty → zero profile |

### 3.2 Output / Return Value

| Field | Type | Description |
|-------|------|-------------|
| (conversion) | `string` | Converted strand, same length as input |
| `MethylationSite` | record | `Position` (0-based; bottom strand: forward index of the opposite G), `Type`, `Context` (5'→3' on the cytosine's strand), `MethylationLevel` ∈ [0,1], `Coverage`, `ReverseStrand` |
| (non-conversion rate) | `double` | Σ methylated / Σ coverage of the control, in [0, 1] |
| (merged sites) | list | one `MethylationSite` per symmetric unit at the top-strand position, counts pooled |
| `MethylationProfile` | record | Global/CpG/CHG/CHH weighted levels, total/methylated CpG counts, per-position levels |

### 3.3 Preconditions and Validation

Indexing is 0-based. Sequences are case-insensitive for context/calling (ASCII upper-casing,
`SequenceCase.ToUpperAscii`: U+017F "ſ" is not read as `S`); the conversion simulator preserves case. Accepted alphabet is DNA {A,C,G,T};
a CpG requires both the C and the following G (the last reference base cannot start a CpG).
A read base at a reference-C position that is neither C nor T is not a valid bisulfite call
and is ignored. Null or empty `sequence`/`referenceSequence` produce empty results; an empty
`sites` enumerable produces an all-zero `MethylationProfile`.

## 4. Algorithm

### 4.1 High-Level Steps

1. **Conversion:** iterate bases; emit T (or t) for unprotected cytosines, keep protected
   cytosines and all non-cytosines.
2. **Calling:** locate reference CpG sites; for each aligned read, at every covered CpG
   tally C (methylated) and T (unmethylated); emit level = meth/(meth+unmeth) and coverage
   for sites with coverage > 0.
3. **Profile:** split sites by context; compute the read-pooled weighted level per context
   and globally.
4. **Control / merge (optional):** estimate the non-conversion rate from an unmethylated control and use it as the
   binomial-gate background; pool the two strands of each CpG.
5. **Alignment (optional, Bismark scheme, single-end):** convert every read C->T (G->A for non-directional / PBAT libraries) and the genome C->T and
   G->A in silico; align end-to-end with the Bowtie 2 port (`--score_min L,0,-0.2`, gaps 5+3n, `--ignore-quals`) to the strand instances of the library
   (directional OT/OB; non-directional also CTOT/CTOB; PBAT CTOT/CTOB); keep the unique best hit by Bismark's `check_results_single_end` rule
   (alignments keyed by position, `AS == XS` ambiguous, tie of the two best candidates ambiguous, second-best update rule); drop reads whose
   2-base context flank leaves the chromosome; hand the unique reads (with the CIGAR) to the calling of step 2.

### 4.2 Decision Rules, Scoring, Reference Tables, or Data Structures

- **Seeding contract of the incomplete-conversion simulation.** The stream is `new Random(seed)` (or the caller's `Random`).
  Scanning the sequence from index 0, each *unprotected* target cytosine (forward `C`/`c`, or `G`/`g` for the bottom strand)
  consumes exactly one `NextDouble()` *u* and escapes conversion iff *u* < `nonConversionRate`; protected cytosines and other bases
  consume nothing; with rate 0 nothing is drawn (identical to the deterministic simulation). With `methylatedConversionRate` > 0
  (over-conversion of 5mC, which the ideal protocol leaves intact [1][8]; the rate is the caller's) every target cytosine consumes one draw and a protected
  one converts iff *u* < `methylatedConversionRate`; no default rate is assumed. Equal arguments therefore always give the same string.
- **Calling from reads as the Bismark methylation extractor does** (`BisulfiteCallingOptions`) [9]: end trimming
  (`IgnoreFivePrime`/`IgnoreThreePrime`, `…Read2`) is applied in sequencing orientation; for read pairs the positions of read 2 that
  lie inside read 1's span are dropped (`--no_overlap`, default) unless `IncludeOverlap`; `ComputeMBias[Pairs]` counts calls per read
  number, context and 1-based position of the trimmed read (`M-bias.txt`); `MinBaseQuality` skips calls of bases below that Phred
  value (methylKit `processBismarkAln` `minqual` [10]; 0 = off).
- Methylation call symbols (Bismark) [3]: `z/Z` CpG, `x/X` CHG, `h/H` CHH; lowercase =
  unmethylated, uppercase = methylated. This unit reports the numeric level rather than the
  symbol but uses the same C=methylated / T=unmethylated rule.

### 4.3 Complexity

| Operation | Time | Space | Notes |
|-----------|------|-------|-------|
| Conversion | O(n) | O(n) | One pass over the strand |
| Calling | O(R·L + n) | O(n) | R reads of length L, n reference length (context table of both strands) |
| Estimate / merge | O(k log k) | O(k) | k control / merged sites |
| Profile | O(k) | O(k) | k input sites |

## 5. Implementation Notes

### 5.1 Location and Entry Points

**Implementation location:** [EpigeneticsAnalyzer.cs](../../../src/Seqeron/Algorithms/Seqeron.Genomics.Annotation/EpigeneticsAnalyzer.cs)

- `EpigeneticsAnalyzer.SimulateBisulfiteConversion(sequence, methylatedPositions)`: in-silico conversion of one strand.
- `EpigeneticsAnalyzer.CalculateMethylationFromBisulfite(referenceSequence, bisulfiteReads)`: per-CpG calling, top strand (tuple reads).
- `EpigeneticsAnalyzer.CalculateMethylationFromBisulfite(referenceSequence, IEnumerable<BisulfiteRead>, contexts)`: Bismark-style calling in CpG/CHG/CHH on both strands.
- `EpigeneticsAnalyzer.CalculateMethylationFromBisulfite(…, contexts, BisulfiteCallingOptions)`, `CalculateMethylationFromBisulfitePairs`, `ComputeMBias`, `ComputeMBiasPairs` ([EpigeneticsAnalyzer.BisulfiteExtraction.cs](../../../src/Seqeron/Algorithms/Seqeron.Genomics.Annotation/EpigeneticsAnalyzer.BisulfiteExtraction.cs)).
- `EpigeneticsAnalyzer.EstimateNonConversionRate(sites)` / `(controlReference, controlReads, contexts)`, `SubtractNonConversionRate(profile, rate)`.
- `EpigeneticsAnalyzer.MergeStrands(sites, includeChg, maxDiscordance[, out discordantPairs])`.
- `EpigeneticsAnalyzer.SimulateBisulfiteConversion(sequence, methylatedPositions, reverseStrand)` and `(…, nonConversionRate, seed | random, reverseStrand)`.
- `EpigeneticsAnalyzer.GenerateMethylationProfileByLevel(sites, levelCutoff)` (ungated; the cut-off of the descriptive CpG count is the caller's, no default) and `GenerateMethylationProfile(sites, nonConversionRate, fdr)` (binomial gate): per-context weighted aggregation.
- `BisulfiteGenome`, `EpigeneticsAnalyzer.AlignBisulfiteReads(genome, reads, BisulfiteAlignmentOptions)`, `SummarizeBisulfiteAlignments`, `CalculateMethylationFromBisulfiteAlignments`, `CalculateMethylationFromBisulfiteReads` ([EpigeneticsAnalyzer.BisulfiteAlignment.cs](../../../src/Seqeron/Algorithms/Seqeron.Genomics.Annotation/EpigeneticsAnalyzer.BisulfiteAlignment.cs)): Bismark read alignment (A17); `BisulfiteRead.Cigar` gives the gapped-read context.

### 5.2 Current Behavior

Conversion preserves input case and converts one strand per call (top by default). Calling classifies every reference cytosine on
both strands once (`GetMethylationContext`, the Bismark-verified classifier of EPIGEN-METHYL-001) and counts C/T (top reads) or
G/A (bottom reads) read bases at the classified cytosines of the requested contexts; the tuple overload is the CpG / top-strand case. Sites with no coverage are omitted. The profile uses the weighted methylation level and
falls back to an unweighted mean of per-site levels only when total coverage is zero
(e.g. sequence-only sites), so such sites are not silently dropped.

**Search reuse:** the only "find occurrences" step is locating CpG dinucleotides, a single
linear scan over the reference (`FindCpGSites`). The repository suffix tree is not used: a
suffix tree pays off for many queries of varying patterns against one text, whereas this is
one fixed two-character pattern in one pass — O(n) scanning is already optimal and simpler.

### 5.3 Conformance to Theory / Spec

**Implemented (verbatim from the cited theory/spec):**

- Unmethylated C → T, 5mC stays C, non-C unchanged (Frommer 1992) [1]; bottom strand G → A in forward orientation.
- Read C = methylated, read T = unmethylated at a reference cytosine; bottom strand G/A (Krueger & Andrews 2011) [2] — equal to the unmodified Bismark v0.24.2 `methylation_call` on 300 random genomes (16,364 calls, all contexts, both strands) [5].
- Non-conversion rate = Σ methylated / Σ coverage of an unmethylated control — equal to methylpy 1.4.7 `calculate_non_conversion_rate` on 10 control sets [6].
- Strand merge = pooled counts of top C and bottom C — equal to Bismark v0.24.2 `coverage2cytosine --merge_CpG [--discordance]` on 60 genomes (106 discordant pairs) [7].
- level = methylated / (methylated + unmethylated) (Bismark) [3].
- Per-context weighted methylation level Σ(meth)/Σ(meth+unmeth) (Schultz 2012) [4].

- M-bias trimming, mate-overlap removal and the M-bias table — equal to the Bismark v0.24.2 `bismark_methylation_extractor` on 240 generated single- and paired-end cases (8251 calls) [9].
- Single-end read alignment (A17) — equal to Bismark v0.24.2 + bowtie2 2.5.2 on 714 simulated reads over a 50 kb two-chromosome genome in the directional, non-directional and PBAT modes: chromosome, position, strand, CIGAR, AS, XS and MAPQ agree for every read (23 gapped unique reads included); the calls of the chain equal `bismark_methylation_extractor` (5565 cytosines / 6623 calls non-directional, 3942 / 4400 directional, 2101 / 2241 PBAT) [5, 9]. The committed oracle is a 300-read / 21.9 kb subset (`TestData/Epigenetics/bismark_aligner_*`). Gapped reads are called on Bismark's read-aligned pseudo-genomic string (deletions omitted, insertions / soft clips `X`, 2 flank bases each side), so a cytosine near an indel can get another context than on the reference; a cytosine called in two contexts is reported once per context.

**Intentionally simplified:**

- (none)

**Not implemented:**

- Bismark options that are not alignments of reads: `--hisat2` and `--minimap2` (other aligners; BLOCKED with proof in review B15, R2-A5b; `--bowtie1` is not an option of Bismark v0.24.2, removed in 0.21.0), `--multicore` (each spawned instance aligns every n-th read, `bismark` v0.24.2 lines 169 and 234 `($line_count - $offset) % $multicore == 0`, and the per-instance BAM / report files are merged afterwards; reads are aligned independently, so the per-read results do not depend on it; the library parallelises with `Parallel.For` instead). Bismark's own `--gzip` is not a gap: it only compresses the temporary bisulfite-converted read files (`bismark` v0.24.2 help text and `$temp .= '.gz'`, lines 136-142), which the library does not write.
- `bismark2bedGraph --counts` (a no-op in the script).

**File layout (R4-A9, equal to the Perl scripts as black boxes).** `GenerateCytosineReportFiles` (`CytosineReportOptions.SplitByChromosome`, `.Gzip`) and `GenerateDrachReportFiles` return the output files of `coverage2cytosine` with the names the script derives from `-o`: one report, context summary, NOMe/GpC/merged/discordant coverage per coverage block of a chromosome with `--split_by_chromosome` (`<o>.chr<chromosome>.CpG_report.txt`, a chromosome that returns later overwrites its earlier file, a chromosome absent from the genome gives empty files, the chromosomes without coverage follow in sorted order when the threshold is 0; the script prints the whole-genome context summary into the file of the last chromosome it opened and leaves the other summaries empty, kept), `.gz` names with `--gzip` (the context summary and the zero-based bedGraph coverage stay plain, as in the script; `CytosineReportFile.ToBytes()` gives the gzip stream), the drop of a trailing `.CpG_report.txt` / `.CX_report.txt` from `-o`, and `--split_by_chromosome` with `--merge_CpG` rejected as the script does. `BismarkBedGraphResult.ToFiles` names the `bismark2bedGraph` files (`.bedGraph.gz`, `.bismark.cov.gz` by default, the `.gz` appended to `-o` when missing, the zero-based file `<o>.bedGraph.gz.bismark.zero.cov`, an effect of the script appending `.gz` before it looks for the `bedGraph` suffix). 24 `coverage2cytosine` and 5 `bismark2bedGraph` runs of the real scripts (split, gzip, both, every report type, the name rules) are compared file by file, line by line (`bismark_c2c_layout_oracle.tsv.gz`).

**Main outputs of the scripts (R5-A1 / R5-A2, equal to the Bismark v0.24.2 Perl scripts as black boxes, bowtie2 2.5.2).** `FormatBismarkSam` (SE and PE; FLAG 0/16 and 99/147/83/163 (`--old_flag`: 67/131/115/179), `NM MD XM XR XG [XA XB] [RG] [YS]` in the script's order, `@HD/@SQ/@RG/@PG` header, `U/u` in XM for a context beyond the read end) and `FormatBismarkAlignmentReport` (`_SE_report.txt` / `_PE_report.txt`, text equal on 16 runs: directional / non-directional / PBAT, local, option variants; the option line, elapsed time and command line are caller facts). `GenerateExtractorFiles` (`BismarkExtractorOptions`: strand-specific, `--comprehensive`, `--merge_non_CpG`, `--no_header`, `--gzip`) returns the raw per-read files `id TAB +/- TAB chr TAB pos TAB call` with the script's names, the `_splitting_report.txt` and the `M-bias.txt` (R1/R2 for pairs), equal to the script on 8 runs x 7-8 option sets (231,091 rows; `--ignore*`, `--no_overlap`); the script's own position shift for soft-clipped reads with `--ignore` (it counts `S` as a genomic base) is reproduced in these files only (`extractorSoftClipShift`), the aggregating pipelines keep true positions. `NucleotideCoverage` / `FormatNucleotideCoverage` / `FormatGenomicNucleotideFrequencies` (`bam2nuc`: mono- and di-nucleotide counts of the genomic sequence under reads without I/D/S/N, reverse complement for OB/CTOB; 8 runs, 328 rows). `ConvertGenomeFiles` (`bismark_genome_preparation` step II, `--single_fasta`, `--slam`: the line structure of the input is kept, `CT_conversion/` and `GA_conversion/` files, the conversion counts; 6 genomes x 3 modes, 2,258 rows). `FormatBismarkSummaryReport` (`bismark2summary` text table from the alignment / deduplication / splitting reports; 380 rows). The HTML of `bismark2report` / `bismark2summary` and the PNG M-bias plots are renderings of these tables and are not algorithms (B15 R3-B5). `--yacht`, `NOMe_filtering`, `bismark2bedGraph --ucsc / --remove_spaces / --scaffolds` and `bismark --slam / --icpc` are provided (R6-A3, next paragraph). Oracle data: `TestData/Epigenetics/bismark_{main,extractor_files,bam2nuc,summary,genome_conversion}_oracle.tsv.gz`, generators `tools/review/oracles/B15/bismark_*_oracle.py`.

**BAM output (R6-A1, `bismark --bam`).** `FormatBismarkBam` (SE and PE) writes the `FormatBismarkSam` records and header as a binary BAM with `BamWriter` (`IO/BamWriter.cs`; `bismark --bam` pipes the SAM through `samtools view -bSh`). The uncompressed BAM content equals what samtools 1.19.2 makes of the real `bismark` v0.24.2 SAM text on 15 runs (directional / non-directional / PBAT, local, option variants; `--sam-no-hd` has no `@SQ` lines and is refused, as samtools cannot encode it); the compressed bytes depend on the deflate implementation. CRAM (`--cram`) stays BLOCKED.

**Yacht, NOMe_filtering, bedGraph options, SLAM-seq (R6-A3, equal to the Bismark v0.24.2 Perl scripts as black boxes, bowtie2 2.5.2, GNU sort 9.4).** `BismarkExtractorOptions.Yacht` (`--yacht`, single-end only, implies `--comprehensive --merge_non_CpG`): the single `any_C_context_<input>.txt` file, every line with three more columns (read start, read end, orientation computed by the script's CIGAR / `--ignore` arithmetic: a forward read starts at its first aligned base, a reverse read lists its right end first); the splitting report says "comprehensive" and the merge note; paired input is rejected as by the script. `FilterNomeSeq` / `FormatNomeFiltering` (`NOMe_filtering`): consecutive lines of one read id form a read; a read is used when `start - 2 > 1` and `chromosome length >= start - 2 + read length + 4` (start = first column, the right end of a reverse read); a CpG counts only in ACG / TCG context (`Z` / `z`), a GpC only as GC[ACT] (`X x H h` must agree with the genome context); output `<input>.manOwar.txt.gz`; an empty file, a line with fewer than 8 columns or an unknown chromosome behave as in the script (death / unsuitable read). `ConvertBismarkToBedGraph(scaffolds)` / `BismarkBedGraphResult.ToFiles(ucsc)` / `RemoveSpacesFromExtractorOutput`: `--ucsc` writes `<name>_UCSC.bedGraph.gz` (`chr` prefix, `MT` -> `chrM`); `--remove_spaces` writes `<file>.spaces_removed.txt` (first five columns, `\s+` -> `_`; ids with a space without it garble the script's own sort, so the library rejects them); `--scaffolds` / `--gazillion` change the chromosome order to `sort -k3,3V` (`GnuVersionCompare`, the gnulib `filevercmp` port; names equal under version order but different are rejected because the script then orders by read id); source check: `--ample_memory` and `--buffer_size` only change how the script sorts and give identical text (oracle runs `ample`, `buffer`, `buffer_pct`). `BisulfiteGenome(chromosomes, slam: true)` (`--slam`, genome prepared with `bismark_genome_preparation --slam`): reads and genome are converted T->C (CT instance) and A->G (GA instance); `methylation_call_slam` gives only `z` (T stayed T) and `Z` (T read as C), no context and no `U`; SAM, report, extractor files and the call strings follow the genome flag (MAPQ is unchanged); `BisulfiteAlignmentOptions.Icpc` (`--icpc`) cuts read ids at the first space or tab (`fix_IDs`). Finding fixed on the way: the report no longer prints the "sequence IDs contain tab-stops" warning for FASTQ reads (the script counts tabs after `fix_IDs` removed them, so the warning is dead code). Oracle data: `TestData/Epigenetics/bismark_{yacht_nome,bedgraph_extras,slam}_oracle.tsv.gz`, reads `bismark_{slam,icpc}_*.fq`, generators `tools/review/oracles/B15/bismark_{yacht_nome,bedgraph_extras,slam}_oracle.py`; tests `EpigeneticsAnalyzer_BismarkYachtNome_Tests` (52), `_BismarkBedGraphExtras_Tests` (25), `_BismarkSlamIcpc_Tests` (58); MCP `nome_filtering` and the parameters `yacht`, `ucsc`, `scaffolds`, `removeSpaces`, `slam`, `icpc`.

Implemented since (R3-A5, equal to the Bismark v0.24.2 Perl scripts as black boxes, bowtie2 2.5.2 for the alignments): the stages after the aligner. `DeduplicateBismark[Pairs]` / `DeduplicateBismarkAlignments` / `DeduplicateBismarkPairAlignments` (`deduplicate_bismark -s/-p [--barcode]`: strand + chromosome + start for OT/CTOB, end for CTOT/OB, mate 1 start + mate 2 end for pairs; the first alignment is kept; 105/41/19/64 and 236/93/43/143 analysed/removed/positions/leftover on the 256-read corpus), `BismarkMethylationCalls` (the `XM:Z` strings) with `FilterNonConversion[Pairs]` (`filter_non_conversion`: `--threshold`, `--consecutive`, `--percentage_cutoff` / `--minimum_count`; 11 option sets x 236 reads / 190 pairs), `ConvertBismarkToBedGraph` + `ParseMethylationExtractorOutput` (`bismark2bedGraph`: `--cutoff`, `--CX`, `--zero_based`, the script's chromosome order, `%.15g` percentages; 13 runs and 4 hand-written files) and `GenerateCytosineReport` / `GenerateDrachReport` (`coverage2cytosine`: the genome-wide report incl. zero coverage, `--CX`, `--zero_based`, `--ff`, `--coverage_threshold`, `--nome-seq`, `--gc`, `--merge_CpG` / `--discordance` on report lines, `--drach`, the context summary; 29 settings on two corpora). The Perl `sprintf` rounding (exact binary value, half to even) is reproduced; MCP `deduplicate_bisulfite_alignments`, `filter_non_converted_reads`, `bismark_bedgraph`, `bismark_cytosine_report`. Declared deviations: chromosome names that collide after the script's `|`/`/` replacement and barcode reads without `:word` are rejected where the script mixes or reuses a stale match.

Implemented since the first audit (R2-A5, equal to Bismark v0.24.2 / bowtie2 2.5.2 on simulated corpora): paired-end alignment `AlignBisulfiteReadPairs` (four Bowtie 2 pair-mode instances, `--no-mixed --no-discordant --dovetail`, `-I/-X`, Bismark `check_results_paired_end` and pair `calc_mapq`; 359 pairs x directional / non-directional / PBAT), calling of gapped mates in the paired extractor (`bismark_methylation_extractor -p`, 0 differences), `--local` (single-end and pairs, `G,20,8`, Bismark's local MAPQ table), `-L -N -D -R -i` (`Search`), `--rdg/--rfg`, `--non_bs_mm` (XA/XB), `--ambig_bam` (first ambiguous Bowtie 2 record), `--un`/`--ambiguous` routing, `--phred64-quals` (`--quals` / `--phred33-quals` is the default). MCP: `align_bisulfite_read_pairs`, `methylation_from_bisulfite_read_pairs`, and the new options of `align_bisulfite_reads` / `methylation_from_bisulfite_reads`.

### 5.4 Deviations and Assumptions

| # | Item | Type | Impact | Status | Notes |
|---|------|------|--------|--------|-------|
| 1 | Registry signature `CalculateMethylationFromBisulfite(bsSeq, refSeq)` | Deviation | Per-site coverage needs per-read input | accepted | Implemented as `(referenceSequence, bisulfiteReads)`; a single converted string carries no read multiplicity. See TestSpec §7. |
| 2 | One strand per conversion call | Assumption | Output reflects the chosen strand only (top by default, bottom with `reverseStrand`) | accepted | Frommer protocol is strand-specific [1]; the two strands are separate molecules. |
| 3 | CHG strand pairing in `MergeStrands` (opt-in) | Extension | CAG/CTG pairs pooled like CpG | accepted | Bismark/methylKit/Schultz define the merge for CpG; the CHG pairing offset (+2) is verified on the Bismark CT/GA corpus (CCG pairs with a CpG and is left unpaired). |
| 4 | Estimated rate from `round(level·coverage)` for `MethylationSite` input | Convention | Exact for counts from the callers | accepted | Reads overload uses the raw counts. |

## 6. Edge Cases and Limitations

### 6.1 Edge Cases

| Case | Expected Behavior | Rationale |
|------|-------------------|-----------|
| Null/empty sequence | `""` | Validation contract |
| No cytosines | Returned unchanged | Only C reacts [1] |
| Lowercase c | → t (case preserved) | Conversion contract |
| CpG with no covering read | Site excluded | Percentage undefined [3] |
| Read base A/G at CpG C | Call ignored | Not a valid bisulfite call [2] |
| Read past reference end | Extra bases ignored | Out-of-reference [2] |
| Empty site list | Zero profile | Validation contract |

### 6.2 Limitations

The Bowtie 2 indexes of the two converted genomes are built once per `BisulfiteGenome` (`SequenceAssembler.Bowtie2ReferenceIndex`; a 5 Mb genome with 2,000 reads aligns in seconds); the default tuple overload calls CpG on the top strand only (the
`BisulfiteRead` overload calls every context on both strands). Significance testing is the binomial gate of
`GenerateMethylationProfile(sites, rate, fdr)` (EPIGEN-METHYL-001). For full-genome BS-seq use a dedicated aligner/caller; this is a
correctness-focused reference for the conversion, calling, control-rate and strand-merge formulas.

## 7. Examples and Related Material

### 7.1 Worked Example

**API usage example:**

```csharp
// Conversion: unmethylated cytosines become T; protected C@1 stays C.
string converted = EpigeneticsAnalyzer.SimulateBisulfiteConversion(
    "ACGTCGAA", new HashSet<int> { 1 });           // "ACGTTGAA"

// Calling: one methylated (C) and one unmethylated (T) read at CpG index 1 -> level 0.5.
var sites = EpigeneticsAnalyzer.CalculateMethylationFromBisulfite(
    "ACGTACGT",
    new[] { ("C", 1), ("T", 1) });                 // level 0.5, coverage 2
```

**Bottom strand, merge and control rate:**

```csharp
// Bottom-strand read of ACGTACGT shows A at the converted G@2 and G at the protected G@6 (Bismark GA).
var calls = EpigeneticsAnalyzer.CalculateMethylationFromBisulfite(
    "ACGTACGT",
    new[] { new EpigeneticsAnalyzer.BisulfiteRead("ACGTACGT", 0), new EpigeneticsAnalyzer.BisulfiteRead("ACATACGT", 0, ReverseStrand: true) });
var merged = EpigeneticsAnalyzer.MergeStrands(calls);   // CpG 1: 1 of 2 methylated (top C + bottom G→A); CpG 5: 2 of 2
// Incomplete conversion, reproducible: each unprotected C escapes with probability 0.02 (seed fixes the draws).
string bs = EpigeneticsAnalyzer.SimulateBisulfiteConversion("ACGTCGAA", null, nonConversionRate: 0.02, seed: 7);
// Background for the Schultz binomial gate, from an unmethylated control (e.g. lambda reads):
double r = EpigeneticsAnalyzer.EstimateNonConversionRate(lambdaReference, lambdaReads);
```

**Numerical walk-through (weighted profile, Schultz 2012 [4]):** two CpG sites with
levels 1.0 (coverage 10) and 0.0 (coverage 30) give weighted CpG methylation
(1.0·10 + 0.0·30)/(10+30) = 10/40 = 0.25 — not the unweighted mean 0.5.

### 7.3 Related Tests, Evidence, or Documents

- Tests: [EpigeneticsAnalyzer_Bisulfite_Tests.cs](../../../tests/Seqeron/Seqeron.Genomics.Tests/Unit/Annotation/EpigeneticsAnalyzer_Bisulfite_Tests.cs) — covers INV-01..INV-06; [EpigeneticsAnalyzer_BisulfiteCalling_Tests.cs](../../../tests/Seqeron/Seqeron.Genomics.Tests/Unit/Annotation/EpigeneticsAnalyzer_BisulfiteCalling_Tests.cs) — Bismark / methylpy oracles, INV-07..INV-09
- Tests: [EpigeneticsAnalyzer_BisulfiteExtraction_Tests.cs](../../../tests/Seqeron/Seqeron.Genomics.Tests/Unit/Annotation/EpigeneticsAnalyzer_BisulfiteExtraction_Tests.cs) — Bismark extractor oracle, over-conversion
- Tests: [EpigeneticsAnalyzer_BisulfiteAlignment_Tests.cs](../../../tests/Seqeron/Seqeron.Genomics.Tests/Unit/Annotation/EpigeneticsAnalyzer_BisulfiteAlignment_Tests.cs) — Bismark aligner / extractor oracles (nd, d, pbat), strands, ambiguity, gapped context
- Evidence: [EPIGEN-BISULF-001-Evidence.md](../../../docs/Evidence/EPIGEN-BISULF-001-Evidence.md)
- Related algorithms: [Methylation_Analysis](./Methylation_Analysis.md), [CpG_Site_Detection](./CpG_Site_Detection.md)

## 8. References

1. Frommer M, McDonald LE, Millar DS, Collis CM, Watt F, Grigg GW, Molloy PL, Paul CL. 1992. A genomic sequencing protocol that yields a positive display of 5-methylcytosine residues in individual DNA strands. Proc Natl Acad Sci USA 89(5):1827–1831. https://doi.org/10.1073/pnas.89.5.1827
2. Krueger F, Andrews SR. 2011. Bismark: a flexible aligner and methylation caller for Bisulfite-Seq applications. Bioinformatics 27(11):1571–1572. https://doi.org/10.1093/bioinformatics/btr167
3. Babraham Bioinformatics. 2016. Bismark Bisulfite Mapper – User Guide v0.15.0. https://www.bioinformatics.babraham.ac.uk/projects/bismark/Bismark_User_Guide_v0.15.0.pdf
4. Schultz MD, Schmitz RJ, Ecker JR. 2012. 'Leveling' the playing field for analyses of single-base resolution DNA methylomes. Trends Genet. 28(12):583–585. https://doi.org/10.1016/j.tig.2012.10.012
5. Krueger F. Bismark v0.24.2 `bismark` script, subroutine `methylation_call` (raw.githubusercontent.com/FelixKrueger/Bismark/v0.24.2/bismark), run unmodified as oracle.
6. methylpy 1.4.7 (PyPI sdist), `methylpy/call_mc_se.py` `calculate_non_conversion_rate` (non-conversion = Σ mc / Σ total over the control chromosome or range).
7. Krueger F. Bismark v0.24.2 `coverage2cytosine`, `--merge_CpG` / `--discordance` (`combine_CpGs_to_single_CG_entity`), run unmodified as oracle.
8. Clark SJ, Harrison J, Paul CL, Frommer M. 1994. High sensitivity mapping of methylated cytosines. Nucleic Acids Res 22(15):2990–2997. https://doi.org/10.1093/nar/22.15.2990
9. Krueger F. Bismark v0.24.2 `bismark_methylation_extractor` (`--ignore*`, `--no_overlap`, `M-bias.txt`), run as oracle with only its progress `sleep` calls removed.
10. Akalin A et al. methylKit `src/methCall.cpp` (`processBismarkAln`, `minqual`).
11. Hansen KD, Langmead B, Irizarry RA. 2012. BSmooth: from whole genome bisulfite sequencing reads to differentially methylated regions. Genome Biology 13:R83 (M-bias).

12. Krueger F. Bismark v0.24.2 `deduplicate_bismark`, `filter_non_conversion`, `bismark2bedGraph`, `coverage2cytosine` (raw.githubusercontent.com/FelixKrueger/Bismark/v0.24.2/), run unmodified (only the progress `sleep` calls removed) as oracles.

## MCP exposure

MCP: `deduplicate_bisulfite_alignments`, `bismark_methylation_calls`, `filter_non_converted_reads`, `bismark_methylation_extractor_files`, `bismark_bedgraph`, `bismark_cytosine_report`, `merge_methylation_strands`, `methylation_from_bisulfite` (pairs, trimming, quality, cigar), `bisulfite_mbias`, `align_bisulfite_reads`, `methylation_from_bisulfite_reads`, `simulate_bisulfite_conversion`.
- **2026-12-30**: Audit R4-A3 (B15) — MCP `bismark_methylation_calls` (XM:Z of reads, pairs or placed reads), `bismark_methylation_extractor_files` (context files; `bismark_bedgraph` accepts them as `callFiles`) and `add_md_tags` (samtools calmd).
- **2026-12-23**: Audit R2-A5 (B15) — paired-end alignment, gapped paired calling, `--local`, `--non_bs_mm`, `--ambig_bam`, `--un`/`--ambiguous`, `--phred64-quals`, Bowtie 2 search options; MCP paired tools.
