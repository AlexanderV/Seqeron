# Evidence Artifact: ASSEMBLY-GAPS-001

**Test Unit ID:** ASSEMBLY-GAPS-001
**Algorithm:** Assembly gaps, scaffold structure and contig extraction (`GenomeAssemblyAnalyzer.FindGaps`, `AnalyzeGapDistribution`, `AnalyzeScaffolds`, `ExtractContigs`, `FilterByLength`, `SortByLength`; MCP `find_gaps`, `gap_distribution`, `analyze_scaffolds`, `extract_contigs`)
**Date Collected:** 2026-11-25 (B10 sweep U1)

---

## Online Sources

### NCBI — AGP Specification v2.1

**URL:** https://www.ncbi.nlm.nih.gov/assembly/agp/AGP_Specification/ (redirects to https://www.ncbi.nlm.nih.gov/genbank/genome_agp_specification/)
**Accessed:** 2026-11-25 (curl, neutral User-Agent; HTML stripped to text and read)
**Authority rank:** 2 (format standard)

**Key Extracted Points:**

1. Contig definition (verbatim): "There should be no gaps in a sequence contig (although there may be short runs of Ns due to ambiguous base calls)." → short N-runs belong to the contig.
2. "All coordinates given in the file are 1-based inclusive (not 0-based)." "Gap lengths must be positive. Negative gaps and gap lines with zero length" are invalid.
3. Column 7b `gap_type` = scaffold / contig / centromere / short_arm / heterochromatin / telomere / repeat …, combined with column 8b linkage evidence — the type is evidence-based, not a length class.
4. "A length of 100 must be used for all U type gaps."

### NCBI GenBank — "Gapped Format for Genome Submissions"

**URL:** https://www.ncbi.nlm.nih.gov/genbank/wgs_gapped/
**Accessed:** 2026-11-25 (curl, text read)
**Authority rank:** 2

1. (verbatim) "Note that every run of 10 or more Ns is recognized as a gap when the assembly statistics are calculated in NCBI's Assembly resource."
2. `table2asn -gaps-min`: "the minimum number of Ns in a row that represents a gap"; example "if runs of 10 or more N's are estimated gaps, and shorter runs of N's are just ambiguous bases … -gaps-min 10 -gaps-unknown 100".
3. "Do not add assembly_gaps for Ns that represent ambiguous base calls".

### NCBI GenBank — "Genome Submission Guide"

**URL:** https://www.ncbi.nlm.nih.gov/genbank/genomesubmit/
**Accessed:** 2026-11-25

1. (verbatim) "Be aware that the assembly statistics are always calculated using 10 or more Ns as a gap, regardless of the presence/absence of gaps in the final genome sequence."

### QUAST — `quast_libs/qutils.py`, `quast_libs/qconfig.py` (ablab/quast master)

**URL:** https://raw.githubusercontent.com/ablab/quast/master/quast_libs/qutils.py, …/qconfig.py
**Accessed:** 2026-11-25 (raw source downloaded, functions read in full)
**Authority rank:** 3 (reference implementation)

1. `qconfig.Ns_break_threshold = 10`; `broke_scaffolds` calls `split_by_ns(seq, name, broken_scaffolds_fasta, qconfig.Ns_break_threshold, qconfig.min_contig)`.
2. `split_by_ns` (transcribed verbatim into the oracle): finds each maximal `N` run `[start, end)`; `if end - start >= Ns_break_threshold:` the piece `seq[cur_contig_start:start]` is emitted and `cur_contig_start = end`; shorter runs stay in the piece; the last piece is emitted if `len(seq) - cur_contig_start >= min_contig`.
3. The broken file is re-read by `correct_fasta` with `min_threshold = qconfig.min_contig` → `if (len(seq) >= min_contig)` (inclusive length filter; drops the empty piece produced by a leading gap).
4. `correct_seq`: `seq.upper()` and IUPAC M/K/R/Y/W/S/V/B/H/D → N.

### seqtk — `seqtk.c` (lh3/seqtk master)

**URL:** https://raw.githubusercontent.com/lh3/seqtk/master/seqtk.c
**Accessed:** 2026-11-25

1. `stk_gap` (`seqtk gap [-l 50]`): runs of characters with `seq_nt6_table` ∉ {1..4} (i.e. not A/C/G/T, either case) of length `l ≥ min_size` are printed as `name  i-l  i` (0-based half-open).
2. `stk_cutN` (`-n 1000` min N tract, `-p 10` non-N penalty) extends N tracts by a score that tolerates isolated non-N bases — a different, scored model; not adopted.

### numpy 2.5.3 — `numpy.median`, `numpy.mean` (pip-installed)

Sample median: mean of the two central values for an even count.

---

## Reference numbers (oracle `tools/review/oracles/B10/gaps_oracle.py`, `python3 -I`)

### FindGaps vs seqtk `stk_gap` (End inclusive; IUPAC mapped to bases before seqtk)

| Sequence | minGap | Gaps (Start, End, Length) |
|---|---|---|
| NNAANNNN | 1 | (0,1,2) (4,7,4) |
| AAANNNNNGGG | 1 / 10 | (3,7,5) / — |
| nnACnNnGT | 1 | (0,1,2) (4,6,3) |
| ACRYNNKMN | 1 / 2 | (4,5,2) (8,8,1) / (4,5,2) |
| NNNNNNNNNN | 1 | (0,9,10) |
| "" ; ACGT | 1 | — |
| A+10N+C+9N+G | 10 | (1,10,10) |

### AnalyzeScaffolds / ExtractContigs vs QUAST `split_by_ns` (pieces, 0-based half-open)

| Sequence | minGap | QUAST pieces | Old Seqeron contigs |
|---|---|---|---|
| AAAAANNNNNTTTTT | 10 | [0,15) | [0,5) [10,15), no gap, ContigLength 10 ≠ 15 |
| AAANNNNNNNNNNAAA | 10 | [0,3) [13,16) | same |
| NNNNNNNNNNAAA | 10 | [10,13) | same |
| AAAA+10N | 10 | [0,4) | same |
| ACnnGT+12N+acNNNNNNNNNt | 10 | [0,6) [18,30) | split also at `nn` and the 9-N run |
| NNN | 10 | [0,3) | none |
| 10N | 10 | — | — |
| AAANNAAAA | 1 / 3 | [0,3) [5,9) / [0,9) | [0,3) [5,9) for both |
| 300A+9N+300C (ExtractContigs, 200) | 10 | one 609-bp contig | two 300-bp contigs |

### AnalyzeGapDistribution vs numpy

| Lengths | numpy median | numpy mean | Old median |
|---|---|---|---|
| {2,4} | 3.0 | 3.0 | 4 |
| {5,100} | 52.5 | 52.5 | 100 |
| {1,5,100} | 5.0 | 35.333333333333336 | 5 |
| {10,100,1000,5} | 55.0 | 278.75 | 100 |

### Random cross-check

3000 random sequences (seed 2026; length 0–60; N/n runs of 1–25; ACGTacgt; minGap ∈ {1,2,3,5,10,11,20}; minContig ∈ {0,1,2,3,5,8,20}; 1393 with an N-run shorter than minGap) — oracle JSON compared against the C# methods (FindGaps, AnalyzeScaffolds contigs + gaps, ExtractContigs, median, mean, INV-3): **3000/3000**. The oracle asserts its coordinate transcription equals the verbatim `split_by_ns` slices on every case. A C# regex oracle (alphabet with IUPAC R/Y) is locked as fuzz test `AssemblyGapsFuzzTests` (2000 cases).

---

## Findings (B10 F36–F40)

- **F36** AnalyzeScaffolds cut contigs at every N-run but recorded only runs ≥ minGapLength as gaps → sub-threshold N-runs vanished (ContigLength + GapLength < TotalLength). Fixed to QUAST `split_by_ns`.
- **F37** ExtractContigs cut at every single N (QUAST threshold 1) while NCBI/QUAST break scaffolds at ≥ 10 N; new `minGapLength` parameter, default `DefaultScaffoldGapMinLength = 10`; consistent with AnalyzeScaffolds.
- **F38** AnalyzeGapDistribution median was the upper median → `StatisticsHelper.Median`.
- **F39** Validation: null inputs threw NRE lazily, minGapLength ≤ 0 accepted silently → eager ArgumentNullException / ArgumentOutOfRangeException, null element → ArgumentException.
- **F40** MCP docs/descriptions (upper median, "gap-free runs", coordinates, GapType meaning) corrected; `extract_contigs` gains `minGapLength`.

## Deviations kept (documented)

IUPAC codes are bases (QUAST → N, seqtk → gap); GapType is a Seqeron length class, not an AGP 7b type (the sequence carries no linkage evidence); FindGaps default 1 (every N-run, matches CalculateStatistics); ExtractContigs numbers only returned contigs.

**R1-WP2 (2026-11-25):** QUAST `qutils.py` `split_by_ns` re-opened: `total_contigs` is incremented for every piece appended and `--min-contig` filters afterwards, so `ExtractContigs` now names `{id}_contig{n}` with n = position among all contigs of the scaffold (same as `AnalyzeScaffolds`); locked by `ExtractContigs_NumbersFromTheFullContigList_AgreeingWithAnalyzeScaffolds` (pieces 5/300/2/250 bp → `s_contig2`, `s_contig4`). Oracle: `tools/review/oracles/B10/stats_oracle.py` header.

## R1-WP4 addendum (2026-11-25): `nonAcgtAsGap` (A3-2)

Sources (quast_libs/qutils.py master, already in the scratchpad `quast/`): `correct_seq(seq, original_fpath)`: `corr_seq = seq.upper()`; `dic = {'M':'N','K':'N','R':'N','Y':'N','W':'N','S':'N','V':'N','B':'N','H':'N','D':'N'}` applied by `re.sub`; then `if re.compile(r'[^ACGTN]').search(corr_seq): logger.error('Skipping ' + original_fpath + ' because it contains non-ACGTN characters.')` and `return None` (the contig file is skipped, not converted). `basic_stats.py` `GC_content`: `contig_ACGT_len = len(seq_full) - seq_full.count("N")`. seqtk `stk_gap` (already cited): every non-ACGT is a gap. Decision: `nonAcgtAsGap = true` (default) = QUAST `correct_seq` for IUPAC codes; symbols QUAST would reject (U, '-', '*', ...) are read as N, the lenient reading shared with seqtk (QUAST has no output to compare for them); `false` keeps the AGP/NCBI "only N is a gap" reading. The old ASSEMBLY-STATS-001 deviation "U counts as a valid base" is resolved by the same flag.

Reference numbers (oracle = QUAST `correct_seq` + `split_by_ns` + GC formula, `wp4_oracle.stats_expected`): `ACRYNNKMN` -> one gap `[2, 8]` len 7 (seqtk BED `[2, 9)`); `ACRYACKMN` -> `[2,3]`, `[6,8]`; `ACGU-*T` -> `[3,5]`; `ACGU` GC = 2/3 (QUAST: ACGT length 3), 1 gap of length 1; `ACRYGT` -> gap length 2, TotalLengthNoGaps 4, GC 2/4.

Harness: `tools/review/oracles/B10/wp4_oracle.py OUT.json 1500 SEED` writes cases with the expected values; a small console project (project references to Seqeron.Genomics.Alignment/Chromosome, scratch only) runs the C# side on the same JSON and `compare_wp4.py` compares. Seeds 20261125, 7, 8, 9, 10, 11, 12 (~7125 cases each: 1500 DBG, 375 CORRECT, 1500 STATS/GAPS, 1500 auN/auNG, 1500 BWA trim, 750 scaffold): all identical.

## R1-WP28 addendum (2026-12-03): MCP surface audit (A16-1, A16-2, A16-3)

A16-2/A16-3: `extract_contigs` accepted only `minContigLength > 0` while the core accepts >= 0 (QUAST `--min-contig 0` keeps every piece); the wrapper now rejects only negatives. The tool doc's one-line title ("gap-free runs") described the pre-QUAST behaviour and was replaced by the `split_by_ns` wording. Check: 5 A + 20 N + 3 C with minContigLength 0 -> `s_contig1` (AAAAA), `s_contig2` (CCC); with 4 only `s_contig1`.

## R1-WP27a addendum (2026-12-03): GapType bins (A10-1) — F160

Source opened: NCBI AGP v2.1 specification (www.ncbi.nlm.nih.gov/assembly/agp/AGP_Specification/, fetched with a neutral User-Agent). Column 5: `N` gap with specified size, `U` gap of unknown size "defaulting to 100 bases"; column 6b: "A length of 100 must be used for all U type gaps"; 7b gap types: scaffold, contig, centromere, short_arm, heterochromatin, telomere, repeat, contamination; 8b linkage yes/no. The spec defines **no length bins**; QUAST reports only gap counts; seqtk/UCSC define none either. Result: the 10/100/1000 classes are heuristic and unsourced. Decision (no behaviour change for defaults): documented as heuristic, cut-offs exposed as `GapLengthBins` (optional `lengthBins` of `FindGaps`/`AnalyzeScaffolds`, MCP `gapShortBelow`/`gapMediumBelow`/`gapLongBelow`), plus the sourced `AgpUnknownGapLength` = 100 / `IsAgpUnknownSizeLength`. AGP 7b/8b stay BLOCKED (B-1). Oracle: none needed (no numeric source; defaults identical to the previous implementation, locked by the existing mutation-test boundaries 9/10/99/100/999/1000).

## R2-WP6 addendum (2026-12-04): unsourced GapType bins removed, AGP component type added (A19-21) — F310

Source (already opened in R1-WP27a, NCBI AGP v2.1 specification): column 5 component type `N` = gap with specified size, `U` = gap of unknown size; column 6b "A length of 100 must be used for all U type gaps". The specification, QUAST, seqtk and UCSC define no gap length bins, so the campaign rule ("unsourced metric is not a reason to keep it") removes `GapInfo.GapType` (Short/Medium/Long/Scaffold), `GapLengthBins`, the `lengthBins` argument of `FindGaps`/`AnalyzeScaffolds`, the MCP parameters `gapShortBelow`/`gapMediumBelow`/`gapLongBelow` (find_gaps, analyze_scaffolds, assembly_statistics) and the length-bin `TypeCounts`. Replacement: `GapInfo.AgpComponentType` = `"U"` for length exactly 100, else `"N"` (`AgpComponentTypeOf`); `AnalyzeGapDistribution` returns `AgpComponentTypeCounts` (MCP `agpComponentTypeCounts`). A specified-size 100-N gap is indistinguishable from a U gap in a FASTA and is reported as U (documented). Consumers updated: GenomeAssemblyAnalyzer.cs, Mcp.Chromosome ChromosomeTools.cs/Results.cs, tests (GenomeAssemblyAnalyzerTests, _Gaps_Tests, GenomeAssemblyAnalyzerMutationTests, AssemblyGapsFuzzTests unchanged API, Mcp.Chromosome FindGaps/GapDistribution/AnalyzeScaffolds tests), docs/mcp/tools/chromosome find_gaps/gap_distribution/analyze_scaffolds, Gap_And_Scaffold_Analysis.md, Assembly_Statistics.md, TestSpec ASSEMBLY-GAPS-001. Unrelated `GapType`/`TypeCounts` hits (GffParser, Parsers MCP, RepeatFinderProperties) are other types. No numeric oracle needed (classification by an exact specified length).

## R3-WP4b addendum (2026-12-04): AGP v2.1 text writer (A20-15c, F383)
Sources opened (neutral User-Agent): NCBI AGP Specification v2.1 (www.ncbi.nlm.nih.gov/genbank/genome_agp_specification/) and the four example pages `/genbank/agp/genome_agp_{scaffold_from_contig_wgs,chr_from_scaffold_wgs,chr_from_contig_wgs,chr_from_contig_bac}/` (the specification's own example lines: `EG1_scaffold2 40449 40661 2 N 213 scaffold yes paired-ends`, `chr37 11564873 11564972 36 U 100 scaffold yes within_clone`, `chr37 1 8000000 1 N 8000000 short_arm no na`). Rules used: columns 1-9, accepted 7b values (scaffold, contig, centromere, short_arm, heterochromatin, telomere, repeat, contamination), 8b yes/no, 9b evidence list (na, paired-ends, align_genus, align_xgenus, align_trnscpt, within_clone, clone_contig, map, pcr, proximity_ligation, strobe, unspecified), the gap-type x linkage table (scaffold/repeat/contamination + yes within scaffolds; contig/repeat/biological types + no break scaffolds; contig+yes and scaffold+no invalid), 1-based inclusive coordinates, part numbers from 1, positive gap lengths, U = 100, "object should not start or end with a gap line" (chromosomes may start/end with biological gaps), `##agp-version 2.1`. **The specification defines no default for 7b/8b/9b**, hence required parameters (B-1 stays: they cannot be derived from a FASTA). Oracle `tools/review/oracles/B10/agp_oracle.py`: independent N-run splitter + AGP writer + validator of the column rules; 48 rows validated before writing; C# text equals Python text on 48/48.

## R4-WP2 addendum (2026-12-05): `ExtractContigs` default `minContigLength` 200 -> 500 = QUAST `--min-contig` (F481)

Sources opened as text: `ablab/quast` tag `quast_4.6.3` `quast_libs/qconfig.py:40` (`min_contig = 500`) and `quast_libs/qutils.py` (`split_by_ns(seq, name, splitted_fasta, qconfig.Ns_break_threshold, qconfig.min_contig)` at line 288, definition 305); master `qconfig.py:40-41` (`min_contig = None`, `DEFAULT_MIN_CONTIG = 500`; `LARGE_MIN_CONTIG = 3000` only with `--large`), `qconfig.py:235` (`Ns_break_threshold = 10`). Other QUAST-derived defaults of the family checked against the same text and unchanged: `minGapLength` 10 (`Ns_break_threshold`), scaffold gap max size 10000 (`scaffolds_gap_threshold`, master line 236; `QuastOptions.ScaffoldGapMaxSize`), unaligned part size 500 (4.6.3 line 75, master 85), `unaligned_mis_threshold` 0.5 (master 86), local misassembly 200, extensive 1000, min alignment 65, min identity 95. `CalculateStatistics` and `AnalyzeScaffolds` take no contig-length threshold (QUAST reports statistics at `--contig-thresholds 0,1000,5000,10000,25000,50000`; `min_contig` filters the input of the statistics, which the caller does with `ExtractContigs` / `FilterByLength`).

New public constant `GenomeAssemblyAnalyzer.DefaultMinContigLength` = 500; MCP `extract_contigs` forwards it; the former 200 stays available explicitly. Tests: `ExtractContigs_DefaultMinContigLength_IsQuastMinContig500` (499 dropped / 500 kept, numbering counts the dropped piece, explicit 200 reachable), `ExtractContigs_DefaultBreaksOnlyAtTenOrMoreNs` (pieces enlarged to 500), MCP `ExtractContigs_DefaultMinContigLength_IsQuast500`.

## R4-WP2 addendum (2026-12-05): MCP `evaluate_assembly_reference` / `analyze_reference_alignments` expose three more QUAST thresholds (F483)

`unalignedPartSize` (500), `unalignedMisassemblyThreshold` (0.5), `nsBreakThreshold` (10) forward to `QuastOptions` (same sources: `qconfig.py` 4.6.3 line 75 / master 85-86, 235). Tests (`QuastThresholdForwardingTests`): each non-default value reproduces the library report with the same `QuastOptions` and differs from the default report (1000 unaligned bases at part size 1500 -> 0 partially unaligned contigs instead of 1; 1000/3000 aligned relocation at threshold 0.3 vs 0.5; a 20-N gap is a scaffold gap at the default 10 and a plain relocation at 30), for both tools.

## R4-WP3 addendum (2026-12-05): `agp_component_type_of` (A21-21, F493)

MCP tool over `AgpComponentTypeOf`: AGP v2.1 column 5 `U` for exactly 100 (unknown size, column 6b of the NCBI AGP specification), `N` otherwise (tests 10, 99, 100, 101).

## R17-WP5 (2026-12-21): real seqtk 1.4 `gap` and `comp` (A23-9, F1361)

Distro package `seqtk 1.4-2` (`Version: 1.4-r122`, apt, user-approved). Generator `tools/review/oracles/B10/seqtk_real_oracle.py` (seed 1721): 150 multi-record FASTA inputs with N / n / IUPAC / U / `-` / `*` / X runs of 1-15 bases, lower case, empty and all-gap records; `seqtk gap -l L` for L = 1, 2, 3, 5, 10 (1,809 BED rows) and `seqtk comp` (length, A, C, G, T per record); frozen as `seqtk_real_oracle.jsonl.gz`. `GenomeAssemblyAnalyzer.FindGaps(records, minGapLength: L)` (default `nonAcgtAsGap`) equals the seqtk BED rows (0-based half-open = `[Start, End + 1)`) for every L; `CalculateStatistics`: `TotalLength` = sum of seqtk lengths, `GcContent` = (C + G) / (A + C + G + T) of `seqtk comp`, `TotalGaps` / `TotalGapLength` = the `-l 1` rows, `TotalLength - TotalGapLength` = A + C + G + T. No defect (`GenomeAssemblyAnalyzer_RealSeqtk_Tests`). `seqtk trimfq` is the error-probability (Phred) Mott algorithm, not the BWA running-sum trim of `QualityTrimReads` (which is verified against real `bwa aln -q`, F902): the port has no `trimfq` equivalent, so no parity claim exists to test; `seqtk sample` / `seqtk seq -L` are not part of the port either (remaining DOABLE: a `TrimFastqPhred` implementation + `seqtk trimfq -q/-l/-b/-e` oracle).
