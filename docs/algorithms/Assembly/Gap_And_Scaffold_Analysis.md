# Assembly Gaps, Scaffold Structure and Contig Extraction

| Field | Value |
|-------|-------|
| Algorithm Group | Assembly |
| Test Unit ID | ASSEMBLY-GAPS-001 |
| Related Projects | Seqeron.Genomics.Chromosome |
| Implementation Status | Production (sequence-only; no AGP linkage evidence) |
| Last Reviewed | 2026-12-03 |

## 1. Overview

A scaffold is a sequence in which contigs are joined by runs of `N` (gaps). This unit finds those runs, summarises them, splits scaffolds back into contigs the way QUAST does for its "broken scaffolds", and filters / sorts sequences by length. The key convention is the NCBI one: only a run of **10 or more** N is an assembly gap; shorter runs are ambiguous bases that stay inside a contig [1][2][3][4].

## 2. Scientific / Formal Basis

### 2.1 Core Model

- **Gap symbol.** `N`/`n`; with `nonAcgtAsGap` (default `true`) every symbol outside A/C/G/T is a gap symbol, as QUAST `qutils.correct_seq` (upper-case, IUPAC `M K R Y W S V B H D` → `N`) and `seqtk gap` (any non-ACGT) [4][5]. `nonAcgtAsGap: false` keeps the AGP/NCBI reading (only `N`/`n`) [1].
- **Gap run.** A maximal run of gap symbols; 0-based inclusive `[Start, End]`, `Length = End − Start + 1` (AGP coordinates are 1-based inclusive, shifted here) [1][5].
- **Scaffold → contigs (QUAST `split_by_ns`).** Each scaffold is cut at every maximal gap run of length ≥ `minGapLength` (default `DefaultScaffoldGapMinLength` = 10 = QUAST `Ns_break_threshold` = NCBI assembly-gap rule); the pieces between cuts are contigs; shorter runs stay inside their contig. A leading or trailing gap opens no empty contig [2][3][4].
- **Length filter.** `ExtractContigs` keeps pieces with `length ≥ minContigLength` (QUAST `correct_fasta`, `len(seq) >= min_contig`) after numbering every piece [4].

### 2.2 Invariants

| ID | Invariant | Source |
|----|-----------|--------|
| INV-1 | `ContigLength + GapLength = TotalLength` for every scaffold (short runs belong to contigs) | AGP contig definition [1] |
| INV-2 | `ExtractContigs(minContigLength: 0)` pieces equal the `AnalyzeScaffolds` contigs for the same `minGapLength` | QUAST `split_by_ns` [4] |
| INV-3 | Contig names are `{id}_contig{n}`, n = 1-based position among **all** pieces of the scaffold (dropped short pieces keep their number) | QUAST numbers pieces before filtering [4] |
| INV-4 | `AnalyzeGapDistribution` median is the sample median (mean of the two central values for an even count) | numpy `median` [6] |

## 3. Contract

### 3.1 Inputs and Parameters

| Name | Type | Default | Description | Constraints |
|------|------|---------|-------------|-------------|
| `sequences` / `scaffolds` | `IEnumerable<(string Id, string Sequence)>` | required | Assembled sequences | non-null; a null sequence → `ArgumentException` (raised during enumeration) |
| `minGapLength` | `int` | `FindGaps` 1; `AnalyzeScaffolds`/`ExtractContigs` 10 | Minimum run length reported / that splits contigs | ≥ 1 else `ArgumentOutOfRangeException` |
| `minContigLength` | `int` | 500 (`DefaultMinContigLength`) | `ExtractContigs` length filter: QUAST `--min-contig` (`qconfig.min_contig = 500`, tag `quast_4.6.3`; master `DEFAULT_MIN_CONTIG = 500`); the former default 200 stays available explicitly | ≥ 0 |
| `nonAcgtAsGap` | `bool` | true | Non-ACGT symbols are gap symbols | |
| `gaps` | `IEnumerable<GapInfo>` | required | Input of `AnalyzeGapDistribution` | non-null |

### 3.2 Output

| Method | Result |
|--------|--------|
| `FindGaps` | `GapInfo(SequenceId, Start, End, Length, AgpComponentType)` per run |
| `AnalyzeGapDistribution` | `(Count, MeanLength, MedianLength, MaxLength, AgpComponentTypeCounts)`; empty input → zeros and an empty map |
| `AnalyzeScaffolds` | `ScaffoldStructure(id, contigs, gaps, totalLength, contigLength, gapLength)`; contigs and gaps are 0-based inclusive |
| `ExtractContigs` | `(Id, Sequence)` slices of the input (case and short-run symbols preserved; QUAST would upper-case them) |
| `FilterByLength` / `SortByLength` | `minLength ≤ length ≤ maxLength` (both inclusive, N counts) / by length |

`AgpComponentType` is the AGP v2.1 column-5 component type [1] derivable from a FASTA: `"U"` (gap of unknown size) when the run length is exactly 100 (column 6b: "A length of 100 must be used for all U type gaps"; `IsAgpUnknownSizeLength(length)` = `length == AgpUnknownGapLength`, `AgpComponentTypeOf(length)`), otherwise `"N"` (gap of specified size). A specified-size 100-N gap cannot be told apart from a U gap in a FASTA and is reported as `U` (the GenBank/EMBL/DDBJ 100-N convention). The earlier Seqeron `Short/Medium/Long/Scaffold` length bins had no source (no AGP / NCBI / UCSC / QUAST text defines gap length bins) and were removed (R2-WP6, A19-21); AGP 7b gap type (scaffold/contig/centromere/…) and 8b linkage remain not derivable from a FASTA (B-1).

## 4. Algorithm

1. One private scanner (`EnumerateGapRuns`) yields the maximal gap runs of a sequence; `FindGaps`, `AnalyzeScaffolds` and `ExtractContigs` all use it (`SplitAtGaps` for the split), so the three methods cannot disagree.
2. `FindGaps` reports runs with length ≥ `minGapLength` with their AGP component type.
3. `SplitAtGaps` cuts at runs ≥ `minGapLength`, emitting `[cur, runStart)` pieces and `cur = runEnd`; the last piece is emitted if non-empty.
4. `AnalyzeGapDistribution`: count, mean, `StatisticsHelper.Median`, maximum, group counts by `AgpComponentType`.

**Complexity.** `FindGaps` / `AnalyzeScaffolds` / `ExtractContigs`: O(m) time over m total bases (one pass), O(g + c) space for g gaps and c contigs. `AnalyzeGapDistribution`: O(g log g) (median).

## 5. Implementation Notes

**Location:** [GenomeAssemblyAnalyzer.cs](../../../src/Seqeron/Algorithms/Seqeron.Genomics.Chromosome/GenomeAssemblyAnalyzer.cs). MCP: `find_gaps`, `gap_distribution`, `analyze_scaffolds`, `extract_contigs` (Chromosome server; the MCP default `minGapLength` 10 uses the same constant).

**Search reuse:** not a pattern-search unit; a single linear classification pass, so the suffix tree is not applicable.

**Deviations (documented).** (1) Symbols QUAST would reject (U, `-`, `*`) are read as N (lenient, as seqtk). (2) `FindGaps` defaults to 1 (every run, as `CalculateStatistics` does) while scaffold splitting defaults to 10. (3) `ExtractContigs` keeps the input case. (4) Empty input yields empty output, no exception.

## 6. Edge Cases and Limitations

| Case | Behaviour |
|------|-----------|
| `AAAAANNNNNTTTTT`, minGap 10 | one contig `[0,14]`, no gap (QUAST `[0,15)` piece) |
| `AAANNNNNNNNNNAAA`, minGap 10 | contigs `[0,2]`, `[13,15]`, gap `[3,12]` |
| Leading / trailing run ≥ minGap | the run is a gap at the sequence end, no empty contig |
| All-N sequence of length ≥ minGap | one gap, no contig; shorter than minGap → one contig of all N |
| 300 A + 9 N + 300 C, `ExtractContigs` default | one 609-bp contig; with 10 N two 300-bp contigs |
| Lower-case `n`, IUPAC `R`/`Y` | gap symbols with the default flag |

**Limitations.** (1) The sequence carries no linkage evidence, so the AGP 7b gap type and 8b/9b linkage cannot be derived from it (they are caller parameters of `FormatAgp`); `AgpComponentType` is only the column-5 N/U kind. (2) Gaps are inferred from N symbols alone: no AGP file reading (the AGP v2.1 **writer** `FormatAgp` / MCP `format_agp` takes 7b gap type, 8b linkage and 9b evidence as required caller parameters — the specification defines no defaults — and validates the spec's gap-type x linkage table; oracle `agp_oracle.py`, example lines of the NCBI pages in `GenomeAssemblyAnalyzer_Agp_Tests`), no `-gaps-min`/`-gaps-unknown` (100 N for unknown-length) submission logic. (3) The `seqtk cutN` scored model (tolerating isolated non-N bases) is not adopted. (4) QUAST's rejection of non-ACGTN symbols (skipping the file) is not reproduced.

## 7. Examples and Related Material

```csharp
var s = new[] { ("scf", "AAAAANNNNNNNNNNTTTTT") };
var gaps = GenomeAssemblyAnalyzer.FindGaps(s, minGapLength: 10);      // (scf, 5, 14, 10, "Medium")
var contigs = GenomeAssemblyAnalyzer.ExtractContigs(s, minContigLength: 1); // scf_contig1 "AAAAA", scf_contig2 "TTTTT"
```

Reference numbers (oracle `tools/review/oracles/B10/gaps_oracle.py`, QUAST `split_by_ns` + seqtk `stk_gap` + numpy): `NNAANNNN` → `(0,1,2) (4,7,4)`; `ACRYNNKMN` → one gap `[2,8]`; median of {5,100} = 52.5; 3000/3000 random cases identical (see the evidence file).

- Tests: [GenomeAssemblyAnalyzer_Gaps_Tests.cs](../../../tests/Seqeron/Seqeron.Genomics.Tests/Unit/Chromosome/GenomeAssemblyAnalyzer_Gaps_Tests.cs); MCP: `AnalyzeScaffoldsTests` and the gap/extract binding tests in `Seqeron.Mcp.Chromosome.Tests`.
- Evidence: [ASSEMBLY-GAPS-001-Evidence.md](../../../docs/Evidence/ASSEMBLY-GAPS-001-Evidence.md); TestSpec: [ASSEMBLY-GAPS-001.md](../../../tests/TestSpecs/ASSEMBLY-GAPS-001.md).
- Related: [Assembly_Statistics.md](Assembly_Statistics.md) (N50, GC and gap totals).

## 8. References

1. NCBI. AGP Specification v2.1. https://www.ncbi.nlm.nih.gov/genbank/genome_agp_specification/
2. NCBI GenBank. Gapped Format for Genome Submissions (runs of ≥ 10 N are gaps). https://www.ncbi.nlm.nih.gov/genbank/wgs_gapped/
3. NCBI GenBank. Genome Submission Guide. https://www.ncbi.nlm.nih.gov/genbank/genomesubmit/
4. Gurevich A et al. 2013. QUAST. Bioinformatics 29(8):1072-1075; `quast_libs/qutils.py`, `qconfig.py`. https://github.com/ablab/quast
5. Li H. seqtk (`stk_gap`). https://github.com/lh3/seqtk
6. NumPy `numpy.median`. https://numpy.org/doc/stable/reference/generated/numpy.median.html
