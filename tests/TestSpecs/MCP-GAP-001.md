# Test Specification: MCP-GAP-001

**Test Unit ID:** MCP-GAP-001
**Area:** MCP
**Algorithm:** Coverage audit of `docs/NEOANTIGEN_VACCINE_GAP_ANALYSIS.md` — every present (✅) or partial (🟡) item is reachable from an MCP tool or carries a recorded reason — and the 13 MCP tools that close the five gaps the audit found
**Status:** ☐ In Progress
**Owner:** Algorithm QA Architect
**Last Updated:** 2026-12-23
**Evidence:** `docs/Evidence/MCP-GAP-001-Evidence.md`
**Software status:** research-grade, alpha, not for clinical or diagnostic use.

Written from the Evidence **before any code**. No expected value in this document was obtained by running the C# implementation: each is a published worked example, a verbatim formula of an opened reference implementation, a verbatim rule of an opened specification, or a hand computation written out in the Evidence (§"Test Datasets") and restated here.

**Reading the ids.** `S<n>` in the **Evidence** column of a table is a *source* of §1.1 (the same numbering as `docs/Evidence/MCP-GAP-001-Evidence.md`). `S<n>` in an **ID** column is a *SHOULD test* of §4.2. `M<n>` are MUST tests, `C<n>` COULD tests, `INV-<n>` invariants, `A-<n>` assumptions.

---

## 1. Evidence Summary

### 1.1 Authoritative Sources

| # | Source | Authority Rank | DOI or URL | Accessed |
|---|--------|---------------|------------|----------|
| S1 | `docs/NEOANTIGEN_VACCINE_GAP_ANALYSIS.md` — the audited document | project | repository (2026-11-10) | 2026-12-23 |
| S2 | `ALGORITHMS_ROADMAP.md` (vaccine pipeline + MCP exposure), `ALGORITHMS_CHECKLIST_V2.md` row MCP-GAP-001 | project | repository | 2026-12-23 |
| S3 | `docs/mcp/MCP_STATUS.md` — gold-standard tool definition, per-server ledger | project | repository | 2026-12-23 |
| S4 | The 907 `[McpServerTool(Name=…)]` declarations in `src/Seqeron/Mcp/**` (12 projects) | primary (code under audit) | repository | 2026-12-23 |
| S5 | The C# members behind the audited items (`SequenceIO.Sam.cs`, `RnaSecondaryStructure.PartitionFunction.cs`, `StructuralVariantAnalyzer*.cs`, `CodonOptimizer.cs`, `ReportGenerator.cs`, `LimitationPolicy.cs`, `GffParser.cs`, `BedParser.cs`) | primary (code under audit) | repository | 2026-12-23 |
| S6 | SAM/BAM format specification (SAMv1) | 2 | https://samtools.github.io/hts-specs/SAMv1.pdf | 2026-12-23 |
| S7 | BED format specification (BEDv1) | 2 | https://samtools.github.io/hts-specs/BEDv1.pdf | 2026-12-23 |
| S8 | GFF3 specification, The Sequence Ontology | 2 | https://raw.githubusercontent.com/The-Sequence-Ontology/Specifications/master/gff3.md | 2026-12-23 |
| S9 | bedtools `getfasta` documentation (published worked examples) | 3 | https://raw.githubusercontent.com/arq5x/bedtools2/master/docs/content/tools/getfasta.rst (DOI:10.1093/bioinformatics/btq033) | 2026-12-23 |
| S10 | DnaChisel `EnforceGCContent.py` + `biotools/gc_content.py` | 3 | https://raw.githubusercontent.com/Edinburgh-Genome-Foundry/DnaChisel/master/dnachisel/builtin_specifications/EnforceGCContent.py (DOI:10.1093/bioinformatics/btaa558) | 2026-12-23 |
| S11 | BreakDancer distribution README | 3 | https://raw.githubusercontent.com/genome/breakdancer/master/README (primary paper DOI:10.1038/nmeth.1363, **not opened**) | 2026-12-23 |
| S12 | CNVkit `cnvlib/call.py` (`_log2_ratio_to_absolute_pure`) | 3 | https://raw.githubusercontent.com/etal/cnvkit/master/cnvlib/call.py (DOI:10.1371/journal.pcbi.1004873) | 2026-12-23 |
| S13 | RFC 4180 — CSV | 1 | https://www.rfc-editor.org/rfc/rfc4180 | 2026-12-23 |
| S14 | RFC 8259 — JSON | 1 | https://www.rfc-editor.org/rfc/rfc8259 | 2026-12-23 |
| S15 | Model Context Protocol specification 2026-07-28, Tools | 1 | https://modelcontextprotocol.io/specification/2026-07-28/server/tools | 2026-12-23 |
| S16 | `docs/Evidence/SV-DETECT-001-Evidence.md`, `SV-CNV-001-Evidence.md`, `SV-BREAKPOINT-001-Evidence.md` — the rank-1 chains for the SV/CNV/breakpoint algorithms (DELLY, SVXplorer, Yoon 2009, ClipCrop, SoftSearch), opened in June 2026 by those units | project (carrying rank 1) | repository | 2026-12-23 |
| S17 | `docs/Validation/review-2026-09/{README.md,QUEUE.md}`, `docs/Validation/LIMITATIONS.md` | project | repository | 2026-12-23 |

**Unreachable, not cited as opened:** Chen K. et al. 2009 *Nat Methods* 6:677–681 (publisher wall, PMC blocked); Yoon S. et al. 2009 *Genome Res* 19:1586–1592 (publisher wall, PMC blocked); the BreakDancer C++ sources (404 / GitHub API 403 / repository not enabled for this session). No MUST test asserts a value that depends on them; see Evidence L-5.

### 1.2 Key Evidence Points

1. The unit's definition is "every item of the gap document marked present or partial has an MCP tool **or a recorded reason**" — the audit's deliverable is a verdict per item, not a tool per item — S2.
2. The audited scope is **38 items** (26 ✅ + 12 🟡), re-counted from S1's tables and consistent with S1's own total; the 48 ❌ items are new capability owned by B27–B33 — S1.
3. The roadmap's three candidates were "found by name search only (to be confirmed at Stage A)". Verified: `rna_partition_function` and `sam_parse`/`sam_write` **already exist**; `ReportGenerator` **has no tool** — S2, S4, S5.
4. BED is **0-based half-open**; GFF3 is **1-based closed**, "Start is always less than or equal to end", and a feature crossing the origin of a circular landmark has "end = the position of the end + the length of the landmark feature" — S7, S8.
5. `bedtools getfasta -s`: "If the feature occupies the antisense strand, the sequence will be reverse complemented", with the published outputs `AAACC` for `chr1 5 10` and `CGCTA` / `TAGCG` for `chr1 20 25 +` / `-` on `AAAAAAAACCCCCCCCCCCCCGCTACTGGGGGGGGGGGGGGGGGG` — S9.
6. DnaChisel `EnforceGCContent.evaluate`: `breaches = max(0, mini−gc) + max(0, gc−maxi)` per window, `score = −breaches.sum()`, `best_possible_score = 0`, `locations_span = 50`, and the windowed `gc_content` yields `len − w + 1` values (the code, against its own docstring) — S10.
7. BreakDancer defaults: `-c 3` ("cutoff in unit of standard deviation"), `-r 2` ("minimum number of read pairs required to establish a connection"), `-s 7`, `-y 40`; type vocabulary DEL / INS / INV / ITX / CTX / Unknown; mapping quality is the **caller's** filter (`-q 35`) — S11.
8. CNVkit: `n = r·2^v` verbatim (`ncopies = ref_copies * 2**log2_ratio`); a NaN/undefined log2 is not a finite call — S12.
9. RFC 4180 rules 5–7: a field with a comma, a quote or a line break is quoted; an inner quote is doubled; otherwise the field is emitted bare — S13.
10. An MCP tool carries `name`, `description`, `inputSchema` and optional `readOnlyHint`; in this repository the body **delegates with no logic of its own** — S15, S3.

### 1.3 Documented Corner Cases

From S7/S8 (coordinates): the two formats differ in base; a zero-length BED interval is an insertion point and yields `""`; a GFF3 `end > len(reference)` is legal on a circular landmark and a wrap otherwise an over-run to clip; strand `.` and `?` are **not** minus.
From S9: case and IUPAC codes survive the reverse complement.
From S10: a window longer than the sequence yields **no** windows (score 0, not an error, not a global evaluation); there are `len − w + 1` windows, not `len − w`; only upper-case `G`/`C` are counted by the reference; breach windows are grouped at `max_start_spread = 50`.
From S11/S16: clusters below the minimum support are not reported; insertion size is reported negative in BreakDancer's own output; size is meaningless for an inter-chromosomal translocation; the score is capped (99 in the published examples); an insertion larger than the fragment has no span signature at all; **RF is discordant** (tandem-duplication signature), not a proper pair.
From S12/S16: a zero-depth window has `log2(0) = −∞` and is a no-call, not copy number 0; a trailing partial window is dropped, so `floor(len/w)` windows are emitted; copy number is clamped to ≥ 0.
From S13: a lone CR is not a CRLF line break, so a field containing one is emitted unquoted by `CsvEncode`; an empty field is the empty string, not `""`.
From S5/S15: `ReportBuilder` is stateful and `Build()` stamps `DateTime.UtcNow`; `Report.Metadata` and `ReportSection.Data` are `IReadOnlyDictionary<string, object>` (no JSON schema, no AOT serialisation) — hence the stateless, string-metadata tool shape of Evidence DEC-5.

### 1.4 Known Failure Modes / Pitfalls

1. **An audit goes stale silently.** Two of the roadmap's three candidates were already false within six weeks — S2 vs S4. Mitigated by M1 (an architecture test over the declarations).
2. **Counting the ledger instead of the code.** `MCP_STATUS.md` lists 11 servers and no oncology tools while the branch has 12 projects and 907 declarations — S3 item 1.
3. **Treating the exposed intermediate steps as the exposed capability.** Thirteen SV tools exist, yet the five canonical entry points do not; a model would have to re-implement the joining, scoring and classification itself, which is what an MCP layer must never require — S5, S15.
4. **Duplicating a running batch.** Items 19, 33, 34, 44, 54, 55, 59, 64, 69, 74, the vaccine half of 76 and 78 each have new capability owned by a B27–B33 unit whose Definition of Done already includes its own tools — S2, S17.
5. **Coordinate-base confusion between `bed_extract_sequence` and `gff_extract_sequence`** — the classic off-by-one; M6/M7 pin the same genomic interval expressed in both bases to the same published sequence.
6. **A binding that "fixes" its delegate.** Rounding, reordering, clamping or re-deriving inside a tool body is a defect even when the number matches — S15, M26.
7. **Hiding a wall clock.** `report_build` must surface the `generatedAt` it stamped instead of burying it — S5, Evidence DEC-5.
8. **Opening a second, unguarded write path.** `ReportGenerator.SaveToFile` writes to any path; the tool must not expose it (Evidence DEC-5b, Q-6).

---

## 2. Canonical Methods Under Test

### 2.1 The audit (no delegate — the subject is the tool surface itself)

| Method | Class | Type | Notes |
|--------|-------|------|-------|
| The EXPOSED column of the Evidence classification table | — | **Canonical** | M1: every tool name the table calls EXPOSED exists among the `[McpServerTool(Name=…)]` declarations; a rename or deletion turns the audit red (Evidence L-1) |

### 2.2 Proposed tools — API surface

Thirteen tools over eight delegate members plus the report builder and the limitation catalogue. Every tool: `[McpServerTool(Name, Title, ReadOnly = true)]` + `[Description]`, `[Description]` on every parameter, a structured record result, input validation before delegation, and no logic of its own (S3 item 3). All are `ReadOnly = true` — none of the thirteen writes anything (Evidence DEC-5b).

#### `Seqeron.Mcp.Annotation` — gap item 25 (`StructuralVariantAnalyzer`, region `#region StructuralVariantAnalyzer`)

Existing DTOs are reused unchanged: `ReadPairInputDto`, `ReadPairSignatureDto`, `StructuralVariantDto`, `SplitReadDto`, `BreakpointDto`, `CopyNumberSegmentDto`.

| Tool | Title | Signature | Delegates to | Result |
|---|---|---|---|---|
| `detect_svs` | `SV — Detect Structural Variants (BreakDancerMax)` | `(IReadOnlyList<ReadPairInputDto> readPairs, int expectedInsertSize = 400, int insertSizeStdDev = 50, double cutoffSd = 3.0, int? clusterDistance = null, int minSupport = <DefaultMinSupport>, int minScore = <DefaultMinScore>, int readLength = 0, long? coveredReferenceLength = null, int minRegionLength = <DefaultMinRegionLength>, bool matePairLibrary = false)` | `StructuralVariantAnalyzer.DetectSVs(IEnumerable<(string ReadId, string Chr1, int Pos1, char Strand1, string Chr2, int Pos2, char Strand2, int InsertSize)>, …)` | `DetectSvsResult(IReadOnlyList<StructuralVariantDto> Variants)` |
| `classify_sv` | `SV — Classify a Read-Pair Signature` | `(ReadPairSignatureDto pair, int expectedInsertSize = 400, int insertSizeStdDev = 50, double cutoffSd = 3.0, bool matePairLibrary = false)` | `StructuralVariantAnalyzer.ClassifySV(ReadPairSignature, …)` | `ClassifySvResult(string SvType)` |
| `detect_cnv` | `SV — Detect CNV from a Read-Depth Track` | `(IReadOnlyList<int>? depthData, string? depthHandle, int windowSize = <DefaultCnvWindowSize>, double? referenceDepth = null, string chromosome = "chr1")` | `StructuralVariantAnalyzer.DetectCNV(IReadOnlyList<int>, int, double?, string)` | `DetectCnvResult(IReadOnlyList<CopyNumberSegmentDto> Segments, double ReferenceDepthUsed, int WindowsEvaluated, int WindowsNoCall)` |
| `find_breakpoints` | `SV — Breakpoints from Clipped Junctions` | `(IReadOnlyList<SplitReadDto> splitReads, int clusterTolerance = 5, int minSupport = 2)` | `StructuralVariantAnalyzer.FindBreakpoints(IEnumerable<SplitRead>, int, int)` | `FindBreakpointsResult(IReadOnlyList<BreakpointDto> Breakpoints)` |
| `refine_breakpoint` | `SV — Refine a Candidate Breakpoint` | `(string chromosome, int regionStart, int regionEnd, IReadOnlyList<SplitReadDto> splitReads, int clusterTolerance = 5)` | `StructuralVariantAnalyzer.RefineBreakpoint(string, int, int, IEnumerable<SplitRead>, int)` | `RefineBreakpointResult(int? Position)` |

Defaults written as `<DefaultX>` are taken from the member's own constant, not from this document (Evidence L-4): the schema test pins tool default == member constant, and separately asserts the rules S11 states.

#### `Seqeron.Mcp.Parsers` — gap item 41 (`(B34 for B20)`, additive)

| Tool | Title | Signature | Delegates to | Result |
|---|---|---|---|---|
| `gff_extract_sequence` | `GFF — Extract Feature Sequence` | `(string gffLine, string? referenceSequence, string? referenceHandle, bool circular = false)` | `GffParser.ParseLine`/`ParseGff` for the record, then `GffParser.ExtractSequence(GffRecord, string, bool circular)` | `GffExtractSequenceResult(string SeqId, string Type, int Start, int End, char Strand, bool Circular, string Sequence, int Length)` |
| `bed_extract_sequence` | `BED — Extract Interval Sequence` | `(string bedLine, string? referenceSequence, string? referenceHandle, bool forceStrand = true)` | `BedParser.ParseLine` for the record, then `BedParser.ExtractSequence(BedRecord, string)` | `BedExtractSequenceResult(string Chrom, long ChromStart, long ChromEnd, char Strand, string Sequence, int Length)` |

`forceStrand` mirrors `bedtools getfasta -s` (S9 item 1), whose documented default is *off*; the C# member always honours the strand, so the tool's default is `true` and its `[Description]` states this divergence from the bedtools default explicitly rather than silently.

#### `Seqeron.Mcp.MolTools` — gap item 62 (`(B34 for <owner of MolTools>)`, additive)

| Tool | Title | Signature | Delegates to | Result |
|---|---|---|---|---|
| `evaluate_gc_content` | `MolTools — Evaluate a GC-Content Constraint` | `(string sequence, double mini = 0.0, double maxi = 1.0, int? window = null, int locationsSpan = 50)` | `CodonOptimizer.EvaluateGcContent(string, double, double, int?, int)` | `EvaluateGcContentResult(double Score, IReadOnlyList<int> BreachWindowStarts, IReadOnlyList<GcBreachLocationDto> BreachLocations, int WindowsEvaluated, bool Passed)` with `GcBreachLocationDto(int Start, int End)` |

`Passed` is `Score == 0` (S10 item 1: `best_possible_score = 0`), `WindowsEvaluated` is `window is int w ? max(0, len − w + 1) : (len == 0 ? 0 : 1)` (S10 items 5, 7) — both derived in the binding from the member's own output and the sequence length, which is reporting, not computation (M26 pins that no other field is derived).

#### `Seqeron.Mcp.Oncology` — gap items 76 and 77 (this batch's own server; Evidence DEC-7)

| Tool | Title | Signature | Delegates to | Result |
|---|---|---|---|---|
| `report_build` | `Report — Build and Render` | `(string title, string description = "", IReadOnlyDictionary<string,string>? metadata = null, IReadOnlyList<ReportSectionInputDto>? sections = null, string format = "Markdown")` | `ReportGenerator.CreateBuilder(title)` → `WithDescription` / `AddMetadata` / `AddSummary` / `AddTable` / `AddChart` / `AddSequence` / `AddAlignment` / `AddSection` / `AddStatistics` → `Build()` → `ReportGenerator.Generate(Report, OutputFormat)` | `ReportResult(string Format, string Content, string GeneratedAt, int SectionCount)` |
| `report_sequence_analysis` | `Report — Sequence Analysis` | `(string sequenceName, string sequence, double a, double c, double g, double t, double gcContent, IReadOnlyList<MotifHitDto>? motifs = null, string format = "Markdown")` | `ReportGenerator.CreateSequenceAnalysisReport(string, string, CompositionResult, IEnumerable<(string, int)>)` → `Generate` | `ReportResult` |
| `report_comparison` | `Report — Sequence Comparison` | `(string title, IReadOnlyList<NamedSequenceDto> sequences, double? identityScore = null, string format = "Markdown")` | `ReportGenerator.CreateComparisonReport(string, IEnumerable<(string, string)>, double?)` → `Generate` | `ReportResult` |
| `limitation_list` | `Limitations — List the Guarded Register` | `(string? category = null, string? minimumMode = null)` | `LimitationCatalog.Entries` (+ `LimitationPolicy.CurrentMode`) | `LimitationListResult(string CurrentMode, IReadOnlyList<LimitationInfoDto> Limitations, int TotalCount)` |
| `limitation_describe` | `Limitations — Describe One Limitation` | `(string limitationId)` | `LimitationCatalog.Get(string)` + `LimitationPolicy.CurrentMode` + `LimitationPolicy.IsAllowed(string)` | `LimitationDescribeResult(LimitationInfoDto Limitation, string CurrentMode, bool AllowedUnderCurrentMode)` |

`ReportSectionInputDto(string Title, string Type, string? Content, TableDataDto? Table, ChartConfigDto? Chart, string? Sequence, IReadOnlyList<NamedSequenceDto>? Alignment, IReadOnlyDictionary<string,double>? Statistics)`; `TableDataDto(IReadOnlyList<string> Headers, IReadOnlyList<IReadOnlyList<string>> Rows)`; `ChartConfigDto(string Type, string Title, IReadOnlyList<string> Labels, IReadOnlyList<double> Values)`; `MotifHitDto(string Name, int Position)`; `NamedSequenceDto(string Name, string Sequence)`; `LimitationInfoDto(string Id, string Category, string MinimumMode, string Branch, string Summary, string RelatedTo, string Workaround, string ReportPath)`.

`format` is parsed case-insensitively against `ReportGenerator.OutputFormat` (`Html`, `Json`, `Markdown`, `PlainText`, `Csv`); an unknown value is refused before anything is built. `Type` on a section is parsed against `ReportSectionType` (`Summary`, `Table`, `Chart`, `Sequence`, `Alignment`, `Statistics`, `Custom`) and decides which builder method is called, so the `object`-typed `Data` dictionary is never constructed by the caller (§1.4 item 7).

### 2.3 Delegate members (deep-tested elsewhere; here: binding + the sourced values below)

| Method | Class | Type | Notes |
|--------|-------|------|-------|
| `DetectSVs`, `ClassifySV`, `DetectCNV`, `FindBreakpoints`, `RefineBreakpoint` | `StructuralVariantAnalyzer` | **Delegate** | own units SV-DETECT-001, SV-CNV-001, SV-BREAKPOINT-001 |
| `ExtractSequence` | `GffParser`, `BedParser` | **Delegate** | own units PARSE-GFF-001, PARSE-BED-001 |
| `EvaluateGcContent` | `CodonOptimizer` | **Delegate** | own unit CODON-OPT-001 |
| `CreateBuilder`/`Build`/`Generate`/`CreateSequenceAnalysisReport`/`CreateComparisonReport` | `ReportGenerator` | **Delegate** | no prior unit; the format rules come from S13/S14 |
| `Entries`, `Get` | `LimitationCatalog` | **Delegate** | structural contract only (§4, M22–M25) |
| `CurrentMode`, `IsAllowed` | `LimitationPolicy` | **Internal** | exercised through `limitation_describe` |

---

## 3. Invariants

| ID | Invariant | Verifiable | Evidence |
|----|-----------|------------|----------|
| INV-1 | Every tool named EXPOSED in the Evidence classification table is declared by a `[McpServerTool(Name=…)]` in `src/Seqeron/Mcp/**` | Yes | S4, Evidence L-1 |
| INV-2 | Each of the 38 audited items has exactly one verdict ∈ {EXPOSED, NEEDS-TOOL, NOT-EXPOSABLE}; the three counts sum to 38 and match 32 / 5 / 1 | Yes | S1 items 3–5, S2 |
| INV-3 | A tool body contains no logic of its own: every result field equals the corresponding delegate output field, unreordered, unrounded and not re-derived (the two reporting fields of `evaluate_gc_content` and `detect_cnv` named in §2.2 are the only derived fields, and each is a pure function of the delegate's output and the input length) | Yes | S15, S3 item 3 |
| INV-4 | Input validation precedes delegation: a null required argument throws `ArgumentNullException`, a malformed enum/format string or an out-of-range numeric argument throws `ArgumentException`/`ArgumentOutOfRangeException`, and the delegate is never entered | Yes | S3 item 3 |
| INV-5 | `bed_extract_sequence` reads `[chromStart, chromEnd)` as 0-based half-open; `gff_extract_sequence` reads `[start, end]` as 1-based closed. The same genomic interval expressed in the two bases yields the same sequence | Yes | S7 item 1, S8 item 1 |
| INV-6 | Both extract tools reverse-complement **iff** the record's strand is `-`; `+`, `.` and `?` yield the forward sequence | Yes | S8 item 3, S9 item 1 |
| INV-7 | Both extract tools preserve case and pass IUPAC codes through their complement | Yes | S9, the members' XML |
| INV-8 | `extract(record with strand '-') == reverse_complement(extract(the same record with strand '+'))` for every reference and interval | Yes | S9 item 1 (metamorphic form) |
| INV-9 | `evaluate_gc_content` returns `Score ≤ 0`, and `Score == 0` exactly when `BreachWindowStarts` and `BreachLocations` are both empty | Yes | S10 items 1, 2 (`best_possible_score = 0`; score is a negated sum of non-negative terms) |
| INV-10 | `evaluate_gc_content` evaluates `len − w + 1` windows for `w ≤ len`, and **0** windows (score 0, no breach) for `w > len` | Yes | S10 items 4, 5, 7 |
| INV-11 | Every element of `BreachWindowStarts` lies in `[0, len − w]` and is strictly increasing; every `BreachLocation` satisfies `0 ≤ Start < End ≤ len` and covers at least one breach start | Yes | S10 items 2, 3 |
| INV-12 | `classify_sv` is independent of mate order: swapping (Chr1, Pos1, Strand1) with (Chr2, Pos2, Strand2) yields the same type | Yes | the member's XML remark, which states the contract the signature definition implies |
| INV-13 | `detect_svs` reports no variant supported by fewer than `minSupport` read pairs | Yes | S11 item 1 (`-r`, default 2) |
| INV-14 | `detect_svs` emits only types of the BreakDancer vocabulary (deletion, insertion, inversion, intra- and inter-chromosomal translocation, duplication, complex) and never an undefined value | Yes | S11 item 3 |
| INV-15 | `detect_svs` is monotone in `minScore`: raising it never adds a variant (the reported set for `minScore = k+1` is a subset of that for `k`) | Yes | S11 item 4 ("output score filter") |
| INV-16 | `detect_cnv` emits exactly `floor(len / windowSize)` windows minus the zero-depth no-calls; no segment carries `log2 = −∞` or a negative copy number | Yes | S12 items 1, 4; S16 item 3 |
| INV-17 | `detect_cnv` is scale-invariant: multiplying every depth **and** the supplied `referenceDepth` by the same positive `k` leaves every copy-number call unchanged (`log2(k·d / k·r) = log2(d/r)`) | Yes | S12 item 1 (algebraic consequence of `n = r·2^v`) |
| INV-18 | `find_breakpoints` never merges a left-clipped read with a right-clipped one, and reports no cluster below `minSupport` | Yes | S16 item 4 (ClipCrop / SoftSearch) |
| INV-19 | `refine_breakpoint` returns a position inside `[regionStart, regionEnd]` or `null`, never a position outside the region | Yes | the member's contract + S16 item 4 |
| INV-20 | `report_build` with `format = "Csv"` emits every field per RFC 4180 rules 5–7: a field containing `,`, `"` or a line break is enclosed in double quotes and an inner quote is doubled; any other field is emitted bare | Yes | S13 rules 5, 6, 7 |
| INV-21 | `report_build` with `format = "Json"` emits text that parses as a JSON object, and its `generatedAt` member parses as an ISO-8601 instant that equals the tool result's `GeneratedAt` | Yes | S14, Evidence DEC-5 |
| INV-22 | `report_build` is deterministic in everything but `GeneratedAt`: two calls with the same arguments produce byte-identical output once the `generatedAt` field is masked | Yes | S5 (`Build()` is `DateTime.UtcNow` and nothing else varies) |
| INV-23 | No report tool writes to the file system; `ReportGenerator.SaveToFile` is not reachable from any tool | Yes | Evidence DEC-5b, Q-6 |
| INV-24 | `limitation_list` returns one entry per `LimitationCatalog.Entries` key; every `Id` is non-empty, unique, and equal to its dictionary key; every entry has a non-empty `Summary`, `RelatedTo`, `Workaround` and `ReportPath`, and a `Category` and `MinimumMode` from the declared enums | Yes | S5 (`LimitationInfo` record and the catalogue's "Single source of truth" contract), S17 item 3 |
| INV-25 | For every catalogue id, `limitation_describe(id).Limitation.Id == id`, and `AllowedUnderCurrentMode == (CurrentMode >= MinimumMode)` under each of `Strict`, `Moderate`, `Permissive`, where the enum's declared ordinal order **is** the permissiveness order | Yes | S5 (`IsAllowed` is `CurrentMode >= Get(id).MinimumMode`; the enum is declared Strict(0), Moderate(1), Permissive(2)) |
| INV-26 | No new tool calls `LimitationPolicy.Enforce`; none of the eight delegate members is guarded, so none can return a non-ideal value behind a tool | Yes | S5 (read: no `Enforce` call in any of them), Evidence DEC-11 |
| INV-27 | Nothing a tool returns contains an absolute file-system path or any caller-identifying string; a workspace handle is echoed as the root-relative handle the caller gave | Yes | MCP-WORKSPACE-001 INV series, campaign privacy rule |
| INV-28 | Every new tool has `docs/mcp/tools/<server>/<tool>.md` and `<tool>.mcp.json`, and the JSON's declared name, parameters and types match the attribute and the signature | Yes | S3 item 3 |

---

## 4. Test Cases

Files (one per feature, following the neighbours of each folder):
`tests/Seqeron/Seqeron.Mcp.Oncology.Tests/Contracts/McpCoverageAuditTests.cs` (M1–M3) — **not** `Seqeron.Mcp.Tests.Contracts`, which is a shared support **library** (`IsPackable` false, no test adapter, references only NUnit and the MCP SDK) and references no server, so it cannot reflect over the twelve assemblies. The audit instead walks up from the test directory to the repository root and scans `src/Seqeron/Mcp/**/*.cs` for `[McpServerTool(Name = "…")]`, exactly as `Seqeron.Mcp.MolTools.Tests/Contracts/B07ToolDocsContractTests.cs` walks up to `docs/mcp/tools/moltools` (`Path.Combine(dir.FullName, "docs", "mcp", "tools", …)` in a loop over parents, `DirectoryNotFoundException` when not found). It therefore needs no cross-project reference and catches a rename in any server. It lives in this batch's own test project;
`tests/Seqeron/Seqeron.Mcp.Annotation.Tests/StructuralVariantEntryPointToolsTests.cs` (M4–M22, S1–S4);
`tests/Seqeron/Seqeron.Mcp.Parsers.Tests/ExtractSequenceToolsTests.cs` (M15–M20, S5–S7);
`tests/Seqeron/Seqeron.Mcp.MolTools.Tests/EvaluateGcContentToolTests.cs` (M21–M22, S8);
`tests/Seqeron/Seqeron.Mcp.Oncology.Tests/ReportToolsTests.cs` (M23–M25, S9–S11) and `LimitationToolsTests.cs` (M26–M29, S12);
plus the shared schema/binding checks (M30–M32) in each project's existing contract fixture.

### 4.1 MUST Tests (Required — every row needs Evidence)

#### The audit itself

| ID | Test Case | Description | Expected Outcome | Evidence |
|----|-----------|-------------|------------------|----------|
| M1 | Audit table is live | Scan `src/Seqeron/Mcp/**/*.cs` (repository root found by walking up from the test directory, as the neighbouring doc-contract fixture does) for `[McpServerTool(Name = "…")]`; assert every tool name listed as EXPOSED in the Evidence classification table is present, and record the per-project counts | All present; the failure message names the missing tool, the gap item it was the evidence for, and the Evidence section to update | S4, Evidence L-1 |
| M2 | Audit is complete and exclusive | The table has a row for each of the 38 present/partial items of the gap document, each with exactly one verdict; the counts are 32 / 5 / 1 and sum to 38 | Holds | INV-2; S1 items 3–5 |
| M3 | The five NEEDS-TOOL gaps are closed | The thirteen tool names of §2.2 are all declared, in the servers §2.2 names | All thirteen present in the named assemblies | S2 (the unit's definition), S4 |

#### `detect_svs`, `classify_sv` (gap item 25)

Library for M4–M10: mean insert 400, sd 50, `cutoffSd = 3` ⇒ bounds `[250, 550]` (hand computation: 400 − 3·50 = 250, 400 + 3·50 = 550, S11 item 2).

| ID | Test Case | Description | Expected Outcome | Evidence |
|----|-----------|-------------|------------------|----------|
| M4 | FR, span 5000 | `classify_sv` on chr1 `+` / chr1 `−`, insert 5000 | `Deletion` (FR, span above the upper bound) | S11 item 2 (bounds, re-opened), S16 item 1 (FR-large ⇒ deletion, from DELLY/SVXplorer via SV-DETECT-001) |
| M5 | FR, span 100 | chr1 `+` / chr1 `−`, insert 100 | `Insertion` (span below the lower bound) | same |
| M6 | FF and RR | chr1 `+` / chr1 `+` and chr1 `−` / chr1 `−`, insert 400 | `Inversion` for both | S16 item 1 |
| M7 | RF (everted) | chr1 `−` / chr1 `+`, insert 400 | `Duplication` — **not** a proper pair | S16 item 1 + §1.4 pitfall: "RF is discordant … the basic tandem-duplication signature" |
| M8 | Different chromosomes | chr1 `+` / chr2 `−`, any insert | `Translocation` | S11 item 3 (ITX/CTX), S16 item 1 |
| M9 | Concordant FR within bounds | chr1 `+` / chr1 `−`, insert 400 | the member's concordant fall-through (`ComplexRearrangement`), **not** a deletion or an insertion | S11 item 2 |
| M10 | Mate order is irrelevant | Each of M4–M9 with the two mates swapped | Same type as the unswapped call | INV-12 |
| M11 | Minimum support | `detect_svs` over a set whose only candidate junction has 1 supporting pair, `minSupport = 2` | No variant reported | S11 item 1 (`-r 2`, "minimum number of read pairs required to establish a connection") |
| M12 | Score filter is monotone | `detect_svs` on one input with `minScore` = −1, then the member's default, then a value above the top score | The reported sets are nested (⊇) and the last is empty | INV-15, S11 item 4 |
| M13 | Type vocabulary | Every variant `detect_svs` reports over the M4–M9 signature mix has a type from the declared `SVType` set | Holds; no undefined value | INV-14, S11 item 3 |
| M14 | Defaults are the member's | The tool's declared defaults for `cutoffSd`, `minSupport`, `minScore`, `minRegionLength` equal the member's `3.0`, `DefaultMinSupport`, `DefaultMinScore`, `DefaultMinRegionLength`; the `[Description]` of `minScore` states the value in force | Equal; description states it | S11 items 1, 4; Evidence L-4 (README says `-y 40`, the member documents 30 — this test pins the binding, not the value) |

#### `detect_cnv` (gap item 25)

Reference depth 100, `windowSize = 4`.

| ID | Test Case | Description | Expected Outcome | Evidence |
|----|-----------|-------------|------------------|----------|
| M15 | Four published copy-number levels | Depth track `[100×4, 50×4, 150×4, 200×4]`, `referenceDepth = 100` | Four segments with log2 `0.000, −1.000, 0.585, 1.000` and copy number `2, 1, 3, 4` | S12 item 1 verbatim `n = r·2^v`; hand check: round(2·2⁻¹)=1, round(2·2^0.585)=round(3.0)=3, round(2·2¹)=4, round(2·2⁰)=2 |
| M16 | Zero-depth window is a no-call | Depth track `[100,100,100,100, 0,0,0,0]` | One segment (the first window); the zero window is **not** reported and is counted in `WindowsNoCall` | S12 item 4; corner case "log2(0) = −∞ … a no-call, not copy number 0" |
| M17 | Trailing partial window dropped | Depth track of 10 positions, `windowSize = 4` | `floor(10/4) = 2` windows evaluated | S16 item 3 (Yoon: fixed-size windows), INV-16 |
| M18 | Scale invariance | M15's track and reference both multiplied by 7 | Identical copy-number calls | INV-17, S12 item 1 |

#### `find_breakpoints`, `refine_breakpoint` (gap item 25)

| ID | Test Case | Description | Expected Outcome | Evidence |
|----|-----------|-------------|------------------|----------|
| M19 | Clustered within tolerance | Junctions 1000, 1002, 1004 on one chromosome, same clip side, tolerance 5, minSupport 2 | One breakpoint, at round(mean) = 1002, quality (support) 3 | S16 item 4 (ClipCrop "clustered within 5-base differences"; SoftSearch support) |
| M20 | Gap beyond tolerance splits | Junctions 1000, 1002, 1100, 1101 | Two breakpoints | S16 item 4 |
| M21 | Clip sides never combined | Junction 1000 left-clipped and 1001 right-clipped, minSupport 2 | No breakpoint | S16 item 4 ("Left- and right-clipped reads are never combined") |
| M22 | `refine_breakpoint` picks the largest cluster in the region, and `null` outside | Region `[990, 1010]` over the M20 junction set, then region `[2000, 2010]` | 1001 for the first; `null` for the second (INV-19: never outside the region) | S16 item 4, INV-19 |

#### `gff_extract_sequence`, `bed_extract_sequence` (gap item 41)

Reference `chr1` (45 nt), from S9: `AAAAAAAACCCCCCCCCCCCCGCTACTGGGGGGGGGGGGGGGGGG`.

| ID | Test Case | Description | Expected Outcome | Evidence |
|----|-----------|-------------|------------------|----------|
| M23 | bedtools default example | `bed_extract_sequence` on `chr1 5 10` | `AAACC` | **Published output** of S9 item 2 (`>chr1:5-10` / `AAACC`) |
| M24 | bedtools `-s` example, both strands | `chr1 20 25 forward 1 +` and `chr1 20 25 reverse 1 -` | `CGCTA` and `TAGCG` | **Published output** of S9 item 3 |
| M25 | Same interval in GFF3's base | `gff_extract_sequence` on `chr1\t.\texon\t6\t10\t.\t+\t.\tID=a` and on `chr1\t.\texon\t21\t25\t.\t-\t.\tID=b` (nine tab-separated columns, GFF3 §"Column 9") | `AAACC` and `TAGCG` — identical to M23/M24 | S8 item 1 (1-based closed) + S9 items 2, 3; INV-5 |
| M26 | Strand `.` and `?` are not minus | the M25 minus-strand line with column 7 replaced by `.`, then by `?` | `CGCTA` (forward) for both, never `TAGCG` | S8 item 3 verbatim (`.` = "not stranded", `?` = "strandedness is relevant, but unknown" — neither is `-`) |
| M27 | Circular wrap | `gff_extract_sequence` on `chr1\t.\texon\t44\t47\t.\t+\t.\tID=c;Is_circular=true` with `circular = true` on the 45 nt landmark | `GGAA` (positions 44, 45, then 1, 2) | S8 item 2 verbatim (`end = the position of the end + the length of the landmark feature`); hand computation in the Evidence dataset. The same line with `circular = false` clips to `GG` |
| M28 | Zero-length BED interval | `chr1 10 10` | `""`, `Length = 0` | S7 item 2 ("If chromEnd is equal to chromStart, this indicates a feature between chromStart and the preceding base") |
| M29 | Metamorphic strand law | For three random-but-fixed-seed intervals, `extract(−) == reverse_complement(extract(+))` | Holds | INV-8, S9 item 1 |

#### `evaluate_gc_content` (gap item 62)

Every row is the hand computation written out in the Evidence dataset from the verbatim formula of S10 item 2 and the grouping of S10 item 3. All sequences are upper-case DNA, where the C# member and DnaChisel agree (Evidence L-3).

| ID | Test Case | Description | mini/maxi/window | Expected | Evidence |
|----|-----------|-------------|---|------------------|----------|
| M30 | Global, inside bounds | `GCGCGCGC` | 0.0 / 1.0 / null | `Score = 0`, no breach starts, no locations, `Passed = true` | S10 items 1, 2 |
| M31 | Global, below `mini` | `AAAAAAAA` | 0.4 / 0.6 / null | `Score = −0.4`, starts `[0]`, locations `[(0,8)]` | S10 item 2 (`max(0, 0.4 − 0.0) = 0.4`) + item 3 (no window ⇒ location is `[wstart, wend)`) |
| M32 | Global, above `maxi` | `GGGGGGGG` | 0.4 / 0.6 / null | `Score = −0.4`, starts `[0]`, locations `[(0,8)]` | S10 item 2 (`max(0, 1.0 − 0.6) = 0.4`) |
| M33 | Global, inside after mixing | `AAAAGGGG` | 0.4 / 0.6 / null | `Score = 0`, `Passed = true` | GC = 4/8 = 0.5 ∈ [0.4, 0.6] |
| M34 | Windowed, the same sequence breaches | `AAAAGGGG` | 0.4 / 0.6 / **4** | `Score = −1.1`, starts `[0, 1, 3, 4]`, locations `[(0,8)]`, `WindowsEvaluated = 5` | S10 items 2, 3, 5, 8. **Derivation (restated so it can be rechecked):** windows `[0,4)…[4,8)` have GC `0.00, 0.25, 0.50, 0.75, 1.00`; breaches `0.40, 0.15, 0.00, 0.15, 0.40`; sum 1.10 ⇒ score −1.1; breaching starts 0,1,3,4; `max_start_spread = max(1,50) = 50` groups all four segments into one, reported as `(group[0][0], group[-1][-1]) = (0, 4+4) = (0,8)` |
| M35 | Window longer than the sequence | `GCGCGCGC` | 0.0 / 1.0 / **12** | `Score = 0`, no breach, `WindowsEvaluated = 0` — not an error, not a global evaluation | S10 item 7 (`if w > len: no windows`) |
| M36 | Window count is `len − w + 1` | `AAAAGGGG` with `window = 4` | `WindowsEvaluated = 5` (not 4) | S10 item 5 — the code against its own docstring; INV-10 |
| M37 | `locationsSpan` splits distant breaches | A 200 nt sequence breaching only in windows starting at 0 and at 120, `window = 10`, `locationsSpan = 50` | Two locations, not one | S10 item 3 (`group_nearby_segments(…, max_start_spread = max(1, locations_span))`) |
| M38 | Invalid window refused before delegation | `window = 0` and `window = −1` | `ArgumentOutOfRangeException`; the member is not entered | INV-4, the member's documented exception |

#### `report_build`, `report_sequence_analysis`, `report_comparison` (gap item 76)

| ID | Test Case | Description | Expected Outcome | Evidence |
|----|-----------|-------------|------------------|----------|
| M39 | CSV quoting | `format = "Csv"`, a table whose cells are `a,b`, `say "hi"` and `abc` | Rendered as `"a,b"`, `"say ""hi"""` and `abc` respectively | S13 rules 5, 6, 7 verbatim |
| M40 | JSON well-formed and round-trip timestamp | `format = "Json"` | The content parses as a JSON object; `generatedAt` parses as an ISO-8601 instant and equals `ReportResult.GeneratedAt` | S14, INV-21 |
| M41 | Determinism apart from the clock | Two `report_build` calls with identical arguments | Byte-identical once `generatedAt` is masked; `SectionCount` equal | INV-22, S5 |
| M42 | Every declared format renders | `Html`, `Json`, `Markdown`, `PlainText`, `Csv`, case-insensitively | Non-empty content for each; `Format` echoes the canonical enum name | S5 (`Generate`'s switch over `OutputFormat`) |
| M43 | Unknown format refused before building | `format = "Pdf"` | `ArgumentException` naming the accepted values; nothing built | INV-4; `Generate` throws `ArgumentException("Unsupported format: …")` for an undefined member, and the tool refuses earlier |
| M44 | Each section type reaches its builder method | One report with a `Summary`, a `Table`, a `Statistics`, a `Sequence`, an `Alignment`, a `Chart` and a `Custom` section | `SectionCount = 7`, in input order; the Markdown rendering contains each section's title | S5 (the seven `ReportSectionType` members and their builder methods) |
| M45 | No file is written | Run every report tool in a fixture whose working directory is snapshotted | No file created or modified anywhere; no tool exposes a path parameter | INV-23, Evidence DEC-5b |
| M46 | The two factory tools delegate faithfully | `report_sequence_analysis` with a composition and two motifs; `report_comparison` with three sequences and an identity score | Both render the metadata the factory adds (`Sequence Length`, `Number of Sequences`) and the motif/identity values given | S5 (`CreateSequenceAnalysisReport`, `CreateComparisonReport` bodies read) |

#### `limitation_list`, `limitation_describe` (gap item 77)

| ID | Test Case | Description | Expected Outcome | Evidence |
|----|-----------|-------------|------------------|----------|
| M47 | The register is fully enumerated | `limitation_list()` | One entry per `LimitationCatalog.Entries` key; `TotalCount` equals the entry count; every `Id` non-empty, unique and equal to its key; every `Summary`, `RelatedTo`, `Workaround`, `ReportPath` non-empty; `Category` ∈ {Irreducible, DataBlocked, Scope}; `MinimumMode` ∈ {Strict, Moderate, Permissive} | INV-24; S5 (`LimitationInfo` record, the catalogue's "Single source of truth" contract), S17 item 3. **No hard-coded entry count**: B27–B33 add entries, so a count assertion would be a false red |
| M48 | Describe round-trips every id | For each key `k` of `Entries`: `limitation_describe(k).Limitation` equals `Entries[k]` field for field | Holds for every key | INV-25, INV-3 |
| M49 | Unknown id is refused | `limitation_describe("NOT-A-UNIT-999")` | Throws (the catalogue's `KeyNotFoundException`, surfaced to the model as a structured error naming the known ids) | S5 (`Get` throws `KeyNotFoundException` whose message lists the known ids) |
| M50 | `AllowedUnderCurrentMode` tracks the mode comparison | For each key, with the policy scoped to `Strict`, then `Moderate`, then `Permissive`: `AllowedUnderCurrentMode == (mode >= Entries[k].MinimumMode)`, and `CurrentMode` echoes the scoped mode | Holds in all three modes for every key | INV-25; S5 (`IsAllowed` is `CurrentMode >= Get(id).MinimumMode`; the enum is declared Strict(0) < Moderate(1) < Permissive(2)) |

#### Binding and schema (all thirteen tools)

| ID | Test Case | Description | Expected Outcome | Evidence |
|----|-----------|-------------|------------------|----------|
| M51 | Schema | Each tool has `[McpServerTool]` with the `Name`, `Title` and `ReadOnly` of §2.2, a non-empty `[Description]`, and a `[Description]` on every parameter; the generated input schema's parameter names and types match the signature | Holds for all thirteen | S3 item 3, S15 |
| M52 | Tool documentation exists and agrees | `docs/mcp/tools/<server>/<tool>.md` and `<tool>.mcp.json` exist for all thirteen; the JSON's name, parameter names and types match the attribute and the signature | Holds | INV-28, S3 item 3 |
| M53 | Pure delegation | For one representative input per tool, every field of the result record equals the corresponding field of a direct call to the delegate member on the same input (the two named reporting fields excepted, each checked against its stated formula) | Holds | INV-3, S15 |
| M54 | Null and empty inputs refused before delegation | For each tool, a null required argument and (where the parameter is a collection or text) an empty one | `ArgumentNullException` / `ArgumentException`; the delegate is never entered | INV-4 |
| M55 | No guard is crossed silently | None of the eight delegate members reaches `LimitationPolicy.Enforce` for the inputs of M4–M50; `LimitationPolicy.DefaultMode` is unchanged after every test | Holds | INV-26, Evidence DEC-11 |
| M56 | Nothing leaks a path or an identity | No field of any result of M4–M50 contains an absolute path, a user name, an e-mail or an account id; a workspace handle is echoed as the root-relative handle given | Holds | INV-27, campaign privacy rule |

### 4.2 SHOULD Tests (Important edge cases)

| ID | Test Case | Description | Expected Outcome | Notes |
|----|-----------|-------------|------------------|-------|
| S1 | Insertion larger than the fragment | `detect_svs` over pairs whose insertion exceeds the insert size | No call — and the test's message states that absence of a call is not evidence of absence | SV-DETECT-001 §Medvedev 2009; the pitfall is the point of the test |
| S2 | Mate-pair library inverts the orientation rules | `classify_sv` with `matePairLibrary = true` on the M7 RF pair | The outward-facing library's concordant case, not `Duplication` | S11 (the `-o`/mate-pair path), the member's parameter |
| S3 | Empty read-pair set | `detect_svs` with an empty list | Empty result, no exception | — |
| S4 | Mapping quality is not an input | `detect_svs` has no mapping-quality parameter and its `[Description]` says the caller filters reads | Holds | S11 item 5 ("The -q specifies the MAQ mapping quality threshold") |
| S5 | Interval beyond the reference | BED `chr1 40 60` on the 45 nt reference | Clipped to `[40,45)`; no exception | the members' clipping contract + S7 item 2 |
| S6 | Soft-masked and IUPAC bases | A reference with `acgtN` and `RYKM`; minus-strand extraction | Case preserved; each IUPAC code replaced by its complement | INV-7, S9 |
| S7 | Empty reference | Either extract tool with `referenceSequence = ""` | `""` returned (the members short-circuit), not an exception | the members' contract |
| S8 | Lower case and RNA in `evaluate_gc_content` | `gcgcgcgc` and `GCGCGCGC` with `mini = 0.9`; and a `U`-bearing sequence | The C# member counts lower case and `U`-neighbours as the canonical primitive does, so the two give the same score — asserted as the **documented C# extension**, with the assertion message stating that DnaChisel itself counts only upper-case `G`/`C` (bytes 71/67) | Evidence L-3, S10 item 4 — the divergence is named in the test, not hidden |
| S9 | CSV lone CR, empty cell, comma-and-quote cell | Cells `a\rb`, `""`, `x,"y` | `a\rb` bare (a lone CR is not a CRLF line break), the empty cell bare, `"x,""y"` quoted | S13 rule 6, corner cases 22–23 |
| S10 | HTML output carries no executable markup | A title, a description and a table cell each containing `<script>alert(1)</script>`, `&`, `"` and `'`, rendered with `format = "Html"` | Parsing the rendered document and reading the text of the `<title>`, `<h1>` and the cell yields back **exactly** the input strings, and the document contains no `<script>` element — i.e. the round trip is lossless and nothing became markup | Stated as a round-trip property, not a snapshot of the escape table: the rendering escapes `& < > " '` (read in `HtmlEncode`, `&` first so no double-escaping), and the five-character set is the standard output-encoding set for HTML body/attribute context. A failure here is a defect to report, not to work around |
| S11 | Empty report | `report_build` with a title and no sections | `SectionCount = 0`; every format renders a non-empty document | — |
| S12 | Catalogue filters | `limitation_list(category: "DataBlocked")` and `limitation_list(minimumMode: "Permissive")` | Subsets of the unfiltered list, each entry matching the filter; an unknown filter value is refused | S5 (the two enums) |
| S13 | `evaluate_gc_content` with `mini > maxi` (an impossible constraint) | `AAAAGGGG`, `mini = 0.8`, `maxi = 0.2`, `window = 4` — the five windows have GC `0.00, 0.25, 0.50, 0.75, 1.00` | Breaches `max(0, 0.8−gc) + max(0, gc−0.2)` = `0.80, 0.60, 0.60, 0.60, 0.80` ⇒ `Score = −3.4`; every window breaches. The three middle windows (GC ∈ [0.2, 0.8]) each breach by exactly `0.8 − 0.2 = 0.6`, the two extreme ones by more, because **both** `max(0, …)` terms are non-zero only inside the inverted band — the formula is sign-blind and the test's message says so | S10 item 2 (the formula as written adds both terms); hand computation restated here |
| S14 | Workspace-handle variants | `gff_extract_sequence`, `bed_extract_sequence` and `detect_cnv` with a handle instead of the inline input | Same result as the inline form on the same bytes; a handle outside the root is refused by the workspace helper | Evidence DEC-10, MCP-WORKSPACE-001 |
| S15 | Inline cap stated and enforced | An inline reference above the documented cap | Refused with a message naming the cap and the handle alternative | Evidence DEC-10 |

### 4.3 COULD Tests (Nice to have)

| ID | Test Case | Description | Expected Outcome | Notes |
|----|-----------|-------------|------------------|-------|
| C1 | Round trip through `provenance_block` | A `report_build` call recorded by the workspace helper, rendered as the bio-rigor provenance block | The block names `report_build` and its parameters | MCP-WORKSPACE-001 |
| C2 | `resource_link` view of a written report | The report text written with `workspace_write_text` and offered as a `resource_link` | Link resolves to the handle | MCP spec, Resources |
| C3 | Property: `detect_svs` is permutation-invariant in its input order | Shuffling the read-pair list with a fixed seed | Same variant set | heavy tier, written once at the end of the batch |
| C4 | Property: `evaluate_gc_content` score is monotone in the bounds | Widening `[mini, maxi]` never lowers the score | Holds | heavy tier |
| C5 | Differential: `bed_extract_sequence` against `pyfaidx`/`pybedtools` on a generated corpus | Agreement on every interval | needs the tools in the sandbox; hand-off if absent |

---

## 5. Audit of Existing Tests

### 5.1 Discovery Summary

- `tests/Seqeron/Seqeron.Mcp.Annotation.Tests/` — fixtures for the thirteen existing SV tools (`find_discordant_pairs`, `cluster_discordant_pairs`, `find_split_reads`, `cluster_split_reads`, `find_split_read_breakpoints`, `assemble_breakpoint_sequence`, `genotype_sv`, `filter_svs`, `merge_overlapping_svs`, `annotate_svs`, `identify_cnvs`, `segment_copy_number`, `find_microhomology`). **No** fixture for the five canonical entry points.
- `tests/Seqeron/Seqeron.Mcp.Parsers.Tests/` — fixtures for `genbank_extract_sequence`; **none** for GFF or BED extraction.
- `tests/Seqeron/Seqeron.Mcp.MolTools.Tests/` — fixtures for `optimize_codons` (including its `gc_window` path) and `remove_restriction_sites`; **none** for a standalone GC-constraint evaluation.
- `tests/Seqeron/Seqeron.Mcp.Oncology.Tests/` — this batch's new fixtures; **none** for reports or limitations.
- `tests/Seqeron/Seqeron.Mcp.Tests.Contracts/` — the shared schema/binding bases; **no** coverage-audit fixture.
- `tests/Seqeron/Seqeron.Genomics.Tests/Unit/{Annotation,IO,MolTools}/` — unit tests of the delegate members themselves (SV-DETECT-001, SV-CNV-001, SV-BREAKPOINT-001, PARSE-GFF-001, PARSE-BED-001, CODON-OPT-001). `ReportGenerator` and `LimitationCatalog` have library-level tests but **no** MCP-level ones.

### 5.2 Coverage Classification

| Area / Test Case ID | Status | Notes |
|---------------------|--------|-------|
| M1–M3 (the audit) | ❌ Missing | no coverage-audit fixture exists anywhere |
| M4–M14 (`detect_svs`, `classify_sv`) | ❌ Missing | the members are covered at library level; the tools do not exist |
| M15–M18 (`detect_cnv`) | ❌ Missing | `identify_cnvs` / `segment_copy_number` cover a different input (probes/segments), not a depth track |
| M19–M22 (`find_breakpoints`, `refine_breakpoint`) | ❌ Missing | `cluster_split_reads` / `find_split_read_breakpoints` cover the split-alignment path, not the clip-only path |
| M23–M29 (extract tools) | ❌ Missing | `genbank_extract_sequence` is the only exposed extraction |
| M30–M38 (`evaluate_gc_content`) | ⚠ Weak | `optimize_codons` exercises the constraint indirectly through `gc_window`, with no breach windows, score or locations observable |
| M39–M46 (report tools) | ❌ Missing | — |
| M47–M50 (limitation tools) | ❌ Missing | the catalogue is read only by `ToolErrorMessages` for a failed call |
| M51–M56 (schema/binding/privacy) | ❌ Missing | the shared bases exist and will be reused; no rows for the thirteen new tools |
| S1–S15, C1–C5 | ❌ Missing | — |

### 5.3 Consolidation Plan

- **Canonical files:** the six new fixtures of §4, one per feature, named like their neighbours. No existing fixture is edited, renamed or removed — every change in the three finished-batch servers is purely additive (Evidence DEC-8).
- **Remove:** nothing.
- **Shared bases:** `Seqeron.Mcp.Tests.Contracts` provides `ToolRegistrationContractTestsBase` and `StdioServerContractTestsBase`, which each new fixture's project already derives from; it gains no new file (§4 explains why the audit cannot live there).

### 5.4 Final State After Consolidation

| File | Role | Test Count |
|------|------|------------|
| `Seqeron.Mcp.Oncology.Tests/Contracts/McpCoverageAuditTests.cs` | the audit is live (M1–M3) | 3 |
| `Seqeron.Mcp.Annotation.Tests/StructuralVariantEntryPointToolsTests.cs` | M4–M22, S1–S4 | 23 |
| `Seqeron.Mcp.Parsers.Tests/ExtractSequenceToolsTests.cs` | M23–M29, S5–S7 | 10 |
| `Seqeron.Mcp.MolTools.Tests/EvaluateGcContentToolTests.cs` | M30–M38, S8, S13 | 11 |
| `Seqeron.Mcp.Oncology.Tests/ReportToolsTests.cs` | M39–M46, S9–S11 | 11 |
| `Seqeron.Mcp.Oncology.Tests/LimitationToolsTests.cs` | M47–M50, S12 | 5 |
| the four projects' existing contract fixtures (additive rows) | M51–M56, S14–S15 | 8 |
| **Total** | | **71** |

### 5.5 Phase 7 Work Queue

| # | Test Case ID | §5.2 Status | Action Taken | Final Status |
|---|-------------|-------------|--------------|--------------|
| 1 | M1–M3 | ❌ Missing | (U4) | ☐ |
| 2 | M4–M14 | ❌ Missing | (U4) | ☐ |
| 3 | M15–M18 | ❌ Missing | (U4) | ☐ |
| 4 | M19–M22 | ❌ Missing | (U4) | ☐ |
| 5 | M23–M29 | ❌ Missing | (U4) | ☐ |
| 6 | M30–M38 | ⚠ Weak | (U4) | ☐ |
| 7 | M39–M46 | ❌ Missing | (U4) | ☐ |
| 8 | M47–M50 | ❌ Missing | (U4) | ☐ |
| 9 | M51–M56 | ❌ Missing | (U4) | ☐ |
| 10 | S1–S15 | ❌ Missing | (U4) | ☐ |
| 11 | C1–C5 | ❌ Missing | (U4 / heavy tier at the end of the batch) | ☐ |

**Total items:** 11
**✅ Done:** 0 | **⛔ Blocked:** 0 | **Remaining:** 11 (U4 onwards)

### 5.6 Post-Implementation Coverage

| Area / Test Case ID | Status | Resolution |
|---------------------|--------|------------|
| (filled at U8) | | |

---

## 6. Assumption Register

**Total assumptions:** 2

| # | Assumption | Used In |
|---|-----------|---------|
| A-1 | The gap document's ✅/🟡 markers are correct about the **C# side**. The audit re-verified the MCP side of all 38 items and read the backing member for every item it reclassified, but did not re-derive every ✅ from scratch (the document's own method note says the markers came from a name search). An item whose backing member does less than its marker claims would be recorded EXPOSED on the strength of a tool that exposes too little. | M2 (the audit's verdicts); every EXPOSED row of the classification table |
| A-2 | `Math.Round`'s banker's rounding is the summary statistic for a breakpoint whose junction mean is a half-integer. The member's own remark says "the sources fix the junction and the window, not the summary statistic", so no source decides the tie. | M20 (the `1100, 1101` cluster) |

Nothing else rests on an assumption: every coordinate base, GC formula, copy-number formula, CSV escape, classification rule and catalogue contract above is a verbatim line of an opened source or a hand computation written out from one.

---

## 7. Open Questions / Decisions

All six open questions this unit met were decided (no human was available); the decision and its reason are recorded in the Evidence, §"Open questions decided by this unit".

1. **Q-1 Per item or per public member?** Decided per **item** — the unit's own wording. Member-level shortfalls (e.g. `TranscriptomeAnalyzer.CalculateTmmFactors`, `CalculatePSI`, `FitCountModel`, `TestDifferentialSplicingByLikelihoodRatio`; `SequenceIO.ParseSamString`; `Translator.TranslateSixFrames`, `FindStartToStopOrfs`; `QualityScoreAnalyzer.ConvertEncoding`, `MaskLowQualityBases`) are listed in Evidence L-2 and go to the batch report as candidates, not as this unit's work.
2. **Q-2 Does this unit expose `ReportGenerator` when B33 owns gap item 76?** Decided **yes** (Evidence DEC-6): B33's REPORT-VACCINE-001 is a vaccine report over two units that are not on the branch; the generic renderer exists today and is the roadmap's own named candidate. **Action for U6:** a QUEUE.md line telling B33 to build on `report_build` rather than writing a second renderer.
3. **Q-3 BreakDancer `-y`: README 40 or member 30?** Decided **neither is changed here** (Evidence L-4). The tool exposes `minScore`, states the value in force, M14 pins the binding, and the question goes to QUEUE.md "Requests to the owner (open)".
4. **Q-4 Where do the cross-cutting `report_*` / `limitation_*` tools live?** Decided **`Seqeron.Mcp.Oncology`** (Evidence DEC-7), to keep `Seqeron.Mcp.Workspace` free of any `Seqeron.Genomics.*` reference.
5. **Q-5 Is gap item 78 a gap or a non-capability?** Decided **NOT-EXPOSABLE** with three recorded reasons (Evidence DEC-9) — the one item of the 38 that takes the "recorded reason" branch of the unit's definition.
6. **Q-6 Should a `report_save` tool exist?** Decided **no** (Evidence DEC-5b): `SaveToFile` writes to any path the model names; the text is returned and written with `workspace_write_text`, which enforces the root. INV-23 and M45 hold the line.

**Still open, for the owner (QUEUE.md):**

- **O-1** The `-y` default discrepancy of Q-3 (a one-line answer: which value the paper fixes).
- **O-2** Whether the audit should be re-run as a gate on every batch merge (Evidence L-1 proposes the architecture test M1 as the cheap half; a full re-audit is a human decision about process, not code).
