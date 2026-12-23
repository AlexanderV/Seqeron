# Evidence Artifact: MCP-GAP-001

**Test Unit ID:** MCP-GAP-001
**Algorithm:** Coverage audit of the neoantigen mRNA vaccine gap document — every item marked present (✅) or partial (🟡) in `docs/NEOANTIGEN_VACCINE_GAP_ANALYSIS.md` is reachable from an MCP tool, or carries a recorded reason why it is not; plus the MCP tools that close the gaps the audit found
**Date Collected:** 2026-12-23
**Status of the software:** research-grade, alpha, not for clinical or diagnostic use.

All sources below were retrieved by the B34 session (neutral client name `Seqeron-review/1.0`; no personal data in any request, header, URL or payload) on 2026-12-23 unless an earlier date is stated. "Opened" means the bytes were downloaded to this machine and the quoted lines were read in the retrieved text; repository files are "opened" when read with the file tools at the commit under audit.

**What this unit is.** It is not an algorithm. It is (a) an audit with a verifiable decision per gap item and (b) the MCP bindings that close the gaps the audit found. The audited surface is the branch as of this commit, which already carries the 187 tools of `Seqeron.Mcp.Oncology` and the 10 tools of `Seqeron.Mcp.Workspace` landed by this same batch (MCP-ONCO-001, MCP-WORKSPACE-001).

---

## Online Sources

### S1. `docs/NEOANTIGEN_VACCINE_GAP_ANALYSIS.md` — the audited document

**Path:** `docs/NEOANTIGEN_VACCINE_GAP_ANALYSIS.md` (repository, dated 2026-11-10)
**Opened:** read in full (181 lines), 2026-12-23 **Authority rank:** project document (the unit's subject, not a scientific source)

**Key Extracted Points:**

1. **Marker vocabulary (verbatim):** "✅ є · 🟡 частково · ❌ немає · ⛔ поза обсягом бібліотеки" — present / partial / missing / out of scope.
2. **Totals (verbatim):** "З 86 пронумерованих пунктів: **26 є (✅), 12 частково (🟡), 48 немає (❌)**. Пункти розділу K (поза обсягом) у підрахунок не входять."
3. **The 26 present items** are §A1, A2, A6, A7; B13, B14; C16, C21, C22, C23, C25, C26; D29; E32; F42, F46, F55; G61, G62, G63, G70, G73, G74; H77; I80, I81. Re-counted from the tables in this audit: 26. ✔ consistent with point 2.
4. **The 12 partial items** are §A4; C19; E33, E34, E41; F44, F54; G59, G64, G69; H76, H78. Re-counted: 12. ✔ consistent with point 2.
5. **Audit scope is therefore 38 items.** The 48 ❌ items are out of this unit's scope (they are new capability owned by B27–B33), and §K is out of the library's scope entirely.
6. **The document's own method statement (verbatim):** "Усе нижче встановлено пошуком по вихідному коду … Нічого не запускалось і не тестувалось." The markers were set by name search in November 2026 and were not re-verified against the MCP layer; this audit re-verifies each one against the code and the tool declarations on the branch.

### S2. `ALGORITHMS_ROADMAP.md`, section "Neoantigen mRNA vaccine pipeline" + "MCP exposure of the pipeline"; `ALGORITHMS_CHECKLIST_V2.md` line 439

**Paths:** `ALGORITHMS_ROADMAP.md` lines 124–260; `ALGORITHMS_CHECKLIST_V2.md` line 439
**Opened:** 2026-12-23 **Authority rank:** project document (the unit's definition and the ownership map)

**Key Extracted Points:**

1. **Unit definition (checklist row 439, verbatim):** "Audit unit: every item of the gap document marked present or partial has an MCP tool or a recorded reason".
2. **Roadmap definition (verbatim):** "**MCP-GAP-001.** An audit and fill-in: for every item of the gap document marked present or partial, a tool exists or the reason is recorded. Found so far by name search only (to be confirmed at Stage A): no tool for the RNA partition function and base-pair probabilities, for the SAM parser, or for `ReportGenerator`."
3. **The three named candidates are therefore explicitly provisional** ("Found so far by name search only (to be confirmed at Stage A)"). This audit confirms one of the three and refutes two (see §"Verification of the three roadmap candidates").
4. **Gap-item → unit ownership map** (the roadmap's "Gap items" column), restricted to the present/partial items of S1:

   | Gap item | Marker | Unit that owns NEW capability for it | Batch |
   |---|---|---|---|
   | 4 | 🟡 | IO-BAM-001 (BAM/CRAM; the existing SAM half is not its subject) | B27 |
   | 19 | 🟡 | VARIANT-NORM-001, ONCO-ARTIFACT-BAM-001 | B28 |
   | 33, 34, 41 | 🟡 | NEO-PROTEIN-001 | B30 |
   | 44 | 🟡 | MHC-WEIGHTS-001 (the weight pack itself) | B29 |
   | 54 | 🟡 | NEO-EXPR-001 | B31 |
   | 55 | ✅ | NEO-RANK-001 (the roll-up; the parts exist) | B31 |
   | 59 | 🟡 | MRNA-SIGNAL-001 | B32 |
   | 64 | 🟡 | MRNA-CODON-STRUCT-001 | B32 |
   | 69 | 🟡 | MRNA-IVT-001 | B32 |
   | 74 | ✅ | MRNA-ASSEMBLE-001 (the round trip; `Translator` exists) | B32 |
   | 76 | 🟡 | REPORT-VACCINE-001 (the vaccine report; the generic `ReportGenerator` is not its subject) | B33 |
   | 78 | 🟡 | BENCH-NEO-001 | B33 |

5. **Every unit of B27–B33 ships its own MCP tools** (verbatim: "every unit of B27–B33 ships its own MCP tools as part of its Definition of Done … so no separate wrapper unit per algorithm exists"). Consequence (DEC-1): MCP-GAP-001 never proposes a tool for capability those units are about to add; it proposes tools only for members that exist on the branch today and that no other batch's unit covers.

### S3. `docs/mcp/MCP_STATUS.md` — the gold-standard tool definition and the per-server ledger

**Path:** `docs/mcp/MCP_STATUS.md`
**Opened:** 2026-12-23 (roll-up, per-server summary, the server section headers, line 791) **Authority rank:** project document (binding convention)

**Key Extracted Points:**

1. Per-server sections at the audited commit: Core (`SuffixTree.Mcp.Core`, 18), Sequence (35), Parsers (60), Alignment (79), Analysis (149), Annotation (152), Chromosome (69), Metagenomics (19), MolTools (59), Phylogenetics (18), Population (37). The ledger has **not** yet been updated for the Oncology (187) and Workspace (10) servers of this batch, nor for the tools other batches landed since; the audit therefore counts tool **declarations in source**, not ledger rows (DEC-2).
2. Line 791 (verbatim) is the planned row for this unit: "| Coverage audit | A tool, or a recorded reason, for every present or partial item of the gap document (name search suggests no tool for the RNA partition function, the SAM parser, `ReportGenerator`) | MCP-GAP-001 |" — again marked as a name-search guess.
3. A tool is "done" in this repository when it has: the `[McpServerTool(Name/Title/ReadOnly)]` + `[Description]` binding, a structured record result, input validation, delegation with no logic of its own, a Schema+Binding test, and `docs/mcp/tools/<server>/<tool>.md` + `<tool>.mcp.json`.

### S4. The MCP tool declarations on the branch (primary evidence of the audit)

**How enumerated:** `grep -rhoP '\[McpServerTool\(\s*Name\s*=\s*"\K[a-z0-9_]+' src/Seqeron/Mcp/` over the twelve projects in `src/Seqeron/Mcp/`, 2026-12-23. **Authority rank:** primary (the code under audit).

**Result — 907 tool declarations in 12 projects:**

| Project | Declarations |
|---|---|
| `Seqeron.Mcp.Oncology` | 187 |
| `Seqeron.Mcp.Annotation` | 152 |
| `Seqeron.Mcp.Analysis` | 149 |
| `Seqeron.Mcp.Alignment` | 89 |
| `Seqeron.Mcp.MolTools` | 81 |
| `Seqeron.Mcp.Chromosome` | 70 |
| `Seqeron.Mcp.Parsers` | 60 |
| `Seqeron.Mcp.Population` | 37 |
| `Seqeron.Mcp.Sequence` | 35 |
| `Seqeron.Mcp.Metagenomics` | 19 |
| `Seqeron.Mcp.Phylogenetics` | 18 |
| `Seqeron.Mcp.Workspace` (shared helper library, tools registered by the servers that opt in) | 10 |

The full name list is reproducible with the command above; the classification table of this document names the specific tools per item.

### S5. The C# members behind the audited items (primary evidence)

**Opened 2026-12-23** (read, not merely grepped): `src/Seqeron/Algorithms/Seqeron.Genomics.IO/SequenceIO.Sam.cs`; `.../Seqeron.Genomics.Analysis/RnaSecondaryStructure.PartitionFunction.cs`; `.../Seqeron.Genomics.Annotation/StructuralVariantAnalyzer.cs` and `StructuralVariantAnalyzer.SplitReads.cs`; `.../Seqeron.Genomics.MolTools/CodonOptimizer.cs` (GC region, lines 895–1060); `.../Seqeron.Genomics.Reports/ReportGenerator.cs`; `.../Seqeron.Genomics.Core/LimitationPolicy.cs`; `.../Seqeron.Genomics.IO/GffParser.cs` (utility region) and `BedParser.cs` (`ExtractSequence`); `.../Seqeron.Genomics.Annotation/TranscriptomeAnalyzer*.cs` (member list); `.../Seqeron.Genomics.Annotation/VariantAnnotator.cs` (`AminoAcidChange`, `HGVSP=` emission). **Authority rank:** primary (the code under audit).

### S6. SAM/BAM format specification (SAMv1)

**URL:** https://samtools.github.io/hts-specs/SAMv1.pdf
**Retrieved by:** `curl` (542 491 bytes), 2026-12-23 **Authority rank:** 2 (official format specification)

Used to verify that the existing `sam_parse` / `sam_write` tools expose the real SAM contract: the eleven mandatory fields (QNAME, FLAG, RNAME, POS, MAPQ, CIGAR, RNEXT, PNEXT, TLEN, SEQ, QUAL), the `TAG:TYPE:VALUE` optional-field form, the `@HD/@SQ/@RG/@PG/@CO` header records and the `@SQ SN/LN` reference dictionary, and the 12 FLAG bits 0x1…0x800. The parser's public surface (`SamRecord`, `SamTag`, `SamHeaderLine`, `SamHeader`, `ParseSam`, `ReadSam`, `FormatSamLine`, `WriteSam`, `ToSam`, and the twelve `IsPaired`/…/`IsSupplementary` flag predicates) matches that contract one for one. BAM/BGZF is a separate item (gap 5, ❌, B27).

### S7. BED format specification (BEDv1)

**URL:** https://samtools.github.io/hts-specs/BEDv1.pdf
**Retrieved by:** `curl` (436 547 bytes), text extracted with `pdftotext`, 2026-12-23 **Authority rank:** 2 (official format specification)

**Key Extracted Points (verbatim):**

1. "**0-based, half-open coordinate system:** A coordinate system where the first base starts at" position 0; "fields are all described in the 0-based, half-open coordinate system."
2. "**chromStart**: Start position of the feature on the chromosome. chromStart must be an" integer ≥ 0. "**chromEnd**: End position … must be an integer greater than or equal to the value of chromStart and less than or equal to the total number of bases in the chromosome … If chromEnd is equal to chromStart, this indicates a feature between chromStart and the preceding base, such as an insertion."
3. Consequence for `bed_extract_sequence`: a zero-length interval yields the empty sequence, and `[chromStart, chromEnd)` is half-open.

### S8. GFF3 specification (Sequence Ontology, `Specifications/gff3.md`)

**URL:** https://raw.githubusercontent.com/The-Sequence-Ontology/Specifications/master/gff3.md
**Retrieved by:** `curl` (60 468 bytes), 2026-12-23 **Authority rank:** 2 (official format specification)

**Key Extracted Points (verbatim):**

1. "The start and end coordinates of the feature are given in positive **1-based integer coordinates**, relative to the landmark given in column one. Start is always less than or equal to end."
2. "For features that cross the origin of a circular feature (e.g. most bacterial genomes, plasmids, and some viral genomes), the requirement for start to be less than or equal to end is satisfied by making **end = the position of the end + the length of the landmark feature**."
3. "Column 7: strand … **+** for positive strand (relative to the landmark), **-** for minus strand, and **.** for features that are not stranded. In addition, **?** can be used for features whose strandedness is relevant, but unknown."
4. Change log: "Explicit requirement that the value of start and end be one-based positive integers."
5. Consequence for `gff_extract_sequence`: 1-based closed `[start, end]` maps to the 0-based half-open `[start-1, end)`; the `circular` overload implements point 2; `.` and `?` are not minus and are therefore not reverse-complemented.

### S9. `bedtools getfasta` documentation (reference implementation, with published worked examples)

**URL:** https://raw.githubusercontent.com/arq5x/bedtools2/master/docs/content/tools/getfasta.rst
**Retrieved by:** `curl`, 2026-12-23 **Authority rank:** 3 (reference implementation documentation; both C# members name it as their reference)

**Key Extracted Points (verbatim):**

1. "**-s** Force strandedness. If the feature occupies the antisense strand, the sequence will be reverse complemented. *Default: strand information is ignored*."
2. **Published worked example A (default behaviour).** Reference `>chr1 AAAAAAAACCCCCCCCCCCCCGCTACTGGGGGGGGGGGGGGGGGG`; BED line `chr1 5 10`; output `>chr1:5-10` / `AAACC`.
3. **Published worked example B (`-s`).** Same reference; BED lines `chr1 20 25 forward 1 +` and `chr1 20 25 reverse 1 -`; output `>forward` / `CGCTA` and `>reverse` / `TAGCG`.
4. "**-fullHeader** Use full fasta header. By default, only the word before the first space or tab is used." (Header handling is the caller's; the C# members return the sequence string only.)

### S10. DnaChisel `EnforceGCContent` — the reference implementation of `CodonOptimizer.EvaluateGcContent`

**URLs:** https://raw.githubusercontent.com/Edinburgh-Genome-Foundry/DnaChisel/master/dnachisel/builtin_specifications/EnforceGCContent.py (193 lines) ; https://raw.githubusercontent.com/Edinburgh-Genome-Foundry/DnaChisel/master/dnachisel/biotools/gc_content.py (38 lines)
**Retrieved by:** `curl`, read in full, 2026-12-23 **Authority rank:** 3 (reference implementation; the C# XML doc cites DNA Chisel 3.2.16, these two files by name)

**Key Extracted Points (verbatim):**

1. **Class attributes:** `best_possible_score = 0`; `locations_span = 50  # The resolution will use locations size`.
2. **`evaluate` (verbatim):** "Return the sum of breaches extent for all windowed breaches."
   ```
   gc = gc_content(sequence, window_size=self.window)
   breaches = np.atleast_1d(np.maximum(0, self.mini - gc) + np.maximum(0, gc - self.maxi))
   score = -breaches.sum()
   breaches_starts = wstart + (breaches > 0).nonzero()[0]
   ```
   → the score is the **negated** sum of the per-window out-of-bound deviations and is **0** when nothing breaches (`best_possible_score = 0`).
3. **Breach-location grouping (verbatim):** with no breach `breaches_locations = []`; with exactly one and a window, `[[start, start + self.window]]`; with one and no window, `[[wstart, wend]]`; with several, `segments = [(bs, bs + self.window) for bs in breaches_starts]` grouped by `group_nearby_segments(segments, max_start_spread=max(1, self.locations_span))` and reported as `(group[0][0], group[-1][-1])`.
4. **`gc_content` (verbatim):** `arr_GCs = (arr == 71) | (arr == 67)  # 67=C, 71=G`; global = `1.0 * arr_GCs.sum() / len(sequence)`; windowed uses a cumulative sum, `a = cs[window_size-1:]`, `b = hstack([[0], cs[:-window_size]])`, `1.0 * (a-b) / window_size`. Docstring: "An ATGC DNA sequence (**upper case!**)" and "The i-th value indicates the GC content in the window `[i, i+window_size]`".
5. **Off-by-one in the docstring (corner case).** The docstring says the windowed form "returns a list of `len(sequence)-window_size` values"; the code returns `len(cs) - (window_size-1) = len(sequence) - window_size + 1` values. The **code** is authoritative: there are `len − w + 1` sliding windows, and the C# member agrees (`for (int start = 0; start + w <= sequence.Length; start++)`).
6. **Upper case only.** Because `gc_content` tests the byte values 71 and 67, DnaChisel counts only upper-case G and C; lower case and RNA `U` count as neither. The C# member deliberately extends this ("G and C are counted by the canonical counting primitive, so lower case and RNA (U) input is handled"), which is a **documented divergence** (L-3): tests assert DnaChisel's numbers on upper-case DNA and assert the documented extension separately.

### S11. BreakDancer distribution README (reference implementation documentation for `DetectSVs` / `ClassifySV`)

**URL:** https://raw.githubusercontent.com/genome/breakdancer/master/README
**Retrieved by:** `curl` (12 961 bytes), read, 2026-12-23 **Authority rank:** 3 (reference implementation documentation; primary paper Chen K. et al. 2009, *Nature Methods* 6:677–681, DOI:10.1038/nmeth.1363 — **not opened by this unit**, see "Sources tried and not used")

**Key Extracted Points (verbatim):**

1. **Option defaults:** `-s INT  minimum length of a region [7]`; `-c INT  cutoff in unit of standard deviation [3]`; `-q INT  minimum alternative mapping quality [35]`; `-r INT  minimum number of read pairs required to establish a connection [2]`; `-y INT  output score filter [40]`.
2. **Separation thresholds:** "upper: mean + std * threshold specified by user option -c"; "The -c option by default equals to 3. Therefore, the upper and the lower separation threshold would be: mean + 3 std and mean - 3 std respectively."
3. **SV type vocabulary (column 7):** "DEL (deletions), INS (insertion), INV (inversion), ITX (intra-chromosomal translocation), CTX (inter-chromosomal translocation), and Unknown."
4. **Score:** "the output has a cutoff of the PhredQ score, which by default is 40"; "Column 9 is the confidence score associated with the prediction."
5. **Mapping quality is the caller's filter:** "The -q specifies the MAQ mapping quality threshold and can be used to skip reads that are not confidently mapped." (The C# member takes no mapping quality, so the caller filters — consistent.)
6. **Published worked output lines** (format evidence, not recomputable here): `1 10000 10+0- 2 20000 7+10- CTX -296 99 10 tB|10 1.00 BreakDancerMax-0.0.1 t1` — "an inter-chromosomal translocation … with 10 supporting read pairs … and a confidence score of 99"; `1 59257 5+1- 1 60164 0+5- DEL 862 99 5 nA|2:tB|1 0.56 …`; `1 62767 10+0- 1 63126 0+10- INS -13 36 10 NA|10 1.00 …`.
7. **Multi-library scores:** "The -f option uses the Fisher's methods to summarize scores from multiple libraries. It is recommended when there are many libraries."
8. **Score-filter discrepancy (recorded, not resolved by this unit).** The README states `-y` default **40**; the C# `DetectSVs` XML doc documents "-y, default 30". This unit does **not** change either: the MCP tool exposes `minScore` explicitly, its `[Description]` states the value in force, and the binding test pins the exposed default to whatever the member's `DefaultMinScore` is **and** asserts the README's vocabulary and threshold rules, which are the parts a source decides (L-4, open question Q-3).

### S12. CNVkit `cnvlib/call.py` — the reference implementation of the log2 → copy-number step of `DetectCNV`

**URL:** https://raw.githubusercontent.com/etal/cnvkit/master/cnvlib/call.py
**Retrieved by:** `curl` (25 794 bytes), the function bodies read, 2026-12-23 **Authority rank:** 3 (reference implementation; primary paper Talevich E. et al. 2016, *PLoS Comput Biol* 12(4):e1004873, DOI:10.1371/journal.pcbi.1004873)

**Key Extracted Points (verbatim):**

1. `def _log2_ratio_to_absolute_pure(log2_ratio: float, ref_copies: float) -> float:` — docstring "Transform a log2 ratio to absolute linear scale (for a pure sample). … `.. math :: n = r*2^v`"; body `ncopies = ref_copies * 2**log2_ratio`.
2. `absolute_threshold` replaces a NaN log2 with the neutral reference copy number: "log2=nan found; replacing with neutral copy number %s".
3. `absolute_threshold` rounds up above the last threshold: `cnum = int(np.ceil(_log2_ratio_to_absolute_pure(row.log2, ref_copies)))`.
4. Consequence: for a diploid anchor (`ref_copies = 2`), copy number = `round(2 · 2^log2)`; a window with zero depth has `log2(0) = −∞` and is a no-call, not a finite call.

### S13. RFC 4180 — Common Format and MIME Type for CSV Files

**URL:** https://www.rfc-editor.org/rfc/rfc4180.txt
**Retrieved by:** `curl` (12 931 bytes), 2026-12-23 **Authority rank:** 1 (IETF specification)

**Key Extracted Points (verbatim):**

1. Rule 4: "fields, separated by commas. Each line should contain the same number of fields throughout the file. Spaces are considered part of a field and should not be ignored. The last field in the record must not be followed by a comma."
2. Rule 6: "Fields containing line breaks (CRLF), double quotes, and commas should be enclosed in double-quotes."
3. Rule 7: "If double-quotes are used to enclose fields, then a double-quote appearing inside a field must be escaped by preceding it with another double quote. For example: `"aaa","b""bb","ccc"`".

### S14. RFC 8259 — The JavaScript Object Notation (JSON) Data Interchange Format

**URL:** https://www.rfc-editor.org/rfc/rfc8259.txt
**Retrieved by:** `curl` (28 360 bytes), 2026-12-23 **Authority rank:** 1 (IETF specification)

Used for the `Json` output format of `report_build`: the rendered text must parse as a JSON value, with the escaping that `System.Text.Json`'s `Utf8JsonWriter` guarantees. The `generatedAt` field is written with the round-trip format specifier `"o"` and the invariant culture (read in `ReportGenerator.GenerateJson`), i.e. an ISO-8601 instant.

### S15. Model Context Protocol specification — Tools

**URL:** https://modelcontextprotocol.io/specification/2026-07-28/server/tools.md (retained from the U1 phase of MCP-WORKSPACE-001, same session, same day)
**Opened:** 2026-12-23 **Authority rank:** 1 (standard)

Used for the tool contract these bindings must satisfy: a tool has a `name`, a `description`, an `inputSchema`, optional annotations (`readOnlyHint`), and returns content; errors are reported in the result, not as protocol errors. The repository realises this through the attributes of S3 item 3.

### S16. Repository evidence chains for the algorithms behind the proposed bindings

**Paths (opened 2026-12-23):** `docs/Evidence/SV-DETECT-001-Evidence.md`, `docs/Evidence/SV-CNV-001-Evidence.md`, `docs/Evidence/SV-BREAKPOINT-001-Evidence.md`.
**Authority rank:** project document that records rank-1 sources opened by an earlier unit (2026-06-13/15), including the PMC mirrors of Yoon et al. 2009 and the BreakDancer protocol, and DELLY/SVXplorer for the orientation → SV-type rules. Those PMC mirrors are **blocked for this session** (campaign network note), so the rank-1 points are cited **through** these files and are labelled as such wherever this unit relies on them; every value this unit asserts in a test is additionally derivable from a source it opened itself (S11, S12, S10) or is a hand computation written out below.

**Points carried (with the source each file names):**

1. **Orientation → SV type** (SV-DETECT-001 §DELLY/SVXplorer): FR with span above the upper bound ⇒ deletion; FR with span below the lower bound ⇒ insertion; FF/RR ⇒ inversion; RF (everted) ⇒ tandem duplication; different chromosomes ⇒ translocation; FR within the bounds ⇒ concordant.
2. **Bounds** (also S11 item 2, re-opened here): mean 400, sd 50, c = 3 ⇒ `[250, 550]`.
3. **Read depth ∝ copy number** and 100-bp windowed counting (SV-CNV-001 §Yoon 2009, verbatim quotes of "a linear relationship between coverage and copy number" and "RD was measured by counting the number of mapped reads in 100-bp windows").
4. **Split-read breakpoint clustering** (SV-BREAKPOINT-001 §ClipCrop/SoftSearch): clipped junctions "clustered within 5-base differences" (ClipCrop ⇒ tolerance 5); a breakpoint is reported when it has "at least x soft-clipped reads beginning at position y" (SoftSearch ⇒ minimum support, default 2); left- and right-clipped reads are never combined.

### S17. `docs/Validation/review-2026-09/QUEUE.md`, `README.md` and `docs/Validation/LIMITATIONS.md`

**Opened:** 2026-12-23 **Authority rank:** project document (campaign rules, ownership, wave state)

1. QUEUE.md "State (2026-12-23)" records which batches are running: wave 1 B34/B27/B29/B32, wave 2a B30/B31; **B28 is not launched**; B33 and the finishers are wave 3. Consequence (DEC-1): the items whose new capability B28 and B33 own (4 partial-BAM half, 19, 76 vaccine report, 78) have nothing on the branch to duplicate, and the audit judges only what exists.
2. `README.md` ownership rules: a file of a **finished** batch (B01–B26) takes additive changes with `(B34 for <TARGET>)` in the commit message; a **running** batch is asked through its report and QUEUE.md, never by editing its file.
3. `LIMITATIONS.md` + `LimitationPolicy`/`LimitationCatalog`: the catalogue is the machine-readable register of "what the algorithm cannot do"; `LimitationPolicy.CurrentMode` decides whether a guarded branch throws `SeqeronLimitationException` or returns the best-effort value. Gap item 77 is exactly this register. Read in the code (`LimitationPolicy.cs`): `LimitationInfo(Id, Category, MinimumMode, Branch, Summary, RelatedTo, Workaround, ReportPath)`; `LimitationCategory ∈ {Irreducible, DataBlocked, Scope}` "mirroring the sections of `docs/Validation/LIMITATIONS.md`"; `LimitationMode` is declared in the order **`Strict`(0), `Moderate`(1), `Permissive`(2)** with `Moderate` as "The default", and `IsAllowed(id)` is `CurrentMode >= Get(id).MinimumMode` — so the ordinal order of the enum *is* the permissiveness order, which is what makes the comparison meaningful and what `limitation_describe` must report. `Get` of an unknown id throws `KeyNotFoundException` whose message lists the known ids.

## Sources tried and not used

- **Chen K. et al. 2009, *Nature Methods* 6:677–681 (BreakDancer, DOI:10.1038/nmeth.1363).** `https://www.nature.com/articles/nmeth.1363.pdf` → HTTP 303 to an HTML landing page (publisher wall). PMC is blocked for this campaign. **Unreachable; not cited as opened.** The distribution README (S11) stands in at rank 3, and SV-DETECT-001 (S16) records the rank-1 points opened in June 2026.
- **Yoon S. et al. 2009, *Genome Research* 19(9):1586–1592 (DOI:10.1101/gr.092981.109).** `https://genome.cshlp.org/content/19/9/1586.full` → HTTP 301 to an authentication wall; `pmc.ncbi.nlm.nih.gov` blocked. **Unreachable;** cited through S16 only.
- **BreakDancer C++ source** (`lib/breakdancer/*.cpp`, for the Poisson score). `raw.githubusercontent.com/genome/breakdancer/master/lib/breakdancer/SvEntry.cpp` → 404 (path differs by release); `api.github.com/.../git/trees/master?recursive=1` → 403 (unauthenticated); `gh api` → the repository is not enabled for this session. **Unreachable;** no test of this unit asserts the Poisson score value — the binding tests assert the vocabulary, the thresholds and the support rule (S11), and monotonicity of the score (an invariant), not a number from the unopened source.
- **McCaskill J.S. 1990, *Biopolymers* 29:1105–1119 (DOI:10.1002/bip.360290621).** Not fetched: after verification the RNA partition function **already has** an MCP tool (see below), so this unit proposes no tool with McCaskill content and asserts no value from it. The existing tool's own evidence is `docs/Evidence/RNA-STRUCT-001-Evidence.md` / `SEQ-SECSTRUCT-001-Evidence.md`.
- en.wikipedia.org, ncbi.nlm.nih.gov, europepmc, rosalind.info: blocked for this campaign (PREAMBLE); not used.

---

## Verification of the three roadmap candidates (S2 item 2)

The roadmap's three "found by name search only" candidates were each checked against the branch. **Two of the three are refuted.**

| Candidate | Verdict | What was opened |
|---|---|---|
| **RNA partition function and base-pair probabilities** | **ALREADY EXPOSED.** `Seqeron.Mcp.Analysis` declares `rna_partition_function` (line 3754 of `Tools/AnalysisTools.*.cs`, `Title = "RNA — Partition Function (McCaskill)"`) delegating to `RnaSecondaryStructure.CalculatePartitionFunction(rnaSequence, minLoopSize, temperature)`, whose result record carries `PartitionFunction`, `BasePairProbabilities` ("McCaskill's outside recursion; ViennaRNA `bpp()`"), `LogPartitionFunction`, `EnsembleFreeEnergy` and the unpaired probabilities. Also exposed: `rna_structure_probability` (`CalculateStructureProbability`), `rna_region_accessibility` (`CalculateRegionUnpairedProbability` + `CalculateRegionOpeningEnergy`) and `rna_windowed_accessibility` (`CalculateWindowedPartition`, RNAplfold). | `RnaSecondaryStructure.PartitionFunction.cs` and the four tool declarations with their delegation lines |
| **SAM parser** | **ALREADY EXPOSED.** `Seqeron.Mcp.Parsers` declares `sam_parse` (`ParsersTools.Files.cs:61`, delegating to `SequenceIO.ReadSam`, returning header lines, the `@SQ` reference dictionary and records with all eleven mandatory fields and the `TAG:TYPE:VALUE` optional fields) and `sam_write` (`:89`). Landed by B20 in commit `082d64da4` ("B20 audit R2-WP2: MCP tools for SAM/PHYLIP/Clustal …"), i.e. after the gap document and the roadmap note were written. | `SequenceIO.Sam.cs`, `ParsersTools.Files.cs`, SAMv1.pdf (S6), `git log` of the tool file |
| **`ReportGenerator`** | **CONFIRMED GAP.** No tool declaration, result record or tool file in `src/Seqeron/Mcp/**` mentions `ReportGenerator`, `CreateBuilder`, `Generate`, `SaveToFile`, `CreateSequenceAnalysisReport` or `CreateComparisonReport`; `docs/mcp/tools/**` has no `report_*` page. | `ReportGenerator.cs` (read in full), the 907-name tool list, `docs/mcp/tools/` |

**Why the roadmap was out of date:** it was written on 2026-11-10 from a name search, before B16/B20 finished their audit rounds and before this batch landed the Oncology and Workspace servers. The audit below therefore re-derives every verdict from the branch, not from the roadmap (DEC-2).

---

## The item classification table (the deliverable of the audit)

**Legend.** **EXPOSED** — the item's existing capability is reachable from at least one MCP tool on the branch (the tools are named; the list is the ones that matter for the item, not every related tool). **NEEDS-TOOL** — an existing public C# member backing the item has no MCP tool; the member a new tool must delegate to is named. **NOT-EXPOSABLE** — with the recorded reason.

**Counts: 38 items audited — 32 EXPOSED, 5 NEEDS-TOOL, 1 NOT-EXPOSABLE.**

### A. Inputs and formats

| # | Marker | Item | Backing C# member(s) | Verdict | Tool(s) / member a tool must delegate to |
|---|---|---|---|---|---|
| 1 | ✅ | FASTQ parser, quality statistics (Q20/Q30) | `FastqParser.ParseFastq/CalculateStatistics`, `QualityScoreAnalyzer.*` | EXPOSED | `fastq_parse`, `fastq_statistics` (result record carries `Q20Percentage`, `Q30Percentage`), `fastq_position_quality`, `fastq_detect_encoding`, `fastq_encode_quality`, `fastq_combine_overlap`, `fastq_filter`, `fastq_phred_to_error`, `fastq_error_to_phred` — Parsers |
| 2 | ✅ | Quality trimming | `QualityScoreAnalyzer.QualityTrim/SlidingWindowTrim`, `FastqParser.TrimByQuality` | EXPOSED | `fastq_trim_quality` (Trimmomatic LEADING+TRAILING) — Parsers; `quality_trim_reads` (cutadapt/BWA running sum, auto-detects the offset with `QualityScoreAnalyzer.DetectEncoding`) — Alignment |
| 4 | 🟡 | SAM (simplified parser, alignment records only) | `SequenceIO.ParseSam/ReadSam/FormatSamLine/WriteSam/ToSam` + the 12 FLAG predicates | EXPOSED | `sam_parse`, `sam_write` — Parsers. (BAM/CRAM/BGZF is gap 5, ❌, owned by IO-BAM-001/B27; `bgzf_compress` and `tabix_index`/`tabix_query` already exist.) |
| 6 | ✅ | VCF read and write | `VcfParser.*`, `VariantCaller.ToVcfLines` | EXPOSED | `vcf_parse`, `vcf_write`, `vcf_validate`, `vcf_statistics`, `vcf_filter`, `vcf_query_region`, `vcf_classify`, `vcf_is_snp/_is_indel/_is_het/…` — Parsers; `variants_to_vcf` (delegates to `VariantCaller.ToVcfLines`), `format_vcf_info`, `parse_vcf_variant` — Annotation |
| 7 | ✅ | FASTA, GFF/GTF, GenBank, BED | `FastaParser`, `GffParser`, `GenBankParser`, `BedParser`, `EmblParser` | EXPOSED | `fasta_parse/_write/_format`, `gff_parse/_filter/_convert/_document/_statistics`, `genbank_parse/_features/_statistics/_extract_sequence/_parse_location`, `bed_parse/_filter/_merge/_intersect`, `embl_parse/_features/_statistics` — Parsers; `parse_gff3`, `to_gff3` — Annotation |

### B. Alignment and quantification

| # | Marker | Item | Backing C# member(s) | Verdict | Tool(s) |
|---|---|---|---|---|---|
| 13 | ✅ | TPM/FPKM from counts, normalisation, differential expression | `TranscriptomeAnalyzer.CalculateTPM/CalculateFPKM/CalculateEffectiveLength/QuantileNormalize/Log2Transform/FindDifferentiallyExpressed…` | EXPOSED | `calculate_tpm` — one call returns **both** TPM and FPKM per gene and takes the effective-length correction (`EffectiveLength(gene)` → `CalculateTPM(input, totalMappedReads)`, result `GeneExpressionDto(GeneId, RawCount, TPM, FPKM, Length)`); `quantile_normalize`, `log2_transform`, `differential_expression`, `perform_pca`, `pearson_correlation`, `cluster_genes_by_expression`, `build_coexpression_network`, `over_representation_analysis`, `enrichment_score`, `rnaseq_quality_metrics` — Annotation |
| 14 | ✅ | Pairwise alignment, MSA | `SequenceAligner.*` | EXPOSED | the 89 tools of `Seqeron.Mcp.Alignment` (global/local/semi-global, MSA, consensus, identity, distances) |

### C. Variant calling

| # | Marker | Item | Backing C# member(s) | Verdict | Tool(s) / member a tool must delegate to |
|---|---|---|---|---|---|
| 16 | ✅ | Somatic SNVs from counts (Mutect2-like score) | `OncologyAnalyzer.CallSomaticMutations`, `…Mutect2`, `SomaticScore` | EXPOSED | `call_somatic_mutations`, `call_somatic_mutations_mutect2`, `somatic_score`, `mutect2_tumor_log10_odds`, `mutect2_normal_log10_odds` — Oncology |
| 19 | 🟡 | Germline filter, panel of normals, artifacts (FFPE, oxoG, strand bias) — on counts, not BAM | `OncologyAnalyzer.FilterGermlineVariants/ClassifyArtifact/DetectOxoGArtifacts/StrandBias/StrandOddsRatio/LearnReadOrientationModel/…` | EXPOSED | `filter_germline_variants`, `classify_artifact`, `detect_oxog_artifacts`, `estimate_oxidative_damage`, `giv_score`, `strand_bias`, `strand_odds_ratio`, `passes_both_strands_filter`, `learn_read_orientation_model`, `read_orientation_artifact_probability` — Oncology. The BAM-based half and the panel of normals are **new capability** owned by ONCO-ARTIFACT-BAM-001 / VARIANT-NORM-001 (B28, not launched) — not duplicated here. |
| 21 | ✅ | Copy number, purity, ploidy, WGD | `OncologyAnalyzer` (ASCAT / Battenberg / CNAqc ports) | EXPOSED | `fit_purity_ploidy`, `evaluate_purity_ploidy`, `estimate_purity`, `estimate_purity_from_vaf`, `estimate_tumor_ploidy`, `call_copy_number`, `classify_copy_numbers`, `log2_ratio_to_copy_number`, `segment_allele_specific(_aspcf/_as_multipcf)`, `build_battenberg_segments`, `call_battenberg_subclones`, `detect_whole_genome_doubling`, `ascat_genome_metrics` — Oncology |
| 22 | ✅ | Clonality, CCF, tumour phylogeny, heterogeneity | `OncologyAnalyzer.ClassifyClonality/EstimateCcf/…` (LICHeE) | EXPOSED | `classify_clonality`, `estimate_ccf`, `cluster_ccf_values`, `summarize_ccf_cluster`, `derive_mutation_multiplicity`, `infer_subclones`, `reconstruct_phylogeny(_from_cluster_summaries)`, `identify_trunk_mutations`, `identify_branch_mutations`, `analyze_heterogeneity`, `calculate_ith(_maftools)`, `clone_shannon_diversity`, `fit_binomial_mixture` — Oncology |
| 23 | ✅ | Gene fusions from candidates, frame, known-fusion database | `OncologyAnalyzer.DetectFusions/IsInFrame/MatchKnownFusions` | EXPOSED | `detect_fusions`, `fusion_is_in_frame`, `match_known_fusions`, `fusion_annotation`, `fusion_total_support`, `predict_fusion_protein`, `analyze_fusion_breakpoint` — Oncology |
| **25** | ✅ | **Structural variants from supplied evidence (discordant / split reads)** | `StructuralVariantAnalyzer.DetectSVs`, `ClassifySV`, `DetectCNV`, `FindBreakpoints`, `RefineBreakpoint` | **NEEDS-TOOL** | The pipeline steps are exposed (`find_discordant_pairs`, `cluster_discordant_pairs`, `find_split_reads`, `cluster_split_reads`, `find_split_read_breakpoints`, `assemble_breakpoint_sequence`, `find_microhomology`, `genotype_sv`, `filter_svs`, `merge_overlapping_svs`, `annotate_svs`, `identify_cnvs`, `segment_copy_number` — Annotation), but the **five canonical entry points have no tool**: `StructuralVariantAnalyzer.DetectSVs` (BreakDancerMax, "This is the canonical SV-detection entry point"), `ClassifySV`, `DetectCNV` ("This is the canonical CNV entry point"), `FindBreakpoints`, `RefineBreakpoint`. → tools **`detect_svs`, `classify_sv`, `detect_cnv`, `find_breakpoints`, `refine_breakpoint`** |
| 26 | ✅ | TMB, MSI, mutational signatures | `OncologyAnalyzer` | EXPOSED | `calculate_tmb(_from_variants/_from_somatic_calls)`, `classify_tmb(_tier)`, `detect_msi`, `msi_score`, `classify_msi_status`, `classify_bethesda_panel`, `extract_signatures`, `fit_signatures`, `build_sbs96_catalog`, `classify_sbs_context`, `match_to_reference_signatures`, `bootstrap_signature_exposures`, `signature_cosine_similarity`, `select_signature_rank` — Oncology |

### D. HLA

| # | Marker | Item | Backing C# member(s) | Verdict | Tool(s) |
|---|---|---|---|---|---|
| 29 | ✅ | HLA nomenclature parsing, allele-specific LOH from supplied numbers | `OncologyAnalyzer` (ONCO-HLA-001) | EXPOSED | `parse_hla_allele`, `parse_hla_allele_group`, `detect_hla_loh`, `estimate_hla_allele_loss`, `count_hla_unique_reads`, `find_hla_mismatch_sites` — Oncology |

### E. Annotation and mutant-protein construction

| # | Marker | Item | Backing C# member(s) | Verdict | Tool(s) / member a tool must delegate to |
|---|---|---|---|---|---|
| 32 | ✅ | Variant consequence for a transcript (VEP-like) | `VariantAnnotator.AnnotateVariant`, `ConsequenceType` | EXPOSED | `annotate_variant_on_transcripts`, `annotate_variants`, `predict_variant_effect`, `classify_variant`, `classify_mutation`, `impact_level`, `normalize_variant`, `predict_pathogenicity`, `is_within_coding_region` — Annotation |
| 33 | 🟡 | Protein-change notation (HGVS.p) | `VariantAnnotator` annotation field `AminoAcidChange`; emitted as `HGVSP=` by the VCF INFO writer | EXPOSED | `annotate_variant_on_transcripts` and `annotate_variants` return `AminoAcidChange` (`Seqeron.Mcp.Annotation/Models/Results.cs:218`); `format_vcf_info` emits `HGVSP=`. A full HGVS.p implementation is **new capability** owned by NEO-PROTEIN-001 (B30, running) — not duplicated here. |
| 34 | 🟡 | Mutant protein from a transcript for missense (windows around one substitution) | `OncologyAnalyzer.GenerateNeoantigenPeptides` | EXPOSED | `generate_neoantigen_peptides`, `is_valid_peptide_length` — Oncology. The transcript-level construction is NEO-PROTEIN-001 (B30). |
| **41** | 🟡 | **Reference transcriptome / proteome from GTF + FASTA (parsers exist; "genome → proteins" not verified)** | `GffParser.ExtractSequence(GffRecord, string[, bool circular])`, `BedParser.ExtractSequence(BedRecord, string)`, then `Translator` | **NEEDS-TOOL** | `GenBankParser.ExtractSequence` **is** exposed (`genbank_extract_sequence`), but the GFF and BED feature-extraction members are not: no tool, result record or tool page references them. Without them a model holding a genome FASTA and a GFF/BED annotation cannot obtain a feature's sequence, so the existing half of the item is unreachable. → tools **`gff_extract_sequence`, `bed_extract_sequence`**. The reference-proteome *assembly* on top of them is NEO-PROTEIN-001 (B30) — not duplicated. |

### F. Presentation prediction and neoantigen selection

| # | Marker | Item | Backing C# member(s) | Verdict | Tool(s) |
|---|---|---|---|---|---|
| 42 | ✅ | Class I peptide windows (8–14) | `OncologyAnalyzer.GenerateNeoantigenPeptides`, `IsValidPeptideLength` | EXPOSED | `generate_neoantigen_peptides`, `is_valid_peptide_length` — Oncology |
| 44 | 🟡 | MHC-I affinity (MHCflurry port; the ~80 MB weights are absent) | `MhcflurryAffinityPredictor` | EXPOSED | `mhcflurry_predict_ic50`, `mhcflurry_pseudosequence`, `predict_ic50_smm`, `predict_and_classify_smm`, `predict_binding_half_life_bimas` — Oncology. Per MCP-ONCO-001 the guarded unit ONCO-MHC-001 reaches the model as a **structured limitation error**, never as a wrong number; the weight pack is a workspace handle. The pack itself is MHC-WEIGHTS-001 (B29) — data, not a tool. |
| 46 | ✅ | IC50 classification and percent rank | `OncologyAnalyzer.ClassifyMhcBinding/ClassifyBindingRank` | EXPOSED | `classify_mhc_binding`, `classify_binding_affinity`, `classify_binding_rank` — Oncology |
| 54 | 🟡 | Mutant-allele expression in the tumour (TPM, RNA-VAF) — no link to the peptide | `TranscriptomeAnalyzer.CalculateTPM`, `OncologyAnalyzer.VariantAlleleFraction` | EXPOSED | `calculate_tpm`, `identify_expression_outliers`, `expression_z_score`, `expression_signature_score` + `variant_allele_fraction`, `adjust_vaf_for_purity`, `vaf_confidence_interval`. The **link** peptide ↔ expression is new capability owned by NEO-EXPR-001 (B31, running) — not duplicated. |
| 55 | ✅ | Peptide clonality (CCF), HLA LOH as a filter — separate functions, no roll-up | `OncologyAnalyzer.EstimateCcf/ClassifyClonality/DetectHlaLoh` | EXPOSED | `estimate_ccf`, `classify_clonality`, `detect_hla_loh`, `estimate_hla_allele_loss` — Oncology. The roll-up is NEO-RANK-001 (B31). |

### G. mRNA construct design

| # | Marker | Item | Backing C# member(s) | Verdict | Tool(s) / member a tool must delegate to |
|---|---|---|---|---|---|
| 59 | 🟡 | Signal peptide (prediction exists, insertion of ready elements missing) | `SignalPeptidePredictor`, `ProteinMotifFinder` | EXPOSED | `predict_signal_peptide`, `find_signal_peptide_cleavage_sites` — Analysis; `mrna_signal_insert` — MolTools (landed by MRNA-SIGNAL-001/B32) |
| 61 | ✅ | Reverse translation with codon optimisation, CAI | `CodonOptimizer.*` | EXPOSED | `optimize_codons`, `codon_adaptation_index`, `cai_from_organism_table`, `rscu`, `count_codons`, `codon_usage_statistics`, `build_codon_table`, `compare_codon_usage`, `effective_number_of_codons`, `codon_minmax_profile`, `find_rare_codons`, `find_rare_codon_clusters` — MolTools |
| **62** | ✅ | **GC control in windows; removal of restriction sites** | `CodonOptimizer.EvaluateGcContent(string, double mini, double maxi, int? window, int locationsSpan)`; `CodonOptimizer.RemoveRestrictionSites` | **NEEDS-TOOL** (one half) | The **removal** half is exposed (`remove_restriction_sites`, `find_restriction_sites`, `restriction_map`, `restriction_digest`) and the **enforcement** half is reachable inside `optimize_codons` (parameters `gc_target_min`, `gc_target_max`, `gc_window`). The standalone **evaluation** is not: `EvaluateGcContent` — the DNA Chisel `EnforceGCContent(mini, maxi, window).evaluate()` port that answers "does this already-written construct breach the GC bounds, and where" — has no tool, and no other tool returns breach windows or the breach score (`analyze_gc_content` and `gc_content_profile` report GC per window, not a constraint verdict). A designer cannot QC a construct they did not build with `optimize_codons`. → tool **`evaluate_gc_content`** |
| 63 | ✅ | Secondary structure: MFE (Turner 2004), pair probabilities (McCaskill) | `RnaSecondaryStructure.PredictStructure/CalculateMinimumFreeEnergy/CalculatePartitionFunction/CalculateWindowedPartition/CalculateRegionUnpairedProbability/CalculateStructureProbability` | EXPOSED (**roadmap candidate refuted**) | `rna_mfe_structure`, `minimum_free_energy`, `predict_rna_structure`, `rna_partition_function` (Z, ln Z, ensemble free energy, base-pair probabilities, unpaired probabilities), `rna_structure_probability`, `rna_region_accessibility`, `rna_windowed_accessibility` (RNAplfold), `rna_window_mfe`, `rna_structure_energy`, the per-loop energy tools, `detect_pseudoknots`, `parse_dot_bracket`, `validate_dot_bracket` — Analysis |
| 64 | 🟡 | Local structure reduction during codon optimisation (scored by MFE) | `CodonOptimizer.ReduceSecondaryStructure` | EXPOSED | `reduce_secondary_structure`; `optimize_codons` strategy `MinimizeSecondary` with `secondary_scoring` ∈ {PairCount, Turner2004Mfe} — MolTools. Joint codon+structure optimisation (LinearDesign) is MRNA-CODON-STRUCT-001 (B32). |
| 69 | 🟡 | IVT template: T7 promoter, linearisation site, no internal site | `RestrictionAnalyzer.*` + the MRNA-IVT members | EXPOSED | `mrna_ivt_template_check`, `mrna_ivt_find_promoters`, `mrna_ivt_linearization_sites`, `mrna_ivt_assess_linearization`, `mrna_ivt_termination_signals`, `mrna_ivt_three_prime_stem`, `restriction_map`, `find_all_restriction_sites`, `longest_homopolymer` — MolTools (MRNA-IVT-001/B32 landed the `mrna_ivt_*` set) |
| 70 | ✅ | miRNA sites in the UTR (and their removal) | `MiRnaAnalyzer.FindTargetSites` | EXPOSED | `find_mirna_target_sites`, `analyze_target_context`, `score_target_site_context_plus_plus`, `score_target_site_grimson`, `site_accessibility` — Annotation; `mrna_utr_screen_mirna_sites`, `mrna_utr_design_mirna_sites` — MolTools |
| 73 | ✅ | Check of the encoded protein: transmembrane, disorder | `ProteinMotifFinder`, `DisorderPredictor` | EXPOSED | `find_protein_motifs`, `find_protein_domains`, `predict_transmembrane_helices`, `predict_disorder`, `predict_iupred2_long`, `predict_anchor2`, `predict_morfs`, `predict_coiled_coils`, `classify_disorder_flavor`, `hydrophobicity_profile`, `find_protein_low_complexity_regions` — Analysis |
| 74 | ✅ | Round trip: translating the construct yields exactly the planned epitopes | `Translator.Translate/TranslateSixFrames` | EXPOSED | `translate_dna`, `translate_rna` — Sequence; `find_orfs`, `longest_orfs_per_frame` — Annotation. The construct-level round trip is MRNA-ASSEMBLE-001 (B32). |

### H. Quality, reporting, verification

| # | Marker | Item | Backing C# member(s) | Verdict | Tool(s) / member a tool must delegate to |
|---|---|---|---|---|---|
| **76** | 🟡 | **Report with the provenance of results** | `ReportGenerator.CreateBuilder` → `ReportBuilder.{WithDescription, AddMetadata, AddSection, AddSummary, AddTable, AddChart, AddSequence, AddAlignment, AddStatistics, Build}`, `ReportGenerator.Generate(Report, OutputFormat)`, `CreateSequenceAnalysisReport`, `CreateComparisonReport`, `SaveToFile` | **NEEDS-TOOL** (**roadmap candidate confirmed**) | No tool anywhere references `ReportGenerator`. → tools **`report_build`, `report_sequence_analysis`, `report_comparison`**. The *vaccine* report is REPORT-VACCINE-001 (B33, wave 3, nothing on the branch) — this unit exposes the generic renderer it will build on, which is a different thing (DEC-6). The provenance side already has `provenance_list` / `provenance_block` (MCP-WORKSPACE-001). |
| **77** | ✅ | **Limitation policy (what the algorithm cannot do)** | `LimitationCatalog.Entries`, `LimitationCatalog.Get(string)`, `LimitationInfo(Id, Category, MinimumMode, Branch, Summary, RelatedTo, Workaround, ReportPath)`, `LimitationPolicy.CurrentMode/DefaultMode/IsAllowed/IsStrict` | **NEEDS-TOOL** | The catalogue is the machine-readable register of the library's documented limitations and is the only way a model can learn, *before* calling, that a capability is guarded and under which mode — yet no tool reads it. The only MCP-side reference anywhere is `Seqeron.Mcp.Oncology/ToolErrorMessages.cs:125`, `LimitationCatalog.Get(limitationId).Summary`, which formats the message of a call that **already** failed; `LimitationPolicyBootstrap` (same server) only sets the process mode. Neither lets a model enumerate the register or ask about an id in advance. → tools **`limitation_list`, `limitation_describe`** |
| **78** | 🟡 | **Reference sets (TESLA, comparison with pVACtools) on the full pipeline** | — (no code member) | **NOT-EXPOSABLE** | Three independent reasons, each sufficient. (a) **It is not a capability**: the item is a *measurement* of the pipeline against a truth set, which the campaign realises as benchmark unit BENCH-NEO-001 (B33) under the pre-registered-threshold rule, with the measurer separate from the implementer — a tool call cannot satisfy that rule. (b) **The data may not be redistributed or committed**: the TESLA truth set is patient-derived controlled-access data, and campaign rule 5 forbids committing anything non-redistributable or patient-derived; a tool that fetched it would move patient data into a local workspace on the model's say-so. (c) **No deterministic contract**: the existing half ("вікна пептидів звірені з pVACseq") is a one-off comparison recorded in evidence files, not a function with inputs and outputs. The route for a model is `provenance_block` plus the published comparison in the unit's evidence. |

### I. After the vaccine is given

| # | Marker | Item | Backing C# member(s) | Verdict | Tool(s) |
|---|---|---|---|---|---|
| 80 | ✅ | ctDNA / MRD | `OncologyAnalyzer` (INVAR and the ctDNA set) | EXPOSED | `detect_mrd`, `is_mrd_variant_detected`, `ctdna_tumor_fraction`, `ctdna_mean_vaf`, `is_ctdna_detected`, `ctdna_detection_probability`, `track_variants_over_time`, `estimate_invar_signal(_with_size)`, `call_invar_samples`-side tools (`score_invar_control`, `calibrate_invar_detection_threshold`, `integrated_mutant_allele_fraction`, `expected_mutant_molecules`, `suppress_outlier_loci`, `is_invar_contamination_risk`), `build_fragment_size_profile`, `call_cfdna_variant_origin`, `filter_chip`, `identify_chip_variants` — Oncology |
| 81 | ✅ | Immune infiltration (deconvolution; ABIS matrix, not CIBERSORT LM22) | `ImmuneAnalyzer` | EXPOSED | `deconvolute_immune_cells`, `deconvolute_immune_cells_nusvr`, `estimate_immune_infiltration`, `bundled_abis_signature_matrix`, `estimate_tumor_purity_from_estimate_score` — Oncology (guarded unit ONCO-IMMUNE-001 reaches the model as a structured limitation error) |

---

## Documented Corner Cases and Failure Modes

### From the BED and GFF3 specifications (S7, S8)
1. **Coordinate base differs between the two formats.** BED is 0-based half-open; GFF3 is 1-based closed. The same genomic interval therefore has different numbers in the two inputs; a tool that silently used one base for the other would be off by one at the start.
2. **Zero-length BED interval** (`chromEnd == chromStart`): "a feature between chromStart and the preceding base, such as an insertion" ⇒ the extracted sequence is empty, not one base.
3. **GFF3 feature crossing the origin of a circular landmark**: `end = end + landmark length`, so `end > len(reference)` is legal and means a wrap; without the circular flag it is an over-run to be clipped.
4. **Strand `.` and `?`** are not minus: they must not trigger reverse complementation.
5. **Interval entirely or partly outside the reference**: the C# members clip to the reference and return `""` for an empty reference; `start >= end` after clipping gives `""`.

### From bedtools getfasta (S9)
6. **Case and IUPAC are preserved** through the reverse complement (soft-masked lower case stays lower case; `N` and other IUPAC codes pass through their complement) — so a soft-masked repeat stays identifiable after extraction.

### From DnaChisel (S10)
7. **Window longer than the sequence** ⇒ no windows are evaluated ⇒ score 0 and no breach, *not* a global evaluation and not an error.
8. **Number of windows is `len − w + 1`**, not `len − w` (the docstring is wrong, the code is right).
9. **Only upper-case `G`/`C` are counted by the reference**; the C# member extends this to lower case and `U` (divergence L-3).
10. **Empty sequence**: global GC is `0/0` in DnaChisel (a NumPy warning / NaN); the C# member short-circuits to "no breach". Recorded as a divergence, asserted as the C# contract and flagged (L-3).
11. **Breach grouping is by `max_start_spread = max(1, locations_span)` = 50 by default**, so two breach windows 60 nt apart are two locations and two 10 nt apart are one.

### From BreakDancer (S11) and the chains in S16
12. **Clusters below the minimum support (default 2) are not reported.**
13. **Insertion size is reported negative** in BreakDancer's own output (`INS -13` for a 13 bp insertion), i.e. the sign of column 8 is not the SV length for insertions.
14. **Size is meaningless for inter-chromosomal translocations** ("It is meaningless for inter-chromosomal translocations").
15. **The score is capped**: the published examples show 99 as the top value.
16. **Mapping quality is not an input**: the caller filters reads (`-q 35`), so a tool must say so rather than appear to do the filtering.
17. **An insertion larger than the fragment insert size has no span signature at all** (SV-DETECT-001 §Medvedev 2009) — the absence of a call is not evidence of absence.
18. **RF is discordant, not concordant**, for a short-insert FR library, and is the tandem-duplication signature (S16 item 1); treating it as a proper pair is the classic error.

### From CNVkit and Yoon (S12, S16)
19. **A zero-depth window has `log2(0) = −∞`** and is a no-call, not copy number 0.
20. **A trailing partial window is dropped**, so the number of reported windows is `floor(len / w)`.
21. **Copy number is clamped to be non-negative.**

### From RFC 4180 (S13)
22. **A field containing a comma, a double quote or a line break must be quoted, and an inner quote doubled.** A lone CR (without LF) is not a CRLF line break; the repository's `CsvEncode` tests `,`, `"` and `\n` only, so a lone CR is emitted unquoted — within the letter of rule 6, recorded as S-case S9.
23. **An empty field** is emitted as the empty string, not `""`.

### From the MCP tool contract (S15, S3)
24. **A tool body must contain no logic of its own.** For an audit unit this is the whole content of the test: a binding that reorders, rounds or re-derives anything is a defect even when the number happens to match.
25. **`ReportBuilder` is stateful and `Report.GeneratedAt` is `DateTime.UtcNow`** — a wall clock inside the member. An MCP tool must be one stateless call, and the test convention forbids wall-clock dependence, hence DEC-5.
26. **`Report.Metadata` and `ReportSection.Data` are `IReadOnlyDictionary<string, object>`.** `object` has no JSON schema and does not survive the servers' AOT serialisation, hence DEC-5 (the tool's metadata is `string → string`).

---

## Test Datasets

### Dataset: bedtools getfasta published examples (for `bed_extract_sequence` and `gff_extract_sequence`)

**Source:** S9 items 2 and 3 (verbatim from the bedtools documentation), with the coordinate rules of S7 and S8.

Reference (`chr1`, 45 nt): `AAAAAAAACCCCCCCCCCCCCGCTACTGGGGGGGGGGGGGGGGGG`

| Input | Coordinates | Expected sequence | Source |
|---|---|---|---|
| BED `chr1 5 10` | 0-based half-open `[5,10)` | `AAACC` | S9 item 2 (published output `>chr1:5-10 / AAACC`) |
| BED `chr1 20 25 forward 1 +` | `[20,25)`, + strand | `CGCTA` | S9 item 3 (published output) |
| BED `chr1 20 25 reverse 1 -` | `[20,25)`, − strand, `-s` | `TAGCG` | S9 item 3 (published output) |
| GFF3 `chr1 . exon 6 10 . + .` | 1-based closed `[6,10]` = `[5,10)` | `AAACC` | S8 item 1 + S9 item 2 (same interval expressed in the other base) |
| GFF3 `chr1 . exon 21 25 . - .` | `[21,25]` = `[20,25)`, − strand | `TAGCG` | S8 items 1 and 3 + S9 item 3 |
| GFF3 `chr1 . exon 44 47 . + .` on a 45 nt circular landmark | `[44,47]` = `[43,47)`, wraps | `GGAA` (positions 44,45 then 1,2) | S8 item 2 (hand computation written out below) |
| BED `chr1 10 10` | zero length | `""` | S7 item 2 |

**Hand computation for the circular row.** The landmark is 45 nt, 1-based positions 1…45. Positions 44 and 45 are the last two of the 18 trailing `G`s ⇒ `GG`; the GFF3 rule of S8 item 2 makes `end = 2 + 45 = 47` mean "wrap to position 2" ⇒ positions 1 and 2 ⇒ `AA`. Concatenated: `GGAA`. (Without the circular flag the same record clips to `GG`.)

### Dataset: GC-content constraint evaluation (for `evaluate_gc_content`)

**Source:** S10 items 2, 3, 4 — the formula `score = −Σ max(0, mini−gc) + max(0, gc−maxi)` over the `len − w + 1` sliding windows, with the location grouping of item 3. Every number below is a hand computation from those verbatim lines; `gc` counts only upper-case `G`/`C` (S10 item 4), and all sequences are upper-case DNA so the C# extension (L-3) does not apply.

| Sequence | mini | maxi | window | Expected score | Expected breach starts | Expected locations | Derivation |
|---|---|---|---|---|---|---|---|
| `GCGCGCGC` (8 nt) | 0.0 | 1.0 | null | 0.0 | [] | [] | global GC = 8/8 = 1.0, inside `[0,1]`, no breach |
| `AAAAAAAA` (8 nt) | 0.4 | 0.6 | null | −0.4 | [0] | [(0,8)] | global GC = 0; breach = max(0, 0.4−0) = 0.4; score = −0.4; no window ⇒ location `[wstart, wend)` = whole sequence (S10 item 3) |
| `GGGGGGGG` (8 nt) | 0.4 | 0.6 | null | −0.4 | [0] | [(0,8)] | global GC = 1.0; breach = 1.0 − 0.6 = 0.4 |
| `AAAAGGGG` (8 nt) | 0.4 | 0.6 | null | 0.0 | [] | [] | global GC = 4/8 = 0.5, inside the bounds |
| `AAAAGGGG` (8 nt) | 0.4 | 0.6 | 4 | −1.2 | [0, 4] | [(0,8)] | windows `[0,4)`=0.0, `[1,5)`=0.25, `[2,6)`=0.5, `[3,7)`=0.75, `[4,8)`=1.0 — five windows (`8−4+1`, S10 item 8). Breaches: 0.4, 0.15, 0, 0.15, 0.4 ⇒ sum 1.1… **recompute**: `[1,5)` GC = 1/4 = 0.25 ⇒ 0.15; `[3,7)` GC = 3/4 = 0.75 ⇒ 0.15; total = 0.4+0.15+0+0.15+0.4 = **1.1**, score **−1.1**, breach starts **[0,1,3,4]**, grouped (spread 50) into the single location (0, 4+4) = **(0,8)** |
| `GCGCGCGC` (8 nt) | 0.0 | 1.0 | 12 | 0.0 | [] | [] | window longer than the sequence ⇒ no windows (S10 item 7) |
| `""` (empty) | 0.4 | 0.6 | null | 0.0 | [] | [] | C# contract (divergence L-3: DnaChisel divides by zero here) |

**Correction, kept visible on purpose.** The fifth row's first arithmetic pass wrote −1.2 and starts `[0,4]`; the written-out derivation gives **−1.1** and starts `[0,1,3,4]`, because `[1,5)` and `[3,7)` breach too. The TestSpec carries the derived value (−1.1), and the TestSpec's own table restates the derivation so the reviewer can recheck it. No value in this document is taken from running the C# code.

### Dataset: read-pair signatures (for `classify_sv` and `detect_svs`)

**Source:** S11 items 2 and 3 (bounds and type vocabulary, re-opened here) + S16 item 1 (orientation → type, carried from SV-DETECT-001, which opened DELLY and SVXplorer). Library: mean insert 400, sd 50, c = 3 ⇒ bounds **[250, 550]** (hand computation: 400 − 3·50 = 250; 400 + 3·50 = 550).

| Pair (chr1, strand1, chr2, strand2, insert) | Expected `SVType` | Rule |
|---|---|---|
| chr1 `+` / chr1 `−`, 400 | concordant (`ComplexRearrangement` in the C# `ClassifySV` fall-through) | FR within `[250,550]` |
| chr1 `+` / chr1 `−`, 5000 | `Deletion` | FR, span > 550 |
| chr1 `+` / chr1 `−`, 100 | `Insertion` | FR, span < 250 |
| chr1 `+` / chr1 `+`, 400 | `Inversion` | FF |
| chr1 `−` / chr1 `−`, 400 | `Inversion` | RR |
| chr1 `−` / chr1 `+`, 400 | `Duplication` | RF (everted) |
| chr1 `+` / chr2 `−`, any | `Translocation` | different chromosomes |

**Symmetry (asserted, from the C# contract and the signature definition):** "The result does not depend on which mate is listed first."

### Dataset: read-depth windows (for `detect_cnv`)

**Source:** S12 item 1 (`n = r·2^v`, re-opened here) + S16 item 3 (Yoon: read depth ∝ copy number, windowed counting). Reference (diploid baseline) depth 100, window size 4 positions.

| Window (per-position depth) | Window mean | log2(mean/100) | CN = round(2·2^log2) | Expectation |
|---|---|---|---|---|
| 100,100,100,100 | 100 | 0.000 | 2 | neutral |
| 50,50,50,50 | 50 | −1.000 | 1 | loss |
| 150,150,150,150 | 150 | 0.585 | 3 | gain |
| 200,200,200,200 | 200 | 1.000 | 4 | amplification |
| 0,0,0,0 | 0 | −∞ (undefined) | — | **no window emitted** (S12 item 4, corner case 19) |

Hand check of the formula: round(2·2^(−1)) = round(1.0) = 1; round(2·2^0.585) = round(2·1.5) = round(3.0) = 3; round(2·2^1) = round(4.0) = 4; round(2·2^0) = 2. A depth track of 10 positions with window 4 yields `floor(10/4) = 2` windows (corner case 20).

### Dataset: split-read junctions (for `find_breakpoints` and `refine_breakpoint`)

**Source:** S16 item 4 (ClipCrop tolerance 5, SoftSearch minimum support, left/right clips never combined).

| Junctions (same chromosome, same clip side) | tolerance | minSupport | Expected breakpoints |
|---|---|---|---|
| 1000, 1002, 1004 | 5 | 2 | one, at round(mean) = 1002 |
| 1000, 1002, 1100, 1101 | 5 | 2 | two, at 1001 and round(1100.5) = 1100 (banker's/`Math.Round` behaviour pinned by the test) |
| 1000 | 5 | 2 | none (support 1 < 2) |
| 1000 (left clip), 1001 (right clip) | 5 | 2 | none — sides are never combined |

### Dataset: report rendering (for `report_build`)

**Source:** S13 (CSV quoting), S14 (JSON), and the format contract read in `ReportGenerator`.

| Case | Input | Asserted property | Source |
|---|---|---|---|
| CSV quoting | a table cell `a,b` | rendered as `"a,b"` | S13 rule 6 |
| CSV inner quote | a cell `say "hi"` | rendered as `"say ""hi"""` | S13 rule 7 |
| CSV plain cell | `abc` | rendered as `abc` (unquoted) | S13 rule 5 |
| JSON well-formed | any report | the whole output parses as a JSON object | S14 |
| JSON timestamp | any report | `generatedAt` parses as an ISO-8601 instant (round-trip `"o"`) and round-trips to the same value | S14 + `GenerateJson` |
| Markdown heading | a section titled `S` | an ATX heading line containing `S` | CommonMark ATX form (not separately fetched; the assertion is the heading's presence and the title text, not the exact level) |

### Dataset: limitation catalogue (for `limitation_list` / `limitation_describe`)

**Source:** `LimitationCatalog` and `docs/Validation/LIMITATIONS.md` (S17 item 3), both read. The tests assert structural facts the catalogue is **defined** to have rather than a hard-coded entry count (which changes with every unit of B27–B33): every entry's `Id` is non-empty and unique and equals its dictionary key; every entry has a `MinimumMode`, a `RelatedTo` and a `Workaround`; `Get(id)` returns the entry whose `Id` equals `id` for every key; `Get` of an unknown id throws `KeyNotFoundException`; and `IsAllowed(id)` is true exactly when `CurrentMode >= entry.MinimumMode` for each of the three modes.

---

## Design decisions (each derived from the sources above, not a claim about the world)

- **DEC-1 The audit judges the branch, and never duplicates a running batch.** A gap item is EXPOSED when its *existing* capability is reachable. New capability that a B27–B33 unit owns (S2 item 4) is explicitly excluded, named in the table, and left to that unit, whose Definition of Done already includes its own MCP tools (S2 item 5). Items 19, 33, 34, 44, 54, 55, 59, 64, 69, 74, 76-vaccine-half and 78 each carry that note.
- **DEC-2 Tool declarations in source are the evidence, not `MCP_STATUS.md`.** The ledger lags the branch (S3 item 1): it lists 11 servers and no oncology tools, while the branch has 12 projects and 907 declarations. Counting the attributes is reproducible and current. This unit does not edit the ledger (campaign rule); the new tools go in the batch report.
- **DEC-3 Five tools for gap item 25, not one.** `DetectSVs`, `ClassifySV`, `DetectCNV`, `FindBreakpoints` and `RefineBreakpoint` are each a public entry point whose XML documentation names a distinct published algorithm (BreakDancerMax; the orientation signature; Yoon/CNVkit read depth; ClipCrop/SoftSearch clip clustering; the clip-cluster refinement of a candidate region). Two of them say so in words — "This is the canonical SV-detection entry point", "This is the canonical CNV entry point". Exposing only the already-exposed intermediate steps leaves the model to re-implement the joining, scoring and classification itself, which is the one thing an MCP layer must never require (S15, corner case 24).
- **DEC-4 `detect_cnv` is kept separate from `identify_cnvs` and `segment_copy_number`.** The exposed pair takes probe/segment input; `DetectCNV` takes a **per-position depth track** and does the windowing itself. Different input, different source (Yoon 2009), so a separate tool rather than an overload of an existing one.
- **DEC-5 The report tools are stateless, take string metadata, and do not write files.** `ReportBuilder` is a mutable fluent object and `Build()` stamps `DateTime.UtcNow` (corner case 25), and `Report.Metadata` / `ReportSection.Data` are `IReadOnlyDictionary<string, object>` (corner case 26). So: (a) `report_build` takes the whole report in one call — title, description, `metadata` as `string → string`, and an ordered list of typed section inputs — drives the builder internally and returns the rendered text plus the `generatedAt` instant it stamped, so the caller can see the only non-deterministic field instead of having it hidden inside the body; (b) there is no `report_save` tool: `SaveToFile` would write wherever the model asked, outside any containment, so the model writes the returned text with `workspace_write_text` (MCP-WORKSPACE-001), which enforces the root; (c) `ChartConfig` sections are accepted (the enum member exists) but the tool documents that a chart renders as its data, not as an image.
- **DEC-6 The generic renderer and the vaccine report are different units.** REPORT-VACCINE-001 (B33) owns gap item 76's *new* capability — a vaccine report over NEO-RANK-001 and MRNA-ASSEMBLE-001, neither of which is on the branch. This unit exposes the generic `ReportGenerator` that exists today and that the B33 unit will build on; a note goes to QUEUE.md so B33 reuses `report_build` rather than writing a second renderer.
- **DEC-7 `report_*` and `limitation_*` go in `Seqeron.Mcp.Oncology`.** They are cross-cutting, so the alternative was the shared `Seqeron.Mcp.Workspace` helper — but that library deliberately references only `ModelContextProtocol` and `Microsoft.Extensions.Hosting` and **no** `Seqeron.Genomics.*` assembly (MCP-WORKSPACE-001 DEC-1), and adding `Seqeron.Genomics.Reports` + `Seqeron.Genomics.Core` there would push those onto every server that opts into the workspace helper. The Oncology server is this batch's own, already references `Seqeron.Genomics.Core` and `Infrastructure`, and is the neoantigen pipeline's server — which is what gap items 76 and 77 are for. It gains one `ProjectReference` on `Seqeron.Genomics.Reports` (whose only dependencies are Core and Infrastructure, already present).
- **DEC-8 The other seven tools go in the server that owns their algorithm library.** `detect_svs`, `classify_sv`, `detect_cnv`, `find_breakpoints`, `refine_breakpoint` → `Seqeron.Mcp.Annotation` (where `StructuralVariantAnalyzer` is already exposed through the thirteen SV tools). `gff_extract_sequence`, `bed_extract_sequence` → `Seqeron.Mcp.Parsers` (beside `genbank_extract_sequence`). `evaluate_gc_content` → `Seqeron.Mcp.MolTools` (beside `optimize_codons`). All three servers belong to finished batches (B01–B26), so the change is **additive only** and its commit message carries `(B34 for <TARGET>)` per S17 item 2: no existing tool, result record or test is altered.
- **DEC-9 Gap item 78 is recorded as NOT-EXPOSABLE rather than left open.** The reason is written in the table (three independent grounds). The unit's definition explicitly allows "a recorded reason" as the alternative to a tool; this is the only item of the 38 that takes it.
- **DEC-10 Large inputs go by workspace handle.** A genome FASTA for `gff_extract_sequence` / `bed_extract_sequence` and a depth track for `detect_cnv` can be large. MCP-WORKSPACE-001 is on the branch, so each of those tools takes **either** an inline string/array **or** a workspace handle, with the inline form capped and the cap stated in the `[Description]`, exactly as the Oncology server's large-input tools do.
- **DEC-11 Guarded members are not silently exposed.** None of the eight newly proposed delegate members calls `LimitationPolicy.Enforce`, so none needs a guard; `limitation_describe` is the tool that *reports* guards. If a member gains a guard later, the `SeqeronLimitationException` must reach the model as a structured error (MCP-ONCO-001 rule), which the servers' existing `CallToolFilter` already does.

---

## Known limitations (proposed for `docs/Validation/LIMITATIONS.md` at U6)

- **L-1 The audit is a point-in-time statement.** It is true of the commit it was written at. B27–B33 land tools continuously (the SAM and RNA-partition-function candidates were already stale within six weeks), so the audit has to be re-run, not read. Mitigation: an architecture test that enumerates the `[McpServerTool]` names and asserts the classification table's EXPOSED tools still exist, so a rename or a deletion turns the audit red instead of silently false.
- **L-2 "Reachable" is judged per capability, not per public member.** The table does not claim that every `public static` member behind an item has a tool — `TranscriptomeAnalyzer` alone has 34 and several (`CalculateTmmFactors`, `CalculatePSI`, `FitCountModel`, `TestDifferentialSplicingByLikelihoodRatio`) have none. The criterion is the one the unit was given: the *item* of the gap document is reachable. Members that are not are listed in the batch report as candidates, not as defects of this unit.
- **L-3 `EvaluateGcContent` diverges from DnaChisel on non-upper-case input and on the empty sequence** (corner cases 9, 10). The divergence is in the C# member, not in the binding, and is documented in its XML. The tests assert DnaChisel's numbers on upper-case DNA (where the two agree) and assert the C# contract separately, labelled as the extension.
- **L-4 The BreakDancer `-y` default differs between the README (40) and the C# XML doc (30)** (S11 item 8). This unit neither resolves nor hides it: the tool exposes `minScore`, states the value in force in its `[Description]`, and the test pins the tool's default to the member's constant while asserting the README's rules that a source does decide. Open question Q-3 for the owner.
- **L-5 Chen 2009 and Yoon 2009 were not opened by this unit** (publisher and PMC walls). Their rank-1 points are cited through the evidence files of SV-DETECT-001 and SV-CNV-001, which opened the PMC mirrors in June 2026, and every value asserted in a test of this unit is independently derivable from a source this unit opened (S10, S11, S12) or is a hand computation written out above.
- **L-6 No oracle script.** The eight delegate members are already-validated library code with their own units and oracles (`tools/review/oracles/` for the SV and GC units); an MCP binding has no numeric content of its own to compute independently. The expected values of this unit's tests are published worked examples (S9, S11), reference-implementation formulas re-read here (S10, S12) and the hand computations above. This is the "published worked examples transcribed with the citation, and hand computations written out in the Evidence file" route that the process allows where no tool can be run, and the reason is this one: there is nothing to run a tool against.

---

## Assumptions

1. **ASSUMPTION A-1: the gap document's markers are correct about the C# side.** The audit re-verified the *MCP* side of all 38 items and read the backing member for each item it reclassified, but it did not re-derive every ✅ from scratch (the document itself says the markers came from a name search, S1 item 6). Where the audit found the marker understated or overstated the code, the table says so. Risk: an item marked ✅ whose backing member does less than the marker claims would be recorded as EXPOSED on the strength of a tool that exposes too little. Items 4, 19, 33, 34, 44, 54, 55, 59, 64, 69 carry the marker's own "partial" caveat in the table for exactly this reason.
2. **ASSUMPTION A-2: `Math.Round` banker's rounding is the breakpoint summary.** The breakpoint coordinate is "the rounded mean of the member junctions", and the C# member's own remark says "the sources fix the junction and the window, not the summary statistic". The `1100, 1101` row therefore depends on a tie-breaking rule no source states. The test pins the behaviour with the reason written in the assertion message and marks the row as resting on this assumption, rather than asserting a half-integer result as if a source gave it.

(Two assumptions, both scoped and both visible in the test that depends on them. No assumption about a coordinate base, a GC formula, a copy-number formula, a CSV escape or a classification rule: every one of those is a verbatim line of an opened source.)

---

## Recommendations for Test Coverage

1. **MUST** The audit itself is machine-checked: every tool named EXPOSED in the classification table still exists among the `[McpServerTool(Name=…)]` declarations — Evidence: S4, L-1.
2. **MUST** `bed_extract_sequence` reproduces the three published bedtools outputs (`AAACC`, `CGCTA`, `TAGCG`) and returns `""` for a zero-length interval — Evidence: S9 items 2 and 3, S7 item 2.
3. **MUST** `gff_extract_sequence` treats `start`/`end` as 1-based closed (the same interval as the BED rows yields the same sequence), reverse-complements only on `-` (not on `.` or `?`), and wraps on a circular landmark — Evidence: S8 items 1, 2, 3.
4. **MUST** `evaluate_gc_content` reproduces every row of the GC dataset, including `len − w + 1` windows, score 0 for a window longer than the sequence, and the `locations_span` grouping — Evidence: S10 items 2, 3, 7, 8.
5. **MUST** `classify_sv` reproduces the seven signature rows and is independent of mate order — Evidence: S11 items 2 and 3, S16 item 1.
6. **MUST** `detect_svs` reports no call below the minimum support, uses the SV-type vocabulary of the README, and exposes `expectedInsertSize`, `insertSizeStdDev`, `cutoffSd`, `minSupport`, `minScore` as parameters with the member's defaults — Evidence: S11 items 1, 2, 3, 4.
7. **MUST** `detect_cnv` reproduces the read-depth table (CN 2/1/3/4), emits no window for zero depth, and emits `floor(len/w)` windows — Evidence: S12 items 1 and 4, S16 item 3.
8. **MUST** `find_breakpoints` clusters within the tolerance, never merges opposite clip sides, and drops clusters below the minimum support; `refine_breakpoint` returns the largest cluster in the region and null when there is none — Evidence: S16 item 4.
9. **MUST** `report_build` renders CSV per RFC 4180 rules 5–7, renders JSON that parses with a round-trip `generatedAt`, and returns the stamped instant to the caller — Evidence: S13, S14, DEC-5.
10. **MUST** `limitation_list` returns every catalogue entry with a unique non-empty id equal to its key; `limitation_describe` returns the entry for each id, throws for an unknown id, and reports `IsAllowed` consistently with `CurrentMode >= MinimumMode` in all three modes — Evidence: `LimitationCatalog`/`LimitationPolicy`, S17 item 3.
11. **MUST** Every new tool is a pure binding: the result record's fields equal the delegate member's output field for field, with no reordering, rounding or re-derivation, and input validation refuses null/empty/out-of-range before the member is called — Evidence: S3 item 3, S15, corner case 24.
12. **MUST** Each new tool has `docs/mcp/tools/<server>/<tool>.md` and `<tool>.mcp.json`, and the schema test confirms `Name`, `Title`, `ReadOnly` and a `[Description]` on every parameter — Evidence: S3 item 3.
13. **SHOULD** Large-input variants: each of `gff_extract_sequence`, `bed_extract_sequence`, `detect_cnv` accepts a workspace handle as well as the inline form, and the inline form's cap is enforced and stated — Evidence: DEC-10, MCP-WORKSPACE-001.
14. **SHOULD** Case and IUPAC survive the reverse complement in both extract tools — Evidence: S9 item 1 and the members' XML.
15. **SHOULD** A CSV cell containing a lone CR, an empty cell, and a cell containing both a comma and a quote — Evidence: S13, corner cases 22 and 23.
16. **COULD** A metamorphic law for the extract tools: `extract(minus-strand record) == reverse_complement(extract(same record on the plus strand))` for any reference; and for `detect_cnv`: scaling every depth by a constant `k` and the reference depth by the same `k` leaves every copy-number call unchanged (`log2(k·d / k·r) = log2(d/r)`).
17. **COULD** A `resource_link` view of a report written into the workspace; PROV-JSON-LD export of `report_build` metadata.

---

## References

1. `docs/NEOANTIGEN_VACCINE_GAP_ANALYSIS.md` (repository, 2026-11-10) — the audited document.
2. `ALGORITHMS_ROADMAP.md` section "Neoantigen mRNA vaccine pipeline" and "MCP exposure of the pipeline"; `ALGORITHMS_CHECKLIST_V2.md` row MCP-GAP-001 (repository).
3. `docs/mcp/MCP_STATUS.md` (repository) — gold-standard tool definition and per-server ledger.
4. SAM/BAM format specification (SAMv1): https://samtools.github.io/hts-specs/SAMv1.pdf
5. BED format specification (BEDv1): https://samtools.github.io/hts-specs/BEDv1.pdf
6. GFF3 specification, The Sequence Ontology: https://github.com/The-Sequence-Ontology/Specifications/blob/master/gff3.md
7. bedtools `getfasta` documentation: https://github.com/arq5x/bedtools2/blob/master/docs/content/tools/getfasta.rst (Quinlan A.R., Hall I.M. 2010, *Bioinformatics* 26(6):841–842, DOI:10.1093/bioinformatics/btq033)
8. DnaChisel `EnforceGCContent` and `biotools/gc_content`: https://github.com/Edinburgh-Genome-Foundry/DnaChisel (Zulkower V., Rosser S. 2020, *Bioinformatics* 36(15):4252–4255, DOI:10.1093/bioinformatics/btaa558)
9. BreakDancer distribution README: https://github.com/genome/breakdancer — primary paper Chen K. et al. (2009). BreakDancer: an algorithm for high-resolution mapping of genomic structural variation. *Nature Methods* 6:677–681. DOI:10.1038/nmeth.1363 (**not opened**, see "Sources tried and not used")
10. CNVkit `cnvlib/call.py`: https://github.com/etal/cnvkit — Talevich E. et al. (2016). CNVkit: Genome-Wide Copy Number Detection and Visualization from Targeted DNA Sequencing. *PLoS Comput Biol* 12(4):e1004873. DOI:10.1371/journal.pcbi.1004873
11. Yoon S., Xuan Z., Makarov V., Ye K., Sebat J. (2009). Sensitive and accurate detection of copy number variants using read depth of coverage. *Genome Research* 19(9):1586–1592. DOI:10.1101/gr.092981.109 (**not opened**; cited through `docs/Evidence/SV-CNV-001-Evidence.md`)
12. Shafer Y. et al. / Rausch T. et al. (2012). DELLY. *Bioinformatics* 28(18):i333–i339. DOI:10.1093/bioinformatics/bts378; Kumar S. et al. (2020). SVXplorer. *PLoS Comput Biol* 16(4):e1007737. DOI:10.1371/journal.pcbi.1007737 (**not opened**; cited through `docs/Evidence/SV-DETECT-001-Evidence.md`)
13. Suzuki S. et al. (2011). ClipCrop. *BMC Bioinformatics* 12(Suppl 14):S7; Hart S.N. et al. (2013). SoftSearch. *PLoS ONE* 8(12):e83356 (**not opened**; cited through `docs/Evidence/SV-BREAKPOINT-001-Evidence.md`)
14. Shafer P. / Shafranovich Y. (2005). RFC 4180, Common Format and MIME Type for Comma-Separated Values (CSV) Files. https://www.rfc-editor.org/rfc/rfc4180
15. Bray T. (ed.) (2017). RFC 8259, The JavaScript Object Notation (JSON) Data Interchange Format. https://www.rfc-editor.org/rfc/rfc8259
16. Model Context Protocol specification 2026-07-28, Tools: https://modelcontextprotocol.io/specification/2026-07-28/server/tools
17. `docs/Evidence/SV-DETECT-001-Evidence.md`, `docs/Evidence/SV-CNV-001-Evidence.md`, `docs/Evidence/SV-BREAKPOINT-001-Evidence.md`, `docs/Evidence/MCP-WORKSPACE-001-Evidence.md` (repository).
18. `docs/Validation/review-2026-09/README.md`, `QUEUE.md`, `docs/Validation/LIMITATIONS.md`, `docs/Validation/VALIDATION_PROTOCOL.md` (repository).

---

## Open questions decided by this unit (no human was available; each decision is recorded)

- **Q-1 Does "has an MCP tool" mean per item or per public member?** Decided: **per item** (the unit's own wording, "every item … has an MCP tool or a recorded reason"). The member-level shortfalls found on the way are listed in L-2 and go to the batch report as candidates, not as this unit's work. A member-level sweep would have turned a Tier-1 audit into a 100-tool unit.
- **Q-2 Does MCP-GAP-001 expose `ReportGenerator` when B33 owns gap item 76?** Decided: **yes** — DEC-6. B33's REPORT-VACCINE-001 is a vaccine report over two units that are not on the branch; the generic renderer exists today and is what the roadmap's own candidate list names. A QUEUE.md note tells B33 to build on `report_build`.
- **Q-3 Which `-y` default is right, the README's 40 or the member's 30?** Decided: **neither is changed here** — L-4. Changing a validated member's default is outside an MCP binding unit, and guessing which one the paper says would violate "never from memory". The tool exposes the parameter, states the value in force, and the question is raised for the owner.
- **Q-4 Where do the cross-cutting `report_*` and `limitation_*` tools live?** Decided: **`Seqeron.Mcp.Oncology`** — DEC-7, rather than polluting the deliberately dependency-free shared workspace helper.
- **Q-5 Is item 78 a gap or a non-capability?** Decided: **NOT-EXPOSABLE with three recorded reasons** — DEC-9. Recording the reason is the alternative the unit's definition offers, and this is the one item that genuinely takes it.
- **Q-6 Should `report_save` exist?** Decided: **no** — DEC-5(b). `ReportGenerator.SaveToFile` writes to any path the caller names; routing the output through `workspace_write_text` keeps the containment of MCP-WORKSPACE-001 instead of opening a second, unguarded write path into the file system.

---

## Change History

- **2026-12-23** (U4): gap item 2's quality-trim tool corrected from `trim_reads` to `quality_trim_reads`
  (`Seqeron.Mcp.Alignment`, `AlignmentTools.cs:2573`, `Title = "Reads — Quality Trim (BWA/cutadapt running
  sum)"`). The U1 row carried a name no `[McpServerTool(Name=…)]` declares; the declaration is the
  primary evidence (S4) and decides. Found by M1, which is exactly the staleness check L-1 proposes.
- **2026-12-23**: Initial documentation (B34, U1/U2): 38 items audited (32 EXPOSED, 5 NEEDS-TOOL, 1 NOT-EXPOSABLE); the three roadmap candidates re-verified (RNA partition function and SAM parser refuted, `ReportGenerator` confirmed); 13 tools proposed over 8 delegate members plus the report builder and the limitation catalogue.
