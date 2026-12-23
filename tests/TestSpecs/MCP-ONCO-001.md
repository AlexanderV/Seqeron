# Test Specification: MCP-ONCO-001

**Test Unit ID:** MCP-ONCO-001
**Area:** MCP (server `Seqeron.Mcp.Oncology`)
**Algorithm:** MCP binding of the existing `Seqeron.Genomics.Oncology` project (187 tools); guarded units reach the model as a structured limitation error
**Status:** ☐ In Progress (U3 written from the Evidence; no code yet)
**Owner:** Algorithm QA Architect
**Last Updated:** 2026-12-23

> Research-grade, alpha, not for clinical or diagnostic use (stated in every tool description and doc of this server).

---

## 1. Evidence Summary

### 1.1 Authoritative Sources

| # | Source | Authority Rank | DOI or URL | Accessed |
|---|--------|---------------|------------|----------|
| S1 | MCP specification 2025-11-25, Tools (errors, structured content, names) | 1 | https://modelcontextprotocol.io/specification/2025-11-25/server/tools | 2026-12-23 |
| S2 | MCP specification 2025-11-25, schema (`ToolAnnotations`, `CallToolResult.isError`) | 1 | https://modelcontextprotocol.io/specification/2025-11-25/schema | 2026-12-23 |
| S3 | C# SDK v1.0.0 `McpServerImpl.cs`, `AIFunctionMcpServerTool.cs` (pinned `ModelContextProtocol` 1.0.0) | 3 | https://github.com/modelcontextprotocol/csharp-sdk/tree/v1.0.0 | 2026-12-23 |
| S4 | `ModelContextProtocol.Core.xml` 1.0.0 (`McpServerToolAttribute` members) | 2 | local NuGet cache | 2026-12-23 |
| S5 | Neighbour servers and contract bases (Population, `Seqeron.Mcp.Tests.Contracts`, `MCP_STATUS.md`) | 3 | in-repo | 2026-12-23 |
| S6 | `LIMITATIONS.md`, `LimitationPolicy.cs` (ONCO-MHC-001, ONCO-IMMUNE-001) | 3 | in-repo | 2026-12-23 |
| S7 | Evidence + TestSpec of the 37 wrapped ONCO units; re-opened: MSIsensor2 README, CNVkit `call.py` | 1-3 | see `docs/Evidence/MCP-ONCO-001-Evidence.md` | 2026-12-23 |

Full list, verbatim extracts and what could not be opened: `docs/Evidence/MCP-ONCO-001-Evidence.md`.

### 1.2 Key Evidence Points

1. Input validation errors are tool execution errors (`isError: true`) the model can use to retry - S1 "Error Handling".
2. "Any errors that originate from the tool SHOULD be reported inside the result object, with `isError` set to true, not as an MCP protocol-level error" - S2.
3. The SDK sends the message only of an `McpException`; any other exception becomes "An error occurred invoking '<tool>'." - S3 (`McpServerImpl.cs` ~634-665). User call-tool filters run inside that pipeline and may return their own result - S3.
4. `structuredContent` must conform to `outputSchema` when one is declared; text content SHOULD repeat the JSON - S1.
5. `readOnlyHint` default false, `openWorldHint` default true; both are hints only - S2; attribute members `ReadOnly/OpenWorld/Title/Name` - S4.
6. Guarded units: `ONCO-MHC-001` and `ONCO-IMMUNE-001`, `MinimumMode = Moderate` (blocked only in Strict) - S6.

### 1.3 Documented Corner Cases

Generic error text for non-`McpException`; limitation exception is an `InvalidOperationException`; JSON has no NaN/Infinity; wall-clock default seeds of ASCAT (Evidence "Corner Cases").

### 1.4 Known Failure Modes / Pitfalls

1. A guarded member returns a number in `Moderate` (library default) - S6 -> server default `Strict` (ASM-1).
2. `EstimateInfiltration` returns the ESTIMATE-transformed purity without a guard (finding F-1, OQ-6).
3. `MhcflurryAffinityPredictor` has no `Enforce` call although ONCO-MHC-001 is the guarded unit (OQ-2).

---

## 2. Canonical Methods Under Test

| Method | Class | Type | Notes |
|--------|-------|------|-------|
| 187 tool methods (section 4.4) | `OncologyTools` (+ partial classes per area) | **Delegate** | 1 Schema+Binding test class per tool (`<Tool>Tests.cs`), 1-2 delegation assertions with a sourced value; the algorithm itself is tested in `Seqeron.Genomics.Tests/Unit/Oncology` |
| `ToolErrorMessages.Filter` (Oncology copy + limitation branch) | `Seqeron.Mcp.Oncology` | **Canonical** | contract of section 4.1 M10-M16 |
| Server surface (`Program.cs`, policy bootstrap) | `Seqeron.Mcp.Oncology` | **Canonical** | exact tool set, stdio start, env override |
| `AppJsonContext` | `Seqeron.Mcp.Oncology` | Internal | tested through the tools |

Test projects: `tests/Seqeron/Seqeron.Mcp.Oncology.Tests/` (`<Tool>Tests.cs` per tool, `Contracts/ToolRegistrationContractTests.cs`, `Contracts/StdioServerContractTests.cs`, `LimitationErrorTests.cs`), contract bases from `Seqeron.Mcp.Tests.Contracts`.

---

## 3. Invariants

| ID | Invariant | Verifiable | Evidence |
|----|-----------|------------|----------|
| INV-1 | The set of registered tool names equals the documented set (187), unique, `[A-Za-z0-9_-.]`, 1-128 chars | Yes | S1 tool names; S5 contract base |
| INV-2 | Every tool has explicit `Name`, `Title`, `ReadOnly = true`, non-empty `Description` containing the research-grade statement | Yes | S5 contract base; PREAMBLE (research-grade rule) |
| INV-3 | A tool result equals the library result for the same arguments (delegation, no logic): the test compares with the sourced value, never with a second call of the library | Yes | S5; task statement |
| INV-4 | Invalid input (null/empty required data, negative count, unknown enum string, out-of-range) -> `ArgumentException` at the tool, `isError: true` + the real message at the wire | Yes | S1 error points 1-2; S3 |
| INV-5 | A guarded call under `Strict` returns `isError: true` with `structuredContent.error.code = "limitation"`, never a numeric result field | Yes | S6, S1/S2 |
| INV-6 | Identical arguments give identical results (no wall clock, no hidden state); tools requiring a seed reject its absence | Yes | D-5 (Evidence) |
| INV-7 | Non-finite doubles are `null` in the result, never `NaN`/`Infinity` text | Yes | S5 neighbour contract (JSON has no NaN) |
| INV-8 | Enumerations are strings in both directions; an unknown name lists the allowed names | Yes | D-3 (Evidence) - **ASSUMPTION ASM-4** for the message wording |
| INV-9 | The server never changes the policy at call time: no tool parameter alters `LimitationPolicy` | Yes | ASM-1 |
| INV-10 | Chained results (a result fed back as input of the next tool) round-trip losslessly through JSON | Yes | D-3.6 |

---

## 4. Test Cases

### 4.1 MUST Tests (Required - every row needs Evidence)

Server / contract level (classes `ToolRegistrationContractTests`, `StdioServerContractTests`, `LimitationErrorTests`):

| ID | Test Case | Description | Expected Outcome | Evidence |
|----|-----------|-------------|------------------|----------|
| M1 | Exact tool surface | `ExpectedToolNames` = the 187 names of section 4.4 | registered == expected, unique | INV-1; S5 |
| M2 | Gold-standard attributes | every tool: Name, Title, ReadOnly = true, Description | all present | INV-2; S5 |
| M3 | Descriptions carry the research-grade statement | every `Description` contains "research-grade" and "not for clinical or diagnostic use" | true for 187 | PREAMBLE rule 4 of the batches |
| M4 | Server starts on stdio and lists the tools | `StdioServerContractTestsBase`: `tools/list` returns the 187 documented tools with the documented inputs | match `docs/mcp/tools/oncology/*.mcp.json` | S5 |
| M5 | Every documented example runs | each `examples[]` of every `.mcp.json` executes on the real server and matches `outputSchema` | pass | S5; S1 point 4 |
| M6 | Docs exist | for every tool `docs/mcp/tools/oncology/<tool>.md` and `.mcp.json` | 187 + 187 files | `MCP_STATUS.md` definition |
| M7 | Input error reaches the model | `calculate_tmb` with `targetRegionMb = 0` over the wire | `isError: true`, text contains the library message (division by zero / "must be positive", wording from the ONCO-TMB-001 Evidence "targetRegionMb = 0 throws") | S1 error pt 1; S3 (McpException path); ONCO-TMB-001 MUST 3 |
| M8 | Unknown enum string | e.g. `classify_mhc_binding` with `mhcClass = "ClassIII"` | `ArgumentException` listing `ClassI, ClassII` (names of the library enum `MhcClass`) | INV-8 |
| M9 | Non-finite -> null | a tool whose library result is `NaN` for undefined input returns JSON `null` for that field (choose per `StdioServerContractTests` of Population: undefined statistic) | `null` | S5; INV-7 |
| M10 | Limitation shape, Strict | `estimate_tumor_purity_from_estimate_score(0.5)` under server default | `isError = true`; `structuredContent.error`: `code "limitation"`, `limitationId "ONCO-IMMUNE-001"`, `category "DataBlocked"`, `minimumMode "Moderate"`, `effectiveMode "Strict"`, `reportPath "docs/Validation/reports/ONCO-IMMUNE-001.md"`, `stop true`; text content parses to the same object | Evidence D6 L-1; S6 catalog text |
| M11 | Limitation shape, MHC | `predict_ic50_smm` with a two-position caller matrix (inline `matrixLines`) | same shape with `limitationId "ONCO-MHC-001"`, `branch` starting "matrix (SMM / BIMAS)" | D6 L-2; S6 |
| M12 | All six guarded tools | each of the 6 returns the limitation error under Strict and **no numeric field** in `structuredContent` | 6 x error | D6 L-3; INV-5 |
| M13 | Moderate allows | server started with `SEQERON_LIMITATION_MODE=moderate`: `deconvolute_immune_cells` returns fractions (library value of ONCO-IMMUNE-001 M2: empty expression -> all fractions 0, correlation 0) | result, not error | D6 L-4; S6 (MinimumMode = Moderate); ONCO-IMMUNE-001 M2 |
| M14 | Policy cannot be changed by the model | no tool exposes a mode parameter; `inputSchema` of the 6 guarded tools has no property matching `mode|limit|policy` | true | INV-9 |
| M15 | Unguarded path does not leak a limitation error | `mhcflurry_pseudosequence("HLA-A*02:01")` etc. under Strict return normally | result | S6 (no Enforce in MhcflurryAffinityPredictor) |
| M16 | Immune purity leak (F-1) | `estimate_immune_infiltration({})` under Strict: expectation from the roadmap sentence = no ESTIMATE-transformed `tumorPurity` number | **BLOCKED on library fix (OQ-6)**; written, run, reported red; not weakened, not skipped silently (hand-off in the batch report) | D6 L-6; roadmap |
| M17 | Per-tool Schema+Binding (187) | for each tool section 4.4 column S: valid input accepted, each documented invalid input -> `ArgumentException` (null required arrays, negative counts, NaN where the library refuses) | pass | S5 |
| M18 | Per-tool delegation (187) | section 4.4 column D: input -> expected, assertion message names the Evidence of column "Evidence" | pass | wrapped-unit Evidence |

Tool-level value rows are listed in 4.4 (they are MUST rows M17/M18 expanded per tool; the Evidence of each is in the last column).

### 4.2 SHOULD Tests (Important edge cases)

| ID | Test Case | Description | Expected Outcome | Notes |
|----|-----------|-------------|------------------|-------|
| S-1 | Required seed | the five seed tools reject a missing seed; same seed -> identical result twice | error / equal | D-5; INV-6 |
| S-2 | Optional parameters default as the library | e.g. `adjust_vaf_for_purity` without `normalCopyNumber` equals the 3-argument library result of ONCO-VAF-001 | equal | overload folding (D-2) |
| S-3 | Overload dispatch tools | `calculate_tmb`, `..._from_somatic_calls`, `..._from_variants` agree on equal data: 11 mutations / 1.1 Mb | all 10.0 | ONCO-TMB-001 M1 |
| S-4 | Named presets | `countingRules` / `sexModel` / `cfDnaOriginModel` / `driverRuleOptions` accept the documented names, case-insensitively, reject others | pass / error | D-3 |
| S-5 | Env override parsing | `SEQERON_LIMITATION_MODE` values `strict|moderate|permissive` (case-insensitive) accepted; any other value -> the server refuses to start with a message (not silently Moderate) | start error | ASM-1 (design; wording ASSUMPTION) |
| S-6 | Error text is the library text | `ArgumentException` message of the library is forwarded unchanged on the wire | equal | S3 |
| S-7 | Large-input guard | arrays above a documented element cap (to be fixed at U5 with the owner; none exists in neighbours) -> `ArgumentException` | - | **ASSUMPTION** (no source; do not implement without OQ answer) |

### 4.3 COULD Tests (Nice to have)

| ID | Test Case | Description | Expected Outcome | Notes |
|----|-----------|-------------|------------------|-------|
| C-1 | Chains | `reconstruct_phylogeny` -> `identify_trunk_mutations` (ONCO-PHYLO-001 M1/M2/M4: trunk {A}); `build_fragment_size_profile` -> `estimate_invar_signal_with_size` | result of step 1 is accepted unchanged by step 2 | INV-10 |
| C-2 | Annotation hints | `tools/list` shows `readOnlyHint = true` and `openWorldHint = false` for all | true | S2; ASM-3 |
| C-3 | Name policy | no name collides with the 638 existing tool names | none | Evidence S5 |
| C-4 | Handle variants | once MCP-WORKSPACE-001 is on the branch: `mhcflurry_predict_ic50` with a weight-pack handle returns IC50 = 50000^(1-x) of the ONCO-MHC-001 oracle; invalid / out-of-root handle -> error | pass | WAITING ON MCP-WORKSPACE-001 |

### 4.4 Per-tool matrix (187 rows; S = Schema+Binding test, D = delegation with sourced value)

Rules: S-row = `<Tool>_Schema_ValidatesCorrectly` + `<Tool>_Binding_InvokesSuccessfully` + `_Binding_EdgeCases` as in the neighbours; D-row = the sourced value. Where the D cell reads "value sourced at U4 (B34) ... from the library test", the value is the one asserted there **with its Evidence citation already in that test's header** (reviewed unit), and section 5.5 names the source that was opened and the value transcribed; where U4 could not trace a value to a source or an oracle, the row is **contract-only** with its reason in 5.5 and in the Evidence assumption register, never filled from the code (ASM-9). The tools marked `+L` are exercised by M10-M13, `+seed-required` by S-1.

| Tool | Backing unit | S (Schema+Binding) | D (delegation: input -> expected) | Evidence of the expected value |
|---|---|---|---|---|
| `adjust_vaf_for_purity` | ONCO-VAF-001 | S001 | D001: value sourced at U4 (B34) - see 5.5 for the source and the value - from the sourced assertions of the library test OncologyAnalyzer_CalculateVAF_Tests.cs, OncologyAnalyzer_EstimateCcf_Tests.cs | ONCO-VAF-001 Evidence datasets, cited in that test file header (ASM-9) |
| `analyze_complex_karyotype_peaks` | ONCO-PURITY-001 | S002 | D002: value sourced at U4 (B34) - see 5.5 for the source and the value - from the sourced assertions of the library test OncologyAnalyzer_CnaqcGeneralSubclonalPeaks_Tests.cs, OncologyAnalyzer_CnaqcBMixBootstrap_Tests.cs | ONCO-PURITY-001 Evidence datasets, cited in that test file header (ASM-9) |
| `analyze_fusion_breakpoint` | ONCO-FUSION-003 | S003 | D003: b 10, p 1 / b 10, p 0 -> InFrame / OutOfFrame | ONCO-FUSION-003 M2/M4 |
| `analyze_heterogeneity` | ONCO-HETERO-001 | S004 | D004: VAFs+CCFs example, k=2 -> MATH, H, subclones, subclonal fraction all match component derivations | tests/TestSpecs/ONCO-HETERO-001.md M10 (AnalyzeHeterogeneity aggregate) |
| `analyze_purity_peaks` | ONCO-PURITY-001 | S005 | D005: value sourced at U4 (B34) - see 5.5 for the source and the value - from the sourced assertions of the library test OncologyAnalyzer_AnalyzePurityPeaks_Tests.cs, OncologyAnalyzer_CnaqcBMixBootstrap_Tests.cs | ONCO-PURITY-001 Evidence datasets, cited in that test file header (ASM-9) |
| `analyze_subclonal_purity_peaks` | ONCO-PURITY-001 | S006 | D006: value sourced at U4 (B34) - see 5.5 for the source and the value - from the sourced assertions of the library test OncologyAnalyzer_CnaqcGeneralSubclonalPeaks_Tests.cs, OncologyAnalyzer_CnaqcBMixBootstrap_Tests.cs | ONCO-PURITY-001 Evidence datasets, cited in that test file header (ASM-9) |
| `annotate_cancer_variants` | ONCO-ANNOT-001 | S007 | D007: Mixed batch (A, C, common SNP, rare VUS) -> Tiers [I, II, IV, III], same order, count = 4 | tests/TestSpecs/ONCO-ANNOT-001.md M11 (`AnnotateCancerVariants` batch) |
| `ascat_genome_metrics` | ONCO-PLOIDY-001 | S008 | D008: value sourced at U4 (B34) - see 5.5 for the source and the value - from the sourced assertions of the library test OncologyAnalyzer_EstimatePloidy_Tests.cs, OncologyFinisherMetamorphicTests.cs | ONCO-PLOIDY-001 Evidence datasets, cited in that test file header (ASM-9) |
| `assess_actionability` | ONCO-ACTION-001 | S009 | D009: List of 3 variants -> 3 assessments, same order | tests/TestSpecs/ONCO-ACTION-001.md M10 (AssessActionability preserves order & count) |
| `assess_diagnostic_implications` (oncoTreeHandle variant WAITING) | ONCO-ACTION-001 | S010 | D010 (**transcribed at U4, ASM-9 closed**): implications [Dx3, Dx2, Dx1], tumorType null -> HighestLevel `Dx1`, 3 implications preserved; no implication -> `None` | Evidence S8: oncokb/oncokb `LevelUtils` `DIAGNOSTIC_LEVELS = [Dx3, Dx2, Dx1]` + `getHighestDiagnosticImplicationLevel` (opened 2026-12-23) |
| `assess_prognostic_implications` (oncoTreeHandle variant WAITING) | ONCO-ACTION-001 | S011 | D011 (**transcribed at U4, ASM-9 closed**): implications [Px3, Px2, Px1], tumorType null -> HighestLevel `Px1`, 3 implications preserved; no implication -> `None` | Evidence S8: oncokb/oncokb `LevelUtils` `PROGNOSTIC_LEVELS = [Px3, Px2, Px1]` + `getHighestPrognosticImplicationLevel` (opened 2026-12-23) |
| `assess_sample_actionability` | ONCO-ACTION-001 | S012 | D012 (**transcribed at U4, ASM-9 closed**): 3 rows (BRAF p.V600E Level1 twice, EGFR p.T790M R1 + Dx2 + Px1) -> HighestLevel `R1`, sensitive `Level1`, resistance `R1`, diagnostic `Dx2`, prognostic `Px1`, SensitiveVariantCount 1, ResistanceVariantCount 1, DiagnosticVariantCount 1, PrognosticVariantCount 1, VariantCount 3 (rows, not distinct variants) | Evidence S9: oncokb-annotator `AnnotatorCore.process_clinical_data` (opened 2026-12-23) |
| `assess_tumor_type_actionability` (oncoTreeHandle variant WAITING) | ONCO-ACTION-001 | S013 | D013: value sourced at U4 (B34) - see 5.5 for the source and the value - from the sourced assertions of the library test OncologyActionabilityFuzzTests.cs | ONCO-ACTION-001 Evidence datasets, cited in that test file header (ASM-9) |
| `autosomal_genome_length` | ONCO-CNA-002 | S014 | D014: `GetAutosomalGenomeLength` -> GRCh38 = 2,875,001,522; GRCh37 = 2,881,033,286 bp | tests/TestSpecs/ONCO-PLOIDY-001.md M16 (autosomal genome sums) |
| `autosome_lengths` | ONCO-CNA-002 | S015 | D015: `GetAutosomeLengths(GRCh38)` -> equals 22 UCSC hg38.chrom.sizes values exactly | tests/TestSpecs/ONCO-PLOIDY-001.md M14 (GRCh38 autosome table matches UCSC) |
| `bootstrap_signature_exposures` | ONCO-SIG-003 | S016 | D016: catalog [10], signatures [[1.0]], replicates 100, seed 42 -> point=mean=lower=upper=10 | ONCO-SIG-003 M1: Senkin 2021 |
| `build_battenberg_segments` | ONCO-ASCAT-001 | S017 | D017: value sourced at U4 (B34) - see 5.5 for the source and the value - from the sourced assertions of the library test OncologyAnalyzer_BattenbergCallSubclones_Tests.cs, OncologyAnalyzer_BattenbergBootstrap_Tests.cs | ONCO-ASCAT-001 Evidence datasets, cited in that test file header (ASM-9) |
| `build_fragment_size_profile` | ONCO-MRD-001 | S018 | D018: value sourced at U4 (B34) - see 5.5 for the source and the value - from the sourced assertions of the library test OncologyAnalyzer_DetectMRD_Tests.cs | ONCO-MRD-001 Evidence datasets, cited in that test file header (ASM-9) |
| `build_sbs96_catalog` | ONCO-SIG-001 | S019 | D019: value sourced at U4 (B34) - see 5.5 for the source and the value - from the sourced assertions of the library test OncologyAnalyzer_ClassifySbsContext_Tests.cs, OncologyProperties.cs | ONCO-SIG-001 Evidence datasets, cited in that test file header (ASM-9) |
| `bundled_abis_signature_matrix` | ONCO-IMMUNE-001 | S020 | D020: value sourced at U4 (B34) - see 5.5 for the source and the value - from the sourced assertions of the library test ImmuneAnalyzer_ImmuneInfiltration_Tests.cs | ONCO-IMMUNE-001 Evidence datasets, cited in that test file header (ASM-9) |
| `calculate_ith` | ONCO-HETERO-001 | S021 | D021: `CalculateITH(vafs, vafCutOff, minMutations=5)`: P1 no-op 0.075; P2 VAF = 0.075 kept; P3 4 retained → null / e -> 49.420000000000016; 74.129999999999967; null / 60.651818181818179; 85.614929577464792; nul | tests/TestSpecs/ONCO-HETERO-001.md M13 (maftools `math.score` filters (B24 F56)) |
| `calculate_ith_maftools` | ONCO-HETERO-001 | S022 | D022: VAFs {0.1..0.5}; {0.2,0.4,0.6,0.8}; {0.3,0.3,0.3} -> 49.42; 59.304; 0.0 | ONCO-HETERO-001 M1-M3: MATH, maftools |
| `calculate_tmb` | ONCO-TMB-001 | S023 | D023: mutationCount 11, targetRegionMb 1.1 -> 10.0 (Within 1e-10) | ONCO-TMB-001 M1: Chalmers 2017 (1.1 Mb panel) |
| `calculate_tmb_from_somatic_calls` | ONCO-TMB-001 | S024 | D024: 3 Somatic + 1 Germline + 1 NotDetected / 1.0 Mb -> 3.0 mut/Mb (only Somatic counted) | tests/TestSpecs/ONCO-TMB-001.md M10 (CalculateTMB from somatic calls) |
| `calculate_tmb_from_variants` | ONCO-TMB-001 | S025 | D025: 3 Somatic + 1 Germline + 1 NotDetected / 1.0 Mb -> 3.0 mut/Mb (only Somatic counted) | tests/TestSpecs/ONCO-TMB-001.md M10 (CalculateTMB from somatic calls) |
| `calibrate_invar_detection_threshold` | ONCO-MRD-001 | S026 | D026: value sourced at U4 (B34) - see 5.5 for the source and the value - from the sourced assertions of the library test OncologyAnalyzer_DetectMRD_Tests.cs | ONCO-MRD-001 Evidence datasets, cited in that test file header (ASM-9) |
| `call_battenberg_subclones` +seed-required | ONCO-ASCAT-001 | S027 | D027: value sourced at U4 (B34) - see 5.5 for the source and the value - from the sourced assertions of the library test OncologyAnalyzer_BattenbergCallSubclones_Tests.cs | ONCO-ASCAT-001 Evidence datasets, cited in that test file header (ASM-9) |
| `call_cfdna_variant_origin` | ONCO-CHIP-001 | S028 | D028: value sourced at U4 (B34) - see 5.5 for the source and the value - from the sourced assertions of the library test OncologyAnalyzer_FilterCHIP_Tests.cs | ONCO-CHIP-001 Evidence datasets, cited in that test file header (ASM-9) |
| `call_copy_number` | ONCO-CNA-001 | S029 | D029: log2 -2.0, -1.0, 0.0, 0.5849625 -> 0, 1, 2, 3 | ONCO-CNA-001 M1-M4: CNVkit absolute_threshold (opened) |
| `call_somatic_mutations` | ONCO-SOMATIC-001 | S030 | D030: tumor 25/100, normal 0/100; tumor 48/100, normal 50/100 -> Somatic (score 0.25); Germline | ONCO-SOMATIC-001 M1/M2: Saunders 2012; Benjamin 2019 |
| `call_somatic_mutations_mutect2` | ONCO-SOMATIC-001 | S031 | D031: value sourced at U4 (B34) - see 5.5 for the source and the value - from the sourced assertions of the library test OncologyAnalyzer_CallSomaticMutations_Tests.cs | ONCO-SOMATIC-001 Evidence datasets, cited in that test file header (ASM-9) |
| `call_variant_origin` | ONCO-CHIP-001 | S032 | D032: value sourced at U4 (B34) - see 5.5 for the source and the value - from the sourced assertions of the library test OncologyAnalyzer_FilterCHIP_Tests.cs | ONCO-CHIP-001 Evidence datasets, cited in that test file header (ASM-9) |
| `cfdna_exceeds_wbc_probability` | ONCO-CHIP-001 | S033 | D033: value sourced at U4 (B34) - see 5.5 for the source and the value - from the sourced assertions of the library test OncologyAnalyzer_FilterCHIP_Tests.cs, OncologyProperties.cs | ONCO-CHIP-001 Evidence datasets, cited in that test file header (ASM-9) |
| `chromosome_arm_lengths` | ONCO-CNA-002 | S034 | D034: value sourced at U4 (B34) - see 5.5 for the source and the value - from the sourced assertions of the library test OncologyAnalyzer_DetectFocalAmplifications_Tests.cs, OncologyFinisherMetamorphicTests.cs | ONCO-CNA-002 Evidence datasets, cited in that test file header (ASM-9) |
| `classify_actionability_level` | ONCO-ACTION-001 | S035 | D035: {3B, 2, 4} on one variant -> Returns Level2 (highest combined) | tests/TestSpecs/ONCO-ACTION-001.md M11 (ClassifyActionabilityLevel single highest) |
| `classify_artifact` | ONCO-ARTIFACT-001 | S036 | D036: C>T; G>T -> FfpeDeamination; OxoG | ONCO-ARTIFACT-001 M1/M3 |
| `classify_bethesda_panel` | ONCO-MSI-001 | S037 | D037: 1/5, 2/5, 0/5 -> MSI-L, MSI-H, MSS | ONCO-MSI-001: Boland 1998 |
| `classify_binding_affinity` | ONCO-MHC-001 | S038 | D038: ic50 10, 50, 200, 500 -> Strong, Weak, Weak, NonBinder (strict <) | ONCO-MHC-001 M1-M4: IEDB (50/500 nM, re-checked snippet) |
| `classify_binding_rank` | ONCO-MHC-001 | S039 | D039: value sourced at U4 (B34) - see 5.5 for the source and the value - from the sourced assertions of the library test OncologyAnalyzer_ClassifyMhcBinding_Tests.cs, OncologyProperties.cs | ONCO-MHC-001 Evidence datasets, cited in that test file header (ASM-9) |
| `classify_clonality` | ONCO-CLONAL-001 | S040 | D040: alt 300, total 300, CN 2, mult 1, purity 1.0 -> Clonal, ccf 0.999486 (Within 1e-6), P 1.0 | ONCO-CLONAL-001 M1: Landau 2013 |
| `classify_complex_rearrangement` | ONCO-SV-001 | S041 | D041: states 2,1 x11 (10 osc), 12 SVs -> Chromothripsis, 2 states | ONCO-SV-001 M4: Korbel&Campbell |
| `classify_copy_numbers` | ONCO-CNA-001 | S042 | D042: same four log2 -> DeepDeletion, Loss, Neutral, Gain | ONCO-CNA-001 M1-M4 |
| `classify_gene` | ONCO-DRIVER-001 | S043 | D043: 10 IDH1 missense at 132; 5 nonsense+2 frameshift+1 splice+2 missense -> Oncogene (frac 1.0); TumorSuppressor (0.80) | ONCO-DRIVER-001 M1/M2: Vogelstein 2013 |
| `classify_hrd_status` | ONCO-HRD-001 | S044 | D044: score 47 / 12 -> HrdHigh / HrdNegative (boundary 42 avoided, OQ-3) | ONCO-HRD-001 M3/M4; Telli 2016 |
| `classify_mhc_binding` | ONCO-MHC-001 | S045 | D045: value sourced at U4 (B34) - see 5.5 for the source and the value - from the sourced assertions of the library test OncologyAnalyzer_ClassifyMhcBinding_Tests.cs, OncologyProperties.cs | ONCO-MHC-001 Evidence datasets, cited in that test file header (ASM-9) |
| `classify_msi_status` | ONCO-MSI-001 | S046 | D046: score 0.20 / 0.16 -> MSI-High / not high | ONCO-MSI-001 M-cutoff: MSIsensor2 >=20% (opened) |
| `classify_mutational_process` | ONCO-SIG-004 | S047 | D047: SBS2 50, SBS13 30, SBS1 15, SBS4 5 -> SBS4 (0.05<0.06) not active; contributions raw/100 | ONCO-SIG-004 M1/M2: deconstructSigs 0.06 |
| `classify_sbs_context` | ONCO-SIG-001 | S048 | D048: A,C,A,A; T,G,T,A -> A[C>A]A; T[C>A]A | ONCO-SIG-001 M1/M4: COSMIC SBS96, SigProfiler |
| `classify_tmb` | ONCO-TMB-001 | S049 | D049: tmb 9.9 / 10.0 / 15.0 / 0 -> Low / High / High / Low | ONCO-TMB-001 M-boundary: FDA TMB-H >=10 mut/Mb (re-checked, snippet) |
| `classify_tmb_tier` | ONCO-TMB-001 | S050 | D050: tmb 3, 12, 25 -> Low (1-5), Intermediate (6-19), High (>=20) | ONCO-TMB-001 Evidence addendum 2026-12-23 (Goodman 2017 / FoundationOne bands) |
| `classify_variant_tier` | ONCO-ANNOT-001 | S051 | D051: level A; level C -> TierI; TierII | ONCO-ANNOT-001 M1/M3: Li 2017 |
| `classify_who_chip_driver` | ONCO-CHIP-001 | S052 | D052: value sourced at U4 (B34) - see 5.5 for the source and the value - from the sourced assertions of the library test OncologyAnalyzer_FilterCHIP_Tests.cs | ONCO-CHIP-001 Evidence datasets, cited in that test file header (ASM-9) |
| `clone_shannon_diversity` | ONCO-HETERO-001 | S053 | D053: `CalculateCloneShannonDiversity` on [0.6,0.3,0.1], [0.45,0.35,0.15,0.05], [0.7,0,0.3], [0.2,0.1,0.05] (unnorma -> 0.8979457248567798; 1.161120818283116; 0.6108643020548935; 0.9556998911125343; 1.386294361 | tests/TestSpecs/ONCO-HETERO-001.md M14 (Clone-frequency Shannon (B24 F57)) |
| `cluster_ccf_values` | ONCO-CCF-001 | S054 | D054: {1.0,0.98,0.96,0.50,0.48,0.52}, k 2 -> centroids {0.50, 0.98}; low = idx 3,4,5 | ONCO-CCF-001 derived Lloyd k=2 dataset |
| `compare_oncokb_levels` | ONCO-ACTION-001 | S055 | D055: R1 vs Level1; Level4 vs R2 -> R1 outranks 1; 4 outranks R2 | ONCO-ACTION-001 M1-M3: OncoKB HIGHEST_LEVEL |
| `count_copy_number_state_oscillations` | ONCO-SV-001 | S056 | D056: [2,2,2,2]; [2,3,4,5,6]; 2,1,2,...(11 seg) -> 0; 4; 10 | ONCO-SV-001 M1-M3: Magrangeas 2011 |
| `count_hla_unique_reads` | ONCO-HLA-001 | S057 | D057: value sourced at U4 (B34) - see 5.5 for the source and the value - from the sourced assertions of the library test OncologyAnalyzer_HlaAlleleLoss_Tests.cs | ONCO-HLA-001 Evidence datasets, cited in that test file header (ASM-9) |
| `ctdna_detection_probability` | ONCO-MRD-001 | S058 | D058: (15000, 0.001, 1); (1000, 0.001, 1); (1000, 0.001, 10) -> 0.99999969409; 0.6321205588; 0.9999546 | ONCO-CTDNA-001 M1-M3: p=1-e^(-n d k) |
| `ctdna_mean_vaf` | ONCO-CTDNA-001 | S059 | D059: reporters (alt 5/100, 30/100, 1/100) -> mean = (0.05+0.30+0.01)/3 = 0.12 | tests/TestSpecs/ONCO-CTDNA-001.md M9 (CalculateMeanVaf) |
| `ctdna_tumor_fraction` | ONCO-CTDNA-001 | S060 | D060: two clonal het SNVs VAF 0.10 & 0.20 (mean 0.15) -> TF = 0.30 | tests/TestSpecs/ONCO-CTDNA-001.md M7 (CalculateTumorFraction = 2×mean VAF) |
| `deconstruct_ziggurat` | ONCO-CNA-002 | S061 | D061: value sourced at U4 (B34) - see 5.5 for the source and the value - from the sourced assertions of the library test OncologyAnalyzer_ZigguratDeconstruction_Tests.cs, OncologyFinisherMetamorphicTests.cs | ONCO-CNA-002 Evidence datasets, cited in that test file header (ASM-9) |
| `deconvolute_immune_cells` +L (limitation) | ONCO-IMMUNE-001 | S062 | D062: see L-1..L-4 (Strict: error; Moderate: the library value from ONCO-IMMUNE-001 MUST row) | Evidence D6 + ONCO-IMMUNE-001 M-rows |
| `deconvolute_immune_cells_nusvr` +L (limitation) | ONCO-IMMUNE-001 | S063 | D063: see L-1..L-4 (Strict: error; Moderate: the library value from ONCO-IMMUNE-001 MUST row) | Evidence D6 + ONCO-IMMUNE-001 M-rows |
| `default_propagation_level` | ONCO-ACTION-001 | S064 | D064 (**transcribed at U4, ASM-9 closed**): (1\|2\|3A, Solid, Solid) -> `Level3B`; (4, Solid, Solid) -> `None`; (1, Solid, Liquid) / (1, Liquid, Liquid) / (1, Unknown, Solid) -> `None` | Evidence S8: oncokb/oncokb `LevelUtils.getDefaultPropagationLevelByTumorForm` (opened 2026-12-23) |
| `derive_mutation_multiplicity` | ONCO-ASCAT-001 | S065 | D065: VAF=0.40 from m=1, CN=2(1+1), ρ=0.80 -> DeriveMultiplicity = 1 | tests/TestSpecs/ONCO-ASCAT-001.md M5 (Multiplicity m=1 recovered) |
| `detect_focal_amplification_events` | ONCO-CNA-002 | S066 | D066: value sourced at U4 (B34) - see 5.5 for the source and the value - from the sourced assertions of the library test OncologyAnalyzer_ZigguratDeconstruction_Tests.cs | ONCO-CNA-002 Evidence datasets, cited in that test file header (ASM-9) |
| `detect_focal_amplifications` | ONCO-CNA-002 | S067 | D067: M1..M4 segments of ONCO-CNA-002 -> only the 17q segment | ONCO-CNA-002 M1-M4 |
| `detect_fusions` | ONCO-FUSION-001 | S068 | D068: EML4-ALK split 3+2, disc 4; NCOA4-RET split 0, disc 4 -> detected total 9; rejected (4<5) | ONCO-FUSION-001 M1/M3 |
| `detect_hla_loh` | ONCO-HLA-001 | S069 | D069: value sourced at U4 (B34) - see 5.5 for the source and the value - from the sourced assertions of the library test OncologyAnalyzer_HlaAnalysis_Tests.cs, OncologyProperties.cs | ONCO-HLA-001 Evidence datasets, cited in that test file header (ASM-9) |
| `detect_homozygous_deletions` | ONCO-CNA-003 | S070 | D070: segments log2 -2.0, -0.5, 0.0, 0.5, 1.0 -> only the -2.0 segment | ONCO-CNA-003 M1-M4 |
| `detect_hrd` | ONCO-HRD-001 | S071 | D071 (**re-assigned at U4**: this tool is the *segments* overload, so the (20,15,12) row belongs to D072): DetectHRD(segments, tai 4, lst 3) on the ONCO-LOH-001 seven-segment dataset == DetectHRD(HrdComponents(DetectLOH(segments).Score, 4, 3)) -> LOH 1, Score 8, HrdNegative | tests/TestSpecs/ONCO-HRD-001.md M11 (Two-path consistency); ONCO-LOH-001 Evidence "Test Datasets" |
| `detect_hrd_from_components` | ONCO-HRD-001 | S072 | D072: loh 5, tai 4, lst 3 -> sum 12, HrdNegative (ONCO-HRD-001 M2); loh 20, tai 15, lst 12 -> sum 47, HrdHigh, components preserved (**moved here from D071 at U4**) | ONCO-HRD-001 M2 and M8 (End-to-end high) |
| `detect_loh` | ONCO-LOH-001 | S073 | D073 (**re-assigned at U4**: the two-path row belongs to D071): the ONCO-LOH-001 seven-segment dataset -> Score 1 and one region chr1 0-20 Mb (length 20 Mb) | tests/TestSpecs/ONCO-LOH-001.md M1/C2; ONCO-LOH-001 Evidence "Test Datasets" |
| `detect_mrd` | ONCO-MRD-001 | S074 | D074: 3 markers, 2 with alt reads -> MRD-positive, detected 2 | ONCO-MRD-001 M1 |
| `detect_msi` | ONCO-MSI-001 | S075 | D075: 25 flags, 5 true -> score 0.20, high | ONCO-MSI-001 M1 + MSIsensor2 |
| `detect_oxog_artifacts` | ONCO-ARTIFACT-001 | S076 | D076: variant set with one G>T at GIV 2.0 -> that variant flagged OxoG | tests/TestSpecs/ONCO-ARTIFACT-001.md M10 (DetectOxoGArtifacts) |
| `detect_whole_genome_doubling` | ONCO-PLOIDY-001 | S077 | D077: value sourced at U4 (B34) - see 5.5 for the source and the value - from the sourced assertions of the library test OncologyAnalyzer_EstimatePloidy_Tests.cs | ONCO-PLOIDY-001 Evidence datasets, cited in that test file header (ASM-9) |
| `detect_whole_genome_doubling_supplied_length` | ONCO-PLOIDY-001 | S078 | D078: value sourced at U4 (B34) - see 5.5 for the source and the value - from the sourced assertions of the library test OncologyAnalyzer_EstimatePloidy_Tests.cs, OncologyProperties.cs | ONCO-PLOIDY-001 Evidence datasets, cited in that test file header (ASM-9) |
| `estimate_ccf` | ONCO-CCF-001 | S079 | D079: vaf 0.40, purity 0.80, tumorCopyNumber 2, multiplicity 1; vaf 0.20 (same) -> ccf 1.0; 0.5 (hand derivation of CCF=f(rho*N_T+2(1-rho))/(rho*m)) | ONCO-CCF-001 M1/M2 (derivation reproduced in Evidence D4) |
| `estimate_context_backgrounds` | ONCO-MRD-001 | S080 | D080: value sourced at U4 (B34) - see 5.5 for the source and the value - from the sourced assertions of the library test OncologyAnalyzer_DetectMRD_Tests.cs | ONCO-MRD-001 Evidence datasets, cited in that test file header (ASM-9) |
| `estimate_hla_allele_loss` | ONCO-HLA-001 | S081 | D081: value sourced at U4 (B34) - see 5.5 for the source and the value - from the sourced assertions of the library test OncologyAnalyzer_HlaAlleleLoss_Tests.cs | ONCO-HLA-001 Evidence datasets, cited in that test file header (ASM-9) |
| `estimate_immune_infiltration` | ONCO-IMMUNE-001 | S082 | D082: `EstimateInfiltration({})` -> ImmuneScore=0, StromalScore=0, TumorPurity=cos(a) | tests/TestSpecs/ONCO-IMMUNE-001.md M1 (Empty expression → zero scores) |
| `estimate_invar_signal` | ONCO-MRD-001 | S083 | D083: value sourced at U4 (B34) - see 5.5 for the source and the value - from the sourced assertions of the library test OncologyAnalyzer_DetectMRD_Tests.cs | ONCO-MRD-001 Evidence datasets, cited in that test file header (ASM-9) |
| `estimate_invar_signal_with_size` | ONCO-MRD-001 | S084 | D084: value sourced at U4 (B34) - see 5.5 for the source and the value - from the sourced assertions of the library test OncologyAnalyzer_DetectMRD_Tests.cs | ONCO-MRD-001 Evidence datasets, cited in that test file header (ASM-9) |
| `estimate_locus_background` | ONCO-MRD-001 | S085 | D085: value sourced at U4 (B34) - see 5.5 for the source and the value - from the sourced assertions of the library test OncologyAnalyzer_DetectMRD_Tests.cs | ONCO-MRD-001 Evidence datasets, cited in that test file header (ASM-9) |
| `estimate_oxidative_damage` | ONCO-ARTIFACT-001 | S086 | D086: value sourced at U4 (B34) - see 5.5 for the source and the value - from the sourced assertions of the library test OncologyAnalyzer_FilterArtifacts_Tests.cs | ONCO-ARTIFACT-001 Evidence datasets, cited in that test file header (ASM-9) |
| `estimate_purity` | ONCO-PURITY-001 | S087 | D087: value sourced at U4 (B34) - see 5.5 for the source and the value - from the sourced assertions of the library test OncologyAnalyzer_EstimatePurity_Tests.cs, OncologyProperties.cs | ONCO-PURITY-001 Evidence datasets, cited in that test file header (ASM-9) |
| `estimate_purity_from_vaf` | ONCO-PURITY-001 | S088 | D088: vaf 0.30 -> 0.60 (rho = 2*VAF) | ONCO-PURITY-001 M1: CNAqc 60%/30% example |
| `estimate_purity_from_vaf_list` | ONCO-PURITY-001 | S089 | D089: VAFs 0.10, 0.15, 0.30 -> median purity 0.30 | ONCO-PURITY-001 M4 |
| `estimate_tumor_ploidy` | ONCO-PLOIDY-001 | S090 | D090: CN 2 (1:1)/4 (2:2)/3 (2:1) over 100/100/50 Mb -> 3.0 | ONCO-PLOIDY-001 M1: length-weighted mean |
| `estimate_tumor_purity_from_estimate_score` +L (limitation) | ONCO-IMMUNE-001 | S091 | D091: see L-1..L-4 (Strict: error; Moderate: the library value from ONCO-IMMUNE-001 MUST row) | Evidence D6 + ONCO-IMMUNE-001 M-rows |
| `evaluate_purity_ploidy` | ONCO-ASCAT-001 | S092 | D092: value sourced at U4 (B34) - see 5.5 for the source and the value - from the sourced assertions of the library test OncologyAnalyzer_AscatDerivation_Tests.cs, OncologyAnalyzer_AscatSexChromosome_Tests.cs | ONCO-ASCAT-001 Evidence datasets, cited in that test file header (ASM-9) |
| `evaluate_purity_ploidy_from_aspcf` | ONCO-ASCAT-001 | S093 | D093: value sourced at U4 (B34) - see 5.5 for the source and the value - from the sourced assertions of the library test OncologyAnalyzer_AscatGermlineHomozygous_Tests.cs, OncologyAnalyzer_AscatSexChromosome_Tests.cs | ONCO-ASCAT-001 Evidence datasets, cited in that test file header (ASM-9) |
| `exclude_sample_mutant_molecules` | ONCO-MRD-001 | S094 | D094: value sourced at U4 (B34) - see 5.5 for the source and the value - from the sourced assertions of the library test OncologyAnalyzer_DetectMRD_Tests.cs | ONCO-MRD-001 Evidence datasets, cited in that test file header (ASM-9) |
| `expected_mutant_molecules` | ONCO-MRD-001 | S095 | D095: value sourced at U4 (B34) - see 5.5 for the source and the value - from the sourced assertions of the library test OncologyAnalyzer_CtDnaAnalysis_Tests.cs, OncologyProperties.cs | ONCO-MRD-001 Evidence datasets, cited in that test file header (ASM-9) |
| `expression_signature_score` | ONCO-EXPR-001 | S096 | D096: value sourced at U4 (B34) - see 5.5 for the source and the value - from the sourced assertions of the library test OncologyAnalyzer_IdentifyOutlierGenes_Tests.cs, OncologyProperties.cs | ONCO-EXPR-001 Evidence datasets, cited in that test file header (ASM-9) |
| `expression_z_score` | ONCO-EXPR-001 | S097 | D097: value 10 / 4 / -1, cohort {2,2,4,6,6} -> 3.0 / 0.0 / -2.5 (sample SD n-1) | ONCO-EXPR-001 M1-M4 |
| `extract_signatures` | ONCO-SIG-001 | S098 | D098: value sourced at U4 (B34) - see 5.5 for the source and the value - from the sourced assertions of the library test OncologyAnalyzer_ExtractSignatures_Tests.cs, OncologyAnalyzer_SelectRank_Tests.cs | ONCO-SIG-001 Evidence datasets, cited in that test file header (ASM-9) |
| `filter_artifacts` | ONCO-ARTIFACT-001 | S099 | D099: FFPE C>T artifact + real A>G variant -> only A>G kept; result ⊆ input | tests/TestSpecs/ONCO-ARTIFACT-001.md M11 (FilterArtifacts removes) |
| `filter_chip` | ONCO-CHIP-001 | S100 | D100: EGFR variant present in matched WBC -> removed | tests/TestSpecs/ONCO-CHIP-001.md M8 (FilterCHIP removes WBC-matched) |
| `filter_germline_variants` | ONCO-SOMATIC-001 | S101 | D101: the two variants above -> only the somatic one is returned | ONCO-SOMATIC-001 M1/M2 |
| `find_hla_mismatch_sites` | ONCO-HLA-001 | S102 | D102: value sourced at U4 (B34) - see 5.5 for the source and the value - from the sourced assertions of the library test OncologyAnalyzer_HlaAlleleLoss_Tests.cs | ONCO-HLA-001 Evidence datasets, cited in that test file header (ASM-9) |
| `fit_binomial_mixture` +seed-required | ONCO-PURITY-001 | S103 | D103: value sourced at U4 (B34) - see 5.5 for the source and the value - from the sourced assertions of the library test OncologyAnalyzer_CnaqcBMixBootstrap_Tests.cs | ONCO-PURITY-001 Evidence datasets, cited in that test file header (ASM-9) |
| `fit_purity_ploidy` | ONCO-ASCAT-001 | S104 | D104: segments synthesised from rho 0.80, psi 2.2 (ONCO-ASCAT-001 M2) -> purity 0.80, ploidy 2.2 | ONCO-ASCAT-001 M2 |
| `fit_purity_ploidy_from_aspcf` | ONCO-ASCAT-001 | S105 | D105: value sourced at U4 (B34) - see 5.5 for the source and the value - from the sourced assertions of the library test OncologyAnalyzer_AscatGermlineHomozygous_Tests.cs, OncologyAnalyzer_AscatSexChromosome_Tests.cs | ONCO-ASCAT-001 Evidence datasets, cited in that test file header (ASM-9) |
| `fit_signatures` | ONCO-SIG-002 | S106 | D106: non-degenerate catalog/signatures -> result[j].PointEstimate == FitSignatures(observed).Exposures[j] | tests/TestSpecs/ONCO-SIG-003.md M4 (Point estimate equals observed NNLS fit) |
| `fit_subclonal_copy_number` | ONCO-ASCAT-001 | S107 | D107: value sourced at U4 (B34) - see 5.5 for the source and the value - from the sourced assertions of the library test OncologyAnalyzer_AscatDerivation_Tests.cs, OncologyAscatClonalityProperties.cs | ONCO-ASCAT-001 Evidence datasets, cited in that test file header (ASM-9) |
| `fit_subclonal_copy_number_bootstrap` +seed-required | ONCO-ASCAT-001 | S108 | D108: value sourced at U4 (B34) - see 5.5 for the source and the value - from the sourced assertions of the library test OncologyAnalyzer_BattenbergCallSubclones_Tests.cs, OncologyAnalyzer_BattenbergBootstrap_Tests.cs | ONCO-ASCAT-001 Evidence datasets, cited in that test file header (ASM-9) |
| `fit_subclonal_copy_number_snp_test` | ONCO-ASCAT-001 | S109 | D109: value sourced at U4 (B34) - see 5.5 for the source and the value - from the sourced assertions of the library test OncologyAnalyzer_AscatDerivation_Tests.cs, OncologyAnalyzer_BattenbergPhasedSegmentation_Tests.cs | ONCO-ASCAT-001 Evidence datasets, cited in that test file header (ASM-9) |
| `fusion_annotation` | ONCO-FUSION-002 | S110 | D110: BCR, ABL1; ABL1, BCR -> "BCR::ABL1"; "ABL1::BCR" | ONCO-FUSION-002 M1/M2 |
| `fusion_is_in_frame` | ONCO-FUSION-001 | S111 | D111: (9,0); (10,0) -> true; false ((b-p)%3==0) | ONCO-FUSION-003 M1/M4: AGFusion frame rule |
| `fusion_total_support` | ONCO-FUSION-001 | S112 | D112: split1 3, split2 2, disc 4 -> 9 | ONCO-FUSION-001 M1 |
| `generate_neoantigen_peptides` | ONCO-NEO-001 | S113 | D113: ONCO-NEO-001 M2 protein, Y5C, default range -> 35 peptides; first 8-mer MKTACIAK / WT MKTAYIAK | ONCO-NEO-001 M2/M3 |
| `get_cosmic_annotation` | ONCO-ANNOT-001 | S114 | D114: (no catalog hit) -> null | ONCO-ANNOT-001 (read at U4) |
| `get_mutational_process` | ONCO-SIG-004 | S115 | D115: GetMutationalProcess for SBS1,SBS5,SBS2,SBS13,SBS4,SBS7a,SBS6,SBS15,SBS20,SBS26 -> Aging,Aging,APOBEC,APOBEC,Tobacco,UV,MMR,MMR,MMR,MMR | tests/TestSpecs/ONCO-SIG-004.md M9 (Process lookup (each etiology)) |
| `get_therapy_recommendations` | ONCO-ACTION-001 | S116 | D116: value sourced at U4 (B34) - see 5.5 for the source and the value - from the sourced assertions of the library test OncologyAnalyzer_AssessActionability_Tests.cs, OncologyProperties.cs | ONCO-ACTION-001 Evidence datasets, cited in that test file header (ASM-9) |
| `giv_score` | ONCO-ARTIFACT-001 | S117 | D117: value sourced at U4 (B34) - see 5.5 for the source and the value - from the sourced assertions of the library test OncologyAnalyzer_FilterArtifacts_Tests.cs, OncologyProperties.cs | ONCO-ARTIFACT-001 Evidence datasets, cited in that test file header (ASM-9) |
| `haploid_genome_equivalents` | ONCO-MRD-001 | S118 | D118: 1 ng -> 1000/3.3 = 303.0303… GE | tests/TestSpecs/ONCO-CTDNA-001.md M10 (HaploidGenomeEquivalents from ng) |
| `hrd_loh_score` | ONCO-HRD-001 | S119 | D119: ONCO-LOH-001 synthetic 7-segment dataset -> 1 | ONCO-LOH-001 M1: scarHRD calc.hrd rule |
| `hrd_lst_score` | ONCO-HRD-001 | S120 | D120: value sourced at U4 (B34) - see 5.5 for the source and the value - from the sourced assertions of the library test OncologyAnalyzer_CalculateHRDScore_Tests.cs | ONCO-HRD-001 Evidence datasets, cited in that test file header (ASM-9) |
| `hrd_score` | ONCO-HRD-001 | S121 | D121: loh 20, tai 15, lst 12 -> 47 | ONCO-HRD-001 M1: Telli 2016 (unweighted sum) |
| `hrd_tai_score` | ONCO-HRD-001 | S122 | D122: value sourced at U4 (B34) - see 5.5 for the source and the value - from the sourced assertions of the library test OncologyAnalyzer_CalculateHRDScore_Tests.cs | ONCO-HRD-001 Evidence datasets, cited in that test file header (ASM-9) |
| `identify_amplified_oncogenes_by_arm` | ONCO-CNA-002 | S123 | D123: value sourced at U4 (B34) - see 5.5 for the source and the value - from the sourced assertions of the library test OncologyAnalyzer_DetectFocalAmplifications_Tests.cs, OncologyProperties.cs | ONCO-CNA-002 Evidence datasets, cited in that test file header (ASM-9) |
| `identify_amplified_oncogenes_by_region` | ONCO-CNA-002 | S124 | D124: value sourced at U4 (B34) - see 5.5 for the source and the value - from the sourced assertions of the library test OncologyAnalyzer_DetectFocalAmplifications_Tests.cs, OncologyProperties.cs | ONCO-CNA-002 Evidence datasets, cited in that test file header (ASM-9) |
| `identify_branch_mutations` | ONCO-PHYLO-001 | S125 | D125: value sourced at U4 (B34) - see 5.5 for the source and the value - from the sourced assertions of the library test OncologyAnalyzer_ReconstructPhylogenyClusterSummaries_Tests.cs, OncologyAnalyzer_ReconstructPhylogeny_Tests.cs | ONCO-PHYLO-001 Evidence datasets, cited in that test file header (ASM-9) |
| `identify_chip_variants` | ONCO-CHIP-001 | S126 | D126: DNMT3A 0.05; DNMT3A 0.01; EGFR 0.30; TET2 0.02 -> flagged; not; not; flagged (>=0.02) | ONCO-CHIP-001 M1-M4: Steensma 2015 |
| `identify_clonal_mutations` | ONCO-CLONAL-001 | S127 | D127: CCFs from the case above -> indices of the high cluster 0,1,2 | ONCO-CLONAL-001 / PMC7867630 |
| `identify_deleted_tumor_suppressors_by_arm` | ONCO-CNA-003 | S128 | D128: value sourced at U4 (B34) - see 5.5 for the source and the value - from the sourced assertions of the library test OncologyAnalyzer_DetectHomozygousDeletions_Tests.cs, OncologyProperties.cs | ONCO-CNA-003 Evidence datasets, cited in that test file header (ASM-9) |
| `identify_deleted_tumor_suppressors_by_region` | ONCO-CNA-003 | S129 | D129: value sourced at U4 (B34) - see 5.5 for the source and the value - from the sourced assertions of the library test OncologyAnalyzer_DetectHomozygousDeletions_Tests.cs, OncologyProperties.cs | ONCO-CNA-003 Evidence datasets, cited in that test file header (ASM-9) |
| `identify_driver_mutations` | ONCO-DRIVER-001 | S130 | D130: mixed driver + non-driver variants -> returns only variants in driver genes; ⊆ input | tests/TestSpecs/ONCO-DRIVER-001.md M7 (IdentifyDriverMutations subset) |
| `identify_expression_outliers` | ONCO-EXPR-001 | S131 | D131: IdentifyOutlierGenes, gene z=3.0, thr=2 -> outlier, Over | tests/TestSpecs/ONCO-EXPR-001.md M5 (outlier classify — over) |
| `identify_trunk_mutations` | ONCO-PHYLO-001 | S132 | D132: tree of ONCO-PHYLO-001 M2 -> {A} | ONCO-PHYLO-001 M4 |
| `identify_who_chip_drivers` | ONCO-CHIP-001 | S133 | D133: value sourced at U4 (B34) - see 5.5 for the source and the value - from the sourced assertions of the library test OncologyAnalyzer_FilterCHIP_Tests.cs | ONCO-CHIP-001 Evidence datasets, cited in that test file header (ASM-9) |
| `infer_subclones` | ONCO-HETERO-001 | S134 | D134: value sourced at U4 (B34) - see 5.5 for the source and the value - from the sourced assertions of the library test OncologyAnalyzer_EstimateCcf_Tests.cs, OncologyAnalyzer_AnalyzeHeterogeneity_Tests.cs | ONCO-HETERO-001 Evidence datasets, cited in that test file header (ASM-9) |
| `integrated_mutant_allele_fraction` | ONCO-MRD-001 | S135 | D135: value sourced at U4 (B34) - see 5.5 for the source and the value - from the sourced assertions of the library test OncologyAnalyzer_DetectMRD_Tests.cs | ONCO-MRD-001 Evidence datasets, cited in that test file header (ASM-9) |
| `is_canonical_chip_gene` | ONCO-CHIP-001 | S136 | D136: value sourced at U4 (B34) - see 5.5 for the source and the value - from the sourced assertions of the library test OncologyAnalyzer_FilterCHIP_Tests.cs, OncologyProperties.cs | ONCO-CHIP-001 Evidence datasets, cited in that test file header (ASM-9) |
| `is_ctdna_detected` | ONCO-MRD-001 | S137 | D137: n=15000, d=0.001, k=1, thr=0.95 -> true (λ=15≥1, p≈1≥0.95) | tests/TestSpecs/ONCO-CTDNA-001.md M5 (IsCtDnaDetected above LoD) |
| `is_focal_amplification` | ONCO-CNA-002 | S138 | D138: 17q arm 1e6 seg 5e5 log2 1.0; 11q seg 9.8e5 -> true; false (strict <0.98) | ONCO-CNA-002 M1/M3: GISTIC2 broad_len_cutoff |
| `is_homozygous_deletion` | ONCO-CNA-003 | S139 | D139: log2 -2.0; -0.5 -> true; false | ONCO-CNA-003 M1/M2 |
| `is_invar_contamination_risk` | ONCO-MRD-001 | S140 | D140: value sourced at U4 (B34) - see 5.5 for the source and the value - from the sourced assertions of the library test OncologyAnalyzer_DetectMRD_Tests.cs | ONCO-MRD-001 Evidence datasets, cited in that test file header (ASM-9) |
| `is_mrd_variant_detected` | ONCO-MRD-001 | S141 | D141: value sourced at U4 (B34) - see 5.5 for the source and the value - from the sourced assertions of the library test OncologyAnalyzer_DetectMRD_Tests.cs, OncologyMrdFuzzTests.cs | ONCO-MRD-001 Evidence datasets, cited in that test file header (ASM-9) |
| `is_standard_care_level` | ONCO-ACTION-001 | S142 | D142: value sourced at U4 (B34) - see 5.5 for the source and the value - from the sourced assertions of the library test OncologyAnalyzer_AssessActionability_Tests.cs, OncologyProperties.cs | ONCO-ACTION-001 Evidence datasets, cited in that test file header (ASM-9) |
| `is_valid_peptide_length` | ONCO-MHC-001 | S143 | D143: value sourced at U4 (B34) - see 5.5 for the source and the value - from the sourced assertions of the library test OncologyAnalyzer_ClassifyMhcBinding_Tests.cs, OncologyProperties.cs | ONCO-MHC-001 Evidence datasets, cited in that test file header (ASM-9) |
| `learn_read_orientation_model` | ONCO-ARTIFACT-001 | S144 | D144: value sourced at U4 (B34) - see 5.5 for the source and the value - from the sourced assertions of the library test OncologyAnalyzer_FilterArtifacts_Tests.cs | ONCO-ARTIFACT-001 Evidence datasets, cited in that test file header (ASM-9) |
| `list_sbs96_channels` | ONCO-SIG-001 | S145 | D145: (none) -> 96 distinct channels incl. A[C>A]A | ONCO-SIG-001: COSMIC SBS96 |
| `log2_ratio_to_copy_number` | ONCO-CNA-001 | S146 | D146: log2 1.0, ploidy 2 -> 4.0 | ONCO-CNA-001: CNVkit n = ploidy*2^log2 (opened) |
| `loh_fraction` | ONCO-LOH-001 | S147 | D147: chr1: (0–20M minor0)+(20M–60M minor1) -> 20M/60M = 0.3333333333 | tests/TestSpecs/ONCO-LOH-001.md M8 (CalculateLOHFraction partial) |
| `mask_high_copy_number_segments` | ONCO-ASCAT-001 | S148 | D148: value sourced at U4 (B34) - see 5.5 for the source and the value - from the sourced assertions of the library test OncologyAnalyzer_BattenbergMergeMask_Tests.cs | ONCO-ASCAT-001 Evidence datasets, cited in that test file header (ASM-9) |
| `match_cancer_hotspots` | ONCO-DRIVER-001 | S149 | D149: variant at a (gene,pos) in hotspot set -> returns true | tests/TestSpecs/ONCO-DRIVER-001.md M5 (MatchCancerHotspots hit) |
| `match_known_fusions` | ONCO-FUSION-002 | S150 | D150: EML4->ALK, known {"EML4::ALK"}; known {"ALK::EML4"} -> matched; not matched | ONCO-FUSION-002 M3/M4 |
| `match_to_reference_signatures` | ONCO-SIG-001 | S151 | D151: value sourced at U4 (B34) - see 5.5 for the source and the value - from the sourced assertions of the library test OncologyAnalyzer_SelectRank_Tests.cs | ONCO-SIG-001 Evidence datasets, cited in that test file header (ASM-9) |
| `merge_battenberg_segments` | ONCO-ASCAT-001 | S152 | D152: value sourced at U4 (B34) - see 5.5 for the source and the value - from the sourced assertions of the library test OncologyAnalyzer_BattenbergMergeMask_Tests.cs | ONCO-ASCAT-001 Evidence datasets, cited in that test file header (ASM-9) |
| `mhcflurry_predict_ic50` (handle: WAITING ON MCP-WORKSPACE-001) | ONCO-MHC-001 | S153 | D153: value sourced at U4 (B34) - see 5.5 for the source and the value - from the sourced assertions of the library test MhcflurryAffinityPredictor_PredictIc50_Tests.cs, OncologyMetamorphicTests.cs | ONCO-MHC-001 Evidence datasets, cited in that test file header (ASM-9) |
| `mhcflurry_pseudosequence` | ONCO-MHC-001 | S154 | D154: GetPseudosequence("HLA-A\*02:01") / ("HLA-B\*07:02") -> `YFAMYGEKVAHTHVDTLYGVRYDHYYTWAVLAYTWYA` / `YYSEYRNIYAQTDESNLYGLSYDDYYTWAERAYEWYA` (37 res) | tests/TestSpecs/ONCO-MHC-001.md MF3 (Bundled pseudosequence lookup) |
| `msi_score` | ONCO-MSI-001 | S155 | D155: unstable 5, total 25 -> 0.20 | ONCO-MSI-001 M1: MSIsensor2 README (opened) |
| `mutect2_normal_log10_odds` | ONCO-SOMATIC-001 | S156 | D156: value sourced at U4 (B34) - see 5.5 for the source and the value - from the sourced assertions of the library test OncologyAnalyzer_CallSomaticMutations_Tests.cs | ONCO-SOMATIC-001 Evidence datasets, cited in that test file header (ASM-9) |
| `mutect2_tumor_log10_odds` | ONCO-SOMATIC-001 | S157 | D157: value sourced at U4 (B34) - see 5.5 for the source and the value - from the sourced assertions of the library test OncologyAnalyzer_CallSomaticMutations_Tests.cs | ONCO-SOMATIC-001 Evidence datasets, cited in that test file header (ASM-9) |
| `parse_hla_allele` | ONCO-HLA-001 | S158 | D158: HLA-A*02:01; HLA-A*24:02:01:02L -> gene A fields 02,01; suffix L | ONCO-HLA-001 M1/M4 |
| `parse_hla_allele_group` | ONCO-HLA-001 | S159 | D159: value sourced at U4 (B34) - see 5.5 for the source and the value - from the sourced assertions of the library test OncologyAnalyzer_HlaAnalysis_Tests.cs | ONCO-HLA-001 Evidence datasets, cited in that test file header (ASM-9) |
| `passes_both_strands_filter` | ONCO-MRD-001 | S160 | D160: value sourced at U4 (B34) - see 5.5 for the source and the value - from the sourced assertions of the library test OncologyAnalyzer_DetectMRD_Tests.cs | ONCO-MRD-001 Evidence datasets, cited in that test file header (ASM-9) |
| `predict_and_classify_smm` +L (limitation) | ONCO-MHC-001 | S161 | D161: see L-1..L-4 (Strict: error; Moderate: the library value from ONCO-MHC-001 MUST row) | Evidence D6 + ONCO-MHC-001 M-rows |
| `predict_binding_half_life_bimas` +L (limitation) | ONCO-MHC-001 | S162 | D162: see L-1..L-4 (Strict: error; Moderate: the library value from ONCO-MHC-001 MUST row) | Evidence D6 + ONCO-MHC-001 M-rows |
| `predict_fusion_protein` | ONCO-FUSION-003 | S163 | D163: value sourced at U4 (B34) - see 5.5 for the source and the value - from the sourced assertions of the library test OncologyAnalyzer_AnalyzeBreakpoint_Tests.cs, OncologyProperties.cs | ONCO-FUSION-003 Evidence datasets, cited in that test file header (ASM-9) |
| `predict_ic50_smm` +L (limitation) | ONCO-MHC-001 | S164 | D164: see L-1..L-4 (Strict: error; Moderate: the library value from ONCO-MHC-001 MUST row) | Evidence D6 + ONCO-MHC-001 M-rows |
| `read_orientation_artifact_probability` | ONCO-ARTIFACT-001 | S165 | D165: value sourced at U4 (B34) - see 5.5 for the source and the value - from the sourced assertions of the library test OncologyAnalyzer_FilterArtifacts_Tests.cs | ONCO-ARTIFACT-001 Evidence datasets, cited in that test file header (ASM-9) |
| `reconstruct_phylogeny` | ONCO-PHYLO-001 | S166 | D166: single sample CCF A 1.0, B 0.6, C 0.3 -> edges Normal->A, A->B, A->C | ONCO-PHYLO-001 M1: Popic 2015 / lichee.jar |
| `reconstruct_phylogeny_from_cluster_summaries` | ONCO-PHYLO-001 | S167 | D167: value sourced at U4 (B34) - see 5.5 for the source and the value - from the sourced assertions of the library test OncologyAnalyzer_ReconstructPhylogenyClusterSummaries_Tests.cs | ONCO-PHYLO-001 Evidence datasets, cited in that test file header (ASM-9) |
| `reconstruct_signature_catalog` | ONCO-SIG-002 | S168 | D168: value sourced at U4 (B34) - see 5.5 for the source and the value - from the sourced assertions of the library test OncologyAnalyzer_FitSignatures_Tests.cs, OncologyProperties.cs | ONCO-SIG-002 Evidence datasets, cited in that test file header (ASM-9) |
| `score_driver_potential` | ONCO-DRIVER-001 | S169 | D169: IDH1 set -> 1.00 within 1e-10 | tests/TestSpecs/ONCO-DRIVER-001.md M8 (ScoreDriverPotential = recurrent-missense fraction) |
| `score_invar_control` | ONCO-MRD-001 | S170 | D170: value sourced at U4 (B34) - see 5.5 for the source and the value - from the sourced assertions of the library test OncologyAnalyzer_DetectMRD_Tests.cs | ONCO-MRD-001 Evidence datasets, cited in that test file header (ASM-9) |
| `segment_allele_specific` | ONCO-ASCAT-001 | S171 | D171: ONCO-ASCAT-001 M-ASPCF-1 noisy step track -> 2 segments, logR -0.023565/0.60321, BAF 0.5/0.7512941 | ONCO-ASCAT-001 M1: ascat.aspcf R run (oracle) |
| `segment_allele_specific_as_multipcf` | ONCO-ASCAT-001 | S172 | D172: value sourced at U4 (B34) - see 5.5 for the source and the value - from the sourced assertions of the library test OncologyAnalyzer_AscatAsMultiPcf_Tests.cs, OncologyAnalyzer_AscatMaleXNonPar_Tests.cs | ONCO-ASCAT-001 Evidence datasets, cited in that test file header (ASM-9) |
| `segment_allele_specific_aspcf` +seed-required | ONCO-ASCAT-001 | S173 | D173: M-ASPCF-1 noisy step track, logRChangeThreshold 0.5 -> 2 segments (40/40), logR −0.023564999999999999/0.60321000000000002, BAF 0.5/0.751294078749 | tests/TestSpecs/ONCO-ASCAT-001.md M1 (`SegmentAlleleSpecific` = ascat.aspcf (penalty 70) (F35)) |
| `segment_allele_specific_aspcf_samples` +seed-required | ONCO-ASCAT-001 | S174 | D174: value sourced at U4 (B34) - see 5.5 for the source and the value - from the sourced assertions of the library test OncologyAnalyzer_AscatMaleXNonPar_Tests.cs | ONCO-ASCAT-001 Evidence datasets, cited in that test file header (ASM-9) |
| `segment_phased_baf` | ONCO-ASCAT-001 | S175 | D175: value sourced at U4 (B34) - see 5.5 for the source and the value - from the sourced assertions of the library test OncologyAnalyzer_BattenbergBootstrap_Tests.cs, OncologyAnalyzer_BattenbergPhasedSegmentation_Tests.cs | ONCO-ASCAT-001 Evidence datasets, cited in that test file header (ASM-9) |
| `select_signature_rank` | ONCO-SIG-001 | S176 | D176: value sourced at U4 (B34) - see 5.5 for the source and the value - from the sourced assertions of the library test OncologyAnalyzer_SelectRank_Tests.cs | ONCO-SIG-001 Evidence datasets, cited in that test file header (ASM-9) |
| `signature_cosine_similarity` | ONCO-SIG-002 | S177 | D177: [1,1] vs [1,0]; [3,4] vs [6,8] -> 0.70710678118654752; 1.0 | ONCO-SIG-002 M3/M4: definition |
| `somatic_score` | ONCO-SOMATIC-001 | S178 | D178: tumor 25/100, normal 0/100 -> 0.25 | ONCO-SOMATIC-001 M1 |
| `strand_bias` | ONCO-ARTIFACT-001 | S179 | D179: value sourced at U4 (B34) - see 5.5 for the source and the value - from the sourced assertions of the library test OncologyAnalyzer_FilterArtifacts_Tests.cs, OncologyProperties.cs | ONCO-ARTIFACT-001 Evidence datasets, cited in that test file header (ASM-9) |
| `strand_odds_ratio` | ONCO-ARTIFACT-001 | S180 | D180: value sourced at U4 (B34) - see 5.5 for the source and the value - from the sourced assertions of the library test OncologyAnalyzer_FilterArtifacts_Tests.cs | ONCO-ARTIFACT-001 Evidence datasets, cited in that test file header (ASM-9) |
| `summarize_ccf_cluster` | ONCO-PHYLO-001 | S181 | D181: t02150 / p1 member rows -> centroid Σ/n, population SD bit-identical to the Java doubles (e.g. 0.5379999999999999 / 0 | tests/TestSpecs/ONCO-PHYLO-001.md M13 (`FromMembers` = LICHeE `recomputeCentroidAndStdDev`) |
| `suppress_outlier_loci` | ONCO-MRD-001 | S182 | D182: value sourced at U4 (B34) - see 5.5 for the source and the value - from the sourced assertions of the library test OncologyAnalyzer_DetectMRD_Tests.cs | ONCO-MRD-001 Evidence datasets, cited in that test file header (ASM-9) |
| `test_breakpoint_clustering` | ONCO-SV-001 | S183 | D183: value sourced at U4 (B34) - see 5.5 for the source and the value - from the sourced assertions of the library test OncologyAnalyzer_ClassifyComplexRearrangement_Tests.cs, OncologyProperties.cs | ONCO-SV-001 Evidence datasets, cited in that test file header (ASM-9) |
| `to_fda_evidence_level` | ONCO-ACTION-001 | S184 | D184 (**transcribed at U4, ASM-9 closed**): Level1 / R1 / Level2 -> FDA `Level2`; Level3A / Level3B / Level4 / R2 -> FDA `Level3`; None -> `None` | Evidence S8: oncokb/oncokb `FdaAlterationUtils.convertToFdaLevel` (opened 2026-12-23) |
| `track_variants_over_time` | ONCO-MRD-001 | S185 | D185: value sourced at U4 (B34) - see 5.5 for the source and the value - from the sourced assertions of the library test OncologyAnalyzer_DetectMRD_Tests.cs, OncologyProperties.cs | ONCO-MRD-001 Evidence datasets, cited in that test file header (ASM-9) |
| `vaf_confidence_interval` | ONCO-VAF-001 | S186 | D186: value sourced at U4 (B34) - see 5.5 for the source and the value - from the sourced assertions of the library test OncologyAnalyzer_CalculateVAF_Tests.cs, OncologyProperties.cs | ONCO-VAF-001 Evidence datasets, cited in that test file header (ASM-9) |
| `variant_allele_fraction` | ONCO-VAF-001 | S187 | D187: 25/100, 10/10, 0/10 -> 0.25, 1.0, 0.0 | ONCO-VAF-001 M1-M4: GATK Mutect2 AF definition |
---

## 5. Audit of Existing Tests

### 5.1 Discovery Summary

- No MCP test project for oncology exists (`tests/Seqeron/` has Alignment, Analysis, Annotation, Chromosome, Metagenomics, MolTools, Parsers, Phylogenetics, Population, Sequence).
- The wrapped algorithms are covered by `tests/Seqeron/Seqeron.Genomics.Tests/Unit/Oncology/*` and `OncologyAnalyzer_*_Tests.cs` (the files named in section 4.4).
- Neighbour pattern: `tests/Seqeron/Seqeron.Mcp.Population.Tests`.

### 5.2 Coverage Classification

| Area / Test Case ID | Status | Notes |
|---------------------|--------|-------|
| M1-M18, S-1..S-7, C-1..C-4 | ❌ Missing | no project yet (created at U4) |
| 187 tools x (S, D) | ❌ Missing | |

### 5.3 Consolidation Plan

- **Canonical file:** `tests/Seqeron/Seqeron.Mcp.Oncology.Tests/<Tool>Tests.cs` per tool (neighbour naming); `LimitationErrorTests.cs`; `Contracts/*`.
- **Remove:** nothing.

### 5.4 Final State After Consolidation

Filled at U9 (file / role / test count).

### 5.5 Phase 7 Work Queue

Filled at U4 (all rows of 5.2).

**State after U4 (tests first).** The test project `tests/Seqeron/Seqeron.Mcp.Oncology.Tests` exists with:

* **Schema coverage for all 187 tools**, data-driven in `Contracts/ToolSurfaceContractTests.cs` (one NUnit case per tool per assertion family: gold-standard annotation, research-grade description, documented parameters + string enums, optional handle parameters, no limitation-policy switch), plus `Contracts/ToolRegistrationContractTests.cs` (the 187-name surface) and `Contracts/StdioServerContractTests.cs`.
* **Delegation tests with sourced expected values for 185 of the 187 tools** — the first 95 (the 90 rows of 5.2 that already carried a value, plus the five ASM-9 rows D010, D011, D012, D064 and D184, closed against the published OncoKB sources recorded as Evidence S8/S9), then the 86-tool queue of 5.5 (84 sourced, 2 contract-only), then the six guarded tools' Moderate-mode numeric rows (D061-D063, D081, D161-D163) in `GuardedModerateModeValuesTests.cs`. The two contract-only tools are `mhcflurry_predict_ic50` and `segment_allele_specific_as_multipcf` (reasons in 5.5).
* **Limitation-error tests for the six guarded tools** in `LimitationErrorTests.cs` (M10-M16, L-1..L-6).

**Closed at U4 (B34): delegation tests for all 86 queued tools.** Each row below carries the source that was opened and the expected value transcribed from it; the per-tool fixture is `<Tool>Tests.cs` in `tests/Seqeron/Seqeron.Mcp.Oncology.Tests`. **84 are sourced; 2 are contract-only** with the reason recorded here and in the Evidence assumption register (ASM-9). No expected value comes from the C# implementation's output, and no existing test was weakened.

| Tool | Status | Source | Expected value |
|------|--------|--------|----------------|
| `adjust_vaf_for_purity` | sourced | McGranahan 2015 Sci Transl Med 7:283ra54 (CCF/CPN inversion) | CPN = 1.0 at VAF 0.25, purity 0.5, CN 2 |
| `analyze_complex_karyotype_peaks` | sourced | CNAqc 1.1.5 R/peak_algorithms.R (Antonello 2024 Genome Biol 25:38) | 3:1 at purity 0.6 -> {0.1875, 0.375, 0.5625}; 4:1 -> {0.15789473684210525 .. 0.63157894736842102} |
| `analyze_purity_peaks` | sourced | CNAqc 1.1.5 R/equations.R expected_vaf_peak / delta_vaf_karyo | purity 0.7: 1:1 peak 0.35 band 0.025; 2:1 m=1 0.25925925925925924 band 0.013717421124828532 |
| `analyze_subclonal_purity_peaks` | sourced | CNAqc 1.1.5 subclonal branching/linear models (ONCO-PURITY-001 S1) | chr1 peaks {0.11570247933884296, 0.17355371900826447, 0.28925619834710742, 0.46280991735537186} |
| `ascat_genome_metrics` | sourced | VanLoo-lab/ascat R/ascat.metrics.R | G1: mode_minA 1, mode_majA 2, GoF/ploidy row of ONCO-PLOIDY-001 |
| `assess_tumor_type_actionability` | sourced | Chakravarty 2017 JCO PO, OncoKB therapeutic levels | R1 / Level1 / Level4 ordering of the tumour-type match |
| `build_battenberg_segments` | sourced | Wedge-lab/battenberg 57a8f7e R/fitcopynumber.R determine_copynumber | t1: 3 segments, logR -0.0003 / 0.1501 / -0.1995, infinite probe dropped |
| `build_fragment_size_profile` | sourced | INVAR2 R/shared/detectionFunctions.R | K1: 99 reported back for the requested size window |
| `build_sbs96_catalog` | sourced | Alexandrov 2013 Nature 500:415 (96 channels) | 2 mutations in the pyrimidine-strand channel; 96-length vector |
| `bundled_abis_signature_matrix` | sourced | Monaco 2019 Cell Rep 26:1627, Table S5 (ABIS-Seq) | 1296 genes x 17 types; S1PR3/Monocytes C = 45.720735005602499 |
| `calibrate_invar_detection_threshold` | sourced | INVAR2 cutPointGLRT | 0.0013999999999999985 |
| `call_battenberg_subclones` | sourced | Wedge-lab/battenberg 57a8f7e callSubclones | G1: 10 initial calls -> 8 merged, mask (1, 780000), ntot 2.9681330471709799 |
| `call_cfdna_variant_origin` | sourced | Razavi 2019 Nat Med 25:1928 (matched-WBC filtering) | origin string per the WBC-support rule |
| `call_somatic_mutations_mutect2` | sourced | GATK Mutect2 emission threshold | "Somatic" at TLOD above the emission LOD |
| `call_variant_origin` | sourced | Bolton 2020 Nat Genet 52:1219, Methods | "Chip" |
| `cfdna_exceeds_wbc_probability` | sourced | US 11,961,589 B2 (GRAIL) joint cfDNA-WBC model; ONCO-CHIP-001 R2 | 0.920591872356 |
| `chromosome_arm_lengths` | sourced | UCSC cytoBand acen rows as bundled with GISTIC2 26c590bd | per-arm lengths of the bundled table |
| `classify_binding_rank` | sourced | Reynisson 2020 NAR 48:W449 (NetMHCpan-4.1 rank tiers) | rank tier strings at the 0.5 / 2.0 cut-offs |
| `classify_mhc_binding` | sourced | Reynisson 2020 NAR 48:W449 (IEDB affinity tiers) | "NonBinder" above 500 nM |
| `classify_who_chip_driver` | sourced | Khoury 2022 Leukemia 36:1703 + Suppl. Table S1 | WHO 5th-edition CH driver verdict per gene/variant row |
| `count_hla_unique_reads` | sourced | McGranahan 2017 Cell 171:1259 (LOHHLA) + mskcc/lohhla LOHHLAscript.R | unique-read count at the mismatch sites |
| `deconstruct_ziggurat` | sourced | GISTIC2 26c590bd deconstruct_sample.m | ("Amplification", 0, "1", 4, 6) |
| `detect_focal_amplification_events` | sourced | GISTIC2 26c590bd reconstruct_genomes.m | (4, 6, 1.0, 0.5, 1.5) |
| `detect_hla_loh` | sourced | McGranahan 2017 Cell 171:1259 (LOHHLA) STAR Methods | "Allele2" lost |
| `detect_whole_genome_doubling` | sourced | Bielski 2018 Nat Genet 50:1189 (PMID 30013179) | WGD when >50% of the genome has major CN >= 2 |
| `detect_whole_genome_doubling_supplied_length` | sourced | facets-suite R/copy-number-scores.R calculate_fraction_cna | same rule on the caller-supplied genome length |
| `estimate_context_backgrounds` | sourced | INVAR2 calculateBackgroundError | 7 trinucleotide contexts, per-context rates |
| `estimate_hla_allele_loss` | sourced | McGranahan 2017 Cell 171:1259 (LOHHLA) STAR Methods | allele logR 1.5 |
| `estimate_invar_signal` | sourced | INVAR2 detectionFunctions.R calc_log_likelihood | 0.010020040080160301 |
| `estimate_invar_signal_with_size` | sourced | INVAR2 detectionFunctions.R (size-weighted) | 0.19691792427890276 |
| `estimate_locus_background` | sourced | INVAR2 createLociErrorRateTable | 5e-5 |
| `estimate_oxidative_damage` | sourced | Ettwiller Damage-estimator estimate_damage.pl | the 8 substitution families A_A, C_A, C_C, C_T, G_A, G_G, G_T, T_T |
| `estimate_purity` | sourced | CNAqc vignette purity inversion (Antonello 2024) | 0.60 from VAF 0.30 at 1:1 |
| `evaluate_purity_ploidy` | sourced | Van Loo 2010 PNAS 107:16910 (ASCAT nA/nB) | (2, 1) at the planted (rho, psi); GoF 100 |
| `evaluate_purity_ploidy_from_aspcf` | sourced | VanLoo-lab/ascat ascat.runAscat.R rho_manual / psi_manual | the planted (0.80, 2.2) scores GoF 100 with the planted states |
| `exclude_sample_mutant_molecules` | sourced | INVAR2 leaveOneOutFilter | 15 |
| `expected_mutant_molecules` | sourced | US 11,085,084 B2 (CAPP-Seq) + Signatera analytical validation | 15.0 |
| `expression_signature_score` | sourced | Lee 2008 PLoS Comput Biol 4:e1000217 | 2.0 |
| `extract_signatures` | sourced | Lee & Seung 2001 NIPS 13 (multiplicative NMF updates) | 200 iterations, non-negative factors |
| `find_hla_mismatch_sites` | sourced | McGranahan 2017 Cell 171:1259 (LOHHLA) + mskcc/lohhla | {(3, 3), (7, 7)} |
| `fit_binomial_mixture` | sourced | caravagnalab/BMix R/bmixfit.R as used by CNAqc 1.1.5 | grid null pattern {f,f,f,f,t,t,t,t}, best K = 2 |
| `fit_purity_ploidy_from_aspcf` | sourced | Van Loo 2010 PNAS 107:16910 + ascat.runAscat.R | purity 0.80, ploidy 2.2, 5 segments, GoF 100 |
| `fit_subclonal_copy_number` | sourced | Wedge-lab/battenberg R/fitcopynumber.R + R/orderEdges.R | M-SUB-1: (1,1) at 0.70000000000000051 + (2,1) at 0.29999999999999949 |
| `fit_subclonal_copy_number_bootstrap` | sourced | Wedge-lab/battenberg R/fitcopynumber.R sub-clonal branch | s1 pval 2.1020858614373501e-05, SDfrac_BS 0.0058290159705588597 |
| `fit_subclonal_copy_number_snp_test` | sourced | Wedge-lab/battenberg R/fitcopynumber.R SNP test | G1S42 p = 2.10208586143735e-05 -> (2,0)/0.156050245445912 + (2,1)/0.843949754554088 |
| `get_therapy_recommendations` | sourced | Chakravarty 2017 JCO PO (OncoKB levels) | {"Level1", "Level3A", "Level4"} |
| `giv_score` | sourced | Chen 2017 Science 355:752 (GIV) | 2.0; zero denominator -> null (INV-7) |
| `hrd_lst_score` | sourced | Popova 2012 Cancer Res 72:5454 (LST) | 1 |
| `hrd_tai_score` | sourced | Birkbak 2012 Cancer Discov 2:366 (TAI) | 2 |
| `identify_amplified_oncogenes_by_arm` | sourced | NCBI Gene cytogenetic locations (ERBB2 17q12, MYC 8q24.21) | the panel genes on the amplified arm |
| `identify_amplified_oncogenes_by_region` | sourced | GISTIC2 26c590bd genes_at.m (partial_hits = 1) | genes overlapping the peak region |
| `identify_branch_mutations` | sourced | Werner 2017 Sci Rep 7:44991 (trunk vs branch) | {2, 3} |
| `identify_deleted_tumor_suppressors_by_arm` | sourced | NCBI Gene cytogenetic locations (TP53 17p13.1, RB1 13q14.2) | the panel genes on the deleted arm |
| `identify_deleted_tumor_suppressors_by_region` | sourced | GISTIC2 26c590bd genes_at.m (partial_hits = 1) | genes overlapping the deletion peak |
| `identify_who_chip_drivers` | sourced | Khoury 2022 Leukemia 36:1703 | {1, 5} |
| `infer_subclones` | sourced | Martinez 2017 Sci Rep 7:3248 (clonal richness) | 3 |
| `integrated_mutant_allele_fraction` | sourced | INVAR2 generalisedLikelihoodRatioTest.R | 0.025 |
| `is_canonical_chip_gene` | sourced | Genovese 2014 NEJM 371:2477 (DNMT3A, TET2, ASXL1, PPM1D) | true for the four canonical genes, false otherwise |
| `is_invar_contamination_risk` | sourced | INVAR2 getContaminatedSamples | the unusable-sample verdict at the published cut-off |
| `is_mrd_variant_detected` | sourced | Wan 2020 Sci Transl Med 12:eaaz8084 | detection verdict at the tracked-locus rule |
| `is_standard_care_level` | sourced | Chakravarty 2017 JCO PO + OncoKB SOP v3 | true for Level 1/2, false for 3A/4/R1 |
| `is_valid_peptide_length` | sourced | Reynisson 2020 NAR 48:W449 (class I 8-14) | true in 8..14, false outside |
| `learn_read_orientation_model` | sourced | GATK 4.6.1.0 LearnReadOrientationModel (EM) | 7.936507936507937E-4 |
| `mask_high_copy_number_segments` | sourced | Wedge-lab/battenberg 57a8f7e mask_high_cn_segments | masked_count 1, masked_size 780000, 39 masked BAFseg rows |
| `match_to_reference_signatures` | sourced | scipy.spatial.distance.cdist(metric = "cosine") | the cosine-nearest reference index per extracted signature |
| `merge_battenberg_segments` | sourced | Wedge-lab/battenberg 57a8f7e merge_segments | G1: 8 segments, BAF 0.62799468431472782, LogR 0.14598358798027039 |
| `mhcflurry_predict_ic50` | contract-only | O'Donnell 2020 Cell Syst 11:42 - the IC50 oracle exists (ONCO-MHC-001 Dataset: GILGFVFTL / HLA-A*02:01 = 19.123150 nM single-net) | contract only: the tool takes a REQUIRED weightPackHandle, and the handle lifecycle is WAITING ON MCP-WORKSPACE-001 (TestSpec C-4), so no call can reach a number yet; the fixture pins the handle contract and the ArgumentException surface |
| `mutect2_normal_log10_odds` | sourced | GATK SomaticGenotypingEngine.diploidAltLogOdds | the NLOD of the published pileup rows |
| `mutect2_tumor_log10_odds` | sourced | GATK SomaticLikelihoodsEngine.logEvidence | the TLOD of the published pileup rows |
| `parse_hla_allele_group` | sourced | WHO Nomenclature Committee for Factors of the HLA System, P/G groups | the group kind per allele string |
| `passes_both_strands_filter` | sourced | INVAR2 BOTH_STRANDS.PASS rule | pass/fail of the published ALT_F / ALT_R condition |
| `predict_fusion_protein` | sourced | Murphy & Elemento 2016 AGFusion model.py + Arriba | "MKDG" in-frame; "MKD" premature stop; "MKG" out-of-frame |
| `read_orientation_artifact_probability` | sourced | GATK 4.6.1.0 computeResponsibilities (givenNotHomRef) | the posterior of the published context rows |
| `reconstruct_phylogeny_from_cluster_summaries` | sourced | LICHeE 26c2a70 PHYNetwork (lichee.jar t02150) | tolerance 0 -> 2 trees error 0; default 0.1 -> 1 tree error 0.016000000000000014 |
| `reconstruct_signature_catalog` | sourced | Blokzijl 2018 Genome Med 10:33 (MutationalPatterns) | 5.0 per reconstructed channel |
| `score_invar_control` | sourced | INVAR2 singleIteration | 0.19691792427890675 |
| `segment_allele_specific_as_multipcf` | contract-only | VanLoo-lab/ascat ASCAT/R/ascat.asmultipcf.R (ASmultiPCFcompact; Nilsen 2012 BMC Genomics 13:591) | contract only: the numeric multi-sample oracle of ONCO-ASCAT-001 is generated from the unit's MINSTD cohort (S-AMPCF rows), which the backing unit already pins; the MCP fixture pins the published contract instead - segments tile all 120 probes, one shared germline vector, BAF NaN exactly at homozygous probes, a large penalty collapses each chromosome to one segment, and the C-AMPCF-1 rejections |
| `segment_allele_specific_aspcf_samples` | sourced | VanLoo-lab/ascat ASCAT/R/ascat.aspcf.R (per-sample runner) | each sample reproduces M-ASPCF-1: logR -0.023564999999999999 / 0.60321000000000002, BAF 0.5 / 0.75129407874999998 |
| `segment_phased_baf` | sourced | Wedge-lab/battenberg 57a8f7e segment.baf.phased + fastPCF.R | t1: 3 runs of 100 SNPs, BAFseg 0.49788217067718499 / 0.71850197553634598 / 0.58956708192825302 |
| `select_signature_rank` | sourced | SigProfilerExtractor 1.6.1 subroutines.py (partition clustering) | rank 3 |
| `strand_bias` | sourced | GATK FisherStrand / StrandBiasTest | FS of the published 2x2 tables |
| `strand_odds_ratio` | sourced | GATK StrandOddsRatio | SOR of the published 2x2 tables |
| `suppress_outlier_loci` | sourced | INVAR2 patient-specific outlier suppression | 0.6323045752290356 |
| `test_breakpoint_clustering` | sourced | Korbel & Campbell 2013 Cell 152:1226, criterion A | CV 0; sqrt(186003)/250 = 1.7251226043386019 |
| `track_variants_over_time` | sourced | Reinert 2019 JAMA Oncol 5:1124 | "Negative" for the cleared time point |
| `vaf_confidence_interval` | sourced | Wilson 1927 JASA 22:209 | 0.25 centre with the Wilson bounds |

**Guarded tools - Moderate-mode numeric rows (closed at U4).**

| Tool | Row | Status | Source | Expected value |
|------|-----|--------|--------|----------------|
| `predict_binding_half_life_bimas` | D061 | sourced | BIMAS scoring documentation (NIH/CIT/CBEL; Taylor & Parker), product rule | LMV = 10.0 * 2.0 * 3.0 * 1.5 = 90.0; AAA = 10.0 (unlisted residue coefficient 1.00) |
| `predict_ic50_smm` | D062 | sourced | IEDB mhc_i SMMMatrix (Peters & Sette 2005 BMC Bioinformatics 6:132); ONCO-MHC-001 synthetic IEDB-format oracle | GILGFVFTL 100, SLYNTVATL 316.22776601683796, AAAAAAAAA 223.87211385683401, WWWWWWWWW 251.18864315095797 nM |
| `predict_and_classify_smm` | D063 | sourced | same oracle + the IEDB affinity tiers | SYFPEITHI 501.18723362727246 nM "NonBinder"; GILGFVFTL at intercept 1.2 = 5.0118723362727193 nM "Strong" |
| `estimate_tumor_purity_from_estimate_score` | D081 | sourced | Yoshihara 2013 Nat Commun 4:2612 (cos transform; tidyestimate NA rule) | score 0 -> 0.8225093766958238, 2000 -> 0.622734183008311, 4000 -> 0.36967156815819274, 6000 -> 0.08497612331129345, 7000 -> null |
| `deconvolute_immune_cells` | D161 | sourced | Newman 2015 Nat Methods 12:453 linear mixture m = B*f (ONCO-IMMUNE-001 Datasets 1-2) | pure population -> 1.0; 50:50 mixture -> 0.5 / 0.5; fractions sum to 1 |
| `deconvolute_immune_cells_nusvr` | D162/D163 | sourced | scikit-learn 1.6.1 NuSVR (libsvm), ONCO-IMMUNE-001 Dataset 5 | TypeA 0.508497, TypeB 0.179491, TypeC 0.312012 (agreement < 2e-3) |

**Rule (c) hand computations.** Where the queue row needed arithmetic that the published formula fully determines, the derivation is written out in `docs/Evidence/MCP-ONCO-001-Evidence.md` ("Rule (c) hand computations"): the ASCAT forward model `total = rho*(nA+nB) + 2*(1-rho)`, `D = rho*psi + 2*(1-rho)`, `r = log2(total/D)`, `b = (rho*nB + (1-rho))/total`; the CNAqc `expected_vaf_peak` / `delta_vaf_karyo` peaks; the Korbel & Campbell coefficient of variation; the ESTIMATE cosine; the BIMAS product; and the synthetic IEDB SMM matrix `(((7i + 3j) mod 11) - 5)/20`.

### 5.6 Post-Implementation Coverage

Filled at U8/U9.

---

## 6. Assumption Register

**Total assumptions:** 9 (ASM-1..ASM-9 of the Evidence file; the ones used here)

| # | Assumption | Used In |
|---|-----------|---------|
| ASM-1 | Server default policy = Strict, env override by the operator | M10-M13, S-5 |
| ASM-2 | Limitation error = `CallToolResult` with `isError` + `structuredContent`, not `McpException` | M10-M12 |
| ASM-3 | `OpenWorld = false` on every tool | C-2 |
| ASM-4 | Overload dispatch by distinct input record; enum-error wording | INV-8, S-3 |
| ASM-5 | Scope notices in descriptions for ABIS / MHCflurry-affinity-only | M3, M15 |
| ASM-6 | No tool for built-in gene panels / bulk allele table | - |
| ASM-7 | Required seed for wall-clock defaults | S-1 |
| ASM-8 | 187 tools in one server | M1 |
| ASM-9 | Values of the delegation rows not transcribed here are copied at U4 from reviewed unit tests / TestSpecs, else BLOCKED | M18 |
| ASM-9 (U4) | **Closed for D010, D011, D012, D064 and D184** - the five rows that cited no value at all: the published reference implementations (oncokb/oncokb `FdaAlterationUtils` + `LevelUtils`, oncokb-annotator `AnnotatorCore`) were opened at U4 and the values transcribed with their citation (Evidence S8/S9). UCSC `hg38.chrom.sizes` was opened as well (Evidence S10) so that D014/D015 carry no constant written from memory. | M18, section 5.5 |
| ASM-9 (U4, B34) | **Closed for the 86 tools of section 5.5 and for the six guarded tools' Moderate-mode rows.** 84 of the 86 and all 6 guarded rows carry a value transcribed from the source named in 5.5 (unit Evidence / TestSpec oracle, published reference implementation, or a rule-(c) hand computation written out in the Evidence file). **Two rows are contract-only:** `mhcflurry_predict_ic50` (the tool's `weightPackHandle` is required and the handle lifecycle is WAITING ON MCP-WORKSPACE-001, case C-4, so no call can reach the published IC50 yet) and `segment_allele_specific_as_multipcf` (the joint multi-sample numeric oracle is generated from the MINSTD cohort of ONCO-ASCAT-001 and is pinned there; the MCP fixture pins the published `ascat.asmultipcf` contract instead). No value in any fixture comes from the C# implementation's output. | M18, section 5.5 |
| (S-7) | element cap for large inputs has no source | S-7 |

---

## 7. Open Questions / Decisions

1. **OQ-1** Server default `Strict` (owner confirmation); fallback: `Moderate` + description notices only.
2. **OQ-2** `MhcflurryAffinityPredictor` has no `Enforce`; keep scope notice or add a guard in the library.
3. **OQ-3** HRD cut-off inequality (>42 vs >=42): sources conflict; Telli 2016 full text not reachable here; MCP tests avoid 42.
4. **OQ-4** One server with 187 tools or a split (e.g. Oncology.Copynumber / Oncology.Liquid).
5. **OQ-5** OncoTree handling in the three actionability tools (inline JSON now, handle later).
6. **OQ-6** F-1: `EstimateInfiltration` returns ESTIMATE-transformed purity unguarded (library fix request); M16 is BLOCKED on it.
7. WAITING ON MCP-WORKSPACE-001: `mhcflurry_predict_ic50` (required `weightPackHandle`), `oncoTreeHandle` variants, `lociHandle` variants; inline paths are built first. Parameter design: optional `string? <name>Handle`.
8. Skill edits (`seqeron-oncology`, `seqeron-discovery`, `seqeron-setup`, `.github` copies, `docs/skills/domain-map.json`) belong to MCP-VACCINE-FLOW-001 (list in the Evidence file).
