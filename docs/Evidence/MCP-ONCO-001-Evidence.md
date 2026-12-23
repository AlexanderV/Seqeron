# Evidence Artifact: MCP-ONCO-001

**Test Unit ID:** MCP-ONCO-001
**Algorithm:** MCP server `Seqeron.Mcp.Oncology` over the existing `Seqeron.Genomics.Oncology` project (no new algorithm)
**Date Collected:** 2026-12-23
**Status of the unit:** Stage U1-U3 (sources, reference data, TestSpec). No production code exists yet.

> Research-grade, alpha, not for clinical or diagnostic use. Every tool of this server inherits that statement
> from the library; each tool description and each result-bearing doc says so.

This unit is a **binding** unit: it adds no formula. Its Evidence therefore has two layers:
(A) the MCP protocol / SDK sources that fix the *shape* of a tool, of an error and of a limitation error;
(B) for every wrapped member, a pointer to the Evidence file of the unit that already holds the primary citations and the
oracle values (`docs/Evidence/ONCO-*-Evidence.md`). Expected values in the MCP tests are copied from (B), through the MUST rows
of the unit TestSpecs (`tests/TestSpecs/ONCO-*.md` section 4.1), which cite the same sources - never from running the code.

---

## Online Sources

### S1. Model Context Protocol specification 2025-11-25 - "Tools"

**URL:** https://modelcontextprotocol.io/specification/2025-11-25/server/tools
**Retrieved by:** WebFetch (Seqeron-review/1.0 batch session), full page read
**Accessed:** 2026-12-23
**Authority rank:** 1 (the protocol specification)

**Key Extracted Points (verbatim where quoted):**

1. **Two error channels.** "Tools use two error reporting mechanisms: 1. **Protocol Errors**: Standard JSON-RPC errors for issues like: Unknown tools; Malformed requests; Server errors. 2. **Tool Execution Errors**: Reported in tool results with `isError: true`: API failures; Input validation errors (e.g., date in wrong format, value out of range); Business logic errors."
2. **Why.** "Tool Execution Errors contain actionable feedback that language models can use to self-correct and retry with adjusted parameters. ... Clients SHOULD provide tool execution errors to language models to enable self-correction."
3. **Structured content.** "Structured content is returned as a JSON object in the `structuredContent` field of a result. For backwards compatibility, a tool that returns structured content SHOULD also return the serialized JSON in a TextContent block."
4. **Output schema.** "If an output schema is provided: Servers MUST provide structured results that conform to this schema. Clients SHOULD validate structured results against this schema." The root must be `type: object`.
5. **Tool names.** SHOULD be 1-128 chars, only `A-Za-z0-9_-.`, unique within a server, case-sensitive.
6. **Security.** Servers MUST validate all tool inputs; clients SHOULD keep a human in the loop and "MUST consider tool annotations to be untrusted unless they come from trusted servers".

### S2. MCP specification 2025-11-25 - schema reference (`ToolAnnotations`, `CallToolResult`)

**URL:** https://modelcontextprotocol.io/specification/2025-11-25/schema (read in two chunks, offsets 0 and 100000)
**Retrieved by:** WebFetch, **Accessed:** 2026-12-23, **Authority rank:** 1

**Key Extracted Points (verbatim):**

1. `readOnlyHint`: "If true, the tool does not modify its environment. Default: false".
2. `destructiveHint` / `idempotentHint`: "meaningful only when `readOnlyHint == false`" (defaults true / false).
3. `openWorldHint`: "If true, this tool may interact with an 'open world' of external entities. If false, the tool's domain of interaction is closed. ... Default: true". The oncology tools are pure computations over supplied data, so `openWorldHint` should be false (ASM-3).
4. All annotations are hints: "Clients should never make tool use decisions based on ToolAnnotations received from untrusted servers."
5. `CallToolResult.isError`: "Any errors that originate from the tool SHOULD be reported inside the result object, with `isError` set to true, *not* as an MCP protocol-level error response. Otherwise, the LLM would not be able to see that an error occurred and self-correct. However, any errors in *finding* the tool ... should be reported as an MCP error response."

### S3. ModelContextProtocol C# SDK v1.0.0 (pinned in `Directory.Packages.props`: `ModelContextProtocol` 1.0.0) - source

**URLs:** https://raw.githubusercontent.com/modelcontextprotocol/csharp-sdk/v1.0.0/src/ModelContextProtocol.Core/Server/McpServerImpl.cs ;
https://raw.githubusercontent.com/modelcontextprotocol/csharp-sdk/v1.0.0/src/ModelContextProtocol.Core/Server/AIFunctionMcpServerTool.cs
**Retrieved by:** curl (client name Seqeron-review/1.0), **Accessed:** 2026-12-23, **Authority rank:** 3 (reference implementation of the pinned SDK)

**Key Extracted Points:**

1. `McpServerImpl.cs` lines ~634-665: the call-tool pipeline catches every exception thrown by a tool. `OperationCanceledException` (cancelled) and `McpProtocolException` are re-thrown (protocol error); **anything else becomes `CallToolResult { IsError = true, Content = [Text] }`** whose text is `"An error occurred invoking '<tool>': <message>"` **only when the exception is an `McpException`**, otherwise just `"An error occurred invoking '<tool>'."` - the message of an ordinary exception is **not** sent to the model. This is why `Population/ToolErrorMessages.cs` re-throws `ArgumentException`/`FormatException` as `McpException`.
2. The user `CallToolFilters` run **inside** that try/catch (`BuildFilterPipeline(callToolHandler, options.Filters.Request.CallToolFilters, ...)` wraps the handler), so a filter can catch an exception of the tool and return its own `CallToolResult` (needed for the structured limitation error, section "Limitation-error contract").
3. `AIFunctionMcpServerTool.cs` line ~276: a returned `AIContent` that is an `ErrorContent` sets `IsError`; a plain return value is serialised to `structuredContent` + text when the tool is declared with structured output.
4. `SeqeronLimitationException` derives from `InvalidOperationException`, i.e. under the current filter it would reach the model only as the generic text above - the limitation would be silent about *which* limitation and *what to do*. Hence the Oncology server needs its own filter (design D-4).

### S4. ModelContextProtocol 1.0.0 NuGet XML documentation (`ModelContextProtocol.Core.xml`, local package cache)

**Retrieved by:** read of `~/.nuget/packages/modelcontextprotocol.core/1.0.0/lib/net10.0/ModelContextProtocol.Core.xml`, **Accessed:** 2026-12-23, **Authority rank:** 2 (official API docs of the pinned version)

**Key Extracted Points:** `McpServerToolAttribute` has `Name`, `Title`, `ReadOnly` (default false), `Destructive` (default true), `Idempotent` (default false), `OpenWorld` (default true), `UseStructuredContent` (default false). Neighbouring servers set `Name`, `Title`, `ReadOnly = true`; none sets `OpenWorld` (see ASM-3).

### S5. Neighbouring servers (in-repo, read)

`src/Seqeron/Mcp/Seqeron.Mcp.Population/{Program.cs, ToolErrorMessages.cs, AppJsonContext.cs, Tools/PopulationTools.cs, *.csproj}`,
`tests/Seqeron/Seqeron.Mcp.Population.Tests/*` (`<Tool>Tests.cs`: `<Tool>_Schema_ValidatesCorrectly`, `_Binding_InvokesSuccessfully`, `_Binding_EdgeCases`; `Contracts/ToolRegistrationContractTests.cs`; `Contracts/StdioServerContractTests.cs`),
`tests/Seqeron/Seqeron.Mcp.Tests.Contracts/{ToolRegistrationContractTestsBase,StdioServerContractTestsBase}.cs` (exact tool-name set; gold-standard attribute check; every `examples[]` entry of `docs/mcp/tools/<server>/<tool>.mcp.json` is executed against the real stdio server and must match `outputSchema`),
`docs/mcp/tools/population/allele_frequencies.{md,mcp.json}`, `docs/mcp/MCP_STATUS.md` (gold-standard definition: `[McpServerTool(Name/Title/ReadOnly)]` + `[Description]`, structured record, input validation, delegation, Schema+Binding test, `{tool}.md` + `{tool}.mcp.json`). **Authority rank:** 3 (repo convention).
Tool naming in the neighbours: lower snake_case, domain noun or verb-noun, no server prefix (`allele_frequencies`, `hardy_weinberg_test`, `nucleotide_diversity`); a few area prefixes where a family exists (`complexity_*`, `suffix_tree_*`). All 187 proposed names were checked against the 638 existing tool docs: **no collision**.

### S6. Limitation policy (in-repo, read)

`docs/Validation/LIMITATIONS.md` (rows ONCO-MHC-001, ONCO-IMMUNE-001; "Runtime enforcement"), `src/Seqeron/Algorithms/Seqeron.Genomics.Core/LimitationPolicy.cs` (`LimitationPolicy`, `LimitationMode {Strict < Moderate < Permissive}`, `LimitationCatalog`, `SeqeronLimitationException`: `LimitationId, Category, MinimumMode, Branch, RelatedTo, Workaround, ReportPath`), call sites `ImmuneAnalyzer.cs:473,521,676` and `OncologyAnalyzer.Neoantigen.cs:575,608` (`LimitationPolicy.Enforce("ONCO-IMMUNE-001" | "ONCO-MHC-001")`). **Authority rank:** 3.

**Key Extracted Points:**

1. Default `LimitationPolicy.DefaultMode` is **Moderate**. Both ONCO guards have `MinimumMode = Moderate`: they are **blocked only in Strict** and allowed in Moderate/Permissive (catalog text: "correct-but-incomplete / narrower-contract" group).
2. Guarded members (Enforce call sites): `EstimateTumorPurity`, `DeconvoluteImmuneCells`, `DeconvoluteImmuneCellsNuSvr` (ONCO-IMMUNE-001) and `PredictBindingHalfLifeBimas`, `PredictIc50Smm` (ONCO-MHC-001; `PredictAndClassifySmm` goes through `PredictIc50Smm`). **`MhcflurryAffinityPredictor` contains no `Enforce` call** and `EstimateInfiltration` is not guarded **although its result record carries `TumorPurity`, computed by the same ESTIMATE absolute-purity transform (`ComputeTumorPurity`, the transform that `EstimateTumorPurity` guards)** - a number with the ONCO-IMMUNE-001 caveat can therefore reach the model through an unguarded member (finding F-1, OQ-6); the catalog names the MHCflurry NN as the *workaround* of ONCO-MHC-001, while LIMITATIONS.md states the MHCflurry *presentation / antigen-processing* models are not implemented. Consequence: `mhcflurry_predict_ic50` is an affinity predictor only and its description must say so (ASM-5); it is not a guarded call, so the "structured limitation error" requirement of the roadmap is delivered for the six guarded tools, and for MHCflurry as a stated scope notice (open question OQ-2).
3. The exception message already carries id, category, branch, summary, related-to, workaround, report path and the minimum mode - the information the model needs to stop and to tell the human what to do.

### S7. Wrapped-algorithm Evidence (in-repo; opened again where marked)

For every member the Evidence file of its unit (column "Backing Evidence" below). Re-opened for this unit and checked against the primary / reference source:

| Source | URL | Retrieved by | What was verified | Result |
|---|---|---|---|---|
| MSIsensor2 README (rank 3) | https://raw.githubusercontent.com/niu-lab/msisensor2/master/README.md | curl | "the msi score (number of msi sites / all valid sites) ... The recommended msi score cutoff value is 20% (msi high: msi score >= 20%)" | matches ONCO-MSI-001 Evidence: 5/25 = 0.20 -> high (inclusive); 4/25 = 0.16 -> not high |
| CNVkit `cnvlib/call.py` (rank 3) | https://raw.githubusercontent.com/etal/cnvkit/master/cnvlib/call.py | curl | `_log2_ratio_to_absolute_pure`: `ncopies = ref_copies * 2**log2_ratio` ("n = r*2^v"); `absolute_threshold` docstring: DEL(0) <= -1.1, LOSS(1) <= -0.25, GAIN(3) > +0.2, AMP(4) > +0.7 | matches ONCO-CNA-001 Evidence table (log2 -2.0 -> 0, -1.0 -> 1, 0 -> 2, log2(3/2) -> 3) |
| Telli 2016 HRD score (rank 1) via WebSearch snippets | https://pubmed.ncbi.nlm.nih.gov/26957554/ (cited), snippets from PMC/Jefferson PDF listing | WebSearch | HRD score = unweighted sum LOH+TAI+LST; threshold 42 | **Conflict recorded:** the search summary reports the abstract as ">42" in the PMC/PDF text and "≥42" elsewhere; `ONCO-HRD-001-Evidence.md` records "≥42" verbatim. The direct PDF URL returned HTTP 404 here, the full text could not be opened. MCP tests therefore use HRD sums far from the boundary (47 -> high, 12 -> negative); the boundary stays a library-level matter (open question OQ-3). |
| FDA approval of pembrolizumab for TMB-H (rank 1/2) via WebSearch | https://pmc.ncbi.nlm.nih.gov/articles/8416776 (listed), FDA page https://www.fda.gov/drugs/drug-approvals-and-databases/fda-approves-pembrolizumab-adults-and-children-tmb-h-solid-tumors (listed) | WebSearch | "TMB-high ... defined as ≥10 mutations/megabase" | consistent with ONCO-TMB-001 (10.0 -> high, inclusive). Full text not opened (ncbi/PMC blocked); snippet only |
| NetMHC family / IEDB thresholds (rank 3) via WebSearch snippets | https://services.healthtech.dtu.dk/services/NetMHCpan-4.1/ (listed) | WebSearch | strong 50 nM / weak 500 nM IC50, %Rank 0.5 / 2 | consistent with ONCO-MHC-001 Evidence (strict `<`); snippet only |
| CNAqc vignette "Computation of Cancer Cell Fractions" (rank 3) | https://www.caravagnalab.org/CNAqc/articles/a4_ccf_computation.html (the old github.io URL answers 301) | WebFetch (first 100 000 chars of 700 000) | the page does **not** state the CCF formula in closed form in the part read; only a worked table row (VAF 0.08, multiplicity 1, purity 0.89, ploidy 4 -> CCF 0.180) | the closed-form CCF values used by the MCP tests (0.40/0.80/2/1 -> 1.0, etc.) are the hand derivations of `ONCO-CCF-001-Evidence.md` from the McGranahan/Tarabichi formula `CCF = VAF*(rho*N_T + 2(1-rho))/(rho*m)`; they are re-derived by hand in the TestSpec, not read off the vignette |

Not reached (listed, not cited): Telli et al. 2016 full text (PDF 404), Marcus et al. 2021 full text, any `ncbi.nlm.nih.gov` / `europepmc` page (blocked by the sandbox). The primary papers behind each remaining unit are cited in that unit's Evidence file as retrieved there.

### S8. OncoKB reference implementation (opened at U4 to close ASM-9)

| Source | URL | Retrieved by | What was read | Used for |
|---|---|---|---|---|
| `FdaAlterationUtils.convertToFdaLevel` (rank 3, reference implementation) | `https://raw.githubusercontent.com/oncokb/oncokb/master/core/src/main/java/org/mskcc/cbio/oncokb/util/FdaAlterationUtils.java` | curl (HTTP 200, 2026-12-23) | `LEVEL_1 \| LEVEL_R1 \| LEVEL_2 -> LEVEL_Fda2`; `LEVEL_3A \| LEVEL_3B \| LEVEL_4 \| LEVEL_R2 -> LEVEL_Fda3`; `default -> null` | `to_fda_evidence_level` delegation values (TestSpec row D184) |
| `LevelUtils.getDefaultPropagationLevelByTumorForm` (rank 3) | `https://raw.githubusercontent.com/oncokb/oncokb/master/core/src/main/java/org/mskcc/cbio/oncokb/util/LevelUtils.java` | curl (HTTP 200, 2026-12-23) | solid evidence form + solid tumour form and level in {1, 2, 3A} -> `LEVEL_3B`; level 4 -> no propagation; every other form combination -> no propagation | `default_propagation_level` delegation values (D064) |
| `LevelUtils` level orders (rank 3) | same file | curl (HTTP 200, 2026-12-23) | `PUBLIC_LEVELS` / `compareLevel` combined order `R1 > 1 > 2 > 3A > 3B > 4 > R2` with unlisted values last; `DIAGNOSTIC_LEVELS = [Dx3, Dx2, Dx1]`, `PROGNOSTIC_LEVELS = [Px3, Px2, Px1]`; `getHighestDiagnosticImplicationLevel` / `getHighestPrognosticImplicationLevel` return the highest level present | `compare_oncokb_levels` (D055), `assess_diagnostic_implications` (D010), `assess_prognostic_implications` (D011) |

### S9. oncokb-annotator reference implementation (opened at U4 to close ASM-9)

| Source | URL | Retrieved by | What was read | Used for |
|---|---|---|---|---|
| `AnnotatorCore.process_clinical_data` (rank 3) | `https://raw.githubusercontent.com/oncokb/oncokb-annotator/master/AnnotatorCore.py` | curl (HTTP 200, 2026-12-23) | `samplealterationcount[sample] += 1` per **row** (so `#MUTATIONS` counts rows); `sample_tx_sensitive_count[sample][variant] = True` keyed by **variant** (distinct variants); `LEVEL_R*` rows feed the resistance tally; `samplemutationswithdiagnosis[sample].append(variant)` per row with a non-empty highest diagnostic level; highest levels via `get_highest_tx_level` / `get_highest_dxpx_level` | `assess_sample_actionability` delegation values (D012) |

### S10. UCSC hg38 chromosome sizes (opened at U4)

| Source | URL | Retrieved by | What was read | Used for |
|---|---|---|---|---|
| `hg38.chrom.sizes` (rank 2, assembly authority) | `https://hgdownload.soe.ucsc.edu/goldenPath/hg38/bigZips/hg38.chrom.sizes` | curl (HTTP 200, 2026-12-23) | `chr1 248956422`, `chr22 50818468`; sum of chr1-chr22 = `2875001522` | `autosome_lengths` (D015) and `autosomal_genome_length` (D014) delegation values, so that no constant in those tests is written from memory |

---

## Design decisions fixed by the sources

| ID | Decision | Source |
|----|----------|--------|
| D-1 | One static tool class per server area, `[McpServerToolType]` with a private constructor, `[McpServerTool(Name, Title, ReadOnly = true)]` + `[Description]`, structured record results (`AppJsonContext` source-generated), `WithStdioServerTransport`, `Host.CreateApplicationBuilder`; `ServerInfo.Name = "Seqeron.Mcp.Oncology"`. Tools delegate to `Seqeron.Genomics.Oncology` with **no logic of their own**; only argument shaping (string -> enum, record <-> record, name -> preset) and input validation. | S5 |
| D-2 | Naming: lower snake_case; one tool per *distinct input contract*: an overload that only adds optional parameters is folded into one tool, an overload that takes a **different input record** becomes its own tool (`calculate_tmb`, `calculate_tmb_from_somatic_calls`, `calculate_tmb_from_variants`; `identify_amplified_oncogenes_by_arm` / `_by_region`; `detect_hrd` / `detect_hrd_from_components`; `calculate_ith` / `calculate_ith_maftools`). | S5; keeps `inputSchema` unambiguous for the model |
| D-3 | Inputs: small data inline (records as JSON objects with camelCase fields identical to the library record, arrays for lists); every enum is a **string** (case-insensitive, validated against the enum names; unknown name -> `ArgumentException` listing the allowed names); named presets (TMB counting rules, sex model, cfDNA origin model, driver-gene options, OncoTree) are chosen by a string name; large data (MHCflurry weight pack, large segment/locus arrays) = optional **string workspace handle** parameter (D-6). Results are records mirroring the library result; non-finite doubles -> `null` (as `PopulationTools.NullIfNotFinite`). | S5, S1 point 3 |
| D-4 | Errors. (a) Bad input: library / tool `ArgumentException`, `FormatException` (incl. `ArgumentOutOfRangeException`) -> re-thrown as `McpException` by the server filter, so the SDK returns `isError: true` with the real message (S3.1; S1 points 1-2: input validation errors are tool execution errors). (b) **Limitation errors**: see the contract below. (c) Everything else keeps the SDK generic text. (d) Tool-not-found / malformed request stay protocol errors (SDK). | S1, S2.5, S3 |
| D-5 | Determinism: every library parameter whose default is the wall clock (`AscatMaleXGenotyping.DefaultSeed()`, `seed: null` of `SegmentAlleleSpecificAspcfSamples`) becomes a **required** integer `seed` of the tool. Library defaults that are constants (e.g. `DefaultNmfSeed`, `DefaultBootstrapSeed`) stay optional. A tool result must be a pure function of its arguments. | R-determinism (PREAMBLE: deterministic tests); ASCAT `as.integer(Sys.time())` comment in the code |
| D-6 | Handles. The parameter is an optional-in-design `string? workspaceHandle` (MCP-WORKSPACE-001 is being specified in parallel, so only the name and role are fixed here). **Required handle:** `mhcflurry_predict_ic50` takes `weightPackHandle` (the MHCflurry weight pack is a multi-MB binary; `LoadWeightPack(Stream)` is fed from the handle) - this tool is **WAITING ON MCP-WORKSPACE-001** until the helper exists on the branch; no stand-in path is built. **Optional handle, same name pattern:** `oncoTreeHandle` (the three actionability tools; inline `oncoTreeJson` works first), `scoringMatrixHandle` / inline `matrixLines` (SMM/BIMAS, small TSV), `lociHandle` for the large `loci` / `segments` / `snps` arrays of the ASCAT / Battenberg tools (inline arrays stay valid for small inputs; handle variant WAITING). The inline variants are built first, the handle variants are additive. | roadmap MCP-WORKSPACE-001; task |
| D-7 | Annotations: `ReadOnly = true` on every tool (pure computation); `OpenWorld = false` should be set (ASM-3). | S2.1-S2.3, S4 |

---

## Limitation-error contract (guarded units ONCO-MHC-001 and ONCO-IMMUNE-001)

**Rule:** a guarded call never returns a number when the effective `LimitationPolicy` mode forbids it; the model receives a
**tool execution error** (`isError: true`, S1 point 1 / S2.5), not a protocol error and not a silent value.

**Server policy (ASM-1, needs owner confirmation, OQ-1):** `Program.cs` sets `LimitationPolicy.DefaultMode = Strict` at start-up
(the library default `Moderate` would let the matrix-based and ESTIMATE-purity paths return numbers whose caveats - no validated
matrix; Affymetrix-calibrated purity transform - the model cannot see). The human operator can relax it with the environment
variable `SEQERON_LIMITATION_MODE = strict | moderate | permissive` at server launch; the model has **no** tool parameter to change it.

**Shape.** The server's call-tool filter catches `SeqeronLimitationException` and returns (no exception):

```json
{
  "isError": true,
  "content": [ { "type": "text", "text": "<the same JSON, serialised>" } ],
  "structuredContent": {
    "error": {
      "code": "limitation",
      "limitationId": "ONCO-MHC-001",
      "category": "DataBlocked",
      "branch": "matrix (SMM / BIMAS) pMHC binding prediction",
      "minimumMode": "Moderate",
      "effectiveMode": "Strict",
      "summary": "...", "relatedTo": "...", "workaround": "...",
      "reportPath": "docs/Validation/reports/ONCO-MHC-001.md",
      "stop": true,
      "researchGrade": "research-grade, alpha, not for clinical or diagnostic use"
    }
  }
}
```

Field sources: `limitationId, category, branch, minimumMode, summary (LimitationInfo.Summary), relatedTo, workaround, reportPath` come from `SeqeronLimitationException` / `LimitationCatalog.Get(id)` (S6); `effectiveMode` from `LimitationPolicy.CurrentMode`; `code` is the constant `"limitation"`; `stop: true` is the signal for MCP-VACCINE-FLOW-001's stop rule at guarded units. The message text is the exception message verbatim (it already names the workaround). The filter is the only place that knows the exception type; the tool methods stay free of limitation logic.

**Guarded tools (6):** `predict_binding_half_life_bimas`, `predict_ic50_smm`, `predict_and_classify_smm` (ONCO-MHC-001); `estimate_tumor_purity_from_estimate_score`, `deconvolute_immune_cells`, `deconvolute_immune_cells_nusvr` (ONCO-IMMUNE-001).
**Not guarded in code but scope-limited (3):** `mhcflurry_predict_ic50` (affinity only; no presentation / processing model), `estimate_immune_infiltration` (**returns the ESTIMATE-transformed `tumorPurity` unguarded - finding F-1**), `bundled_abis_signature_matrix` (ABIS, not LM22). Their descriptions carry the sentence "ABIS signature, not CIBERSORT-LM22" / "affinity only, not presentation" (ASM-5).

---

## Tool inventory (every public member of `Seqeron.Genomics.Oncology`)

Enumeration method: a script (`/tmp`-scratch, not committed) reads the 15 files for `public static` callable members (methods, factories,
static properties) = **250 members**; `public const` fields (**112**) and `public static readonly` data fields are listed separately.
Instance members of records/classes (`OncoTree.CoveredTypes()`, `FindByName`, record properties) are reachable only through their
static factory/parent and are not independent entry points. Rule for NOT-A-TOOL (applied uniformly): (a) constant / static data / preset
selected by name; (b) overload folded into a tool (same inputs plus optional parameters, or single-item form of a list tool);
(c) `Try*` variant of a throwing member (the tool reports the failure as an error); (d) internal helper, builder, hash or seed made
public for parity with a reference tool; (e) loader or bulk table whose result is not model-facing (the data arrives as an input
parameter or handle); (f) feature encoders. Everything else is a TOOL.
Expected values for **every** tool come from the Evidence file in the "Backing Evidence" column (datasets and MUST rows of the same
unit TestSpec); the per-tool value row actually used is named in `tests/TestSpecs/MCP-ONCO-001.md` section 4.

**Result: 250 callable members -> 206 map to tools (overloads included), 44 are NOT-A-TOOL. 187 distinct tools.**
Of the 187: 6 guarded (limitation error), 4 handle-dependent in their file-based variant (`mhcflurry_predict_ic50`; `assess_tumor_type_actionability`, `assess_diagnostic_implications`, `assess_prognostic_implications` - WAITING ON MCP-WORKSPACE-001, the last three have an inline path), 5 take a required `seed` (`segment_allele_specific_aspcf`, `segment_allele_specific_aspcf_samples`, `fit_subclonal_copy_number_bootstrap`, `call_battenberg_subclones`, `fit_binomial_mixture`).

| # | File:line | Member (signature, abridged) | Disposition | Backing Evidence | Note |
|---|---|---|---|---|---|
| 1 | ImmuneAnalyzer:398 | `InfiltrationResult EstimateInfiltration( IReadOnlyDictionary<string, double> expressionProfile, IReadOnlyLi...` | TOOL `estimate_immune_infiltration` | ONCO-IMMUNE-001 |  |
| 2 | ImmuneAnalyzer:469 | `double EstimateTumorPurity(double estimateScore)` | TOOL `estimate_tumor_purity_from_estimate_score` | ONCO-IMMUNE-001 | GUARDED ONCO-IMMUNE-001 |
| 3 | ImmuneAnalyzer:512 | `DeconvolutionResult DeconvoluteImmuneCells( IReadOnlyDictionary<string, double> expressionProfile, IReadOnl...` | TOOL `deconvolute_immune_cells` | ONCO-IMMUNE-001 | GUARDED ONCO-IMMUNE-001 |
| 4 | ImmuneAnalyzer:654 | `NuSvrDeconvolutionResult DeconvoluteImmuneCellsNuSvr( IReadOnlyDictionary<string, double> expressionProfile...` | TOOL `deconvolute_immune_cells_nusvr` | ONCO-IMMUNE-001 | GUARDED ONCO-IMMUNE-001 |
| 5 | ImmuneAnalyzer:809 | `IReadOnlyDictionary<string, IReadOnlyDictionary<string, double>> LoadSignatureMatrix( IEnumerable<string> t...` | NOT-A-TOOL | ONCO-IMMUNE-001 | TSV loader; the matrix is an inline input of the deconvolution tools |
| 6 | ImmuneAnalyzer:894 | `IReadOnlyDictionary<string, IReadOnlyDictionary<string, double>> LoadBundledAbisSignatureMatrix()` | TOOL `bundled_abis_signature_matrix` | ONCO-IMMUNE-001 |  |
| 7 | MhcflurryAffinityPredictor:170 | `IReadOnlyDictionary<string, string> GetAllelePseudosequences()` | NOT-A-TOOL | ONCO-MHC-001 | bulk table (thousands of alleles): would flood the model context; per-allele lookup is mhcflurry_pseudosequence |
| 8 | MhcflurryAffinityPredictor:179 | `string GetPseudosequence(string allele)` | TOOL `mhcflurry_pseudosequence` | ONCO-MHC-001 |  |
| 9 | MhcflurryAffinityPredictor:245 | `double[] EncodePeptide(string peptide)` | NOT-A-TOOL | ONCO-MHC-001 | internal feature encoder made public (no model-facing meaning) |
| 10 | MhcflurryAffinityPredictor:313 | `double[] EncodePseudosequence(string pseudosequence)` | NOT-A-TOOL | ONCO-MHC-001 | internal feature encoder made public |
| 11 | MhcflurryAffinityPredictor:492 | `double ToIc50(double output)` | NOT-A-TOOL | ONCO-MHC-001 | network-output transform, folded into mhcflurry_predict_ic50 (Evidence: to_ic50(x)=50000^(1-x)) |
| 12 | MhcflurryAffinityPredictor:510 | `IReadOnlyList<Network> LoadWeightPack(Stream stream)` | NOT-A-TOOL | ONCO-MHC-001 | Stream loader of the weight pack; the pack arrives as workspace handle parameter of mhcflurry_predict_ic50 (WAITING ON MCP-WORKSPACE-001) |
| 13 | MhcflurryAffinityPredictor:613 | `double PredictIc50(IReadOnlyList<Network> networks, string peptide, string allele)` | TOOL `mhcflurry_predict_ic50` | ONCO-MHC-001 | PredictIc50 / WithPseudosequence / PredictAndClassify folded (allele XOR pseudosequence; result carries strength) |
| 14 | MhcflurryAffinityPredictor:630 | `double PredictIc50WithPseudosequence( IReadOnlyList<Network> networks, string peptide, string pseudosequence)` | NOT-A-TOOL | ONCO-MHC-001 | overload folded into mhcflurry_predict_ic50 |
| 15 | MhcflurryAffinityPredictor:667 | `(double Ic50Nm, OncologyAnalyzer.BindingStrength Strength) PredictAndClassify( IReadOnlyList<Network> netwo...` | NOT-A-TOOL | ONCO-MHC-001 | overload folded into mhcflurry_predict_ic50 |
| 16 | OncoTree:281 | `OncoTree Parse(string json)` | NOT-A-TOOL | ONCO-ACTION-001 | OncoTree.Parse JSON loader: not serialisable; the the OncoTree document is an inline `oncoTreeJson` / handle parameter of the three actionability tools, the tumour type is selected by name (OQ-5) |
| 17 | OncologyAnalyzer.Actionability:216 | `FdaEvidenceLevel ToFdaEvidenceLevel(OncoKbLevel level)` | TOOL `to_fda_evidence_level` | ONCO-ACTION-001 |  |
| 18 | OncologyAnalyzer.Actionability:235 | `OncoKbLevel GetDefaultPropagationLevel(OncoKbLevel level, TumorForm evidenceForm, TumorForm tumorForm)` | TOOL `default_propagation_level` | ONCO-ACTION-001 |  |
| 19 | OncologyAnalyzer.Actionability:265 | `TumorTypeActionability AssessTumorTypeActionability( string gene, string alteration, IEnumerable<CuratedThe...` | TOOL `assess_tumor_type_actionability` | ONCO-ACTION-001 | OncoTree via oncoTreeJson / handle |
| 20 | OncologyAnalyzer.Actionability:296 | `ImplicationAssessment<OncoKbDiagnosticLevel> AssessDiagnosticImplications( IEnumerable<CuratedImplication<O...` | TOOL `assess_diagnostic_implications` | ONCO-ACTION-001 |  |
| 21 | OncologyAnalyzer.Actionability:306 | `ImplicationAssessment<OncoKbPrognosticLevel> AssessPrognosticImplications( IEnumerable<CuratedImplication<O...` | TOOL `assess_prognostic_implications` | ONCO-ACTION-001 |  |
| 22 | OncologyAnalyzer.Actionability:318 | `SampleActionability AssessSampleActionability(IEnumerable<AnnotatedSampleVariant> variants)` | TOOL `assess_sample_actionability` | ONCO-ACTION-001 |  |
| 23 | OncologyAnalyzer.ClinicalMisc:251 | `HlaAllele ParseHlaAllele(string alleleName)` | TOOL `parse_hla_allele` | ONCO-HLA-001 | + Try-variant folded (invalid -> structured error) |
| 24 | OncologyAnalyzer.ClinicalMisc:267 | `bool TryParseHlaAllele(string? alleleName, out HlaAllele allele)` | NOT-A-TOOL | ONCO-HLA-001 | Try-variant of parse_hla_allele |
| 25 | OncologyAnalyzer.ClinicalMisc:284 | `HlaAlleleGroup ParseHlaAlleleGroup(string groupName)` | TOOL `parse_hla_allele_group` | ONCO-HLA-001 |  |
| 26 | OncologyAnalyzer.ClinicalMisc:296 | `bool TryParseHlaAlleleGroup(string? groupName, out HlaAlleleGroup group)` | NOT-A-TOOL | ONCO-HLA-001 | Try-variant of parse_hla_allele_group |
| 27 | OncologyAnalyzer.ClinicalMisc:441 | `HlaLohResult DetectHlaLoh(HlaAlleleCopyNumber alleleCopyNumber)` | TOOL `detect_hla_loh` | ONCO-HLA-001 |  |
| 28 | OncologyAnalyzer.ClinicalMisc:671 | `IReadOnlyList<HlaMismatchSite> FindHlaMismatchSites(AlignmentResult alignment)` | TOOL `find_hla_mismatch_sites` | ONCO-HLA-001 |  |
| 29 | OncologyAnalyzer.ClinicalMisc:717 | `IReadOnlyDictionary<int, int> CountHlaUniqueReads( IEnumerable<HlaReadSpan> reads, IEnumerable<int> mismatc...` | TOOL `count_hla_unique_reads` | ONCO-HLA-001 |  |
| 30 | OncologyAnalyzer.ClinicalMisc:778 | `HlaAlleleLossEstimate EstimateHlaAlleleLoss( HlaAlleleCoverage allele1, HlaAlleleCoverage allele2, IReadOnl...` | TOOL `estimate_hla_allele_loss` | ONCO-HLA-001 |  |
| 31 | OncologyAnalyzer.ClinicalMisc:1331 | `int CompareLevels(OncoKbLevel a, OncoKbLevel b)` | TOOL `compare_oncokb_levels` | ONCO-ACTION-001 |  |
| 32 | OncologyAnalyzer.ClinicalMisc:1372 | `OncoKbLevel ClassifyActionabilityLevel(VariantActionabilityInput variant)` | TOOL `classify_actionability_level` | ONCO-ACTION-001 |  |
| 33 | OncologyAnalyzer.ClinicalMisc:1390 | `IReadOnlyList<ActionabilityAssessment> AssessActionability( IEnumerable<VariantActionabilityInput> variants)` | TOOL `assess_actionability` | ONCO-ACTION-001 |  |
| 34 | OncologyAnalyzer.ClinicalMisc:1418 | `IReadOnlyList<TherapyAssociation> GetTherapyRecommendations(VariantActionabilityInput variant)` | TOOL `get_therapy_recommendations` | ONCO-ACTION-001 |  |
| 35 | OncologyAnalyzer.ClinicalMisc:1432 | `bool IsStandardCare(OncoKbLevel level)` | TOOL `is_standard_care_level` | ONCO-ACTION-001 |  |
| 36 | OncologyAnalyzer.ClinicalMisc:1564 | `int CountCopyNumberStateOscillations(IReadOnlyList<int> segmentCopyNumbers)` | TOOL `count_copy_number_state_oscillations` | ONCO-SV-001 |  |
| 37 | OncologyAnalyzer.ClinicalMisc:1591 | `BreakpointClusteringResult TestBreakpointClustering(IReadOnlyList<long> breakpointPositions)` | TOOL `test_breakpoint_clustering` | ONCO-SV-001 |  |
| 38 | OncologyAnalyzer.ClinicalMisc:1640 | `ComplexRearrangementResult ClassifyComplexRearrangement(ComplexRearrangementInput input)` | TOOL `classify_complex_rearrangement` | ONCO-SV-001 |  |
| 39 | OncologyAnalyzer.Clonality:103 | `ClonalityResult ClassifyClonality(IEnumerable<ClonalityVariant> variants, double purity)` | TOOL `classify_clonality` | ONCO-CLONAL-001 |  |
| 40 | OncologyAnalyzer.Clonality:142 | `IReadOnlyList<int> IdentifyClonalMutations(IEnumerable<double> ccfValues)` | TOOL `identify_clonal_mutations` | ONCO-CLONAL-001 |  |
| 41 | OncologyAnalyzer.Clonality:342 | `CcfEstimate EstimateCcf(double vaf, double purity, int tumorCopyNumber, int multiplicity)` | TOOL `estimate_ccf` | ONCO-CCF-001 |  |
| 42 | OncologyAnalyzer.Clonality:405 | `CcfClustering ClusterCcfValues(IReadOnlyList<double> ccfValues, int clusterCount)` | TOOL `cluster_ccf_values` | ONCO-CCF-001 | 2 overloads folded: clusterCount \| minClusters+maxClusters |
| 43 | OncologyAnalyzer.Clonality:450 | `CcfClustering ClusterCcfValues(IReadOnlyList<double> ccfValues, int minClusters, int maxClusters)` | TOOL `cluster_ccf_values` | ONCO-CCF-001 | 2 overloads folded: clusterCount \| minClusters+maxClusters |
| 44 | OncologyAnalyzer.Clonality:1057 | `bool IsCanonicalChipGene(string? gene, IReadOnlyCollection<string>? chipGenes = null)` | TOOL `is_canonical_chip_gene` | ONCO-CHIP-001 |  |
| 45 | OncologyAnalyzer.Clonality:1095 | `IReadOnlyList<ChipVariant> IdentifyCHIPVariants( IEnumerable<ChipVariant> variants, IReadOnlyCollection<str...` | TOOL `identify_chip_variants` | ONCO-CHIP-001 |  |
| 46 | OncologyAnalyzer.Clonality:1171 | `IReadOnlyList<ChipVariant> FilterCHIP( IEnumerable<ChipVariant> variants, IEnumerable<ChipVariant> whiteBlo...` | TOOL `filter_chip` | ONCO-CHIP-001 |  |
| 47 | OncologyAnalyzer.Clonality:1344 | `IReadOnlyList<VariantOriginCall> CallVariantOrigin( IEnumerable<ChipVariant> variants, IEnumerable<WbcObser...` | TOOL `call_variant_origin` | ONCO-CHIP-001 |  |
| 48 | OncologyAnalyzer.CopyNumberPloidy:87 | `double Log2RatioToCopyNumber(double log2Ratio, double ploidy = DiploidReferencePloidy)` | TOOL `log2_ratio_to_copy_number` | ONCO-CNA-001 | 2 overloads: optional purity |
| 49 | OncologyAnalyzer.CopyNumberPloidy:106 | `double Log2RatioToCopyNumber(double log2Ratio, double ploidy, double purity)` | TOOL `log2_ratio_to_copy_number` | ONCO-CNA-001 | 2 overloads: optional purity |
| 50 | OncologyAnalyzer.CopyNumberPloidy:156 | `int CallCopyNumber( double log2Ratio, IReadOnlyList<double>? thresholds = null, double ploidy = DiploidRefe...` | TOOL `call_copy_number` | ONCO-CNA-001 | 2 overloads: optional purity |
| 51 | OncologyAnalyzer.CopyNumberPloidy:186 | `int CallCopyNumber( double log2Ratio, IReadOnlyList<double>? thresholds, double ploidy, double purity)` | TOOL `call_copy_number` | ONCO-CNA-001 | 2 overloads: optional purity |
| 52 | OncologyAnalyzer.CopyNumberPloidy:247 | `CopyNumberCall ClassifyCopyNumber( double log2Ratio, IReadOnlyList<double>? thresholds = null, double ploid...` | NOT-A-TOOL | ONCO-CNA-001 | single-value form of classify_copy_numbers (overload folded) |
| 53 | OncologyAnalyzer.CopyNumberPloidy:274 | `CopyNumberCall ClassifyCopyNumber( double log2Ratio, IReadOnlyList<double>? thresholds, double ploidy, doub...` | NOT-A-TOOL | ONCO-CNA-001 | single-value form of classify_copy_numbers (overload folded) |
| 54 | OncologyAnalyzer.CopyNumberPloidy:297 | `IReadOnlyList<CopyNumberCall> ClassifyCopyNumbers( IEnumerable<double> log2Ratios, IReadOnlyList<double>? t...` | TOOL `classify_copy_numbers` | ONCO-CNA-001 | 2 overloads: optional purity |
| 55 | OncologyAnalyzer.CopyNumberPloidy:329 | `IReadOnlyList<CopyNumberCall> ClassifyCopyNumbers( IEnumerable<double> log2Ratios, IReadOnlyList<double>? t...` | TOOL `classify_copy_numbers` | ONCO-CNA-001 | 2 overloads: optional purity |
| 56 | OncologyAnalyzer.CopyNumberPloidy:492 | `bool IsFocalAmplification( in CopyNumberArmSegment segment, FocalAmplificationThresholds thresholds)` | TOOL `is_focal_amplification` | ONCO-CNA-002 |  |
| 57 | OncologyAnalyzer.CopyNumberPloidy:538 | `IReadOnlyList<CopyNumberArmSegment> DetectFocalAmplifications( IEnumerable<CopyNumberArmSegment> segments, ...` | TOOL `detect_focal_amplifications` | ONCO-CNA-002 |  |
| 58 | OncologyAnalyzer.CopyNumberPloidy:569 | `IReadOnlyList<string> IdentifyAmplifiedOncogenes( IEnumerable<CopyNumberArmSegment> amplifications)` | TOOL `identify_amplified_oncogenes_by_arm` | ONCO-CNA-002 | overload dispatched to its own tool |
| 59 | OncologyAnalyzer.CopyNumberPloidy:673 | `IReadOnlyList<string> IdentifyAmplifiedOncogenes( IEnumerable<CopyNumberRegion> amplifiedRegions, IReadOnly...` | TOOL `identify_amplified_oncogenes_by_region` | ONCO-CNA-002 | overload dispatched to its own tool |
| 60 | OncologyAnalyzer.CopyNumberPloidy:1730 | `ZigguratOptions Default` | NOT-A-TOOL | — | static default-options property (ZigguratOptions, AsMultiPcfOptions, BattenbergPhasedSegmentationOptions, PurityPeakOptions, SubclonalPeakOptions, FocalAmplificationThresholds, DriverGeneRuleOptions): omitted optional parameters take it |
| 61 | OncologyAnalyzer.CopyNumberPloidy:1823 | `ZigguratDeconstruction DeconstructZiggurat( IReadOnlyList<ZigguratChromosome> chromosomes, IReadOnlyList<IR...` | TOOL `deconstruct_ziggurat` | ONCO-CNA-002 |  |
| 62 | OncologyAnalyzer.CopyNumberPloidy:1944 | `IReadOnlyList<ZigguratEvent> DetectFocalAmplificationEvents( ZigguratDeconstruction deconstruction, FocalAm...` | TOOL `detect_focal_amplification_events` | ONCO-CNA-002 |  |
| 63 | OncologyAnalyzer.CopyNumberPloidy:2261 | `bool IsHomozygousDeletion( in CopyNumberArmSegment segment, IReadOnlyList<double>? thresholds = null, doubl...` | TOOL `is_homozygous_deletion` | ONCO-CNA-003 | 2 overloads: optional purity |
| 64 | OncologyAnalyzer.CopyNumberPloidy:2289 | `bool IsHomozygousDeletion( in CopyNumberArmSegment segment, IReadOnlyList<double>? thresholds, double ploid...` | TOOL `is_homozygous_deletion` | ONCO-CNA-003 | 2 overloads: optional purity |
| 65 | OncologyAnalyzer.CopyNumberPloidy:2317 | `IReadOnlyList<CopyNumberArmSegment> DetectHomozygousDeletions( IEnumerable<CopyNumberArmSegment> segments, ...` | TOOL `detect_homozygous_deletions` | ONCO-CNA-003 | 2 overloads: optional purity |
| 66 | OncologyAnalyzer.CopyNumberPloidy:2356 | `IReadOnlyList<CopyNumberArmSegment> DetectHomozygousDeletions( IEnumerable<CopyNumberArmSegment> segments, ...` | TOOL `detect_homozygous_deletions` | ONCO-CNA-003 | 2 overloads: optional purity |
| 67 | OncologyAnalyzer.CopyNumberPloidy:2390 | `IReadOnlyList<string> IdentifyDeletedTumorSuppressors( IEnumerable<CopyNumberArmSegment> deletions)` | TOOL `identify_deleted_tumor_suppressors_by_arm` | ONCO-CNA-003 | overload dispatched to its own tool |
| 68 | OncologyAnalyzer.CopyNumberPloidy:2442 | `IReadOnlyList<string> IdentifyDeletedTumorSuppressors( IEnumerable<CopyNumberRegion> deletedRegions, IReadO...` | TOOL `identify_deleted_tumor_suppressors_by_region` | ONCO-CNA-003 | overload dispatched to its own tool |
| 69 | OncologyAnalyzer.CopyNumberPloidy:2565 | `IReadOnlyList<long> GetAutosomeLengths(ReferenceGenome genome)` | TOOL `autosome_lengths` | ONCO-CNA-002 |  |
| 70 | OncologyAnalyzer.CopyNumberPloidy:2582 | `long GetAutosomalGenomeLength(ReferenceGenome genome)` | TOOL `autosomal_genome_length` | ONCO-CNA-002 |  |
| 71 | OncologyAnalyzer.CopyNumberPloidy:2693 | `IReadOnlyList<ChromosomeArms> GetChromosomeArmLengths(ReferenceGenome genome)` | TOOL `chromosome_arm_lengths` | ONCO-CNA-002 |  |
| 72 | OncologyAnalyzer.CopyNumberPloidy:2746 | `double EstimatePloidy(IEnumerable<AlleleSpecificSegment> segments)` | TOOL `estimate_tumor_ploidy` | ONCO-PLOIDY-001 | 2 overloads: optional probeCounts |
| 73 | OncologyAnalyzer.CopyNumberPloidy:2800 | `bool DetectWholeGenomeDoubling(IEnumerable<AlleleSpecificSegment> segments)` | TOOL `detect_whole_genome_doubling` | ONCO-PLOIDY-001 | 2 overloads: optional genome |
| 74 | OncologyAnalyzer.CopyNumberPloidy:2824 | `bool DetectWholeGenomeDoubling( IEnumerable<AlleleSpecificSegment> segments, ReferenceGenome genome)` | TOOL `detect_whole_genome_doubling` | ONCO-PLOIDY-001 | 2 overloads: optional genome |
| 75 | OncologyAnalyzer.CopyNumberPloidy:2883 | `bool DetectWholeGenomeDoublingFromSuppliedLength(IEnumerable<AlleleSpecificSegment> segments)` | TOOL `detect_whole_genome_doubling_supplied_length` | ONCO-PLOIDY-001 |  |
| 76 | OncologyAnalyzer.CopyNumberPloidy:2970 | `double EstimatePloidy(IEnumerable<AlleleSpecificSegment> segments, IEnumerable<int> probeCounts)` | TOOL `estimate_tumor_ploidy` | ONCO-PLOIDY-001 | 2 overloads: optional probeCounts |
| 77 | OncologyAnalyzer.CopyNumberPloidy:3095 | `AscatGenomeMetrics ComputeAscatGenomeMetrics(IEnumerable<AlleleSpecificSegment> segments)` | TOOL `ascat_genome_metrics` | ONCO-PLOIDY-001 |  |
| 78 | OncologyAnalyzer.CopyNumberPloidy:3323 | `(long Start, long End) XNonParHg19` | NOT-A-TOOL | ONCO-ASCAT-001 | static coordinate constant, used through the sexModel name |
| 79 | OncologyAnalyzer.CopyNumberPloidy:3326 | `(long Start, long End) XNonParHg38` | NOT-A-TOOL | ONCO-ASCAT-001 | static coordinate constant, used through the sexModel name |
| 80 | OncologyAnalyzer.CopyNumberPloidy:3329 | `(long Start, long End) XNonParChm13` | NOT-A-TOOL | ONCO-ASCAT-001 | static coordinate constant, used through the sexModel name |
| 81 | OncologyAnalyzer.CopyNumberPloidy:3332 | `AscatSexModel Female` | NOT-A-TOOL | ONCO-ASCAT-001 | static AscatSexModel preset; selected by name in the ASCAT tools (sexModel string) |
| 82 | OncologyAnalyzer.CopyNumberPloidy:3335 | `AscatSexModel Male` | NOT-A-TOOL | ONCO-ASCAT-001 | static AscatSexModel preset; selected by name in the ASCAT tools (sexModel string) |
| 83 | OncologyAnalyzer.CopyNumberPloidy:3366 | `AscatSexModel MaleWithXNonPar(ReferenceGenome genome)` | NOT-A-TOOL | ONCO-ASCAT-001 | factory for AscatSexModel; selected by name ("male_x_nonpar") + genome in the ASCAT tools |
| 84 | OncologyAnalyzer.CopyNumberPloidy:3470 | `int DefaultSeed()` | NOT-A-TOOL | ONCO-ASCAT-001 | wall-clock seed (ASCAT as.integer(Sys.time())): non-deterministic; the tools REQUIRE an explicit integer seed (ASM-SEED) |
| 85 | OncologyAnalyzer.CopyNumberPloidy:3605 | `IReadOnlyList<AlleleSpecificSegmentSummary> SegmentAlleleSpecific( IEnumerable<AlleleSpecificLocus> loci, d...` | TOOL `segment_allele_specific` | ONCO-ASCAT-001 |  |
| 86 | OncologyAnalyzer.CopyNumberPloidy:4049 | `PurityPloidyFit FitPurityPloidy( IReadOnlyList<AlleleSpecificSegmentSummary> segments, double purityMin = 0...` | TOOL `fit_purity_ploidy` | ONCO-ASCAT-001 | 2 overloads folded: optional sexModel |
| 87 | OncologyAnalyzer.CopyNumberPloidy:4080 | `PurityPloidyFit FitPurityPloidy( IReadOnlyList<AlleleSpecificSegmentSummary> segments, AscatSexModel sexMod...` | TOOL `fit_purity_ploidy` | ONCO-ASCAT-001 | 2 overloads folded: optional sexModel |
| 88 | OncologyAnalyzer.CopyNumberPloidy:4107 | `bool TryFitPurityPloidy( IReadOnlyList<AlleleSpecificSegmentSummary> segments, out PurityPloidyFit fit, dou...` | NOT-A-TOOL | ONCO-ASCAT-001 | Try-variant of fit_purity_ploidy (a no-fit result is returned as a structured "fit": null with reason) |
| 89 | OncologyAnalyzer.CopyNumberPloidy:4123 | `bool TryFitPurityPloidy( IReadOnlyList<AlleleSpecificSegmentSummary> segments, AscatSexModel sexModel, out ...` | NOT-A-TOOL | ONCO-ASCAT-001 | Try-variant of fit_purity_ploidy (a no-fit result is returned as a structured "fit": null with reason) |
| 90 | OncologyAnalyzer.CopyNumberPloidy:4347 | `PurityPloidyFit EvaluatePurityPloidy( IReadOnlyList<AlleleSpecificSegmentSummary> segments, double purity, ...` | TOOL `evaluate_purity_ploidy` | ONCO-ASCAT-001 | 2 overloads folded |
| 91 | OncologyAnalyzer.CopyNumberPloidy:4366 | `PurityPloidyFit EvaluatePurityPloidy( IReadOnlyList<AlleleSpecificSegmentSummary> segments, AscatSexModel s...` | TOOL `evaluate_purity_ploidy` | ONCO-ASCAT-001 | 2 overloads folded |
| 92 | OncologyAnalyzer.CopyNumberPloidy:4416 | `PurityPloidyFit FitPurityPloidyFromAspcf( AspcfSegmentation segmentation, double purityMin = 0.1, double pu...` | TOOL `fit_purity_ploidy_from_aspcf` | ONCO-ASCAT-001 | 2 overloads folded |
| 93 | OncologyAnalyzer.CopyNumberPloidy:4452 | `PurityPloidyFit FitPurityPloidyFromAspcf( AspcfSegmentation segmentation, AscatSexModel sexModel, double pu...` | TOOL `fit_purity_ploidy_from_aspcf` | ONCO-ASCAT-001 | 2 overloads folded |
| 94 | OncologyAnalyzer.CopyNumberPloidy:4477 | `bool TryFitPurityPloidyFromAspcf( AspcfSegmentation segmentation, out PurityPloidyFit fit, double purityMin...` | NOT-A-TOOL | ONCO-ASCAT-001 | Try-variant of fit_purity_ploidy_from_aspcf |
| 95 | OncologyAnalyzer.CopyNumberPloidy:4493 | `bool TryFitPurityPloidyFromAspcf( AspcfSegmentation segmentation, AscatSexModel sexModel, out PurityPloidyF...` | NOT-A-TOOL | ONCO-ASCAT-001 | Try-variant of fit_purity_ploidy_from_aspcf |
| 96 | OncologyAnalyzer.CopyNumberPloidy:4531 | `PurityPloidyFit EvaluatePurityPloidyFromAspcf( AspcfSegmentation segmentation, double purity, double ploidy...` | TOOL `evaluate_purity_ploidy_from_aspcf` | ONCO-ASCAT-001 | 2 overloads folded |
| 97 | OncologyAnalyzer.CopyNumberPloidy:4550 | `PurityPloidyFit EvaluatePurityPloidyFromAspcf( AspcfSegmentation segmentation, AscatSexModel sexModel, doub...` | TOOL `evaluate_purity_ploidy_from_aspcf` | ONCO-ASCAT-001 | 2 overloads folded |
| 98 | OncologyAnalyzer.CopyNumberPloidy:4761 | `int DeriveMultiplicity(double vaf, double purity, int totalCopyNumber, int majorCopyNumber)` | TOOL `derive_mutation_multiplicity` | ONCO-ASCAT-001 |  |
| 99 | OncologyAnalyzer.CopyNumberPloidy:4854 | `IReadOnlyList<AlleleSpecificSegmentSummary> SegmentAlleleSpecificAspcf( IEnumerable<AlleleSpecificLocus> lo...` | TOOL `segment_allele_specific_aspcf` | ONCO-ASCAT-001 | 3 overloads folded: germline/male-X optional; seed required |
| 100 | OncologyAnalyzer.CopyNumberPloidy:5571 | `AspcfSegmentation SegmentAlleleSpecificAspcf( IEnumerable<AlleleSpecificLocus> loci, IReadOnlyList<bool> ge...` | TOOL `segment_allele_specific_aspcf` | ONCO-ASCAT-001 | 3 overloads folded: germline/male-X optional; seed required |
| 101 | OncologyAnalyzer.CopyNumberPloidy:5595 | `AspcfSegmentation SegmentAlleleSpecificAspcf( IEnumerable<AlleleSpecificLocus> loci, IReadOnlyList<bool> ge...` | TOOL `segment_allele_specific_aspcf` | ONCO-ASCAT-001 | 3 overloads folded: germline/male-X optional; seed required |
| 102 | OncologyAnalyzer.CopyNumberPloidy:5636 | `IReadOnlyList<AspcfSegmentation> SegmentAlleleSpecificAspcfSamples( IReadOnlyList<AspcfSampleInput> samples...` | TOOL `segment_allele_specific_aspcf_samples` | ONCO-ASCAT-001 | seed required (library default = wall clock) |
| 103 | OncologyAnalyzer.CopyNumberPloidy:6377 | `AsMultiPcfOptions Default` | NOT-A-TOOL | — | static default-options property (ZigguratOptions, AsMultiPcfOptions, BattenbergPhasedSegmentationOptions, PurityPeakOptions, SubclonalPeakOptions, FocalAmplificationThresholds, DriverGeneRuleOptions): omitted optional parameters take it |
| 104 | OncologyAnalyzer.CopyNumberPloidy:6450 | `IReadOnlyList<AspcfSegmentation> SegmentAlleleSpecificAsMultiPcf( IReadOnlyList<IReadOnlyList<AlleleSpecifi...` | TOOL `segment_allele_specific_as_multipcf` | ONCO-ASCAT-001 |  |
| 105 | OncologyAnalyzer.CopyNumberPloidy:7349 | `IReadOnlyList<SubclonalSegmentFit> FitSubclonalCopyNumber( IReadOnlyList<AlleleSpecificSegmentSummary> segm...` | TOOL `fit_subclonal_copy_number` | ONCO-ASCAT-001 |  |
| 106 | OncologyAnalyzer.CopyNumberPloidy:7423 | `IReadOnlyList<SubclonalSegmentTestedFit> FitSubclonalCopyNumberWithSnpTest( IReadOnlyList<SubclonalSegmentS...` | TOOL `fit_subclonal_copy_number_snp_test` | ONCO-ASCAT-001 |  |
| 107 | OncologyAnalyzer.CopyNumberPloidy:7699 | `IReadOnlyList<BattenbergSegmentCall> FitSubclonalCopyNumberWithBootstrap( IReadOnlyList<SubclonalSegmentSnp...` | TOOL `fit_subclonal_copy_number_bootstrap` | ONCO-ASCAT-001 | seed required |
| 108 | OncologyAnalyzer.CopyNumberPloidy:8053 | `BattenbergPhasedSegmentationOptions Default` | NOT-A-TOOL | — | static default-options property (ZigguratOptions, AsMultiPcfOptions, BattenbergPhasedSegmentationOptions, PurityPeakOptions, SubclonalPeakOptions, FocalAmplificationThresholds, DriverGeneRuleOptions): omitted optional parameters take it |
| 109 | OncologyAnalyzer.CopyNumberPloidy:8136 | `IReadOnlyList<PhasedBafSegmentedSnp> SegmentPhasedBaf( IReadOnlyList<PhasedBafSnp> snps, BattenbergPhasedSe...` | TOOL `segment_phased_baf` | ONCO-ASCAT-001 |  |
| 110 | OncologyAnalyzer.CopyNumberPloidy:8209 | `IReadOnlyList<SubclonalSegmentSnpBafs> BuildBattenbergSegments( IReadOnlyList<PhasedBafSegmentedSnp> segmen...` | TOOL `build_battenberg_segments` | ONCO-ASCAT-001 |  |
| 111 | OncologyAnalyzer.CopyNumberPloidy:9052 | `BattenbergSegmentMerge MergeBattenbergSegments( IReadOnlyList<BattenbergSegmentCall> calls, IReadOnlyList<P...` | TOOL `merge_battenberg_segments` | ONCO-ASCAT-001 |  |
| 112 | OncologyAnalyzer.CopyNumberPloidy:9194 | `BattenbergHighCopyNumberMask MaskHighCopyNumberSegments( IReadOnlyList<BattenbergSegmentCall> calls, IReadO...` | TOOL `mask_high_copy_number_segments` | ONCO-ASCAT-001 |  |
| 113 | OncologyAnalyzer.CopyNumberPloidy:9273 | `BattenbergSubcloneCalls CallBattenbergSubclones( IReadOnlyList<PhasedBafSegmentedSnp> segmentedSnps, IReadO...` | TOOL `call_battenberg_subclones` | ONCO-ASCAT-001 | seed required |
| 114 | OncologyAnalyzer.CopyNumberPloidy:9806 | `IReadOnlyList<(int Major, int Minor)> SimpleClonalKaryotypes` | NOT-A-TOOL | ONCO-PURITY-001 | static table (property of PurityPeakOptions) |
| 115 | OncologyAnalyzer.CopyNumberPloidy:9810 | `PurityPeakOptions Default` | NOT-A-TOOL | — | static default-options property (ZigguratOptions, AsMultiPcfOptions, BattenbergPhasedSegmentationOptions, PurityPeakOptions, SubclonalPeakOptions, FocalAmplificationThresholds, DriverGeneRuleOptions): omitted optional parameters take it |
| 116 | OncologyAnalyzer.CopyNumberPloidy:9973 | `PurityPeakAnalysis AnalyzePurityPeaks( IEnumerable<PurityPeakMutation> mutations, double purity, PurityPeak...` | TOOL `analyze_purity_peaks` | ONCO-PURITY-001 |  |
| 117 | OncologyAnalyzer.CopyNumberPloidy:10376 | `ComplexKaryotypePeakAnalysis AnalyzeComplexKaryotypePeaks( IEnumerable<PurityPeakMutation> mutations, doubl...` | TOOL `analyze_complex_karyotype_peaks` | ONCO-PURITY-001 |  |
| 118 | OncologyAnalyzer.CopyNumberPloidy:10615 | `SubclonalPeakOptions Default` | NOT-A-TOOL | — | static default-options property (ZigguratOptions, AsMultiPcfOptions, BattenbergPhasedSegmentationOptions, PurityPeakOptions, SubclonalPeakOptions, FocalAmplificationThresholds, DriverGeneRuleOptions): omitted optional parameters take it |
| 119 | OncologyAnalyzer.CopyNumberPloidy:10715 | `IReadOnlyList<SubclonalSegmentPeakResult> AnalyzeSubclonalPurityPeaks( IEnumerable<SubclonalPeakSegment> se...` | TOOL `analyze_subclonal_purity_peaks` | ONCO-PURITY-001 |  |
| 120 | OncologyAnalyzer.CopyNumberPloidy:11070 | `(BinomialMixtureFit Best, IReadOnlyList<BinomialMixtureFit?> Grid) FitBinomialMixture( IReadOnlyList<int> s...` | TOOL `fit_binomial_mixture` | ONCO-PURITY-001 | seed required |
| 121 | OncologyAnalyzer.CtdnaMrdChip:28 | `double CtDnaDetectionProbability( int genomeEquivalents, double mutantAlleleFraction, int reporterCount = 1)` | TOOL `ctdna_detection_probability` | ONCO-MRD-001 |  |
| 122 | OncologyAnalyzer.CtdnaMrdChip:74 | `double ExpectedMutantMolecules( int genomeEquivalents, double mutantAlleleFraction, int reporterCount = 1)` | TOOL `expected_mutant_molecules` | ONCO-MRD-001 |  |
| 123 | OncologyAnalyzer.CtdnaMrdChip:114 | `bool IsCtDnaDetected( int genomeEquivalents, double mutantAlleleFraction, int reporterCount = 1, double min...` | TOOL `is_ctdna_detected` | ONCO-MRD-001 |  |
| 124 | OncologyAnalyzer.CtdnaMrdChip:148 | `double CalculateTumorFraction(IEnumerable<VariantObservation> variants)` | TOOL `ctdna_tumor_fraction` | ONCO-CTDNA-001 |  |
| 125 | OncologyAnalyzer.CtdnaMrdChip:170 | `double CalculateMeanVaf(IEnumerable<VariantObservation> variants)` | TOOL `ctdna_mean_vaf` | ONCO-CTDNA-001 |  |
| 126 | OncologyAnalyzer.CtdnaMrdChip:219 | `double HaploidGenomeEquivalents(double cfDnaNanograms)` | TOOL `haploid_genome_equivalents` | ONCO-MRD-001 |  |
| 127 | OncologyAnalyzer.CtdnaMrdChip:320 | `bool IsVariantDetected(TumorMarker marker, int minSupportingReads = DefaultMrdMinSupportingReads)` | TOOL `is_mrd_variant_detected` | ONCO-MRD-001 |  |
| 128 | OncologyAnalyzer.CtdnaMrdChip:351 | `MrdResult DetectMRD( IEnumerable<TumorMarker> tumorMarkers, int positivityThreshold = DefaultMrdPositivityT...` | TOOL `detect_mrd` | ONCO-MRD-001 |  |
| 129 | OncologyAnalyzer.CtdnaMrdChip:422 | `MrdLongitudinalResult TrackVariantsOverTime( IEnumerable<IEnumerable<TumorMarker>> timepoints, int positivi...` | TOOL `track_variants_over_time` | ONCO-MRD-001 |  |
| 130 | OncologyAnalyzer.CtdnaMrdChip:572 | `double IntegratedMutantAlleleFractionV2(IEnumerable<InvarLocus> loci)` | TOOL `integrated_mutant_allele_fraction` | ONCO-MRD-001 |  |
| 131 | OncologyAnalyzer.CtdnaMrdChip:637 | `InvarSignalResult EstimateInvarSignal( IEnumerable<InvarLocus> loci, double detectionThreshold = 0.0)` | TOOL `estimate_invar_signal` | ONCO-MRD-001 |  |
| 132 | OncologyAnalyzer.CtdnaMrdChip:677 | `InvarRow Create(double mutant, double wildType, double af, double e, double p0 = 1.0, double p1 = 1.0)` | NOT-A-TOOL | ONCO-MRD-001 | InvarRow factory (internal builder made public) |
| 133 | OncologyAnalyzer.CtdnaMrdChip:985 | `FragmentSizeProfile FromKernelDensity( IReadOnlyDictionary<int, int> mutantCounts, IReadOnlyDictionary<int,...` | TOOL `build_fragment_size_profile` | ONCO-MRD-001 |  |
| 134 | OncologyAnalyzer.CtdnaMrdChip:1025 | `IReadOnlyDictionary<int, int> ExcludeSampleMutantMolecules( IReadOnlyDictionary<int, int> pooledMutantCount...` | TOOL `exclude_sample_mutant_molecules` | ONCO-MRD-001 |  |
| 135 | OncologyAnalyzer.CtdnaMrdChip:1154 | `InvarSignalResult EstimateInvarSignalWithSize( IEnumerable<InvarMolecule> molecules, FragmentSizeProfile si...` | TOOL `estimate_invar_signal_with_size` | ONCO-MRD-001 |  |
| 136 | OncologyAnalyzer.CtdnaMrdChip:1291 | `IReadOnlyList<InvarOutlierResult> SuppressOutlierLoci( IEnumerable<InvarLocus> loci, double outlierSuppress...` | TOOL `suppress_outlier_loci` | ONCO-MRD-001 |  |
| 137 | OncologyAnalyzer.CtdnaMrdChip:1425 | `LocusErrorRate EstimateLocusBackground( IEnumerable<ControlLocusObservation> controlObservations, double co...` | TOOL `estimate_locus_background` | ONCO-MRD-001 |  |
| 138 | OncologyAnalyzer.CtdnaMrdChip:1488 | `bool PassesBothStrandsFilter(int altForwardReads, int altReverseReads)` | TOOL `passes_both_strands_filter` | ONCO-MRD-001 |  |
| 139 | OncologyAnalyzer.CtdnaMrdChip:1541 | `IReadOnlyDictionary<string, InvarContextBackground> EstimateContextBackgrounds( IEnumerable<OffTargetObserv...` | TOOL `estimate_context_backgrounds` | ONCO-MRD-001 |  |
| 140 | OncologyAnalyzer.CtdnaMrdChip:1613 | `bool IsInvarContaminationRisk( IEnumerable<InvarLocus> patientSpecificLoci, double alleleFrequencyThreshold...` | TOOL `is_invar_contamination_risk` | ONCO-MRD-001 |  |
| 141 | OncologyAnalyzer.CtdnaMrdChip:1665 | `InvarDetectionCutoff CalibrateInvarDetectionThreshold( IEnumerable<InvarScoreObservation> patientScores, IE...` | TOOL `calibrate_invar_detection_threshold` | ONCO-MRD-001 |  |
| 142 | OncologyAnalyzer.CtdnaMrdChip:1731 | `IReadOnlyList<InvarScoreObservation> ScoreInvarControl( IEnumerable<InvarMolecule> molecules, FragmentSizeP...` | TOOL `score_invar_control` | ONCO-MRD-001 | seed required (library default 0 is a constant: kept as default) |
| 143 | OncologyAnalyzer.CtdnaMrdChip:1965 | `ChipDriverStatus ClassifyWhoChipDriver(string? gene, ChipMutation mutation)` | TOOL `classify_who_chip_driver` | ONCO-CHIP-001 |  |
| 144 | OncologyAnalyzer.CtdnaMrdChip:2101 | `IReadOnlyList<ChipVariant> IdentifyWhoChipDrivers( IEnumerable<(ChipVariant Variant, ChipMutation Mutation)...` | TOOL `identify_who_chip_drivers` | ONCO-CHIP-001 |  |
| 145 | OncologyAnalyzer.CtdnaMrdChip:2122 | `CfDnaOriginModel BreastProstate` | NOT-A-TOOL | ONCO-CHIP-001 | static CfDnaOriginModel preset; selected by name ("breast_prostate"\|"lung") in the cfDNA-origin tools |
| 146 | OncologyAnalyzer.CtdnaMrdChip:2125 | `CfDnaOriginModel Lung` | NOT-A-TOOL | ONCO-CHIP-001 | static CfDnaOriginModel preset; selected by name ("breast_prostate"\|"lung") in the cfDNA-origin tools |
| 147 | OncologyAnalyzer.CtdnaMrdChip:2270 | `IReadOnlyList<CfDnaOriginCall> CallCfDnaVariantOrigin( IEnumerable<CfDnaWbcCounts> variants, CfDnaOriginMod...` | TOOL `call_cfdna_variant_origin` | ONCO-CHIP-001 |  |
| 148 | OncologyAnalyzer.CtdnaMrdChip:2331 | `double CfDnaExceedsWbcProbability( int cfDnaAltReads, int cfDnaDepth, int wbcAltReads, int wbcDepth, CfDnaO...` | TOOL `cfdna_exceeds_wbc_probability` | ONCO-CHIP-001 |  |
| 149 | OncologyAnalyzer.DriversArtifactsAnnotation:111 | `DriverGeneRuleOptions Default` | NOT-A-TOOL | — | static default-options property (ZigguratOptions, AsMultiPcfOptions, BattenbergPhasedSegmentationOptions, PurityPeakOptions, SubclonalPeakOptions, FocalAmplificationThresholds, DriverGeneRuleOptions): omitted optional parameters take it |
| 150 | OncologyAnalyzer.DriversArtifactsAnnotation:119 | `DriverGeneRuleOptions VogelsteinCountThresholds` | NOT-A-TOOL | ONCO-DRIVER-001 | static options preset; selected by name ("vogelstein_count_thresholds") in classify_gene |
| 151 | OncologyAnalyzer.DriversArtifactsAnnotation:175 | `DriverGeneClassification ClassifyGene(IEnumerable<GeneMutation> mutations)` | TOOL `classify_gene` | ONCO-DRIVER-001 | 2 overloads folded: options by name |
| 152 | OncologyAnalyzer.DriversArtifactsAnnotation:187 | `DriverGeneClassification ClassifyGene( IEnumerable<GeneMutation> mutations, DriverGeneRuleOptions options)` | TOOL `classify_gene` | ONCO-DRIVER-001 | 2 overloads folded: options by name |
| 153 | OncologyAnalyzer.DriversArtifactsAnnotation:250 | `double ScoreDriverPotential(IEnumerable<GeneMutation> mutations)` | TOOL `score_driver_potential` | ONCO-DRIVER-001 |  |
| 154 | OncologyAnalyzer.DriversArtifactsAnnotation:265 | `bool MatchCancerHotspots( GeneMutation mutation, IReadOnlySet<(string Gene, int ProteinPosition)> knownHots...` | TOOL `match_cancer_hotspots` | ONCO-DRIVER-001 |  |
| 155 | OncologyAnalyzer.DriversArtifactsAnnotation:290 | `IReadOnlyList<GeneMutation> IdentifyDriverMutations( IEnumerable<GeneMutation> mutations, IReadOnlySet<(str...` | TOOL `identify_driver_mutations` | ONCO-DRIVER-001 | 2 overloads folded: options by name |
| 156 | OncologyAnalyzer.DriversArtifactsAnnotation:304 | `IReadOnlyList<GeneMutation> IdentifyDriverMutations( IEnumerable<GeneMutation> mutations, IReadOnlySet<(str...` | TOOL `identify_driver_mutations` | ONCO-DRIVER-001 | 2 overloads folded: options by name |
| 157 | OncologyAnalyzer.DriversArtifactsAnnotation:482 | `double CalculateGivScore(int r1Count, int r2Count)` | TOOL `giv_score` | ONCO-ARTIFACT-001 |  |
| 158 | OncologyAnalyzer.DriversArtifactsAnnotation:521 | `double CalculateStrandBias(int refForward, int refReverse, int altForward, int altReverse)` | TOOL `strand_bias` | ONCO-ARTIFACT-001 |  |
| 159 | OncologyAnalyzer.DriversArtifactsAnnotation:555 | `double CalculateStrandOddsRatio(int refForward, int refReverse, int altForward, int altReverse)` | TOOL `strand_odds_ratio` | ONCO-ARTIFACT-001 |  |
| 160 | OncologyAnalyzer.DriversArtifactsAnnotation:588 | `ArtifactCall ClassifyArtifact(ArtifactObservation observation)` | TOOL `classify_artifact` | ONCO-ARTIFACT-001 |  |
| 161 | OncologyAnalyzer.DriversArtifactsAnnotation:618 | `IReadOnlyList<ArtifactCall> DetectOxoGArtifacts(IEnumerable<ArtifactObservation> variants)` | TOOL `detect_oxog_artifacts` | ONCO-ARTIFACT-001 |  |
| 162 | OncologyAnalyzer.DriversArtifactsAnnotation:644 | `IReadOnlyList<ArtifactObservation> FilterArtifacts(IEnumerable<ArtifactObservation> variants)` | TOOL `filter_artifacts` | ONCO-ARTIFACT-001 |  |
| 163 | OncologyAnalyzer.DriversArtifactsAnnotation:723 | `IReadOnlyList<GivEstimate> EstimateDamage( IEnumerable<string> read1Mpileup, IEnumerable<string> read2Mpile...` | TOOL `estimate_oxidative_damage` | ONCO-ARTIFACT-001 |  |
| 164 | OncologyAnalyzer.DriversArtifactsAnnotation:960 | `IReadOnlyDictionary<string, ReadOrientationPrior> LearnReadOrientationModel( IEnumerable<ReadOrientationSit...` | TOOL `learn_read_orientation_model` | ONCO-ARTIFACT-001 |  |
| 165 | OncologyAnalyzer.DriversArtifactsAnnotation:1067 | `double CalculateReadOrientationArtifactProbability(ReadOrientationPrior prior, ReadOrientationSite site)` | TOOL `read_orientation_artifact_probability` | ONCO-ARTIFACT-001 |  |
| 166 | OncologyAnalyzer.DriversArtifactsAnnotation:1419 | `VariantTier ClassifyVariantTier(CancerVariantAnnotationInput variant)` | TOOL `classify_variant_tier` | ONCO-ANNOT-001 |  |
| 167 | OncologyAnalyzer.DriversArtifactsAnnotation:1468 | `IReadOnlyList<CancerVariantAnnotation> AnnotateCancerVariants( IEnumerable<CancerVariantAnnotationInput> va...` | TOOL `annotate_cancer_variants` | ONCO-ANNOT-001 |  |
| 168 | OncologyAnalyzer.DriversArtifactsAnnotation:1499 | `string? GetCOSMICAnnotation( CancerVariantAnnotationInput variant, IReadOnlyDictionary<(string Gene, string...` | TOOL `get_cosmic_annotation` | ONCO-ANNOT-001 |  |
| 169 | OncologyAnalyzer.Fusions:114 | `int ComputeTotalSupport(FusionCandidate candidate)` | TOOL `fusion_total_support` | ONCO-FUSION-001 |  |
| 170 | OncologyAnalyzer.Fusions:131 | `bool IsInFrame(int fivePrimeCodingBases, int threePrimeStartPhase)` | TOOL `fusion_is_in_frame` | ONCO-FUSION-001 |  |
| 171 | OncologyAnalyzer.Fusions:170 | `IReadOnlyList<FusionCall> DetectFusions( IEnumerable<FusionCandidate> candidates, FusionDetectionThresholds...` | TOOL `detect_fusions` | ONCO-FUSION-001 |  |
| 172 | OncologyAnalyzer.Fusions:271 | `string GetFusionAnnotation(string gene5p, string gene3p)` | TOOL `fusion_annotation` | ONCO-FUSION-002 |  |
| 173 | OncologyAnalyzer.Fusions:308 | `KnownFusionMatch MatchKnownFusions( FusionCall fusion, IReadOnlyDictionary<string, string> knownFusions)` | TOOL `match_known_fusions` | ONCO-FUSION-002 |  |
| 174 | OncologyAnalyzer.Fusions:454 | `BreakpointAnalysis AnalyzeBreakpoint(FusionBreakpoint fusion)` | TOOL `analyze_fusion_breakpoint` | ONCO-FUSION-003 |  |
| 175 | OncologyAnalyzer.Fusions:503 | `FusionProteinPrediction PredictFusionProtein( FusionBreakpoint fusion, (string FivePrimeCds, string ThreePr...` | TOOL `predict_fusion_protein` | ONCO-FUSION-003 |  |
| 176 | OncologyAnalyzer.HrdLoh:59 | `int CalculateHRDScore(int loh, int tai, int lst)` | TOOL `hrd_score` | ONCO-HRD-001 |  |
| 177 | OncologyAnalyzer.HrdLoh:101 | `HrdStatus ClassifyHRDStatus(int score)` | TOOL `classify_hrd_status` | ONCO-HRD-001 |  |
| 178 | OncologyAnalyzer.HrdLoh:121 | `HrdResult DetectHRD(HrdComponents components)` | TOOL `detect_hrd_from_components` | ONCO-HRD-001 | overload dispatched to its own tool |
| 179 | OncologyAnalyzer.HrdLoh:149 | `HrdResult DetectHRD(IEnumerable<AlleleSpecificSegment> segments, int tai, int lst)` | TOOL `detect_hrd` | ONCO-HRD-001 | overload dispatched to its own tool |
| 180 | OncologyAnalyzer.HrdLoh:233 | `LohResult DetectLOH(IEnumerable<AlleleSpecificSegment> segments)` | TOOL `detect_loh` | ONCO-LOH-001 |  |
| 181 | OncologyAnalyzer.HrdLoh:271 | `int CalculateHrdLohScore(IEnumerable<AlleleSpecificSegment> segments)` | TOOL `hrd_loh_score` | ONCO-HRD-001 |  |
| 182 | OncologyAnalyzer.HrdLoh:287 | `double CalculateLOHFraction(IEnumerable<AlleleSpecificSegment> segments, string chromosome)` | TOOL `loh_fraction` | ONCO-LOH-001 |  |
| 183 | OncologyAnalyzer.HrdLoh:575 | `int CalculateHrdTaiScore( IEnumerable<AlleleSpecificSegment> segments, ReferenceGenome genome = ReferenceGe...` | TOOL `hrd_tai_score` | ONCO-HRD-001 |  |
| 184 | OncologyAnalyzer.HrdLoh:652 | `int CalculateHrdLstScore( IEnumerable<AlleleSpecificSegment> segments, ReferenceGenome genome = ReferenceGe...` | TOOL `hrd_lst_score` | ONCO-HRD-001 |  |
| 185 | OncologyAnalyzer.HrdLoh:852 | `HrdResult DetectHRD( IEnumerable<AlleleSpecificSegment> segments, ReferenceGenome genome = ReferenceGenome....` | TOOL `detect_hrd` | ONCO-HRD-001 | overload dispatched to its own tool |
| 186 | OncologyAnalyzer.Neoantigen:97 | `IReadOnlyList<NeoantigenPeptide> GenerateNeoantigenPeptides( string wildTypeProtein, char mutantResidue, in...` | TOOL `generate_neoantigen_peptides` | ONCO-NEO-001 |  |
| 187 | OncologyAnalyzer.Neoantigen:293 | `BindingStrength ClassifyBindingAffinity(double ic50Nm)` | TOOL `classify_binding_affinity` | ONCO-MHC-001 |  |
| 188 | OncologyAnalyzer.Neoantigen:324 | `BindingStrength ClassifyBindingRank(double percentRank, MhcClass mhcClass)` | TOOL `classify_binding_rank` | ONCO-MHC-001 |  |
| 189 | OncologyAnalyzer.Neoantigen:357 | `bool IsValidPeptideLength(int length, MhcClass mhcClass)` | TOOL `is_valid_peptide_length` | ONCO-MHC-001 |  |
| 190 | OncologyAnalyzer.Neoantigen:376 | `BindingStrength ClassifyMhcBinding(int peptideLength, double ic50Nm, MhcClass mhcClass)` | TOOL `classify_mhc_binding` | ONCO-MHC-001 |  |
| 191 | OncologyAnalyzer.Neoantigen:480 | `PmhcScoringMatrix LoadScoringMatrix(IEnumerable<string> lines)` | NOT-A-TOOL | ONCO-MHC-001 | loader of the caller matrix; the matrix lines are an input parameter of the three SMM/BIMAS tools |
| 192 | OncologyAnalyzer.Neoantigen:568 | `double PredictBindingHalfLifeBimas(string peptide, PmhcScoringMatrix matrix)` | TOOL `predict_binding_half_life_bimas` | ONCO-MHC-001 | GUARDED ONCO-MHC-001 |
| 193 | OncologyAnalyzer.Neoantigen:601 | `double PredictIc50Smm(string peptide, PmhcScoringMatrix matrix)` | TOOL `predict_ic50_smm` | ONCO-MHC-001 | GUARDED ONCO-MHC-001 |
| 194 | OncologyAnalyzer.Neoantigen:632 | `(double Ic50Nm, BindingStrength Strength) PredictAndClassifySmm( string peptide, PmhcScoringMatrix matrix)` | TOOL `predict_and_classify_smm` | ONCO-MHC-001 | GUARDED ONCO-MHC-001 |
| 195 | OncologyAnalyzer.PhylogenyHeterogeneity:150 | `ClonalPhylogeny ReconstructPhylogeny( IReadOnlyList<CcfCluster> clusters, double tolerance = DefaultPhyloge...` | TOOL `reconstruct_phylogeny` | ONCO-PHYLO-001 |  |
| 196 | OncologyAnalyzer.PhylogenyHeterogeneity:169 | `bool TryReconstructPhylogeny( IReadOnlyList<CcfCluster> clusters, out ClonalPhylogeny phylogeny, double tol...` | NOT-A-TOOL | ONCO-PHYLO-001 | Try-variant of reconstruct_phylogeny |
| 197 | OncologyAnalyzer.PhylogenyHeterogeneity:351 | `CcfClusterSummary FromMembers(int id, IReadOnlyList<IReadOnlyList<double>> memberCcfs)` | TOOL `summarize_ccf_cluster` | ONCO-PHYLO-001 |  |
| 198 | OncologyAnalyzer.PhylogenyHeterogeneity:429 | `ClonalPhylogeny ReconstructPhylogenyFromClusterSummaries( IReadOnlyList<CcfClusterSummary> clusters, double...` | TOOL `reconstruct_phylogeny_from_cluster_summaries` | ONCO-PHYLO-001 |  |
| 199 | OncologyAnalyzer.PhylogenyHeterogeneity:449 | `bool TryReconstructPhylogenyFromClusterSummaries( IReadOnlyList<CcfClusterSummary> clusters, out ClonalPhyl...` | NOT-A-TOOL | ONCO-PHYLO-001 | Try-variant of reconstruct_phylogeny_from_cluster_summaries |
| 200 | OncologyAnalyzer.PhylogenyHeterogeneity:531 | `IReadOnlyList<int> IdentifyTrunkMutations(ClonalPhylogeny phylogeny)` | TOOL `identify_trunk_mutations` | ONCO-PHYLO-001 |  |
| 201 | OncologyAnalyzer.PhylogenyHeterogeneity:580 | `IReadOnlyList<int> IdentifyBranchMutations(ClonalPhylogeny phylogeny)` | TOOL `identify_branch_mutations` | ONCO-PHYLO-001 |  |
| 202 | OncologyAnalyzer.PhylogenyHeterogeneity:1295 | `int JavaStringHash(string s)` | NOT-A-TOOL | ONCO-PHYLO-001 | internal helper made public (Java String.hashCode parity for deterministic key order) |
| 203 | OncologyAnalyzer.PhylogenyHeterogeneity:1310 | `IReadOnlyList<string> KeyOrder(IEnumerable<string> keysInInsertionOrder)` | NOT-A-TOOL | ONCO-PHYLO-001 | internal helper made public (Java HashMap iteration-order parity) |
| 204 | OncologyAnalyzer.PhylogenyHeterogeneity:1979 | `double CalculateITH(IReadOnlyList<double> ccfDistribution)` | TOOL `calculate_ith` | ONCO-HETERO-001 | overload dispatched to its own tool |
| 205 | OncologyAnalyzer.PhylogenyHeterogeneity:2053 | `double? CalculateITH( IReadOnlyList<double> variantAlleleFractions, double vafCutOff, int minMutations = Ma...` | TOOL `calculate_ith_maftools` | ONCO-HETERO-001 | overload dispatched to its own tool |
| 206 | OncologyAnalyzer.PhylogenyHeterogeneity:2102 | `double CalculateCloneShannonDiversity(IReadOnlyList<double> cloneFractions)` | TOOL `clone_shannon_diversity` | ONCO-HETERO-001 |  |
| 207 | OncologyAnalyzer.PhylogenyHeterogeneity:2135 | `int InferSubclones(CcfClustering ccfClusters)` | TOOL `infer_subclones` | ONCO-HETERO-001 |  |
| 208 | OncologyAnalyzer.PhylogenyHeterogeneity:2177 | `HeterogeneityResult AnalyzeHeterogeneity( IReadOnlyList<double> variantAlleleFractions, IReadOnlyList<doubl...` | TOOL `analyze_heterogeneity` | ONCO-HETERO-001 |  |
| 209 | OncologyAnalyzer.Signatures:49 | `string ClassifySbsContext(char fivePrime, char referenceBase, char alternateBase, char threePrime)` | TOOL `classify_sbs_context` | ONCO-SIG-001 |  |
| 210 | OncologyAnalyzer.Signatures:96 | `IReadOnlyList<string> EnumerateSbs96Channels()` | TOOL `list_sbs96_channels` | ONCO-SIG-001 | static reference list, 96 strings |
| 211 | OncologyAnalyzer.Signatures:131 | `IReadOnlyDictionary<string, int> Build96ContextCatalog( IEnumerable<(char FivePrime, char Reference, char A...` | TOOL `build_sbs96_catalog` | ONCO-SIG-001 |  |
| 212 | OncologyAnalyzer.Signatures:209 | `double CosineSimilarity(IReadOnlyList<double> a, IReadOnlyList<double> b)` | TOOL `signature_cosine_similarity` | ONCO-SIG-002 |  |
| 213 | OncologyAnalyzer.Signatures:257 | `IReadOnlyList<double> ReconstructCatalog( IReadOnlyList<IReadOnlyList<double>> signatures, IReadOnlyList<do...` | TOOL `reconstruct_signature_catalog` | ONCO-SIG-002 |  |
| 214 | OncologyAnalyzer.Signatures:307 | `SignatureFitResult FitSignatures( IReadOnlyList<double> catalog, IReadOnlyList<IReadOnlyList<double>> signa...` | TOOL `fit_signatures` | ONCO-SIG-002 |  |
| 215 | OncologyAnalyzer.Signatures:943 | `SignatureExtractionResult ExtractSignatures( IReadOnlyList<IReadOnlyList<double>> countMatrix, int rank, in...` | TOOL `extract_signatures` | ONCO-SIG-001 | 2 overloads: objective optional (string) |
| 216 | OncologyAnalyzer.Signatures:997 | `SignatureExtractionResult ExtractSignatures( IReadOnlyList<IReadOnlyList<double>> countMatrix, int rank, Nm...` | TOOL `extract_signatures` | ONCO-SIG-001 | 2 overloads: objective optional (string) |
| 217 | OncologyAnalyzer.Signatures:1571 | `RankSelectionResult SelectRank( IReadOnlyList<IReadOnlyList<double>> countMatrix, int minRank, int maxRank,...` | TOOL `select_signature_rank` | ONCO-SIG-001 |  |
| 218 | OncologyAnalyzer.Signatures:2118 | `IReadOnlyList<SignatureMatch> MatchToReferenceSignatures( IReadOnlyList<IReadOnlyList<double>> extractedSig...` | TOOL `match_to_reference_signatures` | ONCO-SIG-001 |  |
| 219 | OncologyAnalyzer.Signatures:2284 | `IReadOnlyList<ExposureConfidenceInterval> BootstrapExposures( IReadOnlyList<int> catalog, IReadOnlyList<IRe...` | TOOL `bootstrap_signature_exposures` | ONCO-SIG-003 |  |
| 220 | OncologyAnalyzer.Signatures:2632 | `MutationalProcess GetMutationalProcess(string signatureLabel)` | TOOL `get_mutational_process` | ONCO-SIG-004 |  |
| 221 | OncologyAnalyzer.Signatures:2700 | `MutationalProcessClassification ClassifyMutationalProcess( IReadOnlyList<(string Signature, double Exposure...` | TOOL `classify_mutational_process` | ONCO-SIG-004 |  |
| 222 | OncologyAnalyzer.Signatures:2815 | `double CalculateExpressionZScore(double value, IReadOnlyList<double> referenceCohort)` | TOOL `expression_z_score` | ONCO-EXPR-001 |  |
| 223 | OncologyAnalyzer.Signatures:2899 | `IReadOnlyList<ExpressionOutlier> IdentifyOutlierGenes( IReadOnlyDictionary<string, double> sampleExpression...` | TOOL `identify_expression_outliers` | ONCO-EXPR-001 |  |
| 224 | OncologyAnalyzer.Signatures:2955 | `double CalculateSignatureScore(IReadOnlyList<double> memberZScores)` | TOOL `expression_signature_score` | ONCO-EXPR-001 |  |
| 225 | OncologyAnalyzer.SomaticCalling:27 | `IReadOnlyList<SomaticCall> CallSomaticMutations( IEnumerable<VariantObservation> variants, double tumorVafT...` | TOOL `call_somatic_mutations` | ONCO-SOMATIC-001 |  |
| 226 | OncologyAnalyzer.SomaticCalling:48 | `SomaticCall Classify( VariantObservation variant, double tumorVafThreshold = DefaultTumorVafThreshold, doub...` | NOT-A-TOOL | ONCO-SOMATIC-001 | single-variant form of call_somatic_mutations (overload folded; pass a one-element list) |
| 227 | OncologyAnalyzer.SomaticCalling:99 | `IReadOnlyList<SomaticCall> FilterGermlineVariants( IEnumerable<VariantObservation> variants, double tumorVa...` | TOOL `filter_germline_variants` | ONCO-SOMATIC-001 |  |
| 228 | OncologyAnalyzer.SomaticCalling:125 | `double CalculateSomaticScore(VariantObservation variant)` | TOOL `somatic_score` | ONCO-SOMATIC-001 |  |
| 229 | OncologyAnalyzer.SomaticCalling:245 | `IReadOnlyList<Mutect2SomaticCall> CallSomaticMutationsMutect2( IEnumerable<VariantObservation> variants, in...` | TOOL `call_somatic_mutations_mutect2` | ONCO-SOMATIC-001 |  |
| 230 | OncologyAnalyzer.SomaticCalling:301 | `double CalculateMutect2TumorLog10Odds(int refReads, int altReads, int baseQuality)` | TOOL `mutect2_tumor_log10_odds` | ONCO-SOMATIC-001 |  |
| 231 | OncologyAnalyzer.SomaticCalling:331 | `double CalculateMutect2NormalLog10Odds(int refReads, int altReads, int baseQuality)` | TOOL `mutect2_normal_log10_odds` | ONCO-SOMATIC-001 |  |
| 232 | OncologyAnalyzer.SomaticCalling:487 | `double CalculateVAF(int altReads, int totalReads)` | TOOL `variant_allele_fraction` | ONCO-VAF-001 |  |
| 233 | OncologyAnalyzer.SomaticCalling:512 | `VafConfidenceInterval CalculateVAFConfidenceInterval( int altReads, int totalReads, double confidence = Def...` | TOOL `vaf_confidence_interval` | ONCO-VAF-001 |  |
| 234 | OncologyAnalyzer.SomaticCalling:559 | `double AdjustVAFForPurity(double vaf, double purity, double ploidy)` | TOOL `adjust_vaf_for_purity` | ONCO-VAF-001 | 2 overloads: optional normalCopyNumber |
| 235 | OncologyAnalyzer.SomaticCalling:579 | `double AdjustVAFForPurity(double vaf, double purity, double ploidy, double normalCopyNumber)` | TOOL `adjust_vaf_for_purity` | ONCO-VAF-001 | 2 overloads: optional normalCopyNumber |
| 236 | OncologyAnalyzer.SomaticCalling:629 | `double EstimatePurityFromVAF(IEnumerable<VariantObservation> variants)` | TOOL `estimate_purity_from_vaf_list` | ONCO-PURITY-001 |  |
| 237 | OncologyAnalyzer.SomaticCalling:664 | `double EstimatePurityFromVaf(double vaf)` | TOOL `estimate_purity_from_vaf` | ONCO-PURITY-001 | scalar clonal-heterozygous form |
| 238 | OncologyAnalyzer.SomaticCalling:703 | `double EstimatePurity(IEnumerable<PurityVariant> variants)` | TOOL `estimate_purity` | ONCO-PURITY-001 |  |
| 239 | OncologyAnalyzer.TmbMsi:47 | `double CalculateTMB(int mutationCount, double targetRegionMb)` | TOOL `calculate_tmb` | ONCO-TMB-001 | overload dispatched to its own tool |
| 240 | OncologyAnalyzer.TmbMsi:81 | `double CalculateTMB(IEnumerable<SomaticCall> calls, double targetRegionMb)` | TOOL `calculate_tmb_from_somatic_calls` | ONCO-TMB-001 | overload dispatched to its own tool |
| 241 | OncologyAnalyzer.TmbMsi:98 | `TmbStatus ClassifyTMB(double tmb)` | TOOL `classify_tmb` | ONCO-TMB-001 |  |
| 242 | OncologyAnalyzer.TmbMsi:155 | `TmbTier ClassifyTmbTier(double tmb)` | TOOL `classify_tmb_tier` | ONCO-TMB-001 |  |
| 243 | OncologyAnalyzer.TmbMsi:211 | `TmbCountingRules FoundationOneCdx` | NOT-A-TOOL | ONCO-TMB-001 | static TmbCountingRules preset; selected by name in calculate_tmb_from_variants |
| 244 | OncologyAnalyzer.TmbMsi:217 | `TmbCountingRules Chalmers2017` | NOT-A-TOOL | ONCO-TMB-001 | static TmbCountingRules preset; selected by name in calculate_tmb_from_variants |
| 245 | OncologyAnalyzer.TmbMsi:224 | `TmbCountingRules NonSynonymousExome` | NOT-A-TOOL | ONCO-TMB-001 | static TmbCountingRules preset; selected by name in calculate_tmb_from_variants |
| 246 | OncologyAnalyzer.TmbMsi:243 | `double CalculateTMB( IEnumerable<TmbVariant> variants, double targetRegionMb, TmbCountingRules rules)` | TOOL `calculate_tmb_from_variants` | ONCO-TMB-001 | overload dispatched to its own tool |
| 247 | OncologyAnalyzer.TmbMsi:353 | `double CalculateMSIScore(int unstableLoci, int totalLoci)` | TOOL `msi_score` | ONCO-MSI-001 |  |
| 248 | OncologyAnalyzer.TmbMsi:383 | `MsiStatus ClassifyMSIStatus(double score)` | TOOL `classify_msi_status` | ONCO-MSI-001 |  |
| 249 | OncologyAnalyzer.TmbMsi:407 | `MsiStatus ClassifyBethesdaPanel(int unstableMarkers, int totalMarkers)` | TOOL `classify_bethesda_panel` | ONCO-MSI-001 |  |
| 250 | OncologyAnalyzer.TmbMsi:444 | `MsiResult DetectMSI(IEnumerable<bool> locusUnstableFlags)` | TOOL `detect_msi` | ONCO-MSI-001 |  |
### Constants and static data fields (NOT-A-TOOL)

| Kind | Count | Where | Reason |
|---|---:|---|---|
| `public const` | 112 | ImmuneAnalyzer 6, MhcflurryAffinityPredictor 10, ClinicalMisc 9, Clonality 8, CopyNumberPloidy 12, CtdnaMrdChip 12, DriversArtifactsAnnotation 6, Fusions 4, HrdLoh 2, Neoantigen 11, PhylogenyHeterogeneity 7, Signatures 11, SomaticCalling 2, TmbMsi 7, OncologyAnalyzer.cs 5 | published thresholds / defaults (`DefaultTumorVafThreshold`, `MhcClassIMinPeptideLength`, ...). They surface as the **documented default of the matching tool parameter** (stated in the parameter description with its source), not as tools |
| `public static readonly` / static properties holding data | 12 | `CibersortNuValues`, `DefaultImmuneSignatureGenes`, `DefaultStromalSignatureGenes`, `DefaultSignatureMatrix` (ImmuneAnalyzer); `DefaultChipGenes` (Clonality); `DefaultCopyNumberThresholds`, `DefaultOncogeneLoci`, `DefaultTumorSuppressorLoci` (CopyNumberPloidy); `RazaviChipGenes`, `WhoChipGenes` (CtdnaMrdChip); plus the `...Options.Default` / preset properties listed in the table | static reference data; applied as defaults by the tools. A "list the built-in gene panels" tool is deliberately not proposed (ASM-6) |

### Tool count by area (187)

| Area | Tools |
|---|---:|
| Somatic calling, VAF, purity (SOMATIC, VAF) | 9 |
| Purity, ploidy, WGD, ASCAT/Battenberg (PURITY, PLOIDY, ASCAT) | 28 |
| TMB and MSI | 9 |
| HRD and LOH | 9 |
| Mutational signatures (SIG) | 12 |
| Expression outliers (EXPR) | 3 |
| Fusions (FUSION) | 7 |
| Copy-number calls, focal amplification, deletions (CNA) | 16 |
| Clonality, CCF, phylogeny, heterogeneity | 14 |
| CHIP, ctDNA, MRD, INVAR | 29 |
| Drivers, artifacts, annotation | 16 |
| Actionability, HLA, complex rearrangements | 20 |
| Neoantigen, MHC, MHCflurry | 10 |
| Immune | 5 |

(grouped by the unit of the backing Evidence file; the authoritative list is the generated table above and `ExpectedToolNames` of `ToolRegistrationContractTests`).

### Input / output record shapes (proposal, uniform rule)

1. **Input record = library record, camelCase, field by field** (e.g. `VariantObservation{tumorAltReads, tumorTotalReads, normalAltReads, normalTotalReads, ...}`, `AlleleSpecificSegment`, `CopyNumberArmSegment{arm,start,end,armLength,log2Ratio}`, `TumorMarker`, `GeneMutation{gene,proteinPosition,consequence}`); the exact field list is copied from the library record at U5 and pinned by the Schema test.
2. **Scalars stay scalars** (`hrd_score(loh,tai,lst)`, `msi_score(unstableLoci,totalLoci)`, `calculate_tmb(mutationCount,targetRegionMb)`, `expression_z_score(value,referenceCohort[])`).
3. **Enumerations are strings** and validated: `consequence` (`MutationConsequence`), `genome` (`ReferenceGenome`: `GRCh37|GRCh38|...` as named in the enum), `mhcClass` (`MhcClass`), `objective` (`NmfObjective`), `sexModel` (`female|male|male_x_nonpar_hg19|male_x_nonpar_hg38|male_x_nonpar_chm13`), `countingRules` (`foundation_one_cdx|chalmers_2017|non_synonymous_exome`), `cfDnaOriginModel` (`breast_prostate|lung`), `driverRuleOptions` (`default|vogelstein_count_thresholds`), `level` (`OncoKbLevel` names).
4. **Result record = library result record**, same field names, enums rendered as strings, `IReadOnlyList` -> array, tuples -> named objects, `NaN/Inf` -> `null`.
5. **Optional library parameters stay optional** with the library default stated in the description and in `.mcp.json`.
6. Phylogeny / deconvolution objects that the library passes between calls (`ClonalPhylogeny`, `FragmentSizeProfile`, `CcfClusterSummary`, `PurityPloidyFit`, `AspcfSegmentation`) are **JSON in, JSON out**: the model feeds a previous result back unchanged (stateless server; no hidden session state).

### Naming fixed at U4 (the tests pin it; U5 must implement it)

The tests written at U4 call a shape that U5 has to provide, so the shape is recorded here rather than left to U5:

1. **Tool class** `Seqeron.Mcp.Oncology.Tools.OncologyTools` (`[McpServerToolType]`), one `public static` method per tool, **method name = PascalCase of the tool name** (`calculate_tmb` -> `CalculateTmb`, `to_fda_evidence_level` -> `ToFdaEvidenceLevel`). Models live in the same `Seqeron.Mcp.Oncology.Tools` namespace (Population convention: `Models/Results.cs` uses the `.Tools` namespace).
2. **Input records mirror the library record field by field with an `Item` suffix**: `VariantObservationItem`, `SomaticCallItem`, `TmbVariantItem`, `AlleleSpecificSegmentItem`, `AlleleSpecificLocusItem`, `AlleleSpecificSegmentSummaryItem`, `CopyNumberArmSegmentItem`, `HrdComponentsItem`, `ClonalityVariantItem`, `CcfClusterItem`, `ChipVariantItem`, `TumorMarkerItem`, `FusionCandidateItem`, `FusionCallItem`, `FusionBreakpointItem`, `GeneMutationItem`, `HotspotItem`, `ArtifactObservationItem`, `SignatureExposureItem`, `ComplexRearrangementInputItem`, `CancerVariantAnnotationInputItem`, `VariantActionabilityInputItem`, `CuratedImplicationItem`, `CuratedPrognosticImplicationItem`, `AnnotatedSampleVariantItem`. The suffix keeps the MCP DTO distinct from the library record in a file that uses both.
3. **Result record = `<MethodName>Result`** with the library's property names; a tool whose library member returns a scalar gets a single domain-named property (`TmbPerMb`, `Score`, `Status`, `Tier`, `Level`, `Purity`, `Ploidy`, `Length`, `Lengths`, `VariantAlleleFraction`, `SomaticScore`, `AbsoluteCopyNumber`, `IntegerCopyNumber`, `IsFocalAmplification`, `IsHomozygousDeletion`, `LohFraction`, `Channel`, `Channels`, `CosineSimilarity`, `ZScore`, `Pseudosequence`, `BindingStrength`, `Comparison`, `IsHotspot`, `IsDetected`, `DetectionProbability`, `GenomeEquivalents`, `Multiplicity`, `OscillationCount`, `DriverScore`, `CosmicId`, `Designation`, `Process`, `MathScore`, `ShannonDiversity`, `TotalSupport`, `IsInFrame`, `Indices`, `ClusterIds`). Three TMB tools share the result record `TmbResult` (Population precedent: a shared `MinorAlleleFrequencyResult`).
4. **Undefined statistics are nullable properties** (`double?`), so `null` reaches the model as a JSON null (INV-7): `VariantAlleleFraction`, `ZScore`, `CosineSimilarity`, `MathScore`, `CosmicId`, `Annotation`.
5. **Per-tool Schema coverage for all 187 tools is data-driven** (`Contracts/ToolSurfaceContractTests.cs`, one NUnit case per tool for each assertion family) rather than 187 hand-written Schema fixtures; the per-tool `<Tool>Tests.cs` files carry the Schema **and** the delegation assertions for the tools whose value is sourced.
6. **Changed TestSpec row assignment (U4):** section 4.4 row D071 (`detect_hrd`) quoted the HRD *components* expectation (20, 15, 12 -> 47), but `detect_hrd` is the **segments** overload; the components overload is `detect_hrd_from_components` (D072). D071 now asserts ONCO-HRD-001 M11 two-path consistency on the ONCO-LOH-001 seven-segment dataset (LOH 1, score 8, `HrdNegative`) and the 47 / `HrdHigh` case moved to D072. The same applies to D073 (`detect_loh`), which quoted the HRD two-path expectation and now asserts ONCO-LOH-001 M1/C2 (score 1, one chr1 0-20 Mb region).

---

## Documented Corner Cases and Failure Modes

### From the MCP protocol / SDK (S1-S3)

1. **Generic error text:** a non-`McpException` exception reaches the model only as "An error occurred invoking '<tool>'." (S3.1) - validation messages must be thrown as `McpException` (the filter does it for `ArgumentException`/`FormatException`).
2. **Limitation exception is an `InvalidOperationException`:** without a dedicated filter it is masked (S3.4) - the limitation error would be invisible. Test L-2 below pins the structured result.
3. **JSON has no NaN/Infinity:** undefined statistics are `null` (neighbour convention, `StdioServerContractTests.UndefinedStatistics_AreExplicitNulls`).
4. **`structuredContent` must conform to `outputSchema`** (S1 point 4): the stdio contract base runs every documented example against the real server.
5. **Required seed:** a tool whose library default is the wall clock would make two identical calls differ (D-5).

### From the library (read in S6/S7)

1. `SeqeronLimitationException` is thrown in `Strict` only for the guarded branches; `Moderate` (library default) lets them return a value (S6.1).
2. `DetectWholeGenomeDoublingFromSuppliedLength` throws for an input without autosomal segments (facets-suite divides 0 by 0, `NA`).
3. HRD cutoff inequality (>42 vs >=42) is unresolved between sources (S7 table) - MCP boundary tests avoid exactly 42 (OQ-3).

---

## Test Datasets

Datasets are those of the wrapped units; the MCP tests copy a small subset. Values re-derived or re-checked in this unit:

### Dataset D1: TMB (ONCO-TMB-001-Evidence.md; Chalmers 2017, FDA TMB-H >=10)

| Input | Expected | Source |
|---|---|---|
| 11 mutations / 1.1 Mb | 10.0 | Chalmers 2017 (1.1 Mb panel); TMB = mutations / Mb |
| 300 / 30 Mb | 10.0 | same formula, exome denominator |
| 150 / 10 Mb | 15.0 | same |
| classify 9.9 / 10.0 / 15.0 / 0 | Low / High / High / Low | FDA TMB-H "≥10 mutations/megabase" (S7, snippet) |

### Dataset D2: MSI (ONCO-MSI-001-Evidence.md; MSIsensor2 README opened in S7)

5/25 -> 0.20 (high, cut-off >=20%); 4/25 -> 0.16 (not high); 0/25 -> 0; Bethesda panel 0/5 MSS, 1/5 MSI-L, 2/5, 3/5, 5/5 MSI-H (Boland 1998).

### Dataset D3: copy number (ONCO-CNA-001-Evidence.md; CNVkit `call.py` opened in S7)

log2 -2.0 -> CN 0; -1.0 -> 1; 0.0 -> 2; log2(3/2)=0.5849625 -> 3; 1.0 -> 4; `n = ploidy * 2^log2` (ploidy 2, log2 1.0 -> 4.0).

### Dataset D4: CCF (ONCO-CCF-001-Evidence.md, hand derivation)

`CCF = f*(rho*N_T + 2(1-rho))/(rho*m)`: (0.40, 0.80, 2, 1) -> 0.40*(1.6+0.4)/0.80 = **1.0**; (0.20, 0.80, 2, 1) -> **0.5**; (0.50, 1.0, 4, 2) -> 0.50*4/2 = **1.0**; (0.25, 0.50, 2, 1) -> 0.25*2/0.5 = **1.0**.

### Dataset D5: VAF / purity / HRD / expression / signatures (unit TestSpecs M-rows)

VAF 25/100 -> 0.25; purity from VAF 0.30 -> 0.60 (rho = 2*VAF); HRD sum (20,15,12) -> 47, (5,4,3) -> 12; z-score cohort {2,2,4,6,6} (mu 4, sigma 2 sample SD n-1): x=10 -> 3.0, x=4 -> 0.0, x=-1 -> -2.5; cosine [1,1] vs [1,0] -> 0.70710678118654752; MATH {0.1..0.5} -> 100*1.4826*0.10/0.30 = 49.42; ploidy (CN 2/4/3 over 100/100/50 Mb) -> 750/250 = 3.0; ctDNA p = 1-e^-15 = 0.99999969409.
All of them are transcribed with their sources in the cited unit TestSpecs; the MCP test copies the *input and expected value*, the assertion message names the unit row.

### Dataset D6: limitation-error fixtures (derived from S6, not from running code)

| Case | Input | Mode | Expected |
|---|---|---|---|
| L-1 | `estimate_tumor_purity_from_estimate_score`, any finite score | Strict (server default) | `isError = true`, `error.code = "limitation"`, `limitationId = "ONCO-IMMUNE-001"`, `minimumMode = "Moderate"`, `effectiveMode = "Strict"`, `category = "DataBlocked"`, `reportPath = "docs/Validation/reports/ONCO-IMMUNE-001.md"` (all copied from `LimitationCatalog` text, S6) |
| L-2 | `predict_ic50_smm` with a caller matrix | Strict | same shape, `limitationId = "ONCO-MHC-001"`, `branch` starts "matrix (SMM / BIMAS)" |
| L-3 | all six guarded tools | Strict | no numeric field present in `structuredContent` |
| L-4 | `deconvolute_immune_cells` | Moderate (env override) | a result (fractions) - the guard allows it (`MinimumMode = Moderate`) |
| L-5 | `mhcflurry_predict_ic50` | Strict | not a limitation error; the description states "affinity only" |
| L-6 | `estimate_immune_infiltration` | Strict | **expected** per the roadmap sentence: no `tumorPurity` number (ESTIMATE transform) reaches the model - the library does not do this today (F-1, OQ-6); the test is written from the contract and is BLOCKED on the library fix |

---

## Assumptions

1. **ASSUMPTION ASM-1: server default policy is Strict.** The roadmap says a guarded unit must reach the model as a structured limitation error "never as a wrong number"; the library default (`Moderate`) allows both guarded groups. Making the MCP server `Strict` by default honours the roadmap sentence literally; the opt-in is an operator-side environment variable. Needs the owner's confirmation (OQ-1).
2. **ASSUMPTION ASM-2: limitation error is a `CallToolResult` with `isError: true` plus `structuredContent`, not an `McpException`.** S1/S2 say tool execution errors should be visible to the model and S3 shows an `McpException` carries only a text; a structured object (stable `code`, `limitationId`, `stop`) is the project's own design for the vaccine flow's stop rule, not a protocol requirement.
3. **ASSUMPTION ASM-3: `OpenWorld = false`.** The spec default is true; these tools touch no external entity. Neighbours do not set it; setting it is harmless and more accurate. The gold-standard contract base does not check it.
4. **ASSUMPTION ASM-4: overload dispatch by distinct input record** (D-2) is the right granularity for a model; the alternative (one tool with several optional blocks) was rejected as ambiguous.
5. **ASSUMPTION ASM-5: scope notices in descriptions** for ABIS-not-LM22 and MHCflurry affinity-only stand in for a runtime guard that the library does not have for these members.
6. **ASSUMPTION ASM-6: no tool lists the built-in gene panels / bulk allele table.** Judged to flood context; the panels are applied as documented defaults. Revisit with MCP-VACCINE-FLOW-001.
7. **ASSUMPTION ASM-7: required `seed`** for wall-clock-defaulted parameters (D-5).
8. **ASSUMPTION ASM-8: tool count 187 in one server is acceptable** (largest neighbour: Analysis 139). The roadmap fixes one server; a split is an owner decision (OQ-4).
9. **ASSUMPTION ASM-9: expected values for tools whose unit TestSpec MUST rows were not individually re-read here** are taken from those rows at U4 (the row id is already named in the TestSpec table); a value that cannot be traced to an Evidence dataset makes that tool's delegation test BLOCKED, not guessed.
   **CLOSED at U4 for the five tools whose TestSpec row cited no value** (`to_fda_evidence_level`, `default_propagation_level`, `assess_diagnostic_implications`, `assess_prognostic_implications`, `assess_sample_actionability`): the published reference implementations were opened at U4 (S8-S10 below) and the expected values are transcribed from them, with the citation in each test's comment and assertion message. No assumption is needed for these five, and no expected value anywhere in the test project is taken from the C# implementation's output.
   **CLOSED at U4 (B34) for the 86 tools of the TestSpec section 5.5 work queue and for the six guarded tools' Moderate-mode numeric rows** (D061-D063, D081, D161-D163, now in `GuardedModerateModeValuesTests.cs`). For each tool the backing unit's Evidence / TestSpec row was read, the citation it gives verified, and the value transcribed with that citation in the fixture header and in every assertion message; TestSpec section 5.5 is now a per-tool table of "status | source | expected value". **84 of the 86 are sourced; 2 are contract-only:**
   - `mhcflurry_predict_ic50` - the tool's `weightPackHandle` parameter is **required** and the handle lifecycle is WAITING ON MCP-WORKSPACE-001 (TestSpec case C-4), so no MCP call can reach the published MHCflurry IC50 (ONCO-MHC-001 Dataset "MHCflurry pan-allele affinity oracle", e.g. GILGFVFTL / HLA-A\*02:01 = 19.123150 nM single-network) at U4. The fixture pins the handle contract, the peptide/allele validation and the documented `ArgumentException` surface only; the numeric row re-opens when MCP-WORKSPACE-001 lands.
   - `segment_allele_specific_as_multipcf` - the joint multi-sample numeric oracle of ONCO-ASCAT-001 (`ascat.asmultipcf`) is generated from that unit's MINSTD probe cohort and is already pinned there (S-AMPCF rows); reproducing those numbers in the MCP fixture would mean re-deriving the cohort rather than citing a published value. The fixture pins the published `ascat.asmultipcf` contract instead: the segments tile all 120 probes, one shared germline vector is used for every sample, BAF is `NaN` exactly at the homozygous probes, a large penalty collapses each chromosome to a single segment (Nilsen 2012, BMC Genomics 13:591), and the C-AMPCF-1 argument rejections hold.

   The guarded tools' Moderate-mode values come from published worked examples of the *scoring rules*, which is what the library embeds (ONCO-MHC-001 assumption 1 and ONCO-IMMUNE-001 assumption 1: the trained HLA matrices and LM22 are caller-supplied and not redistributable): the BIMAS product rule (T-half = finalConstant x product of coefficients, unlisted residue = 1.00), the IEDB SMM rule `IC50 = 10^(offset + sum of contributions)` evaluated on the synthetic IEDB-format matrix of ONCO-MHC-001 (`(((7i + 3j) mod 11) - 5)/20`, offset 2.5 - verified in this session to reproduce all five oracle IC50s exactly), the ESTIMATE cosine of Yoshihara 2013 with the `tidyestimate` NA rule for a negative cosine (INV-7 -> JSON null), the CIBERSORT linear mixture `m = B*f` for the pure/50:50 datasets, and the scikit-learn 1.6.1 `NuSVR` reference of ONCO-IMMUNE-001 Dataset 5 (TypeA 0.508497 / TypeB 0.179491 / TypeC 0.312012, agreement < 2e-3). **No expected value anywhere in the test project is taken from the C# implementation's output, and no existing test was weakened.**

### Rule (c) hand computations used at U4 (B34)

Where a queue row needed arithmetic that the cited formula fully determines, the derivation is this (and only this):

1. **ASCAT forward model** (planted truth for `evaluate_purity_ploidy`, `fit_purity_ploidy*`, `evaluate_purity_ploidy_from_aspcf`): for a segment with allele copy numbers (nA, nB) at purity `rho` and tumour ploidy `psi`, `total = rho*(nA + nB) + 2*(1 - rho)`, `D = rho*psi + 2*(1 - rho)`, `r = log2(total / D)`, `b = (rho*nB + (1 - rho)) / total`. Source: VanLoo-lab/ascat `ASCAT/R/ascat.runAscat.R` (`nA`/`nB`) and Van Loo 2010, PNAS 107:16910. **Correction made at U4:** the pre-existing `FitPurityPloidyTests.cs` planted its logR with `log2(total / psi)`; the published denominator is the sample's *average total copy number* `D`, not `psi` alone. The forward model was corrected in place; no assertion was changed or relaxed.
2. **CNAqc peak equations** (`analyze_purity_peaks`, `analyze_complex_karyotype_peaks`, `analyze_subclonal_purity_peaks`, `estimate_purity`): `v_m = m*pi / (CN_n*(1 - pi) + pi*n)` and `delta_m = 2*m*eps / (2 + pi*(ploidy - 2))^2`, with the defaults `PurityError = 0.05`, `VafTolerance = 0.015`, `MinAbsoluteKaryotypeMutations = 100`. Source: CNAqc 1.1.5 `R/equations.R` (`expected_vaf_peak`, `delta_vaf_karyo`), Antonello 2024, Genome Biology 25:38.
3. **Korbel & Campbell criterion A** (`test_breakpoint_clustering`): the coefficient of variation of the inter-breakpoint distances; for the exponential null the published statistic is `sqrt(sum of squares) / mean`, giving `sqrt(186003)/250 = 1.7251226043386019` on the spec's row and `0` for perfectly regular spacing.
4. **ESTIMATE cosine** (`estimate_tumor_purity_from_estimate_score`): `cos(0.6049872018 + 0.0001467884 * score)` in IEEE double, and NA (-> JSON null) when the cosine is negative.
5. **BIMAS product** (`predict_binding_half_life_bimas`): `10.0 * 2.0 * 3.0 * 1.5 = 90.0` for `LMV`; `10.0 * 1.0^3 = 10.0` for `AAA`.
6. **Cluster-3 population standard deviation** (`reconstruct_phylogeny_from_cluster_summaries`): the population SD of {0.409, 0.515} is exactly `0.053`; the fixture asserts that, not a longer invented literal.

### Naming rule 7 extended at U4 (B34)

The "JSON in, JSON out" rule for objects that travel between calls (rule 7 under "Naming fixed at U4") also covers the Battenberg chain types, which one MCP tool hands straight to the next: `BattenbergSegmentCallItem`, `PhasedBafSegmentedSnpItem` and `SubclonalSegmentSnpBafsItem` (`segment_phased_baf` -> `build_battenberg_segments` -> `merge_battenberg_segments` -> `mask_high_copy_number_segments` -> `call_battenberg_subclones`).

### Open questions carried forward

Open questions: **OQ-6** F-1: `EstimateInfiltration` returns the ESTIMATE-transformed `TumorPurity` without `LimitationPolicy.Enforce("ONCO-IMMUNE-001")`; the MCP tool must not add logic, so the fix belongs in the library (request to the owner of ONCO-IMMUNE-001: enforce in `EstimateInfiltration`, or split the purity field out); until then `estimate_immune_infiltration` is listed as a leak in the limitation contract and its test L-6 is expected-red/BLOCKED by the library, not weakened; **OQ-5** `OncoTreeTumorType` has an internal constructor tied to its `OncoTree` and no OncoTree file is bundled, so the three actionability tools (`assess_tumor_type_actionability`, `assess_diagnostic_implications`, `assess_prognostic_implications`) take `oncoTreeJson` (inline, the nested or flat OncoTree document) **or** `oncoTreeHandle` plus a `tumorType` string (code / subtype / main type) resolved with `OncoTree.Parse` + `FindByName` (`FindMainType` when `mainTypeOnly = true`) - argument shaping only; the handle form is WAITING ON MCP-WORKSPACE-001, and an unknown name gives `null` tumour type exactly as the library parameter allows; s`, `assess_prognostic_implications`) take `oncoTreeJson` (inline, the nested or flat OncoTree document) **or** `oncoTreeHandle` plus a `tumorType` string (code / subtype / main type) resolved with `OncoTree.Parse` + `FindByName` (`FindMainType` when `mainTypeOnly = true`) - argument shaping only; the handle form is WAITING ON MCP-WORKSPACE-001, and an unknown name gives `null` tumour type exactly as the library parameter allows; 