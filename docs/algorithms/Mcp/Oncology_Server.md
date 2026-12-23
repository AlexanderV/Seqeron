# MCP Oncology Server (Tool Binding for Seqeron.Genomics.Oncology)

| Field | Value |
|-------|-------|
| Algorithm Group | Mcp |
| Test Unit ID | MCP-ONCO-001 |
| Related Projects | Seqeron.Mcp.Oncology (stdio MCP server over Seqeron.Genomics.Oncology) |
| Implementation Status | Simplified |
| Last Reviewed | 2026-12-23 |

Research-grade, alpha, not for clinical or diagnostic use.

## 1. Overview

`Seqeron.Mcp.Oncology` is a stdio Model Context Protocol server that exposes **187 tools** over the public surface of
`Seqeron.Genomics.Oncology`: somatic calling and VAF, purity/ploidy and ASCAT/Battenberg allele-specific copy number,
TMB, MSI, HRD/LOH, mutational signatures, expression outliers, fusions, copy-number calls and focal events, clonality
and tumor phylogeny, CHIP/ctDNA/MRD/INVAR, driver and artifact annotation, actionability/HLA/complex rearrangements,
neoantigen and MHC binding, and immune deconvolution.

This unit contains **no algorithm of its own**. Every tool is pure delegation: it shapes arguments (string to enum,
JSON record to library record, preset name to option object), validates input, calls exactly one library member, and
maps the result record back to JSON. The scientific content — every formula, constant and default — lives in the
backing units' own Evidence files and algorithm pages (ONCO-TMB-001, ONCO-MSI-001, ONCO-ASCAT-001, ONCO-HRD-001,
ONCO-LOH-001, ONCO-CCF-001, ONCO-CNA-001, ONCO-SIG-001, ONCO-MHC-001, ONCO-IMMUNE-001 and the rest). What this page
specifies is the **binding contract**: how a model may address those algorithms without being able to get a wrong
number out of them.

Status is *Simplified* rather than *Production* for two reasons: two tools are contract-only pending work outside this
unit (`segment_allele_specific_as_multipcf`, and the Battenberg masking path blocked by a library gap, see 5.2), and
the handle-based variants of the large-array tools (D-6) are specified but only partly built.

## 2. Scientific / Formal Basis

### 2.1 Protocol basis

The MCP specification (revision 2025-11-25, "Tools") distinguishes two error channels: a **protocol error** for an
unknown tool or a malformed request, and a **tool execution error** — `isError: true` with the failure described in
`content` — for anything that went wrong *inside* a tool, input validation included. A model can see and reason about
the second; it cannot see the first. Every oncology failure mode therefore has to arrive as a tool execution error.
The specification also requires that tool inputs be validated and that results carry structured content when a schema
is declared. (Evidence S1, S2.)

The `ModelContextProtocol` C# SDK v1.0.0 (pinned in `Directory.Packages.props`) turns an uncaught exception into the
generic text "An error occurred invoking '\<tool\>'." — the real message never reaches the model unless the exception is
an `McpException`. A call-tool filter is the only correct place to make that translation, so the tool methods stay
free of protocol concerns. (Evidence S3, S4.)

### 2.2 Determinism

A tool result must be a pure function of its arguments: the same call twice must give the same answer, or a model
cannot check its own work and a test cannot pin a value. Three library entry points default a seed to the wall clock
(ASCAT's own R code uses `as.integer(Sys.time())`, mirrored by `AscatMaleXGenotyping.DefaultSeed()` and the
`seed: null` of `SegmentAlleleSpecificAspcfSamples`). In those five tools the integer `seed` is therefore a
**required** parameter, not an optional one. Seeds whose library default is a constant stay optional. (Evidence D-5.)

### 2.3 Guarded computations

Two backing units are guarded by `LimitationPolicy`: ONCO-MHC-001 (matrix-based SMM/BIMAS pMHC binding, for which no
validated scoring matrix ships) and ONCO-IMMUNE-001 (the ESTIMATE purity transform and CIBERSORT-style
deconvolution, calibrated on Affymetrix data). Under a mode that forbids them, the library raises
`SeqeronLimitationException` rather than return a number. The server must not swallow that into a generic error, and
must not hand the model a plain number either: the limitation is the answer. (Evidence S6.)

## 3. Algorithm Specification

### 3.1 Tool surface

- Naming is lower `snake_case`. **One tool per distinct input contract**: an overload that only adds optional
  parameters folds into one tool; an overload taking a *different input record* becomes its own tool — hence
  `calculate_tmb` / `calculate_tmb_from_somatic_calls` / `calculate_tmb_from_variants`, `detect_hrd` /
  `detect_hrd_from_components`, `identify_amplified_oncogenes_by_arm` / `_by_region`, `calculate_ith` /
  `calculate_ith_maftools`. (Evidence D-2.)
- Every tool carries `[McpServerTool(Name, Title, ReadOnly = true)]` plus a `[Description]`, and every parameter
  carries its own `[Description]`. All 187 are read-only pure computations. (Evidence D-1, D-7.)
- Input records mirror the library record field by field in camelCase, with an `Item` suffix on the DTO
  (`VariantObservationItem`, `AlleleSpecificSegmentItem`, …) so that the MCP type and the library type can coexist in
  one file. Results are `<MethodName>Result` records carrying the library's own property names.
- Enumerations cross the boundary as **strings**, matched case-insensitively against the enum names; an unknown name
  raises an `ArgumentException` that lists the allowed names. Presets (TMB counting rules, sex model, cfDNA origin
  model, driver-rule options, OncoTree) are likewise chosen by name.
- Objects the library passes from one call to the next (`ClonalPhylogeny`, `PurityPloidyFit`, `AspcfSegmentation`,
  `FragmentSizeProfile`, `CcfClusterSummary`) are **JSON in, JSON out**: the model feeds a previous result back
  unchanged. The server keeps no session state.
- Undefined statistics are nullable properties, and every non-finite double is emitted as JSON `null` rather than as
  `NaN`/`Infinity`, which is not valid JSON. (Evidence rule 4, INV-7.)
- Large caller-supplied data (the MHCflurry weight pack, large locus/segment arrays, an OncoTree dump, a scoring
  matrix) is addressed by a **workspace handle** string rather than inlined. `mhcflurry_predict_ic50` requires
  `weightPackHandle`; it resolves through MCP-WORKSPACE-001 (`WorkspaceRoot.FromEnvironment()`, root from
  `SEQERON_WORKSPACE_ROOT`), so the weight pack is never committed and never travels through the conversation.
  (Evidence D-6; see [[Workspace_Helper]].)

### 3.2 Error contract

1. **Bad input** — `ArgumentException`, `ArgumentOutOfRangeException`, `FormatException` from either the tool's own
   validation or the library — is re-thrown by the server filter as `McpException`, so the SDK returns
   `isError: true` with the real message. Tools do **not** re-wrap library exceptions; a test that expects one asserts
   the base `ArgumentException` (or `Assert.Catch`), never a type the tool invented.
2. **Limitation errors** are caught by the same filter and returned as `isError: true` *plus* a structured
   `error` object: `code: "limitation"`, `limitationId`, `category`, `branch`, `minimumMode`, `effectiveMode`,
   `summary`, `relatedTo`, `workaround`, `reportPath`, `stop: true`, and the research-grade sentence. Everything but
   `code`, `effectiveMode` and `stop` comes verbatim from `SeqeronLimitationException` / `LimitationCatalog`. `stop`
   is the signal MCP-VACCINE-FLOW-001 reads to halt a pipeline at a guarded step.
3. Everything else keeps the SDK's generic text; tool-not-found and malformed requests stay protocol errors.

### 3.3 Limitation mode

`Program.cs` sets `LimitationPolicy.DefaultMode = Strict` at start-up. The library default `Moderate` would let the
matrix-based binding predictions and the ESTIMATE purity transform return numbers whose caveats the model cannot see.
A human operator may relax it at launch with `SEQERON_LIMITATION_MODE = strict | moderate | permissive`; **the model
has no tool parameter that changes it.** Six tools are guarded in code:
`predict_binding_half_life_bimas`, `predict_ic50_smm`, `predict_and_classify_smm` (ONCO-MHC-001);
`estimate_tumor_purity_from_estimate_score`, `deconvolute_immune_cells`, `deconvolute_immune_cells_nusvr`
(ONCO-IMMUNE-001). Three more are scope-limited rather than guarded and say so in their descriptions:
`mhcflurry_predict_ic50` (affinity only, no presentation or processing model), `estimate_immune_infiltration`
(see finding F-1 in 5.2), and `bundled_abis_signature_matrix` (ABIS signature, not CIBERSORT LM22).

## 4. Implementation Notes

- One server, one tool class per area (`Tools/OncologyTools.*.cs`), `[McpServerToolType]` with a private constructor;
  `Host.CreateApplicationBuilder` + `WithStdioServerTransport`; `ServerInfo.Name = "Seqeron.Mcp.Oncology"`.
- `AppJsonContext` is the source-generated serializer context; the project builds AOT-compatible with
  `TreatWarningsAsErrors`, at 0 errors and 0 warnings.
- `InternalsVisibleTo("Seqeron.Mcp.Oncology")` is set on `Seqeron.Genomics.Oncology` so the JSON-in/JSON-out rule can
  reconstruct `AspcfSegmentation` and `OncoTreeTumorType`, whose constructors are internal. This is a deliberate
  deviation: the alternative was to widen those library constructors, which belongs to the owning units.
- Per-tool schema coverage is **data-driven** (`Contracts/ToolSurfaceContractTests.cs`: one NUnit case per tool for
  each assertion family) rather than 187 hand-written fixtures; `ToolRegistrationContractTests` pins the exact
  187-name set, and `StdioServerContractTests` checks that every tool has its `docs/mcp/tools/oncology/*.mcp.json`
  pair.

## 5. Validation

### 5.1 Test coverage

`tests/Seqeron/Seqeron.Mcp.Oncology.Tests` holds roughly 1 600 cases: the three contract suites above, the
limitation-error suite, the guarded-Moderate-mode value suite, and a per-tool delegation fixture for each of the 187
tools, which asserts the value the backing unit's own source fixes (never what the code happens to return). See
`tests/TestSpecs/MCP-ONCO-001.md` for the M-n / S-n rows and `docs/Evidence/MCP-ONCO-001-Evidence.md` §5.5 for the
per-tool sourced-value table.

### 5.2 Known gaps and findings

- **F-1 (cross-batch, registered for B26):** `ImmuneAnalyzer.EstimateInfiltration` returns the ESTIMATE-transformed
  `TumorPurity` **without** `LimitationPolicy.Enforce("ONCO-IMMUNE-001")`, so `estimate_immune_infiltration` can hand
  back a guarded quantity under Strict mode. The tool cannot fix this — adding the guard in the tool would put
  limitation logic in the binding layer — so the fix belongs in the library.
- **Battenberg masking (new finding for ONCO-ASCAT-001):** `BattenbergDetermineCopyNumber` gives a clonal segment an
  empty solution array, so `mask_high_cn_segments` has no `nMaj1_A`/`nMin1_A` to set to NA; Battenberg's published R
  table always carries them with `frac1_A = 1`. Library gap, not a binding gap.
- `detect_oxog_artifacts` exposes only the default EvidenceBased rule; the GIV > 1.5 substitution-class mode is
  opt-in in the library and is not reachable from the current surface.
- `segment_allele_specific_as_multipcf` is contract-only.

## 6. References

Sources are recorded, with what was actually opened, in `docs/Evidence/MCP-ONCO-001-Evidence.md`: the MCP
specification revisions 2025-11-25 and 2026-07-28, the `ModelContextProtocol` C# SDK v1.0.0 source and XML
documentation, the in-repo gold-standard server `Seqeron.Mcp.Population`, the limitation policy and catalogue, the
Evidence files of every wrapped unit, the OncoKB and oncokb-annotator reference implementations, and the UCSC hg38
chromosome sizes.

## 7. Related Pages

- [[Workspace_Helper]] — file handles, jobs and provenance for the MCP servers (MCP-WORKSPACE-001).
- The backing algorithm pages under `docs/algorithms/Oncology/`.
