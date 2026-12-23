# Seqeron.Mcp.Oncology

MCP (Model Context Protocol) server over `Seqeron.Genomics.Oncology`: cancer-genomics analysis
(somatic calling, VAF, tumour purity / ploidy, ASCAT / Battenberg, TMB, MSI, HRD / LOH, mutational
signatures, fusions, copy number, clonality / CCF / phylogeny, CHIP / ctDNA / MRD / INVAR, drivers,
artifacts, annotation, actionability, HLA, neoantigen / MHC, immune deconvolution).

> **Research-grade, alpha, not for clinical or diagnostic use.** Every tool of this server inherits
> this statement from the library; each tool description repeats it.

## State

**Stage U4 (tests first).** This project currently holds **no tool implementations**: the test project
`tests/Seqeron/Seqeron.Mcp.Oncology.Tests` was written first from
`tests/TestSpecs/MCP-ONCO-001.md` and is therefore **red** until U5 adds
`Program.cs`, `ToolErrorMessages.cs`, `AppJsonContext.cs`, `Models/` and `Tools/OncologyTools.cs`.

- Unit: **MCP-ONCO-001**
- Evidence: `docs/Evidence/MCP-ONCO-001-Evidence.md`
- TestSpec: `tests/TestSpecs/MCP-ONCO-001.md`
- Documented tool surface: 187 tools (Evidence "Tool inventory"); the authoritative list is
  `ExpectedToolNames` of `tests/Seqeron/Seqeron.Mcp.Oncology.Tests/Contracts/ToolRegistrationContractTests.cs`.

## Contract fixed by the TestSpec (what U5 must deliver)

- `[McpServerTool(Name, Title, ReadOnly = true, OpenWorld = false)]` + `[Description]` on every tool
  (gold standard of `docs/mcp/MCP_STATUS.md`; `OpenWorld` per Evidence ASM-3).
- Tools delegate to `Seqeron.Genomics.Oncology` with no logic of their own: argument shaping
  (string &rarr; enum, record &rarr; record, name &rarr; preset) and input validation only.
- Input validation errors are tool execution errors (`isError: true`) carrying the library message:
  `ArgumentException` / `FormatException` are re-thrown as `McpException` by the call-tool filter.
- Guarded units (`ONCO-MHC-001`, `ONCO-IMMUNE-001`) reach the model as a **structured limitation
  error** (`structuredContent.error.code = "limitation"`), never as a number; the server sets
  `LimitationPolicy.DefaultMode = Strict` and honours `SEQERON_LIMITATION_MODE`.
- Non-finite doubles are `null` in the result; every enum is a string in both directions.
