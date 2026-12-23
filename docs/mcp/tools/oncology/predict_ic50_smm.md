# predict_ic50_smm

Stabilized matrix method (SMM) prediction of a peptide's IC50 from an IEDB-format matrix (guarded).

## Overview

| Property | Value |
|----------|-------|
| **Server** | Oncology |
| **Tool Name** | `predict_ic50_smm` |
| **Tool Title** | Oncology — Predict IC50 (SMM) |
| **Method ID** | `OncologyAnalyzer.PredictIc50Smm` |
| **Binding Member** | `Seqeron.Mcp.Oncology.Tools.OncologyTools.PredictIc50Smm` |
| **Backing Unit** | ONCO-MHC-001 |
| **Version** | 1.0.0 |
| **Stability** | Alpha |
| **Read-Only** | Yes (`readOnlyHint = true`, `openWorldHint = false`) |
| **Guarded** | Yes - ONCO-MHC-001 (structured limitation error under Strict) |

## Description

`IC50 (nM) = 10^(intercept + sum over positions of M[residue][position])`: SMM is additive on `log10(IC50)`, which is the scale Peters & Sette fitted and the scale IEDB's `mhc_i` `SMMMatrix.predict_peptide_list` exponentiates (`score = pow(10, score)`). This is **not** the NetMHC / MHCflurry `log50k` scale `50000^(1 - x)`. A residue the matrix does not list contributes the additive identity 0.0.

`matrixLines` is an IEDB SMM matrix file: a header `NumCols: k` giving the peptide length, then exactly 20 rows `AA v1 ... vk` (one per standard amino acid `ACDEFGHIKLMNPQRSTVWY`), then the intercept as a bare number or as an `Intercept <number>` row. Parsing is strict: a missing, duplicate or unknown residue row, a wrong value count, a non-numeric value or a missing intercept is a format error.

**The library bundles no SMM matrix** - IEDB's carry a non-commercial licence - which is why this branch is guarded; see below.

Research-grade, alpha, not for clinical or diagnostic use.

## Core Documentation Reference

- Library source: [OncologyAnalyzer.Neoantigen.cs](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Oncology/OncologyAnalyzer.Neoantigen.cs) (`OncologyAnalyzer.PredictIc50Smm`)
- MCP binding: [OncologyTools.NeoantigenMhc.cs](../../../../src/Seqeron/Mcp/Seqeron.Mcp.Oncology/Tools/OncologyTools.NeoantigenMhc.cs) (`OncologyTools.PredictIc50Smm`)
- Algorithm doc: [MHC_Peptide_Binding_Classification.md](../../../algorithms/Oncology/MHC_Peptide_Binding_Classification.md)
- Unit Evidence: [MCP-ONCO-001-Evidence.md](../../../Evidence/MCP-ONCO-001-Evidence.md), [ONCO-MHC-001-Evidence.md](../../../Evidence/ONCO-MHC-001-Evidence.md)
- TestSpec: [MCP-ONCO-001.md](../../../../tests/TestSpecs/MCP-ONCO-001.md), [ONCO-MHC-001.md](../../../../tests/TestSpecs/ONCO-MHC-001.md)

## Input Schema

| Parameter | Type | Required | Default | Description |
|-----------|------|----------|---------|-------------|
| `peptide` | string | Yes | — | The peptide to score; one residue per matrix position. |
| `matrixLines` | string[] | Yes | — | The SMM matrix in the IEDB mhc_i format: 'NumCols: k', then 20 residue rows of k values, then the intercept. |

## Output Schema

| Field | Type | Description |
|-------|------|-------------|
| `ic50Nm` | number | Predicted IC50 in nM. |

## Errors

| Code | Message |
|------|---------|
| 1001 | `peptide` or `matrixLines` is null. |
| 1001 | `IEDB SMM matrix: the first line must be a header such as 'NumCols: 9'.` |
| 1001 | `IEDB SMM matrix: expected 1 header + 20 residue rows + 1 intercept line, got <n> non-blank lines.` |
| 1001 | `IEDB SMM matrix: row key '<k>' is not a standard amino-acid letter.` / `residue '<r>' is listed twice.` / `row '<r>' has <n> values, expected <k>.` |
| 1001 | `IEDB SMM matrix: the last line must be the intercept (a number or 'Intercept <number>').` / `'<token>' is not a finite number.` |
| limitation | Structured limitation error ONCO-MHC-001 under the server's default Strict mode - see below. |

An input failure (`ArgumentException`, `FormatException`, `ArgumentOutOfRangeException`) is returned as a **tool execution error** (`isError: true`) whose text is the library's own message, with nothing added, so the model can correct the call (`Seqeron.Mcp.Oncology/ToolErrorMessages.cs`; MCP specification 2025-11-25, "Tools").

## Limitation Error (guarded unit ONCO-MHC-001)

This tool stands on a **guarded branch** of ONCO-MHC-001. The server starts in
`LimitationMode.Strict` (`LimitationPolicyBootstrap`), in which the library's `LimitationPolicy.Enforce`
raises `SeqeronLimitationException` instead of returning a number. The server's call-tool filter
(`Seqeron.Mcp.Oncology/ToolErrorMessages.cs`, `LimitationResult`) turns that exception into a **tool
execution error** - `isError: true` - carrying the catalogue of the limitation both as
`structuredContent.error` and, for backwards compatibility, as the same JSON in the text content:

```json
{
  "isError": true,
  "structuredContent": {
    "error": {
      "code": "limitation",
      "limitationId": "ONCO-MHC-001",
      "category": "DataBlocked",
      "branch": "matrix (SMM / BIMAS) pMHC binding prediction",
      "minimumMode": "Moderate",
      "effectiveMode": "Strict",
      "summary": "<LimitationCatalog.Get(id).Summary>",
      "relatedTo": "<why the branch is limited>",
      "workaround": "<what to do instead>",
      "reportPath": "docs/Validation/reports/ONCO-MHC-001.md",
      "stop": true,
      "researchGrade": "research-grade, alpha, not for clinical or diagnostic use"
    }
  }
}
```

`minimumMode` is `Moderate`, so the numeric result is available only when a **human operator** launches the
server with `SEQERON_LIMITATION_MODE=moderate` or `=permissive`. No tool parameter can change the mode
(MCP-ONCO-001 TestSpec INV-9 / M14); `stop: true` is the stop signal for the caller.

## Examples

### Example 1: One-position matrix with intercept 2.0

**User Prompt:**
> Score peptide A with this one-column SMM matrix.

**Expected Tool Call:**

```json
{
  "tool": "predict_ic50_smm",
  "arguments": {
    "peptide": "A",
    "matrixLines": [
      "NumCols: 1",
      "A 0.0",
      "C 0.0",
      "D 0.0",
      "E 0.0",
      "F 0.0",
      "G 0.0",
      "H 0.0",
      "I 0.0",
      "K 0.0",
      "L 0.0",
      "M 0.0",
      "N 0.0",
      "P 0.0",
      "Q 0.0",
      "R 0.0",
      "S 0.0",
      "T 0.0",
      "V 0.0",
      "W 0.0",
      "Y 0.0",
      "2.0"
    ]
  }
}
```

**Response:**

```json
{
  "ic50Nm": 100.0
}
```

Every per-position contribution is 0, so the score is the intercept: `10^2.0 = 100 nM`. The unit's own nine-column oracle pins the same 100 nM for `GILGFVFTL` (TestSpec MCP-ONCO-001 guarded-tool value table D062, which also gives `SLYNTVATL` 316.22776601683796, `AAAAAAAAA` 223.87211385683401 and `WWWWWWWWW` 251.18864315095797 nM). **Under the server's default Strict mode this call returns the limitation error instead of this number.**

## Performance

- **Time Complexity:** O(peptide length) after O(20 x k) parsing
- **Space Complexity:** O(20 x k)

## References

- Peters, B. and Sette, A. (2005). Generating quantitative models describing the sequence specificity of biological processes with the stabilized matrix method. *BMC Bioinformatics* 6:132; IEDB `mhc_i` `seqpredictor.py` `SMMMatrix`.

## See Also

[predict_and_classify_smm](predict_and_classify_smm.md), [predict_binding_half_life_bimas](predict_binding_half_life_bimas.md), [classify_binding_affinity](classify_binding_affinity.md)
