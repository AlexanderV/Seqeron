# predict_and_classify_smm

SMM IC50 prediction and IEDB tier classification in one call (guarded).

## Overview

| Property | Value |
|----------|-------|
| **Server** | Oncology |
| **Tool Name** | `predict_and_classify_smm` |
| **Tool Title** | Oncology — Predict and Classify (SMM) |
| **Method ID** | `OncologyAnalyzer.PredictAndClassifySmm` |
| **Binding Member** | `Seqeron.Mcp.Oncology.Tools.OncologyTools.PredictAndClassifySmm` |
| **Backing Unit** | ONCO-MHC-001 |
| **Version** | 1.0.0 |
| **Stability** | Alpha |
| **Read-Only** | Yes (`readOnlyHint = true`, `openWorldHint = false`) |
| **Guarded** | Yes - ONCO-MHC-001 (structured limitation error under Strict) |

## Description

[`predict_ic50_smm`](predict_ic50_smm.md) followed by [`classify_binding_affinity`](classify_binding_affinity.md) in one call: the predicted IC50 and its IEDB tier (`Strong` below 50 nM, `Weak` below 500 nM, else `NonBinder`, both cut-offs strict).

The matrix format, the parsing rules and the licence caveat are those of [`predict_ic50_smm`](predict_ic50_smm.md); the guard is the same one, reached through that member.

Research-grade, alpha, not for clinical or diagnostic use.

## Core Documentation Reference

- Library source: [OncologyAnalyzer.Neoantigen.cs](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Oncology/OncologyAnalyzer.Neoantigen.cs) (`OncologyAnalyzer.PredictAndClassifySmm`)
- MCP binding: [OncologyTools.NeoantigenMhc.cs](../../../../src/Seqeron/Mcp/Seqeron.Mcp.Oncology/Tools/OncologyTools.NeoantigenMhc.cs) (`OncologyTools.PredictAndClassifySmm`)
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
| `strength` | string | Binding-strength name of that IC50: `Strong`, `Weak` or `NonBinder`. |

## Errors

| Code | Message |
|------|---------|
| 1001 | `peptide` or `matrixLines` is null. |
| 1001 | Any IEDB SMM matrix layout error of `predict_ic50_smm` (FormatException, message verbatim). |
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

### Example 1: Intercept 2.7 -> 501.19 nM, non-binder

**User Prompt:**
> Predict and classify peptide A with this SMM matrix.

**Expected Tool Call:**

```json
{
  "tool": "predict_and_classify_smm",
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
      "2.7"
    ]
  }
}
```

**Response:**

```json
{
  "ic50Nm": 501.18723362727246,
  "strength": "NonBinder"
}
```

`10^2.7 = 501.18723362727246 nM`, above the 500 nM cut-off -> `NonBinder` - the same value and verdict the unit pins for `SYFPEITHI` (TestSpec MCP-ONCO-001 guarded-tool value table D063). **Under the server's default Strict mode this call returns the limitation error instead.**

### Example 2: Intercept 0.7 -> 5.01 nM, strong binder

**User Prompt:**
> And with an intercept of 0.7?

**Expected Tool Call:**

```json
{
  "tool": "predict_and_classify_smm",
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
      "0.7"
    ]
  }
}
```

**Response:**

```json
{
  "ic50Nm": 5.011872336272722,
  "strength": "Strong"
}
```

`10^0.7 = 5.0118723362727 nM`, below 50 nM -> `Strong`; the same Evidence row pins `GILGFVFTL at intercept 1.2 = 5.0118723362727193 nM Strong` for the unit's nine-column oracle.

## Performance

- **Time Complexity:** O(peptide length) after O(20 x k) parsing
- **Space Complexity:** O(20 x k)

## References

- Peters, B. and Sette, A. (2005). Generating quantitative models describing the sequence specificity of biological processes with the stabilized matrix method. *BMC Bioinformatics* 6:132; IEDB `mhc_i` `seqpredictor.py` `SMMMatrix`.
- Sette, A. et al. (1994). The relationship between class I binding affinity and immunogenicity of potential cytotoxic T cell epitopes. *Journal of Immunology* 153(12):5586-5592; IEDB high / intermediate affinity tiers.

## See Also

[predict_ic50_smm](predict_ic50_smm.md), [classify_binding_affinity](classify_binding_affinity.md), [predict_binding_half_life_bimas](predict_binding_half_life_bimas.md)
