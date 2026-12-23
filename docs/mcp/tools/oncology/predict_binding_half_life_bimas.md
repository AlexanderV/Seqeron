# predict_binding_half_life_bimas

BIMAS estimate of the HLA dissociation half-time of a peptide from a caller-supplied coefficient matrix (guarded).

## Overview

| Property | Value |
|----------|-------|
| **Server** | Oncology |
| **Tool Name** | `predict_binding_half_life_bimas` |
| **Tool Title** | Oncology — Predict Binding Half-Life (BIMAS) |
| **Method ID** | `OncologyAnalyzer.PredictBindingHalfLifeBimas` |
| **Binding Member** | `Seqeron.Mcp.Oncology.Tools.OncologyTools.PredictBindingHalfLifeBimas` |
| **Backing Unit** | ONCO-MHC-001 |
| **Version** | 1.0.0 |
| **Stability** | Alpha |
| **Read-Only** | Yes (`readOnlyHint = true`, `openWorldHint = false`) |
| **Guarded** | Yes - ONCO-MHC-001 (structured limitation error under Strict) |

## Description

The BIMAS product rule: `T_half = CONST * product over positions of coefficient(residue)`, in hours. A residue the matrix does not list at a position contributes exactly **1.00** - BIMAS's neutral coefficient for an amino acid "not known to make either a favorable or unfavorable contribution" - so it leaves the score unchanged.

**The library bundles no coefficients.** `matrixLines` is the caller's matrix: one line per peptide position, each line a whitespace- or comma-separated list of `RESIDUE=VALUE` tokens (e.g. `L=2.5 M=1.8 V=1.1`), plus an optional `CONST=VALUE` line that sets the final multiplier (a line holding only `CONST` is not a position; the bare form `CONST 10.0` without `=` is rejected). Lines starting with `#` and blank lines are skipped. Without a `CONST` token the final constant is the multiplicative identity 1.0.

Obtain the coefficients from a source you are licensed to use (the public-domain BIMAS / Parker 1994 HLA-A2 table); the library ships the scoring **rule** only. That absence is exactly why the branch is guarded - see below.

Research-grade, alpha, not for clinical or diagnostic use.

## Core Documentation Reference

- Library source: [OncologyAnalyzer.Neoantigen.cs](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Oncology/OncologyAnalyzer.Neoantigen.cs) (`OncologyAnalyzer.PredictBindingHalfLifeBimas`)
- MCP binding: [OncologyTools.NeoantigenMhc.cs](../../../../src/Seqeron/Mcp/Seqeron.Mcp.Oncology/Tools/OncologyTools.NeoantigenMhc.cs) (`OncologyTools.PredictBindingHalfLifeBimas`)
- Algorithm doc: [MHC_Peptide_Binding_Classification.md](../../../algorithms/Oncology/MHC_Peptide_Binding_Classification.md)
- Unit Evidence: [MCP-ONCO-001-Evidence.md](../../../Evidence/MCP-ONCO-001-Evidence.md), [ONCO-MHC-001-Evidence.md](../../../Evidence/ONCO-MHC-001-Evidence.md)
- TestSpec: [MCP-ONCO-001.md](../../../../tests/TestSpecs/MCP-ONCO-001.md), [ONCO-MHC-001.md](../../../../tests/TestSpecs/ONCO-MHC-001.md)

## Input Schema

| Parameter | Type | Required | Default | Description |
|-----------|------|----------|---------|-------------|
| `peptide` | string | Yes | — | The peptide to score; one residue per matrix position. |
| `matrixLines` | string[] | Yes | — | The BIMAS matrix: one line per peptide position with RESIDUE=VALUE tokens, plus an optional CONST=VALUE line; '#' comments and blank lines are skipped. |

## Output Schema

| Field | Type | Description |
|-------|------|-------------|
| `halfLife` | number | Estimated dissociation half-time T-half in hours. |

## Errors

| Code | Message |
|------|---------|
| 1001 | `peptide` or `matrixLines` is null. |
| 1001 | `Malformed matrix token '<token>': expected RESIDUE=VALUE or CONST=VALUE.` (FormatException) |
| 1001 | `Non-numeric value in token '<token>'.` / `Residue key '<key>' must be a single amino-acid letter.` |
| 1001 | The peptide length does not match the number of matrix positions. |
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

### Example 1: Three-position matrix, peptide LMV

**User Prompt:**
> What dissociation half-time does my BIMAS matrix give for LMV?

**Expected Tool Call:**

```json
{
  "tool": "predict_binding_half_life_bimas",
  "arguments": {
    "peptide": "LMV",
    "matrixLines": [
      "L=2.0",
      "M=3.0",
      "V=1.5",
      "CONST=10.0"
    ]
  }
}
```

**Response:**

```json
{
  "halfLife": 90.0
}
```

`10.0 * 2.0 * 3.0 * 1.5 = 90.0` (TestSpec MCP-ONCO-001 guarded-tool value table D061; BIMAS product rule). **Under the server's default Strict mode this call returns the limitation error instead of this number.**

### Example 2: Unlisted residues contribute 1.00

**User Prompt:**
> And for AAA with the same matrix?

**Expected Tool Call:**

```json
{
  "tool": "predict_binding_half_life_bimas",
  "arguments": {
    "peptide": "AAA",
    "matrixLines": [
      "L=2.0",
      "M=3.0",
      "V=1.5",
      "CONST=10.0"
    ]
  }
}
```

**Response:**

```json
{
  "halfLife": 10.0
}
```

No position lists `A`, so each contributes the neutral 1.00 and only the final constant remains: `10.0 * 1 * 1 * 1 = 10.0` (same Evidence row; BIMAS "given a coefficient of 1.00 ... leaves the score unchanged").

## Performance

- **Time Complexity:** O(peptide length) after O(total tokens) parsing
- **Space Complexity:** O(positions x residues)

## References

- BIMAS, "Information & background on the HLA peptide motif searches" (NIH / CIT / CBEL); Parker, K. C. et al. (1994). Scheme for ranking potential HLA-A2 binding peptides based on independent binding of individual peptide side-chains. *Journal of Immunology* 152(1):163-175.

## See Also

[predict_ic50_smm](predict_ic50_smm.md), [predict_and_classify_smm](predict_and_classify_smm.md), [mhcflurry_predict_ic50](mhcflurry_predict_ic50.md)
