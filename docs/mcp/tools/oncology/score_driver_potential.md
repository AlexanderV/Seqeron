# score_driver_potential

The larger of a gene's two 20/20-rule fractions.

## Overview

| Property | Value |
|----------|-------|
| **Server** | Oncology (`Seqeron.Mcp.Oncology`) |
| **Tool Name** | `score_driver_potential` |
| **Title** | Oncology — Score Driver Potential |
| **Method ID** | `OncologyAnalyzer.ScoreDriverPotential` |
| **Binding** | `OncologyTools.ScoreDriverPotential` |
| **Backing unit** | ONCO-DRIVER-001 |
| **Version** | 1.0.0 |
| **Stability** | Alpha |
| **Annotations** | `readOnlyHint: true`, `openWorldHint: false` |

## Description

Returns `max(recurrentMissenseFraction, truncatingFraction)` of the gene's mutations, the single number behind the 20/20 role call. At least one mutation is required, since the score is a fraction of them; the tool rejects an empty list with that message rather than returning 0. TestSpec D169 pins the IDH1 set to 1.00.

The result is research-grade, alpha, not for clinical or diagnostic use.

## Core Documentation Reference

- MCP binding: [OncologyTools.DriversArtifactsAnnotation.cs](../../../../src/Seqeron/Mcp/Seqeron.Mcp.Oncology/Tools/OncologyTools.DriversArtifactsAnnotation.cs) (`OncologyTools.ScoreDriverPotential`)
- Library source: [OncologyAnalyzer.DriversArtifactsAnnotation.cs](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Oncology/OncologyAnalyzer.DriversArtifactsAnnotation.cs) (`OncologyAnalyzer.ScoreDriverPotential`)
- Evidence: [MCP-ONCO-001-Evidence.md](../../../Evidence/MCP-ONCO-001-Evidence.md)
- TestSpec: [MCP-ONCO-001.md](../../../../tests/TestSpecs/MCP-ONCO-001.md) (rows S169 / D169)

## Input Schema

| Parameter | Type | Required | Description |
|-----------|------|----------|-------------|
| `mutations` | object[] | Yes | All observed mutations of the gene; at least one, since the score is a fraction of them. |

## Output Schema

| Field | Type | Description |
|-------|------|-------------|
| `driverScore` | number | The larger of the recurrent-missense and truncating fractions, in [0, 1]. |

## Errors

Input validation and library-contract failures reach the model as a tool execution error
(`isError: true`) carrying the exception message verbatim, as the call-tool filter of
`ToolErrorMessages` specifies (Evidence M7).

| Code | Message |
|------|---------|
| 1001 | Null or empty mutation list; null entry; an empty gene symbol; a protein position of zero or less; an unknown consequence name. |

This tool has no guarded (`LimitationPolicy`) branch: the structured
`structuredContent.error.code = "limitation"` payload is raised only by the ONCO-MHC-001 and
ONCO-IMMUNE-001 tools of this server (Evidence "Limitation-error contract").

## Examples

### Example 1: IDH1 hotspot set (TestSpec D169)

**User Prompt:**
> How strong is the driver signal of these IDH1 mutations?

**Expected Tool Call:**

```json
{
  "tool": "score_driver_potential",
  "arguments": {
    "mutations": [
      {
        "gene": "IDH1",
        "proteinPosition": 132,
        "consequence": "Missense"
      },
      {
        "gene": "IDH1",
        "proteinPosition": 132,
        "consequence": "Missense"
      },
      {
        "gene": "IDH1",
        "proteinPosition": 132,
        "consequence": "Missense"
      },
      {
        "gene": "IDH1",
        "proteinPosition": 132,
        "consequence": "Missense"
      },
      {
        "gene": "IDH1",
        "proteinPosition": 132,
        "consequence": "Missense"
      },
      {
        "gene": "IDH1",
        "proteinPosition": 132,
        "consequence": "Missense"
      },
      {
        "gene": "IDH1",
        "proteinPosition": 132,
        "consequence": "Missense"
      },
      {
        "gene": "IDH1",
        "proteinPosition": 132,
        "consequence": "Missense"
      },
      {
        "gene": "IDH1",
        "proteinPosition": 132,
        "consequence": "Missense"
      },
      {
        "gene": "IDH1",
        "proteinPosition": 132,
        "consequence": "Missense"
      }
    ]
  }
}
```

**Response:**

```json
{
  "driverScore": 1.0
}
```

Every mutation is a recurrent missense, so the fraction — and the score — is 1.00 (TestSpec D169, ONCO-DRIVER-001 M8).

## Performance

- **Time Complexity:** O(n) in the mutations
- **Space Complexity:** O(distinct codons)

## References

- Vogelstein, B. et al. (2013). Cancer genome landscapes. *Science* 339(6127):1546-1558 (the 20/20 rule).

## See Also

- [classify_gene](classify_gene.md), [identify_driver_mutations](identify_driver_mutations.md)
