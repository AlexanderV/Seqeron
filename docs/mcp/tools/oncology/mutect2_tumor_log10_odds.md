# mutect2_tumor_log10_odds

GATK Mutect2 tumour log10 odds (TLOD) of one site from its reference- and alternate-supporting read counts.

## Overview

| Property | Value |
|----------|-------|
| **Server** | Oncology |
| **Tool Name** | `mutect2_tumor_log10_odds` |
| **Tool Title** | Oncology — Mutect2 Tumour Log10 Odds |
| **Method ID** | `OncologyAnalyzer.CalculateMutect2TumorLog10Odds` |
| **Binding Member** | `Seqeron.Mcp.Oncology.Tools.OncologyTools.Mutect2TumorLog10Odds` |
| **Backing Unit** | ONCO-SOMATIC-001 |
| **Version** | 1.0.0 |
| **Stability** | Alpha |
| **Read-Only** | Yes (`readOnlyHint = true`, `openWorldHint = false`) |

## Description

`TLOD = [ln P(R | {ref, alt}) - ln P(R | {ref})] / ln 10`, where each evidence term is the variational (mean-field Dirichlet, flat prior `alpha = (1, 1)`) model evidence of GATK's `SomaticLikelihoodsEngine.logEvidence`. Read likelihoods follow the Pair-HMM form at the supplied Phred quality `Q`: a read matching an allele has likelihood `1 - eps`, a mismatching read `eps / 3` with `eps = 10^(-Q/10)`, and the worse likelihood of each read is floored at the best times `10^(-4.5)` (the Q45 global read-mismapping rate). A quality below GATK's base-quality-score threshold of 18 is replaced by 6.

With no covering read (`refReads = altReads = 0`) the two evidences are equal and TLOD is 0, which does not clear the default emission threshold of 3.0. A non-finite value is reported as JSON `null` (INV-7).

Research-grade, alpha, not for clinical or diagnostic use.

## Core Documentation Reference

- Library source: [OncologyAnalyzer.SomaticCalling.cs](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Oncology/OncologyAnalyzer.SomaticCalling.cs) (`OncologyAnalyzer.CalculateMutect2TumorLog10Odds`)
- MCP binding: [OncologyTools.SomaticCalling.cs](../../../../src/Seqeron/Mcp/Seqeron.Mcp.Oncology/Tools/OncologyTools.SomaticCalling.cs) (`OncologyTools.Mutect2TumorLog10Odds`)
- Algorithm doc: [Somatic_Mutation_Calling.md](../../../algorithms/Oncology/Somatic_Mutation_Calling.md)
- Unit Evidence: [MCP-ONCO-001-Evidence.md](../../../Evidence/MCP-ONCO-001-Evidence.md), [ONCO-SOMATIC-001-Evidence.md](../../../Evidence/ONCO-SOMATIC-001-Evidence.md)
- TestSpec: [MCP-ONCO-001.md](../../../../tests/TestSpecs/MCP-ONCO-001.md), [ONCO-SOMATIC-001.md](../../../../tests/TestSpecs/ONCO-SOMATIC-001.md)

## Input Schema

| Parameter | Type | Required | Default | Description |
|-----------|------|----------|---------|-------------|
| `refReads` | integer | Yes | — | Reference-supporting reads (>= 0). |
| `altReads` | integer | Yes | — | Alternate-supporting reads (>= 0). |
| `baseQuality` | integer | Yes | — | Phred base quality assumed for every read (> 0), e.g. 30. |

## Output Schema

| Field | Type | Description |
|-------|------|-------------|
| `log10Odds` | number \| null | The TLOD, or null when the value is not finite. |

## Errors

| Code | Message |
|------|---------|
| 1001 | A read count is negative, or `baseQuality < 1` (`ArgumentOutOfRangeException`). |

An input failure (`ArgumentException`, `FormatException`, `ArgumentOutOfRangeException`) is returned as a **tool execution error** (`isError: true`) whose text is the library's own message, with nothing added, so the model can correct the call (`Seqeron.Mcp.Oncology/ToolErrorMessages.cs`; MCP specification 2025-11-25, "Tools").

## Examples

### Example 1: No covering read -> 0

**User Prompt:**
> What is the Mutect2 TLOD at a site with no covering read, at Q30?

**Expected Tool Call:**

```json
{
  "tool": "mutect2_tumor_log10_odds",
  "arguments": {
    "refReads": 0,
    "altReads": 0,
    "baseQuality": 30
  }
}
```

**Response:**

```json
{
  "log10Odds": 0.0
}
```

Both allele sets explain an empty pileup equally well, so the log10 evidence ratio is 0 (library XML; GATK `SomaticLikelihoodsEngine`). The numeric oracle for covered pileups is pinned in the backing unit (TestSpec MCP-ONCO-001 D157).

## Performance

- **Time Complexity:** O(iterations) - one bounded mean-field iteration over two alleles
- **Space Complexity:** O(1)

## References

- Benjamin, D. et al. (2019). Calling Somatic SNVs and Indels with Mutect2. *bioRxiv* 861054; GATK `Mutect2`, `SomaticLikelihoodsEngine`, `SomaticGenotypingEngine.diploidAltLogOdds`, `M2ArgumentCollection` (`DEFAULT_EMISSION_LOG_10_ODDS = 3.0`, `DEFAULT_NORMAL_LOG_10_ODDS = 2.2`).

## See Also

[mutect2_normal_log10_odds](mutect2_normal_log10_odds.md), [call_somatic_mutations_mutect2](call_somatic_mutations_mutect2.md)
