# mutect2_normal_log10_odds

GATK Mutect2 normal log10 odds (NLOD): hom-ref versus het in the matched normal.

## Overview

| Property | Value |
|----------|-------|
| **Server** | Oncology |
| **Tool Name** | `mutect2_normal_log10_odds` |
| **Tool Title** | Oncology — Mutect2 Normal Log10 Odds |
| **Method ID** | `OncologyAnalyzer.CalculateMutect2NormalLog10Odds` |
| **Binding Member** | `Seqeron.Mcp.Oncology.Tools.OncologyTools.Mutect2NormalLog10Odds` |
| **Backing Unit** | ONCO-SOMATIC-001 |
| **Version** | 1.0.0 |
| **Stability** | Alpha |
| **Read-Only** | Yes (`readOnlyHint = true`, `openWorldHint = false`) |

## Description

`NLOD = [sum_r ln l_(r,ref) - sum_r (ln(l_(r,ref) + l_(r,alt)) + ln 1/2)] / ln 10`, GATK's `SomaticGenotypingEngine.diploidAltLogOdds`: the log10 odds of a homozygous-reference normal against a heterozygous one. Read likelihoods are those of [`mutect2_tumor_log10_odds`](mutect2_tumor_log10_odds.md) at the supplied Phred quality.

A clean normal gives a large positive NLOD and lets the allele be called somatic; alternate reads in the normal drive it down past the default threshold of 2.2, after which Mutect2 skips the allele as germline. With no covering read NLOD is 0, which does not clear the threshold, so an uncovered normal does not license a somatic call. A non-finite value is reported as JSON `null` (INV-7).

Research-grade, alpha, not for clinical or diagnostic use.

## Core Documentation Reference

- Library source: [OncologyAnalyzer.SomaticCalling.cs](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Oncology/OncologyAnalyzer.SomaticCalling.cs) (`OncologyAnalyzer.CalculateMutect2NormalLog10Odds`)
- MCP binding: [OncologyTools.SomaticCalling.cs](../../../../src/Seqeron/Mcp/Seqeron.Mcp.Oncology/Tools/OncologyTools.SomaticCalling.cs) (`OncologyTools.Mutect2NormalLog10Odds`)
- Algorithm doc: [Somatic_Mutation_Calling.md](../../../algorithms/Oncology/Somatic_Mutation_Calling.md)
- Unit Evidence: [MCP-ONCO-001-Evidence.md](../../../Evidence/MCP-ONCO-001-Evidence.md), [ONCO-SOMATIC-001-Evidence.md](../../../Evidence/ONCO-SOMATIC-001-Evidence.md)
- TestSpec: [MCP-ONCO-001.md](../../../../tests/TestSpecs/MCP-ONCO-001.md), [ONCO-SOMATIC-001.md](../../../../tests/TestSpecs/ONCO-SOMATIC-001.md)

## Input Schema

| Parameter | Type | Required | Default | Description |
|-----------|------|----------|---------|-------------|
| `refReads` | integer | Yes | — | Reference-supporting reads in the matched normal (>= 0). |
| `altReads` | integer | Yes | — | Alternate-supporting reads in the matched normal (>= 0). |
| `baseQuality` | integer | Yes | — | Phred base quality assumed for every read (> 0), e.g. 30. |

## Output Schema

| Field | Type | Description |
|-------|------|-------------|
| `log10Odds` | number \| null | The NLOD, or null when the value is not finite. |

## Errors

| Code | Message |
|------|---------|
| 1001 | A read count is negative, or `baseQuality < 1` (`ArgumentOutOfRangeException`). |

An input failure (`ArgumentException`, `FormatException`, `ArgumentOutOfRangeException`) is returned as a **tool execution error** (`isError: true`) whose text is the library's own message, with nothing added, so the model can correct the call (`Seqeron.Mcp.Oncology/ToolErrorMessages.cs`; MCP specification 2025-11-25, "Tools").

## Examples

### Example 1: Clean normal, 100 reference reads at Q30

**User Prompt:**
> NLOD for a matched normal with 100 reference reads and no alternate read at Q30?

**Expected Tool Call:**

```json
{
  "tool": "mutect2_normal_log10_odds",
  "arguments": {
    "refReads": 100,
    "altReads": 0,
    "baseQuality": 30
  }
}
```

**Response:**

```json
{
  "log10Odds": 30.08851100973652
}
```

The closed form documented above at `eps = 10^-3`: `(100 ln(1 - eps) - 100 (ln(1 - eps + eps/3) + ln 1/2)) / ln 10 = 30.0885110...`, far above the default threshold of 2.2, so a tumour allele at this site may be called somatic. The unit's own oracle rows are in `OncologyAnalyzer_CallSomaticMutations_Tests.cs` (TestSpec MCP-ONCO-001 D156).

### Example 2: No covering read -> 0

**User Prompt:**
> And if the normal has no covering read at all?

**Expected Tool Call:**

```json
{
  "tool": "mutect2_normal_log10_odds",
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

An empty normal pileup gives NLOD 0, which does not exceed 2.2, so Mutect2 skips the allele rather than calling it somatic (library XML).

## Performance

- **Time Complexity:** O(1) - a closed form over the two read counts
- **Space Complexity:** O(1)

## References

- Benjamin, D. et al. (2019). Calling Somatic SNVs and Indels with Mutect2. *bioRxiv* 861054; GATK `Mutect2`, `SomaticLikelihoodsEngine`, `SomaticGenotypingEngine.diploidAltLogOdds`, `M2ArgumentCollection` (`DEFAULT_EMISSION_LOG_10_ODDS = 3.0`, `DEFAULT_NORMAL_LOG_10_ODDS = 2.2`).

## See Also

[mutect2_tumor_log10_odds](mutect2_tumor_log10_odds.md), [call_somatic_mutations_mutect2](call_somatic_mutations_mutect2.md)
