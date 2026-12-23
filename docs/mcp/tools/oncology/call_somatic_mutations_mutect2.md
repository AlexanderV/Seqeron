# call_somatic_mutations_mutect2

Classify tumour / matched-normal variants with the GATK Mutect2 somatic-likelihood model.

## Overview

| Property | Value |
|----------|-------|
| **Server** | Oncology |
| **Tool Name** | `call_somatic_mutations_mutect2` |
| **Tool Title** | Oncology — Call Somatic Mutations (Mutect2) |
| **Method ID** | `OncologyAnalyzer.CallSomaticMutationsMutect2` |
| **Binding Member** | `Seqeron.Mcp.Oncology.Tools.OncologyTools.CallSomaticMutationsMutect2` |
| **Backing Unit** | ONCO-SOMATIC-001 |
| **Version** | 1.0.0 |
| **Stability** | Alpha |
| **Read-Only** | Yes (`readOnlyHint = true`, `openWorldHint = false`) |

## Description

Evaluates the Mutect2 somatic-likelihoods model on a biallelic pileup reconstructed from the read counts: every read is given the same Phred `baseQuality` and the reference-supporting reads are `total - alt`. `TLOD` is the log10 ratio of the variational (mean-field Dirichlet, flat prior) model evidence of the allele set `{ref, alt}` over `{ref}`; `NLOD` is the log10 odds that the matched normal is homozygous reference rather than heterozygous.

A variant is emitted when `TLOD > tumorLog10OddsThreshold` (GATK `--tumor-lod-to-emit`, default 3.0); with a matched normal it is `Somatic` only when also `NLOD > normalLog10OddsThreshold` (GATK `--normal-lod`, default 2.2), otherwise it is skipped as `Germline`. `hasMatchedNormal = false` selects tumour-only mode, in which the normal likelihood is 1 and `normalLog10Odds` is undefined and reported as JSON `null` (INV-7).

Local assembly, haplotype Pair-HMM gap paths, fragment merging, germline-resource population priors and the post-call `FilterMutectCalls` filters are **not** modelled: they need full reads or act after calling.

Research-grade, alpha, not for clinical or diagnostic use.

## Core Documentation Reference

- Library source: [OncologyAnalyzer.SomaticCalling.cs](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Oncology/OncologyAnalyzer.SomaticCalling.cs) (`OncologyAnalyzer.CallSomaticMutationsMutect2`)
- MCP binding: [OncologyTools.SomaticCalling.cs](../../../../src/Seqeron/Mcp/Seqeron.Mcp.Oncology/Tools/OncologyTools.SomaticCalling.cs) (`OncologyTools.CallSomaticMutationsMutect2`)
- Algorithm doc: [Somatic_Mutation_Calling.md](../../../algorithms/Oncology/Somatic_Mutation_Calling.md)
- Unit Evidence: [MCP-ONCO-001-Evidence.md](../../../Evidence/MCP-ONCO-001-Evidence.md), [ONCO-SOMATIC-001-Evidence.md](../../../Evidence/ONCO-SOMATIC-001-Evidence.md)
- TestSpec: [MCP-ONCO-001.md](../../../../tests/TestSpecs/MCP-ONCO-001.md), [ONCO-SOMATIC-001.md](../../../../tests/TestSpecs/ONCO-SOMATIC-001.md)

## Input Schema

| Parameter | Type | Required | Default | Description |
|-----------|------|----------|---------|-------------|
| `variants` | object[] | Yes | — | Variants with tumour and matched-normal alt and total read counts. |
| `baseQuality` | integer | Yes | — | Phred base quality assumed for every read (> 0), e.g. 30. |
| `hasMatchedNormal` | boolean | No | true | true (default): a matched normal was sequenced, so NLOD is evaluated. false: tumour-only mode, in which the normal likelihood is 1 and NLOD is undefined. |
| `tumorLog10OddsThreshold` | number | No | 3.0 | TLOD a variant must exceed to be detected (finite); library default 3.0 (GATK Mutect2 --tumor-lod-to-emit). |
| `normalLog10OddsThreshold` | number | No | 2.2 | NLOD a variant must exceed to be called somatic (finite); library default 2.2 (GATK Mutect2 --normal-lod). |

### `variant` / `variants[]` - observed variant with its read evidence (`VariantObservationItem`)

| Field | Type | Required | Description |
|-------|------|----------|-------------|
| `chromosome` | string | Yes | Contig / chromosome identifier. |
| `position` | integer | Yes | 1-based reference position of the variant. |
| `referenceAllele` | string | Yes | Reference allele. |
| `alternateAllele` | string | Yes | Alternate (observed) allele. |
| `tumorAltReads` | integer | Yes | Reads supporting the alternate allele in the tumour (0 <= alt <= total). |
| `tumorTotalReads` | integer | Yes | Total covering reads at the site in the tumour (>= 0). |
| `normalAltReads` | integer | Yes | Reads supporting the alternate allele in the matched normal (0 <= alt <= total). |
| `normalTotalReads` | integer | Yes | Total covering reads at the site in the matched normal (>= 0). |

## Output Schema

| Field | Type | Description |
|-------|------|-------------|
| `calls` | object[] | One call per input variant, in input order: `variant`, `tumorVaf`, `normalVaf`, `tumorLog10Odds` (null when not finite), `normalLog10Odds` (null in tumour-only mode) and `status`. |

## Errors

| Code | Message |
|------|---------|
| 1001 | `variants` or an element is null (`ArgumentNullException`). |
| 1001 | `baseQuality < 1`, a threshold is NaN or infinite, or a variant has invalid read counts (`ArgumentOutOfRangeException`). |

An input failure (`ArgumentException`, `FormatException`, `ArgumentOutOfRangeException`) is returned as a **tool execution error** (`isError: true`) whose text is the library's own message, with nothing added, so the model can correct the call (`Seqeron.Mcp.Oncology/ToolErrorMessages.cs`; MCP specification 2025-11-25, "Tools").

## Examples

### Example 1: Uncovered site -> TLOD 0, not detected

**User Prompt:**
> Call this site with Mutect2 at Q30 - it has no covering read in either sample.

**Expected Tool Call:**

```json
{
  "tool": "call_somatic_mutations_mutect2",
  "arguments": {
    "variants": [
      {
        "chromosome": "chr7",
        "position": 140753336,
        "referenceAllele": "A",
        "alternateAllele": "T",
        "tumorAltReads": 0,
        "tumorTotalReads": 0,
        "normalAltReads": 0,
        "normalTotalReads": 0
      }
    ],
    "baseQuality": 30
  }
}
```

**Response:**

```json
{
  "calls": [
    {
      "variant": {
        "chromosome": "chr7",
        "position": 140753336,
        "referenceAllele": "A",
        "alternateAllele": "T",
        "tumorAltReads": 0,
        "tumorTotalReads": 0,
        "normalAltReads": 0,
        "normalTotalReads": 0
      },
      "tumorVaf": 0.0,
      "normalVaf": 0.0,
      "tumorLog10Odds": 0.0,
      "normalLog10Odds": 0.0,
      "status": "NotDetected"
    }
  ]
}
```

With no covering read both log-odds are 0, and TLOD 0 does not exceed the emission threshold of 3.0, so the allele is `NotDetected` (library XML of `CalculateMutect2TumorLog10Odds` / `CalculateMutect2NormalLog10Odds`; GATK `M2ArgumentCollection`). The numeric TLOD / NLOD oracle for covered pileups is pinned in the backing unit (TestSpec MCP-ONCO-001 D031, from `OncologyAnalyzer_CallSomaticMutations_Tests.cs`), not restated here.

## Performance

- **Time Complexity:** O(n) over the variants, each a bounded mean-field iteration (GATK convergence threshold 0.001)
- **Space Complexity:** O(n)

## References

- Benjamin, D. et al. (2019). Calling Somatic SNVs and Indels with Mutect2. *bioRxiv* 861054; GATK `Mutect2`, `SomaticLikelihoodsEngine`, `SomaticGenotypingEngine.diploidAltLogOdds`, `M2ArgumentCollection` (`DEFAULT_EMISSION_LOG_10_ODDS = 3.0`, `DEFAULT_NORMAL_LOG_10_ODDS = 2.2`).
- Saunders, C. T. et al. (2012). Strelka: accurate somatic small-variant calling from sequenced tumor-normal sample pairs. *Bioinformatics* 28(14):1811-1817.

## See Also

[call_somatic_mutations](call_somatic_mutations.md), [mutect2_tumor_log10_odds](mutect2_tumor_log10_odds.md), [mutect2_normal_log10_odds](mutect2_normal_log10_odds.md)
