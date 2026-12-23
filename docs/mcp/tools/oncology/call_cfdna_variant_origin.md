# call_cfdna_variant_origin

Razavi 2019 source-of-origin call for plasma cfDNA variants.

## Overview

| Property | Value |
|----------|-------|
| **Server** | Oncology |
| **Tool Name** | `call_cfdna_variant_origin` |
| **Title** | Oncology — Call cfDNA Variant Origin |
| **Method ID** | `OncologyAnalyzer.CallCfDnaVariantOrigin` |
| **Backing C# member** | `Seqeron.Mcp.Oncology.Tools.OncologyTools.CallCfdnaVariantOrigin` |
| **Backing unit** | ONCO-CHIP-001 |
| **Version** | 1.0.0 |
| **Stability** | Alpha |
| **Annotations** | `readOnlyHint` true, `openWorldHint` false |

> Research-grade, alpha, not for clinical or diagnostic use.

## Description

Reproduces the `label_bio_source` decision of the MSK-GRAIL technical-validation study. The rules are applied in order: too little plasma depth (`LowDepth`), a white-blood-cell allele fraction in the germline range (`Germline`), a joint model that cannot separate plasma from blood (`WbcMatchedJoint`), a smoothed allele-fraction ratio that still favours the blood (`WbcMatchedRatio`), a plasma excess (`Somatic`), or none of these (`Ambiguous`).

The evidence behind the call is reported with it: `posterior` is P(AF_cfDNA >= k x AF_WBC | counts) of the joint model, `smoothedRatio` the add-2 smoothed plasma-to-blood allele-fraction ratio, and `wbcScore` the blood support AD_wbc / sqrt(AD_wbc + 2). `source` is the `bio_source` label the origin and any biopsy annotation imply, and `isWbcMatched` is true for the two WBC-matched origins.

`cfDnaOriginModel` selects the tumour-type preset: `breast_prostate` (the library default, fold 1.9 at allele frequency 0) or `lung` (fold 1.7). The name is matched case-insensitively.

## Core Documentation Reference

- MCP binding: [OncologyTools.CtdnaMrdChip.cs](../../../../src/Seqeron/Mcp/Seqeron.Mcp.Oncology/Tools/OncologyTools.CtdnaMrdChip.cs) (`OncologyTools.CallCfdnaVariantOrigin`)
- Library member: [OncologyAnalyzer.CtdnaMrdChip.cs](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Oncology/OncologyAnalyzer.CtdnaMrdChip.cs) (`OncologyAnalyzer.CallCfDnaVariantOrigin`)
- Algorithm doc: [Clonal_Hematopoiesis_Filtering.md](../../../algorithms/Oncology/Clonal_Hematopoiesis_Filtering.md)
- Evidence: [MCP-ONCO-001-Evidence.md](../../../Evidence/MCP-ONCO-001-Evidence.md), [ONCO-CHIP-001-Evidence.md](../../../Evidence/ONCO-CHIP-001-Evidence.md)
- TestSpec: [MCP-ONCO-001.md](../../../../tests/TestSpecs/MCP-ONCO-001.md) rows S028 / D028 (sourced values below are that row's oracle, carried over from the backing unit)

## Input Schema

| Parameter | Type | Required | Description |
|-----------|------|----------|-------------|
| `variants` | array | Yes | Paired plasma and matched white-blood-cell read counts per variant; no mutant count may exceed its depth. |
| `cfDnaOriginModel` | string | No | Origin-model preset, case-insensitive: breast_prostate (library default, fold 1.9 at allele frequency 0) or lung (fold 1.7). |

## Output Schema

| Field | Type | Description |
|-------|------|-------------|
| `calls` | array | One call per input count row, in input order. |

## Errors

| Code | Message |
|------|---------|
| 1001 | There cannot be more mutant reads than covering reads. |
| 1001 | Unknown cfDNA origin model; allowed names: breast_prostate, lung. |

An input that leaves the documented domain is rejected by the tool or by `Seqeron.Genomics.Oncology` as an `ArgumentException` / `FormatException`; the server's call-tool filter returns that exception's own message, verbatim and on its own, as a tool execution error (`isError: true`) rather than as a protocol error (Evidence `MCP-ONCO-001-Evidence.md` M7 / D-4).

This tool is **not** one of the `LimitationPolicy`-guarded calls of the server (those are the ONCO-MHC-001 and ONCO-IMMUNE-001 branches of `neoantigen` / `immune` tools), so it never returns the structured `structuredContent.error` limitation object and never depends on `SEQERON_LIMITATION_MODE`.

## Examples

### Example 1: Equal plasma and blood signal is WBC-matched

**User Prompt:**
> Where does a DNMT3A variant with 250/5000 in plasma and 240/5000 in blood come from?

**Expected Tool Call:**

```json
{
  "tool": "call_cfdna_variant_origin",
  "arguments": {
    "variants": [
      {
        "chromosome": "2",
        "position": 25234374,
        "referenceAllele": "C",
        "alternateAllele": "T",
        "gene": "DNMT3A",
        "cfDnaAltReads": 250,
        "cfDnaDepth": 5000,
        "wbcAltReads": 240,
        "wbcDepth": 5000
      }
    ]
  }
}
```

**Response:**

```json
{
  "calls": [
    {
      "counts": {
        "chromosome": "2",
        "position": 25234374,
        "referenceAllele": "C",
        "alternateAllele": "T",
        "gene": "DNMT3A",
        "cfDnaAltReads": 250,
        "cfDnaDepth": 5000,
        "wbcAltReads": 240,
        "wbcDepth": 5000
      },
      "origin": "WbcMatchedJoint",
      "posterior": 0.0,
      "smoothedRatio": 1.04132231404959,
      "wbcScore": 15.427784316797402,
      "source": "WbcMatched",
      "isWbcMatched": true
    }
  ]
}
```

TestSpec D028 (ONCO-CHIP-001 R1): the joint model cannot separate the two samples, so the posterior of a plasma excess is 0 and the variant is clonal haematopoiesis.

### Example 2: A plasma-only variant is somatic

**Expected Tool Call:**

```json
{
  "tool": "call_cfdna_variant_origin",
  "arguments": {
    "variants": [
      {
        "chromosome": "2",
        "position": 25234374,
        "referenceAllele": "C",
        "alternateAllele": "T",
        "gene": "DNMT3A",
        "cfDnaAltReads": 250,
        "cfDnaDepth": 5000,
        "wbcAltReads": 1,
        "wbcDepth": 5000
      }
    ]
  }
}
```

**Response:**

```json
{
  "calls": [
    {
      "counts": {
        "chromosome": "2",
        "position": 25234374,
        "referenceAllele": "C",
        "alternateAllele": "T",
        "gene": "DNMT3A",
        "cfDnaAltReads": 250,
        "cfDnaDepth": 5000,
        "wbcAltReads": 1,
        "wbcDepth": 5000
      },
      "origin": "Somatic",
      "posterior": 1.0,
      "smoothedRatio": 84.0,
      "wbcScore": 0.5773502691896258,
      "source": "UnknownSource",
      "isWbcMatched": false
    }
  ]
}
```

TestSpec D028 (ONCO-CHIP-001 R1): the plasma allele fraction is 84 times the blood's and the posterior is 1. Without biopsy evidence the bio_source label is Razavi's VUSo, `UnknownSource`.

## Performance

- **Time Complexity:** O(n)
- **Space Complexity:** O(n)

## References

- Razavi, P. et al. (2019). High-intensity sequencing reveals the sources of plasma circulating cell-free DNA variants. *Nature Medicine* 25(12):1928-1937.
- Bolton, K. L. et al. (2020). Cancer therapy shapes the fitness landscape of clonal hematopoiesis. *Nature Genetics* 52(11):1219-1226.

## See Also

- [cfdna_exceeds_wbc_probability](cfdna_exceeds_wbc_probability.md)
- [filter_chip](filter_chip.md)
- [call_variant_origin](call_variant_origin.md)
