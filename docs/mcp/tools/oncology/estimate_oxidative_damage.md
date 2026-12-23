# estimate_oxidative_damage

Library-wide GIV scores from the read-1 and read-2 mpileups.

## Overview

| Property | Value |
|----------|-------|
| **Server** | Oncology (`Seqeron.Mcp.Oncology`) |
| **Tool Name** | `estimate_oxidative_damage` |
| **Title** | Oncology — Estimate Oxidative Damage |
| **Method ID** | `OncologyAnalyzer.EstimateDamage` |
| **Binding** | `OncologyTools.EstimateOxidativeDamage` |
| **Backing unit** | ONCO-ARTIFACT-001 |
| **Version** | 1.0.0 |
| **Stability** | Alpha |
| **Annotations** | `readOnlyHint: true`, `openWorldHint: false` |

## Description

Reproduces Ettwiller's `estimate_damage.pl`: the read-1 and read-2 mpileups of the same library are counted per substitution family, each family's count is turned into a frequency over the totals of its reference base, and the GIV of a family is its frequency over that of its reverse complement. The coverage window and the base-quality floor are the script's own options. TestSpec 5.5 sources the eight reported families A_A, C_A, C_C, C_T, G_A, G_G, G_T and T_T.

The result is research-grade, alpha, not for clinical or diagnostic use.

## Core Documentation Reference

- MCP binding: [OncologyTools.DriversArtifactsAnnotation.cs](../../../../src/Seqeron/Mcp/Seqeron.Mcp.Oncology/Tools/OncologyTools.DriversArtifactsAnnotation.cs) (`OncologyTools.EstimateOxidativeDamage`)
- Library source: [OncologyAnalyzer.DriversArtifactsAnnotation.cs](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Oncology/OncologyAnalyzer.DriversArtifactsAnnotation.cs) (`OncologyAnalyzer.EstimateDamage`)
- Evidence: [MCP-ONCO-001-Evidence.md](../../../Evidence/MCP-ONCO-001-Evidence.md)
- TestSpec: [MCP-ONCO-001.md](../../../../tests/TestSpecs/MCP-ONCO-001.md) (rows S086 / D086)

## Input Schema

| Parameter | Type | Required | Description |
|-----------|------|----------|-------------|
| `read1Mpileup` | string[] | Yes | mpileup lines of the first-in-pair reads, as produced by samtools mpileup -O -s. |
| `read2Mpileup` | string[] | Yes | mpileup lines of the second-in-pair reads, as produced by samtools mpileup -O -s. |
| `qualityScore` | integer | No | A base counts only if its Phred+33 quality is strictly above this (estimate_damage.pl --qualityscore); library default 30. |
| `minCoverageLimit` | integer | No | Smallest mpileup depth of a usable position (estimate_damage.pl --min_coverage_limit); library default 1, and must not exceed maxCoverageLimit. |
| `maxCoverageLimit` | integer | No | Largest mpileup depth of a usable position (estimate_damage.pl --max_coverage_limit); library default 100. |
| `excludeSoftMaskedReference` | boolean | No | true (default): skip lower-case (soft-masked) reference positions, as estimate_damage.pl --soft_masked 1 does. |

## Output Schema

| Field | Type | Description |
|-------|------|-------------|
| `estimates` | object[] | One row per substitution family, in the reference tool's order. |

## Errors

Input validation and library-contract failures reach the model as a tool execution error
(`isError: true`) carrying the exception message verbatim, as the call-tool filter of
`ToolErrorMessages` specifies (Evidence M7).

| Code | Message |
|------|---------|
| 1001 | Null mpileup array; an inverted coverage window (minCoverageLimit above maxCoverageLimit); a malformed mpileup line. |

This tool has no guarded (`LimitationPolicy`) branch: the structured
`structuredContent.error.code = "limitation"` payload is raised only by the ONCO-MHC-001 and
ONCO-IMMUNE-001 tools of this server (Evidence "Limitation-error contract").

## Examples

### Example 1: Two mpileup positions — field layout (TestSpec 5.5: eight families)

**User Prompt:**
> Estimate the oxidative damage of this library from its two mpileups.

**Expected Tool Call:**

```json
{
  "tool": "estimate_oxidative_damage",
  "arguments": {
    "read1Mpileup": ["chr1\t100\tG\t4\t.,T.\tIIII", "chr1\t101\tC\t4\t....\tIIII"],
    "read2Mpileup": ["chr1\t100\tG\t4\t....\tIIII", "chr1\t101\tC\t4\t....\tIIII"],
    "maxCoverageLimit": 100
  }
}
```

**Response:**

```json
{
  "estimates": [
    {
      "referenceBase": "G",
      "readBase": "T",
      "variantType": "G_T",
      "count": 1,
      "frequency": 0.25,
      "givScore": null
    }
  ]
}
```

Abridged and illustrative: the row layout is exact, the numbers depend on the pileups. The sourced oracle — the eight families A_A, C_A, C_C, C_T, G_A, G_G, G_T, T_T of `estimate_damage.pl` — is pinned in TestSpec 5.5, not on this page.

## Performance

- **Time Complexity:** O(positions x depth)
- **Space Complexity:** O(1) per family (16 families at most)

## References

- Ettwiller lab, Damage-estimator `estimate_damage.pl` (Chen et al. 2017).
- Chen, L. et al. (2017). DNA damage is a pervasive cause of sequencing errors, directly confounding variant identification. *Science* 355(6326):752-756.

## See Also

- [giv_score](giv_score.md), [classify_artifact](classify_artifact.md)
