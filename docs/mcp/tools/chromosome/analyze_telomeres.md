# analyze_telomeres

Analyze 5'/3' telomere repeat tracts on a chromosome sequence.

## Overview

| Property | Value |
|----------|-------|
| **Server** | Chromosome |
| **Tool Name** | `analyze_telomeres` |
| **Method ID** | `ChromosomeAnalyzer.AnalyzeTelomeres` |
| **Version** | 1.0.0 |
| **Stability** | Stable |

## Description

Scans the two chromosome ends for telomeric repeats. The 3' end is matched against the repeat unit
(`TTAGGG` by default); the 5' end is matched against its reverse complement (`CCCTAA`). As in
`seqtk telo`, every k-mer that is a rotation of the unit scores +1 and every other one −`penalty`; the
tract ends at the maximal score, and the scan stops once the score is more than `maxDrop` below it. A
telomere is "present" when its length ≥ `minTelomereLength`. The result is "critically short" when any
measured tract (length > 0) is shorter than `criticalLength`, also one too short to be present.

## Core Documentation Reference

- Source: [ChromosomeAnalyzer.cs#L514](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Chromosome/ChromosomeAnalyzer.cs#L514)

## Input Schema

| Parameter | Type | Required | Description |
|-----------|------|----------|-------------|
| `chromosomeName` | string | Yes | Chromosome name (echoed in result). |
| `sequence` | string | Yes | Chromosome nucleotide sequence. |
| `telomereRepeat` | string | No | Repeat unit (default `TTAGGG`). |
| `searchLength` | integer | No | End-region search length in bp (default 10000, > 0). |
| `minTelomereLength` | integer | No | Minimum length to call a telomere present (default 300, as teloscope). |
| `criticalLength` | integer | No | A tract shorter than this is critically short (default 3000; human blood studies count telomeres below 3 kb as short). |
| `penalty` | integer | No | Score penalty of a non-repeat k-mer (default 1, ≥ 0). |
| `maxDrop` | integer | No | Allowed drop below the maximal score (default 2000, ≥ 0). |
| `variantRepeats` | string[] | No | Variant units that count as the repeat, same length, e.g. `TCAGGG`, `TGAGGG`, `TTGGGG` (default none). |

## Output Schema

| Field | Type | Description |
|-------|------|-------------|
| `chromosome` | string | Echoed name. |
| `has5PrimeTelomere` / `has3PrimeTelomere` | boolean | Telomere present at each end. |
| `telomereLength5Prime` / `telomereLength3Prime` | integer | Tract length in bp. |
| `repeatPurity5Prime` / `repeatPurity3Prime` | number | Fraction of scored positions in the tract that are repeat k-mers. |
| `isCriticallyShort` | boolean | True when a measured tract is below `criticalLength`. |

## Errors

| Code | Message |
|------|---------|
| 1001 | Sequence cannot be null or empty |
| 1002 | Chromosome name cannot be null or empty |
| 1003 | Telomere repeat cannot be null or empty |
| 1004 | Search length must be positive |
| 1005 | Penalty cannot be negative |
| 1006 | Maximum drop cannot be negative |

## Examples

### Example 1: Pure 3' TTAGGG tract (600 bp)

**Tool Call:**
```json
{
  "tool": "analyze_telomeres",
  "arguments": {
    "chromosomeName": "chrT",
    "sequence": "TTAGGGTTAGGGTTAGGGTTAGGGTTAGGGTTAGGGTTAGGGTTAGGGTTAGGGTTAGGGTTAGGGTTAGGGTTAGGGTTAGGGTTAGGGTTAGGGTTAGGGTTAGGGTTAGGGTTAGGGTTAGGGTTAGGGTTAGGGTTAGGGTTAGGGTTAGGGTTAGGGTTAGGGTTAGGGTTAGGGTTAGGGTTAGGGTTAGGGTTAGGGTTAGGGTTAGGGTTAGGGTTAGGGTTAGGGTTAGGGTTAGGGTTAGGGTTAGGGTTAGGGTTAGGGTTAGGGTTAGGGTTAGGGTTAGGGTTAGGGTTAGGGTTAGGGTTAGGGTTAGGGTTAGGGTTAGGGTTAGGGTTAGGGTTAGGGTTAGGGTTAGGGTTAGGGTTAGGGTTAGGGTTAGGGTTAGGGTTAGGGTTAGGGTTAGGGTTAGGGTTAGGGTTAGGGTTAGGGTTAGGGTTAGGGTTAGGGTTAGGGTTAGGGTTAGGGTTAGGGTTAGGGTTAGGGTTAGGGTTAGGGTTAGGGTTAGGGTTAGGGTTAGGGTTAGGGTTAGGGTTAGGGTTAGGGTTAGGGTTAGGGTTAGGGTTAGGGTTAGGGTTAGGGTTAGGGTTAGGG"
  }
}
```

**Response:**
```json
{
  "chromosome": "chrT",
  "has5PrimeTelomere": false,
  "telomereLength5Prime": 0,
  "has3PrimeTelomere": true,
  "telomereLength3Prime": 600,
  "repeatPurity5Prime": 0,
  "repeatPurity3Prime": 1,
  "isCriticallyShort": true
}
```

### Example 2: No telomere

**Tool Call:**
```json
{"tool": "analyze_telomeres", "arguments": {"chromosomeName": "chr1", "sequence": "ACGTACGTACGTACGTACGT"}}
```

**Response:**
```json
{
  "chromosome": "chr1",
  "has5PrimeTelomere": false,
  "telomereLength5Prime": 0,
  "has3PrimeTelomere": false,
  "telomereLength3Prime": 0,
  "repeatPurity5Prime": 0,
  "repeatPurity3Prime": 0,
  "isCriticallyShort": false
}
```

## References

- [ChromosomeAnalyzer.AnalyzeTelomeres](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Chromosome/ChromosomeAnalyzer.cs#L514)
