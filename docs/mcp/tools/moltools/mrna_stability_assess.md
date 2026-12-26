# mrna_stability_assess

Stability and translation-efficiency assessment of an mRNA construct.

## Overview

| Property | Value |
|----------|-------|
| **Server** | MolTools |
| **Tool Name** | `mrna_stability_assess` |
| **Method ID** | `MrnaStability.AssessStability` |
| **Version** | 1.0.0 |
| **Stability** | Experimental |

## Description

Composite research assessment of an mRNA construct 5'UTR + CDS + 3'UTR: DegScore 2.1 of the whole construct summed over the CDS (est. in-solution half-life, mask_uridines = published pseudouridine mimic), the construct's unpaired profile (SUP, AUP, ensemble free energy, MFE structure) and the translation descriptors CAI (codon table), AUP_init,14 and GC fraction, reported separately (no composite score or threshold exists in the sources). The report lists its limitations: in-solution half-life of unmodified RNA, not in-cell; no 5'UTR ribosome-load model (no open parameter set); descriptors, not validated predictors; Turner-2004/NNDB engine, not EternaFold. O(N^3) in the construct length. Research-grade, alpha, not for clinical or diagnostic use.

## Core Documentation Reference

- Source: [MrnaStability.cs#L494](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.MolTools/MrnaStability.cs#L494)
- Algorithm doc: [Mrna_Stability](../../../algorithms/MolTools/Mrna_Stability.md)

## Input Schema

| Parameter | Type | Required | Description |
|-----------|------|----------|-------------|
| `cds` | string | Yes | Coding sequence (A, C, G, U/T; at least 14 nt: the AUP_init,14 window is its first 14 nucleotides). |
| `codon_usage` | CodonUsageTableInput | Yes | Codon usage of the host for CAI: preset id (EColiK12 | Yeast | Human) or inline custom table. |
| `utr5` | string | No | 5'UTR (optional). |
| `utr3` | string | No | 3'UTR (optional). |
| `mask_uridines` | boolean | No | Set the DegScore of every U to zero (published pseudouridine mimic; default false). |

## Output Schema

| Field | Type | Description |
|-------|------|-------------|
| `degScoreCds` | object | DegScore of the whole construct summed over the CDS range (same fields as mrna_degscore). |
| `unpaired` | object | Unpaired profile of the whole construct (same fields as mrna_unpaired_profile). |
| `translation` | object | cai, aupInit14, gcFraction, codonCount: separate descriptors, no composite score. |
| `limitations` | string[] | What the numbers are not (in-solution, unmodified RNA, no ribosome-load model, descriptors only). |

## Errors

| Code | Message |
|------|---------|
| 1001 | CDS cannot be null or empty. |
| 1002 | Unknown codon-usage preset / symbol outside A, C, G, U, T. |
| 1003 | CDS shorter than the 14-nt AUP_init,14 window. |

## Examples

### Example 1

**User Prompt:**
> Assess the stability of this short coding sequence for human expression.

**Expected Tool Call:**
```json
{"tool": "mrna_stability_assess", "arguments": {"cds": "AUGGCCAAAGGCUUCGAAGACCUGGGCAAGUACCUGAAGCAGGUGCACGAGAAAUGA", "codon_usage": {"Preset": "Human"}}}
```

**Response (abridged):**
```json
{"translation": {"codonCount": 19}}
```

## Performance

- **Time Complexity:** O(N^3) in the construct length (one fold of the whole construct serves the profile, DegScore and AUP_init,14).

## See Also

- [mrna_degscore](mrna_degscore.md)
- [mrna_unpaired_profile](mrna_unpaired_profile.md)
- [mrna_aup_init](mrna_aup_init.md)
