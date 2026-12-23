# mrna_ivt_find_promoters

Find T7 promoter cores on both strands.

## Overview

| Property | Value |
|----------|-------|
| **Server** | MolTools |
| **Tool Name** | `mrna_ivt_find_promoters` |
| **Method ID** | `MrnaIvtTemplate.FindT7Promoters` |
| **Version** | 1.0.0 |
| **Stability** | Experimental |

## Description

Finds the T7 promoter core TAATACGACTCACTATAG (-17..+1; RefSeq NC_001604.1) on both strands of an IVT template with at most max_mismatches differences. Coordinates are 0-based on the supplied strand; transcriptionStart is the index of +1 (forward hit: start + 17; for a reverse-strand hit the transcript runs towards lower indices).

Research-grade, alpha, not for clinical or diagnostic use.

## Core Documentation Reference

- Source: [MrnaIvtTemplate.cs#L119](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.MolTools/MrnaIvtTemplate.cs#L119)
- Algorithm doc: [Mrna_IVT_Template_Design](../../../algorithms/MolTools/Mrna_IVT_Template_Design.md)

## Input Schema

| Parameter | Type | Required | Description |
|-----------|------|----------|-------------|
| `template` | string | Yes | Template DNA (A, C, G, T; case-insensitive; U rejected). |
| `max_mismatches` | integer | No | Maximum mismatches, 0..18 (default 0). |

## Output Schema

| Field | Type | Description |
|-------|------|-------------|
| `promoters` | object[] | Hits {start, transcriptionStart, isForwardStrand, matched, mismatches}. |

## Errors

| Code | Message |
|------|---------|
| 1001 | Template cannot be null or empty. |
| 1002 | Sequence must be DNA (A, C, G, T). |
| 1003 | maxMismatches outside 0..18. |

## Examples

### Example 1

**User Prompt:**
> Where is the T7 promoter in this template?

**Expected Tool Call:**
```json
{"tool": "mrna_ivt_find_promoters", "arguments": {"template": "TAATACGACTCACTATAGGGAGA"}}
```

**Response (abridged):**
```json
{"promoters": [{"start": 0, "transcriptionStart": 17, "isForwardStrand": true, "matched": "TAATACGACTCACTATAG", "mismatches": 0}]}
```

## Performance

- **Time Complexity:** linear in the input size.

## See Also

- [mrna_ivt_template_check](mrna_ivt_template_check.md)
