# mrna_ivt_termination_signals

Find T7 premature-termination signals.

## Overview

| Property | Value |
|----------|-------|
| **Server** | MolTools |
| **Tool Name** | `mrna_ivt_termination_signals` |
| **Method ID** | `MrnaIvtTemplate.FindTerminationSignals` |
| **Version** | 1.0.0 |
| **Stability** | Experimental |

## Description

Finds stem-loop + U tract (Tphi type), the interrupted U tract UUUUCUUG (PTH type; Macdonald 1993/1994) and U-rich runs on a transcript in DNA spelling; A-, C- and G-runs are never signals. Stem and run thresholds are documented assumptions exposed as parameters. Start is 0-based, end exclusive.

Research-grade, alpha, not for clinical or diagnostic use.

## Core Documentation Reference

- Source: [MrnaIvtTemplate.cs#L213](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.MolTools/MrnaIvtTemplate.cs#L213)
- Algorithm doc: [Mrna_IVT_Template_Design](../../../algorithms/MolTools/Mrna_IVT_Template_Design.md)

## Input Schema

| Parameter | Type | Required | Description |
|-----------|------|----------|-------------|
| `transcript` | string | Yes | Transcript in DNA spelling (A, C, G, T). |
| `min_uracil_run` | integer | No | Minimum U run (default 6; assumption). |
| `min_stem_pairs` | integer | No | Minimum stem base pairs (default 6; assumption). |
| `max_stem_energy` | number | No | Maximum stem free energy, kcal/mol (default -10; assumption). |
| `max_gap_to_u_tract` | integer | No | Maximum gap between stem and U tract (default 10; assumption). |

## Output Schema

| Field | Type | Description |
|-------|------|-------------|
| `signals` | object[] | Signals {kind: StemLoopUTract | InterruptedUTract | UracilRun, start, end, stemFreeEnergy}. |

## Errors

| Code | Message |
|------|---------|
| 1001 | Transcript cannot be null or empty. |
| 1002 | Sequence must be DNA (A, C, G, T). |

## Examples

### Example 1

**User Prompt:**
> Does this transcript contain a T7 terminator? Eight U in a row.

**Expected Tool Call:**
```json
{"tool": "mrna_ivt_termination_signals", "arguments": {"transcript": "TTTTTTTT"}}
```

**Response (abridged):**
```json
{"signals": [{"kind": "UracilRun", "start": 0, "end": 8, "stemFreeEnergy": null}]}
```

## Performance

- **Time Complexity:** linear in the input size.

## See Also

- [mrna_ivt_template_check](mrna_ivt_template_check.md)
