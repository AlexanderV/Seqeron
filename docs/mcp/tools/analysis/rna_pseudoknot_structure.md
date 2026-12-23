# rna_pseudoknot_structure

MFE RNA structure that may contain canonical H-type pseudoknots (pknotsRG class).

## Overview

| Property | Value |
|----------|-------|
| **Server** | Analysis |
| **Tool Name** | `rna_pseudoknot_structure` |
| **Method ID** | `RnaSecondaryStructure.PredictStructurePseudoknotRecursive` |
| **Version** | 1.1.0 |
| **Stability** | Stable |

## Description

Exact optimum of the Reeder & Giegerich (2004) canonical simple recursive pseudoknot grammar (class csr-PK) over the
shared Turner 2004 / ViennaRNA d2 model: crossing helices a·a' / b·b' chosen as in pknotsRG-mfe (minimum-energy helix of an
outer pair, optionally with one 1-nt bulge: relaxed csr-PK, `relaxedHelices`, default true) with three loops
u, v, w, pseudoknot initiation 9.0, 0.3 kcal/mol per unpaired knot-loop nucleotide, 6.0 for a knot used as a multiloop or
knot-loop component. `allowNestedKnots = false` allows at most one knot, in the exterior loop, with pseudoknot-free
loops (this mode calls `RnaSecondaryStructure.PredictStructurePseudoknot`); `true` (default) allows several knots, knots in multiloops and knots in knot loops
(`RnaSecondaryStructure.PredictStructurePseudoknotRecursive`). The result is never above the
pseudoknot-free MFE (`rna_mfe_structure`) and equals it when no knot pays off. O(n^4) time, O(n^2) space.
Details, deviations from pknotsRG (Turner 2004 instead of Turner 1999 parameters; exact helix energies in one corner) and the
oracle: [Pseudoknot_Prediction.md](../../../algorithms/RnaStructure/Pseudoknot_Prediction.md),
[Pseudoknot_Prediction_Recursive.md](../../../algorithms/RnaStructure/Pseudoknot_Prediction_Recursive.md).

## Core Documentation Reference

- Source: [RnaSecondaryStructure.Pseudoknot.cs#L99](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Analysis/RnaSecondaryStructure.Pseudoknot.cs#L99) (`PredictStructurePseudoknotRecursive`; `PredictStructurePseudoknot` at L79)

## Input Schema

| Parameter | Type | Required | Description |
|-----------|------|----------|-------------|
| `rnaSequence` | string | Yes | RNA sequence; T read as U, case-insensitive; other characters never pair |
| `allowNestedKnots` | boolean | No | `true` (default) full recursive grammar; `false` at most one knot in the exterior loop |
| `minLoopSize` | integer | No | Minimum hairpin loop size (default 3; values < 3 behave as 3) |
| `temperature` | number | No | Kelvin (default 310.15); Turner terms rescaled with their enthalpies; pseudoknot constants are temperature independent |
| `relaxedHelices` | boolean | No | `true` (default, as pknotsRG-mfe): knot helices may contain one 1-nt bulge; `false`: strict bulge-free csr-PK |

## Output Schema

| Field | Type | Description |
|-------|------|-------------|
| `sequence` | string | Upper-cased sequence (T → U) |
| `dotBracket` | string | Structure; crossing helices on further bracket families (`[]`, `{}`, ...) |
| `basePairs` | array | Base pairs (0-based, sorted) |
| `freeEnergy` | number | ΔG (kcal/mol) |
| `hasPseudoknot` | boolean | The pair set contains a crossing pair |

## Errors

| Code | Message | When |
|------|---------|------|
| 1001 | Sequence cannot be null or empty | the sequence is null or empty |
| 1002 | Temperature must be a positive finite number (Kelvin). | temperature <= 0, NaN or infinite |
| 1001 | The input is too long for this quadratic-memory computation: a {rows} × {width} table exceeds the largest array ({max} elements). | sequence longer than 46340 nt (inputs in which no two bases can pair return without building the table) |

## Examples

```json
{ "tool": "rna_pseudoknot_structure", "arguments": { "rnaSequence": "GGGGAACCCCAACCCCAAGGGG" } }
```
→ `((((..[[[[..))))..]]]]`, −13.56, `hasPseudoknot: true` (plain MFE −7.84).

```json
{ "tool": "rna_pseudoknot_structure", "arguments": { "rnaSequence": "CCAGGGCCUCCGGAUAGG" } }
```
→ `((.((.[[[))))..]]]` (a 1-nt bulge in helix a), −3.07; with `"relaxedHelices": false` → no knot, −2.08.

## See Also

- [rna_mfe_structure](rna_mfe_structure.md) — pseudoknot-free optimum
- [detect_pseudoknots](detect_pseudoknots.md), [pseudoknot_orders](pseudoknot_orders.md)
