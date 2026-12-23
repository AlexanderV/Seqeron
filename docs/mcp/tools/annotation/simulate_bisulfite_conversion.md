# simulate_bisulfite_conversion

Simulate in-silico sodium-bisulfite conversion of a DNA strand.

## Overview

| Property | Value |
|----------|-------|
| **Server** | Annotation |
| **Tool Name** | `simulate_bisulfite_conversion` |
| **Method ID** | `EpigeneticsAnalyzer.SimulateBisulfiteConversion` |
| **Version** | 1.0.0 |
| **Stability** | Stable |

## Description

Models bisulfite treatment (Frommer et al. 1992): unmethylated cytosines are deaminated to uracil, which
reads and amplifies as thymine, while 5-methylcytosines are non-reactive and remain cytosines. Each
unprotected `C`/`c` is replaced with `T`/`t` (case preserved); cytosines whose 0-based index is listed in
`methylatedPositions` stay cytosines; all non-cytosine bases pass through unchanged. Only the supplied
strand is converted (the protocol is strand-specific). The result has the same length as the input.

With `reverseStrand` the bottom strand is converted and shown in forward-reference orientation (forward `G`/`g` → `A`/`a`,
protected indices = forward index of the opposite `G`), i.e. what a Bismark `GA` read of the converted bottom strand looks like.
With `nonConversionRate` > 0 conversion is incomplete: each unprotected cytosine escapes (stays `C`, reads as methylated) with that
probability. With `methylatedConversionRate` > 0 each protected (5-methyl)cytosine is over-converted to `T` with that probability
(the ideal protocol leaves 5mC intact; the rate is the caller's). **Determinism contract:** the stream is
`new Random(seed)`, scanned from index 0. With `methylatedConversionRate` = 0 each unprotected cytosine consumes exactly one
`NextDouble()` `u` and escapes iff `u < nonConversionRate`; protected cytosines and other bases consume none; both rates 0 draw
nothing. With `methylatedConversionRate` > 0 every target cytosine, protected or not, consumes one draw (a protected one converts iff
`u < methylatedConversionRate`). Equal arguments (and seed) always give the same string.

## Core Documentation Reference

- Source: [EpigeneticsAnalyzer.cs#L648](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Annotation/EpigeneticsAnalyzer.cs#L648)

## Input Schema

| Parameter | Type | Required | Description |
|-----------|------|----------|-------------|
| `sequence` | string | Yes | Nucleotide sequence (min length: 1) |
| `methylatedPositions` | integer[] \| null | No | 0-based indices of protected cytosines; null = fully unmethylated (bottom strand: forward index of the opposite G) |
| `reverseStrand` | boolean | No (default false) | Convert the bottom strand (forward G → A) instead of the top strand (C → T) |
| `nonConversionRate` | number | No (default 0) | Probability in [0, 1] that an unprotected cytosine escapes conversion |
| `seed` | integer | No (default 0) | Seed of the random stream used when a conversion rate is > 0 |
| `methylatedConversionRate` | number | No (default 0) | Probability in [0, 1] that a protected cytosine is converted anyway |

## Output Schema

| Field | Type | Description |
|-------|------|-------------|
| `converted` | string | Bisulfite-converted strand (same length as input) |

## Errors

| Code | Message |
|------|---------|
| 1001 | Sequence cannot be null or empty |
| 1003 | `nonConversionRate` or `methylatedConversionRate` outside [0, 1] |

## Examples

### Example 1: Fully unmethylated

**User Prompt:**
> Bisulfite-convert ACGCGT with no methylation.

**Response:**
```json
{ "converted": "ATGTGT" }
```

Both cytosines (indices 1 and 3) convert to thymine.

### Example 2: Protecting a methylated cytosine

```json
{ "tool": "simulate_bisulfite_conversion", "arguments": { "sequence": "ACGCGT", "methylatedPositions": [1] } }
```

**Response:**
```json
{ "converted": "ACGTGT" }
```

The protected C at index 1 survives; the C at index 3 still converts.

### Example 3: Bottom strand

```json
{ "tool": "simulate_bisulfite_conversion", "arguments": { "sequence": "ACGTCGAA", "reverseStrand": true } }
```

**Response:** `{ "converted": "ACATCAAA" }` — the forward `G`s at 2 and 5 are the bottom-strand cytosines and convert to `A`.

## Performance

- **Time Complexity:** O(n) where n is sequence length (one random draw per unprotected cytosine with `nonConversionRate` > 0)
- **Space Complexity:** O(n)

## See Also

- [methylation_from_bisulfite](methylation_from_bisulfite.md) — call methylation levels from bisulfite reads
- [find_methylation_sites](find_methylation_sites.md) — candidate methylation contexts
