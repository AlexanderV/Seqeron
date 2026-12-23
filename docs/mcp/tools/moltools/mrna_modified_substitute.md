# mrna_modified_substitute

Choose the positions of a modified nucleoside substitution.

## Overview

| Property | Value |
|----------|-------|
| **Server** | MolTools |
| **Tool Name** | `mrna_modified_substitute` |
| **Method ID** | `MrnaModifiedNucleosides.Substitute` |
| **Version** | 1.0.0 |
| **Stability** | Experimental |

## Description

Chooses the positions of an mRNA at which a modified nucleoside replaces its parent base: pseudouridine, m1Psi and 5moU replace U, m5C replaces C. fraction = 1 is full substitution (Kariko 2008), 0.25 / 0.5 are partial (Miles 2026); count = round-half-away(fraction x N), positions by a seeded shuffle, increasing, 0-based. Also returns the ViennaRNA-style text (P = Psi, 1 = m1Psi, ? = m5C; none for 5moU).

Research-grade, alpha, not for clinical or diagnostic use.

## Core Documentation Reference

- Source: [MrnaModifiedNucleosides.cs#L64](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.MolTools/MrnaModifiedNucleosides.cs#L64)
- Algorithm doc: [Mrna_Modified_Nucleosides](../../../algorithms/MolTools/Mrna_Modified_Nucleosides.md)

## Input Schema

| Parameter | Type | Required | Description |
|-----------|------|----------|-------------|
| `rna` | string | Yes | RNA sequence (DNA T read as U; case-insensitive). |
| `nucleoside` | string | No | pseudouridine | m1psi | m5c | 5mou (default pseudouridine). |
| `fraction` | number | No | Fraction of the parent bases to modify, 0..1 (default 1). |
| `seed` | integer | No | Seed of the partial-substitution shuffle (default 0). |

## Output Schema

| Field | Type | Description |
|-------|------|-------------|
| `nucleoside` | string | Nucleoside name. |
| `parentBase` | string | Parent base (U or C). |
| `positions` | integer[] | 0-based positions, increasing. |
| `modifiedText` | string | ViennaRNA-style text (P, 1, ?); null for 5moU. |
| `count` | integer | Number of modified positions. |

## Errors

| Code | Message |
|------|---------|
| 1001 | RNA cannot be null or empty. |
| 1002 | Unknown nucleoside 'X'. Expected: pseudouridine | m1psi | m5c | 5mou. |
| 1003 | The fraction of modified nucleosides must lie in [0, 1]. |

## Examples

### Example 1

**User Prompt:**
> Mark every uridine of GCAUACGGAAACGUAUGC as pseudouridine.

**Expected Tool Call:**
```json
{"tool": "mrna_modified_substitute", "arguments": {"rna": "GCAUACGGAAACGUAUGC"}}
```

**Response (abridged):**
```json
{"nucleoside": "Pseudouridine", "parentBase": "U", "positions": [3, 13, 15], "modifiedText": "GCAPACGGAAACGPAPGC", "count": 3}
```

## Performance

- **Time Complexity:** linear in the input size (plus the Turner evaluation / MFE for a missing dot_bracket).

## See Also

- [mrna_modified_free_energy](mrna_modified_free_energy.md)
- [mrna_modified_duplex_free_energy](mrna_modified_duplex_free_energy.md)
