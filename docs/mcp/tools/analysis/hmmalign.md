# hmmalign

Align protein sequences to a HMMER3 profile HMM.

## Overview

| Property | Value |
|----------|-------|
| **Server** | Analysis |
| **Tool Name** | `hmmalign` |
| **Method ID** | `Plan7ProfileHmm.AlignSequence` |
| **Version** | 1.0.0 |
| **Stability** | Stable |

## Description

Computes, for every sequence you supply, the alignment that the `hmmalign` program of HMMER 3.4 computes for it: the whole
sequence against the profile (unihit local), posterior decoding and optimal-accuracy alignment. The result is per sequence;
no multiple-alignment file is produced, and the `--mapali` and `--trim` options have no counterpart.

- There is no score and no threshold: a sequence unrelated to the family still gets an alignment (with low posterior codes).
  Use [hmmsearch](hmmsearch.md) to decide whether a sequence belongs to the family and to find several domains.
- At most one pass through the profile: of several copies of a domain the path covers one, or one path runs across them.
- `matchColumns` of all sequences have the profile length, so they stack into a match-column alignment.
- Residues outside `alignmentStart`..`alignmentEnd` are unaligned flanks. Coordinates are **1-based inclusive**.
- The text must hold exactly one profile, as `hmmalign` requires.
- A sequence that no path can emit (for example only `*`) has no `alignment` (`hmmalign` itself aborts on it).
  Characters outside the amino-acid alphabet score as unknown residues and show as `X` (`hmmalign` rejects such a file).

## Core Documentation Reference

- Source: [Plan7ProfileHmm.DomainAlignment.cs#L121](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Analysis/Plan7ProfileHmm.DomainAlignment.cs#L121)

## Input Schema

| Parameter | Type | Required | Description |
|-----------|------|----------|-------------|
| `hmmText` | string | Yes | Text of a HMMER3 ASCII profile file (formats 3/a to 3/f, amino acids) holding exactly one profile |
| `sequences` | array | Yes | Protein sequences to align: `{ name, sequence }` |

## Output Schema

| Field | Type | Description |
|-------|------|-------------|
| `name`, `accession`, `description`, `length` | | The profile; `length` is its number of match states |
| `sequences` | array | One entry per input sequence, in input order: `{ name, alignment }`; `alignment` is absent when no path can emit the sequence |
| `sequences[].alignment.alignmentStart` / `alignmentEnd` | integer | Sequence positions of the first and last match state |
| `sequences[].alignment.hmmFrom` / `hmmTo` | integer | Profile positions of the first and last match state |
| `sequences[].alignment.statePath` | string | M, I or D per alignment column |
| `sequences[].alignment.alignedTarget` | string | Residue per column (lower case for I, `-` for D) |
| `sequences[].alignment.posteriorProbabilities` | string | `#=GR PP` code per column (`0`-`9`, `*`; `.` for D) |
| `sequences[].alignment.matchColumns` | string | One character per profile position: the residue aligned to that match state, or `-` |

## Errors

| Code | Message |
|------|---------|
| 1001 | Profile text cannot be null or empty |
| 1002 | At least one sequence is required |
| 1003 | Sequences cannot be null or empty |
| 1004 | The profile text must hold exactly one profile |
| 1005 | The text is not a valid HMMER3 amino-acid profile |

## Examples

### Example 1: Pfam SH3 alignment of two sequences

**User Prompt:**
> Align these two sequences to the SH3 family.

**Expected Tool Call:**
```json
{"tool": "hmmalign", "arguments": {"hmmText": "HMMER3/f [3.3 | Nov 2019]\nNAME  SH3_1\n...\n//\n", "sequences": [{"name": "SRC_SH3", "sequence": "TFVALYDYESRTETDLSFKKGERLQIVNNTEGDWWLAHSLSTGQTGYIPSNYVAP"}, {"name": "insert", "sequence": "MKKTFVALYDYESRTETDLSFKKGERLQIVGGGGGGNNTEGDWWLAHSLSTGQTGYIPSNYVAPMKK"}]}}
```

**Response:**
```json
{
  "name": "SH3_1",
  "accession": "PF00018.35",
  "description": "SH3 domain",
  "length": 48,
  "sequences": [
    {
      "name": "SRC_SH3",
      "alignment": {
        "alignmentStart": 3,
        "alignmentEnd": 50,
        "hmmFrom": 1,
        "hmmTo": 48,
        "statePath": "MMMMMMMMMMMMMMMMMMMMMMMMMMMMMMMMMMMMMMMMMMMMMMMM",
        "alignedTarget": "VALYDYESRTETDLSFKKGERLQIVNNTEGDWWLAHSLSTGQTGYIPS",
        "posteriorProbabilities": "7**********************************************8",
        "matchColumns": "VALYDYESRTETDLSFKKGERLQIVNNTEGDWWLAHSLSTGQTGYIPS"
      }
    },
    {
      "name": "insert",
      "alignment": {
        "alignmentStart": 6,
        "alignmentEnd": 59,
        "hmmFrom": 1,
        "hmmTo": 48,
        "statePath": "MMMMMMMMMMMMMMMMMMMMMMMMMIIIIIIMMMMMMMMMMMMMMMMMMMMMMM",
        "alignedTarget": "VALYDYESRTETDLSFKKGERLQIVggggggNNTEGDWWLAHSLSTGQTGYIPS",
        "posteriorProbabilities": "7************************66666556777*****************8",
        "matchColumns": "VALYDYESRTETDLSFKKGERLQIVNNTEGDWWLAHSLSTGQTGYIPS"
      }
    }
  ]
}
```
`hmmText` is the complete profile file (PF00018); it is shortened here.

### Example 2: Fragment and a sequence without residues

**User Prompt:**
> Where does this fragment fall in the SH3 profile?

**Expected Tool Call:**
```json
{"tool": "hmmalign", "arguments": {"hmmText": "HMMER3/f [3.3 | Nov 2019]\nNAME  SH3_1\n...\n//\n", "sequences": [{"name": "fragment", "sequence": "GDWWLAHSLSTGQTGY"}, {"name": "stop_only", "sequence": "***"}]}}
```

**Response:**
```json
{
  "name": "SH3_1",
  "accession": "PF00018.35",
  "description": "SH3 domain",
  "length": 48,
  "sequences": [
    {
      "name": "fragment",
      "alignment": {
        "alignmentStart": 2,
        "alignmentEnd": 16,
        "hmmFrom": 31,
        "hmmTo": 45,
        "statePath": "MMMMMMMMMMMMMMM",
        "alignedTarget": "DWWLAHSLSTGQTGY",
        "posteriorProbabilities": "8*************8",
        "matchColumns": "------------------------------DWWLAHSLSTGQTGY---"
      }
    },
    {
      "name": "stop_only"
    }
  ]
}
```

## Performance

- **Time Complexity:** O(n · M) per sequence of length n and a profile of length M.
- **Space Complexity:** O(n · M).

## See Also

- [hmmsearch](hmmsearch.md) — search sequences with profiles
- [find_protein_domains_hmm](find_protein_domains_hmm.md) — the bundled SH3, PDZ and WD40 profiles
