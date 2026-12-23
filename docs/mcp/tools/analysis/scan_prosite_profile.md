# scan_prosite_profile

Search a sequence with one PROSITE generalized profile supplied as text.

## Overview

| Property | Value |
|----------|-------|
| **Server** | Analysis |
| **Tool Name** | `scan_prosite_profile` |
| **Method ID** | `ProteinMotifFinder.ReadPrositeProfile` |
| **Version** | 1.0.0 |
| **Stability** | Stable |

## Description

Reads one profile (the text of a pftools `.prf` file, or a `MATRIX` entry copied from `prosite.dat`) and aligns it to the
sequence with `PrositeProfile.FindMatches`, which follows `pfsearch` / `pfscan` 2.3: all disjoint matches at or above the
cut-off, with raw score, normalized score, cut-off level and alignment in PSA format. Only the `MA` lines are needed;
`ID`, `AC`, `DE` and the closing `//` are read when present. Exactly one profile per call.

- Without options the matches are those of cut-off level 0. `level=-1` also reports weak matches; `rawCutOff` selects by
  raw score instead. `rawCutOff` = -2147483648 with `bestOnly` gives the best match whatever its score (`pfscan -a`); its
  `level` is null when it reaches no cut-off.
- No ps_scan post-processing: `PP` rules relate matches of several profiles; use
  [scan_prosite_database](scan_prosite_database.md) for them.
- `start`/`end` are 0-based inclusive (pfsearch prints 1-based positions). Characters outside the profile alphabet score as
  unknown residues; pfsearch deletes non-letters, this tool keeps them so that positions refer to your string.
- PROSITE profiles are CC BY-NC-ND 4.0 and are not bundled.

## Core Documentation Reference

- Source: [ProteinMotifFinder.PrositeProfiles.cs#L87](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Analysis/ProteinMotifFinder.PrositeProfiles.cs#L87)
- Algorithm: [PROSITE_Pattern_Matching.md](../../../algorithms/ProteinMotif/PROSITE_Pattern_Matching.md)

## Input Schema

| Parameter | Type | Required | Description |
|-----------|------|----------|-------------|
| `sequence` | string | Yes | Sequence to search, in the alphabet of the profile (usually protein). |
| `profileText` | string | Yes | Text of one profile entry: its MA lines (content from column 6), with ID/AC/DE lines and the closing // if present. |
| `level` | integer | No | pfscan -C: cut-off level whose score selects the matches (default 0; -1 adds weak matches in PROSITE profiles). |
| `normalizationMode` | integer | No | pfsearch -M: normalization mode to use; it needs a cut-off at level 0. Default: the one with the highest priority. |
| `useRawScores` | boolean | No | pfscan -r: use raw scores; matches get no normalized score (default false). |
| `bestOnly` | boolean | No | pfsearch -u: report only the best match (default false). |
| `rawCutOff` | integer | No | pfsearch -C with an integer: select matches with at least this raw score instead of using level. |

## Output Schema

| Field | Type | Description |
|-------|------|-------------|
| `accession` | string | AC of the entry; empty when absent |
| `id` | string | ID of the entry; empty when absent |
| `description` | string | DE lines |
| `profileLength` | integer | Number of match positions |
| `circular` | boolean | TOPOLOGY=CIRCULAR |
| `matches` | array | Matches by start position |

Each match: `{ start, end, sequence, rawScore, normalizedScore, level, levelText, profileStart, profileEnd, alignment }`.

## Errors

| Code | Message |
|------|---------|
| 1001 | Sequence cannot be null or empty |
| 1002 | profileText cannot be null or empty |
| 1003 | No profile entry, more than one, or malformed profile syntax |
| 1004 | The profile has no normalization mode with that number and a cut-off at level 0 |

## Examples

### A three-position profile

**Expected tool call:**

```json
{
  "tool": "scan_prosite_profile",
  "arguments": {
    "sequence": "DDWCWDD",
    "profileText": "MA   /GENERAL_SPEC: ALPHABET='CDW'; LENGTH=3;\nMA   /DISJOINT: DEFINITION=PROTECT; N1=1; N2=3;\nMA   /NORMALIZATION: MODE=1; FUNCTION=LINEAR; R1=0.5; R2=0.03; TEXT='-LogE';\nMA   /CUT_OFF: LEVEL=0; SCORE=250; N_SCORE=8.0; MODE=1; TEXT='!';\nMA   /DEFAULT: M0=-50; D=-200; I=-200; B1=-200; E1=-200;\nMA   /I: B1=0;\nMA   /M: SY='W'; M=-50,-50,100;\nMA   /M: SY='C'; M=100,-50,-50;\nMA   /M: SY='W'; M=-50,-50,100;\nMA   /I: E1=0;"
  }
}
```

**Response** (as `pfsearch -f -x -z -l`, positions minus 1):

```json
{
  "profileLength": 3,
  "circular": false,
  "matches": [
    { "start": 2, "end": 4, "sequence": "WCW", "rawScore": 300, "normalizedScore": 9.5, "level": 0, "levelText": "!",
      "profileStart": 1, "profileEnd": 3, "alignment": "WCW" }
  ]
}
```
