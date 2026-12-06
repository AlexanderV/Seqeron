# general_gap_align

Pairwise alignment with an ARBITRARY gap-cost function (Waterman–Smith–Beyer 1976): the score of a gap of length k is gapScores[k-1], so concave (logarithmic, square-root), convex (quadratic), capped, step-wise or any other gap model can be used instead of linear/affine. Every maximal gap run is charged once (a run is never split), the model of Biopython PairwiseAligner with a callable gap_score (1.88, global and local: equal on 960 oracle pairs with 8 gap-function families). mode = global (Needleman–Wunsch), local (Smith–Waterman) or semi_global (free end gaps chosen by endGaps; default Fitting). gapScores are scores (<= 0 = penalty) for k = 1 .. max(length1, length2) (at least that many values; extra values are ignored); a value of -Infinity is not expressible in JSON, use a very large penalty. O(m·n·(m+n)) time: practical to a few hundred residues; a table that is linear or affine (gapScores[k-1] = w1 + (k-1)·e) is recognised and aligned with the O(m·n) linear/affine programs (same score). With matrix = BLOSUM62 | PAM250 | EDNAFULL residues are scored by that table instead of match/mismatch (protein or IUPAC DNA); exactScore is the real-valued score (score = rounded). Coordinates as global_align / local_align / semi_global_align. Limit: a non-affine gap function needs O(m*n) memory (33 bytes per cell) and O(m*n*(m+n)) time, so (len1+1)*(len2+1) above 4,000,000 cells (about 2,000 x 2,000) is rejected with a clear error; linear and affine functions are delegated to the linear-space programs and have no limit.

## Overview

| Property | Value |
|----------|-------|
| **Server** | Alignment |
| **Tool Name** | `general_gap_align` |
| **Method ID** | `SequenceAligner.GlobalAlignGeneralGap` |
| **Version** | 1.0.0 |
| **Stability** | Stable |

## Description

Pairwise alignment with an ARBITRARY gap-cost function (Waterman–Smith–Beyer 1976): the score of a gap of length k is gapScores[k-1], so concave (logarithmic, square-root), convex (quadratic), capped, step-wise or any other gap model can be used instead of linear/affine. Every maximal gap run is charged once (a run is never split), the model of Biopython PairwiseAligner with a callable gap_score (1.88, global and local: equal on 960 oracle pairs with 8 gap-function families). mode = global (Needleman–Wunsch), local (Smith–Waterman) or semi_global (free end gaps chosen by endGaps; default Fitting). gapScores are scores (<= 0 = penalty) for k = 1 .. max(length1, length2) (at least that many values; extra values are ignored); a value of -Infinity is not expressible in JSON, use a very large penalty. O(m·n·(m+n)) time: practical to a few hundred residues; a table that is linear or affine (gapScores[k-1] = w1 + (k-1)·e) is recognised and aligned with the O(m·n) linear/affine programs (same score). With matrix = BLOSUM62 | PAM250 | EDNAFULL residues are scored by that table instead of match/mismatch (protein or IUPAC DNA); exactScore is the real-valued score (score = rounded). Coordinates as global_align / local_align / semi_global_align. Limit: a non-affine gap function needs O(m*n) memory (33 bytes per cell) and O(m*n*(m+n)) time, so (len1+1)*(len2+1) above 4,000,000 cells (about 2,000 x 2,000) is rejected with a clear error; linear and affine functions are delegated to the linear-space programs and have no limit.

## Core Documentation Reference

- Source: [Seqeron.Genomics.Alignment/SequenceAligner.GeneralGap.cs#L89](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Alignment/SequenceAligner.GeneralGap.cs#L89)

## Input Schema

| Parameter | Type | Required | Description |
|-----------|------|----------|-------------|
| `sequence1` | string | Yes | First sequence (any letters - N, IUPAC, protein - uppercased internally). |
| `sequence2` | string | Yes | Second sequence (any letters, uppercased internally). |
| `gapScores` | number[] | Yes | Gap scores: gapScores[k-1] is the score of a gap of length k (negative = penalty), for k = 1 .. max(length1, length2) at least. |
| `mode` | string | No | Alignment mode: global, local or semi_global. (default: global) |
| `match` | integer | No | Score for matching base (ignored with matrix). (default: 1) |
| `mismatch` | integer | No | Score for mismatching base (ignored with matrix). (default: -1) |
| `matrix` | string | No | Optional substitution matrix: any built-in matrix by EMBOSS, NCBI or Biopython name - BLOSUM62, PAM250, EBLOSUM30 ... EBLOSUM90, EPAM10 ... EPAM500, BLASTP (BLOSUM62 with the residues U = selenocysteine, O = pyrrolysine and J = leucine / isoleucine, as blastp scores them), GONNET1992, JONES, DAYHOFF, MDM78, BENNER6 / 22 / 74, JOHNSON, RISLER, GENETIC, FENG, LEVIN, MCLACHLAN, RAO, STR (protein; the fractional ones are scored exactly) or EDNAFULL, EDNAMAT, EDNASIMPLE, ENUC.4.4, BLASTN, MEGABLAST, HOXD70, TRANS (IUPAC DNA); or THE TEXT of a matrix instead of a name: several lines in the NCBI / EMBOSS / Biopython data-file format (a header line of symbols, then one row per symbol: the symbol and its scores; # lines are comments; scores may be decimals). When given, match/mismatch are ignored, residues are scored by the published table (any protein or IUPAC symbol of the matrix; case-insensitive) and gapOpen/gapExtend may be fractional (the EMBOSS needle/water models: gapOpen = -(G - E), gapExtend = -E for -gapopen G -gapextend E). The result then also carries the real-valued exactScore. |
| `endGaps` | string | No | semi_global only: which end gaps are free, see semi_global_align (default 'Fitting'). |
| `format` | string | No | Optional output format; the alignment written in that format is returned in the result field 'formatted'. Biopython Bio.Align names: fasta, a2m, clustal, phylip, nexus, stockholm (byte for byte as Bio.Align.write; 'emboss:' + name selects the EMBOSS writer of the same name). EMBOSS -aformat names: pair, simple, srspair, srs, markx0, markx1, markx2, markx3, markx10, match, score, sam, tcoffee (two rows) and msf, mega, meganon, nexusnon, paup, paupnon, phylipnon, selex, treecon (any number of rows; EMBOSS prints the run date: now, UTC). Omit for no formatted text. This pairwise tool (it knows its sequences) also writes the alignment in the COORDINATE formats of Biopython 1.88 Alignment.format, byte for byte: bed (bed3 ... bed12), psl, chain, maf, sam (sam:md adds the MD tag), exonerate (exonerate:cigar), and the strings cigar (cigar:eqx = extended = / X; soft clips for the unaligned query), md (SAM MD tag) and cs (cs:long; minimap2 difference string). In those formats sequence1 is the target (reference) and sequence2 the query, except for the semi-global tools where sequence2 is the reference (target); the plain name sam is the Biopython SAM line (the EMBOSS one is 'emboss:sam'); a 'bio:' prefix forces the coordinate writer. |
| `names` | array of string | No | Optional names of the rows for the formatted output (default seq1, seq2, ...). |
| `trimEndGaps` | boolean | No | Coordinate formats (bed, psl, chain, maf, sam, exonerate, cigar, md, cs): drop the leading and trailing columns that have a gap in one row (the free end gaps of a semi-global result), so that the record starts and ends with an aligned pair (Biopython alignment[:, first:last]); false (default) keeps them as D / I blocks as Biopython's PairwiseAligner does (2D4M2D). |

## Output Schema

| Field | Type | Description |
|-------|------|-------------|
| `alignedSequence1` | string | Aligned sequence1 ('-' = gap). |
| `alignedSequence2` | string | Aligned sequence2 ('-' = gap). |
| `score` | integer | Optimal score (rounded half away from zero when fractional). |
| `alignmentType` | string | Global, Local or SemiGlobal. |
| `startPosition1` | integer | 0-based start of the aligned segment in sequence1 (-1 for an empty local result). |
| `startPosition2` | integer | 0-based start of the aligned segment in sequence2 (-1 for an empty local result). |
| `endPosition1` | integer | 0-based inclusive end in sequence1. |
| `endPosition2` | integer | 0-based inclusive end in sequence2. |
| `exactScore` | number | Real-valued score (equals score for integer scoring). |
| `formatted` | string | No | The alignment written in the requested format (null when format is omitted). |

## Errors

| Code | Message |
|------|---------|
| 1001 | Sequence is required (null). Any letters are accepted (N, IUPAC codes, protein); an empty string is accepted |

## Examples

### Example 1: Logarithmic (concave) gap cost: one long gap

**Tool Call:**
```json
{
  "tool": "general_gap_align",
  "arguments": {
    "sequence1": "AAAATTTT",
    "sequence2": "AAAACCCCTTTT",
    "gapScores": [
      -2.0,
      -4.0794415417,
      -5.295836866,
      -6.1588830834,
      -6.8283137373,
      -7.3752784077,
      -7.8377304472,
      -8.238324625,
      -8.591673732,
      -8.907755279,
      -9.1936858184,
      -9.4547199494
    ],
    "mode": "global",
    "match": 2,
    "mismatch": -3
  }
}
```

**Response:**
```json
{
  "alignedSequence1": "AAAA----TTTT",
  "alignedSequence2": "AAAACCCCTTTT",
  "score": 10,
  "alignmentType": "Global",
  "startPosition1": 0,
  "startPosition2": 0,
  "endPosition1": 7,
  "endPosition2": 11,
  "exactScore": 9.841116916640328
}
```

## Worked Example

With w(k) = -(2 + 3 ln k) the four inserted C's are one gap run: 8 matches x 2 = 16, minus w(4) = 2 + 3 ln 4 = 6.1589, so 9.841 (Biopython 1.88 `PairwiseAligner(gap_score=lambda pos, k: -(2 + 3 * log(k)))` gives 9.841116916640328; with the convex w(k) = -k^2 the optimum is 5 and no run of four is used).

## References

- Algorithm source: [Seqeron.Genomics.Alignment/SequenceAligner.GeneralGap.cs#L89](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Alignment/SequenceAligner.GeneralGap.cs#L89)
- Binding: [AlignmentTools.cs](../../../../src/Seqeron/Mcp/Seqeron.Mcp.Alignment/Tools/AlignmentTools.cs)
- Waterman MS, Smith TF, Beyer WA (1976) Some biological sequence metrics.
