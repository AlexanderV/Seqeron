# Overlap Alignment (Gapped Ends-Free Alignment and EMBOSS Matrices)

| Field | Value |
|-------|-------|
| Algorithm Group | Assembly |
| Test Unit ID | ALIGN-OVERLAP-001 (spec: `tests/TestSpecs/ALIGN-OVERLAP-001.md`) |
| Implementation | `Seqeron.Genomics.Alignment/OverlapAlignment.cs`, `EmbossSubstitutionMatrices.cs` |
| MCP tools | `find_overlap_gapped`, `find_all_overlaps_gapped`, `merge_sequences` |
| Related pages | [Overlap-Layout-Consensus](Overlap_Layout_Consensus.md), [Contig merging](../Extended_Assembly/Contig_Merging.md) |

## 1. Overview

`OverlapAlignment.Align(a, b, mode, scoring, requireTerminalPair)` is a Gotoh (1982) three-state affine-gap
dynamic program (M / gap-in-B / gap-in-A) with free end gaps. It is the gapped counterpart of the exact
suffix-prefix overlap of [Overlap-Layout-Consensus](Overlap_Layout_Consensus.md) and tolerates indels inside the
overlap. Time and memory are O(|A|·|B|); empty input returns `null`; a matrix of more than 2^31 cells throws
`ArgumentException`.

## 2. Modes

| Mode | Free ends | Reference implementation |
|------|-----------|--------------------------|
| `SuffixPrefix` | alignment starts in the first column of B at any row of A and ends in the last row of A at any column of B | ABySS `alignOverlap` (`Align/smith_waterman.cpp`) |
| `AllEndsFree` | start in the first row or column, end in the last row or column (suffix/prefix, prefix/suffix and containment) | EMBOSS `embAlignPathCalc` + `embAlignWalkNWMatrix` (EMBOSS `merger`); Biopython `PairwiseAligner` with all end-gap scores 0 |

A gap of length n scores `GapOpen + (n-1)·GapExtend` (both negative). The first aligned column is always a
residue/residue column. Ties: diagonal over gap, gap consuming B over gap consuming A (EMBOSS compass order), and
the longest overlap among equal scores. `requireTerminalPair` (SuffixPrefix only) forces the last column to pair
a base of A with a base of B (Biopython behaviour); the default allows a terminal gap move as ABySS does.

## 3. Scoring

| Scoring | Substitution | Gap open / extend |
|---------|--------------|-------------------|
| `Scoring.Abyss` | match +5 / mismatch -4; a pair matches when equal ignoring case, either is `N`, or one IUPAC base set contains the other's (`AreCompatible`) | -12 / -4 |
| `Scoring.EdnaFull(open, extend)` | EMBOSS `EDNAFULL` (= NCBI NUC.4.4, IUPAC-aware, +5 ... -4) | -50 / -5 (EMBOSS `merger` penalties 50 / 5) |
| `EmbossSubstitutionMatrices.Get(name)` / `Parse(text)` | `EDNAFULL`, `EDNAMAT` (+5 identical, -4 otherwise, T = U), `EDNASIMPLE` (+1 / -1); the protein matrices `ProteinNames` (all `EBLOSUM*` / `EPAM*` of EMBOSS 6.6.0); other EMBOSS matrix text via `Parse`. A symbol outside the labels scores the matrix minimum (nucleotide, `Parse`) or 0 (protein, as EMBOSS) | caller supplied |

`MergeSequences` without an explicit matrix picks it from the type of the first sequence as `merger` does (probed on 6.6.0): a letter E, F, I, J, L, O, P, Q, Z or `*` = protein = `EBLOSUM62` (`ProteinAligner`'s table), else `EDNAFULL`. A nucleotide first sequence with a protein second one is refused whatever the matrix. Non-letters are removed and a nucleotide `X` is read as `N`, as by the EMBOSS sequence reader. A `substitution` function bypasses all of this.

Residues are compared case-insensitively with ASCII-only folding (`SequenceCase`).

`AllEndsFree` (used by `MergeSequences`) is an exact port of EMBOSS 6.6.0 `embAlignPathCalc` / `embAlignWalkNWMatrix`: one score matrix with a traceback compass, gap lengths recovered by searching back, gap penalties rounded by `ajRoundFloat`. Before R33b a three-state DP gave the same score but other tie choices (45 of 699 real `merger` runs differed, all at non-default penalties).

## 4. Result

`Result(Score, AlignedA, AlignedB, StartA, EndA, StartB, EndB, Matches)` with `Columns`, `Identity = Matches / Columns`;
coordinates are 0-based, ends exclusive; gaps are `-`.

## 5. Validation

Oracles: Biopython `PairwiseAligner` (all-ends-free and suffix/prefix configurations), EMBOSS `merger` text
(EDNAFULL / EDNAMAT / EDNASIMPLE data files), ABySS `alignOverlap` source. Tests:
`SequenceAssembler_GappedOverlap_Tests`, `SequenceAssembler_EmbossMatrices_Tests`, `SequenceAssembler_EmbossMerger_R33b_Tests` (700 real `merger` 6.6.0 runs),
`BlastStatistics_EdnaFull_ExactValues_R2WP6_Tests` (EDNAFULL gapped blastn values),
`SequenceAssembler_NonAsciiFold_R2WP2_Tests` / `_R4WP3_Tests` (ASCII folding).

## 6. Known limits

No banding or heuristics: full-matrix O(|A|·|B|) DP only; scores are doubles, so a custom `Substitution`
function must be deterministic.
