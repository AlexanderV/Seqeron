# fasta_shuffle_significance

PRSS shuffle statistics (ssearch36 / prss36): Z-score, bit score and E(1) of a protein pair.

## Overview

| Property | Value |
|----------|-------|
| **Server** | Alignment |
| **Tool Name** | `fasta_shuffle_significance` |
| **Method ID** | `FastaShuffleStatistics.Run` |
| **Version** | 1.0.0 |
| **Stability** | Stable |

## Description

The PRSS procedure of the FASTA package as `ssearch36 -T 1 -q [-n] -k K -s MATRIX -f -OPEN -g -EXT -z Z -v W query library` runs it for two sequences (prss36 is a link to ssearch36; EMBOSS 6.6.0 has no prss): the library sequence is shuffled K + 1 times (window W > 0: only inside windows of W residues) with the program's own Park-Miller generator seeded by the clock microsecond reading (usec % 65535, made odd), every shuffle is aligned to the query by Smith-Waterman (a gap of n residues costs open + n * extend), and the kept scores give the statistics of the branch the program takes: maximum likelihood of an extreme-value distribution (Lambda, K; -z 1, 2, 4, 5), unscaled normal statistics (-z 0, and the fall-back for shuffled scores spanning fewer than 10 points or a failed fit), the Altschul/Gish parameters (-z 3, and fewer than 10 shuffles; measured from the program for the 16 built-in protein matrices and gap pairs and for the four classes of nucleotide matrices; pairs for which the program prints nothing and scores with uninitialised memory are refused) or, with -z 6, the maximum-likelihood fit of the length-and-composition model (a0, a1, a2, b1; the score line gets comp and H). zStatistics 10 .. 19 and 20 .. 26 are the flags of the program with a further shuffled library entry in the scan (10 .. 16) and the final statistics of 0 .. 6 (20 is the unscaled normal; 21 .. 26 need at least 3 shuffles). With nucleotide = true the search is `ssearch36 -n`: DNA (or, with rna, RNA) alphabet of the program, the default +5/-4 matrix (or matchScore/mismatchScore = -r, a matrix file text = -s FILE, or a built-in protein matrix name read as nucleotide matrix), gap costs 12 / 4, strands both (forward and reverse complement, one score line each) / forward (-3) / reverse (-i). The score of the unshuffled pair gets its Z-score (50 + 10 z), bit score and E(1). Returns the lines the program prints (`Statistics: (shuffled [K]) MLE statistics: Lambda= ..;  K=..` / `Unscaled statistics: mu= ..  var=..; Lambda= ..` / `Altschul/Gish params: n0: .. Lambda: .. K: .. H: ..` / `MLE-2 statistics: a0= ..` and ` s-w opt: .. Z-score: .. bits: .. E(1): ..`), the `Parameters:` line of nucleotide runs and the branch; exact over the oracle rows measured from the installed ssearch36 36.3.8i. A library of SEVERAL sequences (library = FASTA text starting with `>`; eCutoff = -E, range = -M, databaseSize = -Z, histogram = -H) is the full search `ssearch36 -T 1 -q query library`: the statistics come from the scores of the library sequences (length-dependent regression -z 1 / 4 / 5, censored maximum likelihood, -z 21 .. 26 second estimate from the shuffled best sequences, a sample of more than 60000 sequences, sequences longer than 44990 / 149990 residues cut into overlapping pieces), `library` of the result holds the lines between `Library:` and `Algorithm:`, the sampling counts and every score (title, length, strand, score, Z-score, bits, E-value, E2, the score line) in the order of the program, and the scalar members describe the best score. Refused (not approximated): where the program crashes, never ends or reads uninitialised memory (a gap pair without Altschul/Gish parameters, a nucleotide matrix with a non-negative expected score where the statistics need its Karlin parameters, -z 21 .. 26 with fewer than 3 shuffles, a -z 6 fit that does not end, scores spanning more than 255), a protein matrix that is not built in (-z 3), -z above 26. reportOptions switches on the PRINTED REPORT: the whole standard output and standard error of `ssearch36 -T 1 <reportOptions> query library` (the header, the histogram block, the list of the best scores, every alignment with its score line, the footer; every output format `-m 0 .. 5, 7, 8, 8C, 8CC, 8CD, 8CB, 9, 9c, 9C, 9B, 9d, 9D, 9i, 9I, 10, A`, the display options `-w -W -a -b -d -L -C -X -3 -i -U`, the scoring and statistics options `-s -f -g -r -z -k -Z -F -E -H -M -N -v`) is returned in `report` / `reportErrors`, byte for byte as the installed program prints it (CPU-time numbers are 0.000, the clock is the one of reportUnixSeconds); the other scoring parameters of this tool are ignored then, give them as options. Formats and options that are not ported, and the cases where the program crashes, are refused, never approximated. With reportOptions the HTML (`-m 6`), lav (`-m 11`) and BLAST (`-m B`, `-m BB`) formats, the output files of `-O file` and `-m F<format> file` (their text is returned in `reportFiles`), `-z 6` reports with the program's `statistics method: 6 not yet supported` warnings, protein matrix files (matrixFile / matrixFileName: `-s FILE`), matrix names with an offset or mass-spectrometry suffix (`-s BL50+2`, `-s VT10-MS`; a name that is not a built-in matrix and not a given file prints the program's warning and uses BL50), `-r` on a protein query, and libraries in the GenBank / EMBL / PIR / GCG / NBRF formats (libraryType = the type digit of `file 2`, library text given as it is) with the `file:start-stop` subsets of query and library (querySubset, librarySubset) are the program's own output. `-S` with lower-case residues and the extended alphabets of the program (protein and nucleotide: B Z X J O U * and a hyphen, the all-lower-case-query warning), two outputs that name one file (`-O f` with `-m "F6 f"`, two `-m F` with one name: every output is a buffered stream with its own file position, the later write wins and leaves the NUL holes of the program) and a library subset that starts behind the end of a sequence (negative sequence length counted in the database size, the next sequence starts inside the previous one, the unsigned database length of the statistics) are the program's own output too; the runs in which the program writes before its sequence buffer or scans the text of a header line as residues are refused.

## Core Documentation Reference

- Source: [FastaShuffleStatistics.cs](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Alignment/FastaShuffleStatistics.cs)
- Algorithm: [Alignment_Significance_Statistics.md](../../../algorithms/Alignment/Alignment_Significance_Statistics.md)

## Input Schema

| Parameter | Type | Required | Description |
|-----------|------|----------|-------------|
| `query` | string | Yes | Query sequence (protein, or nucleotide with nucleotide = true). |
| `library` | string | Yes | Library sequence (the one that is shuffled), or the text of a FASTA file of several sequences (it starts with `>`): then the statistics are those of a library of several sequences as `ssearch36 -T 1 -q query library` prints them (length-dependent regression, censored maximum-likelihood fit, histogram processing, the second estimate of -z 21 .. 26, sampling of more than 60000 sequences, the pieces of a sequence longer than 44 990 (protein) / 149 990 (nucleotide) residues) and the result carries the `library` member with every score. |
| `matrix` | string | No | Built-in FASTA matrix: BL50 (default for protein), BL62, BL80, P250, OPT5, VT200, VT160, P120, VT120, VT80, MD40, VT40, MD20, VT20, MD10, VT10. With nucleotide = true the default is the +5/-4 DNA matrix; a name given here is read as nucleotide matrix. |
| `gapOpen` | integer | No | -f as a positive number: the gap open penalty (default 10 for protein, 12 for nucleotide; a gap of n residues costs open + n * extend). |
| `gapExtend` | integer | No | -g as a positive number: the gap extension penalty (default 2 for protein, 4 for nucleotide). |
| `shuffles` | integer | No | -k: the number of shuffles (default 500; fewer than 10 gives the Altschul/Gish parameters, more than 1000 is processed in the program's result-buffer order). |
| `microseconds` | integer | No | The microsecond field (0 - 999999) of the clock reading that seeds the program's generators; the program reads the real clock, so its result varies from run to run, here the seed is given (default 0). |
| `zStatistics` | integer | No | -z: 0 unscaled normal statistics, 1 regression on length (default; one library sequence: maximum likelihood), 2 maximum likelihood, 3 Altschul/Gish parameters, 4 and 5 as 1 for one library sequence, 6 maximum likelihood with length and composition (a0, a1, a2, b1), 10 .. 16 as 0 .. 6 with one more shuffled entry in the scan, 20 .. 26 as 10 .. 16 for the final statistics (20 = unscaled normal). |
| `shuffleWindow` | integer | No | -v: shuffle window in residues (0 = shuffle the whole sequence, default). (default: 0) |
| `nucleotide` | boolean | No | -n: the sequences are nucleotides (ssearch36 -n; false = protein). (default: false) |
| `strands` | string | No | Nucleotide: the strands compared: both (default), forward (-3) or reverse (-i, the reverse complement only). |
| `rna` | boolean | No | Nucleotide: -U, RNA query (forward strand only, asymmetric default matrix). (default: false) |
| `matchScore` | integer | No | Nucleotide: -r MATCH/MISMATCH, the match score (give matchScore and mismatchScore together). |
| `mismatchScore` | integer | No | Nucleotide: -r MATCH/MISMATCH, the mismatch score. |
| `matrixFile` | string | No | Nucleotide: -s FILE, the text of a scoring-matrix file (residue letters line, then one row per letter). |
| `matrixFileName` | string | No | Nucleotide: the name the program prints for the matrix file (the path on its command line, default `matrix`). |
| `eCutoff` | number | No | Library of several sequences (FASTA text) only: -E, the E-value above which the program lists no score (default 10 for protein, 2 for nucleotide); it also decides how many best library sequences are shuffled for the second estimate of -z 21 .. 26. |
| `range` | string | No | Library of several sequences only: -M low-high, only the library sequences of that length are scored and counted (`100-300`, `-300` and `0-300` at most 300, `100-0` at least 100). |
| `databaseSize` | integer | No | Library of several sequences only: -Z, the database size of the E-values (default the number of library sequences). |
| `histogram` | boolean | No | Library of several sequences only: -H, the printed histogram of the Z-scores and the Kolmogorov-Smirnov line are part of `library.block` (default false: the program of the Debian package prints none). |
| `reportOptions` | string | No | The options of `ssearch36 -T 1` as on the command line (e.g. `-m 9c -w 80 -E 0.01`, a value with a space in double quotes: `-E "10 0.1"`): the result then carries the printed report of the program in `report` (query and library are the two files; a text without `>` is read as one sequence). The other scoring options of this tool are ignored; the scalar members of the result stay empty. |
| `reportUnixSeconds` | integer | No | With reportOptions: the clock in seconds since 1970-01-01 UTC that the `start: .. done: ..` line prints (default 1767225600 = Thu Jan  1 00:00:00 2026). |
| `libraryType` | integer | No | With reportOptions: the format type of the library file as the program takes it from `library 2` (0 FASTA, 1 GenBank, 2 PIR, 3 EMBL, 5 NBRF / VMS, 6 GCG, 7 FASTQ); the library text is then given to the program as it is, whatever its first character. |
| `librarySubset` | string | No | With reportOptions: `start-stop` (1-based, `-stop` and `start-` allowed) = the program's `library:start-stop` subset of every library sequence (a sequence that ends before the start has a negative length: the program counts it in the database size, scores it not and starts the next sequence inside the previous one; modelled byte for byte, and refused where the program writes before its buffer or scans the text of a header line as residues). |
| `querySubset` | string | No | With reportOptions: `start-stop` = the program's `query:start-stop` subset of the query. |

## Output Schema

| Field | Type | Description |
|-------|------|-------------|
| `score` | integer | Smith-Waterman score of the unshuffled pair (s-w opt) |
| `queryLength` | integer | Query length |
| `libraryLength` | integer | Library length |
| `shuffles` | integer | Shuffles used (-k) |
| `lambda` | number | Fitted Lambda |
| `k` | number | Fitted K |
| `zScore` | number | Z-score (50 + 10 z) |
| `bitScore` | number | Bit score |
| `eValue` | number | E(1) |
| `matrix` | string | Matrix name |
| `gapOpen` | integer | -f |
| `gapExtend` | integer | -g |
| `seed` | integer | Seed of both generators |
| `statisticsLine` | string | The `Statistics: ...` line of the program |
| `scoreLine` | string | The ` s-w opt: ...` line of the program |
| `report` | string | With `reportOptions`: the standard output of `ssearch36 -T 1` |
| `reportErrors` | string | With `reportOptions`: the standard error |
| `reportExitCode` | integer | With `reportOptions`: the exit status (0, or 1 for the program's `validate_params` errors) |
| `reportFiles` | object | With `reportOptions`: the files the program wrote (`-O file`, `-m F<format> file`): name to text |

## Errors

| Code | Message |
|------|---------|
| 1001 | Query / library is required, a residue is not a symbol of the matrix |
| 1002 | Unknown matrix, shuffles outside 10-1000, library below 10 residues, shuffled scores spanning fewer than 10 points (refused: the program takes another branch) |

## Examples

### Example 1: A short pair, frozen clock at a whole second

**Input:** `{"query": "MKVLAAGIVGLLLAQPSHAEQ", "library": "MKVLAGGIVGLLLAEPSHSEQKLLTT"}`

**Response:** score 115, Lambda 0.2493, K 0.2892, Z-score 229.6, bits 43.2, E(1) 5.6e-11 (as `ssearch36 -T 1 -q` with the clock frozen at 2026-01-01 00:00:00).

## See Also

- [local_align_zscore](local_align_zscore.md)
- [blastp_significance](blastp_significance.md)
