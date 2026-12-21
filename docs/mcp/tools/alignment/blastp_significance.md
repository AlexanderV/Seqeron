# blastp_significance

Score, bit score and E-value of every HSP of blastp (eight matrices, -comp_based_stats 0-3, search options).

## Overview

| Property | Value |
|----------|-------|
| **Server** | Alignment |
| **Tool Name** | `blastp_significance` |
| **Method ID** | `AlignmentSignificance.BlastpSignificance` |
| **Version** | 1.0.0 |
| **Stability** | Stable |

## Description

Every HSP that NCBI BLAST+ 2.12 `blastp [-task blastp|blastp-short|blastp-fast] -db|-subject -matrix M -evalue E -gapopen G -gapextend X -comp_based_stats 0|1|2|3[u] [-seg ..] [-soft_masking ..] [-lcase_masking] [-word_size W] [-threshold T] [-window_size N] [-dbsize D] [-searchsp S] [-xdrop_ungap/-xdrop_gap/-xdrop_gap_final X] [-ungapped] [-max_target_seqs N] [-max_hsps N] [-qcov_hsp_perc P] [-culling_limit N] [-best_hit_overhang F] [-best_hit_score_edge F] [-subject_besthit] [-use_sw_tback] [-query_loc A-B] [-parse_deflines]` reports for protein queries against subject proteins, with the score, bit score and E-value exactly as blastp prints them (byte for byte over the oracle of the installed program: BLOSUM62 comp_based_stats 0-3, BLOSUM45/50/62/80/90 and PAM30/70/250 with the gap costs of the NCBI table, and every option above varied one family at a time and together). Mode 0 = no adjustment, 1 = scaled matrix, 2 = conditional composition-based adjustment (the blastp default), 3 = unconditional adjustment; modes 1-3 realign every preliminary HSP with the composition-adjusted matrix. Without gap costs, word size and threshold the program's values apply (task presets: blastp-short = PAM30, 9/1, word size 2, no filters; blastp-fast = word size 6, threshold 21; -matrix alone = the gap costs of the matrix). -use_sw_tback replaces the X-drop traceback by the Smith-Waterman realignment of the composition-adjustment code (and stops with the program's own `Traceback failed` where the program does). -ungapped (mode 0 only, as the program) reports the ungapped HSPs with plain Karlin-Altschul E-values (no sum statistics). Word sizes 6 and 7 use the compressed-alphabet lookup of the program. -searchsp replaces the finite-size correction by the Karlin-Altschul E-value of that search space; -dbsize changes the database length of the statistics only. The default database length is the sum of the subject lengths. Query lowercase letters are masked only with lcaseMasking. Subjects are `id:SEQUENCE` strings, or FASTA text (fastaSubjects) with real deflines; fastaQueries runs several queries (each is searched independently, as the program does); subjectMode = `-subject FASTA` (every subject is its own database for the cut-off, the E-value uses the total length). parseDeflines reads the sequence identifiers as `-parse_deflines` does: every typed form (lcl, gnl, gi, bbs, bbm, gim, gb, emb, dbj, tpg, tpe, tpd, ref, sp, tr, pir, prf, gpp, nat, pat, pgp, pdb), chains of identifiers with the program's choice of the best one, bare accessions (the accession table was measured from the program: the type of the accession decides the tag and whether the letters that are no nucleotide code are dropped), ranges `id:from-to`, and the title clean-up (TPA prefixes, entities, punctuation, the defaults). compBasedStatsText `2u` / `1u` / `3u` = `-comp_based_stats <n>u` (unified p-values): the last query of the run is undefined in the program (it reads memory behind its query-context array), so it is reported with undefined = true.

## Core Documentation Reference

- Source: [AlignmentSignificance.Blast.cs](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Alignment/AlignmentSignificance.Blast.cs)
- Algorithm: [Alignment_Significance_Statistics.md](../../../algorithms/Alignment/Alignment_Significance_Statistics.md)

## Input Schema

| Parameter | Type | Required | Description |
|-----------|------|----------|-------------|
| `query` | string | Yes | Query protein sequence (lowercase letters are masked when lcaseMasking is true). Ignored when fastaQueries is given. |
| `subjects` | array | Yes | Subject proteins as `id:SEQUENCE` strings (the database; its length is the sum of their lengths). Ignored when fastaSubjects is given. |
| `compBasedStats` | integer | No | -comp_based_stats: 0 none, 1 scale the matrix, 2 conditional adjustment (default), 3 unconditional adjustment. |
| `eValue` | number | No | -evalue threshold (default 10). |
| `gapOpen` | integer | No | -gapopen (positive BLAST convention; default: the program's value for the task and matrix, 11 for BLOSUM62). |
| `gapExtend` | integer | No | -gapextend (positive BLAST convention; default: the program's value for the task and matrix, 1 for BLOSUM62). |
| `matrix` | string | No | -matrix: BLOSUM62 (default; PAM30 for blastp-short), BLOSUM45, BLOSUM50, BLOSUM80, BLOSUM90, PAM30, PAM70 or PAM250; the gap costs must be one of the NCBI table of the matrix (unless ungapped). |
| `wordSize` | integer | No | -word_size, 2 to 7 (default 3; 2 for blastp-short, 6 for blastp-fast; 6 and 7 use the compressed-alphabet lookup). |
| `threshold` | integer | No | -threshold: neighbouring-word score (default: 11 for BLOSUM62, 14 BLOSUM45, 12 BLOSUM80, 16 PAM30, 14 PAM70; 21 for blastp-fast; the program's value of the matrix when omitted). |
| `windowSize` | integer | No | -window_size: two-hit window, 0 = one-hit mode (default: 40 for BLOSUM62, 60 BLOSUM45, 25 BLOSUM80, 15 PAM30, 20 PAM70; the program's value of the matrix when omitted). |
| `xdropUngap` | number | No | -xdrop_ungap in bits (default 7). |
| `xdropGap` | number | No | -xdrop_gap in bits (default 15). |
| `xdropGapFinal` | number | No | -xdrop_gap_final in bits (default 25). |
| `ungapped` | boolean | No | -ungapped: report ungapped HSPs (needs compBasedStats 0). (default: false) |
| `dbSize` | integer | No | -dbsize: database length used for the statistics (0 = the real length). (default: 0) |
| `searchSpace` | integer | No | -searchsp: effective search space (0 = computed by the program's rule). (default: 0) |
| `seg` | string | No | -seg: null or `no` (default) none, `yes` = `12 2.2 2.5`, or `window locut hicut` (e.g. `12 2.2 2.5`). |
| `softMasking` | boolean | No | -soft_masking: masks only hide words from the lookup table (default false = masked query residues become X). |
| `lcaseMasking` | boolean | No | -lcase_masking: mask the lowercase residues of the query. (default: false) |
| `maxTargetSeqs` | integer | No | -max_target_seqs (default 500). |
| `maxHsps` | integer | No | -max_hsps per subject (0 = unlimited, default). (default: 0) |
| `task` | string | No | -task: blastp (default), blastp-short or blastp-fast. |
| `qcovHspPerc` | number | No | -qcov_hsp_perc: the HSPs must cover this percentage of the query (0 - 100, default 0). |
| `cullingLimit` | integer | No | -culling_limit: delete an HSP when this many better HSPs cover its query range (0 = off; excludes the best-hit options). |
| `bestHitOverhang` | number | No | -best_hit_overhang: best-hit filter, 0 - 0.5 exclusive (0.1 when only the score edge is given). |
| `bestHitScoreEdge` | number | No | -best_hit_score_edge: best-hit filter, 0 - 0.5 exclusive (0.1 when only the overhang is given). |
| `subjectBestHit` | boolean | No | -subject_besthit: delete the HSPs of a subject that lie in the query range of a better HSP of the same subject. (default: false) |
| `useSwTback` | boolean | No | -use_sw_tback: Smith-Waterman traceback (needs a gapped search). (default: false) |
| `queryLoc` | string | No | -query_loc `start-stop` (1-based, inclusive): search that range of every query; coordinates stay those of the whole query. |
| `subjectMode` | boolean | No | -subject mode: the subjects are a FASTA file, every subject is its own database for the cut-off score (the E-value uses their total length). (default: false) |
| `parseDeflines` | boolean | No | -parse_deflines: read the sequence identifiers of the deflines (the identifiers are then those of the NCBI sequence-id grammar). (default: false) |
| `compBasedStatsText` | string | No | -comp_based_stats as the program reads its text, in place of compBasedStats: the first character is the mode (0 F f none, 1, 2 D d T t, 3), a second character u or U switches the unified p-values on (`2u`, `3U`; the E-values of the composition-adjusted alignments are then combined with the alignment p-value). With unified p-values the program reads the context of the NEXT query for every query, and behind the last query of a run that is memory it does not own: the last query of a run is then reported as undefined (its iteration has undefined = true and no hits), so give at least two queries. |
| `fastaQueries` | string | No | The queries as FASTA text (`>defline` lines and sequences); several queries are searched independently. |
| `fastaSubjects` | string | No | The subjects as FASTA text (`>defline` lines and sequences), in place of subjects. |

## Output Schema

| Field | Type | Description |
|-------|------|-------------|
| `hsps` | array | The HSPs in the order blastp prints them (subjects by best E-value): subjectId, 1-based query / subject coordinates, score, bitScore, eValue, identities, positives, columns |
| `count` | integer | Number of HSPs |
| `compositionBasedStatistics` | integer | The mode used |
| `eValueThreshold` | number | -evalue |
| `gapOpen` | integer | -gapopen |
| `gapExtend` | integer | -gapextend |
| `databaseLength` | integer | Sum of the subject lengths |
| `matrix` | string | The matrix used |
| `ungapped` | boolean | -ungapped was set |
| `iterations` | array | Only when subjectMode, parseDeflines, queryLoc, fastaQueries or fastaSubjects is given: one entry per searched query (queryId = `Iteration_query-ID`, queryDef, queryLength = the length of the searched range, hits: hitId = `Hit_id`, hitDef, hitAccession and the hsp). A query whose -query_loc range starts beyond its end + 1 has no entry; `undefined` = true marks the last query of a run with unified p-values (no hits are reported for it). |
| `unifiedPValues` | boolean | `-comp_based_stats <n>u` was given (compBasedStatsText with the second character u) |

## Errors

| Code | Message |
|------|---------|
| 1001 | Query is required / a subject is not of the form id:SEQUENCE / no subject / FASTA text without a `>` defline |
| 1002 | compBasedStats outside 0-3 / unknown matrix or task / gap costs without a statistics row of the matrix / seg not no, yes or window locut hicut / -ungapped with compBasedStats 1-3 / word size outside 2-7 / eValue <= 0 / qcovHspPerc outside 0-100 / cullingLimit with bestHit* / bestHit* outside 0-0.5 / maxTargetSeqs or maxHsps below 1 (0 = off for maxHsps) / threshold 0 / queryLoc not `start-stop` (start < stop) or with no query left in range / an identifier the program refuses (`-parse_deflines`) |
| 1003 | The program answers but the engine does not model it, or the program itself ends without a result: an identifier shared by a query and a subject, or by two subjects (the object manager resolves it to the other sequence: row R15-14i); -use_sw_tback with -ungapped (blastp segmentation fault); `Traceback failed` of -use_sw_tback; -qcov_hsp_perc with -subject_besthit when a subject loses all HSPs (blastp reads freed memory) |

## Examples

### Example 1: Composition-biased pair

**Input:** `{"query": "VDIRMMVV...", "subjects": ["s1:DTTEDEDE..."], "compBasedStats": 2}`

**Response:** one HSP, score 72 (mode 0: 250), E-value 2.6644e-06, as blastp 2.12.0.

### Example 2: PAM30, unconditional adjustment, gap 14 / 2

**Input:** `{"query": "TKAYNVRK...", "subjects": ["s1:WWTRSAGI..."], "compBasedStats": 3, "eValue": 1, "gapOpen": 14, "gapExtend": 2, "matrix": "PAM30"}`

**Response:** one HSP, query 16-81, subject 13-89, score 165, bit score 82.11, E-value 1.21223e-21, 45 identities, 48 positives, as blastp 2.12.0 (oracle case 1525 of blastp_matrix_oracle).

### Example 3: -task blastp-short (oracle case 1 of blastp_more_oracle)

**Input:** `{"query": "DRGKAKQHGESDLVLENLWV", "subjects": ["s1:ANALECQAPVGP..."], "task": "blastp-short", "matrix": "BLOSUM62", "gapOpen": 11, "gapExtend": 1, "wordSize": 2, "seg": "yes"}`

**Response:** one HSP, query 1-19, subject 59-77, score 91, bit score 39.6614, E-value 6.81314e-11, 18 identities, 18 positives, 19 columns, as blastp 2.12.0.

### Example 4: -subject FASTA with identifiers (oracle case 3250 of blastp_more_oracle)

**Input:** `{"query": "", "subjects": [], "subjectMode": true, "parseDeflines": true, "fastaQueries": ">pdb|5FH6|C putative protein\nPNPTGMLT...", "fastaSubjects": ">id1|extra transporter\nYITFELHY...\n>dbj|BAA91216.1| hypothetical\nQWMMRIMM..."}`

**Response:** `iterations[0]`: queryId `5FH6_C`, queryDef `putative protein`, queryLength 184; one hit `gnl|id1|extra` (hitDef `transporter`, hitAccession `extra`), query 25-107, subject 72-152, score 115, bit score 48.9062, E-value 4.46187e-12, 42 identities, 46 positives, 85 columns.

### Example 5: unified p-values (`-comp_based_stats 2u`) and a typed identifier (oracle row of blastp_unified_oracle / blastp_identifier_oracle)

**Input:** `{"query": "", "subjects": [], "subjectMode": true, "parseDeflines": true, "compBasedStatsText": "2u", "fastaQueries": ">q1 first\nVDIRMMVV...\n>q2 second\nVDIRMMVV...", "fastaSubjects": ">s1 subject one\nDTTEDEDE..."}`

**Response:** `unifiedPValues` true; `iterations[0]` (q1): query 57-151, subject 114-206, score 72, bit score 32.3426, E-value 1.5211e-06 (2.6644e-06 without the second character); `iterations[1]` (q2, the last query of the run): `undefined` true and no hits, because blastp reads the query context behind the last query (valgrind: invalid read). A subject `>gi|7|tpg|BK000001.1|NAME third party` is reported as `hitId` `gi|7|tpg|BK000001.1|NAME`, `hitDef` `TPA: third party`, `hitAccession` `BK000001`, and its residues that are no nucleotide code are dropped (tpg is a nucleotide identifier).

## See Also

- [local_align_affine](local_align_affine.md)
- [blast_evalue](blast_evalue.md)
