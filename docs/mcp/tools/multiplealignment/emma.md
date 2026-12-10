# emma

EMBOSS 6.6.0 emma: the progressive multiple alignment of ClustalW 2.1 through the EMBOSS interface (alignment, dendrogram, the transcript of ClustalW).

## Overview

| Property | Value |
|----------|-------|
| **Server** | MultipleAlignment |
| **Tool Name** | `emma` |
| **Method ID** | `Seqeron.Genomics.Emboss.ProgressiveAlignment.EmbossProgressiveAlignmentPrograms.Emma` |
| **Version** | 1.0.0 |
| **Stability** | Stable |

## Description

EMBOSS 6.6.0 emma: the progressive multiple alignment of ClustalW 2.1 run through the EMBOSS interface. The sequences are written to a temporary FASTA file named by the process id (08d plus A), clustalw is run on it with the options of emma (guide tree in the file ...C, alignment as GCG MSF in ...B), the MSF alignment is read back and written in the format of the output (outputFormat, default the program's own: the extension aln of -outseq), the dendrogram is copied to dendoutfile (out.dnd), and the temporary files are removed (the alignment file stays when it cannot be read back). The standard output holds the whole transcript of ClustalW (Sequence format is Pearson, Sequence 1: name length, Start of Pairwise alignments, Aligning..., Sequences (i:j) Aligned. Score: n, Guide tree file created: [...], Start of Multiple Alignment, Aligning..., Group n: Sequences: n Score:n, Alignment Score n, CLUSTAL-Alignment file created [...]) followed by the alignment when the output is the standard output. Options: onlyDendrogram (-onlydend: only the guide tree), dendrogram = the text of a dendrogram to reuse (-dendreuse -dendfile; names as in the sequences), slowAlign (-slowalign, default true: full dynamic programming for the pairwise alignments; false = fast approximation with ktup, gapw, topdiags, window, noPercent), pairwise matrices pwMatrix (blosum, pam, gonnet, id, own with pairwiseDataFile text) and pwDnaMatrix (iub, clustalw, own), the multiple alignment matrices matrix (blosum, pam, gonnet, id, own with matrixFile text) and dnaMatrix (iub, clustalw, own), gap penalties pwGapOpen / pwGapExtend (pairwise) and gapOpen / gapExtend, endGaps, gapDist, noRGap, hgapRes, noHGap, maxDiv; values outside the minimum and maximum of the program are changed with the program's warning (in messages); the defaults ktup 1 / 2, gapw 3 / 5, topdiags 5 / 4, window 5 / 4 depend on the first sequence being protein or nucleotide. Fewer than two sequences end with the message of the program (error). Returns the alignment, the dendrogram, the standard output, the messages and the other files. VERIFICATION: standard output, error stream, exit status and every written file equal to the installed emma 6.6.0 (with clustalw 2.1) on 330 recorded runs (each run twice; 140 protein, 114 nucleotide, 152 fast pairwise, 41 only-dendrogram, 28 dendrogram reuse, every sequence format of seqret, the messages of the missing program and of fewer than two sequences); 2 of the runs end in invalid memory access of the program and are refused. B09 WP110, F417.

## Core Documentation Reference

- Source: [EmbossProgressiveAlignmentPrograms.Emma.cs](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Emboss.ProgressiveAlignment/EmbossProgressiveAlignmentPrograms.Emma.cs)
- Algorithm doc: [Multiple_Sequence_Alignment.md](../../../algorithms/Alignment/Multiple_Sequence_Alignment.md)

## Input Schema

| Parameter | Type | Required | Description |
|-----------|------|----------|-------------|
| `sequences` | string | Yes | The sequences as text (any input format of seqret, e.g. FASTA); at least two sequences, or asis::TEXT. |
| `sequenceFormat` | string | No | The input format (-sformat); default: the program finds the format. |
| `qualifiers` | string | No | Sequence input qualifiers as typed after the sequence on the command line: -sbegin -send -sreverse, -slower -supper, -snucleotide -sprotein, -sid name, -sdbname db, -squick, -iquery query, -ioffset bytes. |
| `outputFormat` | string | No | Output format of the alignment (-osformat: fasta, msf, clustal, aln, phylip, ...); default: the format of the program (the extension aln). |
| `outputQualifiers` | string | No | More output qualifiers as typed on the command line (-osextension, -osname, -osdirectory, -ossingle ...). |
| `onlyDendrogram` | boolean | No | Only the guide tree: the alignment is not made for output (-onlydend). |
| `dendrogram` | string | No | The text of a dendrogram (guide tree file, names as in the sequences) to reuse instead of the one ClustalW computes (-dendreuse -dendfile). |
| `slowAlign` | boolean | No | Full dynamic-programming pairwise alignment (-slowalign, default true); false = the fast approximation (ktup, gapw, topdiags, window). |
| `pwMatrix` | string | No | Pairwise protein matrix (-pwmatrix): blosum (default), pam, gonnet, id, own (then pairwiseDataFile). |
| `pwDnaMatrix` | string | No | Pairwise nucleotide matrix (-pwdnamatrix): iub (default), clustalw, own (then pairwiseDataFile). |
| `pairwiseDataFile` | string | No | The text of the matrix file for pwMatrix / pwDnaMatrix = own (-pairwisedatafile). |
| `matrix` | string | No | Protein matrix of the multiple alignment (-matrix): blosum (default), pam, gonnet, id, own (then matrixFile). |
| `dnaMatrix` | string | No | Nucleotide matrix of the multiple alignment (-dnamatrix): iub (default), clustalw, own (then matrixFile). |
| `matrixFile` | string | No | The text of the matrix file for matrix / dnaMatrix = own (-mamatrixfile). |
| `pwGapOpen` | number | No | Gap opening penalty of the pairwise alignments (-pwgapopen, default 10.0, minimum 0). |
| `pwGapExtend` | number | No | Gap extension penalty of the pairwise alignments (-pwgapextend, default 0.1, minimum 0). |
| `ktup` | integer | No | Word size of the fast pairwise alignment (-ktup, 0 to 4; default 1 protein, 2 nucleotide). |
| `gapw` | integer | No | Gap penalty of the fast pairwise alignment (-gapw; default 3 protein, 5 nucleotide). |
| `topDiags` | integer | No | Number of the best diagonals of the fast pairwise alignment (-topdiags; default 5 protein, 4 nucleotide). |
| `window` | integer | No | Window size of the fast pairwise alignment (-window; default 5 protein, 4 nucleotide). |
| `noPercent` | boolean | No | Scores of the fast pairwise alignment as absolute values instead of percentages (-nopercent). |
| `gapOpen` | number | No | Gap opening penalty of the multiple alignment (-gapopen, default 10.0, minimum 0). |
| `gapExtend` | number | No | Gap extension penalty of the multiple alignment (-gapextend, default 5.0, minimum 0). |
| `endGaps` | boolean | No | Apply the gap penalties to end gaps (-endgaps, default true). |
| `gapDist` | integer | No | Gap separation distance (-gapdist, default 8). |
| `noRGap` | boolean | No | No residue-specific gap penalties (-norgap). |
| `hgapRes` | string | No | Residues that get hydrophilic gap penalties (-hgapres, default GPSNDQEKR). |
| `noHGap` | boolean | No | No hydrophilic gap penalties (-nohgap). |
| `maxDiv` | integer | No | Percent identity of the sequences below which the sequences are delayed (-maxdiv, 0 to 100, default 30). |
| `files` | object | No | More files by name (file name -> text) that the program may read (a matrix file named by a USA, @file). |

## Output Schema

| Field | Type | Description |
|-------|------|-------------|
| `alignment` | string | The alignment file the program wrote (the format of the output). |
| `dendrogram` | string | The dendrogram (guide tree) file. |
| `stdout` | string | What the program printed to the standard output: the transcript of ClustalW. |
| `messages` | string[] | What the program printed to the error stream (warnings of out-of-range values). |
| `files` | object | The other files the program wrote, by name. |

## Errors

| Code | Message |
|------|---------|
| 1001 | The sequences cannot be empty |
| 1002 | The program died: fewer than two sequences, an input no reader reads, an unknown matrix or format, a matrix file that is not given, a dendrogram that ClustalW refuses; or an input on which the reference program ends in invalid memory access (refused) |

## Examples

### Example 1: Four proteins aligned with the defaults

**Tool Call:**
```json
{
  "tool": "emma",
  "arguments": {
    "sequences": ">a first\nMKVLAAGIVGLLLAA\n>b second\nMKVALAAGIVGLLAA\n>c third\nMRVLSAGILGLLLSA\n>d fourth\nMKVLAAGVVGLLLAA\n"
  }
}
```

**Response:**
```json
{
  "alignment": ">a\n-MKVLAAGIVGLLLAA\n>d\n-MKVLAAGVVGLLLAA\n>c\n-MRVLSAGILGLLLSA\n>b\nMKVALAAGIVGLLAA-\n",
  "dendrogram": "(\na:0.00000,\n(\nb:0.30000,\nc:0.23333)\n:0.03333,\nd:0.06667);\n",
  "stdout": "\n\n\n CLUSTAL 2.1 Multiple Sequence Alignments\n\n\nSequence type explicitly set to Protein\nSequence format is Pearson\nSequence 1: a             15 aa\nSequence 2: b             15 aa\nSequence 3: c             15 aa\nSequence 4: d             15 aa\nStart of Pairwise alignments\nAligning...\n\nSequences (1:2) Aligned. Score:  66\nSequences (1:3) Aligned. Score:  73\nSequences (1:4) Aligned. Score:  93\nSequences (2:3) Aligned. Score:  46\nSequences (2:4) Aligned. Score:  60\nSequences (3:4) Aligned. Score:  66\nGuide tree file created:   [XC]\n\nThere are 3 groups\nStart of Multiple Alignment\n\nAligning...\nGroup 1: Sequences:   2      Score:225\nGroup 2: Sequences:   3      Score:226\nGroup 3: Sequences:   4      Score:111\nAlignment Score 299\n\nGCG-Alignment file created      [XB]\n\n",
  "messages": [],
  "files": {}
}
```

## See Also

- [Multiple sequence alignment](../../../algorithms/Alignment/Multiple_Sequence_Alignment.md)
