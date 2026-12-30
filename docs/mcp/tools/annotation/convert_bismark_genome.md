# convert_bismark_genome

bismark_genome_preparation step II: the C->T and G->A converted genome FASTA files.

## Overview

| Property | Value |
|----------|-------|
| **Server** | Annotation |
| **Tool Name** | `convert_bismark_genome` |
| **Method ID** | `EpigeneticsAnalyzer.ConvertGenomeFiles` |
| **Version** | 1.0.0 |
| **Stability** | Stable |

## Description

bismark_genome_preparation (v0.24.2) step II: the C->T and G->A bisulfite-converted genome FASTA files. Header '>name_CT_converted' / '>name_GA_converted' (name = first word of the original header), the sequence lines upper-cased with every character other than A, C, G, T, N (and line ends) turned into N, then all C into T (CT) or all G into A (GA); the input line structure is kept (no re-wrapping, so a last line without newline joins the next header, as in the script). One multi-FASTA per conversion (CT_conversion/genome_mfa.CT_conversion.fa, GA_conversion/genome_mfa.GA_conversion.fa) or with singleFasta one file per chromosome; slam applies T->C and A->G instead. Returns the files and the conversion totals. The bowtie2-build indexing step is not part of it.

## Core Documentation Reference

- Source: [EpigeneticsAnalyzer.BismarkGenomePreparation.cs#L31](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Annotation/EpigeneticsAnalyzer.BismarkGenomePreparation.cs#L31)
- Algorithm: [Bisulfite_Sequencing_Analysis.md](../../../algorithms/Epigenetics/Bisulfite_Sequencing_Analysis.md)

## Input Schema

| Parameter | Type | Required | Description |
|-----------|------|----------|-------------|
| `files` | array | Yes | The FASTA files of the genome folder in the order the script reads them (its sorted glob): name and text |
| `singleFasta` | boolean | No (default false) | Bismark --single_fasta: one converted file per chromosome |
| `slam` | boolean | No (default false) | Bismark --slam: T->C and A->G conversions |

## Output Schema

| Field | Type | Description |
|-------|------|-------------|
| `files` | array |  |
| `totalCtConversions` | integer |  |
| `totalGaConversions` | integer |  |
| `perChromosome` | array |  |

## Errors

| Code | Message |
|------|---------|
| 1003 | No files, not FASTA, empty or duplicate chromosome name |

## Examples

### Two chromosomes in one file, lower case and an IUPAC code

Input:

```json
{
  "files": [
    {
      "name": "g.fa",
      "text": ">chrA first\nACGTacgtNNRYCCGG\nGGCCAATT\n>chrB\nCGCGCGCG\nTTTTAAAA\n"
    }
  ]
}
```

Output:

```json
{
  "files": [
    {
      "name": "CT_conversion/genome_mfa.CT_conversion.fa",
      "text": ">chrA_CT_converted\nATGTATGTNNNNTTGG\nGGTTAATT\n>chrB_CT_converted\nTGTGTGTG\nTTTTAAAA\n"
    },
    {
      "name": "GA_conversion/genome_mfa.GA_conversion.fa",
      "text": ">chrA_GA_converted\nACATACATNNNNCCAA\nAACCAATT\n>chrB_GA_converted\nCACACACA\nTTTTAAAA\n"
    }
  ],
  "totalCtConversions": 10,
  "totalGaConversions": 10,
  "perChromosome": [
    {
      "chromosome": "chrA",
      "ctConversions": 6,
      "gaConversions": 6
    },
    {
      "chromosome": "chrB",
      "ctConversions": 4,
      "gaConversions": 4
    }
  ]
}
```

### The same with --single_fasta

Input:

```json
{
  "files": [
    {
      "name": "g.fa",
      "text": ">chrA first\nACGTacgtNNRYCCGG\n>chrB\nCGCGAAAA\n"
    }
  ],
  "singleFasta": true
}
```

Output:

```json
{
  "files": [
    {
      "name": "CT_conversion/chrA.CT_conversion.fa",
      "text": ">chrA_CT_converted\nATGTATGTNNNNTTGG\n"
    },
    {
      "name": "GA_conversion/chrA.GA_conversion.fa",
      "text": ">chrA_GA_converted\nACATACATNNNNCCAA\n"
    },
    {
      "name": "CT_conversion/chrB.CT_conversion.fa",
      "text": ">chrB_CT_converted\nTGTGAAAA\n"
    },
    {
      "name": "GA_conversion/chrB.GA_conversion.fa",
      "text": ">chrB_GA_converted\nCACAAAAA\n"
    }
  ],
  "totalCtConversions": 6,
  "totalGaConversions": 6,
  "perChromosome": [
    {
      "chromosome": "chrA",
      "ctConversions": 4,
      "gaConversions": 4
    },
    {
      "chromosome": "chrB",
      "ctConversions": 2,
      "gaConversions": 2
    }
  ]
}
```

## Performance

- **Time Complexity:** linear in the sizes of the aligned input (the alignment dominates)

## See Also

- [align_bisulfite_reads](align_bisulfite_reads.md)
