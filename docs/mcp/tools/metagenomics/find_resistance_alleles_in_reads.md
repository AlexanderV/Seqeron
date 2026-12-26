# find_resistance_alleles_in_reads

CARD RGI on sequencing reads (`rgi bwt`): allele and gene mapping reports.

## Overview

| Property | Value |
|----------|-------|
| **Server** | Metagenomics |
| **Tool Name** | `find_resistance_alleles_in_reads` |
| **Method ID** | `MetagenomicsAnalyzer.RgiBwtReport` |
| **Version** | 1.0.0 |
| **Stability** | Stable |

## Description

The reports of RGI's `app/BWT.py`: per reference allele the completely mapped / flanking / all mapped reads, coverage, average MAPQ, mate-pair linkage, CARD annotation and (KMA) depth, consensus and SNPs; the gene table; and the reference, overall, artifact and bait statistics. Reads are mapped in process as by KMA 1.4.14 `-mem_mode -ex_mode -1t1 -vcf -sam` (`aligner` kma) or BWA 0.7.17 `bwa mem` (`aligner` bwa: pairs with `mates`, else unpaired with `-M`); a SAM from KMA, Bowtie2 or BWA can be given instead. Algorithm: [Antibiotic_Resistance_Detection](../../../algorithms/Metagenomics/Antibiotic_Resistance_Detection.md).

## Core Documentation Reference

- Source: [MetagenomicsAnalyzer.RgiBwt.cs](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Metagenomics/MetagenomicsAnalyzer.RgiBwt.cs), [MetagenomicsAnalyzer.KmaSam.cs](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Metagenomics/MetagenomicsAnalyzer.KmaSam.cs), [MetagenomicsAnalyzer.BwaSam.cs](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Metagenomics/MetagenomicsAnalyzer.BwaSam.cs)

## Input Schema

| Parameter | Type | Required | Description |
|-----------|------|----------|-------------|
| `cardJson` | string | Yes | Content of CARD's card.json. |
| `reads` | array | No | First reads of the pairs; with mates omitted an interleaved file for kma (consecutive reads are a pair) and unpaired reads for bwa. Omit when sam is given. |
| `mates` | array | No | Second reads of the pairs, in the same order. |
| `referenceFasta` | string | No | Content of the CARD reference FASTA (card_reference.fasta or a variant of it) the reads are mapped to. |
| `sam` | string | No | SAM of an alignment of the reads against the CARD reference, as the aligner wrote it (instead of reads). |
| `aligner` | string | No | Aligner that wrote sam: kma (default), bowtie2 or bwa. |
| `kmaRes` | string | No | Content of KMA's .res file (with sam and aligner kma). |
| `kmaFsa` | string | No | Content of KMA's .fsa file. |
| `kmaVcf` | string | No | Content of KMA's .vcf file (uncompressed). |
| `wildcardIndex` | string | No | RGI --include_wildcard: content of index-for-model-sequences.txt. |
| `includeOtherModels` | boolean | No | RGI --include_other_models: the gene table also lists genes without a protein homolog model. |
| `baitsToGenesSam` | string | No | RGI --include_baits: bowtie2 SAM of the baits against the gene reference (with readsToBaitsSam). |
| `readsToBaitsSam` | string | No | RGI --include_baits: bowtie2 SAM of the reads against the baits. |
| `threads` | integer | No | rgi --threads (default 1), used when bwa maps the reads: it estimates the insert sizes per batch of 10,000,000 bases per thread. |

## Output Schema

| Field | Type |
|-------|------|
| `alleleMappingData`, `geneMappingData`, `alleleMappingJson`, `referenceMappingStats`, `overallMappingStats`, `artifactsMappingStats`, `baitsMappingStats` | string (the content of RGI's report files; `baitsMappingStats` null without baits) |

## Errors

Rejected: both or neither of `reads` and `sam`; reads without `referenceFasta` or with aligner `bowtie2`; `threads` below 1; a KMA SAM without its `.res` / `.fsa` / `.vcf`; only one bait SAM; an unknown aligner.

Arguments that cannot affect the result are rejected (`ArgumentException` naming the parameter): `mates` or `referenceFasta` with `sam`; `kmaRes` / `kmaFsa` / `kmaVcf` unless `sam` with aligner kma; `threads` other than 1 unless bwa maps the reads; an `aligner` given by number.

## Limitations

The CARD files are caller-supplied; none is bundled. Bowtie2 is not ported: give its SAM. With `bwa`, chains of seeds with equal reference positions (tandem repeats) can be ordered differently from BWA, changing XS, XA / SA or the choice among equally good alignments. The `rgi card_annotation` / `wildcard_annotation` preparation of the reference FASTA is not part of the tool.

## Example

**User Prompt:**
> Which CARD alleles do these reads map to?

The complete input and output are in [find_resistance_alleles_in_reads.mcp.json](find_resistance_alleles_in_reads.mcp.json).
