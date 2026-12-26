# find_resistance_genes_in_reads

Acquired antibiotic-resistance genes detected directly in sequencing reads, as ResFinder 4.7.3 with read input (KMA 1.4.14).

## Overview

| Property | Value |
|----------|-------|
| **Server** | Metagenomics |
| **Tool Name** | `find_resistance_genes_in_reads` |
| **Method ID** | `MetagenomicsAnalyzer.FindAntibioticResistanceGenesInReads` |
| **Version** | 1.0.0 |
| **Stability** | Stable |

## Description

Each antibiotic class of `referenceGenes` is one KMA database (ResFinder `<class>.fsa`). Reads are trimmed and mapped as by `kma -e 1.0 -apm p -cge -1t1` (`nanopore`: also `-ont -md 5`), each read or pair is assigned by ConClave, each template's consensus is assembled, and genes whose template coverage and identity reach the thresholds are reported (cgecore `CGEFinder.kma`). The KMA port is in C#; no `kma` binary is used. Algorithm: [Antibiotic_Resistance_Detection](../../../algorithms/Metagenomics/Antibiotic_Resistance_Detection.md).

## Core Documentation Reference

- Source: [MetagenomicsAnalyzer.ReadResistance.cs](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Metagenomics/MetagenomicsAnalyzer.ReadResistance.cs)

## Input Schema

| Parameter | Type | Required | Description |
|-----------|------|----------|-------------|
| `reads` | object[] | Yes | Single-end reads or first reads of pairs: `sequence`, optional `qualities` (FASTQ; omit for FASTA). |
| `referenceGenes` | object[] | Yes | `geneId` (FASTA header), `sequence`, `name`, `antibioticClass`, class by class in file order. |
| `mates` | object[] | No | Second reads, same order. |
| `identityThreshold` | number | No | Template identity 0-1 (`-t`; default 0.90). |
| `coverageThreshold` | number | No | Template coverage 0-1 (`-l`; default 0.60). |
| `nanopore` | boolean | No | `--nanopore`. |
| `correctReferenceDefects` | boolean | No | Correct two KMA 1.4.14 read-pair defects; default false = identical to KMA. |

## Output Schema

| Field | Type |
|-------|------|
| `hits[]` | gene, antibioticClass, referenceId, identity, coverage (0-1), depth, referenceLength, referenceStart, referenceEnd (one past the last aligned column, as ResFinder), alignmentLength, gaps, score, qValue, pValue, consensus |

## Errors

A missing reads or referenceGenes list, mates of another number than reads, a quality string of another length than its read or a threshold outside 0-1 is rejected.

## Limitations

Databases are caller-supplied; none is bundled. ResFinder's JSON file and phenotype tables: `run_resfinder_on_reads`.

## Example

**User Prompt:**
> Which resistance genes do these quinolone-screen reads contain?

The complete input and output are in [find_resistance_genes_in_reads.mcp.json](find_resistance_genes_in_reads.mcp.json).
