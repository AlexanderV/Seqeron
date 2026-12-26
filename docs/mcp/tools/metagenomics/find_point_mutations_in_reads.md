# find_point_mutations_in_reads

PointFinder as run by ResFinder 4.7.3 on sequencing reads: chromosomal point mutations that confer antibiotic resistance.

## Overview

| Property | Value |
|----------|-------|
| **Server** | Metagenomics |
| **Tool Name** | `find_point_mutations_in_reads` |
| **Method ID** | `MetagenomicsAnalyzer.FindPointMutationsInReads` |
| **Version** | 1.0.0 |
| **Stability** | Stable |

## Description

The reads are mapped to the species database with the C# port of KMA 1.4.14 (`-e 1.0 -apm p -cge -1t1`, `nanopore`: `-ont -md 5`), and the alignment of each gene's consensus is compared with the reference as in `find_point_mutations`. As ResFinder does for reads, a hit is excluded below 1 % coverage or below the identity threshold (the coverage threshold is not applied), the text files list an excluded hit's mutations, `x-promoter-size-Nbp` genes get a second "No hit found" entry and RNA genes get the protein table layout; `correctReferenceDefects` changes all four and the KMA pair defects. Algorithm: [Antibiotic_Resistance_Detection](../../../algorithms/Metagenomics/Antibiotic_Resistance_Detection.md).

## Core Documentation Reference

- Source: [MetagenomicsAnalyzer.ReadResistance.cs](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Metagenomics/MetagenomicsAnalyzer.ReadResistance.cs)

## Input Schema

| Parameter | Type | Required | Description |
|-----------|------|----------|-------------|
| `reads` | object[] | Yes | Single-end reads or first reads of pairs: `sequence`, optional `qualities`. |
| `database` | object | Yes | As in `find_point_mutations`. |
| `mates` | object[] | No | Second reads, same order. |
| `identityThreshold` | number | No | `-t_p`; default 0.80. |
| `coverageThreshold` | number | No | Applied only with `correctReferenceDefects`. |
| `includeUnknownMutations` | boolean | No | `-u`. |
| `ignoreIndels` | boolean | No | `--ignore_indels`. |
| `ignoreStopCodons` | boolean | No | `--ignore_stop_codons`. |
| `genes` | string[] | No | Report only these genes. |
| `species` | string | No | Species name printed in the text report. |
| `nanopore` | boolean | No | `--nanopore`. |
| `correctReferenceDefects` | boolean | No | Default false: identical to ResFinder. |
| `templateFasta` | string[] | No | Every `*.fsa` of the species directory in file-name order, to reproduce the KMA index built by the database's INSTALL.py (which includes the combined `<species>.fsa`). Omitted: the genes of genes.txt in file-name order. |

## Output Schema

| Field | Type |
|-------|------|
| `regions[]` | gene, referenceId, identity, coverage (percent), depth, alignmentLength, referenceLength, referenceStart, referenceEnd |
| `variants[]` | as `find_point_mutations` |
| `phenotypes[]` | antibiotic, classes, resistant, variants, pmids |
| `results` | ResFinder's `PointFinder_results.txt` |
| `table` | ResFinder's `PointFinder_table.txt` |

## Errors

A missing reads list or database, an invalid database, mates of another number than reads, a quality string of another length than its read, a threshold outside 0-1 or a gene that genes.txt lacks is rejected.

Arguments that cannot affect the result are rejected (`ArgumentException` naming the parameter): `coverageThreshold` without `correctReferenceDefects` (ResFinder ignores it for reads).

## Limitations

Databases are caller-supplied; none is bundled. ResFinder's JSON file and phenotype tables: `run_resfinder_on_reads`.

## Example

**User Prompt:**
> Do these reads show a known resistance mutation in geneA?

The complete input and output are in [find_point_mutations_in_reads.mcp.json](find_point_mutations_in_reads.mcp.json).
