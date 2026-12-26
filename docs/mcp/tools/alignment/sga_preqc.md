# sga_preqc

sga preqc of SGA 0.10.15: the JSON report on a read set (QualityScores, GenomeSize, BranchClassification, SimulateAssembly, GCDistribution, FragmentSize, KmerDistribution, FirstErrorPosition, ErrorsPerBase, UnipathLength, PCRDuplicates), with the program's unseeded rand() sampling, equal to its standard output. Pairs are adjacent reads. It draws millions of samples: expect seconds to minutes. diploidReferenceMode reports only the branch classification of a reference sequence set; simple only the quality scores.

## Overview

| Property | Value |
|----------|-------|
| **Server** | Alignment |
| **Tool Name** | `sga_preqc` |
| **Method ID** | `SequenceAssembler.SgaPreqc` |
| **Version** | 1.0.0 |
| **Stability** | Stable |

## Description

sga preqc of SGA 0.10.15: the JSON report on a read set (QualityScores, GenomeSize, BranchClassification, SimulateAssembly, GCDistribution, FragmentSize, KmerDistribution, FirstErrorPosition, ErrorsPerBase, UnipathLength, PCRDuplicates), with the program's unseeded rand() sampling, equal to its standard output. Pairs are adjacent reads. It draws millions of samples: expect seconds to minutes. diploidReferenceMode reports only the branch classification of a reference sequence set; simple only the quality scores.

## Core Documentation Reference

- Source: [Seqeron.Genomics.Alignment/SequenceAssembler.SgaPreqc.cs#L38](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Alignment/SequenceAssembler.SgaPreqc.cs#L38)
- Algorithm: [String Graph Assembly](../../../algorithms/Assembly/String_Graph_Assembly.md)

## Input Schema

| Parameter | Type | Required | Description |
|-----------|------|----------|-------------|
| `reads` | array | Yes | Reads in file order (A, C, G, T; any sequence with simple); pairs adjacent. |
| `qualities` | array | No | Phred+33 qualities, one string per read (omit for FASTA: empty quality arrays). |
| `simple` | boolean | No | --simple (default false). |
| `diploidReferenceMode` | boolean | No | --diploid-reference-mode (default false). |
| `forceEm` | boolean | No | --force-EM (default false). |
| `maxContigLength` | integer | No | --max-contig-length (default 50000). |
| `reference` | array | No | --reference: sequences for the reference GC proportions. |

## Output Schema

| Field | Type | Description |
|-------|------|-------------|
| `json` | string | The JSON report. |
