# run_resfinder_on_reads

Run the whole ResFinder 4.7.3 analysis directly on sequencing reads.

## Overview

| Property | Value |
|----------|-------|
| **Server** | Metagenomics |
| **Tool Name** | `run_resfinder_on_reads` |
| **Method ID** | `MetagenomicsAnalyzer.RunResFinderOnReads` |
| **Version** | 1.0.0 |
| **Stability** | Stable |

## Description

ResFinder 4.7.3 on sequencing reads: every database is mapped with the C# port of KMA 1.4.14, then the same phenotype prediction and result files as `run_resfinder`. Algorithm: [Antibiotic_Resistance_Detection](../../../algorithms/Metagenomics/Antibiotic_Resistance_Detection.md).

## Core Documentation Reference

- Source: [MetagenomicsAnalyzer.ResFinderRun.cs](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Metagenomics/MetagenomicsAnalyzer.ResFinderRun.cs)

## Input Schema

| Parameter | Type | Required | Description |
|-----------|------|----------|-------------|
| `reads` | object[] | Yes | Single-end reads, or the first reads of the pairs (sequence + FASTQ qualities; omit qualities for FASTA). |
| `database` | object | Yes | The ResFinder database (resfinder_db) as file contents. |
| `mates` | object[] | No | Second reads of the pairs, in the same order (omit for single-end). |
| `pointDatabase` | object | No | PointFinder species database: also report point mutations (ResFinder -c). |
| `species` | string | No | Species, a name or ResFinder abbreviation such as ecoli (-s); selects the phenotype panel. |
| `acquired` | boolean | No | Search acquired resistance genes (-acq). |
| `identityThreshold` | number | No | Minimum identity 0-1 of a gene (-t; default 0.90). |
| `coverageThreshold` | number | No | Minimum coverage 0-1 of a gene (-l; default 0.60). |
| `pointIdentityThreshold` | number | No | Minimum identity 0-1 of a PointFinder gene (-t_p; default 0.80). |
| `pointCoverageThreshold` | number | No | Minimum coverage 0-1 of a PointFinder gene (-l_p; ResFinder ignores it for reads). |
| `includeUnknownMutations` | boolean | No | Report point mutations the database does not list as well (-u). |
| `sampleName` | string | No | Sample name written in the tables. |
| `outputAlignments` | boolean | No | Put the alignments in the JSON result (--output_aln). |
| `nanopore` | boolean | No | Long third-generation reads (--nanopore). |
| `templateFasta` | string[] | No | Content of every *.fsa file of the PointFinder species directory in file-name order, to reproduce its KMA index (see find_point_mutations_in_reads). |

`database`: `databaseFasta[]` (`database`, `fasta`), `phenotypesTxt`, `antibioticClassesTxt`, optional `configTxt`, `phenotypePanelsTxt` and `disinfectant` (`databaseFasta[]`, `phenotypesTxt`, `classesTxt`, `configTxt`).

## Output Schema

| Field | Type |
|-------|------|
| `genes[]` | finder, database, referenceId, gene, identity, coverage (percent), alignmentLength, referenceLength, referenceStart/End, contigId, contigStart/End, depth, splitLength |
| `variants[]` | as `find_point_mutations` |
| `phenotypes[]` | antibiotic, classes, resistant, match (0-3), speciesRelevant, genes, variants |
| `resultSummary` | EUCAST abbreviations of the relevant resistances |
| `json` | ResFinder's JSON result file |
| `phenotypeTable` | `pheno_table.txt` |
| `speciesPhenotypeTable` | `pheno_table_<species>.txt`, or null |
| `resFinderFiles`, `disinFinderFiles` | results_tab, results_table, results, resistance gene and genome hit sequences |
| `pointFinderResults`, `pointFinderTable` | PointFinder's two text files |

## Errors

A missing input or database, a duplicated database file, a gene without a phenotype row (ResFinder stops too) or a threshold outside 0-1 is rejected.

Arguments that cannot affect the result are rejected (`ArgumentException` naming the parameter): `pointIdentityThreshold`, `pointCoverageThreshold`, `includeUnknownMutations` or `templateFasta` without `pointDatabase`.

## Limitations

Databases are caller-supplied; none is bundled. The JSON holds no database versions or commits and no command line; where ResFinder's order depends on Python's hash seed the order of first appearance is used; HTML output is not provided.

## Example

**User Prompt:**
> Which antibiotics do these reads indicate resistance to?

The complete input and output are in [run_resfinder_on_reads.mcp.json](run_resfinder_on_reads.mcp.json).
