# run_resfinder

Run the whole ResFinder 4.7.3 analysis on assembled contigs.

## Overview

| Property | Value |
|----------|-------|
| **Server** | Metagenomics |
| **Tool Name** | `run_resfinder` |
| **Method ID** | `MetagenomicsAnalyzer.RunResFinder` |
| **Version** | 1.0.0 |
| **Stability** | Stable |

## Description

ResFinder 4.7.3 (`run_resfinder.py`) on assembled contigs: acquired genes (one `blastn` database per antibiotic class), DisinFinder genes when its database is supplied, PointFinder mutations when `pointDatabase` is supplied, and the phenotype prediction from both. Algorithm: [Antibiotic_Resistance_Detection](../../../algorithms/Metagenomics/Antibiotic_Resistance_Detection.md).

## Core Documentation Reference

- Source: [MetagenomicsAnalyzer.ResFinderRun.cs](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Metagenomics/MetagenomicsAnalyzer.ResFinderRun.cs)

## Input Schema

| Parameter | Type | Required | Description |
|-----------|------|----------|-------------|
| `contigs` | object[] | Yes | Assembled contigs (id + nucleotide sequence). |
| `database` | object | Yes | The ResFinder database (resfinder_db) as file contents. |
| `pointDatabase` | object | No | PointFinder species database: also report point mutations (ResFinder -c). |
| `species` | string | No | Species, a name or ResFinder abbreviation such as ecoli (-s); selects the phenotype panel. |
| `acquired` | boolean | No | Search acquired resistance genes (-acq). |
| `identityThreshold` | number | No | Minimum identity 0-1 of a gene (-t; default 0.90, the command line's own default is 0.80). |
| `coverageThreshold` | number | No | Minimum coverage 0-1 of a gene (-l; default 0.60). |
| `allowedOverlap` | integer | No | Allowed overlap of two genes on a contig in bp (--acq_overlap; default 30). |
| `pointIdentityThreshold` | number | No | Minimum identity 0-1 of a PointFinder gene (-t_p; default 0.80). |
| `pointCoverageThreshold` | number | No | Minimum coverage 0-1 of a PointFinder gene (-l_p; default here 0.60, the command line applies 0.01 when not given). |
| `includeUnknownMutations` | boolean | No | Report point mutations the database does not list as well (-u). |
| `sampleName` | string | No | Sample name written in the tables. |
| `outputAlignments` | boolean | No | Put the alignments in the JSON result (--output_aln). |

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

Arguments that cannot affect the result are rejected (`ArgumentException` naming the parameter): `pointIdentityThreshold`, `pointCoverageThreshold` or `includeUnknownMutations` without `pointDatabase`.

## Limitations

Databases are caller-supplied; none is bundled. The JSON holds no database versions or commits and no command line; where ResFinder's order depends on Python's hash seed the order of first appearance is used; HTML output is not provided.

## Example

**User Prompt:**
> Which antibiotics does this assembly resist according to ResFinder?

The complete input and output are in [run_resfinder.mcp.json](run_resfinder.mcp.json).
