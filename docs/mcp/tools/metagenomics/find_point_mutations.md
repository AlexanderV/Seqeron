# find_point_mutations

PointFinder as run by ResFinder 4.7.3: chromosomal point mutations that confer antibiotic resistance in assembled contigs, against one caller-supplied species database (genes, mutation table, reference sequences).

## Overview

| Property | Value |
|----------|-------|
| **Server** | Metagenomics |
| **Tool Name** | `find_point_mutations` |
| **Method ID** | `MetagenomicsAnalyzer.FindPointMutations` |
| **Version** | 1.0.0 |
| **Stability** | Stable |

## Description

Each gene of `genes.txt` is searched with blastn (megablast, both strands, the `BlastNucleotideSearch` and cgecore hit selection of `find_resistance_genes`); the hits of a gene are joined and the gene is used when their coverage reaches `coverageThreshold`. The hit is compared with the reference codon by codon (standard code: substitutions, in-frame insertions and deletions, frameshifts, premature stop codons) or nucleotide by nucleotide (genes of `RNA_genes.txt` and the promoter part of `x-promoter-size-Nbp` genes), the variations are looked up in the mutation table and the resistance per antibiotic is derived, with ResFinder's required-mutation rule. Algorithm: [Antibiotic_Resistance_Detection](../../../algorithms/Metagenomics/Antibiotic_Resistance_Detection.md).

## Core Documentation Reference

- Source: [MetagenomicsAnalyzer.PointFinder.cs](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Metagenomics/MetagenomicsAnalyzer.PointFinder.cs)

## Input Schema

| Parameter | Type | Required | Description |
|-----------|------|----------|-------------|
| `contigs` | object[] | Yes | Assembled contigs (id + nucleotide sequence). |
| `database` | object | Yes | One species directory as file contents: `genesTxt`, `mutationTable` (phenotypes.txt), `geneFasta` (`gene` + `fasta` for every gene), optional `rnaGenesTxt`, `antibioticClassesTxt` and `tableFormat` (`phenotypes` default, or `resistens-overview`). |
| `identityThreshold` | number | No | Minimum identity 0-1 of a hit (ResFinder `-t_p`; default 0.80). |
| `coverageThreshold` | number | No | Minimum coverage 0-1 of a gene (ResFinder `-l_p`; default here 0.60, the 4.7.3 command line applies 0.01 when it is not given). |
| `includeUnknownMutations` | boolean | No | Also report mutations the database does not list (`-u`). |
| `ignoreIndels` | boolean | No | `--ignore_indels`. |
| `ignoreStopCodons` | boolean | No | `--ignore_stop_codons`. |
| `genes` | string[] | No | Search only these genes (ResFinder `-g`; its 4.7.3 run stops after writing the text files, here the full result is returned). |
| `species` | string | No | Species name printed in the text report. |
| `correctReferenceDefects` | boolean | No | Correct three ResFinder 4.7.3 defects: drug and PMID strings of the stop-codon section and of legacy tables are joined character by character (`R, i, f, a, ...`); a required mutation is only seen when its gene was searched earlier; `-g` drops the excluded section. Default false: identical to ResFinder. |

## Output Schema

| Field | Type |
|-------|------|
| `regions[]` | gene, referenceId, contigId, identity, coverage (percent), alignmentLength, referenceLength, referenceStart, referenceEnd, contigStart, contigEnd |
| `variants[]` | gene, referenceId, name (`p.S83L`, `r.100A>G`, `n.-12C>T`), type (`sub`/`ins`/`del`), position, endPosition, referenceCodon, variantCodon, change, referenceAa, variantAa, known |
| `phenotypes[]` | antibiotic, classes, resistant, variants, pmids |
| `results` | ResFinder's `PointFinder_results.txt` |
| `table` | ResFinder's `PointFinder_table.txt` (with `includeUnknownMutations` the unknown-mutation report) |

## Errors

A missing contig or database, an unknown tableFormat, a repeated or missing reference file, an unreadable table row, a threshold outside 0-1 or a gene that genes.txt lacks is rejected.

## Limitations

Assembled contigs; for sequencing reads use `find_point_mutations_in_reads`. ResFinder's JSON file and phenotype tables: `run_resfinder`. Databases are caller-supplied; none is bundled.

## Example

**User Prompt:**
> Does this contig carry a known resistance mutation in geneA, and which other mutations does it have?

**Expected Tool Call:**
```json
{"tool": "find_point_mutations", "arguments": {"contigs": [{"geneId": "c1", "sequence": "<210 bp gene with 60 bp flanks on each side>"}], "database": {"genesTxt": "geneA\n", "mutationTable": "<phenotypes.txt: S12L>", "geneFasta": [{"gene": "geneA", "fasta": ">geneA_1_FIX001.1\n<210 bp>"}], "antibioticClassesTxt": "Quinolone\tUnknown Quinolone\tCiprofloxacin\tNalidixic acid\n"}, "includeUnknownMutations": true, "species": "fixture"}}
```

**Response (abridged):**
```json
{"regions": [{"gene": "geneA", "referenceId": "geneA_1_FIX001.1", "contigId": "c1", "identity": 98.0952, "coverage": 100, "contigStart": 61, "contigEnd": 270}], "variants": [{"name": "p.S12L", "known": true}, {"name": "p.V17W", "known": false}], "phenotypes": [{"antibiotic": "nalidixic acid", "resistant": true}, {"antibiotic": "ciprofloxacin", "resistant": true}]}
```

The complete input and output are in [find_point_mutations.mcp.json](find_point_mutations.mcp.json).
