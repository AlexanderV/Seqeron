# find_amr_elements

Antimicrobial resistance, stress and virulence genes in proteins and/or contigs, as NCBI AMRFinderPlus 4.2 reports them (with `--organism` options), against a caller-supplied AMRFinderPlus database.

## Overview

| Property | Value |
|----------|-------|
| **Server** | Metagenomics |
| **Tool Name** | `find_amr_elements` |
| **Method ID** | `MetagenomicsAnalyzer.FindAmrElements` |
| **Version** | 1.0.0 |
| **Stability** | Stable |

## Description

Proteins are searched with blastp (`-task blastp-fast`) against `AMRProt.fa` and with `hmmsearch --cut_tc` against `AMR.LIB`; contigs are searched with tblastn (`-task tblastn-fast`) using the reference proteins as queries. All searches are the library's own, with the parameters of `amrfinder`. The hits are classified as `amr_report` does: curated identity and reference-coverage cut-offs of the family hierarchy (`fam.tsv`), HMM trusted cut-offs, best-hit selection, merging of frameshifted HSPs, fusion proteins and method names. Algorithm: [Antibiotic_Resistance_Detection](../../../algorithms/Metagenomics/Antibiotic_Resistance_Detection.md).

## Core Documentation Reference

- Source: [MetagenomicsAnalyzer.AmrSearch.cs](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Metagenomics/MetagenomicsAnalyzer.AmrSearch.cs)

## Input Schema

| Parameter | Type | Required | Description |
|-----------|------|----------|-------------|
| `databaseDirectory` | string | Yes | Local AMRFinderPlus database directory (`fam.tsv`, `AMRProt.fa`, and `AMR.LIB` for protein input). |
| `proteins` | object[] | No | Proteins (`geneId`, `sequence`), as `-p`. |
| `contigs` | object[] | No | Contigs (`geneId`, `sequence`), as `-n`. At least one of `proteins` and `contigs`. |
| `annotation` | object[] | No | `proteinId`, `contigId`, `start`, `end` (1-based), `forwardStrand`; this or `gffFile` is required when both inputs are given. |
| `gffFile` | string | No | Local GFF file (`-g`), instead of `annotation`; `geneId` of proteins and contigs is then the FASTA defline (`[locus_tag=...]`, ` ID=...;` comments are used). Checked as `gff_check` does. |
| `annotationFormat` | string | No | `--annotation_format`: bakta, genbank (default), microscope, patric, pgap, prodigal, prokka, pseudomonasdb, rast, standard. |
| `pgap` | boolean | No | `--pgap`. |
| `listOrganisms` | boolean | No | `--list_organisms`: only return the taxonomy groups `organism` accepts (`organisms[]`, and the line `amrfinder` prints as `report`); needs `taxgroup.tsv`, `AMRProt-mutation.tsv`, `AMRProt-susceptible.tsv`. |
| `plus` | boolean | No | Also report "plus" elements (`--plus`). |
| `minIdentity` | number | No | 0-1, replaces every curated cut-off (`--ident_min`). |
| `minPartialCoverage` | number | No | 0-0.9, default 0.5 (`--coverage_min`). |
| `reportAllEqual` | boolean | No | `--report_all_equal`. |
| `translationTable` | integer | No | Default 11 (`--translation_table`). |
| `organism` | string | No | `--organism`: point mutations (POINTP / POINTX / POINTN), susceptible proteins and suppression; the directory must hold `taxgroup.tsv`, `AMRProt-mutation.tsv`, `AMRProt-susceptible.tsv/.fa`, `AMRProt-suppress.tsv`, `AMR_DNA-<organism>.fa/.tsv` and, for Escherichia with `plus` and contigs, StxTyper's `stx.prot`. |
| `gpipeOrganism` | boolean | No | `--gpipe_org`: `organism` is a GPipe name mapped through `taxgroup.tsv`. |
| `reportCommon` | boolean | No | `--report_common` (needs `organism` and `plus`). |
| `mutationAll` | boolean | No | `--mutation_all`: also return the table of every point mutation seen (`MutationAllReport`). |

## Output Schema

| Field | Type |
|-------|------|
| `hits[]` | proteinId, contigId, start, stop, strand, elementSymbol, elementName, scope, type, subtype, class, subclass, method, targetLength, referenceLength, coverage, identity, alignmentLength, referenceAccession, referenceName, hmmAccession, hmmDescription, hierarchyNode |
| `report` | the tab-separated report of `amrfinder` |
| `mutationAllReport` | with `mutationAll`: the `--mutation_all` table, else null |
| `organisms` | with `listOrganisms`: the taxonomy groups, else null |

## Errors

A missing database directory, database file or GFF file, no sequences, duplicate identifiers, proteins with contigs but neither `annotation` nor `gffFile`, a GFF file that `gff_check` would reject, or an option out of range is rejected.

Arguments that cannot affect the result are rejected (`ArgumentException` naming the parameter): `gpipeOrganism` or `mutationAll` without `organism` (amrfinder only warns for `--mutation_all`); a non-default `translationTable` without `contigs`.

## Limitations

Without `organism`, point mutations, susceptibility alleles and organism-specific suppression are not applied. No database is bundled.

## Example

**User Prompt:**
> Which resistance genes does this protein carry?

**Expected Tool Call:**
```json
{"tool": "find_amr_elements", "arguments": {"databaseDirectory": "/data/amrfinderplus/latest", "proteins": [{"geneId": "p01_allele", "sequence": "<TEM-1, 286 aa + stop>"}]}}
```

**Response (abridged):**
```json
{"hits": [{"proteinId": "p01_allele", "elementSymbol": "blaTEM-1", "method": "ALLELEP", "scope": "core", "class": "BETA-LACTAM", "coverage": 100, "identity": 100, "hmmAccession": "NF000531.2"}]}
```

The complete input and output are in [find_amr_elements.mcp.json](find_amr_elements.mcp.json).
