# assemble_spades_hmm

SPAdes assembly followed by the HMM-guided gene-cluster stage (`spades.py --custom-hmms`, `--corona`, `--bio`).

## Overview

| Property | Value |
|----------|-------|
| **Server** | Analysis |
| **Tool Name** | `assemble_spades_hmm` |
| **Method ID** | `SequenceAssembler.AssembleDeBruijnSpadesHmm` |
| **Version** | 1.0.0 |
| **Stability** | Stable |

**Dataset-YAML libraries (B10 P30, F5900-).** `contigLibraries[].type` also takes `tslr` (long reads mapped like short reads, gaps closed by the POA consensus of at least two reads, a long-read extender and scaffolder; with BayesHammer the reads are corrected too, `qualities` = their FASTQ qualities) and `path-extend-contigs` (mapped for repeat resolution only: an extender after the paired-end ones, no scaffolder, no gap closing; refused with BayesHammer, as `spades.py` needs FASTA for it). Both are refused in mode rna. Merged reads (`mergedReadIndices`) are accepted for every paired-library type and for `single` libraries.

## Description

Assembles the reads as SPAdes 3.15.5 does, breaks the final scaffolds at gaps, searches both strands with your HMMER3 profiles or
query sequences (amino-acid models in three frames per strand, DNA models on the strand as it is; gathering cutoffs, F1 0.02,
F2 and F3 0.001, Z = 3 x the number of broken scaffolds, one random generator per model that is never re-seeded), builds the domain graph
(edges along the scaffolds and along short paths of the assembly graph) and writes every path through it as a gene cluster.
Hits that cover less than a tenth of the model are skipped.

- `hmmMode` `custom` (`--custom-hmms`, default; any `assemblyMode`), `corona` (rnaviral assembly, coronaSPAdes) or `bio`
  (meta assembly, biosyntheticSPAdes: an ordering needs the whole component, domains may repeat according to coverage).
- `proteinQueries` / `dnaQueries` are the `.aa` and `.fa` / `.fna` files of `--custom-hmms`: every FASTA record becomes a
  single-sequence model as HMMER's `p7_SingleBuilder` builds it (BLOSUM62 / DNA1, gap open 0.1, extend 0.4, calibrated with seed 42).
  When several inputs are given the profiles come first, then the protein and the DNA queries.
- The library ships no profiles. A SPAdes installation has its own under `share/spades/coronaspades_hmms` and
  `share/spades/biosynthetic_spades_hmms`; pass the texts concatenated (old `HMMER3/b` files must be converted with
  `hmmconvert` first).
- `careful` / `mismatchCorrection`: the mismatch corrector of `spades.py` runs on contigs and scaffolds; `geneClusters`, `matches`, `hmmStatistics` and
  `domainGraphDot` come from the uncorrected assembly, as in `spades.py` (`correction_stage.py` runs after `spades-core`).
- `libraries` (typed / oriented paired, mate-pair and single-read libraries, as in `assemble_de_bruijn_spades`) replaces `insertSize`;
  `contigLibraries` and `coverageCutoff` are `--trusted-contigs` / `--untrusted-contigs` / `--pacbio` / `--nanopore` / `--sanger` / `--fl-rna` and `--cov-cutoff`.
- `domainGraphDot` vertex names are `path_frame_n`; the path numbers are this implementation's, not those of SPAdes.
- With `assemblyMode` `metaplasmid` the last repeat resolution runs on the graph emptied by the coverage cut-offs, so SPAdes
  (and this tool) finds no domains.

## Core Documentation Reference

- Source: [SequenceAssembler.SpadesDomains.cs](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Alignment/SequenceAssembler.SpadesDomains.cs), [Plan7SpadesDomainMatcher.cs](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Analysis/Plan7SpadesDomainMatcher.cs)
- Algorithm: [De_Bruijn_Graph_Assembly.md](../../../algorithms/Assembly/De_Bruijn_Graph_Assembly.md), section 5.3.4e

## Input Schema

| Parameter | Type | Required | Description |
|-----------|------|----------|-------------|
| `reads` | array of string | Yes | All reads: with `insertSize` consecutive mates of one library (an even number); with `libraries` the reads the libraries index; unpaired otherwise |
| `hmmText` | string | No | HMMER3 ASCII profiles (amino acids or DNA, calibrated), each ending with `//`; needed unless queries are given |
| `insertSize` | number | No | Insert size of the paired library (checked only; SPAdes estimates it) |
| `hmmMode` | string | No | `custom` (default), `corona` or `bio` |
| `assemblyMode` | string | No | For `custom`: `default`, `sc`, `isolate`, `meta`, `plasmid`, `metaplasmid`, `metaviral`, `rnaviral`, `rna` |
| `kSizes` | array of integer | No | Odd k sizes; default as `spades.py` for the mode |
| `careful` | boolean | No | `spades.py --careful` (default false): careful configuration and mismatch corrector; refused in isolate, meta, metaplasmid, metaviral, rnaviral and rna modes |
| `proteinQueries` | string | No | Protein query sequences in FASTA (`.aa` file of `--custom-hmms`) |
| `dnaQueries` | string | No | DNA query sequences in FASTA (`.fa` / `.fna` file of `--custom-hmms`) |
| `libraries` | array | No | `{ insertSize, insertSizeDeviation?, orientation?, readIndices?, type?, separateSingleReads? }`; `type` paired-end (default), hq-mate-pairs, mate-pairs, single. Not with `insertSize` |
| `coverageCutoff` | string | No | `--cov-cutoff`: off (default), auto or a positive value |
| `contigLibraries` | array | No | `{ contigs, type? }`; `type` trusted-contigs (default), untrusted-contigs, pacbio, nanopore, sanger, fl-rna |
| `mismatchCorrection` | boolean | No | The corrector on / off independently of `careful` (default: as `careful`) |
| `outputFiles` | boolean | No | Also return the spades.py output directory (default false): 'files' [{name, content}]: raw_contigs.fasta, raw_scaffolds.fasta, raw_scaffolds.paths, contigs.paths, scaffolds.fasta (the gene clusters, as spades.py names them in this mode), hmm_statistics.txt, domain_graph.dot, before_rr.fasta, assembly_graph.fastg, assembly_graph_with_scaffolds.gfa, assembly_graph_after_simplification.gfa (meta / bio: first_pe_contigs.fasta and strain_graph.gfa; rna: the transcript files keep their names) and bgc_in_gfa/<cluster>_<candidate>.gfa. |
| `readCovThreshold` | integer | No | spades.py --read-cov-threshold (default 0 = off): the graph is built only from the reads whose median (k+1)-mer multiplicity is at least this. |
| `assemblyGraph` | string | No | spades.py --assembly-graph: the text of a GFA 1 file. The graph is loaded instead of constructed and simplified from the reads (which only give pair information): segments need sequences (raw coverage KC:i), links one common odd overlap k such as 55M; kSizes omitted = that k. With hmmMode bio / assemblyMode meta only one paired library. |

## Output Schema

| Field | Type | Description |
|-------|------|-------------|
| `contigs`, `scaffolds` | array of string | `raw_contigs.fasta` and `raw_scaffolds.fasta` of `spades.py` |
| `geneClusters` | array | `{ name, sequence, cluster, candidate, domains, gfa }`: the record of `gene_clusters.fasta` and the text of `bgc_in_gfa/{cluster}_{candidate}.gfa` |
| `hmmStatistics` | string | `hmm_statistics.txt` |
| `domainGraphDot` | string | `domain_graph.dot` |
| `matches` | array | `{ contig, model, start, end }` per accepted domain alignment |
| `files` | array | With `outputFiles`: `[{name, content}]` of the `spades.py` output directory (HMM-mode names). |

## Errors

| Code | Message |
|------|---------|
| 1001 | At least one read is required |
| 1002 | Profile text cannot be null or empty |
| 1003 | insertSize must be positive and paired reads must come as consecutive mates |
| 1004 | hmmMode must be 'custom', 'corona' or 'bio' |
| 1005 | assemblyMode applies to hmmMode custom only |
| 1006 | assemblyMode must be default, sc, isolate, meta, plasmid, metaplasmid, metaviral, rnaviral or rna |
| 1007 | Not a valid HMMER3 profile or query FASTA, or a refusal of the assembly (as `spades.py`) |
| 1008 | Give insertSize (one library of consecutive mates) or libraries, not both |
