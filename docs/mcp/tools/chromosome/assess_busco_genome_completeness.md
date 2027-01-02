# assess_busco_genome_completeness

BUSCO genome-mode completeness with BUSCO's default eukaryote pipeline (BUSCO >= 5.7: Miniprot; no species training): the lineage reference proteins (refseq_db.faa; ids '<busco id>_<n>...') are mapped to the assembly with the miniprot port (sketch index, chaining, region refinement, nasw alignment; command line 'miniprot --trans -u -I --outs 0.95 --gff': maximum intron from the genome size, hits scoring >= 0.95 x the best kept), the hits are grouped by BUSCO id and a hit overlapping a better hit of its group by > 80 % is dropped (MiniprotAlignRunner.parse_output), the translated protein of every hit (##STA) is searched with that BUSCO's profile HMM (hmmsearch parity: filter cascade, null2, E-value over the BUSCO's proteins), and the domain tables go through BUSCO's hmmer.py (length rule of datasetVersion, duplicate removal, 0.85 x best-score filter), GenomeAnalysis.validate_output (exon-level overlap resolution between different BUSCOs with trimming) and the miniprot branch of consolidate_busco_lists (copies without internal stop preferred). Returns the counts (single-copy, duplicated, fragmented, missing, C:S:D:F:M percentages), per-BUSCO calls with gene ids contig:start-end, the genes, the percentage of Complete BUSCOs with internal stops and the average identity. stopCodonSource 'busco' (default) reproduces BUSCO's stop_codon_count, which reads PAF column 17 (da:i:, distance to the start codon) instead of st:i:; 'miniprot' uses the in-frame stop count.

## Overview

| Property | Value |
|----------|-------|
| **Server** | Chromosome |
| **Tool Name** | `assess_busco_genome_completeness` |
| **Method ID** | `GenomeAssemblyAnalyzer.AssessBuscoGenomeCompleteness` |
| **Version** | 1.0.0 |
| **Stability** | Stable |

## Description

BUSCO genome-mode completeness with BUSCO's default eukaryote pipeline (BUSCO >= 5.7: Miniprot; no species training): the lineage reference proteins (refseq_db.faa; ids '<busco id>_<n>...') are mapped to the assembly with the miniprot port (sketch index, chaining, region refinement, nasw alignment; command line 'miniprot --trans -u -I --outs 0.95 --gff': maximum intron from the genome size, hits scoring >= 0.95 x the best kept), the hits are grouped by BUSCO id and a hit overlapping a better hit of its group by > 80 % is dropped (MiniprotAlignRunner.parse_output), the translated protein of every hit (##STA) is searched with that BUSCO's profile HMM (hmmsearch parity: filter cascade, null2, E-value over the BUSCO's proteins), and the domain tables go through BUSCO's hmmer.py (length rule of datasetVersion, duplicate removal, 0.85 x best-score filter), GenomeAnalysis.validate_output (exon-level overlap resolution between different BUSCOs with trimming) and the miniprot branch of consolidate_busco_lists (copies without internal stop preferred). Returns the counts (single-copy, duplicated, fragmented, missing, C:S:D:F:M percentages), per-BUSCO calls with gene ids contig:start-end, the genes, the percentage of Complete BUSCOs with internal stops and the average identity. stopCodonSource 'busco' (default) reproduces BUSCO's stop_codon_count, which reads PAF column 17 (da:i:, distance to the start codon) instead of st:i:; 'miniprot' uses the in-frame stop count.

## Core Documentation Reference

- Source: [GenomeAssemblyAnalyzer.BuscoGenome.cs#L343](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Chromosome/GenomeAssemblyAnalyzer.BuscoGenome.cs#L343)
- Algorithm: [Assembly Completeness](../../../algorithms/Assembly/Assembly_Completeness.md)

## Input Schema

| Parameter | Type | Required | Description |
|-----------|------|----------|-------------|
| `assembly` | array<object> | Yes | Assembled nucleotide sequences (id, sequence). |
| `refseqProteins` | array<object> | Yes | Lineage reference proteins (refseq_db.faa): id '<busco id>_<n>[:...]' (the BUSCO id is the text before the first '_'), sequence = amino acids. |
| `profiles` | array<object> | Yes | Profile HMMs: id = BUSCO id, sequence = HMMER3 text of the model. |
| `scoresCutoff` | string | Yes | BUSCO scores_cutoff file content: one 'id score' per line. |
| `lengthsCutoff` | string | Yes | BUSCO lengths_cutoff file content: odb10 'id ? sd length', odb12.2 'id median scaled_MAD' per line; ignored (may be empty) for datasetVersion odb12. |
| `datasetVersion` | string | No | BUSCO 6.1.0 length rule: 'odb10' (default), 'odb12' (legacy) or 'odb12.2'. (default: odb10) |
| `stopCodonSource` | string | No | 'busco' (default, verbatim BUSCO: PAF column 17 = da:i:) or 'miniprot' (in-frame stops, st:i:). (default: busco) |
| `hmmerFilters` | boolean | No | Apply the hmmsearch filter cascade (default true; false = --max). (default: true) |
| `miniprotKmer` | integer | No | miniprot -k (default 6). (default: 6) |
| `miniprotMinOrfLength` | integer | No | miniprot -L, codons (default 30). (default: 30) |

## Output Schema

`summary` (as [assess_protein_completeness](assess_protein_completeness.md): `totalGenes`, `complete`, `completeSingleCopy`, `completeDuplicated`, `fragmented`, `missing`, `completenessPercent`, `duplicationPercent`, `buscoNotation`), `calls` (`profileId`, `class` = Single / Duplicated / Fragmented / Missing, `geneIds` = BUSCO short ids `contig:start-end`, `bestScore`, null for a Missing BUSCO), `genes` (the miniprot genes after BUSCO's 80 % overlap filter: `geneId` = `protein|contig:start-end|strand`, `buscoId`, `exons`, `protein` (##STA), `stopCodonCount`, `identity`, `score`, ...), `stopCodonPercent` (BUSCO `e_percent`), `averageIdentity`.

## Notes

- BUSCO calls `miniprot -t N -d ref.mpi genome`, then `miniprot --trans -u -I --outs 0.95 -t N --gff ref.mpi refseq_db.faa`, then `hmmsearch --domtblout --cpu 1 hmms/<busco>.hmm <busco>.faa`; this tool runs the same stages in memory with the Seqeron ports (`map_miniprot_protein`, `assess_profile_completeness`).
- `-I`: maximum intron = clamp(int(sqrt(genome size) x 3.6 + 1), 10000, 300000), also the chaining bandwidth.
- Deviations (documented in Assembly_Completeness.md): the order of proteins inside a BUSCO's `.faa` (a Python set in BUSCO) does not influence the result; `np.argsort` ties of the overlap max-scores are ordered stable-ascending then reversed; HMMER's 'X' expected score is approximated by background odds.
- The default miniprot search needs a clean ORF of >= 30 codons and 3 chained k-mers per gene (miniprot sensitivity limit, BUSCO documents "may underperform for highly divergent assemblies").

## Errors

| Code | Message |
|------|---------|
| 1001 | Assembly cannot be null |
| 1002 | Reference proteins cannot be null |
| 1003 | Profiles cannot be null |
| 1004 | Scores cutoff cannot be null |
| 1005 | Lengths cutoff cannot be null |

## References

- BUSCO 6.1.0 (Manni et al. 2021): `busco_tools/miniprot.py`, `analysis/GenomeAnalysis.py`, `busco_tools/hmmer.py`, `busco_tools/base.py`; miniprot (Li 2023) `main.c`, `options.c`, `format.c`. Oracle: `tools/review/oracles/B10/busco_genome_oracle.py`.
- [assess_profile_completeness](assess_profile_completeness.md), [map_miniprot_protein](map_miniprot_protein.md), [find_spliced_protein_hits](find_spliced_protein_hits.md)
