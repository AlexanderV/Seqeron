# calculate_ani

Average Nucleotide Identity (ANI) between two genomes.

## Overview

| Property | Value |
|----------|-------|
| **Server** | Analysis |
| **Tool Name** | `calculate_ani` |
| **Method ID** | `ComparativeGenomics.CalculateANI` |
| **Version** | 1.0.0 |
| **Stability** | Stable |

## Description

Average Nucleotide Identity, ANIb (Goris et al. 2007), computed as pyani does. Genome 1 is cut into consecutive
fragments of `fragmentSize` nt (the trailing remainder is its own fragment). Each fragment is searched in genome 2
with a BLASTN-style search (`-task blastn`: both strands, 11-mer seeds, +2/-3, gap 5+2k, E <= 1e-15). A match counts
when identities / fragment length exceeds `minFragmentIdentity` and (alignment columns - gaps) / fragment length is
at least `minAlignableFraction`. ANI is the mean BLAST identity (identities / columns) of those matches, a fraction
in `[0, 1]`. ANI of about 0.95 corresponds to the 70% DDH species boundary. Returns 0 when no fragment has a
qualifying match, which includes all sequences too short to give a significant hit (a few dozen nt).

Draft genomes: `genome1Contigs` / `genome2Contigs` (`CalculateAniForContigs`, `CalculateReciprocalAniForContigs`); give either the sequence or the contigs of a genome.

## Core Documentation Reference

- Source: [ComparativeGenomics.Ani.cs](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Analysis/ComparativeGenomics.Ani.cs)
- Evidence: `docs/Evidence/COMPGEN-ANI-001-Evidence.md`

## Input Schema

| Parameter | Type | Required | Description |
|-----------|------|----------|-------------|
| `genome1Sequence` | string | No | Genome 1 sequence (query, fragmented); or use genome1Contigs. |
| `genome2Sequence` | string | No | Genome 2 sequence (reference); or use genome2Contigs. |
| `fragmentSize` | integer | No | Fragment size (default 1020). |
| `minFragmentIdentity` | number | No | Identity over the fragment length a match must exceed (0-1, default 0.3). |
| `minAlignableFraction` | number | No | Minimum fraction of the fragment that must align (0-1, default 0.7). |
| `gapped` | boolean | No | Gapped search (default true); false = ungapped BLASTN. |
| `reciprocal` | boolean | No | Average both directions (1->2 and 2->1), default false. |
| `genome1Contigs` | string[] | No | Genome 1 as contigs / replicons (instead of genome1Sequence). |
| `genome2Contigs` | string[] | No | Genome 2 as contigs / replicons (instead of genome2Sequence). |

## Output Schema

| Field | Type | Description |
|-------|------|-------------|
| `ani` | number | Average Nucleotide Identity as a fraction in [0, 1] |

## Errors

| Code | Message |
|------|---------|
| 1001 | Genome sequence cannot be null or empty |
| 1003 | Fragment size must be positive |

## Examples

The two 100-nt examples in `calculate_ani.mcp.json` give 1.0 (identical sequences) and 0.99 (one substitution in
the middle: BLAST identity 99/100), with `fragmentSize` 100.

## Performance

- **Time:** seeding is linear in the sequence lengths; each match adds an X-drop alignment (a band around it). A
  1 Mb pair takes about 12 s per direction; exact tandem repeats and homopolymers are much slower.

## See Also

- [compare_genomes](compare_genomes.md)
- [find_orthologs](find_orthologs.md)
