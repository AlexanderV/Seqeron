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

## Core Documentation Reference

- Source: [ComparativeGenomics.Ani.cs](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Analysis/ComparativeGenomics.Ani.cs)
- Evidence: `docs/Evidence/COMPGEN-ANI-001-Evidence.md`

## Input Schema

| Parameter | Type | Required | Description |
|-----------|------|----------|-------------|
| `genome1Sequence` | string | Yes | Query genome (fragmented), min length 1 |
| `genome2Sequence` | string | Yes | Reference genome, min length 1 |
| `fragmentSize` | integer | No | Fragment length in nt (default 1020, > 0) |
| `minFragmentIdentity` | number | No | Identity over the fragment length a match must exceed (default 0.3) |
| `minAlignableFraction` | number | No | Minimum aligned fraction of the fragment (default 0.7) |
| `gapped` | boolean | No | Gapped search (default true); false = ungapped BLASTN |
| `reciprocal` | boolean | No | Mean of both directions (default false) |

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
