# compare_assemblies_minhash

Mash bottom-s MinHash comparison of two assemblies (opt-in estimator).

## Overview

| Property | Value |
|----------|-------|
| **Server** | Chromosome |
| **Tool Name** | `compare_assemblies_minhash` |
| **Method ID** | `GenomeAssemblyAnalyzer.CompareAssembliesMinHash` |
| **Version** | 1.0.0 |
| **Stability** | Stable |

## Description

`mash sketch -s` + `mash dist` on the two assemblies (Ondov et al. 2016): canonical k-mers of all contigs (windows with non-ACGT skipped),
MurmurHash3_x64_128 with seed 42 (h1 for k >= 17, its low 32 bits otherwise), bottom-s sketch of the smallest distinct hashes, shared hashes
x among the merged s, Jaccard estimate `j = x/s`, Mash distance `D = -ln(2j/(1+j))/k` (x = s: 0; x = 0: 1) and Mash's binomial p-value.
[compare_assemblies](compare_assemblies.md) stays the exact k-mer comparison; the sketch estimator has sampling error ~ sqrt(J(1-J)/s).

## Core Documentation Reference

- Source: [GenomeAssemblyAnalyzer.MinHashSketch.cs#L63](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Chromosome/GenomeAssemblyAnalyzer.MinHashSketch.cs#L63)

## Input Schema

| Parameter | Type | Required | Description |
|-----------|------|----------|-------------|
| `assembly1` | array | Yes | Assembly 1 sequences `{ id, sequence }`. |
| `assembly2` | array | Yes | Assembly 2 sequences. |
| `name1` / `name2` | string | No | Labels. |
| `kmerSize` | integer | No | k, 1..32 (default 21). |
| `sketchSize` | integer | No | s (default 1000). |
| `seed` | integer | No | MurmurHash3 seed (default 42). |

## Output Schema

`assembly1Name`, `assembly2Name`, `kmerSize`, `sketchSize`, `seed`, `length1`, `length2`, `sketchHashes1/2`, `sharedHashes`, `denominator`,
`jaccardEstimate`, `mashDistance`, `pValue`.

## Errors

| Code | Message |
|------|---------|
| 1001 | Assembly 1 cannot be null |
| 1002 | Assembly 2 cannot be null |
| 1003 | K-mer size must be between 1 and 32 |
| 1004 | Sketch size must be positive |

## Example

Two identical assemblies: `sharedHashes = denominator = 1000`, `jaccardEstimate = 1`, `mashDistance = 0`.

## References

- [GenomeAssemblyAnalyzer.CompareAssembliesMinHash](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Chromosome/GenomeAssemblyAnalyzer.MinHashSketch.cs#L63)
- Ondov BD et al. 2016, Genome Biol 17:132; marbl/Mash `src/mash/CommandDistance.cpp`, `Sketch.cpp`, `hash.cpp`.
