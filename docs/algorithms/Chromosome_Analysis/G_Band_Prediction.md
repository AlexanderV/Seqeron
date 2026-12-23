# G-Band Prediction (In Silico Chromosome Staining)

| Field | Value |
|-------|-------|
| Algorithm Group | Chromosome Analysis |
| Test Unit ID | CHROM-GBAND-001 |
| Related Projects | Seqeron.Genomics.Chromosome |
| Implementation Status | Production |
| Last Reviewed | 2026-12-23 |

## 1. Overview

`ChromosomeAnalyzer.PredictGBands` predicts the Giemsa banding pattern of a chromosome from its sequence with the two-window method of
Niimura & Gojobori (2002).[1]

## 2. Scientific Basis

- "Giemsa-dark bands are locally GC-poor regions compared with the flanking regions."[1] A fixed GC threshold does not give the bands:
  comparing the window with the chromosome average gave "completely different patterns".[1]
- "850-level Giemsa bands are best correlated with the difference in GC content between a local window of 2.5 megabases and a regional
  window of 9.3 megabases."[1] The two sizes maximise the similarity to the ideogram of Francke (1994) over 43 arms.
- Darker bands are GC-poorer: mean GC content 36.5, 38.0, 40.3 and 41.8 % for the four intensities.[1]

## 3. Algorithm

1. Split the chromosome at the given centromere. Each arm is stained by itself.
2. At every step (10 kb) compare the GC content of the two windows centred on it. Windows are cut at the arm ends; only A, C, G and T
   count. Lower local than regional GC content: dark. Otherwise: light.
3. Join equal neighbouring steps to bands.
4. The intensity of a dark band is the level whose published mean GC content is closest to that of the band: `gpos100`, `gpos75`,
   `gpos50`, `gpos25`. Light bands are `gneg`, the centromere is `acen` (UCSC cytoBand names).
5. Number the bands of each arm from the centromere outwards.

Time O(sequence length), no extra memory (sliding counts). About 1-6 s per human chromosome.

Steps without A/C/G/T in the local window, and steps whose two windows both hold the whole arm, are not called.

## 4. Contract

| Parameter | Default | Constraint |
|-----------|---------|------------|
| `centromereStart`, `centromereEnd` | `null` | inside the sequence, start ≤ end; end defaults to start |
| `localWindow` | 2,500,000 | ≥ 1 |
| `regionalWindow` | 9,300,000 | > `localWindow` |
| `step` | 10,000 | 1 to `localWindow` |

| Case | Result |
|------|--------|
| null or empty sequence | no bands |
| centromere not given | one arm, empty band names |
| centromere 0-0 | telocentric: only q bands |
| parameter out of range | `ArgumentOutOfRangeException` |
| `centromereEnd` alone | `ArgumentException` |

Coordinates are 0-based and half-open. Names are `{chromosome}p{n}`, `{chromosome}q{n}` and `{chromosome}cen`.

## 5. Agreement with the UCSC ideogram

GRCh38 against the UCSC `cytoBand` track; centromere = `acen` bands; stalks and `gvar` bands are not compared. The C# output
equals that of the independent script `gband_oracle.py` for all 1370 bands.

| Measure | Value | Shuffled 10-kb fragments |
|---------|-------|--------------------------|
| Same dark/light call | 71.8 % of 2.83 Gb | 50.1 % |
| Cohen's kappa | 0.43 | 0.00 |
| Sensitivity / specificity for dark | 70.7 % / 73.0 % | 50 % / 50 % |
| Similarity score S of the paper, sum of 43 arms | 144.6 | −51.8 |
| Arms better than shuffled (P < 0.05) | 39 of 43 | |

The paper reports 33 of 43 arms with the draft genome of 2000. The best arm is 3q in both (S = 9.46 here, 7.22 there); Yp and Yq fail in
both. The mean GC content of the correctly dark sequence is 36.2, 37.9, 40.4 and 42.7 % for gpos100 to gpos25, close to the published
means. The intensity is right for 54 % of it (28 % by chance) and right or one level off for 94 %.

## 6. Limits

- Numbers are not ISCN band names (`1p36.33`): ISCN numbers bands within regions, whose borders are cytological landmarks.
- Bands shorter than the local window are missed, and the regional window is cut near arm ends.[1]
- Window sizes and mean GC contents are human. For other genomes the relative staining still holds as a definition, but it is not validated.
- The former fields and parameters `GeneDensity` (= 2 × GC), `bandSize` and the GC thresholds 0.37 / 0.45 had no source and are removed.

## 7. Related Material

- Tests: [ChromosomeAnalyzer_GBands_Tests.cs](../../../tests/Seqeron/Seqeron.Genomics.Tests/Unit/Chromosome/ChromosomeAnalyzer_GBands_Tests.cs)
- Specification: [CHROM-GBAND-001.md](../../../tests/TestSpecs/CHROM-GBAND-001.md) · Evidence: [CHROM-GBAND-001-Evidence.md](../../Evidence/CHROM-GBAND-001-Evidence.md)
- Source: [ChromosomeAnalyzer.CytogeneticBands.cs](../../../src/Seqeron/Algorithms/Seqeron.Genomics.Chromosome/ChromosomeAnalyzer.CytogeneticBands.cs)

## 8. References

1. Niimura Y, Gojobori T. 2002. In silico chromosome staining: reconstruction of Giemsa bands from the whole human genome sequence. PNAS 99:797-802. https://pmc.ncbi.nlm.nih.gov/articles/PMC117385/
