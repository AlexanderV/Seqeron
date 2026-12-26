# Heterochromatin Regions

| Field | Value |
|-------|-------|
| Algorithm Group | Chromosome Analysis |
| Test Unit ID | CHROM-HETERO-001 |
| Related Projects | Seqeron.Genomics.Chromosome, Seqeron.Genomics.Alignment, Seqeron.Genomics.Analysis |
| Implementation Status | Production |
| Last Reviewed | 2026-12-23 |

## 1. Overview

`ChromosomeAnalyzer.FindHeterochromatinRegions` finds the DNA that carries constitutive heterochromatin and names each region by its repeat.

## 2. Scientific Basis

"In most organisms, the bulk of constitutive heterochromatin forms at pericentromeric regions and at telomeres, and these gene-poor areas
are usually made of tandem repetitions, also named satellites, that vary in size from 5 bp to a few hundred bp."[1] "In human beings,
centromeres consist mainly of alpha satellites and pericentromeres of chromosome specific satellite repeats, including satellites I, II
and III."[1]

The human families are those of the T2T-CHM13 annotation:[2]

| `HeterochromatinType` | Annotation class | Reference |
|-----------------------|------------------|-----------|
| `AlphaSatellite` | hor, dhor, mon | 37 monomers of `LoadSuprachromosomalFamilyReference` |
| `HumanSatellite1A` | hsat1A ("regions identified as SAR"[2]) | Dfam SAR |
| `HumanSatellite1B` | hsat1B ("regions annotated as HSATI"[2]) | Dfam HSATI; HSAT6 = AT-rich part of the same 3.6-kb unit |
| `HumanSatellite2` | hsat2 | Dfam HSATII |
| `HumanSatellite3` | hsat3 | (CATTC)n[2][3] |
| `BetaSatellite` | bsat | Dfam BSR, BSRa, BSRb, BSRd, BSRf |
| `GammaSatellite` | gsat | Dfam GSAT, GSATII, GSATX |
| `OtherCentromericSatellite` | part of censat | Dfam HSAT4, HSAT5, CER, D20S16, ACRO1, SATR1, SATR1v, SATR2, SST1, SST1v and 13 records of families found in CHM13[6]; (CCAAGCCAG)n; the 125-bp unit of DYZ19 (chrY) |
| `Telomere` | – | TTAGGG, `AnalyzeTelomeres` |
| `UnclassifiedTandemRepeat` | – | none; only on request |

## 3. Algorithm

1. Decompose the sequence into copies of all references on both strands (`MonomerDecomposer`, the string decomposition behind
   `DecomposeAlphaSatellite`;[4] a consensus longer than 200 bp is cut into pieces). Sequences are processed in parallel pieces of 500 kb.
2. Keep copies with at least 65 % identity, the limit calibrated for `DecomposeAlphaSatellite`; 72.5 % for satellite 1A. Undetermined bases at the ends of a copy, next to an assembly gap, are cut off.
   Undetermined bases match nothing.
3. Join copies of one class at most `maxGap` apart. Keep regions with at least `minRepeatLength` bases in copies and 30 % coverage.
4. Add the telomeres found by `AnalyzeTelomeres` at the sequence ends.
5. With `minUnclassifiedLength`: mask the regions found so far and add every tandem array of at least that length, with units of 5-500 bp,
   that the Tandem Repeats Finder model finds.

Chosen limits (calibrated on CHM13v2.0 chromosomes 9, 19, 21, 22 and Y, not published): 72.5 % for satellite 1A, because the AT-rich part of
the satellite 1B unit reaches 65-72 %; 30 % coverage, because wrong regions made of regularly spaced single copies stay below 20 % and correct
ones above 30 %; 2 kb, see section 5. The gap of 5 kb is the merging distance of the T2T annotation of satellites 2 and 3
(README of `Assembly_HSat2and3`, Altemose).

Time O(length × total reference length): 4 to 7 min for chromosomes of 100 to 150 Mb on 4 cores that ran other work too. The search for
unclassified arrays adds several minutes (about 5 min for chr21).

## 4. Contract

| Parameter | Default | Constraint |
|-----------|---------|------------|
| `minRepeatLength` | 2000 | ≥ 1; not applied to telomeres |
| `maxGap` | 5000 | ≥ 0 |
| `minUnclassifiedLength` | `null` (not searched) | ≥ 1 |

Null or empty sequence: no regions. Coordinates are 0-based and half-open, ordered by start. Regions of different classes can overlap where the
repeats alternate. The position on the chromosome has no influence, except that telomeres are at the ends.

## 5. Agreement with the T2T annotation

CHM13v2.0 against censat v2.1, in bases, per class sensitivity / precision. The limits and the reference set were chosen on the calibration
chromosomes and then applied unchanged to the others:

- Calibration: chromosomes 9, 19, 21, 22 and Y, complete (371 Mb).
- Held out: chromosomes 13-18 and 20, complete (642 Mb), and the annotated centromeric spans of 1-8, 10-12 and X (177 Mb).

| Class | Calibration, annotated | Calibration | Held out, annotated | Held out |
|-------|------------------------|-------------|---------------------|----------|
| AlphaSatellite | 14.71 Mb | 98.2 / 99.8 % | 70.95 Mb | 98.5 / 99.9 % |
| HumanSatellite1A | 1.83 Mb | 99.99 / 100.0 % | 11.56 Mb | 100.0 / 99.9 % |
| HumanSatellite1B | 14.68 Mb | 99.95 / 99.5 % | 0.63 Mb | 98.4 / 91.1 % |
| HumanSatellite2 | 0.17 Mb | 98.3 / 97.6 % | 28.54 Mb | 99.95 / 99.9 % |
| HumanSatellite3 | 53.51 Mb | 99.99 / 99.8 % | 15.82 Mb | 99.95 / 98.7 % |
| BetaSatellite | 5.29 Mb | 95.8 / 99.7 % | 3.32 Mb | 94.6 / 99.6 % |
| GammaSatellite | 0.11 Mb | 98.0 / 97.6 % | 0.54 Mb | 97.9 / 98.2 % |
| OtherCentromericSatellite | 2.56 Mb | 82.0 / 77.5 % | 3.53 Mb | 84.1 / 79.7 % |

Bases outside the annotated centromeric regions count as errors in the complete chromosomes. In the spans nothing lies outside, so their precision is
an upper limit.

`OtherCentromericSatellite`:

- Before the CHM13 families were added (seven Dfam records, 3 kb): 54.4 / 90.3 % on the calibration and 40.4 / 80.4 % on the held-out data.
- 2.83 Mb of the annotated "censat" of chrY are arrays of genes (TSPY, RBMY, DAZ, CDY). They are left out of the table; with them the calibration
  sensitivity is 39.0 %.
- Many errors of precision are real satellites that the annotation does not cover, because it is limited to the centromeric regions: SST1 arrays
  at chr19:38,813,720-38,984,883 and chr19:39,943,917-40,108,486 (Dfam: "found on human chromosomes 19 and 4, far from the centromere or
  telomere"), and 78 kb of D20S16 on chr20q13.
- The families of Hoyt et al. and the DYZ19 unit come from CHM13 itself. Expect lower values on other genomes.

Minimum length, chosen on the calibration data:

| `minRepeatLength` | GammaSatellite | OtherCentromericSatellite | HumanSatellite3 | HumanSatellite1B |
|-------------------|----------------|---------------------------|-----------------|------------------|
| 1000, calibration | 98.0 / 97.6 % | 84.1 / 76.9 % | 99.99 / 99.6 % | 99.95 / 99.1 % |
| 2000, calibration | 98.0 / 97.6 % | 82.0 / 77.5 % | 99.99 / 99.8 % | 99.95 / 99.5 % |
| 3000, calibration | 80.2 / 97.3 % | 79.9 / 77.5 % | 99.99 / 99.9 % | 99.95 / 99.7 % |
| 1000, held out | 98.2 / 98.2 % | 86.2 / 79.5 % | 99.96 / 97.9 % | 98.4 / 74.9 % |
| 2000, held out | 97.9 / 98.2 % | 84.1 / 79.7 % | 99.95 / 98.7 % | 98.4 / 91.1 % |
| 3000, held out | 94.0 / 98.8 % | 79.7 / 80.7 % | 99.95 / 99.3 % | 98.4 / 97.9 % |

2 kb keeps the gamma-satellite arrays. Its cost is short islands of satellite 1B and 3, mostly outside the annotated regions. Use 3000 where these
matter more.

## 6. Limits

- Heterochromatin is a chromatin state. Facultative heterochromatin, silenced transposons and rDNA are not found, and the kinetochore part of
  an alpha-satellite array is not heterochromatic.
- Annotated families without a reference: HSAT5v1, HSAT5v2 and the composites MER5A1r and DNM1r (reason: Resources/README.md), and some
  repeats that have no consensus.
- References are human. For other species use `minUnclassifiedLength`; such arrays include minisatellites that are not heterochromatic.
- The former version called windows with 50 % repeated 15-mers heterochromatin and named them by position (< 5 %, 45-55 %); it had no source.

## 7. Related Material

- Tests: [ChromosomeAnalyzer_Heterochromatin_Tests.cs](../../../tests/Seqeron/Seqeron.Genomics.Tests/Unit/Chromosome/ChromosomeAnalyzer_Heterochromatin_Tests.cs)
- Specification: [CHROM-HETERO-001.md](../../../tests/TestSpecs/CHROM-HETERO-001.md) · Evidence: [CHROM-HETERO-001-Evidence.md](../../Evidence/CHROM-HETERO-001-Evidence.md)
- References and licences: [Resources/README.md](../../../src/Seqeron/Algorithms/Seqeron.Genomics.Chromosome/Resources/README.md)
- [Higher_Order_Repeat_Detection.md](Higher_Order_Repeat_Detection.md), [Telomere_Analysis.md](Telomere_Analysis.md)

## 8. References

1. Saksouk N, Simboeck E, Déjardin J. 2015. Constitutive heterochromatin formation and transcription in mammals. Epigenetics & Chromatin 8:3. https://pmc.ncbi.nlm.nih.gov/articles/PMC4363358/
2. Altemose N, et al. 2022. Complete genomic and epigenetic maps of human centromeres. Science 376:eabl4178. https://pmc.ncbi.nlm.nih.gov/articles/PMC9233505/
3. Altemose N, Miga KH, Maggioni M, Willard HF. 2014. Genomic characterization of large heterochromatic gaps in the human genome assembly. PLoS Comput Biol 10:e1003628. https://doi.org/10.1371/journal.pcbi.1003628
4. Dvorkina T, Bzikadze AV, Pevzner PA. 2020. The string decomposition problem and its applications to centromere analysis and assembly. Bioinformatics 36:i93-i101. https://doi.org/10.1093/bioinformatics/btaa454
5. Storer J, et al. 2021. The Dfam community resource. Mobile DNA 12:2. https://doi.org/10.1186/s13100-020-00230-y
6. Hoyt SJ, et al. 2022. From telomere to telomere: the transcriptional and epigenetic state of human repeat elements. Science 376:eabk3112. https://doi.org/10.1126/science.abk3112
