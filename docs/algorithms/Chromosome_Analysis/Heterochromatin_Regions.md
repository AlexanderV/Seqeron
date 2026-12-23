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
| `OtherCentromericSatellite` | part of censat | Dfam HSAT4, HSAT5, CER, D20S16, ACRO1, SATR1, SATR2 |
| `Telomere` | – | TTAGGG, `AnalyzeTelomeres` |
| `UnclassifiedTandemRepeat` | – | none; only on request |

## 3. Algorithm

1. Decompose the sequence into copies of all references on both strands (`MonomerDecomposer`, the string decomposition behind
   `DecomposeAlphaSatellite`;[4] a consensus longer than 200 bp is cut into pieces). Sequences are processed in parallel pieces of 500 kb.
2. Keep copies with at least 65 % identity, the limit calibrated for `DecomposeAlphaSatellite`; 70 % for satellite 1A.
3. Join copies of one class at most `maxGap` apart. Keep regions with at least `minRepeatLength` bases in copies and 30 % coverage.
4. Add the telomeres found by `AnalyzeTelomeres` at the sequence ends.
5. With `minUnclassifiedLength`: mask the regions found so far and add every tandem array of at least that length, with units of 5-500 bp,
   that the Tandem Repeats Finder model finds.

Chosen limits (calibrated on CHM13v2.0, not published): 70 % for satellite 1A, because the AT-rich part of the satellite 1B unit reaches
65-70 %; 30 % coverage, because wrong regions made of regularly spaced single copies stay below 20 % and correct ones above 30 %; 3 kb,
because (CATTC)n islands in chromosome arms are shorter. The gap of 5 kb is the merging distance of the T2T annotation of satellites 2 and 3
(README of `Assembly_HSat2and3`, Altemose).

Time O(length × total reference length): 1.9 min for chr21 (45 Mb) and about 10 min for chr9 (151 Mb) on 4 cores. The search for unclassified
arrays took about 5 min more on chr21.

## 4. Contract

| Parameter | Default | Constraint |
|-----------|---------|------------|
| `minRepeatLength` | 3000 | ≥ 1; not applied to telomeres |
| `maxGap` | 5000 | ≥ 0 |
| `minUnclassifiedLength` | `null` (not searched) | ≥ 1 |

Null or empty sequence: no regions. Coordinates are 0-based and half-open, ordered by start. Regions of different classes can overlap where the
repeats alternate. The position on the chromosome has no influence, except that telomeres are at the ends.

## 5. Agreement with the T2T annotation

CHM13v2.0 chromosomes 9, 19, 21, 22 and Y complete (371 Mb), censat v2.1, in bases (`heterochromatin_oracle.py evaluate`):

| Class | Annotated | Sensitivity | Precision |
|-------|-----------|-------------|-----------|
| AlphaSatellite | 14.71 Mb | 98.2 % | 99.8 % |
| HumanSatellite1A | 1.83 Mb | 99.8 % | 99.1 % |
| HumanSatellite1B | 14.68 Mb | 99.95 % | 99.7 % |
| HumanSatellite2 | 0.17 Mb | 98.4 % | 97.7 % |
| HumanSatellite3 | 53.51 Mb | 99.99 % | 99.9 % |
| BetaSatellite | 5.29 Mb | 95.7 % | 99.7 % |
| GammaSatellite | 0.11 Mb | 80.4 % | 97.3 % |
| OtherCentromericSatellite | 5.39 Mb | 25.8 % | 90.3 % |

Bases outside the annotated centromeric regions count as errors. The 70 % limit, the 30 % coverage and the 3 kb were chosen on part of these data. The
class "censat" also contains composite repeats of chrY genes (TSPY, RBMY), SST1 and novel repeats without a reference here, hence its low
sensitivity. With `minRepeatLength` 1000 gamma satellite reaches 99 % sensitivity on chr19, 21 and 22.

## 6. Limits

- Heterochromatin is a chromatin state. Facultative heterochromatin, silenced transposons and rDNA are not found, and the kinetochore part of
  an alpha-satellite array is not heterochromatic.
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
