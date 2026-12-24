# Test Specification: CHROM-HETERO-001

**Test Unit ID:** CHROM-HETERO-001
**Area:** Chromosome
**Algorithm:** Heterochromatin regions by repeat family
**Status:** Reviewed 2026-12 (campaign B19)
**Last Updated:** 2026-12-23

Method: `ChromosomeAnalyzer.FindHeterochromatinRegions`. Tests:
`tests/Seqeron/Seqeron.Genomics.Tests/Unit/Chromosome/ChromosomeAnalyzer_Heterochromatin_Tests.cs`.
Sources: Saksouk et al. 2015 (PMC4363358), Altemose et al. 2022 (PMC9233505), CHM13v2.0 with censat v2.1 (CC0).

| Group | Expected | Basis |
|-------|----------|-------|
| Ten CHM13 slices: every satellite class and one transition region | class of the annotation, borders; nothing for the transition region | annotation; `heterochromatin_oracle.py regions` |
| Eight CHM13 slices of SST1, Walusat, teucer, erinome, TIFr, (CCAAGCCAG)n, ACRO composite, kalyke | `OtherCentromericSatellite`, borders | annotation; `heterochromatin_oracle.py regions` |
| Gamma satellite with 2.2 kb and 1.9 kb | found / not found with the default minimum | calibrated default of 2 kb |
| Same array at the start, middle and end | same class | the class is not positional |
| Reverse strand, lower case | same class | contract |
| Telomeres | only terminal and in the right orientation | `AnalyzeTelomeres` |
| Gap, minimum length, 30 % coverage | limits applied | contract |
| Pieces of a long sequence | at most one monomer lost per border | contract |
| 234-bp satellite of no human family | only with `minUnclassifiedLength` | contract |
| Homopolymer, random DNA, N, empty | no regions | contract |
