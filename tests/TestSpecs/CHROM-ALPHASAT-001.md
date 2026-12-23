# Test Specification: CHROM-ALPHASAT-001

**Test Unit ID:** CHROM-ALPHASAT-001
**Area:** Chromosome
**Algorithm:** Alpha-Satellite Detection and Suprachromosomal Family
**Status:** Reviewed 2026-12 (campaign B19)
**Last Updated:** 2026-12-23

## 1. Evidence

| # | Source | Confirms |
|---|--------|----------|
| 1 | McNulty & Sullivan 2018, PMC6121732 | 171-bp monomer, 50-70 % identity within a HOR, monomer classes, families, A/B types |
| 2 | Masumoto et al. 1989, J Cell Biol 109:1963; PMC4843215 | 17-bp CENP-B box `YTTCGTTGGAARCGGGA` |
| 3 | Dvorkina, Bzikadze & Pevzner 2020, btaa454 | string decomposition into monomers |
| 4 | Vissel & Choo 1987, ENA X07685.1 | 171-bp consensus monomer |
| 5 | T2T-CHM13v2.0 (UCSC hs1) with the T2T censat track, CC0 | real arrays with annotated family; other satellites as negatives |
| 6 | Altemose et al. 2022, PMC9233505, fig. S22 (doi:10.6084/m9.figshare.19299857, CC BY 4.0); Logsdon et al. 2024, PMC11062924 | consensus monomers of the older layers; class-to-family table SF1-SF18, SF01, SF02 |
| 7 | Shepelev et al. 2009, PLoS Genet 5:e1000641 | layers on chr 8, 17, X; older layers are A-type, H1H2 is dimeric |

PMC6121732 prints the box as `5'-T/CTCGTTGGAAA/GCGGGA-3'` (16 bp, one T missing); the 17-bp form of source 2 is used.

## 2. Methods

`DetectAlphaSatellite`, `DecomposeAlphaSatellite`, `FindCenpBBoxes`, `FindReverseCenpBBoxes`, `AssignSuprachromosomalFamily`,
`LoadBundledAlphaSatelliteReference`, `LoadSuprachromosomalFamilyReference`.

- Source: `src/Seqeron/Algorithms/Seqeron.Genomics.Chromosome/ChromosomeAnalyzer.AlphaSatellite.cs`, `MonomerDecomposer.cs`
- Tests: `tests/Seqeron/Seqeron.Genomics.Tests/Unit/Chromosome/ChromosomeAnalyzer_AlphaSatellite_Tests.cs`,
  `ChromosomeAnalyzer_SuprachromosomalFamily_Tests.cs`, `ChromosomeAnalyzer_AlphaSatelliteMonomers_Tests.cs`
- Data: `TestData/AlphaSatellite/chm13_v2_censat_slices.fasta`; expected values: `tools/review/oracles/B19/alpha_satellite_oracle.py`

## 3. Contract

- `IsAlphaSatellite` ⇔ monomers with ≥ 65 % identity to a reference cover ≥ 50 % of the non-N sequence, on either strand.
- Periodicity (166-176 bp, N not compared), AT content (over A/C/G/T) and box count (both strands) are descriptive.
- Box positions are 0-based forward-strand starts, ascending; Y = C/T, R = A/G, other positions exact.
- Family = class of the most monomers; a tie is `Unknown`.
- Reference without families: only A·B dimers (`Sf1OrSf2Dimeric`, policy-guarded) and B B B A A pentamers (SF3) are named.
- Case-insensitive, deterministic.

## 4. Test groups

| Group | Expected | Basis |
|-------|----------|-------|
| 14 CHM13 alpha arrays | detected; coverage, monomer and box counts | oracle script |
| HSat1A, HSat2, HSat3, beta, gamma satellite, ct | not detected; HSat1A and HSat3 have periodicity ≥ 0.5 and AT > 0.5 | censat annotation |
| Arrays with periodicity < 0.5 | detected | censat annotation |
| Synthetic AT-rich 171-bp tandem, poly-A | periodic, not detected | no homology |
| Reverse complement, N run, 50 % coverage | same call; gap ignored; majority rule | contract |
| 17 CHM13 HOR arrays, family (SF1-SF6, SF01, SF02) | annotated family and support | censat names, oracle script |
| 9 CHM13 monomeric slices (SF7-SF13, SF16) | family, monomer classes, support | HumAS-HMMER profiles, oracle script |
| SF14, SF15, SF17 | their own consensus arrays | source 6 (no array in CHM13) |
| Dfam reference | dimers named, other arrays `Unknown` | A/B types do not identify them |
| Decomposition | block-for-block equal to the oracle; exact tiling at 0 % | oracle script |
