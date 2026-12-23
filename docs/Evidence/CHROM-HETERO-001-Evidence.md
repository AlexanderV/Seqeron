# CHROM-HETERO-001 Evidence: Heterochromatin Regions

- **Canonical method:** `ChromosomeAnalyzer.FindHeterochromatinRegions(...)`
- **Reviewed:** 2026-12-23 (campaign B19, items A13 and BB6)

## Sources opened

1. Saksouk N, Simboeck E, Déjardin J (2015), PMC4363358: definition quoted in the algorithm document.
2. Altemose N et al. (2022), PMC9233505: "HSat2 and HSat3 are derived from the simple repeat (CATTC)n"; "Regions identified as 'SAR' by RepeatMasker
   were annotated as HSat1A, and regions annotated as 'HSATI' by RepeatMasker were annotated as HSat1B"; families alpha, HSat1A, 1B, 2, 3, beta, gamma.
3. README of `Assembly_HSat2and3` (Altemose): "merges all adjacent regions within 5 kb". Only the README was read; no code or k-mer list was used.
4. Dfam REST API (CC0), consensus sequences, 2026-12-23.
5. `chm13v2.0_censat_v2.1.bed` and CHM13v2.0 (UCSC hs1), CC0.

## Identity of single copies

60 slices of 5 kb per annotation class and 60 from chromosome arms; fraction of bases in copies of at least 65 % identity:

| Annotated | Own class | Other classes |
|-----------|-----------|---------------|
| hor / dhor / mon | 0.976 / 0.878 / 0.827 | 0 |
| hsat1A | 0.997 | 0 |
| hsat1B (without HSAT6) | 0.233 | 0.455 as satellite 1A at 65 %, 0.032 at 70 % |
| hsat2 | 0.996 | 0.001 as satellite 3 |
| hsat3 | 0.990 | 0.006 as satellite 2 |
| bsat | 0.592 | 0.002 |
| gsat | 0.864 | 0 |
| arms | – | 0.003 |

## Reference set and limits (worklist BB6)

- Dfam REST API and release notes of Dfam 4.0: CC0 1.0. Added: SST1 (DF000001065), SST1v (DF000290017), SATR1v and 13 records of families found in CHM13
  (Hoyt et al. 2022, doi:10.1126/science.abk3112); (CCAAGCCAG)n and the 125-bp unit of DYZ19 from CHM13v2.0 (CC0). List: Resources/README.md.
- Calibration on chromosomes 9, 19, 21, 22 and Y only. Change of `OtherCentromericSatellite` when one record is left out, in percentage points of sensitivity: CER -21.6,
  DYZ19 -10.4, SST1 -4.8, SATR1 -3.0, erinome -3.7, HSAT4 -3.1, Walusat -2.8, kalyke -2.0. Those copies were removed after the decomposition. For ajax a second decomposition without it confirmed the choice: sensitivity -0.1, precision +3.3, so it is not in the set.
- Identity limit of satellite 1A: 72.5 % gives 0.9999 / 1.0000, 70 % gives 0.9982 / 0.9908. For the other satellites 65 % stays (70 %: 0.802 / 0.790 instead of
  0.820 / 0.775). Gap 5 kb stays (3 kb: beta satellite 0.946 instead of 0.958; 7 kb: precision of the other satellites 0.745 instead of 0.775).
- An undetermined base (N) in the sequence matches nothing. Before, it counted as identical to an N of a consensus: a 180-base piece with 103 N at the
  border of two joined slices had 69.1 % identity to TIFr and was taken for a copy.
- `heterochromatin_oracle.py regions` and the C# method split the test slices alike. Two copies in slice censat_7_2 have 65.02 % identity in the best-scoring alignment and
  64.4 % in the minimum-edit alignment of the oracle, so their region has 362 bases more in C#.

## Regions on whole chromosomes

Table in [Heterochromatin_Regions.md](../algorithms/Chromosome_Analysis/Heterochromatin_Regions.md), section 5, from
`tools/review/oracles/B19/heterochromatin_oracle.py evaluate` (rules) applied to the copies of the C# decomposition with the shipped
reference. For chr20, chr22 and the spans of chr7 and chr8 the regions equal the output of `FindHeterochromatinRegions`. The values "before" come from a separate run
with the former reference set and limits.

## Defects of the former version

Windows with at least half repeated 15-mers (no source) of any kind, also homopolymers; class from the position on the sequence; a region that reached the
end was always "Constitutive".
