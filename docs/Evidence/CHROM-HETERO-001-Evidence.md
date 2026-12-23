# CHROM-HETERO-001 Evidence: Heterochromatin Regions

- **Canonical method:** `ChromosomeAnalyzer.FindHeterochromatinRegions(...)`
- **Reviewed:** 2026-12-23 (campaign B19, item A13)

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

## Regions on whole chromosomes

Table in [Heterochromatin_Regions.md](../algorithms/Chromosome_Analysis/Heterochromatin_Regions.md), section 5, from
`tools/review/oracles/B19/heterochromatin_oracle.py evaluate`. Minimum repeat length on chr19, 21 and 22: 1 kb gives 0.962 precision for
satellite 3 and 0.791 for satellite 2, 3 kb gives 0.997 and 0.999 with unchanged or slightly lower sensitivity (gamma satellite falls from 0.99 to 0.72).

## Defects of the former version

Windows with at least half repeated 15-mers (no source) of any kind, also homopolymers; class from the position on the sequence; a region that reached the
end was always "Constitutive".
