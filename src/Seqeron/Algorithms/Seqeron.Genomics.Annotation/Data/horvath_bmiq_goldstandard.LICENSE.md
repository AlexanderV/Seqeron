# Provenance & Licence — `horvath_bmiq_goldstandard.csv.gz`

**File:** gzip CSV `Name,goldstandard2`, 21,368 rows: the gold-standard β-value per Illumina probe to which Horvath's
DNAm-age calculator calibrates each sample (BMIQ calibration). sha256 of the file:
`0756e776ad2e410620a4a0d3f6031e3540a95bec84cda57af258ca520c7643f0`.

## Source (retrieved 2026-12-23)

`probeAnnotation21kdatMethUsed.csv` of `github.com/aldringsvitenskap/epigeneticclock` (raw.githubusercontent.com,
branch master; sha256 `03801fda343c7904df6f720368e054471dc6fd13c504b08e8267ac6b4806cb8b`). Only the columns `Name` and
`goldstandard2` were copied, rows in the original order, values verbatim.

The file is part of the calculator code released with Horvath S (2013). "DNA methylation age of human tissues and cell
types." *Genome Biology* 14:R115, https://doi.org/10.1186/gb-2013-14-10-r115.

## Licence

The paper and its supplements are open access under the Creative Commons Attribution License 2.0
(https://creativecommons.org/licenses/by/2.0), © 2013 Horvath. The repository the file was taken from carries the
Apache License 2.0 (`LICENSE`) and states the original software is CC BY 2.0 (`README.md`). Attribution: S. Horvath
(2013), as above. Changes: column subset, gzip compression.

The R sources the C# code was ported from (`NORMALIZATION.R`; CRAN `RPMM`, GPL ≥ 2; R `optim.c`, `dbeta.c`,
GPL ≥ 2) are not redistributed; the C# code implements the published algorithms.
