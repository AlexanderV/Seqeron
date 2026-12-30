# Provenance & Licence — `sesame_epic_clock_medians.csv`

**File:** `sesame_epic_clock_medians.csv` — per-probe Illumina EPIC (MethylationEPIC) peripheral-blood β-value
**medians** for the 1,100 CpGs of the three embedded epigenetic clocks (Horvath 2013 multi-tissue, Horvath 2018
skin & blood, Levine 2018 PhenoAge) that are on the EPIC array (the union has 1,119 probes; the other 19 are
450K-only probes: cg02654291 cg02972551 cg04431054 cg05590257 cg06117855 cg09785172 cg09869858 cg13682722
cg14329157 cg16494477 cg17408647 cg19046959 cg19167673 cg19273182 cg19569684 cg19945840 cg24471894 cg27016307
cg27319898 — absent from the EPIC table; the library completes them with the 450K median, see
`EpigeneticsAnalyzer.GetClockReferenceMedians`). Companion of `sesame_450k_clock_medians.csv`.

## Source (retrieved 2026-12-30)

- **Resource:** Bioconductor ExperimentHub `EPIC.imputationDefault`, package `sesameData` v1.17.1 ("Imputation
  default of EPIC array", Zhou Lab; the EPIC sibling of EH8067), file
  `https://mghp.osn.xsede.org/bir190004-bucket01/ExperimentHub/sesameData/v1.17.1/EPIC.imputationDefault.rda`
  (22,179,442 bytes, sha256 `2013fa19203ef2a5f85c5b5648563a6b88df4fc1c8617d173510494be7a851d4`). Object
  `EPIC.imputationDefault` is a list with one table `Blood` (866,553 rows; columns `Probe_ID, mean, median, cnt,
  sd`; `cnt` = 2000 or 1999 blood arrays per probe). Same sampling and same table layout as the 450K resource
  `HM450.imputationDefault` whose `median` column, rounded to 3 decimals, is biolearn's `sesame_450k_median.csv`
  (verified 486,425/486,425, `tools/review/oracles/B15/sesame_450k_median_origin.R`).
- **Extraction:** `round(Blood$median, 3)` for the 1,100 clock probes present (R 4.3.3, script
  `tools/review/oracles/B15/sesame_epic_median_origin.R`; none is NaN); 3 decimals as in the 450K file so that the two
  platforms are comparable. File sha256 `5e3a98a4c7bfeb6eafbcda367020a7dff18c92c11fdb3d589129660c2aba171c`.
- **EPIC vs 450K on the clock CpGs:** mean |difference| 0.0196, max 0.357 (the 450K file is the reference of
  biolearn; use the EPIC table for EPIC-array data).
- **Not a published clock value:** a tool-default reference vector (blood medians of 2,000 arrays), not a value of
  the clock papers; the SeSAMe pipeline reference is Zhou W, Triche TJ, Laird PW, Shen H (2018) Nucleic Acids Res
  46(20):e123, DOI 10.1093/nar/gky691.

## Licence

`sesameData` (and its ExperimentHub data) is distributed under **Artistic-2.0** (Bioconductor `DESCRIPTION`:
`License: Artistic-2.0`). Artistic-2.0 permits redistribution of unmodified copies and of modified copies when the
modification is stated: this file is a **modified, reduced copy** (only 1,100 of 866,553 probes, only the
`median` column, rounded to 3 decimals) of the `Blood` table of `EPIC.imputationDefault` (sesameData v1.17.1,
Wanding Zhou et al.); the origin and the modifications are stated above. If a licence problem with the data were
raised upstream, the file can be removed without affecting any other output (the 450K table, the Horvath 2013
gold standard and caller-supplied `referenceMeans` stay available).
