# Provenance & Licence — `sesame_450k_clock_medians.csv`

**File:** `sesame_450k_clock_medians.csv` — per-probe Illumina HumanMethylation450 β-value **medians**
for the 1,119 distinct CpGs used by the three embedded epigenetic clocks (Horvath 2013 multi-tissue, 353 CpGs;
Horvath 2018 skin & blood, 391; Levine 2018 PhenoAge, 513; the union has 1,119 probes). These are the
reference values used to impute clock CpGs that were not measured.

## Source (retrieved 2026-12-23)

- **Package:** `biolearn` 0.9.1 (PyPI sdist `biolearn-0.9.1.tar.gz`), file `biolearn/data/sesame_450k_median.csv`
  (486,427 probes, columns `Probe_ID,median`; sha256 of the full file
  `9a6457c677cfcefad10518488c38306a5e99dc14492c7791484a6dd96020561d`). Only the rows of the 1,119 clock CpGs were
  copied, values verbatim (3 decimals). No clock CpG has a missing (NaN) median.
- **Use in biolearn:** `biolearn/model_gallery.py` — `global_default = "sesame_450k"`: every clock without an
  explicit `default_imputation` (Horvath 2013, Horvath 2018 skin & blood and PhenoAge among them) is imputed with
  `hybrid_impute(dnam, sesame_450k_median["median"], required_cpgs, threshold = 0.8)`.
- **Origin of the numbers (traced 2026-12-26):** biolearn does not document it, but the file is the `median`
  column of the `Blood` table of the Bioconductor ExperimentHub resource `HM450.imputationDefault`, package
  `sesameData` v1.17.1 (EH8067, "Imputation default of HM450 array", added 2023-03-29, Zhou Lab; table columns
  `Probe_ID, mean, median, cnt, sd`, `cnt` = 2000 blood arrays per probe, 0 for the two `ctl_*` rows), rounded to
  3 decimals: 486,425 of 486,425 non-NaN rows equal, both NaN rows NaN in both, and all 1,119 embedded rows equal
  (R 4.3.3; script `tools/review/oracles/B15/sesame_450k_median_origin.R`). The file is at
  `https://mghp.osn.xsede.org/bir190004-bucket01/ExperimentHub/sesameData/v1.17.1/HM450.imputationDefault.rda`
  (ExperimentHub record `sqlite3` of `experimenthub.bioconductor.org`; sesameData licence Artistic-2.0). The
  later sesameData v1.21.1 resource (EH8557, 20 cell-type tables of `median, sd`) is a different, tissue-resolved
  table: its Blood medians differ from biolearn's on 253,529 of 486,425 probes (max 0.425). The sesameData
  documentation does not say which GEO arrays form the 2,000-sample blood set. The SeSAMe pipeline reference is
  Zhou W, Triche TJ, Laird PW, Shen H (2018) *Nucleic Acids Res* 46(20):e123, DOI 10.1093/nar/gky691. The values are a
  tool-default reference vector (peripheral-blood medians, 450K), not values published in the clock papers.
- **450K vs EPIC:** the sibling `EPIC.imputationDefault` (v1.17.1, 866,553 probes, `cnt` 2000/1999) holds 1,100 of
  the 1,119 clock CpGs; its blood medians differ from the 450K ones by 0.020 on average (max 0.357; 714 CpGs by
  more than 0.01, 74 by more than 0.05). biolearn uses the 450K vector for every clock; the same choice is the default here; the EPIC table is embedded too (`sesame_epic_clock_medians.csv`, R4-A8).

## Licence

`biolearn` is distributed under the **New (3-clause) BSD License** (`LICENSE` of the sdist and of
`raw.githubusercontent.com/bio-learn/biolearn/master/LICENSE`; `pyproject.toml`: `license = { text = "new BSD" }`;
note: not MIT). Copyright (c) 2023 The biolearn developers. BSD-3 permits redistribution of source and binary forms
provided that (a) the copyright notice, (b) the conditions and (c) the disclaimer are retained and (d) the name of the
biolearn developers is not used to endorse derived products. This notice satisfies (a)-(c):

> Copyright (c) 2023 - 2023 The biolearn developers. All rights reserved. Redistribution and use in source and
> binary forms, with or without modification, are permitted provided that the following conditions are met:
> a. Redistributions of source code must retain the above copyright notice, this list of conditions and the
> following disclaimer. b. Redistributions in binary form must reproduce the above copyright notice, this list of
> conditions and the following disclaimer in the documentation and/or other materials provided with the
> distribution. c. Neither the name of the biolearn developers nor the names of its contributors may be used to
> endorse or promote products derived from this software without specific prior written permission.
> THIS SOFTWARE IS PROVIDED BY THE COPYRIGHT HOLDERS AND CONTRIBUTORS "AS IS" AND ANY EXPRESS OR IMPLIED
> WARRANTIES, INCLUDING, BUT NOT LIMITED TO, THE IMPLIED WARRANTIES OF MERCHANTABILITY AND FITNESS FOR A PARTICULAR
> PURPOSE ARE DISCLAIMED. IN NO EVENT SHALL THE REGENTS OR CONTRIBUTORS BE LIABLE FOR ANY DIRECT, INDIRECT,
> INCIDENTAL, SPECIAL, EXEMPLARY, OR CONSEQUENTIAL DAMAGES …

The file's own provenance inside biolearn is not stated; if a licence problem with the data (as opposed to the code)
were raised upstream, the file can be removed without affecting any other clock output (measured values, the
Horvath 2013 gold standard and caller-supplied `referenceMeans` stay available).
