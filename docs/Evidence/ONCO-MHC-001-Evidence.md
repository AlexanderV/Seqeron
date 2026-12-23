# Evidence Artifact: ONCO-MHC-001

**Test Unit ID:** ONCO-MHC-001
**Algorithm:** MHC-Peptide Binding (length filtering + affinity/%rank thresholds; matrix-based prediction)
**Date Collected:** 2026-06-14 (classification); 2026-06-25 (matrix-based prediction extension); 2026-12-23 (B26 review and audit round 1: SMM scale, bundled BIMAS tables, IEDB SMM tool)

---

## Online Sources

### NetMHCpan-4.1 / NetMHCIIpan-4.0 (Reynisson et al. 2020)

**URL:** https://pmc.ncbi.nlm.nih.gov/articles/PMC7319546/
**Accessed:** 2026-06-14
**Authority rank:** 1 (peer-reviewed paper, *Nucleic Acids Research*)
**How retrieved:** WebSearch query `NetMHCpan-4.1 Reynisson 2020 strong binder weak binder %rank threshold 0.5 2 IC50` → opened the PMC full text with WebFetch.

**Key Extracted Points:**

1. **Class I %Rank thresholds (verbatim):** "by default, %Rank < 0.5% and %Rank < 2% thresholds are considered for detecting SBs and WBs for class I" (SB = strong binder, WB = weak binder).
2. **Class II %Rank thresholds (verbatim):** "and %Rank < 2% and %Rank < 10%, for SBs and WBs for class II".
3. **Class I peptide length range (verbatim):** "for class I, the length range goes from 8 to 14 amino acids, default is 8–11".
4. **Citation extracted from the page:** Reynisson B, Alvarez B, Paul S, Peters B, Nielsen M. *Nucleic Acids Res*. 2020;48(W1):W449–W454. doi:10.1093/nar/gkaa379.

---

### Sette et al. (1994) — class I affinity vs immunogenicity

**URL:** https://pubmed.ncbi.nlm.nih.gov/7527444/
**Accessed:** 2026-06-14
**Authority rank:** 1 (peer-reviewed paper, *Journal of Immunology*)
**How retrieved:** WebSearch query `Sette 1994 Journal of Immunology relationship affinity MHC class I immunogenicity 500 nM CTL response threshold` → opened the PubMed abstract page with WebFetch.

**Key Extracted Points:**

1. **Affinity threshold (verbatim from abstract):** "an affinity threshold of approximately 500 nM (preferably 50 nM or less) apparently determines the capacity" (of a peptide epitope to elicit a CTL response). This is the primary biological basis for the 50 nM (strong) and 500 nM (binder) IC50 cutoffs.
2. **Citation:** Sette A, Vitiello A, Reherman B, Fowler P, Nayersina R, Kast WM, Melief CJ, Oseroff C, Yuan L, Ruppert J, Sidney J, del Guercio MF, Southwood S, Kubo RT, Chesnut RW, Grey HM, Chisari FV. The relationship between class I binding affinity and immunogenicity of potential cytotoxic T cell epitopes. *J Immunol*. 1994 Dec 15;153(12):5586–92. PMID: 7527444.

---

### IEDB — selecting thresholds for MHC binding predictions

**URL:** https://help.iedb.org/hc/en-us/articles/114094152371-What-thresholds-cut-offs-should-I-use-for-MHC-class-I-and-II-binding-predictions
**Accessed:** 2026-06-14
**Authority rank:** 5 (curated bioinformatics resource; IEDB)
**How retrieved:** WebSearch query `IEDB MHC class I binding prediction strong binder IC50 < 50 nM intermediate < 500 nM threshold` returned this IEDB help article; the article body is served behind a 403 to WebFetch, so the verbatim statement below is the text returned in the IEDB search-result snippet (the direct page fetch returned HTTP 403 — recorded here for auditability).

**Key Extracted Points:**

1. **IC50 affinity tiers (verbatim from snippet):** "Peptides with IC50 values <50 nM are considered high affinity, <500 nM intermediate affinity and <5000 nM low affinity."
2. **Binder cutoff (verbatim from snippet):** "an absolute binding affinity (IC50) threshold of 500 nM identifies strong binders".

---

### Roomp, Antes & Lengauer (2010) — corroborating the 500 nM binder cutoff

**URL:** https://pmc.ncbi.nlm.nih.gov/articles/PMC2836306/
**Accessed:** 2026-06-14
**Authority rank:** 1 (peer-reviewed paper, *BMC Bioinformatics*)
**How retrieved:** WebSearch (IEDB threshold query, above) listed this PMC article; opened it with WebFetch (after following the ncbi→pmc redirect) to corroborate the IC50 = 500 nM binder demarcation independently of IEDB.

**Key Extracted Points:**

1. **500 nM binder demarcation (verbatim):** "Any peptides annotated in IEDB as binders with IC50 values greater than 500 nM, and peptides annotated as non-binders with IC50 values less than 500 nM were discarded." — confirms 500 nM as the binder/non-binder demarcation in a peer-reviewed source.
2. **Citation:** Roomp K, Antes I, Lengauer T. Predicting MHC class I epitopes in large datasets. *BMC Bioinformatics*. 2010 Feb 17;11:90. doi:10.1186/1471-2105-11-90.

---

### IEDB — MHC class II binding tool description (peptide length range)

**URL:** https://help.iedb.org/hc/en-us/articles/114094151731-T-Cell-Epitopes-MHC-Class-II-Binding-Prediction-Tools-Description
**Accessed:** 2026-06-14
**Authority rank:** 5 (curated bioinformatics resource; IEDB)
**How retrieved:** WebSearch query `IEDB MHC class II peptide length 13-25 binding prediction core 9-mer length range` returned this IEDB article; page body is 403 to WebFetch, so the verbatim statement below is from the search-result snippet (direct fetch returned HTTP 403 — recorded for auditability).

**Key Extracted Points:**

1. **Class II length range (verbatim from snippet):** "Peptides binding to MHC class II molecules can vary considerably, and typically range between 13 and 25 amino acids long."
2. **Binding core (verbatim from snippet):** "The peptide binding core ... is usually nine amino acids long (9-mer)."

---

### BIMAS — HLA peptide motif search scoring documentation (matrix-based prediction)

**URL:** http://www-bimas.cit.nih.gov/molbio/hla_bind/hla_motif_search_info.html (server retired)
**Accessed:** 2026-06-25
**Authority rank:** 5 (curated NIH bioinformatics tool documentation, restating Parker 1994)
**How retrieved:** server `www-bimas.cit.nih.gov` no longer resolves (curl exit 6 / ECONNREFUSED). Retrieved via the Internet Archive with `curl http://web.archive.org/web/20041016022153id_/http://www-bimas.cit.nih.gov/molbio/hla_bind/hla_motif_search_info.html` on 2026-06-25, then stripped HTML.

**Key Extracted Points:**

1. **Score meaning (HLA-A2, verbatim):** "In the case of HLA-A2, this score corresponds to the estimated **half-time of dissociation** of complexes containing the peptide at 37 oC at pH 6.5."
2. **Scoring rule (verbatim):** "The initial (running) score is set to 1.0. … The running score is then multiplied by the coefficient for that amino acid type, at that position … Using 9-mers, nine multiplications are performed … The resulting running score is **multiplied by a final constant** to yield an estimate of the half time of disassociation."
3. **Matrix shape (verbatim):** "the 181 values (**180 coefficient values plus one final constant**)" — a 20×9 coefficient matrix per allele plus a final constant.
4. **Unlisted / ambiguous residue (verbatim):** ambiguous chars "given a coefficient of **1.00** … the effect … is to leave the score unchanged" → neutral multiplicative coefficient = 1.0.
5. **Independent-binding model (verbatim):** "each amino acid in the peptide contributes independently to binding … Highly favorable amino acids have coefficients substantially greater than 1, and unfavorable amino acids have positive coefficients that are less than one."
6. **A2 table is published (verbatim):** "the coefficient tables used at this Web site have not been published elsewhere (**except for HLA-A2**)" — the HLA-A2 coefficients are those of Parker 1994.
7. **Coefficient values were not obtainable from the NIH server (2026-06-25) — superseded:** the per-allele values are served only by a dynamic CGI (`/cgi-bin/molbio/hla_coefficient_viewing_page`); the Internet Archive captured the *input form* but **not** the generated value table. The same 41 tables are bundled since 2026-12-23 from the epytope 4.0.1 package — see "Bundled BIMAS tables" below. (In the 2026-12-23 audit round `www-bimas.cit.nih.gov` / `bimas.dcrt.nih.gov` answered HTTP 502 through the proxy and `web.archive.org` was refused by the egress policy, so this page could not be re-read; the scoring-rule statements above are from the 2026-06-25 reading.)

---

### Parker, Bednarek & Coligan (1994) — primary paper (HLA-A2 coefficient table)

**URL:** https://pubmed.ncbi.nlm.nih.gov/8254189/
**Accessed:** 2026-06-25
**Authority rank:** 1 (peer-reviewed primary paper, *Journal of Immunology*)
**How retrieved:** WebSearch `Parker Bednarek Coligan 1994 "Scheme for ranking potential HLA-A2 binding peptides"` → opened the PubMed abstract with WebFetch. Full text is paywalled (journals.aai.org → academic.oup.com; no free PMC/PDF; re-tried 2026-12-23: `journals.aai.org` / `jimmunol.org` answer 403 Cloudflare, PMC a browser-check page), so the paper's own 180-value A2 table could not be read. The A*02:01 table is checked instead through four independent published whole-peptide BIMAS scores (see "Bundled BIMAS tables").

**Key Extracted Points:**

1. **Matrix (verbatim abstract):** "the binding data from a set of 154 peptides were combined together to generate a table containing **180 coefficients (20 amino acids x 9 positions)**."
2. **Scoring rule (verbatim abstract):** the "'theoretical' binding stability (**calculated by multiplying together the corresponding coefficients**) matched the experimental binding stability to within a factor of 5." Confirms the product-of-coefficients rule; accuracy ≈ factor of 5.
3. **Half-life basis (verbatim):** binding assayed by "the rate of dissociation of beta 2m"; non/weak-binders had "a half-life of beta 2m dissociation of less than 5 min at 37 degrees C."

---

### SMM score ↔ IC50 scale (Peters & Sette 2005; IEDB `mhc_i` SMM reference implementation) — CORRECTED 2026-12-23

**URL:** https://doi.org/10.1186/1471-2105-6-132 (Peters & Sette 2005, Springer PDF `link.springer.com/content/pdf/10.1186/1471-2105-6-132.pdf`); https://downloads.iedb.org/tools/mhci/LATEST/IEDB_MHC_I-3.1.7.tar.gz (IEDB standalone package, MD5 1642436ba8ef5698af4e2a5025168c23 verified); https://tools-cluster-interface.iedb.org/tools_api/mhci/ (live IEDB API); https://tools.iedb.org/mhci/help/ ; https://rdrr.io/rforge/EpitopePrediction/src/R/peptide-mhc.R (independent R implementation)
**Accessed:** 2026-12-23
**Authority rank:** 1 (primary paper) / 3 (reference implementation by the method's own group + the live service)
**How retrieved:** the Springer PDF was downloaded with curl (`Seqeron-review/1.0` User-Agent) and read with `pdftotext`; the IEDB package was downloaded in full (`curl -C -` resume after a truncated first transfer; MD5 matched the published `MD5SUM`), the SMM source `mhc_i/src/seqpredictor.py` and the HLA-A*02:01 9-mer matrix `mhc_i/data/MHCI_mhcibinding20130222/smm/HLA-A-0201-9.cpickle` were extracted into an isolated directory (the pickle was read with a restricted unpickler that forbids every global, never executed); the live API was queried with `method=smm`.

**Key Extracted Points:**

1. **The SMM target is log(IC50), not log50k (Peters & Sette 2005, verbatim):** "If different representations of the quantitative data are possible, such as either IC50 or log(IC50) values, a representation should be chosen in which the ymeas values approximately follow a normal distribution … In the case of binding affinities, this means log(IC50) values should be used, as IC50 values themselves are usually log normal distributed." The model is "sums of independent contributions" plus "a constant offset added to each prediction" (first matrix column = 1). The paper contains no `50000` / log50k transform.
2. **IEDB reference code (`seqpredictor.py`, class `SMMMatrix`, verbatim logic):** `load_text_file`: `self.length=int(lines[0].split()[1])`, then `lines[1:21]` = residue rows `AA v1 … vL`, `self.offset = float(lines[21])`. `predict_peptide_list`: `score=self.offset; for pos: score+=self.mat[amino_acid][pos]; score=math.pow(10,score)`; `get_score_unit()` = `'IC50 (nM)'`. So **`IC50 = 10^(offset + Σ_i M[peptide_i][i])`**. SMMPMBEC uses the same class. Invalid residues raise `PredictorError` (the C# port scores an unlisted residue as neutral instead — documented divergence).
3. **Real-matrix cross-check (HLA-A\*02:01 9-mer, offset 5.08211):** SLYNTVATL score 1.707110 → 10^s = **50.9460 nM**; SYFPEITHI 3.467110 → **2931.6357 nM**; GILGFVFTL 1.687110 → **48.6530 nM**. The live IEDB API (`method=smm`, HLA-A\*02:01, length 9) returned **50.95 / 2931.64 / 48.65 nM**: the formula reproduces the service to its printed precision. The previously documented `50000^(1−score)` gives 4.76e-4 / 2.55e-12 / 5.91e-4 nM for the same scores.
4. **Independent implementation:** the EpitopePrediction R package (`smm()`): `M$c + sum(M$M[aa, j])` → `10^v` (`output.IC50=FALSE` returns the base-10 logarithm); its docs: "The resulting number is the log IC50 value … low numbers mean strong binding".
5. **Matrix file format (IEDB):** `NumCols: L` header; 20 amino-acid rows with L values each; offset on the last line (R: `read.table(skip=1, nrows=20)` + `read.table(skip=21)`); IEDB's `generate_cpickle.py` reads the source tables with an `Intercept` row instead. `LoadIedbSmmMatrix` accepts both.
6. **Where `50000^(1−x)` does belong:** the neural predictors — MHCflurry `regression_target.to_ic50` (source read) and NetMHC (`1-log50k` output column; epytope `1.0 - math.log(ic50, 50000)`). The earlier version of this evidence conflated that NN target transform with SMM (it cited a Python tutorial that trains a neural net on `log50k`); that was **the defect fixed in the 2026-12-23 review**.
7. **IEDB tiers (re-opened `tools.iedb.org/mhci/help/`, verbatim):** "As a rough guideline, peptides with IC50 values <50 nM are considered high affinity, <500 nM intermediate affinity and <5000 nM low affinity." The page also states the predicted output "is given in units of IC50 nM".
8. **Licence of the IEDB matrices — exact reading (opened 2026-12-23; replaces the earlier over-claim "incompatible with MIT"):** the IEDB `mhc_i` package (IEDB_MHC_I-3.1.7, which contains the SMM and SMMPMBEC matrices) ships `LIAI_license.txt`, the *Non-Profit Open Software License 3.0* (the OSI page https://opensource.org/license/nposl-3-0 was opened as well; the texts agree). What the text says: **§1(a)** grants the right "to reproduce the Original Work in copies, either alone or as part of a collective work"; **§1(b)** the right to create Derivative Works ("translate, adapt, alter, transform, modify, or arrange"); **§1(c)** the right "to distribute or communicate copies of the Original Work and Derivative Works to the public, with the proviso that copies of Original Work or Derivative Works that You distribute or communicate shall be licensed under this Non-Profit Open Software License or as provided in section 17(d)"; **§5** "External Deployment" (use, distribution or communication so that the work "may be used by anyone other than You", including "an application intended for use over a network") is to be treated as a distribution under §1(c); **§17(a)** the Licensor represents that it is a not-for-profit organisation deriving no revenue from the work; **§17(d)** "You may distribute or communicate the Original Work or Derivative Works thereof under this Non-Profit OSL 3.0 license only if You make the representation and declaration in paragraph (a) of this Section 17. Otherwise, You shall distribute or communicate the Original Work or Derivative Works thereof only under the OSL 3.0 license and You shall publish clear licensing notices so stating." **Reading (no legal conclusion beyond the text):** the matrices may be copied and converted, but every distributed copy of the matrices, and of a conversion of them (a Derivative Work under §1(b)), must itself be licensed under NPOSL 3.0 (or OSL 3.0 under §17(d)); that is a copyleft condition on the data files, which would then ride in the package next to the MIT-licensed code, and the §17(d) representation would have to be made by whoever distributes the package. Whether the owner accepts that is a licence-policy decision, so **the matrices are not embedded** (the owner decides); the loader and the dump tool let every user work with their own copy of the package. The SMM *paper* (Peters & Sette 2005) is Creative Commons Attribution 2.0 (the Springer article page states `https://creativecommons.org/licenses/by/2.0`, opened 2026-12-23), but that licence covers the article text, not the IEDB package files. GitHub `ykimbiology/smm` ships a 0-byte LICENSE (no licence granted by that repository). No real matrix values are in the repository (tests carry only derived scores / IC50s).

---

### NetMHCpan-4.1 / NetMHCIIpan-4.0 service pages — re-opened 2026-12-23

**URL:** https://services.healthtech.dtu.dk/services/NetMHCpan-4.1/ ; https://services.healthtech.dtu.dk/services/NetMHCIIpan-4.0/
**Accessed:** 2026-12-23 (curl, HTML stripped)
**Key Extracted Points:**

1. NetMHCpan-4.1: "The peptide will be identified as a strong binder if it is found among the top x% predicted peptides, where x% is the specified threshold for strong binders (by default 0.5%). The peptide will be identified as a weak binder if the % Rank is above the threshold of the strong binders but below the specified threshold for the weak binders (by default 2%)." Peptide-length options: 8mer … 14mer.
2. NetMHCIIpan-4.0: strong binder default **2%**, weak binder default **10%**; "The network can predict for peptides of any length." — so the class II 13–25 gate is IEDB's *typical* range, not a predictor limit.

---

### Bundled BIMAS tables — epytope 4.0.1 (B26 audit round 1, A1-1) — 2026-12-23

**URL:** https://pypi.org/project/epytope/4.0.1/ ; wheel https://files.pythonhosted.org/packages/6c/36/a053aeb4d1cd9ca8d7b6f8e984bff1e7c1018829d70ed2bf728c1f945e1b/epytope-4.0.1-py3-none-any.whl (sha256 `5c7a94222f2d1a189a1a0baf990f794b108e7937a8cba7064d23a3c0203b3c12`); source https://github.com/KohlbacherLab/epytope (BSD-3-Clause)
**Accessed:** 2026-12-23
**Authority rank:** 3 (a reference implementation that redistributes the BIMAS tables) for the values; 1 (peer-reviewed table of BIMAS scores, Shao et al. 2020) for the independent whole-peptide check
**How retrieved:** the wheel was downloaded with curl (`Seqeron-review/1.0`), unpacked into an isolated directory and read as data; each `epytope/Data/pssms/bimas/mat/<LOCUS>_<ALLELE>_<LENGTH>.py` is one Python dict literal and was parsed with `ast.literal_eval` (never imported or executed). Opened: `epytope-4.0.1.dist-info/METADATA` (`License-Expression: BSD-3-Clause`), `licenses/LICENSE.txt`, `EpitopePrediction/PSSM.py` (class `BIMAS`: `score = Σ_i pssm[i].get(peptide[i], 0.0) + pssm[-1]['con']`, reported as `math.pow(math.e, score)`; `__supported_length = frozenset([8, 9])`; docstring citing Parker, Bednarek & Coligan 1994), `Data/supportedAlleles/pssm/bimas_1_0.py`, and the 41 data files. Raw GitHub `master` was probed for 10-mer tables: `…/bimas/mat/A_0201_10.py`, `B_0702_10.py`, `A_0101_10.py` → HTTP 404 (the 9-mer `A_0201_9.py` → 200). The oracle is `tools/review/oracles/B26/bimas_tables.py` (standard library only); the deliverable is `Resources/bimas_hla_class1.tsv` (150,173 bytes, sha256 `05b2a1b01d5b0d78fa4f85e372bdbb32fcb5032b63721c4a15fa702c60f7f9e5`) with `Resources/BIMAS_NOTICE.txt` (BSD-3-Clause text and provenance).

**Key Extracted Points:**

1. **Format.** Each file holds `{position (0-based): {residue: ln(coefficient)}, ..., -1: {'con': ln(final constant)}}` for the 20 standard residues. epytope scores `exp(Σ_i ln c[i][aa_i] + ln con)`, i.e. the BIMAS rule `constant · ∏ coefficient`. A coefficient of 1 (neutral) is stored as `0.0`.
2. **Size.** 41 tables = 8 eight-mer + 33 nine-mer tables for 33 alleles (HLA-A 9, HLA-B 20, HLA-C 4); 8-mer tables exist for B\*08:01, B\*27:05, B\*35:01, B\*39:01, B\*40:06, B\*51:01, B\*51:02, B\*52:01. Values: 361 positions × 20 residues = **7,220 coefficients + 41 final constants = 7,261 values** (the "7,261" of the audit counts the constants).
3. **Conversion is exact.** For all 7,261 values `exp(ln)` is a decimal with at most two significant digits (largest relative distance of `exp(ln)` from its 2-digit decimal, and largest `|ln(2-digit value) − epytope ln|`: **4.95e-12**, i.e. the 12 printed digits of the stored logarithms); no value needs a third digit. Coefficient range 0.003 … 200; the seven distinct constants are 0.002, 0.01, 0.05, 0.069, 0.1, 0.2 and 1. The resource therefore stores the clean decimals.
4. **A\*02:01 9-mer anchors (printed by the oracle):** position 2 L 72, M 52, I 9.9, V 6.3, Q 7.3; position 9 V 14, L 4.3, I 2.1, T 1.5; constant 0.069. (Parker 1994's own table could not be opened — see the Parker section — so these are the epytope values; the independent check is point 6.)
5. **Allele names.** epytope names a table `<locus>_<4 digits>_<length>` and builds the file name from `locus + supertype + subtype`; 39 of the 41 stems map to `HLA-<locus>*<2 digits>:<2 digits>`. Two do not: `B_40_9` (a second 9-mer table, different coefficients from `B_4001_9`; epytope's allele list labels both `HLA-B*40:01`, but its own loader can only reach `B_4001`) is exposed as the group-level label **`HLA-B*40`**, and `B_0401_9` (epytope label `HLA-B*04:01`; no B\*04 group exists in IMGT/HLA; the matrix has Arg at P2 and Leu at P9, a B14-type motif) is kept as epytope's label **`HLA-B*04:01`** because the NIH server's own label could not be opened. Both are flagged in `GetBundledBimasAlleles` and in the header of the resource. `B_2705_8` / `B_2705_9` have final constant 1 (as stored; no other table does).
6. **Independent whole-peptide scores (A1-16: now found).** Shao G, Liu Q, Yang L. *Prediction and identification of novel HLA-A\*0201-restricted cytotoxic T lymphocyte epitopes from endocan.* J Inflamm (Lond) 17:10 (2020), doi:10.1186/s12950-020-00240-w, Table 1 (opened 2026-12-23 at `link.springer.com/article/10.1186/s12950-020-00240-w/tables/1`, CC0): "9 mer … HLA-A\*0201 … predicted by software BIMAS" — BIMAS scores VLLLTTLLV **437.482**, TLLVPAHLV **257.342**, LLTTLLVPA **19.425**, SVLLLTTLL **6.916**. The bundled A\*02:01 table gives 437.48208, 257.3424, 19.42488, 6.916077 (differences ≤ 4e-4, the three decimals the authors printed). These four peptides use the coefficients V1 1.7, L1 1.7, L2 72, V2 6.3, L3 3.7, L6 2.3, V9 14, L9 4.3 and the constant 0.069, so they are an independent check of the A\*02:01 table, not of the other 40. (A search-result snippet of a further table lists IVGAETFYV = 330 for HLA-A\*0201; the bundled table gives 330.03; that page was not opened and the value is not used in a test.)
7. **Whole-peptide scores by the epytope formula** (oracle, plain Python): NLVPMVATV 159.96960000215304 (= 0.069 · 72 · 2.3 · 14 = 159.9696 by hand), GILGFVFTL 550.9267897319004, SLYNTVATL 157.2272640021258, SYFPEITHI 0.012330990000028479, IVGAETFYV 330.0329340036837; A\*01:01 VTEHDTLLY 562.499999997427 (= 562.5); B\*07:02 TPRVTGGGA 19.999999999920167; B\*27:05 RRKWRRWHL 5999.999999998845; 8-mers B\*08:01 FLRGRAYG 0.799999999995368 and B\*35:01 TPGPGVRY 39.999999999842544 (the 1e-11 deviations from the exact products are the 12-digit logarithms).
8. **Full-table hash.** The canonical dump (one line `allele<TAB>length<TAB>position<TAB>residue<TAB>coefficient` per value; position 0 / `CONST` first, then positions 1…L in residue order `ACDEFGHIKLMNPQRSTVWY`; alleles ordinal, lengths ascending; 147,719 bytes) has SHA-256 `b0fd5f28e28955071ed985e4f4da2fb666b57420fd8dbe40dfe67cf6b96c4359`; the oracle proves the resource's data lines hash to it, and the C# test recomputes it from the loaded matrices.
9. **Licence and provenance (exactly what was opened).** `LICENSE.txt` of the wheel is the BSD 3-Clause text with "Copyright (c) 2020, Benjamin Schuber, Mathias Walzer, Philipp Brachvogel, Andras Szolek, Christopher Mohr, and Oliver Kohlbacher" (reproduced verbatim in `BIMAS_NOTICE.txt`, including its unfilled `<copyright holder>` placeholders); METADATA says `License-Expression: BSD-3-Clause`; the 41 data files carry no header of their own; the scientific origin (BIMAS server of the NIH, Parker et al. 1994; NIH BIMAS documentation: "the coefficient tables used at this Web site have not been published elsewhere (except for HLA-A2)") is stated in the notice. No statement beyond that is made about the licence of the BIMAS tables themselves: the NIH server could not be reached to read terms of use.
10. **What is still absent.** BIMAS 10-mer tables (BLOCKED, A1-13: sources tried — `www-bimas.cit.nih.gov` and `bimas.dcrt.nih.gov` HTTP 502 via the proxy (twice, 2026-12-23), `web.archive.org` 403 egress policy, Parker 1994 at `journals.aai.org` / `jimmunol.org` 403 Cloudflare, Semantic Scholar not open access, PMC browser-check page, epytope 4.0.1 and `master` 8-/9-mers only, WebSearch for a 10-mer coefficient table found none); alleles outside the 41 tables; the pre-2005 "B*0401"-style label question above.

---

### IEDB SMM / SMMPMBEC matrices: licence reading, dump tool and opt-in test (B26 audit round 1, A1-2) — 2026-12-23

**URL:** https://downloads.iedb.org/tools/mhci/3.1.7/IEDB_MHC_I-3.1.7.tar.gz (341,557,930 bytes, MD5 `1642436ba8ef5698af4e2a5025168c23`, equal to the published MD5SUM); `mhc_i/LIAI_license.txt`; https://opensource.org/license/nposl-3-0 ; live API https://tools-cluster-interface.iedb.org/tools_api/mhci/ (HTTPS POST; HTTP 308 redirects plain HTTP)
**Accessed:** 2026-12-23
**How retrieved:** package downloaded in full with curl (`Seqeron-review/1.0`), listed, and the `.cpickle` matrices read with a restricted unpickler that forbids every global (they hold only int, dict, tuple and float); `seqpredictor.py` class `SMMMatrix` re-opened (`load_text_file`, `predict_peptide_list`: `score = offset; score += mat[aa][pos]; score = math.pow(10, score)`, unit "IC50 (nM)"; SMMPMBEC is the same class with `method_name='smmpmbec'`).

**Key Extracted Points:**

1. **Decision (lead, recorded here):** the matrices are **not embedded**; the licence reading is item 8 of the SMM section above (NPOSL 3.0 §1(a)/(b)/(c), §5, §17(a)/(d); copyleft on distributed copies and on conversions; the paper itself is CC BY 2.0). Embedding is an owner decision.
2. **Tool:** `tools/review/oracles/B26/iedb_smm_dump.py --package <extracted dir or IEDB_MHC_I-3.1.7.tar.gz> --method smm|smmpmbec [--allele HLA-A*02:01] [--length 9] --out <dir>`. Per matrix it writes `<method>__<stem>.matrix.txt` (exactly the layout `LoadIedbSmmMatrix` reads: `NumCols:<TAB>L`, 20 residue rows, offset line; values via Python `repr`, so they round-trip bit-exactly) and `<method>__<stem>.expected.tsv` (three peptides: per-position strongest, per-position weakest, one pseudo-random; IC50 = `math.pow(10, offset + Σ)` as `seqpredictor.py`; for `HLA-A-0201-9` additionally SLYNTVATL, SYFPEITHI, GILGFVFTL).
3. **Round trip, HLA-A\*02:01 9-mer:** SMM offset 5.08211 → SLYNTVATL 50.94598929399388, SYFPEITHI 2931.635688691525, GILGFVFTL 48.65304206329171 nM; live IEDB API (`method=smm`): 50.95 / 2931.64 / 48.65. SMMPMBEC offset 5.08043 → SLYNTVATL 51.4553, SYFPEITHI 2880.25, GILGFVFTL 45.7541 nM; live API (`method=smmpmbec`): **51.46 / 2880.25 / 45.75**. `LoadIedbSmmMatrix` + `PredictIc50Smm` on the dumped files reproduce all six to the API's printed precision (tolerance 0.005 nM).
4. **Whole package:** all 268 SMM matrices (lengths 8: 40, 9: 123, 10: 62, 11: 41, 12: 1, 15: 1; 171 of them HLA, the rest other species) and all 270 SMMPMBEC matrices were dumped and loaded; `PredictIc50Smm` equals the `seqpredictor.py` value for every peptide to a relative 1e-12 (the `[Explicit]` test of the isolated test run below). The older figure "271 SMMPMBEC matrices" of the audit counted one non-matrix file.
5. **User workflow:** download the package; `python3 -I iedb_smm_dump.py --package IEDB_MHC_I-3.1.7.tar.gz --method smm --allele HLA-A*02:01 --length 9 --out mats`; `OncologyAnalyzer.LoadIedbSmmMatrix(File.ReadLines("mats/smm__HLA-A-0201-9.matrix.txt"))`; `OncologyAnalyzer.PredictIc50Smm(peptide, matrix)` (or `PredictAndClassifySmm`). The opt-in test: `SEQERON_IEDB_SMM_DIR=mats dotnet test … --filter "FullyQualifiedName~OncologyAnalyzer_IedbSmmDump_Tests"`. The user is responsible for the licence of their copy of the package.

---

### MHCflurry 2.0 — Class I pan-allele binding-affinity neural network (O'Donnell et al. 2020; Apache-2.0 source + weights)

**URL:** https://github.com/openvax/mhcflurry (source, Apache-2.0) ; primary paper https://doi.org/10.1016/j.cels.2020.06.010 ; licence https://github.com/openvax/mhcflurry/blob/master/LICENSE
**Accessed:** 2026-06-25
**Authority rank:** 1 (primary paper) / 3 (reference implementation: the MHCflurry source actually installed — `mhcflurry` 2.1.5 — and the `models_class1_pan` release 20200610 read in this session)

**How retrieved:** `pip3 install --user mhcflurry` (version 2.1.5) and `mhcflurry-downloads fetch models_class1_pan` to obtain the Apache-2.0 source + trained weights; the installed module files were read directly (`amino_acid.py`, `encodable_sequences.py`, `allele_encoding.py`, `class1_neural_network.py`, `regression_target.py`, `ensemble_centrality.py`, `class1_affinity_predictor.py`); the model `manifest.csv` (`network_json` Keras graphs), the `weights_*.npz` arrays, and `allele_sequences.csv` were inspected with numpy/pandas; oracle IC50 values were produced by re-running the `Class1AffinityPredictor` Python API in-session; the `LICENSE` (`mhcflurry-2.1.5.dist-info/licenses/LICENSE`) was opened and confirmed to be the full **Apache License 2.0**.

**Key Extracted Points:**

1. **Amino-acid alphabet + BLOSUM62 (verbatim, `amino_acid.py`):** `COMMON_AMINO_ACIDS` sorted, then `"X"` appended → order **`ACDEFGHIKLMNPQRSTVWYX`** (21 symbols). `BLOSUM62_MATRIX` is the standard BLOSUM62 with an added all-zero `X` row/column except `X,X = 1`. Both peptide and allele use the `"BLOSUM62"` vector encoding (width 21).
2. **Peptide encoding (verbatim, `encodable_sequences.py`):** the pan-allele models use `alignment_method="left_pad_centered_right_pad"`, `max_length=15`. The peptide is placed three times in a `3·max_length = 45`-position layout — left-aligned (`result[:length]`), centred (`offset = max_length + floor((max_length−length)/2)`), and right-aligned (`result[-length:]`) — with the `X` index filling the rest; then BLOSUM62-encoded → 45×21 = **945** values. Minimum length 5, maximum 15.
3. **Allele pseudosequence (verbatim, `allele_encoding.py` + `allele_sequences.csv`):** each allele maps to a fixed **37-residue** MHC-pocket pseudosequence (e.g. `HLA-A*02:01 → YFAMYGEKVAHTHVDTLYGVRYDHYYTWAVLAYTWYA`), BLOSUM62-encoded and flattened → 37×21 = **777** values. (14 993 alleles; 11 609 are `HLA-`.)
4. **Network (verbatim, `class1_neural_network.make_network`):** inputs `peptide` (45×21) and `allele` (index → `Embedding` holding the pseudosequence representation). Both are `Flatten`ed and `concatenate`d (peptide-flat then allele-flat → **1722**). Then `layer_sizes` `Dense` layers with `activation="tanh"`, optional `Dropout` (inactive at inference), and a final `Dense(1, activation="sigmoid")`. Two topologies appear in the ensemble: `feedforward` (plain stack) and `with-skip-connections` (each hidden layer i≥1 receives `concatenate(densenet_layers[-2:])`, i.e. `concat(prev_prev_input, prev_activation)`); the output layer has no skip.
5. **Output → IC50 (verbatim, `regression_target.to_ic50`):** `to_ic50(x) = max_ic50 ** (1 − x)` with `max_ic50 = 50000.0`.
6. **Ensemble combiner (verbatim, `class1_affinity_predictor.predict_to_dataframe` + `ensemble_centrality.py`):** default `centrality_measure="mean"`; `logs = log(per-model ic50)`, `prediction = exp(mean(logs))` — i.e. the **geometric mean** of the per-network IC50s.
7. **`models_class1_pan` 20200610 ensemble:** 10 networks; topologies/`layer_sizes`: `[1024,512]`, `[256,512,512]`*, `[1024,1024]`, `[256,512]`*, `[1024,512]`, `[1024,1024]`, `[256,256,512]`*, `[256,512,512]`*, `[512,512]`, `[1024,512]` (`*` = with-skip-connections). Total ≈ 20.0 M parameters ≈ 80 MB of float32 weights.
8. **Apache-2.0 licence (verbatim header):** "`Apache License / Version 2.0, January 2004`". MHCflurry source and the bundled `models_class1_pan` weights/pseudosequences are redistributable with attribution; the `NOTICE`/attribution is preserved in `Resources/MHCFLURRY_NOTICE.txt`.

**MHC-NN-001 review 2026-12-23 (B26) — additional sources opened and facts extracted:**

*Sources (all downloaded into isolated scratch directories and read as data, never executed):* the PyPI sdists `mhcflurry-2.0.6.tar.gz` (sha256 `06f68b39…c741`), `mhcflurry-2.1.5.tar.gz` (`7536096d…29ae`) and `mhcflurry-2.5.45.tar.gz` (`e747ece7…bbe6e`); the model archive `models_class1_pan.selected.20200610.tar.bz2` from `https://github.com/openvax/mhcflurry/releases/download/pre-2.0/` (164 078 746 B, sha256 `8ad0f8ca09945889a1772f482f01d0500b6a8e38142a1882d0280c6fbc1aac61`; `info.txt`: "package mhcflurry 1.7.0, trained Wed Jun 10 2020", Keras 2.3.1 / TensorFlow graphs). A live `Class1AffinityPredictor` of mhcflurry 2.5.45 (torch 2.16.0 CPU, numpy 2.5.5, pandas 3.1.2) was run on that archive. `amino_acid.py`, `regression_target.py` and `ensemble_centrality.py` are identical in meaning across 2.0.6 / 2.1.5 / 2.5.45.

9. **BLOSUM62 / order, cell by cell (`amino_acid.py`):** the literal table re-indexed to `ACDEFGHIKLMNPQRSTVWYX` equals the former C# table in 441/441 cells; its 20×20 standard block equals the canonical NCBI matrix in `ProteinAligner` in 400/400 cells, but `ProteinAligner`'s X row/column (−2…0, X,X = −1) is not MHCflurry's (all 0, X,X = +1), so only the 20×20 block is delegated (DUP_MAP A19-12).
10. **Layout (`encodable_sequences.left_pad_centered_right_pad`):** `result[:len]`, `result[−len:]` and `result[max_length + floor((max_length−len)/2) : … + len]` are written into a 3·`max_length` X-filled index array; for `max_length = 15` the blocks never overlap (lengths 5…15 checked, both centring parities).
11. **Network (`class1_neural_network.make_network`, plus the Keras `network_json` of every member):** all ten members have `activation = tanh`, `output_activation = sigmoid`, `dropout_probability = 0.5` (Dropout is the identity at inference), `batch_normalization = False`, `locally_connected_layers = []`, `peptide_dense_layer_sizes = []`, `allele_dense_layer_sizes = []`, merge `concatenate`, one output; six are `feedforward`, four `with-skip-connections` (the graph shows `concatenate_1 ← [merged, dense_0 output]`, `concatenate_2 ← [dense_0, dense_1]`, output ← last hidden layer without skip). The pack therefore does not need to store the activations.
12. **Regression target:** `to_ic50(x) = 50000^(1−x)` is not clipped; `from_ic50(ic50) = clip(1 − ln(max(ic50, 1e-12)) / ln(50000), 0, 1)`; to_ic50(0.25) = 3343.701524882110, to_ic50(0.5) = 223.606797749979, to_ic50(0.75) = 14.953487812212.
13. **Ensemble (`predict_to_dataframe`):** per-model predictions are `log`-ed, `centrality_measure = "mean"` is `nanmean` along the model axis, then `exp` (geometric mean of the IC50s = `to_ic50(mean of the raw outputs)`). Hence a test with identical networks cannot tell the geometric mean from the arithmetic mean; with two distinct networks they differ by more than 40 % here.
14. **Input contract of the predictor (live, mhcflurry 2.5.45; source `class1_affinity_predictor.predict_to_dataframe`):** `supported_peptide_lengths` is **(5, 15)** (not 8–15); the peptide filter is `peptide.str.upper().str.match("^[ACDEFGHIKLMNPQRSTVWY]+$")` — `SIINFEKLX`, `SIINFEK*`, `SIIN FEKL` raise `ValueError` (`NaN` with `throw=False`), lower case `siinfekl` is accepted with the identical IC50, lengths 4 and 16 raise; alleles go through `normalize_allele_name` (`HLA-A0201`, `A*02:01`, `HLA-A*02:01:01` → 11927.15894153 nM, the same as `HLA-A*02:01`), an unknown allele (`HLA-A*99:99`, `foo`) raises. The network-level encoder alone (`Class1NeuralNetwork.predict`) accepts `X` and raises `KeyError` for other letters unless `allow_unsupported_amino_acids=True`.
15. **Pseudosequence file:** the bundled `Resources/mhcflurry.allele_sequences.csv` equals the release's `models.combined/allele_sequences.csv` (14 993 rows, 11 609 `HLA-`, every sequence 37 residues over `ACDEFGHIKLMNPQRSTVWXY`; some contain `X`, e.g. `H-2-Kq` begins `XX`; 0 differing rows). sha256 of the sorted `"allele,sequence\n"` listing `94b98db1ca20ffc91e73966cc8083a0792368c216514ee5f44732ea7b9cb3b32`, of the raw file `077f8ed415f4fe2519e03a9e396c0aa1799879b0e0ce6bc2f1b17232c01f4d48`.
16. **Weight pack:** the MHCF v1 pack (80 029 068 B, sha256 `23268304339134557388f0e787c9431194c770e07830379ccc1c0276131056d3`, written by the oracle from the ten `weights_*.npz`) is byte-for-byte the pack MHC-WEIGHTS-001 documents (same size and sha256).


**MHC-NN-001 audit round 1 (B26 WP6, A1-10) — percent rank (`prediction_percentile`), 2026-12-23 — sources opened and facts extracted:**

*Sources (fetched with the neutral User-Agent `Seqeron-review/1.0` into the scratchpad, read as data, never executed):* `https://raw.githubusercontent.com/openvax/mhcflurry/master/mhcflurry/percent_rank_transform.py`, `histogram_percent_rank_transform.py` and `compact_percent_rank_transform.py` (master); the sdists 2.0.6 / 2.1.5 / 2.5.45 (`percent_rank_transform.py`, `histogram_percent_rank_transform.py`, `percentile_calibration.py`, `class1_affinity_predictor.py`: `load`, `percentile_ranks`, `percent_rank_calibrated_allele`, `predict_to_dataframe`, `calibrate_percentile_ranks`); `models_class1_pan.selected.20200610/models.combined/percent_ranks.csv` (83 090 609 B) read with numpy / pandas and through a live `Class1AffinityPredictor` (mhcflurry 2.5.45, torch CPU). Apache-2.0. Oracle: `tools/review/oracles/B26/mhc_percent_rank_oracle.py` (numpy only; `--mhcflurry` adds the cross-checks below).

17. **File layout of the current source.** In 2.0.6 and 2.1.5 (byte-identical) the class is `PercentRankTransform` in `percent_rank_transform.py`. In 2.5.45 and on master `percent_rank_transform.py` is only a backward-compatible alias (`PercentRankTransform = HistogramPercentRankTransform`) and the class lives in `histogram_percent_rank_transform.py` (byte-identical in 2.5.45 and master; `fit`, `transform`, `to_series`, `from_series` identical in meaning to 2.0.6). The auditor's file name `histogram_percent_rank_transform.py` is the newer layout, the other is the older one; there is no behavioural difference.
18. **Transform (verified verbatim).** `fit`: `(hist, bin_edges) = numpy.histogram(values, bins)`; `cdf = nan(len(hist) + 3)`; `cdf[0] = cdf[1] = 0`; `cdf[-1] = 100`; `cdf[2:-1] = cumsum(hist * 100 / sum(hist))`. `transform(values)`: `indices = numpy.searchsorted(bin_edges, values)` (default side = left); `result = cdf[indices]`; `result[isnan(values)] = nan`; `numpy.minimum(result, 100)`. `to_series`: index `[nan] + bin_edges + [nan]`; `from_series`: `cdf = series.values`, `bin_edges = series.index.values[1:-1]`. **Correction of the auditor's reading:** the CDF has `n_bins + 3` entries and there are `n_bins + 1` edges, so `searchsorted` returns at most `len(edges) = n_bins + 1`, i.e. `cdf[-2]` (the full cumulative sum, 100 up to float noise); `cdf[-1] = 100` is a sentinel that no lookup can reach. An IC50 exactly equal to the last edge gets `cdf[len(edges) - 1]`, the cumulative value *before* the last bin (HLA-A*02:01: 100.00000000000001 clipped to 100 only because that bin is empty; HLA-B*07:02: 99.99999999999996). Below or equal to the first edge the index is 0 (and 1 for the first interval): 0. `+inf` gives `cdf[-2]`, `-inf`, 0 and negative numbers give 0, NaN gives NaN. The 2.5.45 predictor catches `ValueError` only for the new *compact* transform (non-positive IC50); the histogram transform never raises.
19. **Where `prediction_percentile` comes from (`predict_to_dataframe`, 2.0.6 l.1369 / 2.5.45 l.2042).** `df["prediction_percentile"] = self.percentile_ranks(df.prediction, alleles=df.normalized_allele.values, throw=throw)`: the rank of the **ensemble** (geometric-mean) IC50, not of a member. When the predictor holds no transform at all the column is absent (`warnings.warn("No percentile rank information available.")`).
20. **Allele selection (`percentile_ranks`).** The allele is normalised (`normalize_allele_name`, mhcgnomes, `use_allele_aliases=True`) and looked up in `allele_to_percent_rank_transform`; if absent the allele is ranked with **another allele that has the identical pseudosequence** (2.0.6 / 2.1.5: iteration order of `allele_to_sequence`; 2.5.45 `percent_rank_calibrated_allele`: `sorted`), otherwise `ValueError("Allele X has no percentile rank information")` (`throw=True`, the default) or NaN with a warning (`throw=False`). In the 20200610 release **no pseudosequence group has more than one column** (0 of the groups), so the donor is unique and the two ordering rules cannot differ; 6 417 alleles of the 14 993 in `allele_sequences.csv` have a column, 8 576 are ranked through a donor, none is left without a transform (e.g. `HLA-A*24:02` → `HLA-A*24:01`: 0.0 / 0.10675 / 2.472 at 5 / 50 / 5000 nM, identical to `HLA-A*24:01`).
21. **The released `percent_ranks.csv`.** Header `bin,<6 417 alleles>`; 1 002 data rows = 1 000 bin edges + two rows with an empty `bin` cell (first and last: `cdf[0]`, `cdf[-1]`); edges `1.0 … 50000.0`, strictly increasing (default bins `to_ic50(numpy.linspace(1, 0, 1000))`, `calibrate_percentile_ranks`); no NaN anywhere; `cdf` in `[0, 100.00000000000017]`; `cdf[0] = cdf[1] = 0` and `cdf[-1] = 100` in every column; `cdf[-2]` between 99.9999999999998 and 100.00000000000017; 2 147 columns decrease by up to 1.7e-13 at the last step (the sentinel 100 after a stored value above 100), none by more than the 1e-10 tolerance that mhcflurry's own `from_dict` validation uses.
22. **Load-time renaming.** mhcflurry renormalises the column names at load (mhcgnomes aliases): 592 of the 6 417 raw columns are held under another key by 2.5.45 (585 non-human, e.g. `BoLA-1*07:01` → `BoLA-1*007:01`, and 9 HLA columns: `HLA-B*44:01`, `HLA-C*01:01`, `-C*02:01`, `-C*03:01`, `-C*06:01`, `-C*12:01`, `-C*14:01`, `-C*15:01`, `-C*16:15`). A query under such a raw name is answered by mhcflurry with the column of the aliased allele (e.g. `HLA-C*02:01` → `HLA-C*02:02`: 27.52 at 20 000 nM against 16.97 for the raw `HLA-C*02:01` column). This is the allele-name decision of MHC-WEIGHTS-001 (`NormalizeAlleleName` without the IMGT alias table), not of this unit: here, as for the pseudosequence, the allele is an exact key. Reported to the MHC-WEIGHTS-001 owner.
23. **Other formats (not part of this port).** mhcflurry 2.5.x keeps the CSV for histogram transforms with a shared edge grid and writes `percent_ranks.json` (`mhcflurry-percent-ranks-v1`; `histogram-cdf-v1` or the new `CompactPercentRankTransform`, now the default for new calibrations) otherwise; the 2.3.0 release `models_class1_pan.selected.20260928` uses the JSON compact form together with 39-residue pseudosequences and torch kernels. That release is a different model family (MHC-WEIGHTS-001 "pack v2", B29 item C1), and the 20200610 weights/pseudosequences/CSV of this unit never meet it.
24. **Implementation reuse.** The transform and the CSV reader already exist once in the repository (MHC-WEIGHTS-001, `PercentRankTable`, B29): same formula (`cdf[searchsorted-left]`, `min(., 100)`, NaN), same equal-pseudosequence rule (`sorted`, 2.5.45), strict reader. MHC-NN-001 therefore adds only the weight-pack-path entry points (`LoadPercentRankTable`, `PredictPercentRank`, `TryPredictPercentRank`, `PredictIc50AndPercentRank`) that call it, with the bundled pseudosequence table as the donor map; no second transform class.

#### MHC-NN-001 audit round 1 — percent rank, oracle numbers (numpy float64 ensemble IC50 → numpy transform; `mhc_percent_rank_oracle.py real --mhcflurry`)

| Peptide | Allele (column used) | numpy ensemble IC50 (nM) | mhcflurry `prediction` (nM) | `prediction_percentile` | nearest bin edge (relative) |
|---------|----------------------|--------------------------|-----------------------------|-------------------------|-----------------------------|
| SIINFEKL | HLA-A\*02:01 | 11927.160413 | 11927.158942 | 6.296000000000002 | 3.6e-03 |
| GILGFVFTL | HLA-A\*02:01 | 19.955122 | 19.955126 | 0.09700000000000007 | 4.3e-03 |
| NLVPMVATV | HLA-A\*02:01 | 16.570969 | 16.570970 | 0.06075000000000004 | 2.5e-03 |
| ELAGIGILTV | HLA-A\*02:01 | 83.553826 | 83.553840 | 0.5357499999999995 | 4.2e-03 |
| SIINFEKL | HLA-B\*07:02 | 29061.956599 | 29061.957983 | 23.987000000000002 | 1.1e-03 |
| GILGF | HLA-A\*02:01 | 22484.252323 | 22484.252412 | 15.249750000000002 | 2.3e-03 |
| GILGFVFTLTVPSER | HLA-A\*02:01 | 32468.766308 | 32468.766330 | 71.24887500000001 | 1.5e-03 |
| FLRGRAYGL | HLA-B\*08:01 | 37.905452 | 37.905452 | 0.004625 | 4.0e-03 |
| YFYFYFYFY | HLA-B\*40:01 | 30875.029497 | 30875.029344 | 18.679374999999997 | 5.3e-03 |
| SIINFEKL | HLA-A\*24:02 (donor HLA-A\*24:01) | 22084.270799 | 22084.271712 | 9.652375 | 4.9e-03 |

Both columns give the **same percentile to the last digit** (the step function is flat across the 1e-7 IC50 differences; the smallest distance of any case to a bin edge, 1.06e-3, is 200 times the 5e-6 float32 tolerance). Transform cross-checks (`--mhcflurry`): the numpy transform equals the loaded `HistogramPercentRankTransform` on 5 825 alleles × 357 values (2 079 525 values incl. every edge, NaN, ±inf, 0, negatives, 50000, 1.0; worst difference 0), and `Class1AffinityPredictor.percentile_ranks` on 80 random HLA alleles × 200 values (worst difference 0); `HLA-A*02:01` probes `[0.5, 1, 49461.39…, 50000, 50000.0000001, 60000, inf, -inf, nan] → [0, 0, 100, 100, 100, 100, 100, 0, nan]`, `HLA-B*07:02` `→ [0, 0, 99.99999999999996 ×5, 0, nan]` (so only above the last edge does a stored 99.99999999999996 survive; it is never forced to 100).

#### MHC-NN-001 audit round 1 — synthetic table of the CI tests (oracle `mhc_percent_rank_oracle.py synthetic --mhcflurry`)

Edges `1, 10, 100, 1000, 10000, 50000`; columns (histogram → stored cdf): `HLA-A*02:01` [10,20,30,25,15] → 10, 30, 60, 85, 100; `HLA-B*07:02` [0,0,1,4,1] → 0, 0, 16.666666666666668, 83.33333333333334, **100.00000000000001**; `HLA-C*07:02` [0,0,1,10,1] → 0, 0, 8.333333333333334, 91.66666666666666, **99.99999999999999**; `HLA-A*24:05` [2,2,2,2,2]; `HLA-A*24:116` [5,0,0,0,5]. 18 probes per column (below / at / just above the first edge, between edges, at an interior edge and just above it, at the last edge and above it, 0, negative, ±inf, NaN) are pinned (54 values, identical in the real `Class1AffinityPredictor.percentile_ranks`, worst difference 0 over 94 probes including the donor ones). Donor: `HLA-A*24:02` (no column; same pseudosequence as `A*24:05` and `A*24:116` in the bundled table) is ranked with `A*24:05` (sorted first: 80 at the last edge, `A*24:116` would give 50); `HLA-A*01:01` and an unknown name have no transform (`ValueError` in mhcflurry, NaN with `throw=False`). Ensemble [single, skip] fixtures: SIINFEKL/A\*02:01 single 11483.195200734 → 85, skip 220.931890989 → 30, geometric 1592.797548432 → 60; GILGFVFTL/A\*02:01 geometric 65.002151210 → 10; NLVPMVATV/A\*02:01 62.240954714 → 10; SIINFEKL/B\*07:02 2523.378460593 → 16.666666666666668 (members 83.33333333333334 / 0).

---

### Class I peptide-length window — re-confirmed for the 8→14 widening (2026-06-26)

**Accessed:** 2026-06-26
**Authority rank:** 1 (Reynisson 2020 / NetMHCpan-4.1 service) + 3 (MHCflurry reference source).
**How retrieved (this session):**
- WebFetch of the NetMHCpan-4.1 service page `https://services.healthtech.dtu.dk/services/NetMHCpan-4.1/` — the class I peptide-length selector offers checkboxes "8mer / 9mer / 10mer / 11mer / 12mer / 13mer / 14mer peptides" (the full 8–14 class I window).
- WebFetch of the MHCflurry source `https://raw.githubusercontent.com/openvax/mhcflurry/master/mhcflurry/encodable_sequences.py` — `left_pad_centered_right_pad` states "We arbitrarily set a minimum length of 5"; the encoding raises `EncodingError` when `length < min_length or length > max_length`; the result shape is `(n, max_length * 3)`.
- WebFetch of `https://raw.githubusercontent.com/openvax/mhcflurry/master/mhcflurry/class1_neural_network.py` — the pan-allele `network_hyperparameter_defaults.peptide_encoding` sets `"max_length": 15`.

**Conclusion:** the faithful class I window is **8–14** (NetMHCpan-4.1 service), within the encoding's 5–15 support (`max_length = 15`). `MhcClassIMaxPeptideLength` is widened 11 → 14 (not 15) to match the NetMHCpan-4.1 class I window; callers may pass `maxLength` up to 15 to reach the encoding ceiling.

---

## Documented Corner Cases and Failure Modes

### From MHCflurry source

1. **Peptide length out of [5, 15]:** `EncodableSequences` raises `EncodingError`; the C# port throws `ArgumentOutOfRangeException`.
2. **Non-canonical residue:** mapped to the `X` index (`allow_unsupported_amino_acids` / the `X` fallback), encoded as the all-but-`X`-zero vector.
3. **Allele not in the table:** the pan-allele predictor needs a known pseudosequence; the port throws `KeyNotFoundException` for an unknown allele.
4. **Two topologies in one ensemble:** a forward pass that ignores the `with-skip-connections` wiring produces wrong inputs to the 2nd/3rd dense layer (dimension mismatch) — the port reads `topology` per network and wires the skips accordingly.
5. **Embedding weights are external:** the `weights_*.npz` `array_0` embedding entry is shape `(0, 777)` (empty) — the allele representation is supplied at predict time from `allele_sequences.csv`, not from the npz; the port drops the empty embedding array and supplies the pseudosequence via `EncodePseudosequence`.

### From BIMAS scoring documentation / SMM

1. **Unlisted residue:** BIMAS product → coefficient 1.0 (no effect); SMM sum → contribution 0.0 (no effect).
2. **Peptide length must equal the matrix position count:** the loader stores one row per position; `Predict*` throws `ArgumentException` if `peptide.Length ≠ Rows.Count`.
3. **SMM IC50 is > 0** for any finite score (10^x > 0) and finite for scores within ±308 (real SMM scores are ≈ −1…6); a score outside that range over/underflows to ∞/0 and is rejected by `ClassifyBindingAffinity` (`ArgumentOutOfRangeException`).
4. **Matrix availability (updated 2026-12-23):** the BIMAS 8- and 9-mer tables for 33 alleles are bundled (`LoadBundledBimasMatrix`); BIMAS 10-mer tables, alleles outside the 41 tables and the IEDB SMM / SMMPMBEC matrices (NPOSL 3.0 copyleft, owner decision) are caller-supplied via `LoadScoringMatrix` / `LoadIedbSmmMatrix`.
5. **BIMAS allele or length without a bundled table:** `LoadBundledBimasMatrix` throws `ArgumentException` naming the bundled set (never a silent fallback to another allele). A 9-mer table cannot score an 8-mer (`ArgumentException` from the scorer).

### From Reynisson et al. (2020)

1. **Class I length out of range:** lengths below 8 or above 14 are not valid class I peptides; the NetMHCpan-4.1 class I service offers 8/9/10/11/12/13/14-mer options. The accepted class I range is the full 8–14 window. A peptide whose length is outside the class's accepted range is not a valid binder candidate.

### From Sette et al. (1994) / IEDB

1. **Boundary semantics:** the cutoffs are stated as strict "<" inequalities (`<50 nM`, `<500 nM`). A peptide at exactly 50 nM is therefore NOT strong by the strict tier text; a peptide at exactly 500 nM is NOT a binder by the strict tier text. The tests encode the strict-inequality reading from the source.

---

## Test Datasets

### Dataset: NetMHCpan-4.1 class I %Rank decision points

**Source:** Reynisson et al. (2020), PMC7319546 — "%Rank < 0.5% and %Rank < 2% ... for SBs and WBs for class I".

| Parameter | Value |
|-----------|-------|
| Strong binder %Rank cutoff (class I) | < 0.5 |
| Weak binder %Rank cutoff (class I) | < 2.0 |
| %Rank = 0.5 (boundary) | NOT strong (strict `<`) → Weak (0.5 < 2.0) |
| %Rank = 2.0 (boundary) | NOT weak (strict `<`) → NonBinder |
| %Rank = 0.4 | Strong |
| %Rank = 1.0 | Weak |
| %Rank = 5.0 | NonBinder |

### Dataset: IEDB / Sette class I IC50 (nM) decision points

**Source:** Sette et al. (1994), PMID 7527444; IEDB threshold tiers (high <50, intermediate <500).

| Parameter | Value |
|-----------|-------|
| Strong binder IC50 cutoff | < 50 nM |
| Weak (intermediate) binder IC50 cutoff | < 500 nM |
| IC50 = 10 nM | Strong |
| IC50 = 50 nM (boundary) | NOT strong → Weak (50 < 500) |
| IC50 = 200 nM | Weak |
| IC50 = 500 nM (boundary) | NOT weak → NonBinder |
| IC50 = 1000 nM | NonBinder |

### Dataset: peptide length validity by MHC class

**Source:** Reynisson et al. (2020) (class I 8–14); IEDB class II tool description (13–25).

| Parameter | Value |
|-----------|-------|
| Class I accepted length range | 8–14 (NetMHCpan-4.1 class I peptide window) |
| Class II accepted length range | 13–25 |
| Class I length 7 | invalid (too short) |
| Class I length 9 | valid |
| Class I length 14 | valid (NetMHCpan-4.1 class I max) |
| Class I length 15 | invalid (above 8–14) |
| Class II length 15 | valid |
| Class II length 12 | invalid |

### Dataset: SMM transform anchor points (IEDB `IC50 = 10^score`)

**Source:** IEDB `mhc_i` `SMMMatrix.predict_peptide_list` (`math.pow(10, score)`); Peters & Sette 2005 (log(IC50) target).

| score (log10 IC50 nM) | Predicted IC50 (nM) | `ClassifyBindingAffinity` |
|----------------|---------------------|----------------------------|
| −1.0 | 0.1 | Strong |
| 0.0 | 1 | Strong |
| 1.0 | 10 | Strong |
| 2.0 | 100 | Weak |
| 2.5 | 316.22776601683796 (= √10⁵) | Weak |
| 3.0 | 1000 | NonBinder |
| log10(50) = 1.69897 | 50 (boundary) | — (Weak by strict `<`) |
| log10(500) = 2.69897 | 500 (boundary) | — (NonBinder by strict `<`) |

### Dataset: real IEDB HLA-A\*02:01 9-mer SMM matrix vs the live IEDB API (2026-12-23)

| Peptide | Σ + offset (5.08211) | 10^score (IEDB code) | IEDB web API | `50000^(1−score)` (rejected) |
|---------|----------------------|----------------------|--------------|--------------------------|
| SLYNTVATL | 1.707110 | 50.9460 | 50.95 | 4.76e-4 |
| SYFPEITHI | 3.467110 | 2931.6357 | 2931.64 | 2.55e-12 |
| GILGFVFTL | 1.687110 | 48.6530 | 48.65 | 5.91e-4 |

### Dataset: bundled BIMAS HLA-A\*02:01 9-mer table (oracle `tools/review/oracles/B26/bimas_tables.py`)

| Peptide | Coefficients by position (neutral = 1) | × constant 0.069 | epytope `exp(Σ ln c + ln con)` | published BIMAS score (Shao 2020) |
|---------|----------------------------------------|------------------|-------------------------------|-----------------------------------|
| NLVPMVATV | L2 72, V6 2.3, V9 14 | 159.9696 | 159.96960000215304 | — |
| GILGFVFTL | I2 9.9, L3 3.7, F5 3.8, V6 2.3, F7 5.8, L9 4.3 | 550.926789732 | 550.9267897319004 | — |
| SLYNTVATL | L2 72, Y3 3.2, V6 2.3, L9 4.3 | 157.227264 | 157.2272640021258 | — |
| SYFPEITHI | Y2 0.01, F3 3.7, I6 2.3, I9 2.1 | 0.01233099 | 0.012330990000028479 | — |
| VLLLTTLLV | V1 1.7, L2 72, L3 3.7, V9 14 | 437.48208 | 437.4820800057806 | 437.482 |
| TLLVPAHLV | L2 72, L3 3.7, V9 14 | 257.3424 | 257.34240000344425 | 257.342 |
| LLTTLLVPA | L1 1.7, L2 72, L6 2.3 | 19.42488 | 19.424880000166027 | 19.425 |
| SVLLLTTLL | V2 6.3, L3 3.7, L9 4.3 | 6.916077 | 6.916077000053218 | 6.916 |
| IVGAETFYV | I1 1.7, V2 6.3, F7 5.8, Y8 5.5, V9 14 | 330.032934 | 330.0329340036837 | 330 (snippet only) |

Anchors: position 2 L 72, M 52, I 9.9, V 6.3, Q 7.3; position 9 V 14, L 4.3, I 2.1, T 1.5; constant 0.069. Other alleles locked by the epytope formula: A\*01:01 VTEHDTLLY 562.5 (T2 2.5 · E3 90 · L7 5 · Y9 50 · 0.01), B\*07:02 TPRVTGGGA 20 (P2 20 · R3 10 · 0.1), B\*27:05 RRKWRRWHL 6000 (R1 3 · R2 200 · L9 10 · constant 1), B\*08:01 8-mer FLRGRAYG 0.8 (L2 2 · R3 20 · R5 20 · G8 0.1 · 0.01), B\*35:01 8-mer TPGPGVRY 40 (P2 20 · Y8 20 · 0.1).

### Dataset: synthetic IEDB-format 9-mer matrix (oracle `tools/review/oracles/B26/mhc_smm_oracle.py`, verbatim port of the IEDB code)

Cell (residue index i in `ACDEFGHIKLMNPQRSTVWY`, position j) = `(((7i + 3j) mod 11) − 5)/20` printed `%.2f`; offset 2.5. Expected IC50 (nM): GILGFVFTL 100 (score 2.0); SLYNTVATL 316.22776601683796; SYFPEITHI 501.18723362727246 (NonBinder, just above 500); AAAAAAAAA 223.87211385683401; WWWWWWWWW 251.18864315095797; GILGFVFTL with offset 1.2 → 5.0118723362727193 (Strong).

### Dataset: BIMAS product rule (hand-built 3-position matrix; neutral coefficient = 1.0)

**Source:** BIMAS scoring rule: T½ = finalConstant · ∏ coefficients.

| Peptide | Per-position coefficients | Final constant | Predicted T½ |
|---------|---------------------------|----------------|--------------|
| `LMV` | 2.0 · 3.0 · 1.5 = 9.0 | 10.0 | 90.0 |
| `AAA` (unlisted at every row) | 1.0 · 1.0 · 1.0 = 1.0 | 10.0 | 10.0 |

### Dataset: SMM 9-mer strong-vs-non-binder ranking (hand-computed)

**Source:** SMM additive model + IC50 = 10^score. Matrix with intercept 3.0 and per-position contributions −0.40, −0.20, −0.30, −0.10, −0.20, −0.20, −0.20, −0.10, −0.30 for `GILGFVFTL` (influenza M1 58–66, the paradigm HLA-A*02:01 binder; sum −2.0) gives score 1.0 → IC50 = 10 nM (Strong); a poly-`W` 9-mer matches no listed residue → score = intercept 3.0 → 1000 nM (NonBinder). Strong binder IC50 ≪ non-binder IC50.

### Dataset: MHCflurry pan-allele affinity oracle (mhcflurry 2.1.5, models_class1_pan 20200610)

**Source:** Oracle IC50 (nM) produced in-session by re-running the MHCflurry Python API. **Single-network** column = the smallest ensemble member (feedforward `[512,512]`, `PAN-CLASS1-1-3ed9fb2d2dcc9803`), which is the network embedded for the C# parity test. **Full-ensemble** column = geometric mean over all 10 members (`Class1AffinityPredictor.predict`). SIINFEKL/HLA-A\*02:01 = a self peptide (non-binder, µM range); GILGFVFTL (influenza M1 58–66), NLVPMVATV (CMV pp65), ELAGIGILTV (MART-1 26–35 A27L), AAAWYLWEV, SLYNTVATL (HIV Gag), CINGVCWTV = known HLA-A\*02:01 binders.

| Peptide | Allele | Single-net IC50 (nM) | Full-ensemble IC50 (nM) |
|---------|--------|----------------------|--------------------------|
| SIINFEKL | HLA-A\*02:01 | 11483.195201 | 11927.160413 |
| GILGFVFTL | HLA-A\*02:01 | 19.123150 | 19.955122 |
| NLVPMVATV | HLA-A\*02:01 | 17.542640 | 16.570969 |
| ELAGIGILTV | HLA-A\*02:01 | 119.054961 | 83.553826 |
| AAAWYLWEV | HLA-A\*02:01 | 16.559303 | 18.886903 |
| SIINFEKL | HLA-B\*07:02 | 28830.796646 | 29061.956599 |
| SLYNTVATL | HLA-A\*02:01 | 28.972028 | 35.353629 |
| CINGVCWTV | HLA-A\*02:01 | 92.105940 | 99.784630 |
| GILGFVFTLAAA (len 12) | HLA-A\*02:01 | 25274.910033 | 26924.587653 |
| GILGFVFTLAAAA (len 13) | HLA-A\*02:01 | 32389.125801 | 31120.606836 |
| GILGFVFTLAAAAA (len 14) | HLA-A\*02:01 | 32972.178346 | 32737.844408 |

The C# port reproduces both the single-network IC50s (tested in CI against the embedded member) and the full-ensemble IC50s (verified in-session against the live model) to within **< 0.03%** relative error. The length-12/13/14 rows confirm the widened class I window (8 → 14): the `left_pad_centered_right_pad` encoding (`max_length = 15`) and the forward pass score 12/13/14-mers unchanged. The 8–11 results are byte-identical to the previous session (the encoding constants are untouched). Single-net 12/13/14 values are from an independent NumPy forward pass over the embedded member's `weights_*.npz` (the same reference reproducing the 8/9-mer goldens exactly); full-ensemble values are from `Class1AffinityPredictor.predict` over all 10 `models_class1_pan` members, re-run in-session.

#### MHC-NN-001 review 2026-12-23 — 49-case cross-check (lengths 5…15, 18 alleles, all ten networks)

Independent oracle `tools/review/oracles/B26/mhc_nn_oracle.py` (numpy float64, written from the MHCflurry source and the Keras graphs, never reading the C# port) over the ten `weights_*.npz`, against the real `Class1AffinityPredictor.predict` of mhcflurry 2.5.45 (torch float32). "Single net" = member `PAN-CLASS1-1-3ed9fb2d2dcc9803` (the embedded fixture, numpy float64); "numpy ensemble" = geometric mean of the ten numpy IC50s; "mhcflurry" = its `prediction` column; "rel" = |numpy ensemble − mhcflurry| / mhcflurry.

| Peptide | Allele | Len | Single net (nM) | numpy ensemble (nM) | mhcflurry 2.5.45 (nM) | rel |
|---------|--------|-----|-----------------|---------------------|-----------------------|-----|
| SIINFEKL | HLA-A\*02:01 | 8 | 11483.195201 | 11927.160413 | 11927.158942 | 1.2e-07 |
| GILGFVFTL | HLA-A\*02:01 | 9 | 19.123150 | 19.955122 | 19.955126 | 1.6e-07 |
| NLVPMVATV | HLA-A\*02:01 | 9 | 17.542640 | 16.570969 | 16.570970 | 7.9e-08 |
| ELAGIGILTV | HLA-A\*02:01 | 10 | 119.054961 | 83.553826 | 83.553840 | 1.6e-07 |
| AAAWYLWEV | HLA-A\*02:01 | 9 | 16.559303 | 18.886903 | 18.886902 | 4.4e-08 |
| SIINFEKL | HLA-B\*07:02 | 8 | 28830.796646 | 29061.956599 | 29061.957983 | 4.8e-08 |
| SLYNTVATL | HLA-A\*02:01 | 9 | 28.972028 | 35.353629 | 35.353627 | 5.7e-08 |
| CINGVCWTV | HLA-A\*02:01 | 9 | 92.105940 | 99.784630 | 99.784643 | 1.3e-07 |
| GILGFVFTLAAA | HLA-A\*02:01 | 12 | 25274.910033 | 26924.586724 | 26924.585374 | 5.0e-08 |
| GILGFVFTLAAAA | HLA-A\*02:01 | 13 | 32389.125801 | 31120.603935 | 31120.604327 | 1.3e-08 |
| GILGFVFTLAAAAA | HLA-A\*02:01 | 14 | 32972.178346 | 32737.843826 | 32737.844540 | 2.2e-08 |
| GILGF | HLA-A\*02:01 | 5 | 20913.713441 | 22484.252323 | 22484.252412 | 4.0e-09 |
| GILGFV | HLA-A\*02:01 | 6 | 2549.110775 | 2875.959426 | 2875.959274 | 5.3e-08 |
| GILGFVF | HLA-A\*02:01 | 7 | 21275.033973 | 23990.496129 | 23990.495916 | 8.9e-09 |
| GILGFVFTLT | HLA-A\*02:01 | 10 | 1659.254459 | 700.144728 | 700.144830 | 1.4e-07 |
| GILGFVFTLTV | HLA-A\*02:01 | 11 | 1452.842500 | 1923.019128 | 1923.019571 | 2.3e-07 |
| GILGFVFTLTVP | HLA-A\*02:01 | 12 | 33308.989492 | 31870.908442 | 31870.909023 | 1.8e-08 |
| GILGFVFTLTVPS | HLA-A\*02:01 | 13 | 33567.003730 | 32337.134531 | 32337.133846 | 2.1e-08 |
| GILGFVFTLTVPSE | HLA-A\*02:01 | 14 | 31919.500318 | 32426.593197 | 32426.592998 | 6.1e-09 |
| GILGFVFTLTVPSER | HLA-A\*02:01 | 15 | 32155.954484 | 32468.766308 | 32468.766330 | 7.0e-10 |
| RAKFKQLL | HLA-B\*08:01 | 8 | 74.853199 | 93.668474 | 93.668480 | 6.5e-08 |
| FLRGRAYGL | HLA-B\*08:01 | 9 | 25.555149 | 37.905452 | 37.905452 | 1.7e-08 |
| CTELKLSDY | HLA-A\*01:01 | 9 | 77.895959 | 64.027306 | 64.027310 | 6.0e-08 |
| VTEHDTLLY | HLA-A\*01:01 | 9 | 28.054746 | 28.695202 | 28.695201 | 3.7e-08 |
| RLRAEAQVK | HLA-A\*03:01 | 9 | 50.718744 | 52.913737 | 52.913734 | 6.5e-08 |
| IVTDFSVIK | HLA-A\*11:01 | 9 | 44.089745 | 42.382599 | 42.382593 | 1.4e-07 |
| AVFDRKSDAK | HLA-A\*11:01 | 10 | 43.048183 | 48.473178 | 48.473188 | 2.1e-07 |
| TPRVTGGGAM | HLA-B\*07:02 | 10 | 36.640747 | 35.711653 | 35.711650 | 7.8e-08 |
| RPHERNGFTVL | HLA-B\*07:02 | 11 | 36.359477 | 41.843832 | 41.843838 | 1.3e-07 |
| RPPIFIRRL | HLA-B\*07:02 | 9 | 67.796081 | 76.306493 | 76.306495 | 2.2e-08 |
| HPVGEADYFEY | HLA-B\*35:01 | 11 | 30.033739 | 33.207816 | 33.207812 | 1.2e-07 |
| EPLPQGQLTAY | HLA-B\*35:01 | 11 | 39.502348 | 37.918690 | 37.918689 | 2.7e-08 |
| KRWIILGLNK | HLA-B\*27:05 | 10 | 57.962963 | 73.037107 | 73.037093 | 1.8e-07 |
| TSTLQEQIGW | HLA-B\*57:01 | 10 | 62.722125 | 55.732688 | 55.732691 | 5.3e-08 |
| KAFSPEVIPMF | HLA-B\*57:01 | 11 | 55.624423 | 58.161931 | 58.161931 | 4.9e-09 |
| QASQEVKNW | HLA-B\*57:01 | 9 | 57.082879 | 49.819211 | 49.819209 | 4.4e-08 |
| YLQPRTFLL | HLA-A\*24:02 | 9 | 250.412114 | 207.543470 | 207.543471 | 7.2e-09 |
| KTWGQYWQV | HLA-A\*02:01 | 9 | 24.335894 | 22.388123 | 22.388126 | 1.1e-07 |
| GLCTLVAML | HLA-A\*02:01 | 9 | 37.575486 | 58.585829 | 58.585836 | 1.3e-07 |
| SLLMWITQC | HLA-A\*02:01 | 9 | 202.747166 | 332.123168 | 332.123124 | 1.3e-07 |
| KLVALGINAV | HLA-A\*02:01 | 10 | 27.505598 | 33.406514 | 33.406515 | 2.9e-08 |
| ACDEFGHIKLMNPQR | HLA-C\*07:02 | 15 | 23406.939317 | 25336.554676 | 25336.555304 | 2.5e-08 |
| STVWYACDEFGHIK | HLA-C\*04:01 | 14 | 25833.787158 | 25368.144139 | 25368.144648 | 2.0e-08 |
| MNPQRSTVWYACD | HLA-C\*06:02 | 13 | 27659.616681 | 25412.752484 | 25412.751516 | 3.8e-08 |
| HIKLMNPQRSTV | HLA-A\*68:02 | 12 | 31103.616377 | 29994.563015 | 29994.563069 | 1.8e-09 |
| WYACDEFGH | HLA-B\*58:01 | 9 | 27101.471795 | 27154.945204 | 27154.945293 | 3.3e-09 |
| LMNPQRSTV | HLA-B\*44:02 | 9 | 30174.877557 | 30294.603012 | 30294.603302 | 9.6e-09 |
| EFGHIKLM | HLA-B\*15:01 | 8 | 31571.259285 | 32399.812136 | 32399.812590 | 1.4e-08 |
| YFYFYFYFY | HLA-B\*40:01 | 9 | 30509.095552 | 30875.029497 | 30875.029344 | 5.0e-09 |

Worst relative difference over the 49 ensemble values **2.3e-7**; over all 490 single-network values **1.4e-6** (float32 vs float64 arithmetic). The same 49 cases through the C# port with the full 80 MB pack (all ten networks, four of them `with-skip-connections`, loaded locally) differ from the numpy oracle by at most **3.6e-15** (ensemble) / **4.9e-15** (per network) and from mhcflurry by **2.3e-7** / **1.4e-6** — so the C# skip-connection wiring is verified with real weights, not only with the synthetic pack. The first eleven rows reproduce the 2026-06-25 table above to six decimals (differences in the 7th digit come from float32 vs float64: the older numbers were the numpy ones).

Locked in CI (`MhcflurryAffinityPredictor_PredictIc50_Tests`): all 49 single-network values at 1e-9 relative (numpy) and 5e-6 (real mhcflurry model); the distinct-network ensemble (real `3ed9fb2d…` member + synthetic skip member): SIINFEKL/A\*02:01 single 11483.195200734, skip 220.931890989, geometric 1592.797548432, arithmetic 5852.063545861; GILGFVFTL/A\*02:01 geometric 65.002151210, arithmetic 120.037090136; NLVPMVATV/A\*02:01 62.240954714 / 119.186182852; SIINFEKL/B\*07:02 2523.378460593 / 14525.826053128.

---

## Assumptions

1. **ASSUMPTION: Full 10-network ensemble weights not embedded (size).** The MHCflurry `models_class1_pan` weights total ≈ 80 MB of float32, which are near-incompressible (the `.npz` files are already zip-format; gzip → 75 MB). Embedding 80 MB in the source repo would be the single largest data artifact and is declined for repo health. The peptide/allele encoders, the pseudosequence table (Apache-2.0, bundled, ~0.7 MB), the forward-pass engine, the `to_ic50` transform, and the geometric-mean combiner are all ported and source-verified; **one** ensemble member (~4.6 MB) is embedded as a test fixture for CI-portable forward-pass parity; the full ensemble is loaded from a caller-supplied MHCflurry weight pack via `LoadWeightPack`. This is not a correctness assumption — the algorithm is exact; it is a packaging boundary (analogous to the caller-supplied LM22 matrix in ONCO-IMMUNE-001). *(Review 2026-12-23: the boundary is now checked with the real 80 MB pack — all ten networks, including the four `with-skip-connections` members, reproduce the numpy oracle to 3.6e-15 and mhcflurry 2.5.45 to 2.3e-7; an opt-in `[Explicit]` test, `SEQERON_MHCFLURRY_WEIGHT_PACK`, repeats the ensemble check for anyone holding the pack.)*

1. **RESOLVED for BIMAS 8-/9-mers (2026-12-23); remaining boundaries.** The 2026-06-25 claim that no redistributable, cross-verifiable HLA coefficient matrix was obtainable was **wrong**: the 41 BIMAS tables (Parker 1994, 8- and 9-mers, 33 alleles) are redistributed by epytope 4.0.1 under BSD-3-Clause, are now bundled (`LoadBundledBimasMatrix`, `Resources/bimas_hla_class1.tsv`, `Resources/BIMAS_NOTICE.txt`), and reproduce four independently published whole-peptide BIMAS scores. What the library still does not ship: (i) BIMAS 10-mer tables (BLOCKED: the NIH server answers 502, `web.archive.org` is refused, the Parker 1994 full text is behind Cloudflare, epytope 4.0.1 / master carry 8- and 9-mers only — raw GitHub 404 for `A_0201_10.py`, `B_0702_10.py`, `A_0101_10.py`, WebSearch finds no 10-mer table), (ii) alleles outside the 41 tables, (iii) the IEDB SMM / SMMPMBEC matrices (NPOSL 3.0 copyleft: owner decision; the loader `LoadIedbSmmMatrix` and `tools/review/oracles/B26/iedb_smm_dump.py` exist), (iv) NetMHCpan-style trained models. Everything else is supplied by the caller through `LoadScoringMatrix`.

1. **RESOLVED: Class I length range = 8–14 (the full NetMHCpan-4.1 class I peptide window).** The accepted class I range is now the full 8–14 window stated by Reynisson et al. (2020) and offered by the NetMHCpan-4.1 class I service (8/9/10/11/12/13/14-mer options) — `OncologyAnalyzer.MhcClassIMaxPeptideLength` was widened 11 → 14, which propagates to both `IsValidPeptideLength` and the `GenerateNeoantigenPeptides` default window (ONCO-NEO-001). The MHCflurry `left_pad_centered_right_pad` peptide encoding admits lengths 5–15 (`max_length = 15`), so lengths 12–14 are scored unchanged: the embedded single-network member reproduces the live `mhcflurry` 2.1.5 single-net IC50 for `GILGFVFTLAAA` (len 12) = 25274.910033 nM, `GILGFVFTLAAAA` (len 13) = 32389.125801 nM, `GILGFVFTLAAAAA` (len 14) = 32972.178346 nM — the same NumPy forward-pass reference that reproduces the 8/9-mer goldens (SIINFEKL 11483.195201, GILGFVFTL 19.123150) exactly. The 8–11 behaviour is byte-identical (the encoding constants are unchanged). Earlier this unit adopted the narrower pVACtools 8–11 default; this is no longer an assumption.

---

## Recommendations for Test Coverage

1. **MUST Test:** IC50 classification at and around both cutoffs (10/50/200/500/1000 nM) yields Strong/Weak/NonBinder per the strict-`<` tiers — Evidence: Sette 1994; IEDB tiers.
2. **MUST Test:** %Rank classification at and around both cutoffs (0.4/0.5/1.0/2.0/5.0) yields Strong/Weak/NonBinder for class I — Evidence: Reynisson 2020.
3. **MUST Test:** class II %Rank cutoffs (2.0 / 10.0) classify SB/WB — Evidence: Reynisson 2020.
4. **MUST Test:** peptide length validity for class I (8–14) and class II (13–25) at boundaries — Evidence: Reynisson 2020; IEDB class II tool description (a *typical* range; NetMHCIIpan-4.0 itself accepts any length).
5. **SHOULD Test:** invalid inputs rejected — negative/NaN/infinite IC50, negative/NaN %Rank, %Rank > 100 — Rationale: %Rank is a percentile in [0,100]; IC50 is a positive concentration (invariant IC50 > 0).
6. **COULD Test:** a combined "classify candidate" helper that gates on length validity then affinity — Rationale: mirrors how a caller wires ONCO-NEO-001 windows to a supplied affinity.
7. **MUST Test (prediction):** SMM transform reproduces `IC50 = 10^score` (score 0→1, 1→10, 2→100, 2.5→√10⁵, 3→1000) and the real-IEDB-matrix scores (1.70711→50.95, 3.46711→2931.64, 1.68711→48.65 nM, the IEDB API values) — Evidence: IEDB `mhc_i` SMM code; live IEDB API.
8. **MUST Test (prediction):** `PredictAndClassifySmm` chains predict→classify, ranking a strong-binder score (1.0 → 10 nM, Strong) far below a non-binder score (3.0 → 1000 nM, NonBinder), with a Weak band (2.0 → 100 nM) — Evidence: IEDB formula + classification cutoffs.
9. **MUST Test (prediction):** BIMAS product rule = finalConstant · ∏ coefficients with unlisted residues = 1.0 — Evidence: BIMAS scoring documentation.
9a. **MUST Test (bundled BIMAS tables, `OncologyAnalyzer_BundledBimasMatrix_Tests`):** all 7,220 coefficients + 41 constants equal the epytope-derived values (SHA-256 of the canonical dump, 147,719 bytes); the Parker A\*02:01 anchors; whole-peptide scores against the epytope formula and against four published BIMAS scores; allele spellings; unknown allele / unsupported length / missing 8-mer → `ArgumentException` naming the supported set; immutability and thread safety.
9b. **COULD Test (opt-in, `OncologyAnalyzer_IedbSmmDump_Tests`, `[Explicit]`, `SEQERON_IEDB_SMM_DIR`):** every matrix dumped by `iedb_smm_dump.py` loads and `PredictIc50Smm` equals the `seqpredictor.py` number for three peptides per matrix; the HLA-A\*02:01 9-mer SMM and SMMPMBEC IEDB web API values.
10. **SHOULD Test (prediction):** loader parses `CONST=`/`RESIDUE=VALUE`, comments, blanks, upper-cases residues, round-trips into a prediction; malformed/non-numeric tokens (and the bare `CONST VALUE` form) → `FormatException`; the default constant is the convention identity (BIMAS 1.0, SMM 0.0); null peptide / empty matrix / length mismatch → documented exceptions — Rationale: loader is the caller's entry point.
11. **MUST Test (IEDB loader):** `LoadIedbSmmMatrix` parses the IEDB layout (`NumCols`, 20 rows, offset / `Intercept` row) and reproduces the IEDB-code oracle IC50s on a synthetic matrix; strict `FormatException`s for each layout violation.
12. **SHOULD Test (boundaries):** the largest double below each cutoff is in the stronger class, the cutoff and the next double above it in the weaker class (strict `<`).

---

## References

1. Reynisson B, Alvarez B, Paul S, Peters B, Nielsen M (2020). NetMHCpan-4.1 and NetMHCIIpan-4.0: improved predictions of MHC antigen presentation by concurrent motif deconvolution and integration of MS MHC eluted ligand data. *Nucleic Acids Research* 48(W1):W449–W454. https://doi.org/10.1093/nar/gkaa379 (PMC: https://pmc.ncbi.nlm.nih.gov/articles/PMC7319546/)
2. Sette A, Vitiello A, Reherman B, et al. (1994). The relationship between class I binding affinity and immunogenicity of potential cytotoxic T cell epitopes. *Journal of Immunology* 153(12):5586–5592. https://pubmed.ncbi.nlm.nih.gov/7527444/
3. Roomp K, Antes I, Lengauer T (2010). Predicting MHC class I epitopes in large datasets. *BMC Bioinformatics* 11:90. https://doi.org/10.1186/1471-2105-11-90 (PMC: https://pmc.ncbi.nlm.nih.gov/articles/PMC2836306/)
4. IEDB. What thresholds (cut-offs) should I use for MHC class I and II binding predictions. Accessed 2026-06-14. https://help.iedb.org/hc/en-us/articles/114094152371-What-thresholds-cut-offs-should-I-use-for-MHC-class-I-and-II-binding-predictions
5. IEDB. T Cell Epitopes - MHC Class II Binding Prediction Tools Description. Accessed 2026-06-14. https://help.iedb.org/hc/en-us/articles/114094151731-T-Cell-Epitopes-MHC-Class-II-Binding-Prediction-Tools-Description
6. Parker KC, Bednarek MA, Coligan JE (1994). Scheme for ranking potential HLA-A2 binding peptides based on independent binding of individual peptide side-chains. *J. Immunol.* 152(1):163–175. https://pubmed.ncbi.nlm.nih.gov/8254189/
7. BIMAS — Information & background on the HLA peptide motif searches (NIH/CIT/CBEL; R. Taylor & K. Parker). http://www-bimas.cit.nih.gov/molbio/hla_bind/hla_motif_search_info.html (archived: https://web.archive.org/web/20041016022153/http://www-bimas.cit.nih.gov/molbio/hla_bind/hla_motif_search_info.html)
8. Peters B, Sette A (2005). Generating quantitative models describing the sequence specificity of biological processes with the stabilized matrix method. *BMC Bioinformatics* 6:132. https://doi.org/10.1186/1471-2105-6-132
9. IEDB `mhc_i` standalone package IEDB_MHC_I-3.1.7, `src/seqpredictor.py` (`SMMMatrix`) and the HLA-A-0201-9 SMM matrix; live IEDB API (`method=smm`). Accessed 2026-12-23. https://downloads.iedb.org/tools/mhci/LATEST/ . (The NN-target transform `log50k = 1 − log(IC50)/log(50000)` — dmnfarrell tutorial — is **not** the SMM scale.) Also: Peters & Sette 2005 PDF https://link.springer.com/content/pdf/10.1186/1471-2105-6-132.pdf ; EpitopePrediction R package https://rdrr.io/rforge/EpitopePrediction/src/R/peptide-mhc.R ; DTU NetMHCpan-4.1 / NetMHCIIpan-4.0 service pages.
10. O'Donnell TJ, Rubinsteyn A, Laserson U (2020). MHCflurry 2.0: Improved Pan-Allele Prediction of MHC Class I-Presented Peptides by Incorporating Antigen Processing. *Cell Systems* 11(1):42–48.e7. https://doi.org/10.1016/j.cels.2020.06.010
11. MHCflurry source code and trained models (Apache License 2.0), OpenVax. Source modules `amino_acid.py`, `encodable_sequences.py`, `allele_encoding.py`, `class1_neural_network.py`, `regression_target.py`, `ensemble_centrality.py`, `class1_affinity_predictor.py`; `models_class1_pan` release 20200610. https://github.com/openvax/mhcflurry ; licence https://github.com/openvax/mhcflurry/blob/master/LICENSE
13. epytope 4.0.1 (Schubert B, Walzer M, Brachvogel H-P, Szolek A, Mohr C, Kohlbacher O; BSD-3-Clause) — wheel https://files.pythonhosted.org/packages/6c/36/a053aeb4d1cd9ca8d7b6f8e984bff1e7c1018829d70ed2bf728c1f945e1b/epytope-4.0.1-py3-none-any.whl (sha256 `5c7a94222f2d1a189a1a0baf990f794b108e7937a8cba7064d23a3c0203b3c12`), `Data/pssms/bimas/mat/*.py`, `EpitopePrediction/PSSM.py`, `licenses/LICENSE.txt`; https://github.com/KohlbacherLab/epytope . Accessed 2026-12-23 (B26 audit round 1).
14. Shao G, Liu Q, Yang L (2020). Prediction and identification of novel HLA-A\*0201-restricted cytotoxic T lymphocyte epitopes from endocan. *Journal of Inflammation* 17:10. https://doi.org/10.1186/s12950-020-00240-w (Table 1, BIMAS scores; CC0). Accessed 2026-12-23.
15. Non-Profit Open Software License 3.0 — `mhc_i/LIAI_license.txt` of IEDB_MHC_I-3.1.7 and https://opensource.org/license/nposl-3-0 ; Peters & Sette 2005 article page https://link.springer.com/article/10.1186/1471-2105-6-132 (licence `https://creativecommons.org/licenses/by/2.0`). Accessed 2026-12-23.
12. MHCflurry sdists `mhcflurry-2.0.6`, `mhcflurry-2.1.5`, `mhcflurry-2.5.45` (PyPI, Apache-2.0) and the model archive `models_class1_pan.selected.20200610.tar.bz2` — https://pypi.org/project/mhcflurry/ ; https://github.com/openvax/mhcflurry/releases/download/pre-2.0/models_class1_pan.selected.20200610.tar.bz2 (sha256 `8ad0f8ca09945889a1772f482f01d0500b6a8e38142a1882d0280c6fbc1aac61`). Accessed 2026-12-23 (B26 review, MHC-NN-001).

---

## Change History

- **2026-06-14**: Initial documentation.
- **2026-06-25**: Added matrix-based prediction — BIMAS product rule (Parker 1994 / BIMAS docs) and SMM `IC50 = 50000^(1−score)` (Peters & Sette 2005 / IEDB log50k). Documented that no redistributable trained matrix was obtainable → matrix is caller-supplied (Framework).
- **2026-06-25**: Added the ported MHCflurry 2.0 Class I pan-allele binding-AFFINITY neural network (O'Donnell et al. 2020; Apache-2.0 source + weights) — BLOSUM62 `left_pad_centered_right_pad` peptide encoding, 37-residue allele pseudosequence (bundled), feed-forward forward pass (feedforward + with-skip-connections), `IC50 = 50000^(1−x)`, geometric-mean ensemble. Oracle = `mhcflurry` 2.1.5 / `models_class1_pan` 20200610; C# port verified to <0.03%. Full 80 MB ensemble weights not embedded (size); one member embedded for CI parity, full ensemble loaded via `LoadWeightPack`.
- **2026-12-23 (B26 review)**: **Corrected the SMM score scale**: `IC50 = 10^score` (IEDB `mhc_i` `SMMMatrix`; Peters & Sette 2005 fit log(IC50)), replacing the NN-target transform `50000^(1−score)` that had been applied to SMM (real HLA-A*02:01 matrix: 50.95 / 2931.64 / 48.65 nM reproduced to the IEDB API's precision; the old formula gave 1e-4…1e-12 nM). Added `LoadIedbSmmMatrix` (IEDB matrix file layout), a convention-aware default constant for `LoadScoringMatrix` (SMM 0.0 / BIMAS 1.0), removed the dead `constantSet`, documented that only `CONST=VALUE` (not a bare `CONST VALUE`) is accepted, re-opened IEDB tier text and the DTU service pages (class II length is IEDB's *typical* range). `SmmIc50Base` (= 50000) replaced by `SmmLogBase` (= 10).
- **2026-12-23 (B26 review, MHC-NN-001)**: Re-reviewed the MHCflurry port against the mhcflurry 2.0.6 / 2.1.5 / 2.5.45 sources, the real `models_class1_pan` 20200610 archive and an independent numpy oracle (49 cases × 10 networks, ensemble 2.3e-7 / per-network 1.4e-6 vs the real predictor). Findings: **F1** prediction entry points scored non-standard residues (`X`, `*`, `B`, space …) through the X fallback whereas `Class1AffinityPredictor.predict` rejects them → now `ArgumentException` (public `IsSupportedPeptide`; `EncodePeptide` stays lenient); **F2** the geometric-mean ensemble claim was "proven" with duplicated networks (any mean passes) → proven with two distinct networks; **F3** `LoadWeightPack` rejected valid packs from short-read streams, overflowed `inDim·outDim`, allocated from untrusted headers, accepted NaN/∞ and inconsistent layer chains → rewritten (exact reads, bounded chunked allocation, chain validation before data, finite weights, trailing bytes tolerated for the MHC-WEIGHTS-001 trailer); **F4** the private BLOSUM62 literal duplicated `ProteinAligner` (DUP_MAP A19-12) → 20×20 block delegated (400/400 identical), X row kept; **F5** `GetAllelePseudosequences()` exposed a mutable dictionary → read-only; **F6** pseudosequences were accepted with any width/letters until the forward pass → validated (37 residues of the 21-letter alphabet); **F7** doc corrections (test path / header, source versions, supported length 5–15 verified live). Allele-name normalisation is deliberately not duplicated here (MHC-WEIGHTS-001).
- **2026-12-23 (B26 audit round 1, MHC-NN-001, A1-10)**: MHCflurry percent rank (`prediction_percentile`) added to the weight-pack path: `LoadPercentRankTable` / `PredictPercentRank` / `TryPredictPercentRank` / `PredictIc50AndPercentRank`, delegating to the one transform implementation (`PercentRankTable`, MHC-WEIGHTS-001) with the bundled pseudosequence table as donor map. Verified against `percent_rank_transform.py` (2.0.6 / 2.1.5) and `histogram_percent_rank_transform.py` (2.5.45 / master), the real `percent_ranks.csv` and a live `Class1AffinityPredictor` (10 real cases, 2.08 M transform values, difference 0); the auditor's `cdf[-1]` reading corrected to `cdf[-2]` (items 17-24). Explicit real-data test extended; oracle `mhc_percent_rank_oracle.py`.
- **2026-12-23 (B26 audit round 1, WP1)**: **Bundled the BIMAS HLA class I tables** (8- and 9-mers, 41 tables, 33 alleles, 7,220 coefficients + 41 constants) from epytope 4.0.1 (BSD-3-Clause) as `Resources/bimas_hla_class1.tsv` (+ `BIMAS_NOTICE.txt`); new API `LoadBundledBimasMatrix(allele, length)` and `GetBundledBimasAlleles()` over the unchanged BIMAS scorer; the earlier claim "no redistributable, cross-verifiable BIMAS matrix is obtainable" was wrong and is withdrawn. Checked against four independently published BIMAS scores (Shao 2020 Table 1). BIMAS 10-mer tables remain BLOCKED (sources listed). IEDB SMM / SMMPMBEC: not embedded (NPOSL 3.0 copyleft, owner decision; exact licence reading recorded replacing the "incompatible with MIT" over-claim); added `iedb_smm_dump.py` (restricted unpickler, writes the layout `LoadIedbSmmMatrix` reads) and an opt-in `[Explicit]` test (268 SMM + 270 SMMPMBEC matrices reproduce `seqpredictor.py`; HLA-A\*02:01 9-mer SMM and SMMPMBEC reproduce the IEDB web API). "MHCflurry presentation / antigen-processing models" are not implemented yet (open Apache-2.0 weights; no licence barrier).
- **2026-06-26**: Widened the class I peptide-length window 8–11 → **8–14** (`MhcClassIMaxPeptideLength` 11 → 14), the full NetMHCpan-4.1 class I window (re-fetched the service page + MHCflurry `encodable_sequences.py`/`class1_neural_network.py` source this session). This propagates to `IsValidPeptideLength` and the `GenerateNeoantigenPeptides` default. Verified lengths 12/13/14 reproduce the live `mhcflurry` 2.1.5 single-net oracle (25274.910033 / 32389.125801 / 32972.178346 nM) within RelTol 1e-3; 8–11 results are byte-identical. The "8–11 default" clause of the ONCO-MHC-001 limitation is resolved.
