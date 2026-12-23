# Evidence Artifact: ONCO-HLA-001

**Test Unit ID:** ONCO-HLA-001
**Algorithm:** HLA allele nomenclature parsing/validation + allele-specific HLA LOH (LOHHLA) classification
**Date Collected:** 2026-06-15

---

## Online Sources

### WHO HLA Nomenclature — "Naming Alleles" (IPD-IMGT/HLA, hla.alleles.org)

**URL:** https://hla.alleles.org/pages/nomenclature/naming_alleles/
**Accessed:** 2026-06-15
**Authority rank:** 2 (official nomenclature standard of the WHO Nomenclature Committee for Factors of the HLA System)
**How retrieved:** WebSearch query `hla.alleles.org nomenclature naming HLA allele four fields colon separated allele group specific protein` → WebFetch of the returned canonical page URL above.

**Key Extracted Points:**

1. **Name structure:** An allele name has the form `HLA-[Gene]*[Field1]:[Field2][:Field3][:Field4]`. The gene name is separated from the numeric fields by an asterisk `*`; the numeric fields are separated by colons.
2. **Field 1 (type / allele group):** "The digits before the first colon describe the type, which often corresponds to the serological antigen carried by an allotype."
3. **Field 2 (specific HLA protein / subtype):** "The next set of digits are used to list the subtypes, numbers being assigned in the order in which DNA sequences have been determined." Field 2 denotes the specific HLA protein.
4. **Field 3 (synonymous coding substitutions):** "Alleles that differ only by synonymous nucleotide substitutions … within the coding sequence are distinguished by the use of the third set of digits."
5. **Field 4 (non-coding differences):** "Alleles that only differ by sequence polymorphisms in the introns, or in the 5′ or 3′ untranslated regions … are distinguished by the use of the fourth set of digits."
6. **Minimum designation:** "All alleles receive at least a four digit name, which corresponds to the first two sets of digits, longer names are only assigned when necessary." → a valid allele name has **at least two fields** (Field1:Field2).
7. **Expression suffixes:** an optional trailing letter encodes expression status — `N` Null (not expressed), `L` Low cell-surface expression, `S` Secreted (soluble) only, `C` Cytoplasm only, `A` Aberrant expression, `Q` Questionable expression.

### Marsh et al. (2010) — "Nomenclature for factors of the HLA system, 2010", Tissue Antigens

**URL:** https://onlinelibrary.wiley.com/doi/abs/10.1111/j.1399-0039.2010.01466.x
**Accessed:** 2026-06-15
**Authority rank:** 1 (peer-reviewed publication of the WHO Nomenclature Committee, the originating reference for the colon-delimited HLA naming convention)
**How retrieved:** WebSearch query `Marsh 2010 Nomenclature factors HLA system 2010 Tissue Antigens allele field naming HLA-A*02:01` → the Wiley record was returned and identifies the article (Tissue Antigens, 2010, 75(4):291–455).

**Key Extracted Points:**

1. **Colon-delimited fields:** Each HLA allele name has a unique number corresponding to up to four sets of digits separated by colons; the length of the designation depends on the allele sequence relative to its nearest relative.
2. **Minimum two fields:** all alleles receive at least a four-digit name corresponding to the first two sets of digits (consistent with the hla.alleles.org statement above).

### McGranahan et al. (2017) — "Allele-Specific HLA Loss and Immune Escape in Lung Cancer Evolution", Cell (LOHHLA)

**URL:** https://pmc.ncbi.nlm.nih.gov/articles/PMC5720478/
**Accessed:** 2026-06-15
**Authority rank:** 1 (peer-reviewed primary paper, *Cell* 171(6):1259–1271; introduces the LOHHLA method)
**How retrieved:** WebSearch query `McGranahan 2017 Cell LOHHLA allele-specific HLA loss of heterozygosity copy number allelic imbalance` → WebFetch of the PMC full-text URL above (after following the ncbi.nlm.nih.gov → pmc.ncbi.nlm.nih.gov 301 redirect).

**Key Extracted Points:**

1. **Per-allele copy number:** LOHHLA infers, for each HLA gene, the allele-specific copy number of both homologous alleles from tumor coverage relative to germline (logR) and B-allele frequencies (BAF) at polymorphic sites that distinguish the two alleles.
2. **Loss threshold (verbatim):** "A copy number < 0.5, is classified as subject to loss, and thereby indicative of LOH." → an HLA allele whose estimated copy number is **< 0.5** is the *lost* allele.
3. **Allelic imbalance guard (verbatim):** "To avoid over-calling LOH, we also calculate a p value relating to allelic imbalance for each HLA gene. Allelic imbalance is determined if **p < 0.01** using the paired Student's t-Test." → HLA LOH is called only when there is significant allelic imbalance (paired t-test **p < 0.01**) AND one allele has copy number < 0.5.

### LOHHLA reference implementation (mskcc/lohhla, `LOHHLAscript.R`)

**URL:** https://raw.githubusercontent.com/mskcc/lohhla/master/LOHHLAscript.R
**Accessed:** 2026-06-15
**Authority rank:** 3 (reference implementation accompanying the McGranahan 2017 paper)
**How retrieved:** WebFetch of the raw GitHub source file URL above.

**Key Extracted Points:**

1. **Paired t-test for imbalance (verbatim):** `PairedTtest <- t.test(tmpOut[,2],tmpOut[,4],paired=TRUE)` and `PVal <- PairedTtest$p.value` — confirms allelic imbalance is assessed by a paired Student's t-test and the p-value drives the call.
2. **Per-allele copy-number variables:** `HLA_type1copyNum_withoutBAF`, `HLA_type1copyNum_withBAF`, `HLA_type2copyNum_withoutBAF`, `HLA_type2copyNum_withBAF` — confirms LOHHLA reports an estimated copy number for each of the two homologous HLA alleles, which is the input our classifier consumes.

### Review 2026-12-23 (campaign 2026-09, batch B25)

**Opened:** hla.alleles.org "Naming Alleles", "Assigning Suffixes", "P Groups", "G Groups", "Nomenclature update April 2010"; IPD-IMGT/HLA 3.66.0 `Allelelist.txt`, `wmda/hla_nom_p.txt`, `wmda/hla_nom_g.txt` (raw.githubusercontent.com/ANHIG/IMGTHLA/Latest); McGranahan 2017 STAR Methods (PMC5720478, read through WebFetch extracts); mskcc/lohhla `LOHHLAscript.R`, README, `example-file/correct-example-out`; slagtermaarten/LOHHLA `functions.R` (same formulas). Marsh 2010 (PMC2848993): WebSearch snippet only.

1. **Padding:** "a single leading zero must be added to all fields containing the values 1–9, but beyond that no leading zeros are allowed" (Marsh 2010, snippet). Site: "It will be mandatory to include the leading zeros currently included in the alleles … but no further leading zeros will be added". Release 3.66.0: 47 424 names; no one-digit field; no extra leading zero except the three-digit first field of MICA, MICB, HFE (1153 names, 312 of them with one field); no zero-valued field.
2. **Group codes:** `P` "follows the 2 field allele designation"; `G` "follows the first 3 fields". Files: 1580 P codes, all two fields; 793 G codes, all three fields.
3. **Parser check:** all 47 424 allele names (prefix `HLA-` added except for MICA, MICB, TAP1, TAP2, HFE) and all 2373 group codes parse and round-trip. The release files themselves never write the prefix (0 of 47 424 names, 0 of 2373 codes), so names of their 41 `HLA-` genes are accepted without it and normalised (audit A17): all 47 424 names and 2373 codes read verbatim give the same result as with the prefix.
4. **LOHHLA step 5 (paper):** "For each bin, the median Allele 1 and Allele 2 copy number is then determined. To estimate copy number of Allele 1, the median value across bins is calculated." The code takes the first mismatch site of a bin (`combinedTable[!duplicated(combinedTable$binNum),]`).
5. **Negative copy numbers are regular LOHHLA output:** (ρ − 1)/ρ for BAF = 0. The site table of LOHHLA's published example contains e.g. −0.0216, −0.1608, −0.1648.
6. **LOHHLA's published example** (A\*01:01:01:01 / A\*24:02:01:01, 92 mismatch sites) recomputed with `EstimateHlaAlleleLoss` from the site coverages of `example.10.DNA.IntegerCPN_CI.xls`, minimum normal depth 10. The table solves to ρ = 0.8, ψ = 1.8 (the repository's `solutions.txt` now lists ploidy 2, which does not reproduce it).

| Quantity | LOHHLA output | Seqeron |
|---|---|---|
| median logR at sites | 0.66861580007795 / −2.05370075960292 | 0.6686158000779501 / −2.053700759602921 |
| CN with BAF, allele 1 (CI) | 1.56859637600393 (1.48272401875186–1.62258450838091) | 1.5685963760039257 (1.4827240187518642–1.6225845083809096) |
| CN with BAF, allele 2 (CI) | 0.0382551457054185 (0.0216406755762378–0.0911590895551092) | 0.038255145705418485 (0.02164067557623784–0.09115908955510929) |
| CN without BAF | 1.57797951711704 / 0.0271278146516966 | 1.5779795171170377 / 0.027127814651696606 |
| PVal / UnPairedPval | 8.87177401213185e-48 / 9.1784758279317e-54 | 8.871774012131809e-48 / 9.178475827931365e-54 |

The binned columns need the coverage of the non-mismatch positions, which the example table does not contain; its binned site values follow from its bin logR and BAF by the same formula to 6e-15. The complete procedure (bins, unique reads, gaps, no normal, other bin size) is compared with the original code on synthetic loci: `tools/review/oracles/B25/hla_lohhla_oracle.R`.

7. **Mismatch positions:** Biostrings 2.70.2 `pairwiseAlignment` + LOHHLA's `getMisMatchPositionsPairwiseAlignment`. For an alignment that starts at base 6 / 3 LOHHLA returns 7 / 7 for the difference at bases 12 / 9 (offset of the local alignment ignored).
8. **Unique reads:** bedtools 2.31.1 `intersect -loj` + first row per read name: 2, 2, 1 reads at positions 10, 20, 30 of the test.
9. **Licence:** LOHHLA is non-commercial, not redistributable, and names patent application PCT/GB2018/052004 (README). No LOHHLA code or data is stored in this repository.

---

## Documented Corner Cases and Failure Modes

### From hla.alleles.org / Marsh 2010

1. **Two-field minimum:** a designation with only a first field (e.g. `HLA-A*02`) is not a complete allele name; a valid allele has at least two fields.
2. **Trailing expression suffix:** a single letter (N/L/S/C/A/Q) may follow the last numeric field and must be accepted; any other trailing letter is invalid.
3. **Variable field count:** 2, 3, or 4 fields are all valid; more than 4 is not.

### From McGranahan 2017 (LOHHLA)

1. **No-LOH despite low copy:** if allelic imbalance is not significant (paired t-test p ≥ 0.01), LOH is *not* called even if a raw allele copy number dips below 0.5 — this is the explicit "avoid over-calling LOH" guard.
2. **Both alleles retained:** when both homologous alleles have copy number ≥ 0.5, the locus is heterozygous-retained (no LOH).
3. **Homozygous locus:** the method estimates copy number per *distinct* allele; a locus with two identical alleles cannot be assessed for allele-specific loss (no polymorphic sites distinguish the homologs).

---

## Test Datasets

### Dataset: HLA nomenclature examples (WHO / hla.alleles.org)

**Source:** hla.alleles.org "Naming Alleles"; Marsh et al. (2010), Tissue Antigens 75(4):291–455.

| Input | Valid? | Gene | Field1 | Field2 | Field3 | Field4 | Suffix |
|-------|--------|------|--------|--------|--------|--------|--------|
| `HLA-A*02:01` | yes | A | 02 | 01 | — | — | — |
| `HLA-B*07:02:01` | yes | B | 07 | 02 | 01 | — | — |
| `HLA-C*07:02:01:03` | yes | C | 07 | 02 | 01 | 03 | — |
| `HLA-A*24:02:01:02L` | yes | A | 24 | 02 | 01 | 02 | L |
| `HLA-A*02` | no (only one field; min is two) | — | — | — | — | — | — |
| `A*02:01` (as in `Allelelist.txt`) | yes, `HLA-A*02:01` | A | 02 | 01 | — | — | — |
| `HLA-A*02:01:01:01:01` | no (five fields; max is four) | — | — | — | — | — | — |
| `HLA-A*02:01X` | no (X is not a valid expression suffix) | — | — | — | — | — | — |

### Dataset: HLA allele-specific LOH (LOHHLA thresholds, McGranahan 2017)

**Source:** McGranahan et al. (2017), Cell 171(6):1259–1271 (PMC5720478): allele copy number < 0.5 → loss; allelic-imbalance paired t-test p < 0.01.

| Case | Allele1 CN | Allele2 CN | Imbalance p | HLA LOH? | Lost allele |
|------|-----------|-----------|-------------|----------|-------------|
| Clear loss of allele 2 | 1.8 | 0.30 | 0.001 | yes | allele 2 |
| Clear loss of allele 1 | 0.10 | 1.50 | 0.0005 | yes | allele 1 |
| Both retained | 1.10 | 0.90 | 0.30 | no | — |
| Low CN but no significant imbalance | 1.60 | 0.40 | 0.05 | no (p ≥ 0.01 guard) | — |
| Boundary CN exactly 0.5 | 1.50 | 0.50 | 0.001 | no (0.5 is not < 0.5) | — |
| Boundary p exactly 0.01 | 1.70 | 0.40 | 0.01 | no (0.01 is not < 0.01) | — |

---

## Assumptions

1. **ASSUMPTION: lost-allele tie-break** — McGranahan 2017 defines a *lost* allele by copy number < 0.5 but does not specify behaviour if both alleles were < 0.5 (biologically a homozygous deletion, not allele-specific LOH). We classify LOH only when exactly one allele is < 0.5; if both are < 0.5 we report `HlaLostAllele.Both` (not allele-specific LOH). This holds at any p value: the p < 0.01 test exists "to avoid over-calling LOH", no LOH is called here, and two alleles lost alike give no imbalance (requiring significance would label such a locus as retained). `AllelicImbalanceSignificant` still reports the test. Only the label is affected; the two source-exact thresholds (0.5, 0.01) are unchanged.

---

## Recommendations for Test Coverage

1. **MUST Test:** Parse each valid nomenclature example into the correct gene + field tuple + suffix. — Evidence: hla.alleles.org "Naming Alleles"; Marsh 2010.
2. **MUST Test:** Reject malformed names (no `HLA-` prefix and not a gene of the database, single field, five fields, invalid suffix letter, non-numeric field). — Evidence: hla.alleles.org two-field minimum / four-field maximum / suffix set.
3. **MUST Test:** Call HLA LOH iff one allele CN < 0.5 AND imbalance p < 0.01; verify the lost allele and the two boundary cases (CN = 0.5, p = 0.01). — Evidence: McGranahan 2017 verbatim thresholds.
4. **SHOULD Test:** Both-retained and no-significant-imbalance cases return no LOH. — Rationale: the explicit over-calling guard.
5. **COULD Test:** Both alleles < 0.5 → `Both` label, also at p ≥ 0.01. — Rationale: documented assumption boundary.

---

## References

1. WHO Nomenclature Committee for Factors of the HLA System. Naming Alleles. IPD-IMGT/HLA. https://hla.alleles.org/pages/nomenclature/naming_alleles/ (accessed 2026-06-15).
2. Marsh SGE, Albert ED, Bodmer WF, et al. (2010). Nomenclature for factors of the HLA system, 2010. Tissue Antigens 75(4):291–455. https://onlinelibrary.wiley.com/doi/abs/10.1111/j.1399-0039.2010.01466.x
3. McGranahan N, Rosenthal R, Hiley CT, et al. (2017). Allele-Specific HLA Loss and Immune Escape in Lung Cancer Evolution. Cell 171(6):1259–1271. https://pmc.ncbi.nlm.nih.gov/articles/PMC5720478/ (DOI: 10.1016/j.cell.2017.10.001)
4. mskcc/lohhla. LOHHLAscript.R (reference implementation). https://raw.githubusercontent.com/mskcc/lohhla/master/LOHHLAscript.R (accessed 2026-06-15).

---

## Change History

- **2026-06-15**: Initial documentation.
- **2026-12-23**: Review B25: padding rule, group codes, MICA/MICB/TAP/HFE names, coverage-based LOHHLA estimate, negative raw copy numbers.
