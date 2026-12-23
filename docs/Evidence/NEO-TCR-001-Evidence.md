# Evidence Artifact: NEO-TCR-001

**Test Unit ID:** NEO-TCR-001
**Algorithm:** TCR-recognition features of a peptide-MHC class I complex: Calis et al. (2013) position-weighted immunogenicity score (TCR-facing residues, anchor masking), per-length TCR-contact position table, mutant-vs-wild-type TCR-facing substitution (gap-analysis item 51)
**Date Collected:** 2026-12-23

Research-grade, alpha, not for clinical or diagnostic use.

---

## Decision: which published algorithm

Candidates examined: Calis 2013 (IEDB class I immunogenicity), Chowell 2015 (hydrophobicity of TCR-contact residues), Schmidt 2021 PRIME, Li 2021 DeepImmuno, pVACtools.

- **Calis 2013 is the core.** It is a closed-form model (20 amino-acid log-enrichment scores x 9 position weights, anchor positions masked), published in an open-access paper (CC BY), and the ORIGINAL tool (IEDB Immunogenicity 3.0, 160 lines of python) is downloadable and runnable. Parameters are redistributable (CC BY, attribution).
- Chowell 2015: only the abstract/Significance statement (Crossref) could be opened; the full text (PMC and PNAS) was blocked, so no parameters or contact-position definition were obtained. Not implemented (BLOCKED, see below).
- PRIME (Schmidt 2021): source/licence page found by WebSearch only; the repository requires MixMHCpred and is "free for academic groups for non-commercial use" (licence statement quoted by the search result of the GitHub README); not redistributable and not opened. Not implemented. Reachable only through NEO-EXTERNAL-001 as a caller-supplied external score.
- DeepImmuno (Li 2021): README and MIT LICENSE opened; it is a CNN with trained weights (supports only 9- and 10-mers); weights/training CSV are large; reproducing the network is out of scope. Not implemented here (ONCO-IMMUNOGEN-001 owns the DeepImmuno decision).
- pVACtools 7.1.1 wheel (BSD-3-Clause-Clear) opened: it contains no Calis table; it wraps DeepImmuno / BigMHC / NetMHCpan as external predictors (`pvactools/lib/prediction_class.py`). It is not a source of parameters.

## Online Sources

### Calis et al. (2013), PLoS Comput Biol 9(10):e1003266 — "Properties of MHC Class I Presented Peptides That Enhance Immunogenicity"

**URL:** https://journals.plos.org/ploscompbiol/article?id=10.1371/journal.pcbi.1003266 (DOI 10.1371/journal.pcbi.1003266)
**Retrieved by:** `curl -A Seqeron-review/1.0` of the article HTML (200, 301 KB); Table 2 image `.../article/figure/image?size=large&id=10.1371/journal.pcbi.1003266.t002` and Supplemental Table S1 `.../article/file?type=supplementary&id=10.1371/journal.pcbi.1003266.s005` (TIFF) downloaded and read visually.
**Accessed:** 2026-12-23
**Authority rank:** 1 (primary peer-reviewed paper). Licence: "Creative Commons Attribution License ... unrestricted use, distribution, and reproduction" (c) 2013 Calis et al.

**Key Extracted Points:**

1. **Abstract:** "in line with previous observations, we showed that positions P4-6 of a presented peptide are more important for immunogenicity. Second, some amino acids, especially those with large and aromatic side chains, are associated with immunogenicity."
2. **Model (Results):** "per non-anchor residue of the presented peptide the log enrichment score was found and weighted according to the importance of that position (measured as the Kullback-Leibler divergence; see Table 2). The weighted log enrichment scores of all (non-anchor) residues were summed, the resulting score was termed the immunogenicity score. The larger the immunogenicity score, the more the pMHC is like the immunogenic peptides ... The log enrichment scores of amino acids at anchor residues are masked, i.e. not used to derive the immunogenicity score."
3. **Formula (1), Supplemental Table S1:** S(H,L) = sum_{p=1..9} E_{A(L,p)} x I_p x M(H,p); M(H,p) = 0 for masked (anchor) positions of HLA H, else 1.
4. **Table 2 / Supplemental Table S1 position importance I_p (KL divergence):** P1 NA, P2 NA (anchor), P3 0.10, P4 0.31 (**), P5 0.30 (**), P6 0.29 (**), P7 0.26 (*), P8 0.18, P9 NA (anchor). (** p<0.01, * p<0.05; the Results text says position 7 "p = 0.06": the table and the text disagree, recorded as a corner case.) Footnote: "Position 1 is not an anchor in every HLA molecule, nonetheless it is an anchor in most pMHCs wherefore the divergence cannot be estimated at this position."
5. **Log enrichment scores E (Supplemental Table S1, left table):** A 0.127, C -0.175, D 0.072, E 0.325, F 0.380, G 0.110, H 0.105, I 0.432, K -0.700, L -0.036, M -0.570, N -0.021, P -0.036, Q -0.376, R 0.168, S -0.537, T 0.126, V 0.134, W 0.719, Y -0.012. (Definition: E = natural log of the ratio of the amino-acid frequency in immunogenic vs non-immunogenic non-anchor positions; example in the text: enrichment ... "natural logarithm of this enrichment is 0.54".)
6. **Worked example (Supplemental Table S1):** HLA-A*0201 SLFNTVATL, masked positions 1, 2, 9: P3 F 0.10x0.380=0.038; P4 N 0.31x-0.021=-0.007; P5 T 0.30x0.126=0.038; P6 V 0.29x0.134=0.039; P7 A 0.26x0.127=0.033; P8 T 0.18x0.126=0.023; **final S = 0.164**.
7. **Anchors (Results):** "excluding positions P1, P2 and P9 for most HLA molecules, but e.g. P2, P5 and P9 for HLA-B*0801." H-2 molecules "present short 8mer peptides and use more and different auxiliary anchor positions".
8. **Training data (Methods):** "Only 8-10mer peptides were selected"; the analysed sets are 9mers ("As only peptides of the same length were studied here, 9mers were selected"); 600 immunogenic and 181 non-immunogenic non-redundant 9mer pMHCs from mice; MHC binding predicted <500 nM (NetMHC-3.2).
9. **Validation:** 3-fold cross-validation, "on average 66% of the immunogenic pMHCs got a positive score, compared to 44% of the" non-immunogenic; average AUC 0.65 (25 cross-validations); Dengue set (Weiskopf): 38% of peptides excluded by a negative score would still identify 86% of epitopes. => weak classifier, a ranking feature, not a decision rule.
10. **Self vs non-self:** "The fraction of positive scores was higher for viral ligands than for human ligands in 27 of the 28 HLA molecules" (relevant to the interpretation of mutant vs wild-type difference, not a rule).
11. **Processing caveat:** TAP prefers P1-P3 and P9, proteasome P9 (and P8): "the measured importance of these positions was smallest (Table 2)".

### IEDB Class I Immunogenicity tool 3.0 — the ORIGINAL implementation (reference tool)

**URL:** https://downloads.iedb.org/tools/immunogenicity/3.0/IEDB_Immunogenicity-3.0.tar.gz (MD5 e5dfaba68427344449d6d0e43310f0f7, equals the published MD5SUM); also 1.0 (md5 88359f3a...) and 1.1 (md5 876b6305...) downloaded; tool page https://tools.iedb.org/immunogenicity/ (opened, 200).
**Retrieved by:** `curl` (200) of the three tarballs, unpacked into separate empty directories; `predict_immunogenicity.py` of 3.0 read completely and diffed against 1.1 (only py2->py3 syntax and an unused `main2`).
**Accessed:** 2026-12-23
**Authority rank:** 3 (reference implementation by the model's own group; its constants equal the paper's Supplemental Table S1 exactly).

**Key Extracted Points (verbatim constants/logic):**

1. `immunoscale = {"A":0.127, "C":-0.175, "D":0.072, "E":0.325, "F":0.380, "G":0.110, "H":0.105, "I":0.432, "K":-0.700, "L":-0.036, "M":-0.570, "N":-0.021, "P":-0.036, "Q":-0.376, "R":0.168, "S":-0.537, "T":0.126, "V":0.134, "W":0.719, "Y":-0.012}` — identical to paper point 5.
2. `immunoweight = [0.00, 0.00, 0.10, 0.31, 0.30, 0.29, 0.26, 0.18, 0.00]` — identical to paper point 4 (NA -> 0.00).
3. **Length rule (not in the paper):** `if peplen > 9: pepweight = immunoweight[:5] + ((peplen - 9) * [0.30]) + immunoweight[5:] else: pepweight = immunoweight`. So for L > 9 the weights are P1..P5 = [0, 0, .10, .31, .30], then (L-9) extra positions of 0.30, then the last four = [.29, .26, .18, 0.00] aligned to the C-terminus (P(L-3)..PL). For L < 9 the 9-vector is NOT re-aligned: P1..PL take the first L weights (N-terminus aligned).
4. **Default mask:** positions 1, 2 and the C-terminus (`mask_num = [0, 1, peplen-1]`, printed `[1, 2, 'cterm']`).
5. **Custom mask** (`--custom_mask=a,b,c`, 1-based, absolute positions, replaces the default mask completely); max index must be <= every peptide length else exit 1 "custom length '9' cannot be greater then the peptide length."
6. **Allele masks (45):** H-2-Db 2,5,9; H-2-Dd 2,3,5; H-2-Kb 2,3,9; H-2-Kd 2,5,9; H-2-Kk 2,8,9; H-2-Ld 2,5,9; HLA-A0101 2,3,9; A0201/0202/0203/0206/0211/0301/1101/2601/3101/3201/3301/6801/6802/6901 1,2,9; A2301/2402/2902/3002 2,7,9; A3001 1,3,9; HLA-B0702/1501/1502/1801/3501/3901/4001/4002/4501/4601/5101/5301/5401/5701/5801 1,2,9; B0801 2,5,9; B2705/4402/4403 2,3,9 (full dict in `tools/review/oracles/B31/neo_tcr_oracle.py`). An allele mask uses absolute position 9, so for a 10-mer "9" masks P9, not the C-terminus (tool convention). Unknown allele: exit 1 "Allele X is not available."; the allele mask overrides `--custom_mask`.
7. **Input:** characters outside ACDEFGHIKLMNPQRSTVWY (case-insensitive) abort with exit 1 "contains an invalid character"; lower case accepted and upper-cased; no length limit in the code; score rounded to 5 decimals; output sorted by score descending.
8. Score is `sum(pepweight[pos] * immunoscale[aa])` over non-masked positions.

### Chowell et al. (2015), PNAS 112:E1754 — "TCR contact residue hydrophobicity is a hallmark of immunogenic CD8+ T cell epitopes"

**URL:** https://doi.org/10.1073/pnas.1500973112 ; metadata/abstract via https://api.crossref.org/works/10.1073/pnas.1500973112 (200)
**Retrieved by:** Crossref API (abstract only) + WebSearch result summary. Full text: https://pmc.ncbi.nlm.nih.gov/articles/PMC4394253/ returned a reCAPTCHA page, https://www.pnas.org/doi/10.1073/pnas.1500973112 returned 403 (UNREACHABLE).
**Accessed:** 2026-12-23
**Authority rank:** 1 (primary), abstract only.

**Key Extracted Points (Significance statement, verbatim):** "the relative hydrophobicity of T-cell receptor contact residues is markedly enriched in immunogenic major histocompatibility complex class I epitopes in both human and murine MHCs, and in both self and pathogen-derived immunogenic epitopes." No contact-position set, scale values or network weights were obtained => not usable as a formula source.

### Li et al. (2021), DeepImmuno, Brief Bioinform — repository

**URL:** https://github.com/frankligy/DeepImmuno (raw README.md and LICENSE opened, 200)
**Accessed:** 2026-12-23. **Rank:** 3 (reference implementation, README level).
Points: MIT licence (c) 2020 Guangyuan Li; "Deepimmuno-CNN only supports peptides in the length of 9 and 10"; trained on the IEDB-derived `remove0123_sample100.csv`. Weights and training table were not downloaded (size; deep model out of scope here).

### pVACtools 7.1.1 (PyPI wheel)

**URL:** https://pypi.org/project/pvactools/7.1.1/ (`pip download pvactools==7.1.1 --no-deps`, opened and grepped). Licence BSD-3-Clause-Clear. Rank 3. Contains wrappers for external predictors (`DeepImmuno(MHCI)` in `pvactools/lib/prediction_class.py`); no Calis tables, no TCR-contact rules of its own.

### Unreachable / not opened (never cited as basis)

| Source | Tried | Result |
|---|---|---|
| Chowell 2015 full text | PMC4394253 (curl, WebFetch), pnas.org | reCAPTCHA / 403 |
| Schmidt 2021 PRIME paper (Cell Rep Med, DOI 10.1016/j.xcrm.2021.100194) | cell.com via WebFetch, sciencedirect (403), PMC7897774 (reCAPTCHA), bioRxiv (429) | unreachable; licence only via WebSearch summary: non-commercial academic use, needs MixMHCpred |
| PRIME source code | raw.githubusercontent.com GfellerLab/PRIME README/LICENSE main+master (404), github.com (403), gh.r-mj.com mirror only listed by search | unreachable; not redistributable anyway |
| DeepImmuno weights/CSV | not downloaded | deliberate (size, owner is ONCO-IMMUNOGEN-001) |

---

## Documented Corner Cases and Failure Modes

### From Calis 2013 / the IEDB tool

1. **Model trained on 9-mers only** (point 8); 8- and 10-mer handling is a tool convention (tool point 3), not a published result; no support for L < 8 or L > 10 in the paper (the paper selected 8-10mers).
2. **Anchor masking is allele dependent:** default P1,P2,C-term is only a proxy; allele masks given by the tool for 45 molecules (6 are mouse H-2).
3. **Table/text disagreement** for P7 significance (table * p<0.05, text p=0.06): the weight 0.26 itself is unaffected.
4. **Weak discrimination** (AUC 0.65 cross-validation; 66% vs 44% positives): never a standalone classifier.
5. **Invalid residues, mask longer than peptide, unknown allele:** the tool exits with code 1 (oracle rows `kind=error`).
6. **Allele mask with L > 9** masks the absolute position 9, not the C-terminus (tool convention; the C-terminus of a 10-mer keeps weight 0.00 anyway, position 9 keeps weight 0.18 but is masked).
7. **8-mer:** the weight 0.18 (P8) is unused under the default mask because P8 is the C-terminus; with a custom mask lacking P8 it is used.
8. Score is a sum of 6 (L=9) or more weighted terms and may be negative; sign is meaningful (positive = more like immunogenic peptides), the magnitude is not a probability.

---

## Per-length TCR-contact position table (derived from tool point 3 + paper point 4)

"Importance" = I_p used by the model (0 = not scored). Default mask additionally removes P1, P2 and PL.

| L | P1 | P2 | P3 | P4 | P5 | P6 | P7 | P8 | P9 | P10 | P11 | P12 |
|---|---|---|---|---|---|---|---|---|---|---|---|---|
| 8 | 0 | 0 | .10 | .31 | .30 | .29 | .26 | .18 (C-term, masked) | | | | |
| 9 | 0 | 0 | .10 | .31 | .30 | .29 | .26 | .18 | 0 (C-term) | | | |
| 10 | 0 | 0 | .10 | .31 | .30 | .30 | .29 | .26 | .18 | 0 (C-term) | | |
| 11 | 0 | 0 | .10 | .31 | .30 | .30 | .30 | .29 | .26 | .18 | 0 (C-term) | |
| 12 | 0 | 0 | .10 | .31 | .30 | .30 | .30 | .30 | .29 | .26 | .18 | 0 (C-term) |

General rule for L >= 9: P3 = .10, P4 = .31, P5..P(L-4) = .30, P(L-3) = .29, P(L-2) = .26, P(L-1) = .18, P1 = P2 = PL = 0. The paper names only **P4-P6 (L = 9)** as the position set with the strongest TCR-recognition signal; for other lengths the paper makes no claim, so the library reports "importance" per position and does not label a "core" outside L = 9 (ASSUMPTION-free).

---

## Test Datasets

### Dataset: IEDB immunogenicity 3.0 oracle corpus

**Source:** output of the unmodified original tool (see above) driven by `tools/review/oracles/B31/neo_tcr_oracle.py`.
**File:** `tests/Seqeron/Seqeron.Genomics.Tests/TestData/IedbImmunogenicity/calis_class_i_v3_0.jsonl.gz` (11.9 KB gz, 764 rows: 207 default, 192 custom-mask, 361 allele, 4 error; the lead must add `<EmbeddedResource Include="TestData\IedbImmunogenicity\*.jsonl.gz" />` to the test csproj; loaded through `Helpers/OracleData.ReadRows("calis_class_i_v3_0.jsonl")`).
**Licence:** numbers produced by the tool from the CC BY 2013 paper parameters and synthetic random peptides (seeded `random.Random(31)`) plus the published SLFNTVATL and the tool's `example/test.txt`; no third-party data committed, tool source not committed.
**Row schema:** `kind` = `score` | `error`; score rows: `mode` (default / custom_mask / allele), `allele`, `custom_mask`, `peptide`, `length`, `score` (5 decimals, as printed by the tool), `masked_variables` (the tool's printed string); error rows: `case`, `peptide`, `args`, `returncode`, `stdout`.
**Content:** default masking 8..15-mers x 25 random peptides + 6 published; custom masks {2,3,9; 1,2,9; 3; 1..9; 2,5,9; 4,5,6} x lengths {9,10,12,14} x 8 peptides; all 45 allele masks x lengths {9,11} x 4 peptides (+1 published A0201 row); lower-case row; 4 error rows.
**Cross-check inside the script:** every tool value equals an independent evaluation of formula (1) with the paper tables (tolerance 6e-6 = rounding of 5 decimals) — passed on all 760 score rows (the length rule in that evaluation is taken from the tool source).

### Dataset: hand computations (reproducible without any tool)

| Case | Computation | Result |
|---|---|---|
| SLFNTVATL, mask 1,2,9 (paper S1) | 0.10x0.380 + 0.31x(-0.021) + 0.30x0.126 + 0.29x0.134 + 0.26x0.127 + 0.18x0.126 = 0.0380 - 0.00651 + 0.0378 + 0.03886 + 0.03302 + 0.02268 | 0.16385 (paper prints 0.164; tool 0.16385) |
| 10-mer ERWSNFDYLG default (weights 0,0,.10,.31,.30,.30,.29,.26,.18,0; P10 masked) | W .0719; S -.16647; N -.0063; F .114; D .02088; Y -.00312; L -.00648 | 0.02441 (tool 0.02441) |
| 8-mer ASEPFCFE default (weights 0,0,.10,.31,.30,.29,.26,[.18 masked]) | E .0325; P -.01116; F .114; C -.05075; F .0988 | 0.18339 (tool 0.18339) |
| all-W 9-mer WWWWWWWWW default | 0.719 x (0.10+0.31+0.30+0.29+0.26+0.18) = 0.719 x 1.44 | 1.03536 |
| all-K 9-mer | -0.700 x 1.44 | -1.008 |

---

## Assumptions

1. **ASSUMPTION: Length range.** The library accepts 8 <= L <= 14 (the class I presented-peptide window of `OncologyAnalyzer.IsValidPeptideLength`; the paper trained on 8-10mers and the IEDB tool accepts any L). The extension of the weight vector to 11-14 is the tool's convention. Lengths 11-14 are therefore tool-sourced, not paper-sourced; the XML doc says so. Outside 8-14 the methods throw (conservative guard, not from a source).
2. **ASSUMPTION: Derived mutant-vs-wild-type features** (`DeltaScore = S(mut) - S(wt)`, "mutation at a scored TCR-facing position") are direct arithmetic of the published score and weights; no publication states a threshold for them, so no threshold is shipped.

Everything else in the unit (E, I, length rule, default and 45 allele masks, error behaviour) is sourced to the paper or to the original tool.

---

## Recommendations for Test Coverage

1. **MUST Test:** `CalculateImmunogenicityScore("SLFNTVATL", mask 1,2,9)` = 0.16385 within 5e-6; paper prints 0.164 (rounded 3 decimals) — Evidence: Calis 2013 Supplemental Table S1 point 6; tool row.
2. **MUST Test:** constants: 20 E values and 9 importance values exactly as Table S1 — Evidence: paper point 4/5, tool points 1-2.
3. **MUST Test:** default mask P1, P2, C-terminus excluded: changing residues at P1, P2, PL does not change the score (L = 8..12) — Evidence: tool point 4; paper point 2.
4. **MUST Test:** length rule: 10-mer hand value 0.02441, 8-mer hand value 0.18339 — Evidence: tool point 3 + hand computation table.
5. **MUST Test:** oracle corpus: every default-mode row (8..15-mers, ~206 rows) matches within 6e-6 — Evidence: IEDB tool 3.0 output.
6. **MUST Test:** custom-mask rows (192) and allele-mask rows (361) match; allele mask table has 45 entries equal to the tool's — Evidence: tool point 5/6.
7. **MUST Test:** `GetTcrPositionImportance(L)` equals the per-length table (L = 8, 9, 10, 11, 12) — Evidence: tool point 3 / table above.
8. **MUST Test:** invalid residue (X, B, lower-case accepted), empty/null, L outside range, mask index > L, unknown allele: throws (tool exit 1) — Evidence: oracle error rows; tool point 7.
9. **MUST Test:** `ComputeTcrFacingSubstitution(mut, wt)`: returns the substituted positions (1-based), their importance, and `DeltaScore` = S(mut) - S(wt) for single-substitution pairs; differing lengths throw — Evidence: arithmetic of formula (1) (ASSUMPTION 2 for the derived part).
10. **SHOULD Test:** invariants: score is linear in the per-residue E (swap a residue by another gives difference E'-E times I_p); all-W 9-mer = 1.03536, all-K = -1.008 — Evidence: formula (1), hand table.
11. **SHOULD Test:** allele mask overrides a custom mask; allele ID normalisation (`HLA-A*02:01` -> `HLA-A0201`, as the tool strips `*` and `:`) — Evidence: tool point 6.
12. **SHOULD Test:** a mutation at a masked position gives DeltaScore 0 and `IsTcrFacing = false` — Evidence: formula (1), M(H,p)=0.
13. **COULD Test:** determinism/sort order of `RankByTcrScore` (descending score, ties keep input order) — Evidence: tool prints descending order (stable `list.sort`).
14. **COULD Test:** negative/positive sign meaning at P4-P6 for W vs K — Evidence: E values.

## Proposed LIMITATIONS.md text (for the lead)

> **NEO-TCR-001 (TCR-recognition features).** Implemented: the Calis 2013 class I immunogenicity score (log-enrichment x position importance, anchor masking), exactly as in the IEDB Class I Immunogenicity tool 3.0. The model was fitted on 9-mer MHC-I peptides (600 immunogenic, 181 non-immunogenic, mouse/HLA-transgenic data); cross-validated AUC is about 0.65, so the score is a weak ranking feature and never a decision rule. Peptide lengths other than 9 use the IEDB tool's length convention (extra central positions weighted 0.30; 8-mers N-terminus aligned), which is not a published result. Not implemented because not obtainable or not redistributable: Chowell 2015 TCR-contact hydrophobicity models (full text unreachable), PRIME (non-commercial licence, depends on MixMHCpred), DeepImmuno / BigMHC networks (large trained weights; external predictors are reachable through NEO-EXTERNAL-001), structure-based TCR-pMHC docking. Research-grade, alpha, not for clinical or diagnostic use.

---

## References

1. Calis JJA, Maybeno M, Greenbaum JA, Weiskopf D, De Silva AD, Sette A, Kesmir C, Peters B (2013). Properties of MHC class I presented peptides that enhance immunogenicity. PLoS Comput Biol 9(10):e1003266. https://doi.org/10.1371/journal.pcbi.1003266
2. IEDB Class I Immunogenicity tool 3.0 (Gyaltsen D, 2015-2020). https://downloads.iedb.org/tools/immunogenicity/3.0/IEDB_Immunogenicity-3.0.tar.gz ; web tool https://tools.iedb.org/immunogenicity/
3. Chowell D, Krishna S, Becker PD, et al. (2015). TCR contact residue hydrophobicity is a hallmark of immunogenic CD8+ T cell epitopes. PNAS 112(14):E1754-E1762. https://doi.org/10.1073/pnas.1500973112 (abstract only opened)
4. Schmidt J, Smith AR, Magnin M, et al. (2021). Prediction of neo-epitope immunogenicity reveals TCR recognition determinants and provides insight into immunoediting. Cell Rep Med 2(2):100194. https://doi.org/10.1016/j.xcrm.2021.100194 (full text unreachable; licence statement via WebSearch of https://github.com/GfellerLab/PRIME)
5. Li G, Iyer B, Prasath VBS, Ni Y, Salomonis N (2021). DeepImmuno: deep learning-empowered prediction and generation of immunogenic peptides for T-cell immunity. Brief Bioinform 22(6):bbab160. https://doi.org/10.1093/bib/bbab160 ; https://github.com/frankligy/DeepImmuno (README, MIT licence)
6. pVACtools 7.1.1. https://pypi.org/project/pvactools/7.1.1/

---

## Change History

- **2026-12-23**: Initial documentation (NEO-TCR-001), sources, oracle corpus and hand computations.
