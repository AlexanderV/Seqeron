# Evidence Artifact: MRNA-MODNUC-001

**Test Unit ID:** MRNA-MODNUC-001
**Algorithm:** Modified nucleosides of an mRNA construct (pseudouridine Psi, N1-methylpseudouridine m1Psi, 5-methylcytidine m5C, 5-methoxyuridine 5moU): sequence representation (full substitution of U or C, partial fraction) and the effect of Psi on base-pairing thermodynamics (Psi-A nearest-neighbour stack substitution on top of the Turner 2004 energy of `RnaSecondaryStructure`) (gap item 68)
**Date Collected:** 2026-12-23
**Status:** research-grade, alpha, not for clinical or diagnostic use

Client name for every fetch: `Seqeron-review/1.0`. Oracle: `tools/review/oracles/B32/mrna_modnuc_oracle.py` -> `tests/Seqeron/Seqeron.Genomics.Tests/TestData/MrnaModNuc/mrna_modnuc_oracle.jsonl.gz` (108 rows: 9 `table3`, 24 `duplex_pred`, 67 `structure`, 8 `mfe`; ViennaRNA 2.8.0; 34 structure rows added by the independent check U8). The Psi parameter values below were READ FROM THE TABLE IMAGES of the opened paper (PMC CDN `1474tab01.jpg`, `1474tab03.jpg`, viewed as images) and independently re-confirmed against the JSON parameter file shipped with ViennaRNA 2.8.0 (the oracle asserts equality of all 8 stacks, 8 enthalpies, the terminal term and the 24 duplex dG values).

---

## Online Sources

### E1 - Hudson, Bloomingdale & Znosko (2013), RNA 19(11):1474-1482 - "Thermodynamic contribution and nearest-neighbor parameters of pseudouridine-adenosine base pairs in oligoribonucleotides"

**URL:** https://doi.org/10.1261/rna.039610.113 ; full text https://pmc.ncbi.nlm.nih.gov/articles/PMC3851715 ; table images `https://cdn.ncbi.nlm.nih.gov/pmc/blobs/4dfa/3851715/{526a91d0ea60/1474tab01,a9b747933e42/1474tab02,05973f1a1f8e/1474tab03}.jpg`
**Retrieved by:** WebSearch (identify) -> curl of `https://pmc.ncbi.nlm.nih.gov/articles/PMC3851715/` (HTTP 200, text + Methods; the tables are images: WebFetch reported "image placeholders") -> curl of the three table JPEGs -> read as images. publisher PDF (rnajournal.cshlp.org) 403, PMC `/table/TB1/` pages return a captcha: not needed.
**Accessed:** 2026-12-23
**Authority rank:** 1 (primary paper)

**Key Extracted Points:**

1. **Parameters (TABLE 3, "Experimentally derived nearest-neighbor parameters for Psi-A pairs"; top strand 5'->3', bottom 3'->5'; dH kcal/mol, dS eu, dG37 kcal/mol):**

   | NN (top / bottom) | dH | dS | dG37 | ddG37 vs U-A (paper) |
   |---|---|---|---|---|
   | A Psi / U A | -22.08 | -62.21 | -2.80 | -1.70 |
   | C Psi / G A | -16.23 | -43.46 | -2.77 | -0.69 |
   | G Psi / C A | -24.07 | -66.99 | -3.29 | -1.05 |
   | U Psi / A A | -20.81 | -61.94 | -1.62 | -0.69 |
   | Psi A / A U | -12.47 | -33.47 | -2.10 | -0.77 |
   | Psi C / A G | -17.29 | -47.72 | -2.49 | -0.14 |
   | Psi G / A C | -11.19 | -29.03 | -2.20 | -0.09 |
   | Psi U / A A | -26.94 | -78.09 | -2.74 | -1.81 |
   | Terminal Psi.A (8 occurrences) | -2.04 | -7.65 | +0.31 | -0.14 |

   Footnotes: errors of all NN values 4.00 kcal/mol (dH), 13.06 eu (dS), 0.15 kcal/mol (dG37); of the terminal penalty 2.78, 9.09, 0.11. ddG = Psi-A value minus the canonical parameter, negative = Psi-A more stabilising.
2. **Model (Methods, Eq. 5/6 text):** the duplex free energy is "dG37,observed = dG37,i + sum of nearest-neighbour contributions", "dG37,i is the free energy change penalty for duplex initiation (4.09 kcal/mol) (Xia et al. 1998)"; the Psi-A contribution is isolated by subtracting the canonical nearest neighbours and a linear regression gives "linearly independent nearest-neighbor parameters for all eight possible Psi-A nearest-neighbor combinations as well as a penalty for a terminal Psi-A pair". Eq. 4: dG = dH - T dS (checked on every row of Table 3, residual <= 0.03).
3. **Scope (Results):** "can be used to predict thermodynamic parameters for any RNA duplex containing nonadjacent Psi-A pairs". Only Psi-A pairs, only next to canonical Watson-Crick pairs; no parameter for two adjacent Psi-A pairs, Psi.G, Psi.U, Psi.C, or a Psi-A pair next to a G.U pair. (derived: the table has exactly the 8 = 4 + 4 doublets "X Psi" / "Psi X" with X in A,C,G,U.)
4. **Terminal penalty:** "the terminal Psi-A penalty of 0.31 kcal/mol is less destabilizing than the 0.45 kcal/mol penalty assigned to terminal U-A pairs (Xia et al. 1998)".
5. **Averages (Results):** 3'-stacked Psi-A parameters average -2.62, 5'-stacked -2.38 kcal/mol; canonical U-A doublets -1.59 (3') and -1.68 (5') (Xia 1998). Internal Psi-A range -1.62 to -3.29 vs -0.93 to -2.35 for canonical U-A doublets.
6. **TABLE 1 (24 duplexes, 16 internal + 8 terminal; 1 M NaCl, 20 mM cacodylate, 0.5 mM EDTA pH 7.0):** observed -dG37 (from Tm^-1 vs log(CT/4)) and "Predicted using new Psi-A nearest-neighbor parameters" -dG37, e.g. CGA-Psi-ACG / GCUAUGC observed 9.93 predicted 10.12; GCGCA-Psi / CGCGUA observed 9.90 predicted 9.71; Psi-AGCGC observed 8.93 predicted 8.99 (all 24 rows are in the oracle corpus, `duplex_pred`). Average deviation prediction vs experiment 1.7 % (0.15 kcal/mol) for dG37.
7. **TABLE 2:** all 24 duplexes are more stable than predicted with U-A in place of Psi-A: average ddG -1.74 (internal) and -1.01 (terminal) kcal/mol (abstract: "1.7" and "1.0").
8. Hand check performed (Evidence, not code): CGA-Psi-ACG / GCUAUGC: Xia/NNDB WC CG/GC -2.36, GA/CU -2.35, AC/UG -2.24, CG/GC -2.36 + Table 3 A-Psi -2.80, Psi-A -2.10: sum = -14.21; + initiation 4.09 = -10.12 = published predicted dG37. Terminal: GCGCA-Psi: GC -3.42, CG -2.36, GC -3.42, CA/GU -2.11, A-Psi -2.80 = -14.11; +4.09 +0.31 = -9.71 = published. The oracle re-derives all 24 predicted values (max difference 0.010 = rounding of the published 2-decimal values).

### E2 - Hopfinger, Kirkpatrick & Znosko (2020), Nucleic Acids Res 48(16):8901-8913 - "Predictions and analyses of RNA nearest neighbor parameters for modified nucleotides"

**URL:** https://doi.org/10.1093/nar/gkaa654 ; https://pmc.ncbi.nlm.nih.gov/articles/PMC7498315
**Retrieved by:** WebSearch -> curl of the PMC HTML (HTTP 200 on the 2nd try; first attempt captcha) and of the Europe PMC `fullTextXML` REST endpoint.
**Accessed:** 2026-12-23
**Authority rank:** 1

**Key Extracted Points:**

1. **Canonical Watson-Crick NN dG37 (Table 1, column "experimental", from Xia 1998):** AA/UU -0.93, AU/UA -1.10, UA/AU -1.33, AG/UC -2.08, CA/GU -2.11, AC/UG -2.24, GA/CU -2.35, CG/GC -2.36, CC/GG -3.26, GC/CG -3.42 (kcal/mol, top 5'->3' / bottom 3'->5'). Used by the oracle as the unmodified reference for the hand computation.
2. **m5C (G.m5C pair) is a computational prediction only** (MD + QM, "NN predictions involving modified bases without experimental parameters (N6-methyladenosine, 2-aminopurineriboside, and 5-methylcytidine) demonstrated promising agreement with available experimental melt data"); Table 2 lists predicted values (e.g. `A X / U Z` column G.m5C -1.86 +- 0.06) with a row/column labelling that is ambiguous in the machine-readable table (the footer rows "dA-U / dG-C" are shifted by one column) and the text reports "G.m5C NN dG37 predictions that are 0.20 kcal/mol less stable than G-C base pairs ... consistent with the reported 0.5 kcal/mol average destabilization measured experimentally". **Not used as a parameter source** (predicted, layout ambiguous): m5C thermodynamics = BLOCKED, see below.

### E3 - Kierzek, Malgowska, Lisowiec, Turner, Gdaniec & Kierzek (2014), Nucleic Acids Res 42(5):3492-3501 - "The contribution of pseudouridine to stabilities and structure of RNAs"

**URL:** https://doi.org/10.1093/nar/gkt1330 ; https://pmc.ncbi.nlm.nih.gov/articles/PMC3950712
**Retrieved by:** Europe PMC REST `https://www.ebi.ac.uk/europepmc/webservices/rest/PMC3950712/fullTextXML` (HTTP 200; PMC HTML and OUP are bot-challenged). Text and all 3 tables read.
**Accessed:** 2026-12-23
**Authority rank:** 1

**Key Extracted Points:**

1. "Thermodynamic data are reported revealing that pseudouridine (Psi) can stabilize RNA duplexes when replacing U and forming Psi-A, Psi-G, Psi-U and Psi-C pairs. Stabilization is dependent on type of base pair, position of Psi within the RNA duplex, and type and orientation of adjacent Watson-Crick pairs."
2. The paper reports duplex dG37 of 5'-CAGUCAGU-core duplexes with Psi at the end or the middle against A, G, U, C (Table 1), terminal-nucleotide increments (Table 2, e.g. 5'Psi/3'A -1.81 +- 0.17, 5'U/3'A -1.88 +- 0.37) and the dG37 effect of replacing U by Psi in the middle position (Table 3: Psi-A -0.71 +- 0.55, Psi-G -1.40 +- 0.34, Psi-U -0.77 +- 0.14, Psi-C -0.27 +- 0.05 for the first context). **It derives no nearest-neighbour parameter set and contains no N1-methylpseudouridine** (the string "methyl" occurs only in the synthesis text). Therefore it is context evidence (Psi stabilises; sequence-context dependent), not a parameter table: Psi.G / Psi.U / Psi.C thermodynamics are BLOCKED as NN parameters.

### E4 - Kariko, Muramatsu, Welsh, Ludwig, Kato, Akira, Weissman (2008), Mol Ther 16(11):1833-1840 - "Incorporation of pseudouridine into mRNA yields superior nonimmunogenic vector with increased translational capacity and biological stability"

**URL:** https://doi.org/10.1038/mt.2008.200 ; https://pmc.ncbi.nlm.nih.gov/articles/PMC2775451
**Retrieved by:** curl of the PMC HTML (HTTP 200, 185 kB) and Europe PMC search for the abstract.
**Accessed:** 2026-12-23
**Authority rank:** 1

**Key Extracted Points:**

1. **Full substitution (Results):** "the simplest method to generate RNA with modified nucleosides is to perform in vitro transcription reactions in which one of the four basic nucleotide triphosphates is replaced with a corresponding modified nucleotide triphosphate. In these transcripts, one particular nucleotide is substituted with the modified nucleotide at every position." Full-length transcripts containing Psi, m5U, s2U, m6A or m5C were obtained.
2. mRNAs containing pseudouridines have higher translational capacity than unmodified mRNAs; "only the unmodified mRNA was immunogenic" (abstract).
3. Modified nucleosides that abolish activation: Psi, m5C, m6A, m5U, s2U (Kariko 2005, cited in the text and abstract-confirmed in E5).

### E5 - Kariko, Buckstein, Ni, Weissman (2005), Immunity 23(2):165-175 - "Suppression of RNA recognition by Toll-like receptors: the impact of nucleoside modification and the evolutionary origin of RNA"

**URL:** https://doi.org/10.1016/j.immuni.2005.06.008
**Retrieved by:** Europe PMC REST search (abstract only; full text not opened).
**Accessed:** 2026-12-23 ; **Authority rank:** 1 (abstract level)
**Key Extracted Points:** "incorporation of modified nucleosides m5C, m6A, m5U, s2U, or pseudouridine ablates activity" (RNA signalling through TLR3, TLR7, TLR8).

### E6 - Andries, Mc Cafferty, De Smedt, Weiss, Sanders & Kitada (2015), J Control Release 217:337-344 - "N1-methylpseudouridine-incorporated mRNA outperforms pseudouridine-incorporated mRNA ..."

**URL:** https://doi.org/10.1016/j.jconrel.2015.08.051 (PMID 26342664)
**Retrieved by:** Europe PMC REST search (abstract). The full text (ScienceDirect) returned HTTP 403: **full text NOT opened.**
**Accessed:** 2026-12-23 ; **Authority rank:** 1 (abstract level)
**Key Extracted Points (abstract, verbatim):** "mRNAs containing the N1-methylpseudouridine (m1Psi) modification alone and/or in combination with 5-methylcytidine (m5C) outperformed the current state-of-the-art pseudouridine (Psi) and/or m5C/Psi-modified mRNA platform by providing up to ~44-fold (when comparing double modified mRNAs) or ~13-fold (when comparing single modified mRNAs) higher reporter gene expression". -> a construct can carry two modification classes at once (m1Psi at U and m5C at C): the representation must allow one modification per position with different parent bases in one sequence.

### E7 - Miles et al. (2026), Mol Ther Nucleic Acids - "Sub-stoichiometric 5-methoxyuridine modification enables tunable immune evasion and protein expression from synthetic mRNAs"

**URL:** https://doi.org/10.1016/j.omtn.2026.103058 ; https://pmc.ncbi.nlm.nih.gov/articles/PMC13543807
**Retrieved by:** Europe PMC REST `fullTextXML` (HTTP 200 on the 2nd try).
**Accessed:** 2026-12-23 ; **Authority rank:** 1
**Key Extracted Points:** "Current clinical designs replace all uridine with N1-methylpseudouridine (m1Psi)"; the study assesses "RNAs containing 25%, 50%, or 100% substitution with 5moU (5moU25, 5moU50, 5moU100) and compare this to equivalent substitution levels of m1Psi"; "Substitution of 25% of uridines with 5moU supported translation comparable to fully m1Psi-modified mRNA in some cell types, while 50% 5moU maximized expression". -> source for **partial substitution as a fraction of the uridines** (fractions 0.25, 0.5, 1.0) and for 5moU as a uridine analogue. The paper does not say HOW the substituted positions are chosen (statistical incorporation in the transcription reaction): position selection in the unit is an ASSUMPTION (A2).

### E8 - ViennaRNA 2.8.0 (reference implementation, rank 3)

**URL:** https://pypi.org/project/ViennaRNA/2.8.0/ ; sdist https://files.pythonhosted.org/packages/48/4e/80501a0111625879a674fee8b2e84c1276f69e56891d3469099f63f260ef/viennarna-2.8.0.tar.gz (sha256 `689601d1de63fd3c19121540a3384646ca1a1c01b4fd1dc4893bf3a16876a2b0`)
**Retrieved by:** pip install of the wheel (`RNA.__version__ == "2.8.0"`), curl of the sdist, source read: `src/ViennaRNA/constraints/sc_cb_mod.c`.
**Accessed:** 2026-12-23
**Key Extracted Points:**

1. `RNA.parameter_set_rna_mod_pseudouridine` is a JSON file citing Hudson 2013 with the same 8 stacking energies, 8 enthalpies, terminal energies PA/AP 0.31 / -2.04 and the 24 duplexes (dG37, dG37_p) as E1 (asserted equal to the transcription in the oracle). `one_letter_code` "P", `unmodified` "U", `pairing_partners` ["A","G"], `fallback` "U".
2. **Semantics of the modified-base soft constraint (sc_cb_mod.c, `init_stacks`, `init_terminal`):** every stack whose two pairs include a modified pair and for which a parameter is listed is replaced: `diff = e_mod - P->stack[pair_unmod][...]`; **a stack without a listed parameter keeps the unmodified Turner value** (diff stays 0; this covers Psi.G pairs, two adjacent Psi.A pairs and a Psi.A pair next to a G.U pair); the terminal term replaces the AU terminal penalty: `diff = 0.31 - P->TerminalAU` (TerminalAU = 0.50 in ViennaRNA's table) and is charged at hairpin-closing pairs, interior-loop pairs (not stacks / single bulges), multiloop closing pairs and multiloop/exterior stems.
3. **Engine finding F1:** `fc.eval_structure()` with the modified-base constraint does NOT charge the terminal term of exterior-loop stems (checked: UGCGGAAACGCA site 1: eval_structure -4.40, `mfe()` -4.59, hand -4.30 -0.10 (stack) -0.19 (terminal) = -4.59). The oracle therefore uses the engine's MFE recursion with the structure fully enforced (`constraints_add` with `x` for unpaired, `DB_ENFORCE_BP`) as the structure-energy truth and asserts it equals `eval_structure` for the unmodified sequence; the `eval_structure` modified value is kept in the corpus as `dE_engine_eval_structure`.
4. **Engine finding F2 (terminal term at every loop):** the terminal term is also charged at hairpin- and interior-loop-closing Psi.A pairs. The first version of the unit applied it at exterior-loop and multiloop helix ends only (A3, claiming those are the places where the repository Turner code charges 0.45); the independent check U8 showed that claim unsupported: the repository `TurnerModel` carries the AU end term also at bulge (> 1) closing pairs (`Bulge`), at triloops and, inside its tables, at interior-loop and hairpin (>= 4 nt) closing pairs (ViennaRNA tables), and the reference implementation replaces it at every helix end that faces a loop except stacks, single-nucleotide bulges and 1x1 interior loops (`sc_PAIR_IL_terminal` condition `i+2<k or l+2<j`, reproduced in the oracle; int11 is tabulated as a whole). The unit now mirrors that rule. A3 is therefore REVISED (below); the corpus flag `engine_rule_equals_exml_rule` is kept for provenance only. 5. **Engine finding F3 (single-nucleotide bulge):** the Turner bulge-1 energy is the stack of the two pairs as if the bulge were absent (`TurnerModel.Bulge`), and ViennaRNA replaces that stack for Psi pairs too (U8 differential run: 4 of 20 random MFE/pf structures differed before the fix).
5. The same package ships m1Psi parameter sets (`parameter_set_rna_mod_n1methylpseudouridine_dutta`, citing Dutta et al. 2024 PCCP 26:992, doi 10.1039/D3CP02442C; `..._kierzek`, citing a 2026 bioRxiv preprint doi 10.64898/2026.04.09.717343), an alternative Psi set (`..._pseudouridine_shabangu`, 2025 preprint) and m5C (Hopfinger 2020). These are NOT transcribed: the primary tables could not be opened (see Unreachable) and the oracle contains no m1Psi values.

---

## Unreachable / not opened (nothing cited from them)

| Source | What was tried | Result |
|---|---|---|
| Dutta, Sarzynska, Deb, Lahiri (2024) PCCP 26:992 (m1Psi-A NN, computational LIE) and its preprint (bioRxiv 10.1101/2023.03.19.533340, ChemRxiv 2023-zblrz) | curl of bioRxiv full text/PDF, RSC article HTML, RSC supplementary, doi.org, ChemRxiv; bioRxiv API (abstract only), Europe PMC (abstract only) | 429 / 403 / 404; only abstracts. |
| Kierzek et al. (2026) bioRxiv 10.64898/2026.04.09.717343 "RNA Folding Nearest Neighbor Parameters Including the Modification 1-Methyl-Pseudouridine" (named only inside the ViennaRNA JSON) | not searched further: bioRxiv returns 429 for every full-text URL | not opened |
| Shabangu et al. (2025) preprint, Psi NN set (named only inside the ViennaRNA JSON) | same | not opened |
| Andries 2015 full text | ScienceDirect (403), doi.org (challenge page) | abstract only |
| Hudson 2013 PDF, Supplement S1-S4; OUP / cshlp pages | cshlp 403, PMC `/table/` pages captcha | table images of the PMC article used instead |
| Davis (1995) / Chen et al. (2012, Biochemistry 51:3508, GU parameters) / Spenkuch et al. (2014) | not needed: Chen 2012 is canonical GU stacking (already in `Turner2004Parameters`), Spenkuch 2014 is a Psi-synthase / modification-map review without thermodynamic parameters; none opened | not cited |
| 5-methoxyuridine (5moU), m5C, m1Psi base-pair thermodynamics | all opened sources (E1-E8) contain no experimental NN or duplex parameters for them (E2 gives computational m5C predictions only) | **BLOCKED** (see below) |

## Documented Corner Cases and Failure Modes

### From Hudson 2013 (E1) and ViennaRNA (E8)

1. **Un-parameterised contexts:** Table 3 covers a Psi-A pair next to a Watson-Crick pair only. Two adjacent Psi-A pairs (Psi Psi / A A), Psi.G wobble pairs and a Psi-A pair adjacent to a G.U pair have no value; the reference implementation keeps the unmodified Turner stack (E8.2). ASSUMPTION A1 adopts that rule and counts such stacks in the result.
2. **Terminal pair:** a helix end closed by a Psi-A pair gets 0.31 instead of the 0.45 U-A end penalty (E1.4): a Psi-A end is 0.14 kcal/mol less destabilising.
3. **Strand symmetry:** a doublet is the same whichever strand it is read from: a Psi on the second strand paired with an A of the first strand is looked up as the table doublet obtained by reading the stack from the other strand (5'-A C-3' over 3'-Psi G-5' is "G Psi / C A" read from the lower strand, 5'-G Psi-3' over 3'-C A-5': -3.29). The oracle (`doublet_value`) implements the flip and its results equal the engine's, so the corpus covers both strands (rows with sites 3, 13, 15 of GCAUACG-GAAA-CGUAUGC).
4. **Only 37 C:** Table 3 gives dH and dS, but the Turner terms of the repository are rescaled from NNDB enthalpies; mixing is out of scope: the unit supports 310.15 K only (A4).
5. **ViennaRNA exterior-stem terminal term is skipped by `eval_structure` (F1)**: oracle uses the constrained-MFE path.
6. **Substitution fraction rounding:** fractions are fractions of the uridine (or cytidine) count; non-integer products need a rounding rule (A2).

## Test Datasets

### Dataset: `mrna_modnuc_oracle.jsonl.gz`

**Source:** `tools/review/oracles/B32/mrna_modnuc_oracle.py` (ViennaRNA 2.8.0; transcription of Hudson 2013 Tables 1 and 3; Hopfinger 2020 Table 1 WC column).

| Row kind | Count | Content |
|---|---|---|
| `table3` | 9 | the 8 NN + terminal: key, dH, dS, dG37, dG recomputed from dH - T dS |
| `duplex_pred` | 24 | Table 1: top strand (P = Psi), observed dG37, published predicted dG37, re-derived dG37 (4.09 + sum NN + terminal), difference (<= 0.010) |
| `structure` | 67 (33 original + 34 added by U8: 1-nt bulges, interior loops, boundary sites, 24 seeded random ViennaRNA-MFE structures of 25-70 nt) | sequence, dot-bracket, 0-based Psi sites; engine E_unmod / E_mod / dE (constrained MFE path) and dE by `eval_structure`; `hand_vienna_engine_rule` (== engine, asserted exactly), `hand_vienna_exml`, `hand_nndb_exml` (the first-version rule, provenance only), `hand_nndb_all` (the C# rule since U8: terminal at every loop-facing helix end); `n_stack`, `n_term`, `n_term_all`, `tol_nndb_vs_vienna`, `tol_nndb_vs_vienna_all` (sum of |ViennaRNA stack - NNDB stack| over the replaced terms) |
| `mfe` | 8 | seeded (Random(32)) 40-mers over A/C/G/U with every U replaced by Psi: engine MFE unmodified (+structure), engine MFE with Psi (+structure), energy of the UNMODIFIED-MFE structure under Psi parameters (upper bound of the modified MFE), hand dE |

Checks the script asserts: transcription == ViennaRNA JSON; engine == `hand_vienna_engine_rule` on all 75 structure/mfe rows; the C# tests check |dE_engine - hand_nndb_all| <= `tol_nndb_vs_vienna_all` on every structure row; modified MFE <= energy of the unmodified-MFE structure under Psi parameters; in 1 of 8 seeded rows (a structureless unmodified MFE) the modified fold forms a helix: Psi changes the MFE structure.

## Assumptions

1. **ASSUMPTION A1: un-parameterised Psi contexts keep the unmodified Turner value** (Psi.G, ΨΨ / AA, Psi-A beside G.U). Hudson 2013 is silent; the rule is the reference implementation's (E8.2). Reported through `UnparameterisedStacks` of the result.
2. **ASSUMPTION A2: partial substitution of fraction f** modifies `round-half-away(f * N)` of the N parent-base positions, chosen by a seeded `System.Random` partial Fisher-Yates shuffle; the cited papers fix only the fractions (25 / 50 / 100 %), not the choice of positions. Tests assert only count, subset-of-parent-positions, determinism for equal seed, f=1 -> all, f=0 -> none.
3. **ASSUMPTION A3 (revised by U8): terminal Psi-A correction (0.31 - 0.45) at every helix end that faces a loop** (exterior loop, multiloop, hairpin, interior loop except 1x1, bulge > 1; not at stacks, single-nucleotide bulges and 1x1 loops) - the sites where ViennaRNA 2.8.0 `sc_cb_mod.c` charges it and where the repository Turner model charges its 0.45 AU end term (interior loop, bulge > 1, triloop, multiloop, exterior). Original A3 (exterior/multiloop only) was contradicted by the reference implementation and by the repository's own Turner code and is withdrawn. Hudson 2013 itself is silent on loop contexts (its terminal penalty is measured at duplex ends).
4. **ASSUMPTION A4: 310.15 K only** (other temperatures throw `ArgumentOutOfRangeException`): Table 3 is a 37 C table.
5. **ASSUMPTION A5: positions are 0-based** (repository convention; ViennaRNA's `modification_sites` are 1-based, the oracle converts).
6. **ASSUMPTION A6: DNA `T` in the input counts as `U`** (repository convention of `RnaSecondaryStructure`).
7. **ASSUMPTION A7: thermodynamics of m1Psi, m5C and 5moU are refused with `NotSupportedException`** instead of falling back to U: a silent fallback would present an unmodified energy as a modified one. This is the BLOCKED decision, not a source statement.

## BLOCKED

| Part | Why | What was tried |
|---|---|---|
| m1Psi-A nearest-neighbour thermodynamics | the only published sets are Dutta 2024 (computational LIE) and a 2026 Kierzek preprint; neither primary table was opened; E3 (Kierzek 2014) contains no m1Psi | list under Unreachable. A hand-off: once either table is opened, add the rows to the oracle (the ViennaRNA 2.8.0 JSON can be asserted against them exactly as done for Psi). |
| m5C (G.m5C) thermodynamics | only computational predictions with an ambiguous table layout (E2) | E2 opened twice (HTML, XML); no experimental NN table found |
| 5moU thermodynamics | no thermodynamic source found in 3 searches (Europe PMC, WebSearch) | E7 is expression/immunity only |
| Psi.G / Psi.U / Psi.C NN parameters | E3 reports duplex data but derives no NN parameters | opened in full |

## Recommendations for Test Coverage

1. **MUST Test:** the 8 Psi-A NN values and the terminal penalty equal Table 3 exactly (dG37) and satisfy dG = dH - T dS within 0.03 — Evidence: E1.1, corpus `table3`.
2. **MUST Test:** duplex prediction = 4.09 + sum NN + terminal for the 24 Table 1 duplexes equals the published predicted dG37 within 0.011 — Evidence: E1.2, E1.6, E1.8, corpus `duplex_pred`.
3. **MUST Test:** a single internal Psi-A pair in a hairpin changes the energy of `RnaSecondaryStructure.CalculateFreeEnergy` by exactly (Table 3 - Turner NNDB) per replaced stack (`hand_nndb_all`), and agrees with the ViennaRNA 2.8.0 modified-base engine within `tol_nndb_vs_vienna_all` on every `structure` row — Evidence: E1, E8, corpus `structure`.
4. **MUST Test:** terminal Psi-A at an exterior-loop helix end: +0.31 - 0.45 — Evidence: E1.4, E8.2.
5. **MUST Test:** un-parameterised contexts are unchanged and counted — Evidence: E8.2 (A1).
6. **MUST Test:** full substitution marks every parent-base position (Karikó 2008 E4.1); fraction 0.25/0.5 marks round(f N) positions (E7).
7. **MUST Test:** a modification on a base that is not the parent base throws; m1Psi/m5C/5moU thermodynamics throw `NotSupportedException` (A7).
8. **SHOULD Test:** the Psi-corrected energy of the unmodified-MFE structure is >= the engine modified MFE and equals `hand_nndb_all` (within tolerance of `dE_unmodstruct_engine`) — Evidence: `mfe` rows.
9. **SHOULD Test:** Psi lowers (never raises) the free energy of every structure with parameterised Psi-A stacks (all 8 ddG in Table 3 are negative; terminal ddG -0.14) — Evidence: E1.1.
10. **COULD Test:** ViennaRNA one-letter codes P / 1 / ? for Psi / m1Psi / m5C (E8.1/E8.5, rank 3).

## References

1. Hudson GA, Bloomingdale RJ, Znosko BM (2013). Thermodynamic contribution and nearest-neighbor parameters of pseudouridine-adenosine base pairs in oligoribonucleotides. RNA 19:1474-1482. https://doi.org/10.1261/rna.039610.113
2. Hopfinger MC, Kirkpatrick CC, Znosko BM (2020). Predictions and analyses of RNA nearest neighbor parameters for modified nucleotides. Nucleic Acids Res 48:8901-8913. https://doi.org/10.1093/nar/gkaa654
3. Kierzek E, Malgowska M, Lisowiec J, Turner DH, Gdaniec Z, Kierzek R (2014). The contribution of pseudouridine to stabilities and structure of RNAs. Nucleic Acids Res 42:3492-3501. https://doi.org/10.1093/nar/gkt1330
4. Karikó K, Muramatsu H, Welsh FA, Ludwig J, Kato H, Akira S, Weissman D (2008). Incorporation of pseudouridine into mRNA yields superior nonimmunogenic vector with increased translational capacity and biological stability. Mol Ther 16:1833-1840. https://doi.org/10.1038/mt.2008.200
5. Karikó K, Buckstein M, Ni H, Weissman D (2005). Suppression of RNA recognition by Toll-like receptors. Immunity 23:165-175. https://doi.org/10.1016/j.immuni.2005.06.008
6. Andries O, Mc Cafferty S, De Smedt SC, Weiss R, Sanders NN, Kitada T (2015). N1-methylpseudouridine-incorporated mRNA outperforms pseudouridine-incorporated mRNA. J Control Release 217:337-344. https://doi.org/10.1016/j.jconrel.2015.08.051
7. Miles JR et al. (2026). Sub-stoichiometric 5-methoxyuridine modification enables tunable immune evasion and protein expression from synthetic mRNAs. Mol Ther Nucleic Acids. https://doi.org/10.1016/j.omtn.2026.103058
8. Xia T et al. (1998). Thermodynamic parameters for an expanded nearest-neighbor model for formation of RNA duplexes with Watson-Crick base pairs. Biochemistry 37:14719-14735. https://doi.org/10.1021/bi9809425 (cited through E1/E2; the values were read from E2 Table 1)
9. Lorenz R et al. (2011) / ViennaRNA 2.8.0. https://www.tbi.univie.ac.at/RNA/ ; https://pypi.org/project/ViennaRNA/2.8.0/

## Change History

- **2026-12-23**: Initial documentation (B32, U1+U2).
