# Evidence Artifact: MRNA-CODON-STRUCT-001

**Test Unit ID:** MRNA-CODON-STRUCT-001
**Algorithm:** Joint optimisation of codon choice and mRNA secondary structure for a coding sequence (LinearDesign class): lattice (DFA) of all synonymous codings of a protein, Zuker-style minimum-free-energy (MFE) folding over that lattice (lattice parsing), CAI weighted by lambda: minimise `MFE(r) - lambda * sum_i ln w(codon_i)`; exact search and beam-pruned approximation
**Date Collected:** 2026-12-23
**Proposed class:** `MrnaCodonStructure` in `src/Seqeron/Algorithms/Seqeron.Genomics.MolTools/MrnaCodonStructure.cs` (no code written in this phase)

Research-grade, alpha, not for clinical or diagnostic use.

Scope note: the paper treats the **coding region only** ("we consider only the coding region in this work"). 5'/3' UTRs, cap, poly(A) and modified nucleotides belong to other B32 units.

---

## Online Sources

### Zhang, Zhang, Lin, Xu, Li, Liu, Liu, Ma, Zhao, Jiang, Chen, Shen, Li, Mathews, Zhang, Huang (2023), Nature 621:396-403 — "Algorithm for optimized mRNA design improves stability and immunogenicity"

**URL:** https://doi.org/10.1038/s41586-023-06127-z (PMID 37130545, PMC10499610; open access, CC BY 4.0)
**Retrieved by:** `curl` (client name `Seqeron-review/1.0`) of the open-access HTML https://www.nature.com/articles/s41586-023-06127-z (main text, Methods, Extended Data legends, Code availability read in full, equations as published LaTeX); Europe PMC REST for the abstract/PMCID.
**Accessed:** 2026-12-23
**Authority rank:** 1 (primary paper)

**Key Extracted Points (verbatim unless marked):**

1. **Objective (Methods, "Optimization objectives", eq. 1-6):** stability alone: `r*(p) = argmin_{r in mRNA(p)} MFE(r)`, `MFE(r) = min_{s in structures(r)} dG(r,s)`. CAI is "the geometric mean of the codon optimality of each codon" (eq. 3), `w(c)` "the frequency of c divided by the frequency of its most frequent synonymous codon (0 <= w(c) <= 1)". The joint objective (eq. 4/5): `MFECAI_lambda(r) = MFE(r) - (|r|/3) lambda log CAI(r) = MFE(r) - lambda * sum_{0<=i<|r|/3} log w(codon(r,i))`; `lambda = 0` is "purely MFE". Main text: "The combined objective is MFE - lambda|p| log CAI, where |p| is the protein length." So the objective is **additive over codons**, which is what makes dynamic programming possible; CDSfold's `MFE * CAI^lambda` is "impossible for dynamic programming".
2. **DFA/lattice (Methods, "DFA representations ..."):** each amino acid gets a codon DFA (start-to-end paths = codons, edges labelled by nucleotides, alphabet ACGU); the protein DFA is the concatenation "D(p) = D(p0) o D(p1) o ... o D(p_{|p|-1}) o D(STOP)" by stitching end state to start state; "For mRNA design with the standard genetic code, n <= |D| <= 2n because each position i has either one or two states ((i,0) and (i,1))" (the two states arise for Leu/Ser/Arg, whose codons are not a product set).
3. **Lattice parsing (Methods, "SCFG, lattice parsing and intersection"):** RNA folding is CKY-like parsing of an SCFG; "lattice parsing" generalises CKY to a DFA (Bar-Hillel 1961 intersection, here a weighted intersection) to "find the minimum-free-energy structure (and its corresponding sequence) among all possible structures for all possible sequences". Runtime "scales O(|G| |D|^3)", "cubically with the mRNA sequence length ... but for practical applications it scales quadratically (Fig. 3a)" (n < 10,000 nt).
4. **Weighted DFA for CAI (Methods):** edge weights give each codon c a path cost `-log w(c)`; "base cases S -> N N N: best[S,qi,qi+3] = 0 for optimal-stability design, mincost(qi,qi+3,lambda) for the joint optimization", where `mincost = min over qi-a:w1->q'-b:w2->q''-c:w3->qi+3 of lambda (w1+w2+w3)` (eq. 7).
5. **Energy model actually used (Methods, "Left-to-right dynamic programming"), verbatim:** "Our real system uses this left-to-right dynamic programming on the Turner nearest-neighbour free-energy model, and our thermodynamic parameters follow LinearFold and Vienna RNAfold, except for the dangling ends, which do not contribute stability in LinearDesign. Dangling ends refer to stabilizing interactions for multiloops and external loops, which require knowledge of the nucleotide sequence outside of the state (qi, qj). Though it could be integrated in LinearDesign, the implementation is more involved so we leave it to future work." => **Turner 2004 without dangling ends** (ViennaRNA `dangles = 0`). Section "RNA secondary structure prediction": "Vienna RNAfold ... (version 2.4.14) is used for predicting and drawing the secondary structure of mRNA sequence, and calculating the MFE of secondary structures."
6. **Left-to-right DP and beam search (Methods; Main "Linear-time approximation"):** the left-to-right (5'->3', LinearFold-style) DP "is equivalent to the above bottom-up version but explores the search space incrementally from left to right ... enables beam search, a classical pruning technique". "We therefore developed an approximate search version that runs in linear time using beam search, keeping only the top b most promising items per step (where b is the beam size), inspired by our previous work LinearFold." Results: beam b = 500 on the spike "taking only 2.7 min (versus 10.7 min for exact search) ... (for MFE-only), with an approximation error (percentage energy gap, defined as (1 - MFE_approx_design / MFE_exact_design) x 100%) of 1.2%"; "as sequences get longer, this percentage stabilizes" (Supp. Fig. 9).
7. **Counting (Main text):** "the spike protein of SARS-CoV-2 has 1,273 amino acids and can therefore be encoded by approximately 2.4 x 10^632 mRNA sequences".
8. **Fig. 3 / Results:** "the lowest MFEs (lambda = 0) are 1.8 times lower than the optimal CAIs (lambda = infinity)" for spike and gE; optimal-CAI designs (lambda = infinity) are "around 60% base-paired", optimally stable designs "around 80% base-paired"; "our MFE + CAI mode (with lambda = 4) is about 15% slower than the MFE-only version"; for GC-favouring (human) codon preference codon optimisation "does improve stability, but only slightly"; "with an AU-rich codon preference (such as in yeast), codon optimization decreases stability (Extended Data Fig. 4b)"; lambda in (-inf, 0] is explored in Extended Data Fig. 4.
9. **Expressiveness (Methods):** DFAs "can encode non-standard genetic codes ... avoid unwanted or rare codons ... certain adjacent codon pairs ... disallow certain restriction enzyme recognition sequences (Supplementary Fig. 5) ... modified nucleotides such as pseudouridine".
10. **Additional design constraints (Methods):** (a) 5'-end leader: "design the CDS region except for the 5'-end leader region (that is, the first 15 nucleotides); (2) enumerate all possible subsequences in the 5'-end leader region; and (3) concatenate each subsequence with the designed sequence, refold, and choose the one whose 5'-end leader region has the most unpaired nucleotides"; (b) "we do not allow long double-stranded regions that include 33 or more base pairs by adding this constraint in the design process" (immune-sensing motivation, refs 27, 54, 55) — **how** the 33-bp rule enters the DP is not described.
11. **Code availability (verbatim):** "The LinearDesign source code is available to all parties on GitHub (https://github.com/LinearDesignSoftware/LinearDesign) and Zenodo (https://doi.org/10.5281/zenodo.7839739), and is free for academic and research use."

### Zhang et al. 2023, Supplementary Information (MOESM1) — pseudocode, Tables 2-3, designed sequences

**URL:** https://static-content.springer.com/esm/art%3A10.1038%2Fs41586-023-06127-z/MediaObjects/41586_2023_6127_MOESM1_ESM.pdf (sha256 `295bb6751bd4505d6f59edc1ac054d609b8a4e1d022dd0b506ebe2b04fd29ca3`; CC BY 4.0 with the article)
**Retrieved by:** `curl` + `pdftotext -layout`. **Accessed:** 2026-12-23. **Authority rank:** 1

**Key Extracted Points:**

1. **Supp. Fig. 2 (BottomUpDesign):** items `(X, qi, qj)` with `X in {S, P}`; base case `S -> N N N` with score `mincost`; pairing rule `P -> a S b` with score `best[S,qi+1,qj-1] + lambda (wa + wb) + G(a,b)` when `G(a,b) < 0` (simplified Nussinov model: G(c,g) = -3, G(a,u) = -2); skip rule `S -> S N`; bifurcation `S -> S P` over every midpoint node `qk`.
2. **Supp. Fig. 4 (LinearDesign(p, lambda, b)), "b = infinity means exact search":** left-to-right over `j`, `BeamPrune(P, j, b)` after the pairing step and `BeamPrune(S, j, b)` after the bifurcation step. **Supp. Fig. 3 BeamPrune:** "cands[qi] <- best[S,q0,qi] + best[X,qi,qj]" (prefix score plus item score), "SelectTopB(cands, b)", delete every `(X,qi,qj)` whose `qi` is not in the top b. (Pseudocode is the simplified Nussinov-model version.)
3. **Supp. Fig. 9 search error:** "free energy gap % for lambda = 0, defined as 1 - MFE(r_approx_design)/MFE(r_exact_design); ... for b-c 1 - MFECAI_lambda(r_approx)/MFECAI_lambda(r_exact)"; beam sizes 500 and 100 tested; "search error decreases with lambda"; error "does not deteriorate with sequence length".
4. **Supp. Table 2 / Table 3 and "Supplementary Sequence Information":** 8 SARS-CoV-2 spike designs a-h (3,819 nt each, stop codons not included), the BNT baseline and 7 VZV gE sequences (1,869 nt) with MFE (kcal/mol), CAI, GC%, U% — used as published reference data below.
5. Supp. Fig. 5: avoiding a restriction site that spans codon boundaries is done by splitting the DFA ("modified D(glycine) o D(threonine) without ggu|acc").

### LinearDesign reference implementation (GitHub, `LinearDesignSoftware/LinearDesign`, branch `main`)

**URL:** https://raw.githubusercontent.com/LinearDesignSoftware/LinearDesign/main/ (files `README.md`, `Makefile`, `lineardesign`, `coding_wheel.txt`, `testseq`, `src/linear_design.cpp`, `src/beam_cky_parser.{cc,h}`, `src/backtrace_iter.cc`, `src/Utils/{codon,network,reader,utility_v,common,base,constants,flat}.h`. The two codon-frequency tables of the archive, `codon_usage_freq_table_{human,yeast}.csv`, were read once during this source review and are **neither downloaded nor used by the oracle** — see "Codon-frequency tables" below.)
**Retrieved by:** `curl` (`Seqeron-review/1.0`); every file's sha256 is recorded in the first (`meta`) row of the oracle corpus (e.g. `src/beam_cky_parser.cc` 72cd0e1c...9739, `LinearDesign_linux64.so` 5707cd7d...d330; the files are byte-identical to the Zenodo archive below). The GitHub API is not reachable from the session, so no commit hash is recorded.
**Accessed:** 2026-12-23
**Authority rank:** 3 (reference implementation)

**Key Extracted Points:**

1. **CLI:** `lineardesign [-l LAMBDA] [-c table.csv] [-v]`, protein on stdin (FASTA or one sequence); default lambda 0.0; default human table. `lineardesign` is a python2 wrapper that calls `bin/LinearDesign_2D <lambda> <verbose> <table>`; `linear_design.cpp` multiplies lambda by 100 because energies are integers in units of 0.01 kcal/mol, uppercases the protein, concatenates FASTA lines, rejects characters outside the 20 amino acids and `*` ("invalid protein sequence!"), and `*` maps to the STOP lattice. Output: "mRNA sequence / mRNA structure / mRNA folding free energy: X kcal/mol; mRNA CAI: Y".
2. **Codon table format** (`Codon::Codon`, codon.h, read verbatim): header line skipped, then `codon,aa,fraction`, 64 rows exactly ("Codon frequency file needs to contain 64 codons!"), RNA codons, stop codons under `*`; per amino acid the fractions sum to 1. Row order is free (the file is read into `std::map`), except that `find_max_codon` keeps the **first** row of a tied family, so the oracle writes its tables in the order of the standard genetic code. The `-c / --codonusage` option takes any such file, which is how the oracle feeds it the Kazusa tables.
3. **CAI in the tool (`Codon::calc_cai`, codon.h):** `w_i = f(c)/max_{c' in family(aa(c))} f(c')`; `CAI = 2^( (sum_i log2 w_i) / n )` over **every** codon of the sequence including Met, Trp and stop codons (n = rna length / 3). This differs from Sharp & Li / CodonW (Met, Trp, stops excluded).
4. **Lattice (`coding_wheel.txt`, `read_wheel`):** one line per amino acid, tab-separated groups `first second thirds`, e.g. `Leu: "C U GCUA"` and `"U U GA"`; nodes `(0,0)`, `(1,k)`, `(2,k)` and edges labelled first/second/third nucleotide (a node pair can carry several third-position labels). Leu, Ser, Arg need two groups (2 states per position), all other amino acids one; STOP is `UAA UAG UGA` as `"U A GA"`, `"U G A"`.
5. **Codon weight on edges (`read_wheel_with_weights_log`, network.h):** each edge carries `lambda * ln( f / best )` where `best` is the best (largest) frequency reachable through that node, so the weights telescope along a codon path to `lambda * ln w(c)` (`w(c) = f(c)/f_max(aa)`); the DP score is `-100 x (MFE_in_0.01 + ...)` internally and `result.score / -100` is printed as the "folding free energy" — verified (below) to be the pure MFE, not the objective, also for lambda > 0.
6. **Search:** `BeamCKYParser(lambda, verbose)` has **no beam-size parameter**: the released program is the **exact** left-to-right lattice parser (the `*_beam` function names are the LinearFold-style item types `hairpin/Multi/P/M2/M/C`); the paper's beam mode (b = 500 / 100) is **not in the released source**. Constants (`utility_v.h`): `MAXLOOP 30`, `SINGLE_MAX_LEN 20`, hairpin tri/tetra/hexa special loops compiled in (`-DSPECIAL_HP`); `-DFINAL_CHECK` re-translates the design and asserts it equals the input protein.
7. **Energy functions are not in the source:** `utility_v.h` declares `func1 ... func15` as `extern`, linked from the prebuilt `src/Utils/libraries/LinearDesign_linux64.so` (the Makefile links it; there is no pure-source build). The energy model is therefore known from the paper (point 5 of the paper) and from behaviour, and is **verified against ViennaRNA below**.
8. **Not in the released code:** the 33-bp helix limit and the 5'-leader enumeration of the paper's "Additional design constraints" (no code path; grep for 33 / leader finds nothing).
9. **README worked examples (verbatim; printed with the archive's own codon table, which the oracle does not use — the oracle reruns the same four cases under the Kazusa tables, see `readme` rows):** `echo MNDTEAI | ./lineardesign` -> `AUGAACGAUACGGAGGCGAUC`, `......(((.((....)))))`, `-1.10 kcal/mol; mRNA CAI: 0.695`; `cat testseq | ./lineardesign --lambda 3` -> seq1 (`MPNTLACP`) `AUGCCAAACACCCUGGCAUGCCCC`, `((((((.......)))))).....`, `-6.00`, CAI 0.910; seq2 (`MLDQVNKLKYPEVSLT*`) `AUGCUGGAUCAGGUGAACAAGCUGAAGUACCCAGAGGUGAGCCUGACCUGA`, `.....((.((((((..((...(((.......)))..))..))))))))...`, `-13.50`, CAI 0.979; `echo MNDTEAI | ./lineardesign -l 0.3 --codonusage codon_usage_freq_table_yeast.csv` -> `AUGAAUGAUACGGAAGCGAUC`, `......(((.((....)))))`, `-1.10`, CAI 0.670.
10. **Licence and patent (verbatim):** README: "Baidu Research has filed a patent for the LinearDesign algorithm that lists He Zhang, Liang Zhang, Ziyu Li, Kaibo Liu, Boxiang Liu, and Liang Huang as inventors." `license.txt` inside the Zenodo archive: "The LinearDesign code is freely accessible to all interested parties. It is free for academic, non-profit, and research use, and can be licensed for commercial use. To use this software for the development of a commercial product, including but not limited to software, service, or pharmaceuticals, please contact the lead corresponding author. **Redistribution of the code with or without modification is not permitted without explicit written permission by the lead corresponding author.**" The GitHub tree has no LICENSE file; the Zenodo record 7839739 states licence `other-nc`.

### Zenodo record 7839739 — "LinearDesign" (archive of the same code)

**URL:** https://doi.org/10.5281/zenodo.7839739 (REST `https://zenodo.org/api/records/7839739`, file `LinearDesign-software.zip`, sha256 `7632b67e5ad4eb91a6653497a4bb8c15c50eca314687cb69ae8554eee84728bb`, 169,722 bytes)
**Retrieved by:** `curl`; archive listed with `unzip -l`, `license.txt` read; `beam_cky_parser.cc` and `LinearDesign_linux64.so` hashes equal the GitHub files. **Accessed:** 2026-12-23. **Authority rank:** 3 (software archive; licence text rank 2).
**Key point:** the licence text above; it governs why this repository **does not commit the tool source or binary** (the oracle script downloads, compiles and runs them in a temporary directory and commits only numeric outputs), why it no longer carries the archive's two codon tables either (next section), and why the C# implementation must be written from the paper (Methods + Supplementary pseudocode), not translated from the source.

### Codon-frequency tables — Kazusa Codon Usage Database (CUTG), species=9606 and species=4932

**URL:** https://www.kazusa.or.jp/codon/cgi-bin/showcodon.cgi?species=9606&aa=1&style=N (Homo sapiens [gbpri]) and https://www.kazusa.or.jp/codon/cgi-bin/showcodon.cgi?species=4932&aa=1&style=N (Saccharomyces cerevisiae [gbpln]); database home https://www.kazusa.or.jp/codon/, primary paper Nakamura Y, Gojobori T, Ikemura T (2000) *Nucleic Acids Res* 28:292, https://doi.org/10.1093/nar/28.1.292
**Retrieved by:** the oracle script itself at run time (`urllib`, client name `Seqeron-review/1.0`); the sha256 of each fetched page and of the CSV written from it is recorded in the corpus `meta.codonTables` row together with the access date.
**Accessed:** 2026-12-25
**Authority rank:** 2 (the reference codon-usage database of GenBank-derived CDS counts; its describing paper is rank 1)

**Key Extracted Points (verbatim from the two pages):**

1. **Entries used:** "Homo sapiens [gbpri]: 93487 CDS's (40662582 codons)" and "Saccharomyces cerevisiae [gbpln]: 14411 CDS's (6534504 codons)", both under "Genetic code 1: Standard".
2. **Fields:** "[triplet] [amino acid] [fraction] [frequency: **per thousand**] ([number])". The *fraction* is the share of the codon inside its synonymous family (two decimals as published) — exactly the quantity the tool's CSV column holds, and the quantity `w = f / f_max(family)` is computed from. The oracle stores all three (`freq`, `perThousand`, `count`) per codon.
3. **Human stop family:** UAA 0.30 / UAG 0.24 / UGA 0.47; **yeast:** UAA 0.47 / UAG 0.23 / UGA 0.30 (so UGA is the human and UAA the yeast reference stop codon, `w = 1`).
4. The 64 fractions of each page are **identical** to the fractions of `CodonOptimizer.Human` and `CodonOptimizer.Yeast` of this repository, which cite the same two entries (checked codon by codon in the test `CorpusTable_IsTheKazusaTableOfTheRepositoryPreset`).

**Why these tables (owner decision, 2026-12-25):** the two 64-row tables shipped inside the LinearDesign archive state no provenance (no organism release, no CDS count, no citation anywhere in the archive or the paper), and the archive's licence forbids redistribution of its content. The owner decided to replace them with tables of known open provenance and to regenerate the oracle. Consequences recorded in this file: the `table`, `readme`, `brute`, `design` rows are all recomputed under the Kazusa tables; the published MFE/GC%/U% of Supp. Tables 2-3 are table-independent facts and are unchanged; the published **CAI** column is not table-independent (it was computed with the archive's table) and is now reproduced only to 0.012 (`published.caiPublishedDelta`, worst case gE-WT 0.656 -> 0.668).

### Huang, Zhang, Deng, Zhao, Liu, Hendrix, Mathews (2019), Bioinformatics 35:i295 — "LinearFold: linear-time approximate RNA folding by 5'-to-3' dynamic programming and beam search"

**URL:** https://doi.org/10.1093/bioinformatics/btz375 (PMC6681470)
**Retrieved by:** Europe PMC `fullTextXML`, grepped. **Accessed:** 2026-12-23. **Authority rank:** 1
**Key Extracted Points (verbatim):** "we apply beam search, a popular heuristic to prune the search space, which keeps only the top b highest-scoring (or lowest energy) states for each prefix of the input sequence, resulting in an O(nb log b) time approximate search algorithm"; "Basically, at each step j, we only keep the b top-scoring (lowest-energy) states and prune the other, less promising, ones"; LinearFold-V uses "the thermodynamic free energy model (Mathews et al., 2004) from Vienna RNAfold"; "search error shrinks with beam size, quickly converging to 0 (exact search)"; default b = 100. This is the beam rule LinearDesign "inspired by" (paper point 6); the exact LinearDesign beam bookkeeping is not published beyond Supp. Fig. 3.

### Lorenz et al. (2011), Algorithms Mol Biol 6:26 — ViennaRNA Package 2.0, and ViennaRNA `model.h`

**URLs:** https://doi.org/10.1186/1748-7188-6-26 (PMC3319429, abstract via Europe PMC); https://raw.githubusercontent.com/ViennaRNA/ViennaRNA/master/src/ViennaRNA/model.h
**Accessed:** 2026-12-23. **Authority rank:** 1 (paper abstract), 3 (header)
**Key Extracted Points:** Turner 2004 is the standard energy model of RNAfold; `model.h`: "If [dangles] is set to 0 no stabilizing energies are assigned to bases adjacent to helices in free ends and multiloops (so called dangling ends)"; the default is 2; `special_hp` (tri/tetra/hexaloop bonuses) defaults on. ViennaRNA 2.8.0 (PyPI wheel) with `md.dangles = 0` is the independent MFE engine of the oracle.

### Sharp & Li (1987), Nucleic Acids Res 15:1281 — Codon Adaptation Index

**URL:** https://doi.org/10.1093/nar/15.3.1281 (PMC340524; abstract via Europe PMC; full text not opened)
**Accessed:** 2026-12-23. **Authority rank:** 1 (abstract only)
**Key point:** "The index uses a reference set of highly expressed genes from a species to assess the relative merits of each codon, and a score for a gene is calculated from the frequency of use of all codons in that gene." The geometric-mean formula and `w = f/f_max` are taken from Zhang 2023 eq. 3 (primary for this unit); the Met/Trp/stop exclusion is a Sharp-Li/CodonW convention that the LinearDesign tool does **not** follow (point 3 of the implementation).

### Mauger et al. (2019), PNAS 116:24075 — "mRNA structure regulates protein expression through changes in functional half-life"

**URL:** https://doi.org/10.1073/pnas.1908052116 (PMC6883848; abstract via Europe PMC). **Accessed:** 2026-12-23. **Authority rank:** 1 (abstract)
**Key point (motivation, ref. 5 of Zhang):** "the structure of the CDS regulates protein expression through changes in functional mRNA half-life"; "Unexpectedly, highly expressed mRNAs contained a highly structured coding sequence". Supports the **design goal** (structured CDS), not any formula.

### Repository facts (rank 3, read, not executed)

- `CodonOptimizer.ReduceSecondaryStructure` (`CodonOptimizer.cs:1643-1665`) is a **structure-reducing** heuristic ("a synonymous codon is accepted only when it raises (makes less negative) the window MFE", windows of 40 nt, budget 20,000 folds, `Turner2004Mfe` or `PairCount` scoring): it moves in the **opposite direction** to LinearDesign (which minimises MFE) and works on windows, not on the whole CDS. It is a baseline for "different intent", not for "stability"; the paper's own baseline is conventional codon optimisation (max-CAI; lambda -> infinity; sequence H / gE-Ther).
- `RnaSecondaryStructure.CalculateMinimumFreeEnergy / CalculateMfeStructure` implement ViennaRNA 2.7.2 **d2** Turner 2004 (`RnaSecondaryStructure.cs:972-1000`); there is no dangle-free switch. Public energy primitives exist (`CalculateStemEnergy`, `CalculateHairpinLoopEnergy`, `CalculateInternalLoopEnergy`, `CalculateBulgeLoopEnergy`, `CalculateMultibranchLoopEnergy`, `GetTerminalMismatchEnergy`, `GetDanglingEndEnergy`), which a lattice parser can compose without dangles; the unit must not edit them.
- `CodonOptimizer.CalculateCAI` / `CodonUsageAnalyzer.CalculateCai` never score stop codons and (by default) exclude Met/Trp; the tool's CAI scores both (so those methods are reusable only for the `excludeSingleCodonAminoAcids:false` case without stops); the private `RelativeAdaptiveness` helper of `CodonUsageAnalyzer.cs:448` is not public.

---

## Oracle results (independent of the C# code)

Oracle script: `tools/review/oracles/B32/mrna_codon_struct_oracle.py` -> `tests/Seqeron/Seqeron.Genomics.Tests/TestData/MrnaCodonStruct/mrna_codon_struct_oracle.jsonl.gz` (130 rows, 23.1 kB; `meta`, `table`, `readme`, `brute`, `design`, `published`, `count`). **Which oracle:** both. (1) **The original tool** was built from the downloaded sources exactly as its Makefile does (g++ 13.3.0, `-std=c++11 -Ofast -DFINAL_CHECK -DSPECIAL_HP -fpermissive`, linking the repository's own prebuilt `LinearDesign_linux64.so`) and run on every case **with the Kazusa tables passed to its `-c` option**; neither source nor binary nor the archive's own tables are committed (licence / provenance). (2) **Exact brute force with ViennaRNA 2.8.0** (`md.dangles = 0`, Turner 2004, 37 C): every synonymous coding of 10 tiny proteins folded, objective minimised over all codings.

Numbers below are the 2026-12-25 regeneration under the Kazusa tables (the figures of the first run, under the archive's tables, are in the Change History).

| Check | Result |
|---|---|
| The four README proteins, rerun under the Kazusa human/yeast tables | three of the four (MNDTEAI lambda 0 human, MPNTLACP lambda 3 human, MNDTEAI lambda 0.3 yeast) give **exactly the sequence, structure and MFE the README prints** (-1.1, -6.0, -1.1); their CAI under the Kazusa table is 0.686 / 0.918 / 0.677 instead of the printed 0.695 / 0.910 / 0.670. The fourth (MLDQVNKLKYPEVSLT* lambda 3) changes design: the Kazusa human stop family makes UAG relatively cheaper (w 0.511 vs 0.385), so the tool now ends the design in UAG and reaches MFE **-15.8** (objective -12.902) instead of -13.5; the coding printed in the README scores -12.618 under this table, i.e. worse, which is consistent with both being exact optima of their own tables. **d2 values: -1.4, -6.7, -16.0, -1.1** |
| Brute force, 10 proteins (384 ... 15,552 codings; includes a protein with a stop codon) x 2 tables x lambda in {0, 0.3, 1, 3, 10} = 100 cases | the tool's objective equals the brute-force global minimum in **100/100**; the tool's MFE equals ViennaRNA d0 MFE of its own sequence and the tool's structure equals the ViennaRNA d0 MFE structure in **100/100**; the tool's CAI equals the independent CAI (stop codons included) in **100/100**; 78 cases have a unique optimum and in all 78 the tool's sequence is that optimum; the other 22 have 2-48 tied optima |
| Medium proteins, lambda in {0, 4}, human table: insulin precursor P01308 (110 aa) and GFP P42212 (238 aa) | tool structure = ViennaRNA d0 MFE structure, MFE equal: insulin -247.3 (lambda 0, CAI 0.739) and -200.7 (lambda 4, CAI 0.966, objective -185.6684); GFP -429.4 (CAI 0.757) and -378.7 (lambda 4, CAI 0.921, objective -300.6617). Baselines (same d0 model): max-CAI coding MFE -138.7 (insulin), -221.8 (GFP); best of 300 random codings -123.8 and -192.1; ratio MFE(lambda 0)/MFE(max-CAI) = 1.78 (insulin), 1.94 (GFP) — same order as the paper's "1.8 times lower". |
| Published designs, 16 sequences of the paper's Supplementary Information (spike a-h and BNT, 3,819 nt; gE A-E, Ther, WT, 1,869 nt) | **ViennaRNA 2.8.0 d0 reproduces the published MFE of 15/16 sequences exactly** (e.g. a: -2287.3, h: -1244.4, BNT -1220.1, gE-A -1145.6, gE-WT -485.7); GC% and U% for 14 of the 15 sequences that have a table row (Sequence F: GC 54.6 vs published 54.7; BNT has no table row). The published **CAI** column was computed with the archive's table and is reproduced by the Kazusa human table to **0.012** (all 16 differ upward; worst gE-WT 0.656 -> 0.668, best 0.002; field `caiPublishedDelta`). **Divergence (MFE):** gE-C published -932.3, ViennaRNA 2.8.0 d0 gives -928.0 (paper used 2.4.14; recorded, not explained). The **default d2 model gives different numbers** (a: -2393.2, BNT -1332.9, gE-A -1193.1), so the published MFEs are dangle-free. **Provenance of the sequences in this regeneration:** `static-content.springer.com` answered HTTP 503 on every attempt on 2026-12-25, so the 16 sequences and their published columns were carried over from the previous corpus and each sequence verified against the sha256 recorded with it (field `sequencesCarriedOver = true`; the supplementary PDF sha256 of the 2026-12-23 download is kept). |
| Number of codings | spike 1,273 aa: log10 = 631.896 without and **632.373 with a stop codon = 2.36 x 10^632**, matching the paper's "approximately 2.4 x 10^632" (so the paper counts the stop codon). |
| Spike exact design | **not run**: the exact tool exceeds the memory available in this session (killed by the kernel); the paper reports 10.7 min for the exact MFE-only spike design on a 377 GB machine. Recorded as unreachable here (hand-off item for a large machine, not needed for correctness). |

**Conclusions used by the spec:** (i) the energy model of LinearDesign = ViennaRNA Turner 2004 with `dangles = 0` (paper statement + 100 + 4 + 15 agreeing cases); (ii) the exact search of the tool is a true global optimum on every brute-forceable case; (iii) objective = MFE - lambda * sum ln w with `ln` natural logarithm and `w` over all codons; (iv) the printed "free energy" is the pure MFE.

---

## Hand computations (written out; each confirmed by the tool or the oracle)

- **D1 number of codings.** Degeneracy under the standard genetic code (NCBI table 1): A4 C2 D2 E2 F2 G4 H2 I3 K2 L6 M1 N2 P4 Q2 R6 S6 T4 V4 W1 Y2, stop 3. MNDTEAI: 1 x 2 x 2 x 4 x 2 x 4 x 3 = **384** (the oracle's smallest brute-force case has `codings` = 384). For the spike (1,273 aa) the product is 10^631.896 without and 10^632.373 = 2.36 x 10^632 with the stop codon (oracle `count`), the paper's "2.4 x 10^632".
- **D2 relative adaptiveness and CAI of the first README protein (human table = Kazusa 9606).** Sequence AUGAACGAUACGGAGGCGAUC = AUG AAC GAU ACG GAG GCG AUC. `w = f/f_max(aa)`: Met 1.00/1.00 = 1; Asn AAC 0.53/0.53 = 1; Asp GAU 0.46/0.54 = 0.85185; Thr ACG 0.11/0.36 = 0.30556; Glu GAG 0.58/0.58 = 1; Ala GCG 0.11/0.40 = 0.275; Ile AUC 0.47/0.47 = 1. `sum ln w = ln 0.85185 + ln 0.30556 + ln 0.275 = -0.16034 - 1.18573 - 1.29098 = -2.63695`; `CAI = exp(-2.63695/7) = 0.6861` -> **0.686**, the value the tool prints for this sequence under this table (oracle `readme` row 0). The README's own printed CAI for it is 0.695, computed with the archive's table (Thr ACG 0.12/0.36, Asn AAC 0.54, Ile AUC 0.48).
- **D3 single-family objective, structure-free.** For `MK` (6 nt) no stack of two pairs fits (a stack needs at least 2 + 3 + 2 = 7 nt) and an isolated pair closing a 3-4 nt hairpin costs energy; ViennaRNA 2.8.0 d0 gives MFE = 0 for **all 4,096 six-nucleotide sequences** (every pair of codons; checked in this session), hence MFE = 0 for every 2-residue coding and the objective is `-lambda * ln w(codon_K)`. Human Lys (Kazusa 9606): AAA 0.43, AAG 0.57, so `ln w(AAA) = ln(0.43/0.57) = -0.28185`, `ln w(AAG) = 0`. Objective(AAA) = +0.28185 lambda, objective(AAG) = 0: **lambda > 0 -> AUGAAG, lambda = 0 -> tie (both), lambda < 0 -> AUGAAA** (lambda = -1: CAI = sqrt(0.75439) = 0.869 for AUGAAA). Confirmed by running the tool (lambda 1 -> `AUGAAG` CAI 1.000; lambda 0 -> `AUGAAG` (tie broken by the tool); lambda -1 -> `AUGAAA`; `MK*` lambda 1 -> `AUGAAGUGA`: stop UGA has w = 0.47/0.47 = 1). Stop family (human): UAA 0.30, UAG 0.24, UGA 0.47, so `ln w(UAA) = ln(0.30/0.47) = -0.44895`, `ln w(UAG) = ln(0.24/0.47) = -0.67209`, `ln w(UGA) = 0`.
- **D4 lambda scaling of the lattice weights.** The tool's edge weights telescope to `lambda * ln w(c)` per codon (reference implementation point 5), i.e. the objective is `MFE - lambda * sum ln w` with `ln` natural (paper eq. 5: "log"; the tool's `calc_cai` uses `log2`/`exp2`, the same CAI value) and with the energy in kcal/mol.

---

## Documented Corner Cases and Failure Modes

### From Zhang 2023 and the reference implementation

1. **lambda = 0** is MFE-only; **lambda -> infinity** gives the max-CAI (codon-optimised) design; **lambda < 0** is meaningful (Extended Data Fig. 4: lambda in (-inf, 0]) and favours rare codons.
2. **Ties:** many codings can share the optimum (2-48 in the oracle) and the tool returns one of them arbitrarily; only the objective value (and, when the optimum is unique, the sequence) is defined.
3. **Stop codon:** `*` is a legal residue in the tool (STOP lattice `UAA/UAG/UGA` with the table's stop frequencies); without `*` the design has no stop codon (published designs "stop codons not included"; the experiments add `UAAUAG` or `UGA`).
4. **Invalid protein character** (anything outside the 20 amino acids and `*` after upper-casing, including `X`, `B`, `Z`, `U`; lower case itself is accepted): the tool prints "invalid protein sequence!" and skips the sequence.
5. **Codon table must contain exactly 64 codons**; otherwise the tool exits.
6. **Dangling ends are not scored** (paper and oracle), so MFEs of this unit are not comparable with default `RNAfold` / `CalculateMinimumFreeEnergy` values (d2).
7. **Non-product codon sets** (Leu, Ser, Arg) need two DFA states per position; Met and Trp are single-codon (w = 1, `ln w = 0`).
8. **Beam search is approximate:** objective(beam) >= objective(exact) (it can only lose optimality; Supp. Fig. 9 "search error"); the gap shrinks with b.
9. **Secondary-structure side constraints of the paper** (5' leader unpaired, no helix of 33 or more bp) are post/side constraints, not part of the core objective, and are absent from the released code.
10. **Minimum hairpin loop 3, MAXLOOP 30, special tri/tetra/hexaloops** follow the Vienna model of the oracle.

---

## Test Datasets

### Dataset: LinearDesign oracle corpus

**Source:** `tools/review/oracles/B32/mrna_codon_struct_oracle.py` (above). Row kinds: `meta` (tool/ViennaRNA versions, sha256 of every downloaded file, `codonTables` provenance block), `table` x2 (`human`, `yeast`: 64 `{codon, aa, freq, w, perThousand, count}` each, from the Kazusa entries 9606 / 4932), `readme` x4, `brute` x100 (protein, lambda, table, `codings`, `bruteObjective`, `bruteArgmin` (up to 8), `bruteArgminCount`, `bruteBestMfe`, tool output and flags), `design` x4 (insulin, GFP, lambda 0 and 4, with tool design, ViennaRNA d0/d2 MFE and baselines), `published` x16 (sequence, published MFE/CAI/GC/U, recomputed values), `count` x3.

| Parameter | Value |
|-----------|-------|
| Tiny proteins | MNDTEAI, MPNTLACP, MGRSLVW, MKCRQLY, MSSLLRD, MAGCHRT, MFPLRSK, MTVGAPLN, MQWDRSYE, MHCRLAGK* (the first two from the tool's README; the others fixed lists chosen so that each has at most 250,000 codings) |
| lambda grid | 0, 0.3, 1, 3, 10 |
| Tables | Kazusa Codon Usage Database species=9606 (`human`) and species=4932 (`yeast`), per-family fractions as published, written in the tool's CSV format and passed to its `-c` option |
| Energy model | ViennaRNA 2.8.0, Turner 2004, `dangles = 0`, 37 C |
| Tolerances | MFE in 0.01 kcal/mol steps (compare after rounding to 2 decimals); objective within 1e-4 kcal/mol (the tool stores weights as floats) |

---

## Assumptions

Every item below is behaviour not fixed by an authoritative source. Heuristic parts are ASSUMPTIONS by the brief.

1. **ASSUMPTION: A1 Beam rule.** The released tool is exact only; the paper gives the beam only as pseudocode (Supp. Fig. 3-4: prune `(P,.,j)` and `(S,.,j)` items to the top b by prefix-plus-item score) and "inspired by LinearFold". The C# beam follows that pseudocode; its default (`beamSize = null` = exact) and its tie-breaking are the unit's choice. Only the invariants objective(beam) >= objective(exact) and beam = exact when b >= the number of live items are testable; b = 500 / 1.2% gap are not reproducible here.
2. **ASSUMPTION: A2 Dangle-free energies from the repo primitives.** The oracle energy is ViennaRNA d0. The repo has no d0 mode; the unit composes `RnaSecondaryStructure` primitives without terminal-mismatch/dangle terms. That this equals ViennaRNA d0 on every oracle case (100 + 4 + 15 published MFEs) is a **test result to be demonstrated**, not a given; if a primitive differs from ViennaRNA d0 in a corner (e.g. coaxial terms, special hairpins) the oracle decides.
3. **ASSUMPTION: A3 Internal stop codon.** The tool accepts `*` anywhere; this API accepts `*` only as the last residue (an internal stop is an `ArgumentException`), because a CDS with an internal stop is not a coding design.
4. **ASSUMPTION: A4 lambda = +infinity** is accepted as a symbol (paper "lambda = infinity"): the lexicographic optimum (max sum ln w first, then MFE among max-CAI codings). The tool takes only finite lambda. NaN and -infinity throw `ArgumentOutOfRangeException`.
5. **ASSUMPTION: A5 Result CAI convention** follows the tool (all codons incl. Met/Trp/stop, geometric mean), which differs from `CodonOptimizer.CalculateCAI`'s defaults; the property `Objective` does not depend on this convention (`ln 1 = 0`).
6. **ASSUMPTION: A6 5'-leader option.** The paper's "design, enumerate and concatenate" leader step (first 15 nt) is described well enough to implement as an optional parameter; its choice among equal-unpaired leaders (ties) and the refold energy model (d0 here, paper used RNAfold) are not specified.
7. **BLOCKED (not an assumption, not implemented): the 33-bp helix limit.** The paper states the constraint but not how it enters the DP or how helix length is counted (contiguous stack? with bulges?); no source was found (not in the released code). Listed for `docs/Validation/LIMITATIONS.md`.
8. **ASSUMPTION: A7 Codon table semantics.** A table gives per-codon frequencies; `w` is taken within synonymous families of the genetic code (standard code only; other genetic codes are listed as a paper capability but not covered by any oracle and not implemented in the first version). Stop codons form a family (table rows `*`). A family absent from the table is an error, not a silent skip.
9. **A8 Provenance of the tables — RESOLVED 2026-12-25, no longer an assumption.** The corpus tables are the Kazusa Codon Usage Database entries species=9606 and species=4932 (URL, entry header, access date and page/CSV sha256 in `meta.codonTables`), and their 64 fractions are asserted codon by codon to equal `CodonOptimizer.Human` / `CodonOptimizer.Yeast`, which cite the same two entries. Tests still build `CodonUsageTable` from the corpus rows. What the corpus no longer contains, and no test asserts, is the archive's own table: the printed CAIs of the tool's README and the CAI column of Supp. Tables 2-3 are therefore reproduced only to 0.012 (`published.caiPublishedDelta`), and the MFE/GC%/U% columns, which do not depend on a codon table, remain exact.

Legal flag for the owner (not a technical assumption): the algorithm is the subject of a patent filing (README declaration) and the code licence is non-commercial with no redistribution; a clean-room implementation from the paper is academic/research use only and may need a licence for commercial use. Listed as a request. The second half of that flag — the archive's two codon tables being committed as data without stated provenance — was answered by the owner on 2026-12-25 and is implemented (Kazusa section above).

---

## Recommendations for Test Coverage

1. **MUST Test:** the objective `MFE_d0 - lambda * sum ln w` equals the brute-force global optimum on all 100 brute cases (and the returned sequence translates to the protein, the returned MFE/structure equal the oracle's ViennaRNA d0 values) — Evidence: Zhang eq. 5/6; oracle `brute`.
2. **MUST Test:** the four README proteins rerun under the Kazusa tables (sequence, structure, MFE, CAI of the tool's design; and that the exact optimum is not worse than the coding printed in the README) — Evidence: oracle `readme`.
3. **MUST Test:** the dangle-free energy of the 16 published designs equals the published MFE (15 exact; gE-C documented divergence), and the d2 value differs — Evidence: Supp. Tables 2-3; oracle `published`.
4. **MUST Test:** CAI of the 16 published sequences with the Kazusa human table (3 decimals against the oracle; within 0.012 of the published CAI, which used the archive's table) and the `Objective` additivity (sum ln w) — Evidence: Zhang eq. 3/5; oracle `published`, `table`.
4a. **MUST Test (added 2026-12-25):** provenance of the two corpus tables — all 64 fractions of `table.human` / `table.yeast` equal `CodonOptimizer.Human` / `CodonOptimizer.Yeast`, the presets that cite the same two Kazusa entries — Evidence: Kazusa section; oracle `table`, `meta.codonTables`.
5. **MUST Test:** lambda semantics: lambda = 0 minimises MFE; large lambda drives CAI to 1; MFE is non-increasing in decreasing lambda (Pareto frontier) — Evidence: Fig. 3b-c; oracle `brute`.
6. **MUST Test:** number of codings 2.4 x 10^632 for the spike with stop — Evidence: Zhang main text; oracle `count`.
7. **MUST Test:** the design translates back to the input protein for every case and respects the genetic code (`FINAL_CHECK` of the tool) — Evidence: reference implementation.
8. **SHOULD Test:** medium proteins (insulin, GFP): d0 MFE equals the oracle, and the joint optimum is below the max-CAI coding and the best of 300 random codings (and below `CodonOptimizer.ReduceSecondaryStructure` output scored in the same model) — Evidence: exactness theorem; oracle `design`.
9. **SHOULD Test:** beam objective >= exact objective, and equals it for b large — Evidence: LinearFold/Supp. Fig. 9; A1.
10. **SHOULD Test:** tie handling (compare objective, not sequence, when `bruteArgminCount > 1`); unique optimum -> same sequence.
11. **SHOULD Test:** input contract (null/empty/invalid character/internal `*`/non-finite lambda/incomplete table), lower case accepted.
12. **COULD Test:** negative lambda (favours rare codons), lambda = +infinity (A4), yeast table lowers CAI at lambda 0 (Fig. 3, Extended Data Fig. 4b), cancellation token.

---

## References

1. Zhang H, Zhang L, Lin A, et al. (2023). Algorithm for optimized mRNA design improves stability and immunogenicity. Nature 621:396-403. https://doi.org/10.1038/s41586-023-06127-z
2. Zhang et al. (2023). Supplementary Information. https://static-content.springer.com/esm/art%3A10.1038%2Fs41586-023-06127-z/MediaObjects/41586_2023_6127_MOESM1_ESM.pdf
3. LinearDesign source code. https://github.com/LinearDesignSoftware/LinearDesign ; archive https://doi.org/10.5281/zenodo.7839739
4. Huang L, Zhang H, Deng D, Zhao K, Liu K, Hendrix DA, Mathews DH (2019). LinearFold: linear-time approximate RNA folding by 5'-to-3' dynamic programming and beam search. Bioinformatics 35:i295-i304. https://doi.org/10.1093/bioinformatics/btz375
5. Lorenz R, et al. (2011). ViennaRNA Package 2.0. Algorithms Mol Biol 6:26. https://doi.org/10.1186/1748-7188-6-26 ; `model.h` https://raw.githubusercontent.com/ViennaRNA/ViennaRNA/master/src/ViennaRNA/model.h
6. Mathews et al. (2004), the Turner 2004 nearest-neighbour parameter set ("Mathews et al., 2004" in LinearFold, Methods); cited by LinearFold and by the repository's `TurnerModel`; not opened here.
7. Sharp PM, Li WH (1987). The codon adaptation index. Nucleic Acids Res 15:1281-1295. https://doi.org/10.1093/nar/15.3.1281
8. Mauger DM, Cabral BJ, Presnyak V, et al. (2019). mRNA structure regulates protein expression through changes in functional half-life. PNAS 116:24075-24083. https://doi.org/10.1073/pnas.1908052116
9. Nakamura Y, Gojobori T, Ikemura T (2000). Codon usage tabulated from international DNA sequence databases: status for the year 2000. Nucleic Acids Res 28:292. https://doi.org/10.1093/nar/28.1.292 ; database https://www.kazusa.or.jp/codon/ (entries species=9606 and species=4932 — the codon-frequency tables of this unit's oracle).
10. Bar-Hillel et al. 1961 (cited by Zhang as ref. 19; not opened).
11. Terai et al., CDSfold (cited by Zhang as ref. 23; not opened).

**Unreachable / not opened:** the exact C++ energy functions (binary `.so` only), Mathews 2004, Terai (CDSfold), Bar-Hillel 1961, Sharp & Li full text. Tried: raw.githubusercontent.com, GitHub API (blocked for this session), Zenodo, Europe PMC. The paper's beam implementation (b = 500) is not in the released code.

---

## Change History

- **2026-12-23**: Initial documentation (phase U1-U3 of MRNA-CODON-STRUCT-001).
- **2026-12-25 (owner decision, audit round 1 item "kaz")**: the two 64-row codon-frequency tables that the oracle took from the LinearDesign archive (provenance not stated there, redistribution forbidden) were **replaced by the Kazusa Codon Usage Database entries species=9606 and species=4932** and the whole corpus regenerated with the tool run under them (new source section "Codon-frequency tables"; new `meta.codonTables` provenance block; `table` rows gained `perThousand` and `count`; `readme` rows now carry both the README's printed values and the tool's output under the Kazusa table; `published` rows gained `caiPublishedDelta`). Numbers that changed against the 2026-12-23 run, all of them table-dependent: unique brute-force optima 82 -> 78 (tied 18 -> 22); README CAIs 0.695/0.910/0.979/0.670 -> 0.686/0.918/0.945/0.677 (the third design now ends in UAG and reaches -15.8 instead of -13.5); insulin max-CAI baseline MFE -164.8 -> -138.7 and ratio 1.50 -> 1.78; GFP max-CAI -238.9 -> -221.8, ratio 1.80 -> 1.94, lambda-4 MFE -374.2 -> -378.7; insulin CAI at lambda 0 0.734 -> 0.739, GFP 0.753 -> 0.757; insulin lambda-4 objective -185.6369 -> -185.6684, GFP -297.1293 -> -300.6617; hand values D2 (-2.54994 -> -2.63695, CAI 0.695 -> 0.686) and D3 (ln w(AAA) -0.32277 -> -0.28185, CAI 0.851 -> 0.869, stop family ln w(UAA) -0.61904 -> -0.44895). Unchanged: every published MFE, GC% and U%; the codings counts; the tool's exactness (100/100). A8 is resolved. The supplementary PDF host answered 503 throughout, so the 16 published sequences were carried over from the previous corpus against their recorded sha256 (`sequencesCarriedOver`).
