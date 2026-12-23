# Evidence Artifact: MRNA-LINKER-001

**Test Unit ID:** MRNA-LINKER-001
**Algorithm:** Epitope linker/spacer library and polyepitope ("string-of-beads") junction assembly for mRNA vaccine constructs
**Date Collected:** 2026-12-23
**Status:** research-grade, alpha, not for clinical or diagnostic use

---

## Online Sources

### 1. Schubert & Kohlbacher (2016), Genome Medicine 8:9 — "Designing string-of-beads vaccines with optimal spacers"

**URL:** https://genomemedicine.biomedcentral.com/articles/10.1186/s13073-016-0263-6 (DOI 10.1186/s13073-016-0263-6)
**Retrieved by:** curl (`Seqeron-review/1.0`) of the Springer/BMC open full text; HTML stripped and read. (The DOI in the checklist-style recollection `s13073-016-0364-2` is a different article; the correct DOI was resolved through the Crossref works API.)
**Accessed:** 2026-12-23
**Authority rank:** 1 (primary paper)

**Key Extracted Points (verbatim or close paraphrase of the retrieved text):**

1. **Problem statement:** "String-of-beads polypeptides allow convenient delivery of epitope-based vaccines. ... constituent epitopes need to be recovered while avoiding neo-epitopes from epitope junctions. Spacers between epitopes are employed to ensure this."
2. **Design space:** the SBV "will contain all epitopes, but the ordering of the epitopes, as well as the length and sequence of the N - 1 spacers between these epitopes, is variable" (N epitopes give N-1 spacers).
3. **Neo-epitopes at junctions:** potential neo-epitopes "spanning the connected epitopes e_i, e_j and their spacer s_ij" are the thing to minimise; the paper predicts them with 9-mer SYFPEITHI windows (score >= 20 default) over the concatenation S := e_i s_ij e_j.
4. **AAY is the "commonly used fixed spacer":** "a commonly used spacer (AAY) [16, 30, 31]"; fixed-AAY constructs reach average junction cleavage score 0.73 +/- 0.53 vs 1.74 +/- 0.63 for optimised spacers; recovery 62.7 % vs 78.3 % vs 15.4 % (no spacer).
5. **Cleavage threshold:** a junction is cleaved/an epitope "recovered" when "its preceding and succeeding cleavage sites were likely to be cleaved, as predicted by PCM (i.e. PCM score > 0.0)".
6. **Experimentally used spacers analysed (Levy et al. melanoma polypeptide):** "a natively derived spacer sequence (RKSY(L)) as well as experimentally derived spacers (AAY and ALL/SSL)".
7. **Published designed construct (Fig. 2 legend):** "optimal round trip leading to an SBV of KLLEEVLLL-HDH-ALADGVQKV-HH-SVASTTTGV" — three 9-mer epitopes, spacers HDH (3 aa) and HH (2 aa). Used as worked example (Dataset A).
8. **Spacer length range:** designed spacers of length 0..K, K = 6 (default `-k` max length 6 in OptiVac README); optimal length averaged 3.23 +/- 0.50 aa. Spacer length 0 (no spacer) is a legal design.
9. Spacer design is a cleavage-PSSM (Donnes & Kohlbacher) plus immunogenicity (SYFPEITHI) optimisation; it needs predictors that are NOT part of this unit (see Assumptions: scope).

### 2. pVACtools / pVACvector — reference implementation source and docs

**URLs (all opened with curl, `Seqeron-review/1.0`):**
- https://raw.githubusercontent.com/griffithlab/pVACtools/master/pvactools/lib/run_argument_parser.py (`--spacers` argument)
- https://raw.githubusercontent.com/griffithlab/pVACtools/master/pvactools/tools/pvacvector/run.py (junction/graph/output assembly)
- https://raw.githubusercontent.com/griffithlab/pVACtools/master/docs/pvacvector/run.rst (documentation)
**Accessed:** 2026-12-23
**Authority rank:** 3 (reference implementation) / 2 (its documentation). Pinned commit not retrievable (GitHub API blocked); `master` as of the access date.

**Key Extracted Points:**

1. **Default spacer list (source):** `default="None,AAY,HHHH,GGS,GPGPG,HHAA,AAL,HH,HHC,HHH,HHHD,HHL,HHHC"`; help: "Include None to test junctions without spacers. Peptide combinations will be tested with each spacer in the order specified."
2. **Docs:** "The default spacer amino acid sequences are 'None', 'AAY', 'HHHH', 'GGS', 'GPGPG', 'HHAA', 'AAL', 'HH', 'HHC', 'HHH', 'HHHD', 'HHL', 'HHHC'. Peptide junctions are tested with each spacer in the order that they are specified. If a tested spacer results in a valid junction without any well-binding junction epitopes, that junction will not be tested with any other spacers ... If a tested spacer ... doesn't yield a valid junction ... the junction is tested with the next spacer in the input list."
3. **Assembly rule (run.py `names` loop):** a result is the ordered list of peptide names with the chosen spacer string inserted between each adjacent pair (spacer "None" is skipped, i.e. contributes the empty string); output is peptides and spacers concatenated; peptides may be clipped by `left_partner_trim/right_partner_trim` (out of scope here).
4. **Junction = peptide | left_clip | spacer | right_clip | peptide**; junction epitopes are the windows that span the spacer and both partners (`junctions.tsv` columns left_peptide, left_partner_clip, spacer, right_partner_clip, right_peptide).
5. Defaults of related options: `--max-clip-length 3`, `--allow-n-peptide-exclusion 2`.

### 3. Chen, Zaro, Shen (2013), Adv Drug Deliv Rev 65(10):1357 — "Fusion protein linkers: property, design and functionality"

**URL:** https://pmc.ncbi.nlm.nih.gov/articles/PMC3726540/ (DOI 10.1016/j.addr.2012.09.039)
**Retrieved by:** curl of the PMC full text, HTML stripped. **Accessed:** 2026-12-23 **Authority rank:** 2 (review)

**Key Extracted Points:**

1. **Three classes:** "flexible linkers, rigid linkers, and in vivo cleavable linkers" (Table 2).
2. **Flexible:** "composed of small, non-polar (e.g. Gly) or polar (e.g. Ser or Thr) amino acids" ... "The most commonly used flexible linkers have sequences consisting primarily of stretches of Gly and Ser residues ('GS' linker). An example of the most widely used flexible linker has the sequence of (Gly-Gly-Gly-Gly-Ser)n. By adjusting the copy number 'n', the length of this GS linker can be optimized".
3. **Rigid (Arai 2001):** "An empirical rigid linker with the sequence of A(EAAAK)nA (n = 2-5) was first designed by Arai et al. [Protein Eng 2001;14:529-532, doi 10.1093/protein/14.8.529]. The linker displayed alpha-helical conformation, which was stabilized by the Glu-Lys+ salt bridges." Also "(EAAAK)n" in Table 3 and Pro-rich "(XP)n" rigid linkers.
4. Table 2: flexible examples "(GGGGS)n, (G)n"; rigid "(EAAAK)n, (XP)n".
5. Context caveat: Chen's linkers are for protein-domain fusion, not T-cell epitope processing; their use between epitopes is a design choice documented by vaccine papers (below), not by Chen.

### 4. Aguilar-Gurrieri et al. (2023), Cancer Immunol Immunother — "Alanine-based spacers promote an efficient antigen processing and presentation in neoantigen polypeptide vaccines"

**URL:** https://link.springer.com/article/10.1007/s00262-023-03409-3 (DOI 10.1007/s00262-023-03409-3)
**Retrieved by:** curl of the Springer open full text, stripped. **Accessed:** 2026-12-23 **Authority rank:** 1 (primary, experimental)

**Key Extracted Points:**

1. "spacers used to generate epitope concatenates have a large impact on the efficiency of neoantigen processing and presentation by MHC-I molecules ... linkers based on alanine residues promote a more efficient peptide presentation than the commonly used GGGS linker."
2. Five spacers tested, "peptides in each construct were linked by the same spacer": AAA (GCTGCTGCC), AAL (GCTGCCCTG), ADL (GCTGACCTG), A (GCC), GGGS (GGAGGCGGCTCT). Spacer choice "based on cleavage preferences by the immunoproteasome and ERAP proteins".
3. Cites Velders 2001 as showing that a linker flanking antigens in one DNA molecule improved MHC-I presentation and protection; mentions "short and flexible spacers rich in glycine and serine as well as protease cleavage sites".
4. Gives an experimental DNA encoding for each linker (usable as codon-level cross-check for the mRNA stage; not needed by this unit's peptide API).

### 5. Secondary / review sources (rank 4; never the sole basis of a value)

- **Brinkman, Xu, Kast (2007) Vaccine, PMC1885421** (opened via WebFetch): epitopes added "with Ala-Ala-Tyr (AAY) as an optimal spacer for proteosomal cleavage" and AAY "has been shown to increase epitope processing resulting in higher CTL precursors", citing Velders 2001. Confirms AAY = proteasomal-cleavage spacer (secondary citation chain).
- **Invencao et al. (2021) Hum Vaccin Immunother 17:3855, PMC8506811** (opened via WebFetch, Table 2): GPGPG "promotes the disruption of junctional epitopes ... restoring immunogenicity" (placed between MHC-II epitopes); EAAAK "a helical linker to control the distance and reduce the interference between the domains"; ALL and SSL "are expected to direct the cleavage to the C-terminus of the preceding peptide". Only first 100 000 characters of the page were read.

---

## Sources that could NOT be opened (listed, not cited as read)

| Source | Tried | Result | Affected part |
|---|---|---|---|
| Velders et al. 2001, J Immunol 166:5366 (KK/AAY flanking spacers) | journals.aai.org, jimmunol.org, doi.org/10.4049/jimmunol.166.9.5366 (curl); WebSearch | HTTP 403 Cloudflare "Just a moment"; abstract only via search snippet | Provenance of **KK**; primary evidence that defined flanking spacers improve protection (known only through Brinkman 2007 and Aguilar-Gurrieri 2023 citations) |
| Livingston et al. 2002, J Immunol 168:5499 (GPGPG) and Livingston 2001 Vaccine 19:4652 (AAY) | journals.aai.org, jimmunol.org, doi.org, sciencedirect (curl) | 403 / robot check; WebSearch snippet only (abstract: GPGPG spacer restored immunogenicity of all four HTL epitopes) | Primary source of **GPGPG** and the **AAY** origin; library entries cite pVACvector + review instead |
| Arai et al. 2001, Protein Eng 14:529 (rigid linker) | academic.oup.com, doi.org (curl) | 403 | Sequence A(EAAAK)nA taken from Chen 2013 (rank 2) quotation of Arai |
| Any source for **KK** as a proteasome/cathepsin linker and for **HEYGAGVV** | WebSearch (several phrasings), PMC review tables | No opened document defines either; KK appears only as a spacer used inconsistently in SARS-CoV-2 in-silico design papers (search snippets, unopened); HEYGAGVV found nowhere | **BLOCKED**: KK and HEYGAGVV are NOT placed in the library; owner hand-off (see Open Items) |
| Dönnes & Kohlbacher 2005 PCM matrix / ProteaSMM / SYFPEITHI matrices | not attempted (out of scope: predictors) | — | Scoring of spacers is out of scope of this unit |

---

## Documented Corner Cases and Failure Modes

### From Schubert & Kohlbacher (2016)
1. **No spacer is a valid design** (k = 0) and a baseline (cleavage score -0.85 +/- 1.09, 15.4 % recovery).
2. **Junction neo-epitopes** arise only in windows spanning the spacer/epitope boundary; windows entirely inside one epitope are native.
3. N epitopes need exactly N-1 spacers; ordering is a separate (TSP) problem (MRNA-EPITOPE-ORDER-001).

### From pVACvector
4. **"None"** denotes the empty spacer in the ordered candidate list; candidates are tried in list order and the first valid one wins.
5. Spacer strings are plain one-letter amino-acid strings (HHHD, GPGPG ...).

### From Chen 2013
6. (EAAAK)n/A(EAAAK)nA repeat count n is a free parameter; Arai n = 2-5; GS linker length is tuned via n.

---

## Test Datasets

### Dataset A: Schubert & Kohlbacher Fig. 2 construct

**Source:** Source 1 point 7; recomputed by `tools/review/oracles/B32/mrna_linker_oracle.py` (pure string arithmetic, independent of C#).

| Parameter | Value |
|---|---|
| Epitopes | KLLEEVLLL, ALADGVQKV, SVASTTTGV |
| Spacers | HDH, HH |
| Construct | KLLEEVLLLHDHALADGVQKVHHSVASTTTGV (length 32) |
| Epitope spans (0-based, end-excl.) | [0,9) [12,21) [23,32) |
| Linker spans | [9,12) [21,23) |
| Without spacers | KLLEEVLLLALADGVQKVSVASTTTGV (27) |
| Junction k-mers, first junction (KLLEEVLLL+HDH+ALADGVQKV, length 21) | k=8: 10; k=9: 11; k=10: 12; k=11: 11 (hand check: windows 21-k+1 minus those fully inside an epitope: k=9 -> 13-2 = 11) |
| 9-mer junction windows, first junction | LLEEVLLLH, LEEVLLLHD, EEVLLLHDH, EVLLLHDHA, VLLLHDHAL, LLLHDHALA, LLHDHALAD, LHDHALADG, HDHALADGV, DHALADGVQ, HALADGVQK |

### Dataset B: pVACvector default spacer list (ordered)

**Source:** Source 2 point 1, parsed at run time by the oracle from `run_argument_parser.py`.

None, AAY, HHHH, GGS, GPGPG, HHAA, AAL, HH, HHC, HHH, HHHD, HHL, HHHC (13 entries, first = no spacer).

### Dataset C: Chen/Arai linker families

| Family | Formula | Values |
|---|---|---|
| GS flexible | (GGGGS)n | n=1 GGGGS; n=2 GGGGSGGGGS; n=3 GGGGSGGGGSGGGGS |
| Rigid | A(EAAAK)nA, n=2..5 | AEAAAKEAAAKA (12); n=3 AEAAAKEAAAKEAAAKA (17); n=4 AEAAAKEAAAKEAAAKEAAAKA (22); n=5 AEAAAKEAAAKEAAAKEAAAKEAAAKA (27) |

### Dataset D: Linker catalogue (each entry with the opened source that supports it)

| Linker | Class | Opened source |
|---|---|---|
| GS (Gly-Ser unit) / GGGGS, (GGGGS)n | Flexible | Chen 2013 |
| GGS | Flexible | pVACvector default list |
| GGGS | Flexible | Aguilar-Gurrieri 2023 |
| GPGPG | HelperEpitopeSpacer (disrupts junctional epitopes, MHC-II) | pVACvector list; Invencao 2021 (secondary) |
| EAAAK, A(EAAAK)nA | Rigid | Chen 2013 (Arai 2001 via Chen) |
| AAY | Cleavage-directing (proteasomal C-terminal cleavage) | Schubert 2016; pVACvector; Brinkman 2007 |
| AAA, AAL, ADL, A | Cleavage-directing (alanine based) | Aguilar-Gurrieri 2023 (AAL also pVACvector) |
| ALL, SSL | Cleavage-directing | Schubert 2016 (Levy et al. spacers); Invencao 2021 |
| HH, HDH | Designed (optimised) spacers | Schubert 2016 Fig. 2 |
| HHHH, HHAA, HHC, HHH, HHHD, HHL, HHHC | Histidine-containing candidates | pVACvector default list |
| KK, HEYGAGVV | — | **BLOCKED, not in library** |

---

## Assumptions

1. **ASSUMPTION: Scope = catalogue + deterministic assembly + junction-window enumeration.** Spacer optimisation (cleavage PSSM, SYFPEITHI/NetMHC immunogenicity, TSP ordering) needs predictors owned by other units (MHC-WEIGHTS, MRNA-EPITOPE-ORDER); not implemented here. Documented limitation, not an invented algorithm.
2. **ASSUMPTION: Class labels for pVACvector candidates.** pVACvector gives no class for HHHH, HHAA, HHC, HHH, HHHD, HHL, HHHC; they are labelled `Candidate` ("tested spacer candidate"), not asserted to be flexible or cleavable. Only labels stated by an opened source are used for the others.
3. **ASSUMPTION: GS as a linker unit.** "GS" is taken as the Gly-Ser family of Chen 2013 (GGGGS repeats, plus GGS and GGGS observed in vaccine sources); no standalone sequence "GS" is stored.
4. **ASSUMPTION: Standard-20 amino-acid alphabet** for epitopes and spacers (upper case). Selenocysteine/ambiguity codes (X, B, Z, U) rejected; no source defines them for linkers.
5. Count of ASSUMPTIONs: 4 (none changes a numeric result).

---

## Recommendations for Test Coverage

1. **MUST:** Catalogue contains exactly the sourced sequences with the stated classes; KK and HEYGAGVV absent; every entry has a non-empty source citation. — Evidence: Dataset D.
2. **MUST:** `PvacvectorDefaultSpacers` equals the 13-entry ordered list. — Evidence: Source 2, Dataset B.
3. **MUST:** `Join` of Dataset A epitopes with HDH/HH gives the 32-aa construct with spans [0,9) [12,21) [23,32); with "None"/empty gives the 27-aa string. — Evidence: Source 1 pt 7, Source 2 pt 3.
4. **MUST:** N-1 linkers required (N epitopes); wrong count throws. — Evidence: Source 1 pt 2.
5. **MUST:** `BuildFlexibleLinker(n)` = (GGGGS)n; `BuildRigidLinker(n)` = A(EAAAK)nA, n=2..5 valid (12/17/22/27 aa), outside throws. — Evidence: Chen 2013 / Arai 2001.
6. **MUST:** `GetJunctionKmers` of Dataset A first junction: counts 10/11/12/11 for k=8..11 and the 11 exact 9-mers; no k-mer lies entirely inside one epitope. — Evidence: Source 1 pt 3, Dataset A (oracle).
7. **MUST:** Input validation: null/empty epitope, non-standard residues, null linker list throw. — Evidence: Assumption 4.
8. **SHOULD:** Lookup is case-insensitive on input but the stored sequence is upper-case; unknown linker returns null.
9. **SHOULD:** pVACvector semantics: "None" in a linker list means empty spacer.
10. **SHOULD:** Class queries: AAY in CleavageDirecting; GGGGS in Flexible; EAAAK in Rigid; GPGPG in HelperEpitopeSpacer.
11. **COULD:** Invariant: Join length = sum(epitope lengths) + sum(linker lengths); epitopes recoverable by span slicing.
12. **COULD:** Invariant: junction-k-mer count = (L-k+1) - [inside-left windows] - [inside-right windows].

---

## Open Items for the owner

- KK and HEYGAGVV: provide an opened primary source (Velders 2001 / the HEYGAGVV origin) or accept exclusion; then add as rows with a MUST test.
- Livingston 2001/2002, Velders 2001, Arai 2001 full text could not be opened from the sandbox (publisher bot protection).

---

## References

1. Schubert B, Kohlbacher O (2016). Designing string-of-beads vaccines with optimal spacers. Genome Med 8:9. https://doi.org/10.1186/s13073-016-0263-6
2. pVACtools (Hundal et al.), pVACvector: https://github.com/griffithlab/pVACtools (files listed in Source 2); docs https://pvactools.readthedocs.io/
3. Chen X, Zaro JL, Shen WC (2013). Fusion protein linkers: property, design and functionality. Adv Drug Deliv Rev 65:1357. https://doi.org/10.1016/j.addr.2012.09.039 (https://pmc.ncbi.nlm.nih.gov/articles/PMC3726540/)
4. Aguilar-Gurrieri C et al. (2023). Alanine-based spacers promote an efficient antigen processing and presentation in neoantigen polypeptide vaccines. Cancer Immunol Immunother. https://doi.org/10.1007/s00262-023-03409-3
5. Brinkman JA, Xu S, Kast WM (2007). Vaccine (E7IR DNA vaccine). https://pmc.ncbi.nlm.nih.gov/articles/PMC1885421
6. Invencao MCV et al. (2021). Development of synthetic antigen vaccines for COVID-19. Hum Vaccin Immunother 17:3855. https://doi.org/10.1080/21645515.2021.1974288
7. Arai R et al. (2001). Design of the linkers which effectively separate domains of a bifunctional fusion protein. Protein Eng 14:529. https://doi.org/10.1093/protein/14.8.529 (cited via Chen; not opened)
8. Velders MP et al. (2001). J Immunol 166:5366. https://doi.org/10.4049/jimmunol.166.9.5366 (not opened)
9. Livingston B et al. (2002). J Immunol 168:5499 (not opened); Livingston B et al. (2001). Vaccine 19:4652 (not opened).

---

## Change History

- **2026-12-23**: Initial documentation (B32).
