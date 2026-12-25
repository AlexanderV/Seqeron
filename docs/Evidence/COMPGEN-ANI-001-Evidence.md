# Evidence Artifact: COMPGEN-ANI-001

**Test Unit ID:** COMPGEN-ANI-001
**Algorithm:** Average Nucleotide Identity (ANI), ANIb definition (Goris et al. 2007)
**Date Collected:** 2026-06-14 (refreshed 2026-06-23 for gapped placement + reciprocal ANI)

---

## Online Sources

### Goris et al. 2007 — DNA-DNA hybridization values and their relationship to whole-genome sequence similarities

**URL:** https://www.microbiologyresearch.org/content/journal/ijsem/10.1099/ijsem.0.000760 (OrthoANI, which reproduces and cites the Goris method); primary citation Int J Syst Evol Microbiol 57:81-91, DOI:10.1099/ijs.0.64483-0
**Accessed:** 2026-06-14
**Authority rank:** 1 (peer-reviewed primary paper, IJSEM)

**Retrieval:** Web search query `Goris 2007 ANI "1020 nt" OR "1020 bp" fragments BLASTN "two genomic sequences was calculated" identity coverage 30% 70% methods`, which returned the verbatim Methods passages of Goris et al. 2007 (reproduced in the secondary literature and pyani docs).

**Key Extracted Points:**

1. **Fragmentation:** The query genome "was cut into consecutive 1020 nt fragments, and the 1020 nt cut-off was used to correspond with the fragmentation of the genomic DNA to approximately 1 kb fragments during the DDH experiments." (verbatim from retrieved text)
2. **Search:** "The 1020 nt fragments were then used to search against the whole genomic sequence of the other genome in the pair (the reference) by using the BLASTN algorithm; the best BLASTN match was saved for further analysis."
3. **BLAST settings (for completeness):** "X=150 ... q=-1 ... F=F ... the rest of the parameters were used at the default settings."
4. **ANI definition / cut-offs (verbatim):** "ANI between the query genome and the reference genome was calculated as the mean identity of all BLASTN matches that showed more than 30 % overall sequence identity (recalculated to an identity along the entire sequence) over an alignable region of at least 70 % of their length."
5. **Species boundary:** "ANI values of approximately 95% correspond to the 70% DNA-DNA hybridization standard for defining a species." (retrieved in the Goris-2007 search summary)

### Konstantinidis & Tiedje 2005 — Genomic insights that advance the species definition for prokaryotes

**URL:** https://www.pnas.org/doi/abs/10.1073/pnas.0409727102 (PNAS 102(7):2567-2572, DOI:10.1073/pnas.0409727102)
**Accessed:** 2026-06-14
**Authority rank:** 1 (peer-reviewed primary paper, PNAS)

**Retrieval:** Web search query `Konstantinidis Tiedje 2005 genomic insights species definition prokaryotes ANI 95% nucleotide identity`.

**Key Extracted Points:**

1. **ANI as a relatedness measure:** "the average nucleotide identity (ANI) of the shared genes between two strains is a robust means to compare genetic relatedness among strains" (retrieved summary).
2. **Species threshold:** "ANI values of ≈94% corresponded to the traditional 70% DNA–DNA reassociation standard of the current species definition."

### pyani (Pritchard et al.) — reference implementation of ANIb

**URL:** https://pyani.readthedocs.io/en/latest/api/pyani.anib.html and https://github.com/widdowquinn/pyani/blob/master/README.md
**Accessed:** 2026-06-14
**Authority rank:** 3 (established reference implementation)

**Retrieval:** WebFetch of the pyani README and anib API page.

**Key Extracted Points:**

1. **Fragment length:** pyani's ANIb fragments the input sequences into "1020nt fragments" and aligns them with BLASTN+.
2. **Cut-offs (confirming Goris):** "Coverage filter: Alignments must span at least 70% of the query fragment length"; "Identity filter: Matches must show at least 30% nucleotide identity 'recalculated to an identity along the entire sequence' (i.e., calculated over the full query fragment length, not just the aligned region)."
3. **Averaging:** ANIb is "the percentage nucleotide identity of the matching regions, as an average for all matching regions" — i.e. the mean per-fragment identity across qualifying fragments.

### Refresh 2026-06-23 — gapped placement + reciprocal ANI (this session's retrieval)

**Retrieval A:** WebSearch query `Goris 2007 ANI BLASTN 1020 nt fragments "30%" identity "70%" alignable region mean identity reciprocal both directions average`. Returned verbatim Goris Methods text plus the reciprocal statement.

**Extracted (verbatim from the returned Goris Methods passages):**
- "The ANI between the query and the reference genome was calculated as the mean identity of all BLASTn matches that showed more than 30% overall sequence identity (recalculated to an identity along the entire sequence) over an alignable region of at least 70%."
- **Reciprocal:** "reverse searching, i.e., in which the reference genome is used as the query, was also performed to provide reciprocal values." → confirms the bidirectional computation; the symmetric ANIb value is the mean of the two directions.

**Retrieval B:** WebFetch of `https://pyani.readthedocs.io/en/latest/_modules/pyani/anib.html` (pyani ANIb source, reference implementation, authority rank 3).

**Extracted (from the fetched source/page):**
- Fragment length: query "cut into consecutive 1020 nt fragments".
- **Gapped:** the blastn command includes `-xdrop_gap_final 150`, and the code computes `ani_alnlen = blast_alnlen - blast_gaps` — i.e. BLASTN is **gapped** and gaps are explicitly accounted for.
- **Identity recalculated over query length:** `ani_pid = ani_alnids / qlen` (identical aligned bases / query fragment length).
- **Coverage over query length:** `ani_coverage = ani_alnlen / qlen` (ungapped aligned length / query fragment length).
- **Both directions:** "Reverse searching, i.e. in which the reference genome is used as the query, was also performed to provide reciprocal values"; the code "generates paired jobs in both directions".

These confirm: (1) the canonical method is **gapped**; (2) identity AND coverage are recalculated over the full query-fragment length; (3) the search is performed in **both directions** (the reciprocal/symmetric ANIb value is the mean of the two).

---

### Refresh 2026-12-23 (review 2026-09, F36-F40) — reference implementations opened and run

The notes above from 2026-06 (ungapped placement, averaging the identity recalculated over the fragment, linear-gap
Smith-Waterman as a substitute for BLASTN, a hand-derived dataset with 4 nt fragments) are superseded by this section.

- **pyani 0.2.12 `pyani/anib.py` (PyPI wheel, read in full):** `fragment_fasta_files` keeps the trailing shorter
  fragment; `construct_blastn_cmdline` = `-xdrop_gap_final 150 -dust no -evalue 1e-15 -max_target_seqs 1 -task blastn`;
  `parse_blast_tab` filters `ani_coverage > 0.7` and `ani_pid > 0.3`, takes the first row per query and returns
  `filtered["blast_pid"].mean()` (the BLAST identity, not `ani_pid`). Its docstring quotes the Goris Methods sentence.
- **NCBI BLAST+ source (`blast_gapalign.c`, `blast_traceback.c`, `blast_stat.c`):** `ALIGN_EX` recurrences and tie
  rules, `BlastGetStartForGappedAlignmentNucl`, left extension including the start point,
  `BlastScoreBlkNuclMatrixCreate` (ambiguity scores).
- **BLAST+ 2.12.0 binary:** oracle for every expected value in the unit tests and for the cross-check below.

---

## Corner Cases and Failure Modes

1. Reverse-complement regions must be found (BLASTN searches both strands).
2. Unrelated sequences give no hit at E <= 1e-15, so ANI = 0; a forced best-offset placement of a 1020 nt fragment in
   a long random sequence exceeds 30 % identity (old implementation: 0.336 for unrelated 2040 vs 60000 nt).
3. A partial alignment at >= 70 % counts with its own identity (816 of 1020 aligned at 100 % contributes 1.0).
4. No shared 11-mer (substitution every 8 nt) gives no hit.
5. N scores -2 against any base; N-N is an identity.

## Cross-check (BLAST+ 2.12.0, pyani command line and filter)

20 simulated genome pairs: gapped and ungapped ANI equal to 4 decimals (percent) in all 20; 272 qualifying fragments
with identical identities and columns. 120 random pairs with tandem repeats, IUPAC codes and contigs: all gapped and ungapped
values equal (2026-12-25, after the port of the lookup table, database scan, ungapped and packed preliminary extensions
and the interval-tree rules; before it 2 gapped and 1 ungapped differed). Alignment-level figures and the remaining
differences (repeat copies; ungapped hits at the E-value boundary) are in the algorithm document.

## Test Coverage

Unit tests use deterministic (LCG) sequences with expected values produced by BLAST+: identical, substitutions,
reverse complement, unrelated, seedless, insertion, deletion (gapped and ungapped), trailing fragment, partial
coverage above and below 70 %, ambiguity codes, identity cut-off, contigs, diverged genomes with indels,
reciprocal mean, validation.

## References

1. Goris J et al. 2007. https://doi.org/10.1099/ijs.0.64483-0
2. Konstantinidis KT, Tiedje JM. 2005. https://doi.org/10.1073/pnas.0409727102
3. pyani 0.2.12 (PyPI). 4. NCBI BLAST+ source and 2.12.0 binary.

## Change History

- **2026-06-14**: Initial documentation.
- **2026-06-23**: Gapped Smith-Waterman placement and reciprocal ANI.
- **2026-12-23**: BLASTN-based ANIb (F36-F40); expected values from BLAST+.
