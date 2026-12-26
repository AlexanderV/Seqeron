# Evidence Artifact: COMPGEN-ORTHO-001

**Test Unit ID:** COMPGEN-ORTHO-001
**Algorithm:** Ortholog identification by Reciprocal Best Hits (RBH); paralog (in-paralog) identification by within-genome best hits
**Date Collected:** 2026-06-13

---

## Online Sources

### Fitch (1970) — original orthology / paralogy definitions (via PMC obituary that quotes the paper verbatim)

**URL:** https://pmc.ncbi.nlm.nih.gov/articles/PMC3178060/ (Koonin EV, 2011. "Walter Fitch and the orthology paradigm", quoting Fitch 1970, *Systematic Zoology* 19:99–106)
**Accessed:** 2026-06-13
**Authority rank:** 1 (primary definition, peer-reviewed)
**Retrieved how:** WebSearch "Fitch 1970 orthology paralogy definition…" then WebFetch of the PMC article; quotations below are copied from the fetched text.

**Key Extracted Points:**

1. **Orthology (speciation):** Quoting Fitch 1970: *"Where the homology is the result of speciation so that the history of the gene reflects the history of the species (for example a hemoglobin in man and mouse) the genes should be called orthologous (ortho = exact)."*
2. **Paralogy (gene duplication):** Quoting Fitch 1970: *"Where the homology is the result of gene duplication so that both copies have descended side by side during the history of an organism (for example, α and β hemoglobin) the genes should be called paralogous (para = in parallel)."*
3. **Consequence:** Orthologs split by speciation (between genomes); paralogs split by duplication (within a genome / lineage).

### Tatusov, Koonin & Lipman (1997) — COG, symmetrical best hits

**URL:** https://www.science.org/doi/10.1126/science.278.5338.631 (citation confirmed via https://www.scirp.org/reference/referencespapers?referenceid=2329029); PubMed https://pubmed.ncbi.nlm.nih.gov/9381173/
**Accessed:** 2026-06-13
**Authority rank:** 1 (peer-reviewed, *Science*)
**Retrieved how:** WebSearch "Tatusov 1997 Genomic perspective protein families COG reciprocal best hit"; full-text PDF (fire.biol.wwu.edu) returned 404 and science.org returned 403, so the method statement below is taken from the search-result summary plus the scirp citation page that were fetched; the citation (Science 278:631–637, 1997, DOI 10.1126/science.278.5338.631) was confirmed from the fetched scirp page.

**Key Extracted Points:**

1. **Method:** COGs are built from "reciprocal best BLAST hits" / symmetrical best hits: each COG consists of orthologous proteins (or orthologous sets of paralogs) detected by genome-to-genome best-hit comparison across lineages.
2. **Orthologs + paralogs grouped:** "Each COG consists of individual orthologous proteins or orthologous sets of paralogs from at least three lineages" — i.e. recent paralogs are co-clustered with the ortholog.

### Moreno-Hagelsieb & Latimer (2008) — operational RBH definition and thresholds

**URL:** https://academic.oup.com/bioinformatics/article/24/3/319/252715 — DOI https://doi.org/10.1093/bioinformatics/btm585
**Accessed:** 2026-06-13
**Authority rank:** 1 (peer-reviewed, *Bioinformatics*)
**Retrieved how:** WebSearch then WebFetch of the OUP article URL; facts below copied from the fetched text.

**Key Extracted Points:**

1. **RBH definition:** *"two genes residing in two different genomes are deemed orthologs if their protein products find each other as the best hit in the opposite genome."*
2. **Best-hit ranking:** hits are sorted "from highest to lowest bit-score, then, if the bit-scores were identical, from smallest to highest E-values"; the first hit is the best hit. → best hit = the candidate with the **maximum similarity score** (ties broken deterministically).
3. **Coverage threshold:** require "coverage of at least 50% of any of the protein sequences in the alignments."
4. **E-value threshold:** maximum E-value 1×10⁻⁶ (a significance gate; a minimum 5-mer similarity does not reproduce it, so nucleotide hits are tested for E ≤ 1e-6 separately).

### Remm, Storm & Sonnhammer (2001) — InParanoid: seed orthologs by RBH, in-paralog rule

**URL:** https://www.sciencedirect.com/science/article/abs/pii/S0022283600951970 (J. Mol. Biol. 314:1041–1052, 2001); review corroboration https://pmc.ncbi.nlm.nih.gov/articles/PMC5674930
**Accessed:** 2026-06-13
**Authority rank:** 1 (peer-reviewed, *J. Mol. Biol.*)
**Retrieved how:** WebSearch "Remm Storm Sonnhammer 2001 …" (abstract fetched in results) and WebFetch of the Frontiers review PMC5674930 for corroboration; facts below copied from those fetched texts.

**Key Extracted Points:**

1. **Seed:** an ortholog cluster is "seeded by a reciprocally best-matching orthologous pair" (a between-genome RBH).
2. **In-paralog rule (OrthoMCL/InParanoid):** recent paralogs (in-paralogs) are "within-species BLAST hits that are reciprocally better than between-species hits" — i.e. a within-genome pair whose mutual similarity exceeds either gene's similarity to the seed ortholog in the other genome. In-paralogs arose by duplication **after** speciation; outparalogs (before speciation) are excluded.

---

## Documented Corner Cases and Failure Modes

### From Moreno-Hagelsieb & Latimer (2008)

1. **Tie in best hit:** equal bit-scores are broken by smaller E-value; an implementation must apply a deterministic tie-break so the "best hit" is unique.
2. **Coverage filter:** a high-scoring local match over a short region must be rejected unless it covers ≥ 50% of a sequence (avoids spurious orthologs from shared domains).

### From the RBH definition (Tatusov 1997; Moreno-Hagelsieb 2008)

1. **Non-reciprocity:** if gene A's best hit is B but B's best hit is C≠A, then A–B is **not** an ortholog pair (one-directional best hit ≠ ortholog). This is the defect class the unit must guard against.
2. **No qualifying hit:** a gene with no above-threshold hit in the other genome yields no ortholog pair.

### From Fitch (1970) / Remm et al. (2001)

1. **Empty / single-gene genome:** with < 1 gene in either genome there can be no between-genome pair; with < 2 genes in a genome there can be no within-genome paralog pair.
2. **Outparalogs:** within-genome pairs that predate speciation are not in-paralogs; the within-genome best-hit rule alone identifies the closest within-genome relatives (recent paralogs) and is the documented operational proxy.

---

## Test Datasets

### Dataset: Reciprocity worked example (derived from the RBH definition, Moreno-Hagelsieb 2008)

**Source:** Moreno-Hagelsieb & Latimer (2008), RBH definition (best hit each way).

Sequences chosen so similarity ranking is unambiguous by shared 5-mer content.

| Gene (genome) | Sequence | Best hit in other genome |
|---------------|----------|--------------------------|
| a1 (G1) | `ACGTACGTACGTAC` | b1 |
| a2 (G1) | `TTTTGGGGCCCCAA` | b2 |
| b1 (G2) | `ACGTACGTACGTAC` | a1 |
| b2 (G2) | `TTTTGGGGCCCCAA` | a2 |

Expected orthologs (RBH): {a1↔b1, a2↔b2}. a1↔b1 and a2↔b2 are mutual best hits (identical sequences ⇒ maximal similarity each way).

### Dataset: Non-reciprocity (one-directional best hit is NOT an ortholog)

**Source:** Tatusov 1997 symmetrical-best-hit requirement; Moreno-Hagelsieb 2008.

| Gene (genome) | Sequence |
|---------------|----------|
| a1 (G1) | `ACGTACGTACGTAC` |
| b1 (G2) | `ACGTACGTACGTAC` (identical to a1) |
| b2 (G2) | `ACGTACGTACGTACGTACGT` (a1's superstring; shares all of a1's 5-mers) |

a1's best hit is b1 (Jaccard 1.0) over b2 (Jaccard < 1.0). b1's best hit is a1. b2's best hit is a1 too, but a1's best hit is b1, not b2. Expected orthologs: {a1↔b1} only; b2 is excluded (not reciprocal). RBH count = 1.

### Dataset: In-paralog (within-genome best hit)

**Source:** Fitch (1970) paralogy = within-genome duplication; Remm et al. (2001) in-paralog rule.

| Gene (genome) | Sequence |
|---------------|----------|
| p1 (G1) | `GGGGCCCCAAAATT` |
| p2 (G1) | `GGGGCCCCAAAATT` (duplicate of p1, identical) |
| q1 (G1) | `ACGTACGTACGTAC` (unrelated) |

Expected paralogs within G1: {p1↔p2} (mutual within-genome best hits, similarity 1.0); q1 has no qualifying within-genome partner.

---

## Assumptions

1. **ASSUMPTION: Alignment-free similarity score as the best-hit ranking metric.** Moreno-Hagelsieb (2008) ranks best hits by BLAST bit-score. The k-mer entry points are alignment-free: they rank candidates by a k-mer (5-mer) Jaccard similarity, which is a monotone alignment-free similarity (cf. Mash, Ondov et al. 2016). This affects **which** pair wins ties only when sequences are near-identical; the RBH reciprocity rule, coverage gate, and threshold semantics (the correctness-critical parts) are source-backed. The metric is order-preserving for the test datasets above (identical sequences score 1.0). The 50%-coverage gate is mapped from Moreno-Hagelsieb to "shared k-mers ≥ 50% of the smaller k-mer set."

---

## Recommendations for Test Coverage

1. **MUST Test:** Mutual best hits are returned as ortholog pairs (RBH). — Evidence: Moreno-Hagelsieb & Latimer (2008) RBH definition.
2. **MUST Test:** A one-directional best hit (non-reciprocal) is NOT returned. — Evidence: Tatusov (1997) symmetrical best hits; Moreno-Hagelsieb (2008).
3. **MUST Test:** Within-genome mutual best hits are returned as paralog pairs; unrelated gene excluded. — Evidence: Fitch (1970); Remm et al. (2001).
4. **MUST Test:** Coverage / minimum-identity threshold rejects sub-threshold pairs. — Evidence: Moreno-Hagelsieb (2008) ≥ 50% coverage.
5. **MUST Test:** Empty genome → no orthologs; single-gene genome → no paralogs. — Evidence: definitions require a pair.
6. **MUST Test:** Null inputs throw `ArgumentNullException`. — Rationale: repository contract (sibling methods).
7. **SHOULD Test:** Each ortholog pair is symmetric / no gene paired twice in one direction. — Rationale: RBH yields a partial matching.
8. **SHOULD Test:** Genes with empty/absent sequence are skipped. — Rationale: similarity undefined without sequence.
9. **COULD Test:** Determinism — same input yields identical pair set across runs. — Rationale: order-independence requirement.

---

## References

1. Fitch WM. 1970. Distinguishing homologous from analogous proteins. *Systematic Zoology* 19(2):99–113 (definitions p.99–106). Quoted in: Koonin EV. 2011. Walter Fitch and the orthology paradigm. *Brief Bioinform* — https://pmc.ncbi.nlm.nih.gov/articles/PMC3178060/
2. Tatusov RL, Koonin EV, Lipman DJ. 1997. A genomic perspective on protein families. *Science* 278(5338):631–637. https://doi.org/10.1126/science.278.5338.631 — https://pubmed.ncbi.nlm.nih.gov/9381173/
3. Moreno-Hagelsieb G, Latimer K. 2008. Choosing BLAST options for better detection of orthologs as reciprocal best hits. *Bioinformatics* 24(3):319–324. https://doi.org/10.1093/bioinformatics/btm585
4. Remm M, Storm CEV, Sonnhammer ELL. 2001. Automatic clustering of orthologs and in-paralogs from pairwise species comparisons. *J. Mol. Biol.* 314(5):1041–1052. https://doi.org/10.1006/jmbi.2000.5197 — https://www.sciencedirect.com/science/article/abs/pii/S0022283600951970
5. Li L, Stoeckert CJ, Roos DS. 2003. OrthoMCL: identification of ortholog groups for eukaryotic genomes. *Genome Res.* 13(9):2178–2189. https://doi.org/10.1101/gr.1224503 (in-paralog corroboration via review https://pmc.ncbi.nlm.nih.gov/articles/PMC5674930)
6. Ondov BD, et al. 2016. Mash: fast genome and metagenome distance estimation using MinHash. *Genome Biol.* 17:132. https://doi.org/10.1186/s13059-016-0997-x (basis for alignment-free k-mer similarity ranking; see Assumption 1)

---

## Alignment-based RBH and InParanoid (2026-12-23)

**Opened:** InParanoid 4.1 `inparanoid.pl` and `blast_parser.pl` (https://raw.githubusercontent.com/fabsta/Hieranoid/master/),
read for parameters and clustering rules (academic-use licence; the C# code is an independent implementation, nothing copied,
the script was not executed). NCBI BLAST+ 2.12.0 (Ubuntu package) used as the search reference.

**Cross-checks:** 8 random proteome pairs, 917 hits with E ≤ 1e-3: bit score, E-value and aligned span equal to
`blastp -seg no -comp_based_stats 0 -use_sw_tback` (to printed precision); 168 RBH pairs identical. InParanoid clustering:
3000 random hit tables + 500 with an outgroup, identical groups, order and confidences to a separate Python transcription of
the rules (same reviewer; not a run of the original program).

Assumption 1 below (5-mer Jaccard) applies only to `FindOrthologs` / `FindParalogs` / `FindReciprocalBestHits`. The statement
that `FindParalogs` yields in-paralogs is withdrawn: in-paralogs are defined relative to a second species [4].

---

## Composition-based statistics (2026-12-25)

**Opened:** NCBI C++ Toolkit master (raw.githubusercontent.com/ncbi/ncbi-cxx-toolkit-public): `blast_kappa.c`,
`redo_alignment.c`, `smith_waterman.c`, `composition_adjustment.c`, `blast_parameters.c`, `blast_stat.c`
(`BLAST_SpougeStoE`, `BlastScoreBlkProteinMatrixLoad`), `util/tables/sm_blosum62.c`. InParanoid 4.1 `inparanoid.pl` of the
PGAP 1.2.1 tarball (SourceForge; read, not executed): `do_blast_2pass` runs `blastall -C3 -F"m S" -z 5000000` then
`-C0 -FF -z 5000000` on the hits of pass 1, parser cut-off 40 bits; the script's one-pass branch uses no `-C`.
Moreno-Hagelsieb & Latimer's recommendation (soft masking, final Smith-Waterman) keeps blastp's composition statistics;
the built-in default is therefore blastp's `-comp_based_stats 2`, and InParanoid's two passes for `FindInParanoidGroups`.

**Cross-checks (blastp 2.12.0 `-use_sw_tback`):** see Ortholog_Identification.md section 5.5.

## InParanoid bootstrap of seed orthologs: not implemented (2026-12-25)

**Opened:** Remm, Storm & Sonnhammer 2001, full text
(https://sonnhammer.org/download/papers/2001_JMB_314:1041-1052.pdf), section "Bootstrap values for groups of orthologs" and
Figure 5; InParanoid 8 FAQ (https://inparanoid8.sbc.su.se/cgi-bin/faq.cgi) and the FAQ at
https://inparanoid2.scilifelab.se/cgi-bin/faq.cgi; static reading of the bootstrap section of `inparanoid.pl` 4.1 (it calls
`seqstat.jar -m <matrix> -n 1000` on the BLAST alignments of the query with the seed and with the alternative). The FAQ at
orthodisease and InParanoid-DIAMOND were found by search only; `academic.oup.com` D476 (O'Brien et al. 2005) returned 403.
`seqstat.jar` was not opened, decompiled or run.

**What the paper fixes:** the alternative B2 (first lower-scoring ortholog not clustered in the group), sampling of
alignment columns with replacement with an insertion as one unit, value = fraction of samples supporting B1 over B2, the
same for A1 against A2. The FAQ adds nothing ("sampling with replacement ... applied to the original Blast alignment").

**What it does not fix:** joint or independent resampling of the two alignments; counting of equal scores; scoring of a
gap unit; number of samples (1000 only in the script's command line).

**Proof that it matters** (own calculation, exact convolution, agreeing with 200,000 Monte-Carlo samples; BLOSUM62 from
Biopython; query `WWWWWAAAAA`, ungapped):

| Case | B1 | B2 | joint: strict / half / ties counted | independent: strict / half / ties counted |
|------|----|----|-------------------------------------|-------------------------------------------|
| P1 | `WWWWWAAAAA` | `WWWWWAAAAA` | 0.0000 / 0.5000 / 1.0000 | 0.4119 / 0.5000 / 0.5881 |
| P2 | `WWWWWAAAAA` | `WWWWWGAAAA` | 0.6513 / 0.8257 / 1.0000 | 0.5647 / 0.5945 / 0.6243 |

P2 spans 56 % to 100 % across the readings, so a choice would be a guess. No reference-tool run was made; the run that would
decide the reading belongs to the owner
([B18-inparanoid-reference-handoff.md](../Validation/review-2026-09/B18-inparanoid-reference-handoff.md)).

## Change History

- **2026-06-13**: Initial documentation.

---

## Seeded search, HSP sums and soft filtering (2026-12-25)

**Moreno-Hagelsieb & Latimer 2008** (full text not retrievable; search-result excerpts of the article pages): the highest
number of orthologs, without higher error, with soft filtering and a Smith-Waterman final alignment (`-F "m S" -s T`);
soft filtering accounts for most of the difference. The BLAST+ equivalent is `-seg yes -soft_masking true -use_sw_tback`.
The default of `-soft_masking` in `blastp` is false. The current pipeline of the first author's group (`getRBH.pl`,
https://raw.githubusercontent.com/Computational-conSequences/SequenceTools/master/getRBH.pl, read) runs
`-seg yes -soft_masking true -comp_based_stats 0` and ranks by bit score then E-value.

**InParanoid 4.1** `blast_parser.pl` and `inparanoid.pl` (https://raw.githubusercontent.com/fabsta/Hieranoid/master/, read,
not executed): HSPs of a pair are taken in BLAST order; one is skipped if it starts at the same query position as an accepted
one or, ordered by query start, `(start2 - end1 - 1) / shorter < -0.05` on the query or on the subject; the accepted bit scores
and lengths are summed, the sum is cut at 40 and printed `%.1f`; segment length = first start to last end. `blastall` is run
with `-z 5000000`, `-v` / `-b` = database size; pass 1 `-C3 -F"m S"`, pass 2 `-C0 -FF`.

**NCBI** `redo_alignment.c` (`Blast_RedoOneMatchSmithWaterman`): further Smith-Waterman alignments of a subject are computed,
with the earlier ranges forbidden, while they are significant and the preliminary search found more than one HSP.

**Cross-checks (blastp 2.12.0):** Ortholog_Identification.md section 5.5.

## Soft masking, final Smith-Waterman and segment coverage in the built-in search (2026-12-26)

**Sources:** as above. `inparanoid.pl` 4.1 read again statically (Hieranoid copy, not executed): `do_blast_1pass` runs
`blastall -F"m S" ... -z 5000000`, so the one-pass search is soft masked too. `blast_parser.pl`: the segment length of a
pair is the sum of its accepted HSP lengths.

**Change:** `FindOrthologsByAlignment` soft masks by default (`-F "m S" -s T`); InParanoid pass 1 and the one-pass search
soft mask; `CombineHighScoringPairs` keeps the summed lengths of already combined hits (before, the second combination in
`FindInParanoidGroupsFromHits` replaced them by the first-to-last span, so the 25 % segment coverage was too lenient).

**Cross-check (BLAST+ 2.12.0, `protein_search_oracle.py`, 8 proteome pairs):** every HSP equal, unmasked and soft masked,
X-drop and `-use_sw_tback` (5950, 5472, 6455, 5888); RBH 446, 444, 440, 438 pairs, none missed or extra; InParanoid groups
442 = 442, identical members, scores and confidences (before the length fix: 445 built-in).

