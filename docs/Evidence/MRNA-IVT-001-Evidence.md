# Evidence Artifact: MRNA-IVT-001

**Test Unit ID:** MRNA-IVT-001
**Algorithm:** In-vitro-transcription (IVT) template design — T7 promoter placement, premature-termination signals, linearisation-site selection
**Date Collected:** 2026-12-23

Research-grade, alpha, not for clinical or diagnostic use.

Attribution corrections found while opening the sources (the unit brief named them differently): the 1993 J Mol Biol paper on T7 RNAP termination is by **Macdonald, Zhou, McAllister** (not Dunn & Studier); the "Mu 2018" dsRNA paper is **Mu, Greenwald, Ahmad, Hur**, Nucleic Acids Res 46:5239; the 3' self-templated extension work is **Cazenave & Uhlenbeck 1994 PNAS** and **Gholamalipour, Karunanayake Mudiyanselage, Martin 2018 NAR**.

---

## Online Sources

### NCBI RefSeq NC_001604.1 — Enterobacteria phage T7, complete genome (curated record citing Dunn & Studier 1983)

**URL:** https://www.ncbi.nlm.nih.gov/nuccore/NC_001604.1 (retrieved as GenBank flat file through `https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=nuccore&id=NC_001604.1&rettype=gb&retmode=text`)
**Retrieved by:** curl with client name `Seqeron-review/1.0`; parsed with Biopython 1.89 `SeqIO` (record date 07-JAN-2023, 39,937 bp, sequence SHA-256 `00ce1044…a81fd`).
**Accessed:** 2026-12-23
**Authority rank:** 1 (curated primary sequence data of the genome paper; the COMMENT of the record cites Dunn & Studier 1983 J Mol Biol 166:477, doi 10.1016/s0022-2836(83)80282-4, as reference [1])

**Key Extracted Points (verbatim from the record, then derived from its features):**

1. **Consensus definition:** "The 23 base-pair consensus sequence for T7 promoters stretches from -17 to +6, where the initiating nucleotide is at +1."
2. **Feature convention:** "Promoters are listed in Features by the known or predicted first nucleotide of the RNA, terminators by the last nucleotide of the RNA."
3. **17 annotated "T7 promoter" features** (phiOL, phi1.1A, phi1.1B, phi1.3, phi1.5, phi1.6, phi2.5, phi3.8, phi4c, phi4.3, phi4.7, phi6.5, phi9, phi10, phi13, phi17, phiOR). Taking -17..+6 around each +1 (script `tools/review/oracles/B32/mrna_ivt_template_oracle.py`): phi6.5, phi9, phi10, phi13, phi17 and phiOR (6 promoters) are **TAATACGACTCACTATAGGGAGA** with +1 = G; the column-wise majority over all 17 windows is the same 23-mer, so the **-17..+1 core is TAATACGACTCACTATAG (18 nt, ends at the +1 G)**. Variant windows exist, e.g. phi1.3 `TAATACGACTCAGTATAGGGACA`, phi1.5 `TAATACGACTCACTAAAGGAGGT`, phiOL `TAATACAACTCACTATAAGGAGA` (+1 = A), phi2.5 (+1 = A).
4. **T7 RNA polymerase terminator Tphi** (feature "T7 transcription terminator Tphi", last RNA nucleotide at 1-based 24210): the 50 nt ending there are `AACTAGCATAACCCCTTGGGGCCTCTAAACGGGTCTTGAGGGGTTTTTTG`: a GC-rich inverted repeat, a run of six T (U in RNA) and the terminal G. ViennaRNA 2.8.0 `RNA.fold` of this window: structure `.........(((((((((((((((......))))))))))))))).....`, MFE -22.8 kcal/mol (stem of 15 bp, loop 6 nt, then the U6 tract and G).

### Macdonald, Zhou, McAllister (1993), J Mol Biol 232:1030 — "Termination and slippage by bacteriophage T7 RNA polymerase"

**URL:** https://doi.org/10.1006/jmbi.1993.1458 (abstract from Europe PMC REST `search?query=EXT_ID:8371265`, PMID 8371265)
**Retrieved by:** Europe PMC REST API (full text paywalled; abstract only).
**Accessed:** 2026-12-23
**Authority rank:** 1

**Key Extracted Points (abstract, verbatim):**

1. "termination occurs after the synthesis of an RNA product with a stable secondary structure followed by a run of U residues. Stem-loop structures that lack a 3' U-tract fail to terminate the phage enzyme."
2. "The distance (or the sequence) between the start site for transcription and the termination signal may also be important."
3. "the enzyme terminates (inefficiently) when synthesizing U-rich transcripts, but not A- or C-rich transcripts. This is especially true at low concentrations of UTP."
4. "when an elongation complex (EC) encounters a dA-tract in the template strand it is able to slide on the template, resulting in the synthesis of products that have more or fewer U residues than predicted by the sequence of the DNA" (slippage at poly(dA) template tracts = poly(U) in the RNA).

### Macdonald, Durbin, Dunn, McAllister (1994), J Mol Biol 238 — "Characterization of two types of termination signal for bacteriophage T7 RNA polymerase"

**URL:** https://doi.org/10.1006/jmbi.1994.1277 (abstract via Europe PMC REST, PMID 8158645)
**Retrieved by:** Europe PMC REST API; abstract only.
**Accessed:** 2026-12-23
**Authority rank:** 1

**Key Extracted Points (abstract, verbatim):**

1. "The late bacteriophage T7 terminator (T7-T phi) encodes an RNA sequence that can form a stable stem-loop structure followed by a run of six uridylate residues; termination occurs at a 3' G residue just downstream of the U run."
2. "removal of the U-tract prevented termination."
3. "A sequence within the human preproparathyroid hormone (PTH) gene that encodes an interrupted run of six U residues, but lacks an apparent stem-loop structure, also serves as an efficient terminator ... the primary site of termination in the PTH signal [is] a G residue that lies downstream of the U-rich run (UUUUCUUG)." Minimal PTH terminator region: 23 bp upstream of the termination site.

### Cazenave & Uhlenbeck (1994), PNAS 91:6972 — "RNA template-directed RNA synthesis by T7 RNA polymerase"

**URL:** https://doi.org/10.1073/pnas.91.15.6972 (PMC44320; abstract via Europe PMC REST)
**Accessed:** 2026-12-23
**Authority rank:** 1

**Key Extracted Points (abstract, verbatim):**

1. "the product resulted from initial DNA-directed run-off transcription followed by RNA template-directed RNA synthesis. This reaction occurred because the RNA made from the DNA template displayed self-complementarity at its 3' end and therefore could form an intra- or intermolecular primed template."
2. "RNA template-directed RNA synthesis has been found to occur with a great number of oligoribonucleotides, even with primed templates that are only marginally stable."

### Nacheva & Berzal-Herranz (2003), Eur J Biochem 270 — "Preventing nondesired RNA-primed RNA extension catalyzed by T7 RNA polymerase"

**URL:** https://doi.org/10.1046/j.1432-1033.2003.03510.x (PMID 12654001; abstract via Europe PMC REST)
**Accessed:** 2026-12-23
**Authority rank:** 1

**Key Extracted Points (abstract, verbatim / close paraphrase of numbers):**

1. 64 templates (17-nt sequences behind the minimal T7 promoter, all combinations at +8, +10, +11): only 15 % gave 17-nt RNA as the only run-off product; the others also gave longer products.
2. Extendable RNAs "were able to generate energetically favorable intermolecular duplexes with 3'-end complementarity, therefore yielding an RNA-primed RNA-template".
3. "just a single nucleotide change within the DNA template could convert the RNA product from an RNA-primed template into a nonextendible dimer thus leading to a drastic switch of the 17-nucleotide product yield from less than 10% to 100%"; two templates extended by two nucleotides at the 3' end gave non-extendible products.

### Gholamalipour, Karunanayake Mudiyanselage, Martin (2018), Nucleic Acids Res 46:9253 — "3' end additions by T7 RNA polymerase are RNA self-templated, distributive and diverse in character—RNA-Seq analyses"

**URL:** https://pmc.ncbi.nlm.nih.gov/articles/PMC6182178 (doi 10.1093/nar/gky896)
**Retrieved by:** WebFetch of the open PMC full text (answers returned as extracted quotations).
**Accessed:** 2026-12-23
**Authority rank:** 1

**Key Extracted Points:**

1. Product RNA "self-primes (in cis) generation of a hairpin duplex", extended products can rebind "in a distributive process"; "primer extension occurs predominantly by RNA folding back on itself as the template in a cis" manner; hairpins "with a 2–3 base pair stem and a 4-base loop" suffice.
2. "Primer extension depends strongly on sequences upstream of the 3′ end"; "In transcription from linear DNA, RNA polymerases are predicted to synthesize a defined full length (runoff) product."
3. Cites Cazenave & Uhlenbeck: "synthesized runoff RNA can be extended to longer RNA products by RNA priming using RNA template-directed RNA synthesis."
4. Transcript filtering uses "the expected GG sequence at positions +1 and +2".

### Mu, Greenwald, Ahmad, Hur (2018), Nucleic Acids Res 46:5239 — "An origin of the immunogenicity of in vitro transcribed RNA"

**URL:** https://pmc.ncbi.nlm.nih.gov/articles/PMC6007322 (doi 10.1093/nar/gky177)
**Retrieved by:** WebFetch of the open PMC full text (extracted quotations).
**Accessed:** 2026-12-23
**Authority rank:** 1

**Key Extracted Points (quotations as returned):**

1. "an antisense RNA that is fully complementary to the intended sense RNA product", "produced by transcription in reverse orientation from the promoter-less DNA end"; "requires the duplexed DNA end"; the long dsRNA is a MDA5 / innate-immune stimulus.
2. "restriction digestion increased the level of dsRNA regardless of the sequence or overhang type." "In particular, digestion with KpnI, which generates a 3′ overhang, increased the level of dsRNA most significantly." Also "even DNA with a 5′ overhang (BamHI-ad) or a blunt end (Klenow)" produced it; the effect "can be influenced, but not eliminated by both DNA end sequence and structure."
3. 3'-RACE of the 512-nt product "is inconsistent with the idea that a long complementary 3′ extension is responsible for the observed ∼500 bp duplex byproduct" (so the dsRNA in this paper is antisense, not 3' loop-back).
4. Suppression: "decreasing the concentration of MgCl2 from 30 to 5 mM significantly reduced dsRNA byproduct formation"; Ψ, m1Ψ and m5C (not m6A) suppressed it (process conditions, out of scope of template design; recorded for MRNA-IMMUNOSTIM/MODNUC).

### NEB "RNA Synthesis Brochure" (vendor technical guidance)

**URL:** https://www.neb.com/en/-/media/nebus/files/brochures/rna_synthesis_brochure.pdf
**Retrieved by:** curl (client `Seqeron-review/1.0`), `pdftotext`.
**Accessed:** 2026-12-23
**Authority rank:** 2 (official vendor technical documentation; not a peer-reviewed source)

**Key Extracted Points (verbatim):**

1. "When using plasmid DNA, it is important to completely linearize the input DNA downstream of the insert with an appropriate restriction enzyme, such as SapI (NEB #R0569) or BspQI (NEB #R0712). The use of type IIS enzymes generates scarless templates ... This ensures that the synthesis reaction produces an RNA transcript of defined length, and may help prevent 'template switching' products."
2. "(B) When using plasmid DNA as a template, linearize with an enzyme that produces blunt or 5´-overhanging ends. Using a type IIS restriction enzyme (e.g., BspQI) allows RNA synthesis with no additional 3´-nucleotide sequence from the restriction site."
3. "it is advisable to carefully design the template so that restriction enzyme linearization of the plasmid yields a template that encodes a poly(A) tail with no extra nucleotides. We recommend placing a BspQI (NEB #R0712) site immediately downstream of the poly(A) stretch to achieve this."

### Grier et al. (2016), Mol Ther Nucleic Acids 5:e306 — "pEVL: A Linear Plasmid for Generating mRNA IVT Templates With Extended Encoded Poly(A) Sequences"

**URL:** https://pmc.ncbi.nlm.nih.gov/articles/PMC5014522 (doi 10.1038/mtna.2016.21)
**Retrieved by:** WebFetch of the PMC full text (extracted quotations).
**Accessed:** 2026-12-23
**Authority rank:** 1

**Key Extracted Points:**

1. "adding a unique type-IIS restriction site downstream from the encoded poly(A) tract"; "to render the BsaI site at the end of the poly(A) tract unique" (extraneous BsaI sites were removed).
2. Templates "were digested with BsaI ... to create a template with a terminal poly(A) tail".
3. "homopolymeric tracts are unstable, thus limiting encoded poly(A) tail lengths to ~120 base pairs" in circular plasmids / PCR templates.

### Milligan, Groebe, Witherell, Uhlenbeck (1987), Nucleic Acids Res 15:8783

**URL:** https://doi.org/10.1093/nar/15.21.8783 (PMC306405; abstract only — the full text is a scan and the PMC PDF is behind a proof-of-work challenge)
**Accessed:** 2026-12-23
**Authority rank:** 1

**Key Extracted Points (abstract):** "Runoff transcripts initiate at a unique, predictable position, but may have one nucleotide more or less on the 3' terminus." "Variants in the +1 to +6 region of the promoter are transcribed with reduced efficiency." Templates "base paired only in the -17 to +1 promoter region" are as active as fully double-stranded ones. (The promoter sequence itself is taken from the RefSeq record above, not from this paper.)

### Repo REBASE table `Resources/rebase_enzymes.tsv` and Biopython 1.89 `Bio.Restriction`

**URL:** `src/Seqeron/Algorithms/Seqeron.Genomics.MolTools/Resources/rebase_enzymes.tsv` (header: sites and cuts from Biopython 1.88 Restriction_Dictionary / REBASE emboss 404, 2024; organism and methylation from REBASE allenz.104); Biopython https://biopython.org/DIST/docs/cookbook/Restriction/Restriction.html
**Retrieved by:** read in the repo (not edited); Biopython 1.89 run locally.
**Accessed:** 2026-12-23
**Authority rank:** 3 (reference implementation over REBASE)

**Key Extracted Points:**

1. Rows (name, site, forward offset, reverse offset): `BspQI GCTCTTC 8 11`, `SapI GCTCTTC 8 11`, `BsaI GGTCTC 7 11`, `BbsI GAAGAC 8 12`, `EcoRI GAATTC 1 5`, `XbaI TCTAGA 1 5`, `SpeI ACTAGT 1 5`, `NotI GCGGCCGC 2 6`. Biopython `elucidate()`: BspQI `GCTCTTCN^NNN_N` (cut 1 nt after the site on the top strand, 4 nt on the other), `ovhg` -3 (5' overhang of 3 nt); EcoRI `G^AATT_C` ovhg -4; KpnI `G_GTAC^C` ovhg +4 (3' overhang); SmaI `CCC^_GGG` ovhg 0 (blunt).
2. `Enzyme.search(seq, linear=True|False)` returns 1-based positions of the first base after the top-strand cut; in the linear mode a site whose cut falls outside the molecule is dropped (BsaI near the end of template T8 is found only circular).

---

## Derivation: where a template linearised at a site ends (hand computation, then confirmed by the oracle)

T7 RNAP copies the template (bottom) strand until the 5' end of that strand (run-off). With the top-strand cut after `c` bases (Biopython position - 1) and Biopython overhang value `ovhg` (negative = 5' overhang, positive = 3' overhang, 0 = blunt), the bottom strand ends after `c - ovhg` bases. So the run-off RNA ends after **`c - ovhg`** template bases; "extra bases" = `c - ovhg - polyAEnd`.

- EcoRI `G^AATT_C` directly after the poly(A) (top cut 1, ovhg -4): run-off = polyAEnd + 5, extra = 5 (GAATT). KpnI `G_GTAC^C` (cut 5, ovhg +4): run-off = polyAEnd + 1, extra = 1 (G). SmaI (cut 3, blunt): extra = 3 (CCC). Oracle values: 5, 1, 3 (rows T5, T4, T6).
- BspQI `GCTCTTCN^NNN_N` with the site on the bottom strand (top reads `…poly(A) N GAAGAGC…`): the site starts q bases in, the bottom-strand cut leaves q-1 bases, so the run-off ends exactly at the poly(A) end when exactly one spacer N separates poly(A) and `GAAGAGC` (oracle row T1: extra 0 for BspQI, SapI, LguI, Bst6I, EarI…). With the site in forward orientation (`GCTCTTC` right after the poly(A)) the run-off covers the whole site plus 4 bases: extra = 11 (oracle row T3), i.e. the tsv reverse offset 11.

---

## Documented Corner Cases and Failure Modes

### From Macdonald 1993 / 1994

1. A stem-loop alone (no 3' U-tract) does not terminate T7 RNAP; a U-tract is required (removal of the U-tract abolishes Tφ termination).
2. Homopolymer runs: U-rich RNA terminates inefficiently, A- or C-rich RNA does not — so the poly(A) tail is not a termination signal.
3. A dA-tract in the template can make the EC slip and give products with more or fewer U than encoded.
4. The PTH terminator is an interrupted run of six U (`UUUUCUUG`) without a stem-loop; terminates at the G.

### From Cazenave & Uhlenbeck 1994, Nacheva 2003, Gholamalipour 2018

1. A run-off RNA with 3'-end self-complementarity (even marginally stable) is extended by RNA-templated synthesis; a single-nucleotide change in the template can remove this.

### From Milligan 1987

1. Run-off 3' end heterogeneity of ±1 nt cannot be removed by template design; the design target is the template end, not a single RNA length.

### From Mu 2018

1. dsRNA by-product arises from promoter-independent antisense transcription at the duplexed template end; blunt, 5' and 3' overhangs all give it, 3' overhang (KpnI) the most.

### From NEB / Grier 2016

1. Circular plasmids destabilise long poly(A) tracts (~120 bp limit).
2. A site that occurs more than once, or inside the insert, truncates the transcript: the digest must have exactly one site (downstream of the insert).

---

## Test Datasets

### Dataset: `TestData/Biopython/mrna_ivt_template_oracle.jsonl.gz` (34 rows, 35 kB)

**Source:** `tools/review/oracles/B32/mrna_ivt_template_oracle.py` — RefSeq NC_001604.1 (sha256 recorded in the `meta` row), Biopython 1.89, ViennaRNA 2.8.0; synthetic test templates from `random.Random(20261223)` (no patient or owner data).

| Row kind | Content |
|----------|---------|
| `meta` | versions, genome sha256, consensus `TAATACGACTCACTATAGGGAGA`, core `TAATACGACTCACTATAG`, 17 promoters |
| `t7_promoter_refseq` (17) | name, +1 index (0-based), -17..+6 window, +1 base |
| `tphi_refseq` | 50-nt Tφ window, ViennaRNA structure and MFE (-22.8), U-run [43,49), last base G |
| `termination_control` (7) | Tφ without U tract (MFE -22.1), hairpin only (-21.7), A40, C12, U8, G8, PTH `TTTTCTTG` motif; structure, MFE, run intervals |
| `restriction_template` (8) | T1 BspQI reverse after poly(A) (extra 0); T2 BspQI site inside insert (2 sites); T3 BspQI forward after poly(A) (extra 11); T4 KpnI (3' overhang, extra 1); T5 EcoRI (5', extra 5); T6 SmaI (blunt, extra 3); T7 EcoRI unique but inside the insert, BspQI downstream; T8 BsaI near the end (found circular only). Per enzyme (all 754 REBASE-table enzymes with a hit): linear and circular Biopython positions, ovhg, overhang class; list of enzymes with one circular site and their run-off end / extra bases |

### Dataset: Tφ worked example (hand check)

The 50-nt window above has the U-run at 0-based [43,49) (six T) and ends in G at index 49; matches the Macdonald 1994 description "stem-loop followed by a run of six uridylate residues; termination at a 3' G just downstream".

---

## Assumptions

1. **ASSUMPTION: minimum U-run length for a "U-rich termination" flag = 6.** The two characterised terminators carry six U (Tφ; PTH interrupted), but the sources do not state a minimum run for a flag. The default is configurable.
2. **ASSUMPTION: minimum stem (base pairs) and ΔG for the "stem-loop" part of a Tφ-type signal.** Sources say "stable secondary structure"; no threshold is published in the opened abstracts. The Tφ positive control (15 bp, -22.8 kcal/mol ViennaRNA) is the only anchor; the default is chosen below it and made a parameter.
3. **ASSUMPTION: maximum gap between the stem-loop 3' arm and the U-tract.** In the ViennaRNA fold of the Tφ window the U-run (0-based 43-48) starts within the 3' arm of the stem (stem ends at index 44), i.e. gap 0; the allowed distance is not published.
4. **ASSUMPTION: a 3'-end self-complementary stem of ≥ 3 bp at the transcript 3' end is a risk flag.** Gholamalipour 2018 reports hairpins with a 2–3 bp stem and 4-nt loop suffice; Cazenave 1994 says "even marginally stable". No quantitative threshold, so reported as an advisory with the measured stem length, never as a hard error.
5. **ASSUMPTION: ranking of linearisation candidates** — extra bases 0 first, then blunt/5' overhang before 3' overhang. NEB states a preference for blunt/5'; Mu 2018 shows the 3' overhang is worst; the relative order between "5' overhang with extra bases" and "blunt" is not sourced.
6. **ASSUMPTION: Dunn & Studier 1983 full text was not opened** (no abstract in PubMed, publisher paywalled). Its content enters only through the RefSeq record that cites it.

---

## Recommendations for Test Coverage

1. **MUST:** `T7PromoterCore` equals the oracle `core_18mer` (TAATACGACTCACTATAG), 18 nt, ending in the +1 G; `T7PromoterConsensus` equals oracle `consensus_m17_p6` — Evidence: RefSeq NC_001604.1 + oracle meta row.
2. **MUST:** `FindT7Promoters` locates the promoter of every oracle template at index 0, +1 at index 17, strand +; reverse-complemented template is found on the minus strand — Evidence: RefSeq feature convention ("first nucleotide of the RNA").
3. **MUST:** the 17 RefSeq promoter windows: exact-match search with 0 mismatches finds exactly the 6 windows equal to the consensus; with the core 18-mer all windows with the core are found — Evidence: oracle `t7_promoter_refseq` rows.
4. **MUST:** a stem-loop followed by six U (Tφ window) is flagged as a Tφ-type termination signal ending at the G; the same hairpin without the U-tract is not — Evidence: Macdonald 1993/1994 abstracts, oracle `tphi_refseq` and `tphi_without_u_tract`.
5. **MUST:** poly(A) (A40) and C12 are not termination signals; U8 is flagged (U-rich), PTH `TTTTCTTG` is flagged — Evidence: Macdonald 1993 point 3; Macdonald 1994 point 3.
6. **MUST:** for every oracle template and every panel enzyme the site count and positions used by the design equal Biopython (linear and circular) — reuse of `RestrictionAnalyzer`; Evidence: oracle `sites`.
7. **MUST:** unique-site rule — a candidate has exactly one site on the plasmid; T2 (BspQI twice) yields no BspQI/SapI candidate; T7 EcoRI inside the insert is rejected — Evidence: NEB point 1, Grier 2016 point 1, oracle `unique_cutters_circular`.
8. **MUST:** run-off geometry: extra bases for T1 BspQI/SapI = 0, T3 = 11, T4 KpnI = 1, T5 EcoRI = 5, T6 SmaI = 3 — Evidence: oracle + hand derivation above.
9. **MUST:** BspQI/SapI reverse-oriented site placed after poly(A) is reported as scarless run-off at the poly(A) end (extra 0, poly(A) fully preserved) — Evidence: NEB points 2-3.
10. **MUST:** overhang classes reported (5', 3', blunt) and a 3' overhang candidate carries a dsRNA-risk note — Evidence: Mu 2018 point 2, NEB point 2.
11. **MUST:** a unique site inside the poly(A) tract / upstream of its end (negative extra) is flagged as truncating the poly(A) — Evidence: derivation (run-off end < poly(A) end) and Grier 2016.
12. **SHOULD:** circular vs linear: T8 BsaI is found only circular; the plasmid is analysed circular — Evidence: oracle T8 row; Biopython docs.
13. **SHOULD:** 3'-end self-complementarity advisory (ASSUMPTION 4); thresholds exposed as options.
14. **SHOULD:** null / empty / non-ACGT template, poly(A) interval outside the template, unknown enzyme name — exceptions per neighbouring MolTools classes.
15. **COULD:** invariants — reverse-complementing the whole template preserves candidate set and extra bases; deterministic output order.

---

## Sources tried and not opened (unreachable)

- Dunn & Studier 1983 full text (doi 10.1016/s0022-2836(83)80282-4): PubMed has no abstract; publisher paywalled.
- Milligan 1987 full text: PMC PDF behind a proof-of-work page (not bypassed); OUP PDF 403; Europe PMC fullTextXML 500; scispace/typeset mirror returned empty. Abstract only.
- NEB "T7 RNA polymerase promoter" usage-guideline page, NEB blog "8 tips ... restriction enzyme ... mRNA vaccine", Takara BspQI vector page: HTTP 403. Replaced by the NEB brochure PDF (opened).
- bioRxiv preprint of Mu 2018 (HTTP 429); the PMC full text was used instead.
- Macdonald 1993/1994 full texts: paywalled; abstracts only. Tφ and PTH DNA sequences therefore come from RefSeq (Tφ) and from the 8-nt motif quoted in the abstract (PTH).

---

## References

1. Dunn JJ, Studier FW (1983). Complete nucleotide sequence of bacteriophage T7 DNA and the locations of T7 genetic elements. J Mol Biol 166:477-535. https://doi.org/10.1016/s0022-2836(83)80282-4 (content used via RefSeq NC_001604.1: https://www.ncbi.nlm.nih.gov/nuccore/NC_001604.1)
2. Milligan JF, Groebe DR, Witherell GW, Uhlenbeck OC (1987). Oligoribonucleotide synthesis using T7 RNA polymerase and synthetic DNA templates. Nucleic Acids Res 15:8783-8798. https://doi.org/10.1093/nar/15.21.8783
3. Macdonald LE, Zhou Y, McAllister WT (1993). Termination and slippage by bacteriophage T7 RNA polymerase. J Mol Biol 232:1030-1047. https://doi.org/10.1006/jmbi.1993.1458
4. Macdonald LE, Durbin RK, Dunn JJ, McAllister WT (1994). Characterization of two types of termination signal for bacteriophage T7 RNA polymerase. J Mol Biol 238 (1994), PMID 8158645. https://doi.org/10.1006/jmbi.1994.1277
5. Cazenave C, Uhlenbeck OC (1994). RNA template-directed RNA synthesis by T7 RNA polymerase. PNAS 91:6972. https://doi.org/10.1073/pnas.91.15.6972
6. Nacheva GA, Berzal-Herranz A (2003). Preventing nondesired RNA-primed RNA extension catalyzed by T7 RNA polymerase. Eur J Biochem 270 (2003), PMID 12654001. https://doi.org/10.1046/j.1432-1033.2003.03510.x
7. Mu X, Greenwald E, Ahmad S, Hur S (2018). An origin of the immunogenicity of in vitro transcribed RNA. Nucleic Acids Res 46:5239-5249. https://doi.org/10.1093/nar/gky177
8. Gholamalipour Y, Karunanayake Mudiyanselage A, Martin CT (2018). 3' end additions by T7 RNA polymerase are RNA self-templated, distributive and diverse in character. Nucleic Acids Res 46:9253. https://doi.org/10.1093/nar/gky896
9. Grier AE, Burleigh S, Sahni J, et al. (2016). pEVL: a linear plasmid for generating mRNA IVT templates with extended encoded poly(A) sequences. Mol Ther Nucleic Acids 5:e306. https://doi.org/10.1038/mtna.2016.21
10. New England Biolabs. RNA Synthesis Brochure. https://www.neb.com/en/-/media/nebus/files/brochures/rna_synthesis_brochure.pdf
11. Roberts RJ, et al. REBASE (via the repo table `rebase_enzymes.tsv`); Cock PJA et al. (2009) Biopython, Bioinformatics 25:1422, https://doi.org/10.1093/bioinformatics/btp163; Lorenz R et al. (2011) ViennaRNA Package 2.0, https://doi.org/10.1186/1748-7188-6-26

---

## Correction 2026-12-23: the +1 position is variable (defect reported by MRNA-ASSEMBLE-001)

The first version of this unit matched the 18-nt core `TAATACGACTCACTATAG` (-17..+1) and so required +1 = G. The sources already above show that only -17..-1 (`TAATACGACTCACTATA`, 17 nt) is the conserved part: (1) RefSeq NC_001604.1 annotates the promoter as -17..+6 with +1 the first RNA nucleotide; in the 17 annotated promoters +1 is G in 15 and A in 2 (phiOL `TAATACAACTCACTATA|A|AGGAGA`, phi2.5 `TAATACGACTCACTATT|A|AGGGAA`; oracle rows `t7_promoter_refseq`, matching Kuzmine 2003 "15 begin with guanine"); (2) the TriLink CleanCap AG insert (MRNA-TAIL-CAP-001 Evidence, source 1) prescribes promoter `TAATACGACTCACTATA`, then +1 = A, +2 = G, replacing the promoter's G; (3) BNT162b2 (records OR134577.1, PP544446.1; MRNA-TAIL-CAP-001 Evidence S12): `TAATACGACTCACTATA` + `AG` + 51 nt + `ATG` (53 nt from +1 to ATG); (4) Imburgio 2000: T7 RNA polymerase requires a purine at the start.

Effect: `FindT7Promoters(template, 0)` returned nothing for AG-initiated templates (they matched only with at least 1 mismatch, +1 A against G), `AnalyzeTemplate` warned "No T7 promoter", and the circular `AssessLinearization` lost `+1`, measuring the extra bases in the supplied numbering. Numbers: the BNT162b2 start and the CleanCap AG insert gave 0 hits at 0 mismatches and 1 hit at 1 mismatch; the AG test plasmids (234 and 199 nt) gave extra bases -173 and a missing promoter instead of 61 and -100 (the values of the GG sibling plasmids).

Fix (additive): `FindT7PromoterCores` matches the 17-nt upstream part (`T7PromoterUpstream`) and records the +1 base (G or A; C/T not reported); `AnalyzeTemplate` and `AssessLinearization` use it. `FindT7Promoters` and its results are unchanged; the oracle windows and the 17 RefSeq counts (7 exact, 12, 14) are unchanged. `T7PromoterHit.PlusOneBase` is new (default 'G'); the MCP tool `mrna_ivt_find_promoters` gets `plus_one_purine` (default false) and reports `plusOneBase`.

## Change History

- **2026-12-23**: Initial documentation (MRNA-IVT-001, phases U1-U2).
- **2026-12-23**: Correction: +1 is variable (G or A); `FindT7PromoterCores` added.
