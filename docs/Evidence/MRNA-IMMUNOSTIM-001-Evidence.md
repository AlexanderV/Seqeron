# Evidence Artifact: MRNA-IMMUNOSTIM-001

**Test Unit ID:** MRNA-IMMUNOSTIM-001
**Algorithm:** Innate-immune-sensing risk profile of an in-vitro-transcribed (IVT) mRNA sequence — TLR7/8 ssRNA stimulatory motifs, unmodified-uridine content versus nucleoside modification, RIG-I / MDA5 dsRNA risk from the folded sequence, 5' end (cap) and 3'-extension susceptibility, CpG content
**Date Collected:** 2026-12-23
**Proposed class:** `MrnaImmunostim` in `src/Seqeron/Algorithms/Seqeron.Genomics.MolTools/MrnaImmunostim.cs` (no code written in this phase)

Research-grade, alpha, not for clinical or diagnostic use.

Attribution notes found while opening the sources (the unit brief named some items loosely): the dsRNA by-product paper "Mu 2018" is **Mu, Greenwald, Ahmad, Hur**, NAR 46:5239; the T7 3'-extension paper is **Gholamalipour, Karunanayake Mudiyanselage, Martin**, NAR 46:9253; "Baiersdorfer 2019" is **Baiersdörfer et al.**, Mol Ther Nucleic Acids 15:26 (DOI 10.1016/j.omtn.2019.02.018); the Diebold 2004 paper DOI is 10.1126/science.1093616 (not ...093684). The Forsbach 2008 TLR8 motif *sequences* could not be opened (see "Unreachable").

---

## Online Sources

### Heil et al. (2004), Science 303:1526 — "Species-specific recognition of single-stranded RNA via Toll-like receptor 7 and 8"

**URL:** https://doi.org/10.1126/science.1093620 (PMID 14976262)
**Retrieved by:** Europe PMC REST `search?query=DOI:10.1126/science.1093620&resultType=core` (abstract); the 20-mer sequence from two independent open documents: the Bauer-lab doctoral thesis PDF (mediatum.ub.tum.de/doc/603462/document.pdf, `pdftotext`, section 3 "RNA40 / RNA41 / RNA42") and the open-access paper PMC7037604 (Table 1, oligonucleotide ORN-1) via Europe PMC `fullTextXML`; PMC8814444 (open access) describes RNA40 as "a single-stranded (ss) GU-rich sequence from the U5 region of HIV-1 RNA".
**Accessed:** 2026-12-23
**Authority rank:** 1 for the abstract (primary paper); the sequence is rank 4 (thesis + secondary open-access papers; primary full text is paywalled)

**Key Extracted Points:**

1. **Abstract (verbatim):** "We report that guanosine (G)- and uridine (U)-rich ssRNA oligonucleotides derived from human immunodeficiency virus-1 (HIV-1) stimulate dendritic cells (DC) and macrophages to secrete interferon-alpha and proinflammatory, as well as regulatory, cytokines. By using Toll-like receptor (TLR)-deficient mice and genetic complementation, we show that murine TLR7 and human TLR8 mediate species-specific recognition of GU-rich ssRNA."
2. **RNA40 (thesis text, verbatim):** "RNA40: 5'-GCCCGUCUGUUGUGUGACUC-3' HIV-1 U5 Region Nukleotide 108-127"; "RNA41: 5'-GCCCGACAGAAGAGAGACAC-3' U-A Austausch von RNA40" (all U replaced by A); "RNA42: 5'-ACCCAUCUAUUAUAUAACUC-3' G-A Austausch von RNA 40". The thesis is a secondary German-language document, used only to corroborate the sequence.
3. PMC7037604 Table 1 lists `ORN-1 GCCCGUCUGUUGUGUGACUC` (identical 20-mer); PMC8814444 names this ligand "RNA40".
4. Derived by hand and by the oracle: RNA40 has G = 6 (indices 0,4,8,11,13,15) and U = 7 (5,7,9,10,12,14,18), so its G+U fraction is 13/20 = 0.65 and its U fraction 7/20 = 0.35.

### Diebold et al. (2004), Science 303:1529 — "Innate antiviral responses by means of TLR7-mediated recognition of single-stranded RNA"

**URL:** https://doi.org/10.1126/science.1093616 (PMID 14976261)
**Retrieved by:** Europe PMC REST search by DOI (abstract). Full text paywalled (science.org 403).
**Accessed:** 2026-12-23
**Authority rank:** 1 (abstract only)

**Key Extracted Points (abstract, verbatim):**

1. "Single-stranded RNA (ssRNA) molecules of nonviral origin also induce TLR7-dependent production of inflammatory cytokines. These results identify ssRNA as a ligand for TLR7 and suggest that cells of the innate immune system sense endosomal ssRNA to detect infection by RNA viruses." — ssRNA as a TLR7 ligand; the abstract gives no sequence motif, so Diebold 2004 supplies **no motif** to this unit (only the ligand class).

### Hornung et al. (2005), Nat Med 11:263 — "Sequence-specific potent induction of IFN-alpha by short interfering RNA in plasmacytoid dendritic cells through TLR7"

**URL:** https://doi.org/10.1038/nm1191 (PMID 15723075)
**Retrieved by:** Europe PMC REST (abstract). Full text (nature.com) redirects to an identity provider and was not opened. The 9-mer is quoted by three independent open documents, all opened: (a) Goodchild et al. 2009 BMC Immunol 10:40 (PDF `bmcimmunol.biomedcentral.com/track/pdf/10.1186/1471-2172-10-40`, `pdftotext`; cites Hornung 2005 and Judge 2005 as refs 21 and 24); (b) PMC5362589 (Mol Ther Nucleic Acids review) via WebFetch; (c) patent text found by WebSearch quoting the paper ("Based on the overlapping sequence of two siRNAs with potent IFN-alpha inducing activity we were able to identify an immunostimulatory single-stranded RNA sequence consisting of 9 bases (5'GUCCUUCAA 3')").
**Accessed:** 2026-12-23
**Authority rank:** 1 for the abstract; the motif sequence is rank 4 (three secondary quotations; primary full text not opened)

**Key Extracted Points:**

1. **Abstract (verbatim):** "some siRNA sequences, independent of their GU content, are potent stimuli of IFN-alpha production. Localization of the immunostimulatory motif on the sense strand of a potent IFN-alpha-inducing siRNA allowed dissection of immunostimulation and target silencing ... Immunostimulation by siRNA was absent in TLR7-deficient mice."
2. **Motif:** the 9-nt sequence **5'-GUCCUUCAA-3'** (PMC5362589: "the nine bases at the 3' end (5'-GUCCUUCAA-3') of the siRNA sense strand" controlled activity in pDC; BMC Immunol: "specific G and U rich TLR7 stimulatory motifs (GUCCUUCAA and UGUGU)").
3. Note the abstract's statement that the activity is **independent of GU content**: a GU-fraction alone is not a faithful Hornung criterion; the motif is a specific sequence.

### Judge et al. (2005), Nat Biotechnol 23:457 — "Sequence-dependent stimulation of the mammalian innate immune response by synthetic siRNA"

**URL:** none opened. Citation as printed in Goodchild 2009, ref 24: "Judge AD, Sood V, Shaw JR, Fang D, McClintock K, MacLachlan I: Sequence-dependent stimulation of the mammalian innate immune response by synthetic siRNA. Nat Biotechnol 2005, 23:457-62." The DOI was not resolved (nature.com requires an identity-provider redirect), so none is given.
**Retrieved by:** secondary quotations only — PMC5362589 ("The immunostimulatory motifs 5'-UGU-3' and 5'-UGUGU-3' were identified", attributed to Judge et al., 2005) and BMC Immunol 10:40 (UGUGU as TLR7 motif, refs 21 and 24).
**Accessed:** 2026-12-23
**Authority rank:** 4 (secondary quotation of a primary paper; primary not opened) — the motifs UGU and UGUGU are therefore recorded as secondary-sourced; see ASSUMPTION A1.

**Key Extracted Points:** motifs 5'-UGUGU-3' and 5'-UGU-3' identified as immunostimulatory in siRNA (BMC Immunol sentence: "specific G and U rich TLR7 stimulatory motifs (GUCCUUCAA and UGUGU) have been identified in the single strand components of two siRNA duplexes").

### Schwabe/Gantier (via PMC5362589) — uridine-count observation

**URL:** https://pmc.ncbi.nlm.nih.gov/articles/PMC5362589 (Mol Ther Nucleic Acids review)
**Retrieved by:** WebFetch of the open PMC page; **Accessed:** 2026-12-23; **Authority rank:** 4 (review quoting Gantier et al. 2010, ref 39 there).
**Key Extracted Points:** "TLR7 and TLR8 identify GU-rich short ssRNA" (Schwabe 2006); "Uridine/adenosine and uridine/guanosine nucleotides within the immunostimulatory RNA" enable sensing by TLR8 and TLR7 respectively (Olejniczak 2011); "immunostimulation required four or more uridines" at a 90 nmol/L ssRNA dose, and cytokine induction increased with the uridine level (Gantier 2010). Rank 4: used only to label a documented (not authoritative) uridine-count threshold, see A5.

### Tanji et al. (2015), Nat Struct Mol Biol 22:109 and Krüger et al. (2015), EMBO Rep 16:1656 — TLR8 recognition

**URLs:** https://doi.org/10.1038/nsmb.2943 (abstract via Europe PMC); https://doi.org/10.15252/embr.201540861 (abstract via Europe PMC + the open PMC4687425 page via WebFetch).
**Accessed:** 2026-12-23; **Authority rank:** 1.
**Key Extracted Points:**
1. Tanji 2015 (abstract): "TLR8 recognized two degradation products of ssRNA—uridine and a short oligonucleotide ... both binding sites were essential for activation of TLR8 by ssRNA" — TLR8 senses uridine plus short oligonucleotides, i.e. its ligand depends on uridine.
2. Krüger 2015 (PMC4687425, WebFetch): "Our data imply UR/URR rather than mere UG/UGG as RNA ligand consensus motif"; also UAA and UGA activated TLR8; UAU a TLR7-prone motif in an mt-derived ORN. The paper does **not define R** (the page states so). Using IUPAC R = A/G is an ASSUMPTION (A2). Forsbach 2008 is not in this paper's reference list.

**Krüger 2015 full text re-opened for audit item C6** (Europe PMC `https://www.ebi.ac.uk/europepmc/webservices/rest/PMC4687425/fullTextXML`, HTTP 200, 130 117 B, retrieved 2026-12-23 with `curl -A "Seqeron-review/1.0"`; authority rank 1, CC BY-NC-ND). Verbatim passages that define the motif:

- Title: "Human TLR8 senses UR/URR motifs in bacterial and mitochondrial RNA".
- Abstract: "endogenous and ectopically expressed TLR8 confers responsiveness in a **UR/URR RNA ligand consensus motif**-dependent manner".
- Introduction: "Ligand recognition of TLR8 was found to be promiscuous, in that its ligand consensus motif was **broader than "UGG"**, since **"UAA" and "UGA" motifs were also activating**."
- Figure 3 title: "TLR8 recognizes UR/URR motif containing RNA".
- Results: "U-less Sa12 containing a CGG motif failed to activate TLR8, while its mutant Sa12s6U carrying an A6U mutation resulting in containment of a **UAA** motif, included in duplicate in BtmtD3_4, while HsmtD1 carries a **UGA** motif, strongly activated cells (Fig 3 E-H). **Our data imply UR/URR rather than mere UG/UGG as RNA ligand consensus motif** (Figs 3 F and H, and EV3 B)."
- Concluding remarks: rRNAs "activate hTLR8 with their **UR/URR motif segments**".
- Also: "*mtPTL carrying a TLR7-prone "UAU" motif activated the murine immune system at all and through TLR7" (a TLR7, not TLR8, statement).
- The ORN sequences (Sa19, Sa12, Sa12s6U, HsmtD1, BtmtD3_4) appear **only inside the figure images** (Fig 1B alignment, Fig EV1 B/EV3 B); the Materials and Methods list reagents and doses but no oligoribonucleotide sequence. Grep of the flattened full text for runs of >= 8 ACGU characters returns four unrelated hits. **No ORN sequence is therefore citable from this paper** — the C6 tests use hand-counted short strings only, as the audit requires.
- Instances of URR named in the paper: **UAA**, **UGA**, **UGG**; instances of UR: UG, UA. Union of the published-activating set is consistent with IUPAC R = A/G, which remains ASSUMPTION A2 (the paper itself never writes "R = A or G").

### Forsbach et al. (2008), J Immunol 180:3729 — "Identification of RNA sequence motifs stimulating sequence-specific TLR8-dependent immune responses"

**URL:** https://doi.org/10.4049/jimmunol.180.6.3729 (PMID 18322178)
**Retrieved by:** Europe PMC REST (abstract). journals.aai.org returned 403; PMC has no copy; researchgate/pubmed were not opened for the sequences.
**Accessed:** 2026-12-23; **Authority rank:** 1 (abstract only)
**Key Extracted Points (abstract):** "we identified single-stranded RNA sequences containing defined sequence motifs that either preferentially activate human TLR8-mediated as opposed to TLR7- or TLR7/8-mediated immune responses ... The TLR8-specific RNA sequences are able to trigger cytokine responses from human and bovine but not from mouse, rat, and porcine immune cells ... two classes of single-stranded TLR7/8 and TLR8 RNA agonists". **The motif sequences are not in the abstract and the full text was unreachable: the Forsbach TLR8 motifs are BLOCKED (not implemented)**; a WebSearch snippet mentioning UUAU repeats on a vendor page is not citable.

### Karikó et al. (2005), Immunity 23:165 — "Suppression of RNA recognition by Toll-like receptors: the impact of nucleoside modification and the evolutionary origin of RNA"

**URL:** https://doi.org/10.1016/j.immuni.2005.06.008 (PMID 16111635)
**Retrieved by:** Europe PMC REST (abstract); cell.com full text returned 403.
**Accessed:** 2026-12-23; **Authority rank:** 1 (abstract only)
**Key Extracted Points (abstract, verbatim):** "RNA signals through human TLR3, TLR7, and TLR8, but incorporation of modified nucleosides m5C, m6A, m5U, s2U, or pseudouridine ablates activity. Dendritic cells (DCs) exposed to such modified RNA express significantly less cytokines and activation markers than those treated with unmodified RNA ... nucleoside modifications suppress the potential of RNA to activate DCs." — The set of activity-ablating modifications named in the abstract: **m5C, m6A, m5U, s2U, pseudouridine (Ψ)**.

### Karikó et al. (2008), Mol Ther 16:1833 — "Incorporation of pseudouridine into mRNA yields superior nonimmunogenic vector ..."

**URL:** https://doi.org/10.1038/mt.2008.200 (PMID 18797453; PMC2775451)
**Retrieved by:** Europe PMC REST (abstract); the PMC full text returned only a verification page and was not opened.
**Accessed:** 2026-12-23; **Authority rank:** 1 (abstract only)
**Key Extracted Points (abstract, verbatim):** "mRNAs containing pseudouridines have a higher translational capacity than unmodified mRNAs ... Even at higher doses, only the unmodified mRNA was immunogenic, inducing high serum levels of interferon-alpha (IFN-alpha). These findings indicate that nucleoside modification is an effective approach to enhance stability and translational capacity of mRNA while diminishing its immunogenicity in vivo."

### Karikó et al. (2011), Nucleic Acids Res 39:e142 — "Generating the optimal mRNA for therapy: HPLC purification eliminates immune activation ..."

**URL:** https://doi.org/10.1093/nar/gkr695 (PMID 21890902, PMC3241667)
**Retrieved by:** Europe PMC REST `fullTextXML` (full text, opened and grepped) and WebFetch of the PMC page.
**Accessed:** 2026-12-23; **Authority rank:** 1
**Key Extracted Points:**
1. (Introduction, verbatim) "RNA transcribed in vitro by phage polymerase contains multiple contaminants, including short RNAs produced by abortive initiation events and double-stranded (ds)RNAs generated by self-complementary 3' extension, RNA-primed transcription from RNA templates and RNA-dependent RNA polymerase activity."
2. (Results, verbatim) "Three of the known mechanisms that produce contaminants during in vitro transcription, self-complementary 3' extension, RNA-primed transcription from RNA templates and RNA-dependent RNA polymerase activity can result in dsRNA of various lengths."
3. Contaminants "including double-stranded RNA" in nucleoside-modified IVT RNA are responsible for residual immune activation; HPLC removal gave mRNA that "does not induce IFNs and inflammatory cytokines"; "unmodified mRNAs were translated significantly better following purification, [but] they still induced high levels of cytokine secretion" — unmodified U-containing mRNA remains immunogenic after dsRNA removal.
4. dsRNA detection with the J2/K1 antibodies requires at least 40 bp (paper text, via WebFetch); incorporation of modified nucleosides reduces activation of "TLR3, TLR7 and TLR8, RIG-I and PKR" (refs 21, 22 = Karikó 2005, Hornung 2006, 23 = Nallagatla 2008).

### Baiersdörfer et al. (2019), Mol Ther Nucleic Acids 15:26 — "A Facile Method for the Removal of dsRNA Contaminant from In Vitro-Transcribed mRNA"

**URL:** https://doi.org/10.1016/j.omtn.2019.02.018 (PMID 30933724, PMC6444222)
**Retrieved by:** Europe PMC REST `fullTextXML` (opened and grepped) and WebFetch.
**Accessed:** 2026-12-23; **Authority rank:** 1
**Key Extracted Points:**
1. dsRNA is "a transcriptional by-product" and the "major contaminant in the IVT mRNA" (abstract); origin (Introduction, as relayed by WebFetch): "the short abortive RNA fragments and the 3' end of the full-length RNA can prime complementary RNA synthesis", plus "a promoter-independent transcription of full-length anti-sense RNA".
2. Length facts: cellulose chromatography removes dsRNA "longer than 30 bp" (21-bp dsRNA mostly stays unbound; "at least 90% of the dsRNA contaminants" removed regardless of length, sequence and nucleoside composition); the J2 antibody detects dsRNA of at least 40 bp, signal correlated with dsRNA of 50 bp or longer; the ladder tested ranged 21 to 500 bp.
3. Sensors (introduction): "TLR3, RIG-I, and MDA5 trigger cytokine secretion, including type I interferons"; (discussion, verbatim from the full text) "U-containing IVT mRNA induces a strong IFN-α response, even after cellulose purification ... This response, however, is not dsRNA dependent but due to the activation of TLR7 by single-stranded U-containing mRNA" (cites Diebold 2004); the 1-methylpseudouridine mRNA "no longer induced interferon (IFN)-α" after purification.

### Mu, Greenwald, Ahmad, Hur (2018), Nucleic Acids Res 46:5239 — "An origin of the immunogenicity of in vitro transcribed RNA"

**URL:** https://doi.org/10.1093/nar/gky177 (PMC6007322)
**Retrieved by:** WebFetch + Europe PMC `fullTextXML` (opened and grepped); **Accessed:** 2026-12-23; **Authority rank:** 1
**Key Extracted Points:**
1. (Introduction, verbatim) "RIG-I recognizes dsRNA termini, in particular the 5' triphosphate group (5'ppp), while MDA5 recognizes long (>~0.5–1 kb) dsRNA in a manner that depends on the duplex length, not 5'ppp."
2. The immunogenic by-product is "a ~500 bp dsRNA" formed by the intended sense transcript and "its fully complementary antisense transcript", "produced by transcription in reverse orientation from the promoter-less DNA end"; 3'-RACE is "inconsistent with the idea that a long complementary 3' extension is responsible for the observed" duplex (i.e. for this paper's dsRNA the 3'-extension model was tested and not supported).
3. "Ψ, m1Ψ and m5C, but not m6A, suppressed dsRNA byproduct formation"; the modifications "had minimal impact on the MDA5-stimulatory activity of the dsRNA" itself.

### Gholamalipour, Karunanayake Mudiyanselage, Martin (2018), Nucleic Acids Res 46:9253

**URL:** https://doi.org/10.1093/nar/gky896 (PMC6182178); **Retrieved by:** WebFetch + Europe PMC `fullTextXML`; **Accessed:** 2026-12-23; **Authority rank:** 1
**Key Extracted Points:** "product RNA rebinds to the polymerase and self-primes (in cis) generation of a hairpin duplex"; "primer extension occurs predominantly by RNA folding back on itself as the template"; transcripts "could form hairpins with a 2–3 base pair stem and a 4-base loop"; "there are 8 bases between the bases forming the terminal base pair" (Results). The article makes no statement on immunogenicity or RIG-I.

### Hornung et al. (2006), Science 314:994 and Schlee et al. (2009), Immunity 31:25 — RIG-I ligand

**URLs:** https://doi.org/10.1126/science.1132505 (PMID 17038590); https://doi.org/10.1016/j.immuni.2009.05.008 (PMID 19576794, PMC2824854). **Retrieved by:** Europe PMC REST (abstracts); **Accessed:** 2026-12-23; **Authority rank:** 1 (abstracts)
**Key Extracted Points (abstracts, verbatim):**
1. Hornung 2006: "the 5'-triphosphate end of RNA generated by viral polymerases is responsible for ... RIG-I-mediated detection of RNA molecules. Detection of 5'-triphosphate RNA is abrogated by capping of the 5'-triphosphate end or by nucleoside modification of RNA".
2. Schlee 2009: "synthetic single-stranded 5' triphosphate oligoribonucleotides were unable to bind and activate RIG-I. Conversely, the addition of the synthetic complementary strand resulted in optimal binding and activation of RIG-I. Short double-strand conformation with base pairing of the nucleoside carrying the 5' triphosphate was required. RIG-I activation was impaired by a 3' overhang at the 5' triphosphate end."

### Krieg et al. (1995), Nature 374:546 and Hemmi et al. (2000), Nature 408:740 — CpG / TLR9

**URLs:** https://doi.org/10.1038/374546a0 (PMID 7700380); https://doi.org/10.1038/35047123 (PMID 11130078). **Retrieved by:** Europe PMC REST (abstracts); **Accessed:** 2026-12-23; **Authority rank:** 1 (abstracts)
**Key Extracted Points (verbatim):** Krieg: "bacterial DNA and synthetic oligodeoxynucleotides containing unmethylated CpG dinucleotides induce murine B cells to proliferate ... Optimal B-cell activation requires a DNA motif in which an unmethylated CpG dinucleotide is flanked by two 5' purines and two 3' pyrimidines." Hemmi: "cellular response to CpG DNA is mediated by a Toll-like receptor, TLR9"; "mammalian DNA has a low frequency of CpG dinucleotides, and these are mostly methylated". **Both sources are about unmethylated CpG in DNA.** Neither supports TLR9 sensing of an mRNA's CpG; therefore the CpG module is reported as a **DNA-template / residual-DNA property** only (A6), never added to the RNA innate-sensing risk.

### Repository facts (rank 3, read, not executed)

- `RnaSecondaryStructure.PredictStructureMfe` / `CalculateMfeStructure` (Turner-2004 MFE, `src/Seqeron/Algorithms/Seqeron.Genomics.Analysis/RnaSecondaryStructure.cs`) is the structure source (reuse; no re-implementation). The independent oracle is ViennaRNA 2.8.0 `RNA.fold` (default parameters, 37 °C); the T7 Tφ window reproduces the MFE −22.8 kcal/mol already recorded in the MRNA-IVT-001 Evidence.
- CpG observed/expected exists in `SequenceStatistics.cs` / `EpigeneticsAnalyzer`; the unit reuses/delegates it where signatures fit (DUP_MAP check at U5).
- Cap and 5' initiator handling is MRNA-TAIL-CAP-001 (cap type is an **input** here); nucleoside-modification chemistry is MRNA-MODNUC-001 (the modified fraction of uridines is an **input** here).

### Unreachable (listed, not cited as opened)

Heil 2004, Diebold 2004, Hornung 2005, Judge 2005, Forsbach 2008, Karikó 2005 and 2008 full texts (publisher walls: science.org 403, nature.com identity-provider redirect, journals.aai.org 403, cell.com 403, PMC verification page for PMC2775451). Tried: WebFetch on each, Europe PMC `fullTextXML` (only open-access PMC papers return text), curl of the nature.com PDF (returned JavaScript). The **Forsbach 2008 TLR8 motif sequences and the exact Judge 2005 / Hornung 2005 experimental windows are therefore not available**; only the abstracts and secondary quotations above were used.

#### C7 retry, audit round 1 (2026-12-23) — Forsbach 2008 / Judge 2005 / Hornung 2005 full text

Every attempt below was run from this sandbox with `curl -A "Seqeron-review/1.0"` (no owner identity in any request; the Unpaywall `email` parameter carried the placeholder `seqeron-review@example.invalid`, never an owner address). HTTP code and payload verdict per attempt:

| # | Target | Request | Code | Result |
|---|--------|---------|------|--------|
| 1 | Forsbach 2008 | `https://journals.aai.org/jimmunol/article-pdf/180/6/3729/1250261/zim00608003729.pdf` | 200 | 1 451 B `text/html` JavaScript proof-of-work bot check, not a PDF |
| 2 | Forsbach 2008 | `https://www.jimmunol.org/content/180/6/3729.full.pdf` | 403 | publisher wall (5 009 B error page) |
| 3 | Forsbach 2008 | Unpaywall `api.unpaywall.org/v2/10.4049/jimmunol.180.6.3729` | 200 | `is_oa: true`, `oa_status: bronze`; the only `url_for_pdf` is `journals.aai.org/.../983301/zim00608003729.pdf` |
| 4 | Forsbach 2008 | the Unpaywall PDF URL of #3 | 200 | 1 540 B `text/html`, same proof-of-work bot check |
| 5 | Forsbach 2008 | Semantic Scholar `api.semanticscholar.org/graph/v1/paper/DOI:10.4049/jimmunol.180.6.3729` | 200 | `isOpenAccess: true`, `openAccessPdf.status: BRONZE`, same bot-walled URL, no repository copy |
| 6 | Forsbach 2008 | OpenAlex `api.openalex.org/works/doi:10.4049/jimmunol.180.6.3729` | 200 | `oa_status: bronze`, `any_repository_has_fulltext: false`, same URL |
| 7 | Forsbach 2008 | `archive.org/wayback/available?url=journals.aai.org/.../zim00608003729.pdf` | 503 | "Internet Archive services are temporarily offline" |
| 8 | Forsbach 2008 | CORE `api.core.ac.uk/v3/search/works/?q=doi:"10.4049/jimmunol.180.6.3729"` | 429 | rate-limited, no result |
| 9 | Forsbach 2008 | `scholar.archive.org/search?q="Identification of RNA Sequence Motifs Stimulating Sequence-Specific TLR8..."` | 200 | "Rate limit reached" HTML page, no record |
| 10 | Forsbach 2008 | Europe PMC `MED/18322178/citations` (pages 1-2, 254 citations) | 200 | citation records carry no `pmcid`, so no direct route to open copies |
| 11 | Forsbach 2008 | Europe PMC `search?query=CITES:18322178_MED AND OPEN_ACCESS:Y` | 200 | 108 open-access citing papers; 100 `fullTextXML` bodies downloaded and grepped for "Forsbach" (151 context windows). All but four are bibliography entries; the four in-text quotations are listed below |
| 12 | Judge 2005 | Europe PMC `search?query=TITLE:"Sequence-dependent stimulation of the mammalian innate immune response by synthetic siRNA"` | 200 | PMID 15778705, DOI `10.1038/nbt1081`, `pmcid: none`, `isOpenAccess: N` |
| 13 | Judge 2005 | Unpaywall `api.unpaywall.org/v2/10.1038/nbt1081` | 200 | `is_oa: false`, `oa_status: closed`, no OA location anywhere — Judge 2005 has no open copy |
| 14 | Hornung 2005 | Unpaywall `api.unpaywall.org/v2/10.1038/nm1191` | 200 | `is_oa: true`, `oa_status: green`, single repository location `https://doi.org/10.48620/90718` |
| 15 | Hornung 2005 | `https://doi.org/10.48620/90718` (followed) | 200 | 7 276 B `text/html` titled "Making sure you're not a bot!" (Anubis challenge), no document |

**What the open corpus of #11 does contain** (opened Europe PMC full texts, authority rank 4 — secondary quotations of Forsbach 2008, never a reproduction of its motif table):

1. `PMC7017345` (Cells 9:186) Table 1, caption verbatim: "miRNAs contain hTLR8- and hTLR7/8-activating sequence motifs, as described by Forsbach et al. [4]." The table annotates miRNAs, not the motif list; the union of its `hTLR8` cells is {UUAUA, UUAUU, UAUA, GUAC} and of its `hTLR7/8` cells {UCUC, UUUC, UUGU, UGUUC}. Body text: "miR-137-3p, which contains TLR8-recognizing motifs (UUAUU), activated human TLR8 exclusively".
2. `PMC8677043` verbatim: "Forsbach et al. systematically narrowed down GU-rich and AU-rich nt tri- and tetramers to be crucial for activation of human TLR7/8." — a description of the result, no sequences.
3. `PMC11101708` verbatim: "The sequence GUUGUGU found in let-7b is a TLR7 recognition motif first identified in ssRNA40 derived from HIV (Forsbach et al., 2008; Heil et al., 2004)."
4. `PMC10720541` verbatim: "TLR8 site 1 binds uridine and site 2 binds UN dinucleotides with a preference for UG, UA, or UU." (structural review; consistent with the Krüger UR/URR consensus of C6, not a Forsbach motif list.)

**Verdict (C7): data-blocked.** 15 distinct attempts, every route to the primary full text ends at a proof-of-work/bot challenge (journals.aai.org, the Hornung green repository), a 403, a rate limit or an offline service. No opened document reproduces the Forsbach 2008 motif table; the four quotations above are per-miRNA annotations and prose summaries, which are not a motif list and are mutually inconsistent in length and composition (`GUAC` as a "hTLR8" motif). They are therefore recorded here as context and are **not** entered into `FindStimulatoryMotifs`: a rank-4 fragment of a table is not a sourced motif set (README rule: ranks 4-5 are never the sole basis of a formula). Judge 2005 is confirmed fully closed (#13), so ASSUMPTION A1 (secondary quotation of UGU / UGUGU) cannot be upgraded either. LIMITATIONS proposal: `MRNA-IMMUNOSTIM-001` — "Forsbach 2008 TLR8 / TLR7-8 motif sequences: data-blocked, 15 attempts recorded in the Evidence file (publisher proof-of-work walls); Judge 2005 primary closed (Unpaywall `oa_status: closed`), its motifs stay rank-4 secondary."

---

## Documented Corner Cases and Failure Modes

### From Hornung 2005
1. **GU content is not the criterion:** the stimulatory siRNA sequences acted "independent of their GU content"; a high G+U fraction is neither necessary nor sufficient. The unit reports the exact-motif hits and a GU fraction as separate numbers.

### From Mu 2018 / Karikó 2011 / Baiersdörfer 2019 (dsRNA)
1. **Two different dsRNA origins:** (a) antisense transcript from the promoter-less template end (not a property of the mRNA sequence; MRNA-IVT-001 covers the template end), (b) 3' self-primed extension and abortive-RNA priming (depends on the 3' end and on complementarity to the transcript). Only (b) and the intramolecular folded helices are visible from the **RNA sequence**; the unit never claims to predict (a).
2. **MDA5 needs long dsRNA (> ~0.5-1 kb)** and RIG-I the duplex end with 5'ppp: an intramolecular helix of tens of bp (typical of an mRNA fold) is below the MDA5 length scale; the helix-length flags are reported with their source threshold and labelled as assay/removal facts, not as a validated risk cut-off (A3).
3. **Nucleoside modification lowers the dsRNA by-product but not the activity of an existing dsRNA** (Mu 2018): the modification fraction must not be applied to the dsRNA (MDA5) channel.
4. **U-containing mRNA stays TLR7-immunogenic after dsRNA removal** (Baiersdörfer 2019, Karikó 2011): the ssRNA (TLR7/8) channel is controlled by modification of U, independent of the dsRNA channel.

### From Hornung 2006 / Schlee 2009 (RIG-I)
1. **Capping or nucleoside modification abrogates 5'ppp detection;** a single-stranded 5'ppp RNA does not bind RIG-I; base pairing of the 5'-triphosphate nucleoside is needed; a 3' overhang at the 5'ppp end impairs activation. Hence: RIG-I 5'ppp risk = uncapped AND the 5'-terminal nucleotide base-paired in the fold with 3' overhang 0 (blunt) — the sourced conditions, with "uncapped" supplied by the caller.

### From Krieg 1995 / Hemmi 2000
1. **CpG relevance is DNA-only (unmethylated);** vertebrate DNA CpG is methylated and rare. A transcript's CpG count says nothing about TLR9 for the RNA.

---

## Hand computations (Derivations)

All below are independent of the C# code and are checked by the oracle (`tools/review/oracles/B32/mrna_immunostim_oracle.py`, ViennaRNA 2.8.0).

- **D1 overlapping motif counting.** `UGUGUGU` (7 nt): UGUGU occurs at 0-based 0 and 2; UGU at 0, 2, 4. Occurrences may overlap (every start index counts).
- **D2 Hornung 9-mer position.** `A×10 + GUCCUUCAA + A×10`: GUCCUUCAA at index 10; length 29; U = 3 (GUCCUUCAA = G,U,C,C,U,U,C,A,A has U at its indices 1, 4, 5).
- **D3 RNA40.** GCCCGUCUGUUGUGUGACUC: length 20, U = 7 (indices 5,7,9,10,12,14,18), G = 6 (0,4,8,11,13,15), G+U = 13 → 0.65, U fraction 0.35; the motif occurs once at index 0; UGU at 7, 10, 12; UGUGU at 10 (indices 10..14).
- **D4 stem-loop.** A perfect stem of n bp followed by a GAAA loop and its reverse complement has a longest uninterrupted helix of at least n; by construction n = 40 here; ViennaRNA gives exactly 40 (structure `(`×40 `....` `)`×40, MFE −81.6).
- **D5 3'-terminal hairpin.** `A×16 + GCCC AAAA GGGC`: the last nucleotide C pairs with the first G of GCCC: four stacked pairs G-C, C-G, C-G, C-G with a 4-nt loop; 3'-terminal helix = 4 bp (matches Gholamalipour "2-3 bp stem, 4-base loop" regime).
- **D6 panhandle.** `GGGCGC + A×24 + GCGCCC`: GGGCGC is the reverse complement of GCGCCC, so nt 0 pairs with nt 35 (last): 5'-end pair, 3' overhang = (n-1) - partner = 0 (blunt). With two extra A the partner is 35 and the overhang 2.
- **D7 CG.** `AACGUUGACGUCAACGCC` has 3 CG dinucleotides (starting at indices 2, 8, 14); RRCGYY hexamers (on DNA sense, AACGTT, GACGTC, AACGCC) start at 0, 6, 12.
- **D8 unmodified U.** unmodified U count = U × (1 − f), f in [0,1] the fraction of uridines replaced by a modified nucleoside (f = 1 → 0).

---

## Test Datasets

### Dataset: mrna_immunostim_oracle.jsonl.gz (36 rows)

**Source:** `tools/review/oracles/B32/mrna_immunostim_oracle.py`; ViennaRNA 2.8.0 (`RNA.fold`), Python regex for motifs and CG; sequences: NCBI nuccore OR134577.1 (BNT162b2 expression vector; 4190 nt from +1 to the record end), NCBI NC_001604.1 24161..24210 (T7 Tφ), designed cases. Rows `kind` = `motif`, `fold`, `cpg` per case id.

| Case id | Length | Reference values (oracle) |
|---------|--------|---------------------------|
| bnt162b2-transcript | 4190 | MFE −1423.3; longest uninterrupted helix 14 bp; 3'-terminal helix 0; 5' end unpaired; paired fraction 0.6005; U = 794 (0.1895); UGUGU ×7, UGU ×63, GUCCUUCAA ×0, RNA40 ×0; CG = 226, o/e 0.688, RRCGYY ×15 |
| t7-tphi-50nt | 50 | MFE −22.8; helix 15 (stem of the terminator hairpin) |
| hairpin-stem40-loopGAAA | 84 | MFE −81.6; helix 40; 5' pairs last nt (partner 83, overhang 0); 3'-terminal helix 40 |
| poly-A-100 / poly-U-30 | 100 / 30 | no pairs, helix 0 |
| three-prime-hairpin-GCCC-AAAA-GGGC | 28 | helix 4; 3'-terminal helix 4 |
| panhandle-blunt / panhandle-3p-overhang2 | 36 / 38 | 5' partner 35, overhang 0 / 2 |
| rna40-ref | 20 | RNA40 at 0, UGU 7,10,12, UGUGU 10; G+U 0.65 |
| hornung9-in-context, ugugu-overlap, cpg-krieg | 29, 7, 18 | D2, D1, D7 |

Provenance note: the sequence of RNA40 was cross-checked against two open documents (Evidence, Heil section); the BNT162b2 record lacks the published A30-linker-A70 at its end (it ends with an A32 stretch), so the transcript here is "+1 .. record end" — poly(A) is not part of any claim.

---

## Assumptions

1. **ASSUMPTION A1: Judge 2005 motifs UGU / UGUGU are applied as exact substrings** — the primary paper was not opened; the motifs are recorded from two secondary quotations (rank 4). They are reported as hits with `Source = "Judge 2005 (secondary quotation)"`; they are MUST tests only for exact-substring behaviour, not for a risk cut-off.
2. **ASSUMPTION A2: UR/URR (Krüger 2015) and the Forsbach 2008 TLR8 motifs are NOT implemented** — the paper does not define R (IUPAC R = A/G would be an unsourced reading), the pattern is so frequent in any mRNA that no threshold is derivable, and the Forsbach sequences are unreachable. Recorded as a documented limitation (BLOCKED part), not as an assumption inside code.
3. **ASSUMPTION A3: helix-length flags 30 bp / 40 bp / 500 bp** — 30 bp is the shortest length that cellulose chromatography removes (Baiersdörfer), 40 bp the J2/K1 detection limit (Karikó 2011, Baiersdörfer), ~500 bp the MDA5 length scale (Mu 2018: ">~0.5–1 kb"); these are assay/removal/length facts in the sources, **not** published immune-activation cut-offs for an intramolecular helix. The flags are named by their source fact (`AtLeastCelluloseRemovable30`, `AtLeastJ2Detectable40`, `MdaLengthScale500`) and the aggregate category is an ASSUMPTION.
4. **ASSUMPTION A4: the "uninterrupted helix" is the maximal run of stacked base pairs (i,j),(i+1,j-1),... of the MFE structure** — a bulge, internal loop or mismatch ends the run. The sources speak of "dsRNA of x bp"; a duplex with a single mismatch is usually still treated as dsRNA, so the uninterrupted length is a lower bound. Independent of source numbers.
5. **ASSUMPTION A5: 4 uridines (Gantier 2010, rank 4)** is not used as a threshold; the unit reports the U count, the U fraction and the unmodified-U count; no risk cut-off on U is claimed.
6. **ASSUMPTION A6: CpG is informational and DNA-only** — reported as CG count, observed/expected and RRCGYY hits of the DNA-sense strand and flagged `Tlr9RelevantToRna = false`; the relevance to residual template DNA is stated in the XML doc, not computed.
7. **ASSUMPTION A7: aggregate risk category** (Low / Elevated / High) is a transparent decision table over the sourced channels (see TestSpec §3), not a validated score; it is labelled research-grade and every contributing flag is returned separately.
8. **ASSUMPTION A8: the modified-uridine fraction is a caller input** — which nucleoside is used is MRNA-MODNUC-001; here f = 1 means all U replaced by a modification that Karikó 2005 lists as ablating (Ψ, m5U, s2U) or Mu 2018 / Baiersdörfer 2019 test (m1Ψ).
9. **ASSUMPTION A9: the structure comes from the repository's MFE and may differ from ViennaRNA on long sequences** — the oracle agreement on designed cases is expected to be exact; for the 4190-nt BNT162b2 transcript the repo's MFE and Vienna's are two Turner implementations (the C# code is a Turner-2004 re-implementation), so the differential test uses a stated tolerance (TestSpec S4) and does not assert Vienna's exact helix length.

---

## Recommendations for Test Coverage

1. **MUST Test:** the four motif strings are found at the oracle-given 0-based starts, with overlaps (D1, D2, D3) — Evidence: Heil 2004 (RNA40), Hornung 2005 (9-mer), Judge 2005 secondary (A1); oracle motif rows.
2. **MUST Test:** U/T equivalence and case-insensitivity: DNA-alphabet input gives the RNA result (transcribed sequence given as DNA coding strand) — Evidence: oracle rows normalise T→U; IVT transcripts are the RNA copy.
3. **MUST Test:** unmodified-U count = U × (1 − f); f = 1 gives 0 and suppresses the TLR7/8-ssRNA channel; f = 0 keeps it; the dsRNA channel is not scaled by f — Evidence: Karikó 2005, 2008, Mu 2018 point 3, Baiersdörfer 2019 point 3.
4. **MUST Test:** folded dsRNA metrics equal the independent reference on designed cases: stem-40 (helix 40), panhandle-blunt (partner 35, overhang 0), 3'-terminal hairpin (4), poly(A) (0), T7 Tφ (≥ 15 and MFE −22.8 within the repository's stated MFE tolerance) — Evidence: oracle fold rows (ViennaRNA 2.8.0), D4-D6.
5. **MUST Test:** RIG-I 5'ppp flag = uncapped AND 5' end paired with 3' overhang 0; capped → false; unpaired 5' end → false; overhang 2 → false — Evidence: Hornung 2006, Schlee 2009.
6. **MUST Test:** 3'-terminal helix ≥ 2 reported as a 3'-extension priming hazard; 0 for unpaired 3' end — Evidence: Gholamalipour 2018 ("2–3 base pair stem and a 4-base loop"); Karikó 2011.
7. **MUST Test:** CpG: CG count and RRCGYY positions of D7; `Tlr9RelevantToRna` is false and CpG does not change the risk category — Evidence: Krieg 1995 and Hemmi 2000 (DNA-only).
8. **SHOULD Test:** BNT162b2 transcript: reference counts (U 794, UGUGU 7, UGU 63, CG 226) exact; helix length within tolerance of Vienna (A9); the A32 tail yields no pairing.
9. **SHOULD Test:** input validation (null, empty, non-ACGUT characters, modified fraction outside [0,1]).
10. **SHOULD Test:** determinism and sequence-reversal invariance of motif counts on palindromic motif input is not claimed; instead the invariance "motif hits unchanged by case/T↔U".
11. **COULD Test:** monotonicity: increasing the modified fraction never increases the unmodified-U count; extending a stem never decreases the longest helix.

---

## References

1. Heil F, Hemmi H, Hochrein H, et al. (2004). Species-specific recognition of single-stranded RNA via Toll-like receptor 7 and 8. Science 303:1526–1529. https://doi.org/10.1126/science.1093620
2. Diebold SS, Kaisho T, Hemmi H, Akira S, Reis e Sousa C (2004). Innate antiviral responses by means of TLR7-mediated recognition of single-stranded RNA. Science 303:1529–1531. https://doi.org/10.1126/science.1093616
3. Hornung V, Guenthner-Biller M, Bourquin C, et al. (2005). Sequence-specific potent induction of IFN-alpha by short interfering RNA in plasmacytoid dendritic cells through TLR7. Nat Med 11:263–270. https://doi.org/10.1038/nm1191
4. Judge AD, Sood V, Shaw JR, Fang D, McClintock K, MacLachlan I (2005). Sequence-dependent stimulation of the mammalian innate immune response by synthetic siRNA. Nat Biotechnol 23:457–462 (only the citation in Goodchild et al. 2009, https://doi.org/10.1186/1471-2172-10-40, and PMC5362589 was opened; no DOI resolved)
5. Forsbach A, Nemorin JG, Montino C, et al. (2008). Identification of RNA sequence motifs stimulating sequence-specific TLR8-dependent immune responses. J Immunol 180:3729–3738. https://doi.org/10.4049/jimmunol.180.6.3729 (abstract only)
6. Goodchild A, Nopper N, King A, et al. (2009). Sequence determinants of innate immune activation by short interfering RNAs. BMC Immunol 10:40. https://doi.org/10.1186/1471-2172-10-40
7. Tanji H, Ohto U, Shibata T, et al. (2015). Toll-like receptor 8 senses degradation products of single-stranded RNA. Nat Struct Mol Biol 22:109–115. https://doi.org/10.1038/nsmb.2943
8. Krüger A, Oldenburg M, Chebrolu C, et al. (2015). Human TLR8 senses UR/URR motifs in bacterial and mitochondrial RNA. EMBO Rep 16:1656–1663. https://doi.org/10.15252/embr.201540861
9. Karikó K, Buckstein M, Ni H, Weissman D (2005). Suppression of RNA recognition by Toll-like receptors. Immunity 23:165–175. https://doi.org/10.1016/j.immuni.2005.06.008
10. Karikó K, Muramatsu H, Welsh FA, et al. (2008). Incorporation of pseudouridine into mRNA yields superior nonimmunogenic vector. Mol Ther 16:1833–1840. https://doi.org/10.1038/mt.2008.200
11. Karikó K, Muramatsu H, Ludwig J, Weissman D (2011). Generating the optimal mRNA for therapy: HPLC purification eliminates immune activation. Nucleic Acids Res 39:e142. https://doi.org/10.1093/nar/gkr695
12. Baiersdörfer M, Boros G, Muramatsu H, et al. (2019). A facile method for the removal of dsRNA contaminant from in vitro-transcribed mRNA. Mol Ther Nucleic Acids 15:26–35. https://doi.org/10.1016/j.omtn.2019.02.018
13. Mu X, Greenwald E, Ahmad S, Hur S (2018). An origin of the immunogenicity of in vitro transcribed RNA. Nucleic Acids Res 46:5239–5249. https://doi.org/10.1093/nar/gky177
14. Gholamalipour Y, Karunanayake Mudiyanselage A, Martin CT (2018). 3' end additions by T7 RNA polymerase are RNA self-templated, distributive and diverse in character—RNA-Seq analyses. Nucleic Acids Res 46:9253–9263. https://doi.org/10.1093/nar/gky896
15. Hornung V, Ellegast J, Kim S, et al. (2006). 5'-Triphosphate RNA is the ligand for RIG-I. Science 314:994–997. https://doi.org/10.1126/science.1132505
16. Schlee M, Roth A, Hornung V, et al. (2009). Recognition of 5' triphosphate by RIG-I helicase requires short blunt double-stranded RNA as contained in panhandle of negative-strand virus. Immunity 31:25–34. https://doi.org/10.1016/j.immuni.2009.05.008
17. Krieg AM, Yi AK, Matson S, et al. (1995). CpG motifs in bacterial DNA trigger direct B-cell activation. Nature 374:546–549. https://doi.org/10.1038/374546a0
18. Hemmi H, Takeuchi O, Kawai T, et al. (2000). A Toll-like receptor recognizes bacterial DNA. Nature 408:740–745. https://doi.org/10.1038/35047123
19. Lorenz R, Bernhart SH, et al. (2011). ViennaRNA Package 2.0. Algorithms Mol Biol 6:26. https://doi.org/10.1186/1748-7188-6-26 (ViennaRNA 2.8.0 as installed, oracle)

---

## Change History

- **2026-12-23**: Initial documentation (MRNA-IMMUNOSTIM-001, phase U1).
- **2026-12-23**: Audit round 1, item C7 — bounded retry of the Forsbach 2008 / Judge 2005 / Hornung 2005 primary full texts: 15 attempts with HTTP codes recorded under "Unreachable"; verdict data-blocked, motifs not implemented. The Krüger 2015 UR/URR full text (PMC4687425 `fullTextXML`, HTTP 200, 130 117 B) was re-opened in the same pass for item C6 and the key passages transcribed there.
