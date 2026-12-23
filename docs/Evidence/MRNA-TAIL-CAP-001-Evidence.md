# Evidence Artifact: MRNA-TAIL-CAP-001

**Test Unit ID:** MRNA-TAIL-CAP-001
**Algorithm:** mRNA 5' cap and poly(A) tail design — cap-compatible transcription-start validation, poly(A) tail builder (homogeneous and segmented, e.g. A30-linker-A70), template poly(T) encoding, tail-length / homopolymer / IVT-template stability diagnostics
**Date Collected:** 2026-12-23
**Status:** research-grade, alpha, not for clinical or diagnostic use.

No sequence in this file or in the oracle was typed from memory: every sequence is quoted from a record or document opened on the date above and named in the source entry, or is derived by hand / by Biopython from such a quote (see "Test Datasets").

---

## Online Sources

Client name for every request: `Seqeron-review/1.0`. "Retrieved by" names the route that actually delivered the text.

### 1. TriLink BioTechnologies — CleanCap Reagent AG product insert (Cat. N-7113, v3)

**URL:** https://www.trilinkbiotech.com/media/productattach/n/7/n7113_insert_v3.pdf
**Retrieved by:** curl (200, 4 pages) -> `pdftotext` for text and `pdftoppm` + image view of page 2 for the template figure.
**Accessed:** 2026-12-23
**Authority rank:** 3 (manufacturer protocol of the reference reagent; the only open statement of the template rule)

**Key Extracted Points (verbatim):**

1. "CleanCap Reagent AG is designed for the co-transcriptional capping of mRNA to produce an mRNA with naturally occurring Cap 1. Cap 1 mRNAs have superior in vivo activity compared to Cap 0 mRNA produced by legacy capping methods such as mCap or anti-reverse cap analog (ARCA)."
2. **Template rule:** "CleanCap AG is to be used with the initiating sequence 5' AG 3'. The figure below shows the correct T7 promoter sequence (underlined) and initiator sequence (italics) for CleanCap AG." The figure (page 2, read as an image) shows the coding strand `5' TAATACGACTCACTATA` (promoter, underlined) followed by `AGG... 3'` (initiator, italics) and the complementary strand `3' ATTATGCTGAGTGATAT` / `TCC... 5'`. Hence: promoter `TAATACGACTCACTATA`, then +1 = A, +2 = G.
3. "transcription with CleanCap AG and CleanCap AG (3' OMe) results in 95%+ capped material, generating a Cap 1 structure and gives crude yields of 4 to 5 mg per mL of transcription" (footnote: final capping depends on reagent, template and final mRNA sequence; secondary structure can affect capping).
4. "CleanCap GG results in 70-90% capped material and gives crude yields of ~1.5 mg per mL of transcription." Other derivatives listed: CleanCap AU (N-7114), AG (3' OMe) (N-7413), GG (N-7133), GG (3' OMe) (N-7433); "TriLink recommends using CleanCap AG or CleanCap AU whenever possible."

### 2. Sikorski et al. (2020), Nucleic Acids Research 48(4):1607–1626

**URL:** https://pmc.ncbi.nlm.nih.gov/articles/PMC7038993/ (DOI 10.1093/nar/gkaa032)
**Retrieved by:** curl of the PMC page (retry once after a bot-check page) -> text extraction; abstract also via NCBI E-utilities `efetch` (pubmed 31984425).
**Accessed:** 2026-12-23
**Authority rank:** 1 (peer-reviewed primary paper; open full text)

**Key Extracted Points:**

1. **Cap nomenclature (Introduction):** "The key invariable structural feature of 5' cap is the 7-methylguanosine moiety linked by a 5',5'-triphosphate chain to the first transcribed nucleotide. This m7GpppN structure, called cap 0 ..." and "mRNAs are usually 5'-terminated with m7GpppNm or m7GpppN1mN2m structures called cap 1 and cap 2, respectively, wherein Nm is a 2'-O-methylated nucleotide."
2. **T7 / Φ6.5 and dinucleotide caps:** "the most common is the use of T7 polymerase and Φ6.5 promoter, which imposes the initiation with GTP. If an m7GpppG-derived cap analog is added ..., the polymerase can initiate the transcription not only from GTP but also by the attack of the 3'-OH from cap analog's guanosine, to produce 5' capped RNA." Cap:GTP ratios "from 4:1 up to 10:1"; "capping efficiencies rarely exceed 80%". m7GpppG "can also initiate transcription from the 3'-OH of m7G yielding reversely capped RNA (Gpppm7G-RNA)"; remedied by ARCA (m2 7,3'-O GpppG, the commonly used analog). "to ensure high transcription yield the promoter sequence requires a purine as the first transcribed nucleotide."
3. **Trinucleotide analogs:** "trinucleotide 5' cap analogs (m7GpppN(m)pG), which are utilized by RNA polymerase T7 to initiate transcription from templates carrying Φ6.5 promoter and enable production of mRNAs differing in the identity of the first transcribed nucleotide (N = A, m6A, G, C, U) and its methylation status (±2'-O-methylation)" — i.e. the second transcribed nucleotide of a trinucleotide cap is G, the first is N.
4. **Capping efficiencies (Results, Table 3):** "The capping efficiencies ... ranged from 54 to 90% ... m7GpppAmpG (90%), m7GpppApG (89%), m7GpppGmpG (86%), m7GpppGpG (80%) ... lowest ... pyrimidine trinucleotides: m7GpppUmpG (56%), m7GpppUpG (56%), m7GpppCmpG (54%) and m7GpppCpG (60%), comparable to ... m7GpppG (69%) and m2 7,3'-O GpppG (56%)"; "2'-O-methylation of the first transcribed nucleotide has virtually no effect on capping efficiency." Purines "are able to pair with two nucleotides in the DNA template".
5. Template example in Methods: T7 promoter sequence "(TAATACGACTCACTATA)" followed by `GGGG...` for the control; mRNAs for cell work made from a plasmid "digested with ... AarI" (type IIS) with a 128-A tail (`pJET_luc_128A` lineage).

### 3. Golojuch et al. (2025), Nature Communications — "Enhancing cap-independent translation of linear mRNA"

**URL:** https://www.nature.com/articles/s41467-025-64257-6 (DOI 10.1038/s41467-025-64257-6; published 16 October 2025)
**Retrieved by:** curl of the HTML article page -> text.
**Accessed:** 2026-12-23
**Authority rank:** 1 (peer-reviewed). **Note:** the task text cites "Henderson 2021 Nat Commun CleanCap"; no such Nat Commun paper by Henderson exists in the records found (the Henderson 2021 paper is Current Protocols, entry 4). This 2025 Nat Commun paper is what a search for "Nat Commun CleanCap AG" returns and is cited for the mechanism only.

**Key Extracted Points:** "The development of trinucleotide cap analogues, notably CleanCap AG, has addressed these issues by introducing a dinucleotide sequence involved in base-pairing with A-inserted T7 class III φ6.5 promoter during transcription initiation"; "employing AG dinucleotide sequence base-pairing with A-inserted φ6.5 T7 promoter"; IVT templates use "T7 promoters (A-inserted φ6.5, φ2.5, φ6.5)". Also: poly(A) tracts in plasmids are unstable in E. coli ("due to the instability of the original poly(A) sequence ... it was substituted with a new fragment encoding A120 tail").

### 4. Henderson et al. (2021), Current Protocols 1(2):e39 — "Cap 1 Messenger RNA Synthesis with Co-transcriptional CleanCap Analog by In Vitro Transcription"

**URL:** https://doi.org/10.1002/cpz1.39 (full text 403 from the publisher); **abstract opened** via NCBI E-utilities `efetch` (pubmed 33524237).
**Accessed:** 2026-12-23
**Authority rank:** 1 (peer-reviewed; abstract only)

**Key Extracted Points:** "CleanCap AG co-transcriptional capping results in 5 mg/ml of IVT with 94% 5'-cap 1 structure. This is highly efficient compared to first-generation cap analogs, such as mCap and ARCA, that incorporate cap 0 structures at lower efficiency and reaction yield." Related TriLink technical note (Henderson et al.; opened, curl + pdftotext): "ARCA dinucleotide GG Cap0 and co-transcriptional trinucleotides CleanCap Reagent AG and CleanCap Reagent AG (3' OMe)"; "CleanCap trinucleotide ... generates a Cap1 structure at greater than 90% capping efficiency".

### 5. BioNTech regulatory document, "BNT162b2 3.2.S.1.2 Structure [Omicron (BA.4/BA.5) Variant]" (UK FOI 22-1116 attachment)

**URL:** https://assets.publishing.service.gov.uk/media/65e702542f2b3bd5107cd85f/FOI_22-1116_-_attachment.pdf (approved 04-Aug-2022 per its footer)
**Retrieved by:** curl (200, 3.3 MB) -> `pdftotext`. The full RNA sequence is an image in the PDF and was not transcribed.
**Accessed:** 2026-12-23
**Authority rank:** 2 (regulatory submission of the product owner)

**Key Extracted Points (verbatim):**

1. "A cap1 structure m2 7,3'-O Gppp(m1 2'-O)ApG is utilized as specific capping structure at the 5'-end of the RNA drug substance"; "The cap1 structure (i.e., containing a 2'-O-methyl group on the penultimate nucleoside of the 5'-end of the RNA chain) is incorporated ... by using a respective cap analog during in vitro transcription."
2. "In general, the T7 Polymerase prefers a guanosine as priming nucleoside with the highest transcription efficiencies as compared to other starting nucleosides (ref. Kuzmine 2003). Capping structures with a guanosine moiety compete with GTP for incorporation in the mRNA resulting in uncapped transcripts. The m2 7,3'-O Gppp(m1 2'-O)ApG cap analog rescues transcription efficiency from templates starting with adenosines, because the ApG moiety of cap1 allows transcription initiation at the second position, a guanosine, thereby giving mainly capped mRNAs."
3. "hAg-Kozak (nucleotides 1 to 53): 5'-UTR sequence of the human alpha-globin mRNA with an optimized 'Kozak sequence'"; Sec/S protein starts at nucleotide 54; "Sequence length: 4269, which includes 'Cap-' to denote the presence of the 5'-cap analog".
4. "A30L70 (nucleotides 4159 to 4268): ... a template for an mRNA transcript that contains two poly(A) tracts of 30 and approximately 70 adenosine residues joined by a linker" (4268 - 4159 + 1 = 110 nt). The poly(A) tail is drawn as "(A30L70)". Footnote cites the BioNTech patent EP3167059 (entry 6).
5. The RNA contains no uridine; N1-methylpseudouridine (m1Psi) replaces U (relevant to MRNA-MODNUC-001, not computed here).

### 6. BioNTech / TRON patent EP 3 167 059 B1 (WO 2016/005324), "Stabilization of poly(A) sequence encoding DNA sequences"

**URL:** https://data.epo.org/publication-server/rest/v1.2/patents/EP3167059NWB1/document.html
**Retrieved by:** curl (200) of the EPO publication server -> text.
**Accessed:** 2026-12-23
**Authority rank:** 2 (granted European patent with experimental data; primary source of the linker; cites Holtkamp 2006 and Kuhn 2011)

**Key Extracted Points:**

1. [0004]-[0005]: "a 3' poly(A) sequence with a length of 120 nucleotides (A120) has a predominant effect on RNA stability and translational efficiency"; the poly(dA:dT) cassette "is subjected to shortening in some bacterial subclones, when propagated in E. coli".
2. [0008]-[0009]: "a disruption of the 3' polyadenyl cassette ... by a 10 nucleotide random sequence, with an equal distribution of the 4 nucleotides (linker), has only minor influence on functionality of the encoded RNA but increases the stability of the 3' polyadenyl cassette in E. coli"; the SIINFEKL construct had "poly(dA:dT) instability ... of 50-60 %"; "the region at position 30-50 as being particular sensitive"; "Constructs with 30 or 40 adenosine nucleotides, followed by the linker sequence and another 70 or 60 adenosines (A30L70 and A40L60) ... resulted in an poly(dA:dT) instability of only 3-4% in E. coli."
3. [0021]-[0026] (embodiments; "preferably" ranges): the non-A element is "located within a region from position 21 to position 80, preferably from position 21 to position 60, more preferably from position 31 to position 50" of the polyadenyl sequence; "preceeded by at least 20 A residues, preferably at least 30, 40 or 50"; "followed by at least 20 A residues, preferably at least 30, 40, 50, 60 or 70"; "has a length of at least 3, ... preferably at least 10, more preferably at least 15 nucleotides" and "no more than 50, preferably no more than 30, more preferably no more than 20"; it "does not comprise more than 3, preferably no more than 2, preferably no consecutive A residues"; the nucleotide sequence of at least 80 consecutive nucleotides, "up to 200, preferably up to 150, and, in particular, up to 130".
4. [0034]-[0035]: linearization with type II enzymes leaves nucleotides that "extend or mask the poly(A) sequence at the 3' end. However, it was found that RNA having an open-ended poly(A) sequence is translated more efficiently than RNA having a poly(A) sequence with a masked terminus"; an open end (no non-A nucleotide after the tail) is obtained with a type IIS site whose cleavage site lies inside the polyadenyl cassette.
5. Example 2 [0166]-[0167] (verbatim): "The linker sequence (GCATATGACT) was chosen in a way to contain a balanced contribution of all 4 nucleotides (2xG, 2xC, 3xT and 3xA)." Constructs A45L45...A60L60 and A20L80, A30L70, A40L60, A60L40, A70L30, A80L20 (all 100 A + linker); stabilization relative to control A120: A30L70 and A40L60 "showed a particular high stabilization" (A40L60 13-fold, A20L80 2.9-fold, A60L60 only 1.66-fold); "A30L70 and A40L60 ... no difference between the A120 and its stabilized versions" in translation, mouse expression and CD8 T-cell response.

### 7. Trepotec et al. (2019), RNA 25(4):507–518 — "Segmented poly(A) tails significantly reduce recombination of plasmid DNA without affecting mRNA translation efficiency or half-life"

**URL:** https://pmc.ncbi.nlm.nih.gov/articles/PMC6426288/ (DOI 10.1261/rna.069286.118)
**Retrieved by:** curl of PMC full text -> text; abstract also via E-utilities (pubmed 30647100).
**Accessed:** 2026-12-23
**Authority rank:** 1

**Key Extracted Points:**

1. "A segmented poly(A) tail is characterized in that it consists of at least two A-containing elements, each defined as a nucleotide sequence consisting of 40–60 adenosines, separated by a spacer element of different length."
2. Constructs: poly(A)120 split "either into three segments, each comprising 40 A's separated by a NsiI restriction site of 6 nt [poly(A)3x40_6] or into two equal segments of 60 A's, also separated by 6 nt [poly(A)2x60_6]"; spacers of "12 [2x60_12], 24 [2x60_24] nt, or 1 nt [2x60_C, 2x60_G, 2x60_T]". (Spacer sequences other than the NsiI site and the single nucleotides are not stated in the opened text.)
3. "recombination in the poly(A) region was observed for more than 50% of the clones containing a homologous poly(A), poly(A)120 ... most stable clones (<20% recombination) ... poly(A)2x60_6"; single-nucleotide spacer: G recombined 0%, T 10%, C 50% ("comparable to ... A120"). "increasing the spacer length to more than 6 nt ... did not result in any significant advantage"; segmented tails "did not have any negative effect on protein expression and mRNA half-life"; the single-nucleotide-spacer constructs had higher luciferase expression than poly(A)120 in A549 cells.
4. PABP: "a minimum of 12 adenosines are needed for the binding of a single PABP molecule" (citing Baer and Kornberg 1980/1983, Wang 1999); repeating PABP unit "~27–30 nt".
5. "The most conventionally used standard poly(A) tail in plasmid vectors (Holtkamp et al. 2006 ...) containing ~120 A's".

### 8. Holtkamp et al. (2006), Blood 108(13):4009–4017

**URL:** https://pubmed.ncbi.nlm.nih.gov/16940422/ (DOI 10.1182/blood-2006-04-015024, DOI as listed in the EP3167059 reference list)
**Retrieved by:** NCBI E-utilities `efetch` abstract (publisher and PubMed web page blocked / bot-check). Full text NOT opened.
**Accessed:** 2026-12-23
**Authority rank:** 1 (abstract only)

**Key Extracted Points (verbatim from the abstract):** "a poly(A) tail measuring 120 nucleotides compared with a shorter one, an unmasked poly(A) tail with a free 3' end rather than one extended with unrelated nucleotides, and 2 sequential beta-globin 3' untranslated regions cloned head to tail between the coding region and the poly(A) tail each independently enhanced RNA stability and translational efficiency." (The "shorter" length is not given in the abstract; not used.)

### 9. Imburgio et al. (2000), Biochemistry 39(34):10419–10430

**URL:** https://pubmed.ncbi.nlm.nih.gov/10956032/ (DOI 10.1021/bi000365w); **Retrieved by:** E-utilities abstract; **Accessed:** 2026-12-23; **Rank:** 1 (abstract only)

**Key Extracted Points:** "The polymerase exhibits an absolute requirement for initiation with a purine and a strong preference for initiation with GTP vs ATP. Promoter variants that would require initiation at the normal start site (+1) with CTP or UTP result in a shift in initiation to +2 (with GTP)." "At promoters that initiate with +1 GGG, T7 RNAP synthesizes a ladder of poly(G) products as a result of slippage of the transcript on the three C residues in the template strand from +1 to +3."

### 10. Kuzmine, Gottlieb, Martin (2003), J Biol Chem 278(5):2819–2823

**URL:** https://pubmed.ncbi.nlm.nih.gov/12427761/ (DOI 10.1074/jbc.M208405200); **Retrieved by:** E-utilities abstract; **Accessed:** 2026-12-23; **Rank:** 1 (abstract only)

**Key Extracted Points:** "of the 17 T7 RNA polymerase promoters in the phage genome, 15 begin with guanine"; "on a template encoding AG as the first two bases in the transcript ... transcription starts predominantly (but not exclusively) at the G at position +2".

### 11. Grudzien-Nogalska et al. (2007), RNA 13(10):1745–1755; Kuhn et al. (2010), Gene Therapy 17(8):961–971

**URLs:** https://pmc.ncbi.nlm.nih.gov/articles/PMC1986804/ (DOI 10.1261/rna.701307); https://pubmed.ncbi.nlm.nih.gov/20410931/ (DOI 10.1038/gt.2010.52)
**Retrieved by:** curl of PMC full text (Grudzien-Nogalska); E-utilities abstract (Kuhn; full text not opened). **Accessed:** 2026-12-23; **Rank:** 1

**Key Extracted Points:** ARCAs "are incorporated exclusively in the correct orientation during in vitro transcription" (the 2'-O or 3'-O methyl of m7Guo blocks the reverse orientation; "mRNAs capped with ARCAs were also translated 2- to 2.5-fold more efficiently than those capped with m7GpppG" in cells); the oligonucleotide-capping experiments use "a DNA template in which G is the first ribonucleotide specified after the promoter"; eukaryotic mRNAs carry "a 7-methylguanosine attached by a 5'-5' triphosphate bridge to the first transcribed nucleotide"; phosphorothioate ARCA m2 7,2'-O Gpp(S)pG (D2): t1/2 257 min vs 86 min for m7GpppG-capped mRNA, translated 5.1-fold more efficiently (HC11 cells). Kuhn 2010: beta-S-ARCA caps "profoundly enhance RNA stability and translational efficiency in immature but not mature dendritic cells". (Phosphorothioate caps are listed as out of scope of v1, see Open Questions.)

### 12. Published nucleotide records of the BNT162b2 expression vector (data, not literature)

**URLs:** NCBI nuccore OR134577.1 ("Pfizer bivalent expression vector BNT162b2, complete sequence", McKernan et al. 2023, 7810 bp circular, Illumina/Megahit) and PP544446.1 ("Vector BNT162b2 clone Vacc_Batch_FP9359", Raoult 2024, 7692 bp), fetched as FASTA/GenBank through E-utilities.
**Authority rank:** 2 for the template geometry (public sequence records of the plasmid DNA found in vaccine vials; plasmid-DNA contaminant data, not patient data).

**Observations (computed by the oracle from the records, not typed):** the record contains exactly one `TAATACGACTCACTATA`; the next nucleotides are `AG`, then `AATAAACTAGTATTCTTCTGGTCCCCACAGACTCAGAGAGAACCCGCCACC`, then `ATG` of the spike CDS; +1 .. (ATG - 1) is 53 nt in both records, equal to the 53-nt "hAg-Kozak (nucleotides 1 to 53)" element of source 5 when nucleotide 1 is the transcript's first nucleotide. The poly(A) cassette is not reliably represented in these assemblies (circular-assembly ends), so it is NOT used for the tail.

### 13. BNT162b2 tail sequence as published (secondary)

**URLs:** https://berthub.eu/articles/posts/reverse-engineering-source-code-of-the-biontech-pfizer-vaccine/ (rank 5, quotes the WHO INN document) and https://raw.githubusercontent.com/NAalytics/Assemblies-of-putative-SARS-CoV2-spike-encoding-mRNA-sequences-for-vaccines-BNT-162b2-and-mRNA-1273/main/README.md (Jeong, McCoy, ... Fire, Shoura; Stanford; rank 4)
**Retrieved by:** curl.
**Key Extracted Points:** berthub: the tail region reads `UAGC` + `AAAAAAAAAAAAAAAAAAAAAAAAAAAAAA` (30 A) + `GCAUAUGACU` + 70 A ("This is 30 A's, then a '10 nucleotide linker' (GCAUAUGACU), followed by another 70 A's"; the oracle counts 30 and 70 from the page text). Stanford README: the read-based assembly "lacks an interrupted polyA tail (A30(GCATATGACT)A70) that is expected to be present in the mRNA". Both agree with the linker in the patent (source 6, rank 2) and the 110-nt span in the regulatory document (source 5); the tail therefore does not rest on the secondary sources alone.

---

## Unreachable or not used (listed, not cited)

| Source | What was tried | Outcome |
|---|---|---|
| WHO INN 11889 (tozinameran) full description | `mednet-communities.net/inn/db/media/docs/11889.doc` (returns an unrelated spam page), `normalesup.org` mirror (404), NCATS substance page (browser check), WebSearch snippet only | Not opened. The facts it carries (cap analog, A30-linker-A70, 110 nt) are covered by sources 5, 6, 13. |
| NEB FAQ "Do I need to change my promoter sequence to use CleanCap Reagent AG?" and NEB HiScribe/CleanCap protocol | curl and WebFetch: HTTP 403 | Not opened. Only a WebSearch snippet (`TAATACGACTCACTATAGN` -> `TAATACGACTCACTATAAG`) was seen; NOT cited. The same rule is taken from source 1 (figure + text). |
| Henderson 2021 Curr Protoc full text, Holtkamp 2006 full text, Kuhn 2010 full text | publisher 403 / bot checks | Abstracts only (entries 4, 8, 11). |
| Kuhn A.N. et al. 2011 RNA Biol 8:35 ("Determinants of intracellular RNA pharmacokinetics"), Kuhn & Wahle 2004 (poly(A) plasmid instability), Grier 2016 | not requested | Cited only as quoted inside opened sources. |
| TriLink patent WO2017/053297 (CleanCap) | not requested | Cited only as the footnote of source 5. |
| Moderna mRNA-1273 tail/cap | no opened primary source | Out of scope of v1 (BLOCKED; not needed for the library). |

---

## What the library should compute (scope of MRNA-TAIL-CAP-001, class `MrnaTailCap`)

All values are for design checks only (research-grade, alpha, not for clinical or diagnostic use).

### A. Cap structures and analogues (data model, source 2, 1, 5, 11)

| Analogue (static instance) | Notation | Cap type | Initiating requirement on the template (coding strand, after the promoter) | Source |
|---|---|---|---|---|
| ARCA | m2 7,3'-O GpppG | Cap0 | +1 = G | S2 (2), S11, TriLink note in entry 4 ("ARCA dinucleotide GG Cap0") |
| CleanCap AG | m7GpppAmG | Cap1 | +1 +2 = AG | S1 (2), S2 (3) |
| CleanCap AG (3' OMe) | trinucleotide, Cap1 (the 3'-O-methyl position is only drawn in the TriLink figure; no notation is asserted by the library) | Cap1 | +1 +2 = AG | S1 (3, 4), TriLink note (entry 4) |
| BNT162b2 analogue | m2 7,3'-O Gppp(m1 2'-O)ApG | Cap1 | +1 +2 = AG | S5 (1, 2) |
| generic trinucleotide m7GpppN(m)pG | m7GpppNpG / m7GpppNmpG, N in A,G,C,U | Cap0 (no 2'-O-Me) or Cap1 (2'-O-Me) | +1 +2 = N G | S2 (3) |

Cap type definition: Cap0 = m7GpppN; Cap1 = m7GpppNm (2'-O-methyl on the first transcribed nucleotide); Cap2 = m7GpppN1mN2m (S2 (1)). The generic trinucleotide with N = A and 2'-O-Me is CleanCap AG; N = G/C/U give the "GG/CG/UG" initiators (capping efficiency lower for C/U, S2 (4)).

### B. Cap-compatible transcription-start validation

Input: coding-strand (sense) DNA of the IVT template, 5' to 3' (U accepted and read as T, case-insensitive), and an analogue (or none).
1. Find the T7 class III promoter `TAATACGACTCACTATA` (S1 (2), S2 (5)); the first occurrence defines the start; +1 and +2 are the next two nucleotides.
2. Errors: no promoter; fewer than two nucleotides after the promoter; initiator does not match the analogue's requirement (table A).
3. Warnings: first nucleotide C/T without an analogue (T7 needs a purine; shifts to +2, Imburgio, S9); +1+2 = AG without an AG-type analogue (transcription starts mostly at +2 G, Kuzmine, S10 — the transcript is then not 5'-AG); +1..+3 = GGG (poly(G) slippage ladder, S9); analogue with first nucleotide C or U (capping 54-60 % against 80-90 % for purines, S2 (4)).
4. Output: initiator, expected initiator, cap type, compatible flag (no errors), issue list with severity and source note.

### C. Poly(A) tail builder

1. Homogeneous tail `An` (reference length 120, S8, S7 (5), S6 [0004]).
2. Segmented tail: segment lengths and spacer(s) between them; presets: BNT162b2 A30 + `GCAUAUGACU` + A70 = 110 nt (S5 (4), S6 (5), S13); Trepotec formats (S7 (2)): 2x60 with 6-nt spacer, 3x40 with 6-nt spacers, 2x60 with a 1-nt spacer. RNA output uses U; DNA coding-strand output uses T.
3. Template encoding: the DNA coding strand (A -> A, U -> T) and the template (bottom) strand 5'->3' = reverse complement, whose poly(A) part appears as poly(T) (e.g. for A30L70: T70 AGTCATATGC T30). Used to place the tail on a PCR reverse primer or an oligo.
4. Linker library: `GCAUAUGACU` with composition 2G 2C 3U 3A (S6 (5)).

### D. Tail analysis and IVT-template stability diagnostics

Input: tail RNA (T accepted). Output: length, A-run lengths, longest A run, non-A elements (start 1-based, length, sequence), open 3' end, issue list.
- Non-A element = maximal stretch that starts and ends with a non-A and has no run of 4 or more A inside (patent [0026]: "not more than 3 consecutive A").
- Errors: empty; characters other than A, C, G, U/T.
- Warnings: longest A run below 12 (PABP minimum, S7 (4)); longest A run above 70 (see ASSUMPTION A1); 3' end not A (masked tail, S8, S6 [0034]); a non-A element not wholly within positions 21..80 (S6 [0020]); an element preceded or followed by fewer than 20 A (S6 [0021]-[0022]).
- Info: total length below 120 (A120 is the reference, S8, S7).
- Not flagged (documented differences between sources, never an error): segment lengths outside 40-60 (Trepotec's definition) although A30L70 has segments 30 and 70; spacers of 1, 6, 12, 24 nt (Trepotec) vs linker 10 nt (patent).
- Template check (`AnalyzeTemplate`): the last `tailLength` nucleotides of the template coding strand are analyzed as the tail; a template that does not end in A yields the masked-end warning (run-off transcript ends where the linearised template ends).

---

## Documented Corner Cases and Failure Modes

### From TriLink insert and Sikorski 2020
1. A template with the standard `...TATAGGG` start used with CleanCap AG does not provide the `AG` initiator: the 5'-AG-3' initiating sequence is required (S1 (2)); the AG trinucleotide pairs both +1 and +2 (S2 (4)).
2. Pyrimidine first nucleotide: capping 54-60 % (S2 (4)).

### From Imburgio 2000 / Kuzmine 2003 / BioNTech document
1. C or U at +1: initiation shifts to +2 with GTP (S9); AG-start templates initiate predominantly at +2 G (S10), hence the need for an AG trinucleotide cap rather than GTP/ARCA (S5 (2)).
2. GGG starts give a poly(G) slippage ladder (S9).

### From Holtkamp 2006 / EP3167059 / Trepotec 2019
1. Masked 3' end (non-A after the tail, e.g. type II restriction leftovers) reduces translation (S8, S6 [0034]).
2. Contiguous poly(dA:dT) is unstable in E. coli: A120 > 50 % recombination (S7 (3)), 50-60 % instability (S6 [0009]); segmentation/linker reduces it to < 20 % (2x60_6) and 3-4 % (A30L70).
3. A spacer beginning or ending with A merges with the neighbouring A segment in a sequence-only analysis (e.g. Trepotec's NsiI spacer `AUGCAU` after A60 gives an A-run of 61 and an element `UGCAU` starting at position 62); the analysis is sequence-defined and cannot know the designer's intended segmentation.
4. Single-nucleotide spacers (G/T/C) work (S7 (3)), but a C spacer recombines like A120.

---

## Test Datasets

Corpus: `tests/Seqeron/Seqeron.Genomics.Tests/TestData/MrnaTailCap/mrna_tail_cap_oracle.jsonl.gz` (37 rows, 1.8 KB), produced by `tools/review/oracles/B32/mrna_tail_cap_oracle.py` (Biopython 1.89, `Bio.Restriction.NsiI.site` = `ATGCAT`; independent of the C# code). The script asserts at generation time: one promoter in each record; `AG` at +1/+2; 53-nt +1..ATG-1 (S5 (3), S12); tail 30/70 parsed from S13 page; linker and "2xG, 2xC, 3xT and 3xA" present in the patent text; 110 = 4268 - 4159 + 1.

| Row kind | Count | Content | Expected values from |
|---|---|---|---|
| `start` (records) | 2 | OR134577.1 and PP544446.1 excerpt `TAATACGACTCACTATAAGAATAAAC...CCACCATG` with analogue BNT162b2 | S12 geometry + S5 (53 nt); AG initiator; compatible; Cap1 |
| `start` (hand cases s1..s14) | 14 | promoter + initiator variants (table below) | rule tables A/B, hand-derived in the table |
| `tail_build` | 7 | A30L70; A120; 2x60_6; 3x40_6; 2x60_1 with C, G, U | RNA string, length, coding strand, template strand (Biopython reverse complement) |
| `tail_analyze` | 14 | t1..t14 (table below) | rules D, hand-derived in the table |

### Hand computations

Template strand of A30L70. Coding strand DNA = A30 GCATATGACT A70. Reverse complement: reverse the linker `GCATATGACT` -> `TCAGTATACG`, complement -> `AGTCATATGC`; the 70 A become 70 T, placed first; 30 A -> 30 T last. Template strand 5'->3' = T70 AGTCATATGC T30 (110 nt; length checked 70 + 10 + 30). Linker composition G:2 (positions 1, 7), C:2 (2, 9), A:3 (3, 5, 8), U:3 (4, 6, 10) = 10, equal to the patent's "2xG, 2xC, 3xT and 3xA".

Segmented lengths (Trepotec): A120 = 120; 2x60_6 = 60 + 6 + 60 = 126; 3x40_6 = 40 + 6 + 40 + 6 + 40 = 132; 2x60_1 = 121.

Start cases (promoter P = `TAATACGACTCACTATA`):

| Id | Template after P | Analogue | Expected |
|---|---|---|---|
| s1 | `AGGCCACC` | CleanCap AG | initiator AG, compatible, Cap1, no issues |
| s2 | `GGGCCACC` | CleanCap AG | INITIATOR_MISMATCH (needs AG), START_GGG_SLIPPAGE; incompatible |
| s3 | `GGGCCACC` | ARCA | compatible (+1 = G), Cap0, START_GGG_SLIPPAGE |
| s4 | `AGGCCACC` | ARCA | INITIATOR_MISMATCH (+1 = A); incompatible |
| s5 | `GGGCCACC` | none | compatible, START_GGG_SLIPPAGE, cap type none |
| s6 | `CGGCCACC` | none | START_NOT_PURINE (compatible, warning) |
| s7 | `AGGCCACC` | none | START_AG_WITHOUT_AG_CAP (warning) |
| s8 | `TGGCCACC` | trinucleotide UG | compatible, LOW_CAPPING_PYRIMIDINE_FIRST |
| s9 | no promoter | CleanCap AG | NO_T7_PROMOTER; incompatible; promoterIndex -1 |
| s10 | `A` | CleanCap AG | START_TOO_SHORT; incompatible |
| s11 | lower case promoter + `aggccacc` | CleanCap AG (3' OMe) | case-insensitive; compatible, no issues |
| s12 | `GGACCACC` | ARCA | compatible (+1 = G; +1..+3 = GGA, not GGG), no issues |
| s13 | `GGACCACC` | trinucleotide GG | compatible, no issues |
| s14 | `CCCC` + P + `AGGAAA` | CleanCap AG | promoter index 4, compatible |

Tail cases (A = 'A'; L = `GCAUAUGACU`; N = `AUGCAU` from NsiI):

| Id | Tail | Expected |
|---|---|---|
| t1 | A30 L A70 | len 110, longest A 70, one element at 31 of length 10, open end, issues: LENGTH_BELOW_120 only (Info) |
| t2 | A120 | LONGEST_A_RUN_ABOVE_70 |
| t3 | A64 | LENGTH_BELOW_120 |
| t4 | A5 | LONGEST_A_RUN_BELOW_12, LENGTH_BELOW_120 |
| t5 | A30 L A70 + `GCUAGC` | MASKED_3_PRIME_END; second element at 111 (len 6) outside 21..80 and followed by 0 A |
| t6 | empty | EMPTY_TAIL |
| t7 | A30 `XYZ` A70 | INVALID_CHARACTER |
| t8 | A30 L A70 written with T | identical to t1 (T accepted) |
| t9 | A10 L A100 | linker at 11..20 outside 21..80, preceded by 10 A (< 20), longest A 100 > 70 |
| t10 | A85 L A25 | linker at 86..95 outside 21..80; longest A 85 > 70; followed by 25 A (>= 20, not flagged) |
| t11 | A100 | LONGEST_A_RUN_ABOVE_70, LENGTH_BELOW_120 |
| t12 | A60 N A60 | longest A 61 (spacer A merges); element `UGCAU` at 62 (len 5); no issues |
| t13 | A40 L A10 | followed by 10 A (< 20); LENGTH_BELOW_120 |
| t14 | A30 L A30 L A30 | two elements (31, 71), no issue except LENGTH_BELOW_120 |

---

## Assumptions

1. **ASSUMPTION A1: long-homopolymer threshold = 70.** The opened sources report contiguous A tracts up to 70 as stable (A30L70: 3-4 % instability; A60L60) and A120 as unstable (> 50 %, 50-60 %), but none locates the boundary in between. The warning fires above the longest contiguous tract shown stable (70) and is advisory. Replace if a measurement between 70 and 120 is found.
2. **ASSUMPTION A2: position window reading.** The patent states the non-A element "is located within a region from position 21 to position 80"; the library reads this as "the whole element lies within 21..80" (1-based positions in the poly(A) region). A20L80 (element 21..30) passes; the boundary is the patent's own.
3. **ASSUMPTION A3: tail region in a template.** `AnalyzeTemplate` needs the caller's `tailLength`; no automatic delimiting of a tail inside a template is attempted (the sources give no delimiting rule).

---

## Recommendations for Test Coverage

1. **MUST** — Cap type and notation of every static analogue (ARCA Cap0 `m2 7,3'-O GpppG`; CleanCap AG Cap1; BNT162b2 analogue Cap1; trinucleotide with/without 2'-O-Me Cap1/Cap0). Evidence: S2 (1, 3), S1 (1), S5 (1).
2. **MUST** — CleanCap AG accepts `P + AGG...`, rejects `P + GGG...` with INITIATOR_MISMATCH. Evidence: S1 (2), S5 (2).
3. **MUST** — ARCA requires +1 = G (accepts GGA/GGG, rejects AG). Evidence: S11, S2 (2), S5 (2).
4. **MUST** — the published BNT162b2 template excerpt (two GenBank records) is compatible with the BNT162b2 analogue; initiator AG; +1..ATG-1 = 53 nt. Evidence: S12 + S5 (3).
5. **MUST** — warnings: START_NOT_PURINE, START_AG_WITHOUT_AG_CAP, START_GGG_SLIPPAGE, LOW_CAPPING_PYRIMIDINE_FIRST on cases s5..s8. Evidence: S9, S10, S2 (4).
6. **MUST** — no promoter / too short are errors (s9, s10); case-insensitive (s11); first promoter occurrence (s14). Evidence: S1 (2) (promoter definition); handling is a contract.
7. **MUST** — `BuildA30L70` equals A30 + `GCAUAUGACU` + A70, 110 nt; linker composition 2G 2C 3U 3A. Evidence: S6 (5), S5 (4), S13.
8. **MUST** — segmented builder reproduces the Trepotec formats (lengths 120, 126, 132, 121; NsiI spacer `AUGCAU`). Evidence: S7 (2).
9. **MUST** — template encoding: coding strand T for U; template strand = reverse complement (A30L70 -> T70 AGTCATATGC T30). Evidence: Watson-Crick complementarity, hand computation + Biopython oracle; S7 (introduction: tail "brought in cotranscriptionally via the DNA template").
10. **MUST** — tail analysis cases t1..t14 (exact issue sets, element positions). Evidence: rules D with S6 [0020]-[0026], S7 (4), S8, A1/A2.
11. **MUST** — masked end flagged (t5). Evidence: S8, S6 [0034]-[0035].
12. **MUST** — empty/invalid input is an error (t6, t7); builder rejects non-positive segment lengths and invalid spacer characters. Evidence: input contract (a tail of 0 A or non-nucleotide characters is not a poly(A) tail), S7 (2) segment definition.
13. **SHOULD** — round-trip: `Analyze(Build(...))` reports the requested segment lengths for spacers that start and end with a non-A; reverse complement of the template strand returns the coding strand. Evidence: construction.
14. **SHOULD** — `AnalyzeTemplate` with the BNT162b2 excerpt (start part) and a tail; a template ending in a non-A gets the masked-end warning. Evidence: S6 [0034], A3.
15. **SHOULD** — Info LENGTH_BELOW_120 for A30L70 and not for A120; spacer starting with A merges (t12). Evidence: S8, S7 (2); documented corner case 3.
16. **COULD** — monotonicity: lengthening the first segment never removes NON_A_ELEMENT_PRECEDED_BY_FEWER_THAN_20_A once absent; digest of all 37 oracle rows by one data-driven test (`OracleData.ReadRows`).

---

## References

1. TriLink BioTechnologies. CleanCap Reagent AG, Cat. N-7113, product insert v3. https://www.trilinkbiotech.com/media/productattach/n/7/n7113_insert_v3.pdf
2. Sikorski PJ, Warminski M, Kubacka D, et al. (2020). The identity and methylation status of the first transcribed nucleotide in eukaryotic mRNA 5' cap modulates protein expression in living cells. Nucleic Acids Res 48:1607-1626. https://doi.org/10.1093/nar/gkaa032
3. Golojuch S, Largey B, et al. (2025). Enhancing cap-independent translation of linear mRNA. Nat Commun. https://doi.org/10.1038/s41467-025-64257-6
4. Henderson JM, Ujita A, Hill E, et al. (2021). Cap 1 messenger RNA synthesis with co-transcriptional CleanCap analog by in vitro transcription. Curr Protoc 1:e39. https://doi.org/10.1002/cpz1.39 ; Henderson JM et al., TriLink technical note "In vivo expression of exogenous mRNA synthesized with co-transcriptional capping", https://www.trilinkbiotech.com/media/folio3/productattachments/coa/TechNote_CleanCap_20230221.pdf
5. BioNTech. BNT162b2 3.2.S.1.2 Structure [Omicron (BA.4/BA.5) Variant]. UK FOI 22-1116 attachment. https://assets.publishing.service.gov.uk/media/65e702542f2b3bd5107cd85f/FOI_22-1116_-_attachment.pdf
6. Eberle F, Sahin U, Kuhn A, Vallazza B, Diken M. Stabilization of poly(A) sequence encoding DNA sequences. EP 3 167 059 B1 / WO 2016/005324. https://data.epo.org/publication-server/rest/v1.2/patents/EP3167059NWB1/document.html
7. Trepotec Z, Geiger J, Plank C, Aneja MK, Rudolph C (2019). Segmented poly(A) tails significantly reduce recombination of plasmid DNA without affecting mRNA translation efficiency or half-life. RNA 25:507-518. https://doi.org/10.1261/rna.069286.118
8. Holtkamp S, Kreiter S, Selmi A, et al. (2006). Modification of antigen-encoding RNA increases stability, translational efficacy, and T-cell stimulatory capacity of dendritic cells. Blood 108:4009-4017. https://doi.org/10.1182/blood-2006-04-015024
9. Imburgio D, Rong M, Ma K, McAllister WT (2000). Studies of promoter recognition and start site selection by T7 RNA polymerase using a comprehensive collection of promoter variants. Biochemistry 39:10419-10430. https://doi.org/10.1021/bi000365w
10. Kuzmine I, Gottlieb PA, Martin CT (2003). Binding of the priming nucleotide in the initiation of transcription by T7 RNA polymerase. J Biol Chem 278:2819-2823. https://doi.org/10.1074/jbc.M208405200
11. Grudzien-Nogalska E, Jemielity J, Kowalska J, Darzynkiewicz E, Rhoads RE (2007). Phosphorothioate cap analogs stabilize mRNA and increase translational efficiency in mammalian cells. RNA 13:1745-1755. https://doi.org/10.1261/rna.701307 ; Kuhn AN, Diken M, Kreiter S, et al. (2010). Phosphorothioate cap analogs increase stability and translational efficiency of RNA vaccines in immature dendritic cells and induce superior immune responses in vivo. Gene Ther 17:961-971. https://doi.org/10.1038/gt.2010.52
12. NCBI nuccore OR134577.1 (McKernan KJ et al. 2023) https://www.ncbi.nlm.nih.gov/nuccore/OR134577.1 ; PP544446.1 (Raoult D, 2024) https://www.ncbi.nlm.nih.gov/nuccore/PP544446.1
13. Berthub (Hubert B.), Reverse engineering the source code of the BioNTech/Pfizer SARS-CoV-2 vaccine. https://berthub.eu/articles/posts/reverse-engineering-source-code-of-the-biontech-pfizer-vaccine/ ; Jeong D-E, McCoy M, Artiles K, et al., Assemblies of putative SARS-CoV2 spike-encoding mRNA sequences for vaccines BNT-162b2 and mRNA-1273. https://github.com/NAalytics/Assemblies-of-putative-SARS-CoV2-spike-encoding-mRNA-sequences-for-vaccines-BNT-162b2-and-mRNA-1273

---

## Change History

- **2026-12-23**: Initial documentation (B32, MRNA-TAIL-CAP-001, phase U1/U2).
