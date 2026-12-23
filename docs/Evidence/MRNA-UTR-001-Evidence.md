# Evidence Artifact: MRNA-UTR-001

**Test Unit ID:** MRNA-UTR-001
**Algorithm:** 5'UTR and 3'UTR design of an mRNA construct: published UTR library, Kozak context scoring, upstream-AUG / uORF scan, miRNA target-site screen of the UTRs (reusing `MiRnaAnalyzer.FindTargetSites`) and 5'UTR secondary-structure check (reusing `RnaSecondaryStructure`) (gap item 66)
**Date Collected:** 2026-12-23
**Status:** research-grade, alpha, not for clinical or diagnostic use

Client name for every fetch: `Seqeron-review/1.0`. Oracle: `tools/review/oracles/B32/mrna_utr_oracle.py` -> `tests/Seqeron/Seqeron.Genomics.Tests/TestData/MrnaUtr/mrna_utr_oracle.jsonl.gz` (87 rows; ViennaRNA 2.8.0, Biopython 1.89). Every library sequence below is cut out of an opened record by that script; none is typed from memory.

---

## Online Sources

### E1 - Kozak (1987), Nucleic Acids Res 15(20):8125-8148 - "An analysis of 5'-noncoding sequences from 699 vertebrate messenger RNAs"

**URL:** https://doi.org/10.1093/nar/15.20.8125 (PMC306349)
**Retrieved by:** curl of `https://pmc.ncbi.nlm.nih.gov/articles/PMC306349/` (HTTP 200): abstract only. The article is a scanned PDF; the PDF (`/articles/instance/306349/pdf/...`), OUP and Europe PMC render all return a bot challenge (403). **Full text NOT opened.**
**Accessed:** 2026-12-23
**Authority rank:** 1 (primary paper; abstract read)

**Key Extracted Points (verbatim from the abstract):**

1. "(GCC) GCCA/GCCATGG emerges as the consensus sequence for initiation of translation in vertebrates."
2. "The most highly conserved position in that motif is the purine in position -3 (three nucleotides upstream from the ATG codon); 97% of vertebrate mRNAs have a purine, most often A, in that position."
3. "The periodical occurrence of G (in positions -3, -6, -9) is discussed."
4. "Upstream ATG codons occur in fewer than 10% of vertebrate mRNAs-at-large; a notable exception are oncogene transcripts, two-thirds of which have ATG codons preceding the start of the major open reading frame." -> the definition of an upstream AUG is ANY AUG before the start of the major ORF.
5. "The leader sequences of most vertebrate mRNAs fall in the size range of 20 to 100 nucleotides."

### E2 - Kozak (1991), J Cell Biol 115(4):887-903 - "An analysis of vertebrate mRNA sequences: intimations of translational control"

**URL:** https://doi.org/10.1083/jcb.115.4.887 (PMC2289952)
**Retrieved by:** curl of the PMC page (HTTP 200): abstract only; full-text PDF blocked (challenge). **Full text NOT opened.**
**Accessed:** 2026-12-23 **Authority rank:** 1 (abstract read)

**Key Extracted Points (verbatim, abstract):**

1. "Five structural features in mRNAs have been found to contribute to the fidelity and efficiency of initiation by eukaryotic ribosomes."
2. "Scrutiny of vertebrate cDNA sequences in light of these criteria reveals a set of transcripts--encoding oncoproteins, growth factors, transcription factors, and other regulatory proteins--that seem designed to be translated poorly." (upstream AUGs / weak context / structured leaders are the "poor translation" features).

### E3 - Kozak (1997), EMBO J 16(9):2482-2492 - "Recognition of AUG and alternative initiator codons is augmented by G in position +4 but is not generally affected by the nucleotides in positions +5 and +6"

**URL:** https://doi.org/10.1093/emboj/16.9.2482 (PMC1169848)
**Retrieved by:** curl of the PMC page (HTTP 200, 127 kB), abstract read. **Accessed:** 2026-12-23 **Authority rank:** 1

**Key Extracted Points (verbatim, abstract):**

1. "Six different flanking codons starting with G (GCG, GCU, GCC, GCA, GAU and GGA) strongly augmented selection of AUG#1 when compared with matched mRNAs that had A or C instead of G in position +4."
2. "Augmentation by G in position +4 failed only when it was combined with U in position +5, as in the sequence augGUA."
3. "Thus the primary sequence context that augments the recognition of AUG start codons does not appear generally to extend beyond G in position +4."

### E4 - Noderer et al. (2014), Mol Syst Biol 10:748 - "Quantitative analysis of mammalian translation initiation sites by FACS-seq"

**URL:** https://doi.org/10.15252/msb.20145136 (PMC4299517; CC BY)
**Retrieved by:** `efetch.fcgi?db=pmc&id=PMC4299517&retmode=xml` (full OA text, 78.8 kB) (the PMC HTML page was rate-limit-challenged on the second attempt). **Accessed:** 2026-12-23 **Authority rank:** 1 (primary paper, full text opened)
**NOT obtained:** Supplementary Table S1 (mono-/dinucleotide PWMs; Excel) - bot challenge on the PMC supplement; the numeric PWM score is therefore **BLOCKED** and not implemented.

**Key Extracted Points (verbatim):**

1. Abstract: "we measured translation from a genetic reporter library representing all 65,536 possible TIS sequences spanning the -6 to +5 positions. We found that the motif RYMRMVAUGGC enhanced start codon recognition and translation efficiency."
2. Introduction: "Kozak has reported GCCRCCAUGG (purine, R=A or G; start codon underlined) to be a highly efficient mammalian TIS (Kozak, 1986, 1987a, b). ... Kozak found the -3R and +4G to be the first and second most important bases for efficient initiation, respectively (+1 denotes first base of start codon). Consequently, as a 'rule of thumb', highly efficient TISs are typically considered those with an AUG start codon, a -3R, and a +4G (Kozak, 1995; Harte et al, 2012). Applying these criteria, 40% of human genes (8,629) utilize highly efficient TISs ... In fact, 9.6% of human genes (2,065) utilize neither a -3R nor a +4G."
3. "the mononucleotide PWM predicted that a -3A enhanced TIS efficiency by 58% relative to a -3U" and "TIS sequences containing a +4G/+5U were on average 8.2 +/- 0.3% less efficient than sequences containing a +4U/+5U" (cooperativity: no single base is a sole determinant).
4. "when the GFP TIS sequences contained an upstream, out-of-frame AUG start codon, it would be expected that ribosomes preferentially initiate translation at the upstream AUG and synthesize an out-of-frame peptide instead of GFP" (Kozak 1995; Calvo 2009) - the -5A/-4U/-3G TIS (upstream AUG) gave significantly reduced translation.
5. The 'rule of thumb' therefore defines three classes by the two bases: both (-3R and +4G), one of them, neither (class names strong / adequate / weak follow the usual Kozak usage; the cited sources define the criteria, not the labels - see ASSUMPTION A1).

### E5 - Johnstone et al. (2016), EMBO J 35(7):706-723 - "Upstream ORFs are prevalent translational repressors in vertebrates"

**URL:** https://doi.org/10.15252/embj.201592759 (PMC4818764)
**Retrieved by:** curl of the PMC page (HTTP 200, 311 kB; full text). **Accessed:** 2026-12-23 **Authority rank:** 1 (full text opened)

**Key Extracted Points (verbatim):**

1. "We defined a uORF as an in-frame AUG-stop pair upstream of the CDS start codon. In the event of multiple initiation sites for a given stop codon, we selected the most distal in-frame uAUG as the ORF start. In parallel, we also defined all ORFs overlapping the CDS AUG (overlapping uORFs, oORFs)."
2. Methods: "Upstream open reading frames (uORFs) were defined as ORFs with a stop codon upstream of the annotated CDS of a given transcript, and overlapping open reading frames (oORFs) were defined as ORFs with a start codon upstream of the annotated CDS AUG but a stop codon downstream of the CDS AUG."
3. "The human and mouse transcriptomes had similar uORF content (49.5 and 46.1%, respectively)".
4. Abstract: "uORF number, intercistronic distance, overlap with the CDS, and initiation context most strongly influence translation"; the AUG context is scored over -4..+5.

### E6 - Calvo, Pagliarini, Mootha (2009), PNAS 106(18):7507-7512 - "Upstream open reading frames cause widespread reduction of protein expression and are polymorphic among humans"

**URL:** https://doi.org/10.1073/pnas.0810916106 (PMC2669787)
**Retrieved by:** curl of the PMC page (HTTP 200); abstract read (full text not parsed). **Accessed:** 2026-12-23 **Authority rank:** 1

**Key Extracted Points (verbatim, abstract):**

1. "Upstream ORFs (uORFs) are mRNA elements defined by a start codon in the 5' UTR that is out-of-frame with the main coding sequence."
2. "uORFs are present in approximately half of human and mouse transcripts"; "uORFs typically reduce protein expression by 30-80%, with a modest impact on mRNA levels".

### E7 - Kozak (1986), PNAS 83(9):2850-2854 - "Influences of mRNA secondary structure on initiation by eukaryotic ribosomes"

**URL:** https://doi.org/10.1073/pnas.83.9.2850 (PMC323404) **Retrieved by:** curl PMC page, abstract read; PDF blocked. **Accessed:** 2026-12-23 **Authority rank:** 1

**Key Extracted Points (verbatim, abstract):**

1. "Creation of a hairpin (delta G = -30 kcal/mol) that directly involves the ATG triplet at the start of the preproinsulin coding sequence does not reduce the yield of proinsulin. However, a more stable stem-and-loop structure (delta G = -50 kcal/mol) reduces the proinsulin yield by 85-95%."
2. "The stable hairpin inhibits even when it occurs at the midpoint of the 5' untranslated sequence and thus involves neither the cap nor the ATG codon. Presumably the migrating 40S ribosomal subunit can melt moderately stable duplexes but stalls at structures (delta G = -50 kcal/mol) that resist unfolding."

### E8 - Babendure, Babendure, Ding, Tsien (2006), RNA 12(5):851-861 - "Control of mammalian translation by mRNA structure near caps"

**URL:** https://doi.org/10.1261/rna.2309906 (PMC1440912) **Retrieved by:** curl PMC page, abstract read. **Accessed:** 2026-12-23 **Authority rank:** 1

**Key Extracted Points (verbatim, abstract):**

1. "compared a wide range of hairpins with predicted thermal stabilities ranging from -10 to -50 kcal/mol and 5' G cap-to-hairpin distances of 1-46 bases."
2. "Translation efficiency decreased abruptly as hairpin stabilities increased from deltaG = -25 to -35 kcal/mol. Shifting a hairpin as little as nine bases relative to the 5' cap could modulate translation more than 50-fold."

### E9 - WHO INN document 11889 (BNT162b2, tozinameran): "Messenger RNA encoding the full-length SARS-CoV-2 spike glycoprotein"

**URL:** https://berthub.eu/articles/11889.doc (mirror of the WHO document cited by https://berthub.eu/articles/posts/reverse-engineering-source-code-of-the-biontech-pfizer-vaccine/ ; 71,680 bytes)
**Retrieved by:** curl (HTTP 200); converted with LibreOffice `soffice --headless --convert-to txt:Text`. **Accessed:** 2026-12-23 **Authority rank:** 2 (WHO nomenclature submission; mirror host is secondary, therefore cross-checked, see E11)

**Key Extracted Points (verbatim table of features, positions of the printed 4,284-nt sequence; "? = 1-methyl-3'-pseudouridylyl", i.e. printed as U in the oracle):**

1. cap 1-2 (m7G+m3'-5'-ppp-5'-Am); **5'-UTR 3-54** "5'-untranslated region derived from human alpha-globin RNA with an optimized Kozak sequence" (52 nt); sig 55-102; **S protein_mut 103-3879**, "stop codons: 3874-3879"; **3'-UTR 3880-4174** (295 nt) "two sequence elements derived from the amino-terminal enhancer of split (AES) mRNA and the mitochondrial encoded 12S ribosomal RNA to confer RNA stability and high total protein expression"; **poly(A) 4175-4284** "a stretch of 30 adenosine residues, followed by a 10-nucleotide linker sequence and another 70 adenosine residues".
2. The oracle recomputes: ORF AUG at 55-57, stop codons UGAUGA at 3874-3879 (two stops), poly(A) = A30-GCATATGACT-A70.
3. Extracted sequences (DNA alphabet): 5'UTR `GAATAAACTAGTATTCTTCTGGTCCCCACAGACTCAGAGAGAACCCGCCACC` (52 nt); 3'UTR 295 nt (oracle row `BNT162b2_3UTR`; AES segment + mtRNR1 segment, E13).

### E10 - Moderna CX-024414 (mRNA-1273) "3.2.S.1.2 Structure" (UK MHRA FOI release FOI 22/1004, attachment 2)

**URL:** https://assets.publishing.service.gov.uk/media/659e8576e96df5000df843c2/FOI_22-1004_PDF_attachment___2_.pdf
**Retrieved by:** WebSearch ("mRNA-1273 full sequence 5' UTR 3' UTR ...") -> curl (HTTP 200, 704 kB) -> `pdftotext -layout`. **Accessed:** 2026-12-23 **Authority rank:** 2 (the manufacturer's regulatory structure section, released by a regulator)

**Key Extracted Points (verbatim table of features; molecule length 4,101 nt, "A, C, G and U = AMP, CMP, GMP and N1-Me-PsiMP"):**

1. "5' UTR: The 5'UTR sequence in mRNA-1273 is based on the 5' UTR from Warren et al., 2010 that confers robust protein expression. It has been further optimized with a GC-rich sequence near the start codon to increase the fidelity of translation initiation at the designated start codon." Positions **3-58** (56 nt).
2. "ORF ... 59 - 3880" (3,819-nt ORF + stop UGA 3878-3880 as recomputed from the printed sequence); "3' UTR: The 3'UTR is derived from the human HBA1 gene, which has been associated with prolonged mRNA half-life (Waggoner 2003). It has been further optimized by additional of two further stop codons to ensure complete termination and removal of an AUG in the 3'UTR to eliminate the risk of any aberrant translation." Positions **3881-3996** (116 nt as numbered; the document's summary line says "3'UTR: 119 nucleotides" = these 116 nt + the stop UGA 3878-3880: a document inconsistency, recorded).
3. "polyA tail: A 100-nucleotide poly(A)-tail followed by a 5-nucleotide XbaI scar. 3997-4101"; cap "5'-cap1 structure (m7G-5'-ppp-5'-Gm)".
4. The oracle confirms: 3'UTR begins `TAATAG` (the two added stop codons) and the HBA1 3'UTR AUG (`GGCC AUG CUUC`) is `GGCC UAG CUUC` in mRNA-1273 (an AUG removed, as the document states).
5. Not used: the Jeong et al. (Stanford, 2021) assembly and GenBank OK120841.1 / OK120840.1 (Castruita 2021): both contain the S ORF only (OK120841.1 = 3,828 nt, ORF + 6 nt), no UTRs.

### E11 - GenBank PP544446.1 and PP544445.1 (BNT162b2 vaccine plasmid, clones Vacc_Batch_FP9359 / FP8191; Raoult, submitted 2024)

**URL:** `https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=nuccore&id=PP544446.1&rettype=gb&retmode=text` (and PP544445.1)
**Retrieved by:** curl (HTTP 200). **Accessed:** 2026-12-23 **Authority rank:** 2 (database accession records, independent sequencing of two vaccine batches)

**Key Extracted Points (computed by the oracle):**

1. T7 promoter `TAATACGACTCACTATA` at 3508 (PP544446.1) / 3509 (PP544445.1); CDS 3578..7399 / 3579..7400 (annotated "2P modified spike protein"); the CDS ends with TGA followed by a second TGA.
2. The 52 nt after the promoter and the first transcribed A are **identical** to the WHO 5'-UTR (positions 3-54) in both records; the 290 nt after the second stop codon are identical to the first 290 nt of the WHO 3'-UTR (records end there; the last 5 nt of the WHO 3'UTR are not in the records, which continue into the vector) - independent confirmation of E9.

### E12 - Xia (2021), Vaccines (Basel) 9(7):734 - "Detailed Dissection and Critical Evaluation of the Pfizer/BioNTech and Moderna mRNA Vaccines"

**URL:** https://doi.org/10.3390/vaccines9070734 (PMC8310186) **Retrieved by:** `efetch.fcgi?db=pmc&id=PMC8310186&retmode=xml` (full text, 78 kB). **Accessed:** 2026-12-23 **Authority rank:** 2 (review/analysis)

**Key Extracted Points (verbatim):**

1. "5'-UTR of BNT162b2 was partially taken from human alpha-globin gene where the 37-nt 5'-UTR is shared by HBA1 and HBA2 mRNAs."
2. "the optimal Kozak consensus is GCCACCAUG which is used to replace the original ACCAUG".
3. "the AES segment of 136 nt with the two C->Psi mutations was pasted right after two trinucleotides following the second stop codon. The mtRNR1 segment of 139 nt was pasted immediately after."
4. "such 5'-UTRs [of highly expressed human genes] are almost invariably devoid of upstream AUG that could interfere with translation initiation."
5. Window MFE (DAMBE, 40 nt = 20 nt before AUG + 20 nt CDS): alpha-globin -11.1, mRNA-1273 -12.3 kcal/mol (a different program/window; not used as an expected value).

### E13 - Orlandini von Niessen et al. (2019), Mol Ther 27(4):824-836 - "Improving mRNA-Based Therapeutic Gene Delivery by Expression-Augmenting 3' UTRs Identified by Cellular Library Screening"

**URL:** https://doi.org/10.1016/j.ymthe.2018.12.011 (PMC6453560)
**Retrieved by:** curl of the PMC page (HTTP 200, 241 kB, full text). Supplement `mmc1.pdf` (Tables S1-S3) and `mmc2.pdf`: PMC returns the bot challenge, cell.com 403. **Supplement NOT opened.** **Accessed:** 2026-12-23 **Authority rank:** 1

**Key Extracted Points (verbatim, Table 1 and text):**

1. Table 1 "Most Frequent Motives Recovered by the Selection Process": "Amino-terminal enhancer of split, mRNA - AES - 3' UTR - 136 [nt core area]" and "Mitochondrially encoded 12S rRNA - mtRNR1 - ncRNA - 142 [nt]".
2. "The commonly used 3' UTRs in mRNA therapeutics are derived from alpha- and beta-globins"; hBg = human beta-globin 3'UTR is the benchmark; "two head-to-tail-cloned hBg 3' UTRs (2hBg) are superior to a single copy"; "Homologous dUTRs (fusion of two copies of the same element) ... are prone to recombination".
3. "the mtRNR1 and AES motives were among the 3' UTRs that had the lowest number of predicted binding sites for miRNAs and the highest total hybridization energies" (IntaRNA, miRNAs of human dendritic cells); "Functional half-lives of mRNAs correlated negatively with the number of predicted miRNA-binding sites in the 3' UTRs".
4. The element sequences are in the unopened supplement. They are therefore taken from the vaccine records (E9, E11) and located on the natural genes by the oracle (E14).

### E14 - RefSeq / GenBank records fetched by the oracle (NCBI efetch, `rettype=gb`)

**Retrieved by:** curl (HTTP 200) of NM_000558.5 (HBA1), NM_000517.6 (HBA2), NM_000518.5 (HBB), NM_001130.6 (AES, TLE5 transcript variant 2), NC_012920.1 (human mtDNA, bases 600-1700). **Accessed:** 2026-12-23 **Authority rank:** 1 (curated reference records)

**Key Extracted Points (computed by the oracle):**

1. The RefSeq records carry no UTR features; UTR = bases before the first CDS base and after the last CDS base. HBA1: CDS 38..466 of 577 -> 5'UTR 37 nt, 3'UTR 111 nt; HBA2 (CDS 38..466 of 576): 37 / 110 nt; HBB (CDS 51..494 of 628): 50 / 134 nt. HBA1 and HBA2 5'UTRs are identical (matches E12).
2. Local alignment (Biopython PairwiseAligner, +2/-3/-5/-2) of the WHO 3'UTR: AES segment = 3'UTR[6:142] (136 nt) onto NM_001130.6 1275..1411 with **134/136 identities** (the two C->U substitutions of E12); mtRNR1 segment = 3'UTR[142:281] (139 nt) onto NC_012920.1 758..897 with **139/139** identities. WHO 5'UTR[14:49] vs HBA1 5'UTR[2:37]: 34/35 identities (the 3'-terminal 35 nt of the alpha-globin leader; the vaccine leader differs by the optimised Kozak end, E9). mRNA-1273 3'UTR vs HBA1 3'UTR: 108/110 (one AUG -> UAG, one more change).
3. UTR AUG content (DNA ATG positions, 0-based): HBA1 3'UTR [18]; HBA2 3'UTR []; HBB 3'UTR [76]; mRNA-1273 3'UTR []; BNT162b2 3'UTR [16, 25, 87, 155]. No 5'UTR of the library contains an upstream AUG.

### E15 - miRBase mature sequences and the detargeting designs (Brown 2006; Jain 2018)

**URL:** https://mirbase.org/download/mature.fa (6.1 MB, HTTP 200) **Retrieved by:** curl. **Accessed:** 2026-12-23 **Authority rank:** 1 (miRNA registry)
`hsa-miR-122-5p` MIMAT0000421 `UGGAGUGUGACAAUGGUGUUUG`; `hsa-miR-142-3p` MIMAT0000434 `UGUAGUGUUUCCUACUUUAUGGA`; `hsa-miR-142-5p` MIMAT0000433 `CCCAUAAAGUAGAAAGCACUACU`; `hsa-miR-21-5p`, `hsa-miR-34a-5p` (rows in the oracle corpus).

**Brown et al. (2006), Nat Med 12(5):585-591** (https://doi.org/10.1038/nm1398; PubMed 16633348, abstract via efetch): "Transgene expression from vectors incorporating target sequences for mir-142-3p was effectively suppressed in intravascular and extravascular hematopoietic lineages, whereas expression was maintained in nonhematopoietic cells." (full text not opened; rank 1, abstract).

**Jain et al. (2018), Nucleic Acid Ther 28(5):285-296** (https://doi.org/10.1089/nat.2018.0734; PMC6157376, full text opened): "we incorporated perfectly complementary microRNA target sites (miRts) for either miR122 or miR142 into the 3' UTR of in vitro transcribed mRNA"; "miR122 is specific to healthy hepatocytes ... miR142 is specific to cells of the hematopoietic lineage"; "a 3' UTR miR122 target site (122ts) should limit protein expression in healthy hepatocytes ... whereas a 3' UTR miR142 target site (142ts) should limit protein expression in many antigen presenting cells"; 142ts Luc mRNA luminescence in Jurkat cells "only 3% of that obtained with CTRL mRNA"; all uridines replaced by m1Psi. The miR142 arm and the number/spacing of sites are in the unopened supplement (Table S1): not specified in the main text.

### E16 - Holtkamp et al. (2006), Blood 108(13):4009-4017 (3'UTR context)

**URL:** https://doi.org/10.1182/blood-2006-04-015024 **Retrieved by:** PubMed abstract via efetch (PMID 16940422). **Authority rank:** 1 (abstract only)
"2 sequential beta-globin 3' untranslated regions cloned head to tail between the coding region and the poly(A) tail each independently enhanced RNA stability and translational efficiency." The paper's own beta-globin fragment is not opened; the library carries the natural RefSeq HBB 3'UTR (E14) and says so.

### E17 - ViennaRNA (software)

`RNA.fold` of ViennaRNA 2.8.0 (Python bindings, installed), default parameters (Turner 2004, 37 C, dangles 2). Reference implementation (rank 3) for the structure part. The C# energy model is a second Turner-2004 implementation; the repository's siblings compare the two with a stated tolerance of 3 kcal/mol (MRNA-IVT-001 test M5).

---

## Documented Corner Cases and Failure Modes

### From Kozak 1987 / 1991 / 1997 / Noderer 2014

1. **Upstream AUG = any AUG before the CDS start** (E1 pt 4); both in-frame and out-of-frame count.
2. **Context truncated at the 5' end:** a 5'UTR shorter than 6 nt cannot supply -6..-1; positions that do not exist are not matches (no source states the convention: ASSUMPTION A2).
3. **-3R without +4G, or +4G without -3R** is the "one of two" case of the rule of thumb (E4 pt 2).
4. **+4G/+5U** is less efficient than +4U/+5U (E3 pt 2, E4 pt 3): the two-base rule is a rule of thumb, not a quantitative score.
5. **Upstream AUG in a strong context** is expected to capture ribosomes (E4 pt 4).

### From Johnstone 2016 / Calvo 2009

1. **uORF vs oORF:** a uORF is closed (stop) before the CDS AUG; an oORF has its start upstream and its stop downstream of the CDS AUG (E5 pt 2). An AUG in frame with the CDS and without an intervening stop makes an N-terminal extension of the main protein (not a uORF; follows from E5 pt 2 for frame 0; labelled `InFrameExtension`, A3).
2. **Calvo's definition** counts out-of-frame start codons; Johnstone's counts all in-frame AUG-stop pairs closed before the CDS (so a closed in-frame uORF is a uORF for Johnstone, E5 pt 1). The unit reports the frame and the kind so that either definition can be applied.
3. **Most distal in-frame AUG:** for several in-frame AUGs sharing one stop, Johnstone takes the most distal start as the ORF; the unit reports every AUG (Kozak 1987 counts every upstream ATG) and each carries its own ORF.

### From the UTR documents

1. **mRNA-1273 3'UTR boundary:** 116 nt (3881-3996) vs "119 nt" in the summary line (differs by the stop UGA 3878-3880) - E10 pt 2.
2. **BNT162b2 plasmid records end 5 nt before the WHO 3'UTR end** (290 vs 295 nt), E11 pt 2.
3. **N1-methylpseudouridine:** the documents print U as m1Psi; library sequences are stored in the DNA alphabet (T), standard A/C/G/T, and carry no chemistry (modified nucleosides belong to MRNA-MODNUC-001).
4. **AES segment is not the wild-type sequence:** two C->U substitutions (134/136 identities, E12 pt 3, E14 pt 2).

### From Kozak 1986 / Babendure 2006

1. **Structure that blocks scanning:** a hairpin of about -50 kcal/mol reduces expression 85-95%; -30 kcal/mol at the AUG does not (E7). Hairpin near the cap: abrupt decrease between -25 and -35 kcal/mol, strongly dependent on cap distance (E8).

---

## Test Datasets

### Dataset D1: UTR library (oracle element rows)

**Source:** E9, E10, E14 via `mrna_utr_oracle.py`; file `TestData/MrnaUtr/mrna_utr_oracle.jsonl.gz`.

| Element id | Part | Length | Source |
|---|---|---|---|
| BNT162b2_5UTR | 5' | 52 | WHO 11889 pos. 3-54; = GenBank PP544446.1 / PP544445.1 |
| BNT162b2_3UTR | 3' | 295 | WHO 11889 pos. 3880-4174 (AES 136 nt at 6..142, mtRNR1 139 nt at 142..281) |
| mRNA-1273_5UTR | 5' | 56 | Moderna 3.2.S.1.2 pos. 3-58 |
| mRNA-1273_3UTR | 3' | 116 | Moderna 3.2.S.1.2 pos. 3881-3996 |
| HBA1 / HBA2 / HBB 5'UTR | 5' | 37 / 37 / 50 | NM_000558.5 / NM_000517.6 / NM_000518.5 |
| HBA1 / HBA2 / HBB 3'UTR | 3' | 111 / 110 / 134 | same records |

### Dataset D2: hand-computed synthetic scans (oracle `synthetic_scan` rows; hand check written out)

Positions 0-based in the 5'UTR; frame = (len(UTR) - AUG index) mod 3, 0 = in frame with the CDS AUG; the scan reads codons from the AUG through UTR+CDS to the first UAA/UAG/UGA.

| Case | 5'UTR | CDS | Hand computation | Result |
|---|---|---|---|---|
| S1 | GCCGCCACC | AUGGCUGAA | no AUG | none |
| S2 | AAAUGGCCUAACC (13) | AUGGCUGAA | AUG at 2, frame (13-2) mod 3 = 2; codons AUG GCC UAA, stop ends at 11 <= 13 | uORF, out of frame, 9 nt |
| S3 | AAUGCCCACC (10) | AUGGCUGAA | AUG at 1, frame 9 mod 3 = 0; codons AUG CCC ACC AUG GCU GAA, no stop | in-frame extension, no stop |
| S4 | AAAUGCCACC (10) | AUGGCUGAAUAA | AUG at 2, frame 2; AUG CCA CCA UGG CUG AAU AA, no in-frame stop | oORF (open) |
| S5 | AUGAAAUGUAAGCC (14) | AUGGCUGAA | AUG at 0 frame 2: AUG AAA UGU AAG CCA UGG CUG AA no stop -> oORF; AUG at 5 frame 0: AUG UAA stop ends 11 <= 14 | oORF + uORF (in frame, 6 nt) |

### Dataset D3: Kozak cases (oracle `kozak_case` rows, hand-checkable)

Match counts: consensus = positions -6..-1 vs `GCCRCC` plus +4 = G (max 7); Noderer motif = `RYMRMV` at -6..-1, +4 = G, +5 = C (max 8). Positions that do not exist count as non-matches.

| Sequence (RNA), AUG index | -3 / +4 | Class | Consensus matches | Noderer matches |
|---|---|---|---|---|
| GCCACCAUGG, 6 | A / G | strong | 7 | 7 (+5 absent) |
| GCCGCCACCAUGG, 9 | A / G | strong | 7 | 7 |
| GCCGCCGCCAUGG, 9 | G / G | strong | 7 | 7 |
| ACCAUGG, 3 (3 upstream nt missing) | A / G | strong | 4 | 4 |
| CCAUGG, 2 (-3 missing) | none / G | adequate | 3 | 3 |
| AUUUUUAUGU, 6 | U / U | weak | 0 | 2 |
| UUUGUUAUGC, 6 | G / C | adequate | 1 | 2 |
| AAAAAAAUGA, 6 | A / A | adequate | 1 | 5 |

Hand check of the first row: -6..-1 = G C C A C C against G C C R C C = 6 matches, +4 = G = 7; against R Y M R M V: G R, C Y, C M, A R, C M, C V = 6, +4 G = 7, +5 absent. Library 5'UTRs with the first CDS codons read from the same records (oracle `utr5_scan` rows): BNT162b2 (`AUG UUC`) and mRNA-1273 (`AUG UUC`): -3 = A, +4 = U -> **adequate**, 6 consensus matches (the 5'UTR ends `GCCACC` / `GCCACC`); HBA1 and HBA2 (`AUG GUG`) and HBB (`AUG GUG`): -3 = A, +4 = G -> **strong**, 6 consensus matches (the 6 bases before the AUG are not GCCRCC: HBA1/HBA2 `CCCACC`, -6 is C not G).

### Dataset D4: 5'UTR structure (ViennaRNA 2.8.0, MFE kcal/mol)

| Element | 5'UTR alone | 5'UTR + first 30 CDS nt |
|---|---|---|
| BNT162b2 | -9.2 | -17.4 |
| mRNA-1273 | -2.8 | -13.5 |
| HBA1 / HBA2 | -10.2 | -19.1 |
| HBB | -10.1 | -19.5 |

None reaches the -25 .. -35 transition band (E8) as an MFE of the whole window.

### Dataset D5: miRNA screening (oracle `mirna_sites`, `mirna_design` rows)

* Perfectly complementary site (reverse complement of the mature miRNA, Jain 2018 design) flanked by `GCGCGC` / `CGCGCG`: miR-122-5p 8mer at 20..27; miR-142-3p 8mer at 21..28; miR-21-5p 8mer 22..29; miR-34a-5p 8mer 20..27; miR-142-5p 7mer-m8 at 21..27 (nt 1 is C, so the base opposite it is G, not A).
* Natural library 3'UTRs: no 6mer or longer seed site for miR-122-5p, miR-142-3p, miR-142-5p in any of the five 3'UTRs; one 7mer-A1 of miR-21-5p at 237..243 (BNT162b2 3'UTR). Site classes by Bartel 2009 / TargetScan: 8mer = nt 2-8 match + A opposite nt 1; 7mer-m8 = nt 2-8; 7mer-A1 = nt 2-7 + A; 6mer = nt 2-7 (rules as implemented by `FindTargetSites`, whose coordinates are `Start` = the m8 base for 8mer / 7mer-m8 and the first base of the 6-nt core for 7mer-A1 / 6mer, `End` = last base of the site).

---

## Unreachable or unopened (BLOCKED parts)

| Item | Tried | Consequence |
|---|---|---|
| Kozak 1987 / 1991 / 1986 full text (scanned PDF) | PMC page, PMC instance PDF, OUP, Europe PMC render: bot challenge / 403 | only abstracts used (E1, E2, E7) |
| Noderer 2014 Supplementary Table S1 (PWMs) | PMC supplement link (challenge) | no numeric Kozak PWM score; the unit offers the rule-of-thumb class and the two published motifs only |
| Orlandini 2019 Supplement (Table S1-S3, element sequences) | PMC `bin/mmc1.pdf` (challenge), cell.com (403) | AES/mtRNR1 sequences taken from the vaccine records and located by alignment (E13, E14) |
| Jain 2018 Supplementary Table S1 (miRts design) | not in the PMC text | copy number / spacing / arm of miR142 not sourced; the design helper takes them from the caller (A4) |
| The beta-globin fragment of Holtkamp 2006 / Orlandini 2019 (hBg, 2hBg) | abstract only / supplement blocked | library carries the natural RefSeq HBB 3'UTR (134 nt), not "the hBg element of the papers"; the 2hBg head-to-tail duplication is a caller operation |
| Mockey 2007 (miR-122 detargeting cited in the task) | PubMed searches for the title/author/year found only Mockey 2006 (BBRC 344:1042, ARCA/poly(A), not miRNA) | not cited; no source of that name was opened |
| WHO original of INN 11889 on who.int | mirror at berthub.eu used | cross-checked with two GenBank records (E11) |
| Warren et al. 2010 (origin of the mRNA-1273 5'UTR) | not searched | not needed: the 5'UTR is taken from E10 |
| Moderna mRNA-1273 sequence from Jeong et al. (Stanford GitHub) | file names not reachable (GitHub API refused) | E10 used instead |

---

## Assumptions

1. **ASSUMPTION A1: strength labels.** "strong / adequate / weak" are labels for the three classes of the rule of thumb (both of -3R and +4G / one / neither) of E4 pt 2; the sources define the criteria, not the labels. The class is not a probability.
2. **ASSUMPTION A2: truncated context.** A context position that lies before the 5' end of the sequence is a non-match (no source states it).
3. **ASSUMPTION A3: `InFrameExtension`.** An upstream AUG in frame with the CDS and without an intervening stop is reported as an N-terminal extension, not as a uORF (Johnstone's uORF is closed before the CDS; Calvo's uORF is out of frame). The kind follows from both definitions; the label is ours.
4. **ASSUMPTION A4: caller-chosen design parameters.** The number of detargeting sites per miRNA and their spacer are caller inputs (Jain 2018 main text does not state them; Brown 2006 full text not opened).
5. **ASSUMPTION A5: window MFE as a proxy.** The thresholds -25/-35 (hairpin, E8) and -50 (E7) were measured for single designed hairpins; applying them to the MFE of the whole 5'UTR (+30 nt) window is a screening heuristic, labelled as such in the report.
6. **ASSUMPTION A6: CDS head for the structure window.** The 30 nt of CDS in the second window is our choice (the structure around the start codon matters, E7 pt 1); Xia 2021 used 20 + 20 nt in a different program.

---

## Recommendations for Test Coverage

1. **MUST Test:** library UTRs equal the oracle rows (BNT162b2 5'UTR 52 nt / 3'UTR 295 nt; mRNA-1273 56 / 116; HBA1, HBA2, HBB) - Evidence: E9, E10, E11, E14, D1.
2. **MUST Test:** the AES (136 nt) and mtRNR1 (139 nt) segments of the BNT162b2 3'UTR sit at 6..142 and 142..281 of the 3'UTR with 134/136 and 139/139 identities to the natural genes - Evidence: E9 pt 1, E12 pt 3, E13 pt 1, E14 pt 2.
3. **MUST Test:** the five library 5'UTRs have no upstream AUG - Evidence: E12 pt 4, E14 pt 3, D1.
4. **MUST Test:** `FindUpstreamAugs` reports every AUG before the CDS start (Kozak 1987), with frame and kind per D2 (hand computed) - Evidence: E1 pt 4, E5 pt 2, E6 pt 1.
5. **MUST Test:** the Kozak class follows the -3R/+4G rule; BNT162b2 and mRNA-1273 starts are "adequate" (A at -3, U at +4), HBA1 start "strong" - Evidence: E3 pt 1, E4 pt 2, D3.
6. **MUST Test:** consensus (GCCRCC+G) and Noderer motif (RYMRMV+GC) match counts equal the oracle rows - Evidence: E1 pt 1, E4 pt 1, D3.
7. **MUST Test:** miRNA screen delegates to `FindTargetSites` and equals the independent reference on the perfect-site designs and on the library 3'UTRs - Evidence: E15, D5.
8. **MUST Test:** `DesignTargetSites` for a miRNA inserts the reverse complement of the mature sequence; the screen finds an 8mer when the base opposite nt 1 is A (nt 1 = U: miR-122-5p, miR-142-3p, miR-21-5p, miR-34a-5p) and a 7mer-m8 for miR-142-5p (nt 1 = C) - Evidence: E15 (Jain 2018), D5.
9. **MUST Test:** 5'UTR MFE of the two windows equals the ViennaRNA value within 3 kcal/mol; structure flags at the sourced thresholds (-50 inclusive; -25/-35 band) - Evidence: E7, E8, E17, D4.
10. **MUST Test:** invalid input (null, non-nucleotide characters, empty CDS) is rejected; T = U, case-insensitive - Evidence: library convention (`SequenceCase`), no biological source (not an Evidence-bound biology claim).
11. **SHOULD Test:** HBA1 3'UTR has one AUG and mRNA-1273's has none (AUG removed, E10 pt 4); WHO vs PP544446.1 / PP544445.1 flank identity (E11).
12. **SHOULD Test:** short 5'UTR (< 6 nt) context handling (A2); an upstream AUG at index 0.
13. **COULD Test:** metamorphic: appending a stop-free spacer to the 5'UTR end keeps the frame arithmetic consistent.

---

## References

1. Kozak M (1987). An analysis of 5'-noncoding sequences from 699 vertebrate messenger RNAs. Nucleic Acids Res 15:8125-8148. https://doi.org/10.1093/nar/15.20.8125
2. Kozak M (1991). An analysis of vertebrate mRNA sequences: intimations of translational control. J Cell Biol 115:887-903. https://doi.org/10.1083/jcb.115.4.887
3. Kozak M (1997). Recognition of AUG and alternative initiator codons is augmented by G in position +4 but is not generally affected by the nucleotides in positions +5 and +6. EMBO J 16:2482-2492. https://doi.org/10.1093/emboj/16.9.2482
4. Noderer WL et al. (2014). Quantitative analysis of mammalian translation initiation sites by FACS-seq. Mol Syst Biol 10:748. https://doi.org/10.15252/msb.20145136
5. Johnstone TG, Bazzini AA, Giraldez AJ (2016). Upstream ORFs are prevalent translational repressors in vertebrates. EMBO J 35:706-723. https://doi.org/10.15252/embj.201592759
6. Calvo SE, Pagliarini DJ, Mootha VK (2009). Upstream open reading frames cause widespread reduction of protein expression and are polymorphic among humans. PNAS 106:7507-7512. https://doi.org/10.1073/pnas.0810916106
7. Kozak M (1986). Influences of mRNA secondary structure on initiation by eukaryotic ribosomes. PNAS 83:2850-2854. https://doi.org/10.1073/pnas.83.9.2850
8. Babendure JR et al. (2006). Control of mammalian translation by mRNA structure near caps. RNA 12:851-861. https://doi.org/10.1261/rna.2309906
9. WHO INN document 11889, BNT162b2 (tozinameran) mRNA. https://berthub.eu/articles/11889.doc (mirror)
10. ModernaTX, mRNA-1273 (CX-024414) 3.2.S.1.2 Structure, UK FOI 22/1004 attachment 2. https://assets.publishing.service.gov.uk/media/659e8576e96df5000df843c2/FOI_22-1004_PDF_attachment___2_.pdf
11. GenBank PP544446.1, PP544445.1 (BNT162b2 vaccine plasmid clones). https://www.ncbi.nlm.nih.gov/nuccore/PP544446.1
12. Xia X (2021). Detailed dissection and critical evaluation of the Pfizer/BioNTech and Moderna mRNA vaccines. Vaccines 9:734. https://doi.org/10.3390/vaccines9070734
13. Orlandini von Niessen AG et al. (2019). Improving mRNA-based therapeutic gene delivery by expression-augmenting 3' UTRs identified by cellular library screening. Mol Ther 27:824-836. https://doi.org/10.1016/j.ymthe.2018.12.011
14. RefSeq NM_000558.5, NM_000517.6, NM_000518.5, NM_001130.6; NC_012920.1. https://www.ncbi.nlm.nih.gov/nuccore/NM_000558.5
15. miRBase mature.fa. https://mirbase.org/download/mature.fa
16. Brown BD et al. (2006). Endogenous microRNA regulation suppresses transgene expression in hematopoietic lineages and enables stable gene transfer. Nat Med 12:585-591. https://doi.org/10.1038/nm1398
17. Jain R et al. (2018). MicroRNAs enable mRNA therapeutics to selectively program cancer cells to self-destruct. Nucleic Acid Ther 28:285-296. https://doi.org/10.1089/nat.2018.0734
18. Holtkamp S et al. (2006). Modification of antigen-encoding RNA increases stability, translational efficacy, and T-cell stimulatory capacity of dendritic cells. Blood 108:4009-4017. https://doi.org/10.1182/blood-2006-04-015024
19. Bartel DP (2009). MicroRNA target recognition and regulatory functions. Cell 136:215-233. https://doi.org/10.1016/j.cell.2009.01.002 (site classes as implemented and documented in `MiRnaAnalyzer`; not re-opened here)
20. Lorenz R et al. (2011). ViennaRNA Package 2.0. Algorithms Mol Biol 6:26. https://doi.org/10.1186/1748-7188-6-26 (program version 2.8.0 run; paper not re-opened)

---

## Change History

- **2026-12-23**: Initial documentation (B32, phase U1/U2).
