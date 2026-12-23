# Evidence Artifact: MRNA-ASSEMBLE-001

**Test Unit ID:** MRNA-ASSEMBLE-001
**Algorithm:** Full mRNA construct assembly from a planned epitope list (integration unit): cap analogue + 5'UTR + (signal peptide) + epitope string joined by linkers (+ MITD) + stop codon(s) + 3'UTR + poly(A) tail, with the round-trip translation check (gap item 74), restriction / start / linearisation / UTR / GC / immunostimulation / junction screens and the optional modified-nucleoside fraction
**Date Collected:** 2026-12-23
**Status:** research-grade, alpha, not for clinical or diagnostic use

Client name for every fetch: `Seqeron-review/1.0`. Oracle: `tools/review/oracles/B32/mrna_assemble_oracle.py` -> `tests/Seqeron/Seqeron.Genomics.Tests/TestData/MrnaAssemble/mrna_assemble_oracle.jsonl.gz` (9 rows, deterministic, byte-identical on re-run; Biopython 1.89). The oracle imports no Seqeron code; it is an independent Python re-assembly of the worked examples written from rules R1-R12 below.

This unit composes units that already carry their own Evidence (MRNA-LINKER-001, -SIGNAL-001, -TAIL-CAP-001, -IVT-001, -UTR-001, -IMMUNOSTIM-001, -MODNUC-001, -CODON-STRUCT-001). Their element facts (linker library, signal / MITD sequences, cap and initiator rules, linearisation geometry, UTR library, Kozak / uORF rules, immunostimulation profile) are NOT re-derived here; this Evidence adds only what is new at the integration level: the element order and offsets of a published full mRNA, the round-trip translation contract, and the cross-element screens. Where a rule is inherited, the row names the unit Evidence it comes from.

---

## Online Sources

### S1 - WHO INN document 11889, BNT162b2 (tozinameran): "Messenger RNA encoding the full-length SARS-CoV-2 spike glycoprotein" (element table and full sequence)

**URL:** https://berthub.eu/articles/11889.doc (mirror of the WHO INN Proposed List document 11889; OLE .doc, text recovered as UTF-16, the printed sequence writes psi for U)
**Retrieved by:** curl (`Seqeron-review/1.0`, HTTP 200, 71 680 bytes); text extracted by the oracle; element table and 4 284-character sequence parsed at run time (psi -> T); every number below is asserted by the oracle.
**Accessed:** 2026-12-23
**Authority rank:** 2 (official WHO nomenclature document; regulatory sequence disclosure)

**Key Extracted Points (verbatim table rows, positions are the document's):**

1. **Cap:** "A modified 5'-cap1 structure (m7G+m3'-5'-ppp-5'-Am)", positions **1-2**; legend "cap G1A2 = m7G+m3'-5'-ppp-5'-Am2'-3'-p-". Position 1 is the cap m7G, position 2 the first transcribed nucleotide A (2'-O-methyl).
2. **5'UTR:** "5'-untranslated region derived from human alpha-globin RNA with an optimized Kozak sequence", positions **3-54** (52 nt).
3. **sig:** "S glycoprotein signal peptide (extended leader sequence)", positions **55-102** (48 nt = 16 codons, `MFVFLVLLPLVSSQCV`).
4. **S protein_mut:** "Codon-optimized sequence encoding full-length SARS-CoV-2 spike (S) glycoprotein containing mutations K986P and V987P ...; stop codons: 3874-3879 (underlined)", positions **103-3879**. The oracle reads `TGATGA` at 3874-3879: **two consecutive stop codons**. CDS 55-3879 = 3 825 nt = 1 273 sense codons + 2 stops.
5. **3'UTR:** "two sequence elements derived from the amino-terminal enhancer of split (AES) mRNA and the mitochondrial encoded 12S ribosomal RNA", positions **3880-4174** (295 nt).
6. **poly(A):** "A 110-nucleotide poly(A)-tail consisting of a stretch of 30 adenosine residues, followed by a 10-nucleotide linker sequence and another 70 adenosine residues", positions **4175-4284**. Oracle: `A30 + GCATATGACT + A70`.
7. Legend: "m1Psi = 1-methyl-3'-pseudouridylyl": the drug substance is fully N1-methylpseudouridine-modified (modified-uridine fraction 1.0 for the immunostimulation profile).
8. **Derived by the oracle (computed, not typed):** total 4 284; transcript = positions 2..4284 = **4 283 nt** (1 leader A + 52 + 3 825 + 295 + 110); CDS translated with Biopython = 1 273 residues + `**`; 801 U (T) in the transcript; CDS GC fraction 0.5697; 50-nt sliding-window CDS GC min 0.38, max 0.66; the 3'UTR starts `CTCGAG` (XhoI) and the 5'UTR contains `ACTAGT` (SpeI) at 0-based 6; the CDS contains one BamHI site; BspQI / SapI / BsaI / BsmBI / EcoRI / HindIII / NotI / SmaI / NsiI have no site in the transcript.
9. **Leader consequence:** the 5'UTR (positions 3-54) begins `GAAUAAAC...`; the transcript begins with position 2 = `A`. So +1 +2 = `AG` = the initiator of the BNT162b2 / CleanCap-AG analogue (MRNA-TAIL-CAP-001 S1, S5) is the leader `A` plus the first UTR nucleotide `G`. This is the observation behind rule R3.

### S2 - GenBank PP544446.1 ("Vector BNT162b2 clone Vacc_Batch_FP9359", Raoult 2024, 7 692 bp) and OR134577.1 (McKernan et al. 2023, 7 810 bp)

**URL:** https://www.ncbi.nlm.nih.gov/nuccore/PP544446.1 ; https://www.ncbi.nlm.nih.gov/nuccore/OR134577.1
**Retrieved by:** curl of NCBI E-utilities `efetch` (`rettype=fasta`), HTTP 200.
**Accessed:** 2026-12-23
**Authority rank:** 2 for geometry (public sequence records of the plasmid; data, not literature); independent of S1 (different origin: sequencing of vial plasmid DNA).

**Key Extracted Points (computed by the oracle):**

1. PP544446.1 holds exactly one `TAATACGACTCACTATA` (T7 core, index 3507). The excerpt from there to the end of the first 290 nt of the 3'UTR (4 185 nt) is compared with the assembled `T7 + leader A + 5'UTR + CDS(3 825 nt, both stops) + 3'UTR[0..290)` of S1: **4 184 of 4 185 positions agree; the single difference is at excerpt index 1604 (record: IUPAC `K` = G/T; assembled: `T`), inside codon 512 of the CDS**. The record is therefore consistent with the WHO sequence everywhere it makes a call, and the 5'UTR -> CDS -> 3'UTR order, the 53-nt `+1..ATG-1` span and the tandem stops are confirmed from an independent origin. The record's 3'UTR ends 5 nt before the WHO 3'UTR end (MRNA-UTR-001 E11), which is why only 290 nt are compared.
2. The record translates (Biopython) to the WHO protein except residue 512 (`X` for the ambiguous codon).
3. OR134577.1 (a Megahit assembly): 5'UTR at 3621 (one copy), T7 core at 3603, its CDS carries many differences from S1 (a different, variant-bivalent sequence) and is NOT used for the CDS. Observation only: the record contains `GAAGAGC` (the reverse-complement BspQI/SapI recognition site) at index 79, immediately after an `A` run, i.e. a type IIS site placed right after the poly(A) of the plasmid, as the NEB design rule (MRNA-IVT-001 NEB points 2-3) prescribes. The assembly does not represent the poly(A) reliably (MRNA-TAIL-CAP-001 Evidence 12), so this is a qualitative corroboration of the design pattern, not a measured geometry.

### S3 - Nature (2026), "Individualized mRNA vaccines evoke durable T cell immunity in adjuvant TNBC", doi:10.1038/s41586-025-10004-2

**URL:** https://www.nature.com/articles/s41586-025-10004-2 (open full text, Methods and Fig. 1 legend)
**Retrieved by:** curl (HTTP 200, 544 kB); the oracle regex-checks the sentences below at run time. (Opened first in MRNA-SIGNAL-001.)
**Accessed:** 2026-12-23
**Authority rank:** 1 (primary paper, BioNTech individualized neoantigen mRNA vaccine; the only opened full text of the poly-epitope architecture that Sahin 2017 and Kranz 2016 introduced)

**Key Extracted Points (verbatim):**

1. "the individualized neoantigen mRNA vaccine consisted of 20 neoantigen vaccine targets encoded on two poly-lipoplexed mRNA molecules. For SNVs, the 27mer peptide region with the changed amino acid in the centre was used, and for frameshift-inducing insertions or deletions the sequence from the changed amino acid to the next stop codon was used. Open reading frames encoding the neoantigen target concatemers were flanked by a secretory signal peptide (SEC) and an MITD for enhanced HLA presentation. The 5' and 3' untranslated regions (UTRs) and the poly(A) tail designs of mRNAs were optimized for stability and translational efficiency."
2. "two synthetic DNA fragments each coding up to ten neoantigen vaccine targets ... connected by non-immunogenic glycine/serine linkers (30 bp long) were cloned into a starting vector, containing the SEC (MRVMAPRTLILLLSGALALTETWAGS) and the MITD domain sequences (IVGIVAGLAVLAVVVIGAVVATVMCRRKSSGGKGGSYSQAASSDSAQGSDVSLTA) for fusion to mutated sequence concatemers" -> element order **signal - e1 - L - e2 - ... - eN - MITD**, N <= 10 per string, linker 10 residues (30 nt). **The linker's residues are not printed**; (GGGGS)2 is the library's flexible 10-mer (MRNA-LINKER-001, Chen 2013) and is used as ASSUMPTION A3.
3. "The DNA was linearized via PCR ... in vitro transcription with T7 RNA polymerase ... in the presence of ATP, CTP, UTP, GTP and beta-S-ARCA(D1) cap analogue" -> a G-initiated (ARCA-type) 5' start is a published neoantigen-vaccine design (rule R3 branch "leader = G").
4. "Molecular designs of the cap, 5' and 3' untranslated regions, and the poly(A) tail ... enhance translation ... in human dendritic cells"; "uridine mRNA" (non-nucleoside-modified): modified-uridine fraction 0 for this architecture (immunostimulatory by design).

### S4 - Sahin et al. (2017), Nature 547:222-226, doi:10.1038/nature23003; Kranz et al. (2016), Nature 534:396-401, doi:10.1038/nature18300 (named in the unit brief)

**URLs:** https://www.nature.com/articles/nature23003 ; https://www.nature.com/articles/nature18300 ; Europe PMC records (PMID 28678784 / 27281205, `inPMC = N`, `isOpenAccess = N`).
**Retrieved by:** curl of the article pages (HTTP 200: abstract, access options and reference list only) and of the Europe PMC REST abstract.
**Accessed:** 2026-12-23
**Authority rank:** 1 (primary papers) - **abstracts only; Methods paywalled. Construct sequences are NOT taken from them.**

**Key Extracted Points (abstract wording):** Sahin 2017: "implemented an RNA-based poly-neo-epitope approach ... design and manufacturing of a vaccine unique for each patient" (concept: several neo-epitopes on one RNA). Kranz 2016: intravenous RNA-lipoplexes deliver antigen RNA to dendritic cells (formulation context). Neither abstract states a sequence, linker or UTR; the architecture is therefore sourced from S3 (rank 1, open) and S1 (rank 2). Listed as unreachable for the Methods; not cited for any sequence or number.

### S5 - Schubert & Kohlbacher (2016), Genome Medicine 8:9, doi:10.1186/s13073-016-0263-6 (re-opened for this unit)

**URL:** https://genomemedicine.biomedcentral.com/articles/10.1186/s13073-016-0263-6
**Retrieved by:** curl (HTTP 200, 415 kB).
**Accessed:** 2026-12-23
**Authority rank:** 1

**Key Extracted Points:** the Fig. 2 legend: "the optimal round trip leading to an SBV of **KLLEEVLLL-HDH-ALADGVQKV-HH-SVASTTTGV**" (three 9-mer epitopes, spacers HDH and HH; used as worked example W1); N epitopes need N-1 spacers, spacer length 0 is legal, and the neo-epitopes of concern are the windows spanning "the connected epitopes e_i, e_j and their spacer s_ij" (rules R1, R9; full extraction in MRNA-LINKER-001 S1).

### S6 - Biopython 1.89 (`Bio.Seq.Seq.translate`, `Bio.Data.CodonTable`, `Bio.Restriction`) - reference implementation

**URL:** https://pypi.org/project/biopython/1.89/ (installed; behaviour recorded by running it)
**Retrieved by:** the oracle runs Biopython 1.89; messages are copied verbatim into the corpus row `negative_controls`.
**Authority rank:** 3 (reference implementation)

**Key Extracted Points (executed, not paraphrased):**

1. `translate(cds=True)` accepts exactly the INSDC CDS shape and raises `TranslationError` otherwise: `ATGAAATGATGA` -> "Extra in frame stop codon 'TGA' found." (so the BNT162b2 `TGATGA` ending is not a "CDS" for Biopython); `ATGAAATGA` -> `MK`; `ATGAAAT` -> "Sequence length 7 is not a multiple of three"; `ATGAAA` -> "Final codon 'AAA' is not a stop codon"; `GTGAAATGA` -> "First codon 'GTG' is not a start codon".
2. Standard table 1 start codons are `['TTG', 'CTG', 'ATG']`, stops `['TAA', 'TAG', 'TGA']`: `TTG` is a valid start for Biopython, but the translation product begins with the table's Met only for `ATG`; the unit requires `ATG` (R4, brief).
3. `to_stop=True` returns the protein before the first stop; `translate()` keeps `*`. `translate(to_stop=True)` of a CDS equals the planned protein iff there is no earlier in-frame stop and the codons encode it (oracle row `worked_example`, asserted for every example).
4. `Bio.Restriction` `Enzyme.search(seq, linear=True)` gives 1-based positions of the first base after the top-strand cut, both strands, dropping sites whose cut falls outside a linear molecule (the reference of `RestrictionAnalyzer`, MRNA-IVT-001 Evidence). `BspQI`/`SapI`: site `GCTCTTC`, `elucidate()` `GCTCTTCN^NNN_N`, `ovhg = -3`. Run-off end = top cut - `ovhg`.

### S7 - UniProtKB P06725 (HCMV pp65), P03485 (influenza A M1), P00750 (tPA)

**URL:** https://rest.uniprot.org/uniprotkb/P06725.txt (and P03485, P00750)
**Retrieved by:** curl (HTTP 200). **Accessed:** 2026-12-23 **Authority rank:** 1 (curated database)
**Key Extracted Points:** residues 495-503 of P06725 = `NLVPMVATV`; 58-66 of P03485 = `GILGFVFTL`; P00750 1..22 = `MDAMKRGLCCVLLLCGAVFVSP` (all asserted by the oracle). The 27-mer windows 486-512 / 49-75 of these proteins and 120-146 of pp65 are test inputs mimicking the 27-mer cassettes of S3 (an epitope list is an input of the unit, not a claim about immunogenicity).

### S8 - Project documents (internal, rank 5 for any biological fact; used only for scope)

`docs/NEOANTIGEN_VACCINE_GAP_ANALYSIS.md` item 74: "round trip: translating the construct gives exactly the planned epitopes - `Translator`". `ALGORITHMS_ROADMAP.md`: MRNA-ASSEMBLE-001 (tier 2, gap item 74 + integration, needs every MRNA-* unit); MRNA-EPITOPE-ORDER-001 is separate and WAITS on NEO-RANK-001 (B31).

---

## What the assembler should compute (rules derived from the sources; `P` = planned protein)

| # | Rule | Source |
|---|---|---|
| R1 | **Planned protein** `P = signal + e1 + L1 + e2 + ... + L(N-1) + eN + MITD`; N epitopes need exactly N-1 linkers (an empty linker / "None" is legal); signal and MITD optional (MITD only with a payload). Epitope spans and linker spans in `P` are reported (0-based, end-exclusive). Order: signal N-terminal, MITD C-terminal. | S3 pt 2; S5; MRNA-LINKER-001, MRNA-SIGNAL-001 |
| R2 | **Start residue:** `P` begins with Met (the three published signals do). Without a signal peptide the planned protein is `M + payload` unless the first epitope already starts with M (ASSUMPTION A1, the epitope set is unchanged; the added M is reported). | ASSUMPTION A1 |
| R3 | **Leader / initiator:** with a cap analogue whose required initiator is `X` (`AG`, `G`, ...), the transcript is `leader + 5'UTR + ...` where `leader` is the shortest prefix of `X` such that `leader + 5'UTR` starts with `X` (BNT162b2: 5'UTR `GAA...`, X = `AG` -> leader `A`; HBA1 5'UTR `ACUC...`, X = `G` -> leader `G`; a UTR already starting with `X` -> empty leader). The cap atom itself is not a transcript nucleotide. | S1 pt 1, 9 (cap = position 1, first transcribed nucleotide position 2); MRNA-TAIL-CAP-001 S1, S5, S12 |
| R4 | **CDS** `= codons(P) + stop`, begins `ATG`; stop = one or more of `TAA/TAG/TGA` (default one `TGA`; BNT162b2 uses two, `TGATGA`, option). **No in-frame stop before the terminal stop run.** Length = 3|P| + 3 x stops. Codons: caller-supplied CDS (validated), or designed (CodonOptimizer; optional joint codon/structure design); forbidden recognition sites are removed by synonymous recoding only. | S1 pt 4; S6 pt 1-3; MRNA-CODON-STRUCT-001 |
| R5 | **Transcript** `= leader + 5'UTR + CDS + 3'UTR + poly(A)` in this order; offsets are the cumulative sums (0-based, end-exclusive). BNT162b2: 1 + 52 + 3 825 + 295 + 110 = **4 283** = WHO positions 2..4284. The assembled transcript from the published parts equals the WHO sequence character for character. | S1 pt 1-8 |
| R6 | **IVT template** `= T7 core (TAATACGACTCACTATA, 17 nt) + transcript (DNA) + N + reverse complement of the linearisation site`, with a single non-A spacer `N` (default `C`): the type IIS enzyme (BspQI/SapI, `GCTCTTC`) cuts the bottom strand so that the run-off ends exactly at the poly(A) end (extra bases 0). The T7 core occurs once (forward), the reverse complement of the core nowhere; the linearisation enzyme has exactly one site in the template. Run-off end = top cut - `ovhg` (S6 pt 4). | MRNA-IVT-001 (NEB brochure points 2-3, oracle row T1); S6 pt 4; S2 pt 3 |
| R7 | **Round trip:** `Translate(CDS, to first stop) == P` and `Translate(CDS)` = `P + "*"` x stops; the epitope set recovered by cutting the translated protein at the reported epitope spans equals the planned epitopes in the planned order; the start codon is `ATG`; no internal stop. Any failure is an Error issue, never silently repaired. | Gap item 74 (S8); S6 pt 1-3; S3 pt 2 |
| R8 | **Restriction screen:** for the caller-listed enzymes (cloning enzymes) the insert (transcript, both strands, linear) has no site; a site inside a fixed element (published UTR, tail) cannot be recoded and is an Error issue naming the element and 0-based position (BNT162b2 3'UTR starts with XhoI `CTCGAG`, the 5'UTR holds SpeI `ACTAGT` at 6). The linearisation enzyme's recognition sequence (both strands) is always forbidden in the insert. | S1 pt 8; S6 pt 4; MRNA-IVT-001 (unique-site rule, NEB, Grier 2016) |
| R9 | **Junction neo-epitope screen (report only):** for each of the N-1 junctions and each k in the caller's list (default 9), the k-mers of `e_i + L_i + e_{i+1}` that span a junction (`MrnaLinkerLibrary.GetJunctionKmers`), count `= max(0, L+S+R-k+1) - max(0, L-k+1) - max(0, R-k+1)`, each flagged when the k-mer also occurs inside one of the planned epitopes. No binding prediction is made (that belongs to the MHC predictors). | S5; MRNA-LINKER-001 (Schubert & Kohlbacher junction windows) |
| R10 | **5'UTR start context:** no ATG in `leader + 5'UTR` (uORF-free), Kozak context of the CDS ATG reported; `MrnaUtrDesign.AnalyzeFivePrimeUtr`. All five published 5'UTRs of the library are uORF-free. | MRNA-UTR-001 (Kozak 1987, Calvo 2009); S1 pt 8 / oracle `upstreamAtgInLeaderAndUtr5 = 0` |
| R11 | **GC report:** global GC and the minimum / maximum GC of every sliding window of the CDS (window default 50), checked against caller bounds (default 0.30..0.70, ASSUMPTION A2); a breach is a Warning, never a rewrite after the fact. | ASSUMPTION A2; S1 pt 8 (published CDS 0.38..0.66) |
| R12 | **Reports attached:** `MrnaImmunostim.Analyze(transcript, { ModifiedUridineFraction, IsCapped })`, cap start analysis, tail analysis, linearisation assessment; the modified-nucleoside fraction `f` in [0, 1] and kind are recorded (BNT162b2: m1Psi, f = 1; S3 architecture: f = 0); optional positions through `MrnaModifiedNucleosides.Substitute` (count = round-half-away(f x parent bases)). | S1 pt 7; S3 pt 4; MRNA-IMMUNOSTIM-001, MRNA-MODNUC-001 |
| R13 | **Epitope order is an input.** The assembler never reorders. A documented extension point (`IEpitopeOrderer`, identity by default) lets MRNA-EPITOPE-ORDER-001 supply a permutation; the report records the order used and the round trip is checked against that order. | Unit brief; ROADMAP (MRNA-EPITOPE-ORDER-001 waits on NEO-RANK-001) |

### Where the class must live

`MrnaUtrDesign` (R10) and `MiRnaAnalyzer` live in `Seqeron.Genomics.Annotation`, whose project references MolTools (`Seqeron.Genomics.Annotation.csproj`: Infrastructure, Core, IO, Alignment, Analysis, Phylogenetics, MolTools); MolTools references only Infrastructure, Core, Analysis. A MolTools class calling `MrnaUtrDesign` would create a project cycle. Architecture rule 22 (`ArchitectureTests.Types_ShouldResideInNamespaceMatchingTheirAssembly`) additionally fixes the namespace. **Proposal: `Seqeron.Genomics.Annotation.MrnaConstructAssembler` in `src/Seqeron/Algorithms/Seqeron.Genomics.Annotation/MrnaConstructAssembler.cs`**, tests under `Unit/Annotation/`. (The csproj line `Compile Remove="Unit\MolTools\MrnaAssem*.cs"` assumes a MolTools placement and does not hide files in `Unit/Annotation`; it can be dropped when the first test file lands.)

---

## Documented Corner Cases and Failure Modes

### From WHO INN 11889 / Biopython (S1, S6)

1. **Tandem stop codons:** the published CDS ends `TGATGA`; Biopython `cds=True` rejects it (one terminal stop only). The assembler's "no internal stop" rule is therefore defined as "no stop before the terminal run of stop codons", and `cds=True` is used only when exactly one stop is requested.
2. **`TTG`/`CTG` starts:** accepted by Biopython table 1, refused by the unit (ATG required).
3. **Frame:** a CDS whose length is not a multiple of three, or that lacks a terminal stop, is invalid (S6 pt 1).
4. **Leader nucleotide is not part of the 5'UTR element** (S1: 5'UTR = 3-54, transcript start = 2): a construct built as `5'UTR + CDS + ...` without the leader would start `GAAUAAAC`, not the `AG` initiator the BNT162b2 cap analogue requires (MRNA-TAIL-CAP-001 would flag `INITIATOR_MISMATCH`).

### From the unit Evidence files

5. **AG-initiator templates and the IVT promoter finder:** `MrnaIvtTemplate.FindT7Promoters` matches the 18-mer core `TAATACGACTCACTATAG` (+1 = G) with 0 mismatches by default; an AG-initiated template (`TAATACGACTCACTATA` + `AG...`, BNT162b2, CleanCap) has +1 = A and is found only with `maxMismatches >= 1`. Consequently `MrnaIvtTemplate.AnalyzeTemplate` reports "No T7 promoter" for such a template, and for a circular topology `AssessLinearization` loses `plusOne` (extra-base arithmetic then uses the supplied numbering). The assembler therefore checks the promoter with the 17-nt core of `MrnaTailCap` (TriLink N-7113) and assesses a LINEAR template (`circular: false`, which does not need +1). **Cross-unit observation reported to the batch lead (candidate defect of MRNA-IVT-001), not fixed here.**
6. **The type IIS spacer:** with the reverse site, exactly one non-A spacer nucleotide between the poly(A) and `GAAGAGC` gives extra bases 0 (oracle: BspQI and SapI, every example, run-off end = poly(A) end); a forward-oriented site gives 11 extra bases (MRNA-IVT-001 row T3).
7. **A back-translation can create a site:** the arbitrary back-translation of `ACDEFGHIK|LMNPQRSTV|FGHIKLMNP` contains an EcoRI site (oracle `no_spacer_junction_recreates_epitope`: EcoRI count 1 in the insert); the designed CDS must be recoded, a fixed UTR hit cannot.
8. **A junction window can recreate a planned epitope:** without spacers, window `FGHIKLMNP` spanning junction 1 of the example equals the third planned epitope (k = 9; for k = 8 the two windows `FGHIKLMN`, `GHIKLMNP`); it is reported with the flag, not suppressed.

---

## Test Datasets

### Dataset D1: BNT162b2 reference (oracle rows `bnt162b2_reference`, `worked_example` name `bnt162b2_supplied_cds`)

**Source:** S1 + S2.

| Parameter | Value |
|---|---|
| WHO sequence length / SHA-256 | 4 284 / stored in the row (`whoSha256`) |
| Leader / 5'UTR / CDS / 3'UTR / tail | `A` / 52 nt / 3 825 nt (`TGATGA` end) / 295 nt / 110 nt |
| Transcript offsets (0-based, end-exclusive) | leader [0,1), 5'UTR [1,53), CDS [53,3878), 3'UTR [3878,4173), poly(A) [4173,4283) |
| Protein | 1 273 residues, first 16 = signal `MFVFLVLLPLVSSQCV` |
| Template (T7 17 + transcript + `C` + `GAAGAGC`) | 17 + 4 283 + 1 + 7 = 4 308 nt, poly(A) end 4 300 |
| BspQI / SapI run-off | top cut 4 297, ovhg -3, run-off end 4 300, extra 0 |
| Record check | PP544446.1 excerpt (4 185 nt) differs in 1 position (record `K`) from the assembled prefix |

### Dataset D2: worked polyepitope constructs (oracle `worked_example` rows)

| Row | Inputs | Hand-checkable values |
|---|---|---|
| `schubert_dataset_a_tpa_mitd` (W1) | epitopes `KLLEEVLLL`,`ALADGVQKV`,`SVASTTTGV`; spacers `HDH`,`HH`; tPA (22) + MITD (55); BNT162b2 UTRs and tail; AG cap | |P| = 22 + (9+3+9+2+9) + 55 = **109**; CDS 3 x 109 + 3 = **330**; transcript 1 + 52 + 330 + 295 + 110 = **788**; template 17 + 788 + 1 + 7 = **813**; poly(A) end 805; epitope spans in P [22,31), [34,43), [45,54); linker spans [31,34), [43,45); k = 9 junction windows 11 + 10 = **21** |
| `cassette_27mers_sec_mitd_arca` (W2) | three 27-mers (UniProt windows), linker `GGGGSGGGGS` x 2, SEC (26) + MITD (55); HBA1 UTRs; ARCA (+1 = G); A120 | |P| = 26 + 27x3 + 10x2 + 55 = **182**; leader `G`; CDS **549**; transcript 1 + 37 + 549 + 111 + 120 = **818**; template **843**; Kozak context `CCCACC AUG AG` |
| `single_epitope_two_stops` (W3) | `NLVPMVATV`, no linker, tPA + MITD, two stops | |P| = 22 + 9 + 55 = 86; CDS 3 x 86 + 6 = **264**; transcript 1 + 52 + 264 + 295 + 110 = **722**; zero junctions (N = 1) |
| `no_spacer_junction_recreates_epitope` (W4) | `ACDEFGHIK`,`LMNPQRSTV`,`FGHIKLMNP`, no spacers, tPA + MITD, HBA1 UTRs, A120 | |P| = 22 + 27 + 55 = 104; junction windows k = 9: 16 (8 per junction), the window starting at P index 26 equals the third epitope |
| `bnt162b2_supplied_cds` | WHO CDS supplied (signal + S), published UTRs / tail, two stops | transcript equals WHO positions 2..4284 exactly |

### Dataset D3: negative controls (`negative_controls`, Biopython messages verbatim)

Base protein `MKLVAAGGSKR` (arbitrary first-codon back-translation + `TGA`): synonymous swap (codon 2 AAA -> AAG) keeps the protein; non-synonymous (codon 2 -> `GAA`) gives `MELVAAGGSKR`; internal `TAA` at codon 5: to-stop protein `MKLV`, Biopython "Extra in frame stop codon 'TAA' found."; `GTG` start: "First codon 'GTG' is not a start codon"; deletion of one nucleotide: "Sequence length 35 is not a multiple of three"; no terminal stop: "Final codon 'AGA' is not a stop codon".

### Dataset D4: junction-count formula (`junction_count_formula`, 24 hand/formula cases)

`(L, S, R, k)` over (9,3,9), (9,2,9), (27,10,27), (9,0,9), (5,3,5), (3,2,3) x k = 8..11, e.g. (9,3,9,9) = 11, (9,2,9,9) = 10, (9,0,9,9) = 8, (9,3,9,10) = 12 (see the row; the script asserts the formula against explicit window enumeration).

---

## Unreachable or not used (listed, not cited)

| Source | What was tried | Outcome |
|---|---|---|
| Sahin 2017 (Nature 547:222) and Kranz 2016 (Nature 534:396) Methods / Supplementary | nature.com article pages (abstract + reference list only), Europe PMC (`inPMC = N`, `isOpenAccess = N`), PMC page (reCAPTCHA) | Paywalled. Not opened beyond the abstract; the exact Gly/Ser linker residues, the UTR sequences and the construct maps of those papers are NOT used. The GGSGGGGSGG linker sometimes quoted for these constructs was seen in no opened source and is not used. |
| "FI" element amino-acid sequence of S3 (`LVLHARNASCPFPVLGTPSLPRPRVPGMLPPPPAPLTTSASSRHL`) | printed in S3 | Printed but its position and role are not described in the opened text; not implemented (extension via supplied CDS). |
| MRNA-STABILITY-001 (`MrnaStability`) | not present on the branch at the time of this unit | The assembler leaves a documented hook (report slot, null when the unit is absent); no stability number is produced here. |
| WHO INN 11889 on mednet-communities / normalesup mirrors | see MRNA-TAIL-CAP-001 Evidence | The berthub.eu mirror of the same document was opened (S1). |

---

## Assumptions

1. **ASSUMPTION A1: start methionine** - A planned protein with no signal peptide gets an `M` in front unless the first epitope starts with `M`; reported. Needed because translation starts at ATG; not sourced (all published constructs have a signal starting with M).
2. **ASSUMPTION A2: GC window bounds** - window 50 nt, bounds 0.30 .. 0.70, report-only. No source states a bound for mRNA vaccines; the defaults enclose the published BNT162b2 CDS (measured 0.38..0.66, D1) and are caller parameters.
3. **ASSUMPTION A3: Gly/Ser linker residues** - the default uniform linker is `GGGGSGGGGS` ((GGGGS)2, flexible class, Chen 2013); S3 prints only "glycine/serine linkers (30 bp long)". The linker is always caller-supplied or replaceable.
4. **ASSUMPTION A4: default stop** - one `TGA`; additional tandem stops are an option (BNT162b2 uses two). Choice of TGA as the default is not sourced (all three stops are valid); chosen because it matches both published vaccine endings.
5. **ASSUMPTION A5: linearisation default** - BspQI, spacer `C` (MRNA-IVT-001 row T1); the placement rule for another type IIS enzyme (spacer = top-strand offset - recognition length, then verified by `AssessLinearization`) and "recognition directly after the tail" for non-type IIS enzymes are conventions, always followed by the canonical assessment; a result with extra bases > 0 is a Warning with the number.
6. **ASSUMPTION A6: arbitrary codon source in the oracle** - the alphabetically first codon per amino acid is a deterministic test input; it makes no claim about expression. The designed-codon path (CodonOptimizer / joint design) is tested by invariants, not by exact codons.
7. **ASSUMPTION A7: junction k list** - default k = 9 (Schubert & Kohlbacher 9-mer windows); other k are parameters; the screen is report-only because binding needs a predictor (out of scope).
8. **ASSUMPTION A8: epitope-order extension point** - `IEpitopeOrderer` is a design choice for MRNA-EPITOPE-ORDER-001, not from a source.

---

## Recommendations for Test Coverage

1. **MUST Test:** assembling the WHO elements (leader A, 5'UTR, supplied CDS, 3'UTR, tail) reproduces WHO positions 2..4284 exactly (4 283 nt) and the offsets of D1 - Evidence: S1 pt 1-8, R3, R5.
2. **MUST Test:** the planned protein of W1 equals signal + KLLEEVLLLHDHALADGVQKVHHSVASTTTGV + MITD (109 aa) with the spans of D2 - Evidence: S5, S3 pt 2, R1.
3. **MUST Test:** round trip - `Translator.Translate(CDS, toFirstStop)` equals the oracle protein for every worked example; the full translation ends with `*` per stop; the recovered epitopes equal the planned ones in order - Evidence: S6 pt 3, R7, gap item 74.
4. **MUST Test:** a non-synonymous change, an internal stop, a missing ATG, a frameshift and a missing stop are each detected with the right issue code (D3) - Evidence: S6 pt 1.
5. **MUST Test:** a synonymous swap keeps the round trip valid - Evidence: D3.
6. **MUST Test:** CDS length 3|P| + 3 x stops, starts `ATG`, no stop before the terminal run (W1-W3) - Evidence: R4, S1 pt 4.
7. **MUST Test:** leader rule: `A` for the BNT162b2 5'UTR with AG initiator, `G` for HBA1 5'UTR with ARCA, empty for a UTR that already starts with the initiator - Evidence: R3, S1 pt 9, S3 pt 3.
8. **MUST Test:** template = T7 core + transcript + `C` + `GAAGAGC`, lengths of D1/D2, one T7 core forward and none reverse - Evidence: R6, MRNA-IVT-001.
9. **MUST Test:** BspQI and SapI have one site; run-off end = poly(A) end, extra 0 (oracle: top cut 802 / ovhg -3 for W1) - Evidence: R6, S6 pt 4.
10. **MUST Test:** forbidden-site screen: XhoI in the BNT162b2 3'UTR (position 0) and SpeI in its 5'UTR (position 6) give `SITE_IN_FIXED_ELEMENT` Errors; a designed CDS has no site of the listed enzymes (Optimizer path, W4 EcoRI case recoded) - Evidence: S1 pt 8, D2 W4, R8.
11. **MUST Test:** uORF-free: no ATG in `leader + 5'UTR` for the library 5'UTRs; an inserted upstream AUG is reported - Evidence: R10, MRNA-UTR-001.
12. **MUST Test:** junction k-mer counts equal the formula (D4) and the 21 / 36 / 16 windows of W1 / W2 / W4; the W4 window `FGHIKLMNP` is flagged "in planned epitope" - Evidence: S5, R9, hand computation.
13. **MUST Test:** N = 1: no junctions, no linker, CDS and transcript lengths of W3 - Evidence: D2 W3, R1.
14. **MUST Test:** reports attached and consistent: immunostimulation report equals `MrnaImmunostim.Analyze(transcript)` on the same transcript, cap start analysis compatible for AG / ARCA examples, tail analysis of the BNT162b2 tail; modified-uridine fraction recorded as given (0.0, 1.0) - Evidence: R12, S1 pt 7, S3 pt 4.
15. **MUST Test:** assembled BNT162b2 prefix agrees with GenBank PP544446.1 excerpt except the single IUPAC `K` position (index 1604) - Evidence: S2 pt 1.
16. **MUST Test:** argument contracts: N epitopes with N-2 / N linkers, empty epitope list, non-standard residue, CDS/protein mismatch in the supplied-CDS mode, unknown enzyme, fraction outside [0, 1] each throw `ArgumentException` / `ArgumentOutOfRangeException` - Evidence: MRNA-LINKER-001 / MRNA-IMMUNOSTIM-001 contracts, R1.
17. **SHOULD Test:** GC window report: W1 CDS global GC 0.4667 and 50-nt window range [0.36, 0.60] (oracle); BNT162b2 CDS [0.38, 0.66]; breach of caller bounds is a Warning - Evidence: oracle, A2.
18. **SHOULD Test:** two stop codons option reproduces `TGATGA`; `cds=True`-equivalent strictness only for one stop - Evidence: S1 pt 4, S6 pt 1.
19. **SHOULD Test:** uniform vs per-junction linkers give the same protein when the lists agree; "None" and "" are the same spacer - Evidence: MRNA-LINKER-001.
20. **SHOULD Test:** determinism (two runs equal), optimizer-path CDS translates to the planned protein for W1 and W2 and keeps the planned epitopes - Evidence: R4, R7.
21. **SHOULD Test:** extension point: an `IEpitopeOrderer` returning a permutation changes protein, spans and junction counts consistently and the round trip holds for the new order; an invalid permutation throws - Evidence: R13 (A8).
22. **COULD Test:** non-type IIS linearisation (EcoRI after the tail: extra 5 with a Warning; MRNA-IVT-001 row T5) - Evidence: MRNA-IVT-001.
23. **COULD Test:** joint codon/structure design path for a short protein (length <= 4000 nt) round-trips - Evidence: MRNA-CODON-STRUCT-001.
24. **COULD Test:** metamorphic: reverse-complementing the epitope order is not an invariant; permuting epitopes and linkers together permutes spans identically - Evidence: R1.

---

## References

1. WHO INN Proposed List, document 11889, BNT162b2 / tozinameran mRNA. https://berthub.eu/articles/11889.doc (mirror)
2. GenBank PP544446.1, OR134577.1 (BNT162b2 vaccine plasmids). https://www.ncbi.nlm.nih.gov/nuccore/PP544446.1 ; https://www.ncbi.nlm.nih.gov/nuccore/OR134577.1
3. Nature (2026) Individualized mRNA vaccines evoke durable T cell immunity in adjuvant TNBC. https://doi.org/10.1038/s41586-025-10004-2
4. Sahin U, et al. (2017) Personalized RNA mutanome vaccines mobilize poly-specific therapeutic immunity against cancer. Nature 547:222-226. https://doi.org/10.1038/nature23003 (abstract only)
5. Kranz LM, et al. (2016) Systemic RNA delivery to dendritic cells exploits antiviral defence for cancer immunotherapy. Nature 534:396-401. https://doi.org/10.1038/nature18300 (abstract only)
6. Schubert B, Kohlbacher O (2016) Designing string-of-beads vaccines with optimal spacers. Genome Med 8:9. https://doi.org/10.1186/s13073-016-0263-6
7. Cock PJA, et al. (2009) Biopython. Bioinformatics 25:1422. https://doi.org/10.1093/bioinformatics/btp163 ; https://pypi.org/project/biopython/1.89/
8. UniProt Consortium. https://rest.uniprot.org/uniprotkb/P06725.txt ; P03485 ; P00750
9. Unit Evidence files (internal): MRNA-LINKER-001, MRNA-SIGNAL-001, MRNA-TAIL-CAP-001, MRNA-IVT-001, MRNA-UTR-001, MRNA-IMMUNOSTIM-001, MRNA-MODNUC-001, MRNA-CODON-STRUCT-001 (docs/Evidence/), which cite NEB (RNA Synthesis brochure), Sikorski 2020 NAR 48:1607, TriLink N-7113, Kozak 1987 NAR 15:8125, Calvo 2009 PNAS 106:7507, Chen 2013 Adv Drug Deliv Rev 65:1357, Kreiter 2008 J Immunol 180:309.

---

## Change History

- **2026-12-23**: Initial documentation (U1/U2 of MRNA-ASSEMBLE-001).
