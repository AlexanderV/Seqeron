# Evidence Artifact: MRNA-SIGNAL-001

**Test Unit ID:** MRNA-SIGNAL-001
**Algorithm:** Insertion of a published signal peptide (tPA, Ig kappa, HLA class I "SEC") and the MHC class I trafficking domain (MITD) around an epitope string of an mRNA-vaccine protein construct (gap items 59, 60)
**Date Collected:** 2026-12-23
**Status:** research-grade, alpha, not for clinical or diagnostic use

---

## Online Sources

### Kreiter et al. (2008), J Immunol 180(1):309-318 — "Increased antigen presentation efficiency by coupling antigens to MHC class I trafficking signals"

**URL:** https://doi.org/10.4049/jimmunol.180.1.309 (journal page 403; full text NOT opened). Abstract opened through OpenAlex (`https://api.openalex.org/works/doi:10.4049/jimmunol.180.1.309`).
**Retrieved by:** direct fetch of jimmunol.org / journals.aai.org / doi.org (403), pubmed (JS challenge), Semantic Scholar (abstract elided, closed access) -> OpenAlex abstract inverted index (HTTP 200).
**Accessed:** 2026-12-23
**Authority rank:** 1 (primary paper); only the abstract was read.

**Key Extracted Points (verbatim from the abstract):**

1. "combining an N-terminal leader peptide with an MHC class I trafficking signal (MITD) attached to the C terminus of the Ag strongly improves the presentation of MHC class I and class II epitopes in human and murine dendritic cells (DCs)."
2. Architecture therefore: **leader peptide - antigen - MITD** (MITD at the C terminus).
3. MITD = trafficking signal of an MHC class I molecule (the abstract says "mimicking the dynamic trafficking properties of MHC molecules").
4. Not obtainable from the abstract: the residue-level sequences, junction residues. The sequences below come from the later publication that prints them.

### Nature (2026) — "Individualized mRNA vaccines evoke durable T cell immunity in adjuvant TNBC", DOI 10.1038/s41586-025-10004-2

**URL:** https://www.nature.com/articles/s41586-025-10004-2 (open full text, Methods and Fig. 1 legend)
**Retrieved by:** WebSearch ("MITD ... mRNA ... signal peptide") -> curl of the nature.com article HTML (HTTP 200, 544 kB), text extracted.
**Accessed:** 2026-12-23
**Authority rank:** 1 (primary paper, BioNTech individualized-vaccine trial; cites Kreiter 2008 as the origin of SEC and MITD, "SEC 10 ... MITD domain sequences 10", ref. 10 = Kreiter 2008)

**Key Extracted Points (verbatim):**

1. "A secretion signal and an MHC class I trafficking domain (MITD) tag are fused to the coding sequence to augment human leukocyte antigen (HLA) class I and II presentation of the encoded antigen and recognition by CD8+ and CD4+ T cells."
2. "Open reading frames encoding the neoantigen target concatemers were flanked by a secretory signal peptide (SEC) and an MITD for enhanced HLA presentation."
3. "...two synthetic DNA fragments each coding up to ten neoantigen vaccine targets ... connected by non-immunogenic glycine/serine linkers (30 bp long) were cloned into a starting vector, containing the SEC (SEC, **MRVMAPRTLILLLSGALALTETWAGS**) and the MITD domain sequences (MITD, **IVGIVAGLAVLAVVVIGAVVATVMCRRKSSGGKGGSYSQAASSDSAQGSDVSLTA**) for fusion to mutated sequence concatemers".
4. Vaccine target = 27mer peptide regions (SNV in the centre), concatemerised; the signal sits N-terminal, MITD C-terminal of the concatemer.

### UniProtKB records (REST, `https://rest.uniprot.org/uniprotkb/<acc>.txt`, client `Seqeron-review/1.0`)

**Retrieved by:** curl, HTTP 200. **Accessed:** 2026-12-23. **Authority rank:** 1 (curated database, Swiss-Prot).

| Accession | Entry | Feature extracted (verbatim FT lines) | Used for |
|---|---|---|---|
| P00750 (v283) | TPA_HUMAN, 562 aa | `SIGNAL 1..22`; `PROPEP 23..32`, `PROPEP 33..35`; `CHAIN 36..562` | **tPA signal peptide = residues 1..22 = MDAMKRGLCCVLLLCGAVFVSP** |
| P01661 (v130) | KV3A9_MOUSE (mouse Ig kappa V region), 20-aa signal | `SIGNAL 1..20` | **Ig kappa leader = residues 1..20 = METDTLLLWVLLLWVPGSTG** |
| P10321 | HLAC_HUMAN, 366 aa | `SIGNAL 1..24`; `TOPO_DOM 25..308`; `TRANSMEM 309..333`; `TOPO_DOM 334..366` | origin class of SEC (HLA-C signal) |
| P01889 | HLAB_HUMAN (B*07:02), 362 aa | `SIGNAL 1..24`; `TOPO_DOM 25..309`; `TRANSMEM 310..333`; `TOPO_DOM 334..362` | domain boundaries of the MITD region |
| P04439, P11279, P61769 | HLA-A, LAMP1, beta-2-microglobulin | `SIGNAL 1..24 / 1..28 / 1..20` | extra signal peptides for the predictor cross-check only |
| P06725, P03485 | CMV pp65, influenza A M1 | residues 495..503 NLVPMVATV; 58..66 GILGFVFTL (verified in the oracle script) | test epitopes |

### IPD-IMGT/HLA protein database — `hla_prot.fasta`

**URL:** https://raw.githubusercontent.com/ANHIG/IMGTHLA/Latest/hla_prot.fasta (14.97 MB, 47,176 records on 2026-12-23; SHA-256 d5da882fca6427fb9c27fa4c27045ba8246b117a1d367566b4b35fb79bbbbe3a)
**Retrieved by:** curl, HTTP 200. **Authority rank:** 1 (reference allele database, WHO nomenclature committee).
**Key Extracted Points (computed by `tools/review/oracles/B32/mrna_signal_oracle.py`):**

1. The published **SEC** (26 aa) = 24-residue signal + `GS`. Its first 24 residues `MRVMAPRTLILLLSGALALTETWA` are the exact N terminus of 4,506 HLA-C alleles (locus C only), e.g. C*03:02:01 (HLA00410). UniProt HLA-C P10321 (1..24) differs at 3 of 24 positions (8 A/T, 10 L/I, 16 G/A), i.e. the published SEC is a real HLA-C allele signal, not a P10321 copy. The trailing `GS` is not part of the HLA-C signal (SEC[25..26] = GS follows the 24-residue signal; reading it as a cloning spacer is ASSUMPTION A2).
2. The published **MITD** (55 aa) occurs verbatim in 3,393 HLA-B alleles (locus B only), e.g. B*15:01:01:01 (HLA00162) at residues **308..362** (362 = C-terminal end). UniProt HLA-B P01889 (B*07:02) residues 308..362 differ in 2 of 55 positions (22 A/T, 42 C/S). MITD = 2 extracellular-juxtamembrane residues (308-309) + transmembrane (310..333, 24 aa) + cytoplasmic tail (334..362, 29 aa) of HLA-B (UniProt P01889 TRANSMEM 310..333).
3. No allele carries both (SEC is HLA-C, MITD is HLA-B): the BioNTech element is a chimera of two class I molecules (observed fact; the papers opened do not state it).

### Thermo Fisher pSecTag2/Hygro manual (`psectag2hygro_man.pdf`, `https://assets.thermofisher.com/TFS-Assets/LSG/manuals/psectag2hygro_man.pdf`)

**Retrieved by:** curl (HTTP 200, 234 kB), text extracted with pdftotext. **Accessed:** 2026-12-23. **Authority rank:** 2 (vendor specification of the vector; cites Coloma et al. 1992).
**Key Extracted Points:** "Murine Ig kappa-chain V-J2-C signal peptide: bases 905-967" (63 nt = 21 codons), printed as `ATG GAG ACA GAC ACA CTC CTG CTA TGG GTA CTG CTG CTC TGG GTT CCA GGT TCC ACT GGT GAC`, translation `Met Glu Thr Asp Thr Leu Leu Leu Trp Val Leu Leu Leu Trp Val Pro Gly Ser Thr Gly Asp`, "Signal cleavage site" after Gly(20). The first 20 residues equal UniProt P01661 SIGNAL 1..20; the 21st (Asp) is the first residue of the mature chain in this vector.

### Vormehr et al. (2015), J Immunol Res 2015:595363 — "Mutanome Engineered RNA Immunotherapy: Towards Patient-Centered Tumor Vaccination" (PMC4710911)

**Retrieved by:** curl of `pmc.ncbi.nlm.nih.gov/articles/PMC4710911/` (HTTP 200). **Authority rank:** 2 (review).
**Key Extracted Point (verbatim):** "we flanked the target sequences with a signal peptide and the trafficking domain (transmembrane and cytosolic domain) of MHC class I. The fusion protein is routed into the ER membrane from which it travels via the Golgi apparatus to the cell membrane and back".

### Patent US 11,298,426 B2 (BioNTech; family of PCT/EP2004/011512; inventors Kreiter, Sahin, Tureci)

**Retrieved by:** curl of `patents.google.com/patent/US11298426B2/en` (HTTP 200). **Authority rank:** 5 (patent description; the sequence listing is not included in the page).
Read: "a signal peptide of an HLA molecule ... a transmembrane domain and the cytoplasmic domain of an HLA class I (SEQ ID NO: 3 and 4) ... cloned in such a way that a continuous ORF composed of HLA signal sequence, pp65 and HLA transmembrane and cytoplasmic domain resulted." Confirms the leader-antigen-TM/cytoplasmic order. The sequence listing could not be read, so no sequence is taken from it.

### Cross-check: `ProteinMotifFinder.PredictSignalPeptide` (src/Seqeron/Algorithms/Seqeron.Genomics.Analysis/ProteinMotifFinder.cs, von Heijne 1986 weight matrix, threshold 3.5)

Observed 2026-12-23 with a throw-away console project (not committed), `SignalPeptideScanOptions.VonHeijne1986`, mature part = beta-2-microglobulin residues 21..119 (P61769), consistency check only, not an oracle:

| Input | Cleavage position (first mature residue) | Score | IsLikelySignalPeptide |
|---|---|---|---|
| native P00750 (tPA) | 24 (UniProt: 23, signal 1..22) | 8.29 | true |
| native P01661 (Ig kappa) | 21 (UniProt: 21) | 12.81 | true |
| native P10321 (HLA-C) | 21 (UniProt 25) | 9.72 | true |
| native P01889 (HLA-B) | 25 (UniProt 25) | 9.84 | true |
| native P04439 (HLA-A) | 23 (UniProt 25) | 10.51 | true |
| SEC + B2M mature | 25 (published SEC: 25 = after 24-aa signal, then GS) | 9.10 | true |
| pSecTag2 Ig kappa leader (21 aa) + B2M mature | 21 | 13.50 | true |
| tPA 1..22 + B2M mature | 21 (default scan: 23) | 4.91 (4.40) | true |
| negative control: B2M mature alone | 33 | -5.00 | false |

Second run, on the actual constructs of the oracle (payload `NLVPMVATVGILGFVFTL`): SEC+payload[+MITD] cleave 25, score 9.10, likely true; tPA+payload[+MITD] cleave 21, score 4.91, true; IgKappa+payload[+MITD] cleave 21, score 11.75, true; payload alone cleave 18, score 1.26, likely false (below 3.5).

Conclusion: every published signal peptide is recognised (IsLikelySignalPeptide = true; negative control false). The predicted cleavage site is within 0-2 residues of the annotated one; it is not exact for tPA (the 22-residue UniProt signal ends in the `FVSP` region, the weight matrix prefers other sites). Therefore the unit does **not** rely on the predictor for cleavage positions: signal length comes from the curated database record.

---

## Documented Corner Cases and Failure Modes

### From Kreiter 2008 / Nature 2026
1. The signal peptide is N-terminal and the MITD C-terminal of the antigen; MITD without a signal peptide is not described (the leader is what routes the nascent chain to the ER; Vormehr 2015).
2. Linkers between epitopes are glycine/serine (30 bp = 10 aa) inside the concatemer; they are not part of SEC/MITD (the linker library is MRNA-LINKER-001).
3. The MITD contains the transmembrane helix; an in-frame stop codon is carried by the vector, not by the MITD sequence (the published string contains no `*`).

### From UniProt
1. tPA signal 1..22 is followed by the pro-peptide 23..32, 33..35 (cleaved later); a user who wants the native tPA N-terminus must know the signal alone is 22 aa.
2. Ig kappa leaders are germline-specific: P01661 (mouse IGKV3, 20 aa) is what the pSecTag2 vector uses; human IGKV leaders are 22 aa for IGKV1D-33 (P01593 SIGNAL 1..22). Only the mouse leader is tied to a published vector, so only it is used (the human one is not offered, to avoid a sequence that no vaccine paper uses).

---

## Test Datasets

### Dataset: element table (oracle rows `kind=element`)
Source: oracle script (UniProt P00750, P01661, IMGT/HLA, paper strings). Stored in `tests/Seqeron/Seqeron.Genomics.Tests/TestData/MrnaSignal/mrna_signal_oracle.jsonl.gz`.

| Element | Amino-acid sequence | Length | Source / residues |
|---|---|---|---|
| tPA | MDAMKRGLCCVLLLCGAVFVSP | 22 | UniProt P00750 1..22 |
| IgKappa | METDTLLLWVLLLWVPGSTG | 20 | UniProt P01661 1..20; pSecTag2 leader (+D = 21 aa) |
| SEC | MRVMAPRTLILLLSGALALTETWAGS | 26 | Nature 2026 Methods; IMGT/HLA HLA-C alleles 1..24 + GS |
| MITD | IVGIVAGLAVLAVVVIGAVVATVMCRRKSSGGKGGSYSQAASSDSAQGSDVSLTA | 55 | Nature 2026 Methods; IMGT/HLA B*15:01:01:01 308..362 |

### Dataset: construct rows (`kind=construct`), 6 constructs
Payload = `NLVPMVATV` (CMV pp65 495-503, UniProt P06725) + `GILGFVFTL` (influenza M1 58-66, UniProt P03485), 18 aa. Construct = signal + payload [+ MITD] by concatenation. E.g. SEC+MITD: length 26+18+55 = 99, payload at 27..44, MITD at 45..99; tPA without MITD: length 40, payload 23..40; IgKappa+MITD: 20+18+55 = 93.

### Dataset: pSecTag2 nucleotide translation
`ATGGAGACAGACACACTCCTGCTATGGGTACTGCTGCTCTGGGTTCCAGGTTCCACTGGTGAC` -> `METDTLLLWVLLLWVPGSTGD` (Biopython `Seq.translate`, in the oracle).

---

## Assumptions

| ID | Assumption | Basis |
|----|-----------|-------|
| A1 | Elements are offered at protein level, junction-neutral: signal + payload + MITD with no residue inserted at the junctions. | Nature 2026 describes plain fusion ("fused to the coding sequence"); linkers belong to the concatemer (MRNA-LINKER-001). The papers opened do not print junction residues. |
| A2 | The trailing `GS` of SEC is part of the published SEC string (kept), although it is not an HLA-C residue. | It is in the printed string (Nature 2026); its function (cloning spacer) is inferred. |
| A3 | A signal peptide "cleavage position" returned by the unit is the length of the signal element, not the in-vivo cleavage site. | Documented as such; the predictor disagrees by up to 2 residues (cross-check table). |

Nucleotide-level (codon) back-translation of the elements is out of scope: no published nucleotide sequence of SEC/MITD was reachable (patent sequence listing unreadable), so a nucleotide API would need an invented sequence. It stays with CodonOptimizer on the amino-acid construct.

---

## Recommendations for Test Coverage

1. **MUST** element sequences equal the published strings (tPA 22 aa UniProt P00750 1..22; IgKappa 20 aa UniProt P01661 1..20; SEC 26 aa; MITD 55 aa) — oracle element rows.
2. **MUST** `Insert` = signal + payload + MITD for each of the 3 signals, with exact offsets (oracle construct rows).
3. **MUST** MITD omitted when requested; payload-only fusion with signal only (oracle rows `mitd=false`).
4. **MUST** the MITD is C-terminal and the signal N-terminal (Kreiter 2008 abstract; Vormehr 2015).
5. **MUST** the construct reports signal length, payload span (1-based inclusive), MITD span.
6. **MUST** input validation: null / empty / non-amino-acid / `*` payload rejected; lower case accepted and upper-cased.
7. **SHOULD** pSecTag2 nucleotide leader translates to IgKappa + D (oracle row).
8. **SHOULD** every signal element is recognised by `ProteinMotifFinder.PredictSignalPeptide(VonHeijne1986)` on the construct (IsLikelySignalPeptide true), and the MITD-only payload (no signal) is not.
9. **SHOULD** research-grade disclaimer present in the XML doc of the type.
10. **COULD** the MITD hydrophobic core: UniProt P01889 TRANSMEM 310..333 lies inside MITD residues 3..26 (MITD starts at B residue 308).

---

## References

1. Kreiter S, Selmi A, Diken M, et al. (2008) Increased antigen presentation efficiency by coupling antigens to MHC class I trafficking signals. J Immunol 180(1):309-318. https://doi.org/10.4049/jimmunol.180.1.309
2. Nature (2026) Individualized mRNA vaccines evoke durable T cell immunity in adjuvant TNBC. https://doi.org/10.1038/s41586-025-10004-2
3. Sahin U, et al. (2017) Personalized RNA mutanome vaccines mobilize poly-specific therapeutic immunity against cancer. Nature 547:222-226. https://doi.org/10.1038/nature23003 — page opened (reference list only; construct Methods not in the retrievable text); cites Kreiter 2008 for the trafficking signals.
4. Kranz LM, et al. (2016) Systemic RNA delivery to dendritic cells exploits antiviral defence for cancer immunotherapy. Nature 534:396-401. https://doi.org/10.1038/nature18300 — page opened (reference list only), same status.
5. Vormehr M, et al. (2015) Mutanome engineered RNA immunotherapy: towards patient-centered tumor vaccination. J Immunol Res 2015:595363. https://doi.org/10.1155/2015/595363
6. UniProt Consortium. UniProtKB P00750, P01661, P10321, P01889, P04439, P11279, P61769, P06725, P03485. https://rest.uniprot.org
7. Barker DJ, et al. IPD-IMGT/HLA Database, Nucleic Acids Res. https://github.com/ANHIG/IMGTHLA
8. Thermo Fisher Scientific. pSecTag2/Hygro A, B, C manual (cites Coloma et al. 1992, J Immunol Methods 152:89-104).

**Unreachable / not used:** Kreiter 2008 full text (jimmunol.org, journals.aai.org, doi.org: HTTP 403; PubMed JS challenge; PMC search page gave no article); Sahin 2017 and Kranz 2016 Methods (paywalled); patent sequence listings (not in the Google Patents page). Not cited for any sequence.

---

## Change History

- **2026-12-23**: Initial documentation (MRNA-SIGNAL-001, batch B32).
