# Evidence Artifact: HLA-DB-001

**Test Unit ID:** HLA-DB-001
**Algorithm:** IPD-IMGT/HLA allele database reader (hla.dat EMBL, Allelelist, hla_nom, G/P group lists, FASTA, release header), WHO nomenclature resolution reduction, group collapse, MHC pseudosequence derivation hook
**Date Collected:** 2026-12-23

Research-grade, alpha, not for clinical or diagnostic use.

All IMGT/HLA facts below were read from release **IPD-IMGT/HLA 3.66.0 (2026-10-14)** files that were downloaded in this session into a scratch directory (nothing is committed) and md5-verified against `md5checksum.txt`.

---

## Online Sources

### IPD-IMGT/HLA distribution (EBI FTP, mirror of github.com/ANHIG/IMGTHLA branch `Latest`)

**URL:** https://ftp.ebi.ac.uk/pub/databases/ipd/imgt/hla/ and https://raw.githubusercontent.com/ANHIG/IMGTHLA/Latest/
**Retrieved by:** `curl -A Seqeron-review/1.0` (via the agent proxy), directory index + 12 files listed below. **Accessed:** 2026-12-23
**Authority rank:** 1 (the database itself; format definitions come from its own README/Manual/wmda README = rank 2)

Files actually opened and md5-checked (all md5 equal to `md5checksum.txt`): `release_version.txt`, `md5checksum.txt`, `README.md` (17 065 B), `LICENCE.md` (FTP; the GitHub path `LICENSE.md` returned 404), `Manual.md` (md5 b0c4c564...), `Allelelist.txt` (md5 a12bfb4e..., 970 839 B), `Allelelist_history.txt` (29 MB, read head and structure), `hla_prot.fasta` (14 965 890 B, md5 d7604057...), `hla_nuc.fasta` (43 164 140 B, md5 d439f282...), `hla_gen.fasta.zip` (8 445 558 B, md5 4ca3fe69...; unzipped 142 550 729 B), `hla.dat.zip` (45 493 793 B, md5 d854cf6b...; unzipped 353 066 321 B), `wmda/README.md`, `wmda/hla_nom.txt`, `wmda/hla_nom_g.txt`, `wmda/hla_nom_p.txt`. `change_log.txt` fetched (113 B). `hla_nom.txt` is NOT in the top directory (GitHub 404): it lives in `wmda/`.

**Key Extracted Points (verbatim where quoted):**

1. **Release identification.** `release_version.txt` is a hash-comment file:
   ```
   # file: release_version.txt
   # date: 2026-10-14
   # version: IPD-IMGT/HLA 3.66.0
   # origin: https://github.com/ANHIG/IMGTHLA/release_version.txt
   # repository: https://raw.githubusercontent.com/ANHIG/IMGTHLA/Latest/release_version.txt
   # author: IPD Team (ipdsubs@anthonynolan.org)
   ```
   (no trailing newline after the last line in the file as served). README "Versioning": "IPD-IMGT/HLA 3.44.0 2021-04-20 b9d9ef7 ... Database Name; Major release number (nomenclature version, quarterly release, sequence version); Date; Latest commit". "The major release number contains three key fields, the first is the nomenclature version, which is currently 3. The second is the quarterly release number, which is incremented by 1 every January, April, July and October ... The final third number represents the sequence version. A '0' is used for the primary quarterly release". hla.dat embeds the release in a CC line: `CC   IPD-IMGT/HLA Release Version 3.66.0`.
2. **Header convention of the list files.** README: "as of version 3.32.0 all list files have been converted to csv format, and contain a header. The header is designated by hash tags at the start of the line" - exactly six `#` lines (`# file:`, `# date:`, `# version:`, `# origin:`, `# repository:`, `# author:`) for `Allelelist.txt`, `Allelelist_history.txt`, `wmda/hla_nom.txt`, `hla_nom_g.txt`, `hla_nom_p.txt` (wmda/README: "All five files have a short header with six lines of information"; files under development additionally get a `Disclaimer` line).
3. **Line endings / encoding.** `file` reports ASCII text for every file; `grep -c $'\r'` = 0 for Allelelist.txt, hla_prot.fasta, hla.dat: LF only. `hla_nom_g.txt` has lines up to 5855 characters.
4. **Allelelist.txt** (csv, header `AlleleID,Allele`; data after the 6 `#` lines):
   ```
   AlleleID,Allele
   HLA00001,A*01:01:01:01
   HLA02169,A*01:01:01:02N
   HLA14798,A*01:01:01:03
   ```
   47 424 data rows; names carry NO `HLA-` prefix. Parsed by a regex (`^[A-Za-z0-9]+\*\d+(:\d+){0,3}[NLSCAQ]?$`) all 47 424 names parse. Field counts: 1 field 312 (MICA/MICB/HFE), 2 fields 26 354, 3 fields 11 297, 4 fields 9 461. Suffix counts in 3.66.0: none 44 883, N 2072, Q 460, L 7, S 2 (no C, no A present in this release). Non-HLA genes present: MICA, MICB, TAP1, TAP2, HFE (`MICA*001:01:01`, three-digit first field).
5. **Allelelist_history.txt** (csv, 6 `#` lines then header):
   `HLA_ID,3660,3650,3640,...` - one column per release (three-digit-plus-zero release numbers, newest first), 112 columns per row, 47 504 data rows; a name that did not exist in a release is the literal `NA` (`HLA00965,NA,NA,NA,...`); a renamed allele shows the different name per release (row `HLA01664,A*02:1040:01,...`).
6. **wmda/hla_nom.txt** (wmda README): "six fields ... separated by a semi-colon (;)": locus; antigen or allele name; date assigned (YYYYMMDD); date deleted if abandoned; identical-to / renamed-to; reason for deletion. Real lines:
   ```
   A;1;19680101;;;
   A*;01:01:01:01;19890801;;;
   A*;01:01:01:02N;20050429;;;
   A*;0105N;19990216;20010717;01:04:01:01N;Sequence identical
   A*;02:01:08;20020930;20220131;02:1040:01;Sequence renamed
   Cw;11;19871121;19911114;1;Sequence error
   ```
   Locus field is the gene plus `*` for allele rows (`A*`, `DRB1*`, `HFE*`) and a bare serological locus (`A`, `Cw`, `DR`) for antigen rows; 48 027 data lines, all with exactly 6 `;`-separated fields; 200 have a deletion date (4th field), 47 827 do not. Deleted names use legacy 6-digit form (`020116`) or valid-form names; allele names inside have NO gene prefix other than the locus column. Locus values seen: A, A*, B, B*, Bw, C*, Cw, Cw*, DMA*, DMB*, DOA*, DOB*, DPA, DPA1*, DPA2*, DPB, DPB1*, DPB2*, DPw, DQ, DQA, DQA1*, DQA2*, DQB1*, DR, DRA*, DRB1*..DRB9*, Dw, E*, F*, G*, H*, HFE*, J*, K*, L*, MICA*, MICB*, N*, P*, R*, S*, T*, TAP1*, TAP2*, U*, V*, W*, Y*.
7. **wmda/hla_nom_g.txt and hla_nom_p.txt** (3 `;`-separated fields: `GENE*;slash-separated members;group code`). Real lines:
   ```
   A*;01:01:01:01/01:01:01:02N/01:01:01:03/ ... /01:533;01:01:01G
   A*;01:01:02;
   A*;01:02:01:01/01:02:01:02/01:02:01:03/01:02:02/01:412/01:520;01:02P     (P file)
   A*;01:23:01/01:23:02;01:23P
   ```
   Members are listed without gene prefix, in the name form (2, 3 or 4 fields) in which they are named, a member may carry a suffix letter (`01:01:01:02N`, `01:01:38L`, `01:248Q`); the code is the group name without the gene (`01:01:01G`, `01:01P`); the code field is EMPTY (`A*;01:01:02;`) for alleles that belong to no multi-allele group. hla_nom_g.txt: 27 830 data lines, 793 with a code (all three-field `...G`), 27 043 without. hla_nom_p.txt: 1580 coded lines (all two-field `...P`). Null (`N`) alleles ARE members of G groups (162 G lines contain an N member, e.g. `01:01:01:02N`, `01:04:01:01N` in `A*01:01:01G`) and are NEVER members of P groups (0 P lines contain an N member). Sources of the definitions: wmda README, "hla_nom_g.txt": "From 01 April 2010, all groups of HLA alleles that have identical nucleotide sequences across the exons encoding the peptide binding domains (exon 2 and 3 for HLA class I and exon 2 only for HLA class II alleles) are designated by an upper case 'G' which follows the three-field allele designation of the lowest numbered allele in the group." "hla_nom_p.txt": "all HLA Sequences having the same antigen binding domains ... performed on the polypeptide sequence ... identical protein sequences as encoded by exons 2 and 3 (class I) / exon 2 (class II)". Group retention rule (README, verbatim): "Following the modification or deletion of an allele sequence an allele may be removed from a G or P group. This may result in the group only containing a single allele. In these cases the group is retained and can refer to single allele ... If the allele that the group was initially named after is removed from the group, the group will retain the original name, and not be renamed to match the revised listing." => the group code must be read from the file, never recomputed from the first member (see py-ard divergence below).
8. **FASTA files.** Header: `>HLA:<AlleleID> <allele name> <length> bp`, sequence wrapped at 60 columns, LF.
   ```
   >HLA:HLA00001 A*01:01:01:01 365 bp          (hla_prot.fasta: 365 amino acids, labelled "bp")
   >HLA:HLA00001 A*01:01:01:01 1098 bp         (hla_nuc.fasta: CDS)
   >HLA:HLA00001 A*01:01:01:01 3503 bp         (hla_gen.fasta: genomic)
   ```
   Record counts 3.66.0: hla_prot 47 176, hla_nuc 47 419, hla_gen 28 555 (README: "for alleles that do not possess genomic sequences there will be no entry"). hla_prot's length unit label is `bp` although the sequence is protein (real quirk - a reader must not use it as a nucleotide count). Protein of the null allele `A*01:01:01:02N` is truncated: `>HLA:HLA02169 A*01:01:01:02N 200 bp`. Protein alphabet contains the full precursor including signal peptide (A*01:01:01:01 begins `MAVMAPRTLLLLLSGALALTQTWAGSHSMRYFF...`). Entries of the same 3.66.0 allelelist without a protein (nulls/pseudo/non-coding): 47 424 - 47 176 = 248 names have no hla_prot record.
9. **hla.dat (EMBL flat file; Manual.md "based on guidelines provided by the EMBL Nucleotide User Manual").** Line codes (Manual): ID, SV, AC, DT, DE, KW, OS, OC, RN, RC, RP, RX, RA, RT, RL, DR, FH, FT, CC, XX, SQ, blank-led sequence lines, `//`. Real first lines of the first entry (3.66.0):
   ```
   ID   HLA00001; SV 4; standard; DNA; HUM; 3503 BP.
   AC   HLA00001;
   SV   HLA00001.4
   DT   01-AUG-1989 (Rel. 1.00.0, Created, Version 1)
   DT   17-APR-2013 (Rel. 3.12.0, Last Updated, Version 4)
   DE   HLA-A*01:01:01:01, Human MHC Class I sequence
   KW   Human MHC; HLA; Class I; HLA-A; Allele; HLA-A*01:01:01:01;
   CC   IPD-IMGT/HLA Release Version 3.66.0
   FH   Key             Location/Qualifiers
   FT   CDS             join(301..373,504..773,1015..1290,1870..2145,2248..2364,
   FT                   2807..2839,2982..3029,3199..3203)
   FT                   /codon_start=1
   FT                   /gene="HLA-A"
   FT                   /allele="HLA-A*01:01:01:01"
   FT                   /product="MHC Class I HLA-A*01:01:01:01 sequence"
   FT                   /translation="MAVMAPRTLLLLLSGALALTQTWAGSHSMRYFFTSVSRPGRGEPR
   FT                   FIAVGYVDDTQFVRFDSDAASQKM...
   FT   exon            301..373
   FT                   /number="1"
   SQ   Sequence 3503 BP; 666 A; 1012 C; 1070 G; 755 T; 0 other;
        caggagcaga ggggtcaggg cgaagtccca gggccccagg cgtggctctc agggtctcag        60
   //
   ```
   Fixed columns (Manual, verbatim): "The line type code FT appears in columns 1-2 and columns 3-5 are blank. The feature key begins in column 6 and may be no more than 15 characters in length. The location begins in column 26. Feature qualifiers begin on subsequent FT lines at column 26." (Verified: in the file the key is at 0-based offset 5 and location/qualifier text at offset 21 after a 5-char `FT   ` prefix, i.e. the `/qualifier` text starts at 1-based column 22 in `FT                   /...`; the Manual's "column 26" statement does NOT match the real file where the location starts at column 22 - rely on the file.) Sequence lines: 5 blanks, 6 blocks of 10 lowercase bases separated by one space, the running count right-aligned in columns 73-80 (Manual: "aaacaaacca ... ttagctcatt        60"). SQ header: `SQ   Sequence <n> BP; <a> A; <c> C; <g> G; <t> T; <o> other;`. Sequence is lower case (the FASTA files are upper case).
   Whole-file facts (3.66.0, own scan): 47 622 entries (`ID`) = 47 622 `//`; of these 47 424 have a CDS and match Allelelist.txt by AlleleID exactly; **198 are deleted-allele stubs** (`ID   HLA00965; SV 1; standard; DNA; HUM; 0 BP.`, DE = free text such as `Sequence shown to be identical to A*01:04:01:01N (July 2001)` or just `2011)`, no FT/CDS) - a reader must skip or flag them. FT keys: source, CDS, UTR, exon, intron. Qualifiers: number, cell_line (repeated), organism, mol_type, db_xref, ethnic, codon_start, gene, allele, product, translation (47 176 = number of prot FASTA records), `partial` (17 409), `pseudo` (1224). DE forms: `HLA-X, Human MHC Class I sequence [(partial)]`, `HLA-X, Human MHC Class II sequence [(partial)]`, `X, Human MHC Class I chain-related gene [(partial)]` (MICA/MICB, no `HLA-` prefix), `X, Human ABC (ATP Binding Cassette) Transporter gene` (TAP), `Name never assigned` (9). Partial CDS is encoded in the location with `<`/`>` (17 110 CDS, e.g. `join(<1..270,271..546)` for `HLA02540; SV 1; ... 546 BP.`). Multi-line `/translation=` and `join(` locations continue on the following FT lines; qualifier values use double quotes. `SV` is on its own line and in the ID line (`SV 4`).
   Manual quirks: its sample entry shows `CC ... Release Version 3.56.0` and a shortened `DR`/`cell_line` list; its sample ID line is `ID   HLA00001; SV 1;` in one place and `SV 4` in the sample - the real file is authoritative.
10. **Redistribution / licence (LICENCE.md, verbatim).** "We have chosen to apply the Creative Commons Attribution-NoDerivs License to all copyrightable parts of our databases, which includes the sequence alignments. This means that you are free to copy, distribute, display and make commercial use of the databases in all legislations, provided you give us credit by citing the following; Barker DJ ... The IPD-IMGT/HLA Database: recent developments in sequence submission, Nucleic Acids Research (2026), 54(D1): D1152-D1158; Robinson J, Barker D, Marsh SGE, 25 years of the IPD-IMGT/HLA Database. HLA (2024), 103(6): e15549; Robinson J, Malik A, Parham P, Bodmer JG, Marsh SGE: IMGT/HLA - a sequence database for the human major histocompatibility complex, Tissue Antigens (2000), 55:280-287. We are strongly opposed to the mirroring of the data contained on our sites ... and would ask that rather than mirror the information, appropriate links are provided where applicable. If you intend to distribute a modified version of our data, you must ask us for permission first". Disclaimer: "Any medical or genetic information is provided for research, educational and informational purposes only." The `hla.dat` CC lines repeat: "Copyrighted by the IPD-IMGT/HLA Database, Distributed under the Creative Commons Attribution-NoDerivs License".
    **Verdict for the repository:** (a) do NOT commit hla.dat/FASTA/Allelelist/group files or slices thereof (mirroring objected to; excerpts that are cut or re-wrapped are "modified" copies needing permission); (b) tests use HAND-WRITTEN minimal files in the same format with synthetic IDs/sequences (e.g. `HLA99001`, invented 30-base sequences) - not copies; (c) short verbatim quotations of single allele names/group codes as expected values in assertions, with the citation above, are citation of facts, not mirroring - the lead decides how many; (d) the oracle jsonl.gz candidate derived from the release is a derived dataset of names and group codes: committing it is the lead's licence call (see Datasets).
11. **README `Testing branch`:** files of the `testing` branch "should not be used for clinical or diagnostic work"; format changes are announced at least 4 weeks before entering `Latest` - the reader must tolerate additional `#` header lines and unknown FT keys/qualifiers.

### hla.alleles.org "Naming Alleles" (WHO Nomenclature Committee)

**URL:** https://hla.alleles.org/pages/nomenclature/naming_alleles/  **Accessed:** 2026-12-23 (WebFetch; extracts, not full text)  **Authority rank:** 2

**Key Extracted Points:**
1. "Each HLA allele name has a unique number corresponding to up to four sets of digits separated by colons."
2. "The digits before the first colon describe the type"; "The next set of digits are used to list the subtypes".
3. "All alleles receive at least a four digit name, which corresponds to the first two sets of digits"; "The length of the allele designation is dependent on the sequence of the allele and that of its nearest relative."
4. Suffixes: N = "shown not to be expressed"; L = "significantly reduced or 'Low' cell surface expression"; S = "'Secreted' molecule only"; Q = expression "remains 'Questionable'"; C and A are listed (by the page) but not defined in the retrieved extract. The definitions of C (Cytoplasm) and A (Aberrant) therefore rest on the ONCO-HLA-001 Evidence (B25 reading of the same page, "Assigning Suffixes"), not re-verified here.

### hla.alleles.org "G groups" (redirect target https://hla.alleles.org/pages/p&g_groups/g_groups/)

**Accessed:** 2026-12-23 (WebFetch)  **Authority rank:** 2
1. "HLA alleles that have identical nucleotide sequences across the exons encoding the peptide binding domains (exon 2 and 3 for HLA class I and exon 2 only for HLA class II alleles), will be designated by an upper case 'G' which follows the first 3 fields of the allele designation of the lowest numbered allele in the group. The group designation will contain a minimum of six digits."
2. The P group page was not opened separately (redirect page only); the P definition is taken from the wmda README (point 7 above) and the file (1580 two-field `P` codes).

### Nielsen et al. (2007), PLoS ONE 2(8):e796 - NetMHCpan

**URL:** https://pmc.ncbi.nlm.nih.gov/articles/PMC1949492 (doi:10.1371/journal.pone.0000796)  **Accessed:** 2026-12-23 (WebFetch, extract)  **Authority rank:** 1
1. "The contact residues are defined as being within 4.0 Å of the peptide in any of a representative set of HLA-A and -B structures with nonamer peptides. ... Only polymorphic residues from A, B, and C alleles were included giving rise to a pseudo-sequence consisting of 34 amino acid residues."
2. The residue numbers are given only in Figure 4 ("HLA residue numbering according the IMGT nomenclature") which the extraction could not render: the position list therefore comes from the mhcflurry source (next source), not from this paper.

### MHCflurry source (openvax/mhcflurry, Apache-2.0) - reference implementation of the pseudosequence

**URLs (raw.githubusercontent.com/openvax/mhcflurry/master/):** `mhcflurry/mhcseqs_pseudosequences.py`, `mhcflurry/pseudosequences.py`, `downloads-generation/allele_sequences/GENERATE.sh`, `.../make_allele_sequences.py`, `.../filter_sequences.py`, `LICENSE`. **Accessed:** 2026-12-23 (curl). **Authority rank:** 3

1. **Fixed positions in the current (39-aa) definition**, verbatim from the module docstring: "the exact 39 mature Class I positions (1-based on the canonical HLA-A*02:01 α1/α2 reference domains): 22 α1 positions: 7, 9, 16, 19, 21, 24, 45, 47, 59, 62, 63, 66, 67, 69, 70, 73, 74, 76, 77, 80, 81, 84; 17 α2 positions: 91, 95, 97, 99, 114, 116, 118, 143, 147, 150, 152, 156, 158, 159, 163, 167, 171. The 34-aa NetMHCpan pseudosequence is the exact subset obtained by omitting the 5 MHCflurry disambiguation positions (16, 19, 21, 47, 91)." Reference grooves: `HLA_A0201_GROOVE1` = `GSHSMRYFFTSVSRPGRGEPRFIAVGYVDDTQFVRFDSDAASQRMEPRAPWIEQEGPEYWDGETRKVKAHSQTHRVDLGTLRGYYNQSEA` (90 aa, mature 1..90), GROOVE2 (93 aa, mature 91..183).
2. **The bundled 37-aa table is NOT that 39 set.** `pseudosequences.py`: "pseudosequences.mhcflurry.37aa.csv: MHCflurry-generated 37 amino acid pseudosequences used by older public pan-allele model bundles". `GENERATE.sh` (legacy backend): align all class I protein FASTAs (IMGT `A_prot.fasta`...`G_prot.fasta`, UniProt mouse, IPD-MHC) with `clustalo`, then `make_allele_sequences.py`: for each of the 34 NetMHCpan pseudosequence columns select the alignment column with the highest identity to the NetMHCpan target (`position_identities.idxmax`; asserts concordance > 0.99), then greedily add disambiguating columns (training alleles with identical 34-mers), gaps written `X`; sequence = residues of the sorted union of the columns. So mhcflurry positions are MULTIPLE-ALIGNMENT COLUMNS, equal to residue numbers only in the numbering of the reference allele; indels shift them in other alleles and gaps become `X`.
3. **Licence:** Apache-2.0 (LICENSE read); source of the bundled table already recorded in `Resources/MHCFLURRY_NOTICE.txt`.

### py-ard (reference implementation of reductions)

**URL:** https://pypi.org/project/py-ard/ , installed `py-ard 2.4.6` (+ `biopython 1.89`) from PyPI into a scratch venv. **Accessed:** 2026-12-23. **Authority rank:** 3 (reference implementation, LGPL; published by the NMDP/be-the-match bioinformatics group - no paper opened here)
1. `pyard.init('Latest', data_dir=..., load_mac=False)` downloads `Latest/Allelelist.txt`, `Latest/wmda/hla_nom_g.txt`, `hla_nom_p.txt`, `rel_dna_ser.txt` from `raw.githubusercontent.com` (the GitHub API call used for a numbered version is blocked in this sandbox: HTTP 403, so `'Latest'` is used; log line `Version: 3660`).
2. `ard.redux('A*02:01:01:01', level)`: `G` -> `A*02:01:01G`, `P` -> `A*02:01P`, `lg` -> `A*02:01g`, `lgx` -> `A*02:01`, `U2` -> `A*02:01`, `W` -> unchanged, `exon` -> `A*02:01:01`. Output carries the `HLA-` prefix in the 400-allele sample (`HLA-A*02:01:01G`); an allele that belongs to no group is returned unchanged (`G`/`P` of `A*01:01:06` = itself). py-ard `P` of null `A*01:01:01:02N` is the allele itself (no P group), `G` is `A*01:01:01G`.
3. **Divergence found (data corner case):** py-ard ignores the group code of the file and rebuilds the name from the first member (loader source: "Ignore the G group (g) from the file. We need to manually get the G group name from the allele list"). For groups whose lowest-numbered member was later removed the file code differs: `C*02:254N` file -> `C*02:10:01G`, py-ard -> `C*02:02:37G`; `DPA1*02:07:01:01` file -> `DPA1*02:07:01G` (wmda README: "The G group DPA1*02:07:01G was added ... "), py-ard -> `DPA1*02:02:21G`. The file/README wins (rule "group will retain the original name"). In the 400-allele sample: G agreement 154 grouped, 2 divergences, 250 ungrouped; P agreement 222 grouped, 184 ungrouped.

### EMBL / ENA flat-file format

**URL:** https://ftp.ebi.ac.uk/pub/databases/ipd/imgt/hla/Manual.md (the IPD-IMGT/HLA statement of the format, rank 2). The EMBL-EBI user manual / ENA documentation pages were **not opened** (not attempted beyond the Manual's own statement that it is "based on guidelines provided by the EMBL Nucleotide User Manual"): the rules above are therefore the IMGT Manual's plus the observed file; no EMBL-manual rule is cited.

### Unreachable / not opened (not cited)

- `en.wikipedia.org`, NCBI web, Europe PMC, rosalind.info: blocked by policy.
- GitHub REST API (`api.github.com`, used by py-ard for numbered versions and for the mhcflurry tree listing): HTTP 403.
- `LICENSE.md` on raw.githubusercontent.com (404, the file is `LICENCE.md` on EBI FTP); `ANHIG/IMGTHLA` repository README read via the EBI copy (identical name `README.md`, md5 listed in `md5checksum.txt`), not via github.com pages.
- Marsh et al. 2010 / Barker et al. 2023 / Robinson 2020 full texts: not opened in this unit (Marsh 2010 rules already extracted by B25 in `ONCO-HLA-001-Evidence.md`, which recorded "Marsh 2010 (PMC2848993): WebSearch snippet only"). Only the database's own pages are used as sources of nomenclature rules here.
- Nielsen 2007 Figure 4 (residue numbers): not rendered.
- `https://hml.nmdp.org/mac/files/numer.v3.zip` (MAC codes for py-ard): not attempted (`load_mac=False`).

---

## Pseudosequence finding: how the bundled 37-residue table derives from IMGT protein sequences

Computed in this session (scripts in scratch `/tmp/b29/scripts/derive*.py`, final form in `tools/review/oracles/B29/hla_db_oracle.py`). Method: align each IMGT `hla_prot.fasta` protein (first full name of the 2-field allele, e.g. `A*01:01:01:01` for `HLA-A*01:01`) to `A*02:01:01:01` (BLOSUM62, gap open -10, extend -1, free end gaps), mature numbering = residue 1 is the `G` of `GSHSMRYFF` (A*02:01:01:01 signal peptide = **24** residues; precursor index = mature + 24), then find for each of the 37 string positions the mature position(s) whose residue equals the table character in every allele.

**Result - the 37 positions (mature A*02:01 numbering), in string order:**
`7, 9, 24, 45, 59, 62, 63, 66, 67, 69, 70, 73, 74, 76, 77, 80, 81, 84, 91, 95, 97, 99, 102, 114, 116, 118, 143, 147, 150, 152, 156, 158, 159, 163, 167, 171, 199`
(precursor 1-based in `hla_prot.fasta` A*02:01:01:01: 31, 33, 48, 69, 83, 86, 87, 90, 91, 93, 94, 97, 98, 100, 101, 104, 105, 108, 115, 119, 121, 123, 126, 138, 140, 142, 167, 171, 174, 176, 180, 182, 183, 187, 191, 195, 223.)

Evidence for each number: in a first run over 286 random A/B/C alleles, 35 of the 37 string positions were uniquely identified (count 286/286, every other column <= 283; e.g. string pos 1 -> 7, pos 2 -> 9, pos 3 -> 24, ..., pos 36 -> 171). The two ambiguous string positions (23 and 37 matched many conserved columns) were resolved over 1229 / 1141 A,B,C,E,F,G alleles (excluding gaps `X`): string position 23 equals mature position **102** in 1229/1229 alleles and is the only column in 100..113 with >= 99.5 % agreement; string position 37 equals mature position **199** in 1141/1141 and is the only column in 172..364 with >= 99.5 % agreement.
**Verification of the full 37-position extraction** against the whole bundled table: 11 594 HLA-A/B/C/E/F/G alleles whose 2-field name exists in 3.66.0 `hla_prot.fasta`: **11 141 exact (96.1 %)**, **448 differ only where the table has `X`** (alleles whose IMGT sequence was partial in 2020 and has since been completed), **5 differ** at partial-sequence edges (e.g. table `HLA-C*03:23` `...YGIRYDDYYTWAELAYLWYA` vs IMGT 3.66.0 sequence ending at residue 19; `HLA-A*24:26` last residue `A` in table, absent in the 3.66.0 sequence). Spot checks (table == derived): `HLA-A*01:01` `YFAMYQENMAHTDANTLYGIIYDRDYTWVARVYRGYA`, `HLA-A*02:01` `YFAMYGEKVAHTHVDTLYGVRYDHYYTWAVLAYTWYA`, `HLA-B*07:02` `YYSEYRNIYAQTDESNLYGLSYDDYYTWAERAYEWYA`, `HLA-C*07:02` `YDSGYREKYRQADVSNLYGLRSDDSYTLAALAYTWYA`, `HLA-E*01:01` `YHSMYRESADTIFVNTLYGLWHEEFYSSAEQAYTWYA`.
Relation to the 34-aa NetMHCpan set: the 37 positions = the 34 positions of the mhcflurry docstring (7, 9, 24, 45, 59, 62, 63, 66, 67, 69, 70, 73, 74, 76, 77, 80, 81, 84, 95, 97, 99, 114, 116, 118, 143, 147, 150, 152, 156, 158, 159, 163, 167, 171) + **3 disambiguation positions 91, 102, 199** (the current 39-aa table instead adds 16, 19, 21, 47, 91). Caveats: (i) mhcflurry positions are alignment columns of a clustalo MSA with mouse/other sequences; this derivation uses pairwise mapping to A*02:01, identical for alleles without indels relative to A*02:01 in the groove; (ii) alleles whose IMGT protein is partial yield `X` for uncovered positions (the table also uses `X`); (iii) non-classical or non-human alleles are not tested (E, F, G were tested and match).
**Hook consequence:** the C# pseudosequence hook takes (protein sequence, reference A*02:01 sequence, position list) and must align, not index blindly; signal-peptide length is not fixed across genes (A*02:01: 24).

---

## Documented Corner Cases and Failure Modes

### From IMGT/HLA files (observed, 3.66.0)
1. **Gene prefix:** list files carry no `HLA-` prefix (`A*01:01:01:01`), hla.dat DE/`/allele` carry it (`HLA-A*01:01:01:01`) except MICA/MICB/TAP1/TAP2/HFE (`MICA*001:01:01`).
2. **Deleted-allele stubs** in hla.dat (198 entries `0 BP`, no CDS, DE free text, sometimes `2011)` fragment) are absent from Allelelist.txt.
3. **Ungrouped alleles:** empty third field in group files; G and P groups are lookups by member, with 2/3/4-field member forms mixed in one list (`01:324:01/01:324:02`, `01:476:01Q`).
4. **Null alleles:** members of G groups, never members of P groups; their protein record is truncated (`A*01:01:01:02N` 200 aa).
5. **Group name retained after the first member leaves** (README) - recomputing from the first member is wrong (py-ard divergence above).
6. **Suffix letters on reduced names:** reduction of `A*01:01:01:02N` to 2 fields is `A*01:01`; the suffix belongs to the allele, not to the field (an expression suffix after a truncated name is not retained in py-ard `lgx` = `A*01:01`). `A*24:02:01:02L` -> `A*24:02` likewise. Whether the suffix must be kept is a policy decision (see ASSUMPTION A2).
7. **Three-digit first field and one-field names:** MICA, MICB, HFE (312 one-field names, e.g. `HFE*002`, `MICA*008`); two-field reduction of a one-field name is the name itself.
8. **Long fields:** fields beyond two digits occur in non-first fields (`A*01:1040`, `A*02:1040:01`, `C*02:254N`).
9. **`NA` cells** in Allelelist_history for absent releases; renamed alleles keep their AlleleID.
10. **FASTA header unit:** protein length is labelled `bp`.
11. **Partial CDS** locations with `<`/`>`; 1224 `/pseudo` qualifiers; `/translation` missing for 248 alleles.
12. **Release header lines are optional in older files** (list files before 3.32.0 had no header, README); `release_version.txt` has no final newline.
13. **Line length:** hla_nom_g/p lines reach 5855 characters.

### From the licence
14. IMGT/HLA data are CC BY-ND: no modified excerpts may be committed or redistributed; the reader takes caller-supplied files only.

---

## Test Datasets

### Dataset: IMGT/HLA 3.66.0 release (not committed)
**Source:** ftp.ebi.ac.uk/pub/databases/ipd/imgt/hla/, retrieved 2026-12-23, md5-verified; licence CC BY-ND, see point 10.

| Parameter | Value |
|-----------|-------|
| release | IPD-IMGT/HLA 3.66.0, date 2026-10-14 |
| Allelelist.txt names | 47 424 (md5 a12bfb4eba8525ce89884c5bb944c178) |
| hla.dat entries | 47 622 (47 424 live + 198 stubs); 353 066 321 B; zip md5 d854cf6b3b63a12e3de178aa411c7d35 |
| hla_prot / hla_nuc / hla_gen records | 47 176 / 47 419 / 28 555 |
| hla_nom_g / hla_nom_p coded groups | 793 / 1580 |
| hla_nom.txt data lines | 48 027 (200 deleted) |
| Allelelist_history | 47 504 rows x 112 columns |

### Dataset: oracle jsonl.gz candidate (scratch only)
**Source:** `tools/review/oracles/B29/hla_db_oracle.py` run on the above plus py-ard 2.4.6; output `/tmp/b29/out/hla_db_oracle.jsonl.gz` (35 799 B, 819 records, seed 20261223): kinds `allelelist_summary` (counts above), `reduction` (406 alleles: parse into gene/fields/suffix, `r2`, `r3`, own G/P code from the file, py-ard G/P/lg/lgx), `dat_entry` (ID/DE/CDS/SQ for sampled alleles), `pseudoseq` (5 alleles, table vs derived), `pseudoseq_summary` (positions, 11 594 / 11 141 / 448 / 5). Not committed; the lead decides (it contains ~400 allele names and group codes derived from CC BY-ND data; the hand-written fixtures below do not).

### Dataset: hand-written minimal fixtures (to be created in U2/U4, same format, synthetic content)
Allelelist (`AlleleID,Allele` + six `#` lines), hla_nom_g/p (3 fields, one group with N member, one ungrouped, one retained-name group), hla.dat with 2-3 entries incl. a null allele, a partial CDS (`<`), a stub with `0 BP`, a MICA-style one-field name, FASTA prot/nuc/gen with 60-column wrapping and the `bp` label, `release_version.txt`, `md5checksum.txt` in `MD5 (name) = hash` format. Names/IDs synthetic (e.g. `HLA99001`, `X*01:01:01:01`-style), sequences invented.

---

## Assumptions

None of the following is claimed as sourced; there are 3. Each is flagged for the TestSpec as a design decision to be made explicit.

1. **ASSUMPTION A1: Mixed-case / `HLA-`-prefixed input accepted by the reader's lookup** - IMGT files never prefix list-file names with `HLA-`; accepting `HLA-A*02:01` in a lookup is API convenience (ONCO-HLA-001 already normalizes this way); not specified by IMGT.
2. **ASSUMPTION A2: Reduction of a suffixed allele** (`A*01:01:01:02N` -> `A*01:01` vs `A*01:01N`) - py-ard `lgx` drops the suffix; the WHO page says only that N/L/S/C/A/Q "may" follow the last field. The TestSpec should pick one policy and expose the suffix separately; no source mandates either.
3. **ASSUMPTION A3: 37-position pseudosequence by pairwise mapping to A*02:01 rather than a clustalo MSA** - equivalent on 11 141 / 11 594 exact alleles and with the remainder explained by `X`/partial sequences, but mhcflurry itself used an MSA including non-human sequences; the C# hook is therefore documented as an A*02:01-anchored derivation.

(Not an assumption: EMBL-manual column rules are not used; only the IMGT Manual and observed file facts.)

---

## Recommendations for Test Coverage

Fixtures are hand-written (synthetic) unless "oracle" is stated. "Real file" = verified value from the 3.66.0 files, usable as a quoted expectation.

**MUST**
1. **M1 Release header:** parse `# file/date/version/origin/repository/author` lines of Allelelist/hla_nom/g/p, return version `IPD-IMGT/HLA 3.66.0` (release 3.66.0 -> numeric 3660) and date `2026-10-14` - Evidence: release_version.txt, wmda README "six lines".
2. **M2 Allelelist rows:** `HLA00001,A*01:01:01:01` -> id `HLA00001`, gene `A`, fields `01 01 01 01`, suffix none; `HLA02169,A*01:01:01:02N` -> suffix N; header row `AlleleID,Allele` skipped; `#` lines skipped; LF only. Real file counts (3.66.0, oracle, optional large test): 47 424 names, 0 unparsed, suffix counts none 44 883 / N 2072 / Q 460 / L 7 / S 2.
3. **M3 Resolution reduction:** `A*02:01:01:01` -> 3 fields `A*02:01:01`, 2 fields `A*02:01`; 1-field name `HFE*002` / `MICA*008` stays; 4-field `C*02:1040:01` style long fields preserved - Evidence: hla.alleles.org (up to four sets, min two) + Allelelist stats + py-ard `lgx`.
4. **M4 Suffix handling:** N, L, S, C, A, Q recognised after the last field (real data: N, L, Q, S present); suffix after reduction follows the policy chosen from A2, tested explicitly; invalid trailing letter rejected - Evidence: hla.alleles.org, ONCO-HLA-001 Evidence.
5. **M5 G group lookup:** `A*02:01:01:01` -> `A*02:01:01G`; `B*07:02:01:01` -> `B*07:02:01G`; `DRB1*15:01:01:01` -> `DRB1*15:01:01G`; `C*07:02:01:03` -> `C*07:02:01G`; `A*01:01:01:02N` -> `A*01:01:01G` (N is a G member); ungrouped `A*01:01:02` -> none - Evidence: hla_nom_g.txt real lines, py-ard 2.4.6 oracle (406 sampled records).
6. **M6 P group lookup:** `A*02:01:01:01` -> `A*02:01P`; `A*24:02:01:02L` -> `A*24:02P`; `A*01:01:01:02N` -> NO P group (N excluded); ungrouped (`A*01:136`) -> none - Evidence: hla_nom_p.txt (0 N members), oracle.
7. **M7 Group code taken from the file, not recomputed:** member `C*02:254N` -> `C*02:10:01G`; `DPA1*02:07:01:01` -> `DPA1*02:07:01G` (py-ard would give `C*02:02:37G` / `DPA1*02:02:21G`) - Evidence: wmda README retention rule + real lines + py-ard divergence.
8. **M8 Group file format:** 3-field `;` lines, empty code field, members `/`-separated with mixed 2/3/4-field members and suffix letters, 5 k-character line; 793 coded G / 1580 coded P in the real file (all three-field `G` / two-field `P`).
9. **M9 hla_nom.txt:** six `;` fields, locus `A*` vs antigen `A`/`Cw` rows, deleted rows (date_deleted, identical-to, reason), e.g. `A*;0105N;19990216;20010717;01:04:01:01N;Sequence identical` - Evidence: wmda README + real lines.
10. **M10 FASTA:** header `>HLA:<id> <name> <len> bp`, 60-col wrap, multi-line sequences concatenated; prot length label `bp` is not interpreted as nucleotides; counts prot 47 176 / nuc 47 419 / gen 28 555 (large test); null-allele truncated protein is returned as given.
11. **M11 hla.dat:** ID/AC/SV/DT/DE/KW/CC release line; `FT CDS join(301..373,504..773,...)` over two FT lines; `/allele="HLA-A*01:01:01:01"`; multi-line `/translation`; exon/intron `/number`; SQ header counts; lower-case sequence blocks with right-aligned running count; `//` terminator; real A*01:01:01:01 entry: SQ `3503 BP; 666 A; 1012 C; 1070 G; 755 T; 0 other`, CDS exons 301..373 ... 3199..3203, protein 365 aa starting `MAVMAPRTLLLLLSGALALTQTWAGSHSMRYFF`.
12. **M12 hla.dat stubs & partial:** `ID ... 0 BP.` entry without CDS is flagged/skipped (198 in 3.66.0), `join(<1..270,271..546)` is partial, `/pseudo` recorded.
13. **M13 Pseudosequence hook:** positions list above (37 values, mature A*02:01 numbering, signal peptide 24) applied to protein sequences reproduces the bundled table: A*02:01 -> `YFAMYGEKVAHTHVDTLYGVRYDHYYTWAVLAYTWYA`, A*01:01 -> `YFAMYQENMAHTDANTLYGIIYDRDYTWVARVYRGYA`, B*07:02 -> `YYSEYRNIYAQTDESNLYGLSYDDYYTWAERAYEWYA`, C*07:02 -> `YDSGYREKYRQADVSNLYGLRSDDSYTLAALAYTWYA`, E*01:01 -> `YHSMYRESADTIFVNTLYGLWHEEFYSSAEQAYTWYA`; uncovered positions -> `X` (needs the real IMGT protein strings as input - use hand-written 183+-residue synthetic groove or the lead-approved short real quotations).
14. **M14 md5checksum.txt:** `MD5 (Allelelist.txt) = a12bfb4eba8525ce89884c5bb944c178` parsed; verification compares computed md5 of caller-supplied bytes; a changed byte fails.

**SHOULD**
15. S1 Allelelist_history: header `HLA_ID,3660,3650,...`, `NA` cell = absent, 112 columns, rename row.
16. S2 Lookup by AlleleID and by name, case/`HLA-` prefix handling (A1).
17. S3 Group membership both directions (members of `A*01:02P` = 6 names per real line).
18. S4 Ambiguity resolution: a typing like `A*02:01/02:02` collapses to the G/P group set of each allele (needs hand-computed expected sets from the fixture).
19. S5 CRLF input tolerated (not in files, README gives no guarantee) - Rationale: caller files may be re-saved; flagged because sources specify LF only.
20. S6 Extra `#` header lines / unknown FT keys tolerated (README testing-branch statement).
21. S7 Round-trip md5 of the real release (large test, marked, not run in the fast tier): all 47 424 hla.dat live entries match Allelelist AlleleIDs; 47 176 translations == hla_prot records.
22. S8 Oracle differential (optional, if the lead commits the jsonl.gz): 406 reduction records, own-vs-py-ard agreement table of this Evidence.

**COULD**
23. C1 Sequence-version (SV) history, DT release/created dates.
24. C2 Pseudoseq for E/F/G and partial proteins (448 table-X cases).
25. C3 wmda hla_nom.txt deleted-name conversion (`A*;020116`).

---

## References

1. IPD-IMGT/HLA Database files and docs, release 3.66.0. https://ftp.ebi.ac.uk/pub/databases/ipd/imgt/hla/ ; https://github.com/ANHIG/IMGTHLA (Latest branch via https://raw.githubusercontent.com/ANHIG/IMGTHLA/Latest/).
2. IPD-IMGT/HLA `Manual.md` (hla.dat format). https://ftp.ebi.ac.uk/pub/databases/ipd/imgt/hla/Manual.md
3. IPD-IMGT/HLA `wmda/README.md`. https://ftp.ebi.ac.uk/pub/databases/ipd/imgt/hla/wmda/README.md
4. IPD-IMGT/HLA `LICENCE.md` (CC BY-ND, citation requirement). https://ftp.ebi.ac.uk/pub/databases/ipd/imgt/hla/LICENCE.md
5. Barker DJ et al. The IPD-IMGT/HLA Database: recent developments in sequence submission. Nucleic Acids Res 2026; 54(D1): D1152-D1158 (as cited in LICENCE.md; paper not opened).
6. Robinson J, Barker D, Marsh SGE. 25 years of the IPD-IMGT/HLA Database. HLA 2024; 103(6): e15549 (as cited in LICENCE.md; paper not opened).
7. Robinson J, Malik A, Parham P, Bodmer JG, Marsh SGE. IMGT/HLA - a sequence database for the human major histocompatibility complex. Tissue Antigens 2000; 55:280-287 (as cited in LICENCE.md; paper not opened).
8. WHO Nomenclature "Naming Alleles". https://hla.alleles.org/pages/nomenclature/naming_alleles/ ; "G groups" https://hla.alleles.org/pages/p&g_groups/g_groups/
9. Nielsen M et al. NetMHCpan, a method for quantitative predictions of peptide binding to any HLA-A and -B locus protein of known sequence. PLoS ONE 2007; 2(8):e796. doi:10.1371/journal.pone.0000796 ; https://pmc.ncbi.nlm.nih.gov/articles/PMC1949492
10. O'Donnell TJ, Rubinsteyn A, Laserson U. MHCflurry 2.0. Cell Syst 2020; 11(1):42-48.e7. doi:10.1016/j.cels.2020.06.010 ; source https://github.com/openvax/mhcflurry (files listed above, Apache-2.0).
11. py-ard 2.4.6. https://pypi.org/project/py-ard/ ; https://github.com/nmdp-bioinformatics/py-ard
12. Marsh SGE et al. Nomenclature for factors of the HLA system, 2010. Tissue Antigens 75(4):291-455. doi:10.1111/j.1399-0039.2010.01466.x (extracts via `ONCO-HLA-001-Evidence.md`, not re-opened here).
13. Oracle script: `tools/review/oracles/B29/hla_db_oracle.py`.

---

## Change History

- **2026-12-23**: Initial documentation (U1 sources for HLA-DB-001, batch B29).
