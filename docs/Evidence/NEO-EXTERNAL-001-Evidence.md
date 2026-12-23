# Evidence Artifact: NEO-EXTERNAL-001

**Test Unit ID:** NEO-EXTERNAL-001
**Algorithm:** Adapter for the caller-installed NetMHCpan-4.1 (class I) / NetMHCIIpan-4.0 (class II) executables: vendor-format input writer, command-line builder, output parser (version read from the output), caller licence attestation, and the funnel (permissive open-model pre-filter, calibration on percentile rank per allele, union of models, no web-service path)
**Date Collected:** 2026-12-23
**Status:** research-grade, alpha, not for clinical or diagnostic use. Phase U1-U3 (sources, oracle data, TestSpec; no production code).
**Client name used for every fetch:** `Seqeron-review/1.0`. No e-mail, name or account id was sent anywhere. The vendor licence forms were only READ (GET); no form was submitted.

---

## Summary for the lead (read first)

* **What is real here.** The vendor (DTU Health Tech) publishes, without any form, (a) the standalone package's own **test directory** `test.tar.gz` (23,066 B, sha256 `33f802f3...a6cfb7`) with the real outputs of `netMHCpan 4.1b` (`-p test.pep`, `-p test.pep -BA`, `netMHCpan test.fsa`, `-hlaseq B0702.fsa`) and the exact command lines (`comm`); (b) example outputs and column descriptions on the two service pages; (c) the allele-name tables inside `data.tar.gz` (`data/allelenames`, `data/version`, NetMHCIIpan `data/allele.list`). Parsers are therefore tested against **real vendor output**, not against invented text.
* **No vendor binary can be obtained.** Both downloads (`sw_request?software=netMHCpan...`, `...netMHCIIpan...&version=4.0`) are an academic-licence e-mail form; I only read the form and the licence text. So no vendor tool was executed; the oracle is "published example output + the original third-party parser `mhctools` 4.38.1 (Apache-2.0) + an independent header-driven reader", and the writer is checked against the vendor's published input examples and command lines.
* **pVACtools does not parse the vendor's native output.** The reference parser source (pvactools 7.1.7 wheel, BSD-3-Clause-Clear) reads the **IEDB API TSV** of NetMHCpan/NetMHCIIpan (`seq_num, start, end, peptide, core_peptide, score, rank / percentile_rank`), never the DTU text table (and its test fixtures are not in the wheel; the GitHub tree API is refused for this session). It is recorded as an opened source and used for one fact only (the rank column is named `percentile_rank`/`rank`; the percentile is taken as printed unless the caller asks for re-normalisation). The reference parsers for the DTU text format are the **openvax `mhctools`** parsers (rank 3).
* **Three documentation-vs-data discrepancies found by hand verification** (each is a test): (1) `Pos` is documented as "starting from 0" but is **1-based** in every vendor output (946/946 rows of `test.fsa.out`; both service-page examples); (2) the service page writes the rank column `Rnk_EL` while the standalone prints `%Rank_EL`; (3) standalone class I rows carry an extra `Exp` column when the peptide file carries a value, and `BindLevel` is `<= SB` (two tokens) for class I but `<=SB` (one token) for class II.
* **The funnel has no published algorithm.** ROADMAP prescribes only its shape. Its rule (order statistic of the vendor positives on the open model's percentile rank) is the repo's design, rank 5; it is specified exactly, hand-computed (cases A-D below), and every consequence the roadmap wants (rank not IC50, union, calibration on a both-known set) is a stated invariant. Zero-valued uncertainty is not claimed: see the ASSUMPTION register.
* **Licence facts the adapter must carry** (read from the academic licence agreement of both tools): "internal research purposes only", "Any use of the software which results in any form of commercialization is not allowed", the licensee must not "publish any results of benchmark tests run on the Product to a third party without HEALTH's prior written consent". The library does not judge them; it requires the caller's attestation (S6).

---

## Online Sources

### S1. NetMHCpan-4.1 service page (submission instructions, output format, example)

**URL:** https://services.healthtech.dtu.dk/services/NetMHCpan-4.1/ (page tabs: Submission, Instructions, Output format, Downloads)
**Retrieved by:** `curl -sL -A Seqeron-review/1.0` (HTTP 200, 990,429 B), HTML unescaped; example block read from the raw `<pre>`.
**Accessed:** 2026-12-23
**Authority rank:** 2 (official documentation of the tool's authors)

**Key Extracted Points (verbatim where quoted):**

1. **Input types:** "Specify the desired type of input data (FASTA or PEPTIDE)". "All the input sequences must be in one-letter amino acid code. The alphabet is as follows (case sensitive): A C D E F G H I K L M N P Q R S T V W Y and X (unknown) Any other symbol will be converted to X before processing. At most 500 sequences are allowed per submission; each sequence must be not more than 20,000 amino acids long and not less than 8 amino acids long." (web-service limits).
2. **FASTA digestion:** "NetMHCpan-4.1 will "chop" the input FASTA sequence in overlapping peptides of the provided length(s) ... By default input proteins are digested into 9-mer peptides." Lengths offered: 8mer ... 14mer.
3. **Alleles:** "directly type the MHC names ... separated by commas and without blank spaces"; "a maximum of 20 MHC types is allowed per submission" (web limit); custom MHC by "paste a full MHC protein sequence ... in FASTA format".
4. **Thresholds:** "The peptide will be identified as a strong binder if it is found among the top x% predicted peptides, where x% is the specified threshold for strong binders (by default 0.5%). ... weak binder if the % Rank is above the threshold of the strong binders but below the specified threshold for the weak binders (by default 2%)." "Specify a %Rank threshold to filter out predictions. Only sequences with a predicted %Rank value less than the specified threshold will be printed. To print all predictions, leave this value set to -99."
5. **Output columns (verbatim list):** "Pos: Residue number (starting from 0) of the peptide in the protein sequence. HLA ... Peptide ... Core: The minimal 9 amino acid binding core ... Of: The starting position of the Core within the Peptide ... Gp: Position of the deletion, if any. Gl: Length of the deletion ... Ip: Position of the insertion ... Il: Length of the insertion ... Icore: Interaction core ... Identity: Protein identifier, i.e. the name of the FASTA entry. Score: The raw prediction score. %Rank: Rank of the predicted binding score compared to a set of random natural peptides. This measure is not affected by inherent bias of certain molecules towards higher or lower mean predicted affinities ... We advise to select candidate binders based on %Rank rather than Score. BindLevel: (SB: Strong Binder, WB: Weak Binder)."
6. **"Peptide vs iCore vs Core":** "The iCore is a substring of Peptide ... The Core is always 9 amino acids long".
7. **Example (verbatim, 10 rows, FASTA `Gag_180_209` `TPQDLNTMLNTVGGHQAAMQMLKETINEEA`, allele `HLA-A*0301`, lengths 8-12):** banner `# NetMHCpan version 4.1`; `# Tmpdir made /usr/opt/www/...`; `# Input is in FSA format`; `# Peptide length 8,9,10,11,12`; `# Make Eluted ligand likelihood predictions`; `HLA-A03:01 : Distance to training data  0.000 (using nearest neighbor HLA-A03:01)`; the two `# Rank Threshold ...` lines; header ` Pos         HLA        Peptide      Core Of Gp Gl Ip Il        Icore        Identity  Score_EL Rnk_EL BindLevel`; first row `  15 HLA-A*03:01      HQAAMQMLK HQAAMQMLK  0  0  0  0  0    HQAAMQMLK     Gag_180_209 0.6594640  0.259 <= SB`; row 7 `   16 ... QAAMQMLK QAA-MQMLK  0  0  0  3  1` (insertion `Ip 3 Il 1`, core with `-`); rows without level when rank >= 2.
8. **Downloads tab:** package versions 4.2d-4.2f (and 4.1b, 4.0a, ...) are offered; the service page itself says it "returns as default the likelihood of a peptide being a natural ligand ... If selected, also the predicted binding affinity is reported" (EL default, BA optional).
9. **Hand-verified from the example (my computation, not in the page):** residue index of `HQAAMQMLK` in `TPQDLNTMLNTVGGHQAAMQMLKETINEEA` is 14 (0-based) and the printed `Pos` is 15; `GHQAAMQMLK` index 13, Pos 14; `TMLNTVGGH` index 6, Pos 7; `QAAMQMLK` index 15, Pos 16. **`Pos` = 0-based index + 1 in all four rows, contradicting "starting from 0".**

---

### S2. NetMHCIIpan-4.0 service page

**URL:** https://services.healthtech.dtu.dk/services/NetMHCIIpan-4.0/
**Retrieved by:** `curl -sL -A Seqeron-review/1.0` (HTTP 200, 141,169 B); example block read from the raw `<pre>`.
**Accessed:** 2026-12-23
**Authority rank:** 2

**Key Extracted Points:**

1. **Lengths/alphabet:** "At most 5000 sequences ... each sequence must be not more than 20,000 amino acids long and not less than 9 amino acids long." "By default input proteins are digested into 15-mer peptides." "The network can predict for peptides of any length."
2. **Peptide file examples** (`peptide.example.php`): one peptide per line followed by an optional annotated value (`AAAGAEAGKATTEEQ 0`, `AALAAAAGVPPADKY 0.478457`); "Please note that empty lines are not accepted. Also note that all non-capital and non-letter characters are discarded." `PEPTIDECONT` example: 4 tab-separated columns (peptide, value, allele, 12-aa context).
3. **Context encoding:** "context is made up of 12 amino acids: 3 amino acids upstream of the ligand, 3 first amino acids at the ligand N-terminus, 3 last amino acids at the ligand C-terminus and 3 amino acids downstream" (out of scope of this unit: see C-items).
4. **Allele names:** "for DP and DQ alleles, both ALPHA and BETA chains must be selected"; custom alpha/beta FASTA allowed, but "With this option, rank score predictions are not available."
5. **Thresholds:** strong default **2%**, weak default **10%** ("by default 2%", "by default 10%").
6. **Example (verbatim, 12 rows; FASTA `P9WNK5`, `DRB1_0101`, length 15):** `# NetMHCIIpan version 4.0`, `# Input is in FASTA format`, `# Peptide length 15`, `# Prediction Mode: EL`, `# Threshold for Strong binding peptides (%Rank) 2%`, `# Threshold for Weak binding peptides (%Rank) 10%`, `# Allele: DRB1_0101`; header ` Pos           MHC              Peptide   Of        Core  Core_Rel        Identity      Score_EL %Rank_EL Exp_Bind  BindLevel`; first row `  40     DRB1_0101      QGQWRGAAGTAAQAA    3   WRGAAGTAA     1.000          P9WNK5      0.826571     0.45       NA   <=SB`; rows 4-9 `<=WB`; rows 10-12 blank BindLevel.
7. **Columns (verbatim):** "Pos Residue number (starting from 0)"; "Of Starting position offset of the optimal binding core (starting from 0)"; "Core_Rel Reliability of the binding core, expressed as the fraction of networks in the ensemble selecting the optimal core"; "Exp_bind If the input was given in PEPTIDE format with an annotated affinity value"; "Score_BA ... Affinity(nM) ... %Rank_BA ... (printed only if binding affinity predictions were selected)".
8. **Hand-verified:** index of `QGQWRGAAGTAAQAA` in P9WNK5 is 39 (printed Pos 40); `LQGQWRGAAGTAAQA` 38 (printed 39); `EAGNFERISGDLKTQ` 13 (14); `ISTNIRQAGVQYSRA` 71 (72). **Pos is again index + 1 (1-based) despite "starting from 0".** mhctools (S8) also subtracts 1 ("the offset specified in "pos" ... is 1-based").
9. The page text says "Output format ... NetMHCIIpan-4.0" banner has **no package letter** (`4.0`), the class I standalone banner has one (`4.1b`).

---

### S3. NetMHCpan-4.1 standalone package's own test directory (real tool output)

**URL:** https://services.healthtech.dtu.dk/services/NetMHCpan-4.1/test.tar.gz (linked from S1: "a file with the update test directory test.tar.gz")
**Retrieved by:** `curl -sL -A Seqeron-review/1.0`, 23,066 B, sha256 `33f802f328f751d0b6e6bc6b7328049be8ce4f1bb8927aa2bea0953cbda6cfb7`; members `test/{comm,test.pep,test.fsa,B0702.fsa,test.pep.out,test.pep_wBA.out,test.pep_BA.out,test.pep_userMHC.out,test.fsa.out,NetMHCpan_out.xls}`.
**Accessed:** 2026-12-23
**Authority rank:** 2 (vendor-shipped test data = real executable output; I could not run the tool, see Summary)
**Redistribution:** no licence text accompanies the files or the page. Therefore only short transcribed fragments (the vendor's own demonstration data: 10 peptides, one public bovine protein; <= 12 FASTA rows) are committed in `TestData/NetMhcPan/neo_external_parse_oracle.jsonl.gz`, with this citation; the script re-fetches the full tarball and verifies the sha256.

**Key Extracted Points:**

1. **Command lines (`comm`, verbatim):** `../netMHCpan -p test.pep > test.pep.out` / `../netMHCpan -p test.pep -BA > test.pep_wBA.out` / `../netMHCpan test.fsa > test.fsa.out` / `../netMHCpan -hlaseq B0702.fsa -p test.pep > test.pep_userMHC.out` / `../netMHCpan -p test.pep -BA -xls -a HLA-A01:01,HLA-A02:01 -xlsfile my_NetMHCpan_out.xls` (alleles comma-separated, no spaces; default allele `HLA-A02:01`).
2. **Option table printed at the top of every 4.1b output** (verbatim names, the flags the builder may use): `-a line` MHC allele (default HLA-A02:01); `-f filename` input file; `-p` peptide input ("-p 1 Use peptide input"); `-l string` "Peptide length [8-11] (multiple length with ,)"; `-rth float 0.5 Rank Threshold for high binding peptides`; `-rlt float 2.0 Rank Threshold for low binding peptides`; `-t float -99.900002 Threshold for output (%rank) [<0 print all]`; `-s` sort; `-xls`, `-xlsfile`; `-inptype int 0 [0] FASTA [1] Peptide`; `-hlaseq` full-length MHC sequences; `-listMHC`; `-tdir filename /scratch/netMHCpanXXXXXX Temporary directory (made with mkdtemp)`; `-BA` "Include Binding affinity prediction"; `-v`.
3. **Peptide input file (`test.pep`):** one peptide per line, optionally followed by a blank and a value (`AAAWYLWEV 0.742580`). The service page's 9mer example (`peptide.example.php`) is value-less, one peptide per line, 10 lines.
4. **Banner:** `# NetMHCpan version 4.1b` (the version string equals the content of the package file `data/version`: `NetMHCpan version 4.1b`, S4).
5. **EL output layout (peptide input, with `Exp`):** header ` Pos         MHC        Peptide      Core Of Gp Gl Ip Il        Icore        Identity  Score_EL %Rank_EL      Exp BindLevel`; rows e.g. `   1 HLA-A*02:01      AAAWYLWEV AAAWYLWEV  0  0  0  0  0    AAAWYLWEV         PEPLIST 0.4403830    0.472  0.74258 <= SB` and `   1 HLA-A*02:01      AAGLQDCTM AAGLQDCTM  0  0  0  0  0    AAGLQDCTM         PEPLIST 0.0001440   36.583  0.00000`. `Pos` is **1 for every peptide** in peptide mode; `Identity` is the constant `PEPLIST`.
6. **EL+BA layout (`-BA`):** header `... Identity  Score_EL %Rank_EL Score_BA %Rank_BA  Aff(nM)      Exp BindLevel`; row 1: `0.4403830 0.472 0.804144 0.095 8.32 0.74258 <= SB`; row 2: `0.0001440 36.583 0.038592 50.111 32932.71 0.00000`.
7. **FASTA layout:** header `... Identity  Score_EL %Rank_EL BindLevel` (no `Exp`); `Identity` = `143B_BOVIN_P293` for the FASTA header `>143B_BOVIN (P29358) 14-3-3 PROTEIN BETA/ALPHA (PROTEIN KINA`: the vendor rewrote/truncated the name (space -> `_`, `(` dropped, 15 characters), so **`Identity` is opaque and must not be used as a key**; the writer uses ids without whitespace and the funnel keys on (peptide, allele).
8. **Deletions/insertions:** `   1 HLA-A*02:01    TMDKSELVQKA TMDELVQKA  0  3  2  0  0  TMDKSELVQKA ...` (`Gp 3 Gl 2`: Core `TMDELVQKA` is the 9-mer after deleting 2 residues at core position 3); `... WTSENQGD WTSENQGD-  0  0  0  8  1     WTSENQGD` (`Ip 8 Il 1`, Core with `-`; Icore shorter than Peptide when the peptide has a deletion).
9. **Footer, verbatim:** `Protein 143B_BOVIN_P293. Allele HLA-A*02:01. Number of high binders 1. Number of weak binders 9. Number of peptides 946`; peptide mode: `Protein PEPLIST. Allele HLA-A*02:01. Number of high binders 1. Number of weak binders 0. Number of peptides 10`.
10. **User-defined MHC (`-hlaseq`):** `# Use user MHC pseudo sequence YYSEYRNIYAQTDESNLYLSYDYYTWAERAYEWY USER_DEF`; allele column `USER_DEF`; **`%Rank_EL` printed as `-99.900`** (rank not available), no `Rank Threshold` lines, no BindLevel.
11. **Machine-checked facts about the full file (oracle row `file_facts`, my computation over the vendor files):** protein length 245, rows 946 = sum over L=8..11 of (245 - L + 1) = 238+237+236+235; footer `946`; peptide at `[Pos-1, Pos-1+len)` of the protein equals `Peptide` for **946/946** rows (Pos 1-based); rows with `<= SB` = 1 and `<= WB` = 9, equal to the footer counts; the BindLevel of every row equals its rank rule (`SB` iff rank < 0.5, `WB` iff 0.5 <= rank < 2, none otherwise) for 946/946 rows.
12. `test.pep_BA.out` in the same tarball was produced by **NetMHCpan 4.0** (banner `# NetMHCpan version 4.0`, columns `Score Aff(nM) %Rank`); it is a stale file and **is not used**; it proves that the banner is the only reliable version marker (a 4.0 file shipped in a 4.1b directory).

---

### S4. Allele-name tables of the vendor packages (data archives)

**URL:** https://services.healthtech.dtu.dk/services/NetMHCpan-4.1/data.tar.gz (30,310,596 B; read members `data/allelenames`, `data/version`); https://services.healthtech.dtu.dk/services/NetMHCIIpan-4.0/data.tar.gz (52,197,048 B; read members `data/allele.list`, `data/comm`); also `NetMHCpan-4.1/allele.list`, `MHC_allele_names.txt` linked from S1.
**Accessed:** 2026-12-23; streamed with `tar -xz` of named members only; nothing from these archives except the name rules below is stored (the archives hold the trained models/threshold tables and are not read or redistributed).
**Authority rank:** 2 (vendor data files)

**Key Extracted Points (oracle rows `allele_names_I`, `allele_names_II`):**

1. **Class I:** `data/allelenames` has 12,651 two-column lines (input name, print name); **0** input names contain `*`; for all **11,858** `HLA-` entries the print name equals the input name with `*` inserted after the locus letter(s) (`HLA-A02:01 -> HLA-A*02:01`, `HLA-A0201 -> HLA-A*0201`, `HLA-C07:02 -> HLA-C*07:02`, `HLA-E01:01 -> HLA-E*01:01`). So the **input spelling has no asterisk** (`HLA-A02:01`, as in the vendor `comm` and the default `-a HLA-A02:01`), the **printed spelling has it** (`HLA-A*02:01`).
2. **Class II:** `data/allele.list` has 5,628 names, none with `*`: `DRB1_0101` (657 `DRB[1345]_dddd` names; also `DRB1_13100`, `DRB5_0108N`), 4,960 pair names `HLA-DPA10103-DPB10201` / `HLA-DQA10501-DQB10201` (`HLA-DPA1dddd-DPB1ddddd?` / `HLA-DQA1dddd-DQB1dddd`), and mouse `H-2-IAb`, `H-2-IAd`, `H-2-IAk`, `H-2-IAq`, `H-2-IAs`, `H-2-IAu`, `H-2-IEd`, `H-2-IEk`. The printed class II name in S2's example is `DRB1_0101` (same as input). The printed spelling of DP/DQ pairs is not available in any opened source.
3. `data/version` = `NetMHCpan version 4.1b`.

---

### S5. Reynisson et al. 2020, NetMHCpan-4.1 and NetMHCIIpan-4.0 (primary paper)

**URL:** https://doi.org/10.1093/nar/gkaa379 ; PMC https://pmc.ncbi.nlm.nih.gov/articles/PMC7319546/
**Retrieved by:** `curl -sL -A Seqeron-review/1.0` of the PMC page (HTTP 200); the OUP page returns 403 (unreachable).
**Accessed:** 2026-12-23
**Authority rank:** 1

**Key Extracted Points (verbatim):**

1. "%Rank is a transformation that normalizes prediction scores across different MHC molecules and enables inter-specific MHC binding prediction comparisons. %Rank of a query sequence is computed by comparing its prediction score to a distribution of prediction scores for the MHC in question, estimated from a set of random natural peptides. Given this, a %Rank value of 1% means that a queried sequence obtained a prediction score that corresponds to the top 1% scores obtained from random natural peptides." -> the percentile rank is per allele by construction; this is the quantity the funnel compares (not IC50, whose scale differs between models).
2. "(by default, %Rank < 0.5% and %Rank < 2% thresholds are considered for detecting SBs and WBs for class I and %Rank < 2% and %Rank < 10%, for SBs and WBs for class II)" - strict "<".
3. "for class I, the length range goes from 8 to 14 amino acids, default is 8-11; for class II only one length is admitted with 15 being the default value".
4. "By default, prediction scores are for both methods displayed in terms of a Score_EL ... column and a '%Rank_EL' column (the EL percentile Rank score); if the user selects to include BA predictions, such values are reported as well. The 'BindLevel' column displays the presence of Strong Binders (SB) or Weak Binders (WB)".
5. "NetMHCpan-4.1 covers more than 11 000 MHC molecules ... NetMHCIIpan-4.0 covers ... close to 1000 human (HLA-DR, HLA-DQ, HLA-DP) and mouse (H-2) MHC alleles."
6. Citation: Reynisson B, Alvarez B, Paul S, Peters B, Nielsen M. Nucleic Acids Res 2020;48(W1):W449-W454. (The NetMHCIIpan-4.0 method paper cited by the service page: Reynisson B, Barra C, Kaabinejadian S, Hildebrand WH, Peters B, Nielsen M. J Proteome Res 2020, doi 10.1021/acs.jproteome.9b00874, PMID 32308001 - listed by S2; not opened as full text.)

---

### S6. Academic licence agreements of the two packages (read-only)

**URL:** https://services.healthtech.dtu.dk/cgi-bin/sw_request?software=netMHCpan&version=4.1&packageversion=4.1b&platform=Linux ; https://services.healthtech.dtu.dk/cgi-bin/sw_request?software=netMHCIIpan&version=4.0&packageversion=4.0&platform=Linux
**Retrieved by:** GET with `curl -sL -A Seqeron-review/1.0`; the form was NOT filled in or submitted (it ships the package by e-mail).
**Accessed:** 2026-12-23
**Authority rank:** 2 (the vendor's own legal text; not legal advice)

**Key Extracted Points (verbatim):**

1. "this page is intended for academic users only (from publicly funded academic, education or research institutions). Other users are requested to contact the Software Package Manager at health-software@dtu.dk".
2. "The License is only granted for personal and internal use in research only at one Site".
3. "Any use of the software which results in any form of commercialization is not allowed under this license."
4. "(iii) redistribute, encumber, sell, rent, lease, sublicense, or otherwise transfer rights to the Licensed Software ... or (v) publish any results of benchmark tests run on the Product to a third party without HEALTH's prior written consent."
5. "Modification of the source code is prohibited"; "The software code shall be treated as trade secrets".
6. The IIpan 4.0 form contains the same section 2 and clause (v).
**Consequences for the design:** the library must not ship, wrap-and-redistribute or call out to the web service by default; the caller must attest that the licence covers the intended use (the library does not judge the licence); benchmark-style outputs of the funnel calibration are the caller's local data and are never published by the library.

---

### S7. Jurtz et al. 2017, NetMHCpan-4.0 (primary paper)

**URL:** https://doi.org/10.4049/jimmunol.1700893 ; PMC https://pmc.ncbi.nlm.nih.gov/articles/PMC5679736/
**Retrieved by:** `curl -sL -A Seqeron-review/1.0` (HTTP 200, 57,912 chars of text)
**Accessed:** 2026-12-23
**Authority rank:** 1

**Key Extracted Points (verbatim):**

1. "Percentile rank scores was estimated from predicted EL and BA binding values from a set of 125,000 8-12mer random natural peptides (25,000 of each length)" -> %Rank is an empirical percentile against a fixed per-allele reference distribution (lower = stronger), the same construct as the MHCflurry `percent_ranks.csv` percentile (MHC-WEIGHTS-001 S2 pt 10), which is why the two ranks are commensurable and IC50 is not needed across models.
2. "Visualization of the neural networks with two output neurons used for combined training on binding affinity and eluted ligand data" -> two outputs (EL, BA) per peptide; hence two rank columns.
3. Citation: Jurtz V, Paul S, Andreatta M, Marcatili P, Peters B, Nielsen M. J Immunol 2017;199(9):3360-3368.

---

### S8. `mhctools` 4.38.1 (openvax) - reference parsers and wrappers for the DTU tools

**URL:** https://pypi.org/project/mhctools/4.38.1/ (sdist `mhctools-4.38.1.tar.gz`, wheel; licence `Apache-2.0` per PKG-INFO `License-Expression: Apache-2.0 AND LGPL-2.1-only AND CC-BY-4.0 AND CC0-1.0`; the parser and wrapper files are Apache-2.0); installed with `pip install mhctools==4.38.1`.
**Retrieved by:** PyPI JSON + sdist download; files read: `mhctools/parsing.py`, `netmhc_pan4_base.py`, `netmhc_pan41.py`, `netmhc_pan42.py`, `netmhcii_pan.py`, `dtu.py`, `tests/test_mhc_formats.py`.
**Accessed:** 2026-12-23
**Authority rank:** 3 (reference implementation by third parties, run against the real binaries in their CI: tests marked `requires_external_tool`)

**Key Extracted Points:**

1. `parse_netmhcpan_to_preds` is **header-driven** (locates `Pos`, `HLA|MHC`, `Peptide`, `Identity`, `Score_EL`, `%Rank_EL`, `Score_BA`, `%Rank_BA`, `Aff(nM)` from the dashed-line-delimited header), subtracts 1 from `Pos` when a `Core` column exists ("offset_is_one_based"), and tolerates trailing `<=`, `SB`, `WB` tokens. `parse_netmhcpan41_stdout` uses fixed indices (key 10, EL score 11, EL rank 12, BA score 13, BA rank 14, aff 15) and breaks if an `Exp` column is present - so the header-driven design is required.
2. `parse_netmhciipan4_stdout` (v4.0 layout): key index 6 (`Identity`), EL score 7, EL rank 8, `Exp_Bind` 9, `Score_BA` 10, `Affinity(nM)` 11, `%Rank_BA` 12, optional BindLevel at 13 as `<=SB`/`<=WB` (one token) or `<=` + `SB` (two); `Pos` minus 1; BA column order in 4.0 is `Score_BA, Affinity(nM), %Rank_BA`, in 4.3 `Score_BA, %Rank_BA, Affinity(nM)` plus an `Inverted` column.
3. Multi-allele runs print `HLA-A24:02 : Distance to training data ...` between result blocks after the first dashed line (issue #195): non-data lines must be skipped.
4. `check_stdout_error`: a `# Error`/`# Fatal error` comment, or any non-table, non-`Protein` line containing the word `error`, is a failed run.
5. Command construction (class I): `-BA` for affinity, `-a` alleles, `-l` lengths, `-f` input file, `-listMHC` supported alleles; class II 4.0: `-f`, `-inptype 1` (peptides), `-a`, `-length`, `-tdir`, `-list`, `-BA` always, minimum peptide length 9; `NetMHCIIpan()` auto-detects the version by running the program with `-h` and looking for "NetMHCIIpan-4.0".
6. Wrapper defaults: at most 10,000 peptides per input file; alleles batched per process.
7. `netmhc_pan42.py` docstring: NetMHCpan 4.2 "output format is identical to 4.1" (not verified against a vendor file here; out of scope).
8. `dtu.py` (a licensed-archive installer) requires the user to supply their licensed archive paths - the same caller-installed model.

**Oracle use:** the script runs `parse_netmhcpan_to_preds` / `parse_netmhciipan4_stdout` of this package on the committed fixtures and asserts agreement with the independent reader on peptide, allele, 0-based offset (`Pos - 1`), `Score_EL`, `%Rank_EL`, `Score_BA`, `%Rank_BA`, `Aff(nM)` (all 9 fixtures; rank compared only when the header spells `%Rank_EL`).

---

### S9. pVACtools 7.1.7 (reference parser source of the NetMHCpan family in pVACtools)

**URL:** https://pypi.org/project/pvactools/7.1.7/ (wheel `pvactools-7.1.7-py3-none-any.whl`; `License: BSD-3-Clause-Clear`); files read: `pvactools/lib/output_parser.py`, `prediction_class.py`, `call_iedb.py`.
**Accessed:** 2026-12-23
**Authority rank:** 3
**Key Extracted Points:**

1. pVACtools **does not run or parse the DTU executables**. `NetMHCpan`, `NetMHCpanEL`, `NetMHCIIpan`, `NetMHCIIpanEL` are `IEDBMHCI/IEDBMHCII` subclasses that call the IEDB service (`method` names `netmhcpan`, `netmhcpan_el`, `netmhciipan_ba-4.0`, `netmhciipan_el-4.0`) and read the IEDB TSV (`seq_num`, `start`, `end`, `peptide`, `core_peptide`, `score`, `rank`/`percentile_rank`, `ic50`).
2. For `netmhcpan_el` the presentation score is the `score` column and the percentile is the `percentile_rank`/`rank` column, "reversed" (lower percentile = better); with `use_normalized_percentiles` it is recomputed per allele and length from a caller reference distribution (the same per-allele percentile idea as the funnel).
3. This is an **example of the web-service path that this unit must NOT offer by default** (the peptides leave the machine).
4. Test fixtures are not in the wheel; GitHub tree listing is refused for this session (`api.github.com`); the fixtures are therefore not used.

---

## Documented Corner Cases and Failure Modes

### From the vendor output (S1-S3)
1. **`Pos` is 1-based** although documented as 0-based (946/946 rows; 4/4 + 4/4 rows of the two page examples). Peptide mode prints `Pos` 1 for every peptide.
2. **Rank column spelling:** `%Rank_EL` (standalone 4.1b), `Rnk_EL` (class I service-page example), `%Rank_EL` (class II). BA columns `%Rank_BA`. The parser must accept both spellings of the EL rank.
3. **Optional columns:** `Exp` (class I, peptide file with values), `Exp_Bind` (class II; value `NA` when the peptide has no annotated value), `Score_BA`/`%Rank_BA`/`Aff(nM)` only with `-BA`; `Core_Rel` only class II; `Gp Gl Ip Il Icore` only class I.
4. **BindLevel** is empty for non-binders, `<= SB`/`<= WB` (class I, two tokens) or `<=SB`/`<=WB` (class II, one token). Numeric columns always precede it, so a header-driven reader takes the remaining 0-2 tokens.
5. **Rank unavailable:** `-99.900` (user-defined MHC pseudo-sequence); no rank thresholds and no BindLevel then (S3 pt 10; S2 pt 4: "rank score predictions are not available").
6. **Insertions/deletions:** `Core` contains `-` (insertion) or is a 9-mer with residues removed (deletion); `Icore` can be shorter or equal to `Peptide`; lengths of `Core`/`Icore` are not the peptide length.
7. **`Identity` is rewritten/truncated by the tool** (`143B_BOVIN (P29358)...` -> `143B_BOVIN_P293`); `PEPLIST` for peptide input.
8. **Several result blocks** (one per protein x allele), each followed by `Protein X. Allele Y. Number of high binders a. Number of weak binders b. Number of peptides n`; with several alleles a `HLA-X : Distance to training data ...` line precedes each block (S8 pt 3).
9. **Version marker only in the banner** (`# NetMHCpan version 4.1b`, `# NetMHCpan version 4.1`, `# NetMHCIIpan version 4.0`); a 4.0 output exists in the 4.1b test directory (S3 pt 12).
10. **Allele spelling differs between input and output** (S4): `HLA-A02:01` in, `HLA-A*02:01` out.
11. **Web limits** (500 / 5000 sequences, 20 alleles, 20,000 aa, min length 8 / 9) are service limits, not documented for the standalone binary.
12. **Licence:** academic, internal research, no commercialisation, benchmark publication needs consent (S6).

### From the papers (S5, S7)
1. %Rank = percentile among random natural peptides of the same allele (125,000 8-12mers in NetMHCpan-4.0); lower is better; strict `<` thresholds.
2. Class I accepts 8-14 (default 8-11); class II one length per run (default 15).

---

## Test Datasets

### Dataset: vendor-published outputs (committed fragments)

**Source:** S3 (real NetMHCpan 4.1b output), S1/S2 (service-page examples), S8 (two mhctools fixtures, Apache-2.0, flagged as layout-only).
**File:** `tests/Seqeron/Seqeron.Genomics.Tests/TestData/NetMhcPan/neo_external_parse_oracle.jsonl.gz` (~7 KB). Rows: `file_facts` (1), `allele_names_I`, `allele_names_II`, `writer`, `source_sequences` (the two example proteins published on the service pages), and `fixture` x 9 with fields `id, source, mhc_class, text` (the verbatim transcript), `version`, `rows` (every data row as header-name -> printed string; **expected values are the printed strings**, parsed by the test), `footers`, `cross_checked_with`.
**Generator:** `tools/review/oracles/B31/neo_external_oracle.py` (re-fetches the vendor files, verifies sha256, runs mhctools 4.38.1, aborts on any disagreement).

| Fixture id | Origin | Rows | Notes |
|---|---|---|---|
| `I-pep-EL` | S3 `test.pep.out` | 10 | banner `4.1b`, `Exp`, footer 1 SB / 0 WB / 10 |
| `I-pep-ELBA` | S3 `test.pep_wBA.out` | 10 | `-BA` columns, `Aff(nM)` |
| `I-pep-userMHC` | S3 `test.pep_userMHC.out` | 10 | `USER_DEF`, rank `-99.900`, footer 0/0/10 |
| `I-fsa-EL-12rows` | S3 `test.fsa.out` first 12 rows | 12 | no footer; deletions (`Gp/Gl`), `Identity` rewritten |
| `I-fsa-EL-bindlevels` | S3 `test.fsa.out` | 3 | the only SB row (Pos 220 `QLLRDNLTL` 0.285) and two WB rows |
| `I-web-example` | S1 | 10 | header `Rnk_EL`, banner `4.1`, source sequence on the page (30 aa) |
| `II-web-example` | S2 | 12 | `Of`, `Core_Rel`, `Exp_Bind NA`, one-token BindLevel, source sequence on the page (100 aa) |
| `I-multi-allele` | S8 test (synthetic second block, **not vendor numbers**) | 2 | two alleles in one run |
| `II-v40-BA-layout` | S8 test (**not vendor numbers**) | 2 | class II 4.0 `-BA` column order |

### Dataset: funnel hand cases

**File:** `.../TestData/NetMhcPan/neo_external_funnel_oracle.jsonl.gz` (583 B): `calibrate` rows (cases A, B, C, D), `workload` row. Generated by the same script from a pure-Python reference of the rule in "Funnel hand computations" and asserted against the closed-form values written below.

---

## Funnel hand computations (specification of the rule and its worked examples)

**Rule (repo design, ASSUMPTION F1-F6 below; the ROADMAP prescribes only its shape).** Observations `o_i = (allele_i, r_i1..r_iM, v_i)`: `r_im` = percentile rank of open model `m` for the (peptide, allele) pair, `v_i` = the vendor `%Rank_EL`. Cut-off `c` (vendor binder rank, default = weak-binder threshold: 2.0 class I, 10.0 class II, S5 pt 2). Positives `P = {i : v_i < c}` (strict, as the vendor defines SB/WB by "below"). Recall target `T` in (0, 1]. `k = ceil(T * |P|)` computed in exact decimal arithmetic. `t_m` = the k-th smallest `r_im` over `P`. A candidate with ranks `(r_1..r_M)` is **forwarded to the vendor tool iff any model passes**: `r_m <= t_m` or `r_m` is NaN (an unscorable candidate is never dropped). Consequences: recall of model m on the calibration positives is `>= T`; union recall `>=` every single-model recall; ties can only raise recall.

* **Case A (one model, cut-off 2.0).** Positives' open ranks `0.1 0.4 0.8 1.5 6.0` (vendor ranks 0.3, 0.5, 0.7, 0.9, 1.1), negatives' open ranks `0.2 0.9 2.5 3.0 10 30 55` (vendor ranks 3..9); `|P| = 5`, `n = 12`.
  * `T=0.5`: `k = ceil(2.5) = 3`; `t = 0.8`; recall 3/5 = 0.6; forwarded = positives <= 0.8 (3) + negatives <= 0.8 (only 0.2: 1) = **4**.
  * `T=0.8`: `k = 4`; `t = 1.5`; recall 4/5; forwarded = 4 + negatives {0.2, 0.9} = **6** (fraction 0.5).
  * `T=0.9` and `T=1.0`: `k = 5`; `t = 6.0`; recall 1.0; forwarded = 5 + negatives {0.2, 0.9, 2.5, 3.0} = **9** (fraction 0.75).
  * `T=0.2`: `k = 1`; `t = 0.1`; recall 0.2; forwarded 1 (no negative <= 0.1).
* **Case B (two models, `T = 0.8`).** Model 1 positives `0.1 0.4 0.8 1.5 6.0`; model 2 positives `5.0 0.5 0.9 2.0 0.7`; model 1 negatives `0.2 0.9 2.5 3.0 10 30 55`; model 2 negatives `20 25 0.3 40 50 60 70`. `k = 4`: `t_1 = 1.5`; sorted model-2 positives `0.5 0.7 0.9 2.0 5.0` -> `t_2 = 2.0`. Model 1 misses the 6.0 item, model 2 misses the 5.0 item (a different one): per-model recall 0.8 / 0.8, **union recall 1.0**. Forwarded = 5 positives + negatives passing model 1 (`0.2`, `0.9`) or model 2 (`0.3`) = 5 + 3 = **8** of 12.
* **Case C (strict positive definition).** Observations (open, vendor): (1.0, 1.99), (2.0, 2.0), (1.0, 0.1), (3.0, 50.0); `c = 2.0`, `T = 1`: vendor rank exactly 2.0 is **not** a positive; `|P| = 2`, `t = 1.0`, forwarded = **2** (the (2.0, 2.0) item has open rank 2.0 > 1.0).
* **Case D (NaN).** (NaN, 5.0), (0.5, 0.5), (9.0, 9.0); `c = 2.0`: only (0.5, 0.5) is positive, `|P| = 1`, `t = 0.5`; forwarded = the NaN item and the 0.5 item = **2**.
* **Workload check of the roadmap estimate** ("about 70 000 predictions for 300 missense mutations over 6 alleles"): class I windows covering one mutated residue for L = 8..11 are `8+9+10+11 = 38` (an interior residue lies in exactly L windows of length L); `300 x 6 x 38 = 68,400` (<= 70,000: consistent with the roadmap; end-of-protein mutations give fewer).

---

## Assumptions

1. **ASSUMPTION F1: funnel calibration rule** - order statistic of the vendor positives on the open model's percentile rank (design above). No published algorithm; ROADMAP only requires "a threshold calibrated on a set where both answers are known, a comparison on the percentile rank per allele and not on IC50 across models, and a union of several models". Mitigation: exact, deterministic, hand-computed (cases A-D); the achieved recall (global, per model, union, **per allele**) is reported so a poor allele is visible instead of being hidden.
2. **ASSUMPTION F2: vendor positive = `%Rank_EL < c`** with `c` = the weak-binder threshold (2.0 / 10.0). S5 pt 2 defines SB/WB with strict `<`; choosing the weak threshold as the "binder" line is a design choice (the SB line is available by passing `c`).
3. **ASSUMPTION F3: NaN open rank always passes the pre-filter** (safety design: no candidate is dropped for lack of a score).
4. **ASSUMPTION F4: optional BA union** (`UnionBaRank`): a candidate is also a vendor binder when `%Rank_BA < c` (default off). The roadmap asks for "a union of several models"; which models is not specified.
5. **ASSUMPTION F5: allele matching key** `AlleleKey` = upper-case, `HLA-` prefix and the characters `* : _ -` removed (`HLA-A*02:01`, `HLA-A02:01` -> `A0201`; `DRB1_0101` -> `DRB10101`; `HLA-DPA10103-DPB10201` -> `DPA10103DPB10201`). Both spellings of S4 collapse to one key; machine-checked by the oracle on the full vendor tables: the 5,628 class II names give 5,628 distinct keys (0 collisions); the 12,651 class I input names give 11,274 distinct keys (the 1,377 merged are the `HLA-A0201`/`HLA-A02:01` synonym pairs) and every key has exactly one print name (0 collisions).
6. **ASSUMPTION F6: calibration set is supplied by the caller** (both answers known = the caller ran the vendor tool on a sample); the library never fabricates one.
7. **ASSUMPTION P1: footer integrity check.** A footer whose `Number of peptides` differs from the rows of its block is treated as a truncated/corrupt output (exception). The vendor documents the footer but not this check; confirmed consistent for all vendor files (S3 pt 11: 946/946, 10/10 x 3). Missing footer (truncated file) is tolerated.
8. **ASSUMPTION P2: the version policy.** Accept `4.1*` for NetMHCpan and `4.0*` for NetMHCIIpan; any other version (4.2x, 4.3x, 3.x) is rejected unless the caller opts in, because only 4.1b (real files) and 4.1/4.0 (service pages) were verified. mhctools says 4.2 output is identical to 4.1 (S8 pt 7), unverified.
9. **ASSUMPTION W1: NetMHCIIpan-4.0 command line** (`-f file -inptype 1 -a ... -length N -BA -tdir D`) rests on a single rank-3 source (mhctools, run against the real binary); the vendor publishes no standalone IIpan text for these flags (package not obtainable). The caller can override by supplying extra arguments; the class II output layout is verified only on the service-page example.
10. **ASSUMPTION W2: writer is stricter than the tool.** The tool converts unknown symbols to `X` and drops non-letters; the writer **rejects** anything outside `ACDEFGHIKLMNPQRSTVWYX` (upper-case) so a silently altered peptide cannot be scored. FASTA ids are restricted to `[A-Za-z0-9_.-]` (the vendor rewrites other characters, S3 pt 7).
11. **ASSUMPTION W3: batching limits.** Default `MaxPeptidesPerFile = 10,000` (mhctools default, S8 pt 6) and `MaxAllelesPerCommand = 20` (the web limit; the standalone limit is not documented).
12. **ASSUMPTION C1: context encoding (`PEPTIDECONT`, class II) is out of scope** and throws `NotSupportedException`; documented in S2 but its column semantics for the standalone are not verified.
13. **ASSUMPTION O1: DP/DQ printed names** are used verbatim (no mapping rule can be sourced); matching is by `AlleleKey`.

---

## Recommendations for Test Coverage

(IDs match `tests/TestSpecs/NEO-EXTERNAL-001.md`.)

1. **MUST (parse, banner/version):** `# NetMHCpan version 4.1b` -> (`NetMHCpan`, `4.1b`), `4.1`, `# NetMHCIIpan version 4.0` -> (`NetMHCIIpan`, `4.0`); no banner -> `null` (never guessed) - Evidence: S3 pt 4, S1 pt 7, S2 pt 6, S4 `data/version`.
2. **MUST (class I EL rows):** `I-pep-EL` row values and footer - Evidence: S3 pt 5, 9.
3. **MUST (class I EL+BA):** `I-pep-ELBA` `Score_BA 0.804144`, `%Rank_BA 0.095`, `Aff(nM) 8.32`; row 2 `32932.71` - Evidence: S3 pt 6.
4. **MUST (FASTA rows, deletions/insertions, Identity opaque):** `I-fsa-EL-12rows` - Evidence: S3 pt 7, 8.
5. **MUST (BindLevel):** `I-fsa-EL-bindlevels`, class I two-token and class II one-token - Evidence: S3 pt 11, S2 pt 6.
6. **MUST (rank spelling):** `Rnk_EL` header gives `RankEl 0.259` - Evidence: S1 pt 7.
7. **MUST (class II rows):** `II-web-example` all 12 rows - Evidence: S2 pt 6, 7.
8. **MUST (Pos 1-based):** `StartIndex = Pos - 1` equals the 0-based index of the peptide in the published source sequence for all rows of both web examples; `file_facts` 946/946 - Evidence: S1 pt 9, S2 pt 8, S3 pt 11, S8 pt 1-2.
9. **MUST (rank unavailable):** `I-pep-userMHC` rank -99.900 -> `RankEl = null` - Evidence: S3 pt 10.
10. **MUST (writer):** vendor 10-peptide example file text; vendor FASTA example; rejection rules - Evidence: S1 pt 1, S3 pt 3, S2 pt 2.
11. **MUST (command builder):** the five vendor `comm` lines reproduced token-for-token for the matching options - Evidence: S3 pt 1-2.
12. **MUST (allele names):** class I rule over the vendor sample, class II names - Evidence: S4.
13. **MUST (attestation):** run refuses without a true attestation; the runner is never invoked - Evidence: S6.
14. **MUST (no web path):** executable given as a URL is rejected; public API has no `Uri`/`HttpClient` - Evidence: ROADMAP NEO-EXTERNAL-001 part 3, S9 pt 3, S6.
15. **MUST (funnel calibration):** cases A, B, C, D - Evidence: hand computations above.
16. **MUST (funnel run):** vendor receives exactly the forwarded set; zero forwarded -> no call; strict `<` binder rule; class II cut-off 10 - Evidence: S5 pt 2, hand computation.
17. **SHOULD:** multi-block parse (S8 pt 3), v4.0 `-BA` class II layout (S8 pt 2), error output (S8 pt 4), footer mismatch (ASSUMPTION P1), version policy (P2), batching (W3), CRLF input, 946-row throughput, per-allele recall report, `ScoreAll` cross-check with missed-binder count.
18. **COULD:** `[RequiresExternalTool]` test that runs the caller's own `netMHCpan` on the vendor test directory and compares with the vendor outputs (hand-off package); `EstimatePredictionCount`; 4.2 layout when a vendor file becomes available.

---

## LIMITATIONS.md proposal (text to add after implementation)

> **NEO-EXTERNAL-001 (external MHC predictors).** The library embeds none of the vendor models (NetMHCpan-4.1, NetMHCIIpan-4.0 are proprietary, academic licence). It talks only to a copy the caller installed and attested, through a local process; there is no web-service path. No vendor binary was available in the review: the parser is tested against vendor-published example outputs (NetMHCpan 4.1b standalone files; the service-page examples of NetMHCpan-4.1 and NetMHCIIpan-4.0), the writer against vendor-published input examples and command lines. The NetMHCIIpan-4.0 standalone command line and output layout rest on the service-page example and one third-party wrapper (mhctools). Versions other than 4.1x / 4.0x are rejected by default. The funnel's pre-filter is a heuristic calibrated on a caller-supplied set where both answers are known; the library reports achieved recall (global, per model, per allele) but guarantees none on unseen data. The vendor licence (academic, internal research, no commercialisation, benchmark publication needs consent) is the caller's responsibility. Research-grade, alpha, not for clinical or diagnostic use.

---

## Unreachable / not opened

* NetMHCpan-4.1b / NetMHCIIpan-4.0 executables and READMEs: academic-licence e-mail form (only the form was read; not submitted, privacy rule 0.5).
* NetMHCIIpan-4.0 standalone output text and test directory: not published beside the page (its `data.tar.gz` has no `test/` directory; members checked: `comm` is a model-build script).
* OUP page of the NAR paper (HTTP 403); the PMC copy was used. Supplementary material of both papers: not opened.
* pVACtools GitHub tree / test fixtures: `api.github.com` refused; `raw.githubusercontent.com` paths unknown; the PyPI wheel carries no tests.
* europepmc.org / ncbi.nlm.nih.gov: blocked per brief, not tried.

---

## References

1. Reynisson B, Alvarez B, Paul S, Peters B, Nielsen M (2020). NetMHCpan-4.1 and NetMHCIIpan-4.0: improved predictions of MHC antigen presentation by concurrent motif deconvolution and integration of MS MHC eluted ligand data. Nucleic Acids Res 48(W1):W449-W454. https://doi.org/10.1093/nar/gkaa379 (PMC: https://pmc.ncbi.nlm.nih.gov/articles/PMC7319546/)
2. Jurtz V, Paul S, Andreatta M, Marcatili P, Peters B, Nielsen M (2017). NetMHCpan-4.0: improved peptide-MHC class I interaction predictions integrating eluted ligand and peptide binding affinity data. J Immunol 199(9):3360-3368. https://doi.org/10.4049/jimmunol.1700893 (PMC: https://pmc.ncbi.nlm.nih.gov/articles/PMC5679736/)
3. Reynisson B, Barra C, Kaabinejadian S, Hildebrand WH, Peters B, Nielsen M (2020). Improved prediction of MHC II antigen presentation through integration and motif deconvolution of mass spectrometry MHC eluted ligand data. J Proteome Res 19(6):2304-2315. https://doi.org/10.1021/acs.jproteome.9b00874 (cited by S2; abstract only, not opened as full text)
4. DTU Health Tech. NetMHCpan-4.1 server, https://services.healthtech.dtu.dk/services/NetMHCpan-4.1/ (incl. `test.tar.gz`, `data.tar.gz`, `peptide.example.php`).
5. DTU Health Tech. NetMHCIIpan-4.0 server, https://services.healthtech.dtu.dk/services/NetMHCIIpan-4.0/ (incl. `data.tar.gz`, `peptide.example.php`, `peptide_cont.example.php`).
6. DTU Health Tech. Academic software licence agreements (read-only): https://services.healthtech.dtu.dk/cgi-bin/sw_request?software=netMHCpan&version=4.1&packageversion=4.1b&platform=Linux
7. openvax/mhctools 4.38.1 (Apache-2.0). https://pypi.org/project/mhctools/4.38.1/ ; source https://github.com/openvax/mhctools
8. pVACtools 7.1.7 (BSD-3-Clause-Clear). https://pypi.org/project/pvactools/7.1.7/ ; Hundal J et al. (2020) pVACtools. Cancer Immunol Res 8(3):409-420. https://doi.org/10.1158/2326-6066.CIR-19-0401
9. Repo: MHC-WEIGHTS-001 and ONCO-MHC-001 Evidence (open MHCflurry path, percentile-rank tables).

---

## Change History

- **2026-12-23**: Initial documentation (U1/U2, batch B31).
