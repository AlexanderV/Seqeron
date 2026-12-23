# Evidence Artifact: NEO-STABILITY-001

**Test Unit ID:** NEO-STABILITY-001
**Algorithm:** pMHC-I complex stability (half-life) - published conventions of NetMHCstab / NetMHCstabpan, adapter for the caller-installed NetMHCstabpan executable, training-table reader
**Gap item:** 49 (docs/NEOANTIGEN_VACCINE_GAP_ANALYSIS.md) - "pMHC complex stability"
**Date Collected:** 2026-12-23
**Status of results:** research-grade, alpha, not for clinical or diagnostic use.

---

## 0. Feasibility verdict (what is and is not implementable with redistributable material)

| Candidate | Verdict | Reason (source section) |
|---|---|---|
| Faithful NetMHCstabpan / NetMHCstab ANN weights inside the library | **BLOCKED (proprietary)** | Weights ship only in the academic-licence package (registration form with name/e-mail; licence forbids redistribution, derivative works, and any commercialisation - source S5). Not embedded, not retrained-and-passed-off. |
| Calling the real tool | **Adapter (caller-installed)** | Same pattern as NEO-EXTERNAL-001: command-line builder + output parser, the user installs `netMHCstabpan` under their own licence (S5, S6, S7). |
| Published, fully specified arithmetic of the method | **Implementable and verified** | Target transform `s = 2^(-t0/th)`, `t0 = 1 h` (S1); verified against five (Prediction, Thalf) pairs printed by the real tool (oracle, section Datasets D2). Stability-vs-affinity weighted average (S1). Rank thresholds 0.5 / 2 (S4, S6). |
| %Rank against "200 000 random natural peptides" | **Implementable with a caller-supplied background** | The definition is published; the actual background/threshold files (`data/threshold/*.thr`, one per pseudo-sequence) are part of the DTU download and are not committed (S2). |
| BIMAS / Parker 1994 half-time of dissociation (HLA-A2) | **Already in the repo (ONCO-MHC-001, `PredictBindingHalfLifeBimas`); coefficient table unobtainable** | Parker 1994 full text 403 (journals.aai.org / jimmunol.org via Cloudflare), BIMAS server defunct and `web.archive.org` blocked by the egress policy this session (section "Unreachable"). The earlier ONCO-MHC-001 review reached the same conclusion; NEO-STABILITY-001 **does not duplicate or wrap it** (its output unit is BIMAS "arbitrary units", not hours - see ASSUMPTION A3). |
| An open stability model trained by us on the published data (Stability.txt) | **Not done** | (a) Not "the published algorithm": the NetMHCstabpan hyper-parameters (hidden size 40/50/60, ensemble size, encoding choice per allele) are not fully stated (S1); (b) Stability.txt carries no licence statement (S3) so it is not committed and a model derived from it cannot be shipped by assumption. Declared LIMITATION (text in section 6). |
| Open third-party stability predictor with obtainable weights | **None found** | WebSearch (standard + extended) found only wrappers of NetMHCstabpan (mhctools, pVACtools) and a research repo that trains on Stability.txt (roose1244/pmhc-uncertainty, no licence statement, not used). |

Design consequence: the unit is **(i) verified published conventions + (ii) executable adapter + (iii) training-table reader**; the proprietary model is never embedded.

---

## Online Sources

### S1 - Rasmussen et al. (2016), J Immunol 197(4):1517-1524, "Pan-specific prediction of peptide-MHC Class I complex stability, a correlate of T cell immunogenicity"

**URL:** https://pmc.ncbi.nlm.nih.gov/articles/PMC4976001 (author manuscript; DOI 10.4049/jimmunol.1600582; PMID 27402703)
**Retrieved by:** WebSearch "NetMHCstabpan Rasmussen 2016 J Immunol ..." -> WebFetch of the PMC page (two prompts, text quoted below is as returned; the fetch tool truncates quotes to 125 chars).
**Accessed:** 2026-12-23
**Authority rank:** 1 (primary paper)

**Key Extracted Points:**

1. **Assay / unit:** stability measured by a "scintillation proximity based peptide-MHC-I dissociation assay"; "The reported half-life of pMHC-I complexes is the geometric mean of the half-life from two independent experiments." Half-life is in **hours** at 37 degC ("using a half-life threshold at 37oC of 2 hours").
2. **Target transform:** "Prior to ANN training, half-life values were transformed to a value between 0 and 1": **s = 2^(-t0/th)** "where s is the transformed value, th is the measured pMHC-I complex half-life (in hours)" and "t0 is a threshold value that is fitted ..."; "we therefore probed different global rescaling thresholds in the range 0.5h to 2h"; "Moving forward, we therefore selected the global rescaling threshold with the highest performance (t0=1h, PCC=0.676)"; "using a rescaling factor t0=1 hours for the stability network". Non-binding decoys were assigned a stability value of 0 hours.
3. **Training data:** "a data set of 28,166 9-mer measurements covering 75 HLA molecules", "enriched with 1000 random natural 9mer peptides for each allele".
4. **Architecture (partial):** feed-forward ANN; "Blosum50 encoding with a normalization factor of 5 or sparse encoded"; "40, 50 or 60 neurons in the hidden layer"; MHC pseudo-sequence of polymorphic contact residues; five-fold cross-validation. Ensemble size **not stated** -> model not reproducible from the paper.
5. **Non-9-mers:** "Predictions for non-9-mer peptides are made using the approximation method" of Lundegaard 2008; the DTU page repeats "all non 9mer predictions are made using approximations", 8-14-mers supported.
6. **Classification thresholds in the paper:** stable/unstable at "a half-life threshold at 37oC of 2 hours" (data sets, ligand/epitope analysis); balanced sets "binders and non-binders using a threshold of a stability half-life of 1 hour" (affinity: 500 nM).
7. **Integration with affinity:** "We applied a simple weighted average between affinity and stability-based predictions"; "a ratio of affinity-based and stability-based predictions of 0.9:0.1 and 0.8:0.2 was consistently found to be optimal" (unbalanced models: ligands/epitopes); balanced 0.7:0.3 / 0.6:0.4; the server default is 0.8:0.2 (user-changeable); the combined percentile rank is "estimated from the harmonic mean of the stability and affinity rank values".
8. **Server output:** "each row contains the peptide, the predicted stability score, converted half-life in hours and a percentile rank score". The paper text does not define the %Rank beyond this (the "200 000 random natural peptides" definition is on the DTU page, S2).
9. **Data availability:** the stability measurements are **not** in IEDB in this paper (IEDB is cited for affinity/epitopes only); they are on the DTU supplementary page (S3).

### S2 - DTU Health Tech, NetMHCstabpan 1.0 service page (tool documentation) and its downloads

**URL:** https://services.healthtech.dtu.dk/services/NetMHCstabpan-1.0/ (also `4-Abstract.php`, `2-Instructions.php`, `counts.xls`, `data.tar.gz`, `B0702.txt`, `MHC_allele_names.txt`)
**Retrieved by:** `curl` with the proxy CA (HTTP 200), HTML stripped locally.
**Accessed:** 2026-12-23
**Authority rank:** 2 (official tool documentation)

**Key Extracted Points:**

1. "NetMHCstabpan server predicts binding stability of peptides to any known MHC molecule using artificial neural networks (ANNs). The method is trained on more than 25,000 quantitative stability data covering 75 different HLA molecules."
2. "Predictions can be made for 8-14 mer peptides. Note, that all non 9mer predictions are made using approximations."
3. "The prediction values are given in half life time in hours values and as %-Rank to a set of 200.000 random natural peptides."
4. Input: FASTA or PEPTIDE format (peptides of equal length); alphabet "A C D E F G H I K L M N P Q R S T V W Y and X (unknown)", "All the other symbols will be converted to X"; sequences "shorter than 15 or longer than 10000 amino acids will be ignored" (FASTA); web limit "not more than 10 sequences in total". Options: affinity (netMHCpan-2.8) can be included with a weight.
5. `counts.xls` ("Training data table"): per-allotype data point counts (e.g. HLA-A02:01 1023). **Cross-checked** against Stability.txt: all 75 alleles equal (oracle, D4).
6. `data.tar.gz` (standalone data, 6.8 MB, 2126 entries: BLOSUM matrices, `training.pseudo`, `MHC_pseudo.dat`, 2115 `threshold/*.thr`, `syn/synaps` 17.9 MB): inspected only to learn the file structure. A `.thr` file is a two-column-plus lookup `percent_rank  example_peptide  score_threshold` (rows 0.01 ... 95; score 0.425 at rank 0.01 falling to 0.000 at rank >= 80), i.e. **%Rank is the upper-tail fraction of random-peptide scores: lower rank = more stable**. The files are not committed (no licence stated; part of an academic-licence tool).
7. The page offers no licence text; the executable package is gated by a registration form (S5).

### S3 - Stability.txt, the published NetMHCstabpan training set

**URL:** https://services.healthtech.dtu.dk/suppl/immunology/NetMHCstabpan-1.0/Stability.txt (additional-material page of the same folder: "Additional data from publication ... In the format HLA Pep Thalf")
**Retrieved by:** `curl` (HTTP 200, 799 880 bytes, Last-Modified 2024-06-05); the pointer was found through the README of a third-party repository (roose1244/pmhc-uncertainty, WebFetch; used only as a pointer, not as a source of numbers).
**Accessed:** 2026-12-23
**Authority rank:** 1 (the paper's own supplementary data)

**Key Extracted Points (recomputed by the oracle, not taken from a secondary source):**

1. Header `HLA<TAB>Pep<TAB>Thalf`, then whitespace-separated rows, e.g. `HLA-A*02:01 VTTEVAFGL 1.80`. 28 166 rows, **75 alleles**, **5 633 unique peptides**, all 9-mers - identical to the paper's "28,166 9-mer measurements covering 75 HLA molecules" (S1.3).
2. Half-lives in hours; 5 679 rows are exactly `0.00`, 443 rows equal `0.10`, smallest positive value 0.05, maximum 256.7.
3. sha256 `5f2c6e82d198705a66974b4e42a0ed1412124c4b1e8f7033c7cd43bbdac07f67`.
4. **No licence statement** on the page or file -> **not committed**; the oracle stores aggregates + the checksum only and fetches the file at run time.

### S4 - openvax/mhctools 4.38.1 (Apache-2.0): `mhctools/parsing.py::parse_netmhcstabpan`, `netmhcstabpan.py`, `tests/test_netmhc_stabpan.py`

**URL:** https://github.com/openvax/mhctools (sdist from PyPI, https://pypi.org/project/mhctools/4.38.1/, `pip download mhctools==4.38.1 --no-binary :all:`; raw files via raw.githubusercontent.com)
**Retrieved by:** PyPI sdist + raw GitHub; the parser was also executed (`pip install mhctools==4.38.1`).
**Accessed:** 2026-12-23
**Authority rank:** 3 (reference wrapper, upstream-tested against the real binary)

**Key Extracted Points:**

1. Output of `netMHCstabpan` (verbatim docstring): banner `# NetMHCstabpan version 1.0`; `# Input is in PEPTIDE format`; `HLA-A02:01 : Distance to traning data  0.000 (using nearest neighbor HLA-A02:01)` (sic, "traning"); `# Rank Threshold for Strong binding peptides   0.500`; `# Rank Threshold for Weak binding peptides   2.000`; a 100-dash line; header ` pos HLA peptide Identity Prediction Thalf(h) %Rank_Stab BindLevel`; data row `0  HLA-A*02:01   AAAAAAAAAA   PEPLIST   0.075   0.27   19.00`; a dash line; `Protein PEPLIST. Allele HLA-A*02:01. Number of high binders 0. Number of weak binders 0. Number of peptides 1`.
2. Column indices after whitespace split: 0 pos, 1 HLA, 2 peptide, 3 Identity (sequence name), 4 Prediction, 5 Thalf(h), 6 %Rank_Stab. "NetMHCstabpan already reports 0-based positions (0, 1, 2, ... in FASTA mode and 0 in peptide mode)". Data rows are recognised by an integer first field after the first `---` line; `#`/blank/header lines skipped. An unknown allele makes the tool print `... cannot be found in hla_pseudo list` -> `ValueError("NetMHCstabpan failed - ...")`.
3. **Command line** (class `NetMHCstabpan`): `program_name="netMHCstabpan"`, `supported_alleles_flag="-listMHC"`, `input_file_flag="-f"`, `length_flag="-l"`, `allele_flag="-a"`, peptide-list mode flag `-p`; command assembled as `[prog, -p, -a <alleles comma separated>, -l <len>, ..extra.., -f <file>]`; peptides of different lengths are grouped by length (one command per length); a peptide input file has one peptide per line.
4. `Thalf(h)` is a duration in hours and must never be stored as an IC50; a `0.00` half-life is a real reading (zero), not missing.
5. **Real-tool reference values** (test suite, HLA-A*02:01, "known values of netMHCstabpan web server", tolerance 0.01): ALDKNLHQL 4.6393, ALHEEVVCV 10.6011, ALPPTVYEV 11.8201, AVLGSFSYV 4.6722, EMASVLFKA 1.8404 (hours). These need the licensed tool -> hand-off test (see TestSpec C-tier / hand-off).

### S5 - DTU academic software licence, netMHCstabpan 1.0b (Linux)

**URL:** https://services.healthtech.dtu.dk/cgi-bin/sw_request?software=netMHCstabpan&version=1.0&packageversion=1.0b&platform=Linux (page fetched with GET only; **the form was not submitted** - it requires a name and an e-mail address, which this review never supplies; privacy rule 0.5)
**Accessed:** 2026-12-23
**Authority rank:** 2 (vendor licence text)

**Key Extracted Points:** licence for "personal and internal use in research only at one Site", "free of charge" for publicly funded academic institutions; users agree "to not give the program to third parties or grant licenses on software, which include the Software, alone or integrated into other software"; no modification, no reverse engineering, no redistribution; "Any use of the software which results in any form of commercialization is not allowed"; no publication of benchmark results without DTU consent; others must contact the DTU software package manager for a commercial licence. => the library can only **call** a caller-installed copy; embedding, bundling or re-deriving weights is excluded; the XML docs must say that the licence is the caller's.

### S6 - griffithlab/pVACtools `pvactools/lib/netmhc_stab.py` (BSD-3-Clause-Clear; PyPI pvactools 7.1.7)

**URL:** https://raw.githubusercontent.com/griffithlab/pVACtools/master/pvactools/lib/netmhc_stab.py
**Retrieved by:** raw.githubusercontent.com; `pip download pvactools --no-deps` (7.1.1 wheel resolved by pip; latest on PyPI 7.1.7).
**Accessed:** 2026-12-23
**Authority rank:** 3 (reference use of the tool in a neoantigen pipeline)

**Key Extracted Points:**

1. pVACtools class `NetMHCStab` queries the **NetMHCstabpan** 1.0 web service (not the 2014 NetMHCstab) and adds columns `Predicted Stability`, `Half Life`, `Stability Rank`, `NetMHCstab allele`.
2. Allele names for the service: `allele.replace('*','')` (HLA-A*02:01 -> HLA-A02:01); alleles absent from the tool are detected via the message `cannot be found in hla_pseudo list` and reported as `NA`.
3. Request parameters: `thrs=0.5`, `thrw=2` (strong / weak %Rank thresholds), `incaff=0` (affinity not included), `waff=0.8`, `len`, `allele`.
4. Parsing: rows split on spaces; `data[3]` identity, `data[4]` prediction, `data[5]` half-life (hours), `data[6]` %Rank (matches S4). Failure markers: `Failed run`, `Problematic input:`, `Configuration error`, `status: rejected` (server queue), `Cannot open file`. The "Distance to training data" line gives the nearest-neighbour allele used when the requested allele has no training data (`HLA : Distance to trai?ning data  d  ... nearest neighbor X`); pVACtools prints "substituted" when d != 0.000.
5. Epitope length is passed per call (`len`); a record is produced per (allele, length).

### S7 - Jorgensen et al. (2014), Immunology 141(1):18-26, "NetMHCstab - predicting stability of peptide-MHC-I complexes; impacts for cytotoxic T lymphocyte epitope discovery"

**URL:** abstract only, via WebSearch result snippets (orbit.dtu.dk 403, researchprofiles.ku.dk listing; DOI 10.1111/imm.12160). Full text not opened.
**Accessed:** 2026-12-23
**Authority rank:** 1 (primary paper) - **abstract-level only**
**Key Extracted Points (from the search results' abstract text):** NN predictors of pMHC-I half-life trained on 5 509 stability measurements for 10 HLA class I molecules; combining stability with NetMHCcons affinity improves T-cell epitope/ligand identification; N-terminal anchor positions (P2, P3) matter for stability. The DTU NetMHCstab 1.0 page (https://services.healthtech.dtu.dk/services/NetMHCstab-1.0/, opened) states **"Unfortunately, this service is discontinued."** -> only NetMHCstabpan is supported; no formula is taken from this paper.

### S8 - BIMAS / Parker et al. (1994) - cited, **not re-opened**

Parker KC, Bednarek MA, Coligan JE (1994) J Immunol 152(1):163-175 (DOI 10.4049/jimmunol.152.1.163): HLA-A2 coefficient table (180 values) measuring "rate of dissociation of beta2m" (abstract via WebSearch snippets only, this session). The product rule and its provenance are already on record in `docs/Evidence/ONCO-MHC-001-Evidence.md` (BIMAS documentation archived copy retrieved 2026-06-25). **This session** the full text (jimmunol.org / journals.aai.org: HTTP 403) and the BIMAS pages (web.archive.org: "Blocked by egress policy") were unreachable, so no number from them is used here.

---

## Unreachable / not opened (never cited)

| Item | Tried | Result |
|---|---|---|
| Parker 1994 full text / coefficient table | `curl` www.jimmunol.org (.full.pdf, two URL forms), journals.aai.org (article + article-pdf), doi.org | 403 (Cloudflare) / 1.4 KB stub |
| BIMAS pages and coefficient viewer | web.archive.org (3 URL forms) | "Blocked by egress policy" / connection reset |
| Jorgensen 2014 full text, Harndahl 2012 | WebFetch orbit.dtu.dk (403), PMC4341823 (reCAPTCHA page) | abstract-level snippets only |
| NetMHCstabpan executable, its README, real output with a `BindLevel` marker | needs the registration form (name + e-mail) - not submitted by rule | not obtained -> ASSUMPTION A2; hand-off package |
| NetMHCstab 1.0 (2014) executable / output format | service discontinued | not supported |
| IEDB / Europe PMC / NCBI pages | blocked by policy | not used |

---

## Documented Corner Cases and Failure Modes

### From Rasmussen 2016 / DTU documentation
1. **Zero half-life is a valid value:** non-binders are assigned 0 h (S1.2); in the training table 5 679 of 28 166 rows are exactly 0.00 (S3.2) -> `s(0)=0`, and the inverse of 0 is 0 h.
2. **Assay floor 0.1 h:** 443 rows are 0.10, smallest positive value 0.05 (S3.2) -> half-lives below ~0.1 h are not resolved; do not over-interpret.
3. **Non-9-mer predictions are approximations** (S1.5, S2.2); lengths 8-14 only.
4. **Unknown allele / training-data distance:** tool substitutes the nearest training allele and reports the distance (S4.1, S6.4); distance != 0 must be surfaced to the caller.
5. **Non-standard residues:** converted to X by the tool (S2.4).
6. **Unknown-allele error text** `cannot be found in hla_pseudo list` (S4.2, S6.4).
7. **Queue/server errors** `Failed run`, `Problematic input:`, `Configuration error` (S6.4) apply to the web service; the standalone prints `Error...` lines (S4.2).

---

## Test Datasets (all committed data are small; provenance below)

### D1 - stability_transform.jsonl.gz (33 rows)
`s = 2^(-t0/th)` and `th = -t0/log2(s)` for t0 in {0.5, 1, 2}, th in {0, 0.05, 0.1, 0.27, 0.5, 1, 2, 4.6393, 10, 50, 256.7} computed with Python `math` (closed form of S1.2; independent of C#). Generator: `tools/review/oracles/B31/neo_stability_oracle.py`.

### D2 - stability_tool_consistency.jsonl.gz (5 rows) - **the independent check of the transform against the real tool**
(Prediction, Thalf(h)) printed by NetMHCstabpan 1.0 (quoted in mhctools docstring/tests, S4): (0.075, 0.27), (0.226, 0.47), (0.210, 0.44), (0.171, 0.39), (0.000, 0.00). With t0 = 1 h: 1/(-log2 0.075) = 0.2676 -> 0.27; 0.226 -> 0.4661 -> 0.47; 0.210 -> 0.4441 -> 0.44; 0.171 -> 0.3925 -> 0.39; 0 -> 0. All five reported values lie inside the interval implied by the 3-decimal rounding of the printed Prediction (+/-0.005 for the 2-decimal Thalf). This confirms **t0 = 1 h and the base-2 form in the shipped tool**.

### D3 - stability_rank_cases.jsonl.gz (9 rows)
Seeded (random.Random(31)) synthetic background of 200 half-lives (40% exact zeros, rest log-normal, 2 decimals) stored in each row, with `percentRank = 100 * #{b >= q} / N` (upper-tail fraction, ties inclusive). Concept from S2.3 + the `.thr` structure (S2.6). Tie convention is ASSUMPTION A4.

### D4 - netmhcstabpan_output_parse.jsonl.gz (4 rows) and stability_dataset_stats.jsonl.gz (1 row)
D4a: four stdout fixtures (peptide-mode full output, FASTA-mode three rows, zero half-life, unknown-allele error) taken from the mhctools docstring/tests (Apache-2.0, S4) and the records produced by `mhctools 4.38.1` `parse_netmhcstabpan` (reference parser). D4b: aggregates of Stability.txt (S3) and the counts.xls cross-check (75/75 alleles equal).

### Hand computations (written out)
* `StabilityScore(1 h, t0=1) = 2^-1 = 0.5`; `(2 h) = 2^-0.5 = 0.70710678`; `(0.5 h) = 2^-2 = 0.25`; `(inf) = 1`; `(0) = 0`.
* Inverse: `s = 0.5 -> 1 h`; `s = 0.25 -> 0.5 h`.
* Weighted average (S1.7, ASSUMPTION A5): affinity score 0.6, stability score 0.2, weights 0.8:0.2 -> `0.8*0.6 + 0.2*0.2 = 0.52`.
* Harmonic mean of ranks (S1.7, ASSUMPTION A6): ranks 2 and 8 -> `2*2*8/(2+8) = 3.2`.
* Rank (D3-independent toy): background {0,0,1,2,4}; q=1 -> 3/5 = 60 %; q=0 -> 100 %; q=5 -> 0 %.

---

## Assumptions

1. **ASSUMPTION A1: stable/unstable cut-off is caller data, not a library constant** - the paper uses 2 h (ligand/epitope analyses) and 1 h (balanced sets) for different purposes (S1.6); no single "stable" threshold is mandated, so `ClassifyStability(halfLife, thresholdHours)` takes the threshold explicitly, with the two paper values exposed as named constants.
2. **ASSUMPTION A2: exact literal of the `BindLevel` column** - the header advertises `BindLevel` but no verbatim row with a marker was obtainable (real tool not run). The parser ignores any token after %Rank and derives Strong/Weak from %Rank vs the thresholds printed in the header (0.5 / 2.0 default, S4.1/S6.3).
3. **ASSUMPTION A3: BIMAS half-time is not converted to hours** - BIMAS values are "arbitrary units" per the existing XML doc; Parker 1994 measured times in the lab, but the unit of the BIMAS product could not be re-verified (S8). NEO-STABILITY-001 does not wrap `PredictBindingHalfLifeBimas`.
4. **ASSUMPTION A4: %Rank tie convention** - `rank = 100 * #{background >= q} / N` (a peptide equal to a background value counts as "at least as stable"); the DTU tool interpolates over stored percentile thresholds (S2.6) and its exact tie/interpolation rule is closed. Consequence: caller-supplied background gives the published *concept*, not bit-identity with DTU ranks.
5. **ASSUMPTION A5: what the 0.8:0.2 "weighted average" averages** - the paper says "weighted average between affinity and stability-based predictions" (S1.7); implemented on the two [0,1] network scores (NetMHCpan-2.8 affinity score 1 - log_50000(IC50) and the stability score). Not verifiable without the closed code; COULD-tier.
6. **ASSUMPTION A6: unweighted harmonic mean** - "estimated from the harmonic mean of the stability and affinity rank values" (S1.7) read as the plain two-term harmonic mean; COULD-tier.
7. **ASSUMPTION A7: allele CLI spelling** - the standalone `-a` argument is `HLA-A02:01` (no asterisk), inferred from the header line `HLA-A02:01 : Distance to ...` (S4.1), the pVACtools conversion (S6.2) and the mhctools command builder (S4.3); `-listMHC` provides the authoritative list at run time.
8. **ASSUMPTION A8: mixed-length input is split per length by the caller of the adapter** - the tool takes one `-l` per run (S4.3); the adapter groups peptides by length.

9. **ASSUMPTION A9: threshold boundary** - the 2 h / 1 h cut-offs are applied inclusively (`>=`); the paper does not state the boundary (S1.6).
10. **ASSUMPTION A10: peptide-mode row order** - one row per input peptide in input order with `pos` 0; the adapter matches by peptide string and consumes duplicates in order (S4.2; real output with several peptides not obtained).

---

## Recommendations for Test Coverage

1. **MUST Test:** `HalfLifeToStabilityScore` = 2^(-t0/th) on the D1 grid and hand values; th=0 -> 0; th=inf -> 1 - Evidence: S1.2, D1.
2. **MUST Test:** inverse round trip `StabilityScoreToHalfLife(score(th)) = th` (relative 1e-12), score 0 -> 0 h, score 1 -> +inf - Evidence: S1.2, D1.
3. **MUST Test:** the transform reproduces all five (Prediction, Thalf) pairs printed by NetMHCstabpan 1.0 within rounding (interval of D2) - Evidence: S4.1/S4.5 via D2 (real-tool output).
4. **MUST Test:** %Rank = upper-tail fraction, monotone non-increasing in half-life, 0 for above-max, 100 for <=min, on D3 - Evidence: S2.3, S2.6 (+A4 for ties).
5. **MUST Test:** `ParseNetMhcStabPanOutput` returns exactly the records of the reference parser on the four D4a fixtures (allele, peptide, 0-based offset, Thalf hours, %Rank, identity); zero half-life kept as 0; error text raises - Evidence: S4.
6. **MUST Test:** Strong/Weak classification from %Rank with thresholds 0.5 / 2.0 (inclusive upper bound), thresholds read from the header lines - Evidence: S4.1, S6.3 (A2 for the marker literal).
7. **MUST Test:** command-line builder yields `-p -a HLA-A02:01 -l 9 -f <file>` and allele conversion `HLA-A*02:01 -> HLA-A02:01` - Evidence: S4.3, S6.2 (A7).
8. **MUST Test:** the training-table reader parses the published format (`HLA<TAB>Pep<TAB>Thalf` header, whitespace rows), three published rows (VTTEVAFGL 1.80, FVRQCFNPM 0.10, FVRTLFQQM 0.10), and the committed statistics row agrees with the paper's counts (28 166 / 75) - Evidence: S3.
9. **MUST Test:** adapter delegation with an injected runner: peptide groups per length, parsed result per peptide in input order, missing peptide in output -> named error, nonzero distance to training data surfaced - Evidence: S4.3, S6.4.
10. **SHOULD Test:** argument validation (null/empty peptide list, length 7 or 15, non-standard residues -> X per tool rules or rejection, equal-length within a group, negative half-life, NaN, score outside [0,1], t0 <= 0) - Rationale: S2.2, S2.4 and general contract.
11. **SHOULD Test:** no `LimitationPolicy` guard is required - the executable-backed path returns the real tool's number (exact for that model); the shortfall is the absence of an embedded model, documented only (LIMITATIONS.md proposal below). If NEO-EXTERNAL-001 adds a common guard for caller-installed executables, this path follows it - Rationale: consistency with NEO-EXTERNAL-001, decided by the lead.
12. **SHOULD Test:** parser tolerance: CRLF, extra blank lines, `#` comment lines, multiple allele blocks with several "Distance to training data" lines, rows with a trailing BindLevel token - Rationale: S4.2 (parser skips non-data lines).
13. **COULD Test:** `CombineAffinityStabilityScores` weighted average hand value (0.52), weights 0.8:0.2 default, w outside [0,1] rejected - Rationale: S1.7 (A5).
14. **COULD Test:** `CombineRanksHarmonic` hand value 3.2, zero rank -> 0 - Rationale: S1.7 (A6).
15. **COULD Test (hand-off):** with a licensed `netMHCstabpan` installed: HLA-A*02:01 ALDKNLHQL / ALHEEVVCV / ALPPTVYEV / AVLGSFSYV / EMASVLFKA -> 4.6393 / 10.6011 / 11.8201 / 4.6722 / 1.8404 h within 0.01 (S4.5). Marked `[Category("RequiresExternalTool")]`, skipped by the harness when the executable is absent (never silently - reported as Inconclusive with the reason).

---

## 6. LIMITATIONS.md proposal (text)

> **NEO-STABILITY-001 - trained NetMHCstab/NetMHCstabpan network.** Not done: the library does not contain or re-derive a pMHC stability network. Why: the NetMHCstabpan weights are proprietary and distributed only under the DTU academic licence (no redistribution, no derivative works, no commercial use), the 2014 NetMHCstab service is discontinued, the paper does not publish the ensemble/hyper-parameters needed to retrain it, and no openly licensed stability model exists. Use instead: install `netMHCstabpan` under your own licence and call `OncologyAnalyzer.PredictStabilityWithNetMhcStabPan`; the published transform, %Rank, thresholds and the training-table reader are provided and verified against the tool's own printed output. No runtime guard (the executable's own output is returned unchanged); for HLA-A2 a caller-supplied BIMAS matrix (ONCO-MHC-001) gives a relative half-time ranking in BIMAS units.

---

## References

1. Rasmussen M, Fenoy E, Harndahl M, Kristensen AB, Nielsen IK, Nielsen M, Buus S (2016). Pan-specific prediction of peptide-MHC class I complex stability, a correlate of T cell immunogenicity. J Immunol 197(4):1517-1524. https://doi.org/10.4049/jimmunol.1600582 ; https://pmc.ncbi.nlm.nih.gov/articles/PMC4976001
2. DTU Health Tech. NetMHCstabpan 1.0 service, instructions, abstract and downloads. https://services.healthtech.dtu.dk/services/NetMHCstabpan-1.0/
3. Rasmussen et al. (2016) supplementary data, Stability.txt. https://services.healthtech.dtu.dk/suppl/immunology/NetMHCstabpan-1.0/Stability.txt
4. openvax/mhctools 4.38.1 (Apache-2.0). https://github.com/openvax/mhctools ; https://pypi.org/project/mhctools/4.38.1/
5. DTU academic software licence, netMHCstabpan. https://services.healthtech.dtu.dk/cgi-bin/sw_request?software=netMHCstabpan&version=1.0&packageversion=1.0b&platform=Linux
6. Hundal J et al. pVACtools (BSD-3-Clause-Clear), `netmhc_stab.py`. https://github.com/griffithlab/pVACtools ; https://pypi.org/project/pvactools/
7. Jorgensen KW, Rasmussen M, Buus S, Nielsen M (2014). NetMHCstab - predicting stability of peptide-MHC-I complexes; impacts for cytotoxic T lymphocyte epitope discovery. Immunology 141(1):18-26. https://doi.org/10.1111/imm.12160 (abstract only)
8. Parker KC, Bednarek MA, Coligan JE (1994). Scheme for ranking potential HLA-A2 binding peptides based on independent binding of individual peptide side-chains. J Immunol 152(1):163-175. https://doi.org/10.4049/jimmunol.152.1.163 (not re-opened; see ONCO-MHC-001 Evidence)
9. Lundegaard C et al. (2008) approximation method for 8-, 10-, 11-mers, cited by S1 (not opened).

---

## Change History

- **2026-12-23**: Initial documentation (B31, U1/U2).
