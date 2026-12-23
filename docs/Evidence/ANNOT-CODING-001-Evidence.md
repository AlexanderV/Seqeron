# Evidence Artifact: ANNOT-CODING-001

**Test Unit ID:** ANNOT-CODING-001
**Algorithm:** Coding Potential Calculation (CPAT hexamer usage-bias score)
**Date Collected:** 2026-06-13

---

## Online Sources

### CPAT paper (Wang et al. 2013) — Nucleic Acids Research

**URL:** https://pmc.ncbi.nlm.nih.gov/articles/PMC3616698/
**Accessed:** 2026-06-13 (fetched with WebFetch; prompt asked for the hexamer usage-bias formula, log base, window step, averaging, and citation details)
**Authority rank:** 1 (peer-reviewed paper); the reference implementation it describes is rank 3.

**Key Extracted Points:**

1. **Hexamer usage bias feature:** CPAT measures the *"log-likelihood ratio to measure differential hexamer usage between coding and noncoding sequences."* Per-hexamer score is the logarithm of the ratio of in-frame hexamer frequencies under the coding model `F(hi)` and the noncoding model `F'(hi)`.
2. **Interpretation:** *"Hexamer score determines the relative degree of hexamer usage bias in a particular sequence. Positive values indicate a coding sequence, whereas negative values indicate a noncoding sequence."*
3. **Sequence-level score:** *"For a given hexamer sequence S = H1, H2, … , Hm"* the sequence score aggregates the individual per-hexamer log-likelihoods; the exact aggregation equation in the paper is rendered as an image (um3.jpg) and is not extractable as text — the precise form (sum divided by number of hexamers) was therefore taken from the reference implementation below.
4. **Prior work cited:** the hexamer coding measure references Fickett JW, Tung C-S (1992) "Assessment of protein coding measures," Nucleic Acids Res 20(24):6441–6450, DOI 10.1093/nar/20.24.6441.

### CPAT/lncScore reference implementation — FrameKmer.py (`kmer_ratio`, `word_generator`, `kmer_freq_file`)

**URL:** https://raw.githubusercontent.com/WGLab/lncScore/master/tools/cpmodule/FrameKmer.py
**Accessed:** 2026-06-13 (fetched verbatim with WebFetch and re-fetched via `curl` to read `word_generator`, `kmer_ratio`, `kmer_freq_file`, `all_possible_kmer`)
**Authority rank:** 3 (reference implementation; this file is the CPAT `cpmodule.FrameKmer` module reused by lncScore).

**Key Extracted Points:**

1. **In-frame window (`word_generator`):**
   ```python
   def word_generator(seq,word_size,step_size,frame=0):
       for i in xrange(frame,len(seq),step_size):
           word =  seq[i:i+word_size]
           if len(word) == word_size:
               yield word
   ```
   Start at `frame` (0), advance by `step_size`, keep only full-length words. CPAT uses `word_size = 6`, `step_size = 3` (in-frame hexamers on codon boundaries).
2. **Per-hexamer score and averaging (`kmer_ratio`, frame 0 branch):**
   ```python
   def kmer_ratio(seq,word_size,step_size,coding,noncoding):
       if len(seq) < word_size:
           return 0
       sum_of_log_ratio_0 = 0.0
       frame0_count=0.0
       for k in word_generator(seq=seq, word_size=word_size, step_size=step_size, frame=0):
           if (not coding.has_key(k)) or (not noncoding.has_key(k)):
               continue
           if coding[k]>0 and noncoding[k] >0:
               sum_of_log_ratio_0  +=  math.log( coding[k] / noncoding[k])
           elif coding[k]>0 and noncoding[k] == 0:
               sum_of_log_ratio_0 += 1
           elif coding[k] == 0 and noncoding[k] == 0:
               continue
           elif coding[k] == 0 and noncoding[k] >0 :
               sum_of_log_ratio_0 -= 1
           else:
               continue
           frame0_count += 1
       try:
           return sum_of_log_ratio_0/frame0_count
       except:
           return -1
   ```
   **(Corrected 2026-06-15 during ANNOT-CODING-001 validation:** the initial transcription
   omitted the `elif coding[k] == 0 and noncoding[k] == 0: continue` branch and trailing
   `else: continue`. Verified verbatim against the **canonical CPAT** repo `liguowang/cpat`
   `src/cpmodule/FrameKmer.py` (lines 95-96, fetched 2026-06-15) and the lncScore copy
   `WGLab/lncScore` `tools/cpmodule/FrameKmer.py` (lines 90-91). A both-zero in-both hexamer is
   `continue`d and **does NOT increment `frame0_count`** — skipped, not counted as 0.)
3. **Log base:** `math.log` is Python's natural logarithm (base e). Imports at top: `import math`.
4. **Missing-key handling:** a hexamer absent from either table is skipped (`continue`) and does not count toward `frame0_count`. Hexamers containing `N` are not in the tables (see point 6) so they are skipped.
5. **Empty / too-short input:** `len(seq) < word_size` returns 0; if no hexamer is scored, division by zero is caught and returns -1 (frame-0-only path); the public CPAT path returns `sum/count` for frame 0.
6. **Hexamer tables are raw counts (`kmer_freq_file`):** `count_table = Counter(word_generator(...))`; entries with `'N' in kmer` are skipped (`if 'N' in kmer: continue`). Values stored in the returned dict are integer counts. Therefore `kmer_ratio` divides whatever values the table holds — `coding[k] / noncoding[k]` — and the score is the mean of `ln(coding[k]/noncoding[k])`.

### EMBOSS tcode manual — Fickett (1982) TESTCODE (context / alternative measure)

**URL:** https://www.bioinformatics.nl/cgi-bin/emboss/help/tcode
**Accessed:** 2026-06-13 (via WebSearch result summarizing the EMBOSS tcode manual)
**Authority rank:** 3 (EMBOSS reference tool documentation), citing Fickett (1982) rank 1.

**Key Extracted Points:**

1. **Alternative coding measure:** Fickett JW (1982) "Recognition of protein coding regions in DNA sequences," Nucleic Acids Res 10(17):5303–5318. The EMBOSS `tcode` program implements the Fickett TESTCODE statistic using four position values and four composition values, combined as `MAX(A1,A2,A3)/MIN(A1,A2,A3) + 1` per position.
2. **Relevance:** documents that "coding potential" is a defined family of measures; CPAT's hexamer score and Fickett TESTCODE are distinct, both authoritative. The canonical method title in the Registry ("hexamer frequency bias") selects the CPAT hexamer score; TESTCODE is recorded as a related, not-implemented alternative.

---

## Documented Corner Cases and Failure Modes

### From FrameKmer.py (`kmer_ratio`)

1. **Sequence shorter than word size:** `if len(seq) < word_size: return 0`.
2. **No scorable hexamer:** all hexamers missing from a table → `frame0_count == 0` → division by zero is caught → reference returns -1 in the frame-0-only helper. (Implementation note: the C# port returns 0 here, matching the "no information" semantics of the empty/too-short case; see Assumptions.)
3. **Hexamer present in only one table:** skipped via the `has_key` guard (does not count).
4. **Coding>0, noncoding==0:** contributes +1 (pseudo-score, avoids division by zero / log of infinity).
5. **Coding==0, noncoding>0:** contributes −1 (pseudo-score).
6. **Coding==0, noncoding==0:** `continue` — the hexamer is skipped and **does NOT increment `frame0_count`** (it is not counted as a scored 0). Verified against canonical CPAT `liguowang/cpat` and lncScore (2026-06-15).

### From CPAT paper

1. **Sign convention:** positive score = coding, negative score = non-coding (a documented, testable invariant).

---

## Test Datasets

### Dataset: Hand-derived worked example (from `kmer_ratio` formula)

**Source:** Derived from FrameKmer.py `kmer_ratio` (Wang et al. 2013 reference implementation), https://raw.githubusercontent.com/WGLab/lncScore/master/tools/cpmodule/FrameKmer.py

| Parameter | Value |
|-----------|-------|
| Sequence | `ATGAAACCC` (length 9) |
| wordSize / stepSize | 6 / 3 |
| In-frame hexamers (frame 0) | i=0 `ATGAAA`, i=3 `AAACCC` (i=6 `CCC` length 3 < 6 → not yielded) |
| coding table | `{ATGAAA: 8, AAACCC: 2}` |
| noncoding table | `{ATGAAA: 2, AAACCC: 4}` |
| `ATGAAA` term | ln(8/2) = ln 4 = 1.3862943611198906 |
| `AAACCC` term | ln(2/4) = ln 0.5 = −0.6931471805599453 |
| sum | 0.6931471805599453 |
| count | 2 |
| **Expected score** | 0.6931471805599453 / 2 = **0.34657359027997264** |

### Dataset: Pseudo-score cases (from `kmer_ratio` branches)

**Source:** FrameKmer.py `kmer_ratio` elif branches, same URL.

| Parameter | Value |
|-----------|-------|
| coding-only hexamer | `ATGAAA`: coding=5, noncoding=0 → contributes +1 |
| noncoding-only hexamer | `ATGAAA`: coding=0, noncoding=5 → contributes −1 |
| single hexamer, count=1 | score = contribution / 1 = the contribution itself |

---

## Assumptions

1. **(Resolved 2026-11-25, F11 — now returns −1 as the reference.) ASSUMPTION: Empty-table / no-scorable-hexamer return value.** The reference `kmer_ratio` returns -1 when `frame0_count == 0` (a caught `ZeroDivisionError`), but only after the loop runs; this -1 is a degenerate signal, not a true score. The C# port returns **0** in this case, consistent with the documented `len(seq) < word_size → 0` branch (both mean "no hexamer information available"). Changing -1↔0 only affects inputs with zero scorable hexamers, where the score is meaningless either way. Recorded as an assumption because the two reference branches disagree on the sentinel; behavior is otherwise verbatim.
2. **ASSUMPTION: Table units (counts vs proportions).** `kmer_freq_file` stores raw counts; CPAT's distributed prebuilt tables are normalized proportions. `kmer_ratio` divides the stored values directly, so the implementation is agnostic to units as long as both tables use the **same** units (the difference is an additive constant `ln(Σcoding/Σnoncoding)` on the score). The contract documents this; tests use small explicit tables so the expected value is exact regardless.

---

## Recommendations for Test Coverage

1. **MUST Test:** Mean log-ratio on a multi-hexamer sequence equals the hand-derived value (0.34657359027997264 for the dataset above) — Evidence: FrameKmer.py `kmer_ratio` + worked derivation.
2. **MUST Test:** Coding-only hexamer contributes +1; noncoding-only contributes −1 — Evidence: `kmer_ratio` elif branches.
3. **MUST Test:** Sign invariant — coding-biased tables give a positive score, noncoding-biased give negative — Evidence: CPAT paper interpretation.
4. **MUST Test:** Sequence shorter than wordSize returns 0 — Evidence: `kmer_ratio` guard.
5. **MUST Test:** Hexamer missing from either table is skipped (not counted) — Evidence: `has_key` guard.
6. **SHOULD Test:** In-frame stepping (step 3) and full-length-word filter — only hexamers on codon boundaries are scored — Rationale: `word_generator` semantics.
7. **SHOULD Test:** Null sequence / null table → `ArgumentNullException`; non-positive wordSize/stepSize → `ArgumentOutOfRangeException` — Rationale: documented validation contract.
8. **COULD Test:** Score is unit-invariant — multiplying both tables by a constant within each table leaves per-hexamer ratios unchanged — Rationale: ASSUMPTION 2.

---

## References

1. Wang L, Park HJ, Dasari S, Wang S, Kocher J-P, Li W (2013). CPAT: Coding-Potential Assessment Tool using an alignment-free logistic regression model. Nucleic Acids Research 41(6):e74. https://doi.org/10.1093/nar/gkt006 (open-access copy: https://pmc.ncbi.nlm.nih.gov/articles/PMC3616698/)
2. CPAT / lncScore reference implementation, `cpmodule/FrameKmer.py` (`kmer_ratio`, `word_generator`, `kmer_freq_file`). https://github.com/WGLab/lncScore/blob/master/tools/cpmodule/FrameKmer.py (raw: https://raw.githubusercontent.com/WGLab/lncScore/master/tools/cpmodule/FrameKmer.py)
3. Fickett JW, Tung C-S (1992). Assessment of protein coding measures. Nucleic Acids Research 20(24):6441–6450. https://doi.org/10.1093/nar/20.24.6441
4. Fickett JW (1982). Recognition of protein coding regions in DNA sequences. Nucleic Acids Research 10(17):5303–5318. https://doi.org/10.1093/nar/10.17.5303 (EMBOSS tcode manual: https://www.bioinformatics.nl/cgi-bin/emboss/help/tcode)

---

## Change History

- **2026-06-13**: Initial documentation.
- **2026-11-25**: B11 review — kmer_ratio −1 sentinel (F11), Fickett TESTCODE (F12), CPAT end-to-end probability (F13); oracle numbers above.

---

## B11 review (2026-11-25) — Stage A/B sources and oracle numbers

### Sources actually opened

| Source | How | Used for |
|---|---|---|
| CPAT 3.0.5 wheel (PyPI `CPAT-3.0.5-py3-none-any.whl`) and the canonical repo `liguowang/cpat` @ `ea5aca3` (git clone) | read `src/cpmodule/FrameKmer.py`, `fickett.py`, `find_orfs.py`, `__init__.py` (`cpat`, `make_logitModel`), `utils.py` (`make_logit`, `coding_prediction`), `docs/index.rst` ("How to choose cutoff"), `prebuilt_models/*`, `test_files/*`, `LICENSE.txt` | numeric oracle (modules imported and the `cpat` CLI run with R) |
| CPAT `prebuilt_models/{Human,Mouse,Fly,Zebrafish}_logitModel.RData` | `Rscript -e 'load(..); coef(mylogit)'` (R 4.x, Ubuntu `r-base-core`) | logistic coefficients (below) |
| EMBOSS `tcode.c`, `acd/tcode.acd`, `data/Etcode.dat` (raw.githubusercontent.com/kimrutherford/EMBOSS) and the EMBOSS 6.6.0 `tcode` binary (Ubuntu `emboss`) | read + run | Fickett (1982) tables, window semantics, decision limits; oracle |
| Fickett JW (1982) NAR 10(17):5303 | via Etcode.dat header ("Fickett TESTCODE data, NAR 10(17) 5303-5318") and EMBOSS docs | the published tables |

### Findings

1. **kmer_ratio no-scorable sentinel (F11).** `kmer_ratio` ends with `try: return sum/frame0_count  except: return -1`; the
   port returned 0 (former ASSUMPTION-1). CPAT feeds that −1 into its logit model (`cpat` → `Hexamer` column), so 0 changes
   the CPAT probability. Fixed to −1; `len(seq) < word_size → 0` is unchanged.
2. **Fickett TESTCODE (F12).** Etcode.dat (= Fickett 1982) has **10** content thresholds `0.33 … 0.21, 0.19, 0.17, 0.00`;
   CPAT `fickett.py` `content_para` has **9** (`0.19` missing), so every base fraction below 0.19 is read one bin early, and
   CPAT divides base counts by `len(dna)` (N included) while EMBOSS divides by the A/C/G/T total. Probabilities and weights are
   identical in both. On 9 961 pure-ACGT oracle sequences the two table sets give different TESTCODE for 3 773 (37.9 %).
   Both are implemented: `FickettTableSet.Fickett1982` (default, published) and `FickettTableSet.Cpat` (CPAT's feature, used by
   the CPAT pipeline because the prebuilt models were trained on it).
3. **CPAT end-to-end (F13).** `cpat` = ORFFinder (start ATG, stops TAG/TAA/TGA, ORF length in nt incl. stop must be > 75,
   unterminated ORFs run to the last complete codon, non-overlapping per frame, stable sort by length, top 5, optional
   antisense) → `fickett_value(orf)`, `kmer_ratio(orf, 6, 3)` → R `predict(glm, type="response")` of
   `Label ~ mRNA + ORF + Fickett + Hexamer`; best ORF = highest probability (`--best-orf p`) or longest (`l`), first wins ties;
   coding when probability ≥ cutoff (docs "How to choose cutoff": Human ≥ 0.364).

### CPAT prebuilt model coefficients (`coef(mylogit)`) and cutoffs (`*_cutoff.txt`)

| Model | Intercept | mRNA | ORF | Fickett | Hexamer | Cutoff |
|---|---|---|---|---|---|---|
| Human | −7.8284881840360567 | −5.4831277888113823e-05 | 1.1187815405519514e-02 | 3.4471695641643225 | 6.0682759241106110 | 0.364 |
| Mouse | −5.2432067204548787 | −2.3364701142531914e-05 | 7.2163307348391088e-03 | 1.8597333432994831 | 4.0885097023244521 | 0.44 |
| Fly | −5.9047648492036187 | −1.3499338620287299e-03 | 8.8484442529405058e-03 | 3.0842028897473273 | 2.3996656509599643 | 0.39 |
| Zebrafish | −9.9669844170330464 | −8.6705713283774381e-04 | 3.3641587583665006e-02 | −0.94240142994620379 | 8.3110800873605637 | 0.381 |

(Cutoff files pair Human 0.364, Mouse 0.44, fly 0.39, zebrafish 0.381.) The prebuilt hexamer tables are **not bundled**: CPAT's
`LICENSE.txt` is GNU GPL v2+ (the `pyproject.toml` classifier says MIT — conflicting; the licence file governs), and this library
is MIT — the same reason B04 does not ship TRF's AGPL table. Users load them with `CpatModel.ParseHexamerTable`. (Superseded for the Human case by the clean-room built-in model, F66 below: the library now ships its own model trained on open data and uses CPAT only as an oracle.)

### Oracle cross-check (Stage B)

Inputs: 3 000 seeded random sequences (length 0–3 000; alphabets ACGT, ACGTN, skewed, IUPAC) + CPAT's 8 000 real test
transcripts (`Human_test_coding_mRNA.fa.gz` 4 000, `Human_test_noncoding_RNA.fa.gz` 4 000) = 11 000 sequences.

| Quantity | Oracle | Result |
|---|---|---|
| `CalculateCodingPotential` (Human hexamer table) | CPAT `FrameKmer.kmer_ratio` | **11 000 / 11 000 bit-identical** (59 hit the −1 branch) |
| `CalculateFickettScore(…, Cpat)` | CPAT `fickett.fickett_value` | **11 000 / 11 000 bit-identical** (after matching CPAT's summation order) |
| `CalculateFickettScore` (Fickett1982) | exact rational TESTCODE (Python `fractions`) of the Etcode tables | **11 000 / 11 000** equal to the double nearest the exact value |
| `ScanFickettScore` (300 sequences; window/step 200/3, 250/1, 300/7, 201/50 → 162 971 + 473 841 + 65 747 + 9 908 windows) | EMBOSS 6.6.0 `tcode` binary | coordinates 100 %; every score within EMBOSS's 3-decimal print; calls differ only at the exact limits (200/3: 20 windows exactly 0.95, 5 exactly 0.74). A float32 emulation of `tcode_slide` reproduces the EMBOSS report **byte-identically**, proving those rows are float32 rounding (exact 0.95 summed in float is < 0.95); the published rule (≥ 0.95 coding, < 0.74 non-coding) is applied to the exact value |
| `PredictCodingProbability` (Human hexamer table + Human_logitModel.RData) | `cpat` CLI 3.0.5 + R, `ORF_prob.tsv` / `ORF_prob.best.tsv` | real set sense: 27 966 / 27 966 ORF rows identical (strand, frame, start, end, length), Fickett rel. diff ≤ 4.1e-16, Hexamer ≤ 4.9e-15, probability ≤ 9.3e-14 (R prints 15 digits); best ORF 7 555 / 7 555; antisense: 34 417 rows, best 7 864 / 7 864; random set: 7 636 + 9 360 rows, best 1 972 + 2 067 — all identical; no-ORF transcripts agree |
| Classification on CPAT's test set (Human, cutoff 0.364, best-ORF probability) | — | sensitivity 0.977, specificity 0.947 (CPAT reports 0.966 at the TG-ROC optimum on its own 10-fold data) |

Test fixtures (locked in `GenomeAnnotator_CpatCodingProbability_Tests.cs`): five seeded transcripts and a synthetic 4 096-row
hexamer table (index i in lexicographic order → coding (i mod 7)/1000, non-coding (i mod 5)/1000) run through the real `cpat`
CLI with `Human_logitModel.RData` (default, `--antisense`, `--best-orf l`, `--start ATG,GTG,TTG --stop TAA,TAG --top-orf 2`) and
`ORFFinder.orf_candidates(start_coden=[])`; EMBOSS `tcode` rows for transcript t1 (63 windows).


## CPAT training oracle (B11 audit A4, 2026-11-25)

Opened/used: CPAT 3.0.5 PyPI wheel (`cpmodule/__init__.py` `make_hexamer_tab`, `make_logitModel`; `FrameKmer.py`; `utils.py` `make_logit`, `extract_feature_from_seq`; `find_orfs.py`), the `liguowang/cpat` repository checkout (`docs/index.rst` "How to choose cutoff", `prebuilt_models/Human_cutoff.txt`, `test_files/`), R 4.x `glm`. CPAT data is used only as an oracle input and is not bundled (GPL vs MIT; the earlier BLOCKED proof stands) - the algorithm is implemented, the data is supplied by the caller.

Source facts. (1) `make_hexamer_tab`: coding table = hexamers at frame 0, step 3 of the CDS set; non-coding = frame 0, step **1** of the non-coding set; hexamers containing N are not output and not in the total; value = count / total; rows in A,C,G,T lexicographic order, `str(float)`. (2) `make_logitModel`: per transcript the longest ORF (`ORFFinder`, sense, `--min-orf` 30, top-3, first) -> features mRNA length, ORF length, Fickett (CPAT table set), `kmer_ratio`; transcripts with no ORF skipped; R `glm(Label ~ mRNA + ORF + Fickett + Hexamer, binomial)`, Label 1 coding. (3) Cutoff: the CPAT docs state "Optimum cutoffs were determined from TG-ROC" (Human 0.364, sensitivity = specificity = 0.966); no cutoff code ships, so TG-ROC (Greiner et al. 2000: the intersection of the sensitivity and specificity curves) is implemented as argmin |Se - Sp| over the training probabilities (call coding when p >= c; ties: larger Se+Sp, then smaller c).

CPAT defect found (not copied): `make_logitModel`'s default `--stop "TAG, TAA, TGA"` is split on `,` without stripping, giving stops `TAG`, ` TAA`, ` TGA`, so the CLI default effectively stops only at TAG (ORF 1 425 vs 837 nt on the first Human transcript). The documented stops (TAG, TAA, TGA) are the default here; the oracle runs pass `--stop TAG,TAA,TGA`. `cpat` itself splits correctly.

| Quantity | Oracle | Result |
|---|---|---|
| Hexamer table, 3 000 Human CDS + 3 000 Human non-coding (4 096 rows) | `make_hexamer_tab` text | **0 differing lines** (byte-identical incl. Python float repr) |
| Hexamer table, 200 + 200 and synthetic sets | same | byte-identical |
| Coefficients, 3 000 coding + 3 000 non-coding transcripts (2 971 with an ORF) | R `coef(mylogit)` from `make_logitModel` | intercept -8.6588590994866994 vs -8.658859099492972 (rel 7e-13); ORF 0.01122351994295589 vs ...2963521 (1e-12); Fickett 3.7184006265638065 vs ...681657 (1e-12); Hexamer 5.9249784599742856 vs ...735795 (1e-12); mRNA 1.6271281963112109e-07 vs 1.6271281949332545e-07 (8.5e-10); deviance 1156.9357201108814 vs ...8626 (1.6e-14); 10 iterations, converged |
| Coefficients, 200 + 200 | same | intercept -7.9212827145114346 vs -7.9212827145135565 (2.7e-12), deviance 64.75775930072642 vs ...648, 10 iterations |
| TG-ROC cutoff, same 3 000 + 2 971 | CPAT Human 0.364 / Se = Sp 0.966 (different 10 000-gene training data) | 0.36419729 with Se 0.9670, Sp 0.9670 |
| Held-out probabilities (600 coding + 600 non-coding unseen transcripts, 1 194 with an ORF) | `cpat -d <make_logitModel RData> -x <table> --min-orf 30` `ORF_prob.best.tsv` | max abs diff 6.1e-13, max rel 3.6e-12 (R prints 15 digits) |
| Small synthetic set (embedded in the unit tests): 13 + 9 rows | R glm / `cpat` / independent R TG-ROC scan | coefficients, deviance, 6 iterations, cutoff 0.64722981501159438 (Se 10/13, Sp 7/9), 2 held-out probabilities all within 1e-9 |

The IRLS follows `glm.fit` (start mu = (y + 0.5)/2, eta = logit(mu), R `logit_linkinv` clamp at |eta| 30, `mu.eta` floor DBL_EPSILON, stop at |dev - devold|/(|dev| + 0.1) < 1e-8, 25 iterations), so the iterates and the last deviance agree with R; the residual coefficient difference (<= 1e-9 relative) is R's QR vs the column-scaled normal equations used here. No existing logistic fit in the library (`StatisticsHelper`, MiRNA/Crispr code use fixed coefficients), so one is added inside `CpatModel`.

## MCP exposure of the training procedure (B11 F51, R2-4c, 2026-12)

`cpat_train` (MCP annotation server) delegates to `CpatModel.BuildHexamerTable` + `Train` + `ToHexamerTable`; no new numerical claim - its test reproduces the F42 R `glm` / CPAT 3.0.5 oracle values on the embedded synthetic sets (intercept -4.5133790317038329, deviance 17.373176228178064, 6 iterations, cutoff 0.64722981501159438).


## Built-in clean-room human model (B11 F66, 2026-12-21)

Owner decision: replace the BLOCKED prebuilt GPL tables by a model **trained by the library** (`CpatModel.Train`, F42/F57) on openly licensed data, compared with CPAT only as a test oracle.
Data: GENCODE human release 50 (open access; sha256, URLs, licence statement and attribution in `src/Seqeron/Algorithms/Seqeron.Genomics.Annotation/Data/cpat_human_model.LICENSE.md`),
fetched with User-Agent `Seqeron-review/1.0`. Scripts: `docs/Evidence/ANNOT-CODING-001/cpat_prepare.py` (selection + gene-level split), `cpat_driver/` (train / score),
`cpat_compare.py` (held-out comparison); reports `cpat_prepare_report.json`, `cpat_train_report.json`, `cpat_compare.json`.

Data selection: 348,035 of 382,428 protein-coding transcripts have a complete annotated CDS (ATG ... stop, length % 3 = 0, no internal stop); one transcript per gene (longest CDS) -> 22,613 coding genes;
197,195 lncRNA transcripts, one per gene (longest) -> 37,560 genes. Gene-level hash split (first 4 bytes of sha256(salt + gene id) % 5 = 0 held out): train 18,079 coding genes + 18,079 lncRNA transcripts (equal class sizes as CPAT; subsampled by sha256 order),
held-out 4,534 coding + 7,437 lncRNA genes, no isoform family on both sides.

**Defect found by training on real data (fixed, F66).** `StatisticsHelper.FitLogisticRegressionIrls` (F57) stopped at the 25-iteration limit without converging on the 35,948-row training matrix (deviance 13,389.8)
while R `glm` converged in 9 iterations (11,640.3). Cause: for |eta| > 30 R's C `logit_mu_eta` returns DBL_EPSILON, but the port used `max(e^-|eta|/(1+e^-|eta|)^2, eps)` (9.4e-14 at |eta| = 30 .. 36), which makes the weights differ whenever an iterate leaves ±30
(the CPAT mRNA-length feature reaches 1e5 nt). Fixed to R's rule. After the fix: intercept -5.9732411696002465 vs R -5.9732411696001435, deviance 11640.297297290728 vs 11640.3 (R prints 6 digits), 9 iterations, converged; hexamer tables byte-identical to `make_hexamer_tab`.
Regression test: 3,000 training feature rows (`TestData/Cpat/irls_large_eta_fixture.tsv`), R `glm`: 10 iterations, deviance 1067.321389491201, coefficients to 1e-8; the old formula did not converge (deviance 36,259.9).

Model: intercept -5.9732411696002465, mRNA -9.889567490563859e-05, ORF 0.006905388641431353, Fickett 2.272432625259244, hexamer 5.284719547189085;
cutoff (TG-ROC on the training probabilities, derived by us) **0.38966** (training sensitivity 0.94856, specificity 0.94857; independent Python TG-ROC over R `predict()` output: 0.389663335297573).

### Held-out comparison with CPAT 3.0.5 (oracle only, nothing copied)

Held-out set: 4,534 coding + 7,437 lncRNA transcripts; the CPAT Human model (`Human_Hexamer.tsv` + `Human_logitModel.RData`, run through the `cpat` CLI) and the built-in model score the best ORF (CPAT defaults); 439 transcripts without an ORF > 75 nt in both tools are scored 0.

| Quantity | CPAT Human 3.0.5 | Built-in human (F66) |
|---|---|---|
| AUC (best-ORF probability) | 0.98509 | 0.98490 (difference -0.00019, paired bootstrap 95% CI -0.00049..+0.00011, 2,000 resamples, seed 20261221) |
| Cutoff | 0.364 (CPAT docs, TG-ROC on CPAT's training data) | 0.38966 (TG-ROC on our training data) |
| Sensitivity / specificity at own cutoff | 0.979 / 0.892 | 0.952 / 0.946 |
| Accuracy at own cutoff | 0.9249 | 0.9485 |
| Spearman / Pearson between the two probabilities (11,532 with an ORF in both) | 0.9957 / 0.9823 | |
| Call agreement | 95.6% at each own cutoff; 95.9% when both use 0.364 | |

Success criterion (owner): AUC within 0.01 of CPAT and a data-derived cutoff: **met** (0.0002). Honest caveats: (1) CPAT's training transcripts are not published; if they overlap GENCODE v50 genes CPAT's AUC is optimistic, ours is clean by construction; (2) the human model alone was the F66 result (mouse and fly: F68 below; zebrafish: not shipped);
(3) GENCODE lncRNA contains transcripts later reclassified, so the labels are annotation labels, not ground truth.
Unit oracle (`GenomeAnnotator_CpatBuiltInModel_Tests`): 8 held-out transcripts + 1 without ORF run through `cpat` with our hexamer table and an R `make_logitModel` fit of the same training set (strand/frame/start/end/length exact, Fickett/Hexamer 1e-12, probability 1e-11).

## Built-in clean-room mouse and fly models; zebrafish not shipped (B11 F68, 2026-12-21)

The F66 pipeline repeated for three more organisms with the same scripts (`cpat_prepare.py --organism NAME [--format ensembl]`, `cpat_driver train ... NAME`, `cpat_compare.py`; no code duplicated).
Data (open access; URL, version, sha256, licence, attribution in `Data/cpat_mouse_model.LICENSE.md` / `Data/cpat_fly_model.LICENSE.md`): mouse = GENCODE vM39 `pc_transcripts` + `lncRNA_transcripts` (md5 equal to the release `MD5SUMS`);
fly = Ensembl release 116 `Drosophila_melanogaster.BDGP6.54` `cdna.all` + `cds.all` + `ncrna` (FlyBase annotation, CC BY 4.0; `sum` equal to the directory `CHECKSUMS`); zebrafish = Ensembl release 116 `Danio_rerio.GRCz11` `cdna.all` + `cds.all` + `ncrna` (data not shipped, sha256 in `cpat_prepare_report_zebrafish.json`).
Ensembl format rules: coding = `transcript_biotype:protein_coding` whose `cds.all` sequence occurs inside the cDNA and is complete (ATG ... stop, no internal stop); non-coding = `ncrna` records of lncRNA biotypes (`ncRNA`, `lincRNA`, `antisense`, `sense_intronic`, `sense_overlapping`, `processed_transcript`, ...) with length >= 200 nt (miRNA, tRNA, rRNA, snRNA, snoRNA excluded);
one transcript per gene (longest), gene-level hash split with the salt `seqeron-cpat-<organism>-v1:` (20% held out); when the non-coding training class is smaller than the coding one (fly 2,022 vs 11,131; zebrafish 2,549 vs 21,341) the coding side is subsampled by `sha256` order (equal class sizes as CPAT).
Oracle (CPAT 3.0.5 prebuilt Mouse / Fly / Zebrafish tables, test oracle only, not embedded or copied):

| Quantity (held-out, best-ORF probability) | mouse (GENCODE vM39) | fly (Ensembl 116 BDGP6.54) | zebrafish (Ensembl 116 GRCz11) |
|---|---|---|---|
| held-out coding / non-coding genes | 4,326 / 7,160 | 2,753 / 489 | 5,218 / 655 |
| training genes per class | 17,245 | 2,022 | 2,549 |
| AUC CPAT 3.0.5 (prebuilt model, oracle) | 0.98499 | 0.98640 | 0.95494 |
| AUC built-in model | 0.98488 | 0.98950 | 0.94493 |
| difference (ours - CPAT), 95% bootstrap CI | -0.00011 (-0.00054..+0.00035) | +0.00310 (+0.00192..+0.00427) | -0.01001 (-0.01494..-0.00502) |
| own cutoff (TG-ROC on our training data) / CPAT cutoff | 0.41002 / 0.44 | 0.36261 / 0.39 | 0.48495 / 0.381 |
| Se / Sp at own cutoff, ours | 0.959 / 0.942 | 0.968 / 0.947 | 0.890 / 0.885 |
| Se / Sp at own cutoff, CPAT | 0.962 / 0.943 | 0.958 / 0.955 | 0.981 / 0.762 |
| Spearman / Pearson of the two probabilities | 0.9917 / 0.9958 | 0.9952 / 0.9837 | 0.8743 / 0.7126 |
| call agreement at own cutoffs / both at CPAT cutoff | 98.8% / 98.7% | 98.3% / 98.2% | 90.1% / 93.3% |
| criterion (AUC within 0.01) | met | met | NOT met (-0.01001) |
| shipped | yes | yes | no |

Success criterion (owner): AUC within 0.01 of CPAT, own TG-ROC cutoff, reported Spearman / Pearson / call agreement. **mouse met (-0.0001), fly met (+0.0031), zebrafish not met (-0.01001, i.e. 0.00001 beyond the limit)**: per the rule nothing is shipped for zebrafish (`BuiltInNames` = human, mouse, fly; the numbers stay in `cpat_compare_zebrafish.json`).
Reasons recorded for zebrafish: the open lncRNA class is small and heterogeneous (3,204 genes after the biotype/length filter; our training Se = Sp is only 0.885 against 0.949-0.961 for the other three, and CPAT's own held-out specificity is 0.76), the non-coding labels mix `processed_transcript` / `antisense` records that are annotation labels, and CPAT's zebrafish training set is unpublished. The criterion was not relaxed and the pipeline was not re-tuned against the oracle.
Reproducibility notes: (1) CPAT 3.0.5 `make_logitModel` has the default `--stop "TAG, TAA, TGA"` with blanks, so by default only TAG ends an ORF during training; the oracle fits were run with `-t TAG,TAA,TGA` (coefficients then equal ours to ~1e-12: mouse 17,245 + 17,082 samples, deviance 10364.694; fly 2,022 + 2,007 samples, deviance 1051.531); (2) CPAT upper-cases sequence ids (`FBtr...` -> `FBTR...`), `cpat_compare.py` matches ids case-insensitively.
Unit oracles (`GenomeAnnotator_CpatBuiltInModel_Tests`): per model 8 held-out transcripts + 1 without ORF through `cpat` with our hexamer table and the R fit of the same training set (`builtin_mouse_oracle.tsv`, `builtin_fly_oracle.tsv`); coefficients to 1e-9..1e-11; TG-ROC cutoffs from Python over R `predict()` (mouse 0.41002215504584344, fly 0.3626090619543476).

## Built-in clean-room zebrafish model from a larger, quality-filtered data set (B11 F76, 2026-12-23)

Owner request: the F68 zebrafish model (Ensembl 116 alone, 3,204 lncRNA genes, AUC 0.94493 vs CPAT 0.95494, difference -0.01001) was not shipped; get a model from LARGER open data and re-test with the SAME criterion (held-out AUC within 0.01 of CPAT 3.0.5 prebuilt Zebrafish, the oracle only, nothing copied), no relaxation, no tuning against the oracle, held-out genes never used in training or cutoff selection.

Data (licence checked per source; URL, release, sha256, licence, attribution in `Data/cpat_zebrafish_model.LICENSE.md`): Ensembl 116 GRCz11 (`cdna.all`, `cds.all`, `ncrna`, GTF; "Ensembl imposes no restrictions") and NCBI RefSeq GRCz11 annotation release RS_2024_08 (`rna.fna`, `cds_from_genomic.fna`, `genomic.gff`, assembly report; NCBI "places no restrictions on the use or distribution of the data", md5 equal to `md5checksums.txt`). Evaluated and not used: NONCODE zebrafish lncRNAs through RNAcentral (RNAcentral states CC0 for all of its data, but NONCODE's own terms could not be read: `noncode.org` unreachable; measured as an information-only variant), ZFLNC (site unreachable), the Ulitsky 2011 / Pauli 2012 / Hezroni 2015 catalogues (no sequence or annotation files in the GEO SuperSeries GSE32900, older assemblies, records largely in Ensembl / RefSeq / NONCODE).

Pipeline (the same scripts, parameterised, no duplicated code): `cpat_prepare.py --format multi` (new), `cpat_driver train / score`, `cpat_compare.py` (unchanged), CPAT 3.0.5 `cpat` as the oracle; `zebrafish_F76/cpat_zebrafish_variants.sh` holds the complete command lines. Rules fixed before any held-out comparison:
- coding = complete CDS (ATG ... stop, no internal stop; CDS inside the transcript); non-coding = Ensembl lncRNA biotypes and RefSeq `lnc_RNA` of `gene_biotype=lncRNA` (NR_ and XR_), >= 200 nt, A/C/G/T/N only;
- quality filter of the non-coding class (owner request): transcripts sharing exon sequence with a protein-coding transcript of either annotation on the same strand are removed (GENCODE lncRNA definition: no overlap with CDS-bearing exons; here every coding exon, UTR included). No filter on ORF length: Wang et al. 2013 train CPAT on annotated non-coding RNAs without one, and removing long-ORF lncRNA would remove exactly the hard examples;
- one transcript per locus (same class, same strand, overlapping gene extents over both annotations; longest CDS / transcript; no gene counted twice);
- sequence-identity step (paralogs and repeat-derived copies at other loci, which coordinates cannot see; the 16-mer diagnostic of the first locus-only run showed 57% of held-out lncRNA sharing >= 50% of their 16-mers with training transcripts): per class a CD-HIT-like greedy removal of transcripts sharing >= 50% of the sampled canonical 16-mers of the shorter one with an already kept longer one, and clusters linked by such a pair are one side;
- split: connected components of ALL gene extents of all biotypes of Ensembl, RefSeq and the RNAcentral placements (either strand) joined by the sequence links, 20% held out by `sha256("seqeron-cpat-zebrafish-locus-v1:" + cluster id)`; the same partition for every variant;
- equal class sizes (the larger coding side subsampled by `sha256` order); cutoff = TG-ROC of the training set; candidate for shipping = largest class-balanced training set among variants with the locus + sequence split, the exon filter and sources with a verified open licence; shipped only when the held-out AUC is within 0.01 of CPAT.

All variants (held-out best-ORF probability; CPAT AUC is that of the prebuilt model on the same held-out set; difference ours - CPAT with paired bootstrap 95% CI; own cutoff vs CPAT 0.381):

| variant | training (coding / non-coding) | held-out (coding / non-coding) | training Se = Sp | AUC CPAT | AUC ours | difference (95% CI) | Se / Sp ours | Se / Sp CPAT | Spearman / Pearson | call agreement own / both at 0.381 | verdict |
|---|---|---|---|---|---|---|---|---|---|---|---|
| F68 (Ensembl, gene split, no filters) | 2,549 / 2,526 | 5,218 / 655 | 0.885 | 0.95494 | 0.94493 | -0.01001 (-0.0149..-0.0050) | 0.890 / 0.885 | 0.981 / 0.762 | 0.874 / 0.713 | 90.1% / 93.3% | NOT met |
| E1 Ensembl only (+ filters) | 1,580 / 1,560 | 4,105 / 398 | 0.953 | 0.98824 | 0.98612 | -0.00212 (-0.0044..+0.0000) | 0.955 / 0.967 | 0.983 / 0.917 | 0.925 / 0.850 | 96.5% / 96.8% | met |
| R1 RefSeq curated only (NM_ / NR_) | 85 / 85 | 1,357 / 20 | 0.941 | 0.94864 | 0.94521 | -0.00343 (-0.0242..+0.0225) | 0.945 / 0.850 | 0.981 / 0.800 | 0.937 / 0.805 | 96.2% / 96.9% | too small (20 held-out lncRNA) |
| R2 RefSeq all (NM / XM / NR / XR) | 1,764 / 1,749 | 3,688 / 504 | 0.944 | 0.98374 | 0.98174 | -0.00201 (-0.0059..+0.0019) | 0.941 / 0.944 | 0.990 / 0.827 | 0.895 / 0.810 | 93.8% / 94.9% | met |
| **U1 Ensembl + RefSeq (shipped)** | **2,824 / 2,801** | **4,644 / 760** | **0.946** | **0.98309** | **0.98224** | **-0.00085 (-0.0036..+0.0019)** | **0.946 / 0.949** | **0.985 / 0.863** | **0.924 / 0.850** | **94.7% / 95.4%** | **met** |
| U2 U1 + NONCODE (information only: licence of NONCODE itself unverified) | 3,310 / 3,263 | 4,640 / 880 | 0.947 | 0.98543 | 0.98467 | -0.00076 (-0.0030..+0.0016) | 0.949 / 0.955 | 0.985 / 0.880 | 0.929 / 0.870 | 95.1% / 95.7% | met |
| U1N U1 without the sequence step (diagnostic: paralog copies cross the split) | 5,508 / 5,471 | 5,415 / 1,453 | 0.953 | 0.98897 | 0.98833 | -0.00064 (-0.0021..+0.0010) | 0.953 / 0.962 | 0.985 / 0.910 | 0.941 / 0.913 | 95.6% / 96.3% | met (leaky) |
| E1F Ensembl only, no exon filter (ablation; the F68 data with locus + sequence split) | 2,153 / 2,132 | 4,095 / 517 | 0.873 | 0.95398 | 0.94188 | -0.01210 (-0.0187..-0.0056) | 0.874 / 0.896 | 0.983 / 0.791 | 0.857 / 0.691 | 88.4% / 92.7% | NOT met |
| U1F U1 without the exon filter (ablation) | 3,551 / 3,527 | 4,639 / 942 | 0.893 | 0.96539 | 0.95845 | -0.00694 (-0.0112..-0.0026) | 0.892 / 0.923 | 0.985 / 0.794 | 0.897 / 0.763 | 89.5% / 92.9% | met |

Shipped by the size rule: **U1** (largest eligible training set; U2 is larger but NONCODE's own licence was not verifiable, a decision taken on licence grounds after the numbers were seen; U1 and U2 both meet the criterion, so the verdict does not depend on it). Criterion (AUC within 0.01 of CPAT, own TG-ROC cutoff 0.42500 derived from training data): **met, -0.00085** (CI -0.0036..+0.0019). 41 held-out transcripts have no ORF > 75 nt in either tool (scored 0 in both).
What this shows: (1) the larger data alone does not decide it: E1F, the F68 Ensembl data with the stricter split, still fails (-0.0121); (2) the Ensembl lncRNA class carries sense-overlapping / processed-transcript models that share exons with coding genes (1,181 of the Ensembl lncRNA candidates, 578 RefSeq): removing them lifts the training Se = Sp from 0.873-0.893 to 0.946-0.953 and CPAT's own AUC on the held-out set from 0.954-0.965 to 0.983-0.988; (3) RefSeq adds loci (the union has 2,824 training pairs against 1,580 for Ensembl alone) and U1F (union, no exon filter) already passes at -0.0069; (4) the sequence step removes 48% of the non-coding loci (3,377 of 6,961): zebrafish lncRNA annotation contains many near-identical copies, which the locus-only split lets across the border (U1N: 831 of 1,453 held-out lncRNA share >= 50% of their 16-mers with training transcripts; U1: 46 of 760, none >= 90%) and whose training copies would also inflate sizes.
Honest limits: CPAT's training transcripts are unpublished (its AUC on these held-out genes may be optimistic if they overlap); our and CPAT's AUC are both far higher here than in F68 because the held-out lncRNA are cleaner, so the two numbers are not comparable with F68; 55% of the non-coding training transcripts are RefSeq `XR_` (Gnomon predictions, not curated; curated NR_ alone gives 43 training transcripts, R1); 8,917 RefSeq transcripts were dropped because their genome-derived CDS is not a substring of the curated mRNA record; sequence identity is controlled at 50% sampled 16-mer containment, not by an alignment-based clustering; labels are annotation labels.
Tool finding (oracle side, as in F68): `make_logitModel` needs `-t TAG,TAA,TGA`; with it the R glm fit equals `CpatModel.Train` (U1: deviance 2315.754298602 vs 2315.75429862, coefficients to ~1e-10).
Unit oracles (`GenomeAnnotator_CpatBuiltInModel_Tests`): coefficients from R `glm` (`make_logitModel -t TAG,TAA,TGA`) on the same training set, TG-ROC cutoff from Python over R `predict()` (0.4250005915444752, ours 0.42500059153781927), `make_hexamer_tab` rows byte-identical to the shipped table, 8 held-out transcripts + 1 without ORF through the `cpat` CLI with that table and the R model (`builtin_zebrafish_oracle.tsv`).
