# Evidence Artifact: PROTMOTIF-LC-001

**Test Unit ID:** PROTMOTIF-LC-001
**Algorithm:** Low-Complexity Region Detection (SEG, Wootton & Federhen 1993)
**Date Collected:** 2026-06-14

---

## Review 2026-12-23 (B14): reference programs

This section supersedes the statements below that describe the region as the span of the window run.

**Opened:**

- `blast_seg.c`, `blast_seg.h` — https://raw.githubusercontent.com/ncbi/ncbi-cxx-toolkit-public/main/src/algo/blast/core/blast_seg.c (read in full; also compiled with stub headers).
- `seg.c`, `genwin.c`, `lnfac.h`, `seg.doc`, `README` — Ubuntu source package `ncbi-seg` 0.0.20000620, http://archive.ubuntu.com/ubuntu/pool/universe/n/ncbi-seg/.
- Binaries `segmasker` (ncbi-blast+ 2.12.0) and `ncbi-seg` from the Ubuntu 24.04 packages.

**Findings:**

1. `seg.doc`: "At the second stage, each raw segment is reduced to a single optimal low-complexity segment, which may be the entire raw segment but is usually a subsequence. The optimal subsequence has the lowest value of the probability P(0) (equation (5) of Wootton & Federhen, 1993)."
2. ln P₀ = ln F + ln Ω − L·ln 20 (`s_GetProb`; `s_LnAss` = F, `s_LnPerm` = Ω). `maxtrim` is 50 in `blast_seg.c`, 100 in `seg.c`.
3. `maxbogus = 2` in `blast_seg.c`: a window with more than two residues outside the 20 is not evaluated. `seg.c` has no such limit.
4. `seg -l` prints `complexity=` as the entropy of the whole segment.
5. `s_SegSeq` in `blast_seg.c` loses segments: `leftsegs->next = *segs` overwrites the link to the second and later segments found in the left trim. `seg.c` appends the whole list. `segmasker` therefore omits 0–10 of `PPQQQQPQPQQIYIIGKGKGMKKKG` + 20 L; `ncbi-seg` prints it.

**Published example (`seg.doc`), human prion protein, 1-based:** 50–94, 113–135, 188–201, 237–252. `ncbi-seg -l` adds the complexities 1.92, 2.47, 2.26, 2.50.

**Cross-check of the implementation:**

| Data | Compared with | Differences |
|------|---------------|-------------|
| 2213 distinct human and *E. coli* proteins | compiled `blast_seg.c` | 0 |
| 1494 of these | `segmasker` binary | 0 |
| 1494 of these | `ncbi-seg` binary | 1 (merge rule: `seg.c` takes the end of the later segment even when it is smaller) |
| 1500 + 700 (with X, B, Z, U) + 3000 random cases, seeds 14, 15, 16 | `segmasker` binary | 18 + 5 + 36, all from finding 5 |
| the same 5200 | `blast_seg.c` with finding 5 corrected | 0 |

**Options (audit WP4; read in `seg.c` and `genwin.c`):**

1. `-m` sets `hilenmin`: `mergesegs` joins segments with fewer than `hilenmin` residues between them and extends the first and last region to a sequence end nearer than that. `-o` returns from `mergesegs` at once, so `-m` has no effect with it. `-t` sets `maxtrim`.
2. `mergesegs` works in list order and sets `seg->end = nextseg->end`, even if that is smaller.
3. `seqent` skips a window with `-` (`hasdash`) in the sequence itself, not in the part opened for a left trim.
4. The two programs compute the entropy in another order; `blast_seg.c` uses a 7- to 9-digit log table for windows of 10. This decides ties: `AAAAACCCCC` with 10 1.0 1.0 is a region for `ncbi-seg` only.
5. `readseq` drops letters outside the 20, B, U, X, Z, `*` and `-`; J and O were therefore replaced by X in the comparison.

| Settings | Reference | Runs | Differences |
|----------|-----------|------|-------------|
| `NcbiSeg` | `ncbi-seg -l` | 2222 + 1500 + 3000 + 700 + 700 + 8000 | 0 |
| `NcbiSeg`, not merged | `ncbi-seg -l -o` | 2222 + 1500 + 3000 + 700 + 700 | 0 |
| `NcbiSeg`, -t/-m = 100/5, 100/20, 100/45, 50/0 (two sets), 0/0, 1/0, 10/15, 300/12 | `ncbi-seg -l -t -m` | 19 422 | 0 |
| `BlastPlus`, not merged | `segmasker` | 2222 + 1500 + 3000 + 700 + 4000 | 0 |
| defaults | output before the change | 7422 | 0 |

The previous implementation (stage 1 only) gave other regions for 1943 of the 1975 sequences with a region (2222 sequences, 9 of them duplicates).

---

## Online Sources

### NCBI `ncbi-seg` man page (official program specification)

**URL:** https://manpages.ubuntu.com/manpages/focal/man1/ncbi-seg.1.html
**Accessed:** 2026-06-14 (fetched via WebFetch)
**Authority rank:** 2 (official specification / standard distribution of the SEG program)

**Key Extracted Points:**

1. **Trigger window length [W]:** "An integer greater than zero [Default 12]." — the sliding window used to evaluate local complexity.
2. **Trigger complexity [K1]:** "The maximum complexity of a trigger window in units of bits. K1 must be equal to or greater than zero. The maximum value is 4.322 (log[base 2]20) for amino acid sequences [Default 2.2]." — windows with complexity ≤ K1 trigger a low-complexity segment.
3. **Extension complexity [K2]:** "The maximum complexity of an extension window in units of bits. Only values greater than K1 are effective in extending triggered windows. Range of possible values is as for K1 [Default 2.5]."
4. **Complexity definition:** "Complexity" is "defined by equation (3) of Wootton & Federhen (1993)"; the permissible range is 0 to 4.322 bits per residue, i.e. 0 to log₂(20) (maximum entropy for 20 amino acids).

### NCBI BLAST `blast_seg.c` (reference implementation)

**URL:** https://www.ncbi.nlm.nih.gov/IEB/ToolBox/CPP_DOC/doxyhtml/blast__seg_8c.html and …/blast__seg_8c_source.html
**Accessed:** 2026-06-14 (fetched via WebFetch)
**Authority rank:** 3 (reference implementation in an established library, NCBI C++ Toolkit)

**Key Extracted Points:**

1. **Defaults (verbatim constants):** `const int kSegWindow = 12; const double kSegLocut = 2.2; const double kSegHicut = 2.5;` — confirms W=12, K1(locut)=2.2, K2(hicut)=2.5.
2. **Entropy function:** `double s_Entropy(Int4 *sv)` "Calculates entropy of an integer array" by computing Shannon entropy across residue frequency counts, normalized by the logarithm of alphabet size. The `s_LnPerm()` helper "calculates 'K2' entropy per Wootton and Federhen's equation 3."
3. **Log-factorial table:** the source contains a precomputed `lnfact[]` array (natural logarithms of factorials), used by the exact compositional-complexity / permutation form of equation (3).
4. **Two-stage algorithm** (paraphrase of 2026-06-14; stage 2 is the P₀ minimisation, not the K2 extension — see the review section above): "first, identification of approximate raw segments of low-complexity" (all overlapping trigger windows of length W with complexity ≤ K1), "second local optimization" extending while complexity ≤ K2.

### SeqComplex reference implementation (caballero, `SeqComplex.pm`)

**URL:** https://raw.githubusercontent.com/caballero/SeqComplex/master/SeqComplex.pm (retrieved with `curl`)
**Accessed:** 2026-06-14
**Authority rank:** 3 (open reference implementation)

**Key Extracted Points:**

1. **Shannon-entropy complexity (`sub ce`), verbatim formula in the doc comment:** `H(X) = SUM( P(Xi) * Log2( P(Xi) ) )` over symbols i; "The unit of entropy for log2 is shannon or more commonly as 'bits'." Code: for each symbol with count > 0, `r = count/tot; ce -= r * log_k(2, r)` → K = −Σ pᵢ·log₂(pᵢ).
2. **Wootton-Federhen complexity (`sub cwf`):** `up = Σ_{1..W} log_k(N, W)`; `dw = Σ_{distinct b} log_k(N, n_b)`; `complexity = (up - dw)/tot`. This is the Stirling-style per-residue form of K = (1/L)·log_N(L^L / Πnᵢ) using alphabet base N.
3. **`log_k(base, num)`:** `res = log(num)/log(base)` — change-of-base logarithm.

### universalmotif `sequence_complexity` documentation (Bioconductor R package)

**URL:** https://rdrr.io/github/bjmt/universalmotif/man/sequence_complexity.html
**Accessed:** 2026-06-14 (fetched via WebFetch)
**Authority rank:** 3 (reference implementation documentation), citing Wootton & Federhen 1993 and Orlov & Potapov 2004 as primaries.

**Key Extracted Points:**

1. **WF interpretation:** "the Wootton-Federhen complexity score is a reflection of the numbers of each unique letter found in the window"; less complex sequences score closer to 0, more complex closer to 1 (normalized variant).
2. **Provenance:** "The Wootton-Federhen (Wootton and Federhen, 1993) and Trifonov (Trifonov, 1990) algorithms … are well described within Orlov and Potapov (2004)."

### Pei & Grishin, *Bioinformatics* 21(2):160 — "A new algorithm for detecting low-complexity regions"

**URL:** https://academic.oup.com/bioinformatics/article/21/2/160/187330
**Accessed:** 2026-06-14 (fetched via WebFetch)
**Authority rank:** 1 (peer-reviewed paper)

**Key Extracted Points:**

1. **SEG mechanism:** "SEG detects LCRs based on an information measure of the complexity state vector, which reflects residue composition appearing on a sliding window, with no regard of the patterns or periodicity of sequence repetitiveness."
2. **Two-pass + defaults:** "a two-pass algorithm" using "a sliding window" with "default parameters W = 12, K2(1) = 2.2 bit and K2(2) = 2.5 bits."

### Shashidhara/Mier et al., *Briefings in Bioinformatics* 21(2):458 — Shannon entropy form

**URL:** https://academic.oup.com/bioinformatics/article/22/24/2980/208627
**Accessed:** 2026-06-14 (fetched via WebFetch)
**Authority rank:** 1 (peer-reviewed paper)

**Key Extracted Points:**

1. **Shannon entropy complexity:** "One of the most popularly used complexity measures for sequences, Shannon entropy (Shannon, 1951), is defined as −∑ᵢ₌₁²⁰ pᵢ log pᵢ" where pᵢ is the fractional composition of amino acid type i and the sum is over the 20 amino acids.

---

## Documented Corner Cases and Failure Modes

### From NCBI `ncbi-seg` man page

1. **Window longer than sequence:** SEG operates on windows of length W; sequences shorter than W contain no complete trigger window, so no low-complexity segment can be triggered.
2. **K1 ≥ K2 effectiveness:** "Only values greater than K1 are effective in extending triggered windows" — extension complexity K2 must exceed K1 to have an effect.
3. **Parameter bounds:** complexity cutoffs must be in [0, log₂(N)]; for 20 amino acids the maximum meaningful cutoff is 4.322.

### From SeqComplex (`cwf`/`ce`)

1. **Single-symbol denominator guard:** entropy/complexity is defined only when total count `tot > 1`; for a degenerate window the contribution is 0 (a homopolymer has complexity 0).

---

## Test Datasets

### Dataset: SEG default parameters (official spec)

**Source:** NCBI `ncbi-seg` man page; NCBI `blast_seg.c` (`kSegWindow`, `kSegLocut`, `kSegHicut`).

| Parameter | Value |
|-----------|-------|
| Window length W | 12 |
| Trigger complexity K1 (locut) | 2.2 bits/residue |
| Extension complexity K2 (hicut) | 2.5 bits/residue |
| Max complexity (20 aa) | log₂(20) = 4.321928 |

### Dataset: Worked complexity values (derived from Shannon-entropy formula K = −Σ pᵢ·log₂ pᵢ)

**Source:** Formula from Mier et al. / SeqComplex `ce`; values computed independently (Python `math.log2`).

| Window composition (L=12) | K (bits/residue) |
|---------------------------|------------------|
| 12 × A (homopolymer) | 0.000000 |
| 11 × A, 1 × B | 0.413817 |
| 10 × A, 2 × B | 0.650022 |
| 8 × A, 4 × B | 0.918296 |
| 6 × A, 6 × B | 1.000000 |
| 12 distinct residues (1 each) | log₂(12) = 3.584963 |

---

## Assumptions

1. **Complexity measure:** Shannon entropy in bits/residue. Confirmed by both programs (`s_Entropy`, `entropy()`).
2. **Sequence shorter than the window:** no regions. Confirmed by both programs (`s_SeqEntropy` / `seqent` return NULL).

---

## Test Coverage

See [PROTMOTIF-LC-001 TestSpec](../../tests/TestSpecs/PROTMOTIF-LC-001.md).

---

## References

1. Wootton JC, Federhen S. 1993. Statistics of local complexity in amino acid sequences and sequence databases. Computers & Chemistry 17(2):149–163. https://doi.org/10.1016/0097-8485(93)85006-X
2. NCBI. SEG program man page (`ncbi-seg`). https://manpages.ubuntu.com/manpages/focal/man1/ncbi-seg.1.html
3. NCBI C++ Toolkit. `blast_seg.c` (s_Entropy, s_LnPerm, kSegWindow/kSegLocut/kSegHicut). https://www.ncbi.nlm.nih.gov/IEB/ToolBox/CPP_DOC/doxyhtml/blast__seg_8c.html
4. Caballero J. SeqComplex (`SeqComplex.pm`, subs `cwf`, `ce`, `log_k`). https://github.com/caballero/SeqComplex
5. Tremblay BJM. universalmotif: `sequence_complexity`. Bioconductor. https://rdrr.io/github/bjmt/universalmotif/man/sequence_complexity.html
6. Pei J, Grishin NV. 2005. A new algorithm for detecting low-complexity regions in protein sequences (CARD/SEG comparison). Bioinformatics 21(2):160–166. https://academic.oup.com/bioinformatics/article/21/2/160/187330
7. Shannon CE. 1951. Prediction and entropy of printed English. Bell System Technical Journal. (Shannon entropy −Σ pᵢ log pᵢ as cited by Mier et al., Bioinformatics 22(24):2980.) https://academic.oup.com/bioinformatics/article/22/24/2980/208627

---

## Change History

- **2026-06-14**: Initial documentation.
- **2026-12-23**: reference programs read and run; two-stage SEG confirmed; assumptions resolved (B14).
