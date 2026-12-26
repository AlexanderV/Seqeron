# Evidence Artifact: EPIGEN-CPG-001

**Test Unit ID:** EPIGEN-CPG-001
**Algorithm:** CpG Site Detection
**Date Collected:** 2026-02-13

---

## Online Sources

### Wikipedia — CpG site

**URL:** https://en.wikipedia.org/wiki/CpG_site
**Accessed:** 2026-02-13 · re-fetched 2026-10-14 (SRC citation audit: supports the claims above)
**Authority rank:** 4 (Wikipedia with citations to primary sources)

**Key Extracted Points:**

1. **CpG definition:** CpG is shorthand for 5'—C—phosphate—G—3', i.e., cytosine followed by guanine in the 5'→3' direction of a single-stranded DNA sequence. CpG should not be confused with GpC.
2. **CpG island definition:** Regions with a high frequency of CpG sites. The usual formal definition is a region with at least 200 bp, GC percentage > 50%, and observed-to-expected CpG ratio > 60% (citing Gardiner-Garden & Frommer 1987, ref [13]).
3. **O/E formula (Gardiner-Garden):** Observed = number of CpGs; Expected = (number of C × number of G) / length of sequence (ref [13]).
4. **Alternative O/E formula (Saxonov):** Expected = ((number of C + number of G) / 2)² / length of sequence (ref [14]).
5. **Takai & Jones (2002) stricter criteria:** Regions > 500 bp, GC content > 55%, O/E CpG ratio > 65% — more likely to be "true" CpG islands associated with 5' regions of genes (ref [18]).
6. **CpG island typical length:** 300–3,000 base pairs in mammalian genomes.

---

### Gardiner-Garden M, Frommer M (1987) — Primary source

**URL:** https://doi.org/10.1016/0022-2836(87)90689-9
**Accessed:** 2026-02-13
**Authority rank:** 1 (Peer-reviewed paper)

**Key Extracted Points:**

1. **CpG island criteria:** A region of DNA ≥200 bp with GC content >50% and CpG observed/expected ratio >0.6.
2. **O/E CpG formula:** O/E = CpG_count / ((C_count × G_count) / Length). This is the canonical formula used by UCSC Genome Browser and most bioinformatics tools.
3. **Scanning method:** Sliding window approach to identify CpG island boundaries.

---

### Takai D, Jones PA (2002) — Revised criteria

**URL:** https://doi.org/10.1073/pnas.052410099
**Accessed:** 2026-02-13
**Authority rank:** 1 (Peer-reviewed paper)

**Key Extracted Points:**

1. **Stricter criteria:** ≥500 bp, GC% >55%, O/E >0.65 — reduces false positives from Alu repeats.
2. **Validated on human chromosomes 21 and 22.**

---

### Takai & Jones (2002) Fig. 1 — island search algorithm (opened 2026-12-23)

**URL:** https://pmc.ncbi.nlm.nih.gov/articles/PMC122594/ (full text opened). Fig. 1 legend: (A) 200-base window, shift 1 bp until the criteria are met; (B) shift 200 bp; (C, D) repeat until the window fails; (E) shift the last window 1 bp toward 5′ until it meets the criteria; (G) evaluate total %GC and Obs/Exp; (H) trim 1 bp from each side until it meets the criteria; (I) islands separated by < 100 bp are connected; (J) values recalculated to remain within the criteria. Methods: extra condition "at least seven CpGs in these 200 bp". The stricter 500 bp / 55% / 0.65 definition is a re-analysis of the Gardiner-Garden & Frommer islands.

**Independent implementations read:** lucasnell/TaJoCGI `pyFuns.py` (raw.githubusercontent.com; Saxonov expected, thresholds 55/0.65 at every step, 500-bp filter last, resume at the trimmed end) and cpgisle-core 0.3.2 `detect/window.rs` (static.crates.io; clean-room; per-window `min_window_cpg` 7; `ggf` = union of passing windows). Neither was executed (auto-mode refused running downloaded code); the oracle is a brute-force transcription of the legend (`my_oracle.py`, scratch). EMBOSS 6.6.0 `newcpgreport` was run: it is a different algorithm (100-bp window, 10-window average) and reports different boundaries (e.g. 315..966 vs 244..1051 on the same sequence).

### CpG-island variants (audit R2-A8, opened 2026-12-25)

- **Saxonov et al. 2006 full text** (NLM digital-collections OCR of PNAS 103:1412, https://collections.nlm.nih.gov/ocr/nlm:nlmuid-101584580X172-doc, reachable; pnas.org returned 403): Methods — "Normalized CpG fraction was computed as (observed CpG)/(expected CpG), where expected CpG was calculated as (GC content/2)²"; Table 1 (length, GC content, observed CpG fraction, normalized CpG fraction): genome 0.38/0.009/0.25, 1 kb upstream 0.53/0.042/0.60, 1 kb downstream 0.45/0.013/0.26, transcription units 0.42/0.011/0.26, exons 0.50/0.028/0.45, introns 0.41/0.010/0.24 — all reproduced by 4·CpG·N/(C+G)² (computed 0.249, 0.598, 0.257, 0.249, 0.448, 0.238). lucasnell/TaJoCGI `pyFuns.py` (`obsExp = (CpG/n)/(gc/2)**2`, "formula is from 10.1073/pnas.0510310103") evaluated in Python as the numeric oracle.
- **EMBOSS 6.6.0**: sources `emboss/newcpgreport.c`, `emboss/cpgplot.c` read from raw.githubusercontent.com (kimrutherford/EMBOSS); the apt package `emboss 6.6.0` (`newcpgreport`) executed as the oracle (`-window -shift -minlen -minoe -minpc`, FT `CpG island a..b` lines).
- **UCSC kent** `src/utils/cpgIslandExt/cpg_lh.c`, `readseq.c` (raw.githubusercontent.com, ucscGenomeBrowser/kent): Larsen et al. 1992 running score (CPGSCORE 17, −1), recursion, G-G&F O/E (A. Hinrichs 2004), BED conversion in the usage text. Oracle: the original program, built with `gcc -O1 -o cpg_lh cpg_lh.c readseq.c -lm` from the downloaded source and run on `TestData/CpGIslands/sequences.tsv` (FASTA-ised; 32 sequences, 29 islands; `tools/review/oracles/B15/cpg_lh_oracle.sh`). Its output equals `ucsc_cpg_lh.tsv` (`start = $2−1`, `end = $3`) and the GC / obs-exp columns of `ucsc_cpg_lh_stats.tsv`; the C# port agrees on all (B15 F117). An earlier line-by-line Python transcription gave the same islands.

### Saxonov S, Berg P, Brutlag DL (2006) — Alternative formula

**URL:** https://doi.org/10.1073/pnas.0510310103
**Accessed:** 2026-02-13
**Authority rank:** 1 (Peer-reviewed paper)

**Key Extracted Points:**

1. **Alternative expected formula:** Expected = ((C + G) / 2)² / L.
2. **Genome-wide analysis:** Distinguished two classes of promoters based on CpG content.

---

## Documented Corner Cases and Failure Modes

### From Wikipedia / Gardiner-Garden & Frommer (1987)

1. **No CpG in sequence:** When a sequence contains no CpG dinucleotides, the O/E ratio is 0.
2. **No C or G in sequence:** When either C or G count is zero, the expected value is 0; the O/E ratio should return 0 (division by zero guard).
3. **Sequence too short:** CpG island detection requires minimum window size (≥200 bp by definition). Sequences shorter than the minimum length cannot contain a CpG island.
4. **GpC vs CpG:** GpC (guanine then cytosine) is NOT a CpG site. Only the 5'→3' C-then-G pattern qualifies.
5. **Case sensitivity:** Biological sequence data may be in mixed case; implementation must handle both.
6. **Adjacent CpG sites:** The sequence "CGCG" contains two CpG sites at positions 0 and 2 — not overlapping, since each CpG is a distinct 2-nucleotide window.
7. **Single nucleotide input:** A sequence of length 1 cannot contain any dinucleotide, so it yields 0 CpG sites.

---

## Test Datasets

### Dataset 1: CGCG repeat (synthetic)

**Source:** Hand-derived from CpG definition

| Parameter | Value |
|-----------|-------|
| Sequence | `CGCGCGCGCGCGCGCGCGCG` (20 bp) |
| CpG count | 10 (at positions 0, 2, 4, 6, 8, 10, 12, 14, 16, 18) |
| C count | 10 |
| G count | 10 |
| Expected | (10 × 10) / 20 = 5.0 |
| O/E ratio | 10 / 5.0 = **2.0** |
| GC content | 100% |

### Dataset 2: AT-only (synthetic)

**Source:** Hand-derived — trivial case

| Parameter | Value |
|-----------|-------|
| Sequence | `AATTAATTAATTAATTAATT` (20 bp) |
| CpG count | 0 |
| O/E ratio | **0.0** |

### Dataset 3: Mixed sequence (synthetic)

**Source:** Hand-derived from CpG definition

| Parameter | Value |
|-----------|-------|
| Sequence | `ACGTCGACG` (9 bp) |
| CpG positions | 1, 4, 7 |
| CpG count | 3 |
| C count | 3 |
| G count | 3 |
| Expected | (3 × 3) / 9 = 1.0 |
| O/E ratio | 3 / 1.0 = **3.0** |

### Dataset 4: Minimal CpG (synthetic)

**Source:** Hand-derived

| Parameter | Value |
|-----------|-------|
| Sequence | `ACGT` (4 bp) |
| CpG positions | 1 |
| CpG count | 1 |
| C count | 1 |
| G count | 1 |
| Expected | (1 × 1) / 4 = 0.25 |
| O/E ratio | 1 / 0.25 = **4.0** |

### Dataset 5: Known CpG island behavior

**Source:** Gardiner-Garden & Frommer (1987) criteria

| Parameter | Value |
|-----------|-------|
| Input | 400 bp of "CGCG" repeats |
| Expected: is CpG island? | Yes — Length ≥200, GC = 100% > 50%, O/E = 2.0 > 0.6 |

---

## Assumptions

None — all algorithm behavior is formally defined by Gardiner-Garden & Frommer (1987) and confirmed by Takai & Jones (2002) and Wikipedia's cited primary sources. Threshold operators (≥) confirmed by Takai & Jones (2002) explicit citation: "length ≥ 200 bp, ObsCpG/ExpCpG ≥ 0.6, and %GC ≥ 50%".

---

## Test Coverage Traceability

All recommendations implemented in `EpigeneticsAnalyzer_CpGDetection_Tests.cs` (24 tests).

| Evidence Point | Test Coverage |
|---------------|---------------|
| CpG = C followed by G in 5'→3' | M1, M2, M3, M6, M7, M18 |
| Gardiner-Garden & Frommer O/E formula | M9, M11, M12 |
| CpG island: ≥200 bp, GC% ≥ 50%, O/E ≥ 0.6 | M15, M16, M17, S4 |
| Null/empty input handling | M4a, M4b, M13, C2 |
| Case insensitivity | M5, S2 |
| Edge cases (single char, no G, minimal CG) | M8, M14, S1, C1 |
| GpC ≠ CpG | M18 |
| AT-only → O/E = 0 | M10 |

---

## References

1. Gardiner-Garden M, Frommer M (1987). "CpG islands in vertebrate genomes." J Mol Biol. 196(2):261–282. https://doi.org/10.1016/0022-2836(87)90689-9
2. Takai D, Jones PA (2002). "Comprehensive analysis of CpG islands in human chromosomes 21 and 22." Proc Natl Acad Sci USA. 99(6):3740–5. https://doi.org/10.1073/pnas.052410099
3. Saxonov S, Berg P, Brutlag DL (2006). "A genome-wide analysis of CpG dinucleotides in the human genome distinguishes two distinct classes of promoters." Proc Natl Acad Sci USA. 103(5):1412–1417. https://doi.org/10.1073/pnas.0510310103
4. Wikipedia. "CpG site." https://en.wikipedia.org/wiki/CpG_site (accessed 2026-02-13). Cites [13] Gardiner-Garden & Frommer (1987), [14] Saxonov et al. (2006), [18] Takai & Jones (2002).

---
