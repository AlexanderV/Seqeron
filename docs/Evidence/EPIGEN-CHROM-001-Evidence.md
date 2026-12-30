# Evidence Artifact: EPIGEN-CHROM-001

**Test Unit ID:** EPIGEN-CHROM-001
**Algorithm:** Chromatin State Prediction from histone modification marks
**Date Collected:** 2026-06-13

---

## Online Sources

### Ernst & Kellis — ChromHMM software documentation (binarization model)

**URL:** http://compbio.mit.edu/ChromHMM/
**Accessed:** 2026-06-13
**Authority rank:** 3 (reference implementation / canonical project documentation)
**Retrieved how:** WebSearch `Ernst Kellis ChromHMM discovery characterization chromatin states combinatorial histone modification Nature Methods 2012`, then WebFetch of `http://compbio.mit.edu/ChromHMM/` (after a 301 redirect from the https URL).

**Key Extracted Points:**

1. **Binary mark model:** ChromHMM "is based on a multivariate Hidden Markov Model that explicitly models the presence or absence of each chromatin mark." Each mark contributes to a state as a present/absent (1/0) call, not a continuous value.
2. **Binarization step:** Before learning states, raw signal is converted to present/absent calls per mark via the `BinarizeBed` / `BinarizeBam` commands; the `LearnModel` step then operates on these binary calls. This justifies treating chromatin-state prediction as a function of binarized (present/absent) marks rather than raw magnitudes.

### Ernst & Kellis (2012) — ChromHMM: automating chromatin-state discovery and characterization

**URL:** https://www.nature.com/articles/nmeth.1906 (DOI https://doi.org/10.1038/nmeth.1906)
**Accessed:** 2026-06-13
**Authority rank:** 1 (peer-reviewed, Nature Methods)
**Retrieved how:** WebSearch `Ernst Kellis ChromHMM discovery characterization chromatin states combinatorial histone modification Nature Methods 2012` returning the Nature Methods article record (vol 9, pp. 215–216, 2012).

**Key Extracted Points:**

1. **Combinatorial patterns define states:** Chromatin states are the "major re-occurring combinatorial and spatial patterns of marks"; states "often capture known classes of genomic elements such as promoters, enhancers, transcribed, repressed, and repetitive regions."
2. **Marks model presence/absence:** the model "explicitly models the presence or absence of each chromatin mark" — confirming the binary treatment used here.

### Roadmap Epigenomics — Chromatin state learning (15-state and 18-state model definitions)

**URL:** https://egg2.wustl.edu/roadmap/web_portal/chr_state_learning.html
**Accessed:** 2026-06-13
**Authority rank:** 2 (consortium standard / official Roadmap Epigenomics reference)
**Retrieved how:** WebSearch result for the Roadmap 18-state model, then WebFetch of the chromatin state learning portal page.

**Key Extracted Points:**

1. **Core 15-state model marks:** five marks — H3K4me3, H3K4me1, H3K36me3, H3K27me3, H3K9me3.
2. **Expanded 18-state model marks:** six marks — H3K4me3, H3K4me1, **H3K27ac**, H3K36me3, H3K27me3, H3K9me3. These are exactly the six marks taken by the implementation's `PredictChromatinState`.
3. **State → characteristic mark mapping (core model):**
   - TssA "Active TSS" → H3K4me3
   - Tx "Strong transcription" / TxWk "Weak transcription" → H3K36me3
   - Enh "Enhancers" / EnhG "Genic enhancers" → H3K4me1
   - Het "Heterochromatin" → H3K9me3
   - TssBiv "Bivalent/Poised TSS" → H3K4me3 + H3K27me3
   - EnhBiv "Bivalent Enhancer" → H3K4me1 + H3K27me3
   - ReprPC "Repressed PolyComb" / ReprPCWk → H3K27me3
   - Quies "Quiescent/Low" → no enrichment
4. **18-state addition:** adding H3K27ac subdivides enhancers/TSS into active vs weak (active enhancer = H3K4me1 with H3K27ac present).

### H3K4me3 — Wikipedia (citing primary literature)

**URL:** https://en.wikipedia.org/wiki/H3K4me3
**Accessed:** 2026-06-13 · re-fetched 2026-10-14 (SRC citation audit: supports the claims above)
**Authority rank:** 4 (Wikipedia citing primary: Liang et al. 2004, PNAS)
**Retrieved how:** WebFetch of the Wikipedia H3K4me3 article.

**Key Extracted Points:**

1. **Active promoter mark:** H3K4me3 "is highly enriched at active promoters near transcription start sites (TSS) and positively correlated with transcription."
2. **Primary citation:** Liang et al. (2004), PNAS 101(19):7357–7362, "Distinct localization of histone H3 acetylation and H3-K4 methylation to the transcription start sites in the human genome."

### H3K4me1 — Wikipedia (citing primary literature)

**URL:** https://en.wikipedia.org/wiki/H3K4me1
**Accessed:** 2026-06-13 · re-fetched 2026-10-14 (SRC citation audit: supports the claims above)
**Authority rank:** 4 (Wikipedia citing primary: Rada-Iglesias 2018, Nature Genetics)
**Retrieved how:** WebFetch of the Wikipedia H3K4me1 article.

**Key Extracted Points:**

1. **Enhancer mark:** "H3K4me1 is enriched at active and primed enhancers."
2. **Primary citation:** Rada-Iglesias A (2018), Nature Genetics 50(1):4–5, "Is H3K4me1 at enhancers correlative or causative?"

### H3K27ac — Wikipedia (citing primary literature)

**URL:** https://en.wikipedia.org/wiki/H3K27ac
**Accessed:** 2026-06-13 · re-fetched 2026-10-14 (SRC citation audit: supports the claims above)
**Authority rank:** 4 (Wikipedia citing primary: Creyghton et al. 2010, PNAS)
**Retrieved how:** WebFetch of the Wikipedia H3K27ac article.

**Key Extracted Points:**

1. **Active enhancer mark:** H3K27ac is "an active enhancer mark" and "separates active from poised enhancers and predicts developmental state." H3K27ac present on an enhancer (H3K4me1) marks it as active; absent leaves it weak/poised.
2. **Primary citation:** Creyghton MP et al. (2010), PNAS 107(50):21931–21936, "Histone H3K27ac separates active from poised enhancers and predicts developmental state."

### H3K27me3 — Wikipedia (citing primary literature)

**URL:** https://en.wikipedia.org/wiki/H3K27me3
**Accessed:** 2026-06-13 · re-fetched 2026-10-14 (SRC citation audit: supports the claims above)
**Authority rank:** 4 (Wikipedia citing primary: Ferrari et al. 2014, Molecular Cell)
**Retrieved how:** WebFetch of the Wikipedia H3K27me3 article.

**Key Extracted Points:**

1. **Polycomb repression mark:** H3K27me3 "is associated with the downregulation of nearby genes via the formation of heterochromatic regions"; deposited by the Polycomb complex (PRC2). Roadmap maps it to the ReprPC "Repressed PolyComb" state.
2. **Primary citation:** Ferrari KJ et al. (2014), Molecular Cell 53(1):49–62.

### H3K9me3 — Wikipedia (citing primary literature)

**URL:** https://en.wikipedia.org/wiki/H3K9me3
**Accessed:** 2026-06-13 · re-fetched 2026-10-14 (SRC citation audit: supports the claims above)
**Authority rank:** 4 (Wikipedia citing primary: Nicetto et al. 2019, Science)
**Retrieved how:** WebFetch of the Wikipedia H3K9me3 article.

**Key Extracted Points:**

1. **Heterochromatin mark:** H3K9me3 "is often associated with heterochromatin." Roadmap maps it to the Het "Heterochromatin" state.
2. **Primary citation:** Nicetto D et al. (2019), Science 363(6424):294–297.

### H3K36me3 — Wikipedia + Journal of Human Genetics review

**URL:** https://en.wikipedia.org/wiki/H3K36me3 ; https://www.nature.com/articles/jhg201366
**Accessed:** 2026-06-13
**Authority rank:** 4 (Wikipedia) / 1 (Kimura 2013, J Hum Genet review — record retrieved; full text gated)
**Retrieved how:** WebFetch of the Wikipedia H3K36me3 article; WebSearch surfaced the J Hum Genet review whose abstract states gene bodies of actively transcribed genes carry H3K36me3 (full text behind a login redirect, so only the search-surfaced statement is used; the Roadmap Tx/TxWk mapping is the load-bearing source).

**Key Extracted Points:**

1. **Transcribed gene body mark:** H3K36me3 is "often associated with gene bodies"; the J Hum Genet review states "Gene bodies of actively transcribed genes are associated with trimethylated H3K36 (H3K36me3)." Roadmap maps it to the Tx "Strong transcription" / TxWk states.

### B15 review (2026-10-16) — sources opened and reference oracles

| Source | How opened | Used for |
|---|---|---|
| Roadmap Epigenomics `model_15_coreMarks.txt`, `emissions_15_coreMarks.txt`, `labelmap_15_coreMarks.tab`, `model_18_core_K27ac.txt`, `emissions_18_core_K27ac.txt`, `labelmap_18_core_K27ac.tab` (`egg2.wustl.edu/roadmap/data/byFileType/chromhmmSegmentations/ChmmModels/{coreMarks,core_K27ac}/jointModel/final/`) | curl, neutral User-Agent | the real ChromHMM model parameters (probinit, transitions, Bernoulli emissions) embedded in the library; sha256 in `src/.../Data/roadmap_chromhmm_models.LICENSE.md` |
| `ChromHMM.jar` v1.28 (`raw.githubusercontent.com/jernst98/ChromHMM/master/ChromHMM.jar`) + `ChromHMM_manual.pdf` (`compbio.mit.edu/ChromHMM/`) | curl; `java -jar ChromHMM.jar MakeSegmentation / BinarizeSignal` run | numerical oracle for posterior decoding, segmentation, Poisson binarization (rules established by black-box runs: present iff count ≥ max{t : P(X≥t) ≥ p}, λ = mean count; control: λ_i = mean · s_i/mean(s), s_i = Σ_{|k−i|≤w}(c_k+u)/(2w+1); `-f`: count ≥ fold·λ; `-g`: count ≥ g; count 0 never present; missing −1 → 2) |
| MACS3 3.1.0 (`pip install macs3`; sdist `MACS3/Signal/BedGraph.py` `call_peaks`/`__close_peak`) | PyPI, `macs3 bdgpeakcall` run | numerical oracle for `FindAccessibleRegions` (cutoff `>=`, gap `<= max_gap`, length `>= min_length`, summit = middle tied maximum) |
| Akbari et al. 2022, eLife 11:e77898 (`api.elifesciences.org/articles/77898`) | curl (JSON body) | allelic-DMR criterion p < 0.001 and \|Δ methylation\| > 0.20; well-characterised imprinted DMRs show 0.35–0.65 partial methylation |
| Court et al. 2014, Genome Res 24:554 | WebSearch snippets only (publisher pages 429/403) | screen: ≥ 3 consecutive probes with mean \|Δβ\| > 0.3 between UPD samples, intermediate average 0.25–0.75 |
| Luedi et al. 2005/2007 (Genome Res 15:875, 17:1723) | **Opened (audit A19):** 2005 full text PMC1142478 and 2007 full text PMC2099581 (pmc.ncbi.nlm.nih.gov, 200), 2005 Supplemental Tables 1–6 (geneimprint.com/media/pdfs/15930497_supplement.pdf, 24 pp.) | 2005: imprinted-vs-not model = Equbits Foresight SVM, linear-kernel selection of 722 features then an **RBF** SVM (Methods); Suppl. Table 4 lists the 722 linear-selection weights only (no support vectors, α, γ, bias, unit-length scaling constants); parental-preference model = linear SVM on the top 30 features (Suppl. Table 5 weights) without intercept/scaling and with features from RepeatMasker orientation ratios + RGSiteScan TFBS + an Equbits-trained methylation-prone CpG classifier on Ensembl 16.30. 2007: Equbits + SMLR, each with linear and RBF kernels (820/626 retained features), human Ensembl v20 features; the SMLR code/data/scripts are said to be at cs.duke.edu/~amink (host unreachable: curl 000/503; web.archive.org 403 through the proxy; genome.cshlp.org 429/403/404; supplement DC1 404; sourceforge/pypi search: no SMLR package). **Extended retry (audit R4-A11, 2026-12-30, neutral UA `Seqeron-review/1.0`):** Europe PMC REST `…/PMC1142478|PMC2099581/supplementaryFiles` and `/fullTextXML` = HTTP 500 (error page; the `search?query=EXT_ID:15930497` endpoint works but lists no supplement); `genome.cshlp.org/content/15/7/875/suppl/DC1` and `/17/12/1723/suppl/DC1` = 404; PMC article pages (pmc.ncbi.nlm.nih.gov, 200) link only the PDFs and the author's `cs.duke.edu/~amink[/software/]` (301 to `users.cs.duke.edu`, connection fails, 000); `sites.duke.edu/hartemink` 404; GitHub repository search `SMLR` (only generic `KamitaniLab/smlr`, `mjduarterosa/SMLR-Matlab`: untrained solvers, no Luedi model/data), `luedi imprinting svm` / `imprinting classifier genome SVM` 0 hits; Zenodo search (imprinted genes SVM / Luedi: unrelated records only); figshare API search 404; PyPI `smlr` = unrelated compression tool; CRAN package list (only `ImprintCapASM`, an allele-specific-methylation tool, not Luedi) and Bioconductor landing (no imprint-classifier package); kipoi.org (no imprinting model; model table 404); geneimprint supplement PDF (200, the same 24 pp. weights-only tables). No file with support vectors, α, γ/kernel width, bias or scaling constants exists at any reachable location. **BLOCKED**: the trained RBF models and the feature-extraction inputs are not obtainable, so no oracle can be built — not implemented |
| AIMER (R2-A1): Luo et al. 2024 Comput Struct Biotechnol J 23:566–576 (PMC10809074 full text, `pmc.ncbi.nlm.nih.gov/articles/PMC10809074/`, 200) + supplement `mmc1.zip` (Europe PMC REST `…/europepmc/webservices/rest/PMC10809074/supplementaryFiles`, 200 on retry; Supplementary Fig. S1 flow chart, Tables S1–S5); ZhaoLab-TMU/AIMER 0.1.1 repository (README, `examples/` inputs and shipped outputs; MIT) | Methods 2.3–2.5 and Fig. S1 | **Specified by the paper:** EM of the two-group Bernoulli mixture (E/M formulas, ≤ 100 cycles, diff = \|m1−m2\|), valid bin 0.85/0.3, gap < 700, final filters 0.9/10/0.4, longest region, logistic regression on (diff, length, CpG, ratio) with gene / known-DMR / tissue annotation → implemented (`EpigeneticsAnalyzer.AlleleSpecificMethylation.cs`; EM locked to an independent numpy transcription, bin_extension checked on the shipped example: 6 of 9 regions exact). **Not specified, hence caller-supplied / declared (BLOCKED per piece):** the five get_amr coefficients (the package ships Python source only as compiled Cython `.so`; reading constants out of a compiled binary was ruled out for this work), the sliding of the 300-bp window and the read-to-bin assignment (an independent re-derivation from the shipped BAM reproduces the shipped per-bin read counts in 61 of 239 bins and the shipped bin start coordinates in none of the tiling variants tried), EM start/tolerance (random start in the reference), the boundary-bin rule of bin_extension (3 of 9 shipped regions differ: chr6, chr8, chr13 — the example was run with `-r 0.4 -d 0.9 -g 700 -c 10` but its chr8/chr13 regions have mean ratio 0.39), and the exact annotation semantics (no shipped output has Gene/Known/Tissue columns) |

Not reachable: `pmc.ncbi.nlm.nih.gov`, `genome.cshlp.org` (HTTP 429), `cell.com` (403).

---

## Documented Corner Cases and Failure Modes

### From ChromHMM (Ernst & Kellis 2012) / Roadmap

1. **No mark present (Quiescent/Low):** When no mark exceeds the presence call, Roadmap assigns the Quies "Quiescent/Low — no enrichment" state. Our analogue is `LowSignal`.
2. **Co-occurring active + repressive marks (bivalent):** H3K4me3 together with H3K27me3 is the canonical *bivalent/poised* TSS signature (Roadmap TssBiv), not a contradiction — must be classified as bivalent rather than as either active or repressed alone.
3. **Combinatorial precedence:** A state is defined by a *combination* of marks; a promoter signature (H3K4me3) must take precedence over an enhancer signature (H3K4me1) when both are present at the same locus, matching the Roadmap TSS-vs-enhancer distinction (promoter marks dominate).

### From the binarization model

1. **Magnitude is not ordinal beyond the threshold:** Once a mark is "present" (above the call), increasing its magnitude does not change the state. State is a function of the *set* of present marks (ChromHMM binary model), so two inputs with the same present/absent pattern yield the same state.

---

## Test Datasets

### Dataset: Canonical Roadmap chromatin-state signatures (present/absent marks)

**Source:** Roadmap Epigenomics chromatin state learning (15/18-state models); per-mark primaries above.

| Present marks (above call) | Expected state |
|----------------------------|----------------|
| H3K4me3 (+H3K27ac) | ActivePromoter (TssA) |
| H3K4me3 only | ActivePromoter (TssA) |
| H3K4me1 + H3K27ac | ActiveEnhancer (active Enh) |
| H3K4me1, no H3K27ac | WeakEnhancer (poised/weak Enh) |
| H3K36me3 | Transcribed (Tx) |
| H3K27me3 (alone) | Repressed (ReprPC) |
| H3K9me3 (alone) | Heterochromatin (Het) |
| H3K4me3 + H3K27me3 | BivalentPromoter (TssBiv) |
| H3K4me1 + H3K27me3 | BivalentEnhancer (EnhBiv) |
| none | LowSignal (Quies) |

---

## Assumptions

0. **(B15, 2026-10-16) Superseded for the full model:** ChromHMM's own binarization (Poisson tail, `BinarizeReadCounts`) and the published Roadmap emission/transition parameters are now implemented; the assumptions below concern only the *six-signal signature table* `PredictChromatinState`, whose fixed numeric threshold (default 0.5) and promoter-over-enhancer precedence are not from the model (the 18-state model assigns H3K4me3+H3K4me1 to TssFlnk/TssFlnkD/TssFlnkU, i.e. the promoter family, consistent with Assumption 2).

1. **ASSUMPTION: presence-call threshold value** — ChromHMM performs binarization with a Poisson background model from raw read counts; a single fixed numeric threshold on an already-normalized [0,1] signal is not specified by the sources. The implementation exposes the presence threshold as a caller-supplied parameter (default 0.5 on a normalized [0,1] enrichment signal) and documents it; the *state-assignment logic given the present/absent pattern* is fully source-backed and is what the tests verify. Tests choose mark magnitudes unambiguously above/below the call so the result does not depend on the exact default.

2. **ASSUMPTION: precedence of promoter over enhancer when both H3K4me3 and H3K4me1 are present without repressive marks** — Roadmap separates TSS (H3K4me3) from enhancer (H3K4me1) states; when both active marks co-occur at one locus we classify as promoter (H3K4me3 dominates), consistent with TSS states ranking above enhancer states in the Roadmap mnemonic ordering. Marked as assumption because Roadmap derives this from spatial HMM context, not a single-locus rule.

---

## Recommendations for Test Coverage

1. **MUST Test:** Each canonical single/combination mark signature maps to its Roadmap state (table above). — Evidence: Roadmap state definitions + per-mark primaries.
2. **MUST Test:** Bivalent signature (H3K4me3 + H3K27me3) → BivalentPromoter, not ActivePromoter or Repressed. — Evidence: Roadmap TssBiv.
3. **MUST Test:** No mark present → LowSignal. — Evidence: Roadmap Quies.
4. **MUST Test:** Binary invariance — same present/absent pattern, different magnitudes → same state. — Evidence: ChromHMM binary model.
5. **SHOULD Test:** `AnnotateHistoneModifications` assigns each region the state of its single mark (delegation/per-mark mapping). — Rationale: it labels regions by mark identity.
6. **SHOULD Test:** `FindAccessibleRegions` merges contiguous above-threshold positions into one region and excludes sub-`minWidth` regions. — Rationale: peak-calling contract.
7. **COULD Test:** Negative/zero signals treated as absent. — Rationale: robustness.

---

## References

1. Ernst J, Kellis M (2012). ChromHMM: automating chromatin-state discovery and characterization. Nature Methods 9(3):215–216. https://doi.org/10.1038/nmeth.1906
2. Ernst J, Kellis M. ChromHMM software and manual (binarization: present/absent marks). http://compbio.mit.edu/ChromHMM/
3. Roadmap Epigenomics Consortium. Chromatin state learning (15-state core and 18-state expanded models). https://egg2.wustl.edu/roadmap/web_portal/chr_state_learning.html
4. Liang G et al. (2004). Distinct localization of histone H3 acetylation and H3-K4 methylation to the transcription start sites in the human genome. PNAS 101(19):7357–7362. https://doi.org/10.1073/pnas.0401866101
5. Rada-Iglesias A (2018). Is H3K4me1 at enhancers correlative or causative? Nature Genetics 50(1):4–5. https://doi.org/10.1038/s41588-017-0018-3
6. Creyghton MP et al. (2010). Histone H3K27ac separates active from poised enhancers and predicts developmental state. PNAS 107(50):21931–21936. https://doi.org/10.1073/pnas.1016071107
7. Ferrari KJ et al. (2014). Polycomb-dependent H3K27me1 and H3K27me2 regulate active transcription and enhancer fidelity. Molecular Cell 53(1):49–62. https://doi.org/10.1016/j.molcel.2013.10.030
8. Nicetto D et al. (2019). H3K9me3-heterochromatin loss at protein-coding genes enables developmental lineage specification. Science 363(6424):294–297. https://doi.org/10.1126/science.aau0583
9. Kimura H (2013). Histone modifications for human epigenome analysis. Journal of Human Genetics 58(7):439–445. https://doi.org/10.1038/jhg.2013.66

---

## Audit A14 + A15 (B15, 2026-12-23)

- **Court et al. 2014, Genome Res 24:554 — opened** (https://pmc.ncbi.nlm.nih.gov/articles/PMC3975056/, full text): "Loci were identified which contained at least three Infinium probes with an average minimal difference of 0.3 β-values (absolute methylation difference >30%) between reciprocal genome-wide UPD leukocyte samples"; Methods: "three consecutive probes with an average β-value difference greater than 0.3 (Limma linear model P < 0.05)", plus "the average of three consecutive probes for the normal leukocytes is between the values for the reciprocal genome-wide UPDs" and "within the 0.25–0.75 intermediate methylation range". Implemented as `ImprintingCriterion.Court2014` (Limma leg not evaluable without per-probe data).
- Akbari et al. 2022 eLife 11:e77898 (opened earlier, F29): allelic DMR p < 0.001, |Δ| > 0.20 → `Akbari2022Delta` (Δ leg) and `PredictImprintedGenesFromAlleleCounts` (both legs).
- MACS `bdgpeakcall` output is a narrowPeak → `AccessibilityRegion.PeakType = "narrowPeak"`; the Strong/Moderate/Weak tiers had no source and were removed.
- Roadmap 15-/18-state ChromHMM models (already embedded, F26): single-locus decode is the sourced path for `PredictChromatinState`/`AnnotateHistoneModifications`; oracle = numpy decode of the model files over all 64/32 patterns.

## Audit A9 + A10 (ChromHMM learning and utilities)

- **ChromHMM v1.28 source — opened** (raw.githubusercontent.com/jernst98/ChromHMM/master/edu/mit/compbio/ChromHMM/{ChromHMM,StateAnalysis,BrowserOutput,Util,NestedEliminateInitialize,Preprocessing}.java): initialisation, incremental EM, transition elimination, state ordering, enrichment and browser-file definitions. ChromHMM is GPL-3; the C# code is an independent implementation of the documented behaviour.
- **Roadmap colormaps — opened** (egg2.wustl.edu/roadmap/data/byFileType/chromhmmSegmentations/ChmmModels/{coreMarks,core_K27ac}/jointModel/final/{colormap,labelmap}_*.tab).
- **Oracle:** `ChromHMM.jar` v1.28 on synthetic binarized data (4 files, 4 marks, seeded generator); outputs committed under `tests/Seqeron/Seqeron.Genomics.Tests/TestData/Epigenetics/ChromHmmLearn/`.

## Audit A26 (B15): float32 parity and callpeak

- MACS3 3.1.0 (PyPI): `BedGraph.py` (float32 bedGraph values and cutoff); `PeakDetect.py`, `CallPeakUnit.py`, `PileupV2.py`, `PeakModel.py`,
  `PairedEndTrack.py` (callpeak stages; the paired-end control sum is held in an integer). CLI `macs3 bdgpeakcall` / `callpeak` used as oracle
  on generated data: 10 float32 cases and 21 callpeak parameter sets, all equal.

## Audit R2-A3 (B15): remaining callpeak modes, parsers, bdgcmp, refinepeak

- MACS3 3.1.0 (PyPI, plain-text `.py` sources of the Cython modules; compiled objects were not inspected): `Signal/CallPeakUnit.py`
  (`__close_peak_with_subpeaks`, `call_broadpeaks`, `__pre_computes`), `Signal/SignalProcessing.py` (`maxima`, `savitzky_golay_order2_deriv1`,
  `enforce_peakyness`), `IO/PeakIO.py` (narrowPeak/broadPeak/gappedPeak writers, `filter_fc`), `Signal/PeakDetect.py` (broad levels),
  `Signal/FixWidthTrack.py` / `PairedEndTrack.py` (`sample_percent`), `IO/Parser.py` (BED/BEDPE/SAM), `Commands/callpeak_cmd.py`,
  `Commands/bdgcmp_cmd.py`, `Signal/BedGraph.py` (`make_ScoreTrackII_for_macs`), `Signal/ScoreTrack.py` (`compute_*`, `make_pq_table`),
  `Signal/Prob.py`, `Commands/refinepeak_cmd.py` (`find_summit`), `Signal/FixWidthTrack.py` (`compute_region_tags_from_peaks`).
- numpy 2.5.3 `RandomState.shuffle` / `random_interval` (legacy Fisher-Yates), checked on seeds 7, 0, 123 and `MT19937(SeedSequence(5))`.
- Oracles: `macs3 callpeak` (27 mode runs, 6 parser runs), `macs3 bdgcmp` (7 track pairs, 40 method outputs), `macs3 refinepeak` (4 sets);
  generators `macs3_callpeak_modes_simulate.py`, `macs3_callpeak_parsers_simulate.py`, `macs3_bdgcmp_simulate.py`, `macs3_refinepeak_simulate.py`
  under `tests/Seqeron/Seqeron.Genomics.Tests/TestData/Epigenetics/`.
- Finding in the oracle: MACS3 3.1.0 `SAMParser.fw_parse_line` raises `TypeError` for every reverse-strand read, so reverse-strand SAM
  semantics are checked through `samtools view -b` + `macs3 -f BAM` (same flag filter and 5' rule).

## Audit R3-A1 (B15): `callpeak --ratio` and `--SPMR`

- MACS3 3.1.0 (PyPI, plain-text `.py` sources; compiled objects were not inspected): `Signal/PeakDetect.py` (`__call_peaks_w_control`: `if self.opt.ratio != 1.0:
  self.ratio_treat2control = self.opt.ratio`, then `treat_scale = 1/ratio` / the control window scales; `__call_peaks_wo_control` ignores it), `Signal/CallPeakUnit.py`
  (`__write_bedGraph_for_a_chromosome`: `denominator = treat.total/1e6` if `treat_scaling_factor == 1` else `ctrl.total/1e6` when `save_SPMR`; float32 divisor),
  `Commands/callpeak_cmd.py` (`tocontrol`), `Utilities/OptValidator.py`, the `macs3` CLI script (argparse groups), `macs3 callpeak --help` and `macs3 bdgcmp --help` (`-S`).
- Finding: `--ratio` is listed under "Obsolete options ... now it won't have any effect" in `--help`, but `PeakDetect.py` applies it and every output changes
  (checked: `--ratio 2` 16 -> 12 peaks, `--ratio 0.5` -> 75 peaks on one simulated set); the library follows the code and the output.
- Oracle: `macs3 callpeak -B` on 32 simulated sets (19 `--ratio`, 16 `--SPMR`) and `macs3 bdgcmp -m ppois -S depth` on the 12 SPMR sets with a control;
  generator `macs3_callpeak_scaling_simulate.py`, data `macs3_callpeak_scaling_oracle.tsv.gz` under `tests/Seqeron/Seqeron.Genomics.Tests/TestData/Epigenetics/`.

## Audit R5-A5 (B15): the text files of `macs3 callpeak`

- MACS3 3.1.0 (PyPI, plain-text `.py` sources; compiled objects were not inspected): `Commands/callpeak_cmd.py` (run: `tagsinfo`, shift / `d` / alternative-size / `--nolambda` header lines, the output order, `score_column`),
  `Utilities/OptValidator.py` (`argtxt`, file names), `IO/PeakIO.py` (`write_to_xls`, `write_to_narrowPeak`, `write_to_summit_bed`, `BroadPeakIO.write_to_xls` / `write_to_broadPeak` / `write_to_gappedPeak`, `subpeak_letters`,
  `"%.6g"` / `round(pileup, 2)`), `IO/OutputWriter.py` (`model2r_script`), `Signal/CallPeakUnit.py` (`__write_bedGraph_for_a_chromosome`, the track lines, the cutoff-analysis table), `Signal/PeakModel.py`
  (`__paired_peak_model`, `smooth`). OpenBLAS 0.3.x `kernel/x86_64/ddot.c`, `ddot_microk_skylakex-2.c`, `ddot_microk_haswell-2.c` (raw.githubusercontent.com, plain C source) for the summation order of `numpy.correlate`.
  NumPy 2.5.3 source behaviour of `mean` / `std` (pairwise summation) was checked by running NumPy and an emulation side by side.
- Oracle: `macs3 callpeak -B` on the 80 simulated sets of the callpeak / modes / scaling oracles + 7 `--trackline` variants + 3 `OPENBLAS_CORETYPE=Haswell` model runs (generator `macs3_callpeak_files_simulate.py`, data
  `macs3_callpeak_files_oracle.jsonl.gz`): all files stored as text (the two bedGraph tracks for 12 cases to keep the oracle at 0.95 MB).
- Findings: (1) `_model.r` prints `ycorr` at full precision and its last digits depend on the BLAS kernel NumPy was built for: `OPENBLAS_CORETYPE=Haswell` changes 598 of the 1200 values of the same run, `Zen` equals Haswell,
  `Nehalem` 807 and `Sandybridge` 634 differ again. The host that generated the oracle is AVX-512 (SkylakeX kernel); an emulation of that kernel (FMA accumulators 8 lanes x 4 for 32 elements, 4 lanes x 4 for 16, FMA tail) and of the
  Haswell kernel (non-fused tail) reproduces the numbers to the last bit (0 / 1200 and 0 / 1200 differences). (2) The 11-point `smooth` (`np.convolve`) is a plain left-to-right sum without FMA (checked), `mean` / `std` of the
  profiles are numpy's pairwise sums. (3) MACS3 writes the bytes object of the name into the bedGraph track line (`for 'b'x''`), reproduced. (4) `# Larger dataset will be randomly sampled ...` is written whenever `--down-sample`
  is given, with or without a control; the `# alternative fragment length(s)` line exists only when a model was built.
- Reference-implementation numbers: formatting `%.6g` / `repr` / `%.Ng` by CPython 3.13 over 5 617 doubles equals `PerlNumberFormat.General` and `PythonNumberFormat.Repr`; .NET `G6` differs on exact ties (1234.125 -> "1234.13").

## Audit R2-A3.6 (B15): `macs3 hmmratac`

- MACS3 3.1.0 (PyPI, plain-text `.py` sources of the Cython modules; compiled objects were not inspected): `Commands/hmmratac_cmd.py`, `Signal/HMMR_EM.py`,
  `Signal/HMMR_Signal_Processing.py`, `Signal/HMMR_HMM.py`, `Signal/PairedEndTrack.py` (`PETrackI`, `PETrackII`: `finalize`, `filter_dup`, `exclude`,
  `count_fraglengths`, `sample_percent_copy`, `pileup_bdg`, `pileup_bdg_hmmr`), `Signal/PileupV2.py` (`_pileup_sorted_unit_as_list`,
  `_pileup_sorted_weighted_as_list`, `pileup_PV`), `Signal/BedGraph.py` (`summary`, `apply_func`, `call_peaks`, `refine_peaks`, `extract_value_hmmr`,
  `cutoff_analysis`), `Signal/Region.py`, `IO/PeakIO.py` (`randomly_pick`, `filter_score`, narrowPeak writer), `IO/Parser.py` (`FragParser`).
- hmmlearn 0.3.3 (`hmm.py` `GaussianHMM`/`PoissonHMM`, `base.py`, `_emissions.py`), scikit-learn 1.10 (`cluster/_kmeans.py`: k-means++, Lloyd),
  numpy (`RandomState` legacy `dirichlet` / `gamma` / `shuffle`, `Generator.shuffle`), CPython `random` (`init_by_array`, `shuffle`).
- Paper: Tarbell ED, Liu T. HMMRATAC: a Hidden Markov ModeleR for ATAC-seq. Nucleic Acids Res 2019;47:e91.
- Oracle: `macs3 hmmratac` on two simulated sets (BEDPE with duplicate fragments, FRAG with barcodes and counts), 14 option sets and 2 cutoff-analysis runs;
  generator `macs3_hmmratac_simulate.py`, data `macs3_hmmratac_oracle.tsv.gz`. hmmlearn/sklearn/numpy values for the engines on a separate 60 x 2 data set.
  Intermediate checks (not stored): float32 `pnorm2` against macs3 on 20000 random inputs (20000 equal), EM sample sizes, k-means / Baum-Welch on real
  macs3 training data (all quantities within 3e-11 relative).
- Findings in the oracle: `PETrackI.exclude` never examines the last fragment of a chromosome; `--remove-dup` on FRAG input raises `AttributeError`
  (`PETrackII` has no `filter_dup`); `fraglengths()` iterates a hash-ordered set (only the last float32 bit of the EM can depend on it); the 10 % EM sample
  size of PETrackII is `round(n x 0.1f)` with round-half-even.

## Audit R2-A4 (B15): ChromHMM `BinarizeBed`, `BinarizeBam`, `MergeBinary`, `ConvertGeneTable`, `StatePruning`, `EvalSubset`

- ChromHMM v1.28 public Java source (`raw.githubusercontent.com/jernst98/ChromHMM/master/edu/mit/compbio/ChromHMM/`): `ChromHMM.java` (option parsing,
  directory handling), `Preprocessing.java` (`makeBinaryDataFromSignal`/`makeBinaryData*`, read placement, Poisson thresholds, control smoothing, file writers),
  `ConvertGeneTable.java`, `StateAnalysis.java` (`EvalSubset`), `NestedEliminateInitialize.java` (`StatePruning`), `Util.java` (`correlation`, formatting),
  `BrowserOutput.java`. Paper: Ernst J, Kellis M. Nat Methods 2012;9:215; Ernst J, Kellis M. Nat Protoc 2017;12:2478.
- Oracle: the unmodified `ChromHMM.jar` v1.28 (black-box runs, Java 21) on synthetic inputs (`tests/Seqeron/Seqeron.Genomics.Tests/TestData/Epigenetics/ChromHmmPrep`,
  generator `chromhmm_prep_simulate.py`, commands `jar_commands.txt`, jar outputs verbatim in `jar_oracle.txt`): 35 BinarizeBed/BinarizeBam scenarios (binary, `-t` signal
  and `-o` control files), 5 MergeBinary runs, 6 ConvertGeneTable variants, StatePruning on five models (3-7 states, 8 marks; Euclidean, correlation, single model),
  EvalSubset for 4 masks x 3 input modes. All compared byte for byte. During the work further scenarios (partial control, control on one chromosome only, first mark
  missing, `-splitrows`, peak row splits, `-center -colfields`) were equal as well.
- `java.text.NumberFormat` (4 fraction digits, HALF_EVEN on the exact binary value) was compared with the library's formatter on 23 001 values (`i * 5e-5`, `i / 3200`);
  one value differs from the exact-value rule (the double 5e-5 prints `0`, `DigitList` treats the single shortest digit as a tie) and is reproduced. `Double.toString`
  (JDK 19+ shortest representation) is reproduced for the values in the test.
- Findings in the oracle (jar behaviour, not replicated): plain-text `MergeBinary -splitrows` keeps only the first row of each split; stale `bpresentcontrol` across cells;
  `-splitcols -t` writes signal to the wrong directory; empty gene-table fields are misparsed by the tokenizer.

## Audit R3-A4 (B15): ChromHMM `EvalSubset -many / -scalebeta / -lowmem` (and `MakeSegmentation -many / -scalebeta`)

- Sources opened: ChromHMM v1.28 Java source (`ChromHMM.java` `makeSegmentationConfusion`, `makeSegmentationConfusionWithLoad`, the `EvalSubset`/`MakeSegmentation` option parsing; `raw.githubusercontent.com/jernst98/ChromHMM`), and the ChromHMM v1.28 manual text (`-many`: "slower, but more numerically stable procedure for evaluating the emission parameters ... only reason to use this if there are many features (at least several hundred)"; `-scalebeta`: "backward variables are rescaled based on the sum of their values ... beta/alpha floored at 10^-300"; `-lowmem`: "reduces the memory usage at the cost of additional run time").
- Reading of the jar: `-many` -> `bscaleemissions` (emission products rescaled to maximum 1 after every mark; backward emission term divided by its maximum); `-scalebeta` -> `bscalebeta` (normalised backward variables, 1e-300 floors on alpha/beta, `1/numstates` initial beta); `-lowmem` selects `makeSegmentationConfusionWithLoad`, a line-by-line copy of the default routine that loads one chromosome's binary file at a time (a `diff` of the two routines shows only data-loading differences). All three are the same recursions as `LearnModel`'s E-step, so the library shares `EmissionRow` and `ScaledForwardBackward` with it.
- Oracle: the jar **built from its Java source** with `javac` (image/BAM libraries replaced by empty stubs; `-noimage`, text input) - no downloaded binary was executed. Sanity: it reproduces the earlier unmodified-jar outputs of the 4-mask/3-mode corpus byte for byte (12 files) and gives the same file for all 8 flag combinations there (96 runs). A new stress corpus (`evalsubset_flags_simulate.py`: 5 states x 300 marks, log-uniform emissions down to 1e-12, noisy bins) makes the full-mark emission products underflow, so the default, `-many` and `-scalebeta` paths give three different confusion matrices; `-lowmem` equals its non-lowmem twin in all 96 runs; `MakeSegmentation` default / `-scalebeta` / `-many` give different state paths.
- Library result: 96 `EvalSubset` runs (3 modes x 4 masks x 8 combinations) and 4 `MakeSegmentation` flag sets (states and segments of two chromosomes) are byte-/state-equal to the oracle.

## 10c2. Audit R3-A2 (B15): `callpeak -f ELAND | ELANDMULTI | ELANDEXPORT | BOWTIE` and the `-f BAMPE` rule on SAM text

- Sources opened: MACS3 3.1.0 installed `IO/Parser.py` (`ELANDResultParser`, `ELANDMultiParser`, `ELANDExportParser`, `BowtieParser`, `GenericParser.tsize`, `_bam_load_petrack`, `BAMPEParser`), MACS2 2.2.9.1 `IO/Parser.pyx` (`raw.githubusercontent.com/macs3-project/MACS/v2.2.9.1`, ELAND multi format description), `macs3 filterdup --help`.
- Tag size = MACS3 `tsize()`: the mean of the first 10 positive `tlen_parse_line` results within the first 10000 lines (ELAND/ELANDMULTI: sequence field not all digits, aligned or not; ELANDEXPORT: lines with a position; BOWTIE: every line), integer part; BAMPE: mean fragment length (float32).
- MACS3 3.1.0 defects observed and not copied: `ELANDMultiParser` raises `TypeError` on every line with 4 or more fields (and compares an int with bytes for the strand); `BowtieParser` aborts on a reference name containing `.fa` and on files with fewer than 10 lines; `_bam_load_petrack` stores `(-1,-1)`-like fragments for single-end / `TLEN 0` records.
- Oracle: `macs3_callpeak_formats_oracle.tsv.gz` (generator `macs3_callpeak_formats_simulate.py`): 8 cases (ELAND with/without `.fa`, ELANDEXPORT, BOWTIE, ELANDMULTI x2, BAMPE x2), each with the narrowPeak file, tag size, treatment/control totals and the `filterdup --keep-dup all` 5' ends of the treatment file. ELANDMULTI runs MACS3's `-f BED` on the file the documented format denotes; BAMPE runs on a BAM made from the SAM text by samtools.
- Library result: every case equal (peaks, tag size, totals, all 5' ends / fragments).

## 10c3. Audit R3-A3 (B15): `filterdup`, `randsample`, `predictd`, `pileup`, `bdgopt`, `cmbreps`, `bdgdiff`

- Sources opened: MACS3 3.1.0 installed `Commands/{filterdup,randsample,predictd,pileup_v2,bdgopt,cmbreps,bdgdiff}_cmd.py`, `Signal/{FixWidthTrack,PairedEndTrack,PeakModel,PileupV2,BedGraph,ScoreTrack}.py`, `IO/BedGraphIO.py`, MACS3 3.0.3 and master `BedGraph.py` (`raw.githubusercontent.com/macs3-project/MACS`), MACS3 3.0.2 sdist (`BedGraph.pyx`, `ScoreTrack.pyx`) and MACS2 2.2.9.1 `Signal/bedGraphTrackI` / `BedGraph.pyx` (`raw.githubusercontent.com/macs3-project/MACS`), `macs3 <cmd> --help`.
- MACS3 3.1.0 defects observed and not copied: (1) `BedGraph.p2q` never increments the BH rank (`# k += l`), q = p - log10(N); present in 3.0.3 and master, absent in 3.0.0-3.0.2 and MACS2; the three p2q oracle cases are the output of MACS3 3.0.2 built from its sdist, the generator also stores the 3.1.0 output (differs in all three); (2) `filterdup_cmd.py` calls `cal_max_dup_tags(options.gsize, t0)` without `options.pvalue`, so `-p` has no effect on `--keep-dup auto`; (3) `randsample` iterates the single-end chromosomes of a Python `set` (bytes hash-randomised), so with a seed the output depends on `PYTHONHASHSEED`; the paired-end path uses `sorted()`.
- Reproduced MACS3 behaviour: `filter_dup_i4` keeps the first element of an array unconditionally (`--keep-dup 0` leaves one tag per strand and chromosome), `filter_dup_lr` the first of every run (one fragment per distinct pair); `sample_percent` casts the percentage to float32 and cuts with `int(round(n * f, 5))` (numpy `RandomState` for single-end, `RandomState(MT19937(SeedSequence(seed)))` for paired-end); `pileup` lists single-end chromosomes in dict insertion order and paired-end sorted, `-B` uses d = 2 x extsize split `d // 2` / `d - d // 2`; `bdgopt apply_func` does not merge rows, `p2q` does; `cmbreps` uses `chisq_logp_e(2 sum / log10(e), 2n)` with a Python-double `LOG10_E`; `bdgdiff` stores `(previous breakpoint, scores of the segment ending at the next breakpoint)` per row and `call_peaks` reads flagged row i as `pos[i-1]..pos[i]` (identical in MACS2), the first row starts at 0; `ScoreTrack.py` `LOG10_E` is a double although annotated `cython.float` (the float value changes the last bit of one oracle score).
- Oracle: `macs3_commands_oracle.jsonl.gz` (generator `macs3_commands_simulate.py`, inputs stored once by hash): 102 runs of the installed `macs3` 3.1.0 CLI (black box) plus MACS3 3.0.2 built from the PyPI sdist for p2q; filterdup 20, randsample 11, predictd 10, pileup 8, bdgdiff 12, bdgopt 27 + p2q 3, cmbreps 11.
- Library result: every case equal (text byte for byte; bdgdiff scores at the printed `%.6g`).
- Open (superseded): `macs3 callvar` was added afterwards (10c4); `--fermi auto|on` was added in 10c5.

## B10 p5 (2026-12-29): one `ks_introsort` port

- `FermiLiteAssembler` used its own port of `ks_introsort`/`ks_combsort`, identical to `BwaKsort` (Alignment) but over `IList<T>`; it now calls `BwaKsort` on the list's span.
- Oracle `tools/review/oracles/B10/ksort_shared_htslib_oracle.c` (`htslib/ksort.h`, apt `libhts-dev` 1.19): 9,867 key arrays (n 0-20,000, 1 to 2^31 distinct keys, sorted / reversed / organ-pipe, McIlroy adversaries with and without ties), 18,686,007 comparisons. Old fermi-lite port, shared port over an array and over a list span: 0 differences in the comparator-call sequence and the output order; the comb sort branch ran 135 times per port.
- Test: `BwaKsort_SharedIntroSort_Tests` (5 golden cases from the C oracle).

## Change History

- **2026-12-26 (B15 audit R3-A3)**: `filterdup`, `randsample`, `predictd`, `pileup`, `bdgopt`, `cmbreps`, `bdgdiff` (`MacsCommands` API + 7 MCP tools); MACS3 3.1.0 `p2q` regression recorded.

## 10c4. Audit R3-A3.5 (B15): `callvar` (`--fermi off`), `samtools calmd` MD tags

- Sources opened: MACS3 3.1.0 `Commands/callvar_cmd.py`, `Signal/{PosReadsInfo,VariantStat,PeakVariants,RACollection,ReadAlignment}.py`, `IO/BAM.py` (`get_reads_in_region`, `__fw_binary_parse`), MACS3 3.0.2 sdist (the same `fix_indels` text), `MACS3/fermi-lite` (read then; ported later, section 10c5), htslib `bam_md.c` (`bam_fillmd1_core`), `macs3 callvar --help`.
- Oracle: `macs3_callvar_oracle.jsonl.gz` (generator `macs3_callvar_simulate.py`): 74 `macs3 callvar --fermi off` runs of the installed 3.1.0 CLI on simulated libraries (BAM from `samtools sort` + `calmd` + `index`, SAM text of the same BAM for the library), 3 `samtools calmd` MD cases and one recorded macs3 multi-chromosome defect count.
- Reproduced MACS3 behaviour: single-precision options and statistics (`-Q`, `--top2alleles-mratio`, `--max-ar`, BIC, AR), integer truncation of `-g`/`-G`, GQ and PL; `str(bytes)` anchor of `fix_indels` (anchor base two positions to the left, `b` / `'` at the first two); always-true `top1isreference` method test; odd-length `=` padding; first-read-past-the-peak scan stop; previous-read duplicate cap; a read without MD / SEQ `*` / `=` base skips the peak; control header lacking the chromosome skips the peak; VCF text with Python `%.2f`.
- MACS3 3.1.0 defects not copied: (1) `get_reads_in_region` never compares the chromosome of a record, so a BAM block that holds several chromosomes yields reads of the neighbours (macs3 113 / 347 / 311 variants against 39 / 41 / 36 from per-chromosome BAMs on 3 simulated datasets); the library takes the peak's chromosome only and equals the per-chromosome macs3 concatenation; (2) N-operation reads shorten the rebuilt reference and macs3 dies with IndexError, the library throws `FormatException`.
- Binary BAM input (R6-A1, F212-F214; sources: SAMv1 section 4 (hts-specs `SAMv1.pdf`, BAM format, BGZF, `reg2bin`, long-CIGAR `CG` tag 4.2.2), MACS3 3.1.0 `IO/Parser.py` (`BAMParser.tsize`, `_bam_load_fwtrack`, `_bam_load_petrack`), `Commands/hmmratac_cmd.py` (`BAMPEParser`)). Oracles: `samtools` 1.19.2 (`view -b`, `view -h`) on 42 generated SAM files; `macs3` 3.1.0 `callpeak -f BAM|BAMPE`, `filterdup`, `hmmratac -f BAMPE` on BAM files (`TestData/Bam/macs3_bam_input_oracle.jsonl.gz`, generator `tools/review/oracles/B15/macs3_bam_input_oracle.py`). (`--fermi auto|on`: 10c5.)
- Library result: every non-error oracle case equal (VCF data rows byte for byte), every macs3 failure matched by an exception, 3 MD cases equal to `samtools calmd`.

## 10c5. Audit R3-A3.9 (B15): `callvar --fermi auto|on` and fermi-lite

- Sources opened: MACS3 3.1.0 sdist (PyPI) `MACS3/Commands/callvar_cmd.py`, `MACS3/Signal/{RACollection,UnitigRACollection,PosReadsInfo,PeakVariants}.py`, `MACS3/Signal/swalign.c`, `MACS3/fermi-lite/*.c|h` (misc.c `fml_assemble`/`fml_opt_adjust`, bfc.c, htab.c, rld0.c, mrope.c, rope.c, rle.c, unitig.c, mag.c, bubble.c, ksw.c, ksort.h). No binary was inspected: the C oracle was compiled from that public source (`gcc -O2`, `example.c`).
- Oracles: `macs3_callvar_fermi_oracle.jsonl.gz` (generator `macs3_callvar_fermi_simulate.py`; 130 runs of the installed macs3 3.1.0 CLI) and `fermi_lite_oracle.jsonl.gz` (generator `fermi_lite_simulate.py`; 28 read sets through the original C assembler, `-O` = `MAG_F_NO_SIMPL`, the only flag MACS3 passes).
- Port: `FermiLiteAssembler` (error correction `bfc` with the k-mer count hash and best-first search, FMD index built with the `mrope` BWT order, unitig construction by bidirectional extension, merge / vertex-edge removal / simple bubble popping with the local ksw score) and `EpigeneticsAnalyzer.CallVariants.Fermi.cs` (`swalign.c` Smith-Waterman, `build_unitig_collection`, `UnitigRAs`/`UnitigCollection`, the `callvar_cmd.py` flow). The unstable ksort.h sorts are ported literally because tie order changes the unitig order.
- Library result: 28/28 read sets give the same unitigs (sequence, read count, coverage string) as the C code (a further 40 random sets with other parameters were compared during development); 130/130 callvar runs equal macs3 (124 VCF data row sets byte for byte, 6 TypeErrors matched by `InvalidOperationException`).
- Aggressive passes: ported in R4-A10 (see the section `Audit R4-A10` below); `FermiLiteAssembler.Assemble` runs them only when the options ask for them, MACS3 never does.

- **2026-12-26 (B15 audit R3-A3.9)**: `macs3 callvar --fermi auto|on` (`CallVariantsOptions.Fermi`, `FermiLiteAssembler`) + MCP `call_variants_in_peaks` parameters `fermi`, `fermiOverlap`.
- **2026-12-26 (B15 audit R3-A3.5)**: `macs3 callvar --fermi off` (`CallVariantsInPeaks`, `FormatVariantsAsVcf`, `AddMdTags`) + MCP `call_variants_in_peaks`.
- **2026-12-26 (B15 audit R3-A2)**: `callpeak -f ELAND/ELANDMULTI/ELANDEXPORT/BOWTIE` parsers and the BAMPE rule on SAM text (`ParseSamFragments`).
- **2026-12-30 (B15 audit R5-A5)**: `macs3 callpeak` output files (`PeakCallingResult.OutputFiles`, `Format*`, `PeakModelProfile`, `ModelDotKernel`) + MCP `call_peaks` `outputFiles`.
- **2026-12-26 (B15 audit R3-A1)**: `callpeak --ratio` (`ScalingRatio`) and `--SPMR` (`Spmr`).
- **2026-12-25 (B15 audit R3-A4)**: `EvalSubset` `-many`/`-scalebeta`/`-lowmem`, `MakeSegmentation` `-many`/`-scalebeta`; shared `EmissionRow`.
- **2026-12-23 (B15 audit R2-A4)**: ChromHMM `BinarizeBed`/`BinarizeBam`, `MergeBinary`, `ConvertGeneTable`, `StatePruning`, `EvalSubset`, MCP tools.
- **2026-12-23 (B15 audit R2-A3.6)**: `macs3 hmmratac` (BEDPE and FRAG), hmmlearn/scikit-learn engines.
- **2026-12-23 (B15 audit R2-A3)**: `--call-summits`, `--broad`, `--cutoff-analysis`, `--down-sample`, BED/BEDPE/SAM parsers, `bdgcmp`, `refinepeak`.
- **2026-12-23 (B15 audit A14/A15)**: Court 2014 criterion text (PMC), narrowPeak label, Roadmap single-locus decoders as the default call.
- **2026-10-16 (B15 review)**: added the real ChromHMM model/decoding/binarization sources, MACS3 and imprinting-criteria sources and oracles (see "B15 review" above).
- **2026-06-13**: Initial documentation.

- **2026-12-23** (review campaign B15, R2-A7.2/A7.3): `PredictImprintedGenes` is now the Akbari 2022 criterion (|Δ| > 0.20; the legacy 0.4/relative-score `PredictImprintedGenesLegacy` was deleted in R3-A8.1); the unsourced `ChromatinStateMethod.SignatureTable` (39/64 agreement with Roadmap18) was deleted. The signature table above is the canonical mnemonic summary, not a decoder.

## Audit R3-A7 (B15, 2026-12-26): unsourced defaults

- **`FindAccessibleRegions` defaults** `threshold = 5`, `minWidth = 200`, `maxGap = 30` = `macs3 bdgpeakcall --help` (MACS 3.1.0): `-c` "DEFAULT: 5", `-l` "DEFAULT: 200", `-g` "DEFAULT: 30". Oracle: `macs3 bdgpeakcall -i track.bdg` with no options on a 12,382-sample 1-bp track (`macs3_bdgpeakcall_defaults_simulate.py`) -> 20 peaks, start-end-summit equal to the default call. The former 0.5/100/50 had no source.
- **`presenceThreshold`**: ChromHMM manual (`ChromHMM.jar` v1.28 + `manual.txt`, BinarizeBed/BinarizeSignal): "`-g signalthresh` - a threshold for the signal that must be met or exceeded by the observed count in a bin for a present call ... By default this parameter value is 0 meaning effectively it is not used." The same "met or exceeded" semantics is implemented (`signal >= threshold`); the default would make every non-negative signal present, so no default is supplied (required parameter). The former 0.5 ("midpoint of the normalized scale") had no source.
- **Nine-class collapse** (`ChromatinState`, `CollapseRoadmap18/15Mnemonic`): the Roadmap files carry state number, mnemonic, description and colour only (opened: Kundaje-lab visualizer `index.html` copy of the 18-state table, `raw.githubusercontent.com/kundajelab/visualizer/master/index.html`: `stateno`, `mnemonics`, `desc`, `color`, `rgb`, `hex`; `egg2.wustl.edu` was unreachable this round, the colormaps were opened in audit A9/A10). No nine-class grouping is published, so the table is documented as an API-level summary, not a result of the model; `RoadmapStateCall.Mnemonic` is the published state.

## Audit R4-A4 (B15): non-finite thresholds

No external numeric source applies: the sourced cut-offs are finite (MACS3 bdgpeakcall -c 5, ChromHMM -p 0.0001, HMMRATAC cut-offs, CpG-island 0.5 / 0.6). The guard is an API contract (a NaN / infinite cut-off cannot be compared meaningfully; before it NaN silently produced empty output). Oracle = the exception contract, asserted per parameter; reference implementations were not consulted because none defines behaviour for a NaN threshold.

## Audit R4-A9 (B15): ChromHMM file layer (gzip input / output, directory walks)

- Sources opened: ChromHMM v1.28 Java source (`raw.githubusercontent.com/jernst98/ChromHMM/master/edu/mit/compbio/ChromHMM/`): `Util.getBufferedReader` (a name ending in `.gz` is read through `GZIPInputStream`, otherwise `FileReader`), `Preprocessing.java` (`-gzip` output names `<name>.gz` for the binary, `-t` signal, `-o` control and split files; `mergeBinarizedFiles`: sub-directories not hidden, sorted, files containing `_<type>` and not hidden), `ChromHMM.loadDataFileStubs` and the row reader (files containing `_binary`, not hidden, `Arrays.sort`; first line two tokens, header token count, "WARNING headers do not match", rows `StringTokenizer("\t ")` of 0/1/2). `File.isHidden()` on Unix is a leading dot.
- Oracle: the jar **built from the Java source** with `javac` (image / BAM libraries replaced by empty stubs, as in R3-A4; no downloaded binary executed), run by `tools/review/oracles/B15/chromhmm_layout_oracle.py` on gzip-compressed copies of the `ChromHmmPrep` / `ChromHmmLearn` data with decoys the jar ignores (hidden file, hidden directory, unrelated files, a file beside the sub-directories): `BinarizeBed -gzip -t -o` (and `-splitrows -j 7`), `MergeBinary -gzip` (and `-splitrows -j 9`), `LearnModel` on a directory of `.gz` files -> `ChromHmmPrep/jar_layout_oracle.txt` (file names as the jar wrote them, text decompressed). The library's decompressed files and file names are equal; the LearnModel model equals the jar's `model_5.txt` (1e-9).
- Reading by the canonical `CompressedTextInput` of the IO layer (no second gzip reader); bytes handed over by MCP pass through a private temporary file because that reader works on files (request recorded in B15.md). Writing uses `GZipStream` (no truncation risk).

## Audit R4-A10 (B15): fermi-lite aggressive passes

- Sources opened: MACS3 3.1.0 sdist (PyPI, `pip download macs3 --no-binary :all:`) `MACS3/fermi-lite/{mag.c (mag_g_clean, mag_v_trim_open, mag_g_trim_open, mag_init_opt), bubble.c (mag_vh_simplify_bubble, mag_g_simplify_bubble, mag_v_pop_open, mag_g_pop_open, mag_vh_pop_simple), misc.c (fml_opt_init: flag = MAG_F_NO_SIMPL | MAG_F_POPOPEN, fml_mag_clean), fml.h (flag values), example.c, ksw.c}`. No binary was inspected; the oracle was compiled from that public source (`gcc -O2`) with `example.c` replaced by `fermi_lite_aggressive_driver.c`, because `fml-asm` cannot clear `MAG_F_NO_SIMPL` or set `trim_len`.
- Flags: 0x20 `MAG_F_AGGRESSIVE` = open-bubble popping + closed-bubble popping with `2 x 2.01` differences and no coverage test; 0x40 `MAG_F_POPOPEN` = open-bubble popping (default of `fml_opt_init`, cleared by `fml-asm -O` and by MACS3); 0x80 `MAG_F_NO_SIMPL` = skip `mag_g_simplify_bubble`. `mag_g_trim_open` runs when `trim_len > 0` (default 0).
- Port: `FermiLiteAssembler.Bubbles.cs` (`GSimplifyBubble` with the 2-best-path topological search, `GPopOpen` with the local alignment score of `LocalScore`, `GTrimOpen`); `GClean` runs them at the positions of `mag_g_clean`. Options `AggressiveTipTrimming`, `OpenBubblePopping`, `SimplifyBubbles`, `MaxBubbleVertices`, `MaxBubbleDistance`, `TrimLength`, `TrimDepth`, all off / C defaults.
- Oracle: `fermi_lite_aggressive_oracle.jsonl.gz`: 40 read sets (diploid locus with 1-3 SNP / indel sites, coverage 6-40, substitution error 0.3-2 %) x 14 runs = 560 assemblies, equal to the C output (unitig sequence, read count, coverage string); per flag the number of the 40 runs that differ from the 0x80 baseline: 0x00 32, 0x20 32, 0x40 32, 0x60 32, 0xA0 24, 0xC0 6, 0xE0 24.
