---
type: concept
title: "Coding potential (CPAT hexamer usage-bias score)"
tags: [annotation, algorithm]
mcp_tools:
  - coding_potential
sources:
  - docs/Evidence/ANNOT-CODING-001-Evidence.md
  - docs/algorithms/Extended_Annotation/Coding_Potential_Calculation.md
  - docs/Validation/reports/ANNOT-CODING-001.md
  - docs/Validation/review-2026-09/B11.md
source_commit: 0e9784b971a9906244d67748d1e24b1e56eea651
created: 2026-07-09
updated: 2026-12-23
graph:
  relationships:
    - predicate: relates_to
      object: concept:test-unit-registry
      source: annot-coding-001-evidence
      evidence: "Test Unit ID: ANNOT-CODING-001 ... Algorithm: Coding Potential Calculation (CPAT hexamer usage-bias score)"
      confidence: high
      status: current
---

# Coding potential (CPAT hexamer usage-bias score)

> **Updated 2026-12-23 (B11 F76).** `CpatModel.BuiltIn("zebrafish")` shipped (Ensembl 116 + NCBI RefSeq GRCz11; trained on 2,824 + 2,824 transcripts; held-out AUC 0.9822 vs CPAT Zebrafish 0.9831, difference -0.00085, cutoff 0.42500): the F68 miss was a label-quality problem (lncRNA models sharing exons with coding genes, near-identical lncRNA copies across the split), not a data-size one: Ensembl alone with the same split but no coding-exon filter still misses (-0.0121), with it passes (-0.0021). The held-out split is by genomic locus cluster plus 16-mer sequence identity; NONCODE (via RNAcentral) was measured but not shipped (its own licence unverified).

> **Updated 2026-12-21 (B11 F68).** `CpatModel.BuiltIn` also ships clean-room mouse (GENCODE vM39: held-out AUC 0.9849 vs CPAT Mouse 0.9850, cutoff 0.41002) and fly (Ensembl 116 / FlyBase BDGP6.54: 0.9895 vs 0.9864, cutoff 0.36261) models; zebrafish was trained and compared but not shipped (AUC 0.9449 vs 0.9549, outside the 0.01 criterion). CPAT 3.0.5 `make_logitModel` default stop list keeps blanks (`"TAG, TAA, TGA"`), so only TAG stops an ORF unless `-t TAG,TAA,TGA` is given.

> **Updated 2026-12-21 (B11 F66).** Built-in clean-room human CPAT model `CpatModel.BuiltIn("human")` (trained by `CpatModel.Train` on GENCODE v50, open access; MCP `cpat_coding_probability.builtInModel`): held-out AUC 0.9849 vs CPAT Human 0.9851, cutoff 0.38966 derived from our training data; the GPL CPAT tables stay unbundled (oracle only). Training on real data exposed and fixed an IRLS `logit_mu_eta` defect (|eta| > 30 uses DBL_EPSILON as R) in `StatisticsHelper.FitLogisticRegressionIrls`.
> **Updated 2026-11-25 (B11 F11–F13, F42).** No scorable hexamer → score `−1` (CPAT's sentinel, not 0). Added: Fickett TESTCODE (1982 and CPAT tables; MCP `fickett_score`, `fickett_scan` = EMBOSS tcode window scan) and the full CPAT coding probability (ORF finder + logistic model; MCP `cpat_coding_probability`), plus `CpatModel.Train` (Wang 2013 hexamer table + logit fit). CPAT's prebuilt tables are GPL and not bundled. MCP `cpat_train` exposes the training (F51, `BuildHexamerTable` + `Train` + `ToHexamerTable`); the IRLS logistic fit and hexamer counting now call `StatisticsHelper.SolveSymmetricPositiveDefinite` / `KmerAnalyzer.CountKmers` with the F42 oracle unchanged (F46).


A sequence-level **coding-potential** measure: how strongly a DNA sequence's in-frame
hexamer usage resembles known coding vs. noncoding sequence. It is the hexamer feature of
**CPAT** (Wang et al. 2013), one of the standard alignment-free discriminators between
protein-coding transcripts and lncRNAs/noncoding RNA. Validated as
[[annot-coding-001-evidence|ANNOT-CODING-001]] against the CPAT paper and the reference
`cpmodule/FrameKmer.py`. See [[test-unit-registry]] for how the unit is tracked.
The two-stage validation run ([[annot-coding-001-report]]) found and fixed a real code
defect in exactly the both-zero branch below (it was being counted, not skipped) — see that
report for the verdict and cross-check.

## The score

For a sequence, slide a window of `wordSize = 6` (a hexamer) with `stepSize = 3` starting at
frame 0, keeping only full-length words — i.e. hexamers on codon boundaries. For each scored
hexamer `k`, take the **natural log of the ratio of its coding to noncoding frequency**,
`ln(coding[k] / noncoding[k])`, and the sequence score is the **mean** of those per-hexamer
log-ratios:

    score = mean over in-frame hexamers of ln( coding[k] / noncoding[k] )

**Sign convention (a testable invariant):** a **positive** score indicates coding, a
**negative** score indicates noncoding. Coding-biased tables give positive scores; noncoding-
biased tables give negative scores.

## Branch / edge behaviour

The averaging follows `FrameKmer.py.kmer_ratio` exactly:

- Both frequencies > 0 ⇒ add `ln(coding[k]/noncoding[k])`, count the hexamer.
- coding > 0, noncoding == 0 ⇒ add **+1** (pseudo-score, avoids log of infinity), count it.
- coding == 0, noncoding > 0 ⇒ add **−1** (pseudo-score), count it.
- coding == 0 **and** noncoding == 0 ⇒ `continue`: the hexamer is **skipped and not counted**
  (not scored as 0).
- Hexamer missing from *either* table (including any `N`-containing hexamer) ⇒ skipped, not
  counted.
- Sequence shorter than `wordSize` ⇒ score 0.

The score is **unit-agnostic**: coding and noncoding tables may be raw counts (as built by
`kmer_freq_file`) or normalized proportions (as in CPAT's distributed tables), as long as both
use the same units — differing units add only a constant `ln(Σcoding/Σnoncoding)`.

## Relation to other coding measures

CPAT's hexamer score is one member of a family of "coding potential" statistics. A distinct,
authoritative alternative is the **Fickett (1982) TESTCODE** statistic (EMBOSS `tcode`), which
combines position-asymmetry and composition values rather than hexamer usage bias. TESTCODE is
recorded in the evidence as a related, **not-implemented** alternative — the registry's
"hexamer frequency bias" title selects the CPAT hexamer score.
