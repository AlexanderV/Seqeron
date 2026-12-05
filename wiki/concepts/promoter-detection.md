---
type: concept
title: "Promoter detection (scored −10 / −35 box motif scan)"
tags: [motif, algorithm, annotation]
mcp_tools:
  - find_promoter_motifs
sources:
  - docs/Validation/reports/ANNOT-PROM-001.md
  - docs/algorithms/Annotation/Promoter_Detection.md
  - docs/Validation/review-2026-09/B11.md
source_commit: a09bfdc920f71aff0c0a092b9d4a3b44edbf4372
created: 2026-07-10
updated: 2026-12-03
graph:
  relationships:
    - predicate: alternative_to
      object: concept:regulatory-element-detection
      source: annot-prom-001-report
      evidence: "Both detect the prokaryotic −10 (TATAAT) and −35 (TTGACA) boxes but differ in method and output: promoter-detection (GenomeAnnotator.FindPromoterMotifs, delegating to MotifFinder.FindSigma70Promoters) reports each box of a paired σ70 −35/−10 hit once, with score = 1 − mismatches/6 ∈ [0.0, 1.0] (≤ 2 mismatches per box, spacer 15–21); regulatory-element-detection (GenomicAnalyzer.FindMotif catalog scan, MOTIF-REGULATORY-001) reports the same boxes only as exact hexamer hits with no scoring."
      confidence: high
      status: current
    - predicate: relates_to
      object: concept:test-unit-registry
      source: annot-prom-001-report
      evidence: "Test Unit ID: ANNOT-PROM-001 (docs/algorithms/Annotation/Promoter_Detection.md), validated 2026-06-24, Stage A/B both PASS, End state CLEAN."
      confidence: high
      status: current
---

# Promoter detection (paired σ70 −35 / −10 box scan)

**Promoter detection** here is `GenomeAnnotator.FindPromoterMotifs(string dnaSequence)` — since B11 F7 a thin
delegate to `MotifFinder.FindSigma70Promoters` (MOTIF-REGULATORY-001). It is a **bacterial σ70 box finder**, not a
transcription-start-site predictor. Validated under test unit **ANNOT-PROM-001**; the (pre-B11) validation write-up is
[[annot-prom-001-report]], methodology in [[validation-protocol]] / [[validation-and-testing]].

## Contract (F7 / F48)

- **Pairing (Harley & Reynolds 1987):** a −35 box (`TTGACA`) and a −10 box (`TATAAT`), each with ≤ 2 mismatches
  (Hamming), separated by a spacer of **15–21 bp**, forward strand. A box without a partner at a valid spacer is not
  reported.
- **Output:** `(int position, string type, string sequence, double score)`; each box of every pair is emitted **once**
  (deduplicated), ordered by position then −35 before −10. `type` is `-35 box` / `-10 box`; `position` is the 0-based
  index into the input (not a TSS-relative coordinate).
- **Score:** `1 − mismatches/6` (fraction of the six consensus positions matched); a full consensus box scores `1.0`.
  It measures consensus identity only, not promoter strength (use `predict_sigma70_promoters` for a free-energy score).
- **Overload:** `FindPromoterMotifs(seq, maxMismatches35, maxMismatches10, minSpacer, maxSpacer)`; library validation
  errors pass through. MCP `find_promoter_motifs` exposes optional `maxMismatches35` / `maxMismatches10` (default 2) and
  `minSpacer` / `maxSpacer` (15 / 21) (F48).
- **Invariants:** score = 1 − d/6 with d ≤ the limit; every −35 hit has a −10 hit 15–21 bp downstream and vice versa;
  `sequence == input[position, position+6)`.
- **Edge cases:** input is case-insensitive (upper-cased); empty sequence → no hits.

## Removed (pre-F7 behaviour, no longer true)

The fixed 8-variant prefix/suffix library (`TTGAC`, `TGACA`, `TTGA`, `TATAA`, `ATAAT`, `TATA`), the position-frequency
score (373 / 412 denominators), the old INV-03 ("motif belongs to the variant library") and the "no spacing check /
exact substring only" scope limits. One consensus occurrence no longer yields several overlapping variant hits.

## Scope and siblings

Alternative to the catalog scan [[regulatory-element-detection]] (`GenomicAnalyzer.FindMotif`), which reports the same
boxes only as exact hexamers with no pairing or scoring. For strand/spacer/both mismatch counts use
`find_sigma70_promoters`; for ribosome binding sites see [[prokaryotic-gene-prediction-rbs]]. Source of truth:
`docs/algorithms/Annotation/Promoter_Detection.md`, `docs/Validation/review-2026-09/B11.md` (F7, F48).
