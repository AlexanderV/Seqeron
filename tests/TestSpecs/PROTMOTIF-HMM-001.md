# Test Specification: PROTMOTIF-HMM-001

**Test Unit ID:** PROTMOTIF-HMM-001
**Area:** ProteinMotif
**Algorithm:** Plan7 Profile-HMM Domain Search (HMMER3-style)
**Status:** ☑ Validated — independent Stage A/B re-validation 2026-06-25 (state CLEAN)
**Last Updated:** 2026-12-23

---

## 1. Evidence Summary

| # | Source |
|---|--------|
| 1 | Durbin, Eddy, Krogh & Mitchison (1998) *Biological Sequence Analysis* §5.4 — Plan7 Viterbi/Forward log-odds recurrences |
| 2 | Eddy (2011) *PLoS Comput Biol* 7:e1002195 — HMMER3 local N/B/M/I/D/E/J/C architecture, local entry/exit, length model, null2 |
| 3 | HMMER User's Guide v3.4 (Eddy 2023) — HMMER3/f file format, STATS LOCAL calibration lines |
| 4 | Eddy (2008) *PLoS Comput Biol* 4:e1000069 — Gumbel for Viterbi/MSV, exponential tail for Forward |
| 5 | EddyRivasLab/hmmer source: `p7_modelconfig.c`, `p7_domaindef.c`, `generic_null2.c`, `p7_bg.c`, `p7_spensemble.c`, `esl_random.c`, `esl_gumbel.c`, `esl_exponential.c`, `hmmer.c` p7_AminoFrequencies |
| 6 | Pfam PF00018 (SH3), PF00595 (PDZ), PF00400 (WD40), CC0 — bundled profiles |
| 7 | pyhmmer 0.12.1 hmmsearch ground truth (captured 2026-06-25) |

## 2. Canonical Method(s)

`Plan7ProfileHmm.{Viterbi,Forward,LocalForward}Score`, `HmmSearchBitScore`, `LocalForwardBitScore`,
`Null2BiasBits`, `FindDomains(string,bool)`, `GumbelSurvival`, `ExponentialSurvival`, `EValue`,
`{Viterbi,Msv,Forward}PValue`, `{Viterbi,Forward}EValue`; `ProteinMotifFinder.{FindDomainsByHmm,
ScoreDomainHmm, FindDomainHitsByHmm, ScoreDomainHmmEValue, FindDomainEnvelopes(×2)}`.

- **Source file:** `Plan7ProfileHmm.cs` / `ProteinMotifFinder.cs`
- **Test fixture:** `tests/Seqeron/Seqeron.Genomics.Tests/Unit/Analysis/ProteinMotifFinder_FindDomainsByHmm_Tests.cs`

## 3. Contract / Invariants

- R: Forward ≥ Viterbi (log-odds); strictly greater when alternative paths exist.
- R: `HmmSearchBitScore = LocalForwardBitScore − Null2BiasBits` (pipeline identity).
- R: null2 bias = `logsumexp(0, …) ≥ 0` (never raises the score).
- R: E-value `= P·Z ≥ 0`, monotone decreasing in bit score, linear in Z.
- D: deterministic given profile + sequence (ensemble reseeded to fixed pipeline seed 42 per region).
- Envelopes 1-based inclusive (HMMER env from/to). U = C, O = K, B/J/Z/X = expected log-odds (Easel); other symbols → odds 1.

## 4. Cross-check / Differential Oracle

- **Reference:** pyhmmer 0.12.1 `hmmsearch` (Z=1, domZ=1, seed=42); hand-derivation to ~1e-9.
- **Comparison:** local Forward pre-bits ±1e-4 (HMMER float32 vs double); multi-domain per-domain
  scores ≤1e-2 bit, i-Evalues ≤5%, envelope coords exact; hand DP / P-values to 1e-9 relative.
- Exact numbers recorded in `docs/Validation/reports/PROTMOTIF-HMM-001.md`.

## 5. Validation Checklist (restored ☑)

- [x] Stage A: every source opened; formulas/constants confirmed against the primary literature and
      HMMER/Easel source.
- [x] Stage B: implementation reviewed against source; pyhmmer ground truth reproduced (SH3/PDZ/WD40,
      7-domain GBB1, overlapping tandem).
- [x] Coverage gap fixed: added region H21 (MsvPValue, ExponentialSurvival, EValue positive path,
      all-X residues).
- [x] Full unfiltered `dotnet test Seqeron.sln -c Debug` — Failed: 0 (Genomics 18737 passed); 0 warnings.
- [x] `☐ → ☑` in `ALGORITHMS_CHECKLIST_V2.md` and the 10 `docs/checklists/*.md`.

## 6. Re-validation 2026-12-23 (review batch B14)

| ID | Requirement | Expected (source) | Test |
|----|-------------|-------------------|------|
| R1 | `FindDomainHitsByHmm(seq, Z)` | `hmmsearch --cut_ga -Z 1000`, 69 proteins, 135 domains: envelope exact, score and i-Evalue as printed | `FindDomainHitsByHmm_Default_EqualsHmmsearchCutGa` |
| R2 | `FindDomainHitsByHmm(seq, Z, 10)` | `hmmsearch -T 10 --domT 10`: 141 domains | `FindDomainHitsByHmm_BitThreshold_EqualsHmmsearchT` |
| R3 | `FindDomainsByHmm` | same domains as R1/R2; full-length SRC: SH3 90-137, 62.0 bits | `FindDomainsByHmm_ReportsTheSameDomainsAsFindDomainHitsByHmm` |
| R4 | `ScoreDomainHmm(EValue)`, `FindDomainEnvelopes` | `hmmsearch --max`: sequence score / E-value, envelopes, domain score / bias | `ScoreDomainHmmEValue_And_FindDomainEnvelopes_EqualHmmsearchMax` |
| R5 | `ViterbiScore` / `ForwardScore` | HMMER 3.4 `p7_GViterbi` / `p7_GForward`, uniglocal core profile, 207 pairs | `GlocalScores_EqualHmmerUniglocalCoreProfile` |
| R6 | Parser rejects what `hmmsearch` rejects | "bad file format": one GA number, missing / GLOBAL STATS line, LENG mismatch, no NAME, unknown revision | `Parse_FormatViolation_ThrowsFormatException` |
| R7 | Revision 3/a, multi-profile file, missing COMPO | `hmmconvert --outfmt 3/a`, `hmmstat`, `p7_hmm_SetComposition` | `Parse_Format3a_*`, `ParseAll_*`, `Parse_WithoutCompoLine_*` |
| R8 | O = K, U = C | `hmmsearch` scores O×50 as K×50 (−3.6 bits, PF00595) | `PyrrolysineAndSelenocysteine_ScoreAsLysineAndCysteine` |
| R9 | Filter cascade in single precision | HMMER 3.4 `p7_MSVFilter`, `p7_bg_FilterScore`, `p7_ViterbiFilter`, `p7_ForwardParser`: 537 pairs, equal floats; P-values within 1e-13 of their value | `FilterScores_EqualHmmerToTheLastBit`, `FilterPValues_EqualHmmer` |
| R10 | Threshold next to a P-value | `hmmsearch` passes at P and rejects below it (1,422 checks with the binary) | `Thresholds_NextToThePValue_DecideAsHmmsearch` |

Oracles: `tools/review/oracles/B14/hmmer_bundled_domains_oracle.py`, `hmmer_glocal_oracle.c`, `hmmer_filter_thresholds_oracle.py` with `hmmer_filter_scores_oracle.c` (HMMER 3.4).
Expected values replaced because they locked defects: glocal SH3 Forward 41.78686 nats (scored against `COMPO`; HMMER: 34.46626),
whole-sequence spans of `FindDomainsByHmm`, one-number GA and partial STATS accepted by the parser.

## 7. Whole-sequence alignment `AlignSequence` (2026-12-25, review batch B14, R7-1)

Fixture `Plan7ProfileHmm_AlignSequence_Tests`; every expected row is printed by the HMMER 3.4 `hmmalign` binary.

| # | Requirement | Test |
|---|-------------|------|
| A1 | Internal insertion, deleted model end, unaligned flanks | `AlignSequence_Pdz_InternalInsertionAndDeletedCTail_MatchesHmmalign` |
| A2 | Several copies: one pass through the model, no domain definition | `AlignSequence_Pdz_TwoCopies_TakesOnePass_MatchesHmmalign`, `AlignSequence_S19_TwoCopies_MatchesHmmalign` |
| A3 | `p7_Decoding` overflow: generic log-space fallback | `AlignSequence_S19_ThreeCopies_GenericFallback_MatchesHmmalign` |
| A4 | Nonresidue `*` inside the alignment; lower-case input | `AlignSequence_S19_StopSymbolInside_MatchesHmmalign`, `AlignSequence_DigitisationIsCaseInsensitive` |
| A5 | No emitting path (empty, `*` only) gives `null`; null argument throws | `AlignSequence_NoEmittingPath_ReturnsNull`, `AlignSequence_Null_Throws` |

Oracle: `tools/review/oracles/B14/hmmalign_oracle.py` (bundled Pfam and random `hmmbuild` profiles; every row compared).
