# cpat_train

Train a CPAT coding-potential model (hexamer tables, logistic coefficients, TG-ROC cutoff) from supplied sequences.

## Overview

| Property | Value |
|----------|-------|
| **Server** | Annotation |
| **Tool Name** | `cpat_train` |
| **Method ID** | `GenomeAnnotator.CpatModel.Train` |
| **Version** | 1.0.0 |
| **Stability** | Stable |

## Description

Delegates to `CpatModel.BuildHexamerTable` + `CpatModel.Train` + `CpatModel.ToHexamerTable` (CPAT 3.0.5
`make_hexamer_tab` / `make_logitModel`; Wang et al. 2013). No CPAT data is bundled; the caller supplies the training
sequences (A, C, G, T, N only).

1. Hexamer tables: in-frame hexamer frequencies of `codingCds`, all-frame hexamer frequencies of
   `noncodingHexamerSequences` (default `noncodingTranscripts`), `N`-containing hexamers not counted.
2. For every coding / non-coding transcript the longest sense-strand ORF (longer than `minOrfLength` nt, stop included;
   transcripts without one are skipped) gives the features mRNA length, ORF length, Fickett TESTCODE (CPAT tables) and
   hexamer score.
3. Coefficients: maximum-likelihood fit of R `glm(Label ~ mRNA + ORF + Fickett + Hexamer, family = binomial)`
   (IRLS with R `glm.fit` start values, deviance stop `|Δdev|/(|dev|+0.1) < 1e-8`, ≤ 25 iterations).
4. Cutoff: TG-ROC optimum on the training set (sensitivity and specificity closest; call coding when p ≥ cutoff).

The returned coefficients and cutoff feed `cpat_coding_probability` directly; `hexamerTable` is the
`make_hexamer_tab` text (header `hexamer\tcoding\tnoncoding`, one tab-separated row per 6-mer, Python `str(float)`
formatting), which round-trips through `CpatModel.ParseHexamerTable` (a full table has 4097 lines, roughly 100 KB).

**Input size:** the library imposes no limit and the MCP server has no global input-size policy, so none is added
here; the payload is the arrays of sequences (training cost grows linearly with total length, the logistic fit with
the number of transcripts).

## Core Documentation Reference

- Source: [GenomeAnnotator.cs#L1720](../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Annotation/GenomeAnnotator.cs#L1720)

## Input Schema

| Parameter | Type | Required | Default | Description |
|-----------|------|----------|---------|-------------|
| `codingTranscripts` | string[] | Yes | — | Protein-coding transcripts (mRNA) |
| `noncodingTranscripts` | string[] | Yes | — | Non-coding transcripts |
| `codingCds` | string[] | Yes | — | CDS of the coding set (in-frame coding hexamer table) |
| `noncodingHexamerSequences` | string[] | No | `noncodingTranscripts` | Sequences for the non-coding hexamer table only (CPAT `make_hexamer_tab -r`) |
| `startCodons` | string[] | No | `["ATG"]` | Start codons; empty = any non-stop codon opens an ORF |
| `stopCodons` | string[] | No | `["TAG","TAA","TGA"]` | Stop codons |
| `minOrfLength` | integer | No | 30 | ORFs must be longer than this many nt (`--min-orf`) |

## Output Schema

| Field | Type | Description |
|-------|------|-------------|
| `hexamerTable` | string[] | `make_hexamer_tab` lines |
| `intercept`, `mrnaLengthCoefficient`, `orfLengthCoefficient`, `fickettCoefficient`, `hexamerCoefficient` | number | Logistic coefficients |
| `codingProbabilityCutoff` | number | TG-ROC cutoff |
| `deviance` | number | Residual deviance (R `deviance(glm)`) |
| `iterations` | integer | IRLS iterations (R `glm$iter`) |
| `converged` | boolean | Deviance criterion met within 25 iterations |
| `sensitivity`, `specificity` | number | Training-set values at the cutoff |
| `codingSamples`, `noncodingSamples` | integer | Transcripts with an ORF used in the fit |

## Errors

| Code | Message |
|------|---------|
| 1001 | codingTranscripts / noncodingTranscripts / codingCds cannot be null or empty |
| 1001 | CPAT sequences may contain only A, C, G, T, N (library) |
| – | Rank-deficient design matrix (`InvalidOperationException` from the library) |

## Examples

### Example 1: F42 oracle

The synthetic 14 coding / 14 non-coding transcript set of `GenomeAnnotator_CpatTraining_Tests`, with
`noncodingHexamerSequences` = its non-coding table set, gives (R 4.x / CPAT 3.0.5): intercept −4.5133790317038329,
mRNA −0.055765617893335499, ORF 0.10892994611389771, Fickett 5.0407879119821963, hexamer 3.8232944199889674,
deviance 17.373176228178064, 6 iterations, converged, cutoff 0.64722981501159438, sensitivity 10/13,
specificity 7/9, 13 coding and 9 non-coding samples.

## Performance

- **Time Complexity:** O(total sequence length + n · ORF scan + 25 · n · 5²) for n transcripts
- **Space Complexity:** O(4096) tables + O(n) features

## See Also

- [cpat_coding_probability](cpat_coding_probability.md) - score transcripts with the trained model
- [coding_potential](coding_potential.md) - hexamer log-likelihood score
