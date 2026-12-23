# B10 → B05 cross-batch notes (Plan7ProfileHmm)

`Plan7ProfileHmm*` (`src/Seqeron/Algorithms/Seqeron.Genomics.Analysis/Plan7ProfileHmm*.cs`) lives in B05's folder; B10 edits it additively where the BUSCO / profile-completeness callers need HMMER-exact behaviour (F901, F1090-F1092 earlier). B05 should keep these members when it re-reviews the folder:

## R16-WP18 (F1530-F1534, real hmmsearch 3.4 without `--max`)

- `Plan7ProfileHmm.cs`: `Parse` now reads the two numbers of the `GA`, `TC` and `NC` header lines (`GatheringCutoff`, `TrustedCutoff`, `NoiseCutoff`, record `BitCutoff(Sequence, Domain)`); `GatheringThreshold` (GA1) keeps its meaning.
- New `Plan7ProfileHmm.HmmSearch.cs`: `HmmSearch(targets, HmmSearchOptions)` = `p7_Pipeline` per target (the existing filter cascade + `SearchSequence`) followed by `p7_tophits_Threshold`: `-E -T --domE --domT --incE --incT --incdomE --incdomT -Z --domZ --cut_ga --cut_tc --cut_nc`, Z = number of targets, domZ = number of reported sequences, c-Evalue = P x domZ, i-Evalue = P x Z, '!'/'?' inclusion flags. The `DomainEnvelope.IndependentEValue` field keeps its documented "Z = 1" meaning.
- Oracle `tools/review/oracles/B10/hmmer_default_oracle.py`, corpus `TestData/Assembly/hmmer_default_oracle.jsonl.gz`, test `Plan7ProfileHmm_HmmsearchDefaultReal_R16WP18_Tests` (Genomics.Tests, `Unit/Chromosome`).

## R19d (F1389, F1630-F1639, real hmmsearch 3.4 / busco 5.5.0)

Additive edits in `Plan7ProfileHmm*` (keep them when B05 re-reviews the folder):
- `Plan7ProfileHmm.cs`: residue codes 20..23 for the degenerate letters B, J, Z, X (`DegenerateFirst`, `DegenMembers`; U and O still map to C and K); `EmissionLogOddsHmmer` / `EmissionLogOdds` return `ExpectedLogOdds` (Easel `esl_abc_FExpectScVec`: member log-odds weighted by the background) for them; `Null2LnOf` / `Null2OddsOf` average the member null2 odds without weights (`esl_abc_FAvgScVec`) in `SeqBias`, the envelope null2, the multi-domain region sum; instance field `_backgroundProb`; `doNull2` parameter through `FindDomainsCore` / `AddEnvelope` / `RescoreEnvelope` / `RegionTraceEnsemble` (`--nonull2`).
- `Plan7ProfileHmm.Filters.cs`: `BiasFilterOdds` (degenerate emission odds of the bias filter HMM, `esl_hmm_Configure`).
- `Plan7ProfileHmm.DomainAlignment.cs`: `SearchSequence(sequence, bool null2 = true)`; `AlignedResidue` shows B/J/Z/X.
- `Plan7ProfileHmm.HmmSearch.cs`: `HmmSearchOptions.Null2` (default true); the domain cache key carries the flag.
Tests: `Plan7ProfileHmm_HmmsearchDegenerateReal_R19d_Tests` (corpus `hmmer_degenerate_oracle.jsonl.gz`, 104 real runs). Open item for B05 (F1630): with `--max` weak biased sequences (about -3 bits) open a region in the port that hmmsearch 3.4 does not open (6 sequences in 3 of 8 families; independent of degenerate letters).

## R20d (F1630 closed, F2000-F2009, real hmmsearch 3.4)

Additive edit in `Plan7ProfileHmm.cs` (`AddEnvelope`; keep it when B05 re-reviews the folder): a region flagged multi-domain by `is_multidomain_region` (`rt3` = 0.20) is resolved by the stochastic-traceback ensemble; when that ensemble holds no cluster of posterior >= `min_posterior` (0.25), `p7_domaindef_ByPosteriorHeuristics` runs its envelope loop `nc = 0` times and `p7_Pipeline` returns at `nenvelopes == 0` (the sequence is not reported). The port used to fall back to "the whole region as one envelope" there, which reported the weakly scoring biased sequences hmmsearch --max does not report (6 sequences in 3 of 8 families of `hmmer_degenerate_oracle`, F1630). Now no envelope is produced; `n2sc[i..j]` of the region is still set from the ensemble (as `region_trace_ensemble` does before the cluster loop). Test: `Plan7ProfileHmm_HmmsearchDegenerateReal_R19d_Tests` no longer allows any difference.


## R22c (F2190-F2193, real hmmsearch 3.4)

Additive edit in `Plan7ProfileHmm.Filters.cs` (keep it when B05 re-reviews the folder): `MsvFilterScore` / `MsvFilterBitScore` (the 8-bit `p7_MSVFilter` / `p7_SSVFilter` score of `impl_sse/msvfilter.c`, scale 3/ln 2, base 190), `ViterbiFilterScore` (the 16-bit `p7_ViterbiFilter`, scale 500/ln 2, base 12000, lazy F rule), helpers `FloatMatchScores` and `Wordify`; `RunHmmerFilters` thresholds these two instead of the generic float `MsvScore` / `LocalViterbiScore` (both unchanged and still public). Effect: the 11 sequences that only one program reported in `hmmer_h74_oracle` (F2002) are gone. Residual (F2193): the stochastic traceback of `RegionTraceEnsemble` samples a double matrix where HMMER samples the single-precision SSE matrix: 8 sequences of 12,245 keep another domain definition (see `docs/Evidence/ASSEMBLY-COMPLETE-001-Evidence.md`, R22c). Test: `Plan7ProfileHmm_HmmsearchFiltersReal_R22c_Tests`.

## R24d (F2193 closed, F2290-F2299, real hmmsearch 3.4)

Changes in `Plan7ProfileHmm*` (keep them when B05 re-reviews the folder). Not purely additive: the double-precision domain definition was replaced.
- New `Plan7ProfileHmm.SinglePrecision.cs` (striped `Vector128<float>` profile, `p7_Forward`, `p7_Backward`, decoding, null2 by expectation, `p7_FLogsum`) and `Plan7ProfileHmm.SinglePrecisionDomains.cs` (`FindDomainsCore`, `p7_StochasticTrace`, null2 by trace, OA alignment, envelope rescoring).
- Removed from `Plan7ProfileHmm.cs`: the double `AddEnvelope` / `RescoreEnvelope` / `DomainDecoding` / `Null2ByExpectation` / `RegionTraceEnsemble` / `StochasticTrace` / `FChooseN` / `Null2ByTrace` / `Null2OddsOf`; `ClusterEnsemble` now orders by start before removing dominated clusters and uses float thresholds. `RunForwardBackward` (double) stays for the `DebugLocalForwardBackward` hook of the differential tests.
- `Plan7ProfileHmm.DomainAlignment.cs`: `SearchSequence` sums in float as `p7_Pipeline`; the double OA alignment is gone. `Plan7ProfileHmm.Filters.cs`: the Forward stage of `RunHmmerFilters` uses the float Forward score.
- Unchanged public scores: `LocalForwardScore`, `LocalViterbiScore`, `MsvScore`, `HmmSearchBitScore`, `Null2BiasBits`, glocal `ViterbiScore` / `ForwardScore`.
