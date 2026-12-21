# B10 → B05 cross-batch notes (Plan7ProfileHmm)

`Plan7ProfileHmm*` (`src/Seqeron/Algorithms/Seqeron.Genomics.Analysis/Plan7ProfileHmm*.cs`) lives in B05's folder; B10 edits it additively where the BUSCO / profile-completeness callers need HMMER-exact behaviour (F901, F1090-F1092 earlier). B05 should keep these members when it re-reviews the folder:

## R16-WP18 (F1530-F1534, real hmmsearch 3.4 without `--max`)

- `Plan7ProfileHmm.cs`: `Parse` now reads the two numbers of the `GA`, `TC` and `NC` header lines (`GatheringCutoff`, `TrustedCutoff`, `NoiseCutoff`, record `BitCutoff(Sequence, Domain)`); `GatheringThreshold` (GA1) keeps its meaning.
- New `Plan7ProfileHmm.HmmSearch.cs`: `HmmSearch(targets, HmmSearchOptions)` = `p7_Pipeline` per target (the existing filter cascade + `SearchSequence`) followed by `p7_tophits_Threshold`: `-E -T --domE --domT --incE --incT --incdomE --incdomT -Z --domZ --cut_ga --cut_tc --cut_nc`, Z = number of targets, domZ = number of reported sequences, c-Evalue = P x domZ, i-Evalue = P x Z, '!'/'?' inclusion flags. The `DomainEnvelope.IndependentEValue` field keeps its documented "Z = 1" meaning.
- Oracle `tools/review/oracles/B10/hmmer_default_oracle.py`, corpus `TestData/Assembly/hmmer_default_oracle.jsonl.gz`, test `Plan7ProfileHmm_HmmsearchDefaultReal_R16WP18_Tests` (Genomics.Tests, `Unit/Chromosome`).
