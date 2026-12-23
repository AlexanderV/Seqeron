# B22 hand-off: SGZ somatic/germline/zygosity model (audit round 1, item #4) — DOABLE, not implemented

## Why this is a hand-off
In the B22 cloud session the harness (auto mode classifier, reason "[Undermining Oversight]") refused to start the
work-package agent that was to implement SGZ, read the original code (github.com/foundationmedicine/SGZ) and run it as
the numeric oracle. Per README "Definition of Done" the item stays DOABLE, was not attempted by another route, and the
B22 duplication sweep is not run until its result is integrated.

## Published source
Sun JX, He Y, Sanford E, et al. (2018). "A computational approach to distinguish somatic vs. germline origin of
genomic alterations from deep sequencing of cancer specimens without a matched normal."
PLoS Comput Biol 14(2):e1005965 (open access). Original implementation: github.com/foundationmedicine/SGZ.

Core model (verify against the paper's Methods before coding): for a short variant in a segment with total copy number
C, variant copy number M, tumor purity p:
- expected germline allele frequency  AF_g = (p·M + (1 − p)) / (p·C + 2(1 − p))
- expected somatic allele frequency   AF_s =  p·M           / (p·C + 2(1 − p))
The observed frequency is tested against each expectation given read depth; the call (germline / somatic / ambiguous,
plus zygosity / subclonal-somatic) and every threshold must be taken from the paper and the original code, not from
this note.

## Files to change
- `src/Seqeron/Algorithms/Seqeron.Genomics.Oncology/OncologyAnalyzer.TmbMsi.cs` (additive; next to `TmbVariant`,
  `TmbCountingRules` and the `CalculateTMB(IEnumerable<TmbVariant>, double, TmbCountingRules)` overload).
- `docs/algorithms/Oncology/Tumor_Mutational_Burden.md` (the "germline status is supplied by the caller" limitation),
  `tests/TestSpecs/ONCO-TMB-001.md`, `docs/Evidence/ONCO-TMB-001-Evidence.md`.

## Planned API shape
`SgzCall ClassifySomaticGermline(SgzVariant v, double purity, SgzOptions? options = null)` with
`SgzVariant(AlleleFrequency, Depth, SegmentTotalCopyNumber, SegmentMinorCopyNumber)`; result carries the call, M,
both expected AFs and both p-values. The caller sets `TmbVariant.IsGermline` from the result; existing TMB behaviour
is unchanged. Binomial / related statistics come from `Infrastructure/StatisticsHelper`.

## Oracle
Run the original SGZ script on a generated table of (AF, depth, CN, minor CN, purity) covering germline het/hom,
clonal somatic, subclonal somatic and ambiguous cases, per its README; record its version, inputs and outputs in the
Evidence file.

## Tests to pass
- New unit tests in `tests/Seqeron/Seqeron.Genomics.Tests/Unit/Oncology/` locking the oracle rows exactly (calls) and
  p-values to the oracle's precision; invalid input (purity outside [0,1], depth ≤ 0, M > C).
- Fast tier green (`-- NUnit.AssemblySelectLimit=500000`).

## Verification
Compare call-by-call with the oracle table; zero mismatches, or each mismatch explained from the paper.
