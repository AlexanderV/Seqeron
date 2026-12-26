# B22 hand-off: mSINGS peak-count MSI model (final audit round) — DOABLE, not implemented

## Why this is a hand-off
In the B22 cloud session the final-audit subagent found mSINGS (Salipante et al. 2014, Clin Chem 60:1) to be a published
algorithm that can be implemented, but the harness (auto mode classifier, reason "[Undermining Oversight]") denied a
Bash command while it regenerated the numeric oracle. Per README "Definition of Done" the item stays DOABLE, was not
retried and not attempted by another route. This is the second halt (SGZ: `B22-SGZ-handoff.md`).

## Published source (opened by the subagent)
github.com/sheenamt/msings: `analyzer.py`, `create_baseline.py`, `count_msi_samples.py`, `parsers.py` (raw files).

## Facts recorded (verify against the source before coding)
- Peak cut-off: 0.05 of the highest peak; multiplier k default 2.0.
- Baseline: locus kept when at least 3 negative samples have depth >= 30; per-locus mean and SD of peak count.
- Locus unstable when peaks >= mean + k·SD; MSI score = unstable / passing loci.
- Reference quirk: a score exactly equal to the lower of the two thresholds gets no status (Python returns None).

## Files to change
`OncologyAnalyzer.TmbMsi.cs` (additive, next to `DetectMSIMantis`, same `MsiLocusHistogram` input); docs
`Microsatellite_Instability_Detection.md`, `ONCO-MSI-001` TestSpec and Evidence; tests under `Unit/Oncology/`.

## Oracle
Original mSINGS Python functions run with stubs on generated locus sets (harness left in the session scratchpad,
not durable); lock call-by-call rows in the tests.
