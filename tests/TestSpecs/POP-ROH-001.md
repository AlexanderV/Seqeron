# Test Specification: POP-ROH-001

**Test Unit ID:** POP-ROH-001
**Area:** PopGen
**Algorithm:** Runs of Homozygosity (PLINK `--homozyg` scanning window; consecutive runs) and F_ROH
**Status:** ☑ Complete
**Last Updated:** 2026-12-23

## 1. Sources

McQuillan et al. 2008 (F_ROH, L_auto); PLINK 1.9 `--homozyg` documentation and PLINK 1.90b7.2 as oracle; Meyermans et al. 2020 (steps of the window scan); Marras et al. 2015 and detectRUNS `consecutiveRUNS.run` as oracle. See [Evidence](../../docs/Evidence/POP-ROH-001-Evidence.md) and [algorithm doc](../../docs/algorithms/Population_Genetics/Runs_Of_Homozygosity.md).

## 2. Methods

| Method | Notes |
|--------|-------|
| `FindROH` | PLINK scanning window (canonical) |
| `FindROHConsecutive` | consecutive runs |
| `CalculateInbreedingFromROH` | F_ROH = ΣL_roh / L_auto |

## 3. Test cases

Canonical file: `tests/Seqeron/Seqeron.Genomics.Tests/Unit/Population/PopulationGeneticsAnalyzer_FindROH_Tests.cs`. All expected runs were produced by the oracle binaries.

| ID | Case | Expected |
|----|------|----------|
| M1 | 100 homozygous SNPs @20 kb, defaults | one run 0–1,980,000 (100) |
| M2 | three adjacent hets in 200 SNPs | none at minSnps 100; runs of 99 and 96 at 50 |
| M3 | one het, defaults | inside a single run of 120 |
| M4 | mixed het/missing track: defaults, `--homozyg-het` 0/1, window-het 0, threshold 0.5, window-missing 0 | PLINK runs |
| M5 | 49 / 50 SNPs with window 50 | none / SNPs 30–49 |
| M6 | gap equal to / above `maxGap` | joined / split |
| M7 | length (End−Start+1) and density boundaries; minSnps | pass / fail as PLINK |
| S1 | unsorted input, hom-alt calls | same run |
| S2 | empty input; invalid arguments; genotype 3 | empty; throws |
| C1–C6 | consecutive runs: trailing het included, leading het skipped, maxOppRun, maxMissRun | detectRUNS runs |
| C7 | consecutive gap (≥ maxGap) and length (End−Start) | as detectRUNS |
| F1 | two 10 Mb segments / 100 Mb | 0.20 |
| F2 | PLINK runs over L_auto = 2,673,768,000 bp (> Int32) | 5,320,000 / L_auto; with End+1: 5,320,002 / L_auto |
| F3 | no segments; genomeLength ≤ 0; End < Start; null | 0; NaN; throws |

Secondary coverage: `Properties`, `Metamorphic`, `Fuzzing` and `Combinatorial` PopGen files exercise `FindROHConsecutive` on small tracks. MCP: `Seqeron.Mcp.Population.Tests` (`RunsOfHomozygosityTests`, `InbreedingFromRohTests`).
