# Alpha Satellite: Monomers, Higher-Order Repeats and Suprachromosomal Families

| Field | Value |
|-------|-------|
| Algorithm Group | Chromosome Analysis |
| Test Unit ID | CHROM-ALPHASAT-001, CHROM-HOR-001 |
| Related Projects | Seqeron.Genomics.Chromosome, Seqeron.Genomics.Alignment |
| Implementation Status | Production |
| Last Reviewed | 2026-12-23 |

## 1. Overview

Human centromeres are built from alpha satellite: ~171-bp monomers in tandem. In a **higher-order repeat (HOR)** a
block of *n* different monomers is itself repeated, with nearly identical copies.[1][2] The monomer classes define
the **suprachromosomal family (SF)** of an array.[1][3]

| Method | Question |
|--------|----------|
| `DetectAlphaSatellite` | Is this sequence alpha satellite? |
| `DecomposeAlphaSatellite` | Where are the monomers, on which strand, and which class is each? |
| `DetectHigherOrderRepeat` | What is the HOR period? |
| `AssignSuprachromosomalFamily` | Which family is the array? |
| `FindCenpBBoxes`, `FindReverseCenpBBoxes` | Where are the CENP-B boxes on each strand? |

## 2. Scientific Basis

- Monomers within a HOR unit are 50-70 % identical ("differ in sequence by 10-40 %"); HOR copies in one array are
  97-100 % identical, divergence "typically less than 5 %".[1][2]
- "HOR unit length is determined by where the next monomer shows nearly total sequence identity to the first monomer in
  the HOR."[1]
- Monomers in human arrays are 167-172 bp long. An array cut every 171 bp drifts out of phase after a few units.
- Families: SF1 = J1·J2, SF2 = D2·D1, SF3 = W1-W5, SF4 = M1, SF5 = R2/R1. J2, D1, W1-W3 and R1 are B-type (CENP-B box);
  J1, D2, W4, W5, M1 and R2 are A-type.[1][3]
- String decomposition: represent a sequence as a concatenation of monomer copies with the best global alignment.[4]

## 3. Algorithm

### 3.1 Monomers

`MonomerDecomposer` solves the string decomposition problem[4] exactly for all reference monomers on both strands (match
+1, mismatch, insertion and deletion −1; N never matches). Each block is then aligned to its monomer
(`SequenceAligner.GlobalAlign`); a block at least **65 %** identical is an alpha-satellite monomer. Calibration: 7611
blocks of HSat1-3, beta and gamma satellite, centromeric transition regions of CHM13v2.0 and random DNA reach at most
62.3 %.

### 3.2 Detection

`IsAlphaSatellite` is true when these monomers cover at least half of the non-N sequence. `PeriodicityScore` (best
ungapped self-similarity at 166-176 bp), `BestPeriod`, `AtContent` and `CenpBBoxCount` (both strands) describe the sequence
and do not decide: HSat1A (42-bp unit, 4 × 42 = 168) and HSat3 (5-bp unit) are AT-rich and self-similar at these
periods.

### 3.3 HOR period

1. Take the monomers from the first to the last alpha-satellite monomer, on the strand of the majority. If the sequence is
   not alpha satellite, or `monomerLength` is not 171, cut it into pieces of `monomerLength`.
2. For each monomer *i* find the smallest *k* ≤ *M*/2 with identity(*i*, *i* + *k*) ≥ 95 %.
3. The period is the most frequent *k*, provided that at least half of the monomers that could recur do.
4. Report the unit length (median distance between monomers one period apart), copy number ⌊*M* / period⌋, mean inter-HOR
   identity (recurring pairs), mean intra-HOR identity (monomers of the first unit) and `PeriodSupport`.

Alignments that cannot reach 95 % are skipped with an exact q-gram bound.

### 3.4 Family

Every monomer gets the class of its closest consensus; the family is that of the most monomers (tie: `Unknown`).
`FamilySupport` is their fraction. The default reference is `LoadSuprachromosomalFamilyReference()`, with 37
classes of SF1-SF17, SF01 and SF02: the monomers of SF1-SF5, SF01 and SF02 are derived from the CC0 T2T-CHM13v2.0 assembly, those
of the older layers are the published consensus monomers of Altemose et al. 2022 (PMC9233505; CC BY 4.0) (see `Resources/README.md` of the project).

With reference monomers that carry no family, only the A/B types of the HOR unit are available: alternating A·B gives
`Sf1OrSf2Dimeric` (guarded by the `CHROM-CENT-001` limitation policy), B B B A A gives SF3, anything else is `Unknown`.

### 3.5 Complexity

Decomposition: time O(sequence length × total reference length), memory O(sequence length + total reference length).
HOR search: up to O(*M*²) monomer comparisons when nothing recurs, about *M* × period otherwise.

## 4. Contract

| Input | Result |
|-------|--------|
| `null` / empty | no signal; HOR `(false, 1, monomerLength, 0, 0, NaN, NaN)`; family `Unknown` |
| fewer than two monomers | HOR period 1, `MonomerCount` set |
| identical monomers only | HOR period 1, `HasHigherOrderStructure = false`, inter-HOR identity 100 |
| no recurring monomers | HOR period 1, inter-HOR identity NaN, `PeriodSupport` 0 |
| `monomerLength < 1` | `ArgumentOutOfRangeException` |
| empty reference, or a reference monomer without sequence | `ArgumentException` |

Results do not depend on letter case.

| ID | Invariant |
|----|-----------|
| INV-HOR-01 | `HasHigherOrderStructure` ⇔ `MonomersPerUnit ≥ 2` |
| INV-HOR-02 | for an array cut into fixed pieces `HorUnitLengthBp = MonomersPerUnit × monomerLength` |
| INV-HOR-03 | `HorCopyNumber = ⌊MonomerCount / MonomersPerUnit⌋` |
| INV-HOR-04 | a reported period has inter-HOR identity ≥ 95 % |
| INV-HOR-05 | deterministic |

## 5. Results on T2T-CHM13v2.0

| Array | Period | Unit (bp) | Family |
|-------|--------|-----------|--------|
| D7Z1 (chr7) | 6 | 1022 | SF1 |
| D11Z1 (chr11) | 5 | 850 | SF3 |
| D17Z1 (chr17) | 16 | 2715 | SF3 |
| D22Z1 (chr22) | 8 | 1364 | SF2 |
| DXZ1 (chrX) | 12 | 2057 | SF3 |
| DYZ3 (chrY) | 34 | 5785 | SF4 |

The unit tests hold these and further slices with values from an independent script
(`tools/review/oracles/B19/alpha_satellite_oracle.py`).

## 6. Limits

- Only the dominant HOR variant is reported; nested (cascading) HORs[2] are not decomposed.
- The input should hold more than two HOR units: the period cannot exceed half of the monomers.
- SF18 has no reference monomer. Archaic SF01/SF02 arrays contain SF5 classes, so pieces of a few monomers can be reported as SF5.
- One family is reported per call; split a pericentromeric region into its layers first (`DecomposeAlphaSatellite` gives the class
  of every monomer).

## 7. Related Files

- Implementation: [ChromosomeAnalyzer.AlphaSatellite.cs](../../../src/Seqeron/Algorithms/Seqeron.Genomics.Chromosome/ChromosomeAnalyzer.AlphaSatellite.cs), [MonomerDecomposer.cs](../../../src/Seqeron/Algorithms/Seqeron.Genomics.Chromosome/MonomerDecomposer.cs)
- Tests: [alpha satellite](../../../tests/Seqeron/Seqeron.Genomics.Tests/Unit/Chromosome/ChromosomeAnalyzer_AlphaSatellite_Tests.cs), [HOR](../../../tests/Seqeron/Seqeron.Genomics.Tests/Unit/Chromosome/ChromosomeAnalyzer_HigherOrderRepeat_Tests.cs), [family](../../../tests/Seqeron/Seqeron.Genomics.Tests/Unit/Chromosome/ChromosomeAnalyzer_SuprachromosomalFamily_Tests.cs)
- Evidence: [CHROM-CENT-001-Evidence.md](../../../docs/Evidence/CHROM-CENT-001-Evidence.md)
- [Centromere_Analysis.md](Centromere_Analysis.md)

## 8. References

1. McNulty SM, Sullivan BA. 2018. Alpha satellite DNA biology: finding function in the recesses of the genome. Chromosome Research 26:115-138. https://pmc.ncbi.nlm.nih.gov/articles/PMC6121732/
2. Rosandić M, et al. 2024. Novel Concept of Alpha Satellite Cascading Higher-Order Repeats (HORs) in the T2T-CHM13 Assembly of Human Chromosome 15. https://pmc.ncbi.nlm.nih.gov/articles/PMC11050224/
3. Shepelev VA, et al. 2009. The evolutionary origin of man can be traced in the layers of defunct ancestral alpha satellites flanking the active centromeres of human chromosomes. PLOS Genetics 5:e1000641.
4. Dvorkina T, Bzikadze AV, Pevzner PA. 2020. The string decomposition problem and its applications to centromere analysis and assembly. Bioinformatics 36(Suppl_1):i93-i101. https://doi.org/10.1093/bioinformatics/btaa454
