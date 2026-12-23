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
| `AnnotateHigherOrderRepeats` | Which HORs does the array hold, including nested repeats? |
| `FindHigherOrderRepeatCopies` | Where are the copies of one HOR, and how does each differ from the canonical one? |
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
(`SequenceAligner.GlobalAlign`); a block at least **65 %** identical is an alpha-satellite monomer. Calibration: 7580
blocks of HSat1-3, beta and gamma satellite, centromeric transition regions of CHM13v2.0 and random DNA reach at most
62.8 %.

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
of the older layers are the published consensus monomers of Altemose et al. 2022 (PMC9233505; taken from the alignment
doi:10.6084/m9.figshare.19299857, CC BY 4.0) (see `Resources/README.md` of the project).

With reference monomers that carry no family, only the A/B types of the HOR unit are available: alternating A·B gives
`Sf1OrSf2Dimeric` (guarded by the `CHROM-CENT-001` limitation policy), B B B A A gives SF3, anything else is `Unknown`.

### 3.5 All HORs, nested repeats and variants

`AnnotateHigherOrderRepeats` follows the method published for HiCAT[5] (paper and pseudocode; the GPL program was not used):

1. **Cut.** The array is decomposed with the reference monomers rotated to start where the template published with HiCAT starts
   (`AATCTGCAAG…`, 14 bases after the conserved `…CTCTTTTTGTAG`). The cut decides how hybrids of two monomers are typed (section 5.1). With a
   `reference` argument the monomers are cut where that reference starts.
2. **Types.** Two monomers are linked when 1 − edit distance / longer length exceeds a threshold. The Louvain communities[6] of this
   graph are the monomer types (`LouvainCommunities`).
3. **Mining.** Tandem repeats of the type sequence are searched from unit length 1 up to `maxUnitMonomers` (40). When one is found it is
   replaced by a single unit and the search starts again at 1. A repeat inside a unit is thus folded first, and the longer HOR around it
   becomes visible.
4. **Merging.** Units that are rotations of each other are one HOR. Score = coverage × degree of nesting = units × unit length /
   monomers.
5. **Threshold.** Without `typeSimilarityPercent`, steps 2-3 run at 94, 94.5 ... 99.5 % and the threshold with the largest coverage is kept
   (the lowest one on a tie), as in the paper: "the largest coverage". The coverages published for all thresholds with the HiCAT results
   confirm the rule for chr5, chr9 and chr17.

`CanonicalUnit` is the most frequent copy written out in full. When a type recurs in it, the HOR is a *cascading* one.[2]
`FindHigherOrderRepeatCopies` places every monomer on this unit with the fewest jumps and cuts the array into copies: `UnitPositions`
such as `1 2 4 5` (deletion), `1 2 3 2 3 4 5` (duplication) or `1 2 3 0 4 5` (foreign monomer).

Choices made where the papers are silent: coverage counts only outermost runs with a unit of at least 2 types; runs of one
type alone are not reported; a unit starts at its smallest rotation; the copies start at the unit position that gives the most
canonical copies.

### 3.6 Complexity

Decomposition: time O(sequence length × total reference length), memory O(sequence length + total reference length).
HOR period: up to O(*M*²) monomer comparisons when nothing recurs, about *M* × period otherwise.
Annotation: O(*U*²) comparisons of the *U* distinct monomers, filtered by shared q-grams; measured 5 s for 1 Mb and 10-40 s for 2-4 Mb.

## 4. Contract

| Input | Result |
|-------|--------|
| `null` / empty | no signal; HOR `(false, 1, monomerLength, 0, 0, NaN, NaN)`; family `Unknown` |
| fewer than two monomers | HOR period 1, `MonomerCount` set |
| identical monomers only | HOR period 1, `HasHigherOrderStructure = false`, inter-HOR identity 100 |
| no recurring monomers | HOR period 1, inter-HOR identity NaN, `PeriodSupport` 0 |
| `monomerLength < 1` | `ArgumentOutOfRangeException` |
| empty reference, or a reference monomer without sequence | `ArgumentException` |

`AnnotateHigherOrderRepeats`: no alpha satellite gives an empty annotation; `typeSimilarityPercent` outside [50, 100) or
`maxUnitMonomers` < 1 throws `ArgumentOutOfRangeException`.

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

Whole arrays, `AnnotateHigherOrderRepeats` against published annotations of the same assembly:

| Comparison | Result |
|------------|--------|
| Monomer types on chr15[2] | 99.5 % of 5600, 97.0 % of 1589 and 94.6 % of 3280 monomers agree |
| chr15 cascading 15-mer[2] | 446 copies, 283 canonical; published 429 and 279 |
| chr15 20-mer[2] | 168 copies; published 164 |
| chr15 25-mer / 26-mer[2] | 44 / 12 canonical; published 51 / 14 copies |
| First HOR of 23 live arrays, HiCAT Table S4[5] | same unit length and a number of units within 10 % for 22 arrays (21 the same order of types); chr15 differs |
| Other HORs listed there (68) | 47 within 10 % |

### 5.1 Why the cut matters

chr5 and chr9 hold hybrids of two monomer types. How similar a hybrid monomer is to its parents depends on where in the monomer the block
starts. Cut at the start of the library monomers (`CATTCTCAG…`), the hybrids are merged with a parent at 94 % and a short unit wins; cut at the
published position they are types of their own. First HOR at 94 % with five cuts, the template turned by 0, 20, 40, 60 and 80 bases:

| Array | Published | 0 | 20-80 |
|-------|-----------|---|-------|
| chr5 | 12-mer ×607 | 12-mer ×646 | 10-, 8-, 6- or 4-mer |
| chr9 | 11-mer ×717 | 11-mer ×784 | 4-mer |
| chr17 | 14-mer ×1282 | 14-mer ×1286 | 15- or 16-mer |

Coverage is no guide to the cut: on chr5 the library cut has the highest one.

## 6. Limits

- `DetectHigherOrderRepeat` reports the dominant period only; use `AnnotateHigherOrderRepeats` for nested HORs and variants.
- The annotation depends on the similarity threshold and on the cut. Set `typeSimilarityPercent` and `reference` when the types are known.
- chr15: two thresholds have almost the same coverage. At 95.5 % (0.946) the first HOR is the 15-mer of Glunčić et al.; at 94 % (0.940) it is an
  11-mer (×343) followed by a 4-mer (×638), as in HiCAT Table S4 (×305, ×635).
- chr17: the 14-mer has a canonical copy of 16 monomers, the known 16-mer unit of D17Z1, because two types occur twice in it.
- When the same monomers are duplicated in several copies, `FindHigherOrderRepeatCopies` can start the unit at them; the extra
  duplicates are then short copies of their own.
- The input should hold more than two HOR units: the period cannot exceed half of the monomers.
- SF18 has no reference monomer. Archaic SF01/SF02 arrays contain SF5 classes, so pieces of a few monomers can be reported as SF5.
- One family is reported per call; split a pericentromeric region into its layers first (`DecomposeAlphaSatellite` gives the class
  of every monomer).

## 7. Related Files

- Implementation: [ChromosomeAnalyzer.AlphaSatellite.cs](../../../src/Seqeron/Algorithms/Seqeron.Genomics.Chromosome/ChromosomeAnalyzer.AlphaSatellite.cs), [MonomerDecomposer.cs](../../../src/Seqeron/Algorithms/Seqeron.Genomics.Chromosome/MonomerDecomposer.cs)
- Implementation: [ChromosomeAnalyzer.HigherOrderRepeats.cs](../../../src/Seqeron/Algorithms/Seqeron.Genomics.Chromosome/ChromosomeAnalyzer.HigherOrderRepeats.cs), [LouvainCommunities.cs](../../../src/Seqeron/Algorithms/Seqeron.Genomics.Infrastructure/LouvainCommunities.cs)
- Tests: [HOR annotation](../../../tests/Seqeron/Seqeron.Genomics.Tests/Unit/Chromosome/ChromosomeAnalyzer_HigherOrderRepeatAnnotation_Tests.cs), [alpha satellite](../../../tests/Seqeron/Seqeron.Genomics.Tests/Unit/Chromosome/ChromosomeAnalyzer_AlphaSatellite_Tests.cs), [HOR](../../../tests/Seqeron/Seqeron.Genomics.Tests/Unit/Chromosome/ChromosomeAnalyzer_HigherOrderRepeat_Tests.cs), [family](../../../tests/Seqeron/Seqeron.Genomics.Tests/Unit/Chromosome/ChromosomeAnalyzer_SuprachromosomalFamily_Tests.cs)
- Evidence: [CHROM-CENT-001-Evidence.md](../../../docs/Evidence/CHROM-CENT-001-Evidence.md)
- [Centromere_Analysis.md](Centromere_Analysis.md)

## 8. References

1. McNulty SM, Sullivan BA. 2018. Alpha satellite DNA biology: finding function in the recesses of the genome. Chromosome Research 26:115-138. https://pmc.ncbi.nlm.nih.gov/articles/PMC6121732/
2. Glunčić M, Vlahović I, Rosandić M, Paar V. 2024. Novel Concept of Alpha Satellite Cascading Higher-Order Repeats (HORs) in the T2T-CHM13 Assembly of Human Chromosome 15. https://pmc.ncbi.nlm.nih.gov/articles/PMC11050224/
3. Shepelev VA, et al. 2009. The evolutionary origin of man can be traced in the layers of defunct ancestral alpha satellites flanking the active centromeres of human chromosomes. PLOS Genetics 5:e1000641.
4. Dvorkina T, Bzikadze AV, Pevzner PA. 2020. The string decomposition problem and its applications to centromere analysis and assembly. Bioinformatics 36(Suppl_1):i93-i101. https://doi.org/10.1093/bioinformatics/btaa454
5. Gao S, et al. 2023. HiCAT: a tool for automatic annotation of centromere structure. Genome Biology 24:58. https://doi.org/10.1186/s13059-023-02900-5 (CC BY 4.0)
6. Blondel VD, Guillaume JL, Lambiotte R, Lefebvre E. 2008. Fast unfolding of communities in large networks. J Stat Mech P10008. https://doi.org/10.1088/1742-5468/2008/10/P10008
