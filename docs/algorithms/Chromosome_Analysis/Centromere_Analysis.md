# Centromere Analysis

| Field | Value |
|-------|-------|
| Algorithm Group | Chromosome Analysis |
| Test Unit ID | CHROM-CENT-001 |
| Related Projects | N/A |
| Implementation Status | N/A |
| Last Reviewed | 2026-12-23 |

## 1. Overview

Centromere analysis locates candidate centromeric regions in a chromosome sequence and classifies the chromosome by centromere position. The candidates are the arrays of the most abundant tandem repeat, the criterion of Melters et al. (2013).[8] `FindCentromereCandidates` returns them ranked; `AnalyzeCentromere` takes the best one and derives the cytogenetic class from its midpoint. The position of a functional centromere is set by CENP-A chromatin, not by the sequence,[3] so the result is a prediction, not an annotation.

## 2. Scientific / Formal Basis

### 2.1 Domain Context

The centromere is a specialized chromosome region that joins sister chromatids and provides the kinetochore attachment site during cell division.[1][4] It separates the short `p` arm from the long `q` arm of the chromosome.[1]

The existing repository documentation also records the following centromere-associated sequence features in human chromosomes.[1][4]

| Feature | Description |
|---------|-------------|
| Alpha-satellite DNA | Approximately 171 bp tandem repeat units |
| Repeat content | High repetitive DNA content, often arranged in higher-order repeat units |
| Chromatin state | Constitutive heterochromatin |
| GC variability | Lower variability than many gene-rich regions |

Centromere-position nomenclature follows Levan et al. (1964) and is based on the arm-length ratio `q/p`.[2] Levan derive the regions by dividing the distance from the chromosome midpoint (M) to a tip (T) into four equal lengths (m, sm, st, t), i.e. centromeric-index cut-points 37.5 / 25 / 12.5; the tabulated arm-ratio cut-points are the rounded 1.7 / 3.0 / 7.0 (exact 1.667 / 3 / 7), and the implementation uses the published tabulated values.

| Classification | Arm Ratio (`q/p`) | Description |
|----------------|-------------------|-------------|
| Metacentric | `1.0` to `1.7` | Arms approximately equal in length |
| Submetacentric | `> 1.7` to `3.0` | Arms unequal but both substantial |
| Subtelocentric | `> 3.0` and `< 7.0` | One arm clearly shorter |
| Acrocentric | `>= 7.0` | One arm very short |
| Telocentric | `p = 0` | Centromere at an end |

### 2.2 Core Model

**Location.** Melters et al. (2013) searched 282 animal and plant species for tandem repeats and took the most abundant one as the candidate centromeric repeat: "In species with previously reported centromere repeats, the most abundant tandem repeat identified in our analysis matched the published sequence in almost every case" (38 of 43 species).[8] CentroMiner of quarTeT (Lin et al. 2023) applies the same idea to an assembled chromosome: tandem repeats with a monomer of 100-200 bp, clustered at 80 % identity, are joined to regions over gaps of up to 50 kb, and regions of at least 100 kb are candidates.[9]

**Class.** Levan et al. (1964): if the centromere midpoint splits the chromosome into arms of lengths `p` and `q`, the class depends on the ratio `q/p`.[2]

### 2.3 Modeling Assumptions

| ID | Assumption | Consequence if Violated |
|----|------------|--------------------------|
| ASM-01 | The assembly contains the satellite arrays of the centromere. | A collapsed or missing array gives `Unknown` or another satellite. |
| ASM-02 | The centromeric repeat is the most abundant tandem repeat. | Another satellite ranks first. Melters et al. name maize (knob repeats) and the tammar wallaby (third most abundant). |
| ASM-03 | The centromere has a tandem repeat at all. | Neocentromeres and repeat-free centromeres are not found. |

### 2.4 Properties and Invariants

| ID | Invariant | Holds because |
|----|-----------|---------------|
| INV-01 | When a centromere is found, `Start <= End` and `Length = End - Start`. | The result length is computed directly from the two stored boundaries. |
| INV-02 | `CentromereType` is one of `Metacentric`, `Submetacentric`, `Subtelocentric`, `Acrocentric`, `Telocentric`, or `Unknown`. | `ClassifyChromosomeByArmRatio` returns only those values. |
| INV-03 | `IsAcrocentric` is true if and only if `CentromereType == "Acrocentric"`. | The implementation sets the flag from the final type string. |
| INV-04 | `AlphaSatelliteContent` and `TandemRepeatContent` are in [0, 1]. | Both are covered bases / region bases. |
| INV-05 | Candidates are ordered by `FamilyLength`, then `RepeatLength`, both descending. | Explicit sort. |

## 3. Contract

### 3.1 Inputs and Parameters

| Name | Type | Default | Description | Constraints |
|------|------|---------|-------------|-------------|
| `chromosomeName` | `string` | required | Identifier copied into the result. | Preserved exactly in `CentromereResult.Chromosome`. |
| `sequence` | `string` | required | Chromosome sequence, case-insensitive. | `null`, empty or shorter than `windowSize` gives `Unknown`. |
| `windowSize` | `int` | `100000` | Shortest region reported, in bp. Arrays up to `windowSize / 2` apart are one region. | `> 0`, else `ArgumentOutOfRangeException`. The defaults equal CentroMiner `-l 100000 -g 50000`. |
| `minAlphaSatelliteContent` | `double` | `0.3` | Minimum `TandemRepeatContent` of the region. The name is historical: it applies to any satellite. | None; above 1 nothing is accepted. |

`FindCentromereCandidates(name, sequence, parameters)` and `FindCentromereCandidates(chromosomes, parameters)` take a `CentromereSearchParameters` record:

| Name | Default | CentroMiner | Description |
|------|---------|-------------|-------------|
| `MinPeriod` | `100` | `-n` | Shortest monomer, bp (Melters et al.: 50). |
| `MaxPeriod` | `200` | `-m` | Longest monomer, bp; at most 2000, the limit of the TRF model. |
| `MinMonomerIdentity` | `0.8` | `-s` | Identity of two monomers of one family. |
| `MaxPeriodDifference` | `10` | `-d` | Length difference of two monomers of one family, bp. |
| `MaxGap` | `50000` | `-g` | Largest gap between arrays of one region, bp. |
| `MinRegionLength` | `100000` | `-l` | Shortest region, bp. |

### 3.2 Output / Return Value

| Field | Type | Description |
|-------|------|-------------|
| `CentromereResult.Chromosome` | `string` | Chromosome identifier provided by the caller. |
| `CentromereResult.Start` | `int?` | Start coordinate of the detected region, or `null` when no centromere-like region is found. |
| `CentromereResult.End` | `int?` | End coordinate of the detected region, or `null` when no centromere-like region is found. |
| `CentromereResult.Length` | `int` | `End - Start` when a region is found, otherwise `0`. |
| `CentromereResult.CentromereType` | `string` | Cytogenetic class derived from the centromere midpoint and chromosome length. |
| `CentromereResult.AlphaSatelliteContent` | `double` | Fraction of the non-N bases of the region covered by human alpha-satellite monomers (`DetectAlphaSatellite`, `MonomerCoverage`). 0 for the satellites of most other species. |
| `CentromereResult.TandemRepeatContent` | `double` | Fraction of the region covered by the candidate repeat. |
| `CentromereResult.MonomerLength` | `int` | Length of the candidate monomer, or 0. |
| `CentromereResult.IsAcrocentric` | `bool` | Convenience flag for the `Acrocentric` class only. |
| `CentromereCandidate` | record | `Chromosome`, `Start`, `End` (half-open), `Length`, `Monomer`, `RepeatLength` (bases in arrays of the family or other copies of its monomer), `RepeatCoverage`, `FamilyLength` (bases in arrays of the family on all given chromosomes). |

### 3.3 Preconditions and Validation

`AnalyzeCentromere` throws `ArgumentOutOfRangeException` when `windowSize <= 0`; `FindCentromereCandidates` does so for a parameter outside its range. Symbols other than A, C, G and T never match, so an assembly gap is no repeat.

## 4. Algorithm

### 4.1 High-Level Steps

1. Find the tandem repeats of every chromosome with the TRF model (`RepeatFinder.FindApproximateTandemRepeats`, parameters 2 7 7 80 10 50, array length up to 3 Mb).
2. Of repeats that describe the same array keep the one with the shortest monomer, then apply the period limits.
3. Cluster the monomers into families, longest array first.
4. Join the arrays of a family over gaps of at most `MaxGap`; drop regions shorter than `MinRegionLength`.
5. In every region, and up to `MaxGap` beyond it, add the copies of the family monomer outside the arrays; apply step 4 again.
6. Order the regions by the abundance of their family, then by the bases covered by copies.
7. `AnalyzeCentromere`: take the first region with `RepeatCoverage >= minAlphaSatelliteContent`, compute the arm ratio about its midpoint, and measure its alpha-satellite content.

### 4.2 Decision Rules, Scoring, Reference Tables, or Data Structures

| Rule | Definition | Source |
|------|------------|--------|
| Same array | At least 90 % of the span is covered by accepted repeats with a shorter consensus. | "we only retained the shortest repeat";[8] 90 % is the overlap of TRF's redundancy rule |
| Same family | Lengths differ by at most `MaxPeriodDifference`, and the monomer occurs in two consecutive copies of the representative, on either strand, with at most `(1 - identity) x length` edits. | Clustering limits of CentroMiner;[9] duplicated target as in Melters et al., because the boundaries of a tandem repeat are arbitrary |
| Copy outside the arrays | At most `(1 - identity) x length` edits to the family monomer, on either strand; of overlapping matches the best one. A match lying half or more in an array is the array's own end run into the flank and is not counted. | Same limit as for the family; CentroMiner searches the monomers with BLASTN[9] |
| Abundance | Bases inside arrays of the family, on all given chromosomes. | Genomic fraction in Melters et al.[8] |

The same-array rule is applied before the period limits. A 42-bp satellite (HSat1A) is therefore not taken for its 126-bp multiple, and a higher-order repeat counts as its monomer.

### 4.3 Complexity

| Operation | Time | Space | Notes |
|-----------|------|-------|-------|
| Tandem-repeat search | O(n x period) scan plus one banded alignment per array | O(array x band) | Dominates; about 19 min for CHM13 chr21 (45 Mb) on one core, similar to TRF. Homopolymer and short-period arrays are the slowest. |
| Clustering | O(arrays x families x monomer) | O(arrays) | Bit-parallel edit distance. |
| Copies outside the arrays | O((region + 2 `MaxGap`) x monomer / 64) | O(region) | About 1 s for all families of CHM13 chrX. |
| Alpha-satellite content | O(region x reference length) | O(region) | `AnalyzeCentromere` only. |

## 5. Implementation Notes

### 5.1 Location and Entry Points

**Implementation location:** [ChromosomeAnalyzer.Centromere.cs](../../../src/Seqeron/Algorithms/Seqeron.Genomics.Chromosome/ChromosomeAnalyzer.Centromere.cs)

- `ChromosomeAnalyzer.AnalyzeCentromere(...)`: best region and Levan class.
- `ChromosomeAnalyzer.FindCentromereCandidates(...)`: ranked regions of one chromosome or of a genome.
- Reused: `RepeatFinder.FindApproximateTandemRepeats`, `ApproximateMatcher.FindEditEndPositions`, `ClassifyChromosomeByArmRatio`, `DetectAlphaSatellite`.
- Alpha-satellite-specific methods (`ChromosomeAnalyzer.AlphaSatellite.cs`): `DetectAlphaSatellite`, `DecomposeAlphaSatellite`, `FindCenpBBoxes`, `FindReverseCenpBBoxes`, `DetectHigherOrderRepeat`, `AssignSuprachromosomalFamily`; see [Higher_Order_Repeat_Detection.md](Higher_Order_Repeat_Detection.md).

### 5.2 Current Behavior

Validated on CHM13v2.0 against the censat track: the first candidate contains the live alpha-satellite array on chr21, chrX and the euchromatic part of chrY (0-28 Mb). Numbers are in the [evidence file](../../Evidence/CHROM-CENT-001-Evidence.md).

**Changed in 2026-12.** Earlier versions scored windows by 15-mer repeat density x (1 - GC standard deviation).

- Homopolymers, microsatellites and other repeats with a monomer below 100 bp are no longer reported.
- `Start` and `End` are the ends of the arrays, not multiples of the window step.
- `AlphaSatelliteContent` was that score; it is now a fraction of alpha satellite. The coverage by any satellite is `TandemRepeatContent`.
- The search is slower.

### 5.3 Conformance to Theory / Spec

**Implemented (from the cited theory/spec):**

- Most abundant tandem repeat as the candidate, shortest repeat per array, and comparison against a duplicated monomer.[8]
- Region building and default limits of CentroMiner.[9]
- Levan et al. (1964) nomenclature.[2]

**Different from the published pipelines:**

- Melters et al. use unassembled reads and exclude repeats covering less than 80 % of a read; here the input is an assembly.
- CentroMiner joins arrays of all families and ranks the regions by coverage. On human chromosomes unrelated minisatellites then join over tens of megabases, and the ranking misses the live array or hides it in a long region (evidence file). Here a region belongs to one family and the ranking is the abundance of Melters et al.
- CentroMiner searches the monomers in the whole chromosome with BLASTN. Here copies outside the TRF arrays count only in and next to a
  region, and never as abundance: some short arrays consist of pieces of dispersed elements such as Alu, and with all their copies three
  families (monomers of 181, 120 and 166 bp; 1.1-1.2 Mb each) would rank before the alpha satellite (1.0 Mb) of chr21.
- These copies change little on CHM13: the first region of chr21, chrX and chrY 0-28 Mb gains 0, 329 and 340 bp. TRF arrays already cover
  92.3, 96.9 and 87.2 % of the annotated alpha satellite; the hits of CentroMiner's own BLASTN search add 0.1, 0.2 and 1.1 points.
- Regions of dispersed families grow by them: chrY 0-28 Mb has two of a 133-bp family with 8 and 11 % coverage. They rank last, and
  `AnalyzeCentromere` rejects them.
- Gene and transposable-element tracks, which CentroMiner plots for a manual choice, are not used.

### 5.4 Deviations and Assumptions

| # | Item | Type | Impact | Status | Notes |
|---|------|------|--------|--------|-------|
| 1 | The parameter `minAlphaSatelliteContent` limits `TandemRepeatContent`. | Deviation | The name suggests human sequence only. | accepted | Kept for compatibility; the method also serves other species. |
| 2 | `Telocentric` is not reachable through `AnalyzeCentromere`. | Assumption | A region at a chromosome end is `Acrocentric`. | accepted | The midpoint of a region is never at position 0. |

## 6. Edge Cases and Limitations

### 6.1 Edge Cases

| Case | Expected Behavior | Rationale |
|------|-------------------|-----------|
| Empty or null sequence | `Unknown`, null boundaries, contents 0. | No tandem repeat. |
| Sequence shorter than `windowSize` | `Unknown`. | No region can be long enough. |
| Non-repetitive sequence | `Unknown`. | No tandem repeat. |
| Homopolymer or microsatellite | `Unknown`. | The monomer is too short.[8][9] |
| Lowercase input | Same result as uppercase. | The search is case-insensitive. |

### 6.2 Limitations

- The method cannot tell which of several arrays of one satellite carries the kinetochore; it prefers the longest.
- A satellite that is larger than the centromeric one on a single chromosome ranks first when that chromosome is analysed alone. Pass the whole genome to `FindCentromereCandidates` so that abundance is counted genome-wide.
- Monomers outside 100-200 bp need other `MinPeriod` / `MaxPeriod` values.
- TRF can bridge a few kilobases of unrelated sequence between two long, nearly perfect arrays; these bases count as covered.

## 7. Examples and Related Material

### 7.3 Related Tests, Evidence, or Documents

- Tests: [ChromosomeAnalyzer_Centromere_Tests.cs](../../../tests/Seqeron/Seqeron.Genomics.Tests/Unit/Chromosome/ChromosomeAnalyzer_Centromere_Tests.cs) — covers `INV-01` to `INV-05`
- Tests (SF assignment): [ChromosomeAnalyzer_SuprachromosomalFamily_Tests.cs](../../../tests/Seqeron/Seqeron.Genomics.Tests/Unit/Chromosome/ChromosomeAnalyzer_SuprachromosomalFamily_Tests.cs)
- Bundled CC0 reference + provenance: [Resources/README.md](../../../src/Seqeron/Algorithms/Seqeron.Genomics.Chromosome/Resources/README.md)
- Test specification: [CHROM-CENT-001.md](../../../tests/TestSpecs/CHROM-CENT-001.md)
- Evidence: [CHROM-CENT-001-Evidence.md](../../../docs/Evidence/CHROM-CENT-001-Evidence.md)
- Oracle: [cent_candidates_oracle.py](../../../tools/review/oracles/B19/cent_candidates_oracle.py)
- Related algorithms: [Karyotype_Analysis.md](Karyotype_Analysis.md)

## 8. References

1. Wikipedia contributors. 2026. Centromere. Wikipedia. https://en.wikipedia.org/wiki/Centromere
2. Levan A, Fredga K, Sandberg AA. 1964. Nomenclature for centromeric position on chromosomes. Hereditas. N/A
3. Mehta GD, Agarwal MP, Ghosh SK. 2010. Centromere identity: a challenge to be faced. Molecular Genetics and Genomics. N/A
4. Wikipedia contributors. 2026. Karyotype. Wikipedia. https://en.wikipedia.org/wiki/Karyotype
5. McNulty SM, Sullivan BA. 2018. Alpha satellite DNA biology: finding function in the recesses of the genome. Chromosome Research 26:115–138. https://pmc.ncbi.nlm.nih.gov/articles/PMC6121732/
6. Shepelev VA, Uralsky LI, Alexandrov AA, Yurov YB, Rogaev EI, Alexandrov IA. 2009. The evolutionary origin of man can be traced in the layers of defunct ancestral alpha satellites … PLOS Genetics 5(9):e1000641. https://doi.org/10.1371/journal.pgen.1000641
7. Storer J, Hubley R, Rosen J, Wheeler TJ, Smit AF. 2021. The Dfam community resource of transposable element families, sequence models, and genome annotations. Mobile DNA 12:2 (Dfam = CC0). https://doi.org/10.1186/s13100-020-00230-y
8. Melters DP, Bradnam KR, Young HA, et al. 2013. Comparative analysis of tandem repeats from hundreds of species reveals unique insights into centromere evolution. Genome Biology 14:R10 (CC BY 2.0). https://doi.org/10.1186/gb-2013-14-1-r10
9. Lin Y, Ye C, Li X, et al. 2023. quarTeT: a telomere-to-telomere toolkit for gap-free genome assembly and centromeric repeat identification. Horticulture Research 10:uhad127. https://doi.org/10.1093/hr/uhad127 (source, MIT: https://github.com/aaranyue/quarTeT)
10. Benson G. 1999. Tandem repeats finder: a program to analyze DNA sequences. Nucleic Acids Research 27:573-580. https://doi.org/10.1093/nar/27.2.573
