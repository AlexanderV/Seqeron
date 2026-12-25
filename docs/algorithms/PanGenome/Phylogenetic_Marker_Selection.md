# Phylogenetic Marker Selection

| Field | Value |
|-------|-------|
| Algorithm Group | PanGenome |
| Test Unit ID | PANGEN-MARKER-001 |
| Related Projects | Seqeron.Genomics.Metagenomics |
| Implementation Status | Reference |
| Last Reviewed | 2026-12-23 |

## 1. Overview

Phylogenetic marker selection picks, from a pan-genome's gene clusters, the genes most suitable for reconstructing strain relationships. The established practice (panX, Roary) is to keep **single-copy core genes** — clusters present in every genome with exactly one gene per genome — and to use the **variable (parsimony-informative) positions** of their alignments, because invariant columns carry no topological signal [1][2]. This implementation selects single-copy core clusters, aligns the members of each, scores each by its number of parsimony-informative sites (PIS) using the column criterion of Zvelebil & Baum (2008) [4], keeps those with at least one PIS, and returns them ranked by descending PIS. It is a deterministic, specification-driven filter; it does not build a tree.

## 2. Scientific / Formal Basis

### 2.1 Domain Context

A pan-genome partitions genes into clusters (ortholog groups). The **core genome** is the set of clusters shared by (nearly) all genomes; Roary defines core as present in **≥ 99%** of samples [2]. For phylogeny, only **single-copy core** clusters are used — panX: "gene clusters in which all strains are represented exactly once" [1]; Roary filters paralog-containing clusters out of the core gene alignment [2][3]. Within those genes, the **parsimony-informative sites** are the columns that can discriminate tree topologies [4].

### 2.2 Core Model

A multiple-sequence-alignment column is **parsimony-informative** iff it has at least two different character states and each of at least two of those states occurs in at least two sequences (Zvelebil & Baum 2008) [4]. Monomorphic columns (one state) and singleton columns (a variant in only one sequence) are excluded because they imply the same number of changes on every topology [4].

A cluster is selected as a marker iff: (a) it is single-copy core — present in all `totalGenomes` with exactly one gene per genome [1][2][3]; and (b) its member alignment has ≥ 1 parsimony-informative site. Criterion (b) and the ranking by the site count are this library's: panX builds its tree from all variable positions of all single-copy core genes and Roary from all core genes; a gene with only singleton variants is variable but supports every topology equally under parsimony.

Character states are the bases A, C, G, T/U or the 20 amino acids (case-insensitive). Gaps, N, X, `?`, ambiguity codes and other symbols are missing data, as in IQ-TREE `Alignment::computeConst` / `buildStateMap` [5].

### 2.4 Properties and Invariants

| ID | Invariant | Holds because |
|----|-----------|---------------|
| INV-01 | 0 ≤ PIS ≤ alignment length | each column contributes 0 or 1 [4] |
| INV-02 | Monomorphic or singleton column contributes 0 | excluded by the definition [4] |
| INV-03 | Column with ≥ 2 states each in ≥ 2 sequences contributes exactly 1 | minimal informative pattern [4] |
| INV-04 | Every selected marker is single-copy core (all genomes, one gene each) | panX "exactly once"; Roary paralog filtering [1][2][3] |
| INV-05 | Every selected marker has ≥ 1 PIS | library criterion (§2.2) |
| INV-06 | Markers ordered by descending PIS; result size ≤ `maxMarkers` | library criterion |
| INV-07 | PIS is invariant to row order and to bijective state relabeling | column-content property [4] |

### 2.5 Comparison with Related Methods (Optional)

| Aspect | This (single-copy core + PIS) | Identity-band heuristic (removed) |
|--------|-------------------------------|-----------------------------------|
| Marker definition | single-copy core gene [1][2] | clusters in an average-identity band (unsourced) |
| Informativeness measure | parsimony-informative sites [4] | consensus-sequence length (unsourced) |
| Source backing | panX, Roary (single-copy core, alignment), Zvelebil / IQ-TREE (site) | none |

## 3. Contract

### 3.1 Inputs and Parameters

| Name | Type | Default | Description | Constraints |
|------|------|---------|-------------|-------------|
| `alignedSequences` | `IReadOnlyList<string>` | required | rows of an alignment for PIS counting | equal length; ≥ 2 rows for any PIS |
| `sequenceType` | `GeneSequenceType` | Auto | alphabet that defines the states | Auto: nucleotide when > 90 % of symbols other than gaps/?/N/X/~ are ACGTU (IQ-TREE `detectSequenceType`) |
| `aligner` | `Func<rows, rows>` | `AlignGeneSequences` | multiple aligner (e.g. MAFFT) | one equal-length row per input |
| `genomes` | `IReadOnlyDictionary<string, IReadOnlyList<(string,string)>>` | required | genome → (gene id, sequence) | used to recover cluster member sequences |
| `coreClusters` | `IEnumerable<GeneCluster>` | required | candidate clusters | typically the core set; an id shared by several genomes is read from `GenomeIds` at the same position |
| `totalGenomes` | `int` | required | total genomes in the analysis | > 0 |
| `maxMarkers` | `int` | 100 | cap on returned markers | > 0 |

### 3.2 Output / Return Value

| Field | Type | Description |
|-------|------|-------------|
| (PIS) | `int` | number of parsimony-informative columns |
| (markers) | `IEnumerable<GeneCluster>` | single-copy core markers, descending PIS, ≤ `maxMarkers` |

### 3.3 Preconditions and Validation

`CountParsimonyInformativeSites`: null, < 2 rows, empty rows, or rows of unequal length → 0 (not an alignment). Case-insensitive; U = T; non-state symbols ignored. An aligner that does not return one equal-length row per input → `InvalidOperationException`. `SelectPhylogeneticMarkers`: null `genomes`/`coreClusters`, `totalGenomes` ≤ 0, or `maxMarkers` ≤ 0 → empty sequence. Clusters that are not single-copy core, or have 0 PIS, are dropped.

## 4. Algorithm

### 4.1 High-Level Steps

1. Index genome → gene id → sequence.
2. For each candidate cluster, keep only single-copy core: `GenomeCount == totalGenomes` and `GeneIds.Count == totalGenomes`, every gene resolvable.
3. Align the member sequences (skipped when all are identical; a member on the `-` strand, `GeneCluster.GeneStrands`, is first reverse-complemented). Default `AlignGeneSequences`: centre-star (Gusfield 1993) with the longest member as centre; each distinct member is aligned to it by global affine alignment (`SequenceAligner.GlobalAlignAffine`, BLASTN defaults reward 2, penalty −3, gap cost 5 + 2k) and the pairwise gaps are merged ("once a gap, always a gap").
4. Count parsimony-informative sites; keep clusters with PIS ≥ 1; order by descending PIS (ties by ordinal cluster id), take `maxMarkers`.

Core genome alignment (`CreateCoreGenomeAlignments` / `CreateCoreGenomeAlignment`): the per-cluster alignments are concatenated in cluster order; a genome without the gene is padded with gaps; clusters with paralogs are left out (Roary `MergeMultifastaAlignments`, `ExtractCoreGenesFromSpreadsheet`).

### 4.2 Decision Rules, Scoring, Reference Tables, or Data Structures (Optional)

Parsimony-informative column test (Zvelebil & Baum 2008 [4]): tally states in the column; informative iff ≥ 2 distinct states each occur in ≥ 2 rows.

### 4.3 Complexity

| Operation | Time | Space | Notes |
|-----------|------|-------|-------|
| `CountParsimonyInformativeSites` | O(r · L) | O(s) | r rows, L columns, s distinct states per column |
| `SelectPhylogeneticMarkers` | O(n · g · L²) | O(L²) | n clusters, g distinct member sequences, L gene length (pairwise alignments); counting is O(g · L) |

## 5. Implementation Notes

### 5.1 Location and Entry Points

**Implementation location:** [PanGenomeAnalyzer.cs](../../../src/Seqeron/Algorithms/Seqeron.Genomics.Metagenomics/PanGenomeAnalyzer.cs)

- `PanGenomeAnalyzer.CountParsimonyInformativeSites(...)`: counts parsimony-informative columns of an alignment.
- `PanGenomeAnalyzer.SelectPhylogeneticMarkers(...)`: selects single-copy core markers ranked by PIS.
- `PanGenomeAnalyzer.AlignGeneSequences(...)`: default per-cluster multiple alignment.
- `PanGenomeAnalyzer.CreateCoreGenomeAlignment(s)(...)`: concatenated core genome alignment.

### 5.2 Current Behavior

Ties on equal PIS are broken by ordinal cluster id. Pairwise alignment uses the canonical `SequenceAligner.GlobalAlignAffine` (Gotoh DP); the suffix tree does not apply (the task is gapped alignment, not exact matching).

### 5.3 Conformance to Theory / Spec

**Implemented:**

- Single-copy core marker rule [1][2][3].
- Members are aligned before columns are read [1][2].
- Parsimony-informative column criterion [4] with IQ-TREE's state/missing-data handling [5].
- Roary-style core alignment with gap padding and paralog filtering [2].

**Differences from panX / Roary:**

- Aligner: centre-star instead of MAFFT / PRANK; supply either of them through `aligner`. Measured on simulated families (4–12 genes, 100–400 columns, substitutions 1–6 %, indels): mean |PIS − true| 1.5 per gene (MAFFT 7 default 1.3) for DNA (300 families, mean 41 PIS) and 1.2 (MAFFT 0.7) for protein (150 families); marker/non-marker call identical to the true alignment in 449 of 450.
- Protein members are scored by identity (2/−3), not BLOSUM62.
- Ranking/filter by PIS is a library criterion (§2.2).

**Not implemented:**

- Tree construction (FastTree/RaxML) and codon-aware alignment (PRANK).

### 5.4 Deviations and Assumptions (Optional)

| # | Item | Type | Impact | Status | Notes |
|---|------|------|--------|--------|-------|
| 1 | Centre-star instead of MAFFT/PRANK as default | Deviation | gap placement can differ for complex indels | accepted | `aligner` parameter |
| 2 | Old identity-band/length heuristic removed | Deviation (fix) | API signature changed; conforms to sources | fixed | unsourced thresholds were defects |

## 6. Edge Cases and Limitations

### 6.1 Edge Cases

| Case | Expected Behavior | Rationale |
|------|-------------------|-----------|
| < 2 aligned rows | PIS 0 | no state can occur in ≥ 2 rows [4] |
| Unequal-length members | aligned, then counted | indels are gaps (missing data) |
| Same gene id in several genomes | each genome's own sequence | ids are unique per genome only |
| Fully conserved single-copy core | not selected | 0 variable positions [1] |
| Paralog (genome with ≥ 2 genes) | not selected | not single-copy [1][2][3] |
| Below-core cluster | not selected | absent from a genome [2] |
| null/empty inputs | empty result, no exception | degenerate input |

### 6.2 Limitations

The default aligner is centre-star and is not codon-aware. Selection picks informative genes but does not guarantee a correct tree — core genes may be affected by homologous recombination [1].

## 7. Examples and Related Material (Optional)

### 7.1 Worked Example

**Numerical walk-through:** alignment s1=`AAAAA`, s2=`AAACA`, s3=`AACCG`, s4=`ACCTG`. Column 3 (A,A,C,C) and column 5 (A,A,G,G) each have two states each appearing twice → parsimony-informative; columns 1 (mono), 2 (singleton C), 4 (four singletons) are not → **PIS = 2** [4].

### 7.3 Related Tests, Evidence, or Documents

- Tests: [PanGenomeAnalyzer_SelectPhylogeneticMarkers_Tests.cs](../../../tests/Seqeron/Seqeron.Genomics.Tests/Unit/Metagenomics/PanGenomeAnalyzer_SelectPhylogeneticMarkers_Tests.cs) — covers `INV-01`–`INV-07`
- Evidence: [PANGEN-MARKER-001-Evidence.md](../../../docs/Evidence/PANGEN-MARKER-001-Evidence.md)
- Related algorithms: [Pan_Genome_Growth_Model](../PanGenome/Pan_Genome_Growth_Model.md)

## 8. References

1. Ding W, Baumdicker F, Neher RA. 2018. panX: pan-genome analysis and exploration. *Nucleic Acids Research* 46(1):e5. https://doi.org/10.1093/nar/gkx977
2. Page AJ, Cummins CA, Hunt M, et al. 2015. Roary: rapid large-scale prokaryote pan genome analysis. *Bioinformatics* 31(22):3691–3693. https://doi.org/10.1093/bioinformatics/btv421
3. Sanger Pathogens. Roary: the pan genome pipeline (documentation). https://sanger-pathogens.github.io/Roary/
4. Zvelebil M, Baum JO. 2008. *Understanding Bioinformatics*. Garland Science (definition via https://en.wikipedia.org/wiki/Informative_site).
5. IQ-TREE 2, `alignment/alignment.cpp` (`computeConst`, `buildStateMap`, `detectSequenceType`). https://github.com/iqtree/iqtree2
