# Gene Clustering (Homolog Grouping by Sequence Identity)

| Field | Value |
|-------|-------|
| Algorithm Group | PanGenome |
| Test Unit ID | PANGEN-CLUSTER-001 |
| Related Projects | Seqeron.Genomics.Metagenomics |
| Implementation Status | Complete (CD-HIT port, both strands for nucleotides; optional CD-HIT word-filter emulation) |
| Last Reviewed | 2026-12-25 (B18 review, F3–F5, WP3 both strands) |

## 1. Overview

Gene clustering groups genes from multiple genomes into homolog families ("ortholog groups") so that downstream pan-genome analysis can decide which gene clusters are core, accessory, or unique. This implementation follows the CD-HIT greedy incremental clustering model [1][2]: sequences are processed from longest to shortest, the longest sequence seeds a cluster as its representative, and each subsequent sequence joins the first existing representative whose global sequence identity meets the threshold, otherwise it starts a new cluster. Membership is decided by **global sequence identity** — identical residues in CD-HIT's own band alignment divided by the length of the shorter sequence [2] — computed by a port of CD-HIT's pairwise stage (`diag_test_aapn`/`diag_test_aapn_est` + `local_band_align`, `cdhit-common.c++` [6]). The result is a deterministic, threshold-controlled partition of all input genes into clusters; it is a heuristic clusterer, not an exact optimum.

## 2. Scientific / Formal Basis

### 2.1 Domain Context

Pan-genome pipelines (e.g., Roary [3]) first reduce coding sequences into homologous gene families before classifying them as core/accessory. Roary pre-clusters with CD-HIT and refines with BLASTP + MCL at a default 95% identity [3]. The CD-HIT step is itself a complete identity-based clusterer [1][2] and is the model implemented here.

### 2.2 Core Model

**Global sequence identity** (CD-HIT default, `-G 1`) [2]:

> "global sequence identity calculated as: number of identical amino acids in alignment divided by the full length of the shorter sequence."

For a query `q` (the shorter / later sequence) and a representative `r`, with `k` identical aligned residues in CD-HIT's band alignment:

```
identity(q, r) = k / |q|            (1.0 if both empty; 0.0 if exactly one empty)
```

**CD-HIT's alignment** [6] (ported exactly; 48,000 random pairs bit-identical to CD-HIT's own functions):

- Residues: letters only, upper-cased (`Sequence::Read`), coded by `na2idx` (A,C,G,T/U, everything else N) or `aa2idx` (20 amino acids; B→N, Z→E, J/O/U/X → CD-HIT's index 20).
- Band: diagonal histogram of shared 4-mers without N (nucleotide) or dipeptides (protein), weighted by word complexity; the best window of 20 diagonals (`-b 20`) trimmed by `emax = int((1−c)·mlen)+1` (`diag_test_aapn(_est)`).
- Banded DP (`local_band_align`): scores ×655360; nucleotide `BLOSUM62_na` (match 2, mismatch −2; N reads the U row) with gap −6/−1; protein BLOSUM62 (the canonical `ProteinAligner.Score` table) with gap −11/−1; leading end gaps cost an extension per residue, a gap touching the last row/column opens at the extension cost, a positive match gains 4/3/2/1 by distance to the best diagonal; identities (`count3`) are counted on the traceback. A band that cannot be placed (`band_right ≥ |r|`, `band_left ≤ −|q|`) fails ⇒ not similar.
- Decision (`CheckOne`/`CheckOneEST`): aligned, `iden_no ≥ required_aa1` (`ComputeRequiredBases`; ≥1 for nucleotides), and `(float)iden_no/|q| ≥ c` — **single precision**, so 9/10 does not reach `c = 0.9`.

**Both strands (cd-hit-est `-r`, default 1)** [2][6] (`CheckOneEST`), nucleotide genes only:

1. The gene is compared as given (`comp = 0`).
2. Its reverse complement (`make_comp_iseq`: A↔T, C↔G, U read as T, every other letter N) is then compared (`comp = 1`), with the same required counts. A passing representative is taken only when no plus-strand match exists or it belongs to an **earlier** cluster than the plus-strand match (`rep->cluster_id >= seq->cluster_id` ⇒ skipped); again the first passing candidate in candidate order wins. At the same cluster the plus strand is kept.
3. The member is reported with the matched strand (`+/` or `-/` in `.clstr`; `GeneCluster.GeneStrands`), and its identity is that of the matched orientation.
4. With the word filter, the reverse-strand candidates come from the complemented words of the sorted forward list, not re-sorted (`aan_list_comp[j] = Comp_AAN_idx[word_encodes[j]]`), which fixes the `CountWords` order. Representatives are indexed by their forward words only.

**Greedy incremental clustering** [1]:

> "CD-HIT ... sorts the input sequences from long to short ... The first sequence is automatically classified as the first cluster representative sequence. Then each query sequence ... is compared to the representative sequences found before it, and is classified as redundant or representative based on whether it is similar to one of the existing representative sequences."

> "In default manner (fast mode), a query is grouped into the first representative without comparing to other representatives." [1]

A query joins the first representative `r` with `identity(query, r) >= idThreshold`; otherwise it becomes a new representative [1][2].

### 2.3 Modeling Assumptions

| ID | Assumption | Consequence if Violated |
|----|------------|--------------------------|
| ASM-02 | Homolog grouping is sufficient (no paralog separation) | Paralogous copies may share a cluster; Roary's gene-neighbourhood ortholog split [3] is not performed |

### 2.4 Properties and Invariants

| ID | Invariant | Holds because |
|----|-----------|---------------|
| INV-01 | Every input gene is in exactly one cluster (partition) | Each sequence is either redundant (joins one cluster) or a new representative [1] |
| INV-02 | Σ cluster sizes = number of input genes | Direct consequence of INV-01 |
| INV-03 | 0 ≤ identity ≤ 1; identical = 1.0 | Identical aligned residues ≤ query length [2][6] |
| INV-04 | Members of a cluster have identity ≥ threshold to its representative | Greedy join condition [1] |
| INV-05 | The cluster representative is the longest member | Long→short processing order [1] |
| INV-06 | A singleton cluster has AverageIdentity = 1.0 | A sequence is 100% identical to itself |
| INV-07 | The representative and every protein gene are on strand `+` | A representative is not compared; proteins have one strand [6] |

### 2.5 Comparison with Related Methods

| Aspect | This implementation (CD-HIT greedy) | Roary (full pipeline) |
|--------|-------------------------------------|------------------------|
| Similarity measure | Global identity, shorter-length denominator [2] | BLASTP %identity (default 95%) [3] |
| Clustering | Greedy first-match, representative-based [1] | CD-HIT pre-cluster + MCL [3] |
| Paralog split | No | Yes (gene neighbourhood) [3] |
| Determinism | Yes (stable long→short order) | Pipeline-dependent |

## 3. Contract

### 3.1 Inputs and Parameters

| Name | Type | Default | Description | Constraints |
|------|------|---------|-------------|-------------|
| `genomes` | `IReadOnlyDictionary<string, IReadOnlyList<(string GeneId, string Sequence)>>` | required | Genome id → genes | null → empty result; null inner lists skipped |
| `identityThreshold` | `double` | `0.9` (CD-HIT `-c` default [2]) | Global-identity cutoff for joining a cluster | typically in [0,1]; inclusive (`>=`, single precision as CD-HIT); CD-HIT itself accepts 0.8–1 (cd-hit-est) / 0.4–1 (cd-hit) |
| `sequenceType` (overload) | `GeneSequenceType` | `Auto` | `Nucleotide` (cd-hit-est scoring), `Protein` (cd-hit scoring), `Auto` = nucleotide iff every letter is A/C/G/T/U/N | — |
| `emulateCdHitWordFilter` (overload) | `bool` | `false` | `true`: CD-HIT's word index, short-word filter (`required_aan`, `required_aas`) and word-hit candidate order (`WordTable::CountWords`), reproducing the `cd-hit` / `cd-hit-est` program output | word length 10 (nt); 5, or the longest of 4..2 accepted by `Options::Validate` (protein) |
| `compareBothStrands` (overload) | `bool` | `true` (cd-hit-est `-r 1`) | Also compare the reverse complement of each nucleotide gene; `false` = `-r 0` | ignored for proteins |

### 3.2 Output / Return Value

| Field | Type | Description |
|-------|------|-------------|
| `ClusterId` | `string` | `cluster_1`, `cluster_2`, … in emission order |
| `GeneIds` | `IReadOnlyList<string>` | Member gene ids (representative first) |
| `GenomeIds` | `IReadOnlyList<string>` | Distinct contributing genome ids |
| `GenomeCount` | `int` | Number of distinct genomes (cluster occupancy) |
| `AverageIdentity` | `double` | Mean pairwise global identity within the cluster (1.0 for singletons) |
| `ConsensusSequence` | `string` | The representative (longest) member sequence |
| `GeneStrands` | `IReadOnlyList<char>?` | Per member (order of `GeneIds`), `+` or `-`: the strand that matched the representative; null for caller-built clusters. `CreateCoreGenomeAlignments` / `SelectPhylogeneticMarkers` reverse-complement `-` members before aligning |

### 3.3 Preconditions and Validation

`null` `genomes` → empty enumeration (no throw), matching the sibling `ConstructPanGenome` contract. Null inner gene lists are skipped. Empty input → empty enumeration. Only letters count and case is ignored (CD-HIT `Sequence::Read`); T and U are the same nucleotide code. Two empty sequences are defined identical (1.0); one empty + one non-empty → 0.0. CD-HIT discards sequences of ≤ 10 residues (`-l 10`); this API keeps them, and they go through the same band alignment (two short sequences that share no 4-mer/dipeptide get a corner band and usually no identities).

## 4. Algorithm

### 4.1 High-Level Steps

1. Flatten all genomes into `(genomeId, geneId, sequence)` records (skip null lists).
2. Order record indices by **decreasing sequence length** (stable; ties keep input order) [1].
3. For each record in that order: compare to existing representatives (creation order; with `emulateCdHitWordFilter`, only those passing CD-HIT's word filter, in its word-hit order); join the first that CD-HIT's decision accepts; for nucleotides then try the reverse complement against earlier clusters (§2.2); without a match create a new cluster with this record as representative [1][6].
4. For each cluster, compute distinct genome ids, mean pairwise identity (1.0 for singletons), and set the representative (longest member) as the consensus.

### 4.2 Decision Rules, Scoring, Reference Tables, or Data Structures

- **Identity cutoff:** inclusive `>=` `identityThreshold` on the single-precision identity; default 0.9 [2][6].
- **Global identity:** identical residues in CD-HIT's band alignment over the query (shorter) length [2][6].
- **Representative selection:** longest member by construction (long→short order) [1].

### 4.3 Complexity

| Operation | Time | Space | Notes |
|-----------|------|-------|-------|
| `ClusterGenes` | O(g·c·s) ≤ O(g²·s) | O(g) | g = total genes, c = clusters, s = sequence length; each gene compared to current representatives only (not all-pairs), so cost is bounded by clusters, worst case all-singletons = O(g²·s) |
| CD-HIT pairwise test | O(s·b) | O(s·b) | band alignment, b ≤ 21 diagonals, plus the k-mer diagonal histogram O(s + hits) |

## 5. Implementation Notes

### 5.1 Location and Entry Points

**Implementation location:** [PanGenomeAnalyzer.cs](../../../src/Seqeron/Algorithms/Seqeron.Genomics.Metagenomics/PanGenomeAnalyzer.cs)

- `PanGenomeAnalyzer.ClusterGenes(genomes, identityThreshold)`: greedy CD-HIT clustering into `GeneCluster` records.
- `PanGenomeAnalyzer.ClusterGenes(genomes, identityThreshold, sequenceType[, emulateCdHitWordFilter[, compareBothStrands]])`: alphabet / CD-HIT program emulation / strand overloads.
- MCP `cluster_genes` (parameters `sequenceType`, `emulateCdHitWordFilter`, `compareBothStrands`).
- Private CD-HIT port: `CreateCdHitContext`, `CdHitRequiredBases` (`ComputeRequiredBases`), `CdHitDiagonalBand` (`diag_test_aapn(_est)`), `CdHitLocalBandAlign` (`local_band_align`), `IsCdHitRedundant` (`CheckOne(EST)` decision), `CdHitEncodeWords` / `CdHitCandidates` / `CdHitAddWordCounts` (`EncodeWords`, `WordTable::CountWords`, `AddWordCounts`).
- `PanGenomeAnalyzer.CreatePresenceAbsenceMatrix(genomes, clusters)`: gene presence/absence rows derived from clusters (delegate).
- `PanGenomeAnalyzer.ClusterPresenceAbsence(genomes, ...)`: clustering plus that matrix without the average identities (no all-pairs alignment); used by the Heaps, decay and mixture overloads that take genomes and by the Metagenomics MCP estimators.

### 5.2 Current Behavior

Each query is compared against cluster **representatives** (the first/longest member), not against all members, matching CD-HIT fast mode [1] and bounding cost below the naive all-pairs O(g²). Clustering is deterministic: the long→short ordering is a stable sort (CD-HIT's counting sort is stable too), so equal-length genes retain input order. AverageIdentity is the mean over all member pairs of the CD-HIT identity of the later (shorter) member to the earlier one; a pair whose band cannot be placed contributes 0. Each ordered pair of distinct sequences is aligned once. With the word filter, a pair with fewer than `required_aas` band k-mer hits is rejected before the alignment (`CheckOne`). The **suffix tree was not used**: the operation is identity-scored similarity over whole gene sequences (an O(s) positional comparison per pair), not exact-substring occurrence search, so the repository suffix tree (`Contains`/`FindAllOccurrences`) does not apply.

### 5.3 Conformance to Theory / Spec

**Implemented (verbatim from the cited theory/spec):**

- Global sequence identity = identical residues in CD-HIT's band alignment / query length (CD-HIT `-G 1` default) [2][6], ported from `cdhit-common.c++`.
- Greedy incremental clustering: long→short order, longest-as-representative, first-match join, new-representative fallback [1].
- Cutoff default 0.9, compared in single precision [2][6].
- Nucleotide genes are compared on both strands by default, as cd-hit-est `-r 1` [2][6].
- Optional (`emulateCdHitWordFilter`): CD-HIT's word table, short-word filter and candidate order; output identical to `cd-hit` (45 datasets, c 0.4–1.0), and to `cd-hit-est` 4.8.1 with `-r 1` and `-r 0` (1,500 random nucleotide datasets, c 0.8–1.0, 78,427 sequences: members, representatives, matched strands and identities equal; 14,890 minus-strand members) in the B18 cross-checks.

**Default differs from the CD-HIT program (documented choice):**

- By default every representative is aligned, in creation order (no short-word filter): the filter is CD-HIT's speed device and also rejects some pairs that pass its alignment test (e.g. 37/41 = 0.902 at `-c 0.9` rejected for 23 < 24 band 4-mers), and it only exists for CD-HIT's accepted cutoffs and lengths > 10; the emulation reproduces it exactly when wanted.

**Not implemented:**

- Paralog-vs-ortholog separation by gene neighbourhood; **users should rely on:** the full Roary pipeline [3] for true ortholog groups (ASM-02).
- BLASTP/MCL refinement step of Roary; **users should rely on:** external Roary for large divergent pan-genomes.

### 5.4 Deviations and Assumptions

| # | Item | Type | Impact | Status | Notes |
|---|------|------|--------|--------|-------|
| 1 | Forward strand only (`-r 0`) replaced by cd-hit-est's default `-r 1` (WP3) | Deviation (fix) | A gene stored on the other strand joins its family | fixed | `compareBothStrands: false` = `-r 0` |
| 2 | Homolog (not ortholog) clustering | Assumption | Paralogs may share a cluster | accepted | ASM-02 |
| 3 | API name `CreatePresenceAbsenceMatrix` vs checklist `GeneratePresenceAbsenceMatrix` | Deviation | Naming only | accepted | non-correctness-affecting; sibling-consistent name kept |
| 4 | Prior k-mer Jaccard "identity" replaced by CD-HIT global identity | Deviation (fix) | Corrected misclassification of near-identical genes | fixed | conformance to [2] |
| 5 | Ungapped positional identity replaced by CD-HIT's band alignment (F3), single-precision cutoff and letter-only upper-cased reading (F4), optional word-filter emulation (F5) | Deviation (fix) | Internal indels no longer split homologs; boundary and case behaviour as CD-HIT | fixed | B18 review 2026-12 |
| 6 | Default mode aligns every representative (no short-word filter, creation order) | Deviation | May join pairs CD-HIT's filter skips, or pick another qualifying representative | accepted | `emulateCdHitWordFilter: true` reproduces the program |

## 6. Edge Cases and Limitations

### 6.1 Edge Cases

| Case | Expected Behavior | Rationale |
|------|-------------------|-----------|
| null `genomes` | empty enumeration | matches `ConstructPanGenome` contract |
| empty `genomes` | empty enumeration | no genes to cluster |
| genome with empty gene list | contributes nothing | nothing to add |
| both sequences empty | identity 1.0 | 0 differences over 0 positions |
| one sequence empty | identity 0.0 | no shared residues |
| `idThreshold = 1.0` | only sequences whose every residue aligns identically cluster | inclusive cutoff [2] |
| `idThreshold = 0.0` | genes with no identical aligned residue on either strand still separate | `iden_no ≥ required_aa1 ≥ 1` (nucleotide) [6] |
| reverse-complemented copy | same cluster, strand `-` | cd-hit-est `-r 1` |
| both strands match the same cluster (palindrome) | strand `+` | `CheckOneEST` tie rule [6] |
| minus-strand match to an earlier cluster than the plus match | earlier cluster, strand `-` | `CheckOneEST` [6] |
| identity exactly 9/10 at 0.9 | not clustered | single-precision `tiden_pc` [6] |
| lower case, spaces, digits | ignored / upper-cased | CD-HIT reads letters only [6] |
| singleton cluster | AverageIdentity 1.0 | self-identity (INV-06) |

### 6.2 Limitations

Heuristic (greedy, order-dependent on length) — not an optimal clustering. No paralog separation, no BLASTP/MCL refinement. One alphabet per call (all nucleotide or all protein).

## 7. Examples and Related Material

### 7.1 Worked Example

**API usage example:**

```csharp
var genomes = new Dictionary<string, IReadOnlyList<(string GeneId, string Sequence)>>
{
    ["g1"] = new[] { ("a", "ATGCATGCAT"), ("b", "TTTTTTTTTT") },
    ["g2"] = new[] { ("c", "ATGCATGCAT") }, // identical to a -> same cluster
};

foreach (var cluster in PanGenomeAnalyzer.ClusterGenes(genomes, identityThreshold: 0.9))
    Console.WriteLine($"{cluster.ClusterId}: occupancy={cluster.GenomeCount}");
// cluster_1: occupancy=2  (a + c)
// cluster_2: occupancy=1  (b)
```

**Numerical walk-through:** sequences `AAAAAAAAAA` (R), `AAAAAAAAAT` (Q1, 9/10=0.9), `CCCCCCCCCC` (Q3, 0/10=0.0). At threshold 0.8: R seeds cluster 1; Q1 joins (0.9 ≥ 0.8); Q3 starts cluster 2. Two clusters. At 0.9 Q1 would not join: CD-HIT compares the single-precision 0.9f = 0.89999998 with the cutoff.

**Strand example (cd-hit-est -c 0.9):** gene q matches the second cluster at 93 % as given and the first at 96 % reverse-complemented: with `-r 1` it is in cluster 1 “at -/96.00%”, with `-r 0` in cluster 2 “at +/93.00%”.

**Indel example (cd-hit-est -c 0.9 -r 0):** a 60-nt gene and its copy with one internal deletion: CD-HIT aligns all 59 residues (“+/100.00%”) and clusters them; the former ungapped comparison gave 38/59 = 0.644.

### 7.3 Related Tests, Evidence, or Documents

- Tests: [PanGenomeAnalyzer_ClusterGenes_Tests.cs](../../../tests/Seqeron/Seqeron.Genomics.Tests/Unit/Metagenomics/PanGenomeAnalyzer_ClusterGenes_Tests.cs) — covers INV-01..INV-06
- Evidence: [PANGEN-CLUSTER-001-Evidence.md](../../../docs/Evidence/PANGEN-CLUSTER-001-Evidence.md)
- Related algorithms: [PanGenome_Core_Accessory](../Metagenomics/PanGenome_Core_Accessory.md)

## 8. References

1. CD-HIT Algorithm wiki. weizhongli/cdhit. https://github.com/weizhongli/cdhit/wiki/1.-Algorithm
2. CD-HIT User's Guide (Li lab). `-c` / `-G` global sequence identity definition. https://vcru.wisc.edu/simonlab/bioinformatics/programs/cd-hit/cdhit-user-guide.pdf
3. Page AJ, Cummins CA, Hunt M, et al. 2015. Roary: rapid large-scale prokaryote pan genome analysis. Bioinformatics 31(22):3691–3693. https://doi.org/10.1093/bioinformatics/btv421
4. Li W, Godzik A. 2006. Cd-hit: a fast program for clustering and comparing large sets of protein or nucleotide sequences. Bioinformatics 22(13):1658–1659. https://doi.org/10.1093/bioinformatics/btl158
5. EMBOSS needle manual (percent-identity convention). https://galaxy-iuc.github.io/emboss-5.0-docs/needle.html
6. CD-HIT source, weizhongli/cdhit master: `cdhit-common.c++` (`diag_test_aapn`, `diag_test_aapn_est`, `local_band_align`, `ComputeRequiredBases`, `CheckOne`, `CheckOneEST`, `WordTable::CountWords`, `naa_stat`, `BLOSUM62`, `BLOSUM62_na`, `aa2idx`/`na2idx`), `cdhit-common.h` (defaults), `cdhit-est.c++` (NAA 10, `set_to_na`). https://github.com/weizhongli/cdhit
