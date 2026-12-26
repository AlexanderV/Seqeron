# Ortholog Identification (Reciprocal Best Hits) and Paralog Identification

| Field | Value |
|-------|-------|
| Algorithm Group | Comparative Genomics |
| Test Unit ID | COMPGEN-ORTHO-001 |
| Related Projects | Seqeron.Genomics.Analysis |
| Implementation Status | Production (alignment RBH, InParanoid); heuristic (k-mer RBH) |
| Last Reviewed | 2026-12-25 |

## 1. Overview

Identifies orthologs between two genomes and paralogs. Three levels are offered:

| Method | Best-hit score | What it reports |
|--------|----------------|-----------------|
| `FindOrthologs` / `FindParalogs` | 5-mer Jaccard (alignment-free heuristic) | reciprocal best hits between / within genomes |
| `FindOrthologsByAlignment` (and `FindOrthologsFromHits`) | BLOSUM62 Smith-Waterman bit score | reciprocal best hits after Moreno-Hagelsieb & Latimer (2008) [3] |
| `FindInParanoidGroups` (and `FindInParanoidGroupsFromHits`) | BLOSUM62 bit score | InParanoid ortholog groups with in-paralogs [4] |

The k-mer methods are suited to closely related sequences only: an 80 %-identical protein pair with a substitution at every
fifth residue shares no 5-mer and is missed. Use the alignment methods for proteins.

## 2. Scientific / Formal Basis

### 2.1 Domain Context

Fitch (1970) defined two subclasses of homology: genes whose divergence is due to **speciation** are **orthologous**; genes whose divergence is due to **gene duplication** within an organism's history are **paralogous** [1]. Orthologs tend to retain function across species, which is why ortholog detection underpins cross-species functional annotation transfer [2]. Operationally, orthologs between two genomes are approximated by reciprocal best hits [2][3], and recent paralogs (in-paralogs) by within-genome best hits [4].

### 2.2 Core Model

Let G1, G2 be gene sets with sequences and let `sim(x, y)` be a symmetric similarity score.

- **Best hit:** `BH(x, T) = argmax_{y ∈ T} sim(x, y)` among targets `y` whose hit qualifies (similarity ≥ minIdentity and coverage ≥ minCoverage); ties broken deterministically [3].
- **Ortholog (RBH):** a pair `(g1 ∈ G1, g2 ∈ G2)` is an ortholog pair iff `BH(g1, G2) = g2` **and** `BH(g2, G1) = g1` [3]. A one-directional best hit (`BH(g1,G2)=g2` but `BH(g2,G1)≠g1`) is **not** an ortholog [2].
- **Paralog (in-paralog):** within a single genome G, a pair `(p, q ∈ G, p ≠ q)` is a paralog pair iff `BH(p, G\{p}) = q` **and** `BH(q, G\{q}) = p` [1][4].

Coverage gate: a hit qualifies only if it covers ≥ 50% of (the shorter) sequence [3].

### 2.4 Properties and Invariants

| ID | Invariant | Holds because |
|----|-----------|---------------|
| INV-01 | Every ortholog pair is reciprocal | RBH definition is symmetric by construction [3] |
| INV-02 | RBH output is a matching: no gene appears in two pairs | best hit is unique per gene (deterministic argmax) [3] |
| INV-03 | Every paralog pair is an unordered pair of distinct within-genome genes that are mutual best hits | in-paralog definition [1][4] |
| INV-04 | Output is deterministic and order-independent | deterministic best-hit ranking with ordinal tie-break [3] |
| INV-05 | Pairs below minIdentity or minCoverage are excluded | qualification gate [3] |

### 2.5 Comparison with Related Methods

| Aspect | RBH (this method) | COG / OrthoMCL clustering |
|--------|-------------------|---------------------------|
| Genomes per run | 2 | ≥ 3 (graph clustering) [2][5] |
| Output | pairwise matching | ortholog groups (with in-paralogs) [2][5] |
| Paralogs | reported separately by `FindParalogs` | merged into groups [2][5] |

## 3. Contract

### 3.1 Inputs and Parameters

| Name | Type | Default | Description | Constraints |
|------|------|---------|-------------|-------------|
| genome1Genes / genome2Genes / genes | `IReadOnlyList<Gene>` | required | genes, each with a non-empty `Sequence` | non-null; genes without a sequence are skipped |
| minIdentity | `double` | 0.3 | minimum similarity score to qualify | [0, 1] |
| minCoverage | `double` | 0.5 | minimum coverage fraction to qualify | [0, 1]; 0.5 per [3] |

### 3.2 Output / Return Value

| Field | Type | Description |
|-------|------|-------------|
| (return) | `IEnumerable<OrthologPair>` | reciprocal best-hit pairs; for `FindParalogs`, each unordered within-genome pair reported once |
| OrthologPair.Identity | `double` | k-mer Jaccard similarity of the pair (ranking score) |
| OrthologPair.Coverage | `double` | shared-k-mer fraction of the shorter sequence |

### 3.3 Preconditions and Validation

Null gene lists throw `ArgumentNullException`. Genes whose `Sequence` is null/empty are skipped. Sequences are upper-cased for k-mer extraction (case-insensitive). Empty genome (no sequenced genes) → no orthologs; genome with < 2 sequenced genes → no paralogs. Sequences shorter than the k-mer length (5) contribute no k-mers and never qualify.

## 4. Algorithm

### 4.1 High-Level Steps

1. Drop genes without a sequence.
2. For each gene, compute its best qualifying hit in the opposite set (orthologs) or in the rest of the same set (paralogs).
3. Keep a pair only when the best-hit relation is reciprocal.
4. For paralogs, report each unordered pair once.

### 4.2 Decision Rules, Scoring, Reference Tables, or Data Structures

- Similarity score `sim` = Jaccard of 5-mer sets (alignment-free, cf. Mash [6]).
- Coverage = shared 5-mers / 5-mers of the shorter sequence; gate ≥ 0.5 [3].
- Best-hit tie-break: higher score, then higher coverage, then smaller ordinal gene id — guarantees a unique, deterministic best hit [3].

### 4.3 Complexity

| Operation | Time | Space | Notes |
|-----------|------|-------|-------|
| FindOrthologs | O(n·m·L) | O((n+m)·L) | n,m = gene counts; L = sequence length (k-mer build + intersect) |
| FindParalogs | O(n²·L) | O(n·L) | all within-genome pairs |

## 5. Implementation Notes

### 5.1 Location and Entry Points

**Implementation location:** [ComparativeGenomics.cs](../../../src/Seqeron/Algorithms/Seqeron.Genomics.Analysis/ComparativeGenomics.cs)

- `ComparativeGenomics.FindOrthologs(genome1Genes, genome2Genes, minIdentity, minCoverage)`: RBH ortholog pairs.
- `ComparativeGenomics.FindParalogs(genes, minIdentity, minCoverage)`: within-genome mutual-best-hit paralog pairs.
- `ComparativeGenomics.FindBestHit(...)` (private): deterministic best-qualifying-hit selection.

### 5.2 Current Behavior

`FindOrthologs` was corrected from a prior one-directional best-hit implementation (which violated INV-01) to the reciprocal criterion. `FindParalogs` is new. Best hits are ranked by an alignment-free 5-mer Jaccard similarity because this entry point is alignment-free (bit-score ranking is `FindOrthologsByAlignment`, §5.5); the reciprocity, coverage gate, and thresholds follow the cited sources.

### 5.3 Conformance to Theory / Spec

**Implemented (verbatim from the cited theory/spec):**

- Reciprocal best-hit ortholog criterion [3]; symmetrical best hits [2].
- Within-genome mutual-best-hit (in-paralog) detection [1][4].
- ≥ 50% coverage qualification gate [3].
- Deterministic best-hit selection with tie-break [3].

**Simplified (k-mer methods only):** 5-mer Jaccard instead of a bit score; `AlignmentLength` is the shorter sequence length.
`FindParalogs` reports only each gene's closest mutual relative and cannot separate in- from out-paralogs.

**Not implemented:**

- Multi-genome ortholog groups (COG, OrthoMCL, MultiParanoid) [2][5].
- InParanoid's optional bootstrap confidence of seed orthologs (off by default in InParanoid 4.1; uses the external
  `seqstat.jar`). **Blocked:** the published description does not define the resampling. Remm et al. 2001 [4] say that the
  columns of the alignments A1B1 and A1B2 are sampled with replacement, "considering an insertion as a single unit", and
  that the value is the fraction of samples that support B1 over B2 (B2 = first alternative ortholog not clustered in the
  group; repeated as B1: A1 against A2). They do not say whether the two alignments are resampled jointly (by the column of
  the shared sequence) or independently, how an equal score counts, how a gap unit is scored in a sample, or how many
  samples are drawn. These change the value: see the numbers in [COMPGEN-ORTHO-001-Evidence.md](../../../docs/Evidence/COMPGEN-ORTHO-001-Evidence.md).
- Soft masking of the query (SEG in the word lookup only; `-seg yes -soft_masking true`, legacy `-F "m S"`): recommended
  by Moreno-Hagelsieb & Latimer [3] and used by InParanoid's first pass [4]. The engine has it
  (`BlastProteinSearch.Options.SoftMasking`); the orthology methods do not set it (measured effect in §5.5).

### 5.4 Deviations and Assumptions

| # | Item | Type | Impact | Status | Notes |
|---|------|------|--------|--------|-------|
| 1 | k-mer Jaccard as best-hit score | Assumption | score values are not bit-scores; tie-break decides identical-k-mer cases | accepted | Evidence Assumption 1; order-preserving for test datasets |
| 2 | RBH does not reuse the suffix tree | Deviation | n/a | accepted | best hit is a scoring search (argmax similarity), not exact-match enumeration; the suffix tree fits exact occurrence search, not similarity ranking |

## 6. Edge Cases and Limitations

### 6.1 Edge Cases

| Case | Expected Behavior | Rationale |
|------|-------------------|-----------|
| null gene list | `ArgumentNullException` | contract §3.3 |
| empty genome | no orthologs | a pair needs one gene from each genome |
| single-gene genome | no paralogs | a pair needs two within-genome genes |
| gene without sequence | skipped | similarity undefined |
| one-directional best hit | not returned | RBH requires reciprocity [2][3] |
| sub-threshold pair | excluded | qualification gate [3] |

### 6.2 Limitations

Pairwise only (two genomes). The k-mer methods are a heuristic proxy for similarity and never qualify sequences shorter than 5 nt. The alignment methods take amino-acid sequences (translate CDS first). Their default search is word-seeded like `blastp`, so it can miss pairs an exhaustive search finds (`ProteinSearchAlgorithm.Exhaustive`, cost O(n·m·L²)).

### 5.5 Alignment-based methods (added 2026-12-23)

**Search** (`SearchProteinHits`, `ProteinSearchAlgorithm`; BLOSUM62, gap 11 + k, `-comp_based_stats m` = 0..3, default 2):

| Algorithm | Subjects examined | Alignment | HSPs per pair | blastp analogue |
|-----------|-------------------|-----------|---------------|-----------------|
| `BlastpSmithWaterman` (default) | word-seeded search `BlastProteinSearch` (two-hit, gapped X-drop) | Smith-Waterman | all significant non-overlapping ones when seeding found several, else one | `-use_sw_tback` |
| `Blastp` | the same | X-drop traceback | every HSP | `blastp` |
| `Exhaustive` (explicit) | every pair | Smith-Waterman | all significant non-overlapping ones | full search |

`BlastpSmithWaterman` is the default because [3] recommends soft filtering with a Smith-Waterman final alignment
(`-F "m S" -s T`, i.e. `-seg yes -soft_masking true -use_sw_tback`). Soft masking changes only the seeding (alignments use
the unmasked query) and is not set by these methods, so the query is not filtered (`-seg no`); hard filtering (`-seg yes`
alone) is not used. `-max_target_seqs` is not applied. Smith-Waterman alignment of a pair
(`BlastCompositionRedo.RedoOneMatchSmithWaterman`, a port of `Blast_RedoOneMatchSmithWaterman`, `redo_alignment.c` /
`blast_kappa.c` / `smith_waterman.c` [7]):

1. Plain BLOSUM62 Smith-Waterman (BLAST+ table `sm_blosum62.c`; U scored as C, query O as X). Pairs whose Spouge E-value
   exceeds `maxEValue` (x 5 for m = 2, 3: the preliminary stretch of `blast_parameters.c`) are dropped.
2. m > 0: the whole subject is SEG-filtered (10, 1.8, 2.1) unless nearly identical to the query; the matrix, scaled by 32,
   is rescaled or adjusted to the two compositions (`BlastCompositionAdjustment`, the port already used for tblastn).
3. Smith-Waterman under that matrix; the Karlin-Altschul E-value with effective lengths must be below `maxEValue`; X-drop
   traceback (25 bits, doubled up to twice) from the alignment start. If the traceback stays below the Smith-Waterman
   score, later alignments (earlier ones forbidden, Waterman-Eggert) are computed and the best is kept.
4. Spouge E-value of the fractional score (kept if <= `maxEValue`), bit score of the rounded score (lambda 0.267, K 0.041).

Confirmation against blastp 2.12.0 (2026-12-25): 60 random protein sets (biased composition, low complexity, ambiguity
letters, diverged and truncated copies) and 40 sets of near-identical long proteins, E <= 10, m = 0..3: all 29,568 pairs
blastp reports are found; bit score and E-value agree on all of them for m = 1, 2, 3; alignment extent, length and
identities agree with blastp's best HSP (or one of its equally scoring HSPs) except in 2 pairs of m = 0, where the score is
equal and the equally scoring alignment reported differs. The search also reports pairs blastp's seeding misses (with
`-word_size 2 -threshold 1 -window_size 0` blastp finds nearly all of them; that run also showed one m = 2, 3 pair whose
score differs from ours, because other preliminary HSPs changed blastp's SEG decision).

**RBH** (`FindOrthologsByAlignment`): best hit = highest bit score, then lowest E-value (then ordinal id); E ≤ 1e-6; the
aligned span covers ≥ 50 % of at least one of the two proteins [3].

**InParanoid search** [4]: InParanoid 4.1 `do_blast_2pass` (default, `InParanoidOptions.TwoPassBlast`): pass 1 `-C3 -F"m S"`
selects, per query, the sequences with at least 40 bits; pass 2 `-C0 -FF` searches those and gives scores and lengths. Off:
`do_blast_1pass` (BLASTP default `-C2`). As in the script: database size 5,000,000 (`-z`), every subject kept (`-v`, `-b`), and
`blast_parser.pl` adds up the HSPs of a pair that overlap by at most 5 % of the shorter segment and keep the same order on
both sequences (`CombineHighScoringPairs`: bit score summed, cut at 40, printed with one decimal; match span = first to last
HSP; match length = sum). The search is `Blastp` by default (`InParanoidOptions.SearchAlgorithm`). Differences from
InParanoid's own run: `BlastProteinSearch` follows BLAST+, not legacy `blastall`, and pass 1 is not soft-masked.
`FindInParanoidGroupsFromHits` combines HSP-level hits that carry `QueryStart` / `SubjectStart` the same way.

**Comparison with blastp 2.12.0** (`tools/review/oracles/B18/protein_search_oracle.py`, 8 random proteome pairs of about
150 proteins with paralogs, shared domains, long insertions and low complexity; not InParanoid's program):

| Ours vs blastp | pairs (E <= 10) missed / extra | HSPs equal (score, extent, identities) | RBH pairs blastp / found / extra |
|----------------|-------------------------------|----------------------------------------|----------------------------------|
| `Blastp` vs `blastp` | 0 / 0 | 5950 of 5950 | 446 / 446 / 0 |
| `BlastpSmithWaterman` vs `-use_sw_tback` | 0 / 0 | 6455 of 6455 | 440 / 440 / 0 |
| `Exhaustive` vs `-use_sw_tback` | 0 / 2800 | 6455 of 6455 | 440 / 440 / 1 |
| `BlastpSmithWaterman` vs `-seg yes -soft_masking true -use_sw_tback` | 0 / 526 | 5888 of 5888 | 438 / 438 / 2 |

Since the two blastp ports were merged into one engine (B09 WP-M1) its preliminary stage drops what that of BLAST+ drops
(for example a pair with E = 2e-7 that BLAST+ reports at `-evalue 10` but not at `-evalue 1e-6`). InParanoid groups built from `blastp`
hits (the two passes above, soft-masked first pass, combined by an independent transcription of the parser rule) and by
`FindInParanoidGroups`: 442 and 447 groups, 442 with the same members, 441 with the same score and confidences.

**InParanoid clustering** (rules and defaults of InParanoid 4.1): hits need ≥ 40 bits, match span ≥ 50 % and aligned segments
≥ 25 % of both sequences; A→B and B→A scores are averaged (a missing direction counts as 40); seed orthologs are mutual best
hits; an in-paralog x of seed a satisfies score(a,x) ≥ best inter-species score of both a and x, with confidence
(score(a,x) − S)/(score(a,a) − S) ≥ 0.05 (S = seed pair score); overlapping groups are merged (same seeds, equal scores,
seed with confidence > 0.5 elsewhere), deleted (overlap with a group > 40 bits stronger) or divided; optional outgroup
rejects a pair beaten by > 50 bits.

## 7. Examples and Related Material

### 7.1 Worked Example

**API usage example:**

```csharp
var g1 = new[] { new ComparativeGenomics.Gene("a1", "G1", 0, 14, '+', "ACGTACGTACGTAC") };
var g2 = new[] { new ComparativeGenomics.Gene("b1", "G2", 0, 14, '+', "ACGTACGTACGTAC") };
var orthologs = ComparativeGenomics.FindOrthologs(g1, g2).ToList();
// orthologs => one pair a1 <-> b1 (mutual best hits, Jaccard 1.0)
```

### 7.3 Related Tests, Evidence, or Documents

- Tests: [ComparativeGenomics_FindOrthologs_Tests.cs](../../../tests/Seqeron/Seqeron.Genomics.Tests/Unit/Analysis/ComparativeGenomics_FindOrthologs_Tests.cs) — covers INV-01..INV-05
- Evidence: [COMPGEN-ORTHO-001-Evidence.md](../../../docs/Evidence/COMPGEN-ORTHO-001-Evidence.md)
- Related algorithms: [Synteny_Block_Detection](../Comparative_Genomics/Synteny_Block_Detection.md)

## 8. References

1. Fitch WM. 1970. Distinguishing homologous from analogous proteins. *Systematic Zoology* 19(2):99–113. https://pmc.ncbi.nlm.nih.gov/articles/PMC3178060/
2. Tatusov RL, Koonin EV, Lipman DJ. 1997. A genomic perspective on protein families. *Science* 278(5338):631–637. https://doi.org/10.1126/science.278.5338.631
3. Moreno-Hagelsieb G, Latimer K. 2008. Choosing BLAST options for better detection of orthologs as reciprocal best hits. *Bioinformatics* 24(3):319–324. https://doi.org/10.1093/bioinformatics/btm585
4. Remm M, Storm CEV, Sonnhammer ELL. 2001. Automatic clustering of orthologs and in-paralogs from pairwise species comparisons. *J. Mol. Biol.* 314(5):1041–1052. https://doi.org/10.1006/jmbi.2000.5197
5. Li L, Stoeckert CJ, Roos DS. 2003. OrthoMCL: identification of ortholog groups for eukaryotic genomes. *Genome Res.* 13(9):2178–2189. https://doi.org/10.1101/gr.1224503
6. Ondov BD, et al. 2016. Mash: fast genome and metagenome distance estimation using MinHash. *Genome Biol.* 17:132. https://doi.org/10.1186/s13059-016-0997-x
7. NCBI C++ Toolkit, `algo/blast/core` and `composition_adjustment`: https://github.com/ncbi/ncbi-cxx-toolkit-public (accessed 2026-12-25).
