# seqeron-comparative-genomics — tool map (all 10)

Server: **analysis**. One backing class: `ComparativeGenomics.*`.
This skill is **not** in `domain-map.json`, so it has **no** generated `_generated/tools.md` —
**this curated map is the index.** Verify schemas in `docs/mcp/tools/analysis/<tool>.md`.

> Coordinates & units: gene `start`/`end` are **0-based**; ANI and identities are **fractions in
> [0, 1]** (not percent); dot-plot points are `{x=offset in seq1, y=occurrence offset in seq2}`.
> A `Gene` is `{ id, genomeId, start, end, strand, sequence? }` — `sequence` is **required** for
> ortholog/RBH tools. Always confirm exact I/O in the tool doc.

## Genome identity

| Tool | Method ID | Purpose | Doc |
|---|---|---|---|
| `calculate_ani` | `ComparativeGenomics.CalculateANI` | ANIb (Goris 2007): genome-1 cut into `fragmentSize`-nt fragments, each searched in genome 2 (BLASTN-style, both strands, E ≤ 1e-15); a match counts if identity over the fragment > `minFragmentIdentity` **and** ≥70% of the fragment aligns. Mean BLAST identity of qualifying matches → fraction; ~0.95 = species boundary; **0** if empty / nothing qualifies. | `calculate_ani.md` |

## Orthology

| Tool | Method ID | Purpose | Doc |
|---|---|---|---|
| `find_orthologs` | `ComparativeGenomics.FindOrthologs` | **Reciprocal** best-hit ortholog pairs by **5-mer Jaccard** similarity of gene sequences (`method` selects alignment ranking), kept above `minIdentity` (0.3) & `minCoverage` (0.5). → `{gene1Id,gene2Id,identity,coverage,alignmentLength}`. | `find_orthologs.md` |
| `find_reciprocal_best_hits` | `ComparativeGenomics.FindReciprocalBestHits` | **RBH** — stricter: a pair is kept only if each gene is the other's best hit above `minIdentity` (0.3). `method: "protein_alignment"` = bit-score RBH of Moreno-Hagelsieb & Latimer on proteins; `"nucleotide_alignment"` = the same rules on BLASTN alignments of nucleotide genes. | `find_reciprocal_best_hits.md` |
| `find_paralogs` | `ComparativeGenomics.FindParalogs` | Mutual best 5-mer hits inside one genome. | `find_paralogs.md` |
| `search_homology_hits` | `ComparativeGenomics.SearchProteinHits` / `SearchNucleotideHits` | All BLASTP-like / BLASTN-like hits of genes against genes. | `search_homology_hits.md` |
| `find_inparanoid_groups` | `ComparativeGenomics.FindInParanoidGroups` | InParanoid ortholog groups with in-paralogs (built-in search or precomputed hits). | `find_inparanoid_groups.md` |

## Synteny & rearrangements (gene-order level)

| Tool | Method ID | Purpose | Doc |
|---|---|---|---|
| `find_syntenic_blocks` | `ComparativeGenomics.FindSyntenicBlocks` | Collinear runs of orthologous genes from an **ortholog map** (`g1 id → g2 id`): adjacent (within `maxGap`=5) consistently ordered anchors chained; block needs ≥ `minBlockSize` (3). → `{genome1Id,start1,end1,genome2Id,start2,end2,isInverted,geneCount,identity}`. **Owns**: gene-order level. (Chromosome-scale `find_synteny_blocks`/`ChromosomeAnalyzer.FindSyntenyBlocks` → bio-chromosome.) | `find_syntenic_blocks.md` |
| `detect_rearrangements` | `ComparativeGenomics.DetectRearrangements` | Breakpoints of the **signed gene-order permutation** (Bafna & Pevzner 1998) via `orthologMap`; every non-identity adjacency is one event, classified **Inversion** (sign flip) or **Transposition** (orientation-preserving discontinuity); multichromosomal/circular genomes also **Translocation**, **Fusion** (two chromosome ends joined) and **Fission** (chromosome cut in two); returns the Tannier distance n − a − e/2. `includeUnsharedGenes` appends **Deletion** / **Insertion** runs of genes without an ortholog (`FindUnsharedGeneSegments`). **Owns**: gene-order level. (Chromosome-scale `detect_rearrangements`/`ChromosomeAnalyzer.DetectRearrangements`, which also calls del/dup/transloc from synteny blocks → bio-chromosome.) | `detect_rearrangements.md` |
| `dcj_distance` | `ComparativeGenomics.CalculateDcjDistance` / `SortByDcj` | Double-cut-and-join distance `N − (C + I/2)` (Yancopoulos 2005; Bergeron et al. 2006), signed genomes with linear and circular chromosomes, optional optimal scenario; genes without an ortholog removed (default) or, with `countIndels`, the DCJ-indel distance (Braga, Willing & Stoye 2011). |
| `reversal_distance` | `ComparativeGenomics.CalculateReversalDistance` | **Exact** reversal (inversion) distance of two gene orders: unsigned (branch and bound) or, with `signed`, Hannenhalli–Pevzner. One linear or `circular` chromosome per genome; `includeScenario` gives an optimal sorting scenario (`SortByReversals` / `SortBySignedReversals`). | `reversal_distance.md` |

## Clusters, dot-plot, pipeline

| Tool | Method ID | Purpose | Doc |
|---|---|---|---|
| `find_conserved_clusters` | `ComparativeGenomics.FindConservedClusters` | Conserved gene clusters as **common intervals** of ortholog-group permutations (Uno & Yagiura 2000; Heber & Stoye 2001). Genes → groups via `orthologGroups`; ungrouped genes are non-members. `maxGap`=0 (default) all common intervals, >0 gene teams (He & Goldwasser 2005). `circularChromosomes`: circular `genomeId`s (default none). Needs ≥2 genomes (else empty); `minClusterSize` ≥ 2 (default 3). → `clusters` (sorted group-id lists). | `find_conserved_clusters.md` |
| `generate_dot_plot` | `ComparativeGenomics.GenerateDotPlot` | For every shared `wordSize`-mer (default 10, slid by `stepSize` 1 along seq1, located in seq2 via suffix tree) emit `{x,y}`; words with N (nucleotide) / X (protein) are skipped. With `windowSize` (+ `threshold` 23): dotmatcher-style `segments` under EDNAFULL / EBLOSUM62, `points` empty. Diagonal runs reveal collinear similarity. | `generate_dot_plot.md` |
| `compare_genomes` | `ComparativeGenomics.CompareGenomes` | Full **two-genome** pipeline: RBH orthologs + syntenic blocks + rearrangements + summary → `syntenicBlocks`, `orthologs`, `rearrangements`, `overallSynteny`, `conservedGenes`, `genomeSpecificGenes1/2` (core/dispensable, Tettelin 2005). For >2 genomes / Heaps' law → bio-metagenomics `PanGenomeAnalyzer.*`. | `compare_genomes.md` |
| `find_conserved_genes` | `ComparativeGenomics.FindConservedGenesFromAlignments` | Tettelin et al. (2005) conservation of strain A genes in strain B from the `ssearch36`, `fasta36`, `tfasty36` searches, run by the caller (`-m 8`) or natively (`otherProteins`, `otherGenome`) → per gene `conserved`, `searches`; finds genes present in the genome DNA but not annotated. | `find_conserved_genes.md` |

## Shared tool names — who owns what

| Name | This skill (Analysis) | bio-chromosome (Chromosome) |
|---|---|---|
| synteny | `find_syntenic_blocks` / `ComparativeGenomics.FindSyntenicBlocks` (ortholog map over Gene records) | `find_synteny_blocks` / `ChromosomeAnalyzer.FindSyntenyBlocks` (ortholog pairs by chromosome, gaps in Mb); `find_syntenic_blocks_assemblies` / `GenomeAssemblyAnalyzer.FindSyntenicBlocks` (k-mer, assemblies) |
| rearrangements | `detect_rearrangements` / `ComparativeGenomics.DetectRearrangements` (gene-order breakpoints: Inversion/Transposition/Translocation/Fusion/Fission) | `detect_rearrangements` / `ChromosomeAnalyzer.DetectRearrangements` (inv/transloc/del/dup from synteny blocks) |

## Envelope

- No comparative-genomics unit is **guarded** in [`docs/Validation/LIMITATIONS.md`](../../../../docs/Validation/LIMITATIONS.md)
  (nothing throws below a `MinimumMode`) — no per-call STOP rule. Standard `bio-rigor` envelope
  applies. Report the model floors (ANIb; 5-mer-Jaccard orthology; reversal distance takes one chromosome per genome, and
  sorting scenarios are for signed genomes only; rearrangement labels are per breakpoint; no duplication calls here).

## Not a tool here (route elsewhere)

- **Chromosome / assembly-scale synteny + del/dup/translocation SV** → [`bio-chromosome`](../../bio-chromosome/SKILL.md).
- **Multi-genome pan-genome, core/accessory, Heaps' law** → [`bio-metagenomics`](../../bio-metagenomics/SKILL.md) (`PanGenomeAnalyzer.*`).
- **Gene calling / ORF prediction (to produce the `Gene` inputs)** → [`bio-annotation`](../../bio-annotation/SKILL.md).
- **Pairwise/MSA alignment identity between two sequences** → [`bio-alignment`](../../bio-alignment/SKILL.md) (ANI here is fragment-based, not a global alignment).
