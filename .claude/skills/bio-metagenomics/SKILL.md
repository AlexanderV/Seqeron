---
name: bio-metagenomics
description: >-
  Profile and compare microbial communities with Seqeron (MCP tools OR the C#
  API). Use for taxonomic classification of reads/contigs (Kraken k-mer/LCA),
  community/abundance profiling, alpha diversity (Shannon, Simpson, inverse
  Simpson, Chao1, Pielou evenness), beta diversity between samples (Bray-Curtis,
  Jaccard), differential abundance, metagenomic binning into MAGs + completeness/
  contamination (MetaBAT 2, CONCOCT, MaxBin 2), functional prediction, antibiotic-resistance gene detection, and
  pan-genome analysis (core/accessory, Heaps' law, phylogenetic markers). Triggers:
  "classify these reads", "what's the community composition", "profile this
  metagenome", "compute Shannon/Simpson diversity", "compare these two samples",
  "bin these contigs", "build a pan-genome". Server: metagenomics.
allowed-tools: Read, Bash, Grep, Glob
---

# bio-metagenomics — taxonomic classification, community profiling, diversity, binning

Routing + orchestration skill for the **Metagenomics** server (43 tools). It picks the right tool
for a community-ecology / metagenome question and gives a **dual-mode** recipe (MCP tool calls
**and** the equivalent `Seqeron.Genomics` C# `Method ID`s). Two method families back the server:
`MetagenomicsAnalyzer` (classification, profiling, diversity, binning, function) and
`PanGenomeAnalyzer` (multi-genome pan-genome analysis).

- **Rigor is delegated.** Parse-with-a-tool, envelope, provenance, cross-check, units, and the
  alpha / not-for-clinical-use caveat are owned by **`bio-rigor`** — it applies here by default; do
  not restate its rules.
- **Don't know the tool name?** Use **`seqeron-discovery`**
  (`python3 scripts/skills/find-tool.py <kw> --server metagenomics`) — never guess.
- **Point, don't duplicate.** Full I/O schemas live in `docs/mcp/tools/metagenomics/*.md`; algorithm
  invariants in `docs/algorithms/Metagenomics/*.md`. This skill links, it does not copy.

## ⚠ Envelope — one guarded unit, on the marker-QC path only

**`bin_contigs` is not guarded** (it never throws under `Strict`); its `completeness`/`contamination`
are **null** (they need marker genes). The guard **`META-BIN-001`** (minimum access mode **`Moderate`**, the
default) is on the marker-gene completeness/contamination path (`estimate_bin_quality` and the C# API):
`MetagenomicsAnalyzer.EstimateBinQualityFromMarkerCounts` / `…FromMarkers` / `…FromGenes` (bundled
**domain-level** marker sets). Under **`Strict`** these throw `SeqeronLimitationException`. **STOP rule:**
report the limitation and do not force output; bootstrap `Moderate`/`Permissive` only when the caller accepts
the domain-level estimate.

## Decision guide — which tool for which question

| Question | Tool ([MCP] / `Method ID`) |
|---|---|
| Build a Kraken k-mer→taxon **database** from references | `build_kmer_database` / `MetagenomicsAnalyzer.BuildKmerDatabase` |
| **Classify reads** to taxa (Kraken k-mer / LCA) | `classify_reads` / `MetagenomicsAnalyzer.ClassifyReads` |
| Aggregate classifications → **abundance profile** (+ Shannon/Simpson) | `taxonomic_profile` / `MetagenomicsAnalyzer.GenerateTaxonomicProfile` |
| **Bracken** re-estimation of species abundances | `build_bracken_distribution` → `estimate_bracken_abundance` |
| **Alpha diversity** of one sample (Shannon, Simpson, Chao1, evenness) | `alpha_diversity` / `MetagenomicsAnalyzer.CalculateAlphaDiversity` |
| **Beta diversity** between two samples (Bray-Curtis, Jaccard; UniFrac with `treeNewick`) | `beta_diversity` / `MetagenomicsAnalyzer.CalculateBetaDiversity` |
| Per-taxon **differential abundance** between two condition groups | `differential_abundance` / `MetagenomicsAnalyzer.DifferentialAbundance` |
| Compositional differential abundance (ALDEx2) / rank test between groups | `differential_abundance_aldex2` / `find_significant_taxa`, `mann_whitney_u` |
| **Bin contigs** into MAGs (MetaBAT 2 default; `algorithm=concoct` / `maxbin2`) | `bin_contigs` / `MetagenomicsAnalyzer.BinContigs`, `.BinContigsConcoct`, `.BinContigsMaxBin` |
| **Cut up contigs** before CONCOCT and **merge** the part clustering back | `cut_up_contigs`, `merge_cutup_clustering` |
| **Completeness / contamination** of a bin from marker genes (⚠ META-BIN-001) | `estimate_bin_quality` / `MetagenomicsAnalyzer.AssessBinFromGenes` |
| TETRA signature / genome relatedness | `tetranucleotide_zscores`, `tetranucleotide_correlation` |
| **Pathway** over-representation (optionally length-bias corrected) | `find_pathway_enrichment`, `find_length_biased_pathway_enrichment` |
| Predict **functions** for proteins (motifs, or `referenceProteins` alignment search) | `predict_functions` / `MetagenomicsAnalyzer.PredictFunctions` |
| **Functional diversity** (richness + Shannon over functions) | `functional_diversity` / `MetagenomicsAnalyzer.CalculateFunctionalDiversity` |
| Detect **antibiotic-resistance** genes (motifs, ResFinder `referenceGenes`, RGI `proteinModels`) | `find_resistance_genes` / `MetagenomicsAnalyzer.FindResistanceGenes` |
| Resistance genes in **contigs** (RGI 6.0.8) / in **reads** (ResFinder + KMA) | `find_resistance_genes_in_contigs`, `find_resistance_genes_in_reads` |
| Predicted **resistance phenotype** (whole ResFinder run, result files) from contigs / reads | `run_resfinder`, `run_resfinder_on_reads` |
| Chromosomal **point mutations** (PointFinder) in sequences / reads | `find_point_mutations`, `find_point_mutations_in_reads` |
| CARD **alleles / genes in reads** (`rgi bwt`) | `find_resistance_alleles_in_reads` |
| **AMRFinderPlus** (proteins / contigs, optional `organism` for point mutations, StxTyper) | `find_amr_elements` / `MetagenomicsAnalyzer.FindAmrElements` |
| **Pan-genome** from many genomes / core/accessory / markers | `construct_pangenome`, `cluster_genes`, `align_gene_sequences`, … / `PanGenomeAnalyzer.*` |

Rule of thumb: **classification** needs a database first (`build_kmer_database` → `classify_reads`);
**profiling** aggregates those classifications; **alpha** is within-sample, **beta** is between-sample;
**binning** needs assembled contigs with coverage; **pan-genome** tools need per-genome gene sets
(see [`reference/tool-map.md`](reference/tool-map.md) for all 38).

## Canonical dual-mode pipelines

### (a) Reads → taxonomic classification → abundance profile
1. **[MCP]** `build_kmer_database`(referenceGenomes, taxonomy, k?=31) → `entries[]` (canonical k-mer → LCA taxon).
2. **[MCP]** `classify_reads`(reads, kmerDatabase=entries, taxonomy, k?=31) → per-read `taxonId`, `rank`, `confidence`.
3. **[MCP]** `taxonomic_profile`(classifications=items) → `speciesAbundance[]`, `shannonDiversity`, `simpsonDiversity`, `totalReads`, `classifiedReads`.
- **[C# API]** `MetagenomicsAnalyzer.BuildKmerDatabase(refs,taxonomy,k)` → `.ClassifyReads(reads,db,taxonomy,k)` → `.GenerateTaxonomicProfile(classifications)`.
- **k must match** between build and classify (default 31); canonicalisation collapses shared k-mers to the taxonomy LCA.
```
Provenance
1) build_kmer_database(refs,taxonomy,k=31) → entries, count
2) classify_reads(reads,entries,taxonomy,k=31) → items[{taxonId,rank,confidence=C/Q}]
3) taxonomic_profile(items) → speciesAbundance, shannon, simpson, classifiedReads/totalReads
Cross-check: profile's species-level shannon/simpson vs alpha_diversity(speciesAbundance) — must agree.
Envelope: none guarded on this path. Caveat: alpha — validate before decision use.
```

### (b) Profile / abundance vector → alpha diversity (Shannon / Simpson / Chao1 / evenness)
1. **[MCP]** `alpha_diversity`(abundances=`[{name,fraction}]`) → `shannonIndex`, `simpsonIndex`, `inverseSimpson`, `chao1Estimate`, `observedSpecies`, `pielouEvenness`.
- **[C# API]** `MetagenomicsAnalyzer.CalculateAlphaDiversity(abundances)`.
- Accepts raw counts **or** fractions (normalised internally); zero entries dropped. Chao1 needs integer counts, else falls back to observed richness.
- **Cross-check:** feed the `speciesAbundance` from pipeline (a) — its `shannonDiversity`/`simpsonDiversity` must equal `alpha_diversity`'s `shannonIndex`/`simpsonIndex`.

### (c) Two samples → beta diversity (between-sample distance)
1. **[MCP]** `beta_diversity`(sample1Name, sample1=`[{name,fraction}]`, sample2Name, sample2) → `brayCurtis`, `jaccardDistance`, `sharedSpecies`, `uniqueToSample1/2`; with `treeNewick` also `uniFracDistance`, `weightedUniFracDistance`, `normalizedWeightedUniFracDistance` (null without a tree; the tree needs a branch length on every non-root node; `brayCurtis` null when both samples are empty).
- **[C# API]** `MetagenomicsAnalyzer.CalculateBetaDiversity(name1,s1,name2,s2)` (overload with a `PhyloNode tree` for UniFrac).
- Bray-Curtis uses abundances; Jaccard uses presence/absence (`>0`). For a per-taxon test across replicates use `differential_abundance` instead (Welch t-test; `pValue` and Benjamini-Hochberg `adjustedPValue`; `useAdjustedPValue=true` to judge significance on the latter).

### (d) Assembled contigs → binning into MAGs
1. **[MCP]** `bin_contigs`(contigs=`[{contigId,sequence,coverage?,depths?,depthVariances?}]`, minBinSize?=200000, minContig?=2500, seed?=1, depthFile?, depthFileMeanOnly?=false) → `items[]` with `contigIds`, `totalLength`, `gcContent`, `coverage`, `completeness`/`contamination` (null), plus `unbinned`, `tooShort`, `lowDepth`.
- **[C# API]** `MetagenomicsAnalyzer.BinContigs(contigs,options)` or `.BinContigsMetaBat2WithUnbinned(metaBatContigs,options)`; depth file: `.ParseMetaBatDepthTable` + `.ToMetaBatContigs`.
- Default `algorithm=metabat2` (2.15 port): the number of bins comes from the data (tetranucleotide frequencies and per-sample depths). `minBinSize` / `minContig` / `depthFile` options above are MetaBAT 2's.
- `algorithm=concoct` (CONCOCT 1.1.0; options object `concoct`, plus `seed`): composition + coverage Gaussian mixture; contigs not longer than `lengthThreshold` (1000) are `tooShort`. C#: `.BinContigsConcoct`.
- `algorithm=maxbin2` (MaxBin 2.2.7; **requires `markerDomtblout`**, the `hmmsearch --domtblout` table of MaxBin's marker genes against proteins named `<contig>_<start>_<end>_<+|->`; options object `maxbin`): marker-seeded EM; also returns `maxBinBins` (abundance, marker completeness). FragGeneScan (GPL) and `marker.hmm` are not shipped; another gene caller can change the seeds. C#: `.BinContigsMaxBin`.
- Marker-based quality (⚠ META-BIN-001): predicted proteins of the bins → `.AssignBinQuality(bins, genes, markerSets, hmms)` (C#) or `estimate_bin_quality` per bin.

### (e) Multi-genome set → pan-genome (core / accessory / markers)
1. **[MCP]** `construct_pangenome`(genomes) → clusters. 2. `core_gene_clusters` → core set; `accessory_genes` → accessory summary. 3. `select_phylogenetic_markers` → single-copy core markers; `fit_heaps_law` → openness of the pan-genome; `fit_pan_genome_power_law` → size power law κ·N^γ; `genome_fluidity` → fluidity with jackknife variance. Pan-genome tools take `sequenceType` / `compareBothStrands`; the size estimators also accept a `presenceAbsence` matrix.
- **[C# API]** `PanGenomeAnalyzer.ConstructPanGenome` → `.GetCoreGeneClusters` / `.AnalyzeAccessoryGenes` / `.SelectPhylogeneticMarkers` / `.FitHeapsLaw`.
- Full tool list + Method IDs: [`reference/tool-map.md`](reference/tool-map.md).

## End-to-end grounded example (extends the metagenomics tool docs, §7.6)

**Task.** From a tiny reference set and a handful of reads, (1) classify the reads, (2) build a
sample profile, (3) report within-sample diversity, then (4) compare two such samples.

Tool / `Method ID` chain (MCP names; C# path in parentheses):
1. `build_kmer_database`(referenceGenomes=[(100,"AGCTAAAA"),(101,"AGCTCCCC")], taxonomy, k=4)
   → `entries` (shared `AGCT` collapses to genus LCA 20). (`MetagenomicsAnalyzer.BuildKmerDatabase`)
2. `classify_reads`(reads, kmerDatabase=entries, taxonomy, k=4) → per-read `taxonId`+`confidence`
   (unanimous k-mers → species; split k-mers → genus LCA). (`MetagenomicsAnalyzer.ClassifyReads`)
3. `taxonomic_profile`(classifications=items) → `speciesAbundance`, `shannonDiversity`,
   `simpsonDiversity`, `classifiedReads`/`totalReads`. (`MetagenomicsAnalyzer.GenerateTaxonomicProfile`)
4. `alpha_diversity`(abundances=speciesAbundance) → must reproduce step-3 Shannon/Simpson
   (independent code path — cross-check). (`MetagenomicsAnalyzer.CalculateAlphaDiversity`)
5. Second sample the same way → `beta_diversity`(s1,s2) → `brayCurtis`, `jaccardDistance`,
   `sharedSpecies`. (`MetagenomicsAnalyzer.CalculateBetaDiversity`)

Expected-shape output (values illustrative; **compute them with the tools, do not eyeball**):
```
| sample | classified/total | shannon | simpson | observed_species |
|--------|-----------------:|--------:|--------:|-----------------:|
| S1     | 4/5              |   0.693 |    0.50 |                2 |

Provenance
1) build_kmer_database(refs,taxonomy,k=4) → entries
2) classify_reads(reads,entries,taxonomy,k=4) → items[{taxonId,rank,confidence=C/Q}]
3) taxonomic_profile(items) → speciesAbundance, shannon, simpson, classified/total
4) alpha_diversity(speciesAbundance) → shannonIndex, simpsonIndex (== step 3 — cross-check)
5) beta_diversity(S1,S2) → brayCurtis, jaccardDistance, sharedSpecies (uniFrac null, no tree)
Envelope: none guarded on this path (only marker-gene bin QC is META-BIN-001).
Caveat: alpha software; not for clinical use — validate before relying on any call.
```

## Reference

- **Full domain tool index (all 38, generated — do NOT hand-edit):** [`_generated/tools.md`](_generated/tools.md)
  (produced by `scripts/skills/gen-catalog.py`; if absent, run `seqeron-discovery`).
- **Fuller recipes + parameter/gotcha guidance:** [`reference/pipelines.md`](reference/pipelines.md)
- **Tool map (all 38 grouped by sub-task, one-liners + Method ID):** [`reference/tool-map.md`](reference/tool-map.md)
- **Algorithm background (invariants/formulas — link, don't copy):**
  [`docs/algorithms/Metagenomics/Taxonomic_Classification.md`](../../../docs/algorithms/Metagenomics/Taxonomic_Classification.md) ·
  [`Taxonomic_Profile.md`](../../../docs/algorithms/Metagenomics/Taxonomic_Profile.md) ·
  [`Alpha_Diversity.md`](../../../docs/algorithms/Metagenomics/Alpha_Diversity.md) ·
  [`Beta_Diversity.md`](../../../docs/algorithms/Metagenomics/Beta_Diversity.md) ·
  [`Genome_Binning.md`](../../../docs/algorithms/Metagenomics/Genome_Binning.md) (marker QC ⚠ META-BIN-001) ·
  [`Significant_Taxa_Detection.md`](../../../docs/algorithms/Metagenomics/Significant_Taxa_Detection.md) ·
  [`PanGenome_Core_Accessory.md`](../../../docs/algorithms/Metagenomics/PanGenome_Core_Accessory.md)
- **Envelope source of truth:** [`docs/Validation/LIMITATIONS.md`](../../../docs/Validation/LIMITATIONS.md) (META-BIN-001).
- **Cross-cutting:** [`bio-rigor`](../bio-rigor/SKILL.md) (rigor guardrail) · [`seqeron-discovery`](../seqeron-discovery/SKILL.md) (tool lookup).
