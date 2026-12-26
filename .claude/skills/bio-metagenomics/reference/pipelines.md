# bio-metagenomics — fuller recipes & parameter guidance

Progressive-disclosure detail for `SKILL.md`. Rigor rules (parse-with-a-tool, envelope, provenance,
cross-check, units, alpha caveat) come from **`bio-rigor`** — not repeated here.

## The classification chain (database → classify → profile)

Three tools compose into a metagenome workflow; **k must be identical across the chain** (default 31):

1. **`build_kmer_database`**(referenceGenomes=`[{taxonId,sequence}]`, taxonomy=`[{id,name,rank,parentId}]`, k)
   → `entries[{kmer,taxonId}]`, `count`. Each length-`k` window is **canonicalised** (lexicographic
   min of the window and its reverse complement). A canonical k-mer contributed by several taxa is
   collapsed to the **LCA** of those taxa. Non-ACGT windows are skipped; input is upper-cased. A
   reference whose `taxonId` is absent from the taxonomy tree raises error 4001 (`KeyNotFoundException`).
2. **`classify_reads`**(reads=`[{id,sequence}]`, kmerDatabase=entries, taxonomy, k)
   → `items[]` with `taxonId`, `taxonName`, `rank`, `rtlScore`, `confidence`, `matchedKmers` (C),
   `totalKmers` (Q), and a `kingdom…species` lineage. Per read: collect canonical k-mer hits, build
   the Kraken classification tree weighted by k-mer count, score every root-to-leaf path, assign the
   leaf of the max-scoring path; ties → LCA of the tied leaves; no hits → root (unclassified).
   **Confidence** is Kraken 2's C/Q = clade k-mers / non-ambiguous k-mers queried. `k` must be
   positive (error 1002); null args → 1003.
3. **`taxonomic_profile`**(classifications=items) → `kingdom/phylum/genus/speciesAbundance` (`{name,fraction}`),
   `shannonDiversity`, `simpsonDiversity`, `totalReads`, `classifiedReads`. Reads with empty or
   `"Unclassified"` kingdom are **excluded from the abundance denominator and from `classifiedReads`**,
   but `totalReads` counts every input read. Empty input → empty profile (no error).

**Gotchas:**
- A `classify_reads`→`taxonomic_profile` species `name` is the species epithet as stored in taxonomy;
  match names consistently when you later feed abundances into diversity tools.
- Because unclassified reads are dropped from the profile denominator, `Σ fraction = 1` over
  *classified* reads only — state `classifiedReads/totalReads` in provenance.

## Alpha diversity (`alpha_diversity`)

Input `abundances=[{name,fraction}]`; **raw counts or fractions both accepted** (normalised
internally); zero-abundance entries dropped. Outputs:

| Field | Formula | Note |
|---|---|---|
| `shannonIndex` | `H = -Σ pᵢ ln pᵢ` | natural log (nats) |
| `simpsonIndex` | `λ = Σ pᵢ²` | concentration (higher = less diverse) |
| `inverseSimpson` | `1/λ` | Hill number of order 2 |
| `chao1Estimate` | Chao1 richness | **needs integer counts**; with fractions falls back to observed species |
| `observedSpecies` | count of `pᵢ>0` | richness |
| `pielouEvenness` | `J = H / ln(S)` | 0 when `S ≤ 1` |

**Cross-check:** for a profile from the classification chain, `alpha_diversity(speciesAbundance)`'s
`shannonIndex`/`simpsonIndex` must equal `taxonomic_profile`'s `shannonDiversity`/`simpsonDiversity`
(different code paths, same species vector) — a mismatch flags a name/normalisation bug.

## Beta diversity (`beta_diversity`) & differential abundance

`beta_diversity`(sample1Name, sample1, sample2Name, sample2) with two `[{name,fraction}]` vectors:
- **Bray-Curtis** `1 − 2·Σ min(aᵢ,bᵢ) / Σ(aᵢ+bᵢ)` — uses abundances.
- **Jaccard distance** `1 − |shared|/|union|` — presence/absence, "present" = abundance `>0`.
- `sharedSpecies`, `uniqueToSample1`, `uniqueToSample2`.
- **UniFrac** (unweighted, weighted, normalized weighted; scikit-bio definitions) only with `treeNewick`
  (rooted, tips include every species); without a tree the three fields are `null`.
- Two empty vectors → `brayCurtis` null, `jaccardDistance` 0 (no error).

For a **per-taxon test across two condition groups** (not a single pairwise distance), use
`differential_abundance` instead of `beta_diversity`: Welch t-test per taxon, `foldChange` = log2 fold change
(`"Infinity"`/`"-Infinity"` for a taxon absent from one condition), `pValue` and Benjamini-Hochberg
`adjustedPValue`; `useAdjustedPValue=true` judges significance on the adjusted value.

## Binning (`bin_contigs`)

`algorithm` selects `metabat2` (default), `concoct` or `maxbin2`; options of one binner are rejected with another.

**`metabat2`** — MetaBAT 2 (port of 2.15, Kang 2019); the number of bins comes from the data. Input
`contigs=[{contigId,sequence,coverage?,depths?,depthVariances?}]` or a `depthFile`
(`jgi_summarize_bam_contig_depths`); `minContig` (default 2500), `minBinSize` (default 200000), `seed` (default 1).
Output: bins (`contigIds`, `totalLength`, `gcContent`, `coverage`) and the `unbinned` / `tooShort` / `lowDepth`
contigs. `completeness`/`contamination` are null: estimate them from marker genes. `predictedTaxonomy` is empty
unless `kmerDatabase` + `taxonomy` are passed (BAT vote over the contigs' Kraken classifications; C#:
`AssignBinTaxonomy`; a minimizer database also needs its `k`, `minimizerLength` and seed).

**`concoct`** — CONCOCT 1.1.0: canonical k-mer composition + log coverage, PCA, variational Gaussian mixture. Coverage from
`coverage` / `depths` or `depthFile` (means). Options `concoct` = `{clusters=400, kmerLength=4, lengthThreshold=1000,
readLength=100, totalPercentagePca=90, iterations=500, noCoverageNormalization, noTotalCoverage}`; `seed` applies,
`minContig` / `minBinSize` do not. Short contigs are `tooShort`, long contigs without coverage `unbinned`; `binId` is
`bin.<cluster id>`. CONCOCT's scripts around it are separate tools: `cut_up_contigs` (then compute coverage for the parts,
bin them) and `merge_cutup_clustering` (the parts' `{contigId, clusterId}` back to contigs).

**`maxbin2`** — MaxBin 2.2.7: marker-gene seeded EM with recursion. Needs `markerDomtblout` (`hmmsearch --domtblout
--cut_tc` of MaxBin's `marker.hmm` against proteins named `<contig>_<start>_<end>_<+|->`). Options `maxbin` =
`{minContigLength=1000, maxIterations=50, probabilityThreshold=0.5, minBinSize=100000, markerCount=107}`. It fails
when the hits give fewer than two seed contigs. Instead of the table, `markerHmm` + `markerProteins` run the search here. FragGeneScan (GPL) and `marker.hmm` are not shipped. Also returns
`maxBinBins` (abundance, marker completeness, genome size, GC).

**Marker-gene quality (`estimate_bin_quality` or C#) — ⚠ META-BIN-001, min mode `Moderate`.**
`EstimateBinQualityFromMarkerCounts` / `…FromMarkers` / `AssessBinFromGenes` apply CheckM's formulas and hit rules to the
bundled **domain-level** marker sets (or caller-supplied lineage sets) and **throw
`SeqeronLimitationException` under `Strict`**: stop and report the limitation. `bin_contigs` itself is not guarded.
Source of truth: [`docs/Validation/LIMITATIONS.md`](../../../../docs/Validation/LIMITATIONS.md);
algorithm: [`docs/algorithms/Metagenomics/Genome_Binning.md`](../../../../docs/algorithms/Metagenomics/Genome_Binning.md).

## Function, resistance, functional diversity

- **`predict_functions`** — supply exactly one of `functionDatabase` (exact motif containment, ungapped
  BLOSUM62 statistics) or `referenceProteins` (`blastp` search with BLAST+ default
  settings, composition-based statistics 2, `maxEValue` default 10); best hit per protein. No databases are bundled.
  Feed the output to `functional_diversity`.
- **`functional_diversity`** — functional richness + Shannon over functions (an alpha-style index in
  function space rather than taxon space).
- **`find_resistance_genes`** — supply exactly one of `resistanceDatabase` (exact marker motifs, either
  strand), `referenceGenes` (ResFinder acquired-gene search of nucleotide contigs: identity 0.90 / coverage
  0.60 defaults, genes shorter than `wordSize` 28 cannot be hit) or `proteinModels` (CARD RGI protein homolog
  model: Perfect / Strict / Loose) or `rgiModels` (also protein variant, overexpression and rRNA gene variant models).
  Point mutations: `find_point_mutations`, `find_amr_elements` with `organism`. Databases are caller-supplied
  ([`Antibiotic_Resistance_Detection.md`](../../../../docs/algorithms/Metagenomics/Antibiotic_Resistance_Detection.md)).

## Pan-genome (PanGenomeAnalyzer) — comparative multi-genome

Typical order: `construct_pangenome` → then any of `cluster_genes`, `core_gene_clusters`,
`accessory_genes`, `gene_presence_absence_matrix`, `find_genome_specific_genes`,
`core_genome_alignment`, `select_phylogenetic_markers`, `fit_heaps_law`. Use
`select_phylogenetic_markers` (single-copy core) as input to a downstream tree — hand markers to
**`bio-alignment`** (MSA) then **`bio-phylo-popgen`** (tree). `fit_heaps_law` classifies the
pan-genome as **open** (new genes keep appearing) or **closed**. Background:
[`PanGenome_Core_Accessory.md`](../../../../docs/algorithms/Metagenomics/PanGenome_Core_Accessory.md).

## Cross-checking playbook (satisfy `bio-rigor` rule 4)

| Result | Independent corroboration |
|---|---|
| profile Shannon/Simpson | `alpha_diversity(speciesAbundance)` must reproduce them |
| classification confidence | recompute C/Q = `matchedKmers`/`totalKmers` from the same item |
| beta Jaccard | equals `1 − sharedSpecies/(sharedSpecies+uniqueToSample1+uniqueToSample2)` |
| bin membership | contigs in bins + unbinned + tooShort + lowDepth = input contigs |
| core vs accessory | core ∪ accessory clusters ≈ full pan-genome cluster set |

## Units & conventions (report explicitly)

- Abundances are **fractions in [0,1]** (or raw counts, normalised internally). Diversity indices are
  unitless; Shannon is in **nats** (natural log). Simpson higher = less diverse; inverse Simpson higher
  = more diverse.
- Lengths (`totalLength`, `minBinSize`) are in **bp**; `completeness`/
  `contamination` are **percentages** (0–100).
- `k` (k-mer length) must be **identical** for `build_kmer_database` and `classify_reads`.
- State `classifiedReads/totalReads` whenever you report a profile — the abundance denominator excludes
  unclassified reads.
