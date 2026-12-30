# Seqeron.Mcp.Chromosome

MCP server — **Chromosome-level analysis: karyotype, telomeres, centromere, assembly stats, synteny.**

Exposes **87 tools** — the same validated `Seqeron.Genomics` algorithms as the C# API, callable over
MCP. Every tool carries an explicit JSON input/output schema and a Schema+Binding test, with a
per-tool doc under [`docs/mcp/tools/chromosome/`](../../../../docs/mcp/tools/chromosome). Rollout status:
[`docs/mcp/MCP_STATUS.md`](../../../../docs/mcp/MCP_STATUS.md).

## Run

```bash
dotnet run --project Seqeron.Mcp.Chromosome
```

Register it in any MCP client as a stdio server (`command: dotnet`, `args: ["run","--project","Seqeron.Mcp.Chromosome"]`). New to MCP? The [hub guide](../../../../docs/mcp/README.md) lists all 11 servers and how to wire them up.

## Tools (85)

| Tool | Description |
|------|-------------|
| `analyze_centromere` | Locate the centromere region by alpha-satellite-like repeat content and classify its type per Levan et al. |
| `analyze_karyotype` | Analyze karyotype from chromosome data; |
| `analyze_scaffolds` | Decompose scaffolds into contigs and gaps; |
| `analyze_telomeres` | Analyze 5'/3' telomere repeat tracts on a chromosome sequence; |
| `arm_ratio` | Compute chromosome arm ratio (p/q) from centromere position and total length. |
| `assembly_statistics` | Compute comprehensive assembly statistics: total length, N50/L50/N90/L90, largest/smallest, mean/median, GC, and gap metrics. |
| `assess_completeness` | BUSCO-like completeness from nucleotide marker genes: both-strand seeded local alignment, compleasm classification, BUSCO C:S:D:F:M over n. |
| `au_n` | Compute auN (area under Nx curve) — a length-weighted contiguity metric robust to outliers. |
| `classify_chromosome_by_arm_ratio` | Classify a chromosome (Metacentric/Submetacentric/Acrocentric/Telocentric) from its p/q arm ratio per Levan et al. |
| `compare_assemblies` | Compare two assemblies by shared k-mer content; |
| `detect_aneuploidy` | Detect copy-number states from binned read-depth data; |
| `detect_ploidy` | Detect ploidy level from normalized read depth values; |
| `detect_rearrangements` | Detect chromosomal rearrangements (inversions, translocations, deletions, duplications) from synteny blocks. |
| `estimate_cell_divisions_from_telomere_length` | Estimate the number of cell divisions from current telomere length given birth length and per-division loss rate. |
| `estimate_completeness_from_kmers` | Read k-mer spectrum → Merqury solid threshold, GenomeScope error rate and genome size; with an assembly, Merqury k-mer completeness and QV. |
| `estimate_telomere_length_from_ts_ratio` | Estimate telomere length in bp from a qPCR Telomere/Single-copy gene (T/S) ratio against a reference. |
| `extract_contigs` | Extract contigs from scaffolds (QUAST split_by_ns): cut at N-runs ≥ minGapLength (default 10), keep contigs ≥ minContigLength. |
| `find_gaps` | Find gaps (N-runs) in assembled sequences; |
| `find_reference_alignments` | nucmer alignments of an assembly to a reference in QUAST coordinates (input of `analyze_reference_alignments`). |
| `parse_busco_score_cutoffs` | Parses a BUSCO `scores_cutoff` file (text). |
| `parse_busco_length_cutoffs` | Parses a BUSCO odb10 `lengths_cutoff` file (text; sd 0 becomes 1). |
| `agp_component_type_of` | AGP v2.1 component type of a gap length (`U` for exactly 100, else `N`). |
| `analyze_reference_alignments` | QUAST reference analysis of caller-supplied alignments (misassemblies, NA50/NGA50, genome fraction, duplication ratio). |
| `find_heterochromatin_regions` | Constitutive-heterochromatin DNA by repeat family (alpha, beta, gamma satellite, human satellites 1-3, telomere). |
| `find_repetitive_regions` | Identify repetitive regions across assembled sequences using k-mer copy-number frequency. |
| `find_suspicious_regions` | Sequence-only screen: N-rich windows, GC-outlier windows and SDUST low-complexity intervals (measured values, no composite score). |
| `find_syntenic_blocks_assemblies` | Find syntenic blocks between two assemblies as nucmer does (MUM anchors clustered by mgaps, defaults -c 65 -l 20); |
| `find_synteny_blocks` | Identify collinear synteny blocks between two genomes from a list of ortholog gene pairs. |
| `find_tandem_repeats` | Identify tandem repeats; |
| `gap_distribution` | Summarize a list of gaps: count, mean, sample median, max length, and counts by gap-length type. |
| `identify_arm_level_aneuploidy` | Gains and losses of chromosome arms and whole chromosomes, complete or partial (Taylor et al. 2018). |
| `identify_whole_chromosome_aneuploidy` | Identify whole-chromosome aneuploidies (Monosomy/Trisomy/Tetrasomy/etc.) from per-bin copy-number states. |
| `length_distribution` | Bucket sequence lengths into bins (default: 100..1,000,000 powers). |
| `local_quality` | Compute per-window local quality metrics (GC content, N count, linguistic complexity). |
| `nx_curve` | Compute Nx/Lx for multiple thresholds (default 10..90 step 10). |
| `nx_statistics` | Compute Nx and Lx for a single threshold given pre-sorted (descending) sequence lengths and total length. |
| `predict_g_bands` | G-band pattern from local versus regional GC content (Niimura & Gojobori 2002). |
| `repeat_content` | Compute total repeat length, repeat percentage and per-class lengths from repeat annotations. |
| `filter_by_length` | Keep sequences with minLength <= length <= maxLength (inclusive, QUAST --min-contig / seqkit seq -m/-M), input order. |
| `find_marker_hits` | Both-strand local alignments of one nucleotide marker gene to an assembly (BLAST scoring, identity, coverage, bit score, E-value). |
| `sort_by_length` | Stable sort of sequences by length (descending by default). |
| `align_protein_to_window` | Local spliced alignment of one protein to one nucleotide window with the miniprot scoring model. |
| `classify_profile_domain_rows` | BUSCO `hmmer.py` classification (odb10; `release` busco6 default or busco5 = 5.5.0 verified against real `busco -m proteins`) of per-profile hmmsearch domain tables: Single / Duplicated / Fragmented / Missing. |
| `find_orf_segments` | Stop-delimited ORF segments of the six-frame translation with 1-based coordinates and BUSCO target names. |
| `format_agp` | NCBI AGP v2.1 text from scaffolds (W components, N/U gaps) with caller-supplied gap type, linkage and linkage evidence. |
| `format_delta` | MUMmer delta file text of nucmer alignment records. |
| `genomescope_mixture_coefficients` | GenomeScope 2.0 mixture coefficients alpha_j of the k-mer spectrum model for a ploidy, topology and rates. |
| `window_masker_thresholds` | NCBI WindowMasker T_low / T_extend / T_threshold / T_high from percentiles of the pooled unit-count distribution. |
| `windowmasker_counts` | NCBI WindowMasker unit-counts database of a genome (`windowmasker -mk_counts`; ascii / oascii text, binary / obinary base64), byte-identical to BLAST+ 2.12.0. |
| `convert_windowmasker_counts` | `windowmasker -convert`: rewrite a counts file in another format (ascii, binary, oascii, obinary). |
| `assess_busco_genome_completeness` | BUSCO genome-mode completeness with BUSCO's default eukaryote pipeline (BUSCO >= 5.7: |
| `assess_busco_proteins_completeness` | BUSCO protein-mode completeness (busco -m proteins): every lineage profile HMM is searched against the given proteins with the hmmsearch-parity pipeline (filter cascade, null2, degenerate residues X/B/Z/J/U/O, Z = number of proteins) and the domain tables are classified by a port of BUSCO hmmer.py. |
| `assess_profile_completeness` | Assess assembly completeness with BUSCO profile HMMs (HMMER3 text, one model per entry; |
| `assess_protein_completeness` | Assess assembly completeness with protein marker genes searched in the six-frame translation of the assembly (tblastn-style: |
| `assess_spliced_protein_completeness` | Assess assembly completeness with protein marker genes aligned with splicing (see find_spliced_protein_hits): |
| `compare_assemblies_minhash` | Mash bottom-s MinHash comparison of two assemblies: |
| `delta_filter_alignments` | MUMmer delta-filter on nucmer alignment records: |
| `dnadiff_assemblies` | MUMmer 4 dnadiff report of a query assembly against a reference: |
| `evaluate_assembly_reference` | QUAST reference-based evaluation: |
| `find_protein_marker_hits` | Lists the local alignments of one protein marker to the six-frame translation of an assembly (tblastn): |
| `find_spliced_protein_hits` | Aligns one protein marker to an assembly with splicing (miniprot model): |
| `fit_genomescope_model` | Fit the GenomeScope 2.0 negative-binomial mixture (ploidy 1-6, topology 0 or any model of -t (1 for ploidy 1-3, 1-2 for 4, 1-5 for 5, 1-16 for 6, -1 = fit all and keep the best), optimizer 'minpack' (default; |
| `map_miniprot_protein` | miniprot's search layer for one protein (lh3/miniprot mp_idx_build / mp_map up to mp_align): |
| `nucmer_align_assemblies` | MUMmer 4 nucmer alignment of assembly 2 (query) against assembly 1 (reference): |
| `promer_align_assemblies` | MUMmer 4 promer alignment of assembly 2 (query) against assembly 1 (reference) in amino-acid space: |
| `promer_anchors_assemblies` | The protein mummer run of MUMmer 4 promer: |
| `promer_clusters_assemblies` | The cluster half of MUMmer 4 promer (promer --nodelta, postpro -d): |
| `promer_prepro` | Stage 1 of MUMmer 4 promer (prepro -r / -q): |
| `show_aligns` | MUMmer 4.0.1 show-aligns: |
| `show_coords` | MUMmer 4.0.1 show-coords of a delta file text (the output of nucmer_align_assemblies / promer_align_assemblies through format_delta / the delta field): |
| `show_snps_assemblies` | MUMmer 4 show-snps of the nucmer alignments of a query assembly to a reference: |
| `show_tiling` | MUMmer 4.0.1 show-tiling of nucmer alignments: tiling path of the query contigs along each reference. |
| `estimate_ploidy_from_segmented_depth` | Estimate ploidy and integer copy numbers from a read-depth profile without a diploid reference depth. |
| `calculate_bin_gc_content` | GC fraction of consecutive bins of a chromosome. |
| `find_interstitial_telomeric_repeats` | Find telomeric repeat arrays away from the chromosome ends. |
| `find_centromere_candidates` | Rank candidate centromeric regions of a genome by the abundance of their tandem repeat. |
| `detect_alpha_satellite` | Test whether a sequence is human alpha satellite. |
| `find_cenp_b_boxes` | Find CENP-B boxes on both strands. |
| `decompose_alpha_satellite` | Split an alpha-satellite array into monomers and name the closest reference of each. |
| `detect_higher_order_repeat` | Dominant higher-order repeat (HOR) of an alpha-satellite array. |
| `annotate_higher_order_repeats` | Find every higher-order repeat (HOR) of an alpha-satellite array. |
| `find_higher_order_repeat_copies` | Split an array into the copies of a higher-order repeat and show the variants. |
| `assign_suprachromosomal_family` | Assign the suprachromosomal family of an alpha-satellite array. |
| `find_collinear_blocks` | MCScanX collinear blocks between two genomes. |
| `find_collinear_blocks_within_genome` | MCScanX collinear blocks within one genome (duplicated segments). |
| `align_collinear_blocks` | Multiple alignment of collinear blocks against every chromosome. |
| `find_tandem_pairs` | Homologous gene pairs that are direct neighbours on a chromosome. |

## Errors and logging

Input errors and documented refusals (the reference program's abort, an unsupported option combination, an invalid data file,
a limitation-policy stop) reach the client with their message; an unexpected internal error is reported only as
`An error occurred invoking '<tool>'`. stdout carries only JSON-RPC messages; all log lines go to stderr.
