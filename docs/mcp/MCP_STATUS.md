# MCP Completion — Source of Truth & Campaign Ledger

> Reality-based ledger of the 896 MCP tools across 12 servers (recounted from the code and docs 2026-12-30). Campaign COMPLETE (2026-07-01):
> every tool has a gold-standard binding (`[McpServerTool(Name/Title/ReadOnly)]` + `[Description]`,
> structured record, input validation, real `Seqeron.Genomics` delegation), a Schema+Binding NUnit
> test, and `{tool}.md` + `{tool}.mcp.json` docs. Supersedes `docs/mcp-plan.md` / `docs/mcp-checklist.md` (v4).

## Roll-up

| Metric | Done | Total |
|---|---:|---:|
| Gold-standard binding | 896 | 896 |
| Schema+Binding tests | 896 | 896 |
| Docs (.md + .mcp.json) | 896 | 896 |

## Per-server summary

| Server | Project | Tools | B | T | D | Status |
|---|---|---:|:--:|:--:|:--:|---|
| Core | SuffixTree.Mcp.Core | 18 | 18/18 | 18/18 | 18/18 | ✅ done |
| Sequence | Seqeron.Mcp.Sequence | 35 | 35/35 | 35/35 | 35/35 | ✅ done |
| Parsers | Seqeron.Mcp.Parsers | 62 | 62/62 | 62/62 | 62/62 | ✅ done |
| Alignment | Seqeron.Mcp.Alignment | 112 | 112/112 | 112/112 | 112/112 | ✅ done |
| Analysis | Seqeron.Mcp.Analysis | 171 | 171/171 | 171/171 | 171/171 | ✅ done |
| Annotation | Seqeron.Mcp.Annotation | 206 | 206/206 | 206/206 | 206/206 | ✅ done |
| Chromosome | Seqeron.Mcp.Chromosome | 88 | 88/88 | 88/88 | 88/88 | ✅ done |
| Metagenomics | Seqeron.Mcp.Metagenomics | 45 | 45/45 | 45/45 | 45/45 | ✅ done |
| MolTools | Seqeron.Mcp.MolTools | 94 | 94/94 | 94/94 | 94/94 | ✅ done |
| Phylogenetics | Seqeron.Mcp.Phylogenetics | 18 | 18/18 | 18/18 | 18/18 | ✅ done |
| Population | Seqeron.Mcp.Population | 37 | 37/37 | 37/37 | 37/37 | ✅ done |
| Workspace | Seqeron.Mcp.Workspace | 10 | 10/10 | 10/10 | 10/10 | ✅ done |

## Per-tool ledger

### Core (SuffixTree.Mcp.Core) — 18 tools

| # | tool | B | T | D |
|---:|---|:--:|:--:|:--:|
| 1 | `calculate_similarity` | ☑ | ☑ | ☑ |
| 2 | `count_approximate_occurrences` | ☑ | ☑ | ☑ |
| 3 | `edit_distance` | ☑ | ☑ | ☑ |
| 4 | `find_longest_common_region` | ☑ | ☑ | ☑ |
| 5 | `find_longest_repeat` | ☑ | ☑ | ☑ |
| 6 | `hamming_distance` | ☑ | ☑ | ☑ |
| 7 | `suffix_tree_all_lcs` | ☑ | ☑ | ☑ |
| 8 | `suffix_tree_all_lrs` | ☑ | ☑ | ☑ |
| 9 | `suffix_tree_contains` | ☑ | ☑ | ☑ |
| 10 | `suffix_tree_count` | ☑ | ☑ | ☑ |
| 11 | `suffix_tree_find_all` | ☑ | ☑ | ☑ |
| 12 | `suffix_tree_find_mems` | ☑ | ☑ | ☑ |
| 13 | `suffix_tree_find_mums` | ☑ | ☑ | ☑ |
| 14 | `suffix_tree_k_common_substrings` | ☑ | ☑ | ☑ |
| 15 | `suffix_tree_lcs` | ☑ | ☑ | ☑ |
| 16 | `suffix_tree_lrs` | ☑ | ☑ | ☑ |
| 17 | `suffix_tree_maximal_repeats` | ☑ | ☑ | ☑ |
| 18 | `suffix_tree_stats` | ☑ | ☑ | ☑ |

### Sequence (Seqeron.Mcp.Sequence) — 35 tools

| # | tool | B | T | D |
|---:|---|:--:|:--:|:--:|
| 1 | `amino_acid_composition` | ☑ | ☑ | ☑ |
| 2 | `complement_base` | ☑ | ☑ | ☑ |
| 3 | `complexity_compression_ratio` | ☑ | ☑ | ☑ |
| 4 | `complexity_dust_score` | ☑ | ☑ | ☑ |
| 5 | `complexity_kmer_entropy` | ☑ | ☑ | ☑ |
| 6 | `complexity_linguistic` | ☑ | ☑ | ☑ |
| 7 | `complexity_mask_low` | ☑ | ☑ | ☑ |
| 8 | `complexity_shannon` | ☑ | ☑ | ☑ |
| 9 | `dna_reverse_complement` | ☑ | ☑ | ☑ |
| 10 | `dna_validate` | ☑ | ☑ | ☑ |
| 11 | `gc_content` | ☑ | ☑ | ☑ |
| 12 | `hydrophobicity` | ☑ | ☑ | ☑ |
| 13 | `is_valid_dna` | ☑ | ☑ | ☑ |
| 14 | `is_valid_rna` | ☑ | ☑ | ☑ |
| 15 | `isoelectric_point` | ☑ | ☑ | ☑ |
| 16 | `iupac_code` | ☑ | ☑ | ☑ |
| 17 | `iupac_match` | ☑ | ☑ | ☑ |
| 18 | `iupac_matches` | ☑ | ☑ | ☑ |
| 19 | `kmer_analyze` | ☑ | ☑ | ☑ |
| 20 | `kmer_count` | ☑ | ☑ | ☑ |
| 21 | `kmer_distance` | ☑ | ☑ | ☑ |
| 22 | `kmer_entropy` | ☑ | ☑ | ☑ |
| 23 | `linguistic_complexity` | ☑ | ☑ | ☑ |
| 24 | `melting_temperature` | ☑ | ☑ | ☑ |
| 25 | `molecular_weight_nucleotide` | ☑ | ☑ | ☑ |
| 26 | `molecular_weight_protein` | ☑ | ☑ | ☑ |
| 27 | `nucleotide_composition` | ☑ | ☑ | ☑ |
| 28 | `protein_validate` | ☑ | ☑ | ☑ |
| 29 | `rna_from_dna` | ☑ | ☑ | ☑ |
| 30 | `rna_validate` | ☑ | ☑ | ☑ |
| 31 | `shannon_entropy` | ☑ | ☑ | ☑ |
| 32 | `summarize_sequence` | ☑ | ☑ | ☑ |
| 33 | `thermodynamics` | ☑ | ☑ | ☑ |
| 34 | `translate_dna` | ☑ | ☑ | ☑ |
| 35 | `translate_rna` | ☑ | ☑ | ☑ |

### Parsers (Seqeron.Mcp.Parsers) — 60 tools

| # | tool | B | T | D |
|---:|---|:--:|:--:|:--:|
| 1 | `bcf_read` | ☑ | ☑ | ☑ |
| 2 | `bcf_write` | ☑ | ☑ | ☑ |
| 3 | `bed_filter` | ☑ | ☑ | ☑ |
| 4 | `bed_intersect` | ☑ | ☑ | ☑ |
| 5 | `bed_merge` | ☑ | ☑ | ☑ |
| 6 | `bed_parse` | ☑ | ☑ | ☑ |
| 7 | `bgzf_compress` | ☑ | ☑ | ☑ |
| 8 | `bigbed_read` | ☑ | ☑ | ☑ |
| 9 | `bigbed_write` | ☑ | ☑ | ☑ |
| 10 | `clustal_parse` | ☑ | ☑ | ☑ |
| 11 | `contig_assemble` | ☑ | ☑ | ☑ |
| 12 | `embl_features` | ☑ | ☑ | ☑ |
| 13 | `embl_parse` | ☑ | ☑ | ☑ |
| 14 | `embl_statistics` | ☑ | ☑ | ☑ |
| 15 | `fasta_format` | ☑ | ☑ | ☑ |
| 16 | `fasta_parse` | ☑ | ☑ | ☑ |
| 17 | `fasta_write` | ☑ | ☑ | ☑ |
| 18 | `fastq_combine_overlap` | ☑ | ☑ | ☑ |
| 19 | `fastq_detect_encoding` | ☑ | ☑ | ☑ |
| 20 | `fastq_encode_quality` | ☑ | ☑ | ☑ |
| 21 | `fastq_error_to_phred` | ☑ | ☑ | ☑ |
| 22 | `fastq_filter` | ☑ | ☑ | ☑ |
| 23 | `fastq_format` | ☑ | ☑ | ☑ |
| 24 | `fastq_parse` | ☑ | ☑ | ☑ |
| 25 | `fastq_phred_to_error` | ☑ | ☑ | ☑ |
| 26 | `fastq_position_quality` | ☑ | ☑ | ☑ |
| 27 | `fastq_statistics` | ☑ | ☑ | ☑ |
| 28 | `fastq_trim_adapter` | ☑ | ☑ | ☑ |
| 29 | `fastq_trim_quality` | ☑ | ☑ | ☑ |
| 30 | `fastq_write` | ☑ | ☑ | ☑ |
| 31 | `genbank_extract_sequence` | ☑ | ☑ | ☑ |
| 32 | `genbank_features` | ☑ | ☑ | ☑ |
| 33 | `genbank_parse` | ☑ | ☑ | ☑ |
| 34 | `genbank_parse_location` | ☑ | ☑ | ☑ |
| 35 | `genbank_statistics` | ☑ | ☑ | ☑ |
| 36 | `gff_convert` | ☑ | ☑ | ☑ |
| 37 | `gff_document` | ☑ | ☑ | ☑ |
| 38 | `gff_filter` | ☑ | ☑ | ☑ |
| 39 | `gff_parse` | ☑ | ☑ | ☑ |
| 40 | `gff_statistics` | ☑ | ☑ | ☑ |
| 41 | `phylip_parse` | ☑ | ☑ | ☑ |
| 42 | `phylip_write` | ☑ | ☑ | ☑ |
| 43 | `sam_parse` | ☑ | ☑ | ☑ |
| 44 | `sam_write` | ☑ | ☑ | ☑ |
| 45 | `tabix_index` | ☑ | ☑ | ☑ |
| 46 | `tabix_query` | ☑ | ☑ | ☑ |
| 47 | `vcf_classify` | ☑ | ☑ | ☑ |
| 48 | `vcf_filter` | ☑ | ☑ | ☑ |
| 49 | `vcf_has_flag` | ☑ | ☑ | ☑ |
| 50 | `vcf_is_het` | ☑ | ☑ | ☑ |
| 51 | `vcf_is_hom_alt` | ☑ | ☑ | ☑ |
| 52 | `vcf_is_hom_ref` | ☑ | ☑ | ☑ |
| 53 | `vcf_is_indel` | ☑ | ☑ | ☑ |
| 54 | `vcf_is_snp` | ☑ | ☑ | ☑ |
| 55 | `vcf_parse` | ☑ | ☑ | ☑ |
| 56 | `vcf_query_region` | ☑ | ☑ | ☑ |
| 57 | `vcf_statistics` | ☑ | ☑ | ☑ |
| 58 | `vcf_validate` | ☑ | ☑ | ☑ |
| 59 | `vcf_variant_length` | ☑ | ☑ | ☑ |
| 60 | `vcf_write` | ☑ | ☑ | ☑ |

### Alignment (Seqeron.Mcp.Alignment) — 79 tools

| # | tool | B | T | D |
|---:|---|:--:|:--:|:--:|
| 1 | `alignment_statistics` | ☑ | ☑ | ☑ |
| 2 | `assemble_de_bruijn` | ☑ | ☑ | ☑ |
| 3 | `assemble_de_bruijn_multik` | ☑ | ☑ | ☑ |
| 4 | `assemble_olc` | ☑ | ☑ | ☑ |
| 5 | `assemble_string_graph` | ☑ | ☑ | ☑ |
| 6 | `assembly_stats` | ☑ | ☑ | ☑ |
| 7 | `bowtie_mapq2` | ☑ | ☑ | ☑ |
| 8 | `build_de_bruijn_graph` | ☑ | ☑ | ☑ |
| 9 | `build_scaffold_links` | ☑ | ☑ | ☑ |
| 10 | `build_scaffold_links_from_pairs` | ☑ | ☑ | ☑ |
| 11 | `bundle_mate_edges` | ☑ | ☑ | ☑ |
| 12 | `calculate_coverage` | ☑ | ☑ | ☑ |
| 13 | `compute_consensus` | ☑ | ☑ | ☑ |
| 14 | `damerau_alignment` | ☑ | ☑ | ☑ |
| 15 | `damerau_levenshtein_distance` | ☑ | ☑ | ☑ |
| 16 | `edit_alignment` | ☑ | ☑ | ☑ |
| 17 | `error_correct_reads` | ☑ | ☑ | ☑ |
| 18 | `error_correct_reads_quake` | ☑ | ☑ | ☑ |
| 19 | `estimate_gap_size` | ☑ | ☑ | ☑ |
| 20 | `estimate_insert_size` | ☑ | ☑ | ☑ |
| 21 | `estimate_kmer_cutoff` | ☑ | ☑ | ☑ |
| 22 | `find_all_overlaps` | ☑ | ☑ | ☑ |
| 23 | `find_all_overlaps_gapped` | ☑ | ☑ | ☑ |
| 24 | `find_best_match` | ☑ | ☑ | ☑ |
| 25 | `find_edit_end_positions` | ☑ | ☑ | ☑ |
| 26 | `find_maximal_non_branching_paths` | ☑ | ☑ | ☑ |
| 27 | `find_overlap` | ☑ | ☑ | ☑ |
| 28 | `find_overlap_gapped` | ☑ | ☑ | ☑ |
| 29 | `find_with_edits` | ☑ | ☑ | ☑ |
| 30 | `find_with_mismatches` | ☑ | ☑ | ☑ |
| 31 | `format_alignment` | ☑ | ☑ | ☑ |
| 32 | `frequent_kmers_with_mismatches` | ☑ | ☑ | ☑ |
| 33 | `frequent_kmers_with_mismatches_and_revcomp` | ☑ | ☑ | ☑ |
| 34 | `global_align` | ☑ | ☑ | ☑ |
| 35 | `kmer_multiplicity_histogram` | ☑ | ☑ | ☑ |
| 36 | `local_align` | ☑ | ☑ | ☑ |
| 37 | `mate_edge_length` | ☑ | ☑ | ☑ |
| 38 | `merge_contigs` | ☑ | ☑ | ☑ |
| 39 | `merge_sequences` | ☑ | ☑ | ☑ |
| 40 | `multiple_align` | ☑ | ☑ | ☑ |
| 41 | `nextseq_trim_index` | ☑ | ☑ | ☑ |
| 42 | `poly_a_trim_index` | ☑ | ☑ | ☑ |
| 43 | `quality_trim_index` | ☑ | ☑ | ☑ |
| 44 | `quality_trim_reads` | ☑ | ☑ | ☑ |
| 45 | `resolve_repeats_with_read_pairs` | ☑ | ☑ | ☑ |
| 46 | `scaffold_contigs` | ☑ | ☑ | ☑ |
| 47 | `semi_global_align` | ☑ | ☑ | ☑ |
| 48 | `sequence_identity` | ☑ | ☑ | ☑ |
| 49 | `transitive_reduce_links` | ☑ | ☑ | ☑ |
| 50 | `count_qmers` | ☑ | ☑ | ☑ |
| 51 | `estimate_quake_cutoff` | ☑ | ☑ | ☑ |
| 52 | `align_read` | ☑ | ☑ | ☑ |
| 53 | `bowtie_min_score` | ☑ | ☑ | ☑ |
| 54 | `clean_string_graph` | ☑ | ☑ | ☑ |
| 55 | `gap_observation_std_dev` | ☑ | ☑ | ☑ |
| 56 | `place_read_pairs` | ☑ | ☑ | ☑ |
| 57 | `transitive_reduce_string_graph` | ☑ | ☑ | ☑ |
| 58 | `trim_adapters` | ☑ | ☑ | ☑ |
| 59 | `find_adapter_match` | ☑ | ☑ | ☑ |
| 60 | `protein_local_align` | ☑ | ☑ | ☑ |
| 61 | `blast_evalue` | ☑ | ☑ | ☑ |
| 62 | `blast_karlin_p_to_e` | ☑ | ☑ | ☑ |
| 63 | `resolve_repeats_with_long_reads` | ☑ | ☑ | ☑ |
| 64 | `assemble_de_bruijn_spades` | ☑ | ☑ | ☑ |
| 65 | `find_overlaps_fm_index` | ☑ | ☑ | ☑ |
| 66 | `string_graph_stats` | ☑ | ☑ | ☑ |
| 67 | `fit_spades_coverage_model` | ☑ | ☑ | ☑ |
| 68 | `assemble_idba_ud` | ☑ | ☑ | ☑ |
| 69 | `process_sga_string_graph` | ☑ | ☑ | ☑ |
| 70 | `process_sga_asqg` | ☑ | ☑ | ☑ |
| 71 | `correct_reads_bayes_hammer` | ☑ | ☑ | ☑ |
| 72 | `align_read_pair` | ☑ | ☑ | ☑ |
| 73 | `sga_filter_reads` | ☑ | ☑ | ☑ |
| 74 | `estimate_spades_pair_info` | ☑ | ☑ | ☑ |
| 75 | `assemble_sga_asqg` | ☑ | ☑ | ☑ |
| 76 | `estimate_spades_distances` | ☑ | ☑ | ☑ |
| 77 | `estimate_spades_paths` | ☑ | ☑ | ☑ |
| 78 | `abyss_contiguity_stats` | ☑ | ☑ | ☑ |
| 79 | `abyss_distance_est` | ☑ | ☑ | ☑ |

### Analysis (Seqeron.Mcp.Analysis) — 171 tools

| # | tool | B | T | D |
|---:|---|:--:|:--:|:--:|
| 1 | `alphabet_pwm_score_pvalue` | ☑ | ☑ | ☑ |
| 2 | `alphabet_pwm_score_thresholds` | ☑ | ☑ | ☑ |
| 3 | `analyze_gc_content` | ☑ | ☑ | ☑ |
| 4 | `analyze_kmers` | ☑ | ☑ | ☑ |
| 5 | `at_skew` | ☑ | ☑ | ☑ |
| 6 | `base_pair_type` | ☑ | ☑ | ☑ |
| 7 | `bulge_loop_energy` | ☑ | ☑ | ☑ |
| 8 | `calculate_ani` | ☑ | ☑ | ☑ |
| 9 | `can_pair` | ☑ | ☑ | ☑ |
| 10 | `chou_fasman_assign` | ☑ | ☑ | ☑ |
| 11 | `codon_frequencies` | ☑ | ☑ | ☑ |
| 12 | `coiled_coil_profile` | ☑ | ☑ | ☑ |
| 13 | `compare_genomes` | ☑ | ☑ | ☑ |
| 14 | `compression_ratio` | ☑ | ☑ | ☑ |
| 15 | `count_kmers` | ☑ | ☑ | ☑ |
| 16 | `count_kmers_both_strands` | ☑ | ☑ | ☑ |
| 17 | `create_alphabet_pwm` | ☑ | ☑ | ☑ |
| 18 | `create_pwm` | ☑ | ☑ | ☑ |
| 19 | `cumulative_gc_skew` | ☑ | ☑ | ☑ |
| 20 | `dangling_end_energy` | ☑ | ☑ | ☑ |
| 21 | `dcj_distance` | ☑ | ☑ | ☑ |
| 22 | `detect_pseudoknots` | ☑ | ☑ | ☑ |
| 23 | `detect_rearrangements` | ☑ | ☑ | ☑ |
| 24 | `dinucleotide_frequencies` | ☑ | ☑ | ☑ |
| 25 | `dinucleotide_ratios` | ☑ | ☑ | ☑ |
| 26 | `discover_motifs` | ☑ | ☑ | ☑ |
| 27 | `disorder_propensity` | ☑ | ☑ | ☑ |
| 28 | `dust_score` | ☑ | ☑ | ☑ |
| 29 | `dyad_analysis` | ☑ | ☑ | ☑ |
| 30 | `entropy_profile` | ☑ | ☑ | ☑ |
| 31 | `find_approximate_direct_repeats` | ☑ | ☑ | ☑ |
| 32 | `find_approximate_tandem_repeats` | ☑ | ☑ | ☑ |
| 33 | `find_clump_windows` | ☑ | ☑ | ☑ |
| 34 | `find_clumps` | ☑ | ☑ | ☑ |
| 35 | `find_common_regions` | ☑ | ☑ | ☑ |
| 36 | `find_conserved_clusters` | ☑ | ☑ | ☑ |
| 37 | `find_conserved_genes` | ☑ | ☑ | ☑ |
| 38 | `find_degenerate_motif` | ☑ | ☑ | ☑ |
| 39 | `find_degenerate_repeats` | ☑ | ☑ | ☑ |
| 40 | `find_direct_repeats` | ☑ | ☑ | ☑ |
| 41 | `find_exact_motif` | ☑ | ☑ | ☑ |
| 42 | `find_inverted_repeats` | ☑ | ☑ | ☑ |
| 43 | `find_inverted_repeats_scored` | ☑ | ☑ | ☑ |
| 44 | `find_known_motifs` | ☑ | ☑ | ☑ |
| 45 | `find_longdust_regions` | ☑ | ☑ | ☑ |
| 46 | `find_low_complexity_intervals` | ☑ | ☑ | ☑ |
| 47 | `find_low_complexity_regions` | ☑ | ☑ | ☑ |
| 48 | `find_microsatellites` | ☑ | ☑ | ☑ |
| 49 | `find_motif` | ☑ | ☑ | ☑ |
| 50 | `find_motif_by_pattern` | ☑ | ☑ | ☑ |
| 51 | `find_motif_by_prosite` | ☑ | ☑ | ☑ |
| 52 | `find_open_reading_frames` | ☑ | ☑ | ☑ |
| 53 | `find_orthologs` | ☑ | ☑ | ☑ |
| 54 | `find_palindromes` | ☑ | ☑ | ☑ |
| 55 | `find_promoter_elements_by_matrix` | ☑ | ☑ | ☑ |
| 56 | `find_protein_domains` | ☑ | ☑ | ☑ |
| 57 | `find_protein_domains_hmm` | ☑ | ☑ | ☑ |
| 58 | `find_protein_low_complexity_regions` | ☑ | ☑ | ☑ |
| 59 | `find_protein_motifs` | ☑ | ☑ | ☑ |
| 60 | `find_reciprocal_best_hits` | ☑ | ☑ | ☑ |
| 61 | `find_regulatory_elements` | ☑ | ☑ | ☑ |
| 62 | `find_regulatory_elements_both_strands` | ☑ | ☑ | ☑ |
| 63 | `find_repeats` | ☑ | ☑ | ☑ |
| 64 | `find_reverse_complement_repeats` | ☑ | ☑ | ☑ |
| 65 | `find_rna_inverted_repeats` | ☑ | ☑ | ☑ |
| 66 | `find_shared_motifs` | ☑ | ☑ | ☑ |
| 67 | `find_sigma70_promoters` | ☑ | ☑ | ☑ |
| 68 | `find_signal_peptide_cleavage_sites` | ☑ | ☑ | ☑ |
| 69 | `find_stem_loops` | ☑ | ☑ | ☑ |
| 70 | `find_supermaximal_repeats` | ☑ | ☑ | ☑ |
| 71 | `find_syntenic_blocks` | ☑ | ☑ | ☑ |
| 72 | `find_tandem_repeats` | ☑ | ☑ | ☑ |
| 73 | `flush_coaxial_stacking` | ☑ | ☑ | ☑ |
| 74 | `gc_content_profile` | ☑ | ☑ | ☑ |
| 75 | `gc_skew` | ☑ | ☑ | ☑ |
| 76 | `generate_all_kmers` | ☑ | ☑ | ☑ |
| 77 | `generate_cavener_consensus` | ☑ | ☑ | ☑ |
| 78 | `generate_consensus` | ☑ | ☑ | ☑ |
| 79 | `generate_decipher_consensus` | ☑ | ☑ | ☑ |
| 80 | `generate_dot_plot` | ☑ | ☑ | ☑ |
| 81 | `generate_dumb_consensus` | ☑ | ☑ | ☑ |
| 82 | `generate_emboss_consensus` | ☑ | ☑ | ☑ |
| 83 | `generate_random_rna` | ☑ | ☑ | ☑ |
| 84 | `hairpin_loop_energy` | ☑ | ☑ | ☑ |
| 86 | `hmmsearch` | ☑ | ☑ | ☑ |
| 87 | `hydrophobicity_profile` | ☑ | ☑ | ☑ |
| 88 | `internal_loop_energy` | ☑ | ☑ | ☑ |
| 89 | `is_disorder_promoting` | ☑ | ☑ | ☑ |
| 90 | `kmer_d2_statistics` | ☑ | ☑ | ☑ |
| 91 | `kmer_distance` | ☑ | ☑ | ☑ |
| 92 | `kmer_frequencies` | ☑ | ☑ | ☑ |
| 93 | `kmer_jaccard` | ☑ | ☑ | ☑ |
| 94 | `kmer_positions` | ☑ | ☑ | ☑ |
| 95 | `kmer_spectrum` | ☑ | ☑ | ☑ |
| 96 | `kmers_with_min_count` | ☑ | ☑ | ☑ |
| 97 | `lempel_ziv_complexity` | ☑ | ☑ | ☑ |
| 98 | `longdust_score` | ☑ | ☑ | ☑ |
| 99 | `mask_approximate_tandem_repeats` | ☑ | ☑ | ☑ |
| 100 | `mask_low_complexity` | ☑ | ☑ | ☑ |
| 101 | `minimum_free_energy` | ☑ | ☑ | ☑ |
| 102 | `mismatch_coaxial_stacking` | ☑ | ☑ | ☑ |
| 103 | `most_frequent_kmers` | ☑ | ☑ | ☑ |
| 104 | `multibranch_loop_energy` | ☑ | ☑ | ☑ |
| 105 | `oligo_analysis` | ☑ | ☑ | ☑ |
| 106 | `parse_dot_bracket` | ☑ | ☑ | ☑ |
| 107 | `predict_chou_fasman` | ☑ | ☑ | ☑ |
| 108 | `predict_coiled_coils` | ☑ | ☑ | ☑ |
| 109 | `predict_disorder` | ☑ | ☑ | ☑ |
| 110 | `predict_low_complexity_seg` | ☑ | ☑ | ☑ |
| 111 | `predict_morfs` | ☑ | ☑ | ☑ |
| 112 | `predict_replication_origin` | ☑ | ☑ | ☑ |
| 113 | `predict_rna_structure` | ☑ | ☑ | ☑ |
| 114 | `predict_sigma70_promoters` | ☑ | ☑ | ☑ |
| 115 | `predict_signal_peptide` | ☑ | ☑ | ☑ |
| 116 | `predict_transmembrane_helices` | ☑ | ☑ | ☑ |
| 117 | `prosite_expected_matches` | ☑ | ☑ | ☑ |
| 118 | `prosite_to_regex` | ☑ | ☑ | ☑ |
| 119 | `pseudoknot_orders` | ☑ | ☑ | ☑ |
| 120 | `pwm_score_pvalue` | ☑ | ☑ | ☑ |
| 121 | `pwm_score_thresholds` | ☑ | ☑ | ☑ |
| 122 | `reversal_distance` | ☑ | ☑ | ☑ |
| 123 | `rna_complement_base` | ☑ | ☑ | ☑ |
| 124 | `rna_loop_energy` | ☑ | ☑ | ☑ |
| 125 | `rna_mfe_structure` | ☑ | ☑ | ☑ |
| 126 | `rna_partition_function` | ☑ | ☑ | ☑ |
| 127 | `rna_pseudoknot_structure` | ☑ | ☑ | ☑ |
| 128 | `rna_region_accessibility` | ☑ | ☑ | ☑ |
| 129 | `rna_structure_energy` | ☑ | ☑ | ☑ |
| 130 | `rna_structure_probability` | ☑ | ☑ | ☑ |
| 131 | `rna_to_dot_bracket` | ☑ | ☑ | ☑ |
| 132 | `rna_window_mfe` | ☑ | ☑ | ☑ |
| 133 | `rna_windowed_accessibility` | ☑ | ☑ | ☑ |
| 134 | `scan_with_alphabet_pwm` | ☑ | ☑ | ☑ |
| 135 | `scan_with_pwm` | ☑ | ☑ | ☑ |
| 136 | `scan_with_pwm_both_strands` | ☑ | ☑ | ☑ |
| 137 | `shared_motifs_significance` | ☑ | ☑ | ☑ |
| 138 | `spaced_word_distance` | ☑ | ☑ | ☑ |
| 139 | `standardize_repeat_motif` | ☑ | ☑ | ☑ |
| 140 | `stem_energy` | ☑ | ☑ | ☑ |
| 141 | `tandem_repeat_bernoulli_statistics` | ☑ | ☑ | ☑ |
| 142 | `tandem_repeat_summary` | ☑ | ☑ | ☑ |
| 143 | `terminal_mismatch_energy` | ☑ | ☑ | ☑ |
| 144 | `unique_kmers` | ☑ | ☑ | ☑ |
| 145 | `validate_dot_bracket` | ☑ | ☑ | ☑ |
| 146 | `windowed_complexity` | ☑ | ☑ | ☑ |
| 147 | `windowed_gc_skew` | ☑ | ☑ | ☑ |
| 148 | `classify_disorder_flavor` | ☑ | ☑ | ☑ |
| 149 | `disorder_flavor_subregions` | ☑ | ☑ | ☑ |
| 150 | `predict_iupred2_long` | ☑ | ☑ | ☑ |
| 151 | `predict_anchor2` | ☑ | ☑ | ☑ |
| 152 | `predict_morfs_anchor2` | ☑ | ☑ | ☑ |
| 153 | `scan_prosite_database` | ☑ | ☑ | ☑ |
| 154 | `predict_iupred2_short` | ☑ | ☑ | ☑ |
| 155 | `predict_iupred2_glob` | ☑ | ☑ | ☑ |
| 156 | `predict_iupred3` | ☑ | ☑ | ☑ |
| 157 | `predict_iupred3_glob` | ☑ | ☑ | ☑ |
| 158 | `predict_iupred3_redox` | ☑ | ☑ | ☑ |
| 159 | `predict_morfchibi` | ☑ | ☑ | ☑ |
| 160 | `predict_globplot` | ☑ | ☑ | ☑ |
| 161 | `predict_iupred1` | ☑ | ☑ | ☑ |
| 162 | `predict_disembl` | ☑ | ☑ | ☑ |
| 163 | `predict_mobidb_lite_consensus` | ☑ | ☑ | ☑ |
| 164 | `scan_prosite_profile` | ☑ | ☑ | ☑ |
| 165 | `find_paralogs` | ☑ | ☑ | ☑ |
| 166 | `search_homology_hits` | ☑ | ☑ | ☑ |
| 167 | `find_inparanoid_groups` | ☑ | ☑ | ☑ |
| 167 | `hmmalign` | ☑ | ☑ | ☑ |
| 168 | `predict_disorder_metapredict` | ☑ | ☑ | ☑ |
| 169 | `predict_espritz` | ☑ | ☑ | ☑ |
| 170 | `predict_disorder_domains` | ☑ | ☑ | ☑ |
| 171 | `predict_plddt` | ☑ | ☑ | ☑ |

### Annotation (Seqeron.Mcp.Annotation) — 206 tools

| # | tool | B | T | D |
|---:|---|:--:|:--:|:--:|
| 1 | `align_mirna_to_target` | ☑ | ☑ | ☑ |
| 2 | `analyze_hairpindex` | ☑ | ☑ | ☑ |
| 3 | `analyze_target_context` | ☑ | ☑ | ☑ |
| 4 | `annotate_histone_modifications` | ☑ | ☑ | ☑ |
| 5 | `annotate_regulatory_elements` | ☑ | ☑ | ☑ |
| 6 | `annotate_svs` | ☑ | ☑ | ☑ |
| 7 | `annotate_variant_on_transcripts` | ☑ | ☑ | ☑ |
| 8 | `annotate_variants` | ☑ | ☑ | ☑ |
| 9 | `assemble_breakpoint_sequence` | ☑ | ☑ | ☑ |
| 10 | `assess_hairpin_by_mfe` | ☑ | ☑ | ☑ |
| 11 | `assign_targetscan_utr_bin` | ☑ | ☑ | ☑ |
| 12 | `build_coexpression_network` | ☑ | ☑ | ☑ |
| 13 | `calculate_conservation` | ☑ | ☑ | ☑ |
| 14 | `calculate_mfe_index` | ☑ | ☑ | ☑ |
| 15 | `calculate_randfold_pvalue` | ☑ | ☑ | ☑ |
| 16 | `calculate_tpm` | ☑ | ☑ | ☑ |
| 17 | `call_variants` | ☑ | ☑ | ☑ |
| 18 | `call_variants_from_alignment` | ☑ | ☑ | ☑ |
| 19 | `can_pair` | ☑ | ☑ | ☑ |
| 20 | `classify_mutation` | ☑ | ☑ | ☑ |
| 21 | `classify_pre_mirna` | ☑ | ☑ | ☑ |
| 22 | `classify_pre_mirna_micropred` | ☑ | ☑ | ☑ |
| 23 | `classify_pre_mirna_mipred` | ☑ | ☑ | ☑ |
| 24 | `classify_pre_mirna_triplet_svm` | ☑ | ☑ | ☑ |
| 25 | `classify_repeat` | ☑ | ☑ | ☑ |
| 26 | `classify_variant` | ☑ | ☑ | ☑ |
| 27 | `cluster_discordant_pairs` | ☑ | ☑ | ☑ |
| 28 | `cluster_genes_by_expression` | ☑ | ☑ | ☑ |
| 29 | `cluster_split_reads` | ☑ | ☑ | ☑ |
| 30 | `coding_potential` | ☑ | ☑ | ☑ |
| 31 | `codon_usage` | ☑ | ☑ | ☑ |
| 32 | `compare_seed_regions` | ☑ | ☑ | ☑ |
| 33 | `compute_branch_length_score` | ☑ | ☑ | ☑ |
| 34 | `compute_mipred_features` | ☑ | ☑ | ☑ |
| 35 | `compute_ta_3utr` | ☑ | ☑ | ☑ |
| 36 | `compute_triplet_features` | ☑ | ☑ | ☑ |
| 37 | `count_targetscan_orf_8mer_sites` | ☑ | ☑ | ☑ |
| 38 | `cpat_coding_probability` | ☑ | ☑ | ☑ |
| 39 | `cpat_train` | ☑ | ☑ | ☑ |
| 40 | `cpg_observed_expected` | ☑ | ☑ | ☑ |
| 41 | `create_mirna` | ☑ | ☑ | ☑ |
| 42 | `detect_alternative_splicing` | ☑ | ☑ | ☑ |
| 43 | `detect_differential_splicing` | ☑ | ☑ | ☑ |
| 44 | `detect_isoform_switching` | ☑ | ☑ | ☑ |
| 45 | `differential_expression` | ☑ | ☑ | ☑ |
| 46 | `dinucleotide_shuffle` | ☑ | ☑ | ☑ |
| 47 | `enrichment_score` | ☑ | ☑ | ☑ |
| 48 | `epigenetic_age` | ☑ | ☑ | ☑ |
| 49 | `fickett_scan` | ☑ | ☑ | ☑ |
| 50 | `fickett_score` | ☑ | ☑ | ☑ |
| 51 | `filter_svs` | ☑ | ☑ | ☑ |
| 52 | `find_acceptor_branch_point` | ☑ | ☑ | ☑ |
| 53 | `find_acceptor_sites` | ☑ | ☑ | ☑ |
| 54 | `find_accessible_regions` | ☑ | ☑ | ☑ |
| 55 | `find_branch_points` | ☑ | ☑ | ☑ |
| 56 | `find_centered_sites` | ☑ | ☑ | ☑ |
| 57 | `find_conserved_elements` | ☑ | ☑ | ☑ |
| 58 | `find_cpg_islands` | ☑ | ☑ | ☑ |
| 59 | `find_cpg_sites` | ☑ | ☑ | ☑ |
| 60 | `find_deletions` | ☑ | ☑ | ☑ |
| 61 | `find_discordant_pairs` | ☑ | ☑ | ☑ |
| 62 | `find_dmrs` | ☑ | ☑ | ☑ |
| 63 | `find_dominant_isoforms` | ☑ | ☑ | ☑ |
| 64 | `find_donor_sites` | ☑ | ☑ | ☑ |
| 65 | `find_indels` | ☑ | ☑ | ☑ |
| 66 | `find_insertions` | ☑ | ☑ | ☑ |
| 67 | `find_methylation_sites` | ☑ | ☑ | ☑ |
| 68 | `find_microhomology` | ☑ | ☑ | ☑ |
| 69 | `find_mirna_target_sites` | ☑ | ☑ | ☑ |
| 70 | `find_orfs` | ☑ | ☑ | ☑ |
| 71 | `find_pre_mirna_hairpins` | ☑ | ☑ | ☑ |
| 72 | `find_pre_mirna_hairpins_by_mfe` | ☑ | ☑ | ☑ |
| 73 | `find_promoter_motifs` | ☑ | ☑ | ☑ |
| 74 | `find_repetitive_elements` | ☑ | ☑ | ☑ |
| 75 | `find_retained_intron_candidates` | ☑ | ☑ | ☑ |
| 76 | `find_ribosome_binding_sites` | ☑ | ☑ | ☑ |
| 77 | `find_similar_mirnas` | ☑ | ☑ | ☑ |
| 78 | `find_skipped_exon_events` | ☑ | ☑ | ☑ |
| 79 | `find_snps` | ☑ | ☑ | ☑ |
| 80 | `find_snps_direct` | ☑ | ☑ | ☑ |
| 81 | `find_split_reads` | ☑ | ☑ | ☑ |
| 82 | `find_targetscan_site_groups` | ☑ | ☑ | ☑ |
| 83 | `find_three_prime_compensatory_sites` | ☑ | ☑ | ☑ |
| 84 | `fold_mirna_duplex` | ☑ | ☑ | ☑ |
| 85 | `format_vcf_info` | ☑ | ☑ | ☑ |
| 86 | `generate_seed_variants` | ☑ | ☑ | ☑ |
| 87 | `genotype_sv` | ☑ | ☑ | ☑ |
| 88 | `get_targetscan_parameters` | ☑ | ☑ | ☑ |
| 89 | `group_by_seed_family` | ☑ | ☑ | ☑ |
| 90 | `identify_cnvs` | ☑ | ☑ | ☑ |
| 91 | `impact_level` | ☑ | ☑ | ☑ |
| 92 | `is_conserved_by_branch_length` | ☑ | ☑ | ☑ |
| 93 | `is_within_coding_region` | ☑ | ☑ | ☑ |
| 94 | `is_wobble_pair` | ☑ | ☑ | ☑ |
| 95 | `log2_transform` | ☑ | ☑ | ☑ |
| 96 | `longest_orfs_per_frame` | ☑ | ☑ | ☑ |
| 97 | `maxent_score` | ☑ | ☑ | ☑ |
| 98 | `merge_overlapping_svs` | ☑ | ☑ | ☑ |
| 99 | `methylation_from_bisulfite` | ☑ | ☑ | ☑ |
| 100 | `methylation_profile` | ☑ | ☑ | ☑ |
| 101 | `mirna_seed_sequence` | ☑ | ☑ | ☑ |
| 102 | `normalize_variant` | ☑ | ☑ | ☑ |
| 103 | `over_representation_analysis` | ☑ | ☑ | ☑ |
| 104 | `parse_gff3` | ☑ | ☑ | ☑ |
| 105 | `parse_vcf_variant` | ☑ | ☑ | ☑ |
| 106 | `pct_from_branch_length` | ☑ | ☑ | ☑ |
| 107 | `pearson_correlation` | ☑ | ☑ | ☑ |
| 108 | `perform_pca` | ☑ | ☑ | ☑ |
| 109 | `pooled_rscu` | ☑ | ☑ | ☑ |
| 110 | `predict_chromatin_state` | ☑ | ☑ | ☑ |
| 111 | `predict_drosha_dicer_cleavage` | ☑ | ☑ | ☑ |
| 112 | `predict_gene_structure` | ☑ | ☑ | ☑ |
| 113 | `predict_genes` | ☑ | ☑ | ☑ |
| 114 | `predict_imprinted_genes` | ☑ | ☑ | ☑ |
| 115 | `predict_introns` | ☑ | ☑ | ☑ |
| 116 | `predict_pathogenicity` | ☑ | ☑ | ☑ |
| 117 | `predict_tf_binding_change` | ☑ | ☑ | ☑ |
| 118 | `predict_variant_effect` | ☑ | ☑ | ☑ |
| 119 | `quantile_normalize` | ☑ | ☑ | ☑ |
| 120 | `rna_reverse_complement` | ☑ | ☑ | ☑ |
| 121 | `rnaseq_quality_metrics` | ☑ | ☑ | ☑ |
| 122 | `score_pre_mirna_features` | ☑ | ☑ | ☑ |
| 123 | `score_target_site_context_plus_plus` | ☑ | ☑ | ☑ |
| 124 | `score_target_site_grimson` | ☑ | ☑ | ☑ |
| 125 | `score_targetscan_conservation` | ☑ | ☑ | ☑ |
| 126 | `segment_copy_number` | ☑ | ☑ | ☑ |
| 127 | `simulate_bisulfite_conversion` | ☑ | ☑ | ☑ |
| 128 | `site_accessibility` | ☑ | ☑ | ☑ |
| 129 | `titv_ratio` | ☑ | ☑ | ☑ |
| 130 | `to_gff3` | ☑ | ☑ | ☑ |
| 131 | `triplet_svm_decision_value` | ☑ | ☑ | ☑ |
| 132 | `variant_statistics` | ☑ | ☑ | ☑ |
| 133 | `variants_to_vcf` | ☑ | ☑ | ☑ |
| 134 | `annotate_repeats_with_library` | ☑ | ☑ | ☑ |
| 135 | `learn_chromatin_model` | ☑ | ☑ | ☑ |
| 136 | `reorder_chromatin_model` | ☑ | ☑ | ☑ |
| 137 | `compare_chromatin_models` | ☑ | ☑ | ☑ |
| 138 | `chromatin_overlap_enrichment` | ☑ | ☑ | ☑ |
| 139 | `chromatin_neighborhood_enrichment` | ☑ | ☑ | ☑ |
| 140 | `chromatin_browser_bed` | ☑ | ☑ | ☑ |
| 141 | `find_split_read_breakpoints` | ☑ | ☑ | ☑ |
| 142 | `phenotypic_age` | ☑ | ☑ | ☑ |
| 143 | `horvath_anti_transform` | ☑ | ☑ | ☑ |
| 144 | `hybrid_impute_clock_matrix` | ☑ | ☑ | ☑ |
| 145 | `bmiq_calibrate` | ☑ | ☑ | ☑ |
| 146 | `predict_roadmap_chromatin_state` | ☑ | ☑ | ☑ |
| 147 | `segment_chromatin_states` | ☑ | ☑ | ☑ |
| 148 | `binarize_read_counts` | ☑ | ☑ | ☑ |
| 149 | `predict_imprinted_genes_from_allele_counts` | ☑ | ☑ | ☑ |
| 150 | `annotate_dmrs` | ☑ | ☑ | ☑ |
| 151 | `fisher_exact_test` | ☑ | ☑ | ☑ |
| 152 | `get_methylation_context` | ☑ | ☑ | ☑ |
| 153 | `merge_methylation_strands` | ☑ | ☑ | ☑ |
| 154 | `bisulfite_mbias` | ☑ | ☑ | ☑ |
| 155 | `call_peaks` | ☑ | ☑ | ☑ |
| 156 | `align_bisulfite_reads` | ☑ | ☑ | ☑ |
| 157 | `methylation_from_bisulfite_reads` | ☑ | ☑ | ☑ |
| 158 | `calculate_size_factors` | ☑ | ☑ | ☑ |
| 159 | `calculate_tmm_factors` | ☑ | ☑ | ☑ |
| 160 | `count_model_wald_test` | ☑ | ☑ | ☑ |
| 161 | `count_model_likelihood_ratio_test` | ☑ | ☑ | ☑ |
| 162 | `count_model_shrink_fold_changes` | ☑ | ☑ | ☑ |
| 163 | `gene_set_enrichment_analysis` | ☑ | ☑ | ☑ |
| 164 | `find_alternative_splicing_events` | ☑ | ☑ | ☑ |
| 165 | `calculate_event_psi` | ☑ | ☑ | ☑ |
| 166 | `test_differential_splicing` | ☑ | ☑ | ☑ |
| 167 | `test_differential_splicing_by_rank` | ☑ | ☑ | ☑ |
| 168 | `test_differential_splicing_by_likelihood_ratio` | ☑ | ☑ | ☑ |
| 169 | `test_isoform_switching` | ☑ | ☑ | ☑ |
| 170 | `aimer_get_bin` | ☑ | ☑ | ☑ |
| 171 | `aimer_bin_extension` | ☑ | ☑ | ☑ |
| 172 | `aimer_get_amr` | ☑ | ☑ | ☑ |
| 173 | `parse_alignment_reads` | ☑ | ☑ | ☑ |
| 174 | `compare_bedgraphs` | ☑ | ☑ | ☑ |
| 175 | `refine_peak_summits` | ☑ | ☑ | ☑ |
| 176 | `call_hmmratac` | ☑ | ☑ | ☑ |
| 177 | `binarize_chromatin_reads` | ☑ | ☑ | ☑ |
| 178 | `merge_chromatin_binary` | ☑ | ☑ | ☑ |
| 179 | `convert_gene_table` | ☑ | ☑ | ☑ |
| 180 | `prune_chromatin_states` | ☑ | ☑ | ☑ |
| 181 | `eval_chromatin_subset` | ☑ | ☑ | ☑ |
| 182 | `align_bisulfite_read_pairs` | ☑ | ☑ | ☑ |
| 183 | `methylation_from_bisulfite_read_pairs` | ☑ | ☑ | ☑ |
| 184 | `impute_knn` | ☑ | ☑ | ☑ |
| 185 | `epigenetic_age_cohort` | ☑ | ☑ | ☑ |
| 186 | `filter_duplicate_reads` | ☑ | ☑ | ☑ |
| 187 | `random_sample_reads` | ☑ | ☑ | ☑ |
| 188 | `predict_fragment_size` | ☑ | ☑ | ☑ |
| 189 | `pileup_reads` | ☑ | ☑ | ☑ |
| 190 | `bedgraph_operate` | ☑ | ☑ | ☑ |
| 191 | `combine_bedgraph_replicates` | ☑ | ☑ | ☑ |
| 192 | `differential_peaks` | ☑ | ☑ | ☑ |
| 193 | `detect_svs` | ☑ | ☑ | ☑ |
| 194 | `call_variants_in_peaks` | ☑ | ☑ | ☑ |
| 195 | `filter_methylation_by_coverage` | ☑ | ☑ | ☑ |
| 196 | `normalize_methylation_coverage` | ☑ | ☑ | ☑ |
| 197 | `predict_sift` | ☑ | ☑ | ☑ |
| 198 | `deduplicate_bisulfite_alignments` | ☑ | ☑ | ☑ |
| 199 | `filter_non_converted_reads` | ☑ | ☑ | ☑ |
| 200 | `bismark_bedgraph` | ☑ | ☑ | ☑ |
| 201 | `bismark_cytosine_report` | ☑ | ☑ | ☑ |
| 202 | `call_structural_variants` | ☑ | ☑ | ☑ |
| 203 | `bismark_methylation_calls` | ☑ | ☑ | ☑ |
| 204 | `bismark_methylation_extractor_files` | ☑ | ☑ | ☑ |
| 205 | `add_md_tags` | ☑ | ☑ | ☑ |
| 206 | `load_chromatin_binary_files` | ☑ | ☑ | ☑ |

### Chromosome (Seqeron.Mcp.Chromosome) — 87 tools

| # | tool | B | T | D |
|---:|---|:--:|:--:|:--:|
| 1 | `analyze_centromere` | ☑ | ☑ | ☑ |
| 2 | `analyze_karyotype` | ☑ | ☑ | ☑ |
| 3 | `analyze_scaffolds` | ☑ | ☑ | ☑ |
| 4 | `analyze_telomeres` | ☑ | ☑ | ☑ |
| 5 | `arm_ratio` | ☑ | ☑ | ☑ |
| 6 | `assembly_statistics` | ☑ | ☑ | ☑ |
| 7 | `assess_completeness` | ☑ | ☑ | ☑ |
| 8 | `au_n` | ☑ | ☑ | ☑ |
| 9 | `classify_chromosome_by_arm_ratio` | ☑ | ☑ | ☑ |
| 10 | `compare_assemblies` | ☑ | ☑ | ☑ |
| 11 | `detect_aneuploidy` | ☑ | ☑ | ☑ |
| 12 | `detect_ploidy` | ☑ | ☑ | ☑ |
| 13 | `detect_rearrangements` | ☑ | ☑ | ☑ |
| 14 | `estimate_cell_divisions_from_telomere_length` | ☑ | ☑ | ☑ |
| 15 | `estimate_completeness_from_kmers` | ☑ | ☑ | ☑ |
| 16 | `estimate_telomere_length_from_ts_ratio` | ☑ | ☑ | ☑ |
| 17 | `extract_contigs` | ☑ | ☑ | ☑ |
| 18 | `filter_by_length` | ☑ | ☑ | ☑ |
| 19 | `find_gaps` | ☑ | ☑ | ☑ |
| 20 | `find_heterochromatin_regions` | ☑ | ☑ | ☑ |
| 21 | `find_marker_hits` | ☑ | ☑ | ☑ |
| 22 | `find_repetitive_regions` | ☑ | ☑ | ☑ |
| 23 | `find_suspicious_regions` | ☑ | ☑ | ☑ |
| 24 | `find_syntenic_blocks_assemblies` | ☑ | ☑ | ☑ |
| 25 | `find_synteny_blocks` | ☑ | ☑ | ☑ |
| 26 | `find_tandem_repeats` | ☑ | ☑ | ☑ |
| 27 | `gap_distribution` | ☑ | ☑ | ☑ |
| 28 | `identify_whole_chromosome_aneuploidy` | ☑ | ☑ | ☑ |
| 29 | `length_distribution` | ☑ | ☑ | ☑ |
| 30 | `local_quality` | ☑ | ☑ | ☑ |
| 31 | `nx_curve` | ☑ | ☑ | ☑ |
| 32 | `nx_statistics` | ☑ | ☑ | ☑ |
| 33 | `predict_g_bands` | ☑ | ☑ | ☑ |
| 34 | `repeat_content` | ☑ | ☑ | ☑ |
| 35 | `sort_by_length` | ☑ | ☑ | ☑ |
| 36 | `window_masker_thresholds` | ☑ | ☑ | ☑ |
| 37 | `align_protein_to_window` | ☑ | ☑ | ☑ |
| 38 | `classify_profile_domain_rows` | ☑ | ☑ | ☑ |
| 39 | `find_orf_segments` | ☑ | ☑ | ☑ |
| 40 | `format_agp` | ☑ | ☑ | ☑ |
| 41 | `format_delta` | ☑ | ☑ | ☑ |
| 42 | `genomescope_mixture_coefficients` | ☑ | ☑ | ☑ |
| 37 | `analyze_reference_alignments` | ☑ | ☑ | ☑ |
| 44 | `find_reference_alignments` | ☑ | ☑ | ☑ |
| 45 | `parse_busco_score_cutoffs` | ☑ | ☑ | ☑ |
| 46 | `parse_busco_length_cutoffs` | ☑ | ☑ | ☑ |
| 47 | `agp_component_type_of` | ☑ | ☑ | ☑ |
| 48 | `windowmasker_counts` | ☑ | ☑ | ☑ |
| 49 | `convert_windowmasker_counts` | ☑ | ☑ | ☑ |
| 50 | `show_snps_assemblies` | ☑ | ☑ | ☑ |
| 51 | `promer_align_assemblies` | ☑ | ☑ | ☑ |
| 52 | `promer_clusters_assemblies` | ☑ | ☑ | ☑ |
| 53 | `promer_anchors_assemblies` | ☑ | ☑ | ☑ |
| 54 | `promer_prepro` | ☑ | ☑ | ☑ |
| 55 | `show_coords` | ☑ | ☑ | ☑ |
| 56 | `show_aligns` | ☑ | ☑ | ☑ |
| 57 | `assess_busco_genome_completeness` | ☑ | ☑ | ☑ |
| 58 | `assess_profile_completeness` | ☑ | ☑ | ☑ |
| 59 | `assess_protein_completeness` | ☑ | ☑ | ☑ |
| 60 | `assess_spliced_protein_completeness` | ☑ | ☑ | ☑ |
| 61 | `compare_assemblies_minhash` | ☑ | ☑ | ☑ |
| 62 | `delta_filter_alignments` | ☑ | ☑ | ☑ |
| 63 | `dnadiff_assemblies` | ☑ | ☑ | ☑ |
| 64 | `evaluate_assembly_reference` | ☑ | ☑ | ☑ |
| 65 | `find_protein_marker_hits` | ☑ | ☑ | ☑ |
| 66 | `find_spliced_protein_hits` | ☑ | ☑ | ☑ |
| 67 | `fit_genomescope_model` | ☑ | ☑ | ☑ |
| 68 | `map_miniprot_protein` | ☑ | ☑ | ☑ |
| 69 | `nucmer_align_assemblies` | ☑ | ☑ | ☑ |
| 70 | `show_tiling` | ☑ | ☑ | ☑ |
| 71 | `estimate_ploidy_from_segmented_depth` | ☑ | ☑ | ☑ |
| 72 | `calculate_bin_gc_content` | ☑ | ☑ | ☑ |
| 73 | `find_interstitial_telomeric_repeats` | ☑ | ☑ | ☑ |
| 74 | `find_centromere_candidates` | ☑ | ☑ | ☑ |
| 75 | `detect_alpha_satellite` | ☑ | ☑ | ☑ |
| 76 | `find_cenp_b_boxes` | ☑ | ☑ | ☑ |
| 77 | `decompose_alpha_satellite` | ☑ | ☑ | ☑ |
| 78 | `detect_higher_order_repeat` | ☑ | ☑ | ☑ |
| 79 | `annotate_higher_order_repeats` | ☑ | ☑ | ☑ |
| 80 | `find_higher_order_repeat_copies` | ☑ | ☑ | ☑ |
| 81 | `assign_suprachromosomal_family` | ☑ | ☑ | ☑ |
| 82 | `find_collinear_blocks` | ☑ | ☑ | ☑ |
| 83 | `find_collinear_blocks_within_genome` | ☑ | ☑ | ☑ |
| 84 | `align_collinear_blocks` | ☑ | ☑ | ☑ |
| 85 | `find_tandem_pairs` | ☑ | ☑ | ☑ |
| 86 | `assess_busco_proteins_completeness` | ☑ | ☑ | ☑ |
| 87 | `identify_arm_level_aneuploidy` | ☑ | ☑ | ☑ |

### Metagenomics (Seqeron.Mcp.Metagenomics) — 45 tools

| # | tool | B | T | D |
|---:|---|:--:|:--:|:--:|
| 1 | `accessory_genes` | ☑ | ☑ | ☑ |
| 2 | `align_gene_sequences` | ☑ | ☑ | ☑ |
| 3 | `alpha_diversity` | ☑ | ☑ | ☑ |
| 4 | `beta_diversity` | ☑ | ☑ | ☑ |
| 5 | `bin_contigs` | ☑ | ☑ | ☑ |
| 6 | `binomial_mixture_estimate` | ☑ | ☑ | ☑ |
| 7 | `build_bracken_distribution` | ☑ | ☑ | ☑ |
| 8 | `build_kmer_database` | ☑ | ☑ | ☑ |
| 9 | `chao_pan_genome_size` | ☑ | ☑ | ☑ |
| 10 | `classify_reads` | ☑ | ☑ | ☑ |
| 11 | `cluster_genes` | ☑ | ☑ | ☑ |
| 12 | `construct_pangenome` | ☑ | ☑ | ☑ |
| 13 | `core_gene_clusters` | ☑ | ☑ | ☑ |
| 14 | `core_genome_alignment` | ☑ | ☑ | ☑ |
| 15 | `cut_up_contigs` | ☑ | ☑ | ☑ |
| 16 | `differential_abundance` | ☑ | ☑ | ☑ |
| 17 | `differential_abundance_aldex2` | ☑ | ☑ | ☑ |
| 18 | `estimate_bin_quality` | ☑ | ☑ | ☑ |
| 19 | `estimate_bracken_abundance` | ☑ | ☑ | ☑ |
| 20 | `find_amr_elements` | ☑ | ☑ | ☑ |
| 21 | `find_genome_specific_genes` | ☑ | ☑ | ☑ |
| 22 | `find_length_biased_pathway_enrichment` | ☑ | ☑ | ☑ |
| 23 | `find_pathway_enrichment` | ☑ | ☑ | ☑ |
| 24 | `find_point_mutations` | ☑ | ☑ | ☑ |
| 25 | `find_point_mutations_in_reads` | ☑ | ☑ | ☑ |
| 26 | `find_resistance_alleles_in_reads` | ☑ | ☑ | ☑ |
| 27 | `find_resistance_genes` | ☑ | ☑ | ☑ |
| 28 | `find_resistance_genes_in_contigs` | ☑ | ☑ | ☑ |
| 29 | `find_resistance_genes_in_reads` | ☑ | ☑ | ☑ |
| 30 | `find_significant_taxa` | ☑ | ☑ | ☑ |
| 31 | `fit_core_new_gene_decay` | ☑ | ☑ | ☑ |
| 32 | `fit_heaps_law` | ☑ | ☑ | ☑ |
| 33 | `fit_pan_genome_power_law` | ☑ | ☑ | ☑ |
| 34 | `functional_diversity` | ☑ | ☑ | ☑ |
| 35 | `gene_presence_absence_matrix` | ☑ | ☑ | ☑ |
| 36 | `genome_fluidity` | ☑ | ☑ | ☑ |
| 37 | `mann_whitney_u` | ☑ | ☑ | ☑ |
| 38 | `merge_cutup_clustering` | ☑ | ☑ | ☑ |
| 39 | `predict_functions` | ☑ | ☑ | ☑ |
| 40 | `run_resfinder` | ☑ | ☑ | ☑ |
| 41 | `run_resfinder_on_reads` | ☑ | ☑ | ☑ |
| 42 | `select_phylogenetic_markers` | ☑ | ☑ | ☑ |
| 43 | `taxonomic_profile` | ☑ | ☑ | ☑ |
| 44 | `tetranucleotide_correlation` | ☑ | ☑ | ☑ |
| 45 | `tetranucleotide_zscores` | ☑ | ☑ | ☑ |

### MolTools (Seqeron.Mcp.MolTools) — 59 tools

| # | tool | B | T | D |
|---:|---|:--:|:--:|:--:|
| 1 | `analyze_oligo` | ☑ | ☑ | ☑ |
| 2 | `blunt_cutters` | ☑ | ☑ | ☑ |
| 3 | `build_codon_table` | ☑ | ☑ | ☑ |
| 4 | `cai_from_organism_table` | ☑ | ☑ | ☑ |
| 5 | `calculate_on_target_doench2014` | ☑ | ☑ | ☑ |
| 6 | `calculate_on_target_rule_set2` | ☑ | ☑ | ☑ |
| 7 | `codon_adaptation_index` | ☑ | ☑ | ☑ |
| 8 | `codon_minmax_profile` | ☑ | ☑ | ☑ |
| 9 | `codon_usage_statistics` | ☑ | ☑ | ☑ |
| 10 | `compare_codon_usage` | ☑ | ☑ | ☑ |
| 11 | `compatible_enzymes` | ☑ | ☑ | ☑ |
| 12 | `count_codons` | ☑ | ☑ | ☑ |
| 13 | `crispr_cfd_specificity_score` | ☑ | ☑ | ☑ |
| 14 | `crispr_mit_specificity_score` | ☑ | ☑ | ☑ |
| 15 | `crispr_specificity_score` | ☑ | ☑ | ☑ |
| 16 | `crispr_system_info` | ☑ | ☑ | ☑ |
| 17 | `design_antisense_probes` | ☑ | ☑ | ☑ |
| 18 | `design_guide_rnas` | ☑ | ☑ | ☑ |
| 19 | `design_molecular_beacon` | ☑ | ☑ | ☑ |
| 20 | `design_primers` | ☑ | ☑ | ☑ |
| 21 | `design_probes` | ☑ | ☑ | ☑ |
| 22 | `design_probes_primer3` | ☑ | ☑ | ☑ |
| 23 | `design_tiling_probes` | ☑ | ☑ | ☑ |
| 24 | `digest_summary` | ☑ | ☑ | ☑ |
| 25 | `effective_number_of_codons` | ☑ | ☑ | ☑ |
| 26 | `enzymes_by_cut_length` | ☑ | ☑ | ☑ |
| 27 | `enzymes_compatible` | ☑ | ☑ | ☑ |
| 28 | `evaluate_guide_rna` | ☑ | ☑ | ☑ |
| 29 | `evaluate_primer` | ☑ | ☑ | ☑ |
| 30 | `find_all_restriction_sites` | ☑ | ☑ | ☑ |
| 31 | `find_conserved_rare_codon_clusters` | ☑ | ☑ | ☑ |
| 32 | `find_off_targets` | ☑ | ☑ | ☑ |
| 33 | `find_pam_sites` | ☑ | ☑ | ☑ |
| 34 | `find_rare_codon_clusters` | ☑ | ☑ | ☑ |
| 35 | `find_rare_codons` | ☑ | ☑ | ☑ |
| 36 | `find_restriction_sites` | ☑ | ☑ | ☑ |
| 37 | `generate_primer_candidates` | ☑ | ☑ | ☑ |
| 38 | `get_enzyme` | ☑ | ☑ | ☑ |
| 39 | `hairpin_potential` | ☑ | ☑ | ☑ |
| 40 | `longest_dinucleotide_repeat` | ☑ | ☑ | ☑ |
| 41 | `longest_homopolymer` | ☑ | ☑ | ☑ |
| 42 | `oligo_concentration_from_absorbance` | ☑ | ☑ | ☑ |
| 43 | `oligo_extinction_coefficient` | ☑ | ☑ | ☑ |
| 44 | `optimize_codons` | ☑ | ☑ | ☑ |
| 45 | `partial_digest` | ☑ | ☑ | ☑ |
| 46 | `primer_dimer` | ☑ | ☑ | ☑ |
| 47 | `primer_melting_temperature` | ☑ | ☑ | ☑ |
| 48 | `primer_melting_temperature_salt` | ☑ | ☑ | ☑ |
| 49 | `reduce_secondary_structure` | ☑ | ☑ | ☑ |
| 50 | `remove_restriction_sites` | ☑ | ☑ | ☑ |
| 51 | `restriction_digest` | ☑ | ☑ | ☑ |
| 52 | `restriction_map` | ☑ | ☑ | ☑ |
| 53 | `rscu` | ☑ | ☑ | ☑ |
| 54 | `sticky_cutters` | ☑ | ☑ | ☑ |
| 55 | `three_prime_stability` | ☑ | ☑ | ☑ |
| 56 | `validate_probe` | ☑ | ☑ | ☑ |
| 57 | `find_pattern_occurrences` | ☑ | ☑ | ☑ |
| 58 | `find_sites_custom_enzyme` | ☑ | ☑ | ☑ |
| 59 | `restriction_digest_custom_enzyme` | ☑ | ☑ | ☑ |

### Phylogenetics (Seqeron.Mcp.Phylogenetics) — 18 tools

| # | tool | B | T | D |
|---:|---|:--:|:--:|:--:|
| 1 | `bootstrap_support` | ☑ | ☑ | ☑ |
| 2 | `build_phylogenetic_tree` | ☑ | ☑ | ☑ |
| 3 | `build_tree_from_matrix` | ☑ | ☑ | ☑ |
| 4 | `consensus_tree` | ☑ | ☑ | ☑ |
| 5 | `distance_matrix` | ☑ | ☑ | ☑ |
| 6 | `mrca` | ☑ | ☑ | ☑ |
| 7 | `node_depths` | ☑ | ☑ | ☑ |
| 8 | `pairwise_distance` | ☑ | ☑ | ☑ |
| 9 | `parse_newick` | ☑ | ☑ | ☑ |
| 10 | `patristic_distance` | ☑ | ☑ | ☑ |
| 11 | `robinson_foulds_distance` | ☑ | ☑ | ☑ |
| 12 | `to_newick` | ☑ | ☑ | ☑ |
| 13 | `transfer_bootstrap_statistics` | ☑ | ☑ | ☑ |
| 14 | `transfer_bootstrap_support` | ☑ | ☑ | ☑ |
| 15 | `tree_depth` | ☑ | ☑ | ☑ |
| 16 | `tree_leaves` | ☑ | ☑ | ☑ |
| 17 | `tree_length` | ☑ | ☑ | ☑ |
| 18 | `unrooted_robinson_foulds_distance` | ☑ | ☑ | ☑ |

### Population (Seqeron.Mcp.Population) — 37 tools

| # | tool | B | T | D |
|---:|---|:--:|:--:|:--:|
| 1 | `allele_frequencies` | ☑ | ☑ | ☑ |
| 2 | `diversity_statistics` | ☑ | ☑ | ☑ |
| 3 | `ehh` | ☑ | ☑ | ☑ |
| 4 | `ehh_decay` | ☑ | ☑ | ☑ |
| 5 | `estimate_ancestry` | ☑ | ☑ | ☑ |
| 6 | `estimate_ancestry_unsupervised` | ☑ | ☑ | ☑ |
| 7 | `f_statistics` | ☑ | ☑ | ☑ |
| 8 | `filter_variants_by_maf` | ☑ | ☑ | ☑ |
| 9 | `fst` | ☑ | ☑ | ☑ |
| 10 | `haplotype_blocks` | ☑ | ☑ | ☑ |
| 11 | `hardy_weinberg_multiallelic_test` | ☑ | ☑ | ☑ |
| 12 | `hardy_weinberg_test` | ☑ | ☑ | ☑ |
| 13 | `hardy_weinberg_x_test` | ☑ | ☑ | ☑ |
| 14 | `ihh12_from_haplotypes` | ☑ | ☑ | ☑ |
| 15 | `ihs_from_haplotypes` | ☑ | ☑ | ☑ |
| 16 | `ihs_unphased` | ☑ | ☑ | ☑ |
| 17 | `inbreeding_from_roh` | ☑ | ☑ | ☑ |
| 18 | `integrated_haplotype_score` | ☑ | ☑ | ☑ |
| 19 | `linkage_disequilibrium` | ☑ | ☑ | ☑ |
| 20 | `minor_allele_frequency` | ☑ | ☑ | ☑ |
| 21 | `multiallelic_allele_frequencies` | ☑ | ☑ | ☑ |
| 22 | `multiallelic_minor_allele_frequency` | ☑ | ☑ | ☑ |
| 23 | `nei_gst` | ☑ | ☑ | ☑ |
| 24 | `nsl_from_haplotypes` | ☑ | ☑ | ☑ |
| 25 | `nucleotide_diversity` | ☑ | ☑ | ☑ |
| 26 | `observed_heterozygosity` | ☑ | ☑ | ☑ |
| 27 | `pairwise_fst` | ☑ | ☑ | ☑ |
| 28 | `rehh_cross_population` | ☑ | ☑ | ☑ |
| 29 | `rehh_scan` | ☑ | ☑ | ☑ |
| 30 | `runs_of_homozygosity` | ☑ | ☑ | ☑ |
| 31 | `scan_ihs_windows` | ☑ | ☑ | ☑ |
| 32 | `scan_selection_signals` | ☑ | ☑ | ☑ |
| 33 | `standardize_ihs` | ☑ | ☑ | ☑ |
| 34 | `tajimas_d` | ☑ | ☑ | ☑ |
| 35 | `wattersons_theta` | ☑ | ☑ | ☑ |
| 36 | `weir_cockerham_fst` | ☑ | ☑ | ☑ |
| 37 | `xpehh_scan` | ☑ | ☑ | ☑ |

## Planned (not started, 2026-11-10) — oncology and the neoantigen vaccine pipeline

The totals above are unchanged: they describe the finished campaign. Planned additions, owner decision of 2026-11-10 (see
`ALGORITHMS_ROADMAP.md`, section "Neoantigen mRNA vaccine pipeline", and `docs/Validation/review-2026-09/README.md`, batches B27–B34):

| Planned | What | Unit |
|---|---|---|
| New server `Seqeron.Mcp.Oncology` | Tools over the existing `OncologyAnalyzer`, `ImmuneAnalyzer`, `MhcflurryAffinityPredictor` (none is exposed today) | MCP-ONCO-001 |
| Coverage audit | A tool, or a recorded reason, for every present or partial item of the gap document (name search suggests no tool for the RNA partition function, the SAM parser, `ReportGenerator`) | MCP-GAP-001 |
| Workspace and jobs | Handles instead of inline data, long jobs, provenance per call | MCP-WORKSPACE-001 |
| Tools of each new algorithm | Part of that unit's Definition of Done in B27–B33 | per unit |
| Route for the LLM | Skill `seqeron-vaccine` and MCP prompts, human confirmation points | MCP-VACCINE-FLOW-001 |

The ledger rows are added when the tools exist.
