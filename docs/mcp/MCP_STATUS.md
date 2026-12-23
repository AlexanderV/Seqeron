# MCP Completion — Source of Truth & Campaign Ledger

> Reality-based ledger of the 853 MCP tools across 22 servers. Campaign COMPLETE (2026-07-01):
> every tool has a gold-standard binding (`[McpServerTool(Name/Title/ReadOnly)]` + `[Description]`,
> structured record, input validation, real `Seqeron.Genomics` delegation), a Schema+Binding NUnit
> test, and `{tool}.md` + `{tool}.mcp.json` docs. Supersedes `docs/mcp-plan.md` / `docs/mcp-checklist.md` (v4).

## Roll-up

| Metric | Done | Total |
|---|---:|---:|
| Gold-standard binding | 853 | 853 |
| Schema+Binding tests | 853 | 853 |
| Docs (.md + .mcp.json) | 853 | 853 |

## Per-server summary

| Server | Project | Tools | B | T | D | Status |
|---|---|---:|:--:|:--:|:--:|---|
| Core | SuffixTree.Mcp.Core | 18 | 18/18 | 18/18 | 18/18 | ✅ done |
| Sequence | Seqeron.Mcp.Sequence | 35 | 35/35 | 35/35 | 35/35 | ✅ done |
| Parsers | Seqeron.Mcp.Parsers | 41 | 41/41 | 41/41 | 41/41 | ✅ done |
| Alignment | Seqeron.Mcp.Alignment | 130 | 130/130 | 130/130 | 130/130 | ✅ done |
| Analysis | Seqeron.Mcp.Analysis | 169 | 169/169 | 169/169 | 169/169 | ✅ done |
| Annotation | Seqeron.Mcp.Annotation | 131 | 131/131 | 131/131 | 131/131 | ✅ done |
| Chromosome | Seqeron.Mcp.Chromosome | 70 | 70/70 | 70/70 | 70/70 | ✅ done |
| Metagenomics | Seqeron.Mcp.Metagenomics | 19 | 19/19 | 19/19 | 19/19 | ✅ done |
| MolTools | Seqeron.Mcp.MolTools | 48 | 48/48 | 48/48 | 48/48 | ✅ done |
| Phylogenetics | Seqeron.Mcp.Phylogenetics | 13 | 13/13 | 13/13 | 13/13 | ✅ done |
| Population | Seqeron.Mcp.Population | 18 | 18/18 | 18/18 | 18/18 | ✅ done |
| OligoThermodynamics | Seqeron.Mcp.OligoThermodynamics | 11 | 11/11 | 11/11 | 11/11 | ✅ done |
| OverrepresentedWords | Seqeron.Mcp.OverrepresentedWords | 3 | 3/3 | 3/3 | 3/3 | ✅ done |
| EmbossOpenReadingFrames | Seqeron.Mcp.EmbossOpenReadingFrames | 5 | 5/5 | 5/5 | 5/5 | ✅ done |
| EmbossMotifs | Seqeron.Mcp.EmbossMotifs | 19 | 19/19 | 19/19 | 19/19 | ✅ done |
| EmbossPairwiseAlignment | Seqeron.Mcp.EmbossPairwiseAlignment | 27 | 27/27 | 27/27 | 27/27 | ✅ done |
| EmbossRepeats | Seqeron.Mcp.EmbossRepeats | 9 | 9/9 | 9/9 | 9/9 | ✅ done |
| EmbossFeatureTools | Seqeron.Mcp.EmbossFeatureTools | 10 | 10/10 | 10/10 | 10/10 | ✅ done |
| EmbossSequenceFormats | Seqeron.Mcp.EmbossSequenceFormats | 47 | 47/47 | 47/47 | 47/47 | ✅ done |
| AlignmentConsensus | Seqeron.Mcp.AlignmentConsensus | 1 | 1/1 | 1/1 | 1/1 | ✅ done |
| Last | Seqeron.Mcp.Last | 3 | 3/3 | 3/3 | 3/3 | ✅ done |
| MultipleAlignment | Seqeron.Mcp.MultipleAlignment | 26 | 26/26 | 26/26 | 26/26 | ✅ done |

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

### Parsers (Seqeron.Mcp.Parsers) — 41 tools

| # | tool | B | T | D |
|---:|---|:--:|:--:|:--:|
| 1 | `bed_filter` | ☑ | ☑ | ☑ |
| 2 | `bed_intersect` | ☑ | ☑ | ☑ |
| 3 | `bed_merge` | ☑ | ☑ | ☑ |
| 4 | `bed_parse` | ☑ | ☑ | ☑ |
| 5 | `embl_features` | ☑ | ☑ | ☑ |
| 6 | `embl_parse` | ☑ | ☑ | ☑ |
| 7 | `embl_statistics` | ☑ | ☑ | ☑ |
| 8 | `fasta_format` | ☑ | ☑ | ☑ |
| 9 | `fasta_parse` | ☑ | ☑ | ☑ |
| 10 | `fasta_write` | ☑ | ☑ | ☑ |
| 11 | `fastq_detect_encoding` | ☑ | ☑ | ☑ |
| 12 | `fastq_encode_quality` | ☑ | ☑ | ☑ |
| 13 | `fastq_error_to_phred` | ☑ | ☑ | ☑ |
| 14 | `fastq_filter` | ☑ | ☑ | ☑ |
| 15 | `fastq_format` | ☑ | ☑ | ☑ |
| 16 | `fastq_parse` | ☑ | ☑ | ☑ |
| 17 | `fastq_phred_to_error` | ☑ | ☑ | ☑ |
| 18 | `fastq_statistics` | ☑ | ☑ | ☑ |
| 19 | `fastq_trim_adapter` | ☑ | ☑ | ☑ |
| 20 | `fastq_trim_quality` | ☑ | ☑ | ☑ |
| 21 | `fastq_write` | ☑ | ☑ | ☑ |
| 22 | `genbank_extract_sequence` | ☑ | ☑ | ☑ |
| 23 | `genbank_features` | ☑ | ☑ | ☑ |
| 24 | `genbank_parse` | ☑ | ☑ | ☑ |
| 25 | `genbank_parse_location` | ☑ | ☑ | ☑ |
| 26 | `genbank_statistics` | ☑ | ☑ | ☑ |
| 27 | `gff_filter` | ☑ | ☑ | ☑ |
| 28 | `gff_parse` | ☑ | ☑ | ☑ |
| 29 | `gff_statistics` | ☑ | ☑ | ☑ |
| 30 | `vcf_classify` | ☑ | ☑ | ☑ |
| 31 | `vcf_filter` | ☑ | ☑ | ☑ |
| 32 | `vcf_has_flag` | ☑ | ☑ | ☑ |
| 33 | `vcf_is_het` | ☑ | ☑ | ☑ |
| 34 | `vcf_is_hom_alt` | ☑ | ☑ | ☑ |
| 35 | `vcf_is_hom_ref` | ☑ | ☑ | ☑ |
| 36 | `vcf_is_indel` | ☑ | ☑ | ☑ |
| 37 | `vcf_is_snp` | ☑ | ☑ | ☑ |
| 38 | `vcf_parse` | ☑ | ☑ | ☑ |
| 39 | `vcf_statistics` | ☑ | ☑ | ☑ |
| 40 | `vcf_variant_length` | ☑ | ☑ | ☑ |
| 41 | `vcf_write` | ☑ | ☑ | ☑ |

### Alignment (Seqeron.Mcp.Alignment) — 130 tools

| # | tool | B | T | D |
|---:|---|:--:|:--:|:--:|
| 1 | `align_gap_profile` | ☑ | ☑ | ☑ |
| 2 | `align_read` | ☑ | ☑ | ☑ |
| 3 | `align_read_pair` | ☑ | ☑ | ☑ |
| 4 | `alignment_counts` | ☑ | ☑ | ☑ |
| 5 | `alignment_operation` | ☑ | ☑ | ☑ |
| 6 | `alignment_statistics` | ☑ | ☑ | ☑ |
| 7 | `assemble_de_bruijn` | ☑ | ☑ | ☑ |
| 8 | `assemble_de_bruijn_multik` | ☑ | ☑ | ☑ |
| 9 | `assemble_de_bruijn_spades` | ☑ | ☑ | ☑ |
| 10 | `assemble_idba_ud` | ☑ | ☑ | ☑ |
| 11 | `assemble_olc` | ☑ | ☑ | ☑ |
| 12 | `assemble_string_graph` | ☑ | ☑ | ☑ |
| 13 | `assembly_stats` | ☑ | ☑ | ☑ |
| 14 | `banded_align` | ☑ | ☑ | ☑ |
| 15 | `blast_evalue` | ☑ | ☑ | ☑ |
| 16 | `blast_karlin_p_to_e` | ☑ | ☑ | ☑ |
| 17 | `bowtie_mapq2` | ☑ | ☑ | ☑ |
| 18 | `bowtie_min_score` | ☑ | ☑ | ☑ |
| 19 | `build_de_bruijn_graph` | ☑ | ☑ | ☑ |
| 20 | `build_scaffold_links` | ☑ | ☑ | ☑ |
| 21 | `build_scaffold_links_from_pairs` | ☑ | ☑ | ☑ |
| 22 | `bundle_mate_edges` | ☑ | ☑ | ☑ |
| 23 | `calculate_coverage` | ☑ | ☑ | ☑ |
| 24 | `clean_string_graph` | ☑ | ☑ | ☑ |
| 25 | `codon_aligner` | ☑ | ☑ | ☑ |
| 26 | `compute_consensus` | ☑ | ☑ | ☑ |
| 27 | `count_qmers` | ☑ | ☑ | ☑ |
| 28 | `damerau_alignment` | ☑ | ☑ | ☑ |
| 29 | `damerau_levenshtein_distance` | ☑ | ☑ | ☑ |
| 30 | `dual_affine_align` | ☑ | ☑ | ☑ |
| 31 | `edit_alignment` | ☑ | ☑ | ☑ |
| 32 | `error_correct_reads` | ☑ | ☑ | ☑ |
| 33 | `error_correct_reads_quake` | ☑ | ☑ | ☑ |
| 34 | `estimate_gap_size` | ☑ | ☑ | ☑ |
| 35 | `estimate_insert_size` | ☑ | ☑ | ☑ |
| 36 | `estimate_kmer_cutoff` | ☑ | ☑ | ☑ |
| 37 | `estimate_quake_cutoff` | ☑ | ☑ | ☑ |
| 38 | `find_adapter_match` | ☑ | ☑ | ☑ |
| 39 | `find_all_overlaps` | ☑ | ☑ | ☑ |
| 40 | `find_all_overlaps_gapped` | ☑ | ☑ | ☑ |
| 41 | `find_best_match` | ☑ | ☑ | ☑ |
| 42 | `find_edit_end_positions` | ☑ | ☑ | ☑ |
| 43 | `find_maximal_non_branching_paths` | ☑ | ☑ | ☑ |
| 44 | `find_overlap` | ☑ | ☑ | ☑ |
| 45 | `find_overlap_gapped` | ☑ | ☑ | ☑ |
| 46 | `find_overlaps_fm_index` | ☑ | ☑ | ☑ |
| 47 | `find_with_edits` | ☑ | ☑ | ☑ |
| 48 | `find_with_mismatches` | ☑ | ☑ | ☑ |
| 49 | `fit_spades_coverage_model` | ☑ | ☑ | ☑ |
| 50 | `format_alignment` | ☑ | ☑ | ☑ |
| 51 | `frequent_kmers_with_mismatches` | ☑ | ☑ | ☑ |
| 52 | `frequent_kmers_with_mismatches_and_revcomp` | ☑ | ☑ | ☑ |
| 53 | `gap_observation_std_dev` | ☑ | ☑ | ☑ |
| 54 | `general_gap_align` | ☑ | ☑ | ☑ |
| 55 | `global_align` | ☑ | ☑ | ☑ |
| 56 | `global_align_affine` | ☑ | ☑ | ☑ |
| 57 | `global_align_co_optimal` | ☑ | ☑ | ☑ |
| 58 | `kmer_multiplicity_histogram` | ☑ | ☑ | ☑ |
| 59 | `ksw2_extend` | ☑ | ☑ | ☑ |
| 60 | `local_align` | ☑ | ☑ | ☑ |
| 61 | `local_align_affine` | ☑ | ☑ | ☑ |
| 62 | `local_align_co_optimal` | ☑ | ☑ | ☑ |
| 63 | `local_align_top_n` | ☑ | ☑ | ☑ |
| 64 | `local_align_zscore` | ☑ | ☑ | ☑ |
| 65 | `mafft_command` | ☑ | ☑ | ☑ |
| 66 | `mate_edge_length` | ☑ | ☑ | ☑ |
| 67 | `merge_contigs` | ☑ | ☑ | ☑ |
| 68 | `merge_sequences` | ☑ | ☑ | ☑ |
| 69 | `minimap2_chains` | ☑ | ☑ | ☑ |
| 70 | `minimap2_map` | ☑ | ☑ | ☑ |
| 71 | `multiple_align` | ☑ | ☑ | ☑ |
| 72 | `multiple_align_anchored` | ☑ | ☑ | ☑ |
| 73 | `multiple_align_exact` | ☑ | ☑ | ☑ |
| 74 | `multiple_align_mafft` | ☑ | ☑ | ☑ |
| 75 | `multiple_align_muscle` | ☑ | ☑ | ☑ |
| 76 | `multiple_seq_alignment` | ☑ | ☑ | ☑ |
| 77 | `muscle_msa_command` | ☑ | ☑ | ☑ |
| 78 | `nextseq_trim_index` | ☑ | ☑ | ☑ |
| 79 | `pairwise_aligner` | ☑ | ☑ | ☑ |
| 80 | `parasail_score` | ☑ | ☑ | ☑ |
| 81 | `parse_big_alignment` | ☑ | ☑ | ☑ |
| 82 | `parse_coordinate_alignment` | ☑ | ☑ | ☑ |
| 83 | `place_read_pairs` | ☑ | ☑ | ☑ |
| 84 | `poly_a_trim_index` | ☑ | ☑ | ☑ |
| 85 | `process_sga_string_graph` | ☑ | ☑ | ☑ |
| 86 | `protein_local_align` | ☑ | ☑ | ☑ |
| 87 | `quality_trim_index` | ☑ | ☑ | ☑ |
| 88 | `quality_trim_reads` | ☑ | ☑ | ☑ |
| 89 | `resolve_repeats_with_long_reads` | ☑ | ☑ | ☑ |
| 90 | `resolve_repeats_with_read_pairs` | ☑ | ☑ | ☑ |
| 91 | `scaffold_contigs` | ☑ | ☑ | ☑ |
| 92 | `semi_global_align` | ☑ | ☑ | ☑ |
| 93 | `semi_global_align_affine` | ☑ | ☑ | ☑ |
| 94 | `sequence_identity` | ☑ | ☑ | ☑ |
| 95 | `spoa_command` | ☑ | ☑ | ☑ |
| 96 | `string_graph_stats` | ☑ | ☑ | ☑ |
| 97 | `sum_of_pairs_score` | ☑ | ☑ | ☑ |
| 98 | `transitive_reduce_links` | ☑ | ☑ | ☑ |
| 99 | `transitive_reduce_string_graph` | ☑ | ☑ | ☑ |
| 100 | `trim_adapters` | ☑ | ☑ | ☑ |
| 101 | `write_big_alignment` | ☑ | ☑ | ☑ |
| 102 | `write_coordinate_alignment` | ☑ | ☑ | ☑ |
| 103 | `contrafold_predict` | ☑ | ☑ | ☑ |
| 104 | `process_sga_asqg` | ☑ | ☑ | ☑ |
| 105 | `correct_reads_bayes_hammer` | ☑ | ☑ | ☑ |
| 106 | `blastp_significance` | ☑ | ☑ | ☑ |
| 107 | `tblastn_sum_statistics` | ☑ | ☑ | ☑ |
| 108 | `fasta_shuffle_significance` | ☑ | ☑ | ☑ |
| 109 | `abyss_contiguity_stats` | ☑ | ☑ | ☑ |
| 110 | `abyss_distance_est` | ☑ | ☑ | ☑ |
| 111 | `abyss_filter_graph` | ☑ | ☑ | ☑ |
| 112 | `abyss_fixmate` | ☑ | ☑ | ☑ |
| 113 | `abyss_merge_paths` | ☑ | ☑ | ☑ |
| 114 | `abyss_path_consensus` | ☑ | ☑ | ☑ |
| 115 | `abyss_path_overlap` | ☑ | ☑ | ☑ |
| 116 | `abyss_pop_bubbles` | ☑ | ☑ | ☑ |
| 117 | `abyss_scaffold` | ☑ | ☑ | ☑ |
| 118 | `align_read_multi` | ☑ | ☑ | ☑ |
| 119 | `assemble_sga_asqg` | ☑ | ☑ | ☑ |
| 120 | `estimate_spades_distances` | ☑ | ☑ | ☑ |
| 121 | `estimate_spades_pair_info` | ☑ | ☑ | ☑ |
| 122 | `estimate_spades_paths` | ☑ | ☑ | ☑ |
| 123 | `parse_alignment_text` | ☑ | ☑ | ☑ |
| 124 | `sga_filter_reads` | ☑ | ☑ | ☑ |
| 125 | `sspace_scaffold` | ☑ | ☑ | ☑ |
| 126 | `trim_read_pairs` | ☑ | ☑ | ☑ |
| 127 | `parasail_align` | ☑ | ☑ | ☑ |
| 128 | `parasail_aligner_command` | ☑ | ☑ | ☑ |
| 129 | `parasail_ssw` | ☑ | ☑ | ☑ |
| 130 | `parasail_stats_command` | ☑ | ☑ | ☑ |

### OligoThermodynamics (Seqeron.Mcp.OligoThermodynamics) — 11 tools

| # | tool | B | T | D |
|---:|---|:--:|:--:|:--:|
| 1 | `analyze_oligo` | ☑ | ☑ | ☑ |
| 2 | `design_antisense_probes` | ☑ | ☑ | ☑ |
| 3 | `design_molecular_beacon` | ☑ | ☑ | ☑ |
| 4 | `design_primers` | ☑ | ☑ | ☑ |
| 5 | `design_probes` | ☑ | ☑ | ☑ |
| 6 | `design_probes_primer3` | ☑ | ☑ | ☑ |
| 7 | `design_tiling_probes` | ☑ | ☑ | ☑ |
| 8 | `evaluate_primer` | ☑ | ☑ | ☑ |
| 9 | `generate_primer_candidates` | ☑ | ☑ | ☑ |
| 10 | `primer_dimer` | ☑ | ☑ | ☑ |
| 11 | `validate_probe` | ☑ | ☑ | ☑ |

### OverrepresentedWords (Seqeron.Mcp.OverrepresentedWords) — 3 tools

| # | tool | B | T | D |
|---:|---|:--:|:--:|:--:|
| 1 | `dyad_analysis` | ☑ | ☑ | ☑ |
| 2 | `oligo_analysis` | ☑ | ☑ | ☑ |
| 3 | `shared_motifs_significance` | ☑ | ☑ | ☑ |

### EmbossSequenceFormats (Seqeron.Mcp.EmbossSequenceFormats) — 47 tools

| # | tool | B | T | D |
|---:|---|:--:|:--:|:--:|
| 1 | `cutseq` | ☑ | ☑ | ☑ |
| 2 | `dbtell` | ☑ | ☑ | ☑ |
| 3 | `degapseq` | ☑ | ☑ | ☑ |
| 4 | `descseq` | ☑ | ☑ | ☑ |
| 5 | `drfinddata` | ☑ | ☑ | ☑ |
| 6 | `emboss_retrieval_command` | ☑ | ☑ | ☑ |
| 7 | `entret` | ☑ | ☑ | ☑ |
| 8 | `extractalign` | ☑ | ☑ | ☑ |
| 9 | `extractseq` | ☑ | ☑ | ☑ |
| 10 | `infoseq` | ☑ | ☑ | ☑ |
| 11 | `listor` | ☑ | ☑ | ☑ |
| 12 | `makenucseq` | ☑ | ☑ | ☑ |
| 13 | `makeprotseq` | ☑ | ☑ | ☑ |
| 14 | `maskambignuc` | ☑ | ☑ | ☑ |
| 15 | `maskambigprot` | ☑ | ☑ | ☑ |
| 16 | `maskseq` | ☑ | ☑ | ☑ |
| 17 | `msbar` | ☑ | ☑ | ☑ |
| 18 | `newseq` | ☑ | ☑ | ☑ |
| 19 | `noreturn` | ☑ | ☑ | ☑ |
| 20 | `nospace` | ☑ | ☑ | ☑ |
| 21 | `notab` | ☑ | ☑ | ☑ |
| 22 | `notseq` | ☑ | ☑ | ☑ |
| 23 | `nthseq` | ☑ | ☑ | ☑ |
| 24 | `nthseqset` | ☑ | ☑ | ☑ |
| 25 | `pasteseq` | ☑ | ☑ | ☑ |
| 26 | `prettyseq` | ☑ | ☑ | ☑ |
| 27 | `revseq` | ☑ | ☑ | ☑ |
| 28 | `seqcount` | ☑ | ☑ | ☑ |
| 29 | `seqret` | ☑ | ☑ | ☑ |
| 30 | `seqretsetall` | ☑ | ☑ | ☑ |
| 31 | `seqretsplit` | ☑ | ☑ | ☑ |
| 32 | `seqxref` | ☑ | ☑ | ☑ |
| 33 | `showdb` | ☑ | ☑ | ☑ |
| 34 | `showorf` | ☑ | ☑ | ☑ |
| 35 | `shuffleseq` | ☑ | ☑ | ☑ |
| 36 | `sizeseq` | ☑ | ☑ | ☑ |
| 37 | `skipseq` | ☑ | ☑ | ☑ |
| 38 | `splitsource` | ☑ | ☑ | ☑ |
| 39 | `splitter` | ☑ | ☑ | ☑ |
| 40 | `transeq` | ☑ | ☑ | ☑ |
| 41 | `trimest` | ☑ | ☑ | ☑ |
| 42 | `trimseq` | ☑ | ☑ | ☑ |
| 43 | `trimspace` | ☑ | ☑ | ☑ |
| 44 | `union` | ☑ | ☑ | ☑ |
| 45 | `wordcount` | ☑ | ☑ | ☑ |
| 46 | `write_alignment` | ☑ | ☑ | ☑ |
| 47 | `yank` | ☑ | ☑ | ☑ |

### EmbossFeatureTools (Seqeron.Mcp.EmbossFeatureTools) — 10 tools

| # | tool | B | T | D |
|---:|---|:--:|:--:|:--:|
| 1 | `coderet` | ☑ | ☑ | ☑ |
| 2 | `emboss_feature_command` | ☑ | ☑ | ☑ |
| 3 | `extractfeat` | ☑ | ☑ | ☑ |
| 4 | `featcopy` | ☑ | ☑ | ☑ |
| 5 | `featmerge` | ☑ | ☑ | ☑ |
| 6 | `featreport` | ☑ | ☑ | ☑ |
| 7 | `feattext` | ☑ | ☑ | ☑ |
| 8 | `maskfeat` | ☑ | ☑ | ☑ |
| 9 | `showfeat` | ☑ | ☑ | ☑ |
| 10 | `twofeat` | ☑ | ☑ | ☑ |

### EmbossRepeats (Seqeron.Mcp.EmbossRepeats) — 9 tools

| # | tool | B | T | D |
|---:|---|:--:|:--:|:--:|
| 1 | `dotpath` | ☑ | ☑ | ☑ |
| 2 | `dottup` | ☑ | ☑ | ☑ |
| 3 | `einverted` | ☑ | ☑ | ☑ |
| 4 | `emboss_tandem_command` | ☑ | ☑ | ☑ |
| 5 | `find_tandem_repeats_emboss` | ☑ | ☑ | ☑ |
| 6 | `palindrome` | ☑ | ☑ | ☑ |
| 7 | `polydot` | ☑ | ☑ | ☑ |
| 8 | `seqmatchall` | ☑ | ☑ | ☑ |
| 9 | `wordmatch` | ☑ | ☑ | ☑ |

### EmbossPairwiseAlignment (Seqeron.Mcp.EmbossPairwiseAlignment) — 27 tools

| # | tool | B | T | D |
|---:|---|:--:|:--:|:--:|
| 1 | `aligncopy` | ☑ | ☑ | ☑ |
| 2 | `aligncopypair` | ☑ | ☑ | ☑ |
| 3 | `alignment_distance_matrix` | ☑ | ☑ | ☑ |
| 4 | `cons` | ☑ | ☑ | ☑ |
| 5 | `diffseq` | ☑ | ☑ | ☑ |
| 6 | `dotmatcher` | ☑ | ☑ | ☑ |
| 7 | `emboss_pairwise_command` | ☑ | ☑ | ☑ |
| 8 | `est2genome` | ☑ | ☑ | ☑ |
| 9 | `infoalign` | ☑ | ☑ | ☑ |
| 10 | `matcher_align` | ☑ | ☑ | ☑ |
| 11 | `matcher_program` | ☑ | ☑ | ☑ |
| 12 | `megamerger` | ☑ | ☑ | ☑ |
| 13 | `merger` | ☑ | ☑ | ☑ |
| 14 | `multiple_alignment_statistics` | ☑ | ☑ | ☑ |
| 15 | `needle_align` | ☑ | ☑ | ☑ |
| 16 | `needleall_align` | ☑ | ☑ | ☑ |
| 17 | `plotcon` | ☑ | ☑ | ☑ |
| 18 | `prettyplot` | ☑ | ☑ | ☑ |
| 19 | `profit` | ☑ | ☑ | ☑ |
| 20 | `prophecy` | ☑ | ☑ | ☑ |
| 21 | `prophet` | ☑ | ☑ | ☑ |
| 22 | `showalign` | ☑ | ☑ | ☑ |
| 23 | `stretcher_align` | ☑ | ☑ | ☑ |
| 24 | `supermatcher_align` | ☑ | ☑ | ☑ |
| 25 | `tranalign` | ☑ | ☑ | ☑ |
| 26 | `water_align` | ☑ | ☑ | ☑ |
| 27 | `wordfinder` | ☑ | ☑ | ☑ |

### EmbossMotifs (Seqeron.Mcp.EmbossMotifs) — 19 tools

| # | tool | B | T | D |
|---:|---|:--:|:--:|:--:|
| 1 | `consambig` | ☑ | ☑ | ☑ |
| 2 | `consambig_program` | ☑ | ☑ | ☑ |
| 3 | `dreg` | ☑ | ☑ | ☑ |
| 4 | `emboss_pattern_command` | ☑ | ☑ | ☑ |
| 5 | `emboss_report_file` | ☑ | ☑ | ☑ |
| 6 | `find_known_motifs` | ☑ | ☑ | ☑ |
| 7 | `find_motif` | ☑ | ☑ | ☑ |
| 8 | `find_pattern_hits` | ☑ | ☑ | ☑ |
| 9 | `fuzzpro` | ☑ | ☑ | ☑ |
| 10 | `fuzztran` | ☑ | ☑ | ☑ |
| 11 | `generate_emboss_consensus` | ☑ | ☑ | ☑ |
| 12 | `marscan` | ☑ | ☑ | ☑ |
| 13 | `patmatdb` | ☑ | ☑ | ☑ |
| 14 | `patmatmotifs` | ☑ | ☑ | ☑ |
| 15 | `preg` | ☑ | ☑ | ☑ |
| 16 | `prosextract` | ☑ | ☑ | ☑ |
| 17 | `showseq` | ☑ | ☑ | ☑ |
| 18 | `tfscan` | ☑ | ☑ | ☑ |
| 19 | `vectorstrip` | ☑ | ☑ | ☑ |

### EmbossOpenReadingFrames (Seqeron.Mcp.EmbossOpenReadingFrames) — 5 tools

| # | tool | B | T | D |
|---:|---|:--:|:--:|:--:|
| 1 | `checktrans` | ☑ | ☑ | ☑ |
| 2 | `getorf` | ☑ | ☑ | ☑ |
| 3 | `plotorf` | ☑ | ☑ | ☑ |
| 4 | `sixpack` | ☑ | ☑ | ☑ |
| 5 | `tcode` | ☑ | ☑ | ☑ |

### AlignmentConsensus (Seqeron.Mcp.AlignmentConsensus) — 1 tools

| # | tool | B | T | D |
|---:|---|:--:|:--:|:--:|
| 1 | `generate_decipher_consensus` | ☑ | ☑ | ☑ |

### Last (Seqeron.Mcp.Last) — 3 tools

| # | tool | B | T | D |
|---:|---|:--:|:--:|:--:|
| 1 | `mafft_command_last` | ☑ | ☑ | ☑ |
| 2 | `lastdb` | ☑ | ☑ | ☑ |
| 3 | `lastal` | ☑ | ☑ | ☑ |

### MultipleAlignment (Seqeron.Mcp.MultipleAlignment) — 26 tools

| # | tool | B | T | D |
|---:|---|:--:|:--:|:--:|
| 1 | `clustalw_command` | ☑ | ☑ | ☑ |
| 2 | `clustalw_guide_tree` | ☑ | ☑ | ☑ |
| 3 | `clustalw_pairwise_align` | ☑ | ☑ | ☑ |
| 4 | `clustalw_profile_align` | ☑ | ☑ | ☑ |
| 5 | `clustalw_quick_pairwise_align` | ☑ | ☑ | ☑ |
| 6 | `clustalw_sequences_to_profile` | ☑ | ☑ | ☑ |
| 7 | `emma` | ☑ | ☑ | ☑ |
| 8 | `kalign_command` | ☑ | ☑ | ☑ |
| 9 | `multiple_align_clustalw` | ☑ | ☑ | ☑ |
| 10 | `multiple_align_consistency` | ☑ | ☑ | ☑ |
| 11 | `multiple_align_iterative` | ☑ | ☑ | ☑ |
| 12 | `multiple_align_kalign` | ☑ | ☑ | ☑ |
| 13 | `multiple_align_poa` | ☑ | ☑ | ☑ |
| 14 | `multiple_align_probcons` | ☑ | ☑ | ☑ |
| 15 | `multiple_align_progressive` | ☑ | ☑ | ☑ |
| 16 | `multiple_align_tcoffee` | ☑ | ☑ | ☑ |
| 17 | `poa_command` | ☑ | ☑ | ☑ |
| 18 | `probcons_command` | ☑ | ☑ | ☑ |
| 19 | `tcoffee_blast_msa_library` | ☑ | ☑ | ☑ |
| 20 | `tcoffee_evaluate` | ☑ | ☑ | ☑ |
| 21 | `tcoffee_guide_tree` | ☑ | ☑ | ☑ |
| 22 | `tcoffee_ktup_similarity` | ☑ | ☑ | ☑ |
| 23 | `tcoffee_lalign_top_alignments` | ☑ | ☑ | ☑ |
| 24 | `tcoffee_primary_library` | ☑ | ☑ | ☑ |
| 25 | `tcoffee_slow_pair_align` | ☑ | ☑ | ☑ |
| 26 | `tcoffee_tblastx_library` | ☑ | ☑ | ☑ |

### Analysis (Seqeron.Mcp.Analysis) — 169 tools

| # | tool | B | T | D |
|---:|---|:--:|:--:|:--:|
| 1 | `alignment_summary_info` | ☑ | ☑ | ☑ |
| 2 | `alphabet_pwm_score_pvalue` | ☑ | ☑ | ☑ |
| 3 | `alphabet_pwm_score_thresholds` | ☑ | ☑ | ☑ |
| 4 | `analyze_gc_content` | ☑ | ☑ | ☑ |
| 5 | `analyze_kmers` | ☑ | ☑ | ☑ |
| 6 | `at_skew` | ☑ | ☑ | ☑ |
| 7 | `base_pair_type` | ☑ | ☑ | ☑ |
| 8 | `bulge_loop_energy` | ☑ | ☑ | ☑ |
| 9 | `calculate_ani` | ☑ | ☑ | ☑ |
| 10 | `can_pair` | ☑ | ☑ | ☑ |
| 11 | `chou_fasman_assign` | ☑ | ☑ | ☑ |
| 12 | `codon_frequencies` | ☑ | ☑ | ☑ |
| 13 | `combine_mums` | ☑ | ☑ | ☑ |
| 14 | `compare_genomes` | ☑ | ☑ | ☑ |
| 15 | `compression_ratio` | ☑ | ☑ | ☑ |
| 16 | `count_kmers` | ☑ | ☑ | ☑ |
| 17 | `count_kmers_both_strands` | ☑ | ☑ | ☑ |
| 18 | `create_alphabet_pwm` | ☑ | ☑ | ☑ |
| 19 | `create_pwm` | ☑ | ☑ | ☑ |
| 20 | `cumulative_gc_skew` | ☑ | ☑ | ☑ |
| 21 | `dangling_end_energy` | ☑ | ☑ | ☑ |
| 22 | `delta2blocks` | ☑ | ☑ | ☑ |
| 23 | `delta2maf` | ☑ | ☑ | ☑ |
| 24 | `delta_filter` | ☑ | ☑ | ☑ |
| 25 | `detect_pseudoknots` | ☑ | ☑ | ☑ |
| 26 | `detect_rearrangements` | ☑ | ☑ | ☑ |
| 27 | `dinucleotide_frequencies` | ☑ | ☑ | ☑ |
| 28 | `dinucleotide_ratios` | ☑ | ☑ | ☑ |
| 29 | `discover_motifs` | ☑ | ☑ | ☑ |
| 30 | `disorder_propensity` | ☑ | ☑ | ☑ |
| 31 | `dnadiff` | ☑ | ☑ | ☑ |
| 32 | `dust_score` | ☑ | ☑ | ☑ |
| 33 | `entropy_profile` | ☑ | ☑ | ☑ |
| 34 | `exact_tandems` | ☑ | ☑ | ☑ |
| 35 | `find_all_longest_repeats` | ☑ | ☑ | ☑ |
| 36 | `find_approximate_direct_repeats` | ☑ | ☑ | ☑ |
| 37 | `find_approximate_tandem_repeats` | ☑ | ☑ | ☑ |
| 38 | `find_clump_windows` | ☑ | ☑ | ☑ |
| 39 | `find_clumps` | ☑ | ☑ | ☑ |
| 40 | `find_common_regions` | ☑ | ☑ | ☑ |
| 41 | `find_conserved_clusters` | ☑ | ☑ | ☑ |
| 42 | `find_degenerate_motif` | ☑ | ☑ | ☑ |
| 43 | `find_degenerate_repeats` | ☑ | ☑ | ☑ |
| 44 | `find_direct_repeats` | ☑ | ☑ | ☑ |
| 45 | `find_exact_motif` | ☑ | ☑ | ☑ |
| 46 | `find_inverted_repeats` | ☑ | ☑ | ☑ |
| 47 | `find_inverted_repeats_scored` | ☑ | ☑ | ☑ |
| 48 | `find_longdust_regions` | ☑ | ☑ | ☑ |
| 49 | `find_longest_common_region_mismatches` | ☑ | ☑ | ☑ |
| 50 | `find_longest_common_region_multi` | ☑ | ☑ | ☑ |
| 51 | `find_low_complexity_intervals` | ☑ | ☑ | ☑ |
| 52 | `find_low_complexity_regions` | ☑ | ☑ | ☑ |
| 53 | `find_microsatellites` | ☑ | ☑ | ☑ |
| 54 | `find_motif_by_pattern` | ☑ | ☑ | ☑ |
| 55 | `find_motif_by_prosite` | ☑ | ☑ | ☑ |
| 56 | `find_open_reading_frames` | ☑ | ☑ | ☑ |
| 57 | `find_orthologs` | ☑ | ☑ | ☑ |
| 58 | `find_palindromes` | ☑ | ☑ | ☑ |
| 59 | `find_promoter_elements_by_matrix` | ☑ | ☑ | ☑ |
| 60 | `find_protein_domains` | ☑ | ☑ | ☑ |
| 61 | `find_protein_low_complexity_regions` | ☑ | ☑ | ☑ |
| 62 | `find_protein_motifs` | ☑ | ☑ | ☑ |
| 63 | `find_reciprocal_best_hits` | ☑ | ☑ | ☑ |
| 64 | `find_regulatory_elements` | ☑ | ☑ | ☑ |
| 65 | `find_regulatory_elements_both_strands` | ☑ | ☑ | ☑ |
| 66 | `find_repeat_pairs` | ☑ | ☑ | ☑ |
| 67 | `find_repeats` | ☑ | ☑ | ☑ |
| 68 | `find_reverse_complement_repeats` | ☑ | ☑ | ☑ |
| 69 | `find_rna_inverted_repeats` | ☑ | ☑ | ☑ |
| 70 | `find_shared_motifs` | ☑ | ☑ | ☑ |
| 71 | `find_sigma70_promoters` | ☑ | ☑ | ☑ |
| 72 | `find_stem_loops` | ☑ | ☑ | ☑ |
| 73 | `find_supermaximal_repeats` | ☑ | ☑ | ☑ |
| 74 | `find_syntenic_blocks` | ☑ | ☑ | ☑ |
| 75 | `find_tandem_repeats` | ☑ | ☑ | ☑ |
| 76 | `flush_coaxial_stacking` | ☑ | ☑ | ☑ |
| 77 | `gc_content_profile` | ☑ | ☑ | ☑ |
| 78 | `gc_skew` | ☑ | ☑ | ☑ |
| 79 | `generate_all_kmers` | ☑ | ☑ | ☑ |
| 80 | `generate_cavener_consensus` | ☑ | ☑ | ☑ |
| 81 | `generate_consensus` | ☑ | ☑ | ☑ |
| 82 | `generate_dot_plot` | ☑ | ☑ | ☑ |
| 83 | `generate_dumb_consensus` | ☑ | ☑ | ☑ |
| 84 | `hairpin_loop_energy` | ☑ | ☑ | ☑ |
| 85 | `hydrophobicity_profile` | ☑ | ☑ | ☑ |
| 86 | `internal_loop_energy` | ☑ | ☑ | ☑ |
| 87 | `is_disorder_promoting` | ☑ | ☑ | ☑ |
| 88 | `kmer_d2_statistics` | ☑ | ☑ | ☑ |
| 89 | `kmer_distance` | ☑ | ☑ | ☑ |
| 90 | `kmer_frequencies` | ☑ | ☑ | ☑ |
| 91 | `kmer_jaccard` | ☑ | ☑ | ☑ |
| 92 | `kmer_positions` | ☑ | ☑ | ☑ |
| 93 | `kmer_spectrum` | ☑ | ☑ | ☑ |
| 94 | `kmers_with_min_count` | ☑ | ☑ | ☑ |
| 95 | `lempel_ziv_complexity` | ☑ | ☑ | ☑ |
| 96 | `longdust_score` | ☑ | ☑ | ☑ |
| 97 | `mapview` | ☑ | ☑ | ☑ |
| 98 | `mash_bounds` | ☑ | ☑ | ☑ |
| 99 | `mash_dist` | ☑ | ☑ | ☑ |
| 100 | `mash_info` | ☑ | ☑ | ☑ |
| 101 | `mash_paste` | ☑ | ☑ | ☑ |
| 102 | `mash_screen` | ☑ | ☑ | ☑ |
| 103 | `mash_sketch` | ☑ | ☑ | ☑ |
| 104 | `mash_taxscreen` | ☑ | ☑ | ☑ |
| 105 | `mash_triangle` | ☑ | ☑ | ☑ |
| 106 | `mask_approximate_tandem_repeats` | ☑ | ☑ | ☑ |
| 107 | `mask_low_complexity` | ☑ | ☑ | ☑ |
| 108 | `minimum_free_energy` | ☑ | ☑ | ☑ |
| 109 | `mismatch_coaxial_stacking` | ☑ | ☑ | ☑ |
| 110 | `most_frequent_kmers` | ☑ | ☑ | ☑ |
| 111 | `msa_conservation` | ☑ | ☑ | ☑ |
| 112 | `multibranch_loop_energy` | ☑ | ☑ | ☑ |
| 113 | `mummer` | ☑ | ☑ | ☑ |
| 114 | `mummer_annotate` | ☑ | ☑ | ☑ |
| 115 | `mummer_gaps` | ☑ | ☑ | ☑ |
| 116 | `mummerplot` | ☑ | ☑ | ☑ |
| 117 | `nucmer` | ☑ | ☑ | ☑ |
| 118 | `nucmer2xfig` | ☑ | ☑ | ☑ |
| 119 | `nucmer_clusters` | ☑ | ☑ | ☑ |
| 120 | `parse_dot_bracket` | ☑ | ☑ | ☑ |
| 121 | `predict_chou_fasman` | ☑ | ☑ | ☑ |
| 122 | `predict_coiled_coils` | ☑ | ☑ | ☑ |
| 123 | `predict_disorder` | ☑ | ☑ | ☑ |
| 124 | `predict_low_complexity_seg` | ☑ | ☑ | ☑ |
| 125 | `predict_morfs` | ☑ | ☑ | ☑ |
| 126 | `predict_replication_origin` | ☑ | ☑ | ☑ |
| 127 | `predict_rna_structure` | ☑ | ☑ | ☑ |
| 128 | `predict_sigma70_promoters` | ☑ | ☑ | ☑ |
| 129 | `predict_signal_peptide` | ☑ | ☑ | ☑ |
| 130 | `predict_transmembrane_helices` | ☑ | ☑ | ☑ |
| 131 | `promer` | ☑ | ☑ | ☑ |
| 132 | `prosite_to_regex` | ☑ | ☑ | ☑ |
| 133 | `pseudoknot_orders` | ☑ | ☑ | ☑ |
| 134 | `pwm_score_pvalue` | ☑ | ☑ | ☑ |
| 135 | `pwm_score_thresholds` | ☑ | ☑ | ☑ |
| 136 | `repeat_match` | ☑ | ☑ | ☑ |
| 137 | `reversal_distance` | ☑ | ☑ | ☑ |
| 138 | `rna_complement_base` | ☑ | ☑ | ☑ |
| 139 | `rna_mfe_structure` | ☑ | ☑ | ☑ |
| 140 | `rna_partition_function` | ☑ | ☑ | ☑ |
| 141 | `rna_pseudoknot_structure` | ☑ | ☑ | ☑ |
| 142 | `rna_region_accessibility` | ☑ | ☑ | ☑ |
| 143 | `rna_structure_energy` | ☑ | ☑ | ☑ |
| 144 | `rna_windowed_accessibility` | ☑ | ☑ | ☑ |
| 145 | `run_mummer1` | ☑ | ☑ | ☑ |
| 146 | `run_mummer3` | ☑ | ☑ | ☑ |
| 147 | `scan_with_alphabet_pwm` | ☑ | ☑ | ☑ |
| 148 | `scan_with_pwm` | ☑ | ☑ | ☑ |
| 149 | `scan_with_pwm_both_strands` | ☑ | ☑ | ☑ |
| 150 | `show_aligns` | ☑ | ☑ | ☑ |
| 151 | `show_coords` | ☑ | ☑ | ☑ |
| 152 | `show_diff` | ☑ | ☑ | ☑ |
| 153 | `show_snps` | ☑ | ☑ | ☑ |
| 154 | `show_tiling` | ☑ | ☑ | ☑ |
| 155 | `spaced_word_distance` | ☑ | ☑ | ☑ |
| 156 | `standardize_repeat_motif` | ☑ | ☑ | ☑ |
| 157 | `stem_energy` | ☑ | ☑ | ☑ |
| 158 | `tandem_repeat_bernoulli_statistics` | ☑ | ☑ | ☑ |
| 159 | `tandem_repeat_summary` | ☑ | ☑ | ☑ |
| 160 | `terminal_mismatch_energy` | ☑ | ☑ | ☑ |
| 161 | `unique_kmers` | ☑ | ☑ | ☑ |
| 162 | `validate_dot_bracket` | ☑ | ☑ | ☑ |
| 163 | `windowed_complexity` | ☑ | ☑ | ☑ |
| 164 | `windowed_gc_skew` | ☑ | ☑ | ☑ |
| 165 | `generate_random_rna` | ☑ | ☑ | ☑ |
| 166 | `rna_loop_energy` | ☑ | ☑ | ☑ |
| 167 | `rna_structure_probability` | ☑ | ☑ | ☑ |
| 168 | `rna_to_dot_bracket` | ☑ | ☑ | ☑ |
| 169 | `rna_window_mfe` | ☑ | ☑ | ☑ |

### Annotation (Seqeron.Mcp.Annotation) — 131 tools

| # | tool | B | T | D |
|---:|---|:--:|:--:|:--:|
| 1 | `align_mirna_to_target` | ☑ | ☑ | ☑ |
| 2 | `analyze_target_context` | ☑ | ☑ | ☑ |
| 3 | `annotate_histone_modifications` | ☑ | ☑ | ☑ |
| 4 | `annotate_regulatory_elements` | ☑ | ☑ | ☑ |
| 5 | `annotate_svs` | ☑ | ☑ | ☑ |
| 6 | `annotate_variant_on_transcripts` | ☑ | ☑ | ☑ |
| 7 | `annotate_variants` | ☑ | ☑ | ☑ |
| 8 | `assemble_breakpoint_sequence` | ☑ | ☑ | ☑ |
| 9 | `assess_hairpin_by_mfe` | ☑ | ☑ | ☑ |
| 10 | `assign_targetscan_utr_bin` | ☑ | ☑ | ☑ |
| 11 | `build_coexpression_network` | ☑ | ☑ | ☑ |
| 12 | `calculate_conservation` | ☑ | ☑ | ☑ |
| 13 | `calculate_mfe_index` | ☑ | ☑ | ☑ |
| 14 | `calculate_randfold_pvalue` | ☑ | ☑ | ☑ |
| 15 | `calculate_tpm` | ☑ | ☑ | ☑ |
| 16 | `call_variants` | ☑ | ☑ | ☑ |
| 17 | `call_variants_from_alignment` | ☑ | ☑ | ☑ |
| 18 | `can_pair` | ☑ | ☑ | ☑ |
| 19 | `classify_mutation` | ☑ | ☑ | ☑ |
| 20 | `classify_pre_mirna` | ☑ | ☑ | ☑ |
| 21 | `classify_pre_mirna_mipred` | ☑ | ☑ | ☑ |
| 22 | `classify_pre_mirna_triplet_svm` | ☑ | ☑ | ☑ |
| 23 | `classify_repeat` | ☑ | ☑ | ☑ |
| 24 | `classify_variant` | ☑ | ☑ | ☑ |
| 25 | `cluster_discordant_pairs` | ☑ | ☑ | ☑ |
| 26 | `cluster_genes_by_expression` | ☑ | ☑ | ☑ |
| 27 | `cluster_split_reads` | ☑ | ☑ | ☑ |
| 28 | `coding_potential` | ☑ | ☑ | ☑ |
| 29 | `codon_usage` | ☑ | ☑ | ☑ |
| 30 | `compare_seed_regions` | ☑ | ☑ | ☑ |
| 31 | `compute_branch_length_score` | ☑ | ☑ | ☑ |
| 32 | `compute_mipred_features` | ☑ | ☑ | ☑ |
| 33 | `compute_ta_3utr` | ☑ | ☑ | ☑ |
| 34 | `compute_triplet_features` | ☑ | ☑ | ☑ |
| 35 | `count_targetscan_orf_8mer_sites` | ☑ | ☑ | ☑ |
| 36 | `cpat_coding_probability` | ☑ | ☑ | ☑ |
| 37 | `cpat_train` | ☑ | ☑ | ☑ |
| 38 | `cpg_observed_expected` | ☑ | ☑ | ☑ |
| 39 | `create_mirna` | ☑ | ☑ | ☑ |
| 40 | `detect_alternative_splicing` | ☑ | ☑ | ☑ |
| 41 | `detect_differential_splicing` | ☑ | ☑ | ☑ |
| 42 | `detect_isoform_switching` | ☑ | ☑ | ☑ |
| 43 | `differential_expression` | ☑ | ☑ | ☑ |
| 44 | `dinucleotide_shuffle` | ☑ | ☑ | ☑ |
| 45 | `enrichment_score` | ☑ | ☑ | ☑ |
| 46 | `epigenetic_age` | ☑ | ☑ | ☑ |
| 47 | `fickett_scan` | ☑ | ☑ | ☑ |
| 48 | `fickett_score` | ☑ | ☑ | ☑ |
| 49 | `filter_svs` | ☑ | ☑ | ☑ |
| 50 | `find_acceptor_branch_point` | ☑ | ☑ | ☑ |
| 51 | `find_acceptor_sites` | ☑ | ☑ | ☑ |
| 52 | `find_accessible_regions` | ☑ | ☑ | ☑ |
| 53 | `find_branch_points` | ☑ | ☑ | ☑ |
| 54 | `find_centered_sites` | ☑ | ☑ | ☑ |
| 55 | `find_conserved_elements` | ☑ | ☑ | ☑ |
| 56 | `find_cpg_islands` | ☑ | ☑ | ☑ |
| 57 | `find_cpg_sites` | ☑ | ☑ | ☑ |
| 58 | `find_deletions` | ☑ | ☑ | ☑ |
| 59 | `find_discordant_pairs` | ☑ | ☑ | ☑ |
| 60 | `find_dmrs` | ☑ | ☑ | ☑ |
| 61 | `find_dominant_isoforms` | ☑ | ☑ | ☑ |
| 62 | `find_donor_sites` | ☑ | ☑ | ☑ |
| 63 | `find_indels` | ☑ | ☑ | ☑ |
| 64 | `find_insertions` | ☑ | ☑ | ☑ |
| 65 | `find_methylation_sites` | ☑ | ☑ | ☑ |
| 66 | `find_microhomology` | ☑ | ☑ | ☑ |
| 67 | `find_mirna_target_sites` | ☑ | ☑ | ☑ |
| 68 | `find_orfs` | ☑ | ☑ | ☑ |
| 69 | `find_pre_mirna_hairpins` | ☑ | ☑ | ☑ |
| 70 | `find_pre_mirna_hairpins_by_mfe` | ☑ | ☑ | ☑ |
| 71 | `find_promoter_motifs` | ☑ | ☑ | ☑ |
| 72 | `find_repetitive_elements` | ☑ | ☑ | ☑ |
| 73 | `find_retained_intron_candidates` | ☑ | ☑ | ☑ |
| 74 | `find_ribosome_binding_sites` | ☑ | ☑ | ☑ |
| 75 | `find_similar_mirnas` | ☑ | ☑ | ☑ |
| 76 | `find_skipped_exon_events` | ☑ | ☑ | ☑ |
| 77 | `find_snps` | ☑ | ☑ | ☑ |
| 78 | `find_snps_direct` | ☑ | ☑ | ☑ |
| 79 | `find_split_reads` | ☑ | ☑ | ☑ |
| 80 | `find_targetscan_site_groups` | ☑ | ☑ | ☑ |
| 81 | `fold_mirna_duplex` | ☑ | ☑ | ☑ |
| 82 | `format_vcf_info` | ☑ | ☑ | ☑ |
| 83 | `generate_seed_variants` | ☑ | ☑ | ☑ |
| 84 | `genotype_sv` | ☑ | ☑ | ☑ |
| 85 | `get_targetscan_parameters` | ☑ | ☑ | ☑ |
| 86 | `group_by_seed_family` | ☑ | ☑ | ☑ |
| 87 | `identify_cnvs` | ☑ | ☑ | ☑ |
| 88 | `impact_level` | ☑ | ☑ | ☑ |
| 89 | `is_conserved_by_branch_length` | ☑ | ☑ | ☑ |
| 90 | `is_within_coding_region` | ☑ | ☑ | ☑ |
| 91 | `is_wobble_pair` | ☑ | ☑ | ☑ |
| 92 | `log2_transform` | ☑ | ☑ | ☑ |
| 93 | `longest_orfs_per_frame` | ☑ | ☑ | ☑ |
| 94 | `maxent_score` | ☑ | ☑ | ☑ |
| 95 | `merge_overlapping_svs` | ☑ | ☑ | ☑ |
| 96 | `methylation_from_bisulfite` | ☑ | ☑ | ☑ |
| 97 | `methylation_profile` | ☑ | ☑ | ☑ |
| 98 | `mirna_seed_sequence` | ☑ | ☑ | ☑ |
| 99 | `normalize_variant` | ☑ | ☑ | ☑ |
| 100 | `over_representation_analysis` | ☑ | ☑ | ☑ |
| 101 | `parse_gff3` | ☑ | ☑ | ☑ |
| 102 | `parse_vcf_variant` | ☑ | ☑ | ☑ |
| 103 | `pct_from_branch_length` | ☑ | ☑ | ☑ |
| 104 | `pearson_correlation` | ☑ | ☑ | ☑ |
| 105 | `perform_pca` | ☑ | ☑ | ☑ |
| 106 | `pooled_rscu` | ☑ | ☑ | ☑ |
| 107 | `predict_chromatin_state` | ☑ | ☑ | ☑ |
| 108 | `predict_drosha_dicer_cleavage` | ☑ | ☑ | ☑ |
| 109 | `predict_gene_structure` | ☑ | ☑ | ☑ |
| 110 | `predict_genes` | ☑ | ☑ | ☑ |
| 111 | `predict_imprinted_genes` | ☑ | ☑ | ☑ |
| 112 | `predict_introns` | ☑ | ☑ | ☑ |
| 113 | `predict_pathogenicity` | ☑ | ☑ | ☑ |
| 114 | `predict_tf_binding_change` | ☑ | ☑ | ☑ |
| 115 | `predict_variant_effect` | ☑ | ☑ | ☑ |
| 116 | `quantile_normalize` | ☑ | ☑ | ☑ |
| 117 | `rna_reverse_complement` | ☑ | ☑ | ☑ |
| 118 | `rnaseq_quality_metrics` | ☑ | ☑ | ☑ |
| 119 | `score_pre_mirna_features` | ☑ | ☑ | ☑ |
| 120 | `score_target_site_context_plus_plus` | ☑ | ☑ | ☑ |
| 121 | `score_target_site_grimson` | ☑ | ☑ | ☑ |
| 122 | `score_targetscan_conservation` | ☑ | ☑ | ☑ |
| 123 | `segment_copy_number` | ☑ | ☑ | ☑ |
| 124 | `simulate_bisulfite_conversion` | ☑ | ☑ | ☑ |
| 125 | `site_accessibility` | ☑ | ☑ | ☑ |
| 126 | `titv_ratio` | ☑ | ☑ | ☑ |
| 127 | `to_gff3` | ☑ | ☑ | ☑ |
| 128 | `triplet_svm_decision_value` | ☑ | ☑ | ☑ |
| 129 | `variant_statistics` | ☑ | ☑ | ☑ |
| 130 | `variants_to_vcf` | ☑ | ☑ | ☑ |
| 131 | `annotate_repeats_with_library` | ☑ | ☑ | ☑ |

### Chromosome (Seqeron.Mcp.Chromosome) — 70 tools

| # | tool | B | T | D |
|---:|---|:--:|:--:|:--:|
| 1 | `agp_component_type_of` | ☑ | ☑ | ☑ |
| 2 | `align_protein_to_window` | ☑ | ☑ | ☑ |
| 3 | `analyze_centromere` | ☑ | ☑ | ☑ |
| 4 | `analyze_karyotype` | ☑ | ☑ | ☑ |
| 5 | `analyze_reference_alignments` | ☑ | ☑ | ☑ |
| 6 | `analyze_scaffolds` | ☑ | ☑ | ☑ |
| 7 | `analyze_telomeres` | ☑ | ☑ | ☑ |
| 8 | `arm_ratio` | ☑ | ☑ | ☑ |
| 9 | `assembly_statistics` | ☑ | ☑ | ☑ |
| 10 | `assess_completeness` | ☑ | ☑ | ☑ |
| 11 | `assess_profile_completeness` | ☑ | ☑ | ☑ |
| 12 | `assess_protein_completeness` | ☑ | ☑ | ☑ |
| 13 | `assess_spliced_protein_completeness` | ☑ | ☑ | ☑ |
| 14 | `au_n` | ☑ | ☑ | ☑ |
| 15 | `classify_chromosome_by_arm_ratio` | ☑ | ☑ | ☑ |
| 16 | `classify_profile_domain_rows` | ☑ | ☑ | ☑ |
| 17 | `compare_assemblies` | ☑ | ☑ | ☑ |
| 18 | `compare_assemblies_minhash` | ☑ | ☑ | ☑ |
| 19 | `convert_windowmasker_counts` | ☑ | ☑ | ☑ |
| 20 | `delta_filter_alignments` | ☑ | ☑ | ☑ |
| 21 | `detect_aneuploidy` | ☑ | ☑ | ☑ |
| 22 | `detect_ploidy` | ☑ | ☑ | ☑ |
| 23 | `detect_rearrangements` | ☑ | ☑ | ☑ |
| 24 | `dnadiff_assemblies` | ☑ | ☑ | ☑ |
| 25 | `estimate_cell_divisions_from_telomere_length` | ☑ | ☑ | ☑ |
| 26 | `estimate_completeness_from_kmers` | ☑ | ☑ | ☑ |
| 27 | `estimate_telomere_length_from_ts_ratio` | ☑ | ☑ | ☑ |
| 28 | `evaluate_assembly_reference` | ☑ | ☑ | ☑ |
| 29 | `extract_contigs` | ☑ | ☑ | ☑ |
| 30 | `filter_by_length` | ☑ | ☑ | ☑ |
| 31 | `find_gaps` | ☑ | ☑ | ☑ |
| 32 | `find_heterochromatin_regions` | ☑ | ☑ | ☑ |
| 33 | `find_marker_hits` | ☑ | ☑ | ☑ |
| 34 | `find_orf_segments` | ☑ | ☑ | ☑ |
| 35 | `find_protein_marker_hits` | ☑ | ☑ | ☑ |
| 36 | `find_reference_alignments` | ☑ | ☑ | ☑ |
| 37 | `find_repetitive_regions` | ☑ | ☑ | ☑ |
| 38 | `find_spliced_protein_hits` | ☑ | ☑ | ☑ |
| 39 | `find_suspicious_regions` | ☑ | ☑ | ☑ |
| 40 | `find_syntenic_blocks_assemblies` | ☑ | ☑ | ☑ |
| 41 | `find_synteny_blocks` | ☑ | ☑ | ☑ |
| 42 | `find_tandem_repeats` | ☑ | ☑ | ☑ |
| 43 | `fit_genomescope_model` | ☑ | ☑ | ☑ |
| 44 | `format_agp` | ☑ | ☑ | ☑ |
| 45 | `format_delta` | ☑ | ☑ | ☑ |
| 46 | `gap_distribution` | ☑ | ☑ | ☑ |
| 47 | `genomescope_mixture_coefficients` | ☑ | ☑ | ☑ |
| 48 | `identify_whole_chromosome_aneuploidy` | ☑ | ☑ | ☑ |
| 49 | `length_distribution` | ☑ | ☑ | ☑ |
| 50 | `local_quality` | ☑ | ☑ | ☑ |
| 51 | `map_miniprot_protein` | ☑ | ☑ | ☑ |
| 52 | `nucmer_align_assemblies` | ☑ | ☑ | ☑ |
| 53 | `nx_curve` | ☑ | ☑ | ☑ |
| 54 | `nx_statistics` | ☑ | ☑ | ☑ |
| 55 | `parse_busco_length_cutoffs` | ☑ | ☑ | ☑ |
| 56 | `parse_busco_score_cutoffs` | ☑ | ☑ | ☑ |
| 57 | `predict_g_bands` | ☑ | ☑ | ☑ |
| 58 | `promer_align_assemblies` | ☑ | ☑ | ☑ |
| 59 | `promer_anchors_assemblies` | ☑ | ☑ | ☑ |
| 60 | `promer_clusters_assemblies` | ☑ | ☑ | ☑ |
| 61 | `promer_prepro` | ☑ | ☑ | ☑ |
| 62 | `repeat_content` | ☑ | ☑ | ☑ |
| 63 | `show_snps_assemblies` | ☑ | ☑ | ☑ |
| 64 | `sort_by_length` | ☑ | ☑ | ☑ |
| 65 | `window_masker_thresholds` | ☑ | ☑ | ☑ |
| 66 | `windowmasker_counts` | ☑ | ☑ | ☑ |
| 67 | `show_coords` | ☑ | ☑ | ☑ |
| 68 | `show_aligns` | ☑ | ☑ | ☑ |
| 69 | `assess_busco_genome_completeness` | ☑ | ☑ | ☑ |
| 70 | `show_tiling` | ☑ | ☑ | ☑ |

### Metagenomics (Seqeron.Mcp.Metagenomics) — 19 tools

| # | tool | B | T | D |
|---:|---|:--:|:--:|:--:|
| 1 | `accessory_genes` | ☑ | ☑ | ☑ |
| 2 | `alpha_diversity` | ☑ | ☑ | ☑ |
| 3 | `beta_diversity` | ☑ | ☑ | ☑ |
| 4 | `bin_contigs` | ☑ | ☑ | ☑ |
| 5 | `build_kmer_database` | ☑ | ☑ | ☑ |
| 6 | `classify_reads` | ☑ | ☑ | ☑ |
| 7 | `cluster_genes` | ☑ | ☑ | ☑ |
| 8 | `construct_pangenome` | ☑ | ☑ | ☑ |
| 9 | `core_gene_clusters` | ☑ | ☑ | ☑ |
| 10 | `core_genome_alignment` | ☑ | ☑ | ☑ |
| 11 | `differential_abundance` | ☑ | ☑ | ☑ |
| 12 | `find_genome_specific_genes` | ☑ | ☑ | ☑ |
| 13 | `find_resistance_genes` | ☑ | ☑ | ☑ |
| 14 | `fit_heaps_law` | ☑ | ☑ | ☑ |
| 15 | `functional_diversity` | ☑ | ☑ | ☑ |
| 16 | `gene_presence_absence_matrix` | ☑ | ☑ | ☑ |
| 17 | `predict_functions` | ☑ | ☑ | ☑ |
| 18 | `select_phylogenetic_markers` | ☑ | ☑ | ☑ |
| 19 | `taxonomic_profile` | ☑ | ☑ | ☑ |

### MolTools (Seqeron.Mcp.MolTools) — 48 tools

| # | tool | B | T | D |
|---:|---|:--:|:--:|:--:|
| 1 | `blunt_cutters` | ☑ | ☑ | ☑ |
| 2 | `build_codon_table` | ☑ | ☑ | ☑ |
| 3 | `cai_from_organism_table` | ☑ | ☑ | ☑ |
| 4 | `calculate_on_target_doench2014` | ☑ | ☑ | ☑ |
| 5 | `calculate_on_target_rule_set2` | ☑ | ☑ | ☑ |
| 6 | `codon_adaptation_index` | ☑ | ☑ | ☑ |
| 7 | `codon_minmax_profile` | ☑ | ☑ | ☑ |
| 8 | `codon_usage_statistics` | ☑ | ☑ | ☑ |
| 9 | `compare_codon_usage` | ☑ | ☑ | ☑ |
| 10 | `compatible_enzymes` | ☑ | ☑ | ☑ |
| 11 | `count_codons` | ☑ | ☑ | ☑ |
| 12 | `crispr_cfd_specificity_score` | ☑ | ☑ | ☑ |
| 13 | `crispr_mit_specificity_score` | ☑ | ☑ | ☑ |
| 14 | `crispr_specificity_score` | ☑ | ☑ | ☑ |
| 15 | `crispr_system_info` | ☑ | ☑ | ☑ |
| 16 | `design_guide_rnas` | ☑ | ☑ | ☑ |
| 17 | `digest_summary` | ☑ | ☑ | ☑ |
| 18 | `effective_number_of_codons` | ☑ | ☑ | ☑ |
| 19 | `enzymes_by_cut_length` | ☑ | ☑ | ☑ |
| 20 | `enzymes_compatible` | ☑ | ☑ | ☑ |
| 21 | `evaluate_guide_rna` | ☑ | ☑ | ☑ |
| 22 | `find_all_restriction_sites` | ☑ | ☑ | ☑ |
| 23 | `find_conserved_rare_codon_clusters` | ☑ | ☑ | ☑ |
| 24 | `find_off_targets` | ☑ | ☑ | ☑ |
| 25 | `find_pam_sites` | ☑ | ☑ | ☑ |
| 26 | `find_rare_codon_clusters` | ☑ | ☑ | ☑ |
| 27 | `find_rare_codons` | ☑ | ☑ | ☑ |
| 28 | `find_restriction_sites` | ☑ | ☑ | ☑ |
| 29 | `get_enzyme` | ☑ | ☑ | ☑ |
| 30 | `hairpin_potential` | ☑ | ☑ | ☑ |
| 31 | `longest_dinucleotide_repeat` | ☑ | ☑ | ☑ |
| 32 | `longest_homopolymer` | ☑ | ☑ | ☑ |
| 33 | `oligo_concentration_from_absorbance` | ☑ | ☑ | ☑ |
| 34 | `oligo_extinction_coefficient` | ☑ | ☑ | ☑ |
| 35 | `optimize_codons` | ☑ | ☑ | ☑ |
| 36 | `partial_digest` | ☑ | ☑ | ☑ |
| 37 | `primer_melting_temperature` | ☑ | ☑ | ☑ |
| 38 | `primer_melting_temperature_salt` | ☑ | ☑ | ☑ |
| 39 | `reduce_secondary_structure` | ☑ | ☑ | ☑ |
| 40 | `remove_restriction_sites` | ☑ | ☑ | ☑ |
| 41 | `restriction_digest` | ☑ | ☑ | ☑ |
| 42 | `restriction_map` | ☑ | ☑ | ☑ |
| 43 | `rscu` | ☑ | ☑ | ☑ |
| 44 | `sticky_cutters` | ☑ | ☑ | ☑ |
| 45 | `three_prime_stability` | ☑ | ☑ | ☑ |
| 46 | `find_pattern_occurrences` | ☑ | ☑ | ☑ |
| 47 | `find_sites_custom_enzyme` | ☑ | ☑ | ☑ |
| 48 | `restriction_digest_custom_enzyme` | ☑ | ☑ | ☑ |

### Phylogenetics (Seqeron.Mcp.Phylogenetics) — 13 tools

| # | tool | B | T | D |
|---:|---|:--:|:--:|:--:|
| 1 | `bootstrap_support` | ☑ | ☑ | ☑ |
| 2 | `build_phylogenetic_tree` | ☑ | ☑ | ☑ |
| 3 | `build_tree_from_matrix` | ☑ | ☑ | ☑ |
| 4 | `distance_matrix` | ☑ | ☑ | ☑ |
| 5 | `mrca` | ☑ | ☑ | ☑ |
| 6 | `pairwise_distance` | ☑ | ☑ | ☑ |
| 7 | `parse_newick` | ☑ | ☑ | ☑ |
| 8 | `patristic_distance` | ☑ | ☑ | ☑ |
| 9 | `robinson_foulds_distance` | ☑ | ☑ | ☑ |
| 10 | `to_newick` | ☑ | ☑ | ☑ |
| 11 | `tree_depth` | ☑ | ☑ | ☑ |
| 12 | `tree_leaves` | ☑ | ☑ | ☑ |
| 13 | `tree_length` | ☑ | ☑ | ☑ |

### Population (Seqeron.Mcp.Population) — 18 tools

| # | tool | B | T | D |
|---:|---|:--:|:--:|:--:|
| 1 | `allele_frequencies` | ☑ | ☑ | ☑ |
| 2 | `diversity_statistics` | ☑ | ☑ | ☑ |
| 3 | `estimate_ancestry` | ☑ | ☑ | ☑ |
| 4 | `f_statistics` | ☑ | ☑ | ☑ |
| 5 | `filter_variants_by_maf` | ☑ | ☑ | ☑ |
| 6 | `fst` | ☑ | ☑ | ☑ |
| 7 | `haplotype_blocks` | ☑ | ☑ | ☑ |
| 8 | `hardy_weinberg_test` | ☑ | ☑ | ☑ |
| 9 | `inbreeding_from_roh` | ☑ | ☑ | ☑ |
| 10 | `integrated_haplotype_score` | ☑ | ☑ | ☑ |
| 11 | `linkage_disequilibrium` | ☑ | ☑ | ☑ |
| 12 | `minor_allele_frequency` | ☑ | ☑ | ☑ |
| 13 | `nucleotide_diversity` | ☑ | ☑ | ☑ |
| 14 | `pairwise_fst` | ☑ | ☑ | ☑ |
| 15 | `runs_of_homozygosity` | ☑ | ☑ | ☑ |
| 16 | `scan_selection_signals` | ☑ | ☑ | ☑ |
| 17 | `tajimas_d` | ☑ | ☑ | ☑ |
| 18 | `wattersons_theta` | ☑ | ☑ | ☑ |

