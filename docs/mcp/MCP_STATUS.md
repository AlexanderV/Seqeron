# MCP Completion — Source of Truth & Campaign Ledger

> Reality-based ledger of the 1080 MCP tools across 23 servers. Campaign COMPLETE (2026-07-01):
> every tool has a gold-standard binding (`[McpServerTool(Name/Title/ReadOnly)]` + `[Description]`,
> structured record, input validation, real `Seqeron.Genomics` delegation), a Schema+Binding NUnit
> test, and `{tool}.md` + `{tool}.mcp.json` docs. Supersedes `docs/mcp-plan.md` / `docs/mcp-checklist.md` (v4).

## Roll-up

| Metric | Done | Total |
|---|---:|---:|
| Gold-standard binding | 1080 | 1080 |
| Schema+Binding tests | 1080 | 1080 |
| Docs (.md + .mcp.json) | 1080 | 1080 |

## Per-server summary

| Server | Project | Tools | B | T | D | Status |
|---|---|---:|:--:|:--:|:--:|---|
| Core | SuffixTree.Mcp.Core | 18 | 18/18 | 18/18 | 18/18 | ✅ done |
| Sequence | Seqeron.Mcp.Sequence | 35 | 35/35 | 35/35 | 35/35 | ✅ done |
| Parsers | Seqeron.Mcp.Parsers | 62 | 62/62 | 62/62 | 62/62 | ✅ done |
| Alignment | Seqeron.Mcp.Alignment | 146 | 146/146 | 146/146 | 146/146 | ✅ done |
| Analysis | Seqeron.Mcp.Analysis | 197 | 197/197 | 197/197 | 197/197 | ✅ done |
| Annotation | Seqeron.Mcp.Annotation | 185 | 185/185 | 185/185 | 185/185 | ✅ done |
| Chromosome | Seqeron.Mcp.Chromosome | 87 | 87/87 | 87/87 | 87/87 | ✅ done |
| Metagenomics | Seqeron.Mcp.Metagenomics | 37 | 37/37 | 37/37 | 37/37 | ✅ done |
| MolTools | Seqeron.Mcp.MolTools | 83 | 83/83 | 83/83 | 83/83 | ✅ done |
| Phylogenetics | Seqeron.Mcp.Phylogenetics | 18 | 18/18 | 18/18 | 18/18 | ✅ done |
| Population | Seqeron.Mcp.Population | 37 | 37/37 | 37/37 | 37/37 | ✅ done |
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
| MultipleAlignment | Seqeron.Mcp.MultipleAlignment | 30 | 30/30 | 30/30 | 30/30 | ✅ done |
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

### Parsers (Seqeron.Mcp.Parsers) — 62 tools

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
| 15 | `fasta_build_index` | ☑ | ☑ | ☑ |
| 16 | `fasta_fetch_region` | ☑ | ☑ | ☑ |
| 17 | `fasta_format` | ☑ | ☑ | ☑ |
| 18 | `fasta_parse` | ☑ | ☑ | ☑ |
| 19 | `fasta_write` | ☑ | ☑ | ☑ |
| 20 | `fastq_combine_overlap` | ☑ | ☑ | ☑ |
| 21 | `fastq_detect_encoding` | ☑ | ☑ | ☑ |
| 22 | `fastq_encode_quality` | ☑ | ☑ | ☑ |
| 23 | `fastq_error_to_phred` | ☑ | ☑ | ☑ |
| 24 | `fastq_filter` | ☑ | ☑ | ☑ |
| 25 | `fastq_format` | ☑ | ☑ | ☑ |
| 26 | `fastq_parse` | ☑ | ☑ | ☑ |
| 27 | `fastq_phred_to_error` | ☑ | ☑ | ☑ |
| 28 | `fastq_position_quality` | ☑ | ☑ | ☑ |
| 29 | `fastq_statistics` | ☑ | ☑ | ☑ |
| 30 | `fastq_trim_adapter` | ☑ | ☑ | ☑ |
| 31 | `fastq_trim_quality` | ☑ | ☑ | ☑ |
| 32 | `fastq_write` | ☑ | ☑ | ☑ |
| 33 | `genbank_extract_sequence` | ☑ | ☑ | ☑ |
| 34 | `genbank_features` | ☑ | ☑ | ☑ |
| 35 | `genbank_parse` | ☑ | ☑ | ☑ |
| 36 | `genbank_parse_location` | ☑ | ☑ | ☑ |
| 37 | `genbank_statistics` | ☑ | ☑ | ☑ |
| 38 | `gff_convert` | ☑ | ☑ | ☑ |
| 39 | `gff_document` | ☑ | ☑ | ☑ |
| 40 | `gff_filter` | ☑ | ☑ | ☑ |
| 41 | `gff_parse` | ☑ | ☑ | ☑ |
| 42 | `gff_statistics` | ☑ | ☑ | ☑ |
| 43 | `phylip_parse` | ☑ | ☑ | ☑ |
| 44 | `phylip_write` | ☑ | ☑ | ☑ |
| 45 | `sam_parse` | ☑ | ☑ | ☑ |
| 46 | `sam_write` | ☑ | ☑ | ☑ |
| 47 | `tabix_index` | ☑ | ☑ | ☑ |
| 48 | `tabix_query` | ☑ | ☑ | ☑ |
| 49 | `vcf_classify` | ☑ | ☑ | ☑ |
| 50 | `vcf_filter` | ☑ | ☑ | ☑ |
| 51 | `vcf_has_flag` | ☑ | ☑ | ☑ |
| 52 | `vcf_is_het` | ☑ | ☑ | ☑ |
| 53 | `vcf_is_hom_alt` | ☑ | ☑ | ☑ |
| 54 | `vcf_is_hom_ref` | ☑ | ☑ | ☑ |
| 55 | `vcf_is_indel` | ☑ | ☑ | ☑ |
| 56 | `vcf_is_snp` | ☑ | ☑ | ☑ |
| 57 | `vcf_parse` | ☑ | ☑ | ☑ |
| 58 | `vcf_query_region` | ☑ | ☑ | ☑ |
| 59 | `vcf_statistics` | ☑ | ☑ | ☑ |
| 60 | `vcf_validate` | ☑ | ☑ | ☑ |
| 61 | `vcf_variant_length` | ☑ | ☑ | ☑ |
| 62 | `vcf_write` | ☑ | ☑ | ☑ |

### Alignment (Seqeron.Mcp.Alignment) — 146 tools

| # | tool | B | T | D |
|---:|---|:--:|:--:|:--:|
| 1 | `abyss_adj_list` | ☑ | ☑ | ☑ |
| 2 | `abyss_contiguity_stats` | ☑ | ☑ | ☑ |
| 3 | `abyss_convert_graph` | ☑ | ☑ | ☑ |
| 4 | `abyss_distance_est` | ☑ | ☑ | ☑ |
| 5 | `abyss_filter_graph` | ☑ | ☑ | ☑ |
| 6 | `abyss_fixmate` | ☑ | ☑ | ☑ |
| 7 | `abyss_map` | ☑ | ☑ | ☑ |
| 8 | `abyss_merge_contigs` | ☑ | ☑ | ☑ |
| 9 | `abyss_merge_paths` | ☑ | ☑ | ☑ |
| 10 | `abyss_overlap` | ☑ | ☑ | ☑ |
| 11 | `abyss_path_consensus` | ☑ | ☑ | ☑ |
| 12 | `abyss_path_overlap` | ☑ | ☑ | ☑ |
| 13 | `abyss_pe` | ☑ | ☑ | ☑ |
| 14 | `abyss_pop_bubbles` | ☑ | ☑ | ☑ |
| 15 | `abyss_scaffold` | ☑ | ☑ | ☑ |
| 16 | `abyss_simple_graph` | ☑ | ☑ | ☑ |
| 17 | `align_gap_profile` | ☑ | ☑ | ☑ |
| 18 | `align_read` | ☑ | ☑ | ☑ |
| 19 | `align_read_multi` | ☑ | ☑ | ☑ |
| 20 | `align_read_pair` | ☑ | ☑ | ☑ |
| 21 | `alignment_counts` | ☑ | ☑ | ☑ |
| 22 | `alignment_operation` | ☑ | ☑ | ☑ |
| 23 | `alignment_statistics` | ☑ | ☑ | ☑ |
| 24 | `assemble_de_bruijn` | ☑ | ☑ | ☑ |
| 25 | `assemble_de_bruijn_multik` | ☑ | ☑ | ☑ |
| 26 | `assemble_de_bruijn_spades` | ☑ | ☑ | ☑ |
| 27 | `assemble_idba_ud` | ☑ | ☑ | ☑ |
| 28 | `assemble_olc` | ☑ | ☑ | ☑ |
| 29 | `assemble_sga_asqg` | ☑ | ☑ | ☑ |
| 30 | `assemble_string_graph` | ☑ | ☑ | ☑ |
| 31 | `assembly_stats` | ☑ | ☑ | ☑ |
| 32 | `banded_align` | ☑ | ☑ | ☑ |
| 33 | `blast_evalue` | ☑ | ☑ | ☑ |
| 34 | `blast_karlin_p_to_e` | ☑ | ☑ | ☑ |
| 35 | `blastp_significance` | ☑ | ☑ | ☑ |
| 36 | `bowtie_mapq2` | ☑ | ☑ | ☑ |
| 37 | `bowtie_min_score` | ☑ | ☑ | ☑ |
| 38 | `build_de_bruijn_graph` | ☑ | ☑ | ☑ |
| 39 | `build_scaffold_links` | ☑ | ☑ | ☑ |
| 40 | `build_scaffold_links_from_pairs` | ☑ | ☑ | ☑ |
| 41 | `bundle_mate_edges` | ☑ | ☑ | ☑ |
| 42 | `bwa_mem` | ☑ | ☑ | ☑ |
| 43 | `calculate_coverage` | ☑ | ☑ | ☑ |
| 44 | `clean_string_graph` | ☑ | ☑ | ☑ |
| 45 | `codon_aligner` | ☑ | ☑ | ☑ |
| 46 | `compute_consensus` | ☑ | ☑ | ☑ |
| 47 | `contrafold_predict` | ☑ | ☑ | ☑ |
| 48 | `correct_reads_bayes_hammer` | ☑ | ☑ | ☑ |
| 49 | `count_qmers` | ☑ | ☑ | ☑ |
| 50 | `damerau_alignment` | ☑ | ☑ | ☑ |
| 51 | `damerau_levenshtein_distance` | ☑ | ☑ | ☑ |
| 52 | `dual_affine_align` | ☑ | ☑ | ☑ |
| 53 | `edit_alignment` | ☑ | ☑ | ☑ |
| 54 | `error_correct_reads` | ☑ | ☑ | ☑ |
| 55 | `error_correct_reads_quake` | ☑ | ☑ | ☑ |
| 56 | `estimate_gap_size` | ☑ | ☑ | ☑ |
| 57 | `estimate_insert_size` | ☑ | ☑ | ☑ |
| 58 | `estimate_kmer_cutoff` | ☑ | ☑ | ☑ |
| 59 | `estimate_quake_cutoff` | ☑ | ☑ | ☑ |
| 60 | `estimate_spades_distances` | ☑ | ☑ | ☑ |
| 61 | `estimate_spades_pair_info` | ☑ | ☑ | ☑ |
| 62 | `estimate_spades_paths` | ☑ | ☑ | ☑ |
| 63 | `fasta_shuffle_significance` | ☑ | ☑ | ☑ |
| 64 | `find_adapter_match` | ☑ | ☑ | ☑ |
| 65 | `find_all_overlaps` | ☑ | ☑ | ☑ |
| 66 | `find_all_overlaps_gapped` | ☑ | ☑ | ☑ |
| 67 | `find_best_match` | ☑ | ☑ | ☑ |
| 68 | `find_edit_end_positions` | ☑ | ☑ | ☑ |
| 69 | `find_maximal_non_branching_paths` | ☑ | ☑ | ☑ |
| 70 | `find_overlap` | ☑ | ☑ | ☑ |
| 71 | `find_overlap_gapped` | ☑ | ☑ | ☑ |
| 72 | `find_overlaps_fm_index` | ☑ | ☑ | ☑ |
| 73 | `find_with_edits` | ☑ | ☑ | ☑ |
| 74 | `find_with_mismatches` | ☑ | ☑ | ☑ |
| 75 | `fit_spades_coverage_model` | ☑ | ☑ | ☑ |
| 76 | `format_alignment` | ☑ | ☑ | ☑ |
| 77 | `frequent_kmers_with_mismatches` | ☑ | ☑ | ☑ |
| 78 | `frequent_kmers_with_mismatches_and_revcomp` | ☑ | ☑ | ☑ |
| 79 | `gap_observation_std_dev` | ☑ | ☑ | ☑ |
| 80 | `general_gap_align` | ☑ | ☑ | ☑ |
| 81 | `global_align` | ☑ | ☑ | ☑ |
| 82 | `global_align_affine` | ☑ | ☑ | ☑ |
| 83 | `global_align_co_optimal` | ☑ | ☑ | ☑ |
| 84 | `kmer_multiplicity_histogram` | ☑ | ☑ | ☑ |
| 85 | `ksw2_extend` | ☑ | ☑ | ☑ |
| 86 | `local_align` | ☑ | ☑ | ☑ |
| 87 | `local_align_affine` | ☑ | ☑ | ☑ |
| 88 | `local_align_co_optimal` | ☑ | ☑ | ☑ |
| 89 | `local_align_top_n` | ☑ | ☑ | ☑ |
| 90 | `local_align_zscore` | ☑ | ☑ | ☑ |
| 91 | `mafft_command` | ☑ | ☑ | ☑ |
| 92 | `mate_edge_length` | ☑ | ☑ | ☑ |
| 93 | `merge_contigs` | ☑ | ☑ | ☑ |
| 94 | `merge_sequences` | ☑ | ☑ | ☑ |
| 95 | `minimap2_chains` | ☑ | ☑ | ☑ |
| 96 | `minimap2_map` | ☑ | ☑ | ☑ |
| 97 | `multiple_align` | ☑ | ☑ | ☑ |
| 98 | `multiple_align_anchored` | ☑ | ☑ | ☑ |
| 99 | `multiple_align_exact` | ☑ | ☑ | ☑ |
| 100 | `multiple_align_mafft` | ☑ | ☑ | ☑ |
| 101 | `multiple_align_muscle` | ☑ | ☑ | ☑ |
| 102 | `multiple_seq_alignment` | ☑ | ☑ | ☑ |
| 103 | `muscle_msa_command` | ☑ | ☑ | ☑ |
| 104 | `nextseq_trim_index` | ☑ | ☑ | ☑ |
| 105 | `pairwise_aligner` | ☑ | ☑ | ☑ |
| 106 | `parasail_align` | ☑ | ☑ | ☑ |
| 107 | `parasail_aligner_command` | ☑ | ☑ | ☑ |
| 108 | `parasail_score` | ☑ | ☑ | ☑ |
| 109 | `parasail_ssw` | ☑ | ☑ | ☑ |
| 110 | `parasail_stats_command` | ☑ | ☑ | ☑ |
| 111 | `parse_alignment_text` | ☑ | ☑ | ☑ |
| 112 | `parse_big_alignment` | ☑ | ☑ | ☑ |
| 113 | `parse_coordinate_alignment` | ☑ | ☑ | ☑ |
| 114 | `place_read_pairs` | ☑ | ☑ | ☑ |
| 115 | `poly_a_trim_index` | ☑ | ☑ | ☑ |
| 116 | `process_sga_asqg` | ☑ | ☑ | ☑ |
| 117 | `process_sga_string_graph` | ☑ | ☑ | ☑ |
| 118 | `protein_local_align` | ☑ | ☑ | ☑ |
| 119 | `quality_trim_index` | ☑ | ☑ | ☑ |
| 120 | `quality_trim_reads` | ☑ | ☑ | ☑ |
| 121 | `resolve_repeats_with_long_reads` | ☑ | ☑ | ☑ |
| 122 | `resolve_repeats_with_read_pairs` | ☑ | ☑ | ☑ |
| 123 | `scaffold_contigs` | ☑ | ☑ | ☑ |
| 124 | `semi_global_align` | ☑ | ☑ | ☑ |
| 125 | `semi_global_align_affine` | ☑ | ☑ | ☑ |
| 126 | `sequence_identity` | ☑ | ☑ | ☑ |
| 127 | `sga_filter_reads` | ☑ | ☑ | ☑ |
| 128 | `spoa_command` | ☑ | ☑ | ☑ |
| 129 | `sspace_scaffold` | ☑ | ☑ | ☑ |
| 130 | `string_graph_stats` | ☑ | ☑ | ☑ |
| 131 | `sum_of_pairs_score` | ☑ | ☑ | ☑ |
| 132 | `tblastn_sum_statistics` | ☑ | ☑ | ☑ |
| 133 | `transitive_reduce_links` | ☑ | ☑ | ☑ |
| 134 | `transitive_reduce_string_graph` | ☑ | ☑ | ☑ |
| 135 | `trim_adapters` | ☑ | ☑ | ☑ |
| 136 | `trim_read_pairs` | ☑ | ☑ | ☑ |
| 137 | `write_big_alignment` | ☑ | ☑ | ☑ |
| 138 | `write_coordinate_alignment` | ☑ | ☑ | ☑ |
| 139 | `bwa_bwasw` | ☑ | ☑ | ☑ |
| 140 | `velveth_no_hash` | ☑ | ☑ | ☑ |
| 141 | `align_reads` | ☑ | ☑ | ☑ |
| 142 | `sga_preprocess` | ☑ | ☑ | ☑ |
| 143 | `estimate_idba_insert_distance` | ☑ | ☑ | ☑ |
| 144 | `msa_accuracy` | ☑ | ☑ | ☑ |
| 145 | `bali_score` | ☑ | ☑ | ☑ |
| 146 | `bali_column_score` | ☑ | ☑ | ☑ |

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
| 1 | `lastal` | ☑ | ☑ | ☑ |
| 2 | `lastdb` | ☑ | ☑ | ☑ |
| 3 | `mafft_command_last` | ☑ | ☑ | ☑ |

### MultipleAlignment (Seqeron.Mcp.MultipleAlignment) — 30 tools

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
| 27 | `tcoffee_aln_compare` | ☑ | ☑ | ☑ |
| 28 | `probcons_compare` | ☑ | ☑ | ☑ |
| 29 | `probcons_project` | ☑ | ☑ | ☑ |
| 30 | `probcons_makegnuplot` | ☑ | ☑ | ☑ |

### Analysis (Seqeron.Mcp.Analysis) — 197 tools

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
| 12 | `classify_disorder_flavor` | ☑ | ☑ | ☑ |
| 13 | `codon_frequencies` | ☑ | ☑ | ☑ |
| 14 | `coiled_coil_profile` | ☑ | ☑ | ☑ |
| 15 | `combine_mums` | ☑ | ☑ | ☑ |
| 16 | `compare_genomes` | ☑ | ☑ | ☑ |
| 17 | `compression_ratio` | ☑ | ☑ | ☑ |
| 18 | `count_kmers` | ☑ | ☑ | ☑ |
| 19 | `count_kmers_both_strands` | ☑ | ☑ | ☑ |
| 20 | `create_alphabet_pwm` | ☑ | ☑ | ☑ |
| 21 | `create_pwm` | ☑ | ☑ | ☑ |
| 22 | `cumulative_gc_skew` | ☑ | ☑ | ☑ |
| 23 | `dangling_end_energy` | ☑ | ☑ | ☑ |
| 24 | `delta2blocks` | ☑ | ☑ | ☑ |
| 25 | `delta2maf` | ☑ | ☑ | ☑ |
| 26 | `delta_filter` | ☑ | ☑ | ☑ |
| 27 | `detect_pseudoknots` | ☑ | ☑ | ☑ |
| 28 | `detect_rearrangements` | ☑ | ☑ | ☑ |
| 29 | `dinucleotide_frequencies` | ☑ | ☑ | ☑ |
| 30 | `dinucleotide_ratios` | ☑ | ☑ | ☑ |
| 31 | `discover_motifs` | ☑ | ☑ | ☑ |
| 32 | `disorder_flavor_subregions` | ☑ | ☑ | ☑ |
| 33 | `disorder_propensity` | ☑ | ☑ | ☑ |
| 34 | `dnadiff` | ☑ | ☑ | ☑ |
| 35 | `dust_score` | ☑ | ☑ | ☑ |
| 36 | `entropy_profile` | ☑ | ☑ | ☑ |
| 37 | `exact_tandems` | ☑ | ☑ | ☑ |
| 38 | `find_all_longest_repeats` | ☑ | ☑ | ☑ |
| 39 | `find_approximate_direct_repeats` | ☑ | ☑ | ☑ |
| 40 | `find_approximate_tandem_repeats` | ☑ | ☑ | ☑ |
| 41 | `find_clump_windows` | ☑ | ☑ | ☑ |
| 42 | `find_clumps` | ☑ | ☑ | ☑ |
| 43 | `find_common_regions` | ☑ | ☑ | ☑ |
| 44 | `find_conserved_clusters` | ☑ | ☑ | ☑ |
| 45 | `find_degenerate_motif` | ☑ | ☑ | ☑ |
| 46 | `find_degenerate_repeats` | ☑ | ☑ | ☑ |
| 47 | `find_direct_repeats` | ☑ | ☑ | ☑ |
| 48 | `find_exact_motif` | ☑ | ☑ | ☑ |
| 49 | `find_inverted_repeats` | ☑ | ☑ | ☑ |
| 50 | `find_inverted_repeats_scored` | ☑ | ☑ | ☑ |
| 51 | `find_longdust_regions` | ☑ | ☑ | ☑ |
| 52 | `find_longest_common_region_mismatches` | ☑ | ☑ | ☑ |
| 53 | `find_longest_common_region_multi` | ☑ | ☑ | ☑ |
| 54 | `find_low_complexity_intervals` | ☑ | ☑ | ☑ |
| 55 | `find_low_complexity_regions` | ☑ | ☑ | ☑ |
| 56 | `find_microsatellites` | ☑ | ☑ | ☑ |
| 57 | `find_motif_by_pattern` | ☑ | ☑ | ☑ |
| 58 | `find_motif_by_prosite` | ☑ | ☑ | ☑ |
| 59 | `find_open_reading_frames` | ☑ | ☑ | ☑ |
| 60 | `find_orthologs` | ☑ | ☑ | ☑ |
| 61 | `find_palindromes` | ☑ | ☑ | ☑ |
| 62 | `find_promoter_elements_by_matrix` | ☑ | ☑ | ☑ |
| 63 | `find_protein_domains` | ☑ | ☑ | ☑ |
| 64 | `find_protein_domains_hmm` | ☑ | ☑ | ☑ |
| 65 | `find_protein_low_complexity_regions` | ☑ | ☑ | ☑ |
| 66 | `find_protein_motifs` | ☑ | ☑ | ☑ |
| 67 | `find_reciprocal_best_hits` | ☑ | ☑ | ☑ |
| 68 | `find_regulatory_elements` | ☑ | ☑ | ☑ |
| 69 | `find_regulatory_elements_both_strands` | ☑ | ☑ | ☑ |
| 70 | `find_repeat_pairs` | ☑ | ☑ | ☑ |
| 71 | `find_repeats` | ☑ | ☑ | ☑ |
| 72 | `find_reverse_complement_repeats` | ☑ | ☑ | ☑ |
| 73 | `find_rna_inverted_repeats` | ☑ | ☑ | ☑ |
| 74 | `find_shared_motifs` | ☑ | ☑ | ☑ |
| 75 | `find_sigma70_promoters` | ☑ | ☑ | ☑ |
| 76 | `find_signal_peptide_cleavage_sites` | ☑ | ☑ | ☑ |
| 77 | `find_stem_loops` | ☑ | ☑ | ☑ |
| 78 | `find_supermaximal_repeats` | ☑ | ☑ | ☑ |
| 79 | `find_syntenic_blocks` | ☑ | ☑ | ☑ |
| 80 | `find_tandem_repeats` | ☑ | ☑ | ☑ |
| 81 | `flush_coaxial_stacking` | ☑ | ☑ | ☑ |
| 82 | `gc_content_profile` | ☑ | ☑ | ☑ |
| 83 | `gc_skew` | ☑ | ☑ | ☑ |
| 84 | `generate_all_kmers` | ☑ | ☑ | ☑ |
| 85 | `generate_cavener_consensus` | ☑ | ☑ | ☑ |
| 86 | `generate_consensus` | ☑ | ☑ | ☑ |
| 87 | `generate_dot_plot` | ☑ | ☑ | ☑ |
| 88 | `generate_dumb_consensus` | ☑ | ☑ | ☑ |
| 89 | `generate_random_rna` | ☑ | ☑ | ☑ |
| 90 | `hairpin_loop_energy` | ☑ | ☑ | ☑ |
| 91 | `hmmsearch` | ☑ | ☑ | ☑ |
| 92 | `hydrophobicity_profile` | ☑ | ☑ | ☑ |
| 93 | `internal_loop_energy` | ☑ | ☑ | ☑ |
| 94 | `is_disorder_promoting` | ☑ | ☑ | ☑ |
| 95 | `kmer_d2_statistics` | ☑ | ☑ | ☑ |
| 96 | `kmer_distance` | ☑ | ☑ | ☑ |
| 97 | `kmer_frequencies` | ☑ | ☑ | ☑ |
| 98 | `kmer_jaccard` | ☑ | ☑ | ☑ |
| 99 | `kmer_positions` | ☑ | ☑ | ☑ |
| 100 | `kmer_spectrum` | ☑ | ☑ | ☑ |
| 101 | `kmers_with_min_count` | ☑ | ☑ | ☑ |
| 102 | `lempel_ziv_complexity` | ☑ | ☑ | ☑ |
| 103 | `longdust_score` | ☑ | ☑ | ☑ |
| 104 | `mapview` | ☑ | ☑ | ☑ |
| 105 | `mash_bounds` | ☑ | ☑ | ☑ |
| 106 | `mash_dist` | ☑ | ☑ | ☑ |
| 107 | `mash_info` | ☑ | ☑ | ☑ |
| 108 | `mash_paste` | ☑ | ☑ | ☑ |
| 109 | `mash_screen` | ☑ | ☑ | ☑ |
| 110 | `mash_sketch` | ☑ | ☑ | ☑ |
| 111 | `mash_taxscreen` | ☑ | ☑ | ☑ |
| 112 | `mash_triangle` | ☑ | ☑ | ☑ |
| 113 | `mask_approximate_tandem_repeats` | ☑ | ☑ | ☑ |
| 114 | `mask_low_complexity` | ☑ | ☑ | ☑ |
| 115 | `minimum_free_energy` | ☑ | ☑ | ☑ |
| 116 | `mismatch_coaxial_stacking` | ☑ | ☑ | ☑ |
| 117 | `most_frequent_kmers` | ☑ | ☑ | ☑ |
| 118 | `msa_conservation` | ☑ | ☑ | ☑ |
| 119 | `multibranch_loop_energy` | ☑ | ☑ | ☑ |
| 120 | `mummer` | ☑ | ☑ | ☑ |
| 121 | `mummer_annotate` | ☑ | ☑ | ☑ |
| 122 | `mummer_gaps` | ☑ | ☑ | ☑ |
| 123 | `mummerplot` | ☑ | ☑ | ☑ |
| 124 | `nucmer` | ☑ | ☑ | ☑ |
| 125 | `nucmer2xfig` | ☑ | ☑ | ☑ |
| 126 | `nucmer_clusters` | ☑ | ☑ | ☑ |
| 127 | `parse_dot_bracket` | ☑ | ☑ | ☑ |
| 128 | `predict_anchor2` | ☑ | ☑ | ☑ |
| 129 | `predict_chou_fasman` | ☑ | ☑ | ☑ |
| 130 | `predict_coiled_coils` | ☑ | ☑ | ☑ |
| 131 | `predict_disembl` | ☑ | ☑ | ☑ |
| 132 | `predict_disorder` | ☑ | ☑ | ☑ |
| 133 | `predict_globplot` | ☑ | ☑ | ☑ |
| 134 | `predict_iupred1` | ☑ | ☑ | ☑ |
| 135 | `predict_iupred2_glob` | ☑ | ☑ | ☑ |
| 136 | `predict_iupred2_long` | ☑ | ☑ | ☑ |
| 137 | `predict_iupred2_short` | ☑ | ☑ | ☑ |
| 138 | `predict_iupred3` | ☑ | ☑ | ☑ |
| 139 | `predict_iupred3_glob` | ☑ | ☑ | ☑ |
| 140 | `predict_iupred3_redox` | ☑ | ☑ | ☑ |
| 141 | `predict_low_complexity_seg` | ☑ | ☑ | ☑ |
| 142 | `predict_mobidb_lite_consensus` | ☑ | ☑ | ☑ |
| 143 | `predict_morfchibi` | ☑ | ☑ | ☑ |
| 144 | `predict_morfs` | ☑ | ☑ | ☑ |
| 145 | `predict_morfs_anchor2` | ☑ | ☑ | ☑ |
| 146 | `predict_replication_origin` | ☑ | ☑ | ☑ |
| 147 | `predict_rna_structure` | ☑ | ☑ | ☑ |
| 148 | `predict_sigma70_promoters` | ☑ | ☑ | ☑ |
| 149 | `predict_signal_peptide` | ☑ | ☑ | ☑ |
| 150 | `predict_transmembrane_helices` | ☑ | ☑ | ☑ |
| 151 | `promer` | ☑ | ☑ | ☑ |
| 152 | `prosite_expected_matches` | ☑ | ☑ | ☑ |
| 153 | `prosite_to_regex` | ☑ | ☑ | ☑ |
| 154 | `pseudoknot_orders` | ☑ | ☑ | ☑ |
| 155 | `pwm_score_pvalue` | ☑ | ☑ | ☑ |
| 156 | `pwm_score_thresholds` | ☑ | ☑ | ☑ |
| 157 | `repeat_match` | ☑ | ☑ | ☑ |
| 158 | `reversal_distance` | ☑ | ☑ | ☑ |
| 159 | `rna_complement_base` | ☑ | ☑ | ☑ |
| 160 | `rna_loop_energy` | ☑ | ☑ | ☑ |
| 161 | `rna_mfe_structure` | ☑ | ☑ | ☑ |
| 162 | `rna_partition_function` | ☑ | ☑ | ☑ |
| 163 | `rna_pseudoknot_structure` | ☑ | ☑ | ☑ |
| 164 | `rna_region_accessibility` | ☑ | ☑ | ☑ |
| 165 | `rna_structure_energy` | ☑ | ☑ | ☑ |
| 166 | `rna_structure_probability` | ☑ | ☑ | ☑ |
| 167 | `rna_to_dot_bracket` | ☑ | ☑ | ☑ |
| 168 | `rna_window_mfe` | ☑ | ☑ | ☑ |
| 169 | `rna_windowed_accessibility` | ☑ | ☑ | ☑ |
| 170 | `run_mummer1` | ☑ | ☑ | ☑ |
| 171 | `run_mummer3` | ☑ | ☑ | ☑ |
| 172 | `scan_prosite_database` | ☑ | ☑ | ☑ |
| 173 | `scan_prosite_profile` | ☑ | ☑ | ☑ |
| 174 | `scan_with_alphabet_pwm` | ☑ | ☑ | ☑ |
| 175 | `scan_with_pwm` | ☑ | ☑ | ☑ |
| 176 | `scan_with_pwm_both_strands` | ☑ | ☑ | ☑ |
| 177 | `show_aligns` | ☑ | ☑ | ☑ |
| 178 | `show_coords` | ☑ | ☑ | ☑ |
| 179 | `show_diff` | ☑ | ☑ | ☑ |
| 180 | `show_snps` | ☑ | ☑ | ☑ |
| 181 | `show_tiling` | ☑ | ☑ | ☑ |
| 182 | `spaced_word_distance` | ☑ | ☑ | ☑ |
| 183 | `standardize_repeat_motif` | ☑ | ☑ | ☑ |
| 184 | `stem_energy` | ☑ | ☑ | ☑ |
| 185 | `tandem_repeat_bernoulli_statistics` | ☑ | ☑ | ☑ |
| 186 | `tandem_repeat_summary` | ☑ | ☑ | ☑ |
| 187 | `terminal_mismatch_energy` | ☑ | ☑ | ☑ |
| 188 | `unique_kmers` | ☑ | ☑ | ☑ |
| 189 | `validate_dot_bracket` | ☑ | ☑ | ☑ |
| 190 | `windowed_complexity` | ☑ | ☑ | ☑ |
| 191 | `windowed_gc_skew` | ☑ | ☑ | ☑ |
| 192 | `dcj_distance` | ☑ | ☑ | ☑ |
| 193 | `find_conserved_genes` | ☑ | ☑ | ☑ |
| 194 | `find_paralogs` | ☑ | ☑ | ☑ |
| 195 | `search_homology_hits` | ☑ | ☑ | ☑ |
| 196 | `find_inparanoid_groups` | ☑ | ☑ | ☑ |
| 197 | `hmmalign` | ☑ | ☑ | ☑ |

### Annotation (Seqeron.Mcp.Annotation) — 185 tools

| # | tool | B | T | D |
|---:|---|:--:|:--:|:--:|
| 1 | `aimer_bin_extension` | ☑ | ☑ | ☑ |
| 2 | `aimer_get_amr` | ☑ | ☑ | ☑ |
| 3 | `aimer_get_bin` | ☑ | ☑ | ☑ |
| 4 | `align_bisulfite_read_pairs` | ☑ | ☑ | ☑ |
| 5 | `align_bisulfite_reads` | ☑ | ☑ | ☑ |
| 6 | `align_mirna_to_target` | ☑ | ☑ | ☑ |
| 7 | `analyze_target_context` | ☑ | ☑ | ☑ |
| 8 | `annotate_dmrs` | ☑ | ☑ | ☑ |
| 9 | `annotate_histone_modifications` | ☑ | ☑ | ☑ |
| 10 | `annotate_regulatory_elements` | ☑ | ☑ | ☑ |
| 11 | `annotate_repeats_with_library` | ☑ | ☑ | ☑ |
| 12 | `annotate_svs` | ☑ | ☑ | ☑ |
| 13 | `annotate_variant_on_transcripts` | ☑ | ☑ | ☑ |
| 14 | `annotate_variants` | ☑ | ☑ | ☑ |
| 15 | `assemble_breakpoint_sequence` | ☑ | ☑ | ☑ |
| 16 | `assess_hairpin_by_mfe` | ☑ | ☑ | ☑ |
| 17 | `assign_targetscan_utr_bin` | ☑ | ☑ | ☑ |
| 18 | `binarize_chromatin_reads` | ☑ | ☑ | ☑ |
| 19 | `binarize_read_counts` | ☑ | ☑ | ☑ |
| 20 | `bisulfite_mbias` | ☑ | ☑ | ☑ |
| 21 | `bmiq_calibrate` | ☑ | ☑ | ☑ |
| 22 | `build_coexpression_network` | ☑ | ☑ | ☑ |
| 23 | `calculate_conservation` | ☑ | ☑ | ☑ |
| 24 | `calculate_event_psi` | ☑ | ☑ | ☑ |
| 25 | `calculate_mfe_index` | ☑ | ☑ | ☑ |
| 26 | `calculate_randfold_pvalue` | ☑ | ☑ | ☑ |
| 27 | `calculate_size_factors` | ☑ | ☑ | ☑ |
| 28 | `calculate_tmm_factors` | ☑ | ☑ | ☑ |
| 29 | `calculate_tpm` | ☑ | ☑ | ☑ |
| 30 | `call_hmmratac` | ☑ | ☑ | ☑ |
| 31 | `call_peaks` | ☑ | ☑ | ☑ |
| 32 | `call_variants` | ☑ | ☑ | ☑ |
| 33 | `call_variants_from_alignment` | ☑ | ☑ | ☑ |
| 34 | `can_pair` | ☑ | ☑ | ☑ |
| 35 | `chromatin_browser_bed` | ☑ | ☑ | ☑ |
| 36 | `chromatin_neighborhood_enrichment` | ☑ | ☑ | ☑ |
| 37 | `chromatin_overlap_enrichment` | ☑ | ☑ | ☑ |
| 38 | `classify_mutation` | ☑ | ☑ | ☑ |
| 39 | `classify_pre_mirna` | ☑ | ☑ | ☑ |
| 40 | `classify_pre_mirna_micropred` | ☑ | ☑ | ☑ |
| 41 | `classify_pre_mirna_mipred` | ☑ | ☑ | ☑ |
| 42 | `classify_pre_mirna_triplet_svm` | ☑ | ☑ | ☑ |
| 43 | `classify_repeat` | ☑ | ☑ | ☑ |
| 44 | `classify_variant` | ☑ | ☑ | ☑ |
| 45 | `cluster_discordant_pairs` | ☑ | ☑ | ☑ |
| 46 | `cluster_genes_by_expression` | ☑ | ☑ | ☑ |
| 47 | `cluster_split_reads` | ☑ | ☑ | ☑ |
| 48 | `coding_potential` | ☑ | ☑ | ☑ |
| 49 | `codon_usage` | ☑ | ☑ | ☑ |
| 50 | `compare_bedgraphs` | ☑ | ☑ | ☑ |
| 51 | `compare_chromatin_models` | ☑ | ☑ | ☑ |
| 52 | `compare_seed_regions` | ☑ | ☑ | ☑ |
| 53 | `compute_branch_length_score` | ☑ | ☑ | ☑ |
| 54 | `compute_mipred_features` | ☑ | ☑ | ☑ |
| 55 | `compute_ta_3utr` | ☑ | ☑ | ☑ |
| 56 | `compute_triplet_features` | ☑ | ☑ | ☑ |
| 57 | `convert_gene_table` | ☑ | ☑ | ☑ |
| 58 | `count_model_likelihood_ratio_test` | ☑ | ☑ | ☑ |
| 59 | `count_model_shrink_fold_changes` | ☑ | ☑ | ☑ |
| 60 | `count_model_wald_test` | ☑ | ☑ | ☑ |
| 61 | `count_targetscan_orf_8mer_sites` | ☑ | ☑ | ☑ |
| 62 | `cpat_coding_probability` | ☑ | ☑ | ☑ |
| 63 | `cpat_train` | ☑ | ☑ | ☑ |
| 64 | `cpg_observed_expected` | ☑ | ☑ | ☑ |
| 65 | `create_mirna` | ☑ | ☑ | ☑ |
| 66 | `detect_alternative_splicing` | ☑ | ☑ | ☑ |
| 67 | `detect_differential_splicing` | ☑ | ☑ | ☑ |
| 68 | `detect_isoform_switching` | ☑ | ☑ | ☑ |
| 69 | `differential_expression` | ☑ | ☑ | ☑ |
| 70 | `dinucleotide_shuffle` | ☑ | ☑ | ☑ |
| 71 | `enrichment_score` | ☑ | ☑ | ☑ |
| 72 | `epigenetic_age` | ☑ | ☑ | ☑ |
| 73 | `eval_chromatin_subset` | ☑ | ☑ | ☑ |
| 74 | `fickett_scan` | ☑ | ☑ | ☑ |
| 75 | `fickett_score` | ☑ | ☑ | ☑ |
| 76 | `filter_svs` | ☑ | ☑ | ☑ |
| 77 | `find_acceptor_branch_point` | ☑ | ☑ | ☑ |
| 78 | `find_acceptor_sites` | ☑ | ☑ | ☑ |
| 79 | `find_accessible_regions` | ☑ | ☑ | ☑ |
| 80 | `find_alternative_splicing_events` | ☑ | ☑ | ☑ |
| 81 | `find_branch_points` | ☑ | ☑ | ☑ |
| 82 | `find_centered_sites` | ☑ | ☑ | ☑ |
| 83 | `find_conserved_elements` | ☑ | ☑ | ☑ |
| 84 | `find_cpg_islands` | ☑ | ☑ | ☑ |
| 85 | `find_cpg_sites` | ☑ | ☑ | ☑ |
| 86 | `find_deletions` | ☑ | ☑ | ☑ |
| 87 | `find_discordant_pairs` | ☑ | ☑ | ☑ |
| 88 | `find_dmrs` | ☑ | ☑ | ☑ |
| 89 | `find_dominant_isoforms` | ☑ | ☑ | ☑ |
| 90 | `find_donor_sites` | ☑ | ☑ | ☑ |
| 91 | `find_indels` | ☑ | ☑ | ☑ |
| 92 | `find_insertions` | ☑ | ☑ | ☑ |
| 93 | `find_methylation_sites` | ☑ | ☑ | ☑ |
| 94 | `find_microhomology` | ☑ | ☑ | ☑ |
| 95 | `find_mirna_target_sites` | ☑ | ☑ | ☑ |
| 96 | `find_orfs` | ☑ | ☑ | ☑ |
| 97 | `find_pre_mirna_hairpins` | ☑ | ☑ | ☑ |
| 98 | `find_pre_mirna_hairpins_by_mfe` | ☑ | ☑ | ☑ |
| 99 | `find_promoter_motifs` | ☑ | ☑ | ☑ |
| 100 | `find_repetitive_elements` | ☑ | ☑ | ☑ |
| 101 | `find_retained_intron_candidates` | ☑ | ☑ | ☑ |
| 102 | `find_ribosome_binding_sites` | ☑ | ☑ | ☑ |
| 103 | `find_similar_mirnas` | ☑ | ☑ | ☑ |
| 104 | `find_skipped_exon_events` | ☑ | ☑ | ☑ |
| 105 | `find_snps` | ☑ | ☑ | ☑ |
| 106 | `find_snps_direct` | ☑ | ☑ | ☑ |
| 107 | `find_split_read_breakpoints` | ☑ | ☑ | ☑ |
| 108 | `find_split_reads` | ☑ | ☑ | ☑ |
| 109 | `find_targetscan_site_groups` | ☑ | ☑ | ☑ |
| 110 | `fisher_exact_test` | ☑ | ☑ | ☑ |
| 111 | `fold_mirna_duplex` | ☑ | ☑ | ☑ |
| 112 | `format_vcf_info` | ☑ | ☑ | ☑ |
| 113 | `gene_set_enrichment_analysis` | ☑ | ☑ | ☑ |
| 114 | `generate_seed_variants` | ☑ | ☑ | ☑ |
| 115 | `genotype_sv` | ☑ | ☑ | ☑ |
| 116 | `get_methylation_context` | ☑ | ☑ | ☑ |
| 117 | `get_targetscan_parameters` | ☑ | ☑ | ☑ |
| 118 | `group_by_seed_family` | ☑ | ☑ | ☑ |
| 119 | `horvath_anti_transform` | ☑ | ☑ | ☑ |
| 120 | `hybrid_impute_clock_matrix` | ☑ | ☑ | ☑ |
| 121 | `identify_cnvs` | ☑ | ☑ | ☑ |
| 122 | `impact_level` | ☑ | ☑ | ☑ |
| 123 | `is_conserved_by_branch_length` | ☑ | ☑ | ☑ |
| 124 | `is_within_coding_region` | ☑ | ☑ | ☑ |
| 125 | `is_wobble_pair` | ☑ | ☑ | ☑ |
| 126 | `learn_chromatin_model` | ☑ | ☑ | ☑ |
| 127 | `log2_transform` | ☑ | ☑ | ☑ |
| 128 | `longest_orfs_per_frame` | ☑ | ☑ | ☑ |
| 129 | `maxent_score` | ☑ | ☑ | ☑ |
| 130 | `merge_chromatin_binary` | ☑ | ☑ | ☑ |
| 131 | `merge_methylation_strands` | ☑ | ☑ | ☑ |
| 132 | `merge_overlapping_svs` | ☑ | ☑ | ☑ |
| 133 | `methylation_from_bisulfite` | ☑ | ☑ | ☑ |
| 134 | `methylation_from_bisulfite_read_pairs` | ☑ | ☑ | ☑ |
| 135 | `methylation_from_bisulfite_reads` | ☑ | ☑ | ☑ |
| 136 | `methylation_profile` | ☑ | ☑ | ☑ |
| 137 | `mirna_seed_sequence` | ☑ | ☑ | ☑ |
| 138 | `normalize_variant` | ☑ | ☑ | ☑ |
| 139 | `over_representation_analysis` | ☑ | ☑ | ☑ |
| 140 | `parse_alignment_reads` | ☑ | ☑ | ☑ |
| 141 | `parse_gff3` | ☑ | ☑ | ☑ |
| 142 | `parse_vcf_variant` | ☑ | ☑ | ☑ |
| 143 | `pct_from_branch_length` | ☑ | ☑ | ☑ |
| 144 | `pearson_correlation` | ☑ | ☑ | ☑ |
| 145 | `perform_pca` | ☑ | ☑ | ☑ |
| 146 | `phenotypic_age` | ☑ | ☑ | ☑ |
| 147 | `pooled_rscu` | ☑ | ☑ | ☑ |
| 148 | `predict_chromatin_state` | ☑ | ☑ | ☑ |
| 149 | `predict_drosha_dicer_cleavage` | ☑ | ☑ | ☑ |
| 150 | `predict_gene_structure` | ☑ | ☑ | ☑ |
| 151 | `predict_genes` | ☑ | ☑ | ☑ |
| 152 | `predict_imprinted_genes` | ☑ | ☑ | ☑ |
| 153 | `predict_imprinted_genes_from_allele_counts` | ☑ | ☑ | ☑ |
| 154 | `predict_introns` | ☑ | ☑ | ☑ |
| 155 | `predict_pathogenicity` | ☑ | ☑ | ☑ |
| 156 | `predict_roadmap_chromatin_state` | ☑ | ☑ | ☑ |
| 157 | `predict_tf_binding_change` | ☑ | ☑ | ☑ |
| 158 | `predict_variant_effect` | ☑ | ☑ | ☑ |
| 159 | `prune_chromatin_states` | ☑ | ☑ | ☑ |
| 160 | `quantile_normalize` | ☑ | ☑ | ☑ |
| 161 | `refine_peak_summits` | ☑ | ☑ | ☑ |
| 162 | `reorder_chromatin_model` | ☑ | ☑ | ☑ |
| 163 | `rna_reverse_complement` | ☑ | ☑ | ☑ |
| 164 | `rnaseq_quality_metrics` | ☑ | ☑ | ☑ |
| 165 | `score_pre_mirna_features` | ☑ | ☑ | ☑ |
| 166 | `score_target_site_context_plus_plus` | ☑ | ☑ | ☑ |
| 167 | `score_target_site_grimson` | ☑ | ☑ | ☑ |
| 168 | `score_targetscan_conservation` | ☑ | ☑ | ☑ |
| 169 | `segment_chromatin_states` | ☑ | ☑ | ☑ |
| 170 | `segment_copy_number` | ☑ | ☑ | ☑ |
| 171 | `simulate_bisulfite_conversion` | ☑ | ☑ | ☑ |
| 172 | `site_accessibility` | ☑ | ☑ | ☑ |
| 173 | `test_differential_splicing` | ☑ | ☑ | ☑ |
| 174 | `test_differential_splicing_by_likelihood_ratio` | ☑ | ☑ | ☑ |
| 175 | `test_differential_splicing_by_rank` | ☑ | ☑ | ☑ |
| 176 | `test_isoform_switching` | ☑ | ☑ | ☑ |
| 177 | `titv_ratio` | ☑ | ☑ | ☑ |
| 178 | `to_gff3` | ☑ | ☑ | ☑ |
| 179 | `triplet_svm_decision_value` | ☑ | ☑ | ☑ |
| 180 | `variant_statistics` | ☑ | ☑ | ☑ |
| 181 | `variants_to_vcf` | ☑ | ☑ | ☑ |
| 182 | `analyze_hairpindex` | ☑ | ☑ | ☑ |
| 183 | `find_three_prime_compensatory_sites` | ☑ | ☑ | ☑ |
| 184 | `impute_knn` | ☑ | ☑ | ☑ |
| 185 | `epigenetic_age_cohort` | ☑ | ☑ | ☑ |

### Chromosome (Seqeron.Mcp.Chromosome) — 87 tools

| # | tool | B | T | D |
|---:|---|:--:|:--:|:--:|
| 1 | `agp_component_type_of` | ☑ | ☑ | ☑ |
| 2 | `align_collinear_blocks` | ☑ | ☑ | ☑ |
| 3 | `align_protein_to_window` | ☑ | ☑ | ☑ |
| 4 | `analyze_centromere` | ☑ | ☑ | ☑ |
| 5 | `analyze_karyotype` | ☑ | ☑ | ☑ |
| 6 | `analyze_reference_alignments` | ☑ | ☑ | ☑ |
| 7 | `analyze_scaffolds` | ☑ | ☑ | ☑ |
| 8 | `analyze_telomeres` | ☑ | ☑ | ☑ |
| 9 | `annotate_higher_order_repeats` | ☑ | ☑ | ☑ |
| 10 | `arm_ratio` | ☑ | ☑ | ☑ |
| 11 | `assembly_statistics` | ☑ | ☑ | ☑ |
| 12 | `assess_busco_genome_completeness` | ☑ | ☑ | ☑ |
| 13 | `assess_busco_proteins_completeness` | ☑ | ☑ | ☑ |
| 14 | `assess_completeness` | ☑ | ☑ | ☑ |
| 15 | `assess_profile_completeness` | ☑ | ☑ | ☑ |
| 16 | `assess_protein_completeness` | ☑ | ☑ | ☑ |
| 17 | `assess_spliced_protein_completeness` | ☑ | ☑ | ☑ |
| 18 | `assign_suprachromosomal_family` | ☑ | ☑ | ☑ |
| 19 | `au_n` | ☑ | ☑ | ☑ |
| 20 | `calculate_bin_gc_content` | ☑ | ☑ | ☑ |
| 21 | `classify_chromosome_by_arm_ratio` | ☑ | ☑ | ☑ |
| 22 | `classify_profile_domain_rows` | ☑ | ☑ | ☑ |
| 23 | `compare_assemblies` | ☑ | ☑ | ☑ |
| 24 | `compare_assemblies_minhash` | ☑ | ☑ | ☑ |
| 25 | `convert_windowmasker_counts` | ☑ | ☑ | ☑ |
| 26 | `decompose_alpha_satellite` | ☑ | ☑ | ☑ |
| 27 | `delta_filter_alignments` | ☑ | ☑ | ☑ |
| 28 | `detect_alpha_satellite` | ☑ | ☑ | ☑ |
| 29 | `detect_aneuploidy` | ☑ | ☑ | ☑ |
| 30 | `detect_higher_order_repeat` | ☑ | ☑ | ☑ |
| 31 | `detect_ploidy` | ☑ | ☑ | ☑ |
| 32 | `detect_rearrangements` | ☑ | ☑ | ☑ |
| 33 | `dnadiff_assemblies` | ☑ | ☑ | ☑ |
| 34 | `estimate_cell_divisions_from_telomere_length` | ☑ | ☑ | ☑ |
| 35 | `estimate_completeness_from_kmers` | ☑ | ☑ | ☑ |
| 36 | `estimate_ploidy_from_segmented_depth` | ☑ | ☑ | ☑ |
| 37 | `estimate_telomere_length_from_ts_ratio` | ☑ | ☑ | ☑ |
| 38 | `evaluate_assembly_reference` | ☑ | ☑ | ☑ |
| 39 | `extract_contigs` | ☑ | ☑ | ☑ |
| 40 | `filter_by_length` | ☑ | ☑ | ☑ |
| 41 | `find_cenp_b_boxes` | ☑ | ☑ | ☑ |
| 42 | `find_centromere_candidates` | ☑ | ☑ | ☑ |
| 43 | `find_collinear_blocks` | ☑ | ☑ | ☑ |
| 44 | `find_collinear_blocks_within_genome` | ☑ | ☑ | ☑ |
| 45 | `find_gaps` | ☑ | ☑ | ☑ |
| 46 | `find_heterochromatin_regions` | ☑ | ☑ | ☑ |
| 47 | `find_higher_order_repeat_copies` | ☑ | ☑ | ☑ |
| 48 | `find_interstitial_telomeric_repeats` | ☑ | ☑ | ☑ |
| 49 | `find_marker_hits` | ☑ | ☑ | ☑ |
| 50 | `find_orf_segments` | ☑ | ☑ | ☑ |
| 51 | `find_protein_marker_hits` | ☑ | ☑ | ☑ |
| 52 | `find_reference_alignments` | ☑ | ☑ | ☑ |
| 53 | `find_repetitive_regions` | ☑ | ☑ | ☑ |
| 54 | `find_spliced_protein_hits` | ☑ | ☑ | ☑ |
| 55 | `find_suspicious_regions` | ☑ | ☑ | ☑ |
| 56 | `find_syntenic_blocks_assemblies` | ☑ | ☑ | ☑ |
| 57 | `find_synteny_blocks` | ☑ | ☑ | ☑ |
| 58 | `find_tandem_pairs` | ☑ | ☑ | ☑ |
| 59 | `find_tandem_repeats` | ☑ | ☑ | ☑ |
| 60 | `fit_genomescope_model` | ☑ | ☑ | ☑ |
| 61 | `format_agp` | ☑ | ☑ | ☑ |
| 62 | `format_delta` | ☑ | ☑ | ☑ |
| 63 | `gap_distribution` | ☑ | ☑ | ☑ |
| 64 | `genomescope_mixture_coefficients` | ☑ | ☑ | ☑ |
| 65 | `identify_arm_level_aneuploidy` | ☑ | ☑ | ☑ |
| 66 | `identify_whole_chromosome_aneuploidy` | ☑ | ☑ | ☑ |
| 67 | `length_distribution` | ☑ | ☑ | ☑ |
| 68 | `local_quality` | ☑ | ☑ | ☑ |
| 69 | `map_miniprot_protein` | ☑ | ☑ | ☑ |
| 70 | `nucmer_align_assemblies` | ☑ | ☑ | ☑ |
| 71 | `nx_curve` | ☑ | ☑ | ☑ |
| 72 | `nx_statistics` | ☑ | ☑ | ☑ |
| 73 | `parse_busco_length_cutoffs` | ☑ | ☑ | ☑ |
| 74 | `parse_busco_score_cutoffs` | ☑ | ☑ | ☑ |
| 75 | `predict_g_bands` | ☑ | ☑ | ☑ |
| 76 | `promer_align_assemblies` | ☑ | ☑ | ☑ |
| 77 | `promer_anchors_assemblies` | ☑ | ☑ | ☑ |
| 78 | `promer_clusters_assemblies` | ☑ | ☑ | ☑ |
| 79 | `promer_prepro` | ☑ | ☑ | ☑ |
| 80 | `repeat_content` | ☑ | ☑ | ☑ |
| 81 | `show_aligns` | ☑ | ☑ | ☑ |
| 82 | `show_coords` | ☑ | ☑ | ☑ |
| 83 | `show_snps_assemblies` | ☑ | ☑ | ☑ |
| 84 | `show_tiling` | ☑ | ☑ | ☑ |
| 85 | `sort_by_length` | ☑ | ☑ | ☑ |
| 86 | `window_masker_thresholds` | ☑ | ☑ | ☑ |
| 87 | `windowmasker_counts` | ☑ | ☑ | ☑ |

### Metagenomics (Seqeron.Mcp.Metagenomics) — 37 tools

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
| 20 | `binomial_mixture_estimate` | ☑ | ☑ | ☑ |
| 21 | `build_bracken_distribution` | ☑ | ☑ | ☑ |
| 22 | `chao_pan_genome_size` | ☑ | ☑ | ☑ |
| 23 | `differential_abundance_aldex2` | ☑ | ☑ | ☑ |
| 24 | `estimate_bin_quality` | ☑ | ☑ | ☑ |
| 25 | `estimate_bracken_abundance` | ☑ | ☑ | ☑ |
| 26 | `find_amr_elements` | ☑ | ☑ | ☑ |
| 27 | `find_length_biased_pathway_enrichment` | ☑ | ☑ | ☑ |
| 28 | `find_pathway_enrichment` | ☑ | ☑ | ☑ |
| 29 | `find_point_mutations` | ☑ | ☑ | ☑ |
| 30 | `find_significant_taxa` | ☑ | ☑ | ☑ |
| 31 | `fit_core_new_gene_decay` | ☑ | ☑ | ☑ |
| 32 | `mann_whitney_u` | ☑ | ☑ | ☑ |
| 33 | `tetranucleotide_correlation` | ☑ | ☑ | ☑ |
| 34 | `tetranucleotide_zscores` | ☑ | ☑ | ☑ |
| 35 | `align_gene_sequences` | ☑ | ☑ | ☑ |
| 36 | `genome_fluidity` | ☑ | ☑ | ☑ |
| 37 | `fit_pan_genome_power_law` | ☑ | ☑ | ☑ |

### MolTools (Seqeron.Mcp.MolTools) — 83 tools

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
| 26 | `find_pattern_occurrences` | ☑ | ☑ | ☑ |
| 27 | `find_rare_codon_clusters` | ☑ | ☑ | ☑ |
| 28 | `find_rare_codons` | ☑ | ☑ | ☑ |
| 29 | `find_restriction_sites` | ☑ | ☑ | ☑ |
| 30 | `find_sites_custom_enzyme` | ☑ | ☑ | ☑ |
| 31 | `get_enzyme` | ☑ | ☑ | ☑ |
| 32 | `hairpin_potential` | ☑ | ☑ | ☑ |
| 33 | `longest_dinucleotide_repeat` | ☑ | ☑ | ☑ |
| 34 | `longest_homopolymer` | ☑ | ☑ | ☑ |
| 35 | `mrna_aup_init` | ☑ | ☑ | ☑ |
| 36 | `mrna_cap_start_check` | ☑ | ☑ | ☑ |
| 37 | `mrna_cleavage_rate` | ☑ | ☑ | ☑ |
| 38 | `mrna_codon_count_codings` | ☑ | ☑ | ☑ |
| 39 | `mrna_codon_design` | ☑ | ☑ | ☑ |
| 40 | `mrna_codon_mfe` | ☑ | ☑ | ☑ |
| 41 | `mrna_codon_score` | ☑ | ☑ | ☑ |
| 42 | `mrna_construct_assemble` | ☑ | ☑ | ☑ |
| 43 | `mrna_construct_gc_report` | ☑ | ☑ | ☑ |
| 44 | `mrna_construct_junction_screen` | ☑ | ☑ | ☑ |
| 45 | `mrna_construct_verify_round_trip` | ☑ | ☑ | ☑ |
| 46 | `mrna_degscore` | ☑ | ☑ | ☑ |
| 47 | `mrna_immunostim_profile` | ☑ | ☑ | ☑ |
| 48 | `mrna_ivt_assess_linearization` | ☑ | ☑ | ☑ |
| 49 | `mrna_ivt_find_promoters` | ☑ | ☑ | ☑ |
| 50 | `mrna_ivt_linearization_sites` | ☑ | ☑ | ☑ |
| 51 | `mrna_ivt_template_check` | ☑ | ☑ | ☑ |
| 52 | `mrna_ivt_termination_signals` | ☑ | ☑ | ☑ |
| 53 | `mrna_ivt_three_prime_stem` | ☑ | ☑ | ☑ |
| 54 | `mrna_linker_build` | ☑ | ☑ | ☑ |
| 55 | `mrna_linker_catalogue` | ☑ | ☑ | ☑ |
| 56 | `mrna_linker_join` | ☑ | ☑ | ☑ |
| 57 | `mrna_linker_junction_kmers` | ☑ | ☑ | ☑ |
| 58 | `mrna_modified_duplex_free_energy` | ☑ | ☑ | ☑ |
| 59 | `mrna_modified_free_energy` | ☑ | ☑ | ☑ |
| 60 | `mrna_modified_substitute` | ☑ | ☑ | ☑ |
| 61 | `mrna_polya_analyze` | ☑ | ☑ | ☑ |
| 62 | `mrna_polya_build` | ☑ | ☑ | ☑ |
| 63 | `mrna_signal_insert` | ☑ | ☑ | ☑ |
| 64 | `mrna_stability_assess` | ☑ | ☑ | ☑ |
| 65 | `mrna_unpaired_profile` | ☑ | ☑ | ☑ |
| 66 | `mrna_utr_analyze_five_prime` | ☑ | ☑ | ☑ |
| 67 | `mrna_utr_design_mirna_sites` | ☑ | ☑ | ☑ |
| 68 | `mrna_utr_library` | ☑ | ☑ | ☑ |
| 69 | `mrna_utr_screen_mirna_sites` | ☑ | ☑ | ☑ |
| 70 | `oligo_concentration_from_absorbance` | ☑ | ☑ | ☑ |
| 71 | `oligo_extinction_coefficient` | ☑ | ☑ | ☑ |
| 72 | `optimize_codons` | ☑ | ☑ | ☑ |
| 73 | `partial_digest` | ☑ | ☑ | ☑ |
| 74 | `primer_melting_temperature` | ☑ | ☑ | ☑ |
| 75 | `primer_melting_temperature_salt` | ☑ | ☑ | ☑ |
| 76 | `reduce_secondary_structure` | ☑ | ☑ | ☑ |
| 77 | `remove_restriction_sites` | ☑ | ☑ | ☑ |
| 78 | `restriction_digest` | ☑ | ☑ | ☑ |
| 79 | `restriction_digest_custom_enzyme` | ☑ | ☑ | ☑ |
| 80 | `restriction_map` | ☑ | ☑ | ☑ |
| 81 | `rscu` | ☑ | ☑ | ☑ |
| 82 | `sticky_cutters` | ☑ | ☑ | ☑ |
| 83 | `three_prime_stability` | ☑ | ☑ | ☑ |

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

### Workspace (Seqeron.Mcp.Workspace) — 10 tools

| # | tool | B | T | D |
|---:|---|:--:|:--:|:--:|
| 1 | `job_cancel` | ☑ | ☑ | ☑ |
| 2 | `job_list` | ☑ | ☑ | ☑ |
| 3 | `job_status` | ☑ | ☑ | ☑ |
| 4 | `provenance_block` | ☑ | ☑ | ☑ |
| 5 | `provenance_list` | ☑ | ☑ | ☑ |
| 6 | `workspace_describe` | ☑ | ☑ | ☑ |
| 7 | `workspace_info` | ☑ | ☑ | ☑ |
| 8 | `workspace_list` | ☑ | ☑ | ☑ |
| 9 | `workspace_read_text` | ☑ | ☑ | ☑ |
| 10 | `workspace_write_text` | ☑ | ☑ | ☑ |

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
