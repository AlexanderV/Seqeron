# Seqeron.Mcp.Alignment

MCP server — **Pairwise and multiple sequence alignment, overlap/assembly and approximate matching.**

Exposes **81 tools** — the same validated `Seqeron.Genomics` algorithms as the C# API, callable over
MCP. Every tool carries an explicit JSON input/output schema and a Schema+Binding test, with a
per-tool doc under [`docs/mcp/tools/alignment/`](../../../../docs/mcp/tools/alignment). Rollout status:
[`docs/mcp/MCP_STATUS.md`](../../../../docs/mcp/MCP_STATUS.md).

## Run

```bash
dotnet run --project Seqeron.Mcp.Alignment
```

Register it in any MCP client as a stdio server (`command: dotnet`, `args: ["run","--project","Seqeron.Mcp.Alignment"]`). New to MCP? The [hub guide](../../../../docs/mcp/README.md) lists all 11 servers and how to wire them up.

## Tools (77)

| Tool | Description |
|------|-------------|
| `alignment_statistics` | Computes match / mismatch / gap counts and percent identity, similarity, and gap percent for a previously produced pairwise alignment. |
| `assemble_de_bruijn` | Assembles input reads using a de Bruijn graph: shreds reads into k-mers, builds the (k-1)-mer node graph, traces non-branching paths into… |
| `assemble_de_bruijn_multik` | Iterative multi-k de Bruijn assembly after IDBA-UD (read-adjacency hash-graph edges, read alignment/correction between iterations, contigs of the previous k extended through iterative read k-mers). |
| `assemble_idba_ud` | The whole `idba_ud`: contig-graph multi-k assembly with `--pre_correction`, long reads / extra read levels and `ScaffoldGraph` scaffolding. |
| `assemble_de_bruijn_spades` | SPAdes-style k iteration (previous contigs as coverage-free trusted contigs) with the SPAdes graph simplification defaults: k-mer coverage model (cb auto, mean coverage), tip clipper, buffered parallel bulge remover, erroneous-connection remover, init cleaning, post simplification (self-conjugate disruptor, isolated edges, optional rcec / trusted bound) an optional early tip clipper, the default-on MismatchCorrection stage (`correctMismatches`) and the opt-in topology family (`topologySimplification`: tec / trec / thorn / multiplicity counting / ttc), `finalTipClipperCondition` and `deadEndCondition`; with `pairedInsertSize` (a paired-end library over the reads) the GapClosing stage (`gapCloser*` parameters). |
| `fit_spades_coverage_model` | SPAdes `KMerCoverageModel::Fit` / `GenomicInfoFiller`: EM fit of the (k+1)-mer coverage histogram (Nelder-Mead M step) giving ec_bound, mean coverage, low threshold, genome size. |
| `correct_reads_bayes_hammer` | SPAdes BayesHammer read error correction (k = 21 quality-aware k-mer statistics, Hamming components, Bayesian subclustering, solid k-mer expansion, best-first correction; reads without a solid k-mer are dropped); `assemble_de_bruijn_spades` `bayesHammer` runs it before the assembly. |
| `estimate_spades_pair_info` | SPAdes `PairInfoCount` stage on the final assembly graph: per paired-end library the mates are mapped on the edges (`BasicSequenceMapper`), the insert size is estimated from the pairs on one edge of length >= max(`min_edge_length_for_is_count`, N50) (mean/deviation, median/MAD, 80 % interval, histogram = `final.lib_data`) and the raw paired index (`LatePairedIndexFiller`, `raw_filter_threshold`, conjugate points) is returned; verified against the insert size block of real spades 3.15.5. |
| `estimate_spades_distances` | SPAdes `DistanceEstimation` on the result of `estimate_spades_pair_info`: clustered paired index over graph path lengths, `PairInfoImprover`, and the scaffolding index (`SmoothingDistanceEstimator`). |
| `estimate_spades_paths` | SPAdes `RepeatResolution` (PathExtend) on the result of `estimate_spades_distances`: `SimpleExtender` / `ScaffoldingPathExtender` per library, overlap removal, polishing, `contigs.fasta` and `scaffolds.fasta` (opt-in; incl. high-quality mate-pairs). |
| `resolve_repeats_with_read_pairs` | Velvet Pebble read-pair repeat resolution on the de Bruijn graph (unique unitigs joined through repeats; single-read connections, `-scaffolding` N jumps, two libraries incl. mate-pair/same-strand orientation; defaults = `velvetg`). |
| `resolve_repeats_with_long_reads` | Velvet Rock Band long-read repeat resolution (`readCoherentGraph`: long reads tracked along unitigs, unique nodes joined through repeats; `-long_cov_cutoff`; defaults = `velvetg`). |
| `assemble_olc` | Assembles input reads into contigs using the overlap–layout–consensus approach: detects pairwise suffix–prefix overlaps above thresholds,… |
| `assemble_string_graph` | Assembles reads with a string graph. Default layout `sga`: the real SGA pipeline (preprocess, overlap, assemble 0.10.15; contig order, strand, `contig-N` ids and `-variants.fa` of the real program); layout `compact-unitig` (single-strand, gapped, or on request): containment removal, dovetail overlap graph, Myers transitive reduction (fuzz), tip and bubble removal, unitig layout with majority-vote consensus. |
| `assembly_stats` | Computes assembly statistics (N50, longest contig, total length, assembled-reads accounting) for a precomputed list of contigs. |
| `calculate_coverage` | Maps each read to its best-matching position on the reference (≥ minOverlap matching bases) and returns per-base coverage depth as an int… |
| `compute_consensus` | Builds a consensus sequence from a list of pre-aligned reads (same length, '-' / 'N' ignored) by majority vote per column. |
| `damerau_alignment` | Optimal transposition-aware edit script turning sequence1 into sequence2 (Lowrance & Wagner 1975 trace). |
| `damerau_levenshtein_distance` | Edit distance with adjacent transpositions. |
| `edit_alignment` | Optimal global unit-cost (Levenshtein) alignment of query against target in edlib's convention: operations '=' match, 'X' mismatch, 'I' que… |
| `error_correct_reads` | Corrects substitution errors with the Musket k-mer spectrum corrector (Liu, Schmidt & Maskell 2013). k-mers with multiplicity >= minKmerFrequ… |
| `error_correct_reads_quake` | Quality-aware q-mer error correction of Quake (Kelley, Schatz & Salzberg 2010): quality-weighted q-mer counts, cut-off from the Quake coverage model or an explicit value, likelihood-ordered substitution search with a learned error model, BWA 3' trim, minimum read length. |
| `count_qmers` | Quake quality-weighted q-mer counts (count-qmers.cpp): product of `max(0.25, 1 − 10^(−Q/10))` over the k bases, canonical k-mers, N / weight ≤ 1e-4 skipped. |
| `estimate_quake_cutoff` | Quake coverage-model cut-off (cov_model_qmer.r): error-gamma + zeta-copy-number Normal mixture fitted by R-compatible BFGS; cut-off at the likelihood-ratio goal. |
| `find_all_overlaps` | Computes all suffix-of-i / prefix-of-j overlaps between read pairs above minOverlap length and minIdentity ratio. |
| `find_best_match` | Returns the single best (minimum-Hamming-distance) fixed-length window of pattern inside sequence. |
| `find_edit_end_positions` | Sellers (1980) k-differences search: reports every 0-based end position j in sequence at which some substring ending at j is within maxEdit… |
| `find_overlap_gapped` | Best-scoring gapped (affine-gap, ABySS `alignOverlap`) suffix/prefix overlap of two sequences; tolerates indels, accepted by matches >= minOverlap and matches/columns >= minIdentity. |
| `find_all_overlaps_gapped` | Gapped overlaps for all ordered read pairs. |
| `merge_sequences` | EMBOSS `merger`: overlap found by an end-gaps-free EDNAFULL alignment (gap 50/5), merged with the quality-window conflict rule on aligned columns. |
| `find_overlap` | Detects the longest suffix-of-sequence1 / prefix-of-sequence2 overlap satisfying minOverlap and minIdentity thresholds. |
| `find_with_edits` | Finds all approximate matches of pattern in sequence allowing up to maxEdits Levenshtein edits (insertions, deletions, substitutions) wit… |
| `find_with_mismatches` | Finds all occurrences of pattern inside sequence allowing up to maxMismatches substitutions (Hamming-style, fixed-length window). |
| `format_alignment` | Renders a human-readable visual alignment (BLAST-style three-line block with '|' for matches, '.' for mismatches, ' ' for gaps), wrapped… |
| `frequent_kmers_with_mismatches` | Finds the most-frequent k-mers within sequence allowing up to d mismatches (counts each k-mer plus all its DNA neighbors at Hamming dista… |
| `frequent_kmers_with_mismatches_and_revcomp` | Frequent words with mismatches and reverse complements (ROSALIND BA1J): all DNA k-mers P maximising Count_d(sequence, P) + Count_d(sequence… |
| `global_align` | Performs global pairwise alignment using the Needleman–Wunsch dynamic programming algorithm (aligns full length of both sequences end-to-… |
| `local_align` | Performs local pairwise alignment using the Smith–Waterman algorithm (finds best-scoring substring alignment, with zero floor). |
| `merge_contigs` | Concatenates two contigs, collapsing the specified suffix/prefix overlap of overlapLength bases. |
| `multiple_align` | Anchor-based progressive multiple sequence alignment: picks a center sequence by 4-mer cosine similarity, builds a suffix tree on it, and… |
| `quality_trim_reads` | Trims the 3' end of quality-encoded reads with the BWA/cutadapt running-sum rule (single cutoff = cutadapt `-q C`; the 5' end only when `cutoffFront` is given); optional `--nextseq-trim` / `--poly-a`; returns trimmed qualities; encoding auto-detected (IO `DetectEncoding`) when `phredOffset` is omitted. |
| `scaffold_contigs` | Builds scaffolds by joining contigs using paired-end link records, inserting gapCharacter between linked contigs to span the indicated ga… |
| `estimate_gap_size` | Maximum-likelihood gap size between two contigs from spanning mate pairs (GapEst, Sahlin et al. 2012), corrected for truncation by the contig ends; with `logNormalMu`/`logNormalSigma` BESST's log-normal gap estimator. |
| `estimate_insert_size` | Library insert-size mean/stddev from mapped-pair template lengths as BESST does: tail trimming (1.5 x MaxObsDistr), contig-length bias weights, skewness/median/mode and the log-normal decision (Sahlin et al. 2012/2014; BESST 2.2.8 libmetrics). |
| `build_scaffold_links` | Scaffolding links from aligned read pairs with SSPACE-Basic's counting, `-k` / `-a` / `-z` filters and layout (Boetzer et al. 2011); output feeds `scaffold_contigs`. |
| `build_scaffold_links_from_pairs` | End-to-end SSPACE links from unaligned read pairs: mates placed with the Bowtie 2 end-to-end model (unique, as `bowtie -m 1`), then `build_scaffold_links`. |
| `bundle_mate_edges` | Bundles mate-edges between the same two contig ends (Huson, Reinert & Myers 2002 section 2.2): inverse-variance mean length, sigma and weight. |
| `semi_global_align` | Performs semi-global (fitting / glocal) pairwise alignment with free end gaps in sequence2; |
| `sequence_identity` | Computes percent-identity (fraction in [0,1]) between two equal-length sequences via case-insensitive position-by-position comparison. |
| `bowtie_mapq2` | Bowtie 2 mapping quality (BowtieMapq2) from the best / second-best alignment scores and the read length. |
| `build_de_bruijn_graph` | Textbook single-strand de Bruijn graph of the reads (out-adjacency list over (k-1)-mer nodes, multiedges kept). |
| `estimate_kmer_cutoff` | Musket's default trusted k-mer cut-off (valley of the k-mer multiplicity histogram, always >= 3) from reads or a histogram. |
| `find_maximal_non_branching_paths` | Maximal non-branching paths and isolated cycles of a directed graph (Compeau & Pevzner, Rosalind BA3M). |
| `kmer_multiplicity_histogram` | Musket k-mer multiplicity histogram (number of distinct canonical k-mers occurring exactly m times). |
| `mate_edge_length` | Mate-edge length l(e) = m - (l(B) - p1(f)) - p1(g) of one mate pair (Huson, Reinert & Myers 2002). |
| `nextseq_trim_index` | 3' stop index of cutadapt --nextseq-trim (two-colour dark-cycle G bases count as low quality). |
| `poly_a_trim_index` | Cut index of the cutadapt --poly-a trimmer (poly-A tail, or poly-T head with revcomp). |
| `trim_adapters` | cutadapt adapter removal: 3' (-a), 5' (-g), 5'/3' (-b), non-internal and anchored adapters, error-tolerant semi-global alignment with IUPAC adapters, best adapter per round, `--times`. |
| `find_adapter_match` | Best adapter match in one read without trimming (cutadapt `MultipleAdapters.match_to`; same adapter notation as `trim_adapters`). |
| `trim_read_pairs` | cutadapt 4.4 pipeline for single-end, paired-end and interleaved reads: `-u/-U`, `--nextseq-trim`, `-q/-Q`, `-a/-g/-b` + `-A/-G/-B`, `--pair-adapters`, `-l`, `--trim-n`, filters `-m/-M/--max-n/--max-ee/--discard-trimmed/--discard-untrimmed` with `--pair-filter`; returns the surviving reads and cutadapt's read counts. |
| `protein_local_align` | Exhaustive local protein alignment (Smith-Waterman-Gotoh, NCBI BLOSUM62, affine gaps 11 + k). |
| `blast_evalue` | BLOSUM62 Karlin-Altschul parameters, bit score, length adjustment, E-value and Spouge finite-size E-value of a raw protein alignment score. |
| `blast_karlin_p_to_e` | `BLAST_KarlinPtoE`: E = -ln(1 - p) with the BLAST_Log1p series. |
| `quality_trim_index` | Cut interval [start, stop) of the cutadapt/BWA running-sum quality trim of one read from its Phred scores. |
| `align_read` | Places one read on a reference with the gapped Bowtie 2 model: position, CIGAR, score, second-best score and MAPQ; `heuristic = true` selects the Bowtie 2 seed-extension search. |
| `bwa_mem` | bwa 0.7.17 `mem`, single and paired end: SAM records (CIGAR, MD, NM, AS, XS, SA, XA, flags, pair MAPQ), `-x pacbio/ont2d/intractg`. |
| `align_read_pair` | Aligns a read pair with the Bowtie 2 paired-end heuristic: mate rescue in the -I/-X window, concordant / discordant / unpaired selection, pair MAPQ, TLEN, SAM flags. |
| `align_read_multi` | Aligns one read with the Bowtie 2 heuristic search and returns every SAM record of `-k N` / `-a` (flag 256 for secondary records, MAPQ 255, `XS`, `XM/XO/XG/NM`, `MD:Z`, `ZS`), `-N 1` seed mismatches, `--dpad`, up-front flags. |
| `bowtie_min_score` | Bowtie 2 minimum valid score: `--score-min` function (default L,-0.6,-0.6) at the read length, truncated toward zero. |
| `clean_string_graph` | SGA assemble graph clean-up on a reduced string graph: edge cap, tip trimming, small-repeat resolution, bubble smoothing. |
| `gap_observation_std_dev` | BESST `stddev_given_d`: standard deviation of spanning-pair distances given the gap between two contigs. |
| `place_read_pairs` | Places both mates of read pairs on contigs (SSPACE mapping step, Bowtie 2 model) as placements for `build_scaffold_links`. |
| `transitive_reduce_string_graph` | Myers (2005) Algorithm 1 transitive edge reduction of a string graph (SGA `SGTransitiveReductionVisitor`). |
| `transitive_reduce_links` | Transitive reduction of bundled scaffold links (Huson, Reinert & Myers 2002, section 2.3). |
| `find_overlaps_fm_index` | SGA `sga overlap` on a read set: FM-index (BWT + backward search) overlap blocks, exact or seeded mismatch search, irreducible filter, containment flags. |
| `string_graph_stats` | SGA `SGGraphStatsVisitor`: vertices, edges, islands, tips, branching and simple vertices of a string graph. |
| `process_sga_string_graph` | SGA ASQG load + `SGIdenticalRemoveVisitor` / `SGContainRemoveVisitor` with remodelling (`remodelVertexForExcision`, `computeRequiredOverlaps`). |
| `process_sga_asqg` | Reads ASQG text as SGUtil::loadASQG does (jts/sga master SGUtil.cpp, SQG/ASQG.cpp, SQG.h): |
| `assemble_sga_asqg` | The whole of `sga assemble` 0.10.15 on ASQG text from `sga overlap` (containment rounds, simplify, trim, smoothing, contig renaming; `hashOrder` follows the real program's vertex order). |
| `sga_filter_reads` | `sga filter`: duplicate / substring removal, rare k-mer filter (k 27, x 3), optional homopolymer and low-complexity checks over the read set's FM-index; pass and discard FASTA. |

## Errors and logging

Input errors and documented refusals (the reference program's abort, an unsupported option combination, an invalid data file,
a limitation-policy stop) reach the client with their message; an unexpected internal error is reported only as
`An error occurred invoking '<tool>'`. stdout carries only JSON-RPC messages; all log lines go to stderr.
