# Seqeron.Mcp.Analysis

MCP server — **K-mer, motif, repeat, complexity, RNA-structure and comparative-genomics analysis.**

Exposes **197 tools** — the same validated `Seqeron.Genomics` algorithms as the C# API, callable over
MCP. Every tool carries an explicit JSON input/output schema and a Schema+Binding test, with a
per-tool doc under [`docs/mcp/tools/analysis/`](../../../../docs/mcp/tools/analysis). Rollout status:
[`docs/mcp/MCP_STATUS.md`](../../../../docs/mcp/MCP_STATUS.md).

## Run

```bash
dotnet run --project Seqeron.Mcp.Analysis
```

Register it in any MCP client as a stdio server (`command: dotnet`, `args: ["run","--project","Seqeron.Mcp.Analysis"]`). New to MCP? The [hub guide](../../../../docs/mcp/README.md) lists all 11 servers and how to wire them up.

## Tools (197)

| Tool | Description |
|------|-------------|
| `alphabet_pwm_score_pvalue` | Exact p-value of a score / exact score threshold of a p-value for a PWM over any alphabet (protein, RNA, …) built from aligned instances — the TFM-Pvalue engine of pwm_score_pvalue with K rows… |
| `alphabet_pwm_score_thresholds` | Score thresholds (FPR / FNR / balanced / patser) of an any-alphabet PWM from its discretised score distribution — Biopython pssm.distribution… |
| `analyze_gc_content` | Comprehensive GC report: overall GC content, GC/AT skew, content/skew variances, and windowed GC profiles (`fraction=true` for [0,1]; `ambiguity=remove\|ignore\|weighted` for Biopython `gc_fraction` IUPAC handling). |
| `analyze_kmers` | Aggregate k-mer statistics (Jellyfish stats fields): total, distinct (uniqueKmers/distinctKmers), singleton (count-1) k-mers, min/max/mean count, and Shannon entropy; optional Jellyfish -L/-U count filters and canonical (count -C) / acgtOnly modes. |
| `at_skew` | Whole-sequence AT skew = (A - T) / (A + T). |
| `base_pair_type` | Classification of an RNA base-pair candidate: WatsonCrick, Wobble, or null if bases cannot pair. |
| `bulge_loop_energy` | Free energy of an RNA bulge loop (special-C bonus, n=1 stacking, degeneracy entropy from numStates). |
| `calculate_ani` | Average Nucleotide Identity (ANI) between two genome sequences (fragment-and-match). |
| `can_pair` | Whether two RNA bases form a Watson-Crick (A-U, G-C) or wobble (G-U) pair. |
| `chou_fasman_assign` | Discrete Chou-Fasman (1978) per-residue H/E/T/C secondary-structure assignment; `ruleSet` Standard (default) or Graded1978. |
| `codon_frequencies` | Codon usage frequencies in the specified reading frame (0..2). |
| `coiled_coil_profile` | COILS score, probability and heptad position of every residue (ncoils per-residue output). |
| `compare_genomes` | Two-genome comparison: ortholog pairs, MCScanX syntenic blocks, breakpoint rearrangements, core/genome-specific counts, fraction of collinear genes. |
| `compression_ratio` | Estimate sequence repetitiveness as the normalized Lempel-Ziv complexity c/(n/log_b(n)). |
| `count_kmers` | Counts every k-mer (substring of length k) occurrence in a sequence; optional `canonical` (jellyfish -C) and `acgtOnly` modes. |
| `count_kmers_both_strands` | k-mer counts on the forward strand combined with counts on the reverse-complement strand (kPAL balance); optional `acgtOnly` (kPAL: N/IUPAC accepted, non-ACGT windows skipped). |
| `create_alphabet_pwm` | Build a log-odds position weight matrix over an arbitrary alphabet (protein, RNA, gapped DNA, …) from aligned instances — Biopython motifs.create(instances, alphabet).counts.normalize(pseudocounts).log_odds(background)… |
| `create_pwm` | Build a log-odds Position Weight Matrix (4×L; rows A,C,G,T) from aligned, equal-length DNA sequences (Biopython counts.normalize(pseudocounts).log_odds(background)): scalar pseudocount, per-base pseudocounts, or JASPAR pseudocounts… |
| `cumulative_gc_skew` | Cumulative GC skew along the sequence — minimum approximates origin and maximum approximates terminus of replication. |
| `dangling_end_energy` | 5' or 3' dangling-end stacking energy for an RNA helix end. |
| `dcj_distance` | Double-cut-and-join distance between two signed multichromosomal (linear / circular) genomes, optionally with an optimal sorting scenario; genes without an ortholog are removed, or with `countIndels` counted as segment insertions / deletions (DCJ-indel distance). |
| `detect_pseudoknots` | Identifies pseudoknots as crossing base pairs: i < i' < j < j' for pairs (i,j) and (i',j'). |
| `detect_rearrangements` | Rearrangement breakpoints between two gene orders (inversion / transposition / translocation / fusion / fission), the breakpoint distance and optionally deleted / inserted gene segments. |
| `dinucleotide_frequencies` | Frequency of each adjacent dinucleotide over the alphabet A/T/G/C/U. |
| `dinucleotide_ratios` | Karlin dinucleotide odds ratio ρ (single strand) or strand-symmetrized ρ* (`strandSymmetric=true`), optional Karlin over/under-representation classes (`includeRepresentation`). Not the CpG-island O/E. |
| `discover_motifs` | Overrepresented k-mers (de novo motif discovery) in a DNA sequence. |
| `disorder_propensity` | Returns the TOP-IDP propensity value for a single amino acid (Campen 2008); 0 (a placeholder, not a scale value) for anything but the 20 standard residues. |
| `dust_score` | DUST low-complexity score (BLAST-style, triplet-based) for a DNA sequence. |
| `entropy_profile` | Shannon entropy in sliding windows along the sequence; optional k-mer (block) entropy (`k`) and trailing partial windows (`includePartialWindow`). |
| `find_all_longest_repeats` | Every longest repeated substring of a DNA sequence (all length ties) with all positions; `bothStrands` gives the longest repeat classes over both strands (MUMmer repeat-match); IUPAC input accepted (B09 A2-36 / A2-33). |
| `find_longest_common_region_multi` | Longest substring shared by at least minSupport of N >= 2 sequences (k-common substring, Rosalind LCSM) with its first occurrence in each. |
| `find_repeat_pairs` | Maximal exact repeated pairs (MUMmer repeat-match list) on the forward strand and as reverse complements. |
| `find_approximate_direct_repeats` | Finds **all maximal k-mismatch (Hamming) direct repeats** (Kurtz et al. 2000 REPuter; Vmatch -h k): two copies of equal length length at 0-… |
| `find_approximate_tandem_repeats` | Finds approximate (imperfect / interrupted) tandem repeats with the **Tandem Repeats Finder** model (Benson 1999; TRF 4.10.0 trf File Match… |
| `find_clump_windows` | (L, t)-clump k-mers with the maximal runs of window starts in which they form clumps (same k-mer set as `find_clumps`). |
| `find_clumps` | Finds k-mers that occur at least minOccurrences times within any sliding window of size windowSize. |
| `find_common_regions` | Right-maximal common regions of two DNA sequences: for each start in sequence2 the single longest substring (length >= minLength) that also occurs in sequence1, distinct strings once, with the first occurrence in sequence1. Not every common substring. `mode` (RightMaximal / MaximalExactMatches / MaximalUniqueReference / MaximalUnique = mummer -maxmatch / -mumreference / -mum) and `strands` (mummer -r / -b) (B09 A2-30); IUPAC input accepted. |
| `find_conserved_clusters` | Gene clusters conserved in all genomes: common intervals, or gene teams when maxGap > 0. |
| `find_conserved_genes` | Tettelin et al. (2005) gene conservation of one strain in another from ssearch / fasta / tfasty `-m 8` results (>= 50% identity over >= 50% of the gene); ssearch can also be run natively. |
| `find_degenerate_motif` | Motif search with IUPAC ambiguity codes (N, R, Y, S, W, K, M, B, D, H, V). |
| `find_degenerate_repeats` | Finds **all maximal degenerate repeats** with at most maxDifferences differences (Kurtz et al. 2000 REPuter; Vmatch -e k / -h k, -p, -allma… |
| `find_direct_repeats` | Identical sequences appearing twice with a spacer between them. |
| `find_exact_motif` | Exact-match motif positions in a DNA sequence via suffix tree. |
| `find_inverted_repeats` | Sequences whose two arms are reverse-complement of each other (hairpin candidates). |
| `find_inverted_repeats_scored` | Finds inverted repeats with EMBOSS einverted (Durbin & Thierry-Mieg 1993; EMBOSS 6.6.0): a local alignment of the sequence against its reve… |
| `mash_bounds` | Mash error-bounds table (`mash bounds`): error of the Mash / screen distance for sketch sizes 100 - 1 000 000 and distances 0.05 - 0.4. |
| `mash_dist` | Mash distances of query files to reference files (`mash dist`: -t, -v, -d, -i, -n). |
| `mash_triangle` | Mash lower-triangular distance matrix or edge list (`mash triangle`: -E, -v, -d, -i, -n). |
| `mash_screen` | Mash containment of query sketches in a mixture of reads / contigs (`mash screen`: identity, shared-hashes, median-multiplicity, p-value, query-ID, comment; -w, -i, -v). |
| `mash_taxscreen` | Mash taxscreen: Kraken-style taxonomic report (LCA of the references that share a hash, clade / taxon counts) of a pool of sequences, with names.dmp / nodes.dmp. |
| `mash_sketch` | Mash sketch file (`mash sketch -o x.msh`: Cap'n Proto `MinHash.capnp`, byte for byte; genomes and read sets, -k -s -S -n -i -r -m -c -g -I -C -l): `msh:` + base64, accepted by the other Mash tools. |
| `mash_info` | `mash info` of a sketch file: header and table, -H, -t, -c (count histogram), -d (JSON). |
| `mash_paste` | `mash paste`: one sketch file of several (first file's parameters; incompatible files skipped, larger sketches reduced). |
| `nucmer_clusters` | MUMmer nucmer anchor clustering (`mummer -mum|-mumreference|-maxmatch | mgaps`: unique / maximal matches joined by diagonal difference and separation, cut into maximum-score chains); 700 related pairs equal the installed nucmer 3.23 pipeline (B09 A3-9a). |
| `nucmer` | MUMmer 3.23 nucmer: the whole pipeline (anchors, mgaps clusters, postnuc banded Smith-Waterman extension), the .delta file byte for byte (434 runs, all option families). |
| `delta_filter` | MUMmer 3.23 delta-filter: keeps the alignments of a delta file that survive -i -l -u -q -r -g -m -1 (rand() seeded with 1, as the program). |
| `show_coords` | MUMmer 3.23 show-coords: the alignment coordinates of a delta file (table, tab-delimited, btab; -b -c -d -H -I -k -l -L -o -q -r -T -B -g -G -w). |
| `show_aligns` | MUMmer 3.23 show-aligns: the alignments of one reference / query pair drawn as three rows (^ under a difference, . for an indel). |
| `show_snps` | MUMmer 3.23 show-snps: substitutions and indels of a nucmer delta file with buffer, distance, conflict counts and context. |
| `show_diff` | MUMmer 3.23 show-diff: breaks, gaps, jumps, inversions, duplications and sequence jumps read off the many-to-many mapping of a delta file. |
| `show_tiling` | MUMmer 3.23 show-tiling: tiles the aligned query contigs on the reference (path, alignments, XML, contig list, unusable contigs, pseudo molecule). |
| `dnadiff` | MUMmer 3.23 dnadiff: nucmer --maxmatch + delta-filter + show-coords / show-snps / show-diff and the report of two sequence sets. |
| `mummer` | MUMmer mummer: maximal exact matches (-mum / -mumreference / -maxmatch, -n -l -b -r -s -c -F -L), byte for byte. |
| `promer` | MUMmer promer: six-frame amino-acid alignments (BLOSUM 45 / 62 / 80) of two DNA files, delta file byte for byte. |
| `mummer_gaps` | MUMmer gaps: longest consistent set of matches and the others (mgaps format), byte for byte. |
| `delta2blocks` | MUMmer delta2blocks: alignments of a nucmer delta file as CIGAR lines (M / X / I / D). |
| `mummer_annotate` | MUMmer mummer-annotate: edit-distance alignment of the gaps of a gaps file with the error counts. |
| `run_mummer1` | MUMmer run-mummer1: mummer -mum -l 20 -r | gaps | mummer-annotate script, files .out .gaps .align .errorsgaps. |
| `run_mummer3` | MUMmer run-mummer3: mummer -mumreference -b -l 20 | mgaps | combineMUMs script, files .out .gaps .align .errorsgaps. |
| `repeat_match` | MUMmer repeat-match: maximal exact repeats (-n -f -t -E -V) in the order of the program's suffix tree, byte for byte. |
| `exact_tandems` | MUMmer exact-tandems: exact tandem repeats (repeat-match -t | sort | awk), the intended pipeline and the script as installed. |
| `mapview` | MUMmer mapview: FIG maps of show-coords -rl / mgaps alignments with genes (-d -f -m -n -p -v -x1 -x2 -g -I -Ir), byte for byte. |
| `mummerplot` | MUMmer mummerplot: gnuplot script and data files of delta / cluster / mummer / tiling alignments (every option), byte for byte. |
| `delta2maf` | MUMmer delta2maf: nucmer alignments as MAF (a score / s lines), byte for byte. |
| `nucmer2xfig` | MUMmer nucmer2xfig: xfig plot of a show-coords -c -l file, byte for byte. |
| `combine_mums` | MUMmer combineMUMs: extension and alignment of the mgaps clusters (-D -e -n -N -q -r -S -t -v -x -W), byte for byte. |
| `find_longdust_regions` | Finds low-complexity regions with **longdust** (Li & Li 2025; port of lh3/longdust 1.4-r97 ld_dust1/ld_dust2, MIT) — the k-mer generalisati… |
| `find_longest_common_region_mismatches` | Longest common substring with at most k mismatches (k-mismatch LCS) of two DNA sequences, optionally against the reverse complement (B09 A2-30). |
| `find_low_complexity_intervals` | Returns the **SDUST** low-complexity intervals (Morgulis et al. 2006; symmetric DUST) as 0-based half-open [start, end) pairs in ascending… |
| `find_low_complexity_regions` | Entropy-thresholded contiguous low-complexity DNA regions. |
| `find_microsatellites` | Short Tandem Repeats (STRs): 1-6 bp motif units repeated consecutively. |
| `find_motif_by_pattern` | Find all (overlapping) regex pattern matches in a protein sequence. |
| `find_motif_by_prosite` | Convert a PROSITE pattern to regex internally, then scan a protein sequence. |
| `find_open_reading_frames` | ORFs in all 6 frames (3 forward + 3 reverse-complement) from a start codon (default ATG) to the first in-frame stop of the chosen genetic code (default Standard TAA/TAG/TGA); nested ORFs, optional alternative starts / partial ORFs / NCBI ORFfinder 0.4.3 options measured on the binary (`ignoreNested` -n, `regionStart/End` -b/-e, `strand`, `orfFinderMinLength` -ml, tables 27/28/31) and length convention; coordinates in the scanned strand and on the input; IUPAC input (N runs) accepted — an ambiguous codon is a stop only when every concrete codon is, never a start. |
| `find_orthologs` | Reciprocal-best-hit ortholog pairs between two genomes by k-mer similarity. |
| `find_paralogs` | Within-genome paralog pairs (mutual best 5-mer hits). |
| `search_homology_hits` | All-hit protein (BLASTP-like) or nucleotide (BLASTN-like) search of genes against genes. |
| `find_inparanoid_groups` | InParanoid ortholog groups with in-paralogs and confidence values (built-in search or precomputed hits). |
| `find_palindromes` | Sequences identical to their reverse complement (restriction-site candidates); only A/C/G/T pair, windows with N / IUPAC codes are never reported. |
| `find_promoter_elements_by_matrix` | Scan a DNA sequence with the four Bucher (1990) promoter weight matrices (TATA box, cap/Inr, CCAAT box, GC box). cutoff "fpr" (default): JAS… |
| `find_protein_domains` | Detect common protein domains with EXACT PROSITE patterns: zinc finger C2H2 (PS00028), WD-repeats (PS00678), protein kinase ATP-bindin… |
| `find_protein_domains_hmm` | SH3, PDZ and WD40 domains by the bundled Pfam profile HMMs (hmmsearch --cut_ga), with E-values. |
| `find_protein_low_complexity_regions` | Low-complexity regions in a protein via the SEG algorithm (Wootton & Federhen 1993): sliding-window Shannon entropy in bits/residue, two-… |
| `find_protein_motifs` | Scan a protein sequence against the built-in PROSITE-style motif catalog (N-glycosylation, kinase phosphorylation sites, ATP/GTP P-loop,… |
| `find_reciprocal_best_hits` | Reciprocal best hits (RBH) by 5-mer similarity, or by protein or nucleotide (BLASTN) alignment bit score. |
| `find_regulatory_elements` | Scan for built-in regulatory motifs (TATA, CAAT, GC-box, Kozak, Shine-Dalgarno, poly(A), E-box, AP-1, NF-κB, CREB). |
| `find_regulatory_elements_both_strands` | Strand-annotated scan of the built-in regulatory library: every element on the given strand, plus the orientation-independent elements (CAA… |
| `find_repeats` | Repeated substrings of a DNA sequence with all 0-based positions (overlaps counted): every distinct substring of length >= minLength occurring at least twice (default), or only Gusfield maximal repeats (`maximalOnly`). `bothStrands` reports repeat classes over both strands (B09 A2-33); IUPAC input accepted (B09 A2-35). |
| `find_reverse_complement_repeats` | Finds **maximal exact reverse-complement repeat pairs**: copy 1 at firstPosition and copy 2 at secondPosition (both 0-based, firstPosition… |
| `find_rna_inverted_repeats` | Finds antiparallel complementary regions (potential RNA hairpin stems). |
| `find_shared_motifs` | k-mers present in at least minSequences of the input DNA sequences. |
| `find_sigma70_promoters` | Pair bacterial σ70 −35 and −10 boxes (Harley & Reynolds 1987: TTGACA / TATAAT, spacer 15–21 bp, 17 ± 1 in 92 % of promoters)… |
| `find_signal_peptide_cleavage_sites` | All signal-peptide cleavage sites above a score threshold, best first (EMBOSS sigcleave report). |
| `find_stem_loops` | Enumerates hairpin stem-loop candidates with stem, loop, and Turner 2004 free energy. |
| `find_supermaximal_repeats` | Finds **supermaximal repeats** (Gusfield 1997 §7.12.1; Vmatch -supermax): maximal repeats that never occur as a substring of another maxima… |
| `find_syntenic_blocks` | Collinear runs of orthologous genes between two genomes. |
| `find_tandem_repeats` | Exact tandem repeats (e.g., ATGATGATG): maximal runs of a primitive unit (minUnitLength..maxUnitLength) repeated >= minRepetitions times; IUPAC input accepted (units must be A/C/G/T only); approximate repeats: `find_approximate_tandem_repeats`. `canonicalRotation` reports the least rotation of each unit (B09 A2-34). |
| `flush_coaxial_stacking` | Coaxial stacking energy for two RNA helices with no intervening unpaired bases. |
| `gc_content_profile` | GC content in sliding windows along the sequence (`fraction=true` for [0,1]; `ambiguityMode=remove\|ignore\|weighted` for Biopython gc_fraction; `includePartialWindow`). |
| `gc_skew` | Whole-sequence GC skew = (G - C) / (G + C). |
| `generate_all_kmers` | Enumerate the entire k-mer space for an alphabet (default "ACGT"); result size alphabet.Length^k, at most 1,048,576 (4^10) k-mers per call. |
| `generate_cavener_consensus` | Degenerate IUPAC consensus of aligned equal-length DNA sequences by the Cavener (1987) rules (TRANSFAC / Biopython degenerate_consensus): s… |
| `generate_consensus` | IUPAC consensus sequence from aligned equal-length DNA sequences: bases above the per-position inclusion threshold (default >25%) form the NC-IUB symbol; if none passes, the tied most frequent bases. |
| `generate_dot_plot` | Dot plot of two sequences: matching words (dottup) or windowed substitution scores (dotmatcher). |
| `generate_dumb_consensus` | Majority-threshold consensus with Biopython SummaryInfo.dumb_consensus semantics: per column the most frequent non-gap residue is emitted i… |
| `hairpin_loop_energy` | Free energy of an RNA hairpin loop (Turner 2004 with special tri/tetra/hexaloops, terminal mismatch, all-C and special-GU adjustments). |
| `hmmalign` | Align protein sequences to one HMMER3 profile HMM (hmmalign 3.4). |
| `hmmsearch` | Search protein sequences with one or more HMMER3 profile HMMs (hmmsearch 3.4 options and defaults). |
| `hydrophobicity_profile` | Sliding-window Kyte-Doolittle hydropathy (ProtScale / Biopython protein_scale): optional `edgeWeight`, `convention` (Standard\|Biopython), `strict`, `normalizeScale`, `scale`, `weightModel` (Linear\|Exponential). |
| `internal_loop_energy` | Free energy of a generic RNA internal loop (Turner 2004; |
| `is_disorder_promoting` | Whether an amino acid is in Dunker's disorder-promoting set {A, R, G, Q, S, P, E, K} (Dunker 2001). |
| `kmer_d2_statistics` | Background-adjusted D2* / D2S statistics, d2* / d2S dissimilarities, Markov orders used and per-sequence BIC values; optional `markovOrder`, `bothStrands` (CAFE -R). |
| `kmer_distance` | Euclidean distance between k-mer frequency vectors of two sequences; optional `metric` (squared_euclidean_counts, manhattan, chebyshev, canberra, cosine, d2, d2star, d2shepherd, jensen_shannon, euclidean_counts, ev = spaced -d EV with pattern 1^k), `markovOrder` (background of d2star/d2shepherd) and `bothStrands` (CAFE -R d2star/d2shepherd; spaced reverse-complement mode for ev). |
| `kmer_frequencies` | Normalized k-mer counts (each value in [0,1], summing to 1); optional `canonical` (jellyfish count -C) / `acgtOnly` (kPAL/Jellyfish). |
| `kmer_jaccard` | k-mer Jaccard index of the distinct k-mer sets (exact, or Mash MinHash estimate with `sketchSize` > 0, then also Mash x/s and p-value), the Mash distance and the exact containment indices; optional `canonical` / `acgtOnly` (Mash/sourmash k-mers); optional `scaled` (1..4294967295, with `canonical` = true) = sourmash FracMinHash estimates (Jaccard, `contained_by`, `maxContainment`), plus `angularSimilarity` and the weighted containments (sourmash `contained_by_weighted`) with `trackAbundance`. |
| `kmer_positions` | Zero-based positions of all (overlapping) occurrences of a k-mer. |
| `kmer_spectrum` | Frequency-of-frequencies: for each occurrence count, how many distinct k-mers reach that count; optional `canonical`/`acgtOnly` and jellyfish histo `low`/`high`/`increment`/`full` (adds `histogram`). |
| `kmers_with_min_count` | k-mers occurring at least minCount (and, if given, at most maxCount) times — jellyfish dump -L/-U — sorted by count descending, ties by k-mer; optional `canonical`/`acgtOnly`. |
| `lempel_ziv_complexity` | Returns the raw **Lempel–Ziv (1976) complexity** c — the number of components of the exhaustive history of the sequence (Lempel & Ziv 1976;… |
| `longdust_score` | Computes the **longdust** score of a whole sequence x (Li & Li 2025, arXiv:2509.07357; lh3/longdust): S_L(x) = Σ_t log c_x(t)! − f(ℓ(x)/4^k… |
| `mask_approximate_tandem_repeats` | Returns TRF's masked sequence (trf ... -m; TRF README: "every location that occurred in a tandem repeat changed to the letter 'N'"): every… |
| `mask_low_complexity` | Mask low-complexity windows (DUST-driven) of a DNA sequence with a chosen character. |
| `minimum_free_energy` | Zuker-style minimum free energy with Turner 2004 parameters (O(n³)). |
| `mismatch_coaxial_stacking` | Mismatch-mediated coaxial stacking energy: terminal mismatch + base + WC/GU bonus. |
| `most_frequent_kmers` | Returns all k-mers tied for the maximum occurrence count; optional `canonical` (jellyfish count -C) / `acgtOnly`. |
| `multibranch_loop_energy` | Free energy of an RNA multibranch loop (Turner 2004 affine model: offset + asymmetry + helix term + stacking + strain). |
| `alignment_summary_info` | Bio.Align.AlignInfo.SummaryInfo of Biopython 1.79: consensus, replacement dictionary, PSSM, information content; equal to the Biopython test values. |
| `msa_conservation` | Capra and Singh (2007) column conservation: Jensen-Shannon divergence (default), Shannon entropy, property / relative entropy, sum of pairs; window, gap penalty, Henikoff weights. |
| `parse_dot_bracket` | Parses dot-bracket notation into a list of base-pair coordinates. |
| `predict_chou_fasman` | Propensity profile: per-window mean Chou-Fasman helix/sheet/turn parameters (window 1 = per residue); not an assignment (see `chou_fasman_assign`). |
| `predict_coiled_coils` | Coiled-coil regions by the COILS method (probability per region). |
| `predict_disorder` | TOP-IDP disorder prediction (Campen 2008): per-residue scores plus contiguous IDR regions with subtype classification; uncalibrated confidence only with `includeConfidence=true` (Permissive mode). |
| `predict_low_complexity_seg` | SEG algorithm (Wootton & Federhen 1993/1996) for low-complexity protein regions: trigger window K1 + extension K2, probability-minimising trim; `seg` options `-t` (maxTrim), `-o` (mergeOverlaps), `-m` (minHighComplexityLength). |
| `predict_morfs` | Predicts Molecular Recognition Features as ordered dips (smoothed TOP-IDP disorder < 0.5) flanked by disorder on both sides, 10-70 residues (Cheng/Oldfield dip definition, Mohan 2006 length band; heuristic, not a trained predictor). |
| `predict_replication_origin` | Predicts replication origin and terminus from cumulative GC skew extrema (optional `circular`; `windowSize` = Grigoriev windowed diagram; `skewIndexWindow` adds the SkewIT Skew Index). |
| `predict_rna_structure` | Greedy non-overlapping stem-loop selection — produces dot-bracket notation, base pairs, stems, pseudoknots, and total MFE. |
| `predict_sigma70_promoters` | σ70 promoter prediction with the Promoter Calculator v1.0 (La Fleur, Hossain & Salis 2022, Nat Commun 13:5159; port of the authors' reference code)… |
| `predict_signal_peptide` | von Heijne (1986) weight-matrix signal-peptide cleavage-site prediction (EMBOSS sigcleave). |
| `predict_transmembrane_helices` | Transmembrane segments from the Kyte-Doolittle profile, or TopPred (`method="toppred"`) with ranked membrane topologies. |
| `prosite_expected_matches` | Expected number of random matches of a PROSITE pattern in a given number of residues (ScanProsite statistic). |
| `prosite_to_regex` | Translate a PROSITE pattern string to a .NET regex string. |
| `pwm_score_pvalue` | Exact p-value of a PWM score, P(S >= score) for a random background word (i.i.d. or order-m Markov table; TFM-Pvalue search options, exhaustive mode), or the exact score threshold of a p-value (smallest word score t with P(S >= t) <= pValue) — Touzet & Varré 2007 TFM-Pvalue… |
| `pwm_score_thresholds` | Score thresholds of a PWM from its discretised score distribution (Biopython Bio.motifs.thresholds.ScoreDistribution): background false-pos… |
| `reversal_distance` | Exact reversal distance between two gene orders: unsigned (branch and bound) or, with `signed`, Hannenhalli-Pevzner; linear or circular; optional sorting scenario. |
| `rna_complement_base` | Returns the RNA complement of a single base (Biopython `complement_rna`): A↔U, G↔C, T→A, IUPAC ambiguity codes complemented. |
| `rna_loop_energy` | Free energy of the single degree-2 loop closed by a base pair, by positions. |
| `rna_window_mfe` | Minimum free energy of every window of an RNA sequence in one pass. |
| `scan_prosite_database` | Scan a protein against the patterns and profiles of a prosite.dat file you supply (ps_scan -d, with -s, -p and -l). |
| `scan_prosite_profile` | Search a sequence with one PROSITE generalized profile you supply as text (pfsearch / pfscan). |
| `scan_with_alphabet_pwm` | Build a PWM over an arbitrary alphabet from aligned instances (as create_alphabet_pwm) and score every window of a sequence (Biopython pssm.calculate rule)… |
| `scan_with_pwm` | Scan a DNA sequence with a 4×L Position Weight Matrix; |
| `scan_with_pwm_both_strands` | Scan both strands of a DNA sequence with a 4×L PWM (rows A,C,G,T), as Biopython pssm.search(both=True): minus strand scored with the revers… |
| `spaced_word_distance` | Multiple-pattern spaced-word distance (Leimeister et al. 2014): mean over equal-weight patterns of the per-pattern word-vector distance (euclidean, jensen_shannon, euclidean_counts, …), or `ev` = spaced -d EV evolutionary distance (Morgenstern et al. 2015). Optional `acgtOnly` (spaced's reader and N-word rule; non-letters deleted) and `bothStrands` (spaced default reverse-complement mode). |
| `standardize_repeat_motif` | Standardizes a repeat unit two ways. canonicalClass — the MISA repeat-type class "considering sequence complementary" (misa.pl .statistics,… |
| `stem_energy` | Free energy of an RNA stem (Turner 2004 nearest-neighbor stacking + AU/GU terminal penalties). |
| `tandem_repeat_bernoulli_statistics` | Estimates the Tandem Repeats Finder Bernoulli-model parameters of a tandem-repeat tract (Benson 1999): **PM** (match probability) and **PI*… |
| `tandem_repeat_summary` | Aggregate statistics across all microsatellites in a DNA sequence. |
| `terminal_mismatch_energy` | Closing-pair × first-mismatch terminal stacking energy (Turner 2004). |
| `unique_kmers` | k-mers that occur exactly once in the sequence (Jellyfish "Unique", count == 1; not the distinct k-mers), in lexicographic order; optional `canonical`/`acgtOnly`. |
| `validate_dot_bracket` | Validates that all bracket symbols in a dot-bracket string are balanced. |
| `windowed_complexity` | Sliding-window Shannon entropy + linguistic complexity for a DNA sequence. |
| `windowed_gc_skew` | Sliding-window GC skew along a sequence; |
| `generate_random_rna` | Random RNA sequence (A, C, G, U) of a given length and GC fraction; deterministic with a seed. |
| `pseudoknot_orders` | Pseudoknot order of every base pair (biotite structure.pseudoknots / Smit et al. 2008: iterated maximum nested subset; Antczak et al. 2018 orders), t… |
| `rna_mfe_structure` | Minimum-free-energy secondary structure (Zuker DP traceback, Turner 2004, dangles d2; ViennaRNA RNAfold counterpart): dot-bracket, base pairs and MFE… |
| `rna_partition_function` | McCaskill partition function on the Turner 2004 model (ViennaRNA RNAfold -p counterpart): Z, ensemble free energy, base-pair and unpaired probabiliti… |
| `rna_pseudoknot_structure` | MFE structure that may contain canonical H-type pseudoknots (pknotsRG-mfe class csr-PK over the Turner 2004 d2 model, minimum-energy knot helices, op… |
| `rna_region_accessibility` | Probability that a contiguous RNA region is entirely unpaired in the McCaskill ensemble (Turner 2004), Z_open/Z (RNAplfold -u with W, L >= n), and it… |
| `rna_structure_energy` | Turner 2004 free energy (kcal/mol) of a given pseudoknot-free dot-bracket structure, with the same model as minimum_free_energy (ViennaRNA RNAeval -d… |
| `rna_structure_probability` | Boltzmann probability exp((G_ensemble - E_structure)/RT) of one structure in the McCaskill ensemble (ViennaRNA pr_structure). |
| `rna_to_dot_bracket` | Dot-bracket(-letter) rendering of a base-pair set, ViennaRNA vrna_db_from_ptable family assignment; inverse of parse_dot_bracket. |
| `rna_windowed_accessibility` | RNAplfold local partition function (Turner 2004): window-averaged probability that the u-nucleotide region ending at each position is unpaired (-W, -… |
| `classify_disorder_flavor` | MobiDB-lite 3.0 disorder flavor of a whole region's sequence (Necci 2020; Das & Pappu 2013 charge classes): Polyampholyte, PositivePolyelectrolyte, NegativePolyelectrolyte, CysteineRich, ProlineRich, GlycineRich, Polar or WeaklyCharged. |
| `disorder_flavor_subregions` | MobiDB-lite disorder-flavor sub-regions (7-residue window, morphology, runs >= 10; release V3 or V4) inside disordered regions. Without disorderedRegions the TOP-IDP regions of predict_disorder are used (the MobiDB-lite consensus itself is predict_mobidb_lite_consensus); wholeSequence annotates every residue. The low-complexity track defaults to SEG (12, 2.2, 2.5). |
| `predict_iupred2_long` | IUPred2 (long) per-residue disorder probability (energy estimation, IUPred2A iupred2a_lib). Needs the caller's licensed IUPred2A parameter tables. |
| `predict_anchor2` | ANCHOR2 (Meszaros 2018) per-residue probability of a disordered binding region. Needs the caller's licensed IUPred2A parameter tables. |
| `predict_morfs_anchor2` | Disordered binding regions: maximal runs with ANCHOR2 probability > 0.5 (0-based inclusive; score = mean probability). Needs the caller's licensed IUPred2A parameter tables. |
| `predict_iupred2_short` | IUPred2 (short) per-residue disorder probability for short disordered segments (IUPred2A iupred2a_lib mode 'short': neighbourhood 1-25, padded smoothing). Needs the caller's licensed IUPred2A tables including iupred2_short_energy_matrix and short_histogram. |
| `predict_iupred2_glob` | IUPred2 'glob' mode: per-residue disorder probability plus the globular domains (smoothed energy > 0.3, merged across gaps < 45, length >= 35; 0-based inclusive). Needs the caller's licensed IUPred2A tables. |
| `predict_iupred3` | IUPred3 (Erdos & Dosztanyi 2021) per-residue disorder probability: mode Long, Short or Glob, post-smoothing None, Medium (Savitzky-Golay window 19, order 5; the server default) or Strong (moving average 11). Needs the caller's licensed IUPred2A/IUPred3 tables. |
| `predict_iupred3_glob` | IUPred3 glob mode: smoothed per-residue scores plus the globular domains of the unsmoothed glob profile (0-based inclusive). Needs the caller's licensed tables. |
| `predict_iupred3_redox` | IUPred3 redox mode: the long-disorder profile with cysteines read as serine (reduced state) and the redox-sensitive regions where that profile exceeds the oxidised profile (0-based inclusive). Needs the caller's licensed tables. |
| `predict_morfchibi` | MoRFchibi 2.0 (MC2, Malhis & Gsponer) per-residue MoRF propensity: ensemble of four convolutional networks with prior correction and 5-point smoothing, evaluated in single precision as the PyTorch reference. Needs the caller's clone of github.com/NawarMalhis/MC2 (Models/MM0-3.cnn, Stuff/P.tsv, LNPPI.tsv, priors.tsv; no licence, not bundled). |
| `predict_globplot` | GlobPlot (Linding 2003) disorder score as run by MobiDB-lite: Russell/Linding propensity running sum differentiated by a TISEAN Savitzky-Golay filter (+-10); positive = disorder. Empty scores for a 1-residue sequence. |
| `predict_iupred1` | IUPred 1.0 long or short as run by MobiDB-lite (iupred_string), 4-decimal scores. Needs the caller's IUPred 1.0 files ss, histo, ss_casp, histo_casp (e.g. MobiDB-lite bin/IUPred; academic licence, not bundled). |
| `predict_disembl` | DisEMBL 1.4 hot loops and REM465 scores as run by MobiDB-lite (neural networks + Savitzky-Golay 8, clipped at 0). Needs the caller's DisEMBL source headers russel.h, bfactor.h, missing.h (GPL, not bundled). |
| `predict_mobidb_lite_consensus` | MobiDB-lite long-disorder consensus: >= 5 of 8 predictors (DisEMBL hot loops and REM465, ESpritz-D/-N/-X, GlobPlot, IUPred long/short) agree, morphology (3), merge of long IDRs, regions >= 20, flavor sub-regions. GlobPlot is always computed; IUPred 1.0 and DisEMBL when their directories are given or the server variables are set; every score vector can be supplied (ESpritz scores must be: closed-source program). Without all eight, force = true is required. |
