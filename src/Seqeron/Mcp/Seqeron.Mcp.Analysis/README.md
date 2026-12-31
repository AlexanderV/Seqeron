# Seqeron.Mcp.Analysis

MCP server — **K-mer, motif, repeat, complexity, RNA-structure and comparative-genomics analysis.**

Exposes **181 tools** — the same validated `Seqeron.Genomics` algorithms as the C# API, callable over
MCP. Every tool carries an explicit JSON input/output schema and a Schema+Binding test, with a
per-tool doc under [`docs/mcp/tools/analysis/`](../../../../docs/mcp/tools/analysis). Rollout status:
[`docs/mcp/MCP_STATUS.md`](../../../../docs/mcp/MCP_STATUS.md).

## Run

```bash
dotnet run --project Seqeron.Mcp.Analysis
```

Register it in any MCP client as a stdio server (`command: dotnet`, `args: ["run","--project","Seqeron.Mcp.Analysis"]`). New to MCP? The [hub guide](../../../../docs/mcp/README.md) lists all 11 servers and how to wire them up.

## Tools (181)

| Tool | Description |
|------|-------------|
| `alphabet_pwm_score_pvalue` | Exact p-value of a score / exact score threshold of a p-value for a PWM over any alphabet (protein, RNA, …) built from aligned instances — the TFM-Pvalue engine of pwm_score_pvalue with K rows… |
| `alphabet_pwm_score_thresholds` | Score thresholds (FPR / FNR / balanced / patser) of an any-alphabet PWM from its discretised score distribution — Biopython pssm.distribution… |
| `analyze_gc_content` | Comprehensive GC report: overall GC content, GC/AT skew, content/skew variances, and windowed GC profiles (`fraction=true` for [0,1]; `ambiguity=remove\|ignore\|weighted` for Biopython `gc_fraction` IUPAC handling). |
| `analyze_kmers` | Aggregate k-mer statistics (Jellyfish stats fields): total, distinct (uniqueKmers/distinctKmers), singleton (count-1) k-mers, min/max/mean count, and Shannon entropy; optional Jellyfish -L/-U count filters and canonical (count -C) / acgtOnly modes. |
| `assemble_spades_hmm` | SPAdes assembly followed by the HMM-guided gene-cluster stage (spades.py --custom-hmms / --corona / --bio). |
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
| `dyad_analysis` | RSAT dyad-analysis: over-represented spaced dyads M1 n{s} M2 (any / dr / ir / rep) with monad-based expected frequencies, z-scores and binomial occ_P / occ_E / occ_sig… |
| `entropy_profile` | Shannon entropy in sliding windows along the sequence; optional k-mer (block) entropy (`k`) and trailing partial windows (`includePartialWindow`). |
| `find_approximate_direct_repeats` | Finds **all maximal k-mismatch (Hamming) direct repeats** (Kurtz et al. 2000 REPuter; Vmatch -h k): two copies of equal length length at 0-… |
| `find_approximate_tandem_repeats` | Finds approximate (imperfect / interrupted) tandem repeats with the **Tandem Repeats Finder** model (Benson 1999; TRF 4.10.0 trf File Match… |
| `find_clump_windows` | (L, t)-clump k-mers with the maximal runs of window starts in which they form clumps (same k-mer set as `find_clumps`). |
| `find_clumps` | Finds k-mers that occur at least minOccurrences times within any sliding window of size windowSize. |
| `find_common_regions` | All common regions between two DNA sequences with length >= minLength. |
| `find_conserved_clusters` | Gene clusters conserved in all genomes: common intervals, or gene teams when maxGap > 0. |
| `find_conserved_genes` | Tettelin et al. (2005) gene conservation of one strain in another from ssearch / fasta / tfasty `-m 8` results (>= 50% identity over >= 50% of the gene); ssearch, fasta and tfasty (ports of FASTA 36.3.8i) can also be run natively. |
| `find_degenerate_motif` | Motif search with IUPAC ambiguity codes (N, R, Y, S, W, K, M, B, D, H, V). |
| `find_degenerate_repeats` | Finds **all maximal degenerate repeats** with at most maxDifferences differences (Kurtz et al. 2000 REPuter; Vmatch -e k / -h k, -p, -allma… |
| `find_direct_repeats` | Identical sequences appearing twice with a spacer between them. |
| `find_exact_motif` | Exact-match motif positions in a DNA sequence via suffix tree. |
| `find_inverted_repeats` | Sequences whose two arms are reverse-complement of each other (hairpin candidates). |
| `find_inverted_repeats_scored` | Finds inverted repeats with EMBOSS einverted (Durbin & Thierry-Mieg 1993; EMBOSS 6.6.0): a local alignment of the sequence against its reve… |
| `find_known_motifs` | Search for a user-provided set of motifs simultaneously. |
| `find_longdust_regions` | Finds low-complexity regions with **longdust** (Li & Li 2025; port of lh3/longdust 1.4-r97 ld_dust1/ld_dust2, MIT) — the k-mer generalisati… |
| `find_low_complexity_intervals` | Returns the **SDUST** low-complexity intervals (Morgulis et al. 2006; symmetric DUST) as 0-based half-open [start, end) pairs in ascending… |
| `find_low_complexity_regions` | Entropy-thresholded contiguous low-complexity DNA regions. |
| `find_microsatellites` | Short Tandem Repeats (STRs): 1-6 bp motif units repeated consecutively. |
| `find_motif` | All exact occurrences of a motif (case-insensitive) in a DNA sequence via suffix tree. |
| `find_motif_by_pattern` | Find all (overlapping) regex pattern matches in a protein sequence. |
| `find_motif_by_prosite` | Convert a PROSITE pattern to regex internally, then scan a protein sequence. |
| `find_open_reading_frames` | ORFs in all 6 frames (3 forward + 3 reverse-complement) starting ATG and ending TAA/TAG/TGA. |
| `find_orthologs` | Reciprocal-best-hit ortholog pairs between two genomes by k-mer similarity. |
| `find_paralogs` | Within-genome paralog pairs (mutual best 5-mer hits). |
| `search_homology_hits` | All-hit protein (BLASTP-like) or nucleotide (BLASTN-like) search of genes against genes. |
| `find_inparanoid_groups` | InParanoid ortholog groups with in-paralogs and confidence values (built-in search or precomputed hits). |
| `find_palindromes` | Sequences identical to their reverse complement (restriction-site candidates). |
| `find_promoter_elements_by_matrix` | Scan a DNA sequence with the four Bucher (1990) promoter weight matrices (TATA box, cap/Inr, CCAAT box, GC box). cutoff "fpr" (default): JAS… |
| `find_protein_domains` | Detect common protein domains with EXACT PROSITE patterns: zinc finger C2H2 (PS00028), WD-repeats (PS00678), protein kinase ATP-bindin… |
| `find_protein_domains_hmm` | SH3, PDZ and WD40 domains by the bundled Pfam profile HMMs (hmmsearch --cut_ga), with E-values. |
| `find_protein_low_complexity_regions` | Low-complexity regions in a protein via the SEG algorithm (Wootton & Federhen 1993): sliding-window Shannon entropy in bits/residue, two-… |
| `find_protein_motifs` | Scan a protein sequence against the built-in PROSITE-style motif catalog (N-glycosylation, kinase phosphorylation sites, ATP/GTP P-loop,… |
| `find_reciprocal_best_hits` | Reciprocal best hits (RBH) by 5-mer similarity, or by protein or nucleotide (BLASTN) alignment bit score. |
| `find_regulatory_elements` | Scan for built-in regulatory motifs (TATA, CAAT, GC-box, Kozak, Shine-Dalgarno, poly(A), E-box, AP-1, NF-κB, CREB). |
| `find_regulatory_elements_both_strands` | Strand-annotated scan of the built-in regulatory library: every element on the given strand, plus the orientation-independent elements (CAA… |
| `find_repeats` | All repeated substrings of length >= minLength in a DNA sequence, with their positions. |
| `find_reverse_complement_repeats` | Finds **maximal exact reverse-complement repeat pairs**: copy 1 at firstPosition and copy 2 at secondPosition (both 0-based, firstPosition… |
| `find_rna_inverted_repeats` | Finds antiparallel complementary regions (potential RNA hairpin stems). |
| `find_shared_motifs` | k-mers present in at least minSequences of the input DNA sequences. |
| `find_sigma70_promoters` | Pair bacterial σ70 −35 and −10 boxes (Harley & Reynolds 1987: TTGACA / TATAAT, spacer 15–21 bp, 17 ± 1 in 92 % of promoters)… |
| `find_signal_peptide_cleavage_sites` | All signal-peptide cleavage sites above a score threshold, best first (EMBOSS sigcleave report). |
| `find_stem_loops` | Enumerates hairpin stem-loop candidates with stem, loop, and Turner 2004 free energy. |
| `find_supermaximal_repeats` | Finds **supermaximal repeats** (Gusfield 1997 §7.12.1; Vmatch -supermax): maximal repeats that never occur as a substring of another maxima… |
| `find_syntenic_blocks` | Collinear runs of orthologous genes between two genomes. |
| `find_tandem_repeats` | Consecutive repeating units (e.g., ATGATGATG) of unit-length >= minUnitLength repeated >= minRepetitions times. |
| `flush_coaxial_stacking` | Coaxial stacking energy for two RNA helices with no intervening unpaired bases. |
| `gc_content_profile` | GC content in sliding windows along the sequence (`fraction=true` for [0,1]; `ambiguityMode=remove\|ignore\|weighted` for Biopython gc_fraction; `includePartialWindow`). |
| `gc_skew` | Whole-sequence GC skew = (G - C) / (G + C). |
| `generate_all_kmers` | Enumerate the entire k-mer space for an alphabet (default "ACGT"); result size alphabet.Length^k, at most 1,048,576 (4^10) k-mers per call. |
| `generate_cavener_consensus` | Degenerate IUPAC consensus of aligned equal-length DNA sequences by the Cavener (1987) rules (TRANSFAC / Biopython degenerate_consensus): s… |
| `generate_consensus` | IUPAC consensus sequence from aligned equal-length DNA sequences: bases above the per-position inclusion threshold (default >25%) form the NC-IUB symbol; if none passes, the tied most frequent bases. |
| `generate_decipher_consensus` | Consensus with Bioconductor DECIPHER ConsensusSequence semantics (DNA, RNA or protein): at each position the least frequent characters are dropped while they represent less than 'threshold'… |
| `generate_dot_plot` | Dot plot of two sequences: matching words (dottup) or windowed substitution scores (dotmatcher). |
| `generate_dumb_consensus` | Majority-threshold consensus with Biopython SummaryInfo.dumb_consensus semantics: per column the most frequent non-gap residue is emitted i… |
| `generate_emboss_consensus` | Scoring-matrix plurality consensus of an alignment, identical to EMBOSS 6.6.0 'cons' (EDNAFULL for nucleotides, EBLOSUM62 for proteins; N/X where no residue reaches the plurality; residueType 'auto', padRaggedRows)… |
| `generate_random_rna` | Random RNA sequence with a target GC content. |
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
| `minimum_free_energy` | Zuker-style minimum free energy with Turner 2004 parameters by default (see `model`) (O(n³)). |
| `mismatch_coaxial_stacking` | Mismatch-mediated coaxial stacking energy: terminal mismatch + base + WC/GU bonus. |
| `most_frequent_kmers` | Returns all k-mers tied for the maximum occurrence count; optional `canonical` (jellyfish count -C) / `acgtOnly`. |
| `multibranch_loop_energy` | Free energy of an RNA multibranch loop (Turner 2004 affine model: offset + asymmetry + helix term + stacking + strain). |
| `oligo_analysis` | RSAT oligo-analysis over-representation of the k-mers of one DNA sequence (or a set with extraSequences): occurrences, expected frequency under a background model (equipr… |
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
| `pseudoknot_orders` | Assign pseudoknot orders to RNA base pairs and render dot-bracket-letter notation. |
| `pwm_score_pvalue` | Exact p-value of a PWM score, P(S >= score) for a random background word (i.i.d. or order-m Markov table; TFM-Pvalue search options, exhaustive mode), or the exact score threshold of a p-value (smallest word score t with P(S >= t) <= pValue) — Touzet & Varré 2007 TFM-Pvalue… |
| `pwm_score_thresholds` | Score thresholds of a PWM from its discretised score distribution (Biopython Bio.motifs.thresholds.ScoreDistribution): background false-pos… |
| `reversal_distance` | Exact reversal distance between two gene orders: unsigned (branch and bound) or, with `signed`, Hannenhalli-Pevzner; linear or circular; optional sorting scenario. |
| `rna_complement_base` | Returns the RNA complement of a single base (Biopython `complement_rna`): A↔U, G↔C, T→A, IUPAC ambiguity codes complemented. |
| `rna_loop_energy` | Free energy of the single degree-2 loop closed by a base pair, by positions. |
| `rna_mfe_structure` | Minimum-free-energy RNA secondary structure (RNAfold counterpart). |
| `rna_partition_function` | McCaskill equilibrium partition function of an RNA (Turner 2004 by default; ViennaRNA `RNAfold -p` counterpart). |
| `rna_pseudoknot_structure` | MFE RNA structure that may contain canonical H-type pseudoknots (pknotsRG class). |
| `rna_region_accessibility` | Probability that a contiguous RNA region is entirely unpaired in the equilibrium ensemble (structural accessibility), with its opening energy. |
| `rna_structure_energy` | Nearest-neighbour free energy (Turner 2004 by default, see `model`) of a given RNA secondary structure (RNAeval counterpart). |
| `rna_structure_probability` | Boltzmann probability of one RNA structure within its equilibrium ensemble. |
| `rna_to_dot_bracket` | Render a base-pair set as dot-bracket(-letter) notation. |
| `rna_window_mfe` | Minimum free energy of every window of an RNA sequence in one pass. |
| `rna_windowed_accessibility` | RNAplfold local partition function: window-averaged probability that a u-nucleotide region ending at each position is unpaired, plus window-averaged base-pair probabilities. |
| `scan_prosite_database` | Scan a protein against the patterns and profiles of a prosite.dat file you supply (ps_scan -d, with -s, -p and -l). |
| `scan_prosite_profile` | Search a sequence with one PROSITE generalized profile you supply as text (pfsearch / pfscan). |
| `scan_with_alphabet_pwm` | Build a PWM over an arbitrary alphabet from aligned instances (as create_alphabet_pwm) and score every window of a sequence (Biopython pssm.calculate rule)… |
| `scan_with_pwm` | Scan a DNA sequence with a 4×L Position Weight Matrix; |
| `scan_with_pwm_both_strands` | Scan both strands of a DNA sequence with a 4×L PWM (rows A,C,G,T), as Biopython pssm.search(both=True): minus strand scored with the revers… |
| `shared_motifs_significance` | RSAT oligo-analysis matching-sequence statistics: k-mers (or reverse-complement pairs) present in at least minSequences of the input DNA se… |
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
| `predict_disorder_domains` | metapredict domain decomposition: splits a per-residue disorder score (any predictor, or the metapredict network score of a sequence) into disordered regions and folded domains (Savitzky-Golay smoothing, threshold, gap closure, minimum IDR size, relaxed re-evaluation of folded gaps); network file from networkPath / SEQERON_METAPREDICT_DATA. |
| `predict_disorder_metapredict` | metapredict (Emenecker 2021; V2 2022; V3 2024) per-residue consensus-disorder score: one-hot bidirectional LSTM (V1 5x1, V2 10x2, V3 52x2 + LayerNorm) with a linear read-out, clipped to [0,1]; default thresholds V1 0.42, V2/V3 0.5. Needs the caller's network file from the metapredict PyPI package (weights not bundled). |
| `predict_espritz` | ESpritz (Walsh 2012) per-residue disorder score of flavour D / N / X (BRNN 3.01 ensemble) with the MobiDB-lite threshold and states; needs the caller's ESpritz files (espritzDirectory / SEQERON_ESPRITZ_DATA). |
| `predict_globplot` | GlobPlot (Linding 2003) disorder score as run by MobiDB-lite: Russell/Linding propensity running sum differentiated by a TISEAN Savitzky-Golay filter (+-10); positive = disorder. Empty scores for a 1-residue sequence. |
| `predict_iupred1` | IUPred 1.0 long or short as run by MobiDB-lite (iupred_string), 4-decimal scores. Needs the caller's IUPred 1.0 files ss, histo, ss_casp, histo_casp (e.g. MobiDB-lite bin/IUPred; academic licence, not bundled). |
| `predict_disembl` | DisEMBL 1.4 hot loops and REM465 scores as run by MobiDB-lite (neural networks + Savitzky-Golay 8, clipped at 0). Needs the caller's DisEMBL source headers russel.h, bfactor.h, missing.h (GPL, not bundled). |
| `predict_mobidb_lite_consensus` | MobiDB-lite long-disorder consensus: >= 5 of 8 predictors (DisEMBL hot loops and REM465, ESpritz-D/-N/-X, GlobPlot, IUPred long/short) agree, morphology (3), merge of long IDRs, regions >= 20, flavor sub-regions. GlobPlot is always computed; IUPred 1.0 and DisEMBL when their directories are given or the server variables are set; every score vector can be supplied (ESpritz scores must be: closed-source program). Without all eight, force = true is required. |
| `predict_plddt` | metapredict predict_pLDDT: per-residue predicted AlphaFold2 pLDDT (0-100, 0-1 fraction, or rescaled disorder score) from the caller's V1 / V2 network file (networkPath / SEQERON_METAPREDICT_DATA). |
| `predict_foldindex` | FoldIndex (Uversky charge-hydropathy) per-residue unfolded-region score, window 51; reproduces sherlocc.pl with sherloccRounding. |
| `predict_compositional_bias_flps` | fLPS (Harrison 2017) single-, multiple-residue and whole-sequence compositional bias with binomial P-values; reproduces fLPS.c output (short / long / masked). |
| `predict_isunstruct` | IsUnstruct 2.02 Ising-model probability that each residue is unstructured (pattern option all / hisTagOnly / none). |
| `predict_dynamine` | DynaMine backbone / side-chain S2 order parameters and PPII, coil, sheet, helix propensities from the sequence alone (b2bTools 3.0.9 additive window models; type all / one). |
| `predict_ronn` | RONN (BioJava JRONN numerics, ten bio-basis-function networks): per-residue probability of disorder, call and regions; prior default 0.53. |
| `predict_efoldmine` | EFoldMine (Raimondi 2017) per-residue early-folding probability from the sequence alone (DynaMine tracks through the b2bTools SVC) with the 0.169 threshold calls; bundled GPL-3 tables. |
| `predict_psipred_single` | PSIPRED 4.1 secondary structure of one sequence (seq2mtx + psipred + psipass2): states C / H / E and probabilities; needs the caller's PSIPRED data/ directory (`psipredDirectory` or `SEQERON_PSIPRED_DATA`). |
| `predict_disomine` | DisoMine (Orlando 2022) per-residue disorder probability: DynaMine + EFoldMine + PSIPRED features through the b2bTools GRU; needs the PSIPRED data/ directory. |
| `predict_disopred3` | DISOPRED 3.1 disorder score / call and protein-binding residues from a PSI-BLAST profile or a single-sequence profile; needs the caller's DISOPRED data/ and dso_lib (`dataDirectory` / `SEQERON_DISOPRED_DATA`, `libraryDirectory` / `SEQERON_DISOPRED_LIB`). |
| `predict_metapredict_all` | metapredict predict_all: disorder V1-V3 and pLDDT V1-V2 of one sequence from the caller's metapredict install (SEQERON_METAPREDICT_DATA). |
| `percent_disorder` | metapredict percent_disorder: percentage of disordered residues by threshold or by the IDRs of the domain decomposition. |
| `predict_disorder_metapredict_fasta` | metapredict predict_disorder_fasta: per-residue disorder of every FASTA record (protfasta invalid-sequence handling). |
| `predict_plddt_fasta` | metapredict predict_pLDDT_fasta: per-residue predicted pLDDT of every FASTA record (protfasta invalid-sequence handling). |
