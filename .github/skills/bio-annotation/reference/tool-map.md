# bio-annotation tool map — ~197 tools by family

Human index for the **Annotation** (97) + **Analysis** (100) servers. Grouped by workflow family.
Each row: `tool` · server · one-line purpose · `Method ID`. Open the per-tool doc for the full I/O
schema — **point, don't duplicate**: docs live at `docs/mcp/tools/{annotation,analysis}/<tool>.md`.

Servers: `A` = Annotation, `X` = Analysis. `⚠` = guarded / documented-limited (see
[`pipelines.md`](pipelines.md) → Envelope).

> This is a hand-curated router. The **canonical generated index** (all tools with links) is
> `_generated/tools.md`, produced by `scripts/skills/gen-catalog.py`. If a tool is missing here,
> use `seqeron-discovery` (`python3 scripts/skills/find-tool.py <kw> --server annotation|analysis`).

---

## 1. Structural annotation — ORFs / genes / promoters / RBS / GFF3 / codon

| Tool | Srv | Purpose | Method ID |
|---|---|---|---|
| `find_orfs` | A | ORFs across up to six frames | `GenomeAnnotator.FindOrfs` |
| `longest_orfs_per_frame` | A | Longest ORF per frame | `GenomeAnnotator.FindLongestOrfsPerFrame` |
| `find_open_reading_frames` | X | ORFs in all six frames (analysis path) | `GenomicAnalyzer.FindOpenReadingFrames` |
| `predict_genes` | A | ORF-based gene prediction | `GenomeAnnotator.PredictGenes` |
| `coding_potential` | A | CPAT hexamer coding-potential score | `GenomeAnnotator.CalculateCodingPotential` |
| `fickett_score` | A | Fickett TESTCODE coding statistic (whole sequence) | `GenomeAnnotator.CalculateFickettScore` |
| `fickett_scan` | A | Windowed Fickett TESTCODE (EMBOSS tcode) | `GenomeAnnotator.ScanFickettScore` |
| `cpat_coding_probability` | A | CPAT logistic coding probability (built-in human / mouse / fly models or user model) | `GenomeAnnotator.PredictCodingProbability`, `GenomeAnnotator.PredictBestCodingOrf` |
| `cpat_train` | A | Train a CPAT model from caller-supplied sequences | `GenomeAnnotator.CpatModel.Train` |
| `pooled_rscu` | A | Pooled relative synonymous codon usage over many CDSs | `GenomeAnnotator.GetCodonUsage` |
| `find_promoter_motifs` | A | −10 (Pribnow/TATA) + −35 boxes | `GenomeAnnotator.FindPromoterMotifs` |
| `find_ribosome_binding_sites` | A | Shine–Dalgarno upstream of ORFs | `GenomeAnnotator.FindRibosomeBindingSites` |
| `find_repetitive_elements` | A | Tandem + inverted repeats | `GenomeAnnotator.FindRepetitiveElements` |
| `codon_usage` | A | In-frame codon counts | `GenomeAnnotator.GetCodonUsage` |
| `codon_frequencies` | X | Codon usage frequencies | `SequenceStatistics.CalculateCodonFrequencies` |
| `parse_gff3` | A | Parse GFF3 → features | `GenomeAnnotator.ParseGff3` |
| `to_gff3` | A | Serialize gene annotations → GFF3 | `GenomeAnnotator.ToGff3` |

## 2. Variant calling + annotation + classification

| Tool | Srv | Purpose | Method ID |
|---|---|---|---|
| `call_variants` | A | SNPs+indels via global alignment | `VariantCaller.CallVariants` |
| `call_variants_from_alignment` | A | Variants from pre-aligned strings | `VariantCaller.CallVariantsFromAlignment` |
| `find_snps` | A | SNPs only (aligned) | `VariantCaller.FindSnps` |
| `find_snps_direct` | A | SNPs by direct positional compare | `VariantCaller.FindSnpsDirect` |
| `find_indels` | A | Indels (ins+del) | `VariantCaller.FindIndels` |
| `find_insertions` | A | Insertions only | `VariantCaller.FindInsertions` |
| `find_deletions` | A | Deletions only | `VariantCaller.FindDeletions` |
| `annotate_variants` | A | Call + annotate all variants (one shot) | `VariantCaller.AnnotateVariants` |
| `annotate_variant_on_transcripts` | A | VEP-like single-variant annotation | `VariantAnnotator.AnnotateVariant` |
| `classify_variant` | A | SNV/Ins/Del/MNV/Indel/Complex | `VariantAnnotator.ClassifyVariant` |
| `classify_mutation` | A | Transition/transversion/other | `VariantCaller.ClassifyMutation` |
| `normalize_variant` | A | Trim + classify | `VariantAnnotator.NormalizeVariant` |
| `predict_variant_effect` | A | Protein-level effect of a SNP in CDS | `VariantCaller.PredictEffect` |
| `predict_pathogenicity` | A | ACMG-like pathogenicity ⚠clinical | `VariantAnnotator.PredictPathogenicity` |
| `impact_level` | A | Consequence → High/Moderate/Low/Modifier | `VariantAnnotator.GetImpactLevel` |
| `calculate_conservation` | A | phyloP, phastCons and GERP RS scores under a caller-supplied neutral tree | `VariantAnnotator.CalculateConservation` |
| `find_conserved_elements` | A | Conserved element runs from scores | `VariantAnnotator.FindConservedElements` |
| `annotate_regulatory_elements` | A | Regulatory regions overlapping a variant | `VariantAnnotator.AnnotateRegulatoryElements` |
| `predict_tf_binding_change` | A | TF-binding score change from a SNV | `VariantAnnotator.PredictTfBindingChange` |
| `titv_ratio` | A | Ti/Tv from a variant list | `VariantCaller.CalculateTiTvRatio` |
| `variant_statistics` | A | Totals + Ti/Tv + density | `VariantCaller.CalculateStatistics` |
| `parse_vcf_variant` | A | VCF fields → Variant record | `VariantAnnotator.ParseVcfVariant` |
| `format_vcf_info` | A | Annotation → VCF INFO string | `VariantAnnotator.FormatAsVcfInfo` |
| `variants_to_vcf` | A | Variants → VCF v4.2 lines | `VariantCaller.ToVcfLines` |

## 3. Structural variants / CNV / breakpoints — owned by **seqeron-structural-variants** (see [../../seqeron-structural-variants/SKILL.md](../../seqeron-structural-variants/SKILL.md))

| Tool | Srv | Purpose | Method ID |
|---|---|---|---|
| `find_discordant_pairs` | A | Discordant read-pair SV signatures | `StructuralVariantAnalyzer.FindDiscordantPairs` |
| `cluster_discordant_pairs` | A | Cluster pairs → SV candidates | `StructuralVariantAnalyzer.ClusterDiscordantPairs` |
| `find_split_reads` | A | Split reads from soft-clipped CIGAR | `StructuralVariantAnalyzer.FindSplitReads` |
| `cluster_split_reads` | A | Cluster split reads → breakpoints | `StructuralVariantAnalyzer.ClusterSplitReads` |
| `find_split_read_breakpoints` | A | Two-sided split-read SV breakpoints (DELLY) | `StructuralVariantAnalyzer.FindSplitReadBreakpoints` |
| `assemble_breakpoint_sequence` | A | Assemble junction from clipped frags | `StructuralVariantAnalyzer.AssembleBreakpointSequence` |
| `find_microhomology` | A | Longest microhomology at a junction | `StructuralVariantAnalyzer.FindMicrohomology` |
| `identify_cnvs` | A | CN segments → del/dup SVs | `StructuralVariantAnalyzer.IdentifyCNVs` |
| `segment_copy_number` | A | Segment CN probes (CBS) | `StructuralVariantAnalyzer.SegmentCopyNumber` |
| `genotype_sv` | A | Genotype SV from support counts | `StructuralVariantAnalyzer.GenotypeSV` |
| `filter_svs` | A | Filter SVs by quality/support/length | `StructuralVariantAnalyzer.FilterSVs` |
| `merge_overlapping_svs` | A | Merge overlapping same-type SVs | `StructuralVariantAnalyzer.MergeOverlappingSVs` |
| `annotate_svs` | A | Annotate SVs w/ genes + impact | `StructuralVariantAnalyzer.AnnotateSVs` |
| `detect_rearrangements` | X | Breakpoints of signed gene-order perm | `ComparativeGenomics.DetectRearrangements` |

## 4. Motif discovery & scanning (DNA + protein)

| Tool | Srv | Purpose | Method ID |
|---|---|---|---|
| `discover_motifs` | X | De novo overrepresented k-mer motifs | `MotifFinder.DiscoverMotifs` |
| `oligo_analysis` | X | RSAT oligo-analysis: occ_P/occ_E/occ_sig vs equiprobable/Bernoulli/Markov/lexicon background, 1 or 2 strands; options zscore, -pseudo, -oneN/-onedeg, -calibN/-calib1, multi-sequence, protein / free-text input (`sequenceType`, -seqtype prot|other) | `MotifFinder.DiscoverMotifs` (RSAT overload) / `MotifFinder.AnalyzeOligos` / `MotifFinder.AnalyzeOligoStrings` |
| `dyad_analysis` | X | RSAT dyad-analysis: spaced dyads M1 n{s} M2 (any/dr/ir/rep), monad-based exp_freq, z-score, occ_P/occ_E/occ_sig | `MotifFinder.AnalyzeDyads` |
| `find_exact_motif` | X | Exact motif positions (suffix tree) | `MotifFinder.FindExactMotif` |
| `find_motif` | X | Exact motif occurrences | `GenomicAnalyzer.FindMotif` |
| `find_degenerate_motif` | X | IUPAC-degenerate matches | `MotifFinder.FindDegenerateMotif` |
| `find_known_motifs` | X | Search a set of known motifs at once | `GenomicAnalyzer.FindKnownMotifs` |
| `find_pattern_hits` | X | EMBOSS fuzznuc pattern language (classes, exclusions, repeats, ranges, anchors; mismatches; both strands) | `GenomicAnalyzer.FindPatternHits` |
| `fuzztran` | X | EMBOSS fuzztran (protein pattern search after six-frame translation) | `GenomicAnalyzer.FindTranslatedPatternHits` |
| `seqmatchall` | X | EMBOSS seqmatchall (all-against-all maximal exact word matches) | `GenomicAnalyzer.SeqMatchAll` |
| `seqretsetall` | X | EMBOSS seqretsetall: every set of the input (the sets of an alignment file, or one set of all the sequences) written as a set to the sequence output, with the features of the sequences. | `EmbossSequencePrograms.Seqretsetall` |
| `sizeseq` | X | EMBOSS sizeseq: the sequences of a set sorted by their length without gaps, shortest first or (descending) longest first. | `EmbossSequencePrograms.Sizeseq` |
| `splitsource` | X | EMBOSS splitsource: a sequence of its own for every source feature of every sequence, with the tags organism, strain and clone in the description. | `EmbossSequencePrograms.Splitsource` |
| `vectorstrip` | X | EMBOSS vectorstrip: strips the sequence of cloning vector at its 5-prime and 3-prime end, given a vectors file or two linker sequences. | `EmbossMotifProgramRunner.Run("vectorstrip")` |
| `tfscan` | X | EMBOSS tfscan: scans DNA sequences for transcription factor binding sites (the patterns of a factor file) and reports the hits. | `EmbossMotifProgramRunner.Run("tfscan")` |
| `showseq` | X | EMBOSS showseq: a nucleotide sequence displayed with translations of its frames, ticks, the complement, restriction sites, features and annotation one above the other. | `EmbossMotifProgramRunner.Run("showseq")` |
| `sixpack` | X | EMBOSS sixpack: a nucleotide sequence displayed with its six frame translations and the open reading frames it contains (the ORFs as protein sequences). | `EmbossOrfProgramRunner.Run("sixpack")` |
| `palindrome` | X | EMBOSS palindrome: inverted repeats (stems with a gap, mismatches allowed) of nucleotide sequences, listed with the arms and the pairing bars. | `EmbossRepeatProgramRunner.Run("palindrome")` |
| `einverted` | X | EMBOSS einverted: inverted repeats found by a dynamic-programming score along the diagonal of the sequence and its reverse complement. | `EmbossRepeatProgramRunner.Run("einverted")` |
| `dottup` | X | EMBOSS dottup: the word-match dot plot of two sequences, as the data file of -graph data. | `EmbossRepeatProgramRunner.Run("dottup")` |
| `dotpath` | X | EMBOSS dotpath: the non-overlapping word-match dot plot of two sequences, as the data file of -graph data. | `EmbossRepeatProgramRunner.Run("dotpath")` |
| `polydot` | X | EMBOSS polydot: the all-against-all dot plots of a sequence set in one picture, as the data file of -graph data. | `EmbossRepeatProgramRunner.Run("polydot")` |
| `megamerger` | X | EMBOSS megamerger (merge of two large overlapping DNA sequences by minimal word-match anchors; merged sequence + report) | `GenomicAnalyzer.MegaMerge` |
| `nucmer_clusters` | X | MUMmer nucmer anchor clustering (mummer MUM / MAM / MEM matches clustered by mgaps: diagonal difference, separation, maximum-score chains) | `GenomicAnalyzer.FindNucmerClusters` |
| `nucmer` | X | MUMmer 3.23 nucmer: the whole pipeline (anchors, mgaps clusters, postnuc banded Smith-Waterman extension), the .delta file byte for byte (434 runs, all option families). | `GenomicAnalyzer.Nucmer` |
| `delta_filter` | X | MUMmer 3.23 delta-filter: keeps the alignments of a delta file that survive -i -l -u -q -r -g -m -1 (rand() seeded with 1, as the program). | `MummerDeltaFilter.Run` |
| `show_coords` | X | MUMmer 3.23 show-coords: the alignment coordinates of a delta file (table, tab-delimited, btab; -b -c -d -H -I -k -l -L -o -q -r -T -B -g -G -w). | `MummerShowCoords.Run` |
| `show_aligns` | X | MUMmer 3.23 show-aligns: the alignments of one reference / query pair drawn as three rows (^ under a difference, . for an indel). | `MummerShowAligns.Run` |
| `show_snps` | X | MUMmer 3.23 show-snps: substitutions and indels of a nucmer delta file with buffer, distance, conflict counts and context. | `MummerShowSnps.Run` |
| `show_diff` | X | MUMmer 3.23 show-diff: breaks, gaps, jumps, inversions, duplications and sequence jumps read off the many-to-many mapping of a delta file. | `MummerShowDiff.Run` |
| `show_tiling` | X | MUMmer 3.23 show-tiling: tiles the aligned query contigs on the reference (path, alignments, XML, contig list, unusable contigs, pseudo molecule). | `MummerShowTiling.Run` |
| `dnadiff` | X | MUMmer 3.23 dnadiff: nucmer --maxmatch + delta-filter + show-coords / show-snps / show-diff and the report of two sequence sets. | `GenomicAnalyzer.Dnadiff` |
| `mummer` | X | MUMmer mummer: maximal exact matches (-mum / -mumreference / -maxmatch, -n -l -b -r -s -c -F -L), byte for byte. | `MummerProgram.Run` |
| `promer` | X | MUMmer promer: six-frame amino-acid alignments (BLOSUM 45 / 62 / 80) of two DNA files, delta file byte for byte. | `PromerProgram.Run` |
| `mummer_gaps` | X | MUMmer gaps: longest consistent set of matches and the others (mgaps format), byte for byte. | `MummerGaps.Run` |
| `delta2blocks` | X | MUMmer delta2blocks: alignments of a nucmer delta file as CIGAR lines (M / X / I / D). | `MummerDelta2Blocks.Run` |
| `mummer_annotate` | X | MUMmer mummer-annotate: edit-distance alignment of the gaps of a gaps file with the error counts. | `MummerAnnotate.Run` |
| `run_mummer1` | X | MUMmer run-mummer1: mummer -mum -l 20 -r | gaps | mummer-annotate script, files .out .gaps .align .errorsgaps. | `MummerRunPrograms.RunMummer1` |
| `run_mummer3` | X | MUMmer run-mummer3: mummer -mumreference -b -l 20 | mgaps | combineMUMs script, files .out .gaps .align .errorsgaps. | `MummerRunPrograms.RunMummer3` |
| `repeat_match` | X | MUMmer repeat-match: maximal exact repeats (-n -f -t -E -V) in the order of the program's suffix tree, byte for byte. | `MummerRepeatMatch.Run` |
| `exact_tandems` | X | MUMmer exact-tandems: exact tandem repeats (repeat-match -t | sort | awk), the intended pipeline and the script as installed. | `MummerExactTandems.Run` |
| `mapview` | X | MUMmer mapview: FIG maps of show-coords -rl / mgaps alignments with genes (-d -f -m -n -p -v -x1 -x2 -g -I -Ir), byte for byte. | `MummerMapview.Run` |
| `mummerplot` | X | MUMmer mummerplot: gnuplot script and data files of delta / cluster / mummer / tiling alignments (every option), byte for byte. | `MummerPlot.Run` |
| `delta2maf` | X | MUMmer delta2maf: nucmer alignments as MAF (a score / s lines), byte for byte. | `MummerDelta2Maf.Run` |
| `nucmer2xfig` | X | MUMmer nucmer2xfig: xfig plot of a show-coords -c -l file, byte for byte. | `MummerNucmer2Xfig.Run` |
| `combine_mums` | X | MUMmer combineMUMs: extension and alignment of the mgaps clusters (-D -e -n -N -q -r -S -t -v -x -W), byte for byte. | `MummerCombineMums.Run` |
| `est2genome` | X | EMBOSS 6.6.0 est2genome: the spliced alignment of ESTs to a genomic sequence (exons, GT/AG and CT/AC introns, both strands, linear-space recursion; 330 runs equal). | `EmbossEst2genomePrograms.Run` |
| `find_shared_motifs` | X | k-mers shared across sequences | `MotifFinder.FindSharedMotifs` |
| `shared_motifs_significance` | X | Shared k-mers with RSAT ms_P/ms_E/ms_sig significance; degenerate words (-oneN/-onedeg) | `MotifFinder.FindSharedMotifs` (RSAT overloads) |
| `find_regulatory_elements` | X | Built-in regulatory motif scan | `MotifFinder.FindRegulatoryElements` |
| `find_regulatory_elements_both_strands` | X | Regulatory scan with strand; orientation-independent elements on both strands | `MotifFinder.FindRegulatoryElements(seq, bothStrands)` |
| `find_promoter_elements_by_matrix` | X | Bucher (1990) TATA, Inr/cap, CCAAT, GC-box weight matrices: `cutoff: "fpr"` (default) = JASPAR log2-odds at a background FPR; `cutoff: "native"` = Bucher's own EPD weights and optimised cut-offs (optional `transcriptionStartSite` keeps EPD preferred-region hits) | `MotifFinder.FindPromoterElementsByMatrix` / `MotifFinder.FindPromoterElementsByNativeCutoff` |
| `find_sigma70_promoters` | X | Bacterial σ70 −35/−10 consensus pairing (TTGACA/TATAAT, spacer 15–21; Harley & Reynolds 1987) | `MotifFinder.FindSigma70Promoters` |
| `predict_sigma70_promoters` | X | σ70 promoter ΔG + transcription rate per TSS (Promoter Calculator v1.0, La Fleur 2022) | `MotifFinder.PredictSigma70Promoters` |
| `generate_consensus` | X | IUPAC consensus from aligned seqs (inclusionThreshold, default 0.25) | `MotifFinder.GenerateConsensus` |
| `generate_decipher_consensus` | X | DECIPHER ConsensusSequence (DNA/RNA/protein, gaps, IUPAC input) | `MotifFinder.GenerateDecipherConsensus` |
| `generate_cavener_consensus` | X | Cavener (1987) degenerate consensus (Biopython degenerate_consensus) | `MotifFinder.GenerateCavenerConsensus` |
| `generate_emboss_consensus` | X | EMBOSS cons plurality consensus (DNA/protein/auto, gaps, weights, ragged padding) | `MotifFinder.GenerateEmbossConsensus` |
| `consambig` | X | EMBOSS consambig ambiguity-code consensus (union of the column codes, lower case at gaps) | `MotifFinder.GenerateEmbossAmbiguousConsensus` |
| `consambig_program` | X | EMBOSS consambig as the program (alignment file in any format of seqret, qualifiers, output format) | `EmbossMotifPrograms.Consambig` |
| `generate_dumb_consensus` | X | Biopython dumb_consensus majority-threshold consensus | `MotifFinder.GenerateDumbConsensus` |
| `create_pwm` | X | Log-odds PWM from aligned DNA (scalar / per-base / JASPAR pseudocounts, background) | `MotifFinder.CreatePwm` |
| `scan_with_pwm` | X | Scan a sequence with a PWM | `MotifFinder.ScanWithPwm` |
| `scan_with_pwm_both_strands` | X | PWM scan on both strands (Biopython search both=True) | `MotifFinder.ScanWithPwmBothStrands` |
| `create_alphabet_pwm` | X | Log-odds PWM over any alphabet (protein/RNA/gapped), consensus, max/min, mean/std | `MotifFinder.CreateAlphabetPwm` |
| `scan_with_alphabet_pwm` | X | Window scores (NaN outside alphabet) + forward hits with an any-alphabet PWM | `MotifFinder.ScanWithAlphabetPwm` |
| `pwm_score_pvalue` | X | Exact PWM score p-value / p-value threshold (Touzet & Varré 2007 TFM-Pvalue), i.i.d. or Markov (RSAT table) background, search options / exhaustive mode | `MotifFinder.PwmScorePValue` / `PwmMarkovScorePValue` |
| `alphabet_pwm_score_pvalue` | X | Exact p-value / p-value threshold of an any-alphabet (protein) PWM | `MotifFinder.AlphabetPwmScorePValue` |
| `alphabet_pwm_score_thresholds` | X | Biopython pssm.distribution thresholds (FPR/FNR/balanced/patser) of an any-alphabet PWM | `AlphabetPositionWeightMatrix.ScoreDistribution` |
| `pwm_score_thresholds` | X | PWM score thresholds (FPR / FNR / balanced / patser) from the score distribution | `PositionWeightMatrix.ScoreDistribution` |
| `find_protein_motifs` | X | PROSITE-style protein motif catalog — owned by **seqeron-protein-features** | `ProteinMotifFinder.FindCommonMotifs` |
| `find_motif_by_pattern` | X | Regex match in a protein | `ProteinMotifFinder.FindMotifByPattern` |
| `find_motif_by_prosite` | X | PROSITE-pattern match in a protein | `ProteinMotifFinder.FindMotifByProsite` |
| `find_protein_domains` | X | Domains via exact PROSITE patterns | `ProteinMotifFinder.FindDomains` |
| `find_protein_domains_hmm` | X | SH3 / PDZ / WD40 domains via Pfam profile HMMs | `ProteinMotifFinder.FindDomainHitsByHmm` |
| `hmmsearch` | X | Search proteins with any HMMER3 profile | `Plan7ProfileHmm.HmmSearch` |
| `scan_prosite_database` | X | All patterns and profiles of a local prosite.dat file | `ProteinMotifFinder.FindPrositeEntryMatches` |
| `scan_prosite_profile` | X | One PROSITE generalized profile supplied as text (pfsearch) | `ProteinMotifFinder.ReadPrositeProfile` |
| `prosite_to_regex` | X | PROSITE pattern → .NET regex | `ProteinMotifFinder.ConvertPrositeToRegex` |
| `prosite_expected_matches` | X | Random matches expected for a PROSITE pattern | `ProteinMotifFinder.ExpectedRandomMatches` |

## 5. Repeat analysis

| Tool | Srv | Purpose | Method ID |
|---|---|---|---|
| `find_tandem_repeats` | X | Consecutive repeating units | `GenomicAnalyzer.FindTandemRepeats` |
| `find_tandem_repeats_emboss` | X | EMBOSS etandem / equicktandem ports (consensus-score / shifted-diagonal tandem repeats) | `GenomicAnalyzer.FindTandemRepeatsEtandem` |
| `tandem_repeat_summary` | X | Aggregate microsatellite stats | `RepeatFinder.GetTandemRepeatSummary` |
| `find_microsatellites` | X | STRs / microsatellites | `RepeatFinder.FindMicrosatellites` |
| `find_direct_repeats` | X | Direct repeats (spacer-separated) | `RepeatFinder.FindDirectRepeats` |
| `find_inverted_repeats` | X | Inverted repeats / hairpins (DNA) | `RepeatFinder.FindInvertedRepeats` |
| `find_palindromes` | X | DNA palindromes (restriction sites) | `RepeatFinder.FindPalindromes` |
| `find_repeats` | X | All repeats ≥ minLength | `GenomicAnalyzer.FindRepeats` |
| `find_all_longest_repeats` | X | Every longest repeated substring (all ties; both strands optional) | `GenomicAnalyzer.FindAllLongestRepeats` |
| `find_rna_inverted_repeats` | X | RNA hairpin stems | `RnaSecondaryStructure.FindInvertedRepeats` |
| `find_inverted_repeats_scored` | X | Gapped, mismatch-tolerant inverted repeats scored like EMBOSS einverted | `RepeatFinder.FindInvertedRepeatsScored` |
| `find_reverse_complement_repeats` | X | Maximal exact reverse-complement repeat pairs (repeat-match / Vmatch -p) | `RepeatFinder.FindReverseComplementRepeats` |
| `find_approximate_direct_repeats` | X | Maximal k-mismatch direct repeats (REPuter / Vmatch -h) | `RepeatFinder.FindApproximateDirectRepeats` |
| `find_degenerate_repeats` | X | Maximal k-differences / k-mismatches repeats, direct or palindromic (Vmatch -e/-h, -p) | `RepeatFinder.FindDegenerateRepeats` |
| `find_supermaximal_repeats` | X | Supermaximal repeats (Vmatch -supermax) | `RepeatFinder.FindSupermaximalRepeats` |
| `find_approximate_tandem_repeats` | X | Approximate tandem repeats, Tandem Repeats Finder model and parameters | `RepeatFinder.FindApproximateTandemRepeats` |
| `mask_approximate_tandem_repeats` | X | TRF -m masked sequence (N or soft mask) | `RepeatFinder.MaskApproximateTandemRepeats` |
| `tandem_repeat_bernoulli_statistics` | X | TRF Bernoulli PM/PI between adjacent copies of a tract | `RepeatFinder.ComputeBernoulliStatistics` |
| `standardize_repeat_motif` | X | MISA repeat-type class + Krait standard motif of a unit | `RepeatFinder.GetStandardMotif` |
| `classify_repeat` | A | Classify a repeat against a library, both strands (RepeatMasker convention) | `GenomeAnnotator.ClassifyRepeat` |
| `annotate_repeats_with_library` | A | Annotate repeats against a user-supplied Dfam-RepeatMasker.lib / Dfam EMBL (nothing bundled) | `RepeatLibraryAnnotator.AnnotateRepeats` |

## 6. Complexity / low-complexity masking

| Tool | Srv | Purpose | Method ID |
|---|---|---|---|
| `find_low_complexity_regions` | X | Entropy-thresholded LCRs (DNA) | `SequenceComplexity.FindLowComplexityRegions` |
| `mask_low_complexity` | X | Mask low-complexity windows | `SequenceComplexity.MaskLowComplexity` |
| `dust_score` | X | DUST low-complexity score | `SequenceComplexity.CalculateDustScore` |
| `compression_ratio` | X | LZ-normalized complexity | `SequenceComplexity.EstimateCompressionRatio` |
| `windowed_complexity` | X | Windowed Shannon + linguistic complexity | `SequenceComplexity.CalculateWindowedComplexity` |
| `find_low_complexity_intervals` | X | SDUST intervals (sdust / dustmasker -outfmt interval) | `SequenceComplexity.FindLowComplexityIntervals` |
| `longdust_score` | X | Longdust k-mer complexity score S_L(x) | `SequenceComplexity.CalculateLongdustScore` |
| `find_longdust_regions` | X | Longdust low-complexity regions (STR/VNTR/satellites) | `SequenceComplexity.FindLongdustRegions` |
| `lempel_ziv_complexity` | X | Raw + normalized LZ76 complexity | `SequenceComplexity.CalculateLempelZivComplexity` |
| `entropy_profile` | X | Sliding-window Shannon entropy | `SequenceStatistics.CalculateEntropyProfile` |
| `find_protein_low_complexity_regions` | X | Protein LCRs via SEG | `ProteinMotifFinder.FindLowComplexityRegions` |
| `predict_low_complexity_seg` | X | SEG LCRs in a protein | `DisorderPredictor.PredictLowComplexityRegions` |

## 7. k-mer & composition analysis

| Tool | Srv | Purpose | Method ID |
|---|---|---|---|
| `count_kmers` | X | Count every k-mer | `KmerAnalyzer.CountKmers` |
| `count_kmers_both_strands` | X | k-mers over both strands | `KmerAnalyzer.CountKmersBothStrands` |
| `analyze_kmers` | X | Aggregate k-mer composition stats | `KmerAnalyzer.AnalyzeKmers` |
| `kmer_frequencies` | X | Normalized k-mer frequencies | `KmerAnalyzer.GetKmerFrequencies` |
| `kmer_spectrum` | X | Frequency-of-frequencies | `KmerAnalyzer.GetKmerSpectrum` |
| `kmer_positions` | X | 0-based positions of a k-mer | `KmerAnalyzer.FindKmerPositions` |
| `most_frequent_kmers` | X | k-mers tied for max count | `KmerAnalyzer.FindMostFrequentKmers` |
| `kmers_with_min_count` | X | k-mers ≥ minCount | `KmerAnalyzer.FindKmersWithMinCount` |
| `unique_kmers` | X | Singletons (count == 1) | `KmerAnalyzer.FindUniqueKmers` |
| `generate_all_kmers` | X | Enumerate whole k-mer space | `KmerAnalyzer.GenerateAllKmers` |
| `find_clumps` | X | k-mers clumping in a window | `KmerAnalyzer.FindClumps` |
| `kmer_distance` | X | Alignment-free composition distance | `KmerAnalyzer.KmerDistance` |
| `analyze_gc_content` | X | Comprehensive GC analysis | `GcSkewCalculator.AnalyzeGcContent` |
| `gc_content_profile` | X | Windowed GC content | `SequenceStatistics.CalculateGcContentProfile` |
| `gc_skew` / `cumulative_gc_skew` / `windowed_gc_skew` | X | GC skew (whole / cumulative / windowed) | `GcSkewCalculator.CalculateGcSkew` / `CalculateCumulativeGcSkew` / `CalculateWindowedGcSkew` |
| `at_skew` | X | Whole-sequence AT skew | `GcSkewCalculator.CalculateAtSkew` |
| `predict_replication_origin` | X | Origin/terminus from cumulative skew | `GcSkewCalculator.PredictReplicationOrigin` |
| `dinucleotide_frequencies` | X | Adjacent dinucleotide frequencies | `SequenceStatistics.CalculateDinucleotideFrequencies` |
| `dinucleotide_ratios` | X | Observed/expected dinucleotide odds | `SequenceStatistics.CalculateDinucleotideRatios` |
| `find_common_regions` | X | Common substrings of two DNA seqs | `GenomicAnalyzer.FindCommonRegions` |
| `find_longest_common_region_mismatches` | X | Longest common substring with ≤ k mismatches (k-mismatch LCS) | `GenomicAnalyzer.FindLongestCommonRegionWithMismatches` |

## 8. Splicing

| Tool | Srv | Purpose | Method ID |
|---|---|---|---|
| `find_donor_sites` | A | 5′ (donor) splice sites | `SpliceSitePredictor.FindDonorSites` |
| `find_acceptor_sites` | A | 3′ (acceptor) splice sites | `SpliceSitePredictor.FindAcceptorSites` |
| `find_branch_points` | A | Intron branch-point candidates | `SpliceSitePredictor.FindBranchPoints` |
| `find_acceptor_branch_point` | A | Best branch point upstream of an acceptor AG (human yUnAy) | `SpliceSitePredictor.FindAcceptorBranchPoint` |
| `predict_introns` | A | Pair donor+acceptor → introns (U12 introns typed by the IAOD-trained U12-vs-U2 log-likelihood model, F63; defaults donor > 7.0, branch > 0.75 bits; `u12Preset` Balanced/Strict) | `SpliceSitePredictor.PredictIntrons` |
| `predict_gene_structure` | A | Exon/intron structure (U12 introns typed by the IAOD-trained U12-vs-U2 log-likelihood model, F63; defaults donor > 7.0, branch > 0.75 bits; `u12Preset` Balanced/Strict) | `SpliceSitePredictor.PredictGeneStructure` |
| `detect_alternative_splicing` | A | Candidate AS patterns (U12 introns typed by the IAOD-trained U12-vs-U2 log-likelihood model, F63; defaults donor > 7.0, branch > 0.75 bits; `u12Preset` Balanced/Strict) | `SpliceSitePredictor.DetectAlternativeSplicing` |
| `find_retained_intron_candidates` | A | Likely retained introns | `SpliceSitePredictor.FindRetainedIntronCandidates` |
| `is_within_coding_region` | A | Heuristic coding-region check | `SpliceSitePredictor.IsWithinCodingRegion` |
| `maxent_score` | A | MaxEntScan score5/score3 (bit-exact vs maxentpy; F19/F21) | `SpliceSitePredictor.CalculateMaxEntScore` |

## 9. Epigenetics / methylation — owned by **seqeron-epigenetics** (see [../../seqeron-epigenetics/SKILL.md](../../seqeron-epigenetics/SKILL.md))

| Tool | Srv | Purpose | Method ID |
|---|---|---|---|
| `find_cpg_sites` | A | CpG dinucleotide positions | `EpigeneticsAnalyzer.FindCpGSites` |
| `find_cpg_islands` | A | Gardiner-Garden & Frommer islands | `EpigeneticsAnalyzer.FindCpGIslands` |
| `cpg_observed_expected` | A | CpG O/E ratio | `EpigeneticsAnalyzer.CalculateCpGObservedExpected` |
| `find_methylation_sites` | A | Candidate mC sites + context | `EpigeneticsAnalyzer.FindMethylationSites` |
| `methylation_from_bisulfite` | A | Per-CpG methylation from BS reads | `EpigeneticsAnalyzer.CalculateMethylationFromBisulfite` |
| `simulate_bisulfite_conversion` | A | In-silico bisulfite conversion | `EpigeneticsAnalyzer.SimulateBisulfiteConversion` |
| `methylation_profile` | A | Aggregate global/CpG/CHG/CHH profile | `EpigeneticsAnalyzer.GenerateMethylationProfile` |
| `find_dmrs` | A | Differentially methylated regions | `EpigeneticsAnalyzer.FindDMRs` |
| `epigenetic_age` | A | Horvath-style epigenetic age | `EpigeneticsAnalyzer.CalculateEpigeneticAge` |
| `phenotypic_age` | A | Clinical (blood-chemistry) Phenotypic Age of Levine et al. | `EpigeneticsAnalyzer.CalculatePhenotypicAge` |
| `horvath_anti_transform` | A | Horvath 2013 inverse calibration anti.trafo (adult.age = 20): maps a clock's linear predictor to years, (1+20)·exp(x) − 1 for x < 0, else (1+20)·x + 20. | `EpigeneticsAnalyzer.HorvathAntiTransform` |
| `hybrid_impute_clock_matrix` | A | Cohort imputation of clock CpGs as biolearn's hybrid_impute: a CpG measured (present, not NaN) in at least threshold of the samples takes the cohort mean where missing; every other clock CpG takes the reference mean in all samples (default: Sesame 450K medians). | `EpigeneticsAnalyzer.HybridImputeClockMatrix` |
| `bmiq_calibrate` | A | Beta-mixture quantile calibration of one methylation profile to a gold-standard profile of the same probes (Horvath's BMIQcalibration, NORMALIZATION.R, default arguments). | `EpigeneticsAnalyzer.BmiqCalibrate` |
| `impute_knn` | A | Bioconductor `impute.knn`: k-nearest-neighbour imputation of a CpG × sample matrix (Troyanskaya 2001). | `EpigeneticsAnalyzer.ImputeKnn` |
| `epigenetic_age_cohort` | A | Horvath 2013 DNAm age of a cohort (`StepwiseAnalysis.R`: cohort `impute.knn`, optional BMIQ, 353-CpG clock). | `EpigeneticsAnalyzer.CalculateEpigeneticAgeCohort` |
| `predict_roadmap_chromatin_state` | A | Decode one locus without genomic context with a ChromHMM model: P(state \| marks) ∝ prior · Π P(mark \| state). | `EpigeneticsAnalyzer.ChromHmmModel.DecodeLocus` |
| `segment_chromatin_states` | A | Segment one chromosome into chromatin states as ChromHMM MakeSegmentation: forward-backward over the binarized bins, each bin takes its maximum-posterior state, equal neighbours are merged. | `EpigeneticsAnalyzer.SegmentChromatinStates` |
| `binarize_read_counts` | A | Binarize per-bin read counts of one mark with ChromHMM's Poisson background (BinarizeSignal/BinarizeBed): present when the count reaches the largest t with P(X >= t) >= poissonThreshold, X ~ Poisson(mean count, or the control-scaled mean). | `EpigeneticsAnalyzer.BinarizeReadCounts` |
| `predict_imprinted_genes_from_allele_counts` | A | Test allele-specific methylation from read counts: two-sided Fisher exact test per gene, Benjamini-Hochberg over all genes; report genes with q < maxQValue and \|maternal - paternal fraction\| > minDifference (defaults 0.001 and 0.20, Akbari et al. | `EpigeneticsAnalyzer.PredictImprintedGenesFromAlleleCounts` |
| `annotate_dmrs` | A | Replace the annotation of every DMR (e.g. | `EpigeneticsAnalyzer.AnnotateDMRs` |
| `fisher_exact_test` | A | Fisher's exact test of a 2x2 count table [[a, b], [c, d]] (e.g. | `EpigeneticsAnalyzer.FisherExactProbability` |
| `get_methylation_context` | A | Methylation context (CpG, CHG or CHH; Bismark rules) of the cytosine at a 0-based position, on the supplied strand or (reverseStrand) on the opposite strand, where index is the position of the G. | `EpigeneticsAnalyzer.GetMethylationContext` |
| `merge_methylation_strands` | A | Pool the read counts of the two strands of every CpG (optionally CHG) site into one unit at the top-strand C (Schultz 2012; Bismark coverage2cytosine --merge_CpG; methylKit destrand). | `EpigeneticsAnalyzer.MergeStrands` |
| `bisulfite_mbias` | A | Bismark M-bias table of aligned bisulfite reads | `EpigeneticsAnalyzer.ComputeMBias` |
| `align_bisulfite_reads` | A | Bismark-style alignment of single-end bisulfite reads | `EpigeneticsAnalyzer.AlignBisulfiteReads` |
| `methylation_from_bisulfite_reads` | A | Align bisulfite reads (Bismark) and call per-cytosine methylation | `EpigeneticsAnalyzer.CalculateMethylationFromBisulfiteReads` |
| `align_bisulfite_read_pairs` | A | Align paired-end bisulfite reads (Bismark -1/-2) | `EpigeneticsAnalyzer.AlignBisulfiteReadPairs` |
| `methylation_from_bisulfite_read_pairs` | A | Align bisulfite read pairs (Bismark) and call per-cytosine methylation | `EpigeneticsAnalyzer.CalculateMethylationFromBisulfiteReadPairs` |
| `aimer_get_bin` | A | AIMER per-bin EM split of reads into hyper-/hypo-methylated groups | `EpigeneticsAnalyzer.CallAimerBin` |
| `aimer_bin_extension` | A | AIMER merge of adjacent differentially methylated bins into regions | `EpigeneticsAnalyzer.ExtendAimerBins` |
| `aimer_get_amr` | A | AIMER imprinting-like AMR probability + gene/known-DMR/tissue annotation | `EpigeneticsAnalyzer.ScoreAimerRegions` |
| `call_peaks` | A | MACS3 callpeak peaks (narrow, summits, broad) from aligned reads | `EpigeneticsAnalyzer.CallPeaks` |
| `parse_alignment_reads` | A | MACS3 BED/BEDPE/SAM text parsers for call_peaks | `EpigeneticsAnalyzer.ParseBedReads` |
| `compare_bedgraphs` | A | MACS3 bdgcmp (ppois/qpois/subtract/logFE/FE/logLR/slogLR/max) | `EpigeneticsAnalyzer.CompareBedGraphs` |
| `refine_peak_summits` | A | MACS3 refinepeak strand-balance summit refinement | `EpigeneticsAnalyzer.RefinePeakSummits` |
| `call_hmmratac` | A | MACS3 hmmratac (HMMRATAC) accessible regions from paired-end ATAC fragments | `EpigeneticsAnalyzer.CallHmmRatac` |
| `binarize_chromatin_reads` | A | ChromHMM BinarizeBed / BinarizeBam on inline BED / SAM text. | `EpigeneticsAnalyzer.BinarizeReads` |
| `merge_chromatin_binary` | A | ChromHMM MergeBinary. | `EpigeneticsAnalyzer.MergeBinary` |
| `convert_gene_table` | A | ChromHMM ConvertGeneTable. | `EpigeneticsAnalyzer.ConvertGeneTable` |
| `prune_chromatin_states` | A | ChromHMM StatePruning. | `EpigeneticsAnalyzer.StatePruning` |
| `eval_chromatin_subset` | A | ChromHMM EvalSubset. | `EpigeneticsAnalyzer.EvalSubset` |
| `predict_imprinted_genes` | A | Allele-specific-methylation imprinting | `EpigeneticsAnalyzer.PredictImprintedGenes` |
| `annotate_histone_modifications` | A | Chromatin state from a histone mark | `EpigeneticsAnalyzer.AnnotateHistoneModifications` |
| `predict_chromatin_state` | A | State from histone-mod signals | `EpigeneticsAnalyzer.PredictChromatinState` |
| `find_accessible_regions` | A | ATAC-like accessible peaks | `EpigeneticsAnalyzer.FindAccessibleRegions` |

## 10. miRNA ⚠ — owned by **seqeron-mirna** (see [../../seqeron-mirna/SKILL.md](../../seqeron-mirna/SKILL.md)) (MIRNA-TARGET-001 guarded; MIRNA-PRECURSOR-001 documented-only)

| Tool | Srv | Purpose | Method ID |
|---|---|---|---|
| `create_mirna` | A | Build MiRna record (T→U) | `MiRnaAnalyzer.CreateMiRna` |
| `mirna_seed_sequence` | A | Seed region (pos 2–8) | `MiRnaAnalyzer.GetSeedSequence` |
| `find_mirna_target_sites` | A | miRNA target sites in mRNA ⚠ | `MiRnaAnalyzer.FindTargetSites` |
| `align_mirna_to_target` | A | Duplex alignment + stats | `MiRnaAnalyzer.AlignMiRnaToTarget` |
| `analyze_target_context` | A | AU-content + positional context ⚠ | `MiRnaAnalyzer.AnalyzeTargetContext` |
| `site_accessibility` | A | Target-site accessibility | `MiRnaAnalyzer.CalculateSiteAccessibility` |
| `compare_seed_regions` | A | Compare two miRNA seeds | `MiRnaAnalyzer.CompareSeedRegions` |
| `find_similar_mirnas` | A | miRNAs with similar seeds | `MiRnaAnalyzer.FindSimilarMiRnas` |
| `group_by_seed_family` | A | Group by identical seed | `MiRnaAnalyzer.GroupBySeedFamily` |
| `generate_seed_variants` | A | SNVs of a seed | `MiRnaAnalyzer.GenerateSeedVariants` |
| `find_pre_mirna_hairpins` | A | Pre-miRNA hairpin candidates | `MiRnaAnalyzer.FindPreMiRnaHairpins` |
| `can_pair` (A) | A | RNA base-pair test | `MiRnaAnalyzer.CanPair` |
| `is_wobble_pair` | A | G-U wobble test | `MiRnaAnalyzer.IsWobblePair` |
| `rna_reverse_complement` | A | RNA reverse complement | `MiRnaAnalyzer.GetReverseComplement` |

+26 more MiRNA tools (context++, TargetScan conservation, classifiers, cleavage): see seqeron-mirna tool-map.

## 11. Transcriptome / RNA-seq — owned by **seqeron-transcriptome** (see [../../seqeron-transcriptome/SKILL.md](../../seqeron-transcriptome/SKILL.md))

| Tool | Srv | Purpose | Method ID |
|---|---|---|---|
| `calculate_tpm` | A | TPM + FPKM from counts | `TranscriptomeAnalyzer.CalculateTPM` |
| `differential_expression` | A | Two-group DE analysis | `TranscriptomeAnalyzer.AnalyzeDifferentialExpression` |
| `log2_transform` | A | log2(x+pseudocount) | `TranscriptomeAnalyzer.Log2Transform` |
| `quantile_normalize` | A | Quantile-normalize vectors | `TranscriptomeAnalyzer.QuantileNormalize` |
| `pearson_correlation` | A | Pearson correlation of vectors | `TranscriptomeAnalyzer.CalculatePearsonCorrelation` |
| `perform_pca` | A | Project onto first 2 PCs | `TranscriptomeAnalyzer.PerformPCA` |
| `cluster_genes_by_expression` | A | Cluster by profile correlation | `TranscriptomeAnalyzer.ClusterGenesByExpression` |
| `build_coexpression_network` | A | Co-expression network | `TranscriptomeAnalyzer.BuildCoExpressionNetwork` |
| `enrichment_score` | A | GSEA enrichment score | `TranscriptomeAnalyzer.CalculateEnrichmentScore` |
| `over_representation_analysis` | A | Pathway/gene-set ORA | `TranscriptomeAnalyzer.PerformOverRepresentationAnalysis` |
| `rnaseq_quality_metrics` | A | Basic RNA-seq QC metrics | `TranscriptomeAnalyzer.CalculateQualityMetrics` |
| `detect_differential_splicing` | A | Differential splicing (2 conditions) | `TranscriptomeAnalyzer.DetectDifferentialSplicing` |
| `detect_isoform_switching` | A | Isoform-usage switching | `TranscriptomeAnalyzer.DetectIsoformSwitching` |
| `find_dominant_isoforms` | A | Dominant isoform per gene | `TranscriptomeAnalyzer.FindDominantIsoforms` |
| `find_skipped_exon_events` | A | PSI for skipped-exon candidates | `TranscriptomeAnalyzer.FindSkippedExonEvents` |

## 12. RNA secondary structure ⚠ (RNA-STRUCT-001 documented limit)

| Tool | Srv | Purpose | Method ID |
|---|---|---|---|
| `predict_rna_structure` | X | Greedy stem-loop structure — owned by **seqeron-rna-structure** | `RnaSecondaryStructure.PredictStructure` |
| `minimum_free_energy` | X | Zuker MFE | `RnaSecondaryStructure.CalculateMinimumFreeEnergy` |
| `find_stem_loops` | X | Hairpin stem-loop candidates — owned by **seqeron-rna-structure** | `RnaSecondaryStructure.FindStemLoops` |
| `detect_pseudoknots` | X | Crossing base pairs | `RnaSecondaryStructure.DetectPseudoknots` |
| `parse_dot_bracket` / `validate_dot_bracket` | X | Dot-bracket ↔ base pairs | `RnaSecondaryStructure.ParseDotBracket` / `ValidateDotBracket` |
| `can_pair` (X) / `base_pair_type` / `rna_complement_base` | X | RNA pairing primitives | `RnaSecondaryStructure.CanPair` / `GetBasePairType` / `GetComplement` |
| `*_energy` (hairpin/internal/bulge/multibranch/stem/terminal_mismatch/dangling_end/coaxial) | X | Turner 2004 free-energy terms | `RnaSecondaryStructure.Calculate*` / `Get*` |

## 13. Protein features ⚠ (DISORDER-REGION-001 guarded)

| Tool | Srv | Purpose | Method ID |
|---|---|---|---|
| `predict_disorder` | X | TOP-IDP disorder prediction ⚠ — owned by **seqeron-protein-features** | `DisorderPredictor.PredictDisorder` |
| `disorder_propensity` | X | Per-residue TOP-IDP propensity | `DisorderPredictor.GetDisorderPropensity` |
| `is_disorder_promoting` | X | Dunker disorder-promoting set | `DisorderPredictor.IsDisorderPromoting` |
| `predict_morfs` | X | MoRFs within IDRs | `DisorderPredictor.PredictMoRFs` |
| `classify_disorder_flavor` | X | MobiDB-lite 3.0 disorder flavor of a whole region's sequence (Necci 2020; Das & Pappu 2013 charge classes): Polyampholyte, PositivePolyelectrolyte, NegativePolyelectrolyte, CysteineRich, ProlineRich, GlycineRich, Polar or WeaklyCharged. | `DisorderPredictor.ClassifyRegionFlavorMobiDbLite` |
| `disorder_flavor_subregions` | X | MobiDB-lite 3.0 disorder-flavor sub-regions (7-residue window, morphology, runs >= 10) inside disordered regions. | `DisorderPredictor.PredictFlavorSubregionsMobiDbLite` |
| `predict_iupred2_long` | X | IUPred2 (long) per-residue disorder probability (energy estimation, IUPred2A iupred2a_lib). | `DisorderPredictor.PredictIupred2Long` |
| `predict_anchor2` | X | ANCHOR2 (Meszaros 2018) per-residue probability of a disordered binding region. | `DisorderPredictor.PredictAnchor2` |
| `predict_morfs_anchor2` | X | Disordered binding regions: maximal runs with ANCHOR2 probability > 0.5 (0-based inclusive; score = mean probability). | `DisorderPredictor.PredictMoRFsAnchor2` |
| `predict_signal_peptide` | X | von Heijne cleavage-site | `ProteinMotifFinder.PredictSignalPeptide` |
| `find_signal_peptide_cleavage_sites` | X | All sites above a score (sigcleave) | `ProteinMotifFinder.FindSignalPeptideCleavageSites` |
| `predict_transmembrane_helices` | X | Hydropathy TM-helix prediction | `ProteinMotifFinder.PredictTransmembraneHelices` |
| `predict_coiled_coils` | X | Coiled coils (COILS probability) | `ProteinMotifFinder.PredictCoiledCoils` |
| `coiled_coil_profile` | X | COILS values per residue | `ProteinMotifFinder.PredictCoiledCoilProfile` |
| `predict_chou_fasman` | X | Chou-Fasman windowed helix/sheet/turn propensity profile | `SequenceStatistics.PredictSecondaryStructure` |
| `chou_fasman_assign` | X | Chou-Fasman per-residue H/E/T/C assignment (Standard / Graded1978) | `SequenceStatistics.PredictSecondaryStructureChouFasman` |
| `hydrophobicity_profile` | X | Kyte-Doolittle hydropathy — owned by **seqeron-protein-features** | `SequenceStatistics.CalculateHydrophobicityProfile` |

## 14. Comparative genomics — owned by **seqeron-comparative-genomics** (see [../../seqeron-comparative-genomics/SKILL.md](../../seqeron-comparative-genomics/SKILL.md))

| Tool | Srv | Purpose | Method ID |
|---|---|---|---|
| `calculate_ani` | X | Average Nucleotide Identity | `ComparativeGenomics.CalculateANI` |
| `compare_genomes` | X | End-to-end comparative pipeline | `ComparativeGenomics.CompareGenomes` |
| `find_orthologs` | X | Best-hit ortholog pairs | `ComparativeGenomics.FindOrthologs` |
| `find_reciprocal_best_hits` | X | RBH pairs | `ComparativeGenomics.FindReciprocalBestHits` |
| `find_syntenic_blocks` | X | Collinear ortholog runs | `ComparativeGenomics.FindSyntenicBlocks` |
| `find_conserved_clusters` | X | Common-interval gene clusters; gene teams (maxGap > 0) | `ComparativeGenomics.FindConservedClusters` |
| `generate_dot_plot` | X | Matching k-mer coordinates | `ComparativeGenomics.GenerateDotPlot` |
| `reversal_distance` | X | Exact reversal distance | `ComparativeGenomics.CalculateReversalDistance` |

---

Not exhaustively tabled above (open the per-tool doc or use `seqeron-discovery`): the remaining
Turner-2004 RNA energy terms, and any tool added after this map was written — the **generated**
`_generated/tools.md` is the authoritative complete list.
