namespace Seqeron.Genomics.Oncology;

public static partial class OncologyAnalyzer
{
    #region Fusion Gene Detection (ONCO-FUSION-001)

    /// <summary>
    /// Default minimum number of junction-spanning (split) reads required to support a fusion.
    /// Source: STAR-Fusion source (Haas et al. 2017), default <c>my $MIN_JUNCTION_READS = 1;</c>
    /// https://raw.githubusercontent.com/STAR-Fusion/STAR-Fusion/master/STAR-Fusion
    /// </summary>
    public const int DefaultMinJunctionReads = 1;

    /// <summary>
    /// Default minimum total fusion support = (junction reads + spanning/discordant fragments).
    /// Source: STAR-Fusion source, default <c>my $MIN_SUM_FRAGS = 2;</c>; applied to every candidate in
    /// <c>remove_fusions_with_insufficient_support</c> of <c>util/STAR-Fusion.filter</c> (<c>$sum &lt; $min_sum</c> → filtered).
    /// https://raw.githubusercontent.com/STAR-Fusion/STAR-Fusion/master/STAR-Fusion
    /// </summary>
    public const int DefaultMinSumFrags = 2;

    /// <summary>
    /// Default minimum number of spanning (discordant) fragments required when there are NO junction reads.
    /// Source: STAR-Fusion source, default <c>my $MIN_SPANNING_FRAGS_ONLY = 5;</c>; the rule is
    /// <c>if ($J &lt; 0.5 &amp;&amp; $S &lt; $min_spanning_frags_only) → filtered</c> in <c>util/STAR-Fusion.filter</c>.
    /// https://raw.githubusercontent.com/STAR-Fusion/STAR-Fusion/master/STAR-Fusion
    /// </summary>
    public const int DefaultMinSpanningFragsOnly = 5;

    /// <summary>STAR-Fusion <c>$MIN_FFPM = 0.1</c> (minimum fusion fragments per million RNA-seq fragments).</summary>
    public const double DefaultMinFfpm = 0.1;

    /// <summary>STAR-Fusion <c>$MAX_PROMISCUITY = 10</c> (maximum number of partners allowed for a gene).</summary>
    public const int DefaultMaxPromiscuity = 10;

    /// <summary>STAR-Fusion <c>$MIN_PCT_DOM_PROM = 20</c> (minimum % of the dominant partner's support kept for a promiscuous gene).</summary>
    public const int DefaultMinPctDominantPromiscuity = 20;

    /// <summary>STAR-Fusion <c>$MIN_NOVEL_JUNCTION_SUPPORT = 3</c>.</summary>
    public const int DefaultMinNovelJunctionSupport = 3;

    /// <summary>STAR-Fusion <c>$AGGREGATE_NOVEL_JUNCTION_DIST = 5</c>.</summary>
    public const int DefaultAggregateNovelJunctionDist = 5;

    /// <summary>STAR-Fusion <c>$MIN_ALT_PCT_JUNCTION = 10</c>.</summary>
    public const double DefaultMinAltPctJunction = 10;

    /// <summary>STAR-Fusion <c>$NON_REF_SPLICE_SCORE_PENALTY_FACTOR = 0.5</c>.</summary>
    public const double NonReferenceSpliceScorePenalty = 0.5;

    /// <summary>Arriba <c>-S</c> / <c>min_support</c> default (<c>Default: 2</c> in the command-line options page).</summary>
    public const int DefaultArribaMinSupport = 2;

    /// <summary>Arriba <c>-R</c> read-through distance default (<c>Default: 10000</c>).</summary>
    public const int DefaultReadThroughDistance = 10000;

    /// <summary>Number of nucleotides per codon (reading frame is read in triplets).
    /// Source: Wikipedia "Reading frame" (Badger &amp; Olsen 1999; Lodish 6th ed.):
    /// a reading frame reads nucleotides "as a sequence of triplets". https://en.wikipedia.org/wiki/Reading_frame</summary>
    private const int CodonLength = 3;

    /// <summary>Genomic orientation of a breakpoint (Arriba <c>direction1</c>/<c>direction2</c> column).</summary>
    public enum BreakpointDirection
    {
        /// <summary>The partner is fused at a coordinate lower than the breakpoint (split reads are left-clipped).</summary>
        Upstream,

        /// <summary>The partner is fused at a coordinate higher than the breakpoint (split reads are right-clipped).</summary>
        Downstream
    }

    /// <summary>
    /// Genomic geometry of a fusion in Arriba's own gene1/gene2 convention (gene1 carries the lower "first"
    /// breakpoint; <b>not</b> necessarily the 5' gene). Needed by the Arriba read-through rules
    /// (<c>is_read_through</c>, <c>breakpoint_overlaps_both_genes</c>, <c>filter_marginal_read_through</c>) which are
    /// defined in these terms. Source: arriba <c>source/common.hpp</c>, <c>source/filter_marginal_read_through.cpp</c>.
    /// The rules only compare the positions with each other, so they can be 0-based or 1-based, but all of them must be the same.
    /// </summary>
    public readonly record struct FusionBreakpointGeometry(
        string Contig1,
        long Breakpoint1,
        BreakpointDirection Direction1,
        long Gene1Start,
        long Gene1End,
        bool Gene1OnForwardStrand,
        string Contig2,
        long Breakpoint2,
        BreakpointDirection Direction2,
        long Gene2Start,
        long Gene2End,
        bool Gene2OnForwardStrand,
        int Coverage1 = -1,
        int Coverage2 = -1,
        bool Gene1IsIntergenic = false,
        bool Gene2IsIntergenic = false,
        string? Gene1Name = null,
        string? Gene2Name = null)
    {
        /// <summary>
        /// Arriba <c>fusion_t::is_read_through()</c>: <c>contig1 == contig2 &amp;&amp; breakpoint2 - breakpoint1 &lt; 400000
        /// &amp;&amp; direction1 == DOWNSTREAM &amp;&amp; direction2 == UPSTREAM</c> (a deletion shorter than 400 kb).
        /// </summary>
        public bool IsReadThrough =>
            string.Equals(Contig1, Contig2, StringComparison.Ordinal)
            && Breakpoint2 - Breakpoint1 < 400000
            && Direction1 == BreakpointDirection.Downstream
            && Direction2 == BreakpointDirection.Upstream;

        /// <summary>Arriba <c>fusion_t::breakpoint_overlaps_both_genes()</c>.</summary>
        public bool BreakpointOverlapsBothGenes =>
            (Breakpoint1 >= Gene2Start && Breakpoint1 <= Gene2End)
            || (Breakpoint2 >= Gene1Start && Breakpoint2 <= Gene1End);
    }

    /// <summary>
    /// A candidate gene-fusion breakpoint with its per-class supporting-read counts.
    /// Read classes follow the Arriba output schema (Uhrig et al. 2021): split reads anchored in each
    /// partner and discordant (spanning) mate-pairs.
    /// </summary>
    /// <param name="Gene5Prime">5' (upstream) fusion partner gene symbol.</param>
    /// <param name="Gene3Prime">3' (downstream) fusion partner gene symbol.</param>
    /// <param name="SplitReads5Prime">Split (junction) reads whose longer segment (anchor) maps to the 5' gene (Arriba split_reads1).</param>
    /// <param name="SplitReads3Prime">Split (junction) reads whose longer segment (anchor) maps to the 3' gene (Arriba split_reads2).</param>
    /// <param name="DiscordantMates">Discordant (spanning/bridge) mate-pairs supporting the fusion (Arriba discordant_mates).</param>
    /// <param name="FivePrimeCodingBases">Coding bases the 5' partner contributes upstream of the breakpoint (for the reading-frame test); -1 if unknown.</param>
    /// <param name="ThreePrimeStartPhase">Coding-start phase (0, 1, or 2) of the 3' partner at the breakpoint; -1 if unknown.</param>
    /// <param name="Site5Prime">Optional Arriba <c>site1</c> category of the 5' breakpoint; refines the frame call (see <see cref="DetectFusions(IEnumerable{FusionCandidate}, FusionDetectionThresholds?, FusionFilterOptions?)"/>).</param>
    /// <param name="Site3Prime">Optional Arriba <c>site2</c> category of the 3' breakpoint.</param>
    /// <param name="FusionPeptide">Optional Arriba <c>peptide_sequence</c> (junction marked <c>|</c>, in-frame residues upper case); when given the frame is classified with Arriba's <c>is_in_frame</c> (<see cref="ClassifyFusionPeptide"/>).</param>
    /// <param name="Geometry">Optional genomic geometry used by the Arriba read-through rules and the <see cref="FusionCall.IsReadThrough"/> flag.</param>
    /// <param name="FivePrimeStopCodonRetained">The 5' partner's transcribed part contains its complete CDS stop codon upstream of the junction (e.g. a 5' intron/exon past the CDS end, or a read-through into the intergenic region); the junction is then <c>stop-codon</c> (Arriba). See <see cref="FusionBreakpoint.FivePrimeStopCodonRetained"/>.</param>
    /// <param name="ThreePrimeCodingBases">Coding bases (CDS without stop codon) the 3' partner retains downstream of the breakpoint; -1 = unknown. Fewer than 3 means no complete in-frame codon after the junction (Arriba: out-of-frame). See <see cref="FusionBreakpoint.ThreePrimeCodingBases"/>.</param>
    /// <param name="NonReferenceSplice">The breakpoint is a non-reference splice (STAR-Fusion <c>SpliceType = INCL_NON_REF_SPLICE</c>): needs <c>min_novel_junction_support</c> junction reads and its score is halved.</param>
    /// <param name="LargeAnchorSupport">STAR-Fusion <c>LargeAnchorSupport</c> column (<c>YES_LDAS</c> = true, <c>NO_LDAS</c> = false). <c>null</c> (not supplied) behaves as in the Perl tool, where an undefined value does not match <c>/YES/i</c>, i.e. as "no long double anchor support".</param>
    /// <param name="LeftBreakpoint">STAR-Fusion <c>LeftBreakpoint</c> string <c>contig:position:strand</c> (e.g. <c>chr17:57161363:-</c>): the last base of the 5' gene in the fusion, 1-based, and the transcribed strand; with <paramref name="RightBreakpoint"/> it is the key of <c>select_highest_scoring_fusion_per_breakpoint</c> and the tie-break of <c>sort_fusions</c>. <c>null</c> = unknown (the candidate is never collapsed).</param>
    /// <param name="RightBreakpoint">STAR-Fusion <c>RightBreakpoint</c> string: the first base of the 3' gene in the fusion, 1-based, and the transcribed strand.</param>
    /// <param name="Annotations">Optional FusionAnnotator <c>annots</c> column (e.g. <c>["Mitelman","INTRACHROMOSOMAL[chr17:22.16Mb]"]</c>); read by the annotation filter (<see cref="ExamineFusionPrediction"/>) and the RT-artifact free-pass rule. <c>null</c> = not annotated.</param>
    /// <param name="LeftBreakDinuc">STAR-Fusion <c>LeftBreakDinuc</c> (donor-side genomic dinucleotide at the breakpoint, e.g. <c>GT</c>; <c>?</c> when there are no junction reads); read by <see cref="FusionFilterOptions.ApplyRtArtifactFilter"/>. <c>null</c> = not supplied.</param>
    /// <param name="RightBreakDinuc">STAR-Fusion <c>RightBreakDinuc</c> (acceptor side, e.g. <c>AG</c>).</param>
    /// <param name="JunctionReadIds">STAR-Fusion <c>JunctionReads</c> column as a set of read (fragment) names; used by <see cref="FusionFilterOptions.AggregateNovelJunctionDist"/> to union the evidence of neighbouring non-reference splices (<c>merge_fusions</c>). <c>null</c> = not supplied (empty).</param>
    /// <param name="SpanningFragmentIds">STAR-Fusion <c>SpanningFrags</c> column as a set of fragment names (see <paramref name="JunctionReadIds"/>). A candidate with neither id set is never merged.</param>
    /// <param name="ArribaEValue">Arriba <c>evalue</c> column of the event (only the second stage of the opt-in <see cref="FusionFilterOptions.ArribaGeneSequence"/> homolog filter uses it, as a tie-breaker).</param>
    /// <param name="LeftGene">STAR-Fusion <c>LeftGene</c> column, <c>SYMBOL^GENE_ID</c> (e.g. <c>BCR^ENSG00000186716.21</c>). As in the Perl tool it is the last-but-one key of <c>sort_fusions</c> and part of the isoform name of the read-assignment EM; <c>null</c> = <paramref name="Gene5Prime"/> stands for it.</param>
    /// <param name="RightGene">STAR-Fusion <c>RightGene</c> column (see <paramref name="LeftGene"/>); <c>null</c> = <paramref name="Gene3Prime"/>.</param>
    /// <param name="LeftBreakEntropy">STAR-Fusion <c>LeftBreakEntropy</c> column (Shannon entropy of the 15 exonic bases at the breakpoint); carried to the call, not used by any filter. <c>null</c> = not supplied.</param>
    /// <param name="RightBreakEntropy">STAR-Fusion <c>RightBreakEntropy</c> column.</param>
    /// <param name="NoJunctionReadsIdentified">STAR-Fusion <c>SpliceType = NO_JUNCTION_READS_IDENTIFIED</c>: a gene pair with spanning fragments only. Its score is halved like that of a non-reference splice (<c>score_fusion</c>: every type except
    /// <c>ONLY_REF_SPLICE</c>), but the rules for novel junctions do not apply. Set by <see cref="PredictStarFusionCandidates"/>.</param>
    public readonly record struct FusionCandidate(
        string Gene5Prime,
        string Gene3Prime,
        int SplitReads5Prime,
        int SplitReads3Prime,
        int DiscordantMates,
        int FivePrimeCodingBases = -1,
        int ThreePrimeStartPhase = -1,
        BreakpointSite? Site5Prime = null,
        BreakpointSite? Site3Prime = null,
        string? FusionPeptide = null,
        FusionBreakpointGeometry? Geometry = null,
        bool NonReferenceSplice = false,
        bool? LargeAnchorSupport = null,
        string? LeftBreakpoint = null,
        string? RightBreakpoint = null,
        string? Annotations = null,
        string? LeftBreakDinuc = null,
        string? RightBreakDinuc = null,
        IReadOnlyCollection<string>? JunctionReadIds = null,
        IReadOnlyCollection<string>? SpanningFragmentIds = null,
        bool FivePrimeStopCodonRetained = false,
        int ThreePrimeCodingBases = -1,
        double ArribaEValue = 0,
        string? LeftGene = null,
        string? RightGene = null,
        double? LeftBreakEntropy = null,
        double? RightBreakEntropy = null,
        bool NoJunctionReadsIdentified = false);

    /// <summary>
    /// Minimum-support thresholds for fusion calling. Defaults mirror STAR-Fusion (Haas et al.).
    /// </summary>
    /// <remarks>
    /// <c>new FusionDetectionThresholds()</c> has the STAR-Fusion defaults. <c>default(FusionDetectionThresholds)</c> (also an element of a new array) runs no constructor: all three
    /// thresholds are 0, which is the valid setting "no minimum support" (<c>--min_junction_reads 0 --min_sum_frags 0 --min_spanning_frags_only 0</c>) and is applied as such.
    /// </remarks>
    /// <param name="MinJunctionReads">Minimum junction (split) reads required (STAR-Fusion min_junction_reads).</param>
    /// <param name="MinSumFrags">Minimum total support (junction reads + spanning fragments; STAR-Fusion min_sum_frags).</param>
    /// <param name="MinSpanningFragsOnly">Minimum discordant fragments required when there are no junction reads (STAR-Fusion min_spanning_frags_only).</param>
    // S3427: the explicit parameterless ctor deliberately overlaps the positional ctor's all-defaults
    // call — that overlap is the fix (it restores the STAR-Fusion defaults that `new()` would otherwise
    // zero out), not an accident. Suppressed rather than removed.
#pragma warning disable S3427
    public readonly record struct FusionDetectionThresholds(
        int MinJunctionReads = DefaultMinJunctionReads,
        int MinSumFrags = DefaultMinSumFrags,
        int MinSpanningFragsOnly = DefaultMinSpanningFragsOnly)
    {
        // `new()` calls a record struct's *implicit* parameterless constructor, which bypasses the positional
        // defaults above and zero-initialises every field, i.e. silently disables the STAR-Fusion thresholds.
        // The explicit parameterless constructor restores the defaults for `new()`; `default(T)` never runs a
        // constructor and stays all-zero (see the remarks).
        public FusionDetectionThresholds()
            : this(DefaultMinJunctionReads, DefaultMinSumFrags, DefaultMinSpanningFragsOnly)
        {
        }
    }

    /// <summary>Genomic span of a gene, used by STAR-Fusion's locus re-assessment of promiscuous genes.</summary>
    /// <param name="Chromosome">Chromosome / contig name.</param>
    /// <param name="Start">Left coordinate, 1-based (<c>lend</c>).</param>
    /// <param name="End">Right coordinate, 1-based and inclusive (<c>rend</c>).</param>
    public readonly record struct GeneSpan(string Chromosome, long Start, long End);

    /// <summary>
    /// Additional STAR-Fusion / Arriba filters applied by <see cref="DetectFusions(IEnumerable{FusionCandidate}, FusionDetectionThresholds?, FusionFilterOptions?)"/>
    /// after the minimum-support rule. Defaults reproduce a default STAR-Fusion run.
    /// </summary>
    /// <remarks>
    /// <c>default(FusionFilterOptions)</c> (also an element of a new array) runs no constructor and is all-zero. Taken literally it would remove every fusion (<c>--max_promiscuity 0</c>), so
    /// <c>DetectFusions</c> reads the all-zero value as "no options given", i.e. as <c>new FusionFilterOptions()</c>. As soon as one field is set, the fields are used as they are; start from
    /// <c>new FusionFilterOptions()</c>, not from <c>default</c>, when changing single options.
    /// </remarks>
    /// <param name="TotalRnaSeqFragments">Total RNA-seq fragments of the sample; FFPM is evaluated only when &gt; 0 (STAR-Fusion: <c>$num_total_rnaseq_frags &gt; 0</c>).</param>
    /// <param name="MinFfpm">STAR-Fusion <c>--min_FFPM</c> (default 0.1; 0 disables).</param>
    /// <param name="MaxPromiscuity">STAR-Fusion <c>--max_promiscuity</c> (default 10).</param>
    /// <param name="MinPctDominantPromiscuity">STAR-Fusion <c>--min_pct_dom_promiscuity</c> (default 20).</param>
    /// <param name="JunctionReadsException">Override of the junction-reads exception, called with <c>GeneA--GeneB</c>; true exempts the candidate from <c>min_junction_reads</c>. <c>null</c> (default) = the built-in CTAT human <c>AnnotFilterRule.pm</c> rule, <see cref="HasJunctionReadsException"/>; pass <c>_ =&gt; false</c> to disable it.</param>
    /// <param name="ArePartnersParalogs">Pair predicate standing for the precomputed <c>blast_pairs.idx</c> of <c>blast_filter.pl</c> (<c>examine_seq_similarity</c>: A--B or B--A listed; the predicate is consulted in both orders). The full blast_filter logic is applied: the fusion A--B is removed when A, B are similar, or when B is similar to a partner B' of A (or A to a partner A' of B) already examined in score order and the two genes do not overlap (<see cref="GeneSpanLookup"/>). Requires BLAST over the reference transcriptome, hence caller-supplied.</param>
    /// <param name="GeneSpanLookup">Gene spans (symbol to <see cref="GeneSpan"/>, the <c>ref_annot.gtf.gene_spans</c> of the genome lib). Used (1) by STAR-Fusion's chromosomal-locus re-count of genes with more than <see cref="MaxPromiscuity"/> partners (<c>reassess_loci_count</c>; when null the plain partner count is used) and (2) by <c>blast_filter.pl</c>'s alternate-partner check (<c>Gene_overlap_check::are_genes_overlapping</c>; null = <c>--exclude_loci_overlap_check</c>, nothing overlaps). A gene without a span (<c>null</c>, or a span without a chromosome) is an <see cref="ArgumentException"/> when a decision depends on it: the Perl code aborts too (<c>confess "Error, no gene span info stored for gene ..."</c>), and leaving the gene out of the count would let a promiscuous gene pass.</param>
    /// <param name="MinNovelJunctionSupport">STAR-Fusion <c>$MIN_NOVEL_JUNCTION_SUPPORT = 3</c>: junction reads required for a non-reference splice.</param>
    /// <param name="ArribaMinSupport">Arriba <c>min_support</c> filter (<see cref="DefaultArribaMinSupport"/> in Arriba; 0 = disabled).</param>
    /// <param name="ApplyArribaMarginalReadThrough">Apply Arriba <c>marginal_read_through</c> to candidates that carry <see cref="FusionCandidate.Geometry"/>.</param>
    /// <param name="RequireLdas">STAR-Fusion <c>--require_LDAS</c> (default 1): a candidate without spanning fragments (<c>S &lt; 0.5</c>) must have <see cref="FusionCandidate.LargeAnchorSupport"/> = true. <c>--max_sensitivity</c> sets it to 0.</param>
    /// <param name="SingleFusionPerBreakpoint">STAR-Fusion default (<c>--no_single_fusion_per_breakpoint</c> turns it off): only the best-scoring fusion per (<see cref="FusionCandidate.LeftBreakpoint"/>, <see cref="FusionCandidate.RightBreakpoint"/>) is kept.</param>
    /// <param name="ApplyAnnotationFilter">STAR-Fusion default (<c>--no_annotation_filter</c> turns it off): <c>FusionFilter/util/filter_by_annotation_rules.pl</c> with the CTAT human <c>AnnotFilterRule::examine_fusion_prediction</c> (<see cref="ExamineFusionPrediction"/>). Without <see cref="FusionCandidate.Annotations"/> the name/breakpoint rules (chrM, HLA, IG pairs) still act.</param>
    /// <param name="ApplyRtArtifactFilter">STAR-Fusion default (<c>--no_RT_artifact_filter</c> turns it off): <c>util/filter_likely_RT_artifacts.pl</c>, see <see cref="FilterLikelyRtArtifacts"/>. Candidates without <see cref="FusionCandidate.LeftBreakDinuc"/>/<see cref="FusionCandidate.RightBreakDinuc"/> cannot be evaluated and are kept.</param>
    /// <param name="AggregateNovelJunctionDist">STAR-Fusion <c>--aggregate_novel_junction_dist</c> (default <see cref="DefaultAggregateNovelJunctionDist"/> = 5): non-reference-splice fusions of the same name whose left and right breakpoint coordinates are each within this distance are merged into one call (<c>merge_neighboring_nonref_splice</c>); needs <see cref="FusionCandidate.JunctionReadIds"/>/<see cref="FusionCandidate.SpanningFragmentIds"/>. A negative value disables the merge.</param>
    /// <param name="ApplyReadAssignmentEm">STAR-Fusion default (<c>--skip_EM</c> turns it off): <c>FusionEM.pm</c> fractional assignment of shared junction reads / spanning fragments across fusion calls (<c>est_J</c>, <c>est_S</c>, used for the later scores, FFPM and promiscuity) followed by <c>remove_minor_nonref_isoforms</c>. Only candidates carrying <see cref="FusionCandidate.JunctionReadIds"/>/<see cref="FusionCandidate.SpanningFragmentIds"/> take part; without any such candidate the stage is skipped. The Perl tool's per-read multi-mapping counts (<c>parse_read_mapping_counts</c>) are read but never used, so no multi-mapping input exists.</param>
    /// <param name="ArribaGeneSequence">Opt-in Arriba <c>homologs</c> filter (<see cref="FilterArribaHomologs"/>, Arriba <c>-L</c>): gene symbol (<see cref="FusionBreakpointGeometry.Gene1Name"/>/<see cref="FusionBreakpointGeometry.Gene2Name"/>) to the forward-strand sequence of the gene from its start coordinate (gene length + a downstream flank of at least 17 bases); <c>null</c> result = sequence unknown, the candidate is not evaluated. Applied to the candidates that carry <see cref="FusionCandidate.Geometry"/> with both names, right after the Arriba <c>min_support</c>/<c>marginal_read_through</c> stages (Arriba runs it near the end, before <c>mismappers</c>); the candidate order stands for the iteration order of Arriba's fusion map. <c>null</c> (default) = stage off.</param>
    /// <param name="ArribaMaxHomologIdentity">Arriba <c>-L</c> (default <see cref="DefaultArribaMaxHomologIdentity"/> = 0.3).</param>
    /// <param name="MinAltPctJunction">STAR-Fusion <c>--min_alt_pct_junction</c> (default <see cref="DefaultMinAltPctJunction"/> = 10): an isoform of the same fusion name whose <c>est_J</c> is below this percentage of the dominant isoform's <c>est_J</c> is removed.</param>
    /// <param name="FusionAnnotator">Stands for the step <c>FusionAnnotator</c> of the driver: called with <c>GeneA--GeneB</c> for every fusion that is left after the promiscuity filter and has no <see cref="FusionCandidate.Annotations"/>; the result becomes
    /// its <c>annots</c> column, which the annotation filter and the RT-artifact filter read. <c>name =&gt; AnnotateFusion(name, library)</c> is the port of the original (<see cref="AnnotateFusion"/>). <c>null</c> (default) = the candidates are used as they are.</param>
    public readonly record struct FusionFilterOptions(
        long TotalRnaSeqFragments = 0,
        double MinFfpm = DefaultMinFfpm,
        int MaxPromiscuity = DefaultMaxPromiscuity,
        int MinPctDominantPromiscuity = DefaultMinPctDominantPromiscuity,
        Func<string, bool>? JunctionReadsException = null,
        Func<string, string, bool>? ArePartnersParalogs = null,
        Func<string, GeneSpan?>? GeneSpanLookup = null,
        int ArribaMinSupport = 0,
        bool ApplyArribaMarginalReadThrough = false,
        int MinNovelJunctionSupport = DefaultMinNovelJunctionSupport,
        bool RequireLdas = true,
        bool SingleFusionPerBreakpoint = true,
        bool ApplyAnnotationFilter = true,
        bool ApplyRtArtifactFilter = true,
        int AggregateNovelJunctionDist = DefaultAggregateNovelJunctionDist,
        bool ApplyReadAssignmentEm = true,
        double MinAltPctJunction = DefaultMinAltPctJunction,
        Func<string, string?>? ArribaGeneSequence = null,
        float ArribaMaxHomologIdentity = DefaultArribaMaxHomologIdentity,
        Func<string, string?>? FusionAnnotator = null)
    {
        /// <summary>Default STAR-Fusion options (the implicit parameterless constructor of a struct would zero every field).</summary>
        public FusionFilterOptions()
            : this(0, DefaultMinFfpm, DefaultMaxPromiscuity, DefaultMinPctDominantPromiscuity,
                MinNovelJunctionSupport: DefaultMinNovelJunctionSupport, RequireLdas: true, SingleFusionPerBreakpoint: true,
                ApplyAnnotationFilter: true, ApplyRtArtifactFilter: true, AggregateNovelJunctionDist: DefaultAggregateNovelJunctionDist,
                ApplyReadAssignmentEm: true, MinAltPctJunction: DefaultMinAltPctJunction)
        {
        }
    }
#pragma warning restore S3427

    /// <summary>Reading-frame status of the 3' partner across the fusion junction.</summary>
    public enum FusionReadingFrame
    {
        /// <summary>Arriba <c>in-frame</c>: complete codons of both partners are translated in their own frame.</summary>
        InFrame,

        /// <summary>Arriba <c>out-of-frame</c>: the 3' partner is translated out of phase, or there is no complete codon of one partner next to the junction.</summary>
        OutOfFrame,

        /// <summary>Arriba <c>.</c>: no coding region of the 5' partner before the junction, or the coding-phase information was not supplied.</summary>
        Unknown,

        /// <summary>Arriba <c>stop-codon</c>: a stop codon precedes the junction, so the 3' end is not translated.</summary>
        StopCodon
    }

    /// <summary>A detected (passing) gene fusion with its supporting evidence.</summary>
    /// <param name="Gene5Prime">5' fusion partner.</param>
    /// <param name="Gene3Prime">3' fusion partner.</param>
    /// <param name="JunctionReads">Total junction (split) reads = SplitReads5Prime + SplitReads3Prime.</param>
    /// <param name="DiscordantMates">Discordant (spanning) mate-pairs.</param>
    /// <param name="TotalSupport">Total supporting reads = SplitReads5Prime + SplitReads3Prime + DiscordantMates (Arriba).</param>
    /// <param name="ReadingFrame">Arriba <c>reading_frame</c> of the junction: in-frame, out-of-frame, stop-codon or unknown (<c>.</c>).</param>
    /// <param name="Score">STAR-Fusion ranking score <c>J*4 + S</c>, times 0.5 for a non-reference splice or a candidate without junction reads (<see cref="FusionCandidate.NoJunctionReadsIdentified"/>; <c>score_fusion</c> in <c>util/STAR-Fusion.filter</c>).</param>
    /// <param name="Ffpm">FFPM (<c>J/N*1e6 + S/N*1e6</c>, each term rounded to 4 decimals) or NaN when no fragment total was supplied.</param>
    /// <param name="IsReadThrough">Arriba read-through flag (<see cref="FusionBreakpointGeometry.IsReadThrough"/>); false without geometry.</param>
    /// <param name="LeftBreakpoint">Echo of <see cref="FusionCandidate.LeftBreakpoint"/>.</param>
    /// <param name="RightBreakpoint">Echo of <see cref="FusionCandidate.RightBreakpoint"/>.</param>
    /// <param name="EstimatedJunctionReads"><c>est_J</c> of the read-assignment EM (2 decimals, as the tool writes it); NaN when the candidate did not take part (no read ids, or EM disabled). When set, <see cref="Score"/> and <see cref="Ffpm"/> use it.</param>
    /// <param name="EstimatedSpanningFragments"><c>est_S</c> of the read-assignment EM; NaN as above.</param>
    /// <param name="Candidate">The candidate behind the call, with every column that is not repeated above (splice type, gene ids, read names, large anchor support, breakpoint dinucleotides and entropies, annotations, geometry), so that the
    /// STAR-Fusion output table can be written from the calls alone. For neighbouring non-reference splices merged by <see cref="FusionFilterOptions.AggregateNovelJunctionDist"/> it is the merged row, which exists in no input. <c>null</c> for a call that does not come from <c>DetectFusions</c>.</param>
    public readonly record struct FusionCall(
        string Gene5Prime,
        string Gene3Prime,
        int JunctionReads,
        int DiscordantMates,
        int TotalSupport,
        FusionReadingFrame ReadingFrame,
        double Score = 0,
        double Ffpm = double.NaN,
        bool IsReadThrough = false,
        string? LeftBreakpoint = null,
        string? RightBreakpoint = null,
        double EstimatedJunctionReads = double.NaN,
        double EstimatedSpanningFragments = double.NaN,
        FusionCandidate? Candidate = null);

    /// <summary>
    /// Total supporting reads for a candidate = split_reads1 + split_reads2 + discordant_mates.
    /// Source: Arriba output spec — "The total number of supporting reads can be obtained by summing up the
    /// reads given in the columns split_reads1, split_reads2, discordant_mates".
    /// https://github.com/suhrig/arriba/wiki/05-Output-files
    /// </summary>
    /// <exception cref="OverflowException">The sum exceeds <see cref="int.MaxValue"/>.</exception>
    public static int ComputeTotalSupport(FusionCandidate candidate) => checked((int)SumSupport(candidate));

    private static long SumSupport(FusionCandidate candidate)
        => (long)candidate.SplitReads5Prime + candidate.SplitReads3Prime + candidate.DiscordantMates;

    /// <summary>
    /// Tests whether the codon phase is kept across a junction of two coding sequences:
    /// <c>(fivePrimeCodingBases - threePrimeStartPhase) mod 3 == 0</c>.
    /// This is only the phase step of Arriba's <c>reading_frame</c>. The call itself also needs a complete codon of each partner next to the junction and no stop codon
    /// before it (<c>is_in_frame</c> in <c>source/annotate_protein_domains.cpp</c>), so with fewer than 3 coding bases on either side the fusion is out-of-frame although the
    /// phase fits: use <see cref="AnalyzeBreakpoint"/> for the call from sites and coding bases, or <see cref="ClassifyFusionPeptide"/> for the call from the peptide.
    /// Source: Genomics England exon-phase rule ("if one exon finishes after the second letter of a triplet
    /// (end phase 2), the next one should start with the third letter") +
    /// reading frames read in triplets / modulo 3 (Wikipedia "Reading frame", Badger &amp; Olsen 1999).
    /// https://www.genomicsengland.co.uk/blog/gene-fusion-reporting , https://en.wikipedia.org/wiki/Reading_frame
    /// </summary>
    /// <param name="fivePrimeCodingBases">Coding bases contributed by the 5' partner upstream of the breakpoint (≥ 0).</param>
    /// <param name="threePrimeStartPhase">Coding-start phase of the 3' partner at the breakpoint (0, 1, or 2).</param>
    /// <returns><see langword="true"/> if the codon phase of the 3' partner is preserved.</returns>
    /// <exception cref="ArgumentOutOfRangeException">A negative base count, or a phase outside {0,1,2}.</exception>
    public static bool IsInFrame(int fivePrimeCodingBases, int threePrimeStartPhase)
    {
        if (fivePrimeCodingBases < 0)
        {
            throw new ArgumentOutOfRangeException(nameof(fivePrimeCodingBases),
                "Coding-base count cannot be negative.");
        }

        if (threePrimeStartPhase < 0 || threePrimeStartPhase >= CodonLength)
        {
            throw new ArgumentOutOfRangeException(nameof(threePrimeStartPhase),
                "Coding-start phase must be 0, 1, or 2.");
        }

        // Modulo arithmetic over a non-negative dividend; result is in [0, CodonLength).
        return (fivePrimeCodingBases - threePrimeStartPhase) % CodonLength == 0;
    }

    /// <summary>
    /// Arriba's reading-frame classification of a fusion peptide: a verbatim port of <c>is_in_frame()</c> in
    /// <c>source/annotate_protein_domains.cpp</c>. The peptide marks the junction with <c>|</c>; residues translated in the
    /// frame of their own CDS are upper case, all others lower case (<c>get_fusion_peptide_sequence</c>).
    /// Result: <see cref="FusionReadingFrame.Unknown"/> (Arriba <c>.</c>) when the peptide is <c>.</c>, empty, has no
    /// junction, or ends at the junction; <see cref="FusionReadingFrame.StopCodon"/> when a stop codon precedes the junction
    /// with no start codon (<c>m</c>/<c>M</c>) in between (or there is no in-frame residue after the stop); otherwise
    /// <see cref="FusionReadingFrame.InFrame"/> iff at least one upper-case residue exists on each side of the junction.
    /// Source: https://raw.githubusercontent.com/suhrig/arriba/master/source/annotate_protein_domains.cpp
    /// </summary>
    /// <param name="fusionPeptide">Arriba <c>peptide_sequence</c> column value.</param>
    public static FusionReadingFrame ClassifyFusionPeptide(string? fusionPeptide)
    {
        if (string.IsNullOrEmpty(fusionPeptide) || fusionPeptide == "."
            || fusionPeptide[^1] == '|' || fusionPeptide.IndexOf('|') < 0)
        {
            return FusionReadingFrame.Unknown;
        }

        string pep = fusionPeptide;
        int junction = pep.LastIndexOf('|');
        const int npos = int.MaxValue;

        // size_t rfind('*', junction): last '*' at or before the junction (npos when absent).
        int lastStop = pep.LastIndexOf('*', junction);
        if (lastStop < 0)
        {
            lastStop = npos;
        }

        int firstStart = FindFrom(pep, 'm', lastStop);
        if (firstStart >= junction)
        {
            firstStart = FindFrom(pep, 'M', lastStop);
        }

        if (lastStop < junction && firstStart >= junction)
        {
            return FusionReadingFrame.StopCodon;
        }

        // In-frame amino acids before a stop codon require in-frame amino acids after it, otherwise the
        // breakpoint is probably in the 3' UTR.
        if (lastStop < junction)
        {
            bool inFrameBeforeStop = false;
            for (int i = 0; i < lastStop && !inFrameBeforeStop; i++)
            {
                inFrameBeforeStop = IsUpper(pep[i]);
            }

            if (inFrameBeforeStop)
            {
                bool inFrameAfterStop = false;
                for (int i = lastStop + 1; i < junction && !inFrameAfterStop; i++)
                {
                    inFrameAfterStop = IsUpper(pep[i]);
                }

                if (!inFrameAfterStop)
                {
                    return FusionReadingFrame.StopCodon;
                }
            }
        }

        bool inFrame5 = false;
        for (int i = lastStop < junction ? lastStop + 1 : 0; i < junction && !inFrame5; i++)
        {
            inFrame5 = IsUpper(pep[i]);
        }

        bool inFrame3 = false;
        for (int i = junction + 1; i < pep.Length && !inFrame3; i++)
        {
            inFrame3 = IsUpper(pep[i]);
        }

        return inFrame5 && inFrame3 ? FusionReadingFrame.InFrame : FusionReadingFrame.OutOfFrame;

        static bool IsUpper(char c) => c >= 'A' && c <= 'Z';

        // std::string::find(c, pos): npos when pos is past the end.
        static int FindFrom(string s, char c, int pos)
        {
            if (pos >= s.Length)
            {
                return npos;
            }

            int idx = s.IndexOf(c, pos);
            return idx < 0 ? npos : idx;
        }
    }

    /// <summary>
    /// Arriba <c>filter_proximal_read_through</c> (the <c>read_through</c> filter, parameter <c>-R</c>, default 10 kb): a
    /// fragment is removed when it is a proper pair that could arise from canonical splicing and one mate lies
    /// within <paramref name="minDistance"/> of the other mate's gene
    /// (<c>forward_mate-&gt;end &gt;= reverse_gene_start - min_distance || reverse_mate-&gt;start &lt;= forward_gene_end + min_distance</c>).
    /// Gene bounds are the lowest start and the highest end of the genes overlapped by each mate; -1 when the mate overlaps no gene (Arriba's
    /// <c>get_boundaries_of_biggest_gene</c> sentinel — which makes the distance test true, as in the original). The coordinates are compared with each other only: all 0-based (as in Arriba) or all 1-based.
    /// Source: https://raw.githubusercontent.com/suhrig/arriba/master/source/filter_proximal_read_through.cpp
    /// </summary>
    /// <param name="isSplitRead">True for a split read (supplementary alignment), false for discordant mates.</param>
    /// <param name="matesOnSameStrand">Forward and reverse alignments are on the same strand.</param>
    /// <param name="sameContig">Both alignments are on the same contig.</param>
    /// <param name="forwardMateEnd">End coordinate of the forward-strand alignment.</param>
    /// <param name="reverseMateStart">Start coordinate of the reverse-strand alignment.</param>
    /// <param name="forwardGeneEnd">Highest end of the genes overlapped by the forward alignment (-1 if none).</param>
    /// <param name="reverseGeneStart">Lowest start of the genes overlapped by the reverse alignment (-1 if none).</param>
    /// <param name="minDistance">Read-through distance (<see cref="DefaultReadThroughDistance"/>).</param>
    public static bool IsProximalReadThroughFragment(
        bool isSplitRead,
        bool matesOnSameStrand,
        bool sameContig,
        long forwardMateEnd,
        long reverseMateStart,
        long forwardGeneEnd,
        long reverseGeneStart,
        int minDistance = DefaultReadThroughDistance)
    {
        // Only proper pairs can be read-through fragments (strands differ for mates, are equal for split reads).
        bool properPair = sameContig && forwardMateEnd < reverseMateStart
            && (isSplitRead ? matesOnSameStrand : !matesOnSameStrand);
        if (!properPair)
        {
            return false;
        }

        return forwardMateEnd >= reverseGeneStart - minDistance
            || reverseMateStart <= forwardGeneEnd + minDistance;
    }

    /// <summary>
    /// Arriba <c>filter_marginal_read_through</c>: a read-through fusion (<see cref="FusionBreakpointGeometry.IsReadThrough"/>)
    /// is discarded when its breakpoint lies within the outer 1 % of a gene (more than 0.99 of the way along the donor to its end, or
    /// along the acceptor to its start) and the supporting reads make up less than 7 % of the coverage
    /// (<c>supporting_reads &lt; 0.07 * max(coverage1, coverage2)</c>). As in the original only one breakpoint is looked at: the first that fits
    /// in the order donor (gene 1, then gene 2), acceptor (gene 1, then gene 2); the other one counts as marginal wherever it lies.
    /// Fusions with both breakpoints intergenic are never filtered.
    /// Source: https://raw.githubusercontent.com/suhrig/arriba/master/source/filter_marginal_read_through.cpp
    /// </summary>
    public static bool IsMarginalReadThrough(FusionBreakpointGeometry g, int supportingReads)
    {
        if (!g.IsReadThrough)
        {
            return false;
        }

        // C++ uses float constants: `1-margin` is a float promoted to double, `min_vaf * max(cov)` is float arithmetic.
        const float margin = 0.01f;
        const float minVaf = 0.07f;
        float upperLimitF = 1f - margin;
        double upperLimit = upperLimitF;

        double donor = 1;
        double acceptor = 1;
        if (!g.Gene1IsIntergenic && g.Gene1OnForwardStrand && g.Direction1 == BreakpointDirection.Downstream)
        {
            donor = 1.0 * (g.Breakpoint1 - g.Gene1Start) / (g.Gene1End - g.Gene1Start);
        }
        else if (!g.Gene2IsIntergenic && !g.Gene2OnForwardStrand && g.Direction2 == BreakpointDirection.Upstream)
        {
            donor = 1.0 * (g.Gene2End - g.Breakpoint2) / (g.Gene2End - g.Gene2Start);
        }
        else if (!g.Gene1IsIntergenic && !g.Gene1OnForwardStrand && g.Direction1 == BreakpointDirection.Downstream)
        {
            acceptor = 1.0 * (g.Breakpoint1 - g.Gene1Start) / (g.Gene1End - g.Gene1Start);
        }
        else if (!g.Gene2IsIntergenic && g.Gene2OnForwardStrand && g.Direction2 == BreakpointDirection.Upstream)
        {
            acceptor = 1.0 * (g.Gene2End - g.Breakpoint2) / (g.Gene2End - g.Gene2Start);
        }
        else
        {
            return false;
        }

        float coverageLimit = minVaf * Math.Max(g.Coverage1, g.Coverage2);
        return donor > upperLimit && acceptor > upperLimit && (float)supportingReads < coverageLimit;
    }

    /// <summary>
    /// Arriba <c>filter_min_support</c>: discards a fusion with fewer than <paramref name="minSupport"/> supporting reads
    /// (split reads + discordant mates), and — when a breakpoint lies inside the other gene — with fewer than
    /// <paramref name="minSupport"/> split reads alone. Source: https://raw.githubusercontent.com/suhrig/arriba/master/source/filter_min_support.cpp
    /// </summary>
    public static bool PassesArribaMinSupport(FusionCandidate candidate, int minSupport = DefaultArribaMinSupport)
    {
        long split = (long)candidate.SplitReads5Prime + candidate.SplitReads3Prime;
        bool overlapsBoth = candidate.Geometry is { BreakpointOverlapsBothGenes: true };
        return !(SumSupport(candidate) < minSupport || (overlapsBoth && split < minSupport));
    }

    /// <summary>
    /// Arriba <c>homologs</c> stage on <see cref="FusionCandidate"/>s that carry named geometry: builds one <see cref="ArribaFusionEvent"/> per candidate
    /// (gene identity by name; split reads 5'/3' as <c>split_reads1/2</c>), runs <see cref="FilterArribaHomologs"/> in list order and drops the discarded ones.
    /// Candidates without geometry/names or whose gene sequence is unknown are kept untouched.
    /// </summary>
    private static List<(FusionCandidate Candidate, double J, double S)> ApplyArribaHomologStage(
        List<(FusionCandidate Candidate, double J, double S)> rows, Func<string, string?> geneSequence, float maxIdentity)
    {
        var genes = new Dictionary<string, ArribaGene>(StringComparer.Ordinal);
        var contigs = new Dictionary<string, int>(StringComparer.Ordinal);
        var sequences = new Dictionary<string, string?>(StringComparer.Ordinal);
        var events = new List<ArribaFusionEvent?>(rows.Count);

        int ContigId(string name)
        {
            if (!contigs.TryGetValue(name, out int id))
            {
                id = contigs.Count;
                contigs[name] = id;
            }

            return id;
        }

        // `position_t` is an int
        static int Coordinate(long position) => (int)position == position
            ? (int)position
            : throw new ArgumentException($"The coordinate {position} of a fusion breakpoint geometry does not fit 32 bits.");

        ArribaGene Gene(string name, string contig, long start, long end, bool forward)
        {
            if (!genes.TryGetValue(name, out ArribaGene? gene))
            {
                genes[name] = gene = new ArribaGene { Name = name, Contig = ContigId(contig), Start = Coordinate(start), End = Coordinate(end), ForwardStrand = forward };
            }

            return gene;
        }

        bool HasSequence(string name)
        {
            if (!sequences.TryGetValue(name, out string? seq))
            {
                sequences[name] = seq = geneSequence(name);
            }

            return seq is not null;
        }

        foreach (var (candidate, _, _) in rows)
        {
            if (candidate.Geometry is { Gene1Name: { } n1, Gene2Name: { } n2 } g && HasSequence(n1) && HasSequence(n2))
            {
                events.Add(new ArribaFusionEvent
                {
                    Gene1 = Gene(n1, g.Contig1, g.Gene1Start, g.Gene1End, g.Gene1OnForwardStrand),
                    Gene2 = Gene(n2, g.Contig2, g.Gene2Start, g.Gene2End, g.Gene2OnForwardStrand),
                    Contig1 = ContigId(g.Contig1),
                    Contig2 = ContigId(g.Contig2),
                    Breakpoint1 = Coordinate(g.Breakpoint1),
                    Breakpoint2 = Coordinate(g.Breakpoint2),
                    Direction1 = g.Direction1,
                    Direction2 = g.Direction2,
                    SplitReads1 = candidate.SplitReads5Prime,
                    SplitReads2 = candidate.SplitReads3Prime,
                    DiscordantMates = candidate.DiscordantMates,
                    EValue = (float)candidate.ArribaEValue
                });
            }
            else
            {
                events.Add(null);
            }
        }

        var active = events.Where(e => e is not null).Select(e => e!).ToList();
        if (active.Count == 0)
        {
            return rows;
        }

        FilterArribaHomologs(active, g => sequences[g.Name!]!, maxIdentity);
        var result = new List<(FusionCandidate Candidate, double J, double S)>(rows.Count);
        for (int i = 0; i < rows.Count; i++)
        {
            if (events[i] is not { Filter: ArribaFilter.Homologs })
            {
                result.Add(rows[i]);
            }
        }

        return result;
    }

    /// <summary>
    /// Detects candidate gene fusions from breakpoint supporting-read counts using the STAR-Fusion
    /// filtering cascade, and reports each passing fusion with its support, score and reading-frame status.
    /// </summary>
    /// <remarks>
    /// The cascade is that of STAR-Fusion's <c>util/STAR-Fusion.filter</c> (<c>remove_fusions_with_insufficient_support</c>),
    /// FusionFilter's <c>promiscuity_filter.pl</c> and <c>filter_by_min_FFPM.pl</c>, in this order:
    /// <list type="number">
    /// <item><description>gene5p ≠ gene3p (a gene is not fused with itself).</description></item>
    /// <item><description><c>J + S &lt; min_sum_frags</c> → filtered (all candidates).</description></item>
    /// <item><description>non-reference splice with <c>J &lt; min_novel_junction_support</c> (3) → filtered.</description></item>
    /// <item><description><c>J &lt; min_junction_reads</c> → filtered, unless the junction-reads exception (built-in <see cref="HasJunctionReadsException"/>, or the <see cref="FusionFilterOptions.JunctionReadsException"/> override) exempts <c>A--B</c>.
    /// With the defaults (min_junction_reads = 1) a spanning-only candidate is therefore removed, exactly as in STAR-Fusion;
    /// lower <c>MinJunctionReads</c> to 0 (as <c>--max_sensitivity</c> does) to enable the spanning-only rule.</description></item>
    /// <item><description><c>J = 0 &amp;&amp; S &lt; min_spanning_frags_only</c> → filtered.</description></item>
    /// <item><description><c>S = 0 &amp;&amp; require_LDAS &amp;&amp; no long double anchor support</c> → filtered (<see cref="FusionFilterOptions.RequireLdas"/>, default on; a missing <see cref="FusionCandidate.LargeAnchorSupport"/> counts as "no support", as in the Perl tool).</description></item>
    /// <item><description><c>select_highest_scoring_fusion_per_breakpoint</c>: among fusions sharing <see cref="FusionCandidate.LeftBreakpoint"/>/<see cref="FusionCandidate.RightBreakpoint"/> only the best-scoring survives (<see cref="FusionFilterOptions.SingleFusionPerBreakpoint"/>).</description></item>
    /// <item><description>Read-assignment EM (<c>FusionEM.pm</c>, <see cref="FusionFilterOptions.ApplyReadAssignmentEm"/>): candidates with read-id sets get <c>est_J</c>/<c>est_S</c> (2 decimals) that replace J and S in all later scores, sorts, promiscuity percentages and FFPM; then <c>sort_fusions</c> and <c>remove_minor_nonref_isoforms</c> (<see cref="FusionFilterOptions.MinAltPctJunction"/>, EM rerun on removal).</description></item>
    /// <item><description><c>blast_filter.pl</c> sort (4*J+S, J+S for non-reference splices; name), then the optional paralog oracle, then Arriba <c>min_support</c> / <c>marginal_read_through</c> when enabled.</description></item>
    /// <item><description><c>promiscuity_filter.pl</c> sort (4*J+S, name), then promiscuity: a gene with more than <c>max_promiscuity</c> distinct partners (re-counted by 100 kb loci when
    /// spans are available) loses the pairs whose <c>J+S</c> is below <c>min_pct_dom_promiscuity</c> % of the best partner support,
    /// and any pair still promiscuous afterwards.</description></item>
    /// <item><description>FFPM column: <c>FFPM = J/N*1e6 + S/N*1e6</c> (4-decimal terms) when a fragment total is given.</description></item>
    /// <item><description>Annotations of the fusions that have none (<see cref="FusionFilterOptions.FusionAnnotator"/>, default off).</description></item>
    /// <item><description>Annotation filter (<see cref="ExamineFusionPrediction"/>, <see cref="FusionFilterOptions.ApplyAnnotationFilter"/>, default on).</description></item>
    /// <item><description>RT-artifact filter (<see cref="FilterLikelyRtArtifacts"/>, <see cref="FusionFilterOptions.ApplyRtArtifactFilter"/>, default on; skipped when no candidate carries dinucleotides). It re-orders by junction reads.</description></item>
    /// <item><description><c>min_FFPM</c>: with a fragment total, FFPM must reach <c>min_FFPM</c>.</description></item>
    /// </list>
    /// J is junction reads (split reads of both partners), S the discordant (spanning) fragments. Results are in the order of the last
    /// reordering stage: <c>promiscuity_filter.pl</c> (4*J+S descending, fusion name ascending, ties in reverse input order) or, when the RT-artifact filter runs,
    /// junction reads descending. The <c>sort_fusions</c> order (score <c>J*4 + S</c> with the non-reference penalty, breakpoints descending) governs only the
    /// early stages (which fusion survives per breakpoint).
    /// Reading frame: <see cref="FusionCandidate.FusionPeptide"/> via <see cref="ClassifyFusionPeptide"/> when given; else the
    /// rule of <see cref="AnalyzeBreakpoint"/> on the sites and coding bases of the candidate, except that missing or invalid coding quantities give
    /// <see cref="FusionReadingFrame.Unknown"/> instead of an exception and that a site which is not given counts as unknown, not as non-coding.
    /// </remarks>
    /// <param name="candidates">Candidate breakpoints with per-class supporting-read counts.</param>
    /// <param name="thresholds">Optional support thresholds; defaults to STAR-Fusion defaults.</param>
    /// <returns>Detected fusions in STAR-Fusion output order (see remarks).</returns>
    /// <exception cref="ArgumentNullException"><paramref name="candidates"/> is null.</exception>
    /// <exception cref="ArgumentException">A candidate has a gene symbol or a read name that is null, a negative supporting-read count, or counts that add up to more than <see cref="int.MaxValue"/>.</exception>
    /// <exception cref="ArgumentOutOfRangeException">A threshold is negative, or a site of a candidate is no value of <see cref="BreakpointSite"/>.</exception>
    public static IReadOnlyList<FusionCall> DetectFusions(
        IEnumerable<FusionCandidate> candidates,
        FusionDetectionThresholds? thresholds = null)
        => DetectFusions(candidates, thresholds, null);

    /// <inheritdoc cref="DetectFusions(IEnumerable{FusionCandidate}, FusionDetectionThresholds?)"/>
    /// <param name="candidates">Candidate breakpoints with per-class supporting-read counts.</param>
    /// <param name="thresholds">Optional support thresholds; defaults to STAR-Fusion defaults.</param>
    /// <param name="options">Optional additional filters (FFPM, promiscuity, paralogs, Arriba rules); defaults to a default STAR-Fusion run.</param>
    /// <exception cref="ArgumentException">A candidate has a gene symbol or a read name that is null, a negative supporting-read count, or counts that add up to more than <see cref="int.MaxValue"/>, or
    /// <see cref="FusionFilterOptions.GeneSpanLookup"/> has no span for a gene on which a promiscuity or paralog decision depends.</exception>
    /// <exception cref="ArgumentOutOfRangeException">A site of a candidate is no value of <see cref="BreakpointSite"/>, or a threshold is outside its range: counts, percentages and FFPM must be finite and not negative (STAR-Fusion takes a
    /// negative number like 0; <see cref="FusionFilterOptions.AggregateNovelJunctionDist"/> may be negative), <see cref="FusionFilterOptions.ArribaMaxHomologIdentity"/> must be between 0 and 1.</exception>
    public static IReadOnlyList<FusionCall> DetectFusions(
        IEnumerable<FusionCandidate> candidates,
        FusionDetectionThresholds? thresholds,
        FusionFilterOptions? options)
    {
        ArgumentNullException.ThrowIfNull(candidates);

        FusionDetectionThresholds t = thresholds ?? new FusionDetectionThresholds();
        FusionFilterOptions o = options is { } given && given != default ? given : new FusionFilterOptions(); // the all-zero default(T) means "not given"
        CheckFusionThresholds(t, o);
        var scored = new List<FusionCandidate>();

        foreach (FusionCandidate candidate in candidates)
        {
            CheckFusionCandidate(candidate, nameof(candidates));
            // INV-1: a gene is not fused with itself (case-insensitive symbol comparison).
            if (string.Equals(candidate.Gene5Prime, candidate.Gene3Prime, StringComparison.OrdinalIgnoreCase))
            {
                continue;
            }

            scored.Add(candidate);
        }

        // STAR-Fusion.filter main: sort_fusions -> merge_neighboring_nonref_splice -> sort_fusions
        // -> remove_fusions_with_insufficient_support -> select_highest_scoring_fusion_per_breakpoint.
        List<FusionCandidate> sortedAll = SortFusions(scored, c => (c, ScoreFusion(c, CallJ(c), c.DiscordantMates)));
        sortedAll = MergeNeighboringNonRefSplice(sortedAll, o.AggregateNovelJunctionDist);
        sortedAll = SortFusions(sortedAll, c => (c, ScoreFusion(c, CallJ(c), c.DiscordantMates)));

        var passing = new List<(FusionCandidate Candidate, double J, double S)>();
        foreach (FusionCandidate candidate in sortedAll)
        {
            int j = CallJ(candidate);
            int s = candidate.DiscordantMates;
            if (PassesStarFusionSupport(candidate, j, s, t, o))
            {
                passing.Add((candidate, j, s));
            }
        }

        if (o.SingleFusionPerBreakpoint)
        {
            passing = SelectHighestScoringPerBreakpoint(passing);
        }

        // STAR-Fusion.filter main: EM_assign_reads_and_penalize_multimaps -> sort_fusions -> remove_minor_nonref_isoforms
        // (-> EM again when an isoform was removed; the list is not re-sorted).
        var emParticipants = new HashSet<FusionCandidate>();
        if (o.ApplyReadAssignmentEm && passing.Any(f => HasReadIds(f.Candidate)))
        {
            passing = AssignReadsByEm(passing, emParticipants);
            passing = SortFusions(passing, f => (f.Candidate, ScoreFusion(f.Candidate, f.J, f.S)));
            passing = RemoveMinorNonRefIsoforms(passing, o.MinAltPctJunction, out bool removed);
            if (removed)
            {
                passing = AssignReadsByEm(passing, emParticipants);
            }
        }

        // blast_filter.pl: its own sort (4*J+S for reference splices, J+S otherwise; fusion name) precedes the paralog test.
        passing = ReverseSortByScoreThenName(passing, f => (f.Candidate.NonReferenceSplice ? 1 : 4) * f.J + f.S, f => f.Candidate);

        if (o.ArePartnersParalogs is { } pairs)
        {
            passing = BlastFilter(passing, pairs, o);
        }

        var afterFilters = new List<(FusionCandidate Candidate, double J, double S)>();
        foreach (var (candidate, j, s) in passing)
        {
            if (o.ArribaMinSupport > 0 && !PassesArribaMinSupport(candidate, o.ArribaMinSupport))
            {
                continue;
            }

            if (o.ApplyArribaMarginalReadThrough && candidate.Geometry is { } geometry
                && IsMarginalReadThrough(geometry, ComputeTotalSupport(candidate)))
            {
                continue;
            }

            afterFilters.Add((candidate, j, s));
        }

        if (o.ArribaGeneSequence is { } geneSequenceLookup)
        {
            afterFilters = ApplyArribaHomologStage(afterFilters, geneSequenceLookup, o.ArribaMaxHomologIdentity);
        }

        // promiscuity_filter.pl: sort 4*J+S (no non-reference penalty), fusion name; the filter preserves this order.
        afterFilters = ReverseSortByScoreThenName(afterFilters, f => 4 * f.J + f.S, f => f.Candidate);
        var kept = RemovePromiscuousFusions(afterFilters, o);

        // STAR-Fusion driver: FFPM column, FusionAnnotator, annotation filter, RT-artifact filter, then min_FFPM.
        bool computeFfpm = o.TotalRnaSeqFragments > 0;
        var rows = new List<(FusionCandidate Candidate, double J, double S, double Ffpm, bool IsEstimated)>(kept.Count);
        foreach (var (candidate, j, s) in kept)
        {
            double ffpm = computeFfpm
                ? ComputeFfpmTerm(j, o.TotalRnaSeqFragments) + ComputeFfpmTerm(s, o.TotalRnaSeqFragments)
                : double.NaN;
            FusionCandidate annotated = candidate.Annotations is null && o.FusionAnnotator is { } annotator
                ? candidate with { Annotations = annotator(candidate.Gene5Prime + "--" + candidate.Gene3Prime) }
                : candidate;
            rows.Add((annotated, j, s, ffpm, emParticipants.Contains(candidate)));
        }

        if (o.ApplyAnnotationFilter)
        {
            rows = rows.Where(r => ExamineFusionPrediction(
                r.Candidate.Gene5Prime + "--" + r.Candidate.Gene3Prime, r.Candidate.Annotations,
                r.Candidate.LeftBreakpoint, r.Candidate.RightBreakpoint) is null).ToList();
        }

        // Without any dinucleotide column the Perl script cannot run (DelimParser confesses); the stage is then skipped, order included.
        if (o.ApplyRtArtifactFilter && rows.Any(r => r.Candidate.LeftBreakDinuc is not null && r.Candidate.RightBreakDinuc is not null))
        {
            rows = FilterLikelyRtArtifacts(rows, r => r.Candidate, r => CallJ(r.Candidate), o.JunctionReadsException);
        }

        var calls = new List<FusionCall>(rows.Count);
        foreach (var (candidate, j, s, ffpm, isEstimated) in rows)
        {
            if (computeFfpm && o.MinFfpm > 0 && ffpm < o.MinFfpm)
            {
                continue;
            }

            calls.Add(new FusionCall(
                candidate.Gene5Prime,
                candidate.Gene3Prime,
                CallJ(candidate),
                candidate.DiscordantMates,
                ComputeTotalSupport(candidate),
                ResolveReadingFrame(candidate),
                ScoreFusion(candidate, j, s),
                ffpm,
                candidate.Geometry is { IsReadThrough: true },
                candidate.LeftBreakpoint,
                candidate.RightBreakpoint,
                isEstimated ? j : double.NaN,
                isEstimated ? s : double.NaN,
                candidate));
        }

        return calls;
    }

    private static int CallJ(FusionCandidate c) => checked(c.SplitReads5Prime + c.SplitReads3Prime);

    // The LeftGene / RightGene columns (SYMBOL^GENE_ID); without gene ids the symbol stands for them.
    private static string LeftGeneOf(FusionCandidate c) => c.LeftGene ?? c.Gene5Prime;

    private static string RightGeneOf(FusionCandidate c) => c.RightGene ?? c.Gene3Prime;

    private static bool HasReadIds(FusionCandidate c) => c.JunctionReadIds is not null || c.SpanningFragmentIds is not null;

    // util/STAR-Fusion.filter :: EM_assign_reads_and_penalize_multimaps. Candidates with read ids are handed to FusionEM.pm and their J, S
    // replaced by est_J, est_S (sprintf "%.2f"); the others keep their counts. The per-read multi-mapping counts the script parses are
    // never consulted by it, so the assignment depends on the read-id sets alone.
    private static List<(FusionCandidate Candidate, double J, double S)> AssignReadsByEm(
        List<(FusionCandidate Candidate, double J, double S)> rows, HashSet<FusionCandidate> participants)
    {
        // Isoform name as in the Perl: fusion_name::geneA::brkptA::geneB::brkptB. Rows sharing a name pool their read ids.
        string NameOf(FusionCandidate c)
            => string.Join("::", c.Gene5Prime + "--" + c.Gene3Prime, LeftGeneOf(c), c.LeftBreakpoint ?? string.Empty,
                RightGeneOf(c), c.RightBreakpoint ?? string.Empty);

        var isoforms = new Dictionary<string, (HashSet<string> Junction, HashSet<string> Spanning)>(StringComparer.Ordinal);
        foreach (var row in rows)
        {
            if (!HasReadIds(row.Candidate))
            {
                continue;
            }

            string name = NameOf(row.Candidate);
            if (!isoforms.TryGetValue(name, out var sets))
            {
                isoforms[name] = sets = (new HashSet<string>(StringComparer.Ordinal), new HashSet<string>(StringComparer.Ordinal));
            }

            foreach (string id in row.Candidate.JunctionReadIds ?? Array.Empty<string>())
            {
                if (id != ".")
                {
                    // `$junction_read =~ s|/[12]$||`
                    sets.Junction.Add(id.Length >= 2 && id[^2] == '/' && (id[^1] == '1' || id[^1] == '2') ? id[..^2] : id);
                }
            }

            foreach (string id in row.Candidate.SpanningFragmentIds ?? Array.Empty<string>())
            {
                if (id != ".")
                {
                    sets.Spanning.Add(id);
                }
            }
        }

        Dictionary<string, (double J, double S)> estimates = RunFusionEm(isoforms);
        var result = new List<(FusionCandidate Candidate, double J, double S)>(rows.Count);
        foreach (var row in rows)
        {
            if (HasReadIds(row.Candidate))
            {
                (double estJ, double estS) = estimates[NameOf(row.Candidate)];
                participants.Add(row.Candidate);
                result.Add((row.Candidate, PerlFixed(estJ, 2), PerlFixed(estS, 2)));
            }
            else
            {
                result.Add(row);
            }
        }

        return result;
    }

    /// <summary>Compatibility classes of FusionEM.pm: the set of fusion isoforms a read supports, with its read count and read names.</summary>
    private sealed class EmClass(string[] isoforms)
    {
        public string[] Isoforms { get; } = isoforms;
        public List<string> Reads { get; } = new();
    }

    // PerlLib/FusionEM.pm :: run. EM over compatibility classes (kallisto formulation): start with each class' reads split 1/n,
    // iterate expression = assigned counts / total reads until the log likelihood gains < 1e-4 (at most 1001 rounds), then every read is
    // split over its class by the final relative expression and credited to est_J (read is a junction read of the isoform) or est_S.
    // Perl visits classes/reads in hash order; they are visited in ordinal order here (differences are rounding noise of the sums).
    private static Dictionary<string, (double J, double S)> RunFusionEm(
        Dictionary<string, (HashSet<string> Junction, HashSet<string> Spanning)> isoforms)
    {
        const int MaxRounds = 1000;
        var readToIsoforms = new SortedDictionary<string, SortedSet<string>>(StringComparer.Ordinal);
        foreach (var (name, sets) in isoforms)
        {
            foreach (string read in sets.Junction.Concat(sets.Spanning))
            {
                if (!readToIsoforms.TryGetValue(read, out var set))
                {
                    readToIsoforms[read] = set = new SortedSet<string>(StringComparer.Ordinal);
                }

                set.Add(name);
            }
        }

        var classes = new SortedDictionary<string, EmClass>(StringComparer.Ordinal);
        foreach (var (read, set) in readToIsoforms)
        {
            string key = string.Join("--SEP--", set);
            if (!classes.TryGetValue(key, out var cls))
            {
                classes[key] = cls = new EmClass(set.ToArray());
            }

            cls.Reads.Add(read);
        }

        double total = classes.Values.Sum(c => (double)c.Reads.Count);
        var expr = new Dictionary<string, double>(StringComparer.Ordinal);
        foreach (var cls in classes.Values)
        {
            foreach (string iso in cls.Isoforms)
            {
                expr[iso] = (expr.TryGetValue(iso, out double v) ? v : 0) + cls.Reads.Count / (double)cls.Isoforms.Length;
            }
        }

        foreach (string iso in expr.Keys.ToList())
        {
            expr[iso] /= total;
        }

        double LogLikelihood()
        {
            double ll = 0;
            foreach (var cls in classes.Values)
            {
                double sum = 0;
                foreach (string iso in cls.Isoforms)
                {
                    sum += expr[iso];
                }

                ll += cls.Reads.Count * Math.Log(sum);
            }

            return ll;
        }

        double loglikelihood = LogLikelihood();
        int round = 0;
        while (round <= MaxRounds)
        {
            round++;
            double previous = loglikelihood;
            var counts = new Dictionary<string, double>(StringComparer.Ordinal);
            foreach (var cls in classes.Values)
            {
                double sum = 0;
                foreach (string iso in cls.Isoforms)
                {
                    sum += expr[iso];
                }

                foreach (string iso in cls.Isoforms)
                {
                    counts[iso] = (counts.TryGetValue(iso, out double v) ? v : 0) + cls.Reads.Count * (expr[iso] / sum);
                }
            }

            expr = counts.ToDictionary(kv => kv.Key, kv => kv.Value / total, StringComparer.Ordinal);
            loglikelihood = LogLikelihood();
            if (loglikelihood - previous < 1e-4)
            {
                break;
            }
        }

        var estimates = isoforms.Keys.ToDictionary(k => k, _ => (J: 0.0, S: 0.0), StringComparer.Ordinal);
        foreach (var cls in classes.Values)
        {
            double sum = 0;
            foreach (string iso in cls.Isoforms)
            {
                sum += expr[iso];
            }

            foreach (string read in cls.Reads)
            {
                foreach (string iso in cls.Isoforms)
                {
                    double rel = expr[iso] / sum;
                    var (j, s) = estimates[iso];
                    estimates[iso] = isoforms[iso].Junction.Contains(read) ? (j + rel, s) : (j, s + rel);
                }
            }
        }

        return estimates;
    }

    // util/STAR-Fusion.filter :: remove_minor_nonref_isoforms (applies to every isoform of a fusion name): in est_J, est_S descending order
    // (`reverse sort`, ties in reverse input order) the first isoform of a name is dominant; later ones below `minAltPct` % of its est_J are removed.
    // A dominant support of 0 is replaced by the next isoform seen (the Perl `else` branch).
    private static List<(FusionCandidate Candidate, double J, double S)> RemoveMinorNonRefIsoforms(
        List<(FusionCandidate Candidate, double J, double S)> rows, double minAltPct, out bool removedAny)
    {
        var comparer = Comparer<(FusionCandidate Candidate, double J, double S)>.Create((x, y) =>
        {
            int c = x.J.CompareTo(y.J);
            return c != 0 ? c : x.S.CompareTo(y.S);
        });
        var ordered = rows.OrderBy(r => r, comparer).ToList();
        ordered.Reverse();

        var dominant = new Dictionary<string, double>(StringComparer.Ordinal);
        var kept = new List<(FusionCandidate Candidate, double J, double S)>(ordered.Count);
        removedAny = false;
        foreach (var row in ordered)
        {
            string name = row.Candidate.Gene5Prime + "--" + row.Candidate.Gene3Prime;
            if (dominant.TryGetValue(name, out double dom) && dom > 0)
            {
                if (row.J / dom * 100 < minAltPct)
                {
                    removedAny = true;
                    continue;
                }
            }
            else
            {
                dominant[name] = row.J;
            }

            kept.Add(row);
        }

        return kept;
    }

    // util/STAR-Fusion.filter :: merge_neighboring_nonref_splice. Input is the sort_fusions order. Reference-splice fusions keep their
    // order; the non-reference ones are grouped by fusion name (groups in ordinal name order), each group re-sorted and merged greedily:
    // the best-scoring fusion absorbs every later one whose left AND right breakpoint coordinates are within `maxDist`, the rest forms the
    // next round. Candidates without any read-id set (or without breakpoint strings) are not merge-eligible and pass through unchanged.
    private static List<FusionCandidate> MergeNeighboringNonRefSplice(List<FusionCandidate> sorted, int maxDist)
    {
        if (maxDist < 0)
        {
            return sorted;
        }

        var result = new List<FusionCandidate>(sorted.Count);
        var groups = new SortedDictionary<string, List<FusionCandidate>>(StringComparer.Ordinal);
        foreach (FusionCandidate c in sorted)
        {
            if (!IsMergeEligible(c))
            {
                result.Add(c);
                continue;
            }

            string name = c.Gene5Prime + "--" + c.Gene3Prime;
            if (!groups.TryGetValue(name, out var list))
            {
                groups[name] = list = new List<FusionCandidate>();
            }

            list.Add(c);
        }

        foreach (var group in groups.Values)
        {
            List<FusionCandidate> pending = SortFusions(group, c => (c, ScoreFusion(c, CallJ(c), c.DiscordantMates)));
            do
            {
                FusionCandidate top = pending[0];
                var remaining = new List<FusionCandidate>();
                for (int i = 1; i < pending.Count; i++)
                {
                    if (BreakpointsWithinRange(top, pending[i], maxDist))
                    {
                        top = MergeFusions(top, pending[i]);
                    }
                    else
                    {
                        remaining.Add(pending[i]);
                    }
                }

                result.Add(top);
                pending = remaining;
            }
            while (pending.Count > 0);
        }

        return result;
    }

    private static bool IsMergeEligible(FusionCandidate c)
        => c.NonReferenceSplice && (c.JunctionReadIds is not null || c.SpanningFragmentIds is not null)
           && c.LeftBreakpoint is not null && c.RightBreakpoint is not null;

    // fusions_within_range: `(split /:/, brkpt)[-2]` compared numerically (an unparsable field is numerically 0 in Perl).
    private static bool BreakpointsWithinRange(FusionCandidate a, FusionCandidate b, int maxDist)
        => Math.Abs(BreakpointCoordinate(a.LeftBreakpoint) - BreakpointCoordinate(b.LeftBreakpoint)) <= maxDist
           && Math.Abs(BreakpointCoordinate(a.RightBreakpoint) - BreakpointCoordinate(b.RightBreakpoint)) <= maxDist;

    private static long BreakpointCoordinate(string? breakpoint)
    {
        string[] parts = (breakpoint ?? string.Empty).Split(':');
        return parts.Length >= 2 && long.TryParse(parts[^2], System.Globalization.NumberStyles.None,
            System.Globalization.CultureInfo.InvariantCulture, out long v) ? v : 0;
    }

    // merge_fusions: union of junction-read ids, spanning fragments minus all junction reads, LDAS taken from the subsumed fusion
    // unless the kept one is YES; J and S are the new set sizes (the score is recomputed by the callers' ScoreFusion).
    private static FusionCandidate MergeFusions(FusionCandidate keep, FusionCandidate subsume)
    {
        var junction = new SortedSet<string>(StringComparer.Ordinal);
        foreach (string id in (keep.JunctionReadIds ?? Array.Empty<string>()).Concat(subsume.JunctionReadIds ?? Array.Empty<string>()))
        {
            if (id != ".")
            {
                junction.Add(id);
            }
        }

        var spanning = new SortedSet<string>(StringComparer.Ordinal);
        foreach (string id in (keep.SpanningFragmentIds ?? Array.Empty<string>()).Concat(subsume.SpanningFragmentIds ?? Array.Empty<string>()))
        {
            if (id != "." && !junction.Contains(id))
            {
                spanning.Add(id);
            }
        }

        return keep with
        {
            // The union size is carried in SplitReads5Prime (per-side attribution is not defined for a merged call); J = SplitReads5Prime + SplitReads3Prime.
            SplitReads5Prime = junction.Count,
            SplitReads3Prime = 0,
            DiscordantMates = spanning.Count,
            LargeAnchorSupport = keep.LargeAnchorSupport == true ? keep.LargeAnchorSupport : subsume.LargeAnchorSupport,
            JunctionReadIds = junction.ToArray(),
            SpanningFragmentIds = spanning.ToArray(),
        };
    }

    // FusionFilter util/blast_filter.pl main loop. `sorted` is already in blast_filter order. AtoB / BtoA record EVERY fusion examined
    // (kept or not); a gene pair already approved skips all checks; otherwise the pair itself, then paralogs of the partner among the
    // partners already seen with the same gene, are tested, unless those two genes overlap on the genome.
    private static List<(FusionCandidate Candidate, double J, double S)> BlastFilter(
        List<(FusionCandidate Candidate, double J, double S)> sorted,
        Func<string, string, bool> pairPredicate,
        FusionFilterOptions options)
    {
        bool Similar(string a, string b) => pairPredicate(a, b) || pairPredicate(b, a);

        bool Overlapping(string a, string b)
        {
            if (options.GeneSpanLookup is null)
            {
                return false; // --exclude_loci_overlap_check
            }

            GeneSpan x = RequireGeneSpan(options, a), y = RequireGeneSpan(options, b);
            long xl = Math.Min(x.Start, x.End), xr = Math.Max(x.Start, x.End);
            long yl = Math.Min(y.Start, y.End), yr = Math.Max(y.Start, y.End);
            return string.Equals(x.Chromosome, y.Chromosome, StringComparison.Ordinal) && xl < yr && xr > yl;
        }

        var aToB = new Dictionary<string, HashSet<string>>(StringComparer.Ordinal);
        var bToA = new Dictionary<string, HashSet<string>>(StringComparer.Ordinal);
        var approved = new HashSet<(string, string)>();
        var kept = new List<(FusionCandidate Candidate, double J, double S)>(sorted.Count);

        foreach (var f in sorted)
        {
            string a = GeneKey(f.Candidate.Gene5Prime);
            string b = GeneKey(f.Candidate.Gene3Prime);
            bool filtered = false;

            if (!approved.Contains((a, b)))
            {
                if (Similar(f.Candidate.Gene5Prime, f.Candidate.Gene3Prime))
                {
                    filtered = true;
                }
                else
                {
                    filtered = (aToB.TryGetValue(a, out var altBs)
                                && altBs.Any(altB => Similar(b, altB) && !Overlapping(b, altB)))
                               || (bToA.TryGetValue(b, out var altAs)
                                   && altAs.Any(altA => Similar(altA, a) && !Overlapping(altA, a)));
                }
            }

            if (!filtered)
            {
                kept.Add(f);
                approved.Add((a, b));
            }

            if (!aToB.TryGetValue(a, out var setB)) aToB[a] = setB = new HashSet<string>(StringComparer.Ordinal);
            if (!bToA.TryGetValue(b, out var setA)) bToA[b] = setA = new HashSet<string>(StringComparer.Ordinal);
            setB.Add(b);
            setA.Add(a);
        }

        return kept;
    }

    private static readonly string[] AnnotFreePassTags =
        { "Mitelman", "chimerdb_omim", "chimerdb_pubmed", "ChimerKB", "ChimerPub", "HaasMedCancer" };

    private static readonly string[] AnnotRedHerringTags =
        { "GTEx_recurrent_StarF2019", "BodyMap", "DGD_PARALOGS", "HGNC_GENEFAM", "Greger_Normal", "Babiceanu_Normal", "ConjoinG" };

    /// <summary>
    /// CTAT human fusion library <c>AnnotFilterRule::examine_fusion_prediction</c> (Dec152026 release of <c>AnnotFilterRule.pm</c>),
    /// as run by FusionFilter <c>util/filter_by_annotation_rules.pl</c>. Returns <c>null</c> to retain the fusion, else the
    /// <c>"; "</c>-joined rejection reasons exactly as the Perl sub builds them.
    /// </summary>
    /// <remarks>
    /// A non-empty (and not <c>"0"</c>) <paramref name="annotations"/> that contains any free-pass tag (Mitelman, chimerdb_omim,
    /// chimerdb_pubmed, ChimerKB, ChimerPub, HaasMedCancer; unanchored substring match) retains the fusion immediately. Otherwise the
    /// red-herring tags found (GTEx_recurrent_StarF2019, BodyMap, DGD_PARALOGS, HGNC_GENEFAM, Greger_Normal, Babiceanu_Normal, ConjoinG),
    /// a <c>chrM:</c> breakpoint (case-insensitive), <c>HLA</c> in the name and an <c>IG[HKVL]--IG[HKVL]</c> pair each add a reason.
    /// </remarks>
    /// <param name="fusionName"><c>#FusionName</c> (<c>GeneA--GeneB</c>).</param>
    /// <param name="annotations">FusionAnnotator <c>annots</c> column; null = none.</param>
    /// <param name="leftBreakpoint"><c>LeftBreakpoint</c> (<c>chr:pos:strand</c>); null = unknown.</param>
    /// <param name="rightBreakpoint"><c>RightBreakpoint</c>; null = unknown.</param>
    public static string? ExamineFusionPrediction(
        string fusionName, string? annotations, string? leftBreakpoint, string? rightBreakpoint)
    {
        ArgumentNullException.ThrowIfNull(fusionName);
        var reasons = new List<string>();

        // Perl truthiness: undef, "" and "0" are false.
        if (!string.IsNullOrEmpty(annotations) && annotations != "0")
        {
            foreach (string tag in AnnotFreePassTags)
            {
                if (annotations.Contains(tag, StringComparison.Ordinal))
                {
                    return null;
                }
            }

            var flags = AnnotRedHerringTags.Where(t => annotations.Contains(t, StringComparison.Ordinal)).ToList();
            if (flags.Count > 0)
            {
                reasons.Add("possible red herring as found in: " + string.Join(",", flags));
            }
        }

        if ((leftBreakpoint?.Contains("chrM:", StringComparison.OrdinalIgnoreCase) ?? false)
            || (rightBreakpoint?.Contains("chrM:", StringComparison.OrdinalIgnoreCase) ?? false))
        {
            reasons.Add("involves a mitochondrial gene");
        }

        if (fusionName.Contains("HLA", StringComparison.Ordinal))
        {
            reasons.Add("involves HLA gene");
        }

        // my ($geneA, $geneB) = split(/--/, $fusion_name);
        string[] parts = fusionName.Split("--");
        if (parts.Length >= 2 && IsImmunoglobulinPrefix(parts[0]) && IsImmunoglobulinPrefix(parts[1]))
        {
            reasons.Add("immunoglobulin gene rearrangement");
        }

        return reasons.Count > 0 ? string.Join("; ", reasons) : null;
    }

    private static bool IsImmunoglobulinPrefix(string gene)
        => gene.Length >= 3 && gene.StartsWith("IG", StringComparison.Ordinal) && "HKVL".Contains(gene[2]);

    [System.Text.RegularExpressions.GeneratedRegex(
        @"\b(Mitelman|chimerdb_omim|chimerdb_pubmed|ChimerKB|ChimerPub|HaasMedCancer)\b",
        System.Text.RegularExpressions.RegexOptions.ECMAScript)]
    private static partial System.Text.RegularExpressions.Regex RtFreePassRegex();

    /// <summary>
    /// STAR-Fusion <c>util/filter_likely_RT_artifacts.pl</c>: removes fusions whose breakpoints are not flanked by a canonical splice
    /// dinucleotide pair (<c>LeftBreakDinuc + RightBreakDinuc</c> in GTAG, GCAG, ATAC), which are likely reverse-transcriptase template-switch artifacts.
    /// </summary>
    /// <remarks>
    /// Rows are sorted by <c>JunctionReadCount</c> descending (<c>reverse sort</c> of a stable ascending sort, so ties come out in reverse
    /// input order); that order is also the output order. A row passes when the dinucleotide combination is canonical, the fusion name contains
    /// <c>@</c> (IGH/IGL super-loci), the annotations contain a free-pass tag as a whole word, the name matches <c>IGH|DUX4</c>, or the
    /// <c>AnnotFilterRule</c> junction-reads exception (<see cref="HasJunctionReadsException"/>) applies. A failing row is dropped, and every later
    /// row of the same fusion name is dropped too unless that name already passed (<c>%failed</c>/<c>%passed</c>). A row without both dinucleotides cannot
    /// be tested (the Perl columns always exist; <c>?</c> is its value for "no breakpoint reads") and is kept as a pass.
    /// </remarks>
    /// <typeparam name="T">Row type.</typeparam>
    /// <param name="rows">Rows in pipeline order.</param>
    /// <param name="candidate">Selector of the candidate record.</param>
    /// <param name="junctionReadCount">Selector of <c>JunctionReadCount</c>.</param>
    /// <param name="junctionReadsException">Optional override of the AnnotFilterRule exception (see <see cref="FusionFilterOptions.JunctionReadsException"/>).</param>
    /// <returns>The passing rows, junction-read-count descending.</returns>
    public static List<T> FilterLikelyRtArtifacts<T>(
        IEnumerable<T> rows,
        Func<T, FusionCandidate> candidate,
        Func<T, int> junctionReadCount,
        Func<string, bool>? junctionReadsException = null)
    {
        ArgumentNullException.ThrowIfNull(rows);
        ArgumentNullException.ThrowIfNull(candidate);
        ArgumentNullException.ThrowIfNull(junctionReadCount);

        List<T> sorted = rows.OrderBy(junctionReadCount).ToList();
        sorted.Reverse();

        var passed = new HashSet<string>(StringComparer.Ordinal);
        var failed = new HashSet<string>(StringComparer.Ordinal);
        var result = new List<T>();
        foreach (T row in sorted)
        {
            FusionCandidate c = candidate(row);
            string name = c.Gene5Prime + "--" + c.Gene3Prime;
            if (failed.Contains(name))
            {
                continue;
            }

            bool pass = c.LeftBreakDinuc is null || c.RightBreakDinuc is null
                || (c.LeftBreakDinuc.ToUpperInvariant() + c.RightBreakDinuc.ToUpperInvariant()) is "GTAG" or "GCAG" or "ATAC"
                || name.Contains('@', StringComparison.Ordinal)
                || (c.Annotations is not null && RtFreePassRegex().IsMatch(c.Annotations))
                || name.Contains("IGH", StringComparison.Ordinal) || name.Contains("DUX4", StringComparison.Ordinal)
                || (junctionReadsException?.Invoke(name) ?? HasJunctionReadsException(name));

            if (pass)
            {
                passed.Add(name);
                result.Add(row);
            }
            else if (!passed.Contains(name))
            {
                failed.Add(name);
            }
        }

        return result;
    }

    // Perl `reverse sort { score <=> score || $b->{fusion_name} cmp $a->{fusion_name} }` (blast_filter.pl, promiscuity_filter.pl):
    // stable ascending sort (score, name descending), reversed => score descending, name ascending, ties in reverse input order.
    private static List<T> ReverseSortByScoreThenName<T>(IEnumerable<T> items, Func<T, double> score, Func<T, FusionCandidate> candidate)
    {
        var comparer = Comparer<T>.Create((x, y) =>
        {
            int c = score(x).CompareTo(score(y));
            if (c != 0) return c;
            FusionCandidate a = candidate(x), b = candidate(y);
            return string.CompareOrdinal(b.Gene5Prime + "--" + b.Gene3Prime, a.Gene5Prime + "--" + a.Gene3Prime);
        });
        List<T> sorted = items.OrderBy(x => x, comparer).ToList();
        sorted.Reverse();
        return sorted;
    }

    /// <summary>
    /// STAR-Fusion <c>AnnotFilterRule::fusion_has_junction_reads_exception</c> of the CTAT human fusion annotation library
    /// (<c>AnnotFilterRule.pm</c>, Dec152026 release, byte-identical to the unversioned file): fusions known to have complex
    /// breakpoints, <c>^IGH.*--CRLF2$</c> or <c>^CRLF2--IGH</c>, are exempt from <c>min_junction_reads</c>.
    /// </summary>
    /// <param name="fusionName"><c>GeneA--GeneB</c>.</param>
    public static bool HasJunctionReadsException(string fusionName)
    {
        ArgumentNullException.ThrowIfNull(fusionName);
        return IghCrlf2Regex().IsMatch(fusionName) || fusionName.StartsWith("CRLF2--IGH", StringComparison.Ordinal);
    }

    [System.Text.RegularExpressions.GeneratedRegex(@"^IGH.*--CRLF2$", System.Text.RegularExpressions.RegexOptions.CultureInvariant)]
    private static partial System.Text.RegularExpressions.Regex IghCrlf2Regex();

    // score_fusion: J*4 + S, multiplied by NON_REF_SPLICE_SCORE_PENALTY_FACTOR when SpliceType ne ONLY_REF_SPLICE.
    private static double ScoreFusion(FusionCandidate candidate, double j, double s)
        => (j * 4 + s) * (candidate.NonReferenceSplice || candidate.NoJunctionReadsIdentified ? NonReferenceSpliceScorePenalty : 1.0);

    // sort_fusions: `reverse sort { score <=> ; brkptA cmp ; brkptB cmp ; fusion_name (b cmp a) ; LeftGene (b cmp a) ; RightGene (b cmp a) }`
    // i.e. score descending, then brkptA and brkptB DESCENDING, then fusion name, left gene, right gene ascending (byte order).
    // Perl's sort is stable and reverse flips equal elements, which the ascending-sort + Reverse() below reproduces.
    private static List<T> SortFusions<T>(IEnumerable<T> items, Func<T, (FusionCandidate Candidate, double Score)> key)
    {
        var comparer = Comparer<T>.Create((x, y) =>
        {
            var (a, sa) = key(x);
            var (b, sb) = key(y);
            int c = sa.CompareTo(sb);
            if (c != 0) return c;
            c = string.CompareOrdinal(a.LeftBreakpoint ?? string.Empty, b.LeftBreakpoint ?? string.Empty);
            if (c != 0) return c;
            c = string.CompareOrdinal(a.RightBreakpoint ?? string.Empty, b.RightBreakpoint ?? string.Empty);
            if (c != 0) return c;
            c = string.CompareOrdinal(b.Gene5Prime + "--" + b.Gene3Prime, a.Gene5Prime + "--" + a.Gene3Prime);
            if (c != 0) return c;
            c = string.CompareOrdinal(LeftGeneOf(b), LeftGeneOf(a));
            return c != 0 ? c : string.CompareOrdinal(RightGeneOf(b), RightGeneOf(a));
        });

        var sorted = items.OrderBy(x => x, comparer).ToList();
        sorted.Reverse();
        return sorted;
    }

    // select_highest_scoring_fusion_per_breakpoint: input already sorted by score; first fusion per
    // brkptA^^^brkptB wins. Candidates without breakpoint strings are never collapsed.
    private static List<(FusionCandidate Candidate, double J, double S)> SelectHighestScoringPerBreakpoint(
        List<(FusionCandidate Candidate, double J, double S)> sorted)
    {
        var seen = new HashSet<(string, string)>();
        var result = new List<(FusionCandidate Candidate, double J, double S)>(sorted.Count);
        foreach (var f in sorted)
        {
            if (f.Candidate.LeftBreakpoint is { } left && f.Candidate.RightBreakpoint is { } right
                && !seen.Add((left, right)))
            {
                continue;
            }

            result.Add(f);
        }

        return result;
    }

    // The options of STAR-Fusion are read by Getopt::Long, which accepts finite numbers only. It has no lower limit, but a negative minimum does the same as 0. Percentages above 100 are accepted: they remove everything that is compared.
    private static void CheckFusionThresholds(FusionDetectionThresholds t, FusionFilterOptions o)
    {
        foreach ((double value, string name) in new (double, string)[] { (t.MinJunctionReads, nameof(t.MinJunctionReads)), (t.MinSumFrags, nameof(t.MinSumFrags)), (t.MinSpanningFragsOnly, nameof(t.MinSpanningFragsOnly)) })
        {
            CheckRange("thresholds", name, value);
        }

        foreach ((double value, string name) in new (double, string)[]
        {
            (o.TotalRnaSeqFragments, nameof(o.TotalRnaSeqFragments)), (o.MinFfpm, nameof(o.MinFfpm)), (o.MaxPromiscuity, nameof(o.MaxPromiscuity)), (o.MinPctDominantPromiscuity, nameof(o.MinPctDominantPromiscuity)),
            (o.MinNovelJunctionSupport, nameof(o.MinNovelJunctionSupport)), (o.MinAltPctJunction, nameof(o.MinAltPctJunction)), (o.ArribaMinSupport, nameof(o.ArribaMinSupport))
        })
        {
            CheckRange("options", name, value);
        }

        CheckRange("options", nameof(o.ArribaMaxHomologIdentity), o.ArribaMaxHomologIdentity, 1); // Arriba -L

        static void CheckRange(string parameter, string name, double value, double maximum = double.MaxValue)
        {
            if (!(value >= 0 && value <= maximum))
            {
                throw new ArgumentOutOfRangeException(parameter, value, maximum < double.MaxValue ? $"{name} must be between 0 and {maximum}." : $"{name} must be a finite number that is not negative.");
            }
        }
    }

    private static void CheckFusionCandidate(FusionCandidate candidate, string parameter)
    {
        if (candidate.Gene5Prime is null || candidate.Gene3Prime is null)
        {
            throw new ArgumentException("A candidate has a gene symbol that is null.", parameter);
        }

        if (candidate.SplitReads5Prime < 0 || candidate.SplitReads3Prime < 0 || candidate.DiscordantMates < 0)
        {
            throw new ArgumentException("Supporting-read counts cannot be negative.", parameter);
        }

        // Every count of a call is an int. The check covers all later sums of one candidate; merged candidates count distinct read names.
        if (SumSupport(candidate) > int.MaxValue)
        {
            throw new ArgumentException($"The supporting-read counts of {candidate.Gene5Prime}--{candidate.Gene3Prime} add up to more than {int.MaxValue}.", parameter);
        }

        if ((candidate.JunctionReadIds ?? []).Concat(candidate.SpanningFragmentIds ?? []).Any(id => id is null))
        {
            throw new ArgumentException($"The candidate {candidate.Gene5Prime}--{candidate.Gene3Prime} has a read name that is null.", parameter);
        }

        CheckBreakpointSites(candidate.Site5Prime ?? BreakpointSite.Cds, candidate.Site3Prime ?? BreakpointSite.Cds, parameter);
    }

    private static void CheckBreakpointSites(BreakpointSite site5, BreakpointSite site3, string parameter)
    {
        if (!Enum.IsDefined(site5) || !Enum.IsDefined(site3))
        {
            throw new ArgumentOutOfRangeException(parameter, Enum.IsDefined(site5) ? site3 : site5, $"The site is no value of {nameof(BreakpointSite)}.");
        }
    }

    // util/STAR-Fusion.filter :: remove_fusions_with_insufficient_support (integer J/S: `$J < 0.5` ⇔ J == 0).
    private static bool PassesStarFusionSupport(
        FusionCandidate candidate, int j, int s, FusionDetectionThresholds t, FusionFilterOptions o)
    {
        if (j + s < t.MinSumFrags)
        {
            return false;
        }

        if (candidate.NonReferenceSplice && j < o.MinNovelJunctionSupport)
        {
            return false;
        }

        if (j < t.MinJunctionReads)
        {
            string name = candidate.Gene5Prime + "--" + candidate.Gene3Prime;
            if (!(o.JunctionReadsException?.Invoke(name) ?? HasJunctionReadsException(name)))
            {
                return false;
            }
        }

        if (j == 0 && s < t.MinSpanningFragsOnly)
        {
            return false;
        }

        // `$S < 0.5 && $REQUIRE_LDAS && $fusion->{ldas} !~ /YES/i`: an undefined LDAS does not match /YES/i.
        return !(s == 0 && o.RequireLdas && candidate.LargeAnchorSupport != true);
    }

    // incorporate_FFPM_into_final_report.pl :: compute_FFPM  (sprintf "%.4f").
    private static double ComputeFfpmTerm(double fragments, long totalFragments)
        => PerlFixed(fragments / totalFragments * 1e6, 4);

    // Perl `sprintf("%.<decimals>f", x)` read back as a number. Both formats round the exact binary value, and ties (exactly representable values such as 0.125) to even.
    private static double PerlFixed(double value, int decimals)
        => double.Parse(value.ToString("F" + decimals, System.Globalization.CultureInfo.InvariantCulture), System.Globalization.CultureInfo.InvariantCulture);

    // FusionFilter util/promiscuity_filter.pl :: remove_promiscuous_fusions.
    private static List<(FusionCandidate Candidate, double J, double S)> RemovePromiscuousFusions(
        List<(FusionCandidate Candidate, double J, double S)> fusions, FusionFilterOptions o)
    {
        // Stage 1: filter_promiscuous_low_pct_prom_dom — partner counts and per-gene maximum support are
        // taken over the full input list, then low-percentage promiscuous pairs are dropped.
        Dictionary<string, HashSet<string>> partners = CountPartners(fusions);
        var maxSupport = new Dictionary<string, double>(StringComparer.Ordinal);
        foreach (var f in fusions)
        {
            double sum = f.J + f.S;
            foreach (string gene in new[] { GeneKey(f.Candidate.Gene5Prime), GeneKey(f.Candidate.Gene3Prime) })
            {
                if (!maxSupport.TryGetValue(gene, out double cur) || cur < sum)
                {
                    maxSupport[gene] = sum;
                }
            }
        }

        var stage1 = new List<(FusionCandidate Candidate, double J, double S)>();
        foreach (var f in fusions)
        {
            string a = GeneKey(f.Candidate.Gene5Prime);
            string b = GeneKey(f.Candidate.Gene3Prime);
            if (partners[a].Count > o.MaxPromiscuity || partners[b].Count > o.MaxPromiscuity)
            {
                double maxPartnerSupport = Math.Max(maxSupport[a], maxSupport[b]);
                double pct = PerlFixed((f.J + f.S) / maxPartnerSupport * 100, 1);
                if (pct < o.MinPctDominantPromiscuity)
                {
                    continue;
                }
            }

            stage1.Add(f);
        }

        // Stage 2: filter_remaining_promiscuous_fusions — partners re-counted on the survivors, optionally
        // re-assessed by chromosomal loci (100 kb bins of the gene midpoint), then any still-promiscuous pair is dropped.
        partners = CountPartners(stage1);
        var result = new List<(FusionCandidate Candidate, double J, double S)>();
        foreach (var f in stage1)
        {
            string a = GeneKey(f.Candidate.Gene5Prime);
            string b = GeneKey(f.Candidate.Gene3Prime);
            int na = partners[a].Count;
            int nb = partners[b].Count;
            if (o.GeneSpanLookup is not null)
            {
                if (na > o.MaxPromiscuity)
                {
                    na = CountLoci(partners[a], o);
                }

                if (nb > o.MaxPromiscuity)
                {
                    nb = CountLoci(partners[b], o);
                }
            }

            if (na > o.MaxPromiscuity || nb > o.MaxPromiscuity)
            {
                continue;
            }

            result.Add(f);
        }

        return result;
    }

    private static Dictionary<string, HashSet<string>> CountPartners(
        List<(FusionCandidate Candidate, double J, double S)> fusions)
    {
        var partners = new Dictionary<string, HashSet<string>>(StringComparer.Ordinal);
        foreach (var f in fusions)
        {
            string a = GeneKey(f.Candidate.Gene5Prime);
            string b = GeneKey(f.Candidate.Gene3Prime);
            if (!partners.TryGetValue(a, out var setA)) partners[a] = setA = new HashSet<string>(StringComparer.Ordinal);
            if (!partners.TryGetValue(b, out var setB)) partners[b] = setB = new HashSet<string>(StringComparer.Ordinal);
            setA.Add(b);
            setB.Add(a);
        }

        return partners;
    }

    // Malformed (null) symbols must not crash dictionary keying; a sentinel keeps them distinct from "".
    private static string GeneKey(string? gene) => gene ?? "\0null";

    // promiscuity_filter.pl :: reassess_loci_count — distinct "chr:int(midpoint / 1e5)" tokens.
    private static int CountLoci(IEnumerable<string> genes, FusionFilterOptions options)
    {
        var loci = new HashSet<string>(StringComparer.Ordinal);
        foreach (string gene in genes)
        {
            GeneSpan span = RequireGeneSpan(options, gene);
            double midpoint = ((double)span.Start + span.End) / 2.0;
            loci.Add(span.Chromosome + ":" + (long)Math.Truncate(midpoint / 1e5));
        }

        return loci.Count;
    }

    // Gene_overlap_check.pm: `$GENE_TO_SPAN_INFO{$gene_id} or confess "Error, no gene span info stored for gene $gene_id"`. Asked only when a decision depends on the span.
    private static GeneSpan RequireGeneSpan(FusionFilterOptions options, string gene)
        => options.GeneSpanLookup!(gene) is { Chromosome: not null } span
            ? span
            : throw new ArgumentException($"{nameof(FusionFilterOptions.GeneSpanLookup)} has no span for the gene '{gene}'; the promiscuity or paralog rule cannot be applied without it.", nameof(options));

    private static FusionReadingFrame ResolveReadingFrame(FusionCandidate candidate)
    {
        // Arriba: when the peptide is available its classification is authoritative.
        if (candidate.FusionPeptide is not null)
        {
            return ClassifyFusionPeptide(candidate.FusionPeptide);
        }

        return ClassifyJunctionFrame(candidate.Site5Prime, candidate.Site3Prime,
                candidate.FivePrimeCodingBases, candidate.ThreePrimeStartPhase, strict: false,
                candidate.FivePrimeStopCodonRetained, candidate.ThreePrimeCodingBases) switch
        {
            BreakpointFrameStatus.InFrame => FusionReadingFrame.InFrame,
            BreakpointFrameStatus.OutOfFrame => FusionReadingFrame.OutOfFrame,
            BreakpointFrameStatus.StopCodon => FusionReadingFrame.StopCodon,
            _ => FusionReadingFrame.Unknown,
        };
    }

    /// <summary>
    /// Site-driven reading-frame call shared by <see cref="DetectFusions(IEnumerable{FusionCandidate}, FusionDetectionThresholds, FusionFilterOptions)"/>
    /// and <see cref="AnalyzeBreakpoint"/> so both report the same Arriba <c>reading_frame</c> value.
    /// Closed form of <c>get_fusion_peptide_sequence</c> / <c>is_in_frame</c> (source/annotate_protein_domains.cpp), verified by
    /// executing the compiled Arriba code on 11 994 synthetic fusions (both strands, every site combination; TestData/Oncology/gen5.py, seeds 3-5); 98.6 % of them
    /// are reproduced exactly, the rest depend on the junction sequence (see <see cref="AnalyzeBreakpoint"/>):
    /// <list type="bullet">
    /// <item>5' breakpoint in the 5'UTR: no coding region in the 5' part → <c>.</c> (NotPredicted);</item>
    /// <item>5' breakpoint in the 3'UTR, or the 5' stop codon is part of the transcribed 5' bases (<paramref name="stopRetained"/>, any site but CDS):
    /// <c>stop-codon</c>; without retained stop an intergenic 5' breakpoint has no 5' transcript → NotPredicted;</item>
    /// <item>5' breakpoint at a reported non-CDS site with no coding base upstream (<c>fivePrimeCodingBases == 0</c>): NotPredicted
    /// (an unreported site, <see langword="null"/>, is unknown and is not treated as non-CDS);</item>
    /// <item>3' breakpoint in the 3'UTR, intergenic without 3 retained 3' coding bases, or fewer than 3 retained 3' coding bases at any site (no complete
    /// in-frame codon after the junction; a stop codon is not upper case) → <c>out-of-frame</c>;</item>
    /// <item>fewer than 3 coding bases upstream (no complete upper-case 5' codon) → <c>out-of-frame</c>;</item>
    /// <item>otherwise the codon-phase rule <see cref="IsInFrame"/>.</item>
    /// </list>
    /// Intronic/intergenic bases that Arriba translates through are folded into <paramref name="threePrimeStartPhase"/> by the caller.
    /// </summary>
    /// <param name="strict">
    /// When the codon-phase rule is reached with both sites CDS, invalid quantities throw (strict) or yield
    /// NotPredicted; with a non-CDS site invalid/absent quantities always yield NotPredicted (no coding information).
    /// </param>
    private static BreakpointFrameStatus ClassifyJunctionFrame(
        BreakpointSite? site5, BreakpointSite? site3, int fivePrimeCodingBases, int threePrimeStartPhase, bool strict,
        bool stopRetained = false, int threePrimeCodingBases = -1)
    {
        switch (site5)
        {
            case BreakpointSite.FivePrimeUtr:
                return BreakpointFrameStatus.NotPredicted;
            case BreakpointSite.ThreePrimeUtr:
                return BreakpointFrameStatus.StopCodon;
            case BreakpointSite.Intergenic:
                return stopRetained ? BreakpointFrameStatus.StopCodon : BreakpointFrameStatus.NotPredicted;
        }

        if (stopRetained && site5 != BreakpointSite.Cds)
        {
            return BreakpointFrameStatus.StopCodon;
        }

        // Only an explicitly reported non-CDS site carries the Arriba "no coding base upstream" meaning; an unreported site (null)
        // is unknown, not "outside the CDS", so zero coding bases there fall through to the numeric rule (< 3 bases -> out-of-frame).
        if (site5 is not null && site5 != BreakpointSite.Cds && fivePrimeCodingBases == 0)
        {
            return BreakpointFrameStatus.NotPredicted;
        }

        if (site3 == BreakpointSite.ThreePrimeUtr
            || (site3 == BreakpointSite.Intergenic && threePrimeCodingBases < MinFrameCodonBases)
            || (threePrimeCodingBases >= 0 && threePrimeCodingBases < MinFrameCodonBases))
        {
            return BreakpointFrameStatus.OutOfFrame;
        }

        bool bothCds = site5 == BreakpointSite.Cds && site3 == BreakpointSite.Cds;
        bool valid = fivePrimeCodingBases >= 0 && threePrimeStartPhase >= 0 && threePrimeStartPhase < CodonLength;
        if (!valid && !(bothCds && strict))
        {
            return BreakpointFrameStatus.NotPredicted;
        }

        if (valid && fivePrimeCodingBases < MinFrameCodonBases)
        {
            return BreakpointFrameStatus.OutOfFrame;
        }

        return IsInFrame(fivePrimeCodingBases, threePrimeStartPhase)
            ? BreakpointFrameStatus.InFrame
            : BreakpointFrameStatus.OutOfFrame;
    }

    /// <summary>One complete codon: an in-frame residue is upper case (Arriba) only when all three bases come from the same partner.</summary>
    private const int MinFrameCodonBases = 3;

    #endregion


    #region Known Fusion Database Lookup (ONCO-FUSION-002)

    /// <summary>
    /// HGNC fusion-designation separator: a double colon between the 5' and 3' partner symbols.
    /// Source: Bruford et al. (2021), HGNC recommendations for the designation of gene fusions —
    /// "HGNC recommends that a new separator—a double colon (::)—be used in describing gene fusions,
    /// e.g., BCR::ABL1." https://pmc.ncbi.nlm.nih.gov/articles/PMC8550944/
    /// </summary>
    public const string FusionDesignationSeparator = "::";

    /// <summary>
    /// HGNC read-through designation separator: a hyphen, e.g. <c>INS-IGF2</c>. Bruford et al. (2021): "The HGNC has approved the use
    /// of the hyphen separator" for "denoting readthrough transcripts, e.g., INS-IGF2", while "The double colon (::) should be used
    /// for all types of gene fusions". Such names are given to established read-through transcripts of neighbouring genes; a chimeric transcript is not one because a deletion shorter than 400 kb
    /// (<see cref="FusionBreakpointGeometry.IsReadThrough"/>) could also be transcription into the next gene. https://pmc.ncbi.nlm.nih.gov/articles/PMC8550944/
    /// </summary>
    public const string ReadThroughDesignationSeparator = "-";

    /// <summary>
    /// The result of looking a fusion up against a known-fusion set.
    /// </summary>
    /// <param name="Designation">The HGNC <c>5'::3'</c> designation of the queried fusion (e.g. <c>BCR::ABL1</c>), or <c>5'-3'</c> (<c>INS-IGF2</c>) when the entry that matched is that of a read-through transcript.</param>
    /// <param name="IsKnown"><see langword="true"/> if the directional designation was present in the supplied set.</param>
    /// <param name="Annotation">The caller-supplied annotation for the matched designation, or <see langword="null"/> if not known.</param>
    /// <param name="IsReciprocalMatch">
    /// <see langword="true"/> iff the match was found only through the reciprocal <c>3'::5'</c> key, which is allowed solely
    /// when the caller flags the 5'/3' orientation as ambiguous (Arriba <c>transcript_start_ambiguous</c>).
    /// </param>
    public readonly record struct KnownFusionMatch(
        string Designation, bool IsKnown, string? Annotation, bool IsReciprocalMatch = false);

    /// <summary>
    /// Formats the HGNC designation of a gene fusion as <c>gene5p::gene3p</c>.
    /// The 5' partner is always written first, before the double colon, irrespective of chromosomal
    /// location or gene orientation; the designation is therefore directional (A::B ≠ B::A).
    /// Source: Bruford et al. (2021), HGNC recommendations for the designation of gene fusions —
    /// "the 5′ partner gene should always be listed first in the description of a fusion gene, i.e.,
    /// before the double colon" and "a double colon (::) … e.g., BCR::ABL1".
    /// https://pmc.ncbi.nlm.nih.gov/articles/PMC8550944/
    /// </summary>
    /// <param name="gene5p">5' (upstream) partner gene symbol; must be non-empty.</param>
    /// <param name="gene3p">3' (downstream) partner gene symbol; must be non-empty.</param>
    /// <param name="isReadThrough">The transcript is an established read-through transcript of neighbouring genes (not a fusion gene): the HGNC hyphen designation
    /// <c>gene5p-gene3p</c> is returned (Bruford et al. 2021, <c>INS-IGF2</c>). Default <see langword="false"/> (<c>::</c>). Do not pass <see cref="FusionCall.IsReadThrough"/>: that flag means "deletion/read-through" (Arriba), and
    /// a call that may be a deletion keeps the double colon, which covers "all types of gene fusions".</param>
    /// <returns>The designation string <c>gene5p + "::" + gene3p</c> (or <c>gene5p + "-" + gene3p</c> for a read-through).</returns>
    /// <exception cref="ArgumentException">Either symbol is null, empty, or whitespace.</exception>
    public static string GetFusionAnnotation(string gene5p, string gene3p, bool isReadThrough = false)
    {
        if (string.IsNullOrWhiteSpace(gene5p))
        {
            throw new ArgumentException("5' partner gene symbol must be non-empty.", nameof(gene5p));
        }

        if (string.IsNullOrWhiteSpace(gene3p))
        {
            throw new ArgumentException("3' partner gene symbol must be non-empty.", nameof(gene3p));
        }

        return gene5p + (isReadThrough ? ReadThroughDesignationSeparator : FusionDesignationSeparator) + gene3p;
    }

    /// <summary>
    /// Looks a detected fusion up against a caller-supplied set of known fusions, keyed by their
    /// HGNC <c>5'::3'</c> designation.
    /// </summary>
    /// <remarks>
    /// The key is <c>5'::3'</c> whatever the read-through flag says: <see cref="FusionCall.IsReadThrough"/> is Arriba's "deletion/read-through" (a deletion shorter than 400 kb), true for fusion genes such as
    /// GOPC::ROS1 or STIL::TAL1, and Arriba's own known-fusion rule does not look at it. When there is no such entry, an entry with the hyphenated designation of the read-through transcript (<c>INS-IGF2</c>,
    /// Bruford 2021) is accepted, unless the geometry of the call excludes a read-through (<see cref="FusionCall.Candidate"/> with a geometry that is not <see cref="FusionBreakpointGeometry.IsReadThrough"/>).
    /// The lookup is <b>directional</b>: the key is built with the 5' partner first (per Bruford et al. 2021),
    /// so a reciprocal fusion (partners swapped) is a different designation and does NOT match.
    /// Symbol comparison is case-insensitive (ordinal-ignore-case); the known-fusion set membership and the
    /// annotation text come from the caller; <see cref="GetBundledMitelmanFusions"/> is a ready-made set
    /// (Mitelman Database pairs as distributed with Arriba).
    /// Source (designation format and directional keying): Bruford et al. (2021),
    /// https://pmc.ncbi.nlm.nih.gov/articles/PMC8550944/
    /// Real known-fusion lists follow the same convention: Arriba <c>known_fusions</c> — "The order of the given regions is
    /// important. The region given in the first column is assumed to denote the 5' end of the fusion and the region in the
    /// second column to be the 3' end. If Arriba cannot determine with confidence which gene constitutes the 5' and which the
    /// 3' end of a fusion prediction, then the order is ignored and the prediction is rescued in both cases"
    /// (https://github.com/suhrig/arriba/wiki/04-Input-files, <c>source/recover_known_fusions.cpp</c>). That second rule is
    /// <paramref name="orientationAmbiguous"/>.
    /// </remarks>
    /// <param name="fusion">The fusion to look up (its 5'/3' partners define the key).</param>
    /// <param name="knownFusions">
    /// Caller-supplied map from <c>5'::3'</c> designation (or <c>5'-3'</c> for a read-through transcript) to its annotation. For case-insensitive matching,
    /// supply a dictionary built with <see cref="StringComparer.OrdinalIgnoreCase"/> (the method also probes
    /// case-insensitively when the dictionary is not already case-insensitive).
    /// </param>
    /// <param name="orientationAmbiguous">
    /// The 5'/3' assignment of the call is not reliable (Arriba <c>transcript_start_ambiguous</c>): when the directional key
    /// is absent the reciprocal <c>3'::5'</c> key is also tried (default <see langword="false"/> = strictly directional).
    /// </param>
    /// <returns>A <see cref="KnownFusionMatch"/> reporting the designation and, if present, its annotation.</returns>
    /// <exception cref="ArgumentNullException"><paramref name="knownFusions"/> is null.</exception>
    /// <exception cref="ArgumentException">A fusion partner symbol is null, empty, or whitespace.</exception>
    public static KnownFusionMatch MatchKnownFusions(
        FusionCall fusion,
        IReadOnlyDictionary<string, string> knownFusions,
        bool orientationAmbiguous = false)
    {
        ArgumentNullException.ThrowIfNull(knownFusions);
        return MatchKnownFusion(fusion.Gene5Prime, fusion.Gene3Prime, fusion.IsReadThrough || fusion.Candidate is not { Geometry: not null }, orientationAmbiguous, knownFusions);
    }

    /// <summary>
    /// <see cref="MatchKnownFusions(FusionCall, IReadOnlyDictionary{string, string}, bool)"/> for an event of <see cref="RunArriba"/>. What the caller states there follows from the event: the 5' gene from
    /// <see cref="ArribaFusionEvent.TranscriptStartsInGene1"/>, a possible read-through transcript from <see cref="ArribaFusionEvent.IsReadThrough"/>, and the reciprocal key is tried when <c>recover_known_fusions</c> does it:
    /// <see cref="ArribaFusionEvent.TranscriptStartAmbiguous"/>, and the breakpoints are on different contigs or at least 1 Mb apart.
    /// </summary>
    /// <remarks>
    /// The set is searched by gene names. Arriba itself compares coordinates: with <see cref="ArribaOptions.Tags"/> = <see cref="GetBundledArribaKnownFusionLines"/> the column <see cref="ArribaOutputRow.Tags"/> says <c>Mitelman</c>
    /// for a known pair, whatever name the annotation gives to the genes, but only in the given order of the genes.
    /// </remarks>
    /// <param name="fusion">The event. A breakpoint between genes has no gene and is written <c>?</c>, the HGNC notation of an unknown partner (<c>ABL1::?</c>).</param>
    /// <param name="knownFusions">As for the overload with a <see cref="FusionCall"/>.</param>
    /// <returns>The designation of the event and, if present, its annotation.</returns>
    /// <exception cref="ArgumentNullException">An argument is null.</exception>
    /// <exception cref="ArgumentException">A gene has no name.</exception>
    public static KnownFusionMatch MatchKnownFusions(ArribaFusionEvent fusion, IReadOnlyDictionary<string, string> knownFusions)
    {
        ArgumentNullException.ThrowIfNull(fusion);
        ArgumentNullException.ThrowIfNull(knownFusions);
        (ArribaGene five, ArribaGene three) = fusion.TranscriptStartsInGene1 ? (fusion.Gene1, fusion.Gene2) : (fusion.Gene2, fusion.Gene1);
        return MatchKnownFusion(NameOf(five), NameOf(three), fusion.IsReadThrough, MaySwapKnownFusion(fusion), knownFusions);

        static string NameOf(ArribaGene gene) => gene.IsDummy ? UnknownFusionPartner : gene.Source?.GeneName ?? gene.Name!;
    }

    /// <summary>As the overload with an <see cref="ArribaFusionEvent"/>, for the event of a row of <c>fusions.tsv</c> (<see cref="GetArribaOutputRows"/>).</summary>
    /// <param name="fusion">The row; <see cref="ArribaOutputRow.Event"/> is used.</param>
    /// <param name="knownFusions">As for the overload with a <see cref="FusionCall"/>.</param>
    /// <returns>The designation of the event and, if present, its annotation.</returns>
    /// <exception cref="ArgumentNullException">An argument or the event is null.</exception>
    /// <exception cref="ArgumentException">A gene has no name.</exception>
    public static KnownFusionMatch MatchKnownFusions(ArribaOutputRow fusion, IReadOnlyDictionary<string, string> knownFusions)
    {
        ArgumentNullException.ThrowIfNull(fusion);
        return MatchKnownFusions(fusion.Event, knownFusions);
    }

    /// <summary>HGNC: a partner that is not known, <c>ABL1::?</c>.</summary>
    private const string UnknownFusionPartner = "?";

    private static KnownFusionMatch MatchKnownFusion(string gene5Prime, string gene3Prime, bool mayBeReadThrough, bool orientationAmbiguous, IReadOnlyDictionary<string, string> knownFusions)
    {
        string designation = GetFusionAnnotation(gene5Prime, gene3Prime);
        if (TryFindDesignation(gene5Prime, gene3Prime, out string matched, out string? annotation))
        {
            return new KnownFusionMatch(matched, IsKnown: true, annotation);
        }

        if (orientationAmbiguous && TryFindDesignation(gene3Prime, gene5Prime, out _, out annotation))
        {
            return new KnownFusionMatch(designation, IsKnown: true, annotation, IsReciprocalMatch: true);
        }

        return new KnownFusionMatch(designation, IsKnown: false, Annotation: null);

        // "::" first; the hyphenated name of a read-through transcript only when the call can be one.
        bool TryFindDesignation(string gene5p, string gene3p, out string key, out string? found)
        {
            key = GetFusionAnnotation(gene5p, gene3p);
            if (TryFindKnownFusion(knownFusions, key, out found))
            {
                return true;
            }

            key = GetFusionAnnotation(gene5p, gene3p, isReadThrough: true);
            return mayBeReadThrough && TryFindKnownFusion(knownFusions, key, out found);
        }
    }

    // Try the supplied dictionary's own comparer first; if it is not case-insensitive, fall back to an explicit
    // case-insensitive scan so that e.g. "eml4::alk" matches a stored "EML4::ALK" (HGNC symbols are case-defined,
    // but inputs vary in case; Arriba itself matches gene names case-sensitively).
    private static bool TryFindKnownFusion(
        IReadOnlyDictionary<string, string> knownFusions, string key, out string? annotation)
    {
        if (knownFusions.TryGetValue(key, out annotation))
        {
            return true;
        }

        foreach (KeyValuePair<string, string> entry in knownFusions)
        {
            if (string.Equals(entry.Key, key, StringComparison.OrdinalIgnoreCase))
            {
                annotation = entry.Value;
                return true;
            }
        }

        annotation = null;
        return false;
    }

    #endregion


    #region Fusion Breakpoint Analysis (ONCO-FUSION-003)

    /// <summary>
    /// Location category of a fusion breakpoint within a partner transcript, mirroring the Arriba
    /// <c>site1</c>/<c>site2</c> output column. Source: Arriba output spec — "Possible values are: 5'UTR,
    /// 3'UTR, UTR, CDS, exon, intron, and intergenic". https://github.com/suhrig/arriba/wiki/05-Output-files
    /// </summary>
    public enum BreakpointSite
    {
        /// <summary>Coding sequence.</summary>
        Cds,

        /// <summary>5' untranslated region.</summary>
        FivePrimeUtr,

        /// <summary>3' untranslated region.</summary>
        ThreePrimeUtr,

        /// <summary>Untranslated region (strand/UTR side not resolved).</summary>
        Utr,

        /// <summary>Exon (non-coding part).</summary>
        Exon,

        /// <summary>Intron.</summary>
        Intron,

        /// <summary>Intergenic region.</summary>
        Intergenic
    }

    /// <summary>
    /// Reading-frame consequence reported by <see cref="AnalyzeBreakpoint"/>, mirroring the Arriba
    /// <c>reading_frame</c> column. Source: Arriba output spec — reading_frame ∈ {in-frame, out-of-frame,
    /// stop-codon, .}; the dot is used when "the peptide sequence cannot be predicted", e.g. because "the breakpoint of
    /// the 5' gene does not overlap a coding region". https://github.com/suhrig/arriba/wiki/05-Output-files
    /// </summary>
    public enum BreakpointFrameStatus
    {
        /// <summary>A complete codon of each partner next to the junction and the codon phase kept (Arriba <c>in-frame</c>); the breakpoints may also be in an intron, exon or intergenic region whose bases are translated through.</summary>
        InFrame,

        /// <summary>The codon phase is shifted, or there is no complete codon of one partner next to the junction, e.g. a 3' breakpoint in the 3'UTR (Arriba <c>out-of-frame</c>).</summary>
        OutOfFrame,

        /// <summary>
        /// A stop codon precedes the junction (at least two of its three bases come from the 5' partner), so the 3' end is
        /// not translated (Arriba <c>stop-codon</c>; also the 5' breakpoint in the 5' gene's 3'UTR).
        /// </summary>
        StopCodon,

        /// <summary>
        /// Frame cannot be called because the 5' part has no coding region (5' breakpoint in the 5'UTR, intergenic, or at another non-CDS
        /// site with no coding base before it) or the coding quantities are unavailable for a non-CDS breakpoint (Arriba <c>.</c>).
        /// </summary>
        NotPredicted
    }

    /// <summary>
    /// A fusion breakpoint described by its per-partner site categories and the coding-frame quantities
    /// needed to call the junction reading frame. The 5'/3' partner symbols carry over from a
    /// <see cref="FusionCall"/>; <see cref="FivePrimeCodingBases"/> and <see cref="ThreePrimeStartPhase"/>
    /// are the same coding-frame inputs used by <see cref="IsInFrame"/> (ONCO-FUSION-001). Read class
    /// schema follows Arriba (Uhrig et al. 2021). https://github.com/suhrig/arriba/wiki/05-Output-files
    /// </summary>
    /// <param name="Gene5Prime">5' (upstream) fusion partner gene symbol.</param>
    /// <param name="Gene3Prime">3' (downstream) fusion partner gene symbol.</param>
    /// <param name="Site5Prime">Site category of the breakpoint in the 5' partner.</param>
    /// <param name="Site3Prime">Site category of the breakpoint in the 3' partner.</param>
    /// <param name="FivePrimeCodingBases">Coding bases the 5' partner contributes upstream of the breakpoint (≥ 0).</param>
    /// <param name="ThreePrimeStartPhase">Coding-start phase (0, 1, or 2) of the 3' partner at the breakpoint. For an intronic/intergenic breakpoint
    /// Arriba translates through the retained non-coding bases, so the phase is that of the first retained 3' base extended linearly over them,
    /// minus the retained non-coding 5' bases: <c>(offset − retainedNonCodingBases) mod 3</c> (equal to the plain coding phase for a CDS breakpoint).</param>
    /// <param name="FivePrimeStopCodonRetained">The 5' partner's transcribed part contains the complete stop codon (5' intron/exon after the CDS end, or an intergenic breakpoint downstream of the 5' gene): Arriba <c>stop-codon</c>. Ignored for a CDS 5' breakpoint.</param>
    /// <param name="ThreePrimeCodingBases">Coding bases (CDS, stop codon excluded) retained by the 3' partner downstream of the breakpoint; -1 = unknown. Below 3 there is no complete in-frame codon after the junction (Arriba: out-of-frame); an intergenic 3' breakpoint is in-frame-capable only when this is ≥ 3.</param>
    public readonly record struct FusionBreakpoint(
        string Gene5Prime,
        string Gene3Prime,
        BreakpointSite Site5Prime,
        BreakpointSite Site3Prime,
        int FivePrimeCodingBases,
        int ThreePrimeStartPhase,
        bool FivePrimeStopCodonRetained = false,
        int ThreePrimeCodingBases = -1);

    /// <summary>The breakpoint-analysis result for a fusion junction.</summary>
    /// <param name="Gene5Prime">5' partner (carried through unchanged).</param>
    /// <param name="Gene3Prime">3' partner (carried through unchanged).</param>
    /// <param name="Site5Prime">Site category of the 5' breakpoint.</param>
    /// <param name="Site3Prime">Site category of the 3' breakpoint.</param>
    /// <param name="BreakpointInCoding">True iff both breakpoints lie in CDS (a coding-to-coding junction).</param>
    /// <param name="FrameStatus">Reading-frame consequence of the junction.</param>
    public readonly record struct BreakpointAnalysis(
        string Gene5Prime,
        string Gene3Prime,
        BreakpointSite Site5Prime,
        BreakpointSite Site3Prime,
        bool BreakpointInCoding,
        BreakpointFrameStatus FrameStatus);

    /// <summary>The predicted protein product of a fusion junction.</summary>
    /// <param name="ChimericCds">The chimeric coding sequence = 5' CDS prefix ++ 3' CDS suffix (uppercased DNA).</param>
    /// <param name="Peptide">The translated fusion peptide, truncated at the first stop codon.</param>
    /// <param name="Effect">
    /// Reading-frame effect of the junction: InFrame / OutOfFrame, or StopCodon when the first stop codon lies before the
    /// junction (Arriba <c>stop-codon</c>).
    /// </param>
    /// <param name="HasPrematureStop">True iff the peptide ends before the end of the chimeric CDS: the first stop codon is not its last whole codon. The stop codon of the 3' partner at the end of the CDS is the regular end of the
    /// protein. Not the same as Arriba's <c>stop-codon</c> (<paramref name="Effect"/>), which tells whether a stop codon lies before the junction.</param>
    /// <param name="InFrameWithMutation">
    /// AGFusion <c>in-frame (with mutation)</c>: the junction is in-frame but splits a codon (5' prefix length not a
    /// multiple of 3), so the spanning codon is a new chimeric codon.
    /// </param>
    public readonly record struct FusionProteinPrediction(
        string ChimericCds,
        string Peptide,
        BreakpointFrameStatus Effect,
        bool HasPrematureStop,
        bool InFrameWithMutation = false);

    /// <summary>
    /// Analyzes a fusion breakpoint: reports the per-partner site categories and calls the junction reading frame
    /// with the same site rules as <see cref="DetectFusions(IEnumerable{FusionCandidate}, FusionDetectionThresholds, FusionFilterOptions)"/>
    /// (Arriba <c>reading_frame</c>). The first rule that applies decides:
    /// <list type="number">
    /// <item>5' breakpoint in the 5'UTR → <see cref="BreakpointFrameStatus.NotPredicted"/> ("the breakpoint of the 5' gene does not overlap a coding region");</item>
    /// <item>5' breakpoint in the 3'UTR, or at any site but CDS with the stop codon retained → <see cref="BreakpointFrameStatus.StopCodon"/>;</item>
    /// <item>any other intergenic 5' breakpoint, or a non-CDS 5' site with zero coding bases → <see cref="BreakpointFrameStatus.NotPredicted"/>;</item>
    /// <item>3' breakpoint in the 3'UTR, 0 to 2 retained 3' coding bases, or an intergenic 3' breakpoint without at least 3 known ones → <see cref="BreakpointFrameStatus.OutOfFrame"/>;</item>
    /// <item>fewer than 3 coding bases of the 5' partner → <see cref="BreakpointFrameStatus.OutOfFrame"/>;</item>
    /// <item>otherwise the codon phase, <see cref="IsInFrame"/>.</item>
    /// </list>
    /// Absent or invalid coding quantities that reach the last two rules give NotPredicted at a non-CDS breakpoint and throw at a CDS-to-CDS junction. The rules see no sequence: a stop codon
    /// that arises at the junction itself or in retained non-coding bases is only found from the peptide (<see cref="ClassifyFusionPeptide"/>).
    /// Source: Arriba output spec (site / reading_frame) https://github.com/suhrig/arriba/wiki/05-Output-files and
    /// <c>source/annotate_protein_domains.cpp</c>; AGFusion frame rule (Murphy &amp; Elemento 2016).
    /// </summary>
    /// <param name="fusion">The breakpoint to analyze.</param>
    /// <returns>The site categories and reading-frame consequence of the junction.</returns>
    /// <exception cref="ArgumentOutOfRangeException">
    /// A site is no value of <see cref="BreakpointSite"/>. Or both breakpoints are CDS, none of the first four frame rules applies, and <see cref="FusionBreakpoint.FivePrimeCodingBases"/> is negative or
    /// <see cref="FusionBreakpoint.ThreePrimeStartPhase"/> is outside {0, 1, 2}.
    /// </exception>
    public static BreakpointAnalysis AnalyzeBreakpoint(FusionBreakpoint fusion)
    {
        CheckBreakpointSites(fusion.Site5Prime, fusion.Site3Prime, nameof(fusion));
        bool bothCoding = fusion.Site5Prime == BreakpointSite.Cds
                       && fusion.Site3Prime == BreakpointSite.Cds;

        BreakpointFrameStatus frame = ClassifyJunctionFrame(fusion.Site5Prime, fusion.Site3Prime,
            fusion.FivePrimeCodingBases, fusion.ThreePrimeStartPhase, strict: true,
            fusion.FivePrimeStopCodonRetained, fusion.ThreePrimeCodingBases);

        return new BreakpointAnalysis(
            fusion.Gene5Prime,
            fusion.Gene3Prime,
            fusion.Site5Prime,
            fusion.Site3Prime,
            bothCoding,
            frame);
    }

    /// <summary>
    /// Predicts the protein product of a fusion from the two partners' coding sequences. The chimeric CDS
    /// is the 5' partner's CDS taken up to the breakpoint (a prefix) concatenated with the 3' partner's CDS
    /// taken from the breakpoint onward (a suffix); it is then translated with the standard genetic code
    /// (NCBI Table 1) and truncated at the first stop codon.
    /// Source (verbatim from AGFusion model.py, Murphy &amp; Elemento 2016):
    /// <c>cds_5prime = transcript1.coding_sequence[0:junction5]</c>,
    /// <c>cds_3prime = transcript2.coding_sequence[junction3:]</c>,
    /// <c>seq = cds_5prime + cds_3prime</c>,
    /// <c>protein_seq = cds.seq.translate(); protein_seq = protein_seq[0:protein_seq.find("*")]</c>.
    /// When the junction is out-of-frame the chimeric CDS is first trimmed to a whole number of codons
    /// (<c>cds[0:3*(len//3)]</c>) so the 3' partner is read in its (shifted) frame.
    /// Deliberate deviation: AGFusion's <c>protein_seq[0:protein_seq.find("*")]</c> evaluates to <c>[0:-1]</c> when no stop
    /// exists, silently dropping the last residue (Biopython: <c>Seq("ATGAAAGATGGT").translate()</c> = "MKDG" but AGFusion
    /// reports "MKD"); this method keeps the full peptide in that case.
    /// https://raw.githubusercontent.com/murphycj/AGFusion/master/agfusion/model.py
    /// </summary>
    /// <param name="fusion">The breakpoint; only its two offsets are used, see <paramref name="transcripts"/>.</param>
    /// <param name="transcripts">
    /// The two partner CDS sequences as (fivePrimeCds, threePrimeCds): the 5' partner's full coding sequence
    /// and the 3' partner's full coding sequence (DNA, A/C/G/T). The breakpoint offsets are taken from
    /// <paramref name="fusion"/>: the 5' prefix length is <see cref="FusionBreakpoint.FivePrimeCodingBases"/>
    /// and the 3' suffix starts at <see cref="FusionBreakpoint.ThreePrimeStartPhase"/> (here a 0-based offset into the 3' CDS,
    /// any value in [0, len]; the frame uses its codon phase <c>offset mod 3</c>, as AGFusion derives the effect from the piece
    /// lengths).
    /// </param>
    /// <returns>The chimeric CDS, the translated (first-stop-truncated) peptide, the frame effect, and a premature-stop flag.</returns>
    /// <exception cref="ArgumentNullException">A CDS sequence is null.</exception>
    /// <exception cref="ArgumentOutOfRangeException">
    /// An offset is out of range for its CDS.
    /// </exception>
    /// <exception cref="ArgumentException">
    /// A codon before the first stop codon cannot be translated because it contains a character that is no IUPAC nucleotide code, such as <c>-AA</c> or <c>XXX</c>.
    /// Biopython's <c>Seq.translate</c>, which AGFusion calls, raises <c>TranslationError</c> for the same codons; like there the gap codon <c>---</c> becomes the residue <c>-</c> and <c>X</c> is
    /// accepted where every base gives the same amino acid (<c>GCX</c> = Ala).
    /// </exception>
    public static FusionProteinPrediction PredictFusionProtein(
        FusionBreakpoint fusion,
        (string FivePrimeCds, string ThreePrimeCds) transcripts)
    {
        ArgumentNullException.ThrowIfNull(transcripts.FivePrimeCds);
        ArgumentNullException.ThrowIfNull(transcripts.ThreePrimeCds);

        string fivePrimeCds = transcripts.FivePrimeCds.ToUpperInvariant();
        string threePrimeCds = transcripts.ThreePrimeCds.ToUpperInvariant();

        int junction5 = fusion.FivePrimeCodingBases;
        int junction3 = fusion.ThreePrimeStartPhase;

        if (junction5 < 0 || junction5 > fivePrimeCds.Length)
        {
            throw new ArgumentOutOfRangeException(nameof(fusion),
                "FivePrimeCodingBases (5' prefix length) is out of range for the 5' CDS.");
        }

        if (junction3 < 0 || junction3 > threePrimeCds.Length)
        {
            throw new ArgumentOutOfRangeException(nameof(fusion),
                "ThreePrimeStartPhase (3' suffix start) is out of range for the 3' CDS.");
        }

        // AGFusion: cds_5prime = transcript1.coding_sequence[0:junction5]; cds_3prime = transcript2[junction3:].
        string cds5 = fivePrimeCds.Substring(0, junction5);
        string cds3 = threePrimeCds.Substring(junction3);
        string chimericCds = cds5 + cds3;

        // Frame effect by the AGFusion / IsInFrame codon-phase rule; the codon phase of a 3' CDS offset is offset mod 3
        // (AGFusion: in-frame iff len(cds5) + len(cds3) is a multiple of 3 for a 3' CDS of whole codons).
        bool inFrame = IsInFrame(junction5, junction3 % CodonLength);
        BreakpointFrameStatus effect = inFrame
            ? BreakpointFrameStatus.InFrame
            : BreakpointFrameStatus.OutOfFrame;

        // AGFusion: an out-of-frame CDS is trimmed to whole codons before translation; an in-frame CDS is
        // translated as-is (a trailing partial codon, if any, is not translatable and is dropped).
        int translatableLength = chimericCds.Length - (chimericCds.Length % CodonLength);
        var peptide = new System.Text.StringBuilder(translatableLength / CodonLength);
        bool prematureStop = false;

        for (int i = 0; i < translatableLength; i += CodonLength)
        {
            string codon = chimericCds.Substring(i, CodonLength);
            char aminoAcid = TranslateChimericCodon(codon, nameof(transcripts));
            if (aminoAcid == StopCodonSymbol)
            {
                // AGFusion truncates the peptide at the first stop codon (protein_seq[0:find("*")]).
                prematureStop = i + CodonLength < translatableLength;

                // Arriba is_in_frame: a stop codon with at least two of its three bases from the 5' partner lies before
                // the junction → "stop-codon" (the 3' end is not translated).
                if (junction5 - i >= 2)
                {
                    effect = BreakpointFrameStatus.StopCodon;
                }

                break;
            }

            peptide.Append(aminoAcid);
        }

        return new FusionProteinPrediction(chimericCds, peptide.ToString(), effect, prematureStop,
            InFrameWithMutation: inFrame && junction5 % CodonLength != 0);
    }

    // Biopython `_translate_str` with its default `gap="-"`
    private static char TranslateChimericCodon(string codon, string parameter)
    {
        try
        {
            return codon == "---" ? '-' : GeneticCode.Standard.Translate(codon, allowNucleotideX: true);
        }
        catch (ArgumentException e)
        {
            throw new ArgumentException($"The codon '{codon}' of the chimeric CDS cannot be translated.", parameter, e);
        }
    }

    /// <summary>
    /// Stop-codon marker returned by <see cref="GeneticCode.Translate"/> for UAA/UAG/UGA (NCBI Table 1).
    /// Source: AGFusion truncation at the first <c>'*'</c>; <see cref="GeneticCode"/> emits '*' for stops.
    /// </summary>
    private const char StopCodonSymbol = '*';

    #endregion

}
