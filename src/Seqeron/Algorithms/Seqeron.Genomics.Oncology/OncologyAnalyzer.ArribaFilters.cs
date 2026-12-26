using System.Runtime.CompilerServices;

namespace Seqeron.Genomics.Oncology;

/// <summary>
/// Event-level (candidate-level) filters of Arriba (Uhrig et al. 2021, Genome Res 31:448), ported line by line from
/// <c>suhrig/arriba</c> v2.5.1 (<c>source/filter_homologs.cpp</c>, <c>select_best.cpp</c>, <c>merge_adjacent_fusions.cpp</c>,
/// <c>filter_relative_support.cpp</c>, <c>filter_non_coding_neighbors.cpp</c>, <c>filter_intragenic_both_exonic.cpp</c>,
/// <c>filter_min_support.cpp</c>, <c>filter_both_intronic.cpp</c>, <c>filter_short_anchor.cpp</c>,
/// <c>filter_end_to_end.cpp</c>, <c>recover_many_spliced.cpp</c>, <c>recover_isoforms.cpp</c>) and the fragment test of <c>filter_low_entropy.cpp</c>. They need only counts, geometry, the exonic parts of the genes and
/// (for the homolog filter) sequences, supplied by the caller; the record-level (read) filters are in OncologyAnalyzer.ArribaReadFilters.cs, the coverage-level ones in OncologyAnalyzer.ArribaCoverage.cs,
/// the genomic-support and mismapper stages in OncologyAnalyzer.ArribaGenomicSupport.cs and OncologyAnalyzer.ArribaMismappers.cs (see docs/algorithms/Oncology/Fusion_Gene_Detection.md for the triage).
/// </summary>
public static partial class OncologyAnalyzer
{
    #region Arriba candidate-level filters (ONCO-FUSION-001, review 2026-09 B23 WP8)

    /// <summary>
    /// Arriba <c>filter_t</c> identifiers in the order of <c>FILTERS.define(...)</c> in <c>common.hpp</c>
    /// (the value of a discarded event's <c>filters</c> column).
    /// </summary>
    public enum ArribaFilter
    {
        None, Duplicates, InconsistentlyClipped, Homopolymer, ReadThrough, SameGene, SmallInsertSize, LongGap, Hairpin,
        Multimappers, Mismatches, Mismappers, RelativeSupport, Intronic, NonCodingNeighbors, IntragenicExonic,
        InternalTandemDuplication, MinSupport, KnownFusions, Spliced, Blacklist, EndToEnd, InVitro, MergeAdjacent,
        SelectBest, MarginalReadThrough, ShortAnchor, NoCoverage, ManySpliced, NoGenomicSupport, UninterestingContigs,
        ViralContigs, TopExpressedViralContigs, LowCoverageViralContigs, GenomicSupport, Isoforms, LowEntropy, Homologs
    }

    /// <summary>
    /// A gene of the annotation (Arriba <c>gene_annotation_record_t</c>). Instances are compared by reference, like the
    /// <c>gene_t</c> pointers of Arriba: the same gene must be the same object in every event.
    /// </summary>
    public sealed class ArribaGene
    {
        /// <summary>Contig id (Arriba <c>contig_t</c>, order of appearance in the assembly).</summary>
        public int Contig { get; init; }

        /// <summary>Start coordinate in Arriba's 0-based convention (<c>substr(start, length)</c> yields the gene sequence).</summary>
        public int Start { get; init; }

        /// <summary>Last base of the gene, 0-based (<c>length() = end - start</c>, one less than the number of bases).</summary>
        public int End { get; init; }

        /// <summary>Transcribed strand is the forward strand (Arriba <c>FORWARD</c>).</summary>
        public bool ForwardStrand { get; init; }

        /// <summary>The gene has a coding region in the annotation (<c>is_protein_coding</c>).</summary>
        public bool IsProteinCoding { get; init; }

        /// <summary>Dummy gene standing for an intergenic region (<c>is_dummy</c>).</summary>
        public bool IsDummy { get; init; }

        /// <summary>Sum of the exon lengths (<c>exonic_length</c>, the gene length when it has no exons).</summary>
        public int ExonicLength { get; init; }

        /// <summary>Optional label for diagnostics.</summary>
        public string? Name { get; init; }

        /// <summary>
        /// Arriba <c>gene_annotation_record_t::id</c>: position in the annotation. It is the last tie-breaker of <c>fusion_has_more_support</c> in the multimappers filter, and <see cref="FindArribaFusions"/> tells
        /// genes apart by it.
        /// </summary>
        public int Id { get; init; }

        /// <summary>The gene model this gene was made from (<see cref="BuildArribaGeneAnnotation"/>), with 1-based coordinates; <c>null</c> for dummy genes and genes made by the caller.</summary>
        public FusionGene? Source { get; init; }

        /// <summary>Arriba <c>annotation_record_t::length()</c>.</summary>
        public uint Length => unchecked((uint)(End - Start));
    }

    /// <summary>
    /// A fusion event at the level Arriba's event filters work on (<c>fusion_t</c>): one pair of breakpoints with the numbers of
    /// supporting reads. <see cref="Filter"/> is set by the filters (<see cref="ArribaFilter.None"/> = not discarded).
    /// </summary>
    public sealed class ArribaFusionEvent
    {
        /// <summary><c>gene1</c>: the gene or intergenic region at the breakpoint with the lower coordinate, not the 5' gene (<see cref="TranscriptStartsInGene1"/>).</summary>
        /// <exception cref="ArgumentNullException">The gene is <c>null</c>.</exception>
        public required ArribaGene Gene1 { get; init => field = value ?? throw new ArgumentNullException(nameof(Gene1)); }

        /// <summary><c>gene2</c>: the gene or intergenic region at the other breakpoint.</summary>
        /// <exception cref="ArgumentNullException">The gene is <c>null</c>.</exception>
        public required ArribaGene Gene2 { get; init => field = value ?? throw new ArgumentNullException(nameof(Gene2)); }

        /// <summary>Contig id of breakpoint 1; names: <see cref="ArribaChimericReads.ContigNames"/>.</summary>
        public int Contig1 { get; init; }

        /// <summary>Contig id of breakpoint 2.</summary>
        public int Contig2 { get; init; }

        /// <summary>
        /// Last base of gene 1 next to the junction, <b>0-based</b> as in Arriba. The columns of <see cref="ArribaOutputRow"/>, the gene models and <see cref="FusionGenomicBreakpoint.Position"/> are 1-based:
        /// <see cref="ResolveFusionTranscripts(ArribaFusionEvent, ArribaRun)"/> and <see cref="GetRetainedProteinDomains(FusionProteinDomainAnnotation, ArribaFusionEvent)"/> take the event as it is.
        /// </summary>
        public int Breakpoint1 { get; init; }

        /// <summary>Last base of gene 2 next to the junction, <b>0-based</b> (see <see cref="Breakpoint1"/>).</summary>
        public int Breakpoint2 { get; init; }

        /// <summary><c>direction1</c>: where gene 2 is joined, seen from breakpoint 1.</summary>
        public BreakpointDirection Direction1 { get; init; }

        /// <summary><c>direction2</c>: where gene 1 is joined, seen from breakpoint 2.</summary>
        public BreakpointDirection Direction2 { get; init; }

        /// <summary>Split reads whose anchor is in gene1 (<c>split_reads1</c>); modified by <see cref="MergeAdjacentFusions"/>.</summary>
        public int SplitReads1 { get; set; }

        /// <summary>Split reads whose anchor is in gene2 (<c>split_reads2</c>).</summary>
        public int SplitReads2 { get; set; }

        /// <summary>Discordant mates supporting the event (<c>discordant_mates</c>); decremented by <see cref="FilterArribaMultimappers"/>.</summary>
        public int DiscordantMates { get; set; }

        /// <summary>
        /// Fragments of the split reads in gene1 (<c>split_read1_list</c>), discarded ones included; three alignments each. The stages look at the fragments as the stages before them left them
        /// (<see cref="ArribaFragment.Filter"/>). A caller that chains the stages fills the three lists of <b>all</b> events (as <c>find_fusions</c> does) and does not need the counts and flags below.
        /// </summary>
        public List<ArribaFragment> SplitReadList1 { get; } = new();

        /// <summary>Fragments of the split reads in gene2 (<c>split_read2_list</c>).</summary>
        public List<ArribaFragment> SplitReadList2 { get; } = new();

        /// <summary>Fragments of the discordant mates (<c>discordant_mate_list</c>).</summary>
        public List<ArribaFragment> DiscordantMateList { get; } = new();
        public bool Spliced1 { get; init; }
        public bool Spliced2 { get; init; }
        public bool Exonic1 { get; init; }
        public bool Exonic2 { get; init; }

        /// <summary>Start of the anchor of the split reads in gene1, 0-based (<c>anchor_start1</c>).</summary>
        public int AnchorStart1 { get; init; }

        /// <summary>Start of the anchor of the split reads in gene2, 0-based (<c>anchor_start2</c>).</summary>
        public int AnchorStart2 { get; init; }

        /// <summary>
        /// Number of (also discarded) split-read alignments in gene1 (<c>split_read1_list.size()</c>, used by internal tandem duplications) for callers that do not fill the lists:
        /// ignored as soon as <see cref="SplitReadList1"/> or <see cref="SplitReadList2"/> has an element.
        /// </summary>
        public int SplitReadList1Count { get; set; }

        /// <summary>Number of split-read alignments in gene2 (<c>split_read2_list.size()</c>); same rule as <see cref="SplitReadList1Count"/>.</summary>
        public int SplitReadList2Count { get; set; }

        /// <summary>Number of (also discarded) discordant mates of the event (<c>discordant_mate_list.size()</c>) for callers that do not fill <see cref="DiscordantMateList"/> (ignored when the list has an element); used by <see cref="AssignArribaConfidence"/>.</summary>
        public int DiscordantMateListCount { get; set; }

        /// <summary>
        /// At least one non-discarded split read of the event has an alignment overlapping an exon. Used by <see cref="FilterArribaBothIntronic"/> only for events whose lists are empty or whose alignments do
        /// not say whether they are exonic (<see cref="ArribaAlignment.IsExonic"/>). It must describe the reads at the time that filter runs: it does not follow the stages that discard or restore reads
        /// (<see cref="FilterArribaMultimappers"/>, <see cref="RecoverArribaInternalTandemDuplication"/>); only <see cref="MergeAdjacentFusions"/> updates it (merged internal tandem duplications).
        /// </summary>
        public bool HasExonicSplitRead { get; set; }

        /// <summary>At least one non-discarded discordant mate of the event overlaps an exon; same rule as <see cref="HasExonicSplitRead"/>.</summary>
        public bool HasExonicDiscordantRead { get; init; }

        /// <summary>Expected number of events by chance (<c>evalue</c>, single precision as in Arriba); set by <see cref="EstimateExpectedFusions"/>.</summary>
        public float EValue { get; set; }

        /// <summary>The filter that discarded the event.</summary>
        public ArribaFilter Filter { get; set; }

        /// <summary><c>transcript_start == TRANSCRIPT_START_GENE1</c>: the 5' gene of the fusion is gene1 (default as in <c>fusion_t()</c>).</summary>
        public bool TranscriptStartsInGene1 { get; init; } = true;

        /// <summary><c>transcript_start_ambiguous</c> (default true as in <c>fusion_t()</c>).</summary>
        public bool TranscriptStartAmbiguous { get; init; } = true;

        /// <summary><c>predicted_strand1 == FORWARD</c> (default as in <c>fusion_t()</c>).</summary>
        public bool PredictedStrand1Forward { get; init; } = true;

        /// <summary><c>predicted_strand2 == FORWARD</c>.</summary>
        public bool PredictedStrand2Forward { get; init; } = true;

        /// <summary><c>predicted_strands_ambiguous</c> (default true).</summary>
        public bool PredictedStrandsAmbiguous { get; init; } = true;

        /// <summary>The strand that is transcribed next to breakpoint 1; <see cref="ResolveFusionTranscripts(ArribaFusionEvent, ArribaRun)"/> and <see cref="GetRetainedProteinDomains(FusionProteinDomainAnnotation, ArribaFusionEvent)"/> use it.</summary>
        public FusionTranscribedStrand TranscribedStrand1 => TranscribedStrand(PredictedStrand1Forward);

        /// <summary>The strand that is transcribed next to breakpoint 2.</summary>
        public FusionTranscribedStrand TranscribedStrand2 => TranscribedStrand(PredictedStrand2Forward);

        private FusionTranscribedStrand TranscribedStrand(bool isForward)
        {
            FusionTranscribedStrand predicted = isForward ? FusionTranscribedStrand.Forward : FusionTranscribedStrand.Reverse;
            return PredictedStrandsAmbiguous ? FusionTranscribedStrand.Unknown : predicted;
        }

        /// <summary><c>closest_genomic_breakpoint1</c>: 0-based coordinate of the closest WGS breakpoint (-1 = none); set by the genomic-support stages.</summary>
        public int ClosestGenomicBreakpoint1 { get; set; } = -1;

        /// <summary><c>closest_genomic_breakpoint2</c>, 0-based (-1 = none).</summary>
        public int ClosestGenomicBreakpoint2 { get; set; } = -1;

        /// <summary><c>confidence</c> (default low as in <c>fusion_t()</c>); set by <see cref="AssignArribaConfidence"/>.</summary>
        public ArribaConfidence Confidence { get; set; }

        /// <summary><c>fusion_t::both_breakpoints_spliced()</c>.</summary>
        public bool BothBreakpointsSpliced => Spliced1 && Spliced2
            && ((Gene1.ForwardStrand == Gene2.ForwardStrand && Direction1 != Direction2)
                || (Gene1.ForwardStrand != Gene2.ForwardStrand && Direction1 == Direction2));

        /// <summary><c>fusion_t::supporting_reads()</c>.</summary>
        public uint SupportingReads => unchecked((uint)(SplitReads1 + SplitReads2 + DiscordantMates));

        /// <summary><c>fusion_t::is_read_through()</c>.</summary>
        public bool IsReadThrough => LooksLikeReadThrough(Contig1, Contig2, Breakpoint1, Breakpoint2, Direction1, Direction2);

        internal static bool LooksLikeReadThrough(int contig1, int contig2, int breakpoint1, int breakpoint2, BreakpointDirection direction1, BreakpointDirection direction2) =>
            contig1 == contig2 && breakpoint2 - breakpoint1 < 400000 && direction1 == BreakpointDirection.Downstream && direction2 == BreakpointDirection.Upstream;

        /// <summary><c>fusion_t::is_internal_tandem_duplication(max_itd_length)</c> (the unsigned subtraction wraps as in C++).</summary>
        public bool IsInternalTandemDuplication(int maxItdLength) => ReferenceEquals(Gene1, Gene2)
            && unchecked((uint)(Breakpoint2 - Breakpoint1)) < unchecked((uint)maxItdLength)
            && Direction1 == BreakpointDirection.Upstream && Direction2 == BreakpointDirection.Downstream;

        /// <summary><c>fusion_t::is_intragenic()</c> (compares coordinates only, as Arriba does).</summary>
        public bool IsIntragenic => LooksIntragenic(Gene1, Gene2, Breakpoint1, Breakpoint2);

        internal static bool LooksIntragenic(ArribaGene gene1, ArribaGene gene2, int breakpoint1, int breakpoint2) => ReferenceEquals(gene1, gene2)
            || (breakpoint1 >= gene2.Start - 10000 && breakpoint1 <= gene2.End + 10000
                && breakpoint2 >= gene1.Start - 10000 && breakpoint2 <= gene1.End + 10000);

        /// <summary><c>fusion_t::breakpoint_overlaps_both_genes()</c>.</summary>
        public bool BreakpointOverlapsBothGenes =>
            (Breakpoint1 >= Gene2.Start && Breakpoint1 <= Gene2.End) || (Breakpoint2 >= Gene1.Start && Breakpoint2 <= Gene1.End);
    }

    /// <summary>Arriba <c>-L</c> default (<c>options.max_homolog_identity = 0.3</c>).</summary>
    public const float DefaultArribaMaxHomologIdentity = 0.3f;

    /// <summary>Arriba <c>-E</c> default (<c>options.evalue_cutoff = 0.3</c>).</summary>
    public const float DefaultArribaEvalueCutoff = 0.3f;

    /// <summary>Arriba <c>-e</c> default (<c>options.exonic_fraction = 0.33</c>).</summary>
    public const float DefaultArribaExonicFraction = 0.33f;

    /// <summary>Arriba <c>-A</c> default (<c>options.min_anchor_length = 23</c>).</summary>
    public const int DefaultArribaMinAnchorLength = 23;

    /// <summary>Arriba <c>-M</c> default (<c>options.min_spliced_events = 4</c>).</summary>
    public const int DefaultArribaMinSplicedEvents = 4;

    /// <summary>Arriba <c>-l</c> default (<c>options.max_itd_length = 100</c>).</summary>
    public const int DefaultArribaMaxItdLength = 100;

    /// <summary>k-mer length of the homolog test (<c>arriba.cpp</c>: <c>kmer_length = 8</c>).</summary>
    public const int ArribaHomologKmerLength = 8;

    /// <summary><c>MAX_SPLICE_SITE_DISTANCE</c> of <c>annotation.hpp</c>.</summary>
    public const int ArribaMaxSpliceSiteDistance = 2;

    // ---------------------------------------------------------------------------------------------------------------
    // arguments and reference sequences
    // ---------------------------------------------------------------------------------------------------------------

    // No null event and no null fragment in the lists of an event. A stage that opens the fragments (readLists) also needs `mates_t` of three alignments in the split-read lists and of two in the
    // discordant-mate list.
    private static void CheckArribaEvents(IReadOnlyList<ArribaFusionEvent> events, bool readLists = false, [CallerArgumentExpression(nameof(events))] string? parameter = null)
    {
        ArgumentNullException.ThrowIfNull(events, parameter);
        for (int i = 0; i < events.Count; i++)
        {
            ArribaFusionEvent f = events[i] ?? throw new ArgumentException($"Event {i} is null.", parameter);
            if (!IsReadList(f.SplitReadList1, 3) || !IsReadList(f.SplitReadList2, 3) || !IsReadList(f.DiscordantMateList, 2))
            {
                throw new ArgumentException(
                    readLists
                        ? $"Event {i}: the split-read lists must hold fragments with three alignments, the discordant-mate list fragments with two."
                        : $"Event {i}: a read list contains null.",
                    parameter);
            }
        }

        bool IsReadList(List<ArribaFragment> list, int alignments)
        {
            foreach (ArribaFragment fragment in list)
            {
                if (fragment is null || (readLists && fragment.Alignments.Count != alignments))
                {
                    return false;
                }
            }

            return true;
        }
    }

    // `split_read1_list.size() + split_read2_list.size()`
    private static int SplitListSize(ArribaFusionEvent f)
    {
        int listed = f.SplitReadList1.Count + f.SplitReadList2.Count;
        return listed > 0 ? listed : f.SplitReadList1Count + f.SplitReadList2Count;
    }

    // `discordant_mate_list.size()`
    private static int DiscordantMateListSize(ArribaFusionEvent f) => f.DiscordantMateList.Count > 0 ? f.DiscordantMateList.Count : f.DiscordantMateListCount;

    // `assembly.at(contig)`
    private static string ArribaContigSequence(IReadOnlyDictionary<int, string> assembly, int contig) =>
        assembly.TryGetValue(contig, out string? sequence) && sequence is not null
            ? sequence
            : throw new ArgumentException($"The assembly has no sequence for contig {contig}.", nameof(assembly));

    // `toupper` of the C locale. Arriba converts the reference to upper case when it reads the FastA file (load_assembly, assembly.cpp), so soft-masked bases are ordinary bases. Here the caller's
    // sequences are used as they are (no copy of whole chromosomes); every comparison with a reference base folds the case instead. Read bases are in upper case already (ArribaAlignment.Sequence).
    private static char ArribaUpper(char c) => SequenceCase.ToUpperAscii(c);

    // ---------------------------------------------------------------------------------------------------------------
    // filter_homologs.cpp
    // ---------------------------------------------------------------------------------------------------------------

    /// <summary>
    /// What <c>is_homolog</c> reads of a gene: a sequence, the position of the first base of the gene in it, and (bigger gene) the positions of the k-mers of that sequence. Either the assembly with the
    /// <see cref="ArribaKmerIndex"/> of the run, as in Arriba, or one sequence per gene, whose index is built on first use with the same rule (<see cref="AddArribaKmerPositions"/>).
    /// </summary>
    private sealed class ArribaHomologReference
    {
        private readonly Func<ArribaGene, (string Sequence, int Start)> _locate;
        private readonly Func<ArribaGene, Dictionary<uint, List<int>>?> _kmerPositions;

        public ArribaHomologReference(ArribaKmerIndex kmerIndex, IReadOnlyDictionary<int, string> assembly)
        {
            ArgumentNullException.ThrowIfNull(kmerIndex);
            ArgumentNullException.ThrowIfNull(assembly);
            KmerLength = kmerIndex.KmerLength;
            _locate = gene => (ArribaContigSequence(assembly, gene.Contig), gene.Start);
            _kmerPositions = gene => kmerIndex.Find(gene.Contig);
        }

        public ArribaHomologReference(Func<ArribaGene, string> geneSequence, int kmerLength)
        {
            ArgumentNullException.ThrowIfNull(geneSequence);
            CheckArribaKmerLength(kmerLength);
            KmerLength = kmerLength;
            _locate = gene => (SequenceOf(gene, geneSequence), 0);
            var byGene = new Dictionary<ArribaGene, Dictionary<uint, List<int>>>(ReferenceEqualityComparer.Instance);
            _kmerPositions = gene =>
            {
                if (!byGene.TryGetValue(gene, out Dictionary<uint, List<int>>? index))
                {
                    // The flank of the caller stands for the padding of Arriba's index; is_homolog uses no position beyond the end of the gene.
                    string sequence = _locate(gene).Sequence;
                    byGene[gene] = index = new Dictionary<uint, List<int>>();
                    AddArribaKmerPositions(index, sequence, 0, (int)Math.Min(gene.Length + (long)kmerLength + 1, sequence.Length - 1), kmerLength);
                }

                return index;
            };
        }

        private static string SequenceOf(ArribaGene gene, Func<ArribaGene, string> geneSequence)
            => geneSequence(gene) ?? throw new ArgumentException("The gene sequence provider returned null.", nameof(geneSequence));

        public int KmerLength { get; }

        public (string Sequence, int Start) Locate(ArribaGene gene) => _locate(gene);

        public Dictionary<uint, List<int>>? KmerPositions(ArribaGene gene) => _kmerPositions(gene);
    }

    /// <summary><c>kmer_to_int</c> of <c>filter_mismappers.cpp</c>: T=0, G=1, C=2, every other character (A, N, ...) = 3; case is ignored (see <see cref="ArribaUpper"/>).</summary>
    private static uint ArribaKmerToInt(string s, int position, int k)
    {
        uint result = 0;
        for (int i = 0; i < k; i++)
        {
            result <<= 2;
            char c = position + i < s.Length ? s[position + i] : '\0';
            result += c switch { 'T' or 't' => 0u, 'G' or 'g' => 1u, 'C' or 'c' => 2u, _ => 3u };
        }

        return result;
    }

    /// <summary><c>dna_to_complement</c> of <c>assembly.hpp</c> (IUPAC codes map to themselves; <c>[</c>/<c>]</c> swap) — differs from the IUPAC complement.</summary>
    private static char ArribaComplement(char c) => c switch
    {
        '[' => ']', ']' => '[',
        'a' or 'c' or 'g' or 't' => SequenceCase.ToLowerAscii(SequenceExtensions.GetComplementBase(c)),
        _ => SequenceExtensions.ComplementAcgt(c)
    };

    /// <summary>
    /// Arriba <c>is_homolog</c> (<c>source/filter_homologs.cpp</c>): two different, non-overlapping genes are homologs when at least
    /// <paramref name="maxIdentityFraction"/> of the smaller gene is covered by non-overlapping 8-mers (step 8) that occur in the bigger
    /// gene and whose following 8 bases agree too (i.e. exact 16-mer matches). The smaller gene is reverse-complemented when the
    /// strands differ. Same or overlapping genes are never homologs.
    /// </summary>
    /// <param name="gene1">First gene.</param>
    /// <param name="gene2">Second gene.</param>
    /// <param name="geneSequence">Returns the forward-strand sequence of a gene from <see cref="ArribaGene.Start"/> on: at least <see cref="ArribaGene.Length"/> bases, and for the bigger gene
    /// additionally a downstream flank (≥ 2·k + 1 bases or up to the contig end) that Arriba's genome index provides through its padding;
    /// <c>N</c> for masked bases; upper and lower case (soft-masked) letters are the same, because Arriba converts the reference to upper case.</param>
    /// <param name="maxIdentityFraction"><c>-L</c> (default <see cref="DefaultArribaMaxHomologIdentity"/>), single precision as in Arriba.</param>
    /// <param name="kmerLength">k (default <see cref="ArribaHomologKmerLength"/>, ≤ 16); the extension is always 8 bases.</param>
    public static bool IsArribaHomolog(
        ArribaGene gene1, ArribaGene gene2, Func<ArribaGene, string> geneSequence,
        float maxIdentityFraction = DefaultArribaMaxHomologIdentity, int kmerLength = ArribaHomologKmerLength)
        => IsArribaHomolog(gene1, gene2, new ArribaHomologReference(geneSequence, kmerLength), maxIdentityFraction);

    /// <summary>The same test on the k-mer index of the run (<c>make_kmer_index</c>), which Arriba shares between the <c>homologs</c> and the <c>mismappers</c> filter.</summary>
    /// <param name="gene1">First gene.</param>
    /// <param name="gene2">Second gene.</param>
    /// <param name="kmerIndex">Index that covers the bigger gene. A gene that took no part in an indexed event has no k-mer hits and therefore no homologs, as in Arriba.</param>
    /// <param name="assembly">Contig id to reference sequence; soft-masked (lower-case) bases are ordinary bases.</param>
    /// <param name="maxIdentityFraction"><c>-L</c> (default <see cref="DefaultArribaMaxHomologIdentity"/>), single precision as in Arriba.</param>
    /// <exception cref="ArgumentException"><paramref name="assembly"/> lacks the contig of a gene.</exception>
    public static bool IsArribaHomolog(
        ArribaGene gene1, ArribaGene gene2, ArribaKmerIndex kmerIndex, IReadOnlyDictionary<int, string> assembly, float maxIdentityFraction = DefaultArribaMaxHomologIdentity)
        => IsArribaHomolog(gene1, gene2, new ArribaHomologReference(kmerIndex, assembly), maxIdentityFraction);

    private static bool IsArribaHomolog(ArribaGene gene1, ArribaGene gene2, ArribaHomologReference reference, float maxIdentityFraction)
    {
        ArgumentNullException.ThrowIfNull(gene1);
        ArgumentNullException.ThrowIfNull(gene2);

        int kmerLength = reference.KmerLength;
        const int extendedKmerLength = 8;

        if (ReferenceEquals(gene1, gene2))
        {
            return false;
        }

        ArribaGene small = gene1, big = gene2;
        if (small.Length > big.Length)
        {
            (small, big) = (big, small);
        }

        if (small.Contig == big.Contig
            && ((small.Start >= big.Start && small.Start <= big.End) || (small.End >= big.Start && small.End <= big.End)))
        {
            return false;
        }

        var (smallReference, smallStart) = reference.Locate(small);
        string smallSeq = ArribaSubstr(smallReference, smallStart, (int)small.Length);
        if (small.ForwardStrand != big.ForwardStrand)
        {
            smallSeq = ArribaReverseComplement(smallSeq);
        }

        var (bigSeq, bigStart) = reference.Locate(big);
        Dictionary<uint, List<int>>? bigIndex = reference.KmerPositions(big);

        // C++: unsigned * float and the size_t/unsigned comparisons against a float are carried out in single precision.
        float threshold = small.Length * maxIdentityFraction;
        uint matching = 0;
        for (int pos = 0; pos + 2 * kmerLength < smallSeq.Length; pos += kmerLength)
        {
            if ((float)((ulong)(matching * (uint)kmerLength) + (ulong)(smallSeq.Length - pos)) < threshold)
            {
                return false; // cannot reach max_identity_fraction any more
            }

            if (bigIndex is null || !bigIndex.TryGetValue(ArribaKmerToInt(smallSeq, pos, kmerLength), out List<int>? hits))
            {
                continue;
            }

            int from = hits.BinarySearch(bigStart);
            if (from < 0)
            {
                from = ~from; // lower_bound(big_gene->start)
            }

            for (int h = from; h < hits.Count && hits[h] - bigStart <= big.Length; h++)
            {
                long absolute = (long)big.Start + hits[h] - bigStart;
                if (small.Contig != big.Contig || absolute < small.Start || absolute > small.End)
                {
                    // strncmp(contig + hit + k, small + pos + k, 8) == 0 (a shorter contig end is a mismatch against the non-NUL small bases)
                    int b0 = hits[h] + kmerLength;
                    if (b0 + extendedKmerLength <= bigSeq.Length
                        && string.Compare(bigSeq, b0, smallSeq, pos + kmerLength, extendedKmerLength, StringComparison.OrdinalIgnoreCase) == 0)
                    {
                        matching++;
                        if ((float)(matching * (uint)kmerLength) >= threshold)
                        {
                            return true;
                        }

                        break;
                    }
                }
            }
        }

        return false;
    }

    /// <summary>
    /// Arriba <c>filter_homologs</c>: (1) an event between homologous genes is discarded; (2) when gene A is fused to B and to a homolog C
    /// (different breakpoints), the event with fewer anchor classes (split reads in gene1 / gene2 / discordant mates), then fewer supporting
    /// reads, then the higher e-value is discarded as a probable mis-mapping.
    /// </summary>
    /// <param name="eventsInIterationOrder">The events in the iteration order of Arriba's <c>fusions_t</c> (an <c>unordered_map</c>): the second stage compares each event with the following ones of the list
    /// that Arriba builds with <c>push_front</c>, i.e. in <b>reverse</b> iteration order; ties between equally good events therefore depend on that order.</param>
    /// <param name="geneSequence">See <see cref="IsArribaHomolog"/>.</param>
    /// <param name="maxIdentityFraction"><c>-L</c>.</param>
    /// <param name="kmerLength">k.</param>
    /// <returns>The number of events remaining (Filter == None) among those that were not discarded before.</returns>
    public static int FilterArribaHomologs(
        IReadOnlyList<ArribaFusionEvent> eventsInIterationOrder, Func<ArribaGene, string> geneSequence,
        float maxIdentityFraction = DefaultArribaMaxHomologIdentity, int kmerLength = ArribaHomologKmerLength)
        => FilterArribaHomologs(eventsInIterationOrder, new ArribaHomologReference(geneSequence, kmerLength), maxIdentityFraction);

    /// <summary>The same filter on the k-mer index of the run: Arriba builds one index before this filter and passes it to <c>filter_homologs</c> and to <c>filter_mismappers</c> (<see cref="FilterArribaMismappers"/>).</summary>
    /// <param name="eventsInIterationOrder">See the other overload.</param>
    /// <param name="kmerIndex">Index built from the same events.</param>
    /// <param name="assembly">Contig id to reference sequence; soft-masked (lower-case) bases are ordinary bases.</param>
    /// <param name="maxIdentityFraction"><c>-L</c>.</param>
    /// <returns>The number of events remaining (Filter == None) among those that were not discarded before.</returns>
    public static int FilterArribaHomologs(
        IReadOnlyList<ArribaFusionEvent> eventsInIterationOrder, ArribaKmerIndex kmerIndex, IReadOnlyDictionary<int, string> assembly,
        float maxIdentityFraction = DefaultArribaMaxHomologIdentity)
        => FilterArribaHomologs(eventsInIterationOrder, new ArribaHomologReference(kmerIndex, assembly), maxIdentityFraction);

    private static int FilterArribaHomologs(IReadOnlyList<ArribaFusionEvent> eventsInIterationOrder, ArribaHomologReference reference, float maxIdentityFraction)
    {
        CheckArribaEvents(eventsInIterationOrder);

        var remaining = new List<ArribaFusionEvent>();
        foreach (ArribaFusionEvent e in eventsInIterationOrder)
        {
            if (e.Filter == ArribaFilter.None)
            {
                remaining.Add(e);
            }
        }

        remaining.Reverse(); // push_front

        for (int i = 0; i < remaining.Count; i++)
        {
            ArribaFusionEvent fusion = remaining[i];
            if (fusion.Filter != ArribaFilter.None)
            {
                continue;
            }

            if (IsArribaHomolog(fusion.Gene1, fusion.Gene2, reference, maxIdentityFraction))
            {
                fusion.Filter = ArribaFilter.Homologs;
                continue;
            }

            for (int j = i + 1; j < remaining.Count; j++)
            {
                ArribaFusionEvent other = remaining[j];
                if (other.Filter != ArribaFilter.None)
                {
                    continue;
                }

                ArribaGene homolog1, homolog2;
                if (ReferenceEquals(fusion.Gene1, other.Gene1) && fusion.Breakpoint2 != other.Breakpoint2)
                {
                    homolog1 = fusion.Gene2;
                    homolog2 = other.Gene2;
                }
                else if (ReferenceEquals(fusion.Gene1, other.Gene2) && fusion.Breakpoint2 != other.Breakpoint1)
                {
                    homolog1 = fusion.Gene2;
                    homolog2 = other.Gene1;
                }
                else if (ReferenceEquals(fusion.Gene2, other.Gene1) && fusion.Breakpoint1 != other.Breakpoint2)
                {
                    homolog1 = fusion.Gene1;
                    homolog2 = other.Gene2;
                }
                else if (ReferenceEquals(fusion.Gene2, other.Gene2) && fusion.Breakpoint1 != other.Breakpoint1)
                {
                    homolog1 = fusion.Gene1;
                    homolog2 = other.Gene1;
                }
                else
                {
                    continue; // no gene in common
                }

                int anchor1 = (fusion.SplitReads1 > 0 ? 1 : 0) + (fusion.SplitReads2 > 0 ? 1 : 0) + (fusion.DiscordantMates > 0 ? 1 : 0);
                int anchor2 = (other.SplitReads1 > 0 ? 1 : 0) + (other.SplitReads2 > 0 ? 1 : 0) + (other.DiscordantMates > 0 ? 1 : 0);

                if (IsArribaHomolog(homolog1, homolog2, reference, maxIdentityFraction))
                {
                    if (anchor1 > anchor2
                        || (anchor1 == anchor2 && fusion.SupportingReads > other.SupportingReads)
                        || (anchor1 == anchor2 && fusion.SupportingReads == other.SupportingReads && fusion.EValue <= other.EValue))
                    {
                        other.Filter = ArribaFilter.Homologs;
                    }
                    else
                    {
                        fusion.Filter = ArribaFilter.Homologs;
                        break;
                    }
                }
            }
        }

        return remaining.Count(e => e.Filter == ArribaFilter.None);
    }

    // ---------------------------------------------------------------------------------------------------------------
    // simple event filters
    // ---------------------------------------------------------------------------------------------------------------

    private static int CountRemaining(IEnumerable<ArribaFusionEvent> events) => events.Count(e => e.Filter == ArribaFilter.None);

    /// <summary>Arriba <c>filter_min_support</c> on events (<see cref="PassesArribaMinSupport"/> is the same rule for a STAR-Fusion-shaped candidate).</summary>
    public static int FilterArribaMinSupport(IReadOnlyList<ArribaFusionEvent> events, int minSupport = DefaultArribaMinSupport)
    {
        CheckArribaEvents(events);
        int remaining = 0;
        foreach (ArribaFusionEvent f in events)
        {
            if (f.Filter != ArribaFilter.None)
            {
                continue;
            }

            if (f.SplitReads1 + f.SplitReads2 + f.DiscordantMates < minSupport
                || (f.BreakpointOverlapsBothGenes && f.SplitReads1 + f.SplitReads2 < minSupport))
            {
                f.Filter = ArribaFilter.MinSupport;
            }
            else
            {
                remaining++;
            }
        }

        return remaining;
    }

    /// <summary>
    /// Arriba <c>filter_non_coding_neighbors</c>: a read-through event (<see cref="ArribaFusionEvent.IsReadThrough"/>) between two
    /// non-protein-coding genes is discarded (neighbouring exons annotated as separate non-coding genes look like deletions).
    /// </summary>
    public static int FilterArribaNonCodingNeighbors(IReadOnlyList<ArribaFusionEvent> events)
    {
        CheckArribaEvents(events);
        int remaining = 0;
        foreach (ArribaFusionEvent f in events)
        {
            if (f.Filter != ArribaFilter.None)
            {
                continue;
            }

            if (!f.Gene1.IsProteinCoding && !f.Gene2.IsProteinCoding && f.IsReadThrough)
            {
                f.Filter = ArribaFilter.NonCodingNeighbors;
            }
            else
            {
                remaining++;
            }
        }

        return remaining;
    }

    /// <summary>
    /// Arriba <c>filter_intragenic_both_exonic</c>: an intragenic event (one breakpoint inside the other gene, or the same gene) with both breakpoints
    /// exonic and not both spliced is discarded when the spliced distance equals the genomic distance (no intron between) or is below
    /// <paramref name="exonicFraction"/> of it.
    /// </summary>
    /// <param name="splicedDistance"><c>get_spliced_distance(contig1, breakpoint1, breakpoint2, gene1, exons)</c> (the distance ignoring introns of gene1), computed by the caller from the exon annotation.</param>
    public static int FilterArribaIntragenicBothExonic(
        IReadOnlyList<ArribaFusionEvent> events, Func<ArribaFusionEvent, int> splicedDistance, float exonicFraction = DefaultArribaExonicFraction)
    {
        CheckArribaEvents(events);
        ArgumentNullException.ThrowIfNull(splicedDistance);
        int remaining = 0;
        foreach (ArribaFusionEvent f in events)
        {
            if (f.Filter != ArribaFilter.None)
            {
                continue;
            }

            if ((f.BreakpointOverlapsBothGenes || ReferenceEquals(f.Gene1, f.Gene2)) && f.Exonic1 && f.Exonic2 && !(f.Spliced1 && f.Spliced2))
            {
                int sd = splicedDistance(f);
                int distance = f.Breakpoint2 - f.Breakpoint1;
                if (sd == distance || 1.0 * sd / distance < exonicFraction)
                {
                    f.Filter = ArribaFilter.IntragenicExonic;
                    continue;
                }
            }

            remaining++;
        }

        return remaining;
    }

    /// <summary><see cref="FilterArribaIntragenicBothExonic(IReadOnlyList{ArribaFusionEvent}, Func{ArribaFusionEvent, int}, float)"/> with <see cref="ArribaExonIndex.GetSplicedDistance(int, int, int, ArribaGene)"/>.</summary>
    /// <param name="events">Events of the sample.</param>
    /// <param name="exonIndex">Exons of the run.</param>
    /// <param name="exonicFraction"><c>-e</c>.</param>
    public static int FilterArribaIntragenicBothExonic(
        IReadOnlyList<ArribaFusionEvent> events, ArribaExonIndex exonIndex, float exonicFraction = DefaultArribaExonicFraction)
    {
        ArgumentNullException.ThrowIfNull(exonIndex);
        return FilterArribaIntragenicBothExonic(events, exonIndex.GetSplicedDistance, exonicFraction);
    }

    /// <summary>
    /// Arriba <c>filter_marginal_read_through</c> (<c>marginal_read_through</c>): discards the read-through events for which <see cref="IsMarginalReadThrough"/> holds. The coverage is that of the side of a
    /// breakpoint which the transcript does not use, i.e. opposite to the direction of the event.
    /// </summary>
    /// <param name="events">Events of the sample.</param>
    /// <param name="coverage">Coverage of the sample.</param>
    /// <returns>The number that Arriba prints: events that are not discarded, without the read-through events between two intergenic regions, which the stage skips.</returns>
    public static int FilterArribaMarginalReadThrough(IReadOnlyList<ArribaFusionEvent> events, IArribaCoverage coverage)
    {
        CheckArribaEvents(events);
        ArgumentNullException.ThrowIfNull(coverage);
        int skipped = 0;
        foreach (ArribaFusionEvent f in events)
        {
            if (f.Filter != ArribaFilter.None || !f.IsReadThrough)
            {
                continue;
            }

            if (f.Gene1.IsDummy && f.Gene2.IsDummy)
            {
                skipped++;
                continue;
            }

            // of a read-through event direction1 is downstream and direction2 is upstream, and both contigs are the same
            var geometry = new FusionBreakpointGeometry(
                string.Empty, f.Breakpoint1, f.Direction1, f.Gene1.Start, f.Gene1.End, f.Gene1.ForwardStrand,
                string.Empty, f.Breakpoint2, f.Direction2, f.Gene2.Start, f.Gene2.End, f.Gene2.ForwardStrand,
                coverage.GetCoverage(f.Contig1, f.Breakpoint1, BreakpointDirection.Upstream), coverage.GetCoverage(f.Contig2, f.Breakpoint2, BreakpointDirection.Downstream),
                f.Gene1.IsDummy, f.Gene2.IsDummy);
            if (IsMarginalReadThrough(geometry, (int)f.SupportingReads))
            {
                f.Filter = ArribaFilter.MarginalReadThrough;
            }
        }

        return CountRemaining(events) - skipped;
    }

    /// <summary>
    /// Arriba <c>filter_both_intronic</c> (<c>intronic</c>): an event none of whose reads overlaps an exon is discarded (events on viral contigs excepted). Only reads that are not discarded when the
    /// filter runs count.
    /// </summary>
    /// <remarks>
    /// What is read, per event: (1) if the alignments in <see cref="ArribaFusionEvent.SplitReadList1"/>, <see cref="ArribaFusionEvent.SplitReadList2"/> and <see cref="ArribaFusionEvent.DiscordantMateList"/>
    /// carry <see cref="ArribaAlignment.IsExonic"/>, the lists, as Arriba does: the reads that <see cref="FilterArribaMultimappers"/> discarded or <see cref="RecoverArribaInternalTandemDuplication"/> restored are
    /// taken into account, and <see cref="ArribaFusionEvent.HasExonicSplitRead"/> and <see cref="ArribaFusionEvent.HasExonicDiscordantRead"/> are ignored; (2) if the lists are empty or none of their alignments
    /// carries the information, these two flags. An event in whose lists only some alignments carry it is an error.
    /// </remarks>
    /// <exception cref="ArgumentException">An event is <c>null</c>, or some but not all alignments of its reads have <see cref="ArribaAlignment.IsExonic"/> set.</exception>
    public static int FilterArribaBothIntronic(IReadOnlyList<ArribaFusionEvent> events, ISet<int>? viralContigs = null)
    {
        CheckArribaEvents(events, readLists: true);
        int remaining = 0;
        foreach (ArribaFusionEvent f in events)
        {
            if (f.Filter != ArribaFilter.None)
            {
                continue;
            }

            if (viralContigs is not null && (viralContigs.Contains(f.Contig1) || viralContigs.Contains(f.Contig2)))
            {
                continue; // not counted as remaining, as in Arriba
            }

            if (!HasExonicRead(f, nameof(events)))
            {
                f.Filter = ArribaFilter.Intronic;
            }
            else
            {
                remaining++;
            }
        }

        return remaining;
    }

    // `list_contains_exonic_reads` for the three lists of the event, or the flags of the event when the reads do not say whether they are exonic
    private static bool HasExonicRead(ArribaFusionEvent f, string parameter)
    {
        int annotated = 0, alignments = 0;
        bool exonic = false;
        foreach (ArribaFragment fragment in f.SplitReadList1.Concat(f.SplitReadList2).Concat(f.DiscordantMateList))
        {
            foreach (ArribaAlignment alignment in fragment.Alignments)
            {
                alignments++;
                if (alignment.IsExonic is { } overlapsExon)
                {
                    annotated++;
                    exonic |= overlapsExon && fragment.Filter == ArribaFilter.None;
                }
            }
        }

        if (annotated == 0)
        {
            return f.HasExonicSplitRead || f.HasExonicDiscordantRead;
        }

        return annotated == alignments
            ? exonic
            : throw new ArgumentException(
                $"{alignments - annotated} of the {alignments} alignments of the event at {f.Contig1}:{f.Breakpoint1}, {f.Contig2}:{f.Breakpoint2} do not say whether they overlap an exon; set IsExonic for all of them or for none.",
                parameter);
    }

    /// <summary>
    /// Arriba <c>filter_short_anchor</c>: unless both breakpoints are at splice-sites, an event whose anchor starts less than
    /// <paramref name="minLength"/> from either breakpoint is discarded.
    /// </summary>
    public static int FilterArribaShortAnchor(IReadOnlyList<ArribaFusionEvent> events, int minLength = DefaultArribaMinAnchorLength)
    {
        CheckArribaEvents(events);
        int remaining = 0;
        foreach (ArribaFusionEvent f in events)
        {
            if (f.Filter != ArribaFilter.None)
            {
                continue;
            }

            if (!(f.Spliced1 && f.Spliced2)
                && (Math.Abs(f.AnchorStart1 - f.Breakpoint1) < minLength || Math.Abs(f.AnchorStart2 - f.Breakpoint2) < minLength))
            {
                f.Filter = ArribaFilter.ShortAnchor;
            }
            else
            {
                remaining++;
            }
        }

        return remaining;
    }

    // ---------------------------------------------------------------------------------------------------------------
    // select_best.cpp
    // ---------------------------------------------------------------------------------------------------------------

    private static int RankArribaFusion(ArribaFusionEvent f)
    {
        if (f.SplitReads1 != 0 && f.SplitReads2 != 0)
        {
            return 3;
        }

        if ((f.SplitReads1 != 0 || f.SplitReads2 != 0) && f.DiscordantMates != 0)
        {
            return 2;
        }

        if (f.SplitReads1 != 0 || f.SplitReads2 != 0)
        {
            return 1;
        }

        return 0;
    }

    /// <summary>
    /// Arriba <c>select_most_supported_breakpoints</c> (<c>select_best</c>): among events of the same (gene1, gene2, direction1, direction2) only the best is kept:
    /// rank (split reads in both genes &gt; split reads + discordant mates &gt; split reads in one gene &gt; discordant only), then supporting reads, then an exonic
    /// breakpoint, then the most upstream/downstream breakpoint1, then breakpoint2.
    /// </summary>
    /// <param name="eventsInIterationOrder">Iteration order of <c>fusions_t</c>: complete ties are broken by it (the first stays).</param>
    public static int SelectMostSupportedBreakpoints(IReadOnlyList<ArribaFusionEvent> eventsInIterationOrder)
    {
        CheckArribaEvents(eventsInIterationOrder);
        var best = new Dictionary<(ArribaGene, ArribaGene, BreakpointDirection, BreakpointDirection), ArribaFusionEvent>();

        foreach (ArribaFusionEvent fusion in eventsInIterationOrder)
        {
            if (fusion.Filter != ArribaFilter.None)
            {
                continue;
            }

            var key = (fusion.Gene1, fusion.Gene2, fusion.Direction1, fusion.Direction2);
            if (!best.TryGetValue(key, out ArribaFusionEvent? cur))
            {
                best[key] = fusion;
                continue;
            }

            int rf = RankArribaFusion(fusion), rc = RankArribaFusion(cur);
            if (rf > rc)
            {
                best[key] = fusion;
            }
            else if (rf == rc)
            {
                if (fusion.SupportingReads > cur.SupportingReads)
                {
                    best[key] = fusion;
                }
                else if (fusion.SupportingReads == cur.SupportingReads)
                {
                    // Exonic breakpoint preferred; otherwise the most upstream/downstream breakpoint1, then breakpoint2 (the two position tests are exclusive).
                    bool exonicWins = (fusion.Exonic1 && !cur.Exonic1) || (fusion.Exonic2 && !cur.Exonic2);
                    bool exonicNotWorse = (!cur.Exonic1 || fusion.Exonic1 == cur.Exonic1) && (!cur.Exonic2 || fusion.Exonic2 == cur.Exonic2);
                    bool moreExtreme1 = (fusion.Direction1 == BreakpointDirection.Downstream && fusion.Breakpoint1 > cur.Breakpoint1)
                        || (fusion.Direction1 == BreakpointDirection.Upstream && fusion.Breakpoint1 < cur.Breakpoint1);
                    bool moreExtreme2 = fusion.Breakpoint1 == cur.Breakpoint1
                        && ((fusion.Direction2 == BreakpointDirection.Downstream && fusion.Breakpoint2 > cur.Breakpoint2)
                            || (fusion.Direction2 == BreakpointDirection.Upstream && fusion.Breakpoint2 < cur.Breakpoint2));
                    if (exonicWins || (exonicNotWorse && (moreExtreme1 || moreExtreme2)))
                    {
                        best[key] = fusion;
                    }
                }
            }
        }

        int remaining = 0;
        foreach (ArribaFusionEvent fusion in eventsInIterationOrder)
        {
            if (fusion.Filter != ArribaFilter.None)
            {
                continue;
            }

            if (ReferenceEquals(fusion, best[(fusion.Gene1, fusion.Gene2, fusion.Direction1, fusion.Direction2)]))
            {
                remaining++;
            }
            else
            {
                fusion.Filter = ArribaFilter.SelectBest;
            }
        }

        return remaining;
    }

    // ---------------------------------------------------------------------------------------------------------------
    // merge_adjacent_fusions.cpp
    // ---------------------------------------------------------------------------------------------------------------

    /// <summary>
    /// Arriba <c>merge_adjacent_fusions</c> (<c>merge_adjacent</c>): breakpoints of the same gene pair and directions within <paramref name="maxDistance"/> bp
    /// (second breakpoint shifted in lock-step; internal tandem duplications: within <paramref name="maxDistance"/>) are merged into the one with most
    /// supporting reads, which receives the split reads of the others; the others are discarded. Events without split reads are not merged.
    /// </summary>
    /// <remarks>
    /// Internal tandem duplications are merged even when they were discarded before, on the strength of all their split reads, and the read lists of the merged events are appended to those of the remaining one:
    /// <see cref="RecoverArribaInternalTandemDuplication"/> and <see cref="FilterArribaBothIntronic"/> need the discarded reads, too. The number of all split reads is the size of the lists, or
    /// <see cref="ArribaFusionEvent.SplitReadList1Count"/> + <see cref="ArribaFusionEvent.SplitReadList2Count"/> for events without lists.
    /// </remarks>
    /// <exception cref="ArgumentException">An event is <c>null</c>.</exception>
    public static int MergeAdjacentFusions(
        IReadOnlyList<ArribaFusionEvent> events, int maxDistance = 5, int maxItdLength = DefaultArribaMaxItdLength)
    {
        CheckArribaEvents(events);
        var sorted = events
            .Where(f => f.Filter == ArribaFilter.None || f.IsInternalTandemDuplication(maxItdLength))
            .OrderBy(f => f.Contig1).ThenBy(f => f.Breakpoint1).ThenBy(f => f.Contig2).ThenBy(f => f.Breakpoint2)
            .ToList();

        for (int idx = 0; idx < sorted.Count; idx++)
        {
            ArribaFusionEvent fusion = sorted[idx];
            bool itd = fusion.IsInternalTandemDuplication(maxItdLength);

            if ((!itd && fusion.SplitReads1 + fusion.SplitReads2 == 0)
                || (itd && SplitListSize(fusion) == 0))
            {
                continue;
            }

            var adjacent = new List<ArribaFusionEvent>();
            int shiftPrev = fusion.Direction1 == fusion.Direction2 ? +1 : -1;

            for (int p = idx - 1; p >= 0 && sorted[p].Contig1 == fusion.Contig1 && sorted[p].Breakpoint1 >= fusion.Breakpoint1 - maxDistance; p--)
            {
                ArribaFusionEvent prev = sorted[p];
                if (ReferenceEquals(prev.Gene1, fusion.Gene1) && ReferenceEquals(prev.Gene2, fusion.Gene2)
                    && prev.Direction1 == fusion.Direction1 && prev.Direction2 == fusion.Direction2 && prev.Contig2 == fusion.Contig2
                    && (prev.Breakpoint2 == fusion.Breakpoint2 + (fusion.Breakpoint1 - prev.Breakpoint1) * shiftPrev
                        || (itd && Math.Abs(fusion.Breakpoint2 - prev.Breakpoint2) <= maxDistance))
                    && (prev.SplitReads1 + prev.SplitReads2 > 0 || (itd && SplitListSize(prev) > 0)))
                {
                    adjacent.Add(prev);
                }
            }

            int shiftNext = fusion.Direction1 == fusion.Direction2 ? -1 : +1;
            for (int n = idx; n < sorted.Count && sorted[n].Contig1 == fusion.Contig1 && sorted[n].Breakpoint1 <= fusion.Breakpoint1 + maxDistance; n++)
            {
                ArribaFusionEvent next = sorted[n];
                if (n != idx
                    && ReferenceEquals(next.Gene1, fusion.Gene1) && ReferenceEquals(next.Gene2, fusion.Gene2)
                    && next.Direction1 == fusion.Direction1 && next.Direction2 == fusion.Direction2 && next.Contig2 == fusion.Contig2
                    && (next.Breakpoint2 == fusion.Breakpoint2 + (next.Breakpoint1 - fusion.Breakpoint1) * shiftNext
                        || (itd && Math.Abs(fusion.Breakpoint2 - next.Breakpoint2) <= maxDistance))
                    && (next.SplitReads1 + next.SplitReads2 > 0 || (itd && SplitListSize(next) > 0)))
                {
                    adjacent.Add(next);
                }
            }

            int sum1 = 0, sum2 = 0;
            bool hasMostSupport = true;
            foreach (ArribaFusionEvent a in adjacent)
            {
                if (fusion.SupportingReads < a.SupportingReads
                    || (fusion.SupportingReads == a.SupportingReads
                        && SplitListSize(fusion) < SplitListSize(a)))
                {
                    hasMostSupport = false;
                    break;
                }

                sum1 += a.SplitReads1;
                sum2 += a.SplitReads2;
            }

            if (hasMostSupport)
            {
                fusion.SplitReads1 += sum1;
                fusion.SplitReads2 += sum2;
                foreach (ArribaFusionEvent a in adjacent)
                {
                    a.Filter = ArribaFilter.MergeAdjacent;
                    if (itd)
                    {
                        // for internal tandem duplications, discarded reads are important, so they are copied, too
                        fusion.SplitReadList1.AddRange(a.SplitReadList1);
                        fusion.SplitReadList2.AddRange(a.SplitReadList2);
                        fusion.SplitReadList1Count += a.SplitReadList1Count;
                        fusion.SplitReadList2Count += a.SplitReadList2Count;
                        fusion.HasExonicSplitRead |= a.HasExonicSplitRead;
                    }
                }
            }
        }

        return CountRemaining(events);
    }

    // ---------------------------------------------------------------------------------------------------------------
    // filter_relative_support.cpp
    // ---------------------------------------------------------------------------------------------------------------

    /// <summary><see cref="EstimateExpectedFusions(IReadOnlyList{ArribaFusionEvent}, ulong, Func{ArribaFusionEvent, int})"/> with <see cref="ArribaExonIndex.GetSplicedDistance(int, int, int, ArribaGene)"/>.</summary>
    /// <param name="eventsInIterationOrder">Events in the order of <see cref="FindArribaFusions"/>.</param>
    /// <param name="mappedReads"><c>mapped_reads</c>.</param>
    /// <param name="exonIndex">Exons of the run.</param>
    public static void EstimateExpectedFusions(IReadOnlyList<ArribaFusionEvent> eventsInIterationOrder, ulong mappedReads, ArribaExonIndex exonIndex)
    {
        ArgumentNullException.ThrowIfNull(exonIndex);
        EstimateExpectedFusions(eventsInIterationOrder, mappedReads, exonIndex.GetSplicedDistance);
    }

    /// <summary>
    /// Arriba <c>estimate_expected_fusions</c>: assigns every event its e-value, the expected number of events with that many supporting reads by
    /// chance. Empirical polynomial model of the number of partners of the genes, the number of supporting reads (exponents −2.11/−2.28), the breakpoint
    /// location class (splice-site / exonic / intronic / mixed; defaults 10/65/10/15 below 100 observations), the intragenic duplication/inversion ratio,
    /// the spliced distance and the library size (per 20 million mapped reads). All arithmetic follows the C++ types (single-precision e-value,
    /// unsigned wrap of <c>supporting_reads() - 2</c>).
    /// </summary>
    /// <param name="eventsInIterationOrder">Iteration order of <c>fusions_t</c> (the first event of identical <c>(gene, breakpoint1, breakpoint2)</c> contributes the fusion partner).</param>
    /// <param name="mappedReads">Number of mapped reads of the sample (<c>mapped_reads</c>).</param>
    /// <param name="splicedDistance"><c>get_spliced_distance</c> supplied by the caller (see <see cref="FilterArribaIntragenicBothExonic"/>).</param>
    public static void EstimateExpectedFusions(
        IReadOnlyList<ArribaFusionEvent> eventsInIterationOrder, ulong mappedReads, Func<ArribaFusionEvent, int> splicedDistance)
    {
        CheckArribaEvents(eventsInIterationOrder);
        ArgumentNullException.ThrowIfNull(splicedDistance);

        var partners = new Dictionary<ArribaGene, HashSet<ArribaGene>>();
        var overlapDuplicates = new Dictionary<(ArribaGene, int, int), int>();
        foreach (ArribaFusionEvent f in eventsInIterationOrder)
        {
            if (f.Filter == ArribaFilter.None && !ReferenceEquals(f.Gene1, f.Gene2))
            {
                var k2 = (f.Gene2, f.Breakpoint1, f.Breakpoint2);
                overlapDuplicates.TryGetValue(k2, out int c2);
                overlapDuplicates[k2] = c2 + 1;
                if (c2 == 0)
                {
                    GetOrAdd(partners, f.Gene2).Add(f.Gene1);
                }

                var k1 = (f.Gene1, f.Breakpoint1, f.Breakpoint2);
                overlapDuplicates.TryGetValue(k1, out int c1);
                overlapDuplicates[k1] = c1 + 1;
                if (c1 == 0)
                {
                    GetOrAdd(partners, f.Gene1).Add(f.Gene2);
                }
            }
        }

        var partnerCount = new Dictionary<ArribaGene, int>();
        foreach (var (gene, set) in partners)
        {
            foreach (ArribaGene partner in set)
            {
                int partnerSetSize = partners.TryGetValue(partner, out var ps) ? ps.Count : 0;
                if (set.Count >= partnerSetSize)
                {
                    partnerCount[gene] = (partnerCount.TryGetValue(gene, out int c) ? c : 0) + 1;
                }
            }
        }

        uint spliced = 0, exonic = 0, intronic = 0, mixed = 0;
        foreach (ArribaFusionEvent f in eventsInIterationOrder)
        {
            if (f.Filter == ArribaFilter.None
                && (f.Contig1 != f.Contig2 || f.Breakpoint2 - f.Breakpoint1 > 500000)
                && f.SupportingReads >= 2 && f.SplitReads1 + f.SplitReads2 > 0
                && !f.Gene1.IsDummy && !f.Gene2.IsDummy)
            {
                if (f.Spliced1 || f.Spliced2)
                {
                    spliced++;
                }
                else if (f.Exonic1 && f.Exonic2)
                {
                    exonic++;
                }
                else if (!f.Exonic1 && !f.Exonic2)
                {
                    intronic++;
                }
                else
                {
                    mixed++;
                }
            }
        }

        if (spliced + exonic + intronic + mixed < 100 || spliced == 0 || exonic == 0 || intronic == 0 || mixed == 0)
        {
            spliced = 10;
            exonic = 65;
            intronic = 10;
            mixed = 15;
        }

        uint duplications = 0, inversions = 0;
        foreach (ArribaFusionEvent f in eventsInIterationOrder)
        {
            if (f.Filter == ArribaFilter.None && ReferenceEquals(f.Gene1, f.Gene2) && f.SplitReads1 + f.SplitReads2 >= 2)
            {
                if (f.Direction1 == BreakpointDirection.Upstream && f.Direction2 == BreakpointDirection.Downstream)
                {
                    duplications++;
                }
                else if (f.Direction1 == f.Direction2)
                {
                    inversions++;
                }
            }
        }

        if (inversions + duplications < 100)
        {
            inversions = 1;
            duplications = 1;
        }

        uint splicedSameGene = 0, splicedDifferentGenes = 0;
        foreach (ArribaFusionEvent f in eventsInIterationOrder)
        {
            if (f.Spliced1 && f.Spliced2)
            {
                if (ReferenceEquals(f.Gene1, f.Gene2))
                {
                    splicedSameGene++;
                }
                else
                {
                    splicedDifferentGenes++;
                }
            }
        }

        if (splicedSameGene + splicedDifferentGenes < 100)
        {
            splicedSameGene = 0;
            splicedDifferentGenes = 100;
        }

        var genesWithFusions = new HashSet<ArribaGene>();
        var genesWithReadThrough = new HashSet<ArribaGene>();
        foreach (ArribaFusionEvent f in eventsInIterationOrder)
        {
            if (!f.Gene1.IsDummy && !f.Gene2.IsDummy && f.SplitReads1 + f.SplitReads2 > 0)
            {
                genesWithFusions.Add(f.Gene1);
                genesWithFusions.Add(f.Gene2);
                if (f.IsReadThrough)
                {
                    genesWithReadThrough.Add(f.Gene1);
                    genesWithReadThrough.Add(f.Gene2);
                }
            }
        }

        float readThroughFraction = genesWithFusions.Count == 0 ? 0f : (float)(1.0 * genesWithReadThrough.Count / genesWithFusions.Count);

        foreach (ArribaFusionEvent f in eventsInIterationOrder)
        {
            int c1 = partnerCount.TryGetValue(f.Gene1, out int pc1) ? pc1 : 0;
            int c2 = partnerCount.TryGetValue(f.Gene2, out int pc2) ? pc2 : 0;
            float maxPartners = (float)Math.Max(
                10000.0 / f.Gene1.ExonicLength * Math.Max(c1 - 1, 1),
                10000.0 / f.Gene2.ExonicLength * Math.Max(c2 - 1, 1));

            uint sr = f.SupportingReads;
            float ev = (float)(maxPartners * Math.Max(1.0, mappedReads / 20000000.0 * Math.Pow(0.02, unchecked(sr - 2))));

            if (f.IsIntragenic)
            {
                ev = (float)(ev * (2.0 / (duplications + inversions)));
                if (f.Direction1 == BreakpointDirection.Upstream && f.Direction2 == BreakpointDirection.Downstream)
                {
                    ev *= duplications;
                }
                else if (f.Direction1 == f.Direction2)
                {
                    ev *= inversions;
                }

                if (sr >= 1)
                {
                    ev = (float)(ev * (Math.Pow(sr - 0.42, -2.11) * Math.Pow(10, -1.11)));
                    int sd = splicedDistance(f);
                    if (sd < 1000)
                    {
                        ev = (float)(ev * Math.Pow(Math.Max(400, sd) / 1000.0, -2));
                        if (sd < 400)
                        {
                            ev = (float)(ev * Math.Pow(Math.Max(1, sd) / 400.0, -4.58));
                        }
                    }
                }

                ev = (float)(ev * Math.Max(1.0, splicedSameGene / 0.25 / splicedDifferentGenes));
            }
            else if (sr >= 1)
            {
                ev = (float)(ev * (Math.Pow(sr - 0.73, -2.28) * Math.Pow(10, -1.75)));
                if (f.IsReadThrough)
                {
                    ev = (float)(ev * Math.Pow(Math.Max(1, f.Breakpoint2 - f.Breakpoint1) / 400000.0, -0.63));
                }
                else if (f.Contig1 == f.Contig2 && f.Breakpoint2 - f.Breakpoint1 < 400000)
                {
                    ev = (float)(ev * Math.Pow(Math.Max(1, f.Breakpoint2 - f.Breakpoint1) / 400000.0, -1.53));
                }
            }

            ev = (float)(ev * (4.0 / unchecked(spliced + exonic + intronic + mixed)));
            if (f.Spliced1 || f.Spliced2)
            {
                ev *= spliced;
            }
            else if (f.Exonic1 && f.Exonic2)
            {
                ev *= Math.Max(spliced, exonic);
            }
            else if (!f.Exonic1 && !f.Exonic2)
            {
                ev *= Math.Max(spliced, intronic);
            }
            else
            {
                ev *= Math.Max(spliced, mixed);
            }

            if (readThroughFraction > 0.25 && f.IsReadThrough)
            {
                ev = (float)(ev * (1 + Math.Pow((readThroughFraction - 0.25) * 20, 2)));
            }

            f.EValue = ev;
        }

        static HashSet<ArribaGene> GetOrAdd(Dictionary<ArribaGene, HashSet<ArribaGene>> d, ArribaGene g)
        {
            if (!d.TryGetValue(g, out HashSet<ArribaGene>? set))
            {
                d[g] = set = new HashSet<ArribaGene>();
            }

            return set;
        }
    }

    /// <summary>
    /// Arriba <c>filter_relative_support</c> (<c>relative_support</c>): discards events whose e-value (<see cref="EstimateExpectedFusions"/>) is not below
    /// <paramref name="evalueCutoff"/> and intragenic events supported by discordant mates only.
    /// </summary>
    public static int FilterArribaRelativeSupport(IReadOnlyList<ArribaFusionEvent> events, float evalueCutoff = DefaultArribaEvalueCutoff)
    {
        CheckArribaEvents(events);
        int remaining = 0;
        foreach (ArribaFusionEvent f in events)
        {
            if (f.Filter != ArribaFilter.None)
            {
                continue;
            }

            if (f.EValue < evalueCutoff && !(f.IsIntragenic && f.SplitReads1 + f.SplitReads2 == 0))
            {
                remaining++;
            }
            else
            {
                f.Filter = ArribaFilter.RelativeSupport;
            }
        }

        return remaining;
    }

    // ---------------------------------------------------------------------------------------------------------------
    // recover_many_spliced.cpp, recover_isoforms.cpp
    // ---------------------------------------------------------------------------------------------------------------

    /// <summary>
    /// Arriba <c>recover_many_spliced</c> (<c>many_spliced</c>): events discarded by <c>inconsistently_clipped</c>, <c>relative_support</c>, <c>min_support</c> or
    /// <c>select_best</c> are recovered when one of their breakpoints is at a splice-site and the gene pair has at least <paramref name="minSplicedEvents"/>
    /// distinct spliced breakpoint pairs (binned by 10 bp). Read-through, intragenic events and breakpoints inside the other gene are never recovered.
    /// </summary>
    public static int RecoverManySpliced(IReadOnlyList<ArribaFusionEvent> events, int minSplicedEvents = DefaultArribaMinSplicedEvents)
    {
        CheckArribaEvents(events);

        static bool Recoverable(ArribaFilter f) =>
            f is ArribaFilter.InconsistentlyClipped or ArribaFilter.RelativeSupport or ArribaFilter.MinSupport or ArribaFilter.SelectBest;

        var splicedByPair = new Dictionary<(ArribaGene, ArribaGene), HashSet<(int, int)>>();
        foreach (ArribaFusionEvent f in events)
        {
            if (!f.IsReadThrough && (f.Spliced1 || f.Spliced2) && !ReferenceEquals(f.Gene1, f.Gene2) && !f.BreakpointOverlapsBothGenes
                && (f.Filter == ArribaFilter.None || Recoverable(f.Filter)))
            {
                var key = (f.Gene1, f.Gene2);
                if (!splicedByPair.TryGetValue(key, out HashSet<(int, int)>? set))
                {
                    splicedByPair[key] = set = new HashSet<(int, int)>();
                }

                set.Add((f.Breakpoint1 / 10, f.Breakpoint2 / 10));
            }
        }

        int remaining = 0;
        foreach (ArribaFusionEvent f in events)
        {
            if (f.Filter == ArribaFilter.None)
            {
                remaining++;
                continue;
            }

            if (f.IsReadThrough || ReferenceEquals(f.Gene1, f.Gene2) || f.BreakpointOverlapsBothGenes)
            {
                continue;
            }

            if (Recoverable(f.Filter) && (f.Spliced1 || f.Spliced2)
                && splicedByPair.TryGetValue((f.Gene1, f.Gene2), out var set) && set.Count >= minSplicedEvents)
            {
                f.Filter = ArribaFilter.None;
                remaining++;
            }
        }

        return remaining;
    }

    /// <summary>
    /// Arriba <c>recover_isoforms</c> (<c>isoforms</c>): a discarded event whose breakpoints are both at splice-sites is recovered when an event of the same
    /// gene pair and directions passed all filters and the breakpoints differ by more than <see cref="ArribaMaxSpliceSiteDistance"/> (an alternative splice
    /// variant, not an alternative alignment). Events discarded by <c>merge_adjacent</c>, <c>blacklist</c>, <c>end_to_end</c> or <c>duplicates</c> and intragenic
    /// events are never recovered.
    /// </summary>
    /// <param name="eventsInIterationOrder">Iteration order of <c>fusions_t</c> (the last passing event of a gene pair is the reference one).</param>
    public static int RecoverIsoforms(IReadOnlyList<ArribaFusionEvent> eventsInIterationOrder)
    {
        CheckArribaEvents(eventsInIterationOrder);
        var passed = new Dictionary<(ArribaGene, ArribaGene, BreakpointDirection, BreakpointDirection), ArribaFusionEvent>();
        foreach (ArribaFusionEvent f in eventsInIterationOrder)
        {
            if (f.Filter == ArribaFilter.None)
            {
                passed[(f.Gene1, f.Gene2, f.Direction1, f.Direction2)] = f;
            }
        }

        int remaining = 0;
        foreach (ArribaFusionEvent f in eventsInIterationOrder)
        {
            if (f.Filter == ArribaFilter.None)
            {
                remaining++;
                continue;
            }

            if (f.Filter is ArribaFilter.MergeAdjacent or ArribaFilter.Blacklist or ArribaFilter.EndToEnd or ArribaFilter.Duplicates
                || ReferenceEquals(f.Gene1, f.Gene2))
            {
                continue;
            }

            if (f.Spliced1 && f.Spliced2
                && passed.TryGetValue((f.Gene1, f.Gene2, f.Direction1, f.Direction2), out ArribaFusionEvent? p)
                && (Math.Abs(p.Breakpoint1 - f.Breakpoint1) > ArribaMaxSpliceSiteDistance
                    || Math.Abs(p.Breakpoint2 - f.Breakpoint2) > ArribaMaxSpliceSiteDistance))
            {
                f.Filter = ArribaFilter.None;
                remaining++;
            }
        }

        return remaining;
    }

    // ---------------------------------------------------------------------------------------------------------------
    // filter_end_to_end.cpp
    // ---------------------------------------------------------------------------------------------------------------

    /// <summary><see cref="FilterArribaEndToEnd(IReadOnlyList{ArribaFusionEvent}, Func{ArribaGene, float}, ISet{int}?)"/> with <see cref="ArribaExonIndex.GetIntronicFraction"/>.</summary>
    /// <param name="events">Events of the sample.</param>
    /// <param name="exonIndex">Exons of the run.</param>
    /// <param name="viralContigs">Ids of viral contigs, or <c>null</c>.</param>
    public static int FilterArribaEndToEnd(IReadOnlyList<ArribaFusionEvent> events, ArribaExonIndex exonIndex, ISet<int>? viralContigs = null)
    {
        ArgumentNullException.ThrowIfNull(exonIndex);
        return FilterArribaEndToEnd(events, exonIndex.GetIntronicFraction, viralContigs);
    }

    /// <summary>
    /// Arriba <c>filter_end_to_end_fusions</c> (<c>end_to_end</c>): a fusion that would retain only the 3' ends of both partners (both genes
    /// oriented away from the fusion) is discarded when it lacks split reads in both genes or split reads and discordant mates, unless it has at
    /// least 10 discordant mates, its breakpoints are at least 1 Mb apart and (when both are exonic) the genes are not mostly intronic. Events with a
    /// spliced breakpoint (not read-through, different genes) and events on viral contigs are never discarded.
    /// </summary>
    /// <param name="intronicFraction">Fraction of the bases of a gene (<c>start..end</c>) that belong to no exon of the gene (<c>calculate_intronic_fraction</c>, computed from the exon annotation by the caller).</param>
    /// <param name="viralContigs">Ids of viral contigs, or <c>null</c>.</param>
    public static int FilterArribaEndToEnd(
        IReadOnlyList<ArribaFusionEvent> events, Func<ArribaGene, float> intronicFraction, ISet<int>? viralContigs = null)
    {
        CheckArribaEvents(events);
        ArgumentNullException.ThrowIfNull(intronicFraction);
        const int manyDiscordantMates = 10;
        const int minBreakpointDistance = 1000000;
        const float maxIntronicFraction = 0.66f;

        static bool AwayFromFusion(ArribaGene g, BreakpointDirection d) =>
            g.IsDummy || (g.ForwardStrand && d == BreakpointDirection.Upstream) || (!g.ForwardStrand && d == BreakpointDirection.Downstream);

        int remaining = 0;
        foreach (ArribaFusionEvent f in events)
        {
            if (f.Filter != ArribaFilter.None)
            {
                continue;
            }

            if (viralContigs is not null && (viralContigs.Contains(f.Contig1) || viralContigs.Contains(f.Contig2)))
            {
                continue; // not counted as remaining, as in Arriba
            }

            if (!f.IsReadThrough && !ReferenceEquals(f.Gene1, f.Gene2) && (f.Spliced1 || f.Spliced2))
            {
                remaining++;
                continue;
            }

            bool lowSupport = f.DiscordantMates + f.SplitReads1 == 0 || f.DiscordantMates + f.SplitReads2 == 0
                || f.SplitReads1 + f.SplitReads2 == 0
                || (f.BreakpointOverlapsBothGenes && (f.SplitReads1 == 0 || f.SplitReads2 == 0));

            if (lowSupport && AwayFromFusion(f.Gene1, f.Direction1) && AwayFromFusion(f.Gene2, f.Direction2)
                && (f.DiscordantMates < manyDiscordantMates
                    || (f.Contig1 == f.Contig2 && Math.Abs(f.Breakpoint1 - f.Breakpoint2) < minBreakpointDistance)
                    || (f.Exonic1 && f.Exonic2
                        && intronicFraction(f.Gene1) > maxIntronicFraction && intronicFraction(f.Gene2) > maxIntronicFraction)))
            {
                f.Filter = ArribaFilter.EndToEnd;
                continue;
            }

            remaining++;
        }

        return remaining;
    }

    // ---------------------------------------------------------------------------------------------------------------
    // filter_low_entropy.cpp
    // ---------------------------------------------------------------------------------------------------------------

    /// <summary>One alignment of a fragment as <c>filter_low_entropy</c> sees it: the read sequence, the soft-clipped bases at both ends (CIGAR) and the strand.</summary>
    /// <param name="Sequence">Read sequence as stored in the alignment; case is ignored.</param>
    /// <param name="SoftClipStart">Length of the leading soft-clip (0 when the CIGAR does not start with <c>S</c>; hard clips do not count).</param>
    /// <param name="SoftClipEnd">Length of the trailing soft-clip.</param>
    /// <param name="ForwardStrand">The read aligns to the forward strand.</param>
    public readonly record struct ArribaAlignedRead(string Sequence, int SoftClipStart, int SoftClipEnd, bool ForwardStrand);

    /// <summary>Arriba <c>-K</c> default (<c>options.max_kmer_content = 0.6</c>).</summary>
    public const float DefaultArribaMaxKmerContent = 0.6f;

    /// <summary>
    /// Arriba <c>filter_low_entropy</c> for one fragment: the fragment is discarded when, in either mate, one 3-mer (counted without overlapping
    /// itself) makes up at least <paramref name="kmerContent"/> of the read, of its aligned segment, or (for the split read) of the aligned segment of
    /// the supplementary alignment. Removes alignment artefacts of simple repeats and poly-A stretches.
    /// </summary>
    /// <param name="mate1">First alignment (MATE1).</param>
    /// <param name="mate2OrSplitRead">Second alignment (MATE2, or the split read: the primary alignment whose supplementary alignment is given).</param>
    /// <param name="supplementary">The supplementary alignment of a split read (<c>null</c> for discordant mates).</param>
    /// <param name="kmerLength">Arriba uses 3.</param>
    /// <param name="kmerContent"><c>-K</c> (default <see cref="DefaultArribaMaxKmerContent"/>), single precision as in Arriba.</param>
    /// <exception cref="ArgumentException">The sequence of a mate is <c>null</c>.</exception>
    public static bool IsLowEntropyFragment(
        ArribaAlignedRead mate1, ArribaAlignedRead mate2OrSplitRead, ArribaAlignedRead? supplementary = null,
        int kmerLength = 3, float kmerContent = DefaultArribaMaxKmerContent)
    {
        if (kmerLength is < 1 or > 8)
        {
            throw new ArgumentOutOfRangeException(nameof(kmerLength), "The k-mer table has 4^k entries (1..8).");
        }

        ArribaAlignedRead[] mates = { mate1, mate2OrSplitRead };
        for (int mate = 0; mate < 2; mate++)
        {
            string seq = ArribaReadBases(mates[mate].Sequence ?? throw new ArgumentException("The alignment has no sequence.", mate == 0 ? nameof(mate1) : nameof(mate2OrSplitRead)));
            if (seq.Length < kmerLength)
            {
                continue;
            }

            unchecked
            {
                uint alignedStart1 = (uint)mates[mate].SoftClipStart;
                uint alignedEnd1 = (uint)seq.Length - (uint)mates[mate].SoftClipEnd;
                uint alignedStart2, alignedEnd2;
                if (supplementary is { } supp && mate == 1)
                {
                    alignedStart2 = (uint)supp.SoftClipStart;
                    alignedEnd2 = (uint)seq.Length - (uint)supp.SoftClipEnd;
                    if (supp.ForwardStrand != mates[mate].ForwardStrand)
                    {
                        alignedStart2 = (uint)seq.Length - alignedStart2;
                        alignedEnd2 = (uint)seq.Length - alignedEnd2;
                        (alignedStart2, alignedEnd2) = (alignedEnd2, alignedStart2);
                    }
                }
                else
                {
                    alignedStart2 = alignedStart1;
                    alignedEnd2 = alignedEnd1;
                }

                int tableSize = 1 << (2 * kmerLength);
                var count = new uint[tableSize];
                var count1 = new uint[tableSize];
                var count2 = new uint[tableSize];
                var previousPosition = new ulong[tableSize];

                // C++: size_t * float -> float; float / unsigned -> float; + 0.5 -> double; truncation to unsigned.
                uint Threshold(ulong length) => (uint)((double)((float)length * kmerContent / (float)(uint)kmerLength) + 0.5);
                uint maxCount = Threshold((ulong)seq.Length);
                uint maxCount1 = Threshold(alignedEnd1 - alignedStart1);
                uint maxCount2 = Threshold(alignedEnd2 - alignedStart2);

                for (ulong pos = 0; pos < (ulong)seq.Length - (ulong)kmerLength; pos++)
                {
                    uint kmer = ArribaKmerToInt(seq, (int)pos, kmerLength);
                    if (previousPosition[kmer] <= pos)
                    {
                        previousPosition[kmer] = pos + (ulong)kmerLength;
                        count[kmer]++;
                        if (pos + 1 >= alignedStart1 && pos < alignedEnd1)
                        {
                            count1[kmer]++;
                        }

                        if (pos + 1 >= alignedStart2 && pos < alignedEnd2)
                        {
                            count2[kmer]++;
                        }

                        if (count[kmer] >= maxCount || count1[kmer] >= maxCount1 || count2[kmer] >= maxCount2)
                        {
                            return true;
                        }
                    }
                }
            }
        }

        return false;
    }

    #endregion
}
