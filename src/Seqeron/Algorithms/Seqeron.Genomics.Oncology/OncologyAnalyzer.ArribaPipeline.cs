using System.Text;
using Seqeron.Genomics.IO;

namespace Seqeron.Genomics.Oncology;

/// <summary>The stages of Arriba in the order of <c>main()</c> (<c>arriba.cpp</c>) with the options of <c>options.cpp</c>, <c>suhrig/arriba</c> v2.5.1.</summary>
public static partial class OncologyAnalyzer
{
    #region Arriba: the whole run (ONCO-FUSION-001, review 2026-09 B23 WP18 / A2-1)

    /// <summary>Arriba default (<c>-i</c>): the human chromosomes without the mitochondrial one, and viral RefSeq accessions.</summary>
    public const string DefaultArribaInterestingContigs = "1 2 3 4 5 6 7 8 9 10 11 12 13 14 15 16 17 18 19 20 21 22 X Y AC_* NC_*";

    /// <summary>Arriba default (<c>-v</c>): viral RefSeq accessions.</summary>
    public const string DefaultArribaViralContigs = "AC_* NC_*";

    /// <summary>Arriba default (<c>-T</c>): number of viral contigs that <c>top_expressed_viral_contigs</c> keeps.</summary>
    public const int DefaultArribaTopViralContigs = 5;

    /// <summary>Arriba default (<c>-C</c>): fraction of a viral contig that must be covered.</summary>
    public const float DefaultArribaViralContigMinCoveredFraction = 0.05f;

    /// <summary>
    /// The options of a run (<see cref="RunArriba(IEnumerable{ValueTuple{string, string}}, FusionGeneAnnotation, ValueTuple{SequenceIO.SamHeader, IEnumerable{SequenceIO.SamRecord}}, ValueTuple{SequenceIO.SamHeader, IEnumerable{SequenceIO.SamRecord}}?, ArribaOptions?)"/>)
    /// with the defaults of <c>options.cpp</c>; the letters are those of Arriba's command line. A value outside of the range that Arriba accepts raises <see cref="ArgumentOutOfRangeException"/> when the options are used.
    /// </summary>
    public sealed record ArribaOptions
    {
        /// <summary><c>-i</c>: contigs whose fusions are reported (<see cref="IsArribaContigMatch"/>). Without the filter <see cref="ArribaFilter.UninterestingContigs"/> all contigs are.</summary>
        public string InterestingContigs { get; init; } = DefaultArribaInterestingContigs;

        /// <summary><c>-v</c>: contigs of viral genomes.</summary>
        public string ViralContigs { get; init; } = DefaultArribaViralContigs;

        /// <summary><c>-f</c>: filters that do not run. <see cref="ArribaFilter.SelectBest"/> concerns both of its runs; the names of the command line are those of <see cref="GetArribaFilterName"/>.</summary>
        public IReadOnlySet<ArribaFilter> DisabledFilters { get; init; } = new HashSet<ArribaFilter>();

        /// <summary><c>-s</c>; <c>null</c> (default) = <c>auto</c>: from the split reads (<see cref="DetectArribaStrandedness"/>).</summary>
        public ArribaStrandedness? Strandedness { get; init; }

        /// <summary><c>-u</c>: duplicates are those with the duplicate flag, Arriba does not look for them itself.</summary>
        public bool ExternalDuplicateMarking { get; init; }

        /// <summary>Lines of the blacklist (<c>-b</c>); <c>null</c>: the stage <c>blacklist</c> is left out (Arriba wants <c>-f blacklist</c> then).</summary>
        public IEnumerable<string>? Blacklist { get; init; }

        /// <summary>Lines of the list of known fusions (<c>-k</c>); <c>null</c>: the stage <c>known_fusions</c> is left out.</summary>
        public IEnumerable<string>? KnownFusions { get; init; }

        /// <summary>Lines with structural variants from whole-genome sequencing (<c>-d</c>, four columns or VCF); <c>null</c>: the stages that use them are left out.</summary>
        public IEnumerable<string>? StructuralVariants { get; init; }

        /// <summary><c>-T</c> (&gt;= 1).</summary>
        public int TopViralContigs { get; init; } = DefaultArribaTopViralContigs;

        /// <summary><c>-C</c> (0..1).</summary>
        public float ViralContigMinCoveredFraction { get; init; } = DefaultArribaViralContigMinCoveredFraction;

        /// <summary><c>-F</c> (&gt;= 1): stands for the largest mate gap and the read length when there are fewer than 10 000 split reads with a mate to measure them (always with single-end reads).</summary>
        public int FragmentLength { get; init; } = DefaultArribaFragmentLength;

        /// <summary><c>-R</c> (&gt;= 0).</summary>
        public int MinReadThroughDistance { get; init; } = DefaultReadThroughDistance;

        /// <summary><c>-H</c> (&gt;= 2).</summary>
        public int HomopolymerLength { get; init; } = DefaultArribaHomopolymerLength;

        /// <summary><c>-V</c> (0..1).</summary>
        public float MismatchPValueCutoff { get; init; } = DefaultArribaMismatchPvalueCutoff;

        /// <summary><c>-K</c> (0..1).</summary>
        public float MaxKmerContent { get; init; } = DefaultArribaMaxKmerContent;

        /// <summary><c>-l</c> (&gt;= 1).</summary>
        public int MaxItdLength { get; init; } = DefaultArribaMaxItdLength;

        /// <summary><c>-Z</c> (&gt;= 1).</summary>
        public int MinItdSupport { get; init; } = DefaultArribaMinItdSupport;

        /// <summary><c>-z</c> (0..1).</summary>
        public float MinItdAlleleFraction { get; init; } = DefaultArribaMinItdAlleleFraction;

        /// <summary><c>-U</c> (1..32767).</summary>
        public int SubsamplingThreshold { get; init; } = DefaultArribaSubsamplingThreshold;

        /// <summary><c>-D</c> (&gt;= 0).</summary>
        public int MaxGenomicBreakpointDistance { get; init; } = DefaultArribaMaxGenomicBreakpointDistance;

        /// <summary><c>-e</c> (0..1).</summary>
        public float ExonicFraction { get; init; } = DefaultArribaExonicFraction;

        /// <summary><c>-S</c> (&gt;= 0).</summary>
        public int MinSupport { get; init; } = DefaultArribaMinSupport;

        /// <summary><c>-E</c> (&gt;= 0).</summary>
        public float EValueCutoff { get; init; } = DefaultArribaEvalueCutoff;

        /// <summary><c>-Q</c> (0..1).</summary>
        public float HighExpressionQuantile { get; init; } = DefaultArribaHighExpressionQuantile;

        /// <summary><c>-M</c> (&gt;= 0).</summary>
        public int MinSplicedEvents { get; init; } = DefaultArribaMinSplicedEvents;

        /// <summary><c>-A</c> (&gt;= 0).</summary>
        public int MinAnchorLength { get; init; } = DefaultArribaMinAnchorLength;

        /// <summary><c>-L</c> (0..1).</summary>
        public float MaxHomologIdentity { get; init; } = DefaultArribaMaxHomologIdentity;

        /// <summary><c>-m</c> (0..1).</summary>
        public float MaxMismapperFraction { get; init; } = DefaultArribaMaxMismapperFraction;

        /// <summary>Lines of the list of tags (<c>-t</c>: two genes or ranges and a label) for the column <c>tags</c>; <c>null</c>: no tags.</summary>
        public IEnumerable<string>? Tags { get; init; }

        /// <summary>Lines of the protein domains (<c>-p</c>, GFF3) for the column <c>retained_protein_domains</c>; <c>null</c>: no domains.</summary>
        public IEnumerable<string>? ProteinDomains { get; init; }

        /// <summary><c>-X</c>: the rows of discarded events have transcript, peptide, reading frame and read names too, which takes long when there are many.</summary>
        public bool PrintExtraInfoForDiscardedFusions { get; init; }

        /// <summary><c>-I</c>: parts of the transcript that the reads do not cover are filled in from the reference sequence.</summary>
        public bool FillSequenceGaps { get; init; }

        /// <summary>
        /// <c>-G</c>: names of the features and attributes of the GTF file (<see cref="GtfFeatureNames.Parse"/> reads the text of the command line); <c>null</c>: those of Arriba. It belongs to the reading of the annotation, so only the overload of
        /// <c>RunArriba</c> that gets the records of the file uses it; for the others give the names to <see cref="BuildFusionGeneAnnotation(IEnumerable{GffParser.GffRecord}, bool?, Func{string, long, long, string?}?, GtfFeatureNames)"/>.
        /// </summary>
        public GtfFeatureNames? GtfFeatures { get; init; }

        internal string EffectiveInterestingContigs => DisabledFilters.Contains(ArribaFilter.UninterestingContigs) ? "*" : InterestingContigs;

        internal void Check()
        {
            static void AtLeast(int value, int minimum, string name) => Require(value >= minimum, name, value, $"at least {minimum}");
            static void Fraction(float value, string name) => Require(value >= 0 && value <= 1, name, value, "between 0 and 1");
            static void Require(bool condition, string name, object value, string range)
            {
                if (!condition)
                {
                    throw new ArgumentOutOfRangeException(name, value, $"{name} must be {range}.");
                }
            }

            ArgumentNullException.ThrowIfNull(InterestingContigs);
            ArgumentNullException.ThrowIfNull(ViralContigs);
            ArgumentNullException.ThrowIfNull(DisabledFilters);
            Require(Strandedness is not { } s || Enum.IsDefined(s), nameof(Strandedness), Strandedness ?? default, "a value of the enumeration");
            AtLeast(TopViralContigs, 1, nameof(TopViralContigs));
            AtLeast(FragmentLength, 1, nameof(FragmentLength));
            AtLeast(MinReadThroughDistance, 0, nameof(MinReadThroughDistance));
            AtLeast(HomopolymerLength, 2, nameof(HomopolymerLength));
            AtLeast(MaxItdLength, 1, nameof(MaxItdLength));
            AtLeast(MinItdSupport, 1, nameof(MinItdSupport));
            AtLeast(SubsamplingThreshold, 1, nameof(SubsamplingThreshold));
            Require(SubsamplingThreshold <= short.MaxValue, nameof(SubsamplingThreshold), SubsamplingThreshold, $"at most {short.MaxValue}");
            AtLeast(MaxGenomicBreakpointDistance, 0, nameof(MaxGenomicBreakpointDistance));
            AtLeast(MinSupport, 0, nameof(MinSupport));
            AtLeast(MinSplicedEvents, 0, nameof(MinSplicedEvents));
            AtLeast(MinAnchorLength, 0, nameof(MinAnchorLength));
            Fraction(ViralContigMinCoveredFraction, nameof(ViralContigMinCoveredFraction));
            Fraction(MismatchPValueCutoff, nameof(MismatchPValueCutoff));
            Fraction(MaxKmerContent, nameof(MaxKmerContent));
            Fraction(MinItdAlleleFraction, nameof(MinItdAlleleFraction));
            Fraction(ExonicFraction, nameof(ExonicFraction));
            Fraction(HighExpressionQuantile, nameof(HighExpressionQuantile));
            Fraction(MaxHomologIdentity, nameof(MaxHomologIdentity));
            Fraction(MaxMismapperFraction, nameof(MaxMismapperFraction));
            Require(EValueCutoff >= 0 && float.IsFinite(EValueCutoff), nameof(EValueCutoff), EValueCutoff, "at least 0");
            GtfFeatures?.Check(nameof(GtfFeatures));
        }
    }

    /// <summary>
    /// The name of a filter in Arriba (<c>FILTERS</c> in <c>common.hpp</c>), as on its command line (<c>-f</c>) and in the column <c>filters</c> of its output, e.g. <c>low_coverage_viral_contigs</c>; empty for
    /// <see cref="ArribaFilter.None"/>.
    /// </summary>
    /// <exception cref="ArgumentOutOfRangeException">The value is not a filter.</exception>
    public static string GetArribaFilterName(ArribaFilter filter)
    {
        if (!Enum.IsDefined(filter))
        {
            throw new ArgumentOutOfRangeException(nameof(filter), filter, "Unknown filter.");
        }

        var name = new StringBuilder();
        foreach (char c in filter == ArribaFilter.None ? "" : filter.ToString())
        {
            if (char.IsAsciiLetterUpper(c) && name.Length > 0)
            {
                name.Append('_');
            }

            name.Append(char.ToLowerInvariant(c));
        }

        return name.ToString();
    }

    /// <summary><c>gene_names</c>: the genes of the annotation file (without dummy genes) by name; of several genes with one name, the last one in the file.</summary>
    private static Dictionary<string, ArribaGene> ArribaGenesByName(ArribaGeneAnnotation annotation)
    {
        var genes = new Dictionary<string, ArribaGene>(StringComparer.Ordinal);
        foreach (ArribaGene gene in annotation.Genes.Where(g => g.Name is not null && !g.IsDummy))
        {
            genes[gene.Name!] = gene;
        }

        return genes;
    }

    /// <summary>One line of Arriba's progress report.</summary>
    /// <param name="Name">
    /// The name of the filter (<see cref="GetArribaFilterName"/>), or <c>read_chimeric_alignments</c>, <c>mark_multimappers</c>, <c>find_fusions</c>, <c>mark_genomic_support</c>.
    /// </param>
    /// <param name="Count">
    /// The number that Arriba prints: fragments (up to <c>low_entropy</c>) or events (from <c>find_fusions</c> on) that no filter has discarded so far; for <c>read_chimeric_alignments</c> the fragments read, for
    /// <c>mark_multimappers</c> the marked ones, for <c>mark_genomic_support</c> the events near a structural variant.
    /// </param>
    public readonly record struct ArribaStageCount(string Name, int Count);

    /// <summary>The result of a run: every event with the filter that discarded it, and the state that the output of Arriba is made from.</summary>
    public sealed class ArribaRun
    {
        internal ArribaRun() { }

        /// <summary>All events in the order of Arriba's <c>fusions_t</c>.</summary>
        public required IReadOnlyList<ArribaFusionEvent> Events { get; init; }

        /// <summary>The events that passed (<c>fusions.tsv</c>).</summary>
        public required IReadOnlyList<ArribaFusionEvent> Remaining { get; init; }

        /// <summary>The events that a filter discarded (<c>fusions.discarded.tsv</c>).</summary>
        public required IReadOnlyList<ArribaFusionEvent> Discarded { get; init; }

        /// <summary>The stages that ran, in their order, with their counts.</summary>
        public required IReadOnlyList<ArribaStageCount> Stages { get; init; }

        /// <summary>The fragments with their filters, the coverage, the counts and the names of the contigs.</summary>
        public required ArribaChimericReads Reads { get; init; }

        /// <summary>The annotation with the intergenic regions of the sample as dummy genes, to which the genes of the events belong.</summary>
        public required ArribaGeneAnnotation Annotation { get; init; }

        /// <summary>
        /// The gene models of the run: those of the given annotation without the genes that Arriba leaves out because they reach beyond the end of their contig. Use them for <see cref="LoadProteinDomains(IEnumerable{string}, FusionGeneAnnotation)"/>
        /// when the domains are to be compared with events of the run.
        /// </summary>
        public FusionGeneAnnotation GeneModels => field ??= new FusionGeneAnnotation(Annotation.Genes.Select(g => g.Source).OfType<FusionGene>().ToArray());

        /// <summary>Contig id to sequence, interesting contigs only.</summary>
        public required IReadOnlyDictionary<int, string> Assembly { get; init; }

        /// <summary>The options of the run.</summary>
        public required ArribaOptions Options { get; init; }

        /// <summary>The strandedness of the library, given or detected.</summary>
        public ArribaStrandedness Strandedness { get; init; }

        /// <summary>The measured distance of the mates and read length; <c>null</c>: too few split reads, <see cref="ArribaOptions.FragmentLength"/> was used.</summary>
        public ArribaFragmentLength? FragmentLength { get; init; }

        /// <summary><c>max_mate_gap</c>.</summary>
        public int MaxMateGap { get; init; }
    }

    /// <summary>
    /// The same from the records of the annotation file, with <see cref="ArribaOptions.GtfFeatures"/> as the names of its features and attributes.
    /// </summary>
    /// <param name="assembly">Names and sequences of the contigs, in the order of the FASTA file.</param>
    /// <param name="annotation">Records of a GTF or GFF3 file (<c>GffParser.ParseFile(path)</c>).</param>
    /// <param name="alignments">Header and records of the aligned reads (<see cref="SequenceIO.ReadSam"/>).</param>
    /// <param name="chimericAlignments">Header and records of STAR's <c>Chimeric.out.sam</c>, if the chimeric alignments are in a file of their own.</param>
    /// <param name="options">Options; <c>null</c>: the defaults of Arriba without the optional files.</param>
    /// <exception cref="ArgumentException">An input is malformed, no record of an exon has the names, an interesting contig has no sequence, or the records contain no reads or no chimeric ones.</exception>
    public static ArribaRun RunArriba(
        IEnumerable<(string Name, string Sequence)> assembly, IEnumerable<GffParser.GffRecord> annotation, (SequenceIO.SamHeader Header, IEnumerable<SequenceIO.SamRecord> Records) alignments,
        (SequenceIO.SamHeader Header, IEnumerable<SequenceIO.SamRecord> Records)? chimericAlignments = null, ArribaOptions? options = null)
    {
        ArgumentNullException.ThrowIfNull(annotation);
        FusionGeneAnnotation genes = BuildFusionGeneAnnotation(annotation, null, null, options?.GtfFeatures ?? GtfFeatureNames.Default);
        return genes.HasExonRecords
            ? RunArriba(assembly, genes, alignments, chimericAlignments, options)
            : throw new ArgumentException($"No record of an exon has the names {options?.GtfFeatures ?? GtfFeatureNames.Default}; see {nameof(ArribaOptions.GtfFeatures)}.", nameof(annotation));
    }

    /// <summary>
    /// Arriba from the aligned reads to the list of fusions: reads the chimeric alignments (<see cref="ReadArribaChimericAlignments"/>), annotates and filters them, forms events and runs the filters and recovery
    /// steps on them, all in the order of the original <c>main()</c>.
    /// </summary>
    /// <param name="assembly">Names and sequences of the contigs, in the order of the FASTA file (Arriba numbers the contigs in this order, and the order of the results depends on the numbers).</param>
    /// <param name="annotation">Gene models from a GTF or GFF3 file (<see cref="BuildFusionGeneAnnotation"/>).</param>
    /// <param name="alignments">Header and records of the aligned reads (<see cref="SequenceIO.ReadSam"/>).</param>
    /// <param name="chimericAlignments">Header and records of STAR's <c>Chimeric.out.sam</c>, if the chimeric alignments are in a file of their own; see the remarks of <see cref="ReadArribaChimericAlignments"/>
    /// for single-end reads.</param>
    /// <param name="options">Options; <c>null</c>: the defaults of Arriba without the optional files.</param>
    /// <exception cref="ArgumentException">An input is malformed, an interesting contig has no sequence, or the records contain no reads or no chimeric ones.</exception>
    public static ArribaRun RunArriba(
        IEnumerable<(string Name, string Sequence)> assembly, FusionGeneAnnotation annotation, (SequenceIO.SamHeader Header, IEnumerable<SequenceIO.SamRecord> Records) alignments,
        (SequenceIO.SamHeader Header, IEnumerable<SequenceIO.SamRecord> Records)? chimericAlignments = null, ArribaOptions? options = null)
    {
        ArgumentNullException.ThrowIfNull(assembly);
        ArgumentNullException.ThrowIfNull(annotation);
        options ??= new ArribaOptions();
        options.Check();
        (string Name, string Sequence)[] contigs = assembly.ToArray();
        string[] names = contigs.Select(c => c.Name).ToArray();
        if (contigs.Any(c => c.Name is null || c.Sequence is null))
        {
            throw new ArgumentException("A contig has no name or no sequence.", nameof(assembly));
        }

        Dictionary<int, string> sequences = InterestingSequences(contigs.Select((c, i) => (i, c.Sequence)).ToDictionary(c => c.i, c => c.Sequence), ArribaContigMask(names, options.EffectiveInterestingContigs));
        ArribaGeneAnnotation genes = BuildArribaGeneAnnotation(annotation, names, sequences);
        return RunArriba(ReadArribaChimericAlignments(genes, sequences, alignments, chimericAlignments, options), genes, sequences, options);
    }

    /// <summary>The run from chimeric fragments on, for fragments that do not come from SAM records or have been changed after <see cref="ReadArribaChimericAlignments"/>.</summary>
    /// <param name="reads">Fragments and counts. The stages write their results into the fragments, so each run needs new ones.</param>
    /// <param name="annotation">The annotation that the fragments were read with (<see cref="BuildArribaGeneAnnotation"/>).</param>
    /// <param name="assembly">Contig id to sequence; needed for the interesting contigs.</param>
    /// <param name="options">Options; <c>null</c>: the defaults of Arriba without the optional files.</param>
    /// <exception cref="ArgumentException">An input is malformed, the fragments have been through a run already, or an interesting contig has no sequence.</exception>
    public static ArribaRun RunArriba(ArribaChimericReads reads, ArribaGeneAnnotation annotation, IReadOnlyDictionary<int, string> assembly, ArribaOptions? options = null)
    {
        ArgumentNullException.ThrowIfNull(reads);
        ArgumentNullException.ThrowIfNull(annotation);
        ArgumentNullException.ThrowIfNull(assembly);
        options ??= new ArribaOptions();
        options.Check();
        IReadOnlyList<ArribaFragment> fragments = reads.Fragments;
        CheckArribaFragmentOrder(fragments);
        if (fragments.FirstOrDefault(f => f.Filter != ArribaFilter.None || f.Alignments.Any(a => a.IsExonic is not null)) is { } used)
        {
            throw new ArgumentException($"The fragment {used.Name} carries the results of an earlier run.", nameof(reads));
        }

        if (reads.Contigs.Count < annotation.Contigs.Count || !annotation.Contigs.SequenceEqual(reads.Contigs.Take(annotation.Contigs.Count)))
        {
            throw new ArgumentException("The fragments were read with another annotation: the contigs differ.", nameof(reads));
        }

        if (reads.ContigNames.Count != reads.Contigs.Count || reads.MappedViralReads.Count != reads.Contigs.Count)
        {
            throw new ArgumentException("ContigNames and MappedViralReads need one entry per contig.", nameof(reads));
        }

        var stages = new List<ArribaStageCount>(reads.FragmentsPerFile.Select(n => new ArribaStageCount("read_chimeric_alignments", n)));
        void Count(string name, int count) => stages.Add(new ArribaStageCount(name, count));
        bool IsEnabled(ArribaFilter filter) => !options.DisabledFilters.Contains(filter);
        void Run(ArribaFilter filter, Func<int> stage)
        {
            if (IsEnabled(filter))
            {
                Count(GetArribaFilterName(filter), stage());
            }
        }

        bool[] viral = ArribaContigMask(reads.Contigs, options.ViralContigs), interesting = ArribaContigMask(reads.Contigs, options.EffectiveInterestingContigs);
        HashSet<int> viralIds = Enumerable.Range(0, viral.Length).Where(i => viral[i]).ToHashSet();
        Dictionary<string, int> contigIds = reads.Contigs.Select((name, i) => (name, i)).ToDictionary(c => c.name, c => c.i, StringComparer.Ordinal);
        Dictionary<int, string> sequences = InterestingSequences(assembly, interesting);
        Dictionary<string, ArribaGene> genesByName = ArribaGenesByName(annotation);

        // ---- the fragments
        Count("mark_multimappers", MarkArribaMultimappers(fragments));
        ArribaStrandedness strandedness = options.Strandedness ?? DetectArribaStrandedness(fragments, annotation);
        AssignArribaStrands(fragments, strandedness);
        annotation = AnnotateArribaFragments(fragments, new ArribaGeneAnnotation(annotation.Genes, annotation.ExonIndex, reads.Contigs));
        ArribaExonIndex exons = annotation.ExonIndex;
        ArribaCoverage coverage = reads.Coverage;

        Run(ArribaFilter.Duplicates, () => FilterArribaDuplicates(fragments, options.ExternalDuplicateMarking));
        Run(ArribaFilter.UninterestingContigs, () => FilterArribaUninterestingContigs(fragments, interesting));
        Run(ArribaFilter.ViralContigs, () => FilterArribaViralContigs(fragments, viral));
        Run(ArribaFilter.TopExpressedViralContigs, () => FilterArribaTopExpressedViralContigs(fragments, options.TopViralContigs, viral, interesting, reads.MappedViralReads, sequences));
        Run(ArribaFilter.LowCoverageViralContigs, () => FilterArribaLowCoverageViralContigs(fragments, coverage, viral, options.ViralContigMinCoveredFraction, 100));

        ArribaFragmentLength? fragmentLength = EstimateArribaFragmentLength(fragments, exons);
        int maxMateGap = fragmentLength?.MaxMateGap ?? options.FragmentLength;
        float readLength = fragmentLength?.ReadLengthMean ?? options.FragmentLength;

        Run(ArribaFilter.ReadThrough, () => FilterArribaReadThrough(fragments, options.MinReadThroughDistance));
        Run(ArribaFilter.InconsistentlyClipped, () => FilterArribaInconsistentlyClipped(fragments));
        Run(ArribaFilter.Homopolymer, () => FilterArribaHomopolymer(fragments, exons, options.HomopolymerLength));
        Run(ArribaFilter.SmallInsertSize, () => FilterArribaSmallInsertSize(fragments, DefaultArribaMaxOverhang));
        Run(ArribaFilter.LongGap, () => FilterArribaLongGap(fragments));
        Run(ArribaFilter.SameGene, () => FilterArribaSameGene(fragments));
        Run(ArribaFilter.Hairpin, () => FilterArribaHairpin(fragments));
        Run(ArribaFilter.Mismatches, () => FilterArribaMismatches(fragments, sequences, interesting, viralIds, DefaultArribaMismatchProbability, options.MismatchPValueCutoff));
        Run(ArribaFilter.LowEntropy, () => FilterArribaLowEntropy(fragments, 3, options.MaxKmerContent, options.MaxItdLength));

        // ---- the events
        IReadOnlyList<ArribaFusionEvent> events = FindArribaFusions(fragments, exons, maxMateGap, options.SubsamplingThreshold);
        Count("find_fusions", events.Count(e => e.Filter == ArribaFilter.None));
        bool hasVariants = options.StructuralVariants is not null;
        if (options.StructuralVariants is { } variants)
        {
            Count("mark_genomic_support", MarkArribaGenomicSupport(events, ParseArribaGenomicBreakpoints(variants, contigIds), options.MaxGenomicBreakpointDistance, options.MaxItdLength));
        }

        Run(ArribaFilter.MergeAdjacent, () => MergeAdjacentFusions(events, 5, options.MaxItdLength));
        Run(ArribaFilter.Multimappers, () => FilterArribaMultimappers(fragments, events, exons, sequences));
        EstimateExpectedFusions(events, reads.MappedReads, exons);
        Run(ArribaFilter.NonCodingNeighbors, () => FilterArribaNonCodingNeighbors(events));
        Run(ArribaFilter.IntragenicExonic, () => FilterArribaIntragenicBothExonic(events, exons, options.ExonicFraction));
        Run(ArribaFilter.MinSupport, () => FilterArribaMinSupport(events, options.MinSupport));
        Run(ArribaFilter.RelativeSupport, () => FilterArribaRelativeSupport(events, options.EValueCutoff));
        Run(ArribaFilter.InternalTandemDuplication, () => RecoverArribaInternalTandemDuplication(
            events, fragments, coverage, exons, options.MaxItdLength, options.MinItdSupport, options.MinItdAlleleFraction, options.SubsamplingThreshold));
        Run(ArribaFilter.Intronic, () => FilterArribaBothIntronic(events, viralIds));
        if (options.KnownFusions is { } knownFusions)
        {
            Run(ArribaFilter.KnownFusions, () => RecoverArribaKnownFusions(events, knownFusions, contigIds, genesByName, coverage, maxMateGap));
        }

        Run(ArribaFilter.InVitro, () => FilterArribaInVitro(events, fragments, options.HighExpressionQuantile, annotation.GeneIndex.GetGenes, coverage));
        Run(ArribaFilter.Spliced, () => RecoverArribaBothSpliced(events, fragments, exons, coverage));
        Run(ArribaFilter.SelectBest, () => SelectMostSupportedBreakpoints(events));
        Run(ArribaFilter.MarginalReadThrough, () => FilterArribaMarginalReadThrough(events, coverage));
        Run(ArribaFilter.ManySpliced, () => RecoverManySpliced(events, options.MinSplicedEvents));
        if (hasVariants && IsEnabled(ArribaFilter.NoGenomicSupport))
        {
            AssignArribaConfidence(events, coverage);
            Run(ArribaFilter.NoGenomicSupport, () => FilterArribaNoGenomicSupport(events, viralIds));
        }

        if (options.Blacklist is { } blacklist)
        {
            Run(ArribaFilter.Blacklist, () => FilterArribaBlacklistedRanges(events, blacklist, contigIds, genesByName, options.EValueCutoff, maxMateGap));
        }

        Run(ArribaFilter.ShortAnchor, () => FilterArribaShortAnchor(events, options.MinAnchorLength));
        Run(ArribaFilter.EndToEnd, () => FilterArribaEndToEnd(events, exons, viralIds));
        Run(ArribaFilter.NoCoverage, () => FilterArribaNoCoverage(events, coverage, exons));
        if (IsEnabled(ArribaFilter.Homologs) || IsEnabled(ArribaFilter.Mismappers))
        {
            var kmerIndex = new ArribaKmerIndex(events, sequences, (int)(maxMateGap + 2 * readLength));
            Run(ArribaFilter.Homologs, () => FilterArribaHomologs(events, kmerIndex, sequences, options.MaxHomologIdentity));
            Run(ArribaFilter.Mismappers, () => FilterArribaMismappers(events, kmerIndex, sequences, exons, maxMateGap, options.MaxMismapperFraction));
        }

        bool recoversWithVariants = hasVariants && IsEnabled(ArribaFilter.GenomicSupport);
        if (recoversWithVariants)
        {
            Run(ArribaFilter.GenomicSupport, () => RecoverArribaGenomicSupport(events));
        }

        if (recoversWithVariants || IsEnabled(ArribaFilter.ManySpliced))
        {
            Run(ArribaFilter.SelectBest, () => SelectMostSupportedBreakpoints(events)); // the two filters recover events between the same genes
        }

        Run(ArribaFilter.Isoforms, () => RecoverIsoforms(events));
        AssignArribaConfidence(events, coverage);
        return new ArribaRun
        {
            Events = events, Remaining = events.Where(e => e.Filter == ArribaFilter.None).ToArray(), Discarded = events.Where(e => e.Filter != ArribaFilter.None).ToArray(), Stages = stages, Reads = reads, Annotation = annotation, Assembly = sequences, Options = options, Strandedness = strandedness, FragmentLength = fragmentLength, MaxMateGap = maxMateGap
        };
    }

    #endregion
}
