using System.Collections.Frozen;
using System.Numerics;
using Seqeron.Genomics.Annotation;

namespace Seqeron.Genomics.Oncology;

public static partial class OncologyAnalyzer
{
    #region SBS-96 catalog from variants and a reference genome (ONCO-SIG-001)

    /// <summary>
    /// Why SigProfilerMatrixGenerator leaves a variant out of the SBS-96 catalog. Every value is one of the
    /// messages the original writes into its log file
    /// (<c>convert_input_to_simple_files.convertVCF</c> / <c>MutationMatrixGenerator.catalogue_generator_single</c>,
    /// SigProfilerMatrixGenerator 1.6.0; Bergstrom et al. 2019, <i>BMC Genomics</i> 20:685).
    /// </summary>
    public enum Sbs96SkipReason
    {
        /// <summary>
        /// The reference has no such contig ("… is not supported by the selected reference genome. Skipping this
        /// mutation."): the reference callback returned <see langword="null"/> or threw <see cref="KeyNotFoundException"/>.
        /// </summary>
        UnsupportedContig = 0,

        /// <summary>
        /// The reference allele is not an upper-case A/C/G/T ("The ref base is not recognized."). Lower-case
        /// alleles and <c>N</c> land here, exactly as in the original (<c>if ref not in "ACGT-"</c>).
        /// </summary>
        UnrecognisedReferenceAllele = 1,

        /// <summary>The alternate allele is not an upper-case A/C/G/T ("The mutation base is not recognized.").</summary>
        UnrecognisedAlternateAllele = 2,

        /// <summary>Reference and alternate allele are equal ("The ref base appears to match the mutated base.").</summary>
        ReferenceEqualsAlternate = 3,

        /// <summary>
        /// The variant repeats the one before it ("There appears to be a duplicate single base substitution."). The
        /// original compares the whole input line with the previous line it accepted (an indel or a record on an
        /// unknown contig counts as accepted here), so only immediate repetitions are dropped. Deviation: the
        /// original's comparison includes the VCF columns this API does not carry (ID, QUAL, FILTER, INFO), so two
        /// records that differ only in one of those are duplicates here and are not there.
        /// </summary>
        DuplicateSubstitution = 4,

        /// <summary>
        /// Not a single-base substitution: an indel, a multi-allelic record, or a longer substitution. The original
        /// routes these to its indel catalog and does <b>not</b> count them as skipped; they are reported here
        /// separately and are not part of <see cref="Sbs96CatalogBuild.Skipped"/>'s substitution total.
        /// </summary>
        NotASingleBaseSubstitution = 5,

        /// <summary>
        /// The trinucleotide context cannot be read ("The position is out of range."): the original reads the five
        /// bases from <c>position − 2</c> to <c>position + 2</c>, so the first two and the last two bases of a
        /// contig are never counted.
        /// </summary>
        PositionOutOfRange = 6,

        /// <summary>
        /// The reference base differs from the genome ("The reference base does not match the reference genome.").
        /// </summary>
        ReferenceMismatch = 7,

        /// <summary>
        /// A base of the pentanucleotide context is not A/C/G/T ("There appears to be an error in this line."): the
        /// original builds a 6144-channel key from two bases on each side and fails to look it up as soon as one of
        /// them is <c>N</c> — including the outer bases, which the 96-channel label does not contain.
        /// </summary>
        AmbiguousContext = 8,
    }

    /// <summary>One variant that did not reach the SBS-96 catalog, with the reason.</summary>
    /// <param name="Contig">Contig as the caller wrote it.</param>
    /// <param name="Position">1-based position as the caller wrote it.</param>
    /// <param name="ReferenceAllele">Reference allele as the caller wrote it.</param>
    /// <param name="AlternateAllele">Alternate allele as the caller wrote it.</param>
    /// <param name="Reason">Why it was left out.</param>
    public readonly record struct SkippedSbsVariant(
        string Contig,
        int Position,
        string ReferenceAllele,
        string AlternateAllele,
        Sbs96SkipReason Reason);

    /// <summary>One substitution that was counted, with its context, folded onto the pyrimidine strand.</summary>
    /// <param name="Contig">Contig as the caller wrote it.</param>
    /// <param name="Position">1-based position; the second base of a two-base substitution has the position after that of the record.</param>
    /// <param name="ReferenceAllele">Reference base on the forward strand.</param>
    /// <param name="AlternateAllele">Alternate base on the forward strand.</param>
    /// <param name="PentanucleotideChannel">The SBS-1536 channel, e.g. <c>TA[C&gt;A]AG</c>.</param>
    public readonly record struct ClassifiedSbsVariant(
        string Contig,
        int Position,
        char ReferenceAllele,
        char AlternateAllele,
        string PentanucleotideChannel)
    {
        /// <summary>The SBS-96 channel, e.g. <c>A[C&gt;A]A</c>.</summary>
        public string TrinucleotideChannel => PentanucleotideChannel[1..^1];
    }

    /// <summary>
    /// The SBS-96 catalog of one sample together with the report of what was left out, produced by
    /// <c>Build96ContextCatalog</c> (the variant overload).
    /// </summary>
    /// <param name="Catalog">
    /// All 96 channels with their counts (<c>total_analyzed</c> of the original is their sum).
    /// </param>
    /// <param name="Substitutions">
    /// Number of single-base substitutions counted; equals the sum of <paramref name="Catalog"/>. A two-base
    /// substitution contributes two, as the original's input conversion splits it into two lines.
    /// </param>
    /// <param name="SkippedByReason">
    /// Count per reason, including <see cref="Sbs96SkipReason.NotASingleBaseSubstitution"/>. The original's
    /// <c>skipped_count</c> is the sum of all other reasons.
    /// </param>
    /// <param name="Skipped">Every skipped variant in input order, with its reason.</param>
    public readonly record struct Sbs96CatalogBuild(
        IReadOnlyDictionary<string, int> Catalog,
        int Substitutions,
        IReadOnlyDictionary<Sbs96SkipReason, int> SkippedByReason,
        IReadOnlyList<SkippedSbsVariant> Skipped)
    {
        /// <summary>
        /// Every counted substitution in input order with its channel, for
        /// <see cref="SignatureAssignment.GetMutationProbabilities"/>.
        /// </summary>
        public IReadOnlyList<ClassifiedSbsVariant> Classified { get; init; } = [];
    }

    /// <summary>
    /// The SBS-1536 catalog of one sample together with the report of what was left out, produced by
    /// <c>Build1536ContextCatalog</c>.
    /// </summary>
    /// <param name="Catalog">All 1536 channels with their counts; <see cref="CollapseToSbs96"/> gives the SBS-96 catalog.</param>
    /// <param name="Substitutions">See <see cref="Sbs96CatalogBuild"/>, also for the other values.</param>
    /// <param name="SkippedByReason">Count per reason.</param>
    /// <param name="Skipped">Every skipped variant in input order, with its reason.</param>
    /// <param name="Classified">Every counted substitution in input order with its channel.</param>
    public readonly record struct Sbs1536CatalogBuild(
        IReadOnlyDictionary<string, int> Catalog,
        int Substitutions,
        IReadOnlyDictionary<Sbs96SkipReason, int> SkippedByReason,
        IReadOnlyList<SkippedSbsVariant> Skipped,
        IReadOnlyList<ClassifiedSbsVariant> Classified);

    /// <summary>
    /// Builds the SBS-96 catalog from called variants and a reference genome, by the rules of
    /// SigProfilerMatrixGenerator 1.6.0 (<c>convert_input_to_simple_files.convertVCF</c> followed by
    /// <c>MutationMatrixGenerator.catalogue_generator_single</c> and the 6144 → 1536 → 96 folding of
    /// <c>matrix_generator</c>; Bergstrom et al. 2019, <i>BMC Genomics</i> 20:685). This is the step before
    /// the <c>Build96ContextCatalog</c> overload that takes resolved trinucleotides, which expects the
    /// trinucleotide of every variant to be resolved already.
    /// <para>
    /// The rules, each of them from the original:
    /// <list type="bullet">
    /// <item>A record counts as a substitution when reference and alternate allele are one upper-case A/C/G/T each;
    /// a record with two bases on both sides is split into two substitutions at <c>position</c> and
    /// <c>position + 1</c>; everything else (indel, multi-allelic <c>A,T</c>, longer alleles, <c>-</c>) goes to the
    /// indel catalog and is reported as <see cref="Sbs96SkipReason.NotASingleBaseSubstitution"/>.</item>
    /// <item>Lower-case or <c>N</c> alleles are not recognised and are skipped.</item>
    /// <item>A record identical to the previous accepted record is skipped as a duplicate.</item>
    /// <item>The five bases around the position must be readable, so the first two and the last two bases of a
    /// contig are skipped; a reference base that disagrees with the genome is skipped; a context with a base that
    /// is not A/C/G/T — the outer bases of the pentanucleotide included — is skipped.</item>
    /// <item>Substitutions at adjacent positions are <b>not</b> removed: the original counts them in its doublet
    /// (DBS) catalog <i>and</i> keeps both of them in the SBS catalog.</item>
    /// <item>A purine reference base folds onto the pyrimidine strand (<see cref="ClassifySbsContext"/>).</item>
    /// </list>
    /// </para>
    /// </summary>
    /// <param name="variants">
    /// The variants of one sample in input order (contig, 1-based position, reference allele, alternate allele).
    /// Order only matters for the duplicate rule.
    /// </param>
    /// <param name="referenceSequence">
    /// Returns the forward-strand reference bases of <c>(contig, start, end)</c>, 1-based and inclusive. For an unknown contig it
    /// returns <see langword="null"/> or throws <see cref="KeyNotFoundException"/>. A shorter string than asked for means the contig
    /// ends there; the start is never below 1, but can lie behind the end of the contig. So an indexed FASTA file is given as
    /// <c>(contig, start, end) =&gt; fasta.Fetch(contig, start, end)</c>
    /// (<see cref="Seqeron.Genomics.IO.IndexedFasta.Fetch(string, long, long, bool)"/>); because of its optional parameter the method itself is no such delegate.
    /// Lower-case (soft-masked) bases are read as upper case, which is what the reference files of SigProfilerMatrixGenerator contain.
    /// </param>
    /// <returns>The catalog and the report of what was skipped.</returns>
    /// <exception cref="ArgumentNullException">An argument is null.</exception>
    /// <exception cref="ArgumentException">A contig or an allele is null.</exception>
    public static Sbs96CatalogBuild Build96ContextCatalog(
        IEnumerable<(string Contig, int Position, string ReferenceAllele, string AlternateAllele)> variants,
        Func<string, long, long, string?> referenceSequence)
    {
        (List<ClassifiedSbsVariant> counted, List<SkippedSbsVariant> skipped) = ClassifySubstitutions(variants, referenceSequence);
        return new Sbs96CatalogBuild(
            CountChannels(EnumerateSbs96Channels(), counted.Select(v => v.TrinucleotideChannel)), counted.Count, CountReasons(skipped), skipped)
        {
            Classified = counted,
        };
    }

    /// <summary>
    /// As the canonical <c>Build96ContextCatalog</c> overload for the variant record of <see cref="VariantAnnotator"/>. Only the alleles decide what a record is, as in the
    /// original, so <see cref="VariantAnnotator.Variant.Type"/> is not read.
    /// </summary>
    /// <param name="variants">The variants of one sample in input order.</param>
    /// <param name="referenceSequence">The reference genome, see the canonical overload.</param>
    /// <returns>The catalog and the report of what was skipped.</returns>
    /// <exception cref="ArgumentNullException">An argument is null.</exception>
    /// <exception cref="ArgumentException">A contig or an allele is null.</exception>
    public static Sbs96CatalogBuild Build96ContextCatalog(
        IEnumerable<VariantAnnotator.Variant> variants,
        Func<string, long, long, string?> referenceSequence)
        => Build96ContextCatalog(AsRecords(variants), referenceSequence);

    /// <summary>
    /// Builds the SBS-1536 catalog, which also distinguishes the second base on either side of the substitution, by the rules of the
    /// <c>Build96ContextCatalog</c> overload with the same parameters: both read the same five bases, count the same variants, and
    /// <see cref="CollapseToSbs96"/> turns this catalog into the other one.
    /// </summary>
    /// <param name="variants">The variants of one sample in input order (contig, 1-based position, reference allele, alternate allele).</param>
    /// <param name="referenceSequence">The reference genome, see <c>Build96ContextCatalog</c>.</param>
    /// <returns>The catalog with the channels of <see cref="EnumerateSbs1536Channels"/>, and the report of what was skipped.</returns>
    /// <exception cref="ArgumentNullException">An argument is null.</exception>
    /// <exception cref="ArgumentException">A contig or an allele is null.</exception>
    public static Sbs1536CatalogBuild Build1536ContextCatalog(
        IEnumerable<(string Contig, int Position, string ReferenceAllele, string AlternateAllele)> variants,
        Func<string, long, long, string?> referenceSequence)
    {
        (List<ClassifiedSbsVariant> counted, List<SkippedSbsVariant> skipped) = ClassifySubstitutions(variants, referenceSequence);
        return new Sbs1536CatalogBuild(
            CountChannels(EnumerateSbs1536Channels(), counted.Select(v => v.PentanucleotideChannel)), counted.Count, CountReasons(skipped),
            skipped, counted);
    }

    /// <summary>As the overload with tuples for the variant record of <see cref="VariantAnnotator"/>.</summary>
    /// <param name="variants">The variants of one sample in input order.</param>
    /// <param name="referenceSequence">The reference genome, see <c>Build96ContextCatalog</c>.</param>
    /// <returns>The catalog and the report of what was skipped.</returns>
    /// <exception cref="ArgumentNullException">An argument is null.</exception>
    /// <exception cref="ArgumentException">A contig or an allele is null.</exception>
    public static Sbs1536CatalogBuild Build1536ContextCatalog(
        IEnumerable<VariantAnnotator.Variant> variants,
        Func<string, long, long, string?> referenceSequence)
        => Build1536ContextCatalog(AsRecords(variants), referenceSequence);

    private static IEnumerable<(string Contig, int Position, string ReferenceAllele, string AlternateAllele)> AsRecords(
        IEnumerable<VariantAnnotator.Variant> variants)
    {
        ArgumentNullException.ThrowIfNull(variants);
        return variants.Select(v => (v.Chromosome, v.Position, v.Reference, v.Alternate));
    }

    private static Dictionary<string, int> CountChannels(IReadOnlyList<string> channels, IEnumerable<string> counted)
    {
        Dictionary<string, int> catalog = channels.ToDictionary(channel => channel, _ => 0, StringComparer.Ordinal);
        foreach (string channel in counted)
        {
            catalog[channel]++;
        }

        return catalog;
    }

    private static Dictionary<Sbs96SkipReason, int> CountReasons(List<SkippedSbsVariant> skipped)
        => skipped.GroupBy(variant => variant.Reason).ToDictionary(group => group.Key, group => group.Count());

    /// <summary>The substitutions that count, with their channels, and the variants that do not.</summary>
    private static (List<ClassifiedSbsVariant> Counted, List<SkippedSbsVariant> Skipped) ClassifySubstitutions(
        IEnumerable<(string Contig, int Position, string ReferenceAllele, string AlternateAllele)> variants,
        Func<string, long, long, string?> referenceSequence)
    {
        ArgumentNullException.ThrowIfNull(variants);
        ArgumentNullException.ThrowIfNull(referenceSequence);

        var counted = new List<ClassifiedSbsVariant>();
        var skipped = new List<SkippedSbsVariant>();
        (string Contig, int Position, string ReferenceAllele, string AlternateAllele)? previous = null;

        foreach (var variant in variants)
        {
            (string contig, int position, string reference, string alternate) = variant;
            if (contig is null || reference is null || alternate is null)
            {
                throw new ArgumentException("A contig or an allele of a variant is null.", nameof(variants));
            }

            void Skip(Sbs96SkipReason reason) => skipped.Add(new SkippedSbsVariant(contig, position, reference, alternate, reason));

            // convertVCF: the contig is looked up in the genome manifest before anything else, and a record on an
            // unknown contig still becomes the "previous line" of the duplicate rule.
            int known = Math.Max(position, 1);
            if (FetchReferenceBases(referenceSequence, contig, known, known) is null)
            {
                Skip(Sbs96SkipReason.UnsupportedContig);
                previous = variant;
                continue;
            }

            int bases = reference.Length == alternate.Length && !reference.Contains('-', StringComparison.Ordinal)
                && !alternate.Contains('-', StringComparison.Ordinal) ? reference.Length : 0;
            if (bases is not (1 or 2))
            {
                // Routed to the indel catalog by the original, which does not count it as a skipped mutation.
                Skip(Sbs96SkipReason.NotASingleBaseSubstitution);
                previous = variant;
                continue;
            }

            Sbs96SkipReason? rejected = null;
            for (int b = 0; b < bases && rejected is null; b++)
            {
                rejected = CheckSubstitutionAlleles(reference[b], alternate[b]);
            }

            if (rejected is { } reason2)
            {
                Skip(reason2);
                continue;
            }

            if (previous is { } last && last.Contig == contig && last.Position == position
                && string.Equals(last.ReferenceAllele, reference, StringComparison.Ordinal)
                && string.Equals(last.AlternateAllele, alternate, StringComparison.Ordinal))
            {
                Skip(Sbs96SkipReason.DuplicateSubstitution);
                continue;
            }

            previous = variant;
            for (int b = 0; b < bases; b++)
            {
                string? channel = Sbs1536Channel(
                    contig, (long)position + b, reference[b], alternate[b], referenceSequence, out Sbs96SkipReason why);
                if (channel is null)
                {
                    Skip(why);
                    continue;
                }

                counted.Add(new ClassifiedSbsVariant(contig, position + b, reference[b], alternate[b], channel));
            }
        }

        return (counted, skipped);
    }

    // convertVCF, in its order: ref base recognised, alternate base recognised, ref != alternate.
    private static Sbs96SkipReason? CheckSubstitutionAlleles(char reference, char alternate)
    {
        if (reference is not ('A' or 'C' or 'G' or 'T'))
        {
            return Sbs96SkipReason.UnrecognisedReferenceAllele;
        }

        if (alternate is not ('A' or 'C' or 'G' or 'T'))
        {
            return Sbs96SkipReason.UnrecognisedAlternateAllele;
        }

        return reference == alternate ? Sbs96SkipReason.ReferenceEqualsAlternate : null;
    }

    // catalogue_generator_single: reads chrom_string[start-3 .. start+1], compares the middle base with the
    // reference allele, folds purines, and looks the 6144 key up, which fails when any of the four flanking
    // bases is N.
    private static string? Sbs1536Channel(
        string contig,
        long position,
        char reference,
        char alternate,
        Func<string, long, long, string?> referenceSequence,
        out Sbs96SkipReason reason)
    {
        reason = Sbs96SkipReason.PositionOutOfRange;
        if (position is < 3 or > int.MaxValue)
        {
            return null;
        }

        string? window = FetchReferenceBases(referenceSequence, contig, position - 2, position + 2);
        if (window is null)
        {
            reason = Sbs96SkipReason.UnsupportedContig;
            return null;
        }

        if (window.Length < 5)
        {
            return null;
        }

        Span<char> context = stackalloc char[5];
        for (int i = 0; i < 5; i++)
        {
            context[i] = char.ToUpperInvariant(window[i]);
        }

        if (context[2] != reference)
        {
            reason = Sbs96SkipReason.ReferenceMismatch;
            return null;
        }

        foreach (char flank in context)
        {
            if (flank is not ('A' or 'C' or 'G' or 'T'))
            {
                reason = Sbs96SkipReason.AmbiguousContext;
                return null;
            }
        }

        string trinucleotide = ClassifySbsContext(context[1], reference, alternate, context[3]);
        return reference is 'C' or 'T'
            ? $"{context[0]}{trinucleotide}{context[4]}"
            : $"{SequenceExtensions.GetComplementBase(context[4])}{trinucleotide}{SequenceExtensions.GetComplementBase(context[0])}";
    }

    #endregion

    #region Label-keyed catalogs, vectors and the COSMIC / .SBS96 file layout (ONCO-SIG-001)

    /// <summary>
    /// The 96 channel labels in the order of the COSMIC reference files and of the <c>.SBS96</c> matrices of
    /// SigProfilerMatrixGenerator: ordinal (lexicographic) by label, <c>A[C&gt;A]A, A[C&gt;A]C, …, T[T&gt;G]T</c>.
    /// <see cref="EnumerateSbs96Channels"/> returns the same labels in the plot order of COSMIC / sigProfilerPlotting.
    /// </summary>
    /// <returns>The 96 labels in file order.</returns>
    public static IReadOnlyList<string> EnumerateSbs96ChannelsInFileOrder()
        => [.. EnumerateSbs96Channels().OrderBy(label => label, StringComparer.Ordinal)];

    /// <summary>
    /// The 1536 channel labels of the <c>.SBS1536</c> matrices of SigProfilerMatrixGenerator in the order of these files, ordinal by
    /// label: <c>AA[C&gt;A]AA, AA[C&gt;A]AC, …, TT[T&gt;G]TT</c>. The label of an SBS-96 channel is enclosed by the second base on
    /// either side.
    /// </summary>
    /// <returns>The 1536 labels in file order.</returns>
    public static IReadOnlyList<string> EnumerateSbs1536Channels()
    {
        IReadOnlyList<string> trinucleotides = EnumerateSbs96ChannelsInFileOrder();
        return [.. ContextBases.SelectMany(five => trinucleotides.SelectMany(label => ContextBases.Select(three => $"{five}{label}{three}")))];
    }

    /// <summary>
    /// Adds up an SBS-1536 catalog or signature to SBS-96, as SigProfilerMatrixGenerator does for its <c>.SBS96</c> file and
    /// SigProfilerExtractor for the comparison with the COSMIC signatures (<c>collapse_to_SBS96</c>). The strand-specific SBS-288
    /// labels (<c>T:A[C&gt;A]A</c>, <c>U:…</c>, <c>N:…</c>) are accepted as well, as there.
    /// </summary>
    /// <param name="catalog">The values by channel label: exactly the 1536 or the 288 channels.</param>
    /// <returns>The 96 channels in the order of <see cref="EnumerateSbs96ChannelsInFileOrder"/>.</returns>
    /// <exception cref="ArgumentNullException"><paramref name="catalog"/> is null.</exception>
    /// <exception cref="ArgumentException">The channels are neither those of SBS-1536 nor those of SBS-288.</exception>
    public static IReadOnlyDictionary<string, TValue> CollapseToSbs96<TValue>(IReadOnlyDictionary<string, TValue> catalog)
        where TValue : struct, INumber<TValue>
    {
        ArgumentNullException.ThrowIfNull(catalog);
        if (!IsCollapsible(catalog.Count))
        {
            throw new ArgumentException($"There are {catalog.Count} channels; SBS-1536 or SBS-288 is expected.", nameof(catalog));
        }

        Func<string, IEnumerable<string>> parts = catalog.Count == Sbs1536ChannelCount
            ? label => ContextBases.SelectMany(five => ContextBases.Select(three => $"{five}{label}{three}"))
            : label => TranscriptionClasses.Select(strand => $"{strand}:{label}");
        var collapsed = new Dictionary<string, TValue>(Sbs96ChannelCount, StringComparer.Ordinal);
        foreach (string label in EnumerateSbs96ChannelsInFileOrder())
        {
            TValue sum = TValue.Zero;
            foreach (string part in parts(label))
            {
                sum += catalog.TryGetValue(part, out TValue value)
                    ? value
                    : throw new ArgumentException($"Channel '{part}' is missing.", nameof(catalog));
            }

            collapsed[label] = sum;
        }

        return collapsed;
    }

    /// <summary>Number of channels of <see cref="EnumerateSbs1536Channels"/>.</summary>
    public const int Sbs1536ChannelCount = 1536;

    /// <summary>Transcribed, untranscribed, not transcribed (or on both strands): the classes of SBS-288.</summary>
    private const string TranscriptionClasses = "TUN";

    /// <summary>Whether SigProfilerAssignment collapses a matrix with this number of channels to SBS-96.</summary>
    private static bool IsCollapsible(int channels)
        => channels == Sbs1536ChannelCount || channels == Sbs96ChannelCount * TranscriptionClasses.Length;

    /// <summary>
    /// Turns a catalog or signature keyed by channel label into the positional vector that
    /// <see cref="FitSignatures(IReadOnlyList{double}, IReadOnlyList{IReadOnlyList{double}})"/>,
    /// <see cref="FitSignaturesGreedy(IReadOnlyList{double}, IReadOnlyList{IReadOnlyList{double}}, IReadOnlyList{int}?, int?, double)"/>
    /// and the bootstrap take. Use it to align a COSMIC file (ordinal order,
    /// <see cref="EnumerateSbs96ChannelsInFileOrder"/>) with a catalog of this library (plot order,
    /// <see cref="EnumerateSbs96Channels"/>) instead of relying on the position of a value.
    /// </summary>
    /// <param name="catalog">Values by channel label; every label of <paramref name="order"/> must be present.</param>
    /// <param name="order">
    /// The channel order of the result; null means <see cref="EnumerateSbs96Channels"/>. Labels outside the order
    /// are ignored, so a 96-channel order selects the SBS-96 part of a larger catalog.
    /// </param>
    /// <returns>One value per label of <paramref name="order"/>.</returns>
    /// <exception cref="ArgumentNullException">An argument is null.</exception>
    /// <exception cref="ArgumentException">A label of the order is missing from the catalog.</exception>
    public static IReadOnlyList<double> ToChannelVector(
        IReadOnlyDictionary<string, double> catalog, IReadOnlyList<string>? order = null)
    {
        ArgumentNullException.ThrowIfNull(catalog);
        order ??= EnumerateSbs96Channels();
        var vector = new double[order.Count];
        for (int k = 0; k < order.Count; k++)
        {
            if (!catalog.TryGetValue(order[k], out double value))
            {
                throw new ArgumentException($"Channel '{order[k]}' is missing from the catalog.", nameof(catalog));
            }

            vector[k] = value;
        }

        return vector;
    }

    /// <summary>
    /// As <see cref="ToChannelVector(IReadOnlyDictionary{string, double}, IReadOnlyList{string})"/> for the integer
    /// counts of the <c>Build96ContextCatalog</c> overload that takes resolved trinucleotides.
    /// </summary>
    /// <param name="catalog">Counts by channel label.</param>
    /// <param name="order">The channel order of the result; null means <see cref="EnumerateSbs96Channels"/>.</param>
    /// <returns>One count per label of <paramref name="order"/>.</returns>
    /// <exception cref="ArgumentNullException">An argument is null.</exception>
    /// <exception cref="ArgumentException">A label of the order is missing from the catalog.</exception>
    public static IReadOnlyList<int> ToChannelVector(
        IReadOnlyDictionary<string, int> catalog, IReadOnlyList<string>? order = null)
    {
        ArgumentNullException.ThrowIfNull(catalog);
        order ??= EnumerateSbs96Channels();
        var vector = new int[order.Count];
        for (int k = 0; k < order.Count; k++)
        {
            if (!catalog.TryGetValue(order[k], out int value))
            {
                throw new ArgumentException($"Channel '{order[k]}' is missing from the catalog.", nameof(catalog));
            }

            vector[k] = value;
        }

        return vector;
    }

    /// <summary>
    /// The inverse of <see cref="ToChannelVector(IReadOnlyDictionary{string, double}, IReadOnlyList{string})"/>:
    /// labels a positional vector (e.g. a fitted reconstruction or a signature read from a file).
    /// </summary>
    /// <param name="vector">One value per channel.</param>
    /// <param name="order">
    /// The channel order of <paramref name="vector"/>; null means <see cref="EnumerateSbs96Channels"/>.
    /// </param>
    /// <returns>The values by channel label.</returns>
    /// <exception cref="ArgumentNullException">An argument is null.</exception>
    /// <exception cref="ArgumentException">The vector and the order have different lengths.</exception>
    public static IReadOnlyDictionary<string, double> ToLabelledCatalog(
        IReadOnlyList<double> vector, IReadOnlyList<string>? order = null)
    {
        ArgumentNullException.ThrowIfNull(vector);
        order ??= EnumerateSbs96Channels();
        if (vector.Count != order.Count)
        {
            throw new ArgumentException(
                $"The vector has {vector.Count} values but the channel order has {order.Count} labels.",
                nameof(vector));
        }

        var catalog = new Dictionary<string, double>(order.Count, StringComparer.Ordinal);
        for (int k = 0; k < order.Count; k++)
        {
            catalog[order[k]] = vector[k];
        }

        return catalog;
    }

    /// <summary>
    /// One column of a mutational-matrix file: a sample's catalog or a reference signature, by channel label.
    /// </summary>
    /// <param name="Name">The column header (sample or signature name).</param>
    /// <param name="Values">The column's value per channel label, in file order.</param>
    public readonly record struct LabelledSignatureColumn(string Name, IReadOnlyDictionary<string, double> Values);

    /// <summary>
    /// Reads the tab-separated mutational-matrix layout that the COSMIC reference files
    /// (<c>Type&lt;tab&gt;SBS1&lt;tab&gt;…</c>, one row per channel) and the <c>.SBS96</c> matrices of
    /// SigProfilerMatrixGenerator (<c>MutationType&lt;tab&gt;&lt;sample&gt;…</c>) share, from lines the caller
    /// supplies (this library does not read files). The first field of the header names the channel column and is
    /// ignored; every later field is one column. Row order is kept, so the channels come out in file order.
    /// </summary>
    /// <param name="lines">
    /// The lines of the file, header first. Empty lines and lines beginning with <c>#</c> are skipped.
    /// </param>
    /// <returns>One entry per column, in header order.</returns>
    /// <exception cref="ArgumentNullException"><paramref name="lines"/> is null.</exception>
    /// <exception cref="ArgumentException">A line is null.</exception>
    /// <exception cref="FormatException">
    /// No header, no data row, a row with a different number of fields than the header, a repeated channel label,
    /// or a value that is not a number.
    /// </exception>
    public static IReadOnlyList<LabelledSignatureColumn> ReadSignatureMatrix(IEnumerable<string> lines)
    {
        ArgumentNullException.ThrowIfNull(lines);
        string[]? header = null;
        List<Dictionary<string, double>>? columns = null;
        foreach (string line in lines)
        {
            if (line is null)
            {
                throw new ArgumentException("A line is null.", nameof(lines));
            }

            if (line.Length == 0 || line[0] == '#')
            {
                continue;
            }

            string[] fields = line.Split('\t');
            if (header is null)
            {
                if (fields.Length < 2)
                {
                    throw new FormatException("The header needs the channel column and at least one data column.");
                }

                header = fields;
                columns = [.. Enumerable.Range(1, fields.Length - 1)
                    .Select(_ => new Dictionary<string, double>(Sbs96ChannelCount, StringComparer.Ordinal))];
                continue;
            }

            if (fields.Length != header.Length)
            {
                throw new FormatException(
                    $"Row '{fields[0]}' has {fields.Length} fields, the header has {header.Length}.");
            }

            for (int c = 1; c < fields.Length; c++)
            {
                if (!double.TryParse(fields[c], System.Globalization.NumberStyles.Float,
                        System.Globalization.CultureInfo.InvariantCulture, out double value))
                {
                    throw new FormatException($"'{fields[c]}' in row '{fields[0]}' is not a number.");
                }

                if (!columns![c - 1].TryAdd(fields[0], value))
                {
                    throw new FormatException($"Channel '{fields[0]}' occurs twice.");
                }
            }
        }

        if (header is null || columns is null || columns[0].Count == 0)
        {
            throw new FormatException("The matrix has no header or no data row.");
        }

        return [.. columns.Select((values, c) => new LabelledSignatureColumn(header[c + 1], values))];
    }

    /// <summary>
    /// Fits a catalog to reference signatures that are both keyed by channel label (e.g. a catalog of
    /// <c>Build96ContextCatalog</c> (the variant overload)
    /// and signatures of <see cref="ReadSignatureMatrix"/>): the vectors are aligned by label, not by position, and
    /// then handed to
    /// <see cref="FitSignatures(IReadOnlyList{double}, IReadOnlyList{IReadOnlyList{double}})"/>. The exposures are
    /// in the order of <paramref name="signatures"/>.
    /// </summary>
    /// <param name="catalog">The observed catalog by channel label.</param>
    /// <param name="signatures">The reference signatures by channel label.</param>
    /// <param name="order">
    /// Channels to fit, in the order of the result's <see cref="SignatureFitResult.Reconstruction"/>; null means the
    /// labels of <paramref name="catalog"/> in ordinal order.
    /// </param>
    /// <returns>The fit, as the positional overload returns it.</returns>
    /// <exception cref="ArgumentNullException">An argument or one of the signatures is null.</exception>
    /// <exception cref="ArgumentException">No signatures, or a channel is missing from one of them.</exception>
    public static SignatureFitResult FitSignatures(
        IReadOnlyDictionary<string, double> catalog,
        IReadOnlyList<IReadOnlyDictionary<string, double>> signatures,
        IReadOnlyList<string>? order = null)
    {
        ArgumentNullException.ThrowIfNull(catalog);
        ArgumentNullException.ThrowIfNull(signatures);
        if (signatures.Count == 0)
        {
            throw new ArgumentException("At least one reference signature is required.", nameof(signatures));
        }

        order ??= [.. catalog.Keys.OrderBy(label => label, StringComparer.Ordinal)];
        IReadOnlyList<double> observed = ToChannelVector(catalog, order);
        var matrix = new IReadOnlyList<double>[signatures.Count];
        for (int j = 0; j < signatures.Count; j++)
        {
            matrix[j] = ToChannelVector(
                signatures[j] ?? throw new ArgumentException("A signature is null.", nameof(signatures)), order);
        }

        return FitSignatures(observed, matrix);
    }

    #endregion

    #region Overloads that make the documented chain compile (ONCO-SIG-001/002)

    /// <summary>
    /// As <see cref="NormalizeToTrinucleotideFrequencies(IReadOnlyDictionary{string, double}, TrinucleotideNormalization)"/>
    /// for the integer counts that <c>Build96ContextCatalog</c> returns, so that the documented chain
    /// catalog → normalisation → fit needs no conversion.
    /// <para>
    /// A catalog with fewer than 96 channels is normalised over the channels it has, which is what deconstructSigs
    /// <c>getTriContextFraction</c> does (<c>norm.mut.counts / rowSums(mut.counts)</c> over the columns present);
    /// the completeness of the catalog is checked where the reference checks it, in <c>whichSignatures</c>, i.e. in
    /// the <c>FitSignaturesGreedy</c> overloads that take labels ("Check column names on input file").
    /// </para>
    /// </summary>
    /// <param name="catalog">Counts by SBS-96 channel label.</param>
    /// <param name="method">The normalisation (R <c>tri.counts.method</c>).</param>
    /// <returns>Fractions keyed by the input labels, summing to 1.</returns>
    /// <exception cref="ArgumentNullException"><paramref name="catalog"/> is null.</exception>
    /// <exception cref="ArgumentException">A key is not an SBS-96 label, a count is negative, or the total is zero.</exception>
    public static IReadOnlyDictionary<string, double> NormalizeToTrinucleotideFrequencies(
        IReadOnlyDictionary<string, int> catalog,
        TrinucleotideNormalization method = TrinucleotideNormalization.Default)
    {
        ArgumentNullException.ThrowIfNull(catalog);
        return NormalizeToTrinucleotideFrequencies(AsDoubleCatalog(catalog), method);
    }

    /// <summary>
    /// As <see cref="NormalizeToTrinucleotideFrequencies(IReadOnlyDictionary{string, double}, IReadOnlyDictionary{string, double})"/>
    /// for integer counts.
    /// </summary>
    /// <param name="catalog">Counts by SBS-96 channel label.</param>
    /// <param name="trinucleotideFactors">Positive finite factor for each trinucleotide occurring in the catalog.</param>
    /// <returns>Fractions keyed by the input labels, summing to 1.</returns>
    /// <exception cref="ArgumentNullException">An argument is null.</exception>
    /// <exception cref="ArgumentException">As the <c>double</c> overload.</exception>
    public static IReadOnlyDictionary<string, double> NormalizeToTrinucleotideFrequencies(
        IReadOnlyDictionary<string, int> catalog, IReadOnlyDictionary<string, double> trinucleotideFactors)
    {
        ArgumentNullException.ThrowIfNull(catalog);
        return NormalizeToTrinucleotideFrequencies(AsDoubleCatalog(catalog), trinucleotideFactors);
    }

    /// <summary>
    /// As <see cref="FitSignaturesGreedy(IReadOnlyDictionary{string, double}, IReadOnlyList{IReadOnlyList{double}}, TrinucleotideNormalization, IReadOnlyList{int}?, int?, double)"/>
    /// for the integer counts of <c>Build96ContextCatalog</c> (deconstructSigs <c>contexts.needed = TRUE</c>).
    /// </summary>
    /// <param name="counts">Counts by SBS-96 channel label; all 96 channels must be present.</param>
    /// <param name="signatures">Signatures with 96 channels in <see cref="EnumerateSbs96Channels"/> order.</param>
    /// <param name="method">Trinucleotide normalisation (R <c>tri.counts.method</c>).</param>
    /// <param name="associated">See the vector overload.</param>
    /// <param name="signaturesLimit">See the vector overload.</param>
    /// <param name="signatureCutoff">See the vector overload.</param>
    /// <returns>The weights, as the vector overload returns them.</returns>
    /// <exception cref="ArgumentNullException">An argument is null.</exception>
    /// <exception cref="ArgumentException">A channel is missing, or as the vector overload.</exception>
    public static GreedySignatureFitResult FitSignaturesGreedy(
        IReadOnlyDictionary<string, int> counts,
        IReadOnlyList<IReadOnlyList<double>> signatures,
        TrinucleotideNormalization method = TrinucleotideNormalization.Default,
        IReadOnlyList<int>? associated = null,
        int? signaturesLimit = null,
        double signatureCutoff = DefaultGreedySignatureCutoff)
    {
        ArgumentNullException.ThrowIfNull(counts);
        return FitSignaturesGreedy(
            AsDoubleCatalog(counts), signatures, method, associated, signaturesLimit, signatureCutoff);
    }

    private static Dictionary<string, double> AsDoubleCatalog(IReadOnlyDictionary<string, int> catalog)
    {
        var converted = new Dictionary<string, double>(catalog.Count, StringComparer.Ordinal);
        foreach ((string label, int count) in catalog)
        {
            converted[label] = count;
        }

        return converted;
    }

    #endregion

    #region The whole chain with channel labels (ONCO-SIG-001 to -003)

    /// <summary>
    /// <see cref="FitSignatures(IReadOnlyList{double}, IReadOnlyList{IReadOnlyList{double}})"/> for a labelled catalog, e.g.
    /// <see cref="Sbs96CatalogBuild.Catalog"/>, and signatures of <see cref="ReadSignatureMatrix"/> or
    /// <see cref="RankSelectionResult.GetLabelledSignatures"/>.
    /// </summary>
    /// <param name="catalog">The observed catalog by channel label.</param>
    /// <param name="signatures">The signatures; their channels must be those of the catalog.</param>
    /// <returns>
    /// The fit; exposures in the order of <paramref name="signatures"/>, <see cref="SignatureFitResult.Reconstruction"/> in ordinal
    /// order of the labels, for SBS-96 that of <see cref="EnumerateSbs96ChannelsInFileOrder"/>.
    /// </returns>
    /// <exception cref="ArgumentNullException">An argument is null.</exception>
    /// <exception cref="ArgumentException">No signatures, one without values, or the channels of catalog and signatures differ.</exception>
    public static SignatureFitResult FitSignatures<TCount>(
        IReadOnlyDictionary<string, TCount> catalog, IReadOnlyList<LabelledSignatureColumn> signatures)
        where TCount : struct, INumber<TCount>
    {
        string[] channels = ChannelsOf(catalog);
        return FitSignatures(Align(catalog, channels, nameof(catalog)), AlignSignatures(signatures, channels, nameof(signatures)));
    }

    /// <summary>
    /// <see cref="FitSignaturesGreedy(IReadOnlyDictionary{string, double}, IReadOnlyList{IReadOnlyList{double}}, TrinucleotideNormalization, IReadOnlyList{int}?, int?, double)"/>
    /// with labelled signatures.
    /// </summary>
    /// <param name="counts">Counts by SBS-96 channel label.</param>
    /// <param name="signatures">The signatures with the 96 channels.</param>
    /// <param name="method">Trinucleotide normalisation (R <c>tri.counts.method</c>).</param>
    /// <param name="associated">See the vector overload.</param>
    /// <param name="signaturesLimit">See the vector overload.</param>
    /// <param name="signatureCutoff">See the vector overload.</param>
    /// <returns>
    /// Weights in the order of <paramref name="signatures"/>; the vectors over the channels are in the order of <see cref="EnumerateSbs96Channels"/>.
    /// </returns>
    /// <exception cref="ArgumentNullException">An argument is null.</exception>
    /// <exception cref="ArgumentException">The channels of the counts or of a signature are not the 96 SBS channels, or as the vector overload.</exception>
    /// <exception cref="InvalidOperationException">As the vector overload.</exception>
    public static GreedySignatureFitResult FitSignaturesGreedy<TCount>(
        IReadOnlyDictionary<string, TCount> counts,
        IReadOnlyList<LabelledSignatureColumn> signatures,
        TrinucleotideNormalization method = TrinucleotideNormalization.Default,
        IReadOnlyList<int>? associated = null,
        int? signaturesLimit = null,
        double signatureCutoff = DefaultGreedySignatureCutoff)
        where TCount : struct, INumber<TCount>
    {
        ArgumentNullException.ThrowIfNull(counts);
        IReadOnlyList<string> channels = EnumerateSbs96Channels();
        return FitSignaturesGreedy(
            ToLabelledCatalog(Align(counts, channels, nameof(counts)), channels), AlignSignatures(signatures, channels, nameof(signatures)),
            method, associated, signaturesLimit, signatureCutoff);
    }

    /// <summary>
    /// <see cref="ExtractSignatures(IReadOnlyList{IReadOnlyList{double}}, int, NmfObjective, int, double, int, NmfInitialization)"/> for the
    /// labelled catalogs of the samples. The rows of the matrix are the channels in ordinal order of their labels.
    /// </summary>
    /// <param name="catalogs">One catalog per sample, all with the same channels.</param>
    /// <param name="rank">Number of signatures; at least 1 and at most the number of channels.</param>
    /// <param name="objective">See the matrix overload.</param>
    /// <param name="maxIterations">See the matrix overload.</param>
    /// <param name="tolerance">See the matrix overload.</param>
    /// <param name="seed">See the matrix overload.</param>
    /// <param name="initialization">See the matrix overload.</param>
    /// <returns>The result of the matrix overload with <see cref="SignatureExtractionResult.Channels"/>.</returns>
    /// <exception cref="ArgumentNullException"><paramref name="catalogs"/> is null.</exception>
    /// <exception cref="ArgumentException">No catalogs, a catalog is null, their channels differ, or as the matrix overload.</exception>
    /// <exception cref="ArgumentOutOfRangeException"><paramref name="initialization"/> is undefined.</exception>
    public static SignatureExtractionResult ExtractSignatures<TCount>(
        IEnumerable<IReadOnlyDictionary<string, TCount>> catalogs,
        int rank,
        NmfObjective objective = NmfObjective.Frobenius,
        int maxIterations = DefaultNmfMaxIterations,
        double tolerance = DefaultNmfTolerance,
        int seed = DefaultNmfSeed,
        NmfInitialization initialization = NmfInitialization.Random)
        where TCount : struct, INumber<TCount>
    {
        (double[][] matrix, string[] channels) = ToCountMatrix(catalogs);
        return ExtractSignatures(matrix, rank, objective, maxIterations, tolerance, seed, initialization) with { Channels = channels };
    }

    /// <summary>
    /// The matrix overload of <c>SelectRank</c> for the labelled catalogs of the samples. The rows of the matrix are the channels in
    /// ordinal order of their labels, as in the files that SigProfilerExtractor reads.
    /// </summary>
    /// <param name="catalogs">One catalog per sample, all with the same channels.</param>
    /// <param name="minRank">See the matrix overload, also for the other parameters.</param>
    /// <param name="maxRank">Largest candidate rank.</param>
    /// <param name="objective">NMF objective.</param>
    /// <param name="runs">NMF replicates per candidate rank.</param>
    /// <param name="stabilityThreshold">Minimum average signature stability.</param>
    /// <param name="minStability">Minimum per-signature stability.</param>
    /// <param name="maxIterations">Maximum iterations per run.</param>
    /// <param name="tolerance">Convergence tolerance.</param>
    /// <param name="seed">Base seed.</param>
    /// <param name="resample">Bootstrap each replicate.</param>
    /// <param name="combinedStability">Minimum average + minimum stability.</param>
    /// <param name="normalization">Replicate-matrix normalisation.</param>
    /// <param name="stream">Random stream.</param>
    /// <param name="manualCutoff">Number of mutations to which larger samples are scaled down.</param>
    /// <param name="exome">The samples are exomes.</param>
    /// <param name="allowStabilityDrop">The walk visits every stable rank below the largest one.</param>
    /// <param name="initialization">Start values of the factors.</param>
    /// <param name="clusteringDistance">Distance between signatures in the clustering.</param>
    /// <returns>
    /// The result of the matrix overload with <see cref="RankSelectionResult.Channels"/>; <see cref="RankSelectionResult.SampleIndices"/>
    /// count the <paramref name="catalogs"/>.
    /// </returns>
    /// <exception cref="ArgumentNullException"><paramref name="catalogs"/> is null.</exception>
    /// <exception cref="ArgumentException">No catalogs, a catalog is null, their channels differ, or as the matrix overload.</exception>
    /// <exception cref="ArgumentOutOfRangeException">As the matrix overload.</exception>
    public static RankSelectionResult SelectRank<TCount>(
        IEnumerable<IReadOnlyDictionary<string, TCount>> catalogs,
        int minRank,
        int maxRank,
        NmfObjective objective = NmfObjective.KullbackLeibler,
        int runs = DefaultRankSelectionRuns,
        double stabilityThreshold = DefaultRankStabilityThreshold,
        double minStability = DefaultMinSignatureStability,
        int maxIterations = DefaultNmfMaxIterations,
        double tolerance = DefaultNmfTolerance,
        int seed = DefaultNmfSeed,
        bool resample = true,
        double combinedStability = DefaultCombinedStabilityThreshold,
        NmfMatrixNormalization normalization = NmfMatrixNormalization.GaussianMixture,
        RandomStream stream = RandomStream.DotNet,
        long? manualCutoff = null,
        bool exome = false,
        bool allowStabilityDrop = false,
        NmfInitialization initialization = NmfInitialization.Random,
        SignatureDistance clusteringDistance = SignatureDistance.Cosine)
        where TCount : struct, INumber<TCount>
    {
        (double[][] matrix, string[] channels) = ToCountMatrix(catalogs);
        return SelectRank(
            matrix, minRank, maxRank, objective, runs, stabilityThreshold, minStability, maxIterations, tolerance, seed, resample, combinedStability,
            normalization, stream, manualCutoff, exome, allowStabilityDrop, initialization, clusteringDistance) with { Channels = channels };
    }

    /// <summary>
    /// <see cref="BootstrapExposures(IReadOnlyList{int}, IReadOnlyList{IReadOnlyList{double}}, int, double, int, BootstrapResampling, RandomStream)"/>
    /// for a labelled catalog and labelled signatures. The resampling goes through the channels in ordinal order of their labels, so that the
    /// replicates are those of the vector overload for a catalog in the order of <see cref="EnumerateSbs96ChannelsInFileOrder"/>.
    /// </summary>
    /// <param name="catalog">The observed catalog by channel label.</param>
    /// <param name="signatures">The signatures; their channels must be those of the catalog.</param>
    /// <param name="replicates">See the vector overload.</param>
    /// <param name="confidence">See the vector overload.</param>
    /// <param name="seed">See the vector overload.</param>
    /// <param name="resampling">See the vector overload.</param>
    /// <param name="stream">See the vector overload.</param>
    /// <returns>One interval per signature, in the order of <paramref name="signatures"/>.</returns>
    /// <exception cref="ArgumentNullException">An argument is null.</exception>
    /// <exception cref="ArgumentException">No signatures, one without values, the channels of catalog and signatures differ, or a count is negative or not finite.</exception>
    /// <exception cref="ArgumentOutOfRangeException">As the vector overload.</exception>
    public static IReadOnlyList<ExposureConfidenceInterval> BootstrapExposures<TCount>(
        IReadOnlyDictionary<string, TCount> catalog,
        IReadOnlyList<LabelledSignatureColumn> signatures,
        int replicates = DefaultBootstrapReplicates,
        double confidence = DefaultBootstrapConfidence,
        int seed = DefaultBootstrapSeed,
        BootstrapResampling resampling = BootstrapResampling.Multinomial,
        RandomStream stream = RandomStream.DotNet)
        where TCount : struct, INumber<TCount>
    {
        string[] channels = ChannelsOf(catalog);
        return BootstrapExposures(
            Align(catalog, channels, nameof(catalog)), AlignSignatures(signatures, channels, nameof(signatures)), replicates, confidence, seed, resampling, stream);
    }

    /// <summary>
    /// <see cref="MatchToReferenceSignatures(IReadOnlyList{IReadOnlyList{double}}, IReadOnlyList{IReadOnlyList{double}}, bool)"/> for
    /// labelled signatures, whose channels are aligned by label.
    /// </summary>
    /// <param name="extractedSignatures">The signatures to label, e.g. of <see cref="RankSelectionResult.GetLabelledSignatures"/>.</param>
    /// <param name="referenceSignatures">The reference signatures, e.g. of <see cref="ReadSignatureMatrix"/>; the same channels.</param>
    /// <param name="oneToOne">See the vector overload.</param>
    /// <returns>One match per extracted signature; the indices are those of the two lists.</returns>
    /// <exception cref="ArgumentNullException">An argument is null.</exception>
    /// <exception cref="ArgumentException">A list is empty, a signature has no values or a value that is not finite, or the channels differ.</exception>
    public static IReadOnlyList<SignatureMatch> MatchToReferenceSignatures(
        IReadOnlyList<LabelledSignatureColumn> extractedSignatures,
        IReadOnlyList<LabelledSignatureColumn> referenceSignatures,
        bool oneToOne = false)
    {
        ArgumentNullException.ThrowIfNull(extractedSignatures);
        string[] channels = extractedSignatures.Count > 0 && extractedSignatures[0].Values is { } first ? ChannelsOf(first) : [];
        return MatchToReferenceSignatures(
            AlignSignatures(extractedSignatures, channels, nameof(extractedSignatures)),
            AlignSignatures(referenceSignatures, channels, nameof(referenceSignatures)), oneToOne);
    }

    /// <summary>
    /// <see cref="DecomposeAndAssignSignatures(IReadOnlyList{IReadOnlyList{double}}, IReadOnlyList{NamedSignature}, IReadOnlyList{NamedSignature}, SignatureAssignmentOptions?)"/>
    /// for the labelled catalogs of the samples and labelled signatures. The weights in the result are in ordinal order of the labels.
    /// With SBS-1536 (or SBS-288) channels the first refit uses all of them, the decomposition and the second refit the SBS-96
    /// channels to which they add up, unless <see cref="SignatureAssignmentOptions.CollapseToSbs96"/> is false.
    /// </summary>
    /// <param name="catalogs">One catalog per sample, all with the same channels.</param>
    /// <param name="deNovo">The extracted signatures, e.g. of <see cref="RankSelectionResult.GetLabelledSignatures"/>.</param>
    /// <param name="references">The reference signatures, e.g. of <see cref="ReadSignatureMatrix"/>.</param>
    /// <param name="options">Penalties and label rules; null uses the defaults.</param>
    /// <returns>Both refits and the decomposition, with <see cref="SignatureAssignment.Channels"/>.</returns>
    /// <exception cref="ArgumentNullException">A list is null.</exception>
    /// <exception cref="ArgumentException">The channels of catalogs and signatures differ, or as the matrix overload.</exception>
    /// <exception cref="ArgumentOutOfRangeException">An option is out of range.</exception>
    public static SignatureAttribution DecomposeAndAssignSignatures<TCount>(
        IEnumerable<IReadOnlyDictionary<string, TCount>> catalogs,
        IReadOnlyList<LabelledSignatureColumn> deNovo,
        IReadOnlyList<LabelledSignatureColumn> references,
        SignatureAssignmentOptions? options = null)
        where TCount : struct, INumber<TCount>
    {
        ArgumentNullException.ThrowIfNull(catalogs);
        ArgumentNullException.ThrowIfNull(references);
        options ??= SignatureAssignmentOptions.Default;
        IReadOnlyDictionary<string, TCount>[] samples = [.. catalogs];
        (double[][] all, string[] channels) = ToCountMatrix(samples);
        NamedSignature[] extracted = Name(deNovo, channels, nameof(deNovo));
        if (!options.CollapseToSbs96 || !IsCollapsible(channels.Length))
        {
            return WithChannels(DecomposeAndAssignSignatures(all, extracted, Name(references, channels, nameof(references)), options), channels, channels);
        }

        (double[][] collapsed, string[] trinucleotides) = ToCountMatrix(samples.Select(CollapseToSbs96));
        return WithChannels(
            DecomposeAndAssign(
                all, extracted, collapsed, Name(Collapse(deNovo), trinucleotides, nameof(deNovo)),
                Name(Collapse(references), trinucleotides, nameof(references)), options),
            channels, trinucleotides);

        static SignatureAttribution WithChannels(SignatureAttribution result, string[] first, string[] second) => new(
            result.DeNovo with { Channels = first }, result.Decomposition with { Channels = second }, result.Decomposed with { Channels = second });
    }

    /// <summary>
    /// <see cref="DecomposeSignatures(IReadOnlyList{NamedSignature}, IReadOnlyList{NamedSignature}, SignatureAssignmentOptions?)"/> for
    /// labelled signatures. Signatures with SBS-1536 (or SBS-288) channels are added up to SBS-96 first, unless
    /// <see cref="SignatureAssignmentOptions.CollapseToSbs96"/> is false.
    /// </summary>
    /// <param name="deNovo">The extracted signatures, e.g. of <see cref="RankSelectionResult.GetLabelledSignatures"/>.</param>
    /// <param name="references">The reference signatures, e.g. of <see cref="ReadSignatureMatrix"/>.</param>
    /// <param name="options">Penalties and label rules; null uses the defaults.</param>
    /// <returns>The mixtures and the signatures they need, with <see cref="SignatureDecompositionResult.Channels"/>.</returns>
    /// <exception cref="ArgumentNullException">A list is null.</exception>
    /// <exception cref="ArgumentException">The channels of the two lists differ, or as the overload without labels.</exception>
    /// <exception cref="ArgumentOutOfRangeException">An option is out of range.</exception>
    public static SignatureDecompositionResult DecomposeSignatures(
        IReadOnlyList<LabelledSignatureColumn> deNovo,
        IReadOnlyList<LabelledSignatureColumn> references,
        SignatureAssignmentOptions? options = null)
    {
        ArgumentNullException.ThrowIfNull(deNovo);
        ArgumentNullException.ThrowIfNull(references);
        options ??= SignatureAssignmentOptions.Default;
        if (options.CollapseToSbs96)
        {
            deNovo = Collapse(deNovo);
            references = Collapse(references);
        }

        string[] channels = deNovo.Count > 0 && deNovo[0].Values is { } first ? ChannelsOf(first) : [];
        return DecomposeSignatures(
            Name(deNovo, channels, nameof(deNovo)), Name(references, channels, nameof(references)), options) with { Channels = channels };
    }

    /// <summary>
    /// <see cref="AssignSignatures(IReadOnlyList{IReadOnlyList{double}}, IReadOnlyList{NamedSignature}, SignatureAssignmentOptions?)"/>
    /// for the labelled catalogs of the samples and labelled signatures: with reference signatures <c>cosmic_fit</c> of
    /// SigProfilerAssignment. SBS-1536 (or SBS-288) catalogs are added up to SBS-96 when the signatures have 96 channels, unless
    /// <see cref="SignatureAssignmentOptions.CollapseToSbs96"/> is false; signatures with 1536 channels are fitted as they are.
    /// </summary>
    /// <param name="catalogs">One catalog per sample, e.g. <see cref="Sbs96CatalogBuild.Catalog"/>, all with the same channels.</param>
    /// <param name="signatures">The signatures, e.g. of <see cref="ReadSignatureMatrix"/>.</param>
    /// <param name="options">Penalties and label rules; null uses the defaults.</param>
    /// <returns>Whole numbers of mutations per signature and sample, with <see cref="SignatureAssignment.Channels"/>.</returns>
    /// <exception cref="ArgumentNullException">A list is null.</exception>
    /// <exception cref="ArgumentException">The channels of catalogs and signatures differ, or as the matrix overload.</exception>
    /// <exception cref="ArgumentOutOfRangeException">An option is out of range.</exception>
    public static SignatureAssignment AssignSignatures<TCount>(
        IEnumerable<IReadOnlyDictionary<string, TCount>> catalogs,
        IReadOnlyList<LabelledSignatureColumn> signatures,
        SignatureAssignmentOptions? options = null)
        where TCount : struct, INumber<TCount>
    {
        ArgumentNullException.ThrowIfNull(catalogs);
        ArgumentNullException.ThrowIfNull(signatures);
        options ??= SignatureAssignmentOptions.Default;
        if (options.CollapseToSbs96 && signatures.Count > 0 && signatures[0].Values?.Count == Sbs96ChannelCount)
        {
            catalogs = catalogs.Select(catalog => catalog is not null && IsCollapsible(catalog.Count) ? CollapseToSbs96(catalog) : catalog!);
        }

        (double[][] matrix, string[] channels) = ToCountMatrix(catalogs);
        return AssignSignatures(matrix, Name(signatures, channels, nameof(signatures)), options) with { Channels = channels };
    }

    /// <summary>
    /// <see cref="RefitExposures(IReadOnlyList{double}, IReadOnlyList{IReadOnlyList{double}}, BootstrapRefit, SigminerFitOptions?)"/> for a
    /// labelled catalog and labelled signatures, whose channels are aligned by label.
    /// </summary>
    /// <param name="catalog">The observed catalog by channel label.</param>
    /// <param name="signatures">The signatures; their channels must be those of the catalog.</param>
    /// <param name="refit">See the vector overload.</param>
    /// <param name="fitOptions">See the vector overload.</param>
    /// <returns>One exposure per signature, in the order of <paramref name="signatures"/>.</returns>
    /// <exception cref="ArgumentNullException">An argument is null.</exception>
    /// <exception cref="ArgumentException">The channels of catalog and signatures differ, or as the vector overload.</exception>
    /// <exception cref="ArgumentOutOfRangeException">As the vector overload.</exception>
    public static IReadOnlyList<double> RefitExposures<TCount>(
        IReadOnlyDictionary<string, TCount> catalog,
        IReadOnlyList<LabelledSignatureColumn> signatures,
        BootstrapRefit refit = BootstrapRefit.SumConstrainedLeastSquares,
        SigminerFitOptions? fitOptions = null)
        where TCount : struct, INumber<TCount>
    {
        string[] channels = ChannelsOf(catalog);
        return RefitExposures(
            Align(catalog, channels, nameof(catalog)), AlignSignatures(signatures, channels, nameof(signatures)), refit, fitOptions);
    }

    /// <summary>
    /// <see cref="BootstrapExposureReplicates(IReadOnlyList{double}, IReadOnlyList{IReadOnlyList{double}}, int, int, BootstrapResampling, RandomStream, SignatureSelection, BootstrapRefit, SigminerFitOptions)"/>
    /// for a labelled catalog and labelled signatures. The resampling goes through the channels in ordinal order of their labels, as in
    /// the <c>BootstrapExposures</c> overload with labels.
    /// </summary>
    /// <param name="catalog">The observed catalog by channel label.</param>
    /// <param name="signatures">The signatures; their channels must be those of the catalog.</param>
    /// <param name="replicates">See the vector overload, also for the other parameters.</param>
    /// <param name="seed">Seed of the resampling.</param>
    /// <param name="resampling">Resampling scheme.</param>
    /// <param name="stream">Random stream.</param>
    /// <param name="selection">Optimisation of the signature set for every resample.</param>
    /// <param name="refit">Fitting method.</param>
    /// <param name="fitOptions">Further options of the fit (sigminer).</param>
    /// <returns>The point estimate and every replicate, the signatures in the order of <paramref name="signatures"/>.</returns>
    /// <exception cref="ArgumentNullException">An argument is null.</exception>
    /// <exception cref="ArgumentException">The channels of catalog and signatures differ, or as the vector overload.</exception>
    /// <exception cref="ArgumentOutOfRangeException">As the vector overload.</exception>
    public static SignatureExposureBootstrap BootstrapExposureReplicates<TCount>(
        IReadOnlyDictionary<string, TCount> catalog,
        IReadOnlyList<LabelledSignatureColumn> signatures,
        int replicates = DefaultBootstrapReplicates,
        int seed = DefaultBootstrapSeed,
        BootstrapResampling resampling = BootstrapResampling.Multinomial,
        RandomStream stream = RandomStream.DotNet,
        SignatureSelection? selection = null,
        BootstrapRefit refit = BootstrapRefit.NonNegativeLeastSquares,
        SigminerFitOptions? fitOptions = null)
        where TCount : struct, INumber<TCount>
    {
        string[] channels = ChannelsOf(catalog);
        return BootstrapExposureReplicates(
            Align(catalog, channels, nameof(catalog)), AlignSignatures(signatures, channels, nameof(signatures)), replicates, seed, resampling, stream,
            selection, refit, fitOptions);
    }

    /// <summary>The signatures with their weights in the order of <paramref name="channels"/>.</summary>
    private static NamedSignature[] Name(IReadOnlyList<LabelledSignatureColumn> signatures, IReadOnlyList<string> channels, string parameter) =>
        [.. AlignSignatures(signatures, channels, parameter).Select((weights, j) => new NamedSignature(signatures[j].Name, weights))];

    /// <summary>The signatures with SBS-96 channels, if they have those of SBS-1536 or SBS-288.</summary>
    private static IReadOnlyList<LabelledSignatureColumn> Collapse(IReadOnlyList<LabelledSignatureColumn> signatures) =>
        [.. signatures.Select(signature => signature.Values is { } values && IsCollapsible(values.Count)
            ? signature with { Values = CollapseToSbs96(values) }
            : signature)];

    /// <summary>The labels of a catalog in ordinal order, the order of the COSMIC files.</summary>
    private static string[] ChannelsOf<TCount>(IReadOnlyDictionary<string, TCount> catalog)
    {
        ArgumentNullException.ThrowIfNull(catalog);
        return [.. catalog.Keys.Order(StringComparer.Ordinal)];
    }

    /// <summary>The values in the order of <paramref name="channels"/>, which must be all labels of the catalog.</summary>
    private static double[] Align<TCount>(IReadOnlyDictionary<string, TCount> catalog, IReadOnlyList<string> channels, string parameter)
        where TCount : struct, INumber<TCount>
    {
        if (catalog.Count != channels.Count)
        {
            throw new ArgumentException($"There are {catalog.Count} channels where {channels.Count} are expected.", parameter);
        }

        return [.. channels.Select(channel => catalog.TryGetValue(channel, out TCount value)
            ? double.CreateChecked(value)
            : throw new ArgumentException($"Channel '{channel}' is missing.", parameter))];
    }

    private static double[][] AlignSignatures(IReadOnlyList<LabelledSignatureColumn> signatures, IReadOnlyList<string> channels, string parameter)
    {
        if (signatures is null)
        {
            throw new ArgumentNullException(parameter);
        }

        return [.. signatures.Select(signature =>
            Align(signature.Values ?? throw new ArgumentException("A signature has no values.", parameter), channels, parameter))];
    }

    /// <summary>Channels × samples, the channels in ordinal order of their labels.</summary>
    private static (double[][] Matrix, string[] Channels) ToCountMatrix<TCount>(IEnumerable<IReadOnlyDictionary<string, TCount>> catalogs)
        where TCount : struct, INumber<TCount>
    {
        ArgumentNullException.ThrowIfNull(catalogs);
        IReadOnlyDictionary<string, TCount>[] samples = [.. catalogs];
        if (samples.Length == 0 || Array.Exists(samples, sample => sample is null))
        {
            throw new ArgumentException("There is no catalog, or a catalog is null.", nameof(catalogs));
        }

        string[] channels = ChannelsOf(samples[0]);
        double[][] columns = Array.ConvertAll(samples, sample => Align(sample, channels, nameof(catalogs)));
        return ([.. channels.Select((_, k) => Array.ConvertAll(columns, column => column[k]))], channels);
    }

    /// <summary>De-novo signatures with the labels of their channels and the names of <see cref="NameDeNovoSignatures"/>.</summary>
    private static IReadOnlyList<LabelledSignatureColumn> LabelSignatures(IReadOnlyList<IReadOnlyList<double>> signatures, IReadOnlyList<string> channels) =>
        WithLabels(channels is { Count: > 0 } ? NameDeNovoSignatures(signatures, DeNovoPrefix(channels.Count)) : [], channels);

    private static IReadOnlyList<LabelledSignatureColumn> WithLabels(IReadOnlyList<NamedSignature> signatures, IReadOnlyList<string> channels) =>
        channels is { Count: > 0 }
            ? [.. signatures.Select(s => new LabelledSignatureColumn(s.Name, ToLabelledCatalog(s.Weights, channels)))]
            : throw new InvalidOperationException("The channels have no labels, because the input was a matrix without labels.");

    #endregion

    #region Label aliases of older COSMIC releases (ONCO-SIG-004)

    /// <summary>
    /// Signature labels of older COSMIC releases that <see cref="GetMutationalProcess"/> also accepts, mapped to the
    /// label of the current catalogue whose proposed aetiology a source states to be the same one.
    /// <list type="bullet">
    /// <item><c>SBS7</c>, <c>SBS10</c>, <c>SBS22</c> — the labels of COSMIC v3.0 to v3.3 that were later split. The
    /// pages of the children (opened 2026-12-25: <c>cancer.sanger.ac.uk/signatures/sbs/sbs7a/</c>, <c>…/sbs10a/</c>)
    /// name the split ("similarity between SBS7a &amp; SBS7 v2", "between SBS10a &amp; SBS10 v2"), and all children
    /// of each of the three carry one and the same proposed aetiology, so the aetiology of the parent label is
    /// unambiguous even though the profiles are not one to one.</item>
    /// <item><c>Signature.1</c> … <c>Signature.29</c> — the labels of COSMIC v2 / deconstructSigs
    /// (<c>Signature.N</c>, <c>Signature N</c>, <c>Signature_N</c> of the SigProfiler reference files). Mapped only
    /// where the COSMIC v2 catalogue (<c>cancer.sanger.ac.uk/signatures/signatures_v2/</c>, opened 2026-12-25)
    /// states a proposed aetiology for the signature itself; v2 signatures whose aetiology that page leaves open
    /// (5, 8, 10, 12, 14, 16, 17, 18, 19, 21, 23, 25, 27, 28, 30) are <b>not</b> mapped, because the v2 numbering
    /// and the SBS numbering are not one to one.</item>
    /// </list>
    /// </summary>
    public static IReadOnlyDictionary<string, string> SignatureLabelAliases { get; } =
        new Dictionary<string, string>(StringComparer.OrdinalIgnoreCase)
        {
            // COSMIC v3.0-v3.3 labels, split in v3.4 (all children share the aetiology).
            ["SBS7"] = "SBS7a",
            ["SBS10"] = "SBS10a",
            ["SBS22"] = "SBS22a",

            // COSMIC v2 "Signature N", with the aetiology the v2 catalogue states for it.
            ["Signature.1"] = "SBS1",     // "spontaneous deamination of 5-methylcytosine"
            ["Signature.2"] = "SBS2",     // "activity of the AID/APOBEC family of cytidine deaminases"
            ["Signature.3"] = "SBS3",     // "failure of DNA double-strand break-repair by homologous recombination"
            ["Signature.4"] = "SBS4",     // "associated with smoking … likely due to tobacco mutagens"
            ["Signature.6"] = "SBS6",     // "defective DNA mismatch repair"
            ["Signature.7"] = "SBS7a",    // "likely due to ultraviolet light exposure"
            ["Signature.9"] = "SBS9",     // "attributed to polymerase η"
            ["Signature.11"] = "SBS11",   // "treatments with the alkylating agent temozolomide"
            ["Signature.13"] = "SBS13",   // "activity of the AID/APOBEC family of cytidine deaminases"
            ["Signature.15"] = "SBS15",   // "defective DNA mismatch repair"
            ["Signature.20"] = "SBS20",   // "believed to be associated with defective DNA mismatch repair"
            ["Signature.22"] = "SBS22a",  // "known exposures to aristolochic acid"
            ["Signature.24"] = "SBS24",   // "known exposures to aflatoxin"
            ["Signature.26"] = "SBS26",   // "believed to be associated with defective DNA mismatch repair"
            ["Signature.29"] = "SBS29",   // "individuals with a tobacco chewing habit"
        }.ToFrozenDictionary(StringComparer.OrdinalIgnoreCase);

    // "Signature 7", "Signature_7" and "Signature.7" are the same label in different files.
    private static string NormalizeSignatureLabel(string label)
    {
        int space = label.IndexOfAny([' ', '_']);
        return space < 0 ? label : string.Concat(label.AsSpan(0, space), ".", label.AsSpan(space + 1));
    }

    #endregion
}
