using System.Collections.Frozen;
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
        /// mutation."): the reference callback returned <see langword="null"/>.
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
        IReadOnlyList<SkippedSbsVariant> Skipped);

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
    /// Returns the forward-strand reference bases of <c>(contig, start, end)</c>, 1-based and inclusive, or
    /// <see langword="null"/> when the contig is unknown — the delegate of
    /// <c>FusionTranscriptOptions.ReferenceSequence</c> and of <c>IndexedFasta.Fetch</c>. A shorter string
    /// than asked for means the contig ends there. Lower-case (soft-masked) bases are read as upper case, which is
    /// what the reference files of SigProfilerMatrixGenerator contain.
    /// </param>
    /// <returns>The catalog and the report of what was skipped.</returns>
    /// <exception cref="ArgumentNullException">An argument, a contig or an allele is null.</exception>
    public static Sbs96CatalogBuild Build96ContextCatalog(
        IEnumerable<(string Contig, int Position, string ReferenceAllele, string AlternateAllele)> variants,
        Func<string, long, long, string?> referenceSequence)
    {
        ArgumentNullException.ThrowIfNull(variants);
        ArgumentNullException.ThrowIfNull(referenceSequence);

        var catalog = new Dictionary<string, int>(Sbs96ChannelCount, StringComparer.Ordinal);
        foreach (string channel in EnumerateSbs96Channels())
        {
            catalog[channel] = 0;
        }

        var skipped = new List<SkippedSbsVariant>();
        var byReason = new Dictionary<Sbs96SkipReason, int>();
        int substitutions = 0;
        (string Contig, int Position, string ReferenceAllele, string AlternateAllele)? previous = null;

        foreach (var variant in variants)
        {
            (string contig, int position, string reference, string alternate) = variant;
            if (contig is null || reference is null || alternate is null)
            {
                throw new ArgumentException("A contig or an allele of a variant is null.", nameof(variants));
            }

            void Skip(Sbs96SkipReason reason)
            {
                skipped.Add(new SkippedSbsVariant(contig, position, reference, alternate, reason));
                byReason.TryGetValue(reason, out int count);
                byReason[reason] = count + 1;
            }

            // convertVCF: the contig is looked up in the genome manifest before anything else, and a record on an
            // unknown contig still becomes the "previous line" of the duplicate rule.
            if (referenceSequence(contig, position, position) is null)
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
                string? channel = Sbs96Channel(
                    contig, position + b, reference[b], alternate[b], referenceSequence, out Sbs96SkipReason why);
                if (channel is null)
                {
                    Skip(why);
                    continue;
                }

                catalog[channel]++;
                substitutions++;
            }
        }

        return new Sbs96CatalogBuild(catalog, substitutions, byReason, skipped);
    }

    /// <summary>
    /// As the canonical <c>Build96ContextCatalog</c> overload for the variant record of <see cref="VariantAnnotator"/>. Only the alleles decide what a record is, as in the
    /// original, so <see cref="VariantAnnotator.Variant.Type"/> is not read.
    /// </summary>
    /// <param name="variants">The variants of one sample in input order.</param>
    /// <param name="referenceSequence">The reference genome, see the canonical overload.</param>
    /// <returns>The catalog and the report of what was skipped.</returns>
    /// <exception cref="ArgumentNullException">An argument, a contig or an allele is null.</exception>
    public static Sbs96CatalogBuild Build96ContextCatalog(
        IEnumerable<VariantAnnotator.Variant> variants,
        Func<string, long, long, string?> referenceSequence)
    {
        ArgumentNullException.ThrowIfNull(variants);
        return Build96ContextCatalog(
            variants.Select(v => (v.Chromosome, v.Position, v.Reference, v.Alternate)), referenceSequence);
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
    private static string? Sbs96Channel(
        string contig,
        int position,
        char reference,
        char alternate,
        Func<string, long, long, string?> referenceSequence,
        out Sbs96SkipReason reason)
    {
        reason = Sbs96SkipReason.PositionOutOfRange;
        if (position < 3)
        {
            return null;
        }

        string? window = referenceSequence(contig, position - 2, position + 2);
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

        return ClassifySbsContext(context[1], reference, alternate, context[3]);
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
    /// <exception cref="ArgumentNullException"><paramref name="lines"/> or a line is null.</exception>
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
