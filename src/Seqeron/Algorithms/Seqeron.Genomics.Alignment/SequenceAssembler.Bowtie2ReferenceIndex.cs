namespace Seqeron.Genomics.Alignment;

// The reusable form of the Bowtie 2 port's per-call state: bowtie2-build once, then align any number of reads or pairs.

public static partial class SequenceAssembler
{
    #region Reusable Bowtie 2 reference index

    /// <summary>
    /// A reference indexed once for the Bowtie 2 port (the role of <c>bowtie2-build</c>): the suffix array of the heuristic search (and, for the exhaustive models, the seed indices)
    /// is built once and shared by every alignment. Each method returns exactly what the static method of the same name returns for the same reference, which rebuilds the
    /// index on every call. Instances are safe for concurrent use.
    /// </summary>
    public sealed class Bowtie2ReferenceIndex
    {
        private readonly PlacementContext _context;

        /// <summary>Indexes <paramref name="reference"/> (one sequence, case-insensitive).</summary>
        public Bowtie2ReferenceIndex(string reference)
        {
            ArgumentNullException.ThrowIfNull(reference);
            _context = new PlacementContext(reference, useSeedIndex: true);
            HeuristicIndices.Add(_context, new Bowtie2Index(_context.Upper));
        }

        /// <summary>The indexed reference as given.</summary>
        public string Reference => _context.Reference;

        /// <summary><see cref="SequenceAssembler.AlignRead"/> against this reference.</summary>
        public ReadAlignment? AlignRead(
            string read, ReadPlacementOptions options, bool includeReverseComplement = true,
            string? quality = null, int phredOffset = PhredAsciiOffset, string? readName = null)
        {
            ArgumentNullException.ThrowIfNull(read);
            ArgumentNullException.ThrowIfNull(options);
            options.Validate();
            return AlignReadOn(_context, read, options, includeReverseComplement, quality, phredOffset, readName);
        }

        /// <summary><see cref="AlignRead"/> for each read, in input order (null = unaligned).</summary>
        /// <param name="reads">Reads.</param>
        /// <param name="options">Placement model.</param>
        /// <param name="includeReverseComplement">Also align the reverse complements.</param>
        /// <param name="qualities">FASTQ quality strings, one per read, or null.</param>
        /// <param name="readNames">Read names (part of the per-read random seed), one per read, or null; a read without a name is seeded with its 0-based index, as Bowtie 2 does.</param>
        /// <param name="phredOffset">ASCII offset of <paramref name="qualities"/>.</param>
        public IReadOnlyList<ReadAlignment?> AlignReads(
            IReadOnlyList<string> reads, ReadPlacementOptions options, bool includeReverseComplement = true,
            IReadOnlyList<string>? qualities = null, IReadOnlyList<string>? readNames = null, int phredOffset = PhredAsciiOffset)
        {
            ArgumentNullException.ThrowIfNull(reads);
            if (qualities is not null && qualities.Count != reads.Count) throw new ArgumentException("One quality string per read is needed.", nameof(qualities));
            if (readNames is not null && readNames.Count != reads.Count) throw new ArgumentException("One name per read is needed.", nameof(readNames));
            var result = new ReadAlignment?[reads.Count];
            for (int i = 0; i < reads.Count; i++)
                result[i] = AlignRead(reads[i], options, includeReverseComplement, qualities?[i], phredOffset, Bowtie2ReadName(readNames?[i], i));
            return result;
        }

        /// <summary><see cref="SequenceAssembler.AlignReadMulti"/> against this reference.</summary>
        public IReadOnlyList<ReportedAlignment> AlignReadMulti(
            string read, ReadPlacementOptions options, bool includeReverseComplement = true,
            string? quality = null, int phredOffset = PhredAsciiOffset, string? readName = null)
        {
            ArgumentNullException.ThrowIfNull(read);
            ArgumentNullException.ThrowIfNull(options);
            options.Validate();
            if (options.EffectiveHeuristic is null) throw new ArgumentException("options: AlignReadMulti requires the Bowtie 2 heuristic search (ReadPlacementOptions.ExhaustiveSearch / Ungapped / Bowtie1Exact have no -k/-a model).", nameof(options));
            return AlignReadMultiOn(_context, read, options, includeReverseComplement, quality, phredOffset, readName);
        }

        /// <summary><see cref="SequenceAssembler.AlignReadPair"/> against this reference.</summary>
        public PairAlignment? AlignReadPair(
            string read1, string read2, ReadPlacementOptions options, Bowtie2PairedEndPolicy? policy = null,
            string name1 = "", string name2 = "", string? quality1 = null, string? quality2 = null) =>
            AlignReadPairOn(_context, read1, read2, options, policy, name1, name2, quality1, quality2);

        /// <summary><see cref="SequenceAssembler.AlignReadPairMulti"/> against this reference.</summary>
        public IReadOnlyList<PairReportedAlignment> AlignReadPairMulti(
            string read1, string read2, ReadPlacementOptions options, Bowtie2PairedEndPolicy? policy = null,
            string name1 = "", string name2 = "", string? quality1 = null, string? quality2 = null) =>
            AlignReadPairMultiOn(_context, read1, read2, options, policy, name1, name2, quality1, quality2);
    }

    #endregion
}
