namespace Seqeron.Genomics.Analysis;

// Native tfasty: the translated search of FASTA36 (search (iii) of Tettelin et al. 2005: proteins against a genome's DNA
// read in six frames, with frameshifts).
//
// Derived from FASTA 36.3.8i (github.com/wrpearson/fasta36, tag v36.3.8i_14-Nov-2020), files src/comp_lib9.c (search,
// statistics, selection of the reported alignments), src/compacc2e.c (frames, shuffles, sorting), src/nmgetlib.c (long
// library sequences), src/initfa.c (tfasty defaults), src/c_dispn.c / src/mshowbest.c (-m 8 columns).
// Copyright (c) 1996, 1997, 1998, 1999, 2002, 2014, 2015 by William R. Pearson and The Rector & Visitors of the University of
// Virginia. Licensed under the Apache License, Version 2.0 (http://www.apache.org/licenses/LICENSE-2.0); distributed on an
// "AS IS" BASIS, WITHOUT WARRANTIES OR CONDITIONS OF ANY KIND. Changes from the original: rewritten in C#.
public static partial class ComparativeGenomics
{
    /// <summary>Options of <see cref="SearchTranslatedDnaTfasty"/>; the defaults are those of <c>tfasty36</c>.</summary>
    public sealed record TfastySearchOptions
    {
        /// <summary>
        /// <c>-E</c>: report alignments of library pieces with E() below this. Null (default) is 2. Further alignments of a
        /// piece are looked for down to a tenth of it, as in FASTA.
        /// </summary>
        public double? MaxEValue { get; init; }

        /// <summary>
        /// Seed (1 .. 2^31 - 2) of the codon shuffles that estimate E() when fewer than 500 results (two per library piece,
        /// one per strand) come back. FASTA seeds them from the clock, so its E() and bit scores differ between runs; here
        /// the seed is fixed and the result reproducible.
        /// </summary>
        public int ShuffleSeed { get; init; } = 1;
    }

    private const int FastaTfastyMaxQuery = 40000;       // MAXTST
    private const int FastaTfastyFirstPiece = 149988;    // maxn (149,998) - 10 residues of a long library sequence
    private const int FastaTfastyOverlap = 450;          // repeated at the start of every further piece
    private const int FastaTfastyPieceStep = 149538;     // maxt3 (149,548) - 10 new nucleotides in every further piece
    private const int FastaTfastyMaxPieces = 30000;      // MAX_STATS / MAX_BEST over two strands
    private const int FastaTfastyBufferResidues = 1500001, FastaTfastyBufferSequences = 1250;
    private const int FastaTfastyBufferRoom = 149998;    // maxn

    /// <summary>
    /// Searches every query protein against a library of DNA sequences (genes, contigs or whole genomes) translated on both
    /// strands, as <c>tfasty36 -m 8</c> (FASTA 36.3.8i) does: the word heuristic on the three translated frames of a strand
    /// (ktup 2; 1 for queries of at most 40 residues), banded optimization and alignment with frameshifts and changes of
    /// single nucleotides within codons (BLOSUM50, gap of k residues 12 + 2k, frameshift 20, changed nucleotide 24, standard
    /// genetic code), long library sequences read in overlapping pieces, E() from the statistics of the optimized library
    /// scores (from 500 codon shuffles of the last library piece when fewer than 500 results come back), and every alignment
    /// of the pieces with E() below the limit, including further non-overlapping ones.
    /// </summary>
    /// <remarks>
    /// Columns follow <c>-m 8</c>: library coordinates are nucleotides; a reverse-strand alignment has
    /// <c>SubjectStart &gt; SubjectEnd</c>. As printed by FASTA, <c>SubjectEnd</c> is taken at the first nucleotide of the
    /// last codon (two nucleotides before the end of the alignment), a frameshift is one column of the alignment length and
    /// is also counted in the gap column, and an alignment found twice in the overlap of two pieces is reported twice. Not
    /// offered: <c>tfastx</c>, other matrices, gap costs or genetic codes, a chosen ktup, <c>-S</c>.
    /// </remarks>
    /// <param name="queries">Query proteins (<see cref="Gene.Sequence"/> = residues of FASTA's protein alphabet).</param>
    /// <param name="library">Library sequences (<see cref="Gene.Sequence"/> = DNA; coordinates, start and end are ignored).</param>
    /// <param name="options">Options; null for the FASTA defaults.</param>
    /// <returns>Alignments query by query, by increasing E() of the library piece and strand, alignments of one piece by
    /// decreasing score.</returns>
    /// <exception cref="ArgumentNullException">A list is null.</exception>
    /// <exception cref="ArgumentException">A sequence is empty or has a letter outside its alphabet, a query is longer than
    /// 40,000 residues, or the library has more than 30,000 pieces.</exception>
    /// <exception cref="ArgumentOutOfRangeException">An option is outside its range.</exception>
    public static IReadOnlyList<SsearchAlignment> SearchTranslatedDnaTfasty(
        IReadOnlyList<Gene> queries,
        IReadOnlyList<Gene> library,
        TfastySearchOptions? options = null)
    {
        ArgumentNullException.ThrowIfNull(queries);
        ArgumentNullException.ThrowIfNull(library);
        options ??= new TfastySearchOptions();
        ArgumentOutOfRangeException.ThrowIfNegativeOrZero(options.ShuffleSeed);
        ArgumentOutOfRangeException.ThrowIfGreaterThan(options.ShuffleSeed, FastaMaxShuffleSeed);
        if (options.MaxEValue is { } limit && !(limit > 0)) throw new ArgumentOutOfRangeException(nameof(options), "MaxEValue must be positive.");

        var subjects = library.Select(s => EncodeFastaDna(s, nameof(library))).ToArray();
        var encodedQueries = queries.Select(q => EncodeFastaProtein(q.Sequence ?? "", q.Id, nameof(queries))).ToArray();
        for (int q = 0; q < queries.Count; q++)
        {
            if (encodedQueries[q].Length is 0 or > FastaTfastyMaxQuery)
                throw new ArgumentException($"Query '{queries[q].Id}' is empty or longer than {FastaTfastyMaxQuery} residues.", nameof(queries));
        }

        var pieces = new List<FastaDnaPiece>();
        for (int s = 0; s < subjects.Length; s++)
        {
            int length = subjects[s].Length;
            pieces.Add(new FastaDnaPiece(s, 0, Math.Min(length, FastaTfastyFirstPiece)));
            // A full piece is followed by another one, even by the overlap alone.
            for (int end = FastaTfastyFirstPiece; end <= length; end += FastaTfastyPieceStep)
            {
                int start = end - FastaTfastyOverlap;
                pieces.Add(new FastaDnaPiece(s, start, Math.Min(length - start, FastaTfastyOverlap + FastaTfastyPieceStep)));
            }

            if (pieces.Count > FastaTfastyMaxPieces)
                throw new ArgumentException($"More than {FastaTfastyMaxPieces} library sequences or pieces.", nameof(library));
        }

        var results = new List<SsearchAlignment>();
        if (pieces.Count == 0) return results;

        // The main-thread stream persists over the queries; the worker thread is reseeded for each query.
        var replacement = new FastaRandom(options.ShuffleSeed);
        FastaScoreCounts searched = new(), shuffled = new();
        for (int q = 0; q < encodedQueries.Length; q++)
            SearchTfastyQuery(queries[q].Id, encodedQueries[q], library, subjects, pieces, options, replacement,
                searched, shuffled, results);

        return results;
    }

    private static void SearchTfastyQuery(string queryId, byte[] query, IReadOnlyList<Gene> library, byte[][] subjects,
        List<FastaDnaPiece> pieces, TfastySearchOptions options, FastaRandom replacement,
        FastaScoreCounts searched, FastaScoreCounts shuffled, List<SsearchAlignment> results)
    {
        // E() counts the pieces of long sequences one by one: FASTA's zdb_size for a translated library.
        int databaseSize = pieces.Count;
        // One aligner: FASTA's buffers, and what they still hold, last for the whole query.
        var aligner = new FastaTfastyAligner(query, pieces.Max(p => p.Length));
        ReadOnlySpan<byte> Residues(FastaDnaPiece p) => subjects[p.Sequence].AsSpan(p.Offset, p.Length);

        // One result per piece and strand; the statistics use the best optimized score of a piece (buf_do_work).
        var opt = new int[2 * pieces.Count];
        var statistics = new List<FastaScore>(pieces.Count);
        for (int p = 0; p < pieces.Count; p++)
        {
            var residues = Residues(pieces[p]);
            int? best = null;
            for (int f = 0; f < 2; f++)
            {
                var s = aligner.Score(residues, f == 1);
                opt[2 * p + f] = s.Opt;
                searched.Add(s.Compared, s.Optimized);
                if (s.Optimized) best = Math.Max(best ?? s.Opt, s.Opt);
            }

            if (best is { } score) statistics.Add(new FastaScore { Score = score, Length = residues.Length });
        }

        var buffers = FastaSearchBuffers([.. pieces.Select(p => p.Length)], FastaTfastyBufferResidues, FastaTfastyBufferRoom,
            FastaTfastyBufferSequences);
        FastaStatistics? fit = null;
        if (opt.Length < FastaShuffleCount)
        {
            var random = new FastaRandom(options.ShuffleSeed);
            var last = pieces[^1];
            fit = FitFastaShuffles(last.Length,
                (n, target) =>
                {
                    random.ShuffleCodons(subjects[last.Sequence].AsSpan(last.Offset, last.Length), target);
                    var s = aligner.Score(target.AsSpan(0, last.Length), n % 2 == 1);
                    return (s.Opt, s.Compared, s.Optimized);
                },
                query.Length, FastaBlosum50Statistics, FastaTfastyGapOpen, FastaTfastyGapExtend, replacement, searched,
                shuffled, buffers.Count);
        }
        else if (statistics.Count > 0)
        {
            fit = FastaStatistics.Fit([.. statistics], query.Length, FastaBlosum50Statistics, FastaTfastyGapOpen,
                FastaTfastyGapExtend, false, searched.Counts);
        }

        // The results in the order in which FASTA lists them before sorting (ties keep it).
        var order = new int[opt.Length];
        int listed = 0;
        foreach (int b in FastaRingOrder(buffers.Count, 0, Math.Max(0, buffers.Count - FastaDnaBuffers)))
        {
            for (int i = 2 * buffers[b].Start; i < 2 * buffers[b].End; i++) order[listed++] = i;
        }

        var zScores = new double[opt.Length];
        var eValues = new double[opt.Length];
        for (int i = 0; i < opt.Length; i++)
        {
            zScores[i] = fit?.ZScore(opt[i], pieces[i / 2].Length) ?? 0;
            eValues[i] = FastaStatistics.EValue(zScores[i], databaseSize);
        }

        SortAsFasta(order, eValues, zScores);
        double maxEValue = options.MaxEValue ?? 2.0;
        double repeatLimit = maxEValue / 10.0; // e_cut_r
        foreach (int i in order)
        {
            if (!(eValues[i] < maxEValue)) break;
            var piece = pieces[i / 2];
            bool reverse = i % 2 == 1;
            int threshold = eValues[i] > repeatLimit
                ? (int)Math.Min(int.MaxValue, opt[i] * 10L)
                : Math.Min(fit?.ScoreForEValue(repeatLimit, piece.Length, databaseSize) ?? int.MaxValue, opt[i]);
            var alignments = aligner.Align(Residues(piece), reverse, threshold);
            for (int h = 0; h < alignments.Count; h++)
            {
                var a = alignments[h];
                double z = h == 0 ? zScores[i] : fit?.ZScore(a.Opt, piece.Length) ?? 0;
                var (length, identical, mismatched, gaps, queryEnd, lastCodon) = aligner.Columns(a);
                // calc_fpercent_id(): single-precision arithmetic; -100 without aligned pairs.
                double percent = length == 0 ? -100.0 : 100f * ((float)identical / length);
                int subjectStart = reverse ? piece.Offset + piece.Length - a.NucleotideStart : piece.Offset + a.NucleotideStart + 1;
                int subjectEnd = reverse ? piece.Offset + piece.Length - lastCodon + 1 : piece.Offset + lastCodon;
                results.Add(new SsearchAlignment(queryId, library[piece.Sequence].Id, percent, length, mismatched, gaps,
                    a.QueryStart + 1, queryEnd, subjectStart, subjectEnd, h == 0 ? opt[i] : a.Opt,
                    FastaStatistics.EValue(z, databaseSize), FastaStatistics.BitScore(z, query.Length, piece.Length)));
            }
        }
    }
}
