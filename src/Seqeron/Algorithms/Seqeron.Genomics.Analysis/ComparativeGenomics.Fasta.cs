namespace Seqeron.Genomics.Analysis;

// Native fasta: the DNA search of FASTA36 (search (ii) of Tettelin et al. 2005: ORFs against a genome's DNA).
//
// Derived from FASTA 36.3.8i (github.com/wrpearson/fasta36, tag v36.3.8i_14-Nov-2020), files src/comp_lib9.c (search,
// statistics, selection of the reported alignments), src/compacc2.c (strands, shuffles, sorting), src/nmgetlib.c (long
// library sequences), src/initfa.c (DNA defaults), src/cal_cons2.c / src/c_dispn.c / src/mshowbest.c (-m 8 columns).
// Copyright (c) 1996, 1997, 1998, 1999, 2002, 2014, 2015 by William R. Pearson and The Rector & Visitors of the University of
// Virginia. Licensed under the Apache License, Version 2.0 (http://www.apache.org/licenses/LICENSE-2.0); distributed on an
// "AS IS" BASIS, WITHOUT WARRANTIES OR CONDITIONS OF ANY KIND. Changes from the original: rewritten in C#.
public static partial class ComparativeGenomics
{
    /// <summary>Options of <see cref="SearchDnaFasta"/>; the defaults are those of <c>fasta36</c> for DNA.</summary>
    public sealed record FastaDnaSearchOptions
    {
        /// <summary>
        /// <c>-E</c>: report alignments of library pieces with E() below this. Null (default) is FASTA's DNA default: 2,
        /// with further alignments of a piece looked for down to E() 0.001; a value given explicitly looks for them down to
        /// a tenth of it, as in FASTA.
        /// </summary>
        public double? MaxEValue { get; init; }

        /// <summary>
        /// Seed (1 .. 2^31 - 2) of the shuffles that estimate E() when fewer than 500 results (two per library piece, one
        /// per strand) come back. FASTA seeds them from the clock, so its E() and bit scores differ between runs; here the
        /// seed is fixed and the result reproducible.
        /// </summary>
        public int ShuffleSeed { get; init; } = 1;
    }

    private const int FastaDnaGapOpen = 12, FastaDnaGapExtend = 4;
    private const int FastaDnaMaxQuery = 40000;          // MAXTST
    private const int FastaDnaFirstPiece = 149990;       // MAXLIB - 10 residues of a long library sequence
    private const int FastaDnaOverlap = 150;             // repeated at the start of every further piece
    private const int FastaDnaPieceStep = FastaDnaFirstPiece - FastaDnaOverlap;
    private const int FastaDnaMaxPieces = 30000;         // MAX_STATS / MAX_BEST over two strands
    private const int FastaShuffleBuffer = 250;          // shuff_max / 2 results per worker buffer
    private const int FastaDnaBuffers = 4;               // max_work_buf of fasta36 -T 1
    private const int FastaDnaBufferResidues = 750001;   // aa1b_size of a library buffer
    private const int FastaDnaBufferRoom = 150000;       // maxn: room needed before a sequence is read into a buffer

    private readonly record struct FastaDnaPiece(int Sequence, int Offset, int Length);

    // FASTA's score_count_s: comparisons run and optimized scores. FASTA clears it once, so it accumulates over the queries.
    private sealed class FastaScoreCounts
    {
        public int Scored, Optimized;

        public (int Total, int Optimized) Counts => (Scored, Optimized);

        public void Add(bool compared, bool optimized)
        {
            if (compared) Scored++;
            if (optimized) Optimized++;
        }
    }

    /// <summary>
    /// Searches every query DNA sequence, both strands, against a library of DNA sequences (genes, contigs or whole genomes)
    /// as <c>fasta36 -n -m 8</c> (FASTA 36.3.8i) does: the word heuristic (ktup 6; 3, 2 and 1 for queries below 100, 50 and 21
    /// nt) with joined initial regions and banded
    /// optimization (matrix +5/−4, gap of k residues 12 + 4k), library sequences longer than 149,990 nt read in pieces
    /// overlapping by 150 nt, E() from the statistics of the optimized library scores (from 500 shuffles of the last library
    /// piece when fewer than 500 results come back), and every alignment of the pieces with E() below the limit, including
    /// further non-overlapping ones.
    /// </summary>
    /// <remarks>
    /// Columns follow <c>-m 8</c>: a reverse-strand alignment has <c>QueryStart &gt; QueryEnd</c>; an alignment column with N
    /// against another letter is left out of the alignment length (and counted in the gap column), and T equals U. An
    /// alignment found twice in the overlap of two pieces is reported twice, as by FASTA. Not offered: other matrices or gap
    /// costs, a chosen ktup, <c>-S</c>.
    /// </remarks>
    /// <param name="queries">Query sequences (<see cref="Gene.Sequence"/> = DNA, IUPAC letters, any case).</param>
    /// <param name="library">Library sequences (<see cref="Gene.Sequence"/> = DNA; coordinates, start and end are ignored).</param>
    /// <param name="options">Options; null for the FASTA defaults.</param>
    /// <returns>Alignments query by query, by increasing E() of the library piece and strand, alignments of one piece by
    /// decreasing score.</returns>
    /// <exception cref="ArgumentNullException">A list is null.</exception>
    /// <exception cref="ArgumentException">A sequence is empty or has a letter outside the alphabet, a query is longer than
    /// 40,000 nt, or the library has more than 30,000 pieces.</exception>
    /// <exception cref="ArgumentOutOfRangeException">An option is outside its range.</exception>
    public static IReadOnlyList<SsearchAlignment> SearchDnaFasta(
        IReadOnlyList<Gene> queries,
        IReadOnlyList<Gene> library,
        FastaDnaSearchOptions? options = null)
    {
        ArgumentNullException.ThrowIfNull(queries);
        ArgumentNullException.ThrowIfNull(library);
        options ??= new FastaDnaSearchOptions();
        ArgumentOutOfRangeException.ThrowIfNegativeOrZero(options.ShuffleSeed);
        ArgumentOutOfRangeException.ThrowIfGreaterThan(options.ShuffleSeed, FastaMaxShuffleSeed);
        if (options.MaxEValue is { } limit && !(limit > 0)) throw new ArgumentOutOfRangeException(nameof(options), "MaxEValue must be positive.");

        var subjects = library.Select(s => EncodeFastaDna(s, nameof(library))).ToArray();
        var encodedQueries = queries.Select(q => EncodeFastaDna(q, nameof(queries))).ToArray();
        for (int q = 0; q < queries.Count; q++)
        {
            if (encodedQueries[q].Length > FastaDnaMaxQuery)
                throw new ArgumentException($"Query '{queries[q].Id}' is longer than {FastaDnaMaxQuery} nt.", nameof(queries));
        }

        var pieces = new List<FastaDnaPiece>();
        long letters = 0;
        for (int s = 0; s < subjects.Length; s++)
        {
            int length = subjects[s].Length;
            letters += length;
            pieces.Add(new FastaDnaPiece(s, 0, Math.Min(length, FastaDnaFirstPiece)));
            // A full piece is followed by another one, even by the overlap alone.
            for (int offset = 0; offset + FastaDnaFirstPiece <= length; offset += FastaDnaPieceStep)
            {
                int next = offset + FastaDnaPieceStep;
                pieces.Add(new FastaDnaPiece(s, next, Math.Min(length - next, FastaDnaFirstPiece)));
            }

            if (pieces.Count > FastaDnaMaxPieces)
                throw new ArgumentException($"More than {FastaDnaMaxPieces} library sequences or pieces.", nameof(library));
        }

        var results = new List<SsearchAlignment>();
        if (pieces.Count == 0) return results;

        // The main-thread stream persists over the queries; the worker thread is reseeded for each query.
        var replacement = new FastaRandom(options.ShuffleSeed);
        FastaScoreCounts searched = new(), shuffled = new();
        for (int q = 0; q < encodedQueries.Length; q++)
            SearchDnaQuery(queries[q].Id, encodedQueries[q], library, subjects, pieces, letters, options, replacement, searched,
                shuffled, results);

        return results;
    }

    private static byte[] EncodeFastaDna(Gene gene, string parameter)
    {
        if (string.IsNullOrEmpty(gene.Sequence))
            throw new ArgumentException($"Sequence '{gene.Id}' is empty.", parameter);
        var codes = new byte[gene.Sequence.Length];
        for (int i = 0; i < codes.Length; i++)
        {
            int code = FastaDnaAlphabet.IndexOf(char.ToUpperInvariant(gene.Sequence[i]));
            if (code < 0)
                throw new ArgumentException($"Sequence '{gene.Id}' has '{gene.Sequence[i]}', not a DNA letter.", parameter);
            codes[i] = (byte)(code + 1);
        }

        return codes;
    }

    // gc_nt: the code of the IUPAC complement (SequenceExtensions.GetComplementBase) of every residue code.
    private static readonly byte[] FastaDnaComplement =
    [
        0, .. FastaDnaAlphabet.Select(c => (byte)(FastaDnaAlphabet.IndexOf(SequenceExtensions.GetComplementBase(c)) + 1)),
    ];

    // revcomp()
    private static byte[] ReverseComplementFastaDna(byte[] sequence)
    {
        var reversed = new byte[sequence.Length];
        for (int i = 0; i < sequence.Length; i++) reversed[i] = FastaDnaComplement[sequence[sequence.Length - 1 - i]];
        return reversed;
    }

    private static void SearchDnaQuery(string queryId, byte[] query, IReadOnlyList<Gene> library, byte[][] subjects,
        List<FastaDnaPiece> pieces, long letters, FastaDnaSearchOptions options, FastaRandom replacement,
        FastaScoreCounts searched, FastaScoreCounts shuffled, List<SsearchAlignment> results)
    {
        byte[][] strands = [query, ReverseComplementFastaDna(query)];
        FastaDnaAligner[] aligners =
        [
            new(strands[0], FastaDnaGapOpen, FastaDnaGapExtend),
            new(strands[1], FastaDnaGapOpen, FastaDnaGapExtend),
        ];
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
                var s = aligners[f].Score(residues);
                opt[2 * p + f] = s.Opt;
                searched.Add(s.Compared, s.Optimized);
                if (s.Optimized) best = Math.Max(best ?? s.Opt, s.Opt);
            }

            if (best is { } score) statistics.Add(new FastaScore { Score = score, Length = residues.Length });
        }

        var buffers = FastaSearchBuffers([.. pieces.Select(p => p.Length)], FastaDnaBufferResidues, FastaDnaBufferRoom,
            int.MaxValue);
        FastaStatistics? fit = null;
        if (opt.Length < FastaShuffleCount)
        {
            var random = new FastaRandom(options.ShuffleSeed);
            fit = FitFastaShuffles(Residues(pieces[^1]).Length,
                (n, target) =>
                {
                    random.Shuffle(subjects[pieces[^1].Sequence].AsSpan(pieces[^1].Offset, pieces[^1].Length), target);
                    var s = aligners[n % 2].Score(target.AsSpan(0, pieces[^1].Length));
                    return (s.Opt, s.Compared, s.Optimized);
                },
                query.Length, FastaDnaStatistics, FastaDnaGapOpen, FastaDnaGapExtend, replacement, searched, shuffled,
                buffers.Count);
        }
        else if (statistics.Count > 0)
        {
            fit = FastaStatistics.Fit([.. statistics], query.Length, FastaDnaStatistics, FastaDnaGapOpen, FastaDnaGapExtend,
                false, searched.Counts);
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
        double ZScore(int score, int length) => fit?.ZScore(score, length) ?? 0;
        double Expect(double z, int length) => FastaStatistics.EValue(z, (double)letters / length);
        for (int i = 0; i < opt.Length; i++)
        {
            int length = pieces[i / 2].Length;
            zScores[i] = ZScore(opt[i], length);
            eValues[i] = Expect(zScores[i], length);
        }

        SortAsFasta(order, eValues, zScores);
        double maxEValue = options.MaxEValue ?? 2.0;
        double repeatLimit = options.MaxEValue / 10.0 ?? 0.001; // e_cut_r
        foreach (int i in order)
        {
            if (!(eValues[i] < maxEValue)) break;
            var piece = pieces[i / 2];
            int strand = i % 2;
            int threshold = eValues[i] > repeatLimit
                ? (int)Math.Min(int.MaxValue, opt[i] * 10L)
                : Math.Min(fit?.ScoreForEValue(repeatLimit, piece.Length, pieces.Count) ?? int.MaxValue, opt[i]);
            var alignments = aligners[strand].Align(Residues(piece), threshold);
            for (int h = 0; h < alignments.Count; h++)
            {
                var a = alignments[h];
                double z = h == 0 ? zScores[i] : ZScore(a.Opt, piece.Length);
                results.Add(ToDnaAlignment(queryId, library[piece.Sequence].Id, strands[strand], strand == 1,
                    Residues(piece), piece.Offset, a, h == 0 ? opt[i] : a.Opt, Expect(z, piece.Length),
                    FastaStatistics.BitScore(z, query.Length, piece.Length)));
            }
        }
    }

    // The pieces each library buffer of the search holds: a buffer is closed when there is no room left for another
    // sequence (also after the last one), then come the rest and the empty buffer that ends the search.
    private static List<(int Start, int End)> FastaSearchBuffers(int[] lengths, int residues, int room, int maxSequences)
    {
        var buffers = new List<(int, int)>();
        int start = 0, used = 0;
        for (int p = 0; p < lengths.Length; p++)
        {
            used += lengths[p] + 1;
            if (used + room < residues && p + 1 - start < maxSequences) continue;
            buffers.Add((start, p + 1));
            (start, used) = (p + 1, 0);
        }

        buffers.Add((start, lengths.Length));
        buffers.Add((lengths.Length, lengths.Length));
        return buffers;
    }

    // Results are read as the ring of worker buffers gives them back: buffers reused while more are still being sent come
    // first, the others by their place in the ring, which earlier buffers have advanced. The last buffer is sent after the
    // sending loop (the search) or is the partly filled one (the shuffles).
    private static IEnumerable<int> FastaRingOrder(int buffers, int buffersBefore, int reused) =>
        Enumerable.Range(0, buffers).OrderBy(b => b < reused ? b - buffers : (buffersBefore + b) % FastaDnaBuffers);

    // buf_shuf_seq(): sortbesti() and the de-duplication keep only the last library piece, which is shuffled 501 times per
    // frame / strand (shuffle n is compared with frame n % 2). save_shuf() takes the pairs buffer by buffer: a pair counts
    // once a pair of the same buffer had an optimized score (FASTA does not clear that flag), and its score is the best since
    // the last pair that counted.
    private static FastaStatistics FitFastaShuffles(int length,
        Func<int, byte[], (int Score, bool Compared, bool Optimized)> shuffleAndScore, int queryLength,
        FastaStatisticsMatrix matrix, int gapOpen, int gapExtend, FastaRandom replacement, FastaScoreCounts searched,
        FastaScoreCounts counts, int buffersBefore)
    {
        var target = new byte[length + 2]; // shuffle3 writes past the end
        int entries = 2 * (FastaShuffleCount + 1);
        var scores = new int[entries];
        var valid = new bool[entries];
        for (int n = 0; n < entries; n++)
        {
            var s = shuffleAndScore(n, target);
            scores[n] = s.Score;
            valid[n] = s.Optimized;
            counts.Add(s.Compared, s.Optimized);
        }

        var data = new List<FastaScore>(FastaShuffleCount);
        int seen = 0;
        int sent = (entries + FastaShuffleBuffer - 1) / FastaShuffleBuffer;
        foreach (int b in FastaRingOrder(sent, buffersBefore, Math.Max(0, sent - FastaDnaBuffers)))
        {
            int start = b * FastaShuffleBuffer;
            int end = Math.Min(start + FastaShuffleBuffer, entries);
            int best = -FastaBigNumber;
            bool counted = false;
            for (int n = start; n < end; n++)
            {
                best = Math.Max(best, scores[n]);
                counted |= valid[n];
                if (n % 2 == 0 || !counted) continue;
                var score = new FastaScore { Score = best, Length = length };
                if (data.Count < FastaShuffleCount)
                {
                    data.Add(score);
                    seen = data.Count - 1;
                }
                else
                {
                    int at = replacement.Next(++seen);
                    if (at < FastaShuffleCount) data[at] = score;
                }

                best = -FastaBigNumber;
            }
        }

        return FastaStatistics.Fit([.. data], queryLength, matrix, gapOpen, gapExtend, true, counts.Counts, searched.Counts);
    }

    private static SsearchAlignment ToDnaAlignment(string queryId, string subjectId, byte[] query, bool reverse,
        ReadOnlySpan<byte> subject, int offset, FastaDnaAlignment a, int score, double eValue, double bitScore)
    {
        const byte t = 4, u = 5, n = 16;
        int i = a.QueryStart, j = a.SubjectStart, columns = 0, identical = 0, mismatched = 0, gaps = 0;
        foreach (int op in a.Script)
        {
            if (op == 0)
            {
                byte x = query[i++], y = subject[j++];
                columns++;
                if (x == y || (x == t && y == u) || (x == u && y == t))
                {
                    identical++;
                }
                else
                {
                    mismatched++;
                    if (x == n || y == n) gaps++; // align_type() counts them as gaps too
                }
            }
            else if (op > 0)
            {
                j += op;
                columns += op;
                gaps += op;
            }
            else
            {
                i -= op;
                columns -= op;
                gaps -= op;
            }
        }

        int length = columns - gaps;
        double percent = FastaPercentIdentity(identical, length);
        int n0 = query.Length;
        int queryStart = reverse ? n0 - a.QueryStart : a.QueryStart + 1;
        int queryEnd = reverse ? n0 - a.QueryEnd + 1 : a.QueryEnd;
        return new SsearchAlignment(queryId, subjectId, percent, length, mismatched, gaps, queryStart, queryEnd,
            offset + a.SubjectStart + 1, offset + a.SubjectEnd, score, eValue, bitScore);
    }
}
