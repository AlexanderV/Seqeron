using System.Globalization;

namespace Seqeron.Genomics.Analysis;

// Native ssearch: the Smith-Waterman protein database search of FASTA36 (search (i) of Tettelin et al. 2005).
//
// Derived from FASTA 36.3.8i (github.com/wrpearson/fasta36, tag v36.3.8i_14-Nov-2020), files src/comp_lib9.c (search,
// statistics, selection of the reported alignments), src/compacc2.c (shuffles, sorting), src/scaleswn.c (scale_scores),
// src/cal_cons.c / src/mshowbest.c (-m 8 columns).
// Copyright (c) 1996, 1997, 1998, 1999, 2002, 2014, 2015 by William R. Pearson and The Rector & Visitors of the University of
// Virginia. Licensed under the Apache License, Version 2.0 (http://www.apache.org/licenses/LICENSE-2.0); distributed on an
// "AS IS" BASIS, WITHOUT WARRANTIES OR CONDITIONS OF ANY KIND. Changes from the original: rewritten in C#.
public static partial class ComparativeGenomics
{
    /// <summary>Options of <see cref="SearchProteinsSsearch"/>; the defaults are those of <c>ssearch36</c>.</summary>
    public sealed record SsearchOptions
    {
        /// <summary>Gap opening cost (<c>-f -10</c>), 0 .. 32,767; a gap of k residues costs <c>GapOpen + k * GapExtend</c>.
        /// The upper limit is the range of FASTA's 16-bit Smith-Waterman scores (<c>ssearch36</c> reads any int, but its
        /// SSE2 kernels truncate gap costs to 8 and 16 bits) and keeps this port's 32-bit arithmetic exact.</summary>
        public int GapOpen { get; init; } = 10;

        /// <summary>Gap extension cost (<c>-g -2</c>), 1 .. 32,767.</summary>
        public int GapExtend { get; init; } = 2;

        /// <summary>Report library sequences with E() below this (<c>-E</c>, default 10). Further alignments of one
        /// sequence are looked for down to a tenth of it, as in FASTA.</summary>
        public double MaxEValue { get; init; } = 10.0;

        /// <summary>
        /// Seed (1 .. 2^31 - 2) of the shuffles that estimate E() for a library of fewer than 500 sequences. FASTA seeds them
        /// from the clock (an odd number up to 65535), so its E() and bit scores differ between runs; here the seed is fixed
        /// and the result reproducible. Libraries of 500 sequences or more do not use it.
        /// </summary>
        public int ShuffleSeed { get; init; } = 1;
    }

    /// <summary>One alignment of <see cref="SearchProteinsSsearch"/> or <see cref="SearchDnaFasta"/>, with the columns of
    /// FASTA's <c>-m 8</c>.</summary>
    /// <param name="QueryId">Query id.</param>
    /// <param name="SubjectId">Library sequence id.</param>
    /// <param name="PercentIdentity">100 * identical residue pairs / <paramref name="AlignmentLength"/> (single precision,
    /// as FASTA); -100 for the empty alignment FASTA lists for a reported sequence with score 0.</param>
    /// <param name="AlignmentLength">Aligned residue pairs (gap columns not counted, as FASTA's <c>-m 8</c>).</param>
    /// <param name="Mismatches">Aligned pairs that are not identical.</param>
    /// <param name="GapResidues">Residues aligned to a gap (FASTA's "gap open" column counts these).</param>
    /// <param name="QueryStart">1-based first query residue.</param>
    /// <param name="QueryEnd">1-based last query residue.</param>
    /// <param name="SubjectStart">1-based first library residue.</param>
    /// <param name="SubjectEnd">1-based last library residue.</param>
    /// <param name="Score">Smith-Waterman score (<see cref="SearchDnaFasta"/>: FASTA's banded <c>opt</c> score).</param>
    /// <param name="EValue">E() for this library.</param>
    /// <param name="BitScore">Bit score.</param>
    public readonly record struct SsearchAlignment(
        string QueryId,
        string SubjectId,
        double PercentIdentity,
        int AlignmentLength,
        int Mismatches,
        int GapResidues,
        int QueryStart,
        int QueryEnd,
        int SubjectStart,
        int SubjectEnd,
        int Score,
        double EValue,
        double BitScore)
    {
        /// <summary>The line <c>ssearch36 -m 8</c> prints for this alignment.</summary>
        public string ToTabularLine() => string.Create(CultureInfo.InvariantCulture,
            $"{QueryId}\t{SubjectId}\t{PercentIdentity:F2}\t{AlignmentLength}\t{Mismatches}\t{GapResidues}\t{QueryStart}\t{QueryEnd}\t{SubjectStart}\t{SubjectEnd}\t{FormatGeneral2(EValue)}\t{FormatBitScore(BitScore)}");

        /// <summary>The same alignment as input of the Tettelin conservation rule, with the printed percent identity
        /// (two decimals), so the rule gives the result it gives on <c>-m 8</c> output.</summary>
        public FastaAlignment ToFastaAlignment() => new(QueryId, SubjectId,
            double.Parse(PercentIdentity.ToString("F2", CultureInfo.InvariantCulture), CultureInfo.InvariantCulture),
            QueryStart, QueryEnd, EValue, BitScore);
    }

    private const int FastaShuffleCount = 500;          // MAX_RSTATS
    private const int FastaMaxGapCost = short.MaxValue;
    private const int FastaMaxShuffleSeed = int.MaxValue - 1; // the generator's modulus 2^31 - 1 is a fixed point
    private const int FastaSsearchMaxQuery = 40000;     // MAXTST
    private const int FastaMaxLibrarySequences = 60000; // MAX_STATS / MAX_BEST

    /// <summary>
    /// Searches every query protein against the library of subject proteins as <c>ssearch36 -m 8</c> (FASTA 36.3.8i) does:
    /// Smith-Waterman with BLOSUM50 and gap cost 10 + 2k, E() from the length-regression statistics of the library scores
    /// (500 sequences or more) or from 500 shuffles (fewer), and every alignment of the sequences with E() below the limit,
    /// including further non-overlapping alignments of a sequence.
    /// </summary>
    /// <remarks>
    /// As in FASTA 36.3.8i, the shuffles of a small library are all made from its <em>last</em> sequence, so E() and bit
    /// scores then depend on the library order and on <see cref="SsearchOptions.ShuffleSeed"/>. Not offered: other scoring
    /// matrices, low-complexity filtering (<c>-S</c>), and libraries above 60,000 sequences (FASTA then estimates from a
    /// random sample). The search is the protein search, <c>ssearch36 -p</c>: without <c>-p</c>, <c>ssearch36</c> takes a
    /// first query of more than 20 residues with over 85 % of the letters A C G T U N (poly-alanine, say) for DNA and also
    /// reports its reverse strand.
    /// </remarks>
    /// <param name="queries">Query proteins (<see cref="Gene.Sequence"/> = amino acids, FASTA alphabet, any case).</param>
    /// <param name="subjects">Library proteins.</param>
    /// <param name="options">Options; null for the FASTA defaults.</param>
    /// <returns>Alignments query by query, sequences by increasing E(), alignments of one sequence by decreasing score.</returns>
    /// <exception cref="ArgumentNullException">A list is null.</exception>
    /// <exception cref="ArgumentException">A sequence is empty or has a character outside the alphabet, a query is longer
    /// than 40,000 residues (where FASTA truncates it), or the library has more than 60,000 sequences.</exception>
    /// <exception cref="ArgumentOutOfRangeException">An option is outside its range.</exception>
    /// <exception cref="NotSupportedException">The library scores cannot be fitted (degenerate statistics) and FASTA has no
    /// tabulated statistical parameters for the chosen gap costs to fall back on.</exception>
    public static IReadOnlyList<SsearchAlignment> SearchProteinsSsearch(
        IReadOnlyList<Gene> queries,
        IReadOnlyList<Gene> subjects,
        SsearchOptions? options = null)
    {
        ArgumentNullException.ThrowIfNull(queries);
        ArgumentNullException.ThrowIfNull(subjects);
        options ??= new SsearchOptions();
        ArgumentOutOfRangeException.ThrowIfNegative(options.GapOpen);
        ArgumentOutOfRangeException.ThrowIfGreaterThan(options.GapOpen, FastaMaxGapCost);
        ArgumentOutOfRangeException.ThrowIfNegativeOrZero(options.GapExtend);
        ArgumentOutOfRangeException.ThrowIfGreaterThan(options.GapExtend, FastaMaxGapCost);
        ArgumentOutOfRangeException.ThrowIfNegativeOrZero(options.ShuffleSeed);
        ArgumentOutOfRangeException.ThrowIfGreaterThan(options.ShuffleSeed, FastaMaxShuffleSeed);
        if (!(options.MaxEValue > 0)) throw new ArgumentOutOfRangeException(nameof(options), "MaxEValue must be positive.");
        if (subjects.Count > FastaMaxLibrarySequences)
            throw new ArgumentException($"More than {FastaMaxLibrarySequences} library sequences.", nameof(subjects));

        static byte[] Encode(Gene gene, string parameter)
        {
            if (string.IsNullOrEmpty(gene.Sequence))
                throw new ArgumentException($"Gene '{gene.Id}' has no sequence.", parameter);
            return EncodeFastaProtein(gene.Sequence, gene.Id, parameter);
        }

        var library = subjects.Select(s => Encode(s, nameof(subjects))).ToArray();
        var encodedQueries = queries.Select(q => Encode(q, nameof(queries))).ToArray();
        for (int q = 0; q < queries.Count; q++)
        {
            if (encodedQueries[q].Length > FastaSsearchMaxQuery)
                throw new ArgumentException($"Query '{queries[q].Id}' is longer than {FastaSsearchMaxQuery} residues.", nameof(queries));
        }

        var results = new List<SsearchAlignment>();
        if (library.Length == 0) return results;

        // FASTA's main-thread stream persists over the queries; the worker thread is restarted (reseeded) for each query.
        var replacement = new FastaRandom(options.ShuffleSeed);
        for (int q = 0; q < encodedQueries.Length; q++)
        {
            var query = encodedQueries[q];
            var aligner = new FastaLocalAligner(query, FastaBlosum50, options.GapOpen, options.GapExtend);
            var scores = new int[library.Length];
            for (int i = 0; i < library.Length; i++) scores[i] = aligner.Score(library[i], out _, out _);

            var statistics = FitSsearchStatistics(aligner, query.Length, library, scores, replacement, options);

            var order = new int[library.Length];
            var zScores = new double[library.Length];
            var eValues = new double[library.Length];
            for (int i = 0; i < library.Length; i++)
            {
                order[i] = i;
                zScores[i] = statistics.ZScore(scores[i], library[i].Length);
                eValues[i] = FastaStatistics.EValue(zScores[i], library.Length);
            }

            SortAsFasta(order, eValues, zScores);
            foreach (int i in order)
            {
                if (!(eValues[i] < options.MaxEValue)) break;
                if (scores[i] <= 0)
                {
                    // No residue pair scores above zero: FASTA still lists the sequence, with an empty alignment.
                    results.Add(ToSsearchAlignment(queries[q].Id, subjects[i].Id, query, library[i], EmptyAlignment(),
                        0, eValues[i], FastaStatistics.BitScore(zScores[i], query.Length, library[i].Length)));
                    continue;
                }

                double repeatLimit = options.MaxEValue / 10.0;
                int threshold = eValues[i] > repeatLimit
                    ? scores[i] * 10
                    : Math.Min(statistics.ScoreForEValue(repeatLimit, library[i].Length, library.Length), scores[i]);
                var alignments = aligner.Align(library[i], threshold);
                for (int h = 0; h < alignments.Count; h++)
                {
                    var a = alignments[h];
                    double z = h == 0 ? zScores[i] : statistics.ZScore(a.Score, library[i].Length);
                    results.Add(ToSsearchAlignment(queries[q].Id, subjects[i].Id, query, library[i], a,
                        h == 0 ? scores[i] : a.Score,
                        FastaStatistics.EValue(z, library.Length),
                        FastaStatistics.BitScore(z, query.Length, library[i].Length)));
                }
            }
        }

        return results;
    }

    private static FastaStatistics FitSsearchStatistics(FastaLocalAligner aligner, int queryLength, byte[][] library,
        int[] scores, FastaRandom replacement, SsearchOptions options)
    {
        FastaScore[] data;
        bool shuffled = library.Length < FastaShuffleCount;
        if (!shuffled)
        {
            data = new FastaScore[library.Length];
            for (int i = 0; i < data.Length; i++) data[i] = new FastaScore { Score = scores[i], Length = library[i].Length };
        }
        else
        {
            // buf_shuf_seq(): 501 shuffles, all of the last library sequence (sortbesti() sorts the sequence indices in
            // decreasing order and the following de-duplication then keeps only the first). save_shuf() receives them with
            // the last buffer (the 501st shuffle) first (one worker thread, -T 1), keeps 500 and lets the 501st it receives
            // (the 500th shuffle) replace a random one.
            var source = library[^1];
            var target = new byte[source.Length];
            var random = new FastaRandom(options.ShuffleSeed);
            var shuffledScores = new int[FastaShuffleCount + 1];
            for (int n = 0; n < shuffledScores.Length; n++)
            {
                random.Shuffle(source, target);
                shuffledScores[n] = aligner.Score(target, out _, out _);
            }

            data = new FastaScore[FastaShuffleCount];
            data[0] = new FastaScore { Score = shuffledScores[FastaShuffleCount], Length = source.Length };
            for (int n = 1; n < data.Length; n++)
                data[n] = new FastaScore { Score = shuffledScores[n - 1], Length = source.Length };
            data[replacement.Next(FastaShuffleCount)].Score = shuffledScores[FastaShuffleCount - 1];
        }

        return FastaStatistics.Fit(data, queryLength, FastaBlosum50Statistics, options.GapOpen, options.GapExtend, shuffled);
    }

    private static FastaLocalAlignment EmptyAlignment() => new();

    // sortbeste(): shell sort by E(); the sequences with E() = 0 are then ordered by z-score.
    private static void SortAsFasta(int[] order, double[] eValues, double[] zScores)
    {
        ReadOnlySpan<int> gaps = [198768, 86961, 33936, 13776, 4592, 1968, 861, 336, 112, 48, 21, 7, 3, 1];

        static void Shell(Span<int> items, ReadOnlySpan<int> gaps, double[] key, bool descending)
        {
            foreach (int gap in gaps)
            {
                for (int i = gap; i < items.Length; i++)
                {
                    int item = items[i], j = i;
                    double v = key[item];
                    while (j >= gap && (descending ? key[items[j - gap]] < v : key[items[j - gap]] > v))
                    {
                        items[j] = items[j - gap];
                        j -= gap;
                    }

                    items[j] = item;
                }
            }
        }

        Shell(order, gaps, eValues, false);
        int zero = 0;
        while (zero < order.Length && eValues[order[zero]] <= 2.0 * 2.2250738585072014e-308) zero++;
        if (zero > 1) Shell(order.AsSpan(0, zero), gaps, zScores, true);
    }

    private static SsearchAlignment ToSsearchAlignment(string queryId, string subjectId, byte[] query, byte[] subject,
        FastaLocalAlignment a, int score, double eValue, double bitScore)
    {
        int i = a.QueryStart, j = a.SubjectStart, pairs = 0, identical = 0, gaps = 0;
        foreach (char op in a.Operations)
        {
            if (op == 'M')
            {
                pairs++;
                if (IsFastaIdentity(query[i++], subject[j++])) identical++;
            }
            else
            {
                gaps++;
                if (op == 'I') j++;
                else i++;
            }
        }

        double percent = FastaPercentIdentity(identical, pairs);
        return new SsearchAlignment(queryId, subjectId, percent, pairs, pairs - identical, gaps,
            a.QueryStart + 1, a.QueryEnd, a.SubjectStart + 1, a.SubjectEnd, score, eValue, bitScore);
    }

    // calc_fpercent_id(): single-precision arithmetic (it decides the second decimal of ties); -100 without aligned pairs.
    private static double FastaPercentIdentity(int identical, int length) =>
        length == 0 ? -100.0 : 100f * ((float)identical / length);

    // FASTA 36.3.8i also counts U against * as an identity (observed on ssearch36 for every pair of B Z X J O U * and
    // residues; the two are the only unequal letters it does so for).
    private static bool IsFastaIdentity(byte a, byte b)
    {
        int u = FastaProteinAlphabet.IndexOf('U'), stop = FastaProteinAlphabet.IndexOf('*');
        return a == b || (a == u && b == stop) || (a == stop && b == u);
    }

    // C's "%.2g".
    // printf("%.1f"): the statistics of degenerate score sets give infinite bit scores (FASTA prints inf / -inf).
    private static string FormatBitScore(double value)
    {
        if (double.IsPositiveInfinity(value)) return "inf";
        if (double.IsNegativeInfinity(value)) return "-inf";
        return value.ToString("F1", System.Globalization.CultureInfo.InvariantCulture);
    }

    // C's printf rounds the exact binary value, a tie to the even digit (325 -> 3.2e+02, 0.0225 -> 0.022); .NET's custom
    // and "E" formats do not, so the two significant digits are rounded here from the exact expansion.
    private static string FormatGeneral2(double value)
    {
        if (value == 0) return "0";
        if (!double.IsFinite(value)) return value.ToString(CultureInfo.InvariantCulture);
        string exact = Math.Abs(value).ToString("E40", CultureInfo.InvariantCulture); // d.ddd...E+xxx
        int e = exact.IndexOf('E');
        int exponent = int.Parse(exact.AsSpan(e + 1), NumberStyles.AllowLeadingSign, CultureInfo.InvariantCulture);
        int digits = (exact[0] - '0') * 10 + (exact[2] - '0');
        var rest = exact.AsSpan(3, e - 3);
        if (rest[0] > '5' || (rest[0] == '5' && (rest[1..].ContainsAnyExcept('0') || digits % 2 == 1))) digits++;
        if (digits == 100) (digits, exponent) = (10, exponent + 1);

        string sign = value < 0 ? "-" : "";
        string two = digits.ToString(CultureInfo.InvariantCulture);
        if (exponent is < -4 or >= 2)
        {
            string mantissa = two[1] == '0' ? two[..1] : $"{two[0]}.{two[1]}";
            return $"{sign}{mantissa}e{(exponent < 0 ? '-' : '+')}{Math.Abs(exponent).ToString("00", CultureInfo.InvariantCulture)}";
        }

        string fixedPoint = exponent switch
        {
            1 => two,
            0 => $"{two[0]}.{two[1]}",
            _ => "0." + new string('0', -exponent - 1) + two,
        };
        return sign + (fixedPoint.Contains('.') ? fixedPoint.TrimEnd('0').TrimEnd('.') : fixedPoint);
    }
}
