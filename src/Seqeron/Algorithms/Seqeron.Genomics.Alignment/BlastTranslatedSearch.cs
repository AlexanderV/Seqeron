using Seqeron.Genomics.Core;
using Seqeron.Genomics.Infrastructure;

namespace Seqeron.Genomics.Alignment;

/// <summary>
/// A BLAST+ <c>tblastn -task tblastn-fast -subject</c> search of protein queries against nucleotide subjects: word size 5 on
/// the compressed alphabet, two-hit ungapped and gapped X-drop extension (<see cref="BlastProteinExtension"/>) of the six
/// translated frames, HSP sum statistics (<see cref="BlastSumStatistics"/>) and Spouge E-values with an effective database
/// length (<c>-dbsize</c>), without composition-based statistics and without SEG (<c>-comp_based_stats 0 -seg no</c>).
/// </summary>
public static class BlastTranslatedSearch
{
    /// <summary>Settings of a search. Word size 5 is fixed; <c>amrfinder</c> runs <c>-threshold 100 -window_size 15 -dbsize 10000</c>.</summary>
    public sealed record Options
    {
        /// <summary><c>-evalue</c> (default 10).</summary>
        public double MaxEValue { get; init; } = 10.0;

        /// <summary><c>-threshold</c>: neighbourhood word score over the compressed alphabet (default 19.3).</summary>
        public double Threshold { get; init; } = BlastCompressedWords.DefaultThreshold;

        /// <summary><c>-window_size</c>: two-hit window (default 40).</summary>
        public int TwoHitWindow { get; init; } = 40;

        /// <summary><c>-dbsize</c>: nucleotide database length of the statistics (required to be positive).</summary>
        public long EffectiveDatabaseLength { get; init; } = 10000;

        /// <summary><c>-max_target_seqs</c>: largest number of subjects reported per query (default 500).</summary>
        public int MaxTargetSequences { get; init; } = 500;

        /// <summary><c>-db_gencode</c> (default 1).</summary>
        public int GeneticCodeTable { get; init; } = 1;

        /// <summary>
        /// <c>-word_size</c>: 5 (default) is <c>-task tblastn-fast</c>, the compressed alphabet; 3 is <c>-task tblastn</c>, the BLOSUM62
        /// neighbourhood words of <see cref="Threshold"/> (an integer score, as <c>-threshold 100</c>).
        /// </summary>
        public int WordSize { get; init; } = BlastCompressedWords.WordSize;

        /// <summary><c>-gapextend</c> (default 1, with gap existence 11; StxTyper runs 2). Must be a BLOSUM62 row of the NCBI tables.</summary>
        public int GapExtend { get; init; } = ProteinAligner.DefaultGapExtend;
    }

    /// <summary>One HSP. Query coordinates are 0-based inclusive; nucleotide coordinates are 1-based inclusive on the given
    /// strand, with <paramref name="SubjectStart"/> &gt; <paramref name="SubjectEnd"/> on the minus strand, as BLAST+ writes them.</summary>
    public sealed record Hit(int QueryIndex, int SubjectIndex, int Frame, int Score, double BitScore, double EValue,
        int QueryStart, int QueryEnd, int SubjectStart, int SubjectEnd, string AlignedQuery, string AlignedSubject);

    private const int FrameCount = 6;

    /// <summary>Searches every query against every subject.</summary>
    /// <returns>Hits grouped by query, then by subject.</returns>
    /// <exception cref="ArgumentNullException">If <paramref name="queries"/> or <paramref name="subjects"/> is null.</exception>
    /// <exception cref="ArgumentException">If a subject is not a nucleotide sequence.</exception>
    /// <exception cref="ArgumentOutOfRangeException">If a setting is out of range.</exception>
    public static IReadOnlyList<Hit> Search(IReadOnlyList<string> queries, IReadOnlyList<string> subjects, Options? options = null)
    {
        ArgumentNullException.ThrowIfNull(queries);
        ArgumentNullException.ThrowIfNull(subjects);
        options ??= new Options();
        Validate(options);
        var code = GeneticCode.GetByTableNumberOrThrow(options.GeneticCodeTable, nameof(options));

        // one inverted lookup for all queries
        var queryText = new string[queries.Count];
        var lookup = new Dictionary<int, List<(int Query, int Offset)>>();
        long totalLength = 0;
        bool compressed = options.WordSize == BlastCompressedWords.WordSize;
        for (int i = 0; i < queries.Count; i++)
        {
            string query = SequenceCase.ToUpperAscii(queries[i] ?? string.Empty);
            queryText[i] = query;
            totalLength += query.Length;
            if (!compressed)
            {
                AddNeighbourhoodWords(query, i, (int)options.Threshold, lookup);
                continue;
            }

            byte[] codes = BlastCompositionAdjustment.Encode(query);
            for (int j = 0; j + BlastCompressedWords.WordSize <= query.Length; j++)
            {
                (int, int) entry = (i, j);
                BlastCompressedWords.ForEachWord(query, codes, j, options.Threshold, word =>
                {
                    if (!lookup.TryGetValue(word, out var list))
                        lookup[word] = list = [];
                    list.Add(entry);
                });
            }
        }

        var found = new Dictionary<int, List<(double EValue, int Score, int Subject, List<Hit> Hits)>>();
        if (queries.Count > 0)
        {
            int averageQueryLength = (int)(totalLength / queries.Count);
            var karlin = new BlastUngappedKarlin.Block?[queries.Count];
            for (int s = 0; s < subjects.Count; s++)
                SearchSubject(queryText, subjects[s] ?? string.Empty, s, code, lookup, averageQueryLength, karlin, options, found);
        }

        var result = new List<Hit>();
        foreach (int query in found.Keys.Order())
        {
            var list = found[query];
            list.Sort((x, y) =>
            {
                int c = x.EValue < 1e-180 && y.EValue < 1e-180 ? 0 : x.EValue.CompareTo(y.EValue);
                if (c != 0) return c;
                c = y.Score.CompareTo(x.Score);
                return c != 0 ? c : y.Subject.CompareTo(x.Subject);
            });
            result.AddRange(list.Take(options.MaxTargetSequences).SelectMany(e => e.Hits));
        }

        return result;
    }

    private static void SearchSubject(string[] queries, string subject, int subjectIndex, GeneticCode code,
        Dictionary<int, List<(int Query, int Offset)>> lookup, int averageQueryLength, BlastUngappedKarlin.Block?[] karlin,
        Options options, Dictionary<int, List<(double, int, int, List<Hit>)>> found)
    {
        int length = subject.Length;
        if (length < 3)
            return;
        // ambiguity codes of BLAST translations are X
        var frames = Translator.TranslateSixFrames(subject, code)
            .OrderBy(f => f.Key > 0 ? f.Key : 3 - f.Key)
            .Select(f => (Frame: f.Key, Protein: f.Value.Sequence.Replace('B', 'X').Replace('Z', 'X').Replace('J', 'X')))
            .ToArray();

        var wordHits = new SortedDictionary<int, List<(int S, int Q)>[]>();
        for (int f = 0; f < frames.Length; f++)
        {
            var subjectWords = options.WordSize == BlastCompressedWords.WordSize
                ? BlastCompressedWords.SubjectWords(frames[f].Protein)
                : NeighbourhoodSubjectWords(frames[f].Protein);
            foreach (var (s, word) in subjectWords)
            {
                if (!lookup.TryGetValue(word, out var entries))
                    continue;
                foreach (var (query, offset) in entries)
                {
                    if (!wordHits.TryGetValue(query, out var perFrame))
                        wordHits[query] = perFrame = new List<(int, int)>[FrameCount];
                    (perFrame[f] ??= []).Add((s, offset));
                }
            }
        }

        var gapped = BlastStatistics.GetBlosum62GappedParameters(ProteinAligner.DefaultGapOpen, options.GapExtend);
        var spouge = BlastStatistics.GetBlosum62SpougeParameters(ProteinAligner.DefaultGapOpen, options.GapExtend);
        long databaseLength = Math.Max(options.EffectiveDatabaseLength / BlastProteinExtension.CodonLength, 1);
        double decay = BlastSumStatistics.GapDecayDivisor(BlastSumStatistics.GapDecayRateGapped, 1);

        foreach (var (queryIndex, perFrame) in wordHits)
        {
            string query = queries[queryIndex];
            int m = query.Length;
            var block = karlin[queryIndex] ??= BlastUngappedKarlin.Compute(query);
            // BLAST_OneSubjectUpdateParameters: the cut-offs of this subject (nucleotide length), sum statistics on
            var parameters = BlastProteinExtension.ComputeParametersForSubjectLength(m, length, databaseLength, options.MaxEValue,
                sumStatistics: false, block, gapExtend: options.GapExtend);
            double linkSpace = (double)Math.Min(averageQueryLength, length) * length;
            int linkCutoff = (int)Math.Ceiling(Math.Log(gapped.K * linkSpace / decay) / gapped.Lambda);
            parameters = parameters with { GappedCutoff = Math.Min(Math.Max(linkCutoff, 1), parameters.GappedCutoff) };

            var preliminary = new List<BlastProteinExtension.Hsp>();
            for (int f = 0; f < frames.Length; f++)
            {
                if (perFrame[f] is { } hits)
                {
                    preliminary.AddRange(BlastProteinExtension.PreliminaryFrame(query, frames[f].Protein, frames[f].Frame, hits,
                        options.TwoHitWindow, parameters, options.WordSize));
                }
            }

            if (preliminary.Count == 0)
                continue;

            int lengthAdjustment = BlastStatistics.ComputeLengthAdjustment(gapped, m, databaseLength, 1);
            long searchSpace = (long)Math.Max(m - lengthAdjustment, 1) * Math.Max(databaseLength - lengthAdjustment, 1);
            double[] Link(List<BlastProteinExtension.Hsp> hsps, int statLength)
            {
                var linkable = hsps.Select(h => new BlastSumStatistics.LinkableHsp(h.QStart, h.QEnd, h.SStart, h.SEnd, h.Score, h.Frame,
                    BlastStatistics.SpougeEValue(h.Score, spouge, m, Math.Max(statLength / 3, 1), databaseLength) / decay)).ToList();
                return [.. BlastSumStatistics.LinkUnevenGap(linkable, gapped.Lambda, Math.Log(gapped.K), m, statLength,
                    lengthAdjustment, searchSpace).Select(l => l.EValue)];
            }

            double[] eValues = Link(preliminary, length);
            var survivors = preliminary.Where((_, i) => eValues[i] <= options.MaxEValue).ToList();
            if (survivors.Count == 0)
                continue;
            var traced = BlastProteinExtension.Traceback(query, survivors, parameters);
            if (traced.Count == 0)
                continue;
            // the traceback's stat_length is the translated frame length of the last HSP processed
            var last = traced.OrderByDescending(h => h.Score).ThenBy(h => h.SStart).ThenByDescending(h => h.SEnd)
                .ThenBy(h => h.QStart).ThenByDescending(h => h.QEnd).Last();
            double[] final = Link(traced, last.Subject.Length);

            var reported = new List<Hit>();
            for (int i = 0; i < traced.Count; i++)
            {
                if (final[i] > options.MaxEValue)
                    continue;
                var h = traced[i];
                int offset = Math.Abs(h.Frame) - 1;
                int start = h.Frame > 0 ? offset + 3 * h.SStart + 1 : length - offset - 3 * h.SStart;
                int end = h.Frame > 0 ? offset + 3 * h.SEnd : length - offset - 3 * h.SEnd + 1;
                string protein = frames.First(f => f.Frame == h.Frame).Protein;
                var (alignedQuery, alignedSubject) = BlastProteinSearch.AlignedRows(query, protein, h);
                reported.Add(new Hit(queryIndex, subjectIndex, h.Frame, h.Score, BlastStatistics.BitScore(h.Score, gapped), final[i],
                    h.QStart, h.QEnd - 1, start, end, alignedQuery, alignedSubject));
            }

            if (reported.Count == 0)
                continue;
            reported = [.. reported.OrderByDescending(h => h.Score)];
            if (!found.TryGetValue(queryIndex, out var list))
                found[queryIndex] = list = [];
            list.Add((reported.Min(h => h.EValue), reported.Max(h => h.Score), subjectIndex, reported));
        }
    }

    // blast_aalookup.c with word size 3: the BLOSUM62 words scoring at least the threshold against a query word point to its offset
    private static void AddNeighbourhoodWords(string query, int queryIndex, int threshold, Dictionary<int, List<(int Query, int Offset)>> lookup)
    {
        var index = BlastProteinSearch.Database.BuildLookup(query, new bool[query.Length], threshold);
        for (int word = 0; word < index.Length; word++)
        {
            if (index[word] is not { } offsets)
                continue;
            if (!lookup.TryGetValue(word, out var list))
                lookup[word] = list = [];
            foreach (int offset in offsets)
                list.Add((queryIndex, offset));
        }
    }

    private static IEnumerable<(int S, int Word)> NeighbourhoodSubjectWords(string protein)
    {
        int letters = ProteinAligner.Labels.Length;
        byte[] s = BlastProteinExtension.Codes(protein);
        for (int j = 0; j + BlastProteinExtension.WordSize <= s.Length; j++)
            yield return (j, (s[j] * letters + s[j + 1]) * letters + s[j + 2]);
    }

    private static void Validate(Options options)
    {
        if (options.WordSize != BlastCompressedWords.WordSize && options.WordSize != BlastProteinExtension.WordSize)
            throw new ArgumentOutOfRangeException(nameof(options), options.WordSize, "The word size must be 3 or 5.");
        if (options.GapExtend is not (1 or 2))
            throw new ArgumentOutOfRangeException(nameof(options), options.GapExtend, "The gap extension must be 1 or 2 (gap existence 11).");
        if (!(options.MaxEValue > 0))
            throw new ArgumentOutOfRangeException(nameof(options), options.MaxEValue, "The E-value threshold must be positive.");
        if (!(options.Threshold > 0))
            throw new ArgumentOutOfRangeException(nameof(options), options.Threshold, "The threshold must be positive.");
        if (options.TwoHitWindow < options.WordSize)
            throw new ArgumentOutOfRangeException(nameof(options), options.TwoHitWindow, "The two-hit window must hold a word.");
        if (options.EffectiveDatabaseLength < 1)
            throw new ArgumentOutOfRangeException(nameof(options), options.EffectiveDatabaseLength, "The database length must be positive.");
        if (options.MaxTargetSequences < 1)
            throw new ArgumentOutOfRangeException(nameof(options), options.MaxTargetSequences, "At least one target is needed.");
    }
}
