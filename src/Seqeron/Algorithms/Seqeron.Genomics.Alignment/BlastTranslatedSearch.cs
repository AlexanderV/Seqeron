using Seqeron.Genomics.Core;
using Seqeron.Genomics.Infrastructure;

namespace Seqeron.Genomics.Alignment;

/// <summary>
/// A BLAST+ <c>tblastn -subject</c> search of protein queries against nucleotide subjects, by default with
/// <c>-word_size 5</c> (the compressed alphabet of the <c>tblastn-fast</c> task): two-hit ungapped and gapped X-drop extension (<see cref="BlastProteinExtension"/>) of the six
/// translated frames, HSP sum statistics (<see cref="BlastSumStatistics"/>) and Spouge E-values with an effective database
/// length (<c>-dbsize</c>), without composition-based statistics and without SEG (<c>-comp_based_stats 0 -seg no</c>).
/// As the program does, the search treats the subjects as one database: the word and linking cut-offs are taken once, from the
/// shortest subject, and the length adjustment counts all subjects; E-values use the length of the subject's own frame.
/// The pipeline itself is shared with the protein marker search (<c>-db</c> statistics, composition-based statistics).
/// </summary>
public static partial class BlastTranslatedSearch
{
    /// <summary>Settings of a search. <c>amrfinder</c> runs <c>-word_size 5 -threshold 100 -window_size 15 -dbsize 10000</c>.</summary>
    public sealed record Options
    {
        /// <summary><c>-evalue</c> (default 10).</summary>
        public double MaxEValue { get; init; } = 10.0;

        private readonly double? _threshold;

        /// <summary><c>-threshold</c>: neighbourhood word score. Unset, it is what BLAST+ takes for <see cref="WordSize"/> under
        /// <see cref="WordRules"/>: 13 for word size 3; 19.3 / 21 / 20.25 for 5 / 6 / 7 (<see cref="BlastLongWordRules.Current"/>)
        /// or 13 (<see cref="BlastLongWordRules.BlastPlus212"/>).</summary>
        public double Threshold
        {
            get => _threshold ?? (WordSize == BlastProteinExtension.WordSize
                ? TblastnThreshold
                : BlastCompressedWords.DefaultThreshold(WordSize, WordRules, TblastnThreshold));
            init => _threshold = value;
        }

        /// <summary>The BLAST+ release whose word sizes 5 to 7 are followed (default: 2.16.0 and later).</summary>
        public BlastLongWordRules WordRules { get; init; } = BlastLongWordRules.Current;

        /// <summary><c>-window_size</c>: two-hit window (default 40).</summary>
        public int TwoHitWindow { get; init; } = 40;

        /// <summary><c>-dbsize</c>: nucleotide database length of the statistics (required to be positive).</summary>
        public long EffectiveDatabaseLength { get; init; } = 10000;

        /// <summary><c>-max_target_seqs</c>: largest number of subjects reported per query (default 500).</summary>
        public int MaxTargetSequences { get; init; } = 500;

        /// <summary><c>-db_gencode</c> (default 1).</summary>
        public int GeneticCodeTable { get; init; } = 1;

        /// <summary>
        /// <c>-word_size</c>: 5 (default), 6 or 7 (long words, see <see cref="WordRules"/>; the <c>tblastn-fast</c> task of
        /// BLAST+ 2.12.0 is 6 with <c>-threshold 21</c>) or 3 (<c>-task tblastn</c>, BLOSUM62 words).
        /// </summary>
        public int WordSize { get; init; } = 5;

        /// <summary><c>-gapextend</c> (default 1, with gap existence 11; StxTyper runs 2). Must be a BLOSUM62 row of the NCBI tables.</summary>
        public int GapExtend { get; init; } = ProteinAligner.DefaultGapExtend;
    }

    private const double TblastnThreshold = 13; // BLAST_WORD_THRESHOLD_TBLASTN

    /// <summary>One HSP. Query coordinates are 0-based inclusive; nucleotide coordinates are 1-based inclusive on the given
    /// strand, with <paramref name="SubjectStart"/> &gt; <paramref name="SubjectEnd"/> on the minus strand, as BLAST+ writes them.</summary>
    public sealed record Hit(int QueryIndex, int SubjectIndex, int Frame, int Score, double BitScore, double EValue,
        int QueryStart, int QueryEnd, int SubjectStart, int SubjectEnd, string AlignedQuery, string AlignedSubject);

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

        var queryText = queries.Select(q => SequenceCase.ToUpperAscii(q ?? string.Empty)).ToArray();
        long totalLength = queryText.Sum(q => (long)q.Length);
        var words = new QueryWords(queryText, options.WordSize, options.Threshold, options.WordRules);

        var found = new Dictionary<int, List<(double EValue, int Score, int Subject, List<Hit> Hits)>>();
        if (queries.Count > 0)
        {
            int averageQueryLength = (int)(totalLength / queries.Count);
            var karlin = new BlastUngappedKarlin.Block?[queries.Count];
            var set = SubjectSet.Of(subjects);
            var cutoffs = new BlastProteinExtension.Parameters?[queries.Count];
            for (int s = 0; s < subjects.Count; s++)
            {
                SearchSubject(queryText, subjects[s] ?? string.Empty, s, code, words, set, averageQueryLength, karlin, cutoffs,
                    options, found);
            }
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

    // What tblastn -subject takes from the subjects as a whole. The program runs them in database-scan mode
    // (seqsrc_multiseq.cpp: the total length is not 0), so BLAST_OneSubjectUpdateParameters is never called: BLAST_GapAlignSetUp
    // sets the cut-offs once for max(shortest subject, BLAST_SEQSRC_MINLENGTH = 10) / 3 (s_MultiSeqGetMinLength) and the
    // effective lengths count the subjects as the database sequences.
    private readonly record struct SubjectSet(int CutoffLength, int Count)
    {
        private const int MinSequenceLength = 10; // BLAST_SEQSRC_MINLENGTH

        public static SubjectSet Of(IReadOnlyList<string> subjects)
        {
            var lengths = subjects.Where(s => !string.IsNullOrEmpty(s)).Select(s => s.Length).ToList();
            int shortest = lengths.Count == 0 ? 0 : lengths.Min();
            return new(Math.Max(shortest, MinSequenceLength) / BlastProteinExtension.CodonLength, Math.Max(lengths.Count, 1));
        }
    }

    // BlastHitSavingParametersUpdate / BlastInitialWordParametersUpdate of one query: the ungapped cut-off from the Spouge score
    // of the E-value, the gapped cut-off lowered to the linking cut-off (sum statistics)
    private static BlastProteinExtension.Parameters Cutoffs(int queryLength, int averageQueryLength, SubjectSet set,
        long databaseLength, BlastUngappedKarlin.Block ungapped, Options options)
    {
        var parameters = BlastProteinExtension.ComputeParametersForSubjectLength(queryLength, set.CutoffLength, databaseLength,
            options.MaxEValue, sumStatistics: false, ungapped, gapExtend: options.GapExtend);
        var gapped = BlastStatistics.GetBlosum62GappedParameters(ProteinAligner.DefaultGapOpen, options.GapExtend);
        double decay = BlastSumStatistics.GapDecayDivisor(BlastSumStatistics.GapDecayRateGapped, 1);
        double linkSpace = (double)Math.Min(averageQueryLength, set.CutoffLength) * set.CutoffLength;
        int linkCutoff = (int)Math.Ceiling(Math.Log(gapped.K * linkSpace / decay) / gapped.Lambda);
        return parameters with { GappedCutoff = Math.Min(Math.Max(linkCutoff, 1), parameters.GappedCutoff) };
    }

    private static void SearchSubject(string[] queries, string subject, int subjectIndex, GeneticCode code,
        QueryWords words, SubjectSet set, int averageQueryLength, BlastUngappedKarlin.Block?[] karlin,
        BlastProteinExtension.Parameters?[] cutoffs, Options options, Dictionary<int, List<(double, int, int, List<Hit>)>> found)
    {
        int length = subject.Length;
        if (length < 3)
            return;
        var translated = Translate(subject, code);
        var gapped = BlastStatistics.GetBlosum62GappedParameters(ProteinAligner.DefaultGapOpen, options.GapExtend);
        long databaseLength = Math.Max(options.EffectiveDatabaseLength / BlastProteinExtension.CodonLength, 1);

        foreach (var (queryIndex, perFrame) in words.Hits(translated.PackedFrames))
        {
            string query = queries[queryIndex];
            var block = karlin[queryIndex] ??= BlastUngappedKarlin.Compute(query);
            var parameters = cutoffs[queryIndex]
                ??= Cutoffs(query.Length, averageQueryLength, set, databaseLength, block, options);

            var settings = new SubjectSettings
            {
                Extension = parameters,
                DatabaseLength = databaseLength,
                DatabaseSequences = set.Count,
                TwoHitWindow = options.TwoHitWindow,
                WordSize = options.WordSize,
                MaxEValue = options.MaxEValue,
            };

            var reported = new List<Hit>();
            foreach (var (h, eValue, _) in SearchFrames(query, translated, perFrame, settings))
            {
                int offset = Math.Abs(h.Frame) - 1;
                int start = h.Frame > 0 ? offset + 3 * h.SStart + 1 : length - offset - 3 * h.SStart;
                int end = h.Frame > 0 ? offset + 3 * h.SEnd : length - offset - 3 * h.SEnd + 1;
                string protein = translated.Frames.First(f => f.Frame == h.Frame).Protein;
                var (alignedQuery, alignedSubject) = BlastProteinSearch.AlignedRows(query, protein, h);
                reported.Add(new Hit(queryIndex, subjectIndex, h.Frame, h.Score, BlastStatistics.BitScore(h.Score, gapped), eValue,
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

    private static void Validate(Options options)
    {
        if (!BlastCompressedWords.Supports(options.WordSize) && options.WordSize != BlastProteinExtension.WordSize)
            throw new ArgumentOutOfRangeException(nameof(options), options.WordSize, "The word size must be 3, 5, 6 or 7.");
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
