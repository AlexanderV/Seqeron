namespace Seqeron.Genomics.Alignment;

/// <summary>
/// The NCBI BLAST+ <c>blastp</c> search of one protein query against a protein database (BLOSUM62), built from the B10 engine classes
/// that the <c>tblastn</c> marker search already uses: the neighbourhood word index and two-hit seeding, the preliminary gapped
/// X-drop stage (<see cref="BlastProteinExtension"/>), the composition-based statistics redo (<see cref="BlastCompositionRedo"/>,
/// <see cref="BlastCompositionAdjustment"/>: <c>-comp_based_stats 1 / 2 / 3</c>) and the traceback. It exists so that
/// <see cref="AlignmentSignificance"/> can state the score, bit score and E-value of every HSP exactly as <c>blastp</c> prints them
/// under each <c>-comp_based_stats</c> mode (the values of <see cref="AlignmentSignificance.SpougeSignificance"/> are those of mode 0
/// for a given raw score; modes 1 - 3 change the score itself through the realignment with the composition-adjusted matrix).
/// </summary>
public static class BlastProteinSearch
{
    /// <summary>Protein word size of <c>blastp</c> (<c>-word_size 3</c>).</summary>
    public const int WordSize = 3;

    /// <summary>Default neighbourhood threshold (<c>-threshold 11</c>, BLOSUM62).</summary>
    public const int DefaultThreshold = 11;

    /// <summary>Default two-hit window (<c>-window_size 40</c>).</summary>
    public const int DefaultWindow = 40;

    /// <summary>The subject letters of the neighbourhood: ARNDCQEGHILKMFPSTWYVBZX*.</summary>
    private const int SubjectAlphabet = 24;

    private const int QueryAlphabet = 20;

    /// <summary>One HSP as <c>blastp</c> reports it.</summary>
    /// <param name="SubjectId">Identifier of the subject sequence.</param>
    /// <param name="QueryStart">1-based first query residue.</param>
    /// <param name="QueryEnd">1-based last query residue.</param>
    /// <param name="SubjectStart">1-based first subject residue.</param>
    /// <param name="SubjectEnd">1-based last subject residue.</param>
    /// <param name="Score">Raw score (after composition-based statistics: the realigned score divided by the scale factor, rounded).</param>
    /// <param name="BitScore">Bit score of <see cref="Score"/> (<c>(lambda * score - ln K) / ln 2</c> with the gapped BLOSUM62 parameters).</param>
    /// <param name="EValue">E-value.</param>
    /// <param name="Identities">Identical aligned pairs.</param>
    /// <param name="Positives">Aligned pairs with a positive score.</param>
    /// <param name="Columns">Alignment length.</param>
    public readonly record struct Hit(string SubjectId, int QueryStart, int QueryEnd, int SubjectStart, int SubjectEnd, int Score,
        double BitScore, double EValue, int Identities, int Positives, int Columns);

    /// <summary>Search options.</summary>
    /// <param name="CompositionBasedStatistics"><c>-comp_based_stats</c>: 0 none, 1 scale the matrix, 2 conditional, 3 unconditional adjustment.</param>
    /// <param name="EValue"><c>-evalue</c>.</param>
    /// <param name="GapOpen"><c>-gapopen</c>.</param>
    /// <param name="GapExtend"><c>-gapextend</c>.</param>
    /// <param name="Threshold"><c>-threshold</c>.</param>
    /// <param name="Window"><c>-window_size</c> (two-hit window).</param>
    public readonly record struct Options(BlastCompositionAdjustment.Mode CompositionBasedStatistics = BlastCompositionAdjustment.Mode.Conditional,
        double EValue = 10.0, int GapOpen = 11, int GapExtend = 1, int Threshold = DefaultThreshold, int Window = DefaultWindow);

    private static int SubjectCode(char c)
    {
        int i = ProteinAligner.Labels.IndexOf(c);
        return i is >= 0 and < SubjectAlphabet ? i : -1;
    }

    private static int QueryCode(char c)
    {
        int i = ProteinAligner.Labels.IndexOf(c);
        return i is >= 0 and < QueryAlphabet ? i : -1;
    }

    /// <summary>
    /// BLAST+ neighbouring words (<c>blast_aalookup.c</c> <c>s_AddWordHitsCore</c>) over the whole subject alphabet: a query word is
    /// indexed under every subject word whose matrix score reaches <paramref name="threshold"/>, and under itself even when its
    /// self-score is below it. Query words with B / Z / X / U / O letters are not seeded.
    /// </summary>
    public static List<int>?[] BuildNeighborhoodIndex(string query, int threshold)
    {
        var index = new List<int>?[SubjectAlphabet * SubjectAlphabet * SubjectAlphabet];
        for (int i = 0; i + WordSize <= query.Length; i++)
        {
            int a = QueryCode(query[i]), b = QueryCode(query[i + 1]), c = QueryCode(query[i + 2]);
            if (a < 0 || b < 0 || c < 0)
                continue;
            if (ProteinAligner.Score(query[i], query[i]) + ProteinAligner.Score(query[i + 1], query[i + 1])
                + ProteinAligner.Score(query[i + 2], query[i + 2]) < threshold)
                (index[(a * SubjectAlphabet + b) * SubjectAlphabet + c] ??= []).Add(i);
            for (int x = 0; x < SubjectAlphabet; x++)
            {
                int sx = ProteinAligner.Score(query[i], ProteinAligner.Labels[x]);
                for (int y = 0; y < SubjectAlphabet; y++)
                {
                    int sxy = sx + ProteinAligner.Score(query[i + 1], ProteinAligner.Labels[y]);
                    for (int z = 0; z < SubjectAlphabet; z++)
                    {
                        if (sxy + ProteinAligner.Score(query[i + 2], ProteinAligner.Labels[z]) >= threshold)
                            (index[(x * SubjectAlphabet + y) * SubjectAlphabet + z] ??= []).Add(i);
                    }
                }
            }
        }
        return index;
    }

    /// <summary>Word hits of one subject in subject-scan order (subject offset ascending, then query offset ascending).</summary>
    public static IEnumerable<(int S, int Q)> WordHits(string subject, List<int>?[] index)
    {
        for (int j = 0; j + WordSize <= subject.Length; j++)
        {
            int a = SubjectCode(subject[j]), b = SubjectCode(subject[j + 1]), c = SubjectCode(subject[j + 2]);
            if (a < 0 || b < 0 || c < 0)
                continue;
            var positions = index[(a * SubjectAlphabet + b) * SubjectAlphabet + c];
            if (positions is null)
                continue;
            foreach (int i in positions)
                yield return (j, i);
        }
    }

    /// <summary>
    /// <c>blastp -db</c> of one query against the subjects (the database length is the sum of their lengths): every HSP with its
    /// score, bit score and E-value under the requested <c>-comp_based_stats</c> mode, subjects ordered by their best E-value as
    /// the report orders them and the HSPs of a subject by <see cref="BlastProteinExtension.CompareByScore"/>.
    /// </summary>
    public static List<Hit> Search(string query, IReadOnlyList<(string Id, string Sequence)> database, Options options = default)
    {
        ArgumentNullException.ThrowIfNull(query);
        ArgumentNullException.ThrowIfNull(database);
        if (options.Equals(default(Options)))
            options = new Options();
        int m = query.Length;
        var mode = options.CompositionBasedStatistics;
        var stats = BlastStatistics.GetBlosum62GappedParameters(options.GapOpen, options.GapExtend);
        var spouge = BlastStatistics.GetBlosum62SpougeParameters(options.GapOpen, options.GapExtend);
        long dbLength = 0;
        foreach (var s in database)
            dbLength += s.Sequence.Length;
        dbLength = Math.Max(dbLength, 1);
        // BlastHitSavingParametersUpdate: comp_based_stats 2 / 3 stretch the E-value of the cut-off score and of the preliminary reap by 5.
        double stretch = mode is BlastCompositionAdjustment.Mode.Conditional or BlastCompositionAdjustment.Mode.Unconditional ? 5.0 : 1.0;
        var ps = BlastProteinExtension.ComputeParameters(m, 0, dbLength, options.EValue, false, BlastUngappedKarlin.Compute(query), stretch,
            BlastProteinExtension.BlastSeqSrcMinLength, options.GapOpen, options.GapExtend);
        var index = BuildNeighborhoodIndex(query, options.Threshold);
        var found = new List<(int Order, string Id, double BestE, List<Hit> Hits)>();
        for (int k = 0; k < database.Count; k++)
        {
            var (id, subject) = database[k];
            if (subject.Length < WordSize)
                continue;
            const int frame = 1;
            var prelim = BlastProteinExtension.PreliminaryFrame(query, subject, frame, WordHits(subject, index), options.Window, ps, options.GapOpen, options.GapExtend);
            if (prelim.Count == 0)
                continue;
            // s_Blast_HSPListReapByPrelimEvalue
            double prelimE = options.EValue * stretch;
            prelim = [.. prelim.Where(h => BlastStatistics.SpougeEValue(h.Score, spouge, m, subject.Length, dbLength) <= prelimE)];
            if (prelim.Count == 0)
                continue;
            var hits = new List<Hit>();
            if (mode != BlastCompositionAdjustment.Mode.None)
            {
                foreach (var (h, e) in Redo(query, subject, prelim, stats, spouge, dbLength, options, ps))
                    hits.Add(ToHit(id, h, e, stats));
            }
            else
            {
                foreach (var h in BlastProteinExtension.Traceback(query, prelim, ps, options.GapOpen, options.GapExtend))
                {
                    double e = BlastStatistics.SpougeEValue(h.Score, spouge, m, subject.Length, dbLength);
                    if (e <= options.EValue)
                        hits.Add(ToHit(id, h, e, stats));
                }
            }
            if (hits.Count > 0)
                found.Add((k, id, hits.Min(x => x.EValue), hits));
        }
        var result = new List<Hit>();
        foreach (var f in found.OrderBy(f => f.BestE).ThenBy(f => f.Order))
            result.AddRange(f.Hits);
        return result;
    }

    private static Hit ToHit(string id, BlastProteinExtension.Hsp h, double e, BlastStatistics.Parameters stats) =>
        new(id, h.QStart + 1, h.QEnd, h.SStart + 1, h.SEnd, h.Score, BlastStatistics.BitScore(h.Score, stats), e, h.Identities, h.Positives, h.Columns);

    // Blast_RedoAlignmentCore for one subject (blast_kappa.c): realign every preliminary HSP with the composition-adjusted scaled matrix,
    // remove contained HSPs, give E-values from the scaled scores, keep those at or below the E-value cut-off and normalise the scores.
    private static List<(BlastProteinExtension.Hsp Hsp, double EValue)> Redo(string query, string subject, List<BlastProteinExtension.Hsp> prelim,
        BlastStatistics.Parameters stats, BlastStatistics.SpougeParameters spouge, long dbLength, Options options, BlastProteinExtension.Parameters ps)
    {
        var result = new List<(BlastProteinExtension.Hsp, double)>();
        int m = query.Length;
        int scale = BlastCompositionRedo.ScalingFactor;
        var proteins = new Dictionary<int, string> { [prelim[0].Frame] = subject };
        var settings = new BlastCompositionRedo.Settings(options.CompositionBasedStatistics, stats.Lambda, ps.GappedCutoff, false, options.GapOpen, options.GapExtend, TranslatedSubject: false);
        var aligned = BlastCompositionRedo.RedoOneMatch(query, prelim, proteins, settings);
        if (aligned.Count == 0)
            return result;
        aligned.Sort((x, y) =>
        {
            int c = y.ScaledScore.CompareTo(x.ScaledScore);
            if (c != 0) return c;
            c = x.Hsp.SStart.CompareTo(y.Hsp.SStart);
            if (c != 0) return c;
            c = y.Hsp.SEnd.CompareTo(x.Hsp.SEnd);
            if (c != 0) return c;
            c = x.Hsp.QStart.CompareTo(y.Hsp.QStart);
            return c != 0 ? c : y.Hsp.QEnd.CompareTo(x.Hsp.QEnd);
        });
        if (aligned.Count > 1)
            BlastCompositionRedo.ReapContained(aligned);
        var eValues = new double[aligned.Count];
        for (int i = 0; i < aligned.Count; i++)
            eValues[i] = BlastStatistics.SpougeEValue(aligned[i].ScaledScore / (double)scale, spouge, m, subject.Length, dbLength);
        if (eValues.Min() > options.EValue)
            return result;
        byte[] q = BlastProteinExtension.Codes(query);
        for (int i = 0; i < aligned.Count; i++)
        {
            if (eValues[i] > options.EValue)
                continue;
            var h = aligned[i].Hsp;
            double x = aligned[i].ScaledScore / (double)scale;
            h.Score = (int)(x + (x >= 0 ? 0.5 : -0.5));
            BlastProteinExtension.Tally(h, q);
            result.Add((h, eValues[i]));
        }
        return result;
    }
}
