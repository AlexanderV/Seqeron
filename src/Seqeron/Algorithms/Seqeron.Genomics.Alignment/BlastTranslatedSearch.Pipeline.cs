using Seqeron.Genomics.Core;
using Seqeron.Genomics.Infrastructure;

namespace Seqeron.Genomics.Alignment;

// The tblastn pipeline shared by BlastTranslatedSearch.Search (-subject statistics) and the protein marker search of
// Seqeron.Genomics.Chromosome (-db statistics, composition-based statistics): BLAST+ translation of the six frames, word
// lookup, and one query against one nucleotide subject (blast_engine.c s_BlastSearchEngineCore + traceback). The callers
// differ only in the statistics they hand in (SubjectSettings).
public static partial class BlastTranslatedSearch
{
    /// <summary>A nucleotide subject as the two stages of tblastn read it.</summary>
    /// <param name="NucleotideLength">Length of the subject.</param>
    /// <param name="Frames">The six frames (+1, +2, +3, −1, −2, −3; BLAST context order) of the subject as given, which the
    /// traceback and composition-based statistics align: a codon whose ambiguity allows more than one residue is X (never B, J
    /// or Z).</param>
    /// <param name="PackedFrames">The frames the word finder and the preliminary extension read: the translation of the 2-bit
    /// packed sequence, each ambiguity code replaced by a pseudo-random base of its set as <c>makeblastdb</c> and
    /// <c>-subject</c> store it (<see cref="BlastnStages.PackSubject"/>). The same array as <paramref name="Frames"/> without
    /// ambiguity codes.</param>
    internal sealed record TranslatedSubject(int NucleotideLength, (int Frame, string Protein)[] Frames,
        (int Frame, string Protein)[] PackedFrames);

    /// <summary>Translates a nucleotide subject (IUPAC codes, U read as T) under a genetic code.</summary>
    /// <exception cref="ArgumentException">If the subject is not a nucleotide sequence.</exception>
    internal static TranslatedSubject Translate(string nucleotide, GeneticCode code)
    {
        var frames = SixFrames(nucleotide, code); // validates the letters
        byte[] sets = BlastNucleotideSearch.Encode(nucleotide);
        byte[] packed = BlastnStages.PackSubject(sets);
        if (ReferenceEquals(packed, sets))
            return new TranslatedSubject(nucleotide.Length, frames, frames);
        var bases = string.Create(packed.Length, packed, static (chars, codes) =>
        {
            for (int i = 0; i < chars.Length; i++)
                chars[i] = codes[i] switch { 1 => 'A', 2 => 'C', 4 => 'G', _ => 'T' };
        });
        return new TranslatedSubject(nucleotide.Length, frames, SixFrames(bases, code));
    }

    private static (int Frame, string Protein)[] SixFrames(string nucleotide, GeneticCode code)
        => [.. Translator.TranslateSixFrames(nucleotide, code)
            .OrderBy(f => f.Key > 0 ? f.Key : 3 - f.Key)
            .Select(f => (f.Key, f.Value.Sequence.Replace('B', 'X').Replace('Z', 'X').Replace('J', 'X')))];

    /// <summary>One inverted word lookup over all queries (<c>blast_aalookup.c</c>).</summary>
    internal sealed class QueryWords
    {
        private readonly Dictionary<int, List<(int Query, int Offset)>> _lookup = [];
        private readonly BlastCompressedWords? _longWords; // word sizes 5-7

        /// <param name="queries">Upper-case protein queries.</param>
        /// <param name="wordSize">3 (BLOSUM62 words, every letter including B, Z, X and *) or 5, 6, 7
        /// (<see cref="BlastCompressedWords"/>).</param>
        /// <param name="threshold">Neighbourhood word score T (truncated to an integer for BLOSUM62 words).</param>
        /// <param name="rules">BLAST+ release rules of word size 5.</param>
        public QueryWords(IReadOnlyList<string> queries, int wordSize, double threshold,
            BlastLongWordRules rules = BlastLongWordRules.Current)
        {
            _longWords = BlastCompressedWords.Supports(wordSize) ? BlastCompressedWords.For(wordSize, rules) : null;
            for (int i = 0; i < queries.Count; i++)
            {
                string query = queries[i];
                if (_longWords is not { } longWords)
                {
                    AddNeighbourhoodWords(query, i, (int)threshold);
                    continue;
                }

                byte[] codes = longWords.Encode(query);
                for (int j = 0; j + longWords.WordSize <= query.Length; j++)
                {
                    (int, int) entry = (i, j);
                    longWords.ForEachWord(query, codes, j, threshold, word =>
                    {
                        if (!_lookup.TryGetValue(word, out var list))
                            _lookup[word] = list = [];
                        list.Add(entry);
                    });
                }
            }
        }

        /// <summary>Word hits of every query with one subject: per frame (index into <paramref name="frames"/>), in subject-scan
        /// order (subject offset ascending, then query offset ascending); null for a frame without hits.</summary>
        /// <remarks>BLAST+ scans <see cref="TranslatedSubject.PackedFrames"/>.</remarks>
        public SortedDictionary<int, List<(int S, int Q)>?[]> Hits((int Frame, string Protein)[] frames)
        {
            var wordHits = new SortedDictionary<int, List<(int S, int Q)>?[]>();
            for (int f = 0; f < frames.Length; f++)
            {
                var subjectWords = _longWords is null
                    ? NeighbourhoodSubjectWords(frames[f].Protein)
                    : _longWords.SubjectWords(frames[f].Protein);
                foreach (var (s, word) in subjectWords)
                {
                    if (!_lookup.TryGetValue(word, out var entries))
                        continue;
                    foreach (var (query, offset) in entries)
                    {
                        if (!wordHits.TryGetValue(query, out var perFrame))
                            wordHits[query] = perFrame = new List<(int, int)>?[frames.Length];
                        (perFrame[f] ??= []).Add((s, offset));
                    }
                }
            }

            return wordHits;
        }

        // word size 3: the BLOSUM62 words scoring at least the threshold against a query word point to its offset
        private void AddNeighbourhoodWords(string query, int queryIndex, int threshold)
        {
            var index = BlastProteinSearch.Database.BuildLookup(query, new bool[query.Length], threshold);
            for (int word = 0; word < index.Length; word++)
            {
                if (index[word] is not { } offsets)
                    continue;
                if (!_lookup.TryGetValue(word, out var list))
                    _lookup[word] = list = [];
                foreach (int offset in offsets)
                    list.Add((queryIndex, offset));
            }
        }

        private static IEnumerable<(int S, int Word)> NeighbourhoodSubjectWords(string protein)
        {
            int letters = BlastCompositionAdjustment.AlphabetSize;
            byte[] s = BlastProteinExtension.Codes(protein);
            for (int j = 0; j + BlastProteinExtension.WordSize <= s.Length; j++)
                yield return (j, (s[j] * letters + s[j + 1]) * letters + s[j + 2]);
        }
    }

    /// <summary>The settings and statistics of one query against one subject.</summary>
    internal sealed record SubjectSettings
    {
        /// <summary>Cut-offs, X-drops and gap extension (<see cref="BlastProteinExtension.ComputeParametersForSubjectLength"/>).</summary>
        public required BlastProteinExtension.Parameters Extension { get; init; }

        /// <summary>Database length of the statistics, in amino acids.</summary>
        public required long DatabaseLength { get; init; }

        /// <summary>Number of database sequences of the length adjustment (<c>-subject</c>: the number of subjects).</summary>
        public int DatabaseSequences { get; init; } = 1;

        public required int TwoHitWindow { get; init; }

        public int WordSize { get; init; } = BlastProteinExtension.WordSize;

        /// <summary><c>-evalue</c>.</summary>
        public required double MaxEValue { get; init; }

        /// <summary><c>-sum_stats</c> (default true, as tblastn).</summary>
        public bool SumStatistics { get; init; } = true;

        /// <summary><c>-comp_based_stats</c>.</summary>
        public BlastCompositionAdjustment.Mode CompositionBasedStatistics { get; init; } = BlastCompositionAdjustment.Mode.None;

        /// <summary>SEG of the subject window of composition-based statistics.</summary>
        public SegCompatibility SegCompatibility { get; init; } = SegCompatibility.BlastPlus;

        /// <summary><c>BlastHitSavingParametersUpdate</c>: comp_based_stats 2/3 stretch the E-value of the cut-off score and of the
        /// preliminary reap by 5.</summary>
        public static double PreliminaryStretch(BlastCompositionAdjustment.Mode mode)
            => mode is BlastCompositionAdjustment.Mode.Conditional or BlastCompositionAdjustment.Mode.Unconditional ? 5.0 : 1.0;
    }

    /// <summary>One reported HSP with its E-value and the number of HSPs linked with it (1 without sum statistics).</summary>
    internal readonly record struct SubjectHsp(BlastProteinExtension.Hsp Hsp, double EValue, int Count);

    /// <summary>
    /// Searches one query against the translated frames of one subject: two-hit ungapped and preliminary gapped extension,
    /// preliminary reap, then either the composition-based redo or the traceback, and the final E-values.
    /// </summary>
    /// <param name="query">Upper-case protein query.</param>
    /// <param name="subject">The subject of <see cref="Translate"/>.</param>
    /// <param name="wordHits">The entry of this query in <see cref="QueryWords.Hits"/> of the packed frames.</param>
    /// <param name="settings">Statistics of the search.</param>
    /// <returns>The HSPs with E-value at most <see cref="SubjectSettings.MaxEValue"/>, in pipeline order.</returns>
    internal static List<SubjectHsp> SearchFrames(string query, TranslatedSubject subject,
        List<(int S, int Q)>?[] wordHits, SubjectSettings settings)
    {
        var (nucleotideLength, frames, packedFrames) = subject;
        var preliminary = new List<BlastProteinExtension.Hsp>();
        for (int f = 0; f < frames.Length; f++)
        {
            if (wordHits[f] is { } hits)
            {
                preliminary.AddRange(BlastProteinExtension.PreliminaryFrame(query, packedFrames[f].Protein, frames[f].Frame, hits,
                    settings.TwoHitWindow, settings.Extension, settings.WordSize));
            }
        }

        if (preliminary.Count == 0)
            return [];

        var statistics = new Statistics(query.Length, settings);
        preliminary = PreliminaryReap(preliminary, frames, nucleotideLength, statistics, settings);
        if (preliminary.Count == 0)
            return [];
        if (!ReferenceEquals(packedFrames, frames))
        {
            // the traceback reads the subject with its ambiguities, not the packed bases
            var codes = frames.ToDictionary(f => f.Frame, f => BlastProteinExtension.Codes(f.Protein));
            foreach (var h in preliminary)
                h.Subject = codes[h.Frame];
        }

        if (settings.CompositionBasedStatistics != BlastCompositionAdjustment.Mode.None)
            return RedoUnderCompositionStatistics(query, preliminary, frames, nucleotideLength, statistics, settings);

        // blast_traceback.c translates a frame only for an HSP it realigns, and the E-values of all HSPs of the subject then take
        // the frame length of the last one realigned (which a later purge may remove)
        var traced = BlastProteinExtension.Traceback(query, preliminary, settings.Extension, out var lastTraced);
        var (eValues, counts) = TracebackEValues(traced, lastTraced?.Subject.Length ?? 0, statistics, settings);
        var result = new List<SubjectHsp>();
        for (int i = 0; i < traced.Count; i++)
        {
            if (eValues[i] <= settings.MaxEValue)
                result.Add(new SubjectHsp(traced[i], eValues[i], counts[i]));
        }

        return result;
    }

    /// <summary>
    /// The E-values of the final alignments of one subject: linked by sum statistics (<c>BLAST_LinkHsps</c>), else plain Spouge
    /// E-values, both at one subject length (<paramref name="statLength"/>: after the traceback the translated frame length of the
    /// last HSP processed).
    /// </summary>
    internal static (double[] EValues, int[] Counts) TracebackEValues(IReadOnlyList<BlastProteinExtension.Hsp> hsps,
        int statLength, int queryLength, SubjectSettings settings)
        => TracebackEValues(hsps, statLength, new Statistics(queryLength, settings), settings);

    /// <summary>The last HSP of a list in the order of the traceback (by score, then positions; <c>ScoreCompareHSPs</c>).</summary>
    internal static BlastProteinExtension.Hsp LastProcessed(IReadOnlyList<BlastProteinExtension.Hsp> hsps)
        => hsps.OrderByDescending(h => h.Score).ThenBy(h => h.SStart).ThenByDescending(h => h.SEnd)
            .ThenBy(h => h.QStart).ThenByDescending(h => h.QEnd).Last();

    private static (double[] EValues, int[] Counts) TracebackEValues(IReadOnlyList<BlastProteinExtension.Hsp> hsps,
        int statLength, Statistics statistics, SubjectSettings settings)
    {
        if (hsps.Count == 0)
            return ([], []);
        if (settings.SumStatistics)
            return statistics.Link(hsps, statLength);
        return ([.. hsps.Select(h => statistics.EValue(h.Score, statLength))], [.. hsps.Select(_ => 1)]);
    }

    // s_BlastSearchEngineCore after the preliminary gapped search: the HSPs of all frames are linked (BLAST_LinkHsps with the
    // NUCLEOTIDE subject length) or given plain E-values (stat_length = the length of the last frame searched), and every HSP whose
    // E-value exceeds prelim_evalue (-evalue, stretched by composition-based statistics 2/3) is dropped before the traceback
    // (s_Blast_HSPListReapByPrelimEvalue). No HSP is dropped before the linking: a weak one may pass only in a set.
    private static List<BlastProteinExtension.Hsp> PreliminaryReap(List<BlastProteinExtension.Hsp> preliminary,
        (int Frame, string Protein)[] frames, int nucleotideLength, Statistics statistics, SubjectSettings settings)
    {
        double limit = settings.MaxEValue * SubjectSettings.PreliminaryStretch(settings.CompositionBasedStatistics);
        if (!settings.SumStatistics)
        {
            int statLength = Math.Max(frames[^1].Protein.Length, 1);
            return [.. preliminary.Where(h => statistics.EValue(h.Score, statLength) <= limit)];
        }

        double[] eValues = statistics.Link(preliminary, nucleotideLength).EValues;
        return [.. preliminary.Where((_, i) => eValues[i] <= limit)];
    }

    // Blast_RedoAlignmentCore for one subject (blast_kappa.c): realign every preliminary HSP with the composition-adjusted scaled
    // matrix, remove contained HSPs, give E-values from the scaled scores (BLAST_LinkHsps / Blast_HSPListGetEvalues with the
    // nucleotide subject length), keep those at or below the E-value cut-off and normalise the scores (round(score / 32)).
    private static List<SubjectHsp> RedoUnderCompositionStatistics(string query, List<BlastProteinExtension.Hsp> preliminary,
        (int Frame, string Protein)[] frames, int nucleotideLength, Statistics statistics, SubjectSettings settings)
    {
        var result = new List<SubjectHsp>();
        int scale = BlastCompositionRedo.ScalingFactor;
        var proteins = frames.ToDictionary(f => f.Frame, f => f.Protein);
        var redo = new BlastCompositionRedo.Settings(settings.CompositionBasedStatistics, statistics.Gapped.Lambda,
            settings.Extension.GappedCutoff, settings.SumStatistics) { SegCompatibility = settings.SegCompatibility };
        var aligned = BlastCompositionRedo.RedoOneMatch(query, preliminary, proteins, redo);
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
        var counts = new int[aligned.Count];
        if (settings.SumStatistics)
        {
            var hsps = aligned.Select(a => new BlastSumStatistics.LinkableHsp(a.Hsp.QStart, a.Hsp.QEnd, a.Hsp.SStart, a.Hsp.SEnd,
                a.ScaledScore, a.Frame, statistics.LinkableEValue(a.ScaledScore / (double)scale, nucleotideLength))).ToList();
            var linked = statistics.Link(hsps, nucleotideLength, statistics.Gapped.Lambda / scale);
            for (int i = 0; i < aligned.Count; i++) { eValues[i] = linked[i].EValue; counts[i] = linked[i].Count; }
        }
        else
        {
            for (int i = 0; i < aligned.Count; i++)
            {
                eValues[i] = statistics.EValue(aligned[i].ScaledScore / (double)scale, nucleotideLength);
                counts[i] = 1;
            }
        }

        if (eValues.Min() > settings.MaxEValue)
            return result;
        byte[] codes = BlastProteinExtension.Codes(query);
        for (int i = 0; i < aligned.Count; i++)
        {
            if (eValues[i] > settings.MaxEValue)
                continue;
            var h = aligned[i].Hsp;
            double x = aligned[i].ScaledScore / (double)scale;
            h.Score = (int)(x + (x >= 0 ? 0.5 : -0.5));
            BlastProteinExtension.Tally(h, codes);
            result.Add(new SubjectHsp(h, eValues[i], counts[i]));
        }

        return result;
    }

    // the Karlin-Altschul / Spouge / sum-statistics numbers of one query and one search
    private readonly struct Statistics
    {
        private readonly int _m;
        private readonly long _databaseLength;
        private readonly int _lengthAdjustment;
        private readonly long _searchSpace;
        private readonly BlastStatistics.SpougeParameters _spouge;

        public BlastStatistics.Parameters Gapped { get; }

        public Statistics(int queryLength, SubjectSettings settings)
        {
            _m = queryLength;
            _databaseLength = settings.DatabaseLength;
            Gapped = BlastStatistics.GetBlosum62GappedParameters(ProteinAligner.DefaultGapOpen, settings.Extension.GapExtend);
            _spouge = BlastStatistics.GetBlosum62SpougeParameters(ProteinAligner.DefaultGapOpen, settings.Extension.GapExtend);
            _lengthAdjustment = 0;
            _searchSpace = 0;
            if (settings.SumStatistics)
            {
                _lengthAdjustment = BlastStatistics.ComputeLengthAdjustment(Gapped, _m, _databaseLength, settings.DatabaseSequences);
                _searchSpace = (long)Math.Max(_m - _lengthAdjustment, 1)
                    * Math.Max(_databaseLength - (long)settings.DatabaseSequences * _lengthAdjustment, 1);
            }
        }

        public double EValue(double score, int subjectLength)
            => BlastStatistics.SpougeEValue(score, _spouge, _m, subjectLength, _databaseLength);

        // tblastn with -sum_stats true: individual HSP E-values are Spouge's with the subject length divided by 3 a second time
        // (BLAST_LinkHsps passes subject_length / CODON_LENGTH, where the traceback's stat_length is already the translated frame
        // length) and by the gap decay divisor
        public double LinkableEValue(double score, int statLength)
            => EValue(score, Math.Max(statLength / BlastProteinExtension.CodonLength, 1))
                / BlastSumStatistics.GapDecayDivisor(BlastSumStatistics.GapDecayRateGapped, 1);

        public BlastSumStatistics.LinkedHspResult[] Link(List<BlastSumStatistics.LinkableHsp> hsps, int statLength, double lambda)
            => BlastSumStatistics.LinkUnevenGap(hsps, lambda, Math.Log(Gapped.K), _m, statLength, _lengthAdjustment, _searchSpace);

        public (double[] EValues, int[] Counts) Link(IReadOnlyList<BlastProteinExtension.Hsp> hsps, int statLength)
        {
            var linkable = new List<BlastSumStatistics.LinkableHsp>(hsps.Count);
            foreach (var h in hsps)
            {
                linkable.Add(new BlastSumStatistics.LinkableHsp(h.QStart, h.QEnd, h.SStart, h.SEnd, h.Score, h.Frame,
                    LinkableEValue(h.Score, statLength)));
            }

            var linked = Link(linkable, statLength, Gapped.Lambda);
            return ([.. linked.Select(l => l.EValue)], [.. linked.Select(l => l.Count)]);
        }
    }
}
