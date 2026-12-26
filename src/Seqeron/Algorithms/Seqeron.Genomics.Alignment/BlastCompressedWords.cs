namespace Seqeron.Genomics.Alignment;

/// <summary>
/// The compressed-alphabet protein lookup of BLAST+ (<c>BlastCompressedAaLookupTable</c>): the 15-letter alphabet
/// (<c>s_alphabet15</c>, <c>blast_stat.c</c>; Edgar 2004, PMID 14729922) of the word sizes 5 (<c>blastp-fast</c>,
/// <c>tblastn-fast</c>) and 6, the 10-letter one (<c>s_alphabet10</c>) of word size 7, the compressed score matrix
/// (<c>s_BuildCompressedScoreMatrix</c>: 100 / λ_ungapped times the log of the frequency ratio of the query letter and the group,
/// weighted by the background of the group's letters) and the neighbouring words of <c>blast_aalookup.c</c>
/// (<c>s_CompressedAddWordHits</c>). Used by <see cref="BlastProteinSearch"/> and <see cref="BlastTranslatedSearch"/>.
/// </summary>
internal sealed class BlastCompressedWords
{
    public const int WordSize = 5;
    public const double DefaultThreshold = 19.3;

    private const string Groups15 = "ST IJV LM KR EQZ A G BD P N F Y H C W";
    private const string Groups10 = "IJLMV AST BDENZ KQR G FY P H C W";
    private const int ScoreScale = 100;
    private const int MinScore = short.MinValue;
    private const int StandardLetters = 28; // NCBIstdaa

    /// <summary>The table of <c>blastp-fast</c> / <c>tblastn-fast</c>: word size 5, BLOSUM62.</summary>
    public static BlastCompressedWords Fast { get; } = new(WordSize, BlastScoringMatrix.Get(null));

    private readonly int _wordSize, _letters;
    private readonly sbyte[] _group = new sbyte[128];
    private readonly int[,] _scores; // NCBIstdaa query letter x compressed subject letter

    /// <param name="wordSize">5 or 6 (15 letters) or 7 (10 letters).</param>
    /// <param name="matrix">The scoring matrix (its frequency ratios and ungapped λ).</param>
    public BlastCompressedWords(int wordSize, BlastScoringMatrix matrix)
    {
        _wordSize = wordSize;
        string[] groups = (wordSize == 7 ? Groups10 : Groups15).Split(' ');
        _letters = groups.Length;
        Array.Fill(_group, (sbyte)-1);
        for (int g = 0; g < groups.Length; g++)
        {
            foreach (char c in groups[g])
                _group[c] = (sbyte)g;
        }

        // P(aa | group) from the Robinson and Robinson background (B, J and Z have none)
        var probability = new double[StandardLetters];
        foreach (var group in groups)
        {
            double sum = 0;
            foreach (char c in group)
                sum += Background(c);
            foreach (char c in group)
                probability[Code(c)] = Background(c) / sum;
        }

        _scores = new int[StandardLetters, _letters];
        double scale = ScoreScale / BlastStatistics.GetProteinUngappedParameters(matrix.Name).Lambda;
        for (int q = 0; q < StandardLetters; q++)
        {
            for (int g = 0; g < _letters; g++)
            {
                double value = 0;
                foreach (char c in groups[g])
                {
                    int aa = Code(c);
                    value += matrix.FrequencyRatios[(q * StandardLetters) + aa] * probability[aa];
                }

                double score = value < 1e-8 ? MinScore / scale : Math.Log(value);
                _scores[q, g] = (int)Math.Round(score * scale, MidpointRounding.AwayFromZero);
            }
        }

        static int Code(char c) => BlastCompositionAdjustment.Encode(c.ToString())[0];

        static double Background(char c)
        {
            int i = ProteinAligner.Labels.IndexOf(c);
            return i is >= 0 and < 20 ? BlastUngappedKarlin.Background[i] : 0;
        }
    }

    private int GroupOf(char residue) => residue < 128 ? _group[residue] : -1;

    /// <summary>Calls <paramref name="add"/> with every compressed word indexed for the query word at <paramref name="offset"/>
    /// (query upper case, <paramref name="codes"/> its NCBIstdaa codes). A word with a residue outside the alphabet is not indexed.</summary>
    public void ForEachWord(string query, ReadOnlySpan<byte> codes, int offset, double threshold, Action<int> add)
    {
        int self = 0, exact = 0, power = 1;
        for (int i = 0; i < _wordSize; i++)
        {
            int g = GroupOf(query[offset + i]);
            if (g < 0)
                return;
            self += _scores[codes[offset + i], g];
            exact += g * power;
            power *= _letters;
        }

        int t = (int)(ScoreScale * threshold);
        if (t == 0 || self < t)
            add(exact);
        if (t == 0)
            return;

        Span<int> rowMax = stackalloc int[_wordSize + 1];
        for (int i = _wordSize - 1; i >= 0; i--)
        {
            int max = int.MinValue;
            for (int g = 0; g < _letters; g++)
                max = Math.Max(max, _scores[codes[offset + i], g]);
            rowMax[i] = rowMax[i + 1] + max;
        }

        if (rowMax[0] < t)
            return;
        Extend(codes, offset, 0, 0, 0, 1, t, rowMax, add);
    }

    private void Extend(ReadOnlySpan<byte> codes, int offset, int position, int score, int word, int power, int threshold,
        ReadOnlySpan<int> rowMax, Action<int> add)
    {
        int q = codes[offset + position];
        for (int g = 0; g < _letters; g++)
        {
            int s = score + _scores[q, g];
            if (s + rowMax[position + 1] < threshold)
                continue;
            if (position == _wordSize - 1)
                add(word + (g * power));
            else
                Extend(codes, offset, position + 1, s, word + (g * power), power * _letters, threshold, rowMax, add);
        }
    }

    /// <summary>The lookup table of a query: compressed word to query offsets (ascending); words touching a masked residue are not indexed.</summary>
    public Dictionary<int, List<int>> BuildLookup(string query, bool[]? masked, double threshold)
    {
        var lookup = new Dictionary<int, List<int>>();
        byte[] codes = BlastCompositionAdjustment.Encode(query);
        for (int i = 0; i + _wordSize <= query.Length; i++)
        {
            if (masked is not null && masked.AsSpan(i, _wordSize).Contains(true))
                continue;
            int offset = i;
            ForEachWord(query, codes, i, threshold, word =>
            {
                if (!lookup.TryGetValue(word, out var list))
                    lookup[word] = list = [];
                list.Add(offset);
            });
        }

        return lookup;
    }

    /// <summary>The compressed words of a subject (upper case) with their offsets, in ascending order.</summary>
    public IEnumerable<(int S, int Word)> SubjectWords(string subject)
    {
        int highest = 1;
        for (int i = 1; i < _wordSize; i++)
            highest *= _letters;
        int word = 0, filled = 0;
        for (int j = 0; j < subject.Length; j++)
        {
            int g = GroupOf(subject[j]);
            if (g < 0)
            {
                word = 0;
                filled = 0;
                continue;
            }

            word = (word / _letters) + (g * highest);
            if (++filled >= _wordSize)
                yield return (j - _wordSize + 1, word);
        }
    }

    /// <summary>Word hits in subject-scan order (subject offset ascending, then query offset ascending).</summary>
    public IEnumerable<(int S, int Q)> WordHits(string subject, Dictionary<int, List<int>> lookup)
    {
        foreach (var (s, word) in SubjectWords(subject))
        {
            if (!lookup.TryGetValue(word, out var offsets))
                continue;
            foreach (int q in offsets)
                yield return (s, q);
        }
    }
}
