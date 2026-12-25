namespace Seqeron.Genomics.Alignment;

/// <summary>
/// The word-size-5 protein lookup of BLAST+ (<c>blastp-fast</c>, <c>tblastn-fast</c>): 15-letter compressed subject alphabet
/// (<c>s_alphabet15</c>, <c>blast_stat.c</c>) with the compressed score matrix <c>s_BuildCompressedScoreMatrix</c> (scale
/// 100 / 0.3176) and the neighbouring words of <c>blast_aalookup.c</c> (<c>s_CompressedAddWordHits</c>).
/// </summary>
internal static class BlastCompressedWords
{
    public const int WordSize = 5;
    public const double DefaultThreshold = 19.3;

    private const string Groups = "ST IJV LM KR EQZ A G BD P N F Y H C W";
    private const int Letters = 15;
    private const int ScoreScale = 100;
    private const double UngappedLambda = 0.3176;
    private const int MinScore = short.MinValue;
    private const int StandardLetters = 28; // NCBIstdaa

    private static readonly sbyte[] Group = BuildGroups();
    private static readonly int[,] Scores = BuildScores();

    private static sbyte[] BuildGroups()
    {
        var group = new sbyte[128];
        Array.Fill(group, (sbyte)-1);
        var words = Groups.Split(' ');
        for (int g = 0; g < words.Length; g++)
        {
            foreach (char c in words[g])
                group[c] = (sbyte)g;
        }

        return group;
    }

    private static int[,] BuildScores()
    {
        // P(aa | group) from the Robinson and Robinson background (B, J and Z have none)
        var probability = new double[StandardLetters];
        foreach (var word in Groups.Split(' '))
        {
            double sum = 0;
            foreach (char c in word)
                sum += Background(c);
            foreach (char c in word)
                probability[BlastCompositionAdjustment.Encode(c.ToString())[0]] = Background(c) / sum;
        }

        var scores = new int[StandardLetters, Letters];
        double scale = ScoreScale / UngappedLambda;
        var words = Groups.Split(' ');
        for (int q = 0; q < StandardLetters; q++)
        {
            for (int g = 0; g < Letters; g++)
            {
                double value = 0;
                foreach (char c in words[g])
                {
                    int aa = BlastCompositionAdjustment.Encode(c.ToString())[0];
                    value += BlastCompositionData.Blosum62FreqRatios[q * StandardLetters + aa] * probability[aa];
                }

                double score = value < 1e-8 ? MinScore / scale : Math.Log(value);
                scores[q, g] = (int)Math.Round(score * scale, MidpointRounding.AwayFromZero);
            }
        }

        return scores;

        static double Background(char c)
        {
            int i = ProteinAligner.Labels.IndexOf(c);
            return i is >= 0 and < 20 ? BlastUngappedKarlin.Background[i] : 0;
        }
    }

    private static int GroupOf(char residue) => residue < 128 ? Group[residue] : -1;

    /// <summary>Calls <paramref name="add"/> with every compressed word indexed for the query word at <paramref name="offset"/>
    /// (query upper case). A word with a residue outside the alphabet is not indexed.</summary>
    public static void ForEachWord(string query, ReadOnlySpan<byte> codes, int offset, double threshold, Action<int> add)
    {
        int self = 0, exact = 0, power = 1;
        for (int i = 0; i < WordSize; i++)
        {
            int g = GroupOf(query[offset + i]);
            if (g < 0)
                return;
            self += Scores[codes[offset + i], g];
            exact += g * power;
            power *= Letters;
        }

        int t = (int)(ScoreScale * threshold);
        if (self < t)
            add(exact);

        Span<int> rowMax = stackalloc int[WordSize + 1];
        for (int i = WordSize - 1; i >= 0; i--)
        {
            int max = int.MinValue;
            for (int g = 0; g < Letters; g++)
                max = Math.Max(max, Scores[codes[offset + i], g]);
            rowMax[i] = rowMax[i + 1] + max;
        }

        if (rowMax[0] < t)
            return;
        Extend(codes, offset, 0, 0, 0, 1, t, rowMax, add);
    }

    private static void Extend(ReadOnlySpan<byte> codes, int offset, int position, int score, int word, int power, int threshold,
        ReadOnlySpan<int> rowMax, Action<int> add)
    {
        int q = codes[offset + position];
        for (int g = 0; g < Letters; g++)
        {
            int s = score + Scores[q, g];
            if (s + rowMax[position + 1] < threshold)
                continue;
            if (position == WordSize - 1)
                add(word + g * power);
            else
                Extend(codes, offset, position + 1, s, word + g * power, power * Letters, threshold, rowMax, add);
        }
    }

    public static Dictionary<int, List<int>> BuildLookup(string query, bool[] excluded, double threshold)
    {
        var lookup = new Dictionary<int, List<int>>();
        byte[] codes = BlastCompositionAdjustment.Encode(query);
        for (int i = 0; i + WordSize <= query.Length; i++)
        {
            if (excluded.AsSpan(i, WordSize).Contains(true))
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

    /// <summary>The compressed words of a subject with their offsets, in ascending order.</summary>
    public static IEnumerable<(int S, int Word)> SubjectWords(string subject)
    {
        const int highest = Letters * Letters * Letters * Letters;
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

            word = word / Letters + g * highest;
            if (++filled >= WordSize)
                yield return (j - WordSize + 1, word);
        }
    }

    /// <summary>Word hits in subject-scan order (subject offset ascending, then query offset ascending).</summary>
    public static IEnumerable<(int S, int Q)> WordHits(string subject, Dictionary<int, List<int>> lookup)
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
