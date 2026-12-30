namespace Seqeron.Genomics.Alignment;

/// <summary>
/// Which BLAST+ rules a protein search with a word size of 5 to 7 follows. The releases differ in the lookup table of
/// word size 5 and in the <c>-threshold</c> taken when only <c>-word_size</c> is given.
/// </summary>
public enum BlastLongWordRules
{
    /// <summary>BLAST+ 2.16.0 and later (<c>blast_options_local_priv.hpp</c> <c>SetWordSize</c>: a word size above 4 takes the
    /// compressed lookup table): word sizes 5 and 6 use the 15-letter compressed alphabet, 7 the 10-letter one; the threshold
    /// of <c>-word_size</c> 5 / 6 / 7 is 19.3 / 21 / 20.25 (<c>blast_args.cpp</c>).</summary>
    Current,

    /// <summary>BLAST+ 2.12.0: only word sizes above 5 are compressed, so word size 5 indexes the ordinary BLOSUM62
    /// neighbourhood words of all 28 NCBIstdaa letters (J, U, O, B, Z, X and * included) scoring at least the threshold truncated to an integer;
    /// without <c>-threshold</c> the program default holds (blastp 11, tblastn 13).</summary>
    BlastPlus212,
}

/// <summary>
/// The word lookup of BLAST+ protein searches with words of 5 to 7 residues (<c>blast_aalookup.c</c>): the words scoring at
/// least T against a query word (<c>s_CompressedAddWordHits</c> / <c>s_AddWordHits</c>, the same recursion) over either a
/// compressed subject alphabet (<c>s_alphabet15</c>, <c>s_alphabet10</c> and the score matrix
/// <c>s_BuildCompressedScoreMatrix</c>, <c>blast_stat.c</c>, scale 100 / 0.3176) or, for word size 5 of BLAST+ 2.12.0, the
/// ordinary NCBIstdaa alphabet.
/// </summary>
internal sealed class BlastCompressedWords
{
    private const string Groups15 = "ST IJV LM KR EQZ A G BD P N F Y H C W";
    private const string Groups10 = "IJLMV AST BDENZ KQR G FY P H C W";
    private const int ScoreScale = 100;
    private const double UngappedLambda = 0.3176;
    private const int MinScore = short.MinValue;
    private const int StandardLetters = 28; // NCBIstdaa

    private static readonly BlastCompressedWords Size5 = Compressed(5, Groups15);
    private static readonly BlastCompressedWords Size6 = Compressed(6, Groups15);
    private static readonly BlastCompressedWords Size7 = Compressed(7, Groups10);
    private static readonly BlastCompressedWords Standard5 = Ordinary(5);

    private readonly int _letters;
    private readonly int _scale;
    private readonly int[,] _scores; // [query residue code, subject word letter]
    private readonly Func<char, int> _letterOf; // subject word letter of a residue, -1 = no word holds it
    private readonly Func<string, byte[]> _encode; // row of _scores of each query residue

    private BlastCompressedWords(int wordSize, int letters, int scale, int[,] scores, Func<char, int> letterOf,
        Func<string, byte[]> encode)
    {
        WordSize = wordSize;
        _letters = letters;
        _scale = scale;
        _scores = scores;
        _letterOf = letterOf;
        _encode = encode;
    }

    public int WordSize { get; }

    /// <summary>Whether this class indexes words of this size (5, 6 or 7).</summary>
    public static bool Supports(int wordSize) => wordSize is >= 5 and <= 7;

    public static BlastCompressedWords For(int wordSize, BlastLongWordRules rules) => wordSize switch
    {
        5 => rules == BlastLongWordRules.BlastPlus212 ? Standard5 : Size5,
        6 => Size6,
        7 => Size7,
        _ => throw new ArgumentOutOfRangeException(nameof(wordSize), wordSize, "The word size must be 5, 6 or 7."),
    };

    /// <summary>The <c>-threshold</c> BLAST+ takes when only <c>-word_size</c> is given.</summary>
    /// <param name="wordSize">5, 6 or 7.</param>
    /// <param name="rules">BLAST+ release rules.</param>
    /// <param name="programDefault">The <c>-threshold</c> default of the program (blastp 11, tblastn 13).</param>
    public static double DefaultThreshold(int wordSize, BlastLongWordRules rules, double programDefault)
        => rules == BlastLongWordRules.BlastPlus212
            ? programDefault
            : wordSize switch { 6 => 21.0, 7 => 20.25, _ => 19.3 };

    private static BlastCompressedWords Compressed(int wordSize, string groups)
    {
        var words = groups.Split(' ');
        var group = new sbyte[128];
        Array.Fill(group, (sbyte)-1);
        for (int g = 0; g < words.Length; g++)
        {
            foreach (char c in words[g])
                group[c] = (sbyte)g;
        }

        return new BlastCompressedWords(wordSize, words.Length, ScoreScale, CompressedScores(words),
            c => c < 128 ? group[c] : -1, BlastCompositionAdjustment.Encode);
    }

    private static BlastCompressedWords Ordinary(int wordSize)
    {
        int letters = BlastCompositionAdjustment.AlphabetSize;
        return new BlastCompressedWords(wordSize, letters, 1, BlastProteinExtension.Matrix,
            c => BlastProteinExtension.Codes(c), BlastProteinExtension.Codes);
    }

    private static int[,] CompressedScores(string[] words)
    {
        // P(aa | group) from the Robinson and Robinson background (B, J and Z have none)
        var probability = new double[StandardLetters];
        foreach (var word in words)
        {
            double sum = 0;
            foreach (char c in word)
                sum += Background(c);
            foreach (char c in word)
                probability[BlastCompositionAdjustment.Encode(c.ToString())[0]] = Background(c) / sum;
        }

        var scores = new int[StandardLetters, words.Length];
        double scale = ScoreScale / UngappedLambda;
        for (int q = 0; q < StandardLetters; q++)
        {
            for (int g = 0; g < words.Length; g++)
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

    /// <summary>The score-matrix rows of a query (upper case), as <see cref="ForEachWord"/> reads them.</summary>
    public byte[] Encode(string query) => _encode(query);

    /// <summary>Calls <paramref name="add"/> with every word indexed for the query word at <paramref name="offset"/>
    /// (query upper case). A word with a residue outside a compressed alphabet is not indexed.</summary>
    public void ForEachWord(string query, ReadOnlySpan<byte> codes, int offset, double threshold, Action<int> add)
    {
        int self = 0, exact = 0, power = 1;
        for (int i = 0; i < WordSize; i++)
        {
            int g = _letterOf(query[offset + i]);
            if (g < 0)
                return;
            self += _scores[codes[offset + i], g];
            exact += g * power;
            power *= _letters;
        }

        int t = (int)(_scale * threshold);
        if (self < t)
            add(exact);

        Span<int> rowMax = stackalloc int[WordSize + 1];
        rowMax[WordSize] = 0;
        for (int i = WordSize - 1; i >= 0; i--)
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
            if (position == WordSize - 1)
                add(word + g * power);
            else
                Extend(codes, offset, position + 1, s, word + g * power, power * _letters, threshold, rowMax, add);
        }
    }

    public Dictionary<int, List<int>> BuildLookup(string query, bool[] excluded, double threshold)
    {
        var lookup = new Dictionary<int, List<int>>();
        byte[] codes = Encode(query);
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

    /// <summary>The words of a subject with their offsets, in ascending order.</summary>
    public IEnumerable<(int S, int Word)> SubjectWords(string subject)
    {
        int highest = 1;
        for (int i = 1; i < WordSize; i++)
            highest *= _letters;
        int word = 0, filled = 0;
        for (int j = 0; j < subject.Length; j++)
        {
            int g = _letterOf(subject[j]);
            if (g < 0)
            {
                word = 0;
                filled = 0;
                continue;
            }

            word = word / _letters + g * highest;
            if (++filled >= WordSize)
                yield return (j - WordSize + 1, word);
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
