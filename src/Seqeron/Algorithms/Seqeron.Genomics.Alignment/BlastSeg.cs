namespace Seqeron.Genomics.Alignment;

/// <summary>
/// The SEG low-complexity filter of NCBI BLAST+ for protein sequences: a port of <c>blast_seg.c</c> (<c>SeqBufferSeg</c>, <c>s_SegSeq</c>,
/// <c>s_Trim</c>, <c>s_GetProb</c>, <c>s_LnAss</c>, <c>s_LnPerm</c>, the window entropy with the 10-residue log table) and of the masking
/// <c>Blast_MaskTheResidues</c> (masked residues become X). Residues are NCBIstdaa codes
/// (see <see cref="BlastCompositionAdjustment.StdAaLetters"/>). The composition-based statistics of tblastn run it on the subject window with
/// window 10, locut 1.8, hicut 2.1 (<c>BLASTP_MASK_INSTRUCTIONS "S 10 1.8 2.1"</c>, <c>blast_kappa.c</c> <c>s_DoSegSequenceData</c>).
/// <para><see cref="FindSegmentsNcbiSeg"/> (= <see cref="SegOptions.NcbiSeg"/>) runs the same core as Wootton &amp; Federhen's original stand-alone program <c>seg</c>
/// (<c>seg.c</c>/<c>genwin.c</c>, Debian <c>ncbi-seg</c>), which differs from <c>blast_seg.c</c> in the driver only:
/// maximum trim 100 (not 50), no limit on non-standard residues per window (BLAST+: 2), overlapping segments merged,
/// windows of the input holding a gap character not evaluated, negative cut-offs not raised to 0, and its own entropy table.</para>
/// </summary>
public static class BlastSeg
{
    /// <summary>Window, locut and hicut of the kappa subject filter ("S 10 1.8 2.1").</summary>
    public const int KappaWindow = 10;
    public const double KappaLocut = 1.8, KappaHicut = 2.1;

    private const double Ln2 = 0.69314718055994530941723212145818;
    private const double LnAlphabet = 2.9957322735539909;
    private const int AlphabetSize = 20;
    private const byte GapCode = 0; // '-' in NCBIstdaa

    private static readonly double[] LnFact = BuildLnFact();
    private static readonly double[] LogWin10 = [0.0, -2.30258509, -1.60943791, -1.203982804, -0.91629073, -0.6931478, -0.510825623, -0.356674944, -0.22314355, -0.105360515, 0.0];
    private static readonly int[] AlphaIndex = BuildAlphaIndex();

    // blast_seg.c: the C table holds ln(n!) rounded to six decimals for n = 0..10000 (verified: every entry equals round(lgamma(n+1), 6)).
    private static double[] BuildLnFact()
    {
        var t = new double[10001];
        double acc = 0;
        for (int n = 1; n < t.Length; n++)
        {
            acc += Math.Log(n);
            t[n] = Math.Round(acc, 6, MidpointRounding.AwayFromZero);
        }
        return t;
    }

    private static int[] BuildAlphaIndex()
    {
        // alphaflag FALSE (counted) for c == 1, 3..20, 22 in NCBIstdaa; index 0..19 in that order; everything else is bogus (index 20)
        var idx = new int[256];
        Array.Fill(idx, 20);
        int i = 0;
        for (int c = 0; c < 128; c++)
            if (c == 1 || (c >= 3 && c <= 20) || c == 22) idx[c] = i++;
        return idx;
    }

    // Port of seg.c / blast_seg.c lnfact: the table is ln(n!) rounded to six decimals and the tail is Stirling with the 10-digit constant 0.9189385332;
    // StatisticsHelper.LogGamma is exact to ~1e-15, so it would change the SEG window entropies in the 7th decimal and is deliberately not used.
    private static double LnFactorial(int n) => n < LnFact.Length ? LnFact[n] : (n + 0.5) * Math.Log(n) - n + 0.9189385332;

    private sealed class Win
    {
        public Win? Parent;
        public byte[] Buffer = [];
        public int Pos;      // index of the first residue of the window in the buffer
        public int Start;    // start relative to the parent
        public int Length;
        public int Bogus;
        public int[] Composition = [];
        public int[] State = [];
        public double Entropy;
        public double[]? EntropyTable; // seg.c arithmetic (genwin.c entray); null = blast_seg.c
    }

    private static Win OpenWin(Win parent, int start, int length)
    {
        var w = new Win
        {
            Parent = parent, Buffer = parent.Buffer, Pos = parent.Pos + start, Start = start, Length = length, Entropy = -2.0,
            EntropyTable = parent.EntropyTable,
        };
        w.Composition = new int[AlphabetSize];
        for (int k = 0; k < length; k++)
        {
            byte letter = w.Buffer[w.Pos + k];
            if (AlphaIndex[letter] != AlphabetSize) w.Composition[AlphaIndex[letter]]++;
            else w.Bogus++;
        }
        w.State = new int[AlphabetSize + 1];
        int nel = 0;
        for (int l = 0; l < AlphabetSize; l++)
            if (w.Composition[l] != 0) w.State[nel++] = w.Composition[l];
        Array.Sort(w.State, 0, nel, Comparer<int>.Create((a, b) => b.CompareTo(a)));
        return w;
    }

    private static double EntropyOf(Win win) => win.EntropyTable is { } table ? SegEntropy(win.State, table) : EntropyOf(win.State);

    // genwin.c entropy_init: -p log2 p of every count of a full window
    private static double[] BuildSegEntropyTable(int window)
    {
        var table = new double[window + 1];
        for (int i = 1; i <= window; i++)
        {
            double x = i / (double)window;
            table[i] = -x * Math.Log(x) / Ln2;
        }
        return table;
    }

    // genwin.c entropy: the same quantity as EntropyOf in another order of operations, which decides ties with the cut-offs
    private static double SegEntropy(int[] sv, double[] table)
    {
        int total = 0;
        for (int i = 0; sv[i] != 0; i++) total += sv[i];
        double ent = 0.0;
        if (total == table.Length - 1)
        {
            for (int i = 0; sv[i] != 0; i++) ent += table[sv[i]];
            return ent;
        }
        if (total == 0) return 0.0;
        double reciprocal = 1.0 / total;
        for (int i = 0; sv[i] != 0; i++) ent += sv[i] * Math.Log(sv[i] * reciprocal);
        return -ent * reciprocal / Ln2;
    }

    private static double EntropyOf(int[] sv)
    {
        int total = 0;
        for (int i = 0; sv[i] != 0; i++) total += sv[i];
        if (total == 0) return 0.0;
        double ent = 0.0;
        if (total == 10)
        {
            for (int i = 0; sv[i] != 0; i++) ent += sv[i] * LogWin10[sv[i]] / Ln2;
        }
        else
        {
            for (int i = 0; sv[i] != 0; i++) ent += sv[i] * Math.Log(sv[i] / (double)total) / Ln2;
        }
        return Math.Abs(ent / total);
    }

    private static void DecrementSv(int[] sv, int cls)
    {
        int p = 0;
        int svi;
        while ((svi = sv[p++]) != 0)
        {
            if (svi == cls && sv[p] < cls)
            {
                sv[p - 1] = svi - 1;
                break;
            }
        }
    }

    private static void IncrementSv(int[] sv, int cls)
    {
        int p = 0;
        while (sv[p] != cls) p++;
        sv[p]++;
    }

    private static bool ShiftWin1(Win win)
    {
        int length = win.Length;
        if (win.Pos + length >= win.Buffer.Length) return false; // the sentinel after the buffer (FENCE_SENTRY)
        if (win.Start + 1 + length > win.Parent!.Length) return false;
        win.Start++;
        int j = win.Buffer[win.Pos];
        if (AlphaIndex[j] != AlphabetSize) DecrementSv(win.State, win.Composition[AlphaIndex[j]]--);
        else win.Bogus--;
        j = win.Buffer[win.Pos + length];
        win.Pos++;
        if (AlphaIndex[j] != AlphabetSize) IncrementSv(win.State, win.Composition[AlphaIndex[j]]++);
        else win.Bogus++;
        if (win.Entropy > -2.0) win.Entropy = EntropyOf(win);
        return true;
    }

    private static double[]? SeqEntropy(Win seq, int window, int maxBogus, bool skipGaps)
    {
        int downset = (window + 1) / 2 - 1;
        int upset = window - downset;
        if (window > seq.Length) return null;
        var H = new double[seq.Length];
        Array.Fill(H, -1.0);
        var win = OpenWin(seq, 0, window);
        win.Entropy = EntropyOf(win);
        int first = downset, last = seq.Length - upset;
        for (int i = first; i <= last; i++)
        {
            if (win.Bogus > maxBogus || (skipGaps && win.Buffer.AsSpan(win.Pos, window).Contains(GapCode))) { H[i] = -1.0; ShiftWin1(win); continue; }
            H[i] = win.Entropy;
            ShiftWin1(win);
        }
        return H;
    }

    private static int FindLow(int i, int limit, double hicut, double[] H)
    {
        int j;
        for (j = i; j >= limit; j--)
        {
            if (H[j] == -1.0) break;
            if (H[j] > hicut) break;
        }
        return j + 1;
    }

    private static int FindHigh(int i, int limit, double hicut, double[] H)
    {
        int j;
        for (j = i; j <= limit; j++)
        {
            if (H[j] == -1.0) break;
            if (H[j] > hicut) break;
        }
        return j - 1;
    }

    private static double LnPerm(int[] sv, int windowLength)
    {
        double ans = LnFactorial(windowLength);
        for (int i = 0; sv[i] != 0; i++) ans -= LnFactorial(sv[i]);
        return ans;
    }

    private static double LnAss(int[] sv, int alphasize)
    {
        double ans = LnFact[alphasize];
        if (sv[0] == 0) return ans;
        int total = alphasize, cls = 1, p = 0;
        int svi = sv[0], svim1;
        int i = 0;
        while (true)
        {
            svim1 = svi;
            if (++i == alphasize)
            {
                ans -= LnFactorial(cls);
                break;
            }
            svi = sv[++p];
            if (svi == svim1)
            {
                cls++;
                continue;
            }
            total -= cls;
            ans -= LnFactorial(cls);
            if (svi == 0)
            {
                ans -= LnFactorial(total);
                break;
            }
            cls = 1;
        }
        return ans;
    }

    private static double GetProb(int[] sv, int total)
    {
        double totseq = total * LnAlphabet;
        double ans1 = LnAss(sv, AlphabetSize);
        double ans2 = 0;
        if (ans1 > -100000.0) ans2 = LnPerm(sv, total);
        return ans1 + ans2 - totseq;
    }

    private static void Trim(Win seq, int maxTrim, ref int leftend, ref int rightend)
    {
        int lend = 0, rend = seq.Length - 1;
        int minlen = 1;
        if (seq.Length - maxTrim > minlen) minlen = seq.Length - maxTrim;
        double minprob = 1.0;
        for (int len = seq.Length; len > minlen; len--)
        {
            bool shift = true;
            int i = 0;
            var win = OpenWin(seq, 0, len);
            while (shift)
            {
                double prob = GetProb(win.State, len);
                if (prob < minprob)
                {
                    minprob = prob;
                    lend = i;
                    rend = len + i - 1;
                }
                shift = ShiftWin1(win);
                i++;
            }
        }
        leftend += lend;
        rightend -= seq.Length - rend - 1;
    }

    private static void SegSeq(Win seq, SegOptions options, List<(int Begin, int End)> segs, int offset)
    {
        int window = options.Window;
        double locut = options.Locut, hicut = Math.Max(options.Locut, options.Hicut);
        if (window <= 0) return;
        if (options.Compatibility != SegCompatibility.NcbiSeg) // seg.c clamps neither cut-off: a negative trigger finds nothing
        {
            if (locut <= 0.0) locut = 0.0;
            if (hicut <= 0.0) hicut = 0.0;
        }
        int downset = (window + 1) / 2 - 1;
        int upset = window - downset;
        // seg.c hasdash: only the sequence itself is marked as holding punctuation, not a part opened for the left trim
        bool skipGaps = options is { MaxNonStandardResidues: null, Compatibility: SegCompatibility.NcbiSeg } && seq.Parent == null;
        var H = SeqEntropy(seq, window, options.MaxNonStandardResidues ?? window, skipGaps);
        if (H == null) return;
        int first = downset, last = seq.Length - upset;
        int lowlim = first;
        int i = first;
        while (i <= last)
        {
            if (H[i] <= locut && H[i] != -1.0)
            {
                int loi = FindLow(i, lowlim, hicut, H);
                int hii = FindHigh(i, last, hicut, H);
                int leftend = loi - downset;
                int rightend = hii + upset - 1;
                var temp = OpenWin(seq, leftend, rightend - leftend + 1);
                Trim(temp, options.MaxTrim, ref leftend, ref rightend);
                if (i + upset - 1 < leftend)
                {
                    int lend = loi - downset;
                    int rend = leftend - 1;
                    var leftSeq = OpenWin(seq, lend, rend - lend + 1);
                    int known = segs.Count;
                    SegSeq(leftSeq, options, segs, offset + lend);
                    // blast_seg.c prepends each segment and then sets leftsegs->next = *segs: only the last one found stays in the list
                    if (options.Compatibility == SegCompatibility.BlastPlus && segs.Count - known > 1)
                        segs.RemoveRange(known, segs.Count - known - 1);
                }
                segs.Add((leftend + offset, rightend + offset));
                i = Math.Min(hii, rightend + downset);
                lowlim = i + 1;
            }
            i++;
        }
    }

    /// <summary><c>SeqBufferSeg</c>: low-complexity segments [begin, end] (inclusive) of a protein buffer, in the order found and not merged.</summary>
    public static List<(int Begin, int End)> FindSegments(byte[] sequence, int window = KappaWindow, double locut = KappaLocut, double hicut = KappaHicut)
    {
        return FindRawSegments(sequence, new SegOptions { Window = window, Locut = locut, Hicut = hicut });
    }

    /// <summary>
    /// <c>SeqBufferSeg</c> with the settings of <paramref name="options"/>, the merge stage included (<c>s_MergeSegs</c>; <c>mergesegs</c> of
    /// <c>seg.c</c>): low-complexity segments [begin, end] (inclusive) of a protein buffer, ordered by begin.
    /// </summary>
    /// <exception cref="ArgumentNullException">An argument is null.</exception>
    /// <exception cref="ArgumentOutOfRangeException">A setting is out of range (window not positive, NaN cut-off, negative limit).</exception>
    public static List<(int Begin, int End)> FindSegments(byte[] sequence, SegOptions options)
    {
        ArgumentNullException.ThrowIfNull(sequence);
        ArgumentNullException.ThrowIfNull(options);
        SegOptions.Validate(options);
        return FindSegmentsCore(sequence, options);
    }

    private static List<(int Begin, int End)> FindSegmentsCore(byte[] sequence, SegOptions options)
    {
        var segs = FindRawSegments(sequence, options);
        if (options.MergeOverlaps)
        {
            // seg.c merges in the order in which the segments were found
            if (options.Compatibility != SegCompatibility.NcbiSeg) segs = [.. segs.OrderBy(s => s.Begin)];
            segs = MergeSegments(segs, sequence.Length, options);
        }
        return [.. segs.OrderBy(s => s.Begin)];
    }

    private static List<(int Begin, int End)> FindRawSegments(byte[] sequence, SegOptions options)
    {
        var root = new Win { Buffer = sequence, Pos = 0, Start = 0, Length = sequence.Length, Parent = null };
        if (options.Compatibility == SegCompatibility.NcbiSeg && options.Window <= sequence.Length)
            root.EntropyTable = BuildSegEntropyTable(options.Window);
        var segs = new List<(int, int)>();
        SegSeq(root, options, segs, 0);
        return segs;
    }

    // Segments that share a residue, or leave fewer than hilenmin residues between them, are joined; segments that only touch stay separate.
    private static List<(int Begin, int End)> MergeSegments(List<(int Begin, int End)> segs, int sequenceLength, SegOptions options)
    {
        int hilenmin = options.MinHighComplexityLength;
        var merged = new List<(int Begin, int End)>(segs.Count);
        foreach (var (begin, end) in segs)
        {
            if (merged.Count > 0 && begin - merged[^1].End - 1 < hilenmin)
            {
                var last = merged[^1];
                merged[^1] = options.Compatibility == SegCompatibility.NcbiSeg
                    ? (last.Begin, end) // seg.c: seg->end = nextseg->end
                    : (last.Begin, Math.Max(last.End, end));
            }
            else merged.Add((begin, end));
        }
        if (merged.Count == 0) return merged;

        if (merged[0].Begin < hilenmin) merged[0] = (0, merged[0].End);
        if (sequenceLength - merged[^1].End - 1 < hilenmin) merged[^1] = (merged[^1].Begin, sequenceLength - 1);
        return merged;
    }

    /// <summary>
    /// The original <c>seg</c> program of Wootton &amp; Federhen (<c>seg &lt;file&gt; window locut hicut -t maxTrim</c>): low-complexity
    /// segments [begin, end] (inclusive), overlapping segments merged (<c>mergesegs</c>), adjacent ones kept separate.
    /// </summary>
    /// <param name="sequence">NCBIstdaa codes; codes other than the 20 amino acids do not enter the composition, 0 is a gap.</param>
    /// <param name="window">Trigger window length W (at least 1).</param>
    /// <param name="locut">Trigger complexity K1, bits per residue.</param>
    /// <param name="hicut">Extension complexity K2, bits per residue; raised to <paramref name="locut"/> when smaller, as in seg.</param>
    /// <param name="maxTrim">Maximum number of residues trimmed from a raw segment (<c>-t</c>, default 100).</param>
    public static List<(int Begin, int End)> FindSegmentsNcbiSeg(byte[] sequence, int window = 12, double locut = 2.2, double hicut = 2.5, int maxTrim = 100)
    {
        ArgumentNullException.ThrowIfNull(sequence);
        ArgumentOutOfRangeException.ThrowIfLessThan(window, 1);
        ArgumentOutOfRangeException.ThrowIfNegative(maxTrim);
        return FindSegmentsCore(sequence, SegOptions.NcbiSeg with { Window = window, Locut = locut, Hicut = hicut, MaxTrim = maxTrim });
    }

    /// <summary>
    /// <c>s_DoSegSequenceData</c>: masks the low-complexity segments of a subject window with X (in place). Returns true if any segment was
    /// found (<c>is_seq_biased</c>).
    /// </summary>
    public static bool MaskSequence(byte[] data, int start, int length) => MaskSequence(data, start, length, SegCompatibility.None);

    /// <summary>
    /// <see cref="MaskSequence(byte[], int, int)"/> with the choice of the program to reproduce: <see cref="SegCompatibility.BlastPlus"/>
    /// masks exactly what the <c>tblastn</c> binary masks.
    /// </summary>
    public static bool MaskSequence(byte[] data, int start, int length, SegCompatibility compatibility)
    {
        var window = new byte[length];
        Array.Copy(data, start, window, 0, length);
        var segs = FindSegments(window,
            new SegOptions { Window = KappaWindow, Locut = KappaLocut, Hicut = KappaHicut, Compatibility = compatibility });
        foreach (var (b, e) in segs)
            for (int i = b; i <= e; i++) data[start + i] = (byte)BlastCompositionAdjustment.XChar;
        return segs.Count > 0;
    }
}
