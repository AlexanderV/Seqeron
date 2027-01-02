using System.Text;

namespace Seqeron.Genomics.Alignment;

// BWA 0.7.17 `bwa aln`, `bwa samse` and `bwa sampe` (bwtaln.c, bwtgap.c, bwase.c, bwape.c, bwaseqio.c; read as text only) over the FM-index of BwaMemIndex
// (the same .bwt/.sa/.pac as `bwa index`). Verified against the real binary (apt bwa 0.7.17-r1188) by tools/review/oracles/B10/bwa_aln_real_oracle.py.

/// <summary>The options of <c>bwa aln</c> (<c>gap_opt_t</c>); the defaults are those of the program.</summary>
public sealed record BwaAlnOptions
{
    /// <summary><c>-n FLOAT</c>: missing probability under a 0.02 error rate (0.04). Used when <see cref="MaxDifferences"/> is <c>null</c>.</summary>
    public double MissingProbability { get; init; } = 0.04;

    /// <summary><c>-n INT</c>: maximum number of differences (<c>null</c> = derived from the read length and <see cref="MissingProbability"/>).</summary>
    public int? MaxDifferences { get; init; }

    /// <summary><c>-o</c>: maximum number of gap opens.</summary>
    public int MaxGapOpens { get; init; } = 1;

    /// <summary><c>-e</c>: maximum number of gap extensions; 0 or negative (-1, the default) is the k-difference mode in which extensions count as differences (at most 6).</summary>
    public int MaxGapExtensions { get; init; } = -1;

    /// <summary><c>-i</c>: no indel within this many bases of the ends.</summary>
    public int IndelEndSkip { get; init; } = 5;

    /// <summary><c>-d</c>: maximum occurrences for extending a long deletion.</summary>
    public int MaxDeletionOccurrences { get; init; } = 10;

    /// <summary><c>-l</c>: seed length.</summary>
    public int SeedLength { get; init; } = 32;

    /// <summary><c>-k</c>: maximum differences in the seed.</summary>
    public int MaxSeedDifferences { get; init; } = 2;

    /// <summary><c>-m</c>: maximum entries in the search queue.</summary>
    public int MaxEntries { get; init; } = 2000000;

    /// <summary><c>-M</c>: mismatch penalty.</summary>
    public int MismatchPenalty { get; init; } = 3;

    /// <summary><c>-O</c>: gap open penalty.</summary>
    public int GapOpenPenalty { get; init; } = 11;

    /// <summary><c>-E</c>: gap extension penalty.</summary>
    public int GapExtensionPenalty { get; init; } = 4;

    /// <summary><c>-R</c>: stop searching when there are more than this many equally best hits (also the <c>X1</c> limit of <c>samse</c>/<c>sampe</c>);
    /// <c>null</c> = 30, or unlimited with <see cref="NonIterative"/>.</summary>
    public int? MaxTop2 { get; init; }

    /// <summary><c>-q</c>: quality threshold for read trimming down to 35 bases.</summary>
    public int TrimQuality { get; init; }

    /// <summary><c>-L</c>: log-scaled gap penalty for long deletions.</summary>
    public bool LogGapPenalty { get; init; }

    /// <summary><c>-N</c>: non-iterative mode, all n-difference hits.</summary>
    public bool NonIterative { get; init; }

    /// <summary><c>-I</c>: the qualities are Illumina 1.3+ (Phred+64).</summary>
    public bool Illumina13Qualities { get; init; }

    /// <summary><c>-Y</c>: skip reads that Casava marked as filtered (<c>:Y</c> in the read comment).</summary>
    public bool CasavaFilter { get; init; }

    /// <summary><c>-B</c>: length of the barcode at the start of every read (<c>BC</c> tag).</summary>
    public int BarcodeLength { get; init; }

    /// <summary><c>-t</c>: number of threads; it has no effect on the alignments and is only recorded in the <c>.sai</c> file.</summary>
    public int Threads { get; init; } = 1;

    /// <summary><c>-b</c> (with <c>-0</c>, <c>-1</c>, <c>-2</c>): the reads came from a BAM file. Only recorded in the <c>.sai</c> file; see <see cref="BwaMemIndex.ReadBamReads"/>.</summary>
    public BwaBamReads? Bam { get; init; }

    internal int Mode =>
        (MaxGapExtensions > 0 ? 0 : 1) | 2 | (LogGapPenalty ? 4 : 0) | (CasavaFilter ? 8 : 0) | (NonIterative ? 16 : 0)
        | BamMode | (Illumina13Qualities ? 512 : 0) | (BarcodeLength << 24);

    // BWA_MODE_BAM with BAM_SE (-0), BAM_READ1 (-1) and BAM_READ2 (-2); the BwaBamReads values are 4, 1 and 2
    private int BamMode => Bam is { } b ? 32 | (((int)b & 4) << 4) | (((int)b & 3) << 7) : 0;

    internal int EffectiveMaxGapExtensions => MaxGapExtensions > 0 ? MaxGapExtensions : 6;

    internal int EffectiveMaxTop2 => MaxTop2 ?? (NonIterative ? int.MaxValue : 30);

    internal void Validate()
    {
        if (MaxDifferences is < 0 || MaxDifferences is > 250) throw new ArgumentException("MaxDifferences must be between 0 and 250.");
        if (MaxDifferences == null && !(MissingProbability > 0 && MissingProbability < 1)) throw new ArgumentException("MissingProbability must be between 0 and 1.");
        if (MaxGapOpens < 0 || MaxGapOpens > 250 || MaxGapExtensions > 250) throw new ArgumentException("MaxGapOpens and MaxGapExtensions must be at most 250.");
        if (MismatchPenalty < 0 || GapOpenPenalty < 0 || GapExtensionPenalty < 0 || MismatchPenalty + GapOpenPenalty + GapExtensionPenalty == 0
            || MismatchPenalty > 1000 || GapOpenPenalty > 1000 || GapExtensionPenalty > 1000)
            throw new ArgumentException("The penalties must be between 0 and 1000 and not all zero.");
        if (SeedLength < 1) throw new ArgumentException("SeedLength must be positive.");
        if (BarcodeLength is < 0 or > 63) throw new ArgumentException("the maximum barcode length is 63.");
    }
}

/// <summary>One hit in the suffix array (<c>bwt_aln1_t</c>): differences and the row interval [<paramref name="K"/>, <paramref name="L"/>].</summary>
public sealed record BwaAlnHit(int Mismatches, int GapOpens, int GapExtensions, int Insertions, int Deletions, long K, long L, int Score);

/// <summary>The output of <c>bwa aln</c> (a <c>.sai</c> file): the options and the hits of every read that was read, in order.</summary>
public sealed record BwaSai(BwaAlnOptions Options, IReadOnlyList<IReadOnlyList<BwaAlnHit>> Hits)
{
    /// <summary>Writes the <c>.sai</c> file of <c>bwa aln</c> 0.7.17 (byte for byte).</summary>
    public void Write(Stream stream)
    {
        ArgumentNullException.ThrowIfNull(stream);
        using var w = new BinaryWriter(stream, Encoding.ASCII, leaveOpen: true);
        var o = Options;
        w.Write("SAI\u0001"u8);
        foreach (int v in new[] { o.MismatchPenalty, o.GapOpenPenalty, o.GapExtensionPenalty, o.Mode, o.IndelEndSkip, o.MaxDeletionOccurrences, o.MaxEntries }) w.Write(v);
        w.Write(o.MaxDifferences == null ? (float)o.MissingProbability : -1.0f);
        foreach (int v in new[] { o.MaxDifferences ?? -1, o.MaxGapOpens, o.EffectiveMaxGapExtensions, o.MaxSeedDifferences, o.SeedLength, o.Threads, o.EffectiveMaxTop2, o.TrimQuality }) w.Write(v);
        foreach (var hits in Hits)
        {
            w.Write(hits.Count);
            foreach (var h in hits)
            {
                w.Write((byte)h.Mismatches | (ulong)(byte)h.GapOpens << 8 | (ulong)(byte)h.GapExtensions << 16
                    | (ulong)(uint)(h.Score & 0xfffff) << 24 | (ulong)(uint)(h.Insertions & 0x3ff) << 44 | (ulong)(uint)(h.Deletions & 0x3ff) << 54);
                w.Write(h.K);
                w.Write(h.L);
            }
        }
    }

    /// <summary>Reads a <c>.sai</c> file of <c>bwa aln</c> 0.7.17.</summary>
    /// <exception cref="InvalidDataException">Not a <c>.sai</c> file, or truncated.</exception>
    public static BwaSai Read(Stream stream)
    {
        ArgumentNullException.ThrowIfNull(stream);
        using var r = new BinaryReader(stream, Encoding.ASCII, leaveOpen: true);
        try
        {
            if (!r.ReadBytes(4).AsSpan().SequenceEqual("SAI\u0001"u8)) throw new InvalidDataException("Unmatched SAI magic.");
            var head = new int[7];
            for (int i = 0; i < head.Length; i++) head[i] = r.ReadInt32();
            float fnr = r.ReadSingle();
            var tail = new int[8];
            for (int i = 0; i < tail.Length; i++) tail[i] = r.ReadInt32();
            int mode = head[3];
            var options = new BwaAlnOptions
            {
                MismatchPenalty = head[0],
                GapOpenPenalty = head[1],
                GapExtensionPenalty = head[2],
                IndelEndSkip = head[4],
                MaxDeletionOccurrences = head[5],
                MaxEntries = head[6],
                MissingProbability = fnr > 0 ? fnr : 0.04,
                MaxDifferences = fnr > 0 ? null : tail[0],
                MaxGapOpens = tail[1],
                MaxGapExtensions = (mode & 1) != 0 ? -1 : tail[2],
                MaxSeedDifferences = tail[3],
                SeedLength = tail[4],
                Threads = tail[5],
                MaxTop2 = tail[6],
                TrimQuality = tail[7],
                LogGapPenalty = (mode & 4) != 0,
                CasavaFilter = (mode & 8) != 0,
                NonIterative = (mode & 16) != 0,
                Bam = (mode & 32) == 0 ? null : (BwaBamReads)(((mode >> 4) & 4) | ((mode >> 7) & 3)),
                Illumina13Qualities = (mode & 512) != 0,
                BarcodeLength = (int)((uint)mode >> 24),
            };
            var all = new List<IReadOnlyList<BwaAlnHit>>();
            while (stream.Position < stream.Length)
            {
                int n = r.ReadInt32();
                if (n < 0 || n > (stream.Length - stream.Position) / 24) throw new InvalidDataException("Truncated .sai file.");
                var hits = new BwaAlnHit[n];
                for (int i = 0; i < n; i++)
                {
                    ulong v = r.ReadUInt64();
                    long k = r.ReadInt64(), l = r.ReadInt64();
                    hits[i] = new BwaAlnHit((int)(v & 0xff), (int)(v >> 8 & 0xff), (int)(v >> 16 & 0xff), (int)(v >> 44 & 0x3ff), (int)(v >> 54), k, l, (int)(v >> 24 & 0xfffff));
                }

                all.Add(hits);
            }

            return new BwaSai(options, all);
        }
        catch (EndOfStreamException e)
        {
            throw new InvalidDataException("Truncated .sai file.", e);
        }
    }
}

/// <summary>The options of <c>bwa samse</c>.</summary>
public sealed record BwaSamseOptions
{
    /// <summary><c>-n</c>: hits are listed in <c>XA</c> when there are at most this many further ones.</summary>
    public int MaxHits { get; init; } = 3;

    /// <summary><c>-r</c>: the <c>@RG</c> header line (tabs written as <c>\t</c>); its ID becomes the <c>RG</c> tag.</summary>
    public string? ReadGroupLine { get; init; }

    /// <summary>The <c>CL</c> field of the <c>@PG</c> header line (<c>null</c> = no <c>CL</c> field).</summary>
    public string? CommandLine { get; init; }

    /// <summary>Write the eleven mandatory SAM fields only (the output of the library before the optional fields were ported).</summary>
    public bool OmitOptionalFields { get; init; }
}

/// <summary>The options of <c>bwa sampe</c>.</summary>
public sealed record BwaSampeOptions
{
    /// <summary><c>-a</c>: maximum insert size when it cannot be estimated.</summary>
    public int MaxInsertSize { get; init; } = 500;

    /// <summary><c>-o</c>: maximum occurrences of one end for pairing.</summary>
    public int MaxOccurrences { get; init; } = 100000;

    /// <summary><c>-n</c>: maximum hits in <c>XA</c> for properly paired reads.</summary>
    public int MaxHits { get; init; } = 3;

    /// <summary><c>-N</c>: maximum hits in <c>XA</c> for discordant pairs.</summary>
    public int MaxHitsDiscordant { get; init; } = 10;

    /// <summary><c>-c</c>: prior of the chimeric rate (lower bound).</summary>
    public double ChimericPrior { get; init; } = 1e-5;

    /// <summary><c>false</c> is <c>-s</c>: no Smith-Waterman for the unmapped or discordant mate.</summary>
    public bool SmithWaterman { get; init; } = true;

    /// <summary><c>-A</c>: discard the insert-size estimate (implies no Smith-Waterman).</summary>
    public bool DisableInsertSizeEstimate { get; init; }

    /// <summary><c>-r</c>: the <c>@RG</c> header line.</summary>
    public string? ReadGroupLine { get; init; }

    /// <summary>The <c>CL</c> field of the <c>@PG</c> header line (<c>null</c> = no <c>CL</c> field).</summary>
    public string? CommandLine { get; init; }

    /// <summary>Write the eleven mandatory SAM fields only.</summary>
    public bool OmitOptionalFields { get; init; }
}

/// <summary>The insert-size estimate of one batch of 262144 pairs of <c>bwa sampe</c> (<c>infer_isize</c>); <paramref name="Failed"/> when the mean is not defined.</summary>
public sealed record BwaSampeInsertSize(int Batch, bool Failed, long Low, long High, long HighBayesian, double Mean, double StandardDeviation, double ChimericPrior);

/// <summary>The records of <c>bwa sampe</c>: two per pair, and the insert-size estimate of every batch.</summary>
public sealed record BwaSampeResult(IReadOnlyList<(BwaMemSamRecord First, BwaMemSamRecord Second)> Pairs, IReadOnlyList<BwaSampeInsertSize> BatchStatistics);

public sealed partial class BwaMemIndex
{
    private const int AlnChunk = 0x40000, AlnMinTrimmedLength = 35;
    private const double AlnErrorRate = 0.02;
    private const int SamFpd = 1, SamFpp = 2, SamFsu = 4, SamFmu = 8, SamFsr = 16, SamFmr = 32, SamFr1 = 64, SamFr2 = 128;
    private const int TypeNoMatch = 0, TypeUnique = 1, TypeRepeat = 2, TypeMateSw = 3;

    /// <summary>One entry of the priority stacks (<c>gap_entry_t</c>).</summary>
    private readonly record struct AlnEntry(int Score, int I, long K, long L, int Mismatches, int GapOpens, int GapExtensions, int Insertions, int Deletions, int State, int LastDiff);

    /// <summary><c>bwa_cal_maxdiff</c> (the factorial overflows as the C <c>int</c> does).</summary>
    private static int AlnMaxDiff(int length, double threshold)
    {
        double lambda = Math.Exp(-length * AlnErrorRate), sum = lambda, y = 1.0;
        int x = 1;
        for (int k = 1; k < 1000; ++k)
        {
            y *= length * AlnErrorRate;
            x = unchecked(x * k);
            sum += lambda * y / x;
            if (1.0 - sum < threshold) return k;
        }

        return 2;
    }

    private static int AlnReadMaxDiff(BwaAlnOptions o, int length) => o.MaxDifferences ?? AlnMaxDiff(length, (float)o.MissingProbability);

    private void Occ2(long k, long l, Span<long> ck, Span<long> cl)
    {
        Occ4(k - 1, ck);
        Occ4(l, cl);
    }

    /// <summary><c>bwt_cal_width</c>: for every prefix the number of hits of its longest suffix that occurs and the lower bound of differences.</summary>
    private void AlnWidth(ReadOnlySpan<byte> s, long[] width, int[] bid)
    {
        long n = 2 * _lPac, k = 0, l = n;
        int b = 0;
        Span<long> ck = stackalloc long[4];
        Span<long> cl = stackalloc long[4];
        for (int i = 0; i < s.Length; ++i)
        {
            int c = s[i];
            if (c < 4)
            {
                Occ2(k, l, ck, cl);
                k = _l2[c] + ck[c] + 1;
                l = _l2[c] + cl[c];
            }

            if (k > l || c > 3)
            {
                k = 0;
                l = n;
                ++b;
            }

            width[i] = l - k + 1;
            bid[i] = b;
        }

        width[s.Length] = 0;
        bid[s.Length] = b + 1;
    }

    private bool AlnMatchExact(int length, byte[] s, ref long k, ref long l)
    {
        Span<long> ck = stackalloc long[4];
        Span<long> cl = stackalloc long[4];
        for (int i = length - 1; i >= 0; --i)
        {
            int c = s[i];
            if (c > 3) return false;
            Occ2(k, l, ck, cl);
            long nk = _l2[c] + ck[c] + 1, nl = _l2[c] + cl[c];
            if (nk > nl) return false;
            k = nk;
            l = nl;
        }

        return true;
    }

    /// <summary><c>bwt_match_gap</c>: best-first search of the alignments of <paramref name="seq"/> with mismatches and gaps.</summary>
    private List<BwaAlnHit> AlnMatchGap(byte[] seq, long[] width, int[] bid, long[]? seedWidth, int[]? seedBid, BwaAlnOptions o, int maxDiffOption, int maxGapOpen,
        int seedLength, Stack<AlnEntry>[] stacks)
    {
        int len = seq.Length, sMm = o.MismatchPenalty, sGapo = o.GapOpenPenalty, sGape = o.GapExtensionPenalty, maxGape = o.EffectiveMaxGapExtensions;
        bool gapE = o.MaxGapExtensions <= 0, nonStop = o.NonIterative;
        int Score(int m, int go, int ge) => m * sMm + go * sGapo + ge * sGape;
        var hits = new List<BwaAlnHit>();
        int bestScore = Score(maxDiffOption + 1, maxGapOpen + 1, maxGape + 1), bestDiff, maxDiff = maxDiffOption, bestCount = 0;
        int ambiguous = 0;
        foreach (byte c in seq)
            if (c > 3) ++ambiguous;
        if (ambiguous > maxDiff) return hits;
        foreach (var s in stacks) s.Clear();
        int best = stacks.Length, entries = 0;

        void Push(int i, long k, long l, int nMm, int nGapo, int nGape, int nIns, int nDel, int state, bool isDiff)
        {
            int score = Score(nMm, nGapo, nGape);
            stacks[score].Push(new AlnEntry(score, i, k, l, nMm, nGapo, nGape, nIns, nDel, state, isDiff ? i : 0));
            ++entries;
            if (best > score) best = score;
        }

        const int StateM = 0, StateI = 1, StateD = 2;
        Push(len, 0, 2 * _lPac, 0, 0, 0, 0, 0, StateM, false);
        Span<long> cntK = stackalloc long[4];
        Span<long> cntL = stackalloc long[4];
        while (entries > 0)
        {
            if (entries > o.MaxEntries) break;
            var e = stacks[best].Pop();
            --entries;
            if (entries == 0) best = stacks.Length;
            else if (stacks[best].Count == 0)
            {
                int i2 = best + 1;
                while (i2 < stacks.Length && stacks[i2].Count == 0) ++i2;
                best = i2;
            }

            long k = e.K, l = e.L;
            int i = e.I;
            if (!nonStop && e.Score > bestScore + sMm) break;
            int m = maxDiff - (e.Mismatches + e.GapOpens);
            if (gapE) m -= e.GapExtensions;
            if (m < 0) continue;
            int mSeed = 0;
            if (seedWidth != null)
            {
                mSeed = o.MaxSeedDifferences - (e.Mismatches + e.GapOpens);
                if (gapE) mSeed -= e.GapExtensions;
            }

            if (i > 0 && m < bid[i - 1]) continue;

            bool found = false;
            if (i == 0) found = true;
            else if (m == 0 && (e.State == StateM || gapE || e.GapExtensions == maxGape))
            {
                if (AlnMatchExact(i, seq, ref k, ref l)) found = true;
                else continue;
            }

            if (found)
            {
                int score = Score(e.Mismatches, e.GapOpens, e.GapExtensions);
                if (hits.Count == 0)
                {
                    bestScore = score;
                    bestDiff = e.Mismatches + e.GapOpens;
                    if (gapE) bestDiff += e.GapExtensions;
                    if (!nonStop) maxDiff = bestDiff + 1 > maxDiffOption ? maxDiffOption : bestDiff + 1;
                }

                if (score == bestScore) bestCount = unchecked(bestCount + (int)(l - k + 1));
                else if (bestCount > o.EffectiveMaxTop2) break;
                bool add = true;
                if (e.GapOpens != 0)
                    foreach (var h in hits)
                        if (h.K == k && h.L == l) { add = false; break; }
                if (add)
                {
                    // gap_shadow
                    long x = unchecked((int)(l - k + 1)), max = 2 * _lPac;
                    for (int a = 0, j = 0; a < e.LastDiff; ++a)
                    {
                        if (width[a] > x) width[a] -= x;
                        else if (width[a] == x)
                        {
                            bid[a] = 1;
                            width[a] = max - (++j);
                        }
                    }

                    hits.Add(new BwaAlnHit(e.Mismatches, e.GapOpens, e.GapExtensions, e.Insertions, e.Deletions, k, l, score));
                }

                continue;
            }

            --i;
            Occ2(k, l, cntK, cntL);
            long occ = l - k + 1;
            bool allowDiff = true, allowM = true;
            if (i > 0)
            {
                if (bid[i - 1] > m - 1) allowDiff = false;
                else if (bid[i - 1] == m - 1 && bid[i] == m - 1 && width[i - 1] == width[i]) allowM = false;
                if (seedWidth != null)
                {
                    int ii = i - (len - seedLength);
                    if (ii > 0)
                    {
                        if (seedBid![ii - 1] > mSeed - 1) allowDiff = false;
                        else if (seedBid[ii - 1] == mSeed - 1 && seedBid[ii] == mSeed - 1 && seedWidth[ii - 1] == seedWidth[ii]) allowM = false;
                    }
                }
            }

            int tmp = o.LogGapPenalty ? System.Numerics.BitOperations.Log2((uint)Math.Max(1, e.GapExtensions + e.GapOpens)) / 2 + 1 : e.GapOpens + e.GapExtensions;
            if (allowDiff && i >= o.IndelEndSkip + tmp && len - i >= o.IndelEndSkip + tmp)
            {
                if (e.State == StateM)
                {
                    if (e.GapOpens < maxGapOpen)
                    {
                        Push(i, k, l, e.Mismatches, e.GapOpens + 1, e.GapExtensions, e.Insertions + 1, e.Deletions, StateI, true);
                        for (int j = 0; j != 4; ++j)
                        {
                            k = _l2[j] + cntK[j] + 1;
                            l = _l2[j] + cntL[j];
                            if (k <= l) Push(i + 1, k, l, e.Mismatches, e.GapOpens + 1, e.GapExtensions, e.Insertions, e.Deletions + 1, StateD, true);
                        }
                    }
                }
                else if (e.State == StateI)
                {
                    if (e.GapExtensions < maxGape)
                        Push(i, k, l, e.Mismatches, e.GapOpens, e.GapExtensions + 1, e.Insertions + 1, e.Deletions, StateI, true);
                }
                else if (e.GapExtensions < maxGape && (e.GapExtensions + e.GapOpens < maxDiff || occ < o.MaxDeletionOccurrences))
                {
                    for (int j = 0; j != 4; ++j)
                    {
                        k = _l2[j] + cntK[j] + 1;
                        l = _l2[j] + cntL[j];
                        if (k <= l) Push(i + 1, k, l, e.Mismatches, e.GapOpens, e.GapExtensions + 1, e.Insertions, e.Deletions + 1, StateD, true);
                    }
                }
            }

            if (allowDiff && allowM)
            {
                for (int j = 1; j <= 4; ++j)
                {
                    int c = (seq[i] + j) & 3;
                    bool mm = j != 4 || seq[i] > 3;
                    k = _l2[c] + cntK[c] + 1;
                    l = _l2[c] + cntL[c];
                    if (k <= l) Push(i, k, l, e.Mismatches + (mm ? 1 : 0), e.GapOpens, e.GapExtensions, e.Insertions, e.Deletions, StateM, mm);
                }
            }
            else if (seq[i] < 4)
            {
                int c = seq[i] & 3;
                k = _l2[c] + cntK[c] + 1;
                l = _l2[c] + cntL[c];
                if (k <= l) Push(i, k, l, e.Mismatches, e.GapOpens, e.GapExtensions, e.Insertions, e.Deletions, StateM, false);
            }
        }

        return hits;
    }

    // ------------------------------------------------------------------ reads (bwa_read_seq)

    /// <summary><c>bwt_multi1_t</c>.</summary>
    private sealed class AlnMulti
    {
        public long Position;
        public bool Reverse;
        public int Gaps, Mismatches, RefShift;
        public List<(int Length, int Op)>? Cigar;
    }

    /// <summary><c>bwa_seq_t</c>.</summary>
    private sealed class AlnSeq
    {
        public required string Name;
        public required byte[] Bases;       // the whole read (after the barcode), forward, nt4
        public string? Quality;
        public string Barcode = "";
        public int Length, FullLength, ClipLength;
        public int Type, Mismatches, GapOpens, GapExtensions, RefShift, Mapq, SeQ, ExtraFlag, Top1, Top2, Edit;
        public long Row, Position;
        public bool Reverse;
        public List<(int Length, int Op)>? Cigar;
        public string Md = "";
        public List<AlnMulti> Multi = [];

        /// <summary>The first <see cref="Length"/> bases, reverse-complemented when <paramref name="reverse"/>.</summary>
        public byte[] Oriented(bool reverse)
        {
            var s = Bases[..Length];
            if (reverse)
            {
                Array.Reverse(s);
                for (int i = 0; i < s.Length; i++) s[i] = (byte)(s[i] > 3 ? 4 : 3 - s[i]);
            }

            return s;
        }
    }

    private static List<AlnSeq> AlnReadSequences(IReadOnlyList<BwaMemRead> reads, BwaAlnOptions o)
    {
        ArgumentNullException.ThrowIfNull(reads);
        var list = new List<AlnSeq>(reads.Count);
        foreach (var read in reads)
        {
            ArgumentNullException.ThrowIfNull(read);
            ArgumentNullException.ThrowIfNull(read.Name);
            if (string.IsNullOrEmpty(read.Sequence)) throw new ArgumentException("reads: empty sequence.", nameof(reads));
            string sequence = read.Sequence;
            string? quality = string.IsNullOrEmpty(read.Quality) ? null : read.Quality;
            if (quality != null && quality.Length != sequence.Length) throw new ArgumentException($"reads: the quality of '{read.Name}' has another length than its sequence.", nameof(reads));
            bool fastx = o.Bam == null; // bwa_read_bam applies none of -Y, -I, -B and keeps the names
            if (fastx && o.CasavaFilter && read.Comment is { Length: > 0 } comment)
            {
                int colon = comment.IndexOf(':');
                if (colon >= 0 && colon + 1 < comment.Length && comment[colon + 1] == 'Y') continue;
            }

            if (fastx && o.Illumina13Qualities && quality != null) quality = string.Concat(quality.Select(c => (char)(c - 31)));
            int barcodeLength = fastx ? o.BarcodeLength : 0;
            if (sequence.Length <= barcodeLength) continue;
            string barcode = "";
            if (barcodeLength > 0)
            {
                barcode = string.Create(barcodeLength, (sequence, quality), static (chars, x) =>
                {
                    for (int i = 0; i < chars.Length; i++)
                        chars[i] = x.quality != null && x.quality[i] - 33 < 13 ? char.ToLowerInvariant(x.sequence[i]) : char.ToUpperInvariant(x.sequence[i]);
                });
                sequence = sequence[barcodeLength..];
                quality = quality?[barcodeLength..];
            }

            var bases = new byte[sequence.Length];
            for (int i = 0; i < sequence.Length; i++) bases[i] = (byte)Nt4(sequence[i]);
            string name = fastx && read.Name.Length > 2 && read.Name[^2] == '/' && read.Name[^1] is '1' or '2' ? read.Name[..^2] : read.Name;
            var seq = new AlnSeq { Name = name, Bases = bases, Quality = quality, Barcode = barcode, Length = bases.Length, FullLength = bases.Length, ClipLength = bases.Length };
            if (o.TrimQuality >= 1 && quality != null)
            {
                // bwa_trim_read
                int s = 0, max = 0, maxLength = seq.Length;
                for (int l = seq.Length - 1; l >= AlnMinTrimmedLength; --l)
                {
                    s += o.TrimQuality - (quality[l] - 33);
                    if (s < 0) break;
                    if (s > max) { max = s; maxLength = l; }
                }

                seq.Length = seq.ClipLength = maxLength;
            }

            list.Add(seq);
        }

        return list;
    }

    // ------------------------------------------------------------------ bwa aln

    /// <summary>
    /// <c>bwa aln</c> (BWA 0.7.17): the suffix array intervals of the best hits of every read. Reads that <c>-B</c> or <c>-Y</c> drop have no entry.
    /// </summary>
    /// <param name="reads">Name, bases, FASTQ quality (<c>null</c> = FASTA) and comment, in file order.</param>
    /// <param name="options">Options (<c>null</c> = the defaults of the program).</param>
    public BwaSai AlignAln(IReadOnlyList<BwaMemRead> reads, BwaAlnOptions? options = null)
    {
        var o = options ?? new BwaAlnOptions();
        o.Validate();
        var list = AlnReadSequences(reads, o);
        var result = new List<IReadOnlyList<BwaAlnHit>>(list.Count);
        // only reads longer than -l are seeded, so -l beyond the longest read (seeding off) needs no table
        int seedSize = Math.Min(o.SeedLength, list.Count == 0 ? 0 : list.Max(r => r.Length)) + 1;
        var seedWidth = new long[seedSize];
        var seedBid = new int[seedSize];
        for (int from = 0; from < list.Count; from += AlnChunk)
        {
            // the stacks are sized for the longest read of the chunk
            int to = Math.Min(list.Count, from + AlnChunk);
            int maxLength = 0;
            for (int r = from; r < to; r++) maxLength = Math.Max(maxLength, list[r].Length);
            int chunkDiff = AlnReadMaxDiff(o, maxLength), maxGapOpen = Math.Min(o.MaxGapOpens, chunkDiff);
            long size = (long)(chunkDiff + 1) * o.MismatchPenalty + (long)(maxGapOpen + 1) * o.GapOpenPenalty + (long)(o.EffectiveMaxGapExtensions + 1) * o.GapExtensionPenalty;
            var stacks = new Stack<AlnEntry>[checked((int)size)];
            for (int i = 0; i < stacks.Length; i++) stacks[i] = new Stack<AlnEntry>();
            for (int r = from; r < to; r++)
            {
                var read = list[r];
                int len = read.Length;
                var reversed = read.Bases[..len];
                Array.Reverse(reversed);
                var width = new long[len + 1];
                var bid = new int[len + 1];
                AlnWidth(reversed, width, bid);
                bool seeded = len > o.SeedLength;
                if (seeded) AlnWidth(reversed.AsSpan(len - o.SeedLength, o.SeedLength), seedWidth, seedBid);
                result.Add(AlnMatchGap(read.Oriented(true), width, bid, seeded ? seedWidth : null, seeded ? seedBid : null, o, AlnReadMaxDiff(o, len), maxGapOpen,
                    o.SeedLength, stacks));
            }
        }

        return new BwaSai(o, result);
    }
}
