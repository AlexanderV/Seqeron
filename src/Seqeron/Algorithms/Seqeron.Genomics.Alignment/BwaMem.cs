using System.Numerics;

namespace Seqeron.Genomics.Alignment;

/// <summary>
/// The scoring and heuristics parameters of <c>bwa mem</c> (<c>mem_opt_t</c>, defaults of <c>mem_opt_init</c>, lh3/bwa tag v0.7.17 <c>bwamem.c</c>) that single-end alignment reads.
/// </summary>
public sealed record BwaMemOptions
{
    /// <summary><c>-A</c>: match score (1).</summary>
    public int MatchScore { get; init; } = 1;

    /// <summary><c>-B</c>: mismatch penalty (4).</summary>
    public int MismatchPenalty { get; init; } = 4;

    /// <summary><c>-O</c> deletion gap open penalty (6).</summary>
    public int GapOpenDeletion { get; init; } = 6;

    /// <summary><c>-E</c> deletion gap extension penalty (1).</summary>
    public int GapExtendDeletion { get; init; } = 1;

    /// <summary><c>-O</c> insertion gap open penalty (6).</summary>
    public int GapOpenInsertion { get; init; } = 6;

    /// <summary><c>-E</c> insertion gap extension penalty (1).</summary>
    public int GapExtendInsertion { get; init; } = 1;

    /// <summary><c>-w</c>: band width (100).</summary>
    public int BandWidth { get; init; } = 100;

    /// <summary><c>-T</c>: minimal score to output (30; used by <see cref="BwaMemIndex.ReportedRegions"/>).</summary>
    public int MinOutputScore { get; init; } = 30;

    /// <summary><c>-d</c>: off-diagonal X-dropoff (100).</summary>
    public int ZDrop { get; init; } = 100;

    /// <summary><c>-L</c>: 5' clipping penalty (5).</summary>
    public int ClipPenalty5 { get; init; } = 5;

    /// <summary><c>-L</c>: 3' clipping penalty (5).</summary>
    public int ClipPenalty3 { get; init; } = 5;

    /// <summary>The LAST-like third seeding round (<c>-y</c>, <c>max_mem_intv</c> = 20); 0 disables it.</summary>
    public long MaxMemIntv { get; init; } = 20;

    /// <summary><c>-k</c>: minimal seed length (19).</summary>
    public int MinSeedLength { get; init; } = 19;

    /// <summary><c>-r</c>: re-seed SMEMs longer than <c>min_seed_len * split_factor</c> (1.5).</summary>
    public float SplitFactor { get; init; } = 1.5f;

    /// <summary><c>-c</c> is <see cref="MaxOcc"/>; <c>split_width</c> (10): re-seed only SMEMs with at most this many occurrences.</summary>
    public int SplitWidth { get; init; } = 10;

    /// <summary><c>-c</c>: skip seeds with more than this many occurrences (500).</summary>
    public int MaxOcc { get; init; } = 500;

    /// <summary><c>-G</c>: maximal gap between chained seeds (10000).</summary>
    public int MaxChainGap { get; init; } = 10000;

    /// <summary><c>-D</c>: drop chains shorter than this fraction of the best overlapping chain (0.50).</summary>
    public float DropRatio { get; init; } = 0.50f;

    /// <summary><c>-m</c>-independent <c>mask_level</c> (0.50): two chains / regions overlap significantly above this fraction of the shorter one.</summary>
    public float MaskLevel { get; init; } = 0.50f;

    /// <summary><c>mask_level_redun</c> (0.95).</summary>
    public float MaskLevelRedundant { get; init; } = 0.95f;

    /// <summary><c>-W</c>: discard chains with a weight below this (0).</summary>
    public int MinChainWeight { get; init; }

    /// <summary><c>max_chain_extend</c> (1 &lt;&lt; 30).</summary>
    public int MaxChainExtend { get; init; } = 1 << 30;

    /// <summary><c>mapQ_coef_len</c> (50); the factor <c>mapQ_coef_fac</c> is <c>log(mapQ_coef_len)</c> stored in an <c>int</c> (3).</summary>
    public int MapQCoefficientLength { get; init; } = 50;

    /// <summary><c>-U</c>: penalty for an unpaired read pair (17; paired-end only).</summary>
    public int UnpairedPenalty { get; init; } = 17;

    /// <summary><c>-m</c>: at most this many mate-rescue attempts per read end (50; paired-end only).</summary>
    public int MaxMateRescues { get; init; } = 50;

    /// <summary><c>max_ins</c> (10000): larger insert sizes are not used to estimate the insert-size distribution.</summary>
    public int MaxInsertSize { get; init; } = 10000;

    /// <summary><c>-h</c>, first value: a read with at most this many hits above <see cref="XaDropRatio"/> gets them in the <c>XA</c> tag (5).</summary>
    public int MaxXaHits { get; init; } = 5;

    /// <summary><c>-h</c>, second value (<c>max_XA_hits_alt</c>): the limit for a read whose near-best hits include an ALT contig (and an upper limit for every read). <c>null</c> = as <c>bwa</c>:
    /// 200 while <see cref="MaxXaHits"/> has its default 5, else <see cref="MaxXaHits"/> (<c>-h INT</c> sets both values).</summary>
    public int? MaxXaHitsAlt { get; init; }

    internal int EffectiveMaxXaHitsAlt => MaxXaHitsAlt ?? (MaxXaHits == 5 ? 200 : MaxXaHits);

    /// <summary><c>XA_drop_ratio</c> (0.80).</summary>
    public float XaDropRatio { get; init; } = 0.80f;

    /// <summary><c>bwa mem -x pacbio</c>: <c>-k17 -W40 -r10 -A1 -B1 -O1 -E1 -L0</c> (unlike <see cref="SpadesPacBio"/> the scoring matrix uses the mismatch penalty 1 and <c>mask_level</c> / <c>drop_ratio</c> keep their defaults).</summary>
    public static BwaMemOptions PacBio { get; } = new()
    {
        GapOpenDeletion = 1, GapExtendDeletion = 1, GapOpenInsertion = 1, GapExtendInsertion = 1, MismatchPenalty = 1, SplitFactor = 10f,
        MinChainWeight = 40, MinSeedLength = 17, ClipPenalty5 = 0, ClipPenalty3 = 0,
    };

    /// <summary><c>bwa mem -x ont2d</c>: <c>-k14 -W20 -r10 -A1 -B1 -O1 -E1 -L0</c>.</summary>
    public static BwaMemOptions Ont2D { get; } = PacBio with { MinChainWeight = 20, MinSeedLength = 14 };

    /// <summary><c>bwa mem -x intractg</c>: <c>-B9 -O16 -L5</c>.</summary>
    public static BwaMemOptions IntraContig { get; } = new() { GapOpenDeletion = 16, GapOpenInsertion = 16, MismatchPenalty = 9 };

    /// <summary><c>bwa mem -A</c> without <c>-x</c> (<c>update_a</c>): the match score, with the penalties <c>-B -T -O -E -d -L -U</c> of these options multiplied by it.</summary>
    /// <exception cref="ArgumentOutOfRangeException"><paramref name="matchScore"/> is not positive.</exception>
    public BwaMemOptions WithMatchScore(int matchScore)
    {
        ArgumentOutOfRangeException.ThrowIfNegativeOrZero(matchScore);
        return this with
        {
            MatchScore = matchScore, MismatchPenalty = MismatchPenalty * matchScore, MinOutputScore = MinOutputScore * matchScore,
            GapOpenDeletion = GapOpenDeletion * matchScore, GapExtendDeletion = GapExtendDeletion * matchScore,
            GapOpenInsertion = GapOpenInsertion * matchScore, GapExtendInsertion = GapExtendInsertion * matchScore, ZDrop = ZDrop * matchScore,
            ClipPenalty5 = ClipPenalty5 * matchScore, ClipPenalty3 = ClipPenalty3 * matchScore, UnpairedPenalty = UnpairedPenalty * matchScore,
        };
    }

    /// <summary>The options of a <c>bwa mem -x</c> read type: <c>null</c> / "" (defaults), "pacbio" / "pbref", "ont2d" or "intractg".</summary>
    /// <exception cref="ArgumentException">Unknown read type.</exception>
    public static BwaMemOptions ForReadType(string? readType) => readType switch
    {
        null or "" => Default,
        "pacbio" or "pbref" => PacBio,
        "ont2d" => Ont2D,
        "intractg" => IntraContig,
        _ => throw new ArgumentException($"Unknown read type '{readType}' (pacbio, pbref, ont2d or intractg).", nameof(readType)),
    };

    /// <summary>The scoring matrix filled by <c>bwa_fill_scmat</c> from <see cref="MatchScore"/> / <see cref="MismatchPenalty"/> unless given: <c>spades</c> changes the penalties after the matrix was built (<see cref="SpadesPacBio"/>).</summary>
    public IReadOnlyList<sbyte>? ScoreMatrix { get; init; }

    internal sbyte[] GetMatrix() => ScoreMatrix is { Count: 25 } m ? m.ToArray() : BwaMemKsw.FillScoreMatrix(MatchScore, MismatchPenalty);

    /// <summary><c>BWAIndex</c> default mode of SPAdes (<c>alignment::BWAIndex::AlignmentMode::Default</c>: the <c>mem_opt_init</c> values, soft clipping only affects the output).</summary>
    public static BwaMemOptions Default { get; } = new();

    /// <summary><c>AlignmentMode::IntraCtg</c> of SPAdes <c>bwa_index.cpp</c>: <c>o_del = o_ins = 16</c>, <c>b = 9</c> (the matrix keeps the default mismatch -4: SPAdes does not refill it), clip penalties 5.</summary>
    public static BwaMemOptions SpadesIntraCtg { get; } = new() { GapOpenDeletion = 16, GapOpenInsertion = 16, MismatchPenalty = 9, ScoreMatrix = BwaMemKsw.FillScoreMatrix(1, 4) };

    /// <summary><c>AlignmentMode::PacBio</c> / <c>Ont2D</c> of SPAdes <c>bwa_index.cpp</c>: gap penalties 1 / 1, <c>b = 1</c> (matrix unchanged, mismatch -4), <c>split_factor = 10</c>, no clipping penalty, <c>min_seed_len = 14</c>,
    /// <c>mask_level = 20</c>, <c>drop_ratio = 20</c>, <c>min_chain_weight = 40</c>.</summary>
    public static BwaMemOptions SpadesPacBio { get; } = new()
    {
        GapOpenDeletion = 1, GapExtendDeletion = 1, GapOpenInsertion = 1, GapExtendInsertion = 1, MismatchPenalty = 1, ScoreMatrix = BwaMemKsw.FillScoreMatrix(1, 4),
        SplitFactor = 10f, ClipPenalty5 = 0, ClipPenalty3 = 0, MinSeedLength = 14, MaskLevel = 20f, DropRatio = 20f, MinChainWeight = 40,
    };
}

/// <summary>An alignment region of <c>bwa mem</c> (<c>mem_alnreg_t</c> after <c>mem_align1</c>): the query interval [<see cref="QueryBegin"/>, <see cref="QueryEnd"/>) aligned to [<see cref="ReferenceBegin"/>, <see cref="ReferenceEnd"/>) of the forward-reverse reference.</summary>
/// <param name="ReferenceBegin"><c>rb</c>: begin on the forward-reverse reference (forward strand below <see cref="BwaMemIndex.ForwardLength"/>).</param>
/// <param name="ReferenceEnd"><c>re</c>.</param>
/// <param name="QueryBegin"><c>qb</c>.</param>
/// <param name="QueryEnd"><c>qe</c>.</param>
/// <param name="ReferenceId"><c>rid</c>: index of the reference sequence.</param>
/// <param name="Score"><c>score</c> (the best local score of the seed extension).</param>
/// <param name="TrueScore"><c>truesc</c>: the score used for the CIGAR band (to-end extensions replace the local score).</param>
/// <param name="Sub"><c>sub</c>: the score of the best overlapping suboptimal region.</param>
/// <param name="SubCount"><c>sub_n</c>: the number of suboptimal regions within the score tolerance.</param>
/// <param name="CompetitorScore"><c>csub</c>.</param>
/// <param name="Secondary"><c>secondary</c>: index (in the returned list) of the primary region this one is a secondary of, or -1.</param>
/// <param name="SeedCoverage"><c>seedcov</c>.</param>
/// <param name="Band"><c>w</c>: the band used by the extension.</param>
/// <param name="FractionRepetitive"><c>frac_rep</c>.</param>
public sealed record BwaMemRegion(
    long ReferenceBegin, long ReferenceEnd, int QueryBegin, int QueryEnd, int ReferenceId, int Score, int TrueScore, int Sub, int SubCount, int CompetitorScore,
    int Secondary, int SeedCoverage, int Band, float FractionRepetitive)
{
    /// <summary><c>is_alt</c>: the region lies on an ALT contig. A secondary ALT region has <see cref="Secondary"/> = <see cref="int.MaxValue"/> when the read also has primary-assembly regions or other ALT regions above it.</summary>
    public bool IsAlt { get; init; }

    /// <summary><c>alt_sc</c>: for a primary-assembly region shadowed by a better ALT hit, the score of that hit (0 otherwise).</summary>
    public int AlternateScore { get; init; }
}

/// <summary>
/// A port of single-end <c>bwa mem</c> (BWA 0.7.17, <c>bwamem.c</c> <c>mem_align1</c>): the bidirectional-BWT seeding (<c>bwt_smem1a</c>, re-seeding of long SMEMs, the LAST-like third round <c>bwt_seed_strategy1</c>),
/// <c>mem_chain</c> / <c>mem_chain_flt</c> / <c>mem_flt_chained_seeds</c>, seed extension by banded Smith-Waterman with Z-drop (<c>mem_chain2aln</c> over <c>ksw_extend2</c>), <c>mem_sort_dedup_patch</c> and
/// <c>mem_mark_primary_se</c>. SAM output (single and paired end) is in <see cref="AlignSingleEnd"/> and <see cref="AlignPairedEnd"/>. It is the aligner behind the SPAdes <c>BWAIndex</c> (<c>modules/alignment/bwa_index.cpp</c>, <c>AlignSequence</c> = <c>mem_align1</c>) used for reads shorter than k and for long reads.
/// <para><b>Index:</b> the reference is the concatenation of the sequences followed by its reverse complement, stored as <c>bwa</c> stores it: the packed BWT interleaved with the counts of every 128 bases, the
/// sampled suffix array and the 2-bit <c>.pac</c>. The constructor builds the suffix array exactly (<c>is_bwt</c> gives the same BWT as any suffix sorting of the text with the terminator smallest) and keeps
/// every value (<c>bwt_sa</c> returns the same values); <see cref="Load"/> reads the files. An ambiguous reference base becomes the random base <c>lrand48() &amp; 3</c> after
/// <c>srand48(11)</c> as in <c>bns_fasta2bntseq</c>.</para>
/// <para><b>ALT contigs</b> (<c>.alt</c>) are handled as in <c>bwa</c>, and an index written by <c>bwa index</c> can be read with <see cref="Load"/>.</para>
/// <para><b>Declared deviations:</b> the region list of
/// <see cref="BwaMemIndex.Align"/> stops at <c>mem_align1</c> (CIGAR / MD and mate rescue are applied by the SAM methods).</para>
/// Sources read as text: lh3/bwa tag v0.7.17 <c>bwamem.c</c>, <c>bwt.c</c>, <c>bntseq.c</c>, <c>ksw.c</c>, <c>kbtree.h</c> (ported in <c>ChainTree</c>), <c>ksort.h</c>, <c>bwa.c</c> (<c>bwa_gen_cigar2</c>).
/// </summary>
public sealed partial class BwaMemIndex
{
    private readonly string[] _names;
    private readonly long[] _offsets;
    private readonly int[] _lengths;
    private readonly byte[] _pac;           // forward sequence, 4 bases per byte, the first in the high bits (.pac)
    private readonly long _lPac;
    private readonly uint[] _bwtData;       // .bwt: per 128 BWT bases 4 64-bit counts, then 8 words of 16 bases ('$' removed)
    private readonly long[] _sa;            // every _saInterval-th suffix array value; _sa[0] = -1
    private readonly long _saInterval;
    private readonly long[] _l2 = new long[5];
    private readonly long _primary;         // the row of the whole text ('$' in the BWT)

    /// <summary>Number of reference sequences.</summary>
    public int ReferenceCount => _names.Length;

    /// <summary>Length of the forward reference (<c>l_pac</c>); the reverse strand occupies [ForwardLength, 2 * ForwardLength).</summary>
    public long ForwardLength => _lPac;

    /// <summary>Name of a reference sequence.</summary>
    public string ReferenceName(int id) => _names[id];

    /// <summary>Length of a reference sequence.</summary>
    public int ReferenceLength(int id) => _lengths[id];

    /// <summary>Builds the index of <paramref name="sequences"/> (<c>bwa index</c>: <c>bns_fasta2bntseq</c>, <c>bwt_pac2bwt</c>).</summary>
    /// <exception cref="ArgumentException">No sequence, or an empty one.</exception>
    public BwaMemIndex(IReadOnlyList<string> names, IReadOnlyList<string> sequences)
        : this(names, sequences, null, null)
    {
    }

    /// <summary>As <see cref="BwaMemIndex(IReadOnlyList{string}, IReadOnlyList{string})"/> with the FASTA header comments (the <c>XR</c> tag of <c>-V</c>) and the ALT contigs of a <c>.alt</c> file.</summary>
    /// <param name="names">Sequence names.</param>
    /// <param name="sequences">Sequences.</param>
    /// <param name="comments">The text after the name of each FASTA header line (<c>null</c> = none).</param>
    /// <param name="altContigs">Names of the ALT contigs (see <see cref="ParseAltFile"/>); unknown names are ignored, as in <c>bwa</c>. <c>null</c> = none (<c>-j</c>).</param>
    /// <exception cref="ArgumentException">No sequence, an empty one, or a comment list of another length.</exception>
    public BwaMemIndex(IReadOnlyList<string> names, IReadOnlyList<string> sequences, IReadOnlyList<string?>? comments, IEnumerable<string>? altContigs = null)
    {
        ArgumentNullException.ThrowIfNull(names);
        ArgumentNullException.ThrowIfNull(sequences);
        if (names.Count != sequences.Count || sequences.Count == 0) throw new ArgumentException("names and sequences must be non-empty lists of the same length.");
        _names = names.ToArray();
        _lengths = sequences.Select(s => s.Length).ToArray();
        if (_lengths.Any(l => l == 0)) throw new ArgumentException("A reference sequence is empty.", nameof(sequences));
        _offsets = Offsets(_lengths);
        _lPac = _lengths.Sum(l => (long)l);
        if (comments != null && comments.Count != _names.Length) throw new ArgumentException("comments must have one entry per sequence.", nameof(comments));
        _annotations = Enumerable.Range(0, _names.Length).Select(i => Annotation(comments?[i])).ToArray();
        _isAlt = AltFlags(_names, altContigs);
        if (_lPac > (int.MaxValue - 2) / 2) throw new ArgumentException("The reference is too long to index in memory; build it with 'bwa index' and use Load.", nameof(sequences));
        _pac = new byte[(_lPac + 3) / 4];
        var rng = new BwaLrand48(11);
        var holes = new List<(long Offset, int Length)>();
        var holeBases = new List<char>();
        long p = 0;
        foreach (string s in sequences)
        {
            char last = '\0';                        // bns_fasta2bntseq: one hole per run of one ambiguous letter
            foreach (char ch in s)
            {
                int c = Nt4(ch);
                if (c >= 4)
                {
                    if (last == ch) holes[^1] = (holes[^1].Offset, holes[^1].Length + 1);
                    else
                    {
                        holes.Add((p, 1));
                        holeBases.Add(ch);
                    }
                }

                last = ch;
                if (c >= 4) c = (int)(rng.Next() & 3);
                _pac[p >> 2] |= (byte)(c << (int)((~p & 3) << 1));
                ++p;
            }
        }

        _holes = holes.ToArray();
        _holeBases = holeBases.ToArray();
        long n = 2 * _lPac;
        var text = new byte[n];
        for (long i = 0; i < _lPac; i++) { text[i] = PacBase(i); text[n - 1 - i] = (byte)(3 - text[i]); }
        var sa = BuildSuffixArray(text);
        _saInterval = 1;
        _sa = new long[n + 1];
        _bwtData = new uint[BwtWords(n)];
        var counts = new long[4];
        long j = 0;                                 // position in the BWT without '$'
        for (long r = 0; r <= n; r++)
        {
            int s = sa[r];
            _sa[r] = s;
            if (s == 0) { _primary = r; continue; }
            if ((j & 127) == 0) StoreCounts(_bwtData, j >> 7 << 4, counts);
            int c = text[s - 1];
            _bwtData[(j >> 7 << 4) + 8 + ((j & 127) >> 4)] |= (uint)c << (int)((~j & 15) << 1);
            counts[c]++;
            j++;
        }

        _sa[0] = -1;
        StoreCounts(_bwtData, _bwtData.Length - 8, counts);
        for (int c = 0; c < 4; c++) _l2[c + 1] = _l2[c] + counts[c];
    }

    private static long[] Offsets(int[] lengths)
    {
        var offsets = new long[lengths.Length];
        for (int i = 1; i < offsets.Length; i++) offsets[i] = offsets[i - 1] + lengths[i - 1];
        return offsets;
    }

    /// <summary>The number of 32-bit words of a <c>.bwt</c> of <paramref name="n"/> bases (<c>bwt_bwtupdate_core</c>).</summary>
    private static long BwtWords(long n) => (n + 15) / 16 + ((n + 127) / 128 + 1) * 8;

    private static void StoreCounts(uint[] data, long at, long[] counts)
    {
        for (int c = 0; c < 4; c++)
        {
            data[at + 2 * c] = (uint)counts[c];
            data[at + 2 * c + 1] = (uint)(counts[c] >> 32);
        }
    }

    private byte PacBase(long k) => (byte)((_pac[k >> 2] >> (int)((~k & 3) << 1)) & 3);

    // ------------------------------------------------------------------ helpers
    private static int Nt4(char c) => c switch { 'A' or 'a' => 0, 'C' or 'c' => 1, 'G' or 'g' => 2, 'T' or 't' => 3, _ => 4 };

    /// <summary>Suffix array of <paramref name="text"/> + '$' by prefix doubling; row 0 is the terminator suffix.</summary>
    private static int[] BuildSuffixArray(byte[] text)
    {
        int n = text.Length;
        int total = n + 1;
        var sa = new int[total];
        var rank = new int[total];
        var tmp = new int[total];
        for (int i = 0; i < n; i++) rank[i] = text[i] + 1;
        rank[n] = 0;                              // '$' is the smallest
        for (int i = 0; i < total; i++) sa[i] = i;
        var keys = new long[total];
        int kk = 1;
        while (true)
        {
            for (int i = 0; i < total; i++)
            {
                long second = i + kk < total ? rank[i + kk] + 1L : 0L;
                keys[i] = ((long)rank[i] << 32) | (uint)second;
            }

            Array.Sort(sa, (a, b) => keys[a] != keys[b] ? keys[a].CompareTo(keys[b]) : 0);
            tmp[sa[0]] = 0;
            int r = 0;
            for (int i = 1; i < total; i++)
            {
                if (keys[sa[i]] != keys[sa[i - 1]]) r++;
                tmp[sa[i]] = r;
            }

            Array.Copy(tmp, rank, total);
            if (r == total - 1) break;
            kk <<= 1;
        }

        return sa;
    }

    /// <summary><c>bwt_occ4</c>: the number of each base in the BWT rows [0, k] (k = -1 gives 0).</summary>
    private void Occ4(long k, Span<long> cnt)
    {
        if (k < 0) { cnt.Clear(); return; }
        if (k >= _primary) --k;                     // '$' is not stored
        if (k < 0) { cnt.Clear(); return; }
        long block = k >> 7 << 4;
        for (int c = 0; c < 4; c++) cnt[c] = (long)(_bwtData[block + 2 * c] | (ulong)_bwtData[block + 2 * c + 1] << 32);
        long word = block + 8, last = word + ((k & 127) >> 4);
        for (; word < last; ++word) CountBases(_bwtData[word], 16, cnt);
        CountBases(_bwtData[last], (int)(k & 15) + 1, cnt);
    }

    /// <summary>Adds the first <paramref name="bases"/> bases (from the high bits) of a BWT word to the counts.</summary>
    private static void CountBases(uint word, int bases, Span<long> cnt)
    {
        uint mask = 0x55555555u << (32 - 2 * bases);
        uint high = word >> 1, c3 = word & high & mask, c2 = high & ~word & mask, c1 = word & ~high & mask;
        int n1 = BitOperations.PopCount(c1), n2 = BitOperations.PopCount(c2), n3 = BitOperations.PopCount(c3);
        cnt[0] += bases - n1 - n2 - n3;
        cnt[1] += n1;
        cnt[2] += n2;
        cnt[3] += n3;
    }

    /// <summary><c>bwt_sa</c>: the suffix array value of a row, walking with the inverse psi function to a sampled row.</summary>
    private long SuffixArrayAt(long k)
    {
        long steps = 0, mask = _saInterval - 1;
        Span<long> cnt = stackalloc long[4];
        while ((k & mask) != 0)
        {
            ++steps;
            if (k == _primary) { k = 0; continue; }
            long j = k - (k > _primary ? 1 : 0);
            int c = (int)(_bwtData[(j >> 7 << 4) + 8 + ((j & 127) >> 4)] >> (int)((~j & 15) << 1)) & 3;
            Occ4(k, cnt);
            k = _l2[c] + cnt[c];
        }

        return steps + _sa[k / _saInterval];
    }

    private readonly struct Intv
    {
        public readonly long X0, X1, X2, Info;
        public Intv(long x0, long x1, long x2, long info) { X0 = x0; X1 = x1; X2 = x2; Info = info; }
        public long X(int i) => i == 0 ? X0 : X1;
        public Intv WithInfo(long info) => new(X0, X1, X2, info);
    }

    private Intv SetIntv(int c) => new(_l2[c] + 1, _l2[3 - c] + 1, _l2[c + 1] - _l2[c], 0);

    /// <summary><c>bwt_extend</c>.</summary>
    private void Extend(in Intv ik, bool isBack, Span<Intv> ok)
    {
        int ib = isBack ? 1 : 0, nb = 1 - ib;
        Span<long> tk = stackalloc long[4];
        Span<long> tl = stackalloc long[4];
        long xnb = ik.X(nb);
        Occ4(xnb - 1, tk);
        Occ4(xnb - 1 + ik.X2, tl);
        var nbv = new long[4];
        var x2 = new long[4];
        for (int i = 0; i < 4; i++) { nbv[i] = _l2[i] + 1 + tk[i]; x2[i] = tl[i] - tk[i]; }
        var ibv = new long[4];
        ibv[3] = ik.X(ib) + (xnb <= _primary && xnb + ik.X2 - 1 >= _primary ? 1 : 0);
        ibv[2] = ibv[3] + x2[3];
        ibv[1] = ibv[2] + x2[2];
        ibv[0] = ibv[1] + x2[1];
        for (int i = 0; i < 4; i++)
        {
            long x0 = ib == 0 ? ibv[i] : nbv[i];
            long x1 = ib == 0 ? nbv[i] : ibv[i];
            ok[i] = new Intv(x0, x1, x2[i], 0);
        }
    }

    /// <summary><c>bwt_smem1a</c> (<c>bwt_smem1</c> = max_intv 0): the SMEMs that cover query position <paramref name="x"/>; returns the next position to start from.</summary>
    private int Smem1a(int len, byte[] q, int x, long minIntv, ulong maxIntv, List<Intv> mem)
    {
        mem.Clear();
        if (q[x] > 3) return x + 1;
        if (minIntv < 1) minIntv = 1;
        var prev = new List<Intv>();
        var curr = new List<Intv>();
        Span<Intv> ok = stackalloc Intv[4];
        var ik = SetIntv(q[x]).WithInfo(x + 1);
        int i;
        for (i = x + 1; i < len; ++i)
        {
            if ((ulong)ik.X2 < maxIntv)
            {
                curr.Add(ik);
                break;
            }
            else if (q[i] < 4)
            {
                int c = 3 - q[i];
                Extend(ik, false, ok);
                if (ok[c].X2 != ik.X2)
                {
                    curr.Add(ik);
                    if (ok[c].X2 < minIntv) break;
                }

                ik = ok[c].WithInfo(i + 1);
            }
            else
            {
                curr.Add(ik);
                break;
            }
        }

        if (i == len) curr.Add(ik);
        curr.Reverse();
        int ret = (int)curr[0].Info;
        (prev, curr) = (curr, prev);
        for (i = x - 1; i >= -1; --i)
        {
            int c = -1;
            if (i >= 0 && q[i] < 4) c = q[i];
            curr.Clear();
            for (int j = 0; j < prev.Count; ++j)
            {
                var p = prev[j];
                if (c >= 0 && (ulong)ik.X2 >= maxIntv) Extend(p, true, ok);
                if (c < 0 || (ulong)ik.X2 < maxIntv || ok[c].X2 < minIntv)
                {
                    if (curr.Count == 0 && (mem.Count == 0 || i + 1 < (mem[^1].Info >> 32)))
                    {
                        ik = p.WithInfo(p.Info | ((long)(i + 1) << 32));
                        mem.Add(ik);
                    }
                }
                else if (curr.Count == 0 || ok[c].X2 != curr[^1].X2)
                {
                    curr.Add(ok[c].WithInfo(p.Info));
                }
            }

            if (curr.Count == 0) break;
            (prev, curr) = (curr, prev);
        }

        mem.Reverse();
        return ret;
    }

    /// <summary><c>bwt_seed_strategy1</c>.</summary>
    private int SeedStrategy1(int len, byte[] q, int x, int minLen, long maxIntv, out Intv mem)
    {
        mem = default;
        if (q[x] > 3) return x + 1;
        var ik = SetIntv(q[x]);
        Span<Intv> ok = stackalloc Intv[4];
        for (int i = x + 1; i < len; ++i)
        {
            if (q[i] < 4)
            {
                int c = 3 - q[i];
                Extend(ik, false, ok);
                if (ok[c].X2 < maxIntv && i - x >= minLen)
                {
                    mem = ok[c].WithInfo(((long)x << 32) | (uint)(i + 1));
                    return i + 1;
                }

                ik = ok[c];
            }
            else
            {
                return i + 1;
            }
        }

        return len;
    }

    // ------------------------------------------------------------------ reference access
    private long Depos(long pos, out bool isRev)
    {
        isRev = pos >= _lPac;
        return isRev ? (_lPac << 1) - 1 - pos : pos;
    }

    private int Pos2Rid(long posF)
    {
        if (posF >= _lPac) return -1;
        int left = 0, mid = 0, right = _names.Length;
        while (left < right)
        {
            mid = (left + right) >> 1;
            if (posF >= _offsets[mid])
            {
                if (mid == _names.Length - 1) break;
                if (posF < _offsets[mid + 1]) break;
                left = mid + 1;
            }
            else
            {
                right = mid;
            }
        }

        return mid;
    }

    private int Intv2Rid(long rb, long re)
    {
        if (rb < _lPac && re > _lPac) return -2;
        int ridB = Pos2Rid(Depos(rb, out _));
        int ridE = rb < re ? Pos2Rid(Depos(re - 1, out _)) : ridB;
        return ridB == ridE ? ridB : -1;
    }

    /// <summary><c>bns_get_seq</c>.</summary>
    private byte[] GetSeq(long beg, long end)
    {
        if (end < beg) (beg, end) = (end, beg);
        if (end > _lPac << 1) end = _lPac << 1;
        if (beg < 0) beg = 0;
        if (beg >= _lPac || end <= _lPac)
        {
            var seq = new byte[end - beg];
            int l = 0;
            if (beg >= _lPac)
            {
                long begF = (_lPac << 1) - 1 - end, endF = (_lPac << 1) - 1 - beg;
                for (long k = endF; k > begF; --k) seq[l++] = (byte)(3 - PacBase(k));
            }
            else
            {
                for (long k = beg; k < end; ++k) seq[l++] = PacBase(k);
            }

            return seq;
        }

        return Array.Empty<byte>();
    }

    /// <summary><c>bns_fetch_seq</c>: the reference around <paramref name="mid"/> clipped to its sequence; beg / end are updated.</summary>
    private byte[] FetchSeq(ref long beg, long mid, ref long end, out int rid)
    {
        if (end < beg) (beg, end) = (end, beg);
        rid = Pos2Rid(Depos(mid, out bool isRev));
        long farBeg = _offsets[rid], farEnd = farBeg + _lengths[rid];
        if (isRev)
        {
            long t = farBeg;
            farBeg = (_lPac << 1) - farEnd;
            farEnd = (_lPac << 1) - t;
        }

        beg = beg > farBeg ? beg : farBeg;
        end = end < farEnd ? end : farEnd;
        var seq = GetSeq(beg, end);
        if (seq.Length != end - beg) throw new InvalidOperationException("assert(seq && *end - *beg == len) failed.");
        return seq;
    }

    // ------------------------------------------------------------------ seeding
    private void CollectIntv(BwaMemOptions opt, int len, byte[] seq, List<Intv> memList)
    {
        int startWidth = 1;
        int splitLen = (int)(opt.MinSeedLength * opt.SplitFactor + .499);
        memList.Clear();
        var mem1 = new List<Intv>();
        int x = 0;
        while (x < len)
        {
            if (seq[x] < 4)
            {
                x = Smem1a(len, seq, x, startWidth, 0, mem1);
                foreach (var p in mem1)
                {
                    int slen = (int)((uint)p.Info - (p.Info >> 32));
                    if (slen >= opt.MinSeedLength) memList.Add(p);
                }
            }
            else
            {
                ++x;
            }
        }

        int oldN = memList.Count;
        for (int k = 0; k < oldN; ++k)
        {
            var p = memList[k];
            int start = (int)(p.Info >> 32), end = (int)p.Info;
            if (end - start < splitLen || p.X2 > opt.SplitWidth) continue;
            Smem1a(len, seq, (start + end) >> 1, p.X2 + 1, 0, mem1);
            foreach (var m in mem1)
                if ((int)((uint)m.Info - (m.Info >> 32)) >= opt.MinSeedLength) memList.Add(m);
        }

        if (opt.MaxMemIntv > 0)
        {
            x = 0;
            while (x < len)
            {
                if (seq[x] < 4)
                {
                    x = SeedStrategy1(len, seq, x, opt.MinSeedLength, opt.MaxMemIntv, out var m);
                    if (m.X2 > 0) memList.Add(m);
                }
                else
                {
                    ++x;
                }
            }
        }

        var arr = memList.ToArray();
        BwaKsort.IntroSort(arr, arr.Length, static (a, b) => a.Info < b.Info);
        memList.Clear();
        memList.AddRange(arr);
    }

    // ------------------------------------------------------------------ chaining
    private struct Seed { public long Rbeg; public int Qbeg, Len, Score; }

    private sealed class Chain
    {
        public List<Seed> Seeds = new();
        public int First, Rid;
        public uint W;
        public int Kept;
        public bool IsAlt;
        public float FracRep;
        public long Pos;
    }

    private bool TestAndMerge(BwaMemOptions opt, Chain c, Seed p, int seedRid)
    {
        var last = c.Seeds[^1];
        long qend = last.Qbeg + last.Len, rend = last.Rbeg + last.Len;
        if (seedRid != c.Rid) return false;
        if (p.Qbeg >= c.Seeds[0].Qbeg && p.Qbeg + p.Len <= qend && p.Rbeg >= c.Seeds[0].Rbeg && p.Rbeg + p.Len <= rend) return true;
        if ((last.Rbeg < _lPac || c.Seeds[0].Rbeg < _lPac) && p.Rbeg >= _lPac) return false;
        long x = p.Qbeg - last.Qbeg, y = p.Rbeg - last.Rbeg;
        if (y >= 0 && x - y <= opt.BandWidth && y - x <= opt.BandWidth && x - last.Len < opt.MaxChainGap && y - last.Len < opt.MaxChainGap)
        {
            c.Seeds.Add(p);
            return true;
        }

        return false;
    }

    private static int ChainWeight(Chain c)
    {
        long end = 0;
        int w = 0;
        foreach (var s in c.Seeds)
        {
            if (s.Qbeg >= end) w += s.Len;
            else if (s.Qbeg + s.Len > end) w += (int)(s.Qbeg + s.Len - end);
            end = end > s.Qbeg + s.Len ? end : s.Qbeg + s.Len;
        }

        int tmp = w;
        w = 0;
        end = 0;
        foreach (var s in c.Seeds)
        {
            if (s.Rbeg >= end) w += s.Len;
            else if (s.Rbeg + s.Len > end) w += (int)(s.Rbeg + s.Len - end);
            end = end > s.Rbeg + s.Len ? end : s.Rbeg + s.Len;
        }

        w = w < tmp ? w : tmp;
        return w < 1 << 30 ? w : (1 << 30) - 1;
    }

    private List<Chain> MakeChains(BwaMemOptions opt, int len, byte[] seq)
    {
        var chains = new List<Chain>();
        if (len < opt.MinSeedLength) return chains;
        var memList = new List<Intv>();
        CollectIntv(opt, len, seq, memList);
        int b = 0, e = 0, lRep = 0;
        foreach (var p in memList)
        {
            int sb = (int)(p.Info >> 32), se = (int)(uint)p.Info;
            if (p.X2 <= opt.MaxOcc) continue;
            if (sb > e) { lRep += e - b; b = sb; e = se; }
            else e = e > se ? e : se;
        }

        lRep += e - b;
        var tree = new ChainTree();         // ordered by Pos
        foreach (var p in memList)
        {
            int slen = (int)((uint)p.Info - (p.Info >> 32));
            long step = p.X2 > opt.MaxOcc ? p.X2 / opt.MaxOcc : 1;
            long count = 0;
            for (long k = 0; k < p.X2 && count < opt.MaxOcc; k += step, ++count)
            {
                var s = new Seed { Rbeg = SuffixArrayAt(p.X0 + k), Qbeg = (int)(p.Info >> 32), Score = slen, Len = slen };
                long tmpPos = s.Rbeg;
                int rid = Intv2Rid(s.Rbeg, s.Rbeg + s.Len);
                if (rid < 0) continue;
                var lower = tree.Lower(tmpPos);         // kb_intervalp: the closest chain at or before the seed
                if (lower is null || !TestAndMerge(opt, lower, s, rid))
                {
                    var c = new Chain { Pos = tmpPos, Rid = rid, IsAlt = _isAlt[rid] };
                    c.Seeds.Add(s);
                    tree.Put(c);
                }
            }
        }

        var chainsByPos = tree.InOrder();
        foreach (var c in chainsByPos) c.FracRep = (float)lRep / len;
        return chainsByPos;
    }

    /// <summary>
    /// The B-tree of <c>kbtree.h</c> (MIT, Attractive Chaos) as <c>mem_chain</c> instantiates it: minimum degree 5
    /// (<c>KB_DEFAULT_SIZE</c> 512 bytes, 40-byte <c>mem_chain_t</c> keys). Chains with equal positions are neighbours whose
    /// order, and which of them a new seed is compared with, depend on the node layout.
    /// </summary>
    private sealed class ChainTree
    {
        private const int Degree = 5, MaxKeys = 2 * Degree - 1;

        private sealed class Node
        {
            public readonly List<Chain> Keys = new(MaxKeys);
            public List<Node>? Children;
        }

        private Node _root = new();

        // __kb_getp_aux: the first key equal to pos (equal = true), else the last key before it (-1: none).
        private static int Find(Node x, long pos, out bool equal)
        {
            int begin = 0, end = x.Keys.Count;
            while (begin < end)
            {
                int mid = (begin + end) >> 1;
                if (x.Keys[mid].Pos < pos) begin = mid + 1; else end = mid;
            }

            equal = begin < x.Keys.Count && x.Keys[begin].Pos == pos;
            return equal ? begin : begin - 1;
        }

        public Chain? Lower(long pos)
        {
            Chain? lower = null;
            for (Node? x = _root; x != null;)
            {
                int i = Find(x, pos, out bool equal);
                if (i >= 0) lower = x.Keys[i];
                if (equal) break;
                x = x.Children?[i + 1];
            }

            return lower;
        }

        public void Put(Chain chain)
        {
            var x = _root;
            if (x.Keys.Count == MaxKeys)
            {
                _root = new Node { Children = new List<Node> { x } };
                Split(_root, 0);
                x = _root;
            }

            while (x.Children != null)
            {
                int i = Find(x, chain.Pos, out _) + 1;
                if (x.Children[i].Keys.Count == MaxKeys)
                {
                    Split(x, i);
                    if (chain.Pos > x.Keys[i].Pos) ++i;
                }

                x = x.Children[i];
            }

            x.Keys.Insert(Find(x, chain.Pos, out _) + 1, chain);
        }

        private static void Split(Node parent, int i)
        {
            var y = parent.Children![i];
            var z = new Node();
            z.Keys.AddRange(y.Keys.GetRange(Degree, Degree - 1));
            var median = y.Keys[Degree - 1];
            y.Keys.RemoveRange(Degree - 1, Degree);
            if (y.Children != null)
            {
                z.Children = y.Children.GetRange(Degree, Degree);
                y.Children.RemoveRange(Degree, Degree);
            }

            parent.Children.Insert(i + 1, z);
            parent.Keys.Insert(i, median);
        }

        public List<Chain> InOrder()
        {
            var result = new List<Chain>();
            Walk(_root);
            return result;

            void Walk(Node x)
            {
                for (int i = 0; i < x.Keys.Count; i++)
                {
                    if (x.Children != null) Walk(x.Children[i]);
                    result.Add(x.Keys[i]);
                }

                if (x.Children != null) Walk(x.Children[x.Keys.Count]);
            }
        }
    }

    private static int ChainBeg(Chain c) => c.Seeds[0].Qbeg;
    private static int ChainEnd(Chain c) => c.Seeds[^1].Qbeg + c.Seeds[^1].Len;

    /// <summary><c>mem_chain_flt</c>: drops light chains and chains shadowed by a heavier overlapping one.</summary>
    private static List<Chain> FilterChains(BwaMemOptions opt, List<Chain> chains)
    {
        if (chains.Count == 0) return chains;
        var kept0 = new List<Chain>();
        foreach (var c in chains)
        {
            c.First = -1; c.Kept = 0;
            c.W = (uint)ChainWeight(c);
            if (c.W >= opt.MinChainWeight) kept0.Add(c);
        }

        var a = kept0.ToArray();
        int n = a.Length;
        BwaKsort.IntroSort(a, n, static (x, y) => x.W > y.W);
        var picked = new List<int>();
        if (n == 0) return new List<Chain>();
        a[0].Kept = 3;
        picked.Add(0);
        for (int i = 1; i < n; ++i)
        {
            bool largeOvlp = false;
            int k;
            for (k = 0; k < picked.Count; ++k)
            {
                int j = picked[k];
                int bMax = ChainBeg(a[j]) > ChainBeg(a[i]) ? ChainBeg(a[j]) : ChainBeg(a[i]);
                int eMin = ChainEnd(a[j]) < ChainEnd(a[i]) ? ChainEnd(a[j]) : ChainEnd(a[i]);
                if (eMin > bMax && (!a[j].IsAlt || a[i].IsAlt))
                {
                    int li = ChainEnd(a[i]) - ChainBeg(a[i]);
                    int lj = ChainEnd(a[j]) - ChainBeg(a[j]);
                    int minL = li < lj ? li : lj;
                    if (eMin - bMax >= minL * opt.MaskLevel && minL < opt.MaxChainGap)
                    {
                        largeOvlp = true;
                        if (a[j].First < 0) a[j].First = i;
                        if (a[i].W < a[j].W * opt.DropRatio && a[j].W - a[i].W >= opt.MinSeedLength << 1) break;
                    }
                }
            }

            if (k == picked.Count)
            {
                picked.Add(i);
                a[i].Kept = largeOvlp ? 2 : 3;
            }
        }

        foreach (int idx in picked)
            if (a[idx].First >= 0) a[a[idx].First].Kept = 1;
        int kk = 0, ii;
        for (ii = 0; ii < n; ++ii)
        {
            if (a[ii].Kept == 0 || a[ii].Kept == 3) continue;
            if (++kk >= opt.MaxChainExtend) break;
        }

        for (; ii < n; ++ii)
            if (a[ii].Kept < 3) a[ii].Kept = 0;
        var result = new List<Chain>();
        for (int i2 = 0; i2 < n; ++i2)
            if (a[i2].Kept != 0) result.Add(a[i2]);
        return result;
    }

    private const int MemShortExt = 50, MemShortLen = 200;
    private const float MemHspCoef = 1.1f, MemMinscCoef = 5.5f, MemSeedswCoef = 0.05f;

    /// <summary><c>mem_seed_sw</c>: a local alignment score of a short seed in its 50-base surroundings, -1 when it is not needed.</summary>
    private int SeedSw(BwaMemOptions opt, sbyte[] mat, int lQuery, byte[] query, Seed s)
    {
        if (s.Len >= MemShortLen) return -1;
        int qb = s.Qbeg, qe = s.Qbeg + s.Len;
        long rb = s.Rbeg, re = s.Rbeg + s.Len;
        long mid = (rb + re) >> 1;
        qb -= MemShortExt; qb = qb > 0 ? qb : 0;
        qe += MemShortExt; qe = qe < lQuery ? qe : lQuery;
        rb -= MemShortExt; rb = rb > 0 ? rb : 0;
        re += MemShortExt; re = re < _lPac << 1 ? re : _lPac << 1;
        if (rb < _lPac && _lPac < re)
        {
            if (mid < _lPac) re = _lPac; else rb = _lPac;
        }

        if (qe - qb >= MemShortLen || re - rb >= MemShortLen) return -1;
        var rseq = FetchSeq(ref rb, mid, ref re, out _);
        return BwaMemKsw.LocalScore(qe - qb, query.AsSpan(qb, qe - qb), (int)(re - rb), rseq, 5, mat, opt.GapOpenDeletion, opt.GapExtendDeletion, opt.GapOpenInsertion, opt.GapExtendInsertion);
    }

    private void FilterChainedSeeds(BwaMemOptions opt, sbyte[] mat, int lQuery, byte[] query, List<Chain> chains)
    {
        double minL = opt.MinChainWeight != 0 ? MemHspCoef * opt.MinChainWeight : MemMinscCoef * Math.Log(lQuery);
        int minHspScore = (int)(opt.MatchScore * minL + .499);
        if (minL > MemSeedswCoef * lQuery) return;
        foreach (var c in chains)
        {
            var kept = new List<Seed>();
            foreach (var seed in c.Seeds)
            {
                var s = seed;
                s.Score = SeedSw(opt, mat, lQuery, query, s);
                if (s.Score < 0 || s.Score >= minHspScore)
                {
                    s.Score = s.Score < 0 ? s.Len * opt.MatchScore : s.Score;
                    kept.Add(s);
                }
            }

            c.Seeds = kept;
        }
    }

    // ------------------------------------------------------------------ extension
    private sealed class Reg
    {
        public long Rb, Re;
        public int Qb, Qe, Rid, Score, Truesc, Sub, AltSc, Csub, SubN, W, Seedcov, Secondary, SecondaryAll, Seedlen0, NComp;
        public float FracRep;
        public ulong Hash;
        public bool IsAlt;
    }

    private static int CalMaxGap(BwaMemOptions opt, int qlen)
    {
        int lDel = (int)((double)(qlen * opt.MatchScore - opt.GapOpenDeletion) / opt.GapExtendDeletion + 1.0);
        int lIns = (int)((double)(qlen * opt.MatchScore - opt.GapOpenInsertion) / opt.GapExtendInsertion + 1.0);
        int l = lDel > lIns ? lDel : lIns;
        l = l > 1 ? l : 1;
        return l < opt.BandWidth << 1 ? l : opt.BandWidth << 1;
    }

    private const int MaxBandTry = 2;

    /// <summary><c>mem_chain2aln</c>.</summary>
    private void Chain2Aln(BwaMemOptions opt, sbyte[] mat, int lQuery, byte[] query, Chain c, List<Reg> av)
    {
        if (c.Seeds.Count == 0) return;
        long[] rmax = { _lPac << 1, 0 };
        long max = 0;
        foreach (var t in c.Seeds)
        {
            long b = t.Rbeg - (t.Qbeg + CalMaxGap(opt, t.Qbeg));
            long e = t.Rbeg + t.Len + ((lQuery - t.Qbeg - t.Len) + CalMaxGap(opt, lQuery - t.Qbeg - t.Len));
            rmax[0] = rmax[0] < b ? rmax[0] : b;
            rmax[1] = rmax[1] > e ? rmax[1] : e;
            if (t.Len > max) max = t.Len;
        }

        rmax[0] = rmax[0] > 0 ? rmax[0] : 0;
        rmax[1] = rmax[1] < _lPac << 1 ? rmax[1] : _lPac << 1;
        if (rmax[0] < _lPac && _lPac < rmax[1])
        {
            if (c.Seeds[0].Rbeg < _lPac) rmax[1] = _lPac; else rmax[0] = _lPac;
        }

        var rseq = FetchSeq(ref rmax[0], c.Seeds[0].Rbeg, ref rmax[1], out int rid);
        if (c.Rid != rid) throw new InvalidOperationException("assert(c->rid == rid) failed.");
        int n = c.Seeds.Count;
        var srt = new ulong[n];
        for (int i = 0; i < n; i++) srt[i] = ((ulong)(uint)c.Seeds[i].Score << 32) | (uint)i;
        BwaKsort.IntroSort(srt, n, static (x, y) => x < y);
        int[] aw = new int[2];
        for (int k = n - 1; k >= 0; --k)
        {
            var s = c.Seeds[(int)(uint)srt[k]];
            int i;
            for (i = 0; i < av.Count; ++i)
            {
                var p = av[i];
                if (s.Rbeg < p.Rb || s.Rbeg + s.Len > p.Re || s.Qbeg < p.Qb || s.Qbeg + s.Len > p.Qe) continue;
                if (s.Len - p.Seedlen0 > .1 * lQuery) continue;
                long qd = s.Qbeg - p.Qb, rd = s.Rbeg - p.Rb;
                int maxGap = CalMaxGap(opt, (int)(qd < rd ? qd : rd));
                int w = maxGap < p.W ? maxGap : p.W;
                if (qd - rd < w && rd - qd < w) break;
                qd = p.Qe - (s.Qbeg + s.Len); rd = p.Re - (s.Rbeg + s.Len);
                maxGap = CalMaxGap(opt, (int)(qd < rd ? qd : rd));
                w = maxGap < p.W ? maxGap : p.W;
                if (qd - rd < w && rd - qd < w) break;
            }

            if (i < av.Count)
            {
                for (i = k + 1; i < n; ++i)
                {
                    if (srt[i] == 0) continue;
                    var t = c.Seeds[(int)(uint)srt[i]];
                    if (t.Len < s.Len * .95) continue;
                    if (s.Qbeg <= t.Qbeg && s.Qbeg + s.Len - t.Qbeg >= s.Len >> 2 && t.Qbeg - s.Qbeg != t.Rbeg - s.Rbeg) break;
                    if (t.Qbeg <= s.Qbeg && t.Qbeg + t.Len - s.Qbeg >= s.Len >> 2 && s.Qbeg - t.Qbeg != s.Rbeg - t.Rbeg) break;
                }

                if (i == n)
                {
                    srt[k] = 0;
                    continue;
                }
            }

            var a = new Reg { W = opt.BandWidth, Score = -1, Truesc = -1, Rid = c.Rid };
            aw[0] = aw[1] = opt.BandWidth;
            av.Add(a);
            int[] maxOff = new int[2];
            if (s.Qbeg != 0)
            {
                var qs = new byte[s.Qbeg];
                for (i = 0; i < s.Qbeg; ++i) qs[i] = query[s.Qbeg - 1 - i];
                long tmp = s.Rbeg - rmax[0];
                var rs = new byte[tmp];
                for (i = 0; i < tmp; ++i) rs[i] = rseq[tmp - 1 - i];
                BwaMemKsw.ExtendResult r = default;
                for (i = 0; i < MaxBandTry; ++i)
                {
                    int prev = a.Score;
                    aw[0] = opt.BandWidth << i;
                    r = BwaMemKsw.Extend(s.Qbeg, qs, (int)tmp, rs, 5, mat, opt.GapOpenDeletion, opt.GapExtendDeletion, opt.GapOpenInsertion, opt.GapExtendInsertion, aw[0], opt.ClipPenalty5, opt.ZDrop, s.Len * opt.MatchScore);
                    a.Score = r.Score;
                    maxOff[0] = r.MaxOffset;
                    if (a.Score == prev || maxOff[0] < (aw[0] >> 1) + (aw[0] >> 2)) break;
                }

                if (r.GlobalScore <= 0 || r.GlobalScore <= a.Score - opt.ClipPenalty5)
                {
                    a.Qb = s.Qbeg - r.QueryEnd; a.Rb = s.Rbeg - r.TargetEnd;
                    a.Truesc = a.Score;
                }
                else
                {
                    a.Qb = 0; a.Rb = s.Rbeg - r.GlobalTargetEnd;
                    a.Truesc = r.GlobalScore;
                }
            }
            else
            {
                a.Score = a.Truesc = s.Len * opt.MatchScore; a.Qb = 0; a.Rb = s.Rbeg;
            }

            if (s.Qbeg + s.Len != lQuery)
            {
                int qe = s.Qbeg + s.Len;
                long re = s.Rbeg + s.Len - rmax[0];
                int sc0 = a.Score;
                BwaMemKsw.ExtendResult r = default;
                for (i = 0; i < MaxBandTry; ++i)
                {
                    int prev = a.Score;
                    aw[1] = opt.BandWidth << i;
                    r = BwaMemKsw.Extend(lQuery - qe, query.AsSpan(qe), (int)(rmax[1] - rmax[0] - re), rseq.AsSpan((int)re), 5, mat, opt.GapOpenDeletion, opt.GapExtendDeletion, opt.GapOpenInsertion, opt.GapExtendInsertion, aw[1], opt.ClipPenalty3, opt.ZDrop, sc0);
                    a.Score = r.Score;
                    maxOff[1] = r.MaxOffset;
                    if (a.Score == prev || maxOff[1] < (aw[1] >> 1) + (aw[1] >> 2)) break;
                }

                if (r.GlobalScore <= 0 || r.GlobalScore <= a.Score - opt.ClipPenalty3)
                {
                    a.Qe = qe + r.QueryEnd; a.Re = rmax[0] + re + r.TargetEnd;
                    a.Truesc += a.Score - sc0;
                }
                else
                {
                    a.Qe = lQuery; a.Re = rmax[0] + re + r.GlobalTargetEnd;
                    a.Truesc += r.GlobalScore - sc0;
                }
            }
            else
            {
                a.Qe = lQuery; a.Re = s.Rbeg + s.Len;
            }

            a.Seedcov = 0;
            foreach (var t in c.Seeds)
                if (t.Qbeg >= a.Qb && t.Qbeg + t.Len <= a.Qe && t.Rbeg >= a.Rb && t.Rbeg + t.Len <= a.Re) a.Seedcov += t.Len;
            a.W = aw[0] > aw[1] ? aw[0] : aw[1];
            a.Seedlen0 = s.Len;
            a.FracRep = c.FracRep;
        }
    }

    // ------------------------------------------------------------------ de-duplication, primary marking
    private const float PatchMaxRBw = 0.05f, PatchMinScRatio = 0.90f;

    /// <summary><c>mem_patch_reg</c>: the score of the global alignment of two collinear regions, 0 when they should not be merged.</summary>
    private int PatchReg(BwaMemOptions opt, sbyte[] mat, byte[] query, Reg a, Reg b, out int wOut)
    {
        wOut = 0;
        if (a.Rb < _lPac && b.Rb >= _lPac) return 0;
        if (a.Qb >= b.Qb || a.Qe >= b.Qe || a.Re >= b.Re) return 0;
        int w = (int)((a.Re - b.Rb) - (a.Qe - b.Qb));
        w = w > 0 ? w : -w;
        double r = (double)(a.Re - b.Rb) / (b.Re - a.Rb) - (double)(a.Qe - b.Qb) / (b.Qe - a.Qb);
        r = r > 0.0 ? r : -r;
        if (a.Re < b.Rb || a.Qe < b.Qb)
        {
            if (w > opt.BandWidth << 1 || r >= PatchMaxRBw) return 0;
        }
        else if (w > opt.BandWidth << 2 || r >= PatchMaxRBw * 2)
        {
            return 0;
        }

        w += a.W + b.W;
        w = w < opt.BandWidth << 2 ? w : opt.BandWidth << 2;
        GenCigar(opt, mat, w, b.Qe - a.Qb, query, a.Qb, a.Rb, b.Re, null, out int score, out _, out _);
        int qs = (int)((double)(b.Qe - a.Qb) / ((b.Qe - b.Qb) + (a.Qe - a.Qb)) * (b.Score + a.Score) + .499);
        int rs = (int)((double)(b.Re - a.Rb) / ((b.Re - b.Rb) + (a.Re - a.Rb)) * (b.Score + a.Score) + .499);
        if ((double)score / (qs > rs ? qs : rs) < PatchMinScRatio) return 0;
        wOut = w;
        return score;
    }

    /// <summary><c>mem_sort_dedup_patch</c>.</summary>
    private int SortDedupPatch(BwaMemOptions opt, sbyte[] mat, byte[]? query, int n, Reg[] a)
    {
        if (n <= 1) return n;
        BwaKsort.IntroSort(a, n, static (x, y) => x.Re < y.Re);
        for (int i = 0; i < n; ++i) a[i].NComp = 1;
        for (int i = 1; i < n; ++i)
        {
            var p = a[i];
            if (p.Rid != a[i - 1].Rid || p.Rb >= a[i - 1].Re + opt.MaxChainGap) continue;
            for (int j = i - 1; j >= 0 && p.Rid == a[j].Rid && p.Rb < a[j].Re + opt.MaxChainGap; --j)
            {
                var q = a[j];
                if (q.Qe == q.Qb) continue;
                long or = q.Re - p.Rb;
                long oq = q.Qb < p.Qb ? q.Qe - p.Qb : p.Qe - q.Qb;
                long mr = q.Re - q.Rb < p.Re - p.Rb ? q.Re - q.Rb : p.Re - p.Rb;
                long mq = q.Qe - q.Qb < p.Qe - p.Qb ? q.Qe - q.Qb : p.Qe - p.Qb;
                if (or > opt.MaskLevelRedundant * mr && oq > opt.MaskLevelRedundant * mq)
                {
                    if (p.Score < q.Score)
                    {
                        p.Qe = p.Qb;
                        break;
                    }

                    q.Qe = q.Qb;
                }
                else if (query != null && q.Rb < p.Rb)          // mate rescue passes no query: mem_patch_reg is skipped
                {
                    int score = PatchReg(opt, mat, query, q, p, out int w);
                    if (score > 0)
                    {
                        p.NComp += q.NComp + 1;
                        p.Seedcov = p.Seedcov > q.Seedcov ? p.Seedcov : q.Seedcov;
                        p.Sub = p.Sub > q.Sub ? p.Sub : q.Sub;
                        p.Csub = p.Csub > q.Csub ? p.Csub : q.Csub;
                        p.Qb = q.Qb; p.Rb = q.Rb;
                        p.Truesc = p.Score = score;
                        p.W = w;
                        q.Qb = q.Qe;
                    }
                }
            }
        }

        int m = 0;
        for (int i = 0; i < n; ++i)
            if (a[i].Qe > a[i].Qb) a[m++] = a[i];
        n = m;
        BwaKsort.IntroSort(a, n, static (x, y) => x.Score > y.Score || (x.Score == y.Score && (x.Rb < y.Rb || (x.Rb == y.Rb && x.Qb < y.Qb))));
        for (int i = 1; i < n; ++i)
            if (a[i].Score == a[i - 1].Score && a[i].Rb == a[i - 1].Rb && a[i].Qb == a[i - 1].Qb) a[i].Qe = a[i].Qb;
        m = 1;
        for (int i = 1; i < n; ++i)
            if (a[i].Qe > a[i].Qb) a[m++] = a[i];
        return m;
    }

    /// <summary><c>hash_64</c> of <c>utils.h</c>.</summary>
    internal static ulong Hash64(ulong key)
    {
        key += ~(key << 32);
        key ^= key >> 22;
        key += ~(key << 13);
        key ^= key >> 8;
        key += key << 3;
        key ^= key >> 15;
        key += ~(key << 27);
        key ^= key >> 31;
        return key;
    }

    private static void MarkPrimaryCore(BwaMemOptions opt, int n, Reg[] a, List<int> z)
    {
        int tmp = opt.MatchScore + opt.MismatchPenalty;
        tmp = opt.GapOpenDeletion + opt.GapExtendDeletion > tmp ? opt.GapOpenDeletion + opt.GapExtendDeletion : tmp;
        tmp = opt.GapOpenInsertion + opt.GapExtendInsertion > tmp ? opt.GapOpenInsertion + opt.GapExtendInsertion : tmp;
        z.Clear();
        z.Add(0);
        for (int i = 1; i < n; ++i)
        {
            int k;
            for (k = 0; k < z.Count; ++k)
            {
                int j = z[k];
                int bMax = a[j].Qb > a[i].Qb ? a[j].Qb : a[i].Qb;
                int eMin = a[j].Qe < a[i].Qe ? a[j].Qe : a[i].Qe;
                if (eMin > bMax)
                {
                    int minL = a[i].Qe - a[i].Qb < a[j].Qe - a[j].Qb ? a[i].Qe - a[i].Qb : a[j].Qe - a[j].Qb;
                    if (eMin - bMax >= minL * opt.MaskLevel)
                    {
                        if (a[j].Sub == 0) a[j].Sub = a[i].Score;
                        if (a[j].Score - a[i].Score <= tmp && (a[j].IsAlt || !a[i].IsAlt)) ++a[j].SubN;
                        break;
                    }
                }
            }

            if (k == z.Count) z.Add(i);
            else a[i].Secondary = z[k];
        }
    }

    /// <summary>
    /// <c>mem_mark_primary_se</c>: ranks the regions, marks the secondary ones and, when there are ALT hits, marks them again among the primary-assembly regions only.
    /// Returns <c>n_pri</c>, the number of primary-assembly regions (they come first).
    /// </summary>
    private static int MarkPrimary(BwaMemOptions opt, int n, Reg[] a, long id)
    {
        if (n == 0) return 0;
        int nPri = 0;
        for (int i = 0; i < n; ++i)
        {
            a[i].Sub = a[i].AltSc = 0; a[i].Secondary = a[i].SecondaryAll = -1;
            a[i].Hash = Hash64((ulong)(id + i));
            if (!a[i].IsAlt) ++nPri;
        }

        BwaKsort.IntroSort(a, n, static (x, y) => x.Score > y.Score || (x.Score == y.Score && ((!x.IsAlt && y.IsAlt) || (x.IsAlt == y.IsAlt && x.Hash < y.Hash))));
        var z = new List<int>();
        MarkPrimaryCore(opt, n, a, z);
        for (int i = 0; i < n; ++i)
        {
            var p = a[i];
            p.SecondaryAll = i;              // the rank of the first round
            if (!p.IsAlt && p.Secondary >= 0 && a[p.Secondary].IsAlt) p.AltSc = a[p.Secondary].Score;
        }

        if (nPri < n)
        {
            if (nPri > 0)
                BwaKsort.IntroSort(a, n, static (x, y) => (!x.IsAlt && y.IsAlt) || (x.IsAlt == y.IsAlt && (x.Score > y.Score || (x.Score == y.Score && x.Hash < y.Hash))));
            var rank = new int[n];
            for (int i = 0; i < n; ++i) rank[a[i].SecondaryAll] = i;
            for (int i = 0; i < n; ++i)
            {
                if (a[i].Secondary >= 0)
                {
                    a[i].SecondaryAll = rank[a[i].Secondary];
                    if (a[i].IsAlt) a[i].Secondary = int.MaxValue;
                }
                else
                {
                    a[i].SecondaryAll = -1;
                }
            }

            if (nPri > 0)
            {
                for (int i = 0; i < nPri; ++i) { a[i].Sub = 0; a[i].Secondary = -1; }
                MarkPrimaryCore(opt, nPri, a, z);
            }
        }
        else
        {
            for (int i = 0; i < n; ++i) a[i].SecondaryAll = a[i].Secondary;
        }

        return nPri;
    }

    // ------------------------------------------------------------------ public API
    /// <summary>
    /// <c>mem_align1</c>: the alignment regions of one read (primary and secondary, best first). <paramref name="id"/> seeds the tie-breaking hash of <c>mem_mark_primary_se</c>: <c>bwa mem</c> passes the
    /// 0-based number of the read, the SPAdes <c>BWAIndex</c> passes <c>lrand48()</c>.
    /// </summary>
    /// <param name="read">The read; non-ACGT characters are ambiguous bases (code 4, they end every seed).</param>
    /// <param name="options">Options; <c>null</c> = <see cref="BwaMemOptions.Default"/>.</param>
    /// <param name="id">The read id (see above).</param>
    public IReadOnlyList<BwaMemRegion> Align(string read, BwaMemOptions? options = null, long id = 0)
    {
        ArgumentNullException.ThrowIfNull(read);
        var opt = options ?? BwaMemOptions.Default;
        var mat = opt.GetMatrix();
        var arr = AlignCore(opt, mat, Encode(read));
        MarkPrimary(opt, arr.Length, arr, id);
        var result = new List<BwaMemRegion>(arr.Length);
        foreach (var r in arr) result.Add(ToRegion(r));
        return result;
    }

    private static byte[] Encode(string read)
    {
        var seq = new byte[read.Length];
        for (int i = 0; i < read.Length; i++) seq[i] = (byte)Nt4(read[i]);
        return seq;
    }

    private static BwaMemRegion ToRegion(Reg r) =>
        new(r.Rb, r.Re, r.Qb, r.Qe, r.Rid, r.Score, r.Truesc, r.Sub, r.SubN, r.Csub, r.Secondary, r.Seedcov, r.W, r.FracRep) { IsAlt = r.IsAlt, AlternateScore = r.AltSc };

    /// <summary><c>mem_align1_core</c>: the regions of one encoded read, before primary marking.</summary>
    private Reg[] AlignCore(BwaMemOptions opt, sbyte[] mat, byte[] seq)
    {
        int len = seq.Length;
        var chains = MakeChains(opt, len, seq);
        chains = FilterChains(opt, chains);
        FilterChainedSeeds(opt, mat, len, seq, chains);
        var regs = new List<Reg>();
        foreach (var c in chains) Chain2Aln(opt, mat, len, seq, c, regs);
        var arr = regs.ToArray();
        int n = SortDedupPatch(opt, mat, seq, arr.Length, arr);
        Array.Resize(ref arr, n);
        foreach (var r in arr) r.IsAlt = _isAlt[r.Rid];
        return arr;
    }

    /// <summary>Position of a region start on its reference: (reference id, 0-based offset within the sequence, reverse strand); for a reverse-strand region the offset is that of the last aligned base (<c>bns_depos(re - 1)</c>).</summary>
    public (int ReferenceId, long Offset, bool Reverse) Locate(BwaMemRegion region)
    {
        ArgumentNullException.ThrowIfNull(region);
        long pos = Depos(region.ReferenceBegin < _lPac ? region.ReferenceBegin : region.ReferenceEnd - 1, out bool rev);
        return (region.ReferenceId, pos - _offsets[region.ReferenceId], rev);
    }

    /// <summary><c>mem_approx_mapq_se</c>.</summary>
    public static int ApproximateMapq(BwaMemRegion region, BwaMemOptions? options = null)
    {
        ArgumentNullException.ThrowIfNull(region);
        var opt = options ?? BwaMemOptions.Default;
        int sub = region.Sub != 0 ? region.Sub : opt.MinSeedLength * opt.MatchScore;
        sub = region.CompetitorScore > sub ? region.CompetitorScore : sub;
        if (sub >= region.Score) return 0;
        long l = region.QueryEnd - region.QueryBegin > region.ReferenceEnd - region.ReferenceBegin ? region.QueryEnd - region.QueryBegin : region.ReferenceEnd - region.ReferenceBegin;
        double identity = 1.0 - (double)(l * opt.MatchScore - region.Score) / (opt.MatchScore + opt.MismatchPenalty) / l;
        int mapq;
        if (region.Score == 0)
        {
            mapq = 0;
        }
        else
        {
            int fac = (int)Math.Log(opt.MapQCoefficientLength);         // mem_opt_t::mapQ_coef_fac is an int: log(50) = 3.91 becomes 3
            double tmp = l < opt.MapQCoefficientLength ? 1.0 : fac / Math.Log(l);
            tmp *= identity * identity;
            mapq = (int)(6.02 * (region.Score - sub) / opt.MatchScore * tmp * tmp + .499);
        }

        if (region.SubCount > 0) mapq -= (int)(4.343 * Math.Log(region.SubCount + 1) + .499);
        if (mapq > 60) mapq = 60;
        if (mapq < 0) mapq = 0;
        mapq = (int)(mapq * (1.0 - region.FractionRepetitive) + .499);
        return mapq;
    }

    /// <summary>The regions <c>mem_reg2sam</c> writes with <c>-a</c> (all alignments): score at least <c>T</c> and, for a secondary region, at least <c>drop_ratio</c> times the score of its primary.</summary>
    public static IReadOnlyList<BwaMemRegion> ReportedRegions(IReadOnlyList<BwaMemRegion> regions, BwaMemOptions? options = null)
    {
        ArgumentNullException.ThrowIfNull(regions);
        var opt = options ?? BwaMemOptions.Default;
        var res = new List<BwaMemRegion>();
        foreach (var p in regions)
        {
            int primaryScore = p.Secondary >= 0 && p.Secondary < int.MaxValue && !p.IsAlt ? regions[p.Secondary].Score : 0;
            if (IsReportedRegion(opt, p.Score, p.Secondary, p.IsAlt, primaryScore)) res.Add(p);
        }

        return res;
    }

    /// <summary>The region filter of <c>mem_reg2sam</c> with <c>-a</c>, shared with the SAM writer (which also drops every secondary region without <c>-a</c>).</summary>
    /// <param name="opt">Options (<c>T</c>, <c>drop_ratio</c>).</param>
    /// <param name="score">Score of the region.</param>
    /// <param name="secondary">Index of its primary region; negative for a primary region, <see cref="int.MaxValue"/> when the primary is not in the list.</param>
    /// <param name="isAlt">Whether the region is on an ALT contig.</param>
    /// <param name="primaryScore">Score of the region at <paramref name="secondary"/>; read only for a secondary, non-ALT region whose primary is in the list.</param>
    internal static bool IsReportedRegion(BwaMemOptions opt, int score, int secondary, bool isAlt, int primaryScore) =>
        score >= opt.MinOutputScore && (secondary < 0 || (!isAlt && (secondary == int.MaxValue || !(score < primaryScore * opt.DropRatio))));
}

/// <summary>The introspective sort of <c>ksort.h</c> (<c>ks_introsort</c>: median-of-three quicksort, comb sort when the depth is exhausted, insertion sort of the small runs); it is not stable, so ties are ordered as in the reference. The one port of the library: the BWA ports sort arrays, the fermi-lite port (Annotation) sorts the span of its lists.</summary>
internal static class BwaKsort
{
    internal static void IntroSort<T>(Span<T> a, int n, Func<T, T, bool> lt)
    {
        if (n < 1) return;
        if (n == 2)
        {
            if (lt(a[1], a[0])) (a[0], a[1]) = (a[1], a[0]);
            return;
        }

        int d = 2;
        while (1UL << d < (ulong)n) ++d;
        var stack = new (int Left, int Right, int Depth)[sizeof(long) * d + 2];
        int top = 0;
        int s = 0, t = n - 1;
        d <<= 1;
        while (true)
        {
            if (s < t)
            {
                if (--d == 0)
                {
                    CombSort(a, s, t - s + 1, lt);
                    t = s;
                    continue;
                }

                int i = s, j = t, k = i + ((j - i) >> 1) + 1;
                if (lt(a[k], a[i]))
                {
                    if (lt(a[k], a[j])) k = j;
                }
                else
                {
                    k = lt(a[j], a[i]) ? i : j;
                }

                T rp = a[k];
                if (k != t) (a[k], a[t]) = (a[t], a[k]);
                while (true)
                {
                    do ++i; while (lt(a[i], rp));
                    do --j; while (i <= j && lt(rp, a[j]));
                    if (j <= i) break;
                    (a[i], a[j]) = (a[j], a[i]);
                }

                (a[i], a[t]) = (a[t], a[i]);
                if (i - s > t - i)
                {
                    if (i - s > 16) stack[top++] = (s, i - 1, d);
                    s = t - i > 16 ? i + 1 : t;
                }
                else
                {
                    if (t - i > 16) stack[top++] = (i + 1, t, d);
                    t = i - s > 16 ? i - 1 : s;
                }
            }
            else
            {
                if (top == 0)
                {
                    InsertSort(a, 0, n, lt);
                    return;
                }

                (s, t, d) = stack[--top];
            }
        }
    }

    private static void InsertSort<T>(Span<T> a, int s, int tEnd, Func<T, T, bool> lt)
    {
        for (int i = s + 1; i < tEnd; ++i)
            for (int j = i; j > s && lt(a[j], a[j - 1]); --j) (a[j], a[j - 1]) = (a[j - 1], a[j]);
    }

    private static void CombSort<T>(Span<T> a, int start, int n, Func<T, T, bool> lt)
    {
        const double shrinkFactor = 1.2473309501039786540366528676643;
        bool doSwap;
        long gap = n;
        do
        {
            if (gap > 2)
            {
                gap = (long)(gap / shrinkFactor);
                if (gap == 9 || gap == 10) gap = 11;
            }

            doSwap = false;
            for (int i = start; i < start + n - gap; ++i)
            {
                int j = i + (int)gap;
                if (lt(a[j], a[i]))
                {
                    (a[i], a[j]) = (a[j], a[i]);
                    doSwap = true;
                }
            }
        }
        while (doSwap || gap > 2);
        if (gap != 1) InsertSort(a, start, start + n, lt);
    }
}

/// <summary><c>srand48</c> / <c>lrand48</c> of glibc: a 48-bit linear congruential generator (a = 0x5DEECE66D, c = 0xB) returning the top 31 bits.</summary>
internal sealed class BwaLrand48
{
    private ulong _x;

    /// <summary>The state of a process that never called <c>srand48</c>: glibc's zero-initialised <c>__libc_drand48_data</c> (X0 = 0; the first <c>lrand48()</c> is 0, then 2116118, 89401895, ...).</summary>
    public BwaLrand48() { _x = 0; }

    /// <summary><c>srand48(seed)</c>.</summary>
    public BwaLrand48(uint seed) { _x = ((ulong)seed << 16) | 0x330EUL; }

    /// <summary><c>drand48()</c>: the same sequence as <see cref="Next"/>, all 48 bits as a fraction of 1.</summary>
    public double NextDouble()
    {
        Next();
        return _x * (1.0 / (1UL << 48));
    }

    /// <summary><c>lrand48()</c>.</summary>
    public long Next()
    {
        _x = (_x * 0x5DEECE66DUL + 0xBUL) & 0xFFFFFFFFFFFFUL;
        return (long)(_x >> 17);
    }
}
