namespace Seqeron.Genomics.Infrastructure;

// Canonical port of the cutadapt v5.2 alignment kernel (`_match_tables.py`, `_align.pyx` Aligner.locate, `kmer_heuristic.py` +
// `_kmer_finder.pyx`), shared by layers that must not depend on each other (FastqParser.TrimAdapter in IO; the adapter cutter in
// Alignment). The code is the B10 ASSEMBLY-TRIM-001 transcription (SequenceAssembler.AdapterTrimming.cs and its former AdapterKmerFilter.cs),
// moved here verbatim apart from names and visibility (review 2026-09, B20 F78). Since B10 F2841 it is the only copy: the
// adapter cutter calls it too.

/// <summary>cutadapt <c>_match_tables.py</c>: byte encodings under which two bases match when their codes share a bit.</summary>
public static class CutadaptMatchTables
{
    // ---- cutadapt _match_tables.py -------------------------------------------------------------------------------
    private static readonly byte[] AcgtTable = BuildAcgtTable();
    private static readonly byte[] IupacTable = BuildIupacTable();

    /// <summary>cutadapt <c>_acgt_table</c>: A/C/G/T(U) bits, every other byte a non-matching marker.</summary>
    public static ReadOnlySpan<byte> Acgt => AcgtTable;

    /// <summary>cutadapt <c>_iupac_table</c>: the base set of each IUPAC code; <c>X</c> and non-codes match nothing.</summary>
    public static ReadOnlySpan<byte> Iupac => IupacTable;

    private static byte[] BuildAcgtTable()
    {
        var t = new byte[256];
        Array.Fill(t, (byte)0x80);
        foreach (var (c, v) in new[] { ('A', 1), ('C', 2), ('G', 4), ('T', 8), ('U', 8) })
        {
            t[c] = (byte)v;
            t[SequenceCase.ToLowerAscii(c)] = (byte)v;
        }

        return t;
    }

    private static byte[] BuildIupacTable()
    {
        const int A = 1, C = 2, G = 4, T = 8;
        var t = new byte[256];
        void Set(char c, int v) { t[c] = (byte)v; t[SequenceCase.ToLowerAscii(c)] = (byte)v; }
        Set('X', 0); Set('A', A); Set('C', C); Set('G', G); Set('T', T); Set('U', T);
        Set('R', A | G); Set('Y', C | T); Set('S', G | C); Set('W', A | T); Set('K', G | T); Set('M', A | C);
        Set('B', C | G | T); Set('D', A | G | T); Set('H', A | C | T); Set('V', A | C | G);
        Set('N', A | C | G | (T + 0x80));
        return t;
    }

    public static byte[] Translate(string s, ReadOnlySpan<byte> table)
    {
        var r = new byte[s.Length];
        for (int i = 0; i < s.Length; i++)
        {
            if (s[i] > 127)
                throw new ArgumentException("String must contain only ASCII characters");
            r[i] = table[s[i]];
        }

        return r;
    }

    // reference as-is (cutadapt: reference.encode('ascii'); SingleAdapter has already upper-cased it)
    public static byte[] Ascii(string s) => Translate(s, IdentityTable);

    private static readonly byte[] IdentityTable = Enumerable.Range(0, 256).Select(i => (byte)i).ToArray();

    public static byte[] Upper(string s)
    {
        var r = new byte[s.Length];
        for (int i = 0; i < s.Length; i++)
        {
            char c = s[i];
            if (c > 127)
                throw new ArgumentException("String must contain only ASCII characters");
            r[i] = (byte)(c >= 'a' && c <= 'z' ? c - 32 : c);
        }

        return r;
    }
}

// ---- cutadapt _align.pyx Aligner.locate ----------------------------------------------------------------------
/// <summary>
/// cutadapt <c>_align.pyx</c> <c>Aligner</c>: semi-global unit-cost alignment of an adapter (reference) against a read (query)
/// under a maximum error rate. <c>flags</c>: 1 = skip a reference prefix, 2 = skip a query prefix, 4 = skip a reference suffix,
/// 8 = skip a query suffix (a regular 3' adapter is <see cref="Back"/>).
/// </summary>
public sealed class CutadaptAligner
{
    /// <summary>cutadapt <c>Where.BACK</c> (regular 3' adapter): QUERY_START | REFERENCE_END | QUERY_STOP.</summary>
    public const int Back = 2 | 4 | 8;

    private const int MatchScore = 1, MismatchScore = -1, InsertionScore = -2, DeletionScore = -2;
    private readonly byte[] _ref;
    private readonly int _m;
    private readonly double _maxErrorRate;
    private readonly bool _startInRef, _startInQuery, _stopInRef, _stopInQuery, _wildcardRef, _wildcardQuery;
    private readonly int _indelCost, _minOverlap, _effectiveLength;
    private readonly int[] _nCounts;

    /// <summary>
    /// cutadapt 4.4 <c>_align.pyx</c>: the first column scores 0, so leading adapter deletions cost an error but no score
    /// (default <c>false</c> = 5.x: <c>i * DELETION_SCORE</c>).
    /// </summary>
    public bool LegacyScores { get; init; }

    /// <summary>Compiles the reference; an <paramref name="indelCost"/> of 100000 disables indels.</summary>
    public CutadaptAligner(string reference, double maxErrorRate, int flags, bool wildcardRef, bool wildcardQuery, int indelCost, int minOverlap)
    {
        _maxErrorRate = maxErrorRate;
        _startInRef = (flags & 1) != 0;
        _startInQuery = (flags & 2) != 0;
        _stopInRef = (flags & 4) != 0;
        _stopInQuery = (flags & 8) != 0;
        _wildcardRef = wildcardRef;
        _wildcardQuery = wildcardQuery;
        _indelCost = indelCost;
        _minOverlap = minOverlap;
        _m = reference.Length;
        _nCounts = new int[_m + 1];
        int nc = 0;
        for (int i = 0; i < _m; i++)
        {
            _nCounts[i] = nc;
            if (reference[i] is 'n' or 'N')
                nc++;
        }

        _nCounts[_m] = nc;
        _effectiveLength = _m;
        if (wildcardRef)
        {
            _effectiveLength = _m - nc;
            if (_effectiveLength == 0)
                throw new ArgumentException("Cannot have only N wildcards in the sequence");
            _ref = CutadaptMatchTables.Translate(reference, CutadaptMatchTables.Iupac);
        }
        else if (wildcardQuery)
            _ref = CutadaptMatchTables.Translate(reference, CutadaptMatchTables.Acgt);
        else
            _ref = CutadaptMatchTables.Ascii(reference);
    }

    /// <summary>Best alignment as (refStart, refStop, queryStart, queryStop, score, errors), or null.</summary>
    public (int, int, int, int, int, int)? Locate(string query)
    {
        byte[] s2;
        bool compareAscii = false;
        if (_wildcardQuery) s2 = CutadaptMatchTables.Translate(query, CutadaptMatchTables.Iupac);
        else if (_wildcardRef) s2 = CutadaptMatchTables.Translate(query, CutadaptMatchTables.Acgt);
        else { s2 = CutadaptMatchTables.Upper(query); compareAscii = true; }

        int m = _m, n = query.Length;
        double maxErrorRate = _maxErrorRate;
        // bounded so that m + k cannot overflow; no alignment has that many errors (F2840)
        int k = (int)Math.Min(maxErrorRate * m, 1 << 29);
        int maxN = n, minN = 0;
        if (!_startInQuery)
            maxN = Math.Min(n, m + k);
        if (!_stopInQuery)
            minN = Math.Max(0, n - m - k);

        var cost = new int[m + 1];
        var score = new int[m + 1];
        var origin = new int[m + 1];
        int delCost = _indelCost, insCost = _indelCost;
        for (int i = 0; i <= m; i++)
        {
            if (!_startInRef && !_startInQuery)
            {
                score[i] = LegacyScores ? 0 : i * DeletionScore; cost[i] = Math.Max(i, minN) * delCost; origin[i] = 0;
            }
            else if (_startInRef && !_startInQuery)
            {
                score[i] = 0; cost[i] = minN * delCost; origin[i] = Math.Min(0, minN - i);
            }
            else if (!_startInRef && _startInQuery)
            {
                score[i] = LegacyScores ? 0 : i * DeletionScore; cost[i] = i * delCost; origin[i] = Math.Max(0, minN - i);
            }
            else
            {
                score[i] = 0; cost[i] = Math.Min(i, minN) * delCost; origin[i] = minN - i;
            }
        }

        int bestRefStop = m, bestQueryStop = n, bestCost = m + n + 1, bestOrigin = 0, bestScore = 0;
        int last = Math.Min(m, k + 1);
        if (_startInRef)
            last = m;
        int lastFilledI = 0;
        int originIncrement = _startInQuery ? 1 : 0;
        int insertionCostIncrement = _startInQuery ? 0 : insCost;
        int insertionScoreIncrement = _startInQuery ? 0 : InsertionScore;
        // `origin`/`cost`/`score` locals of the Cython function (the last-column search reads the stale `origin`)
        int cCost = 0, cScore = 0, cOrigin = 0;

        for (int j = minN + 1; j <= maxN; j++)
        {
            int dCost = cost[0], dScore = score[0], dOrigin = origin[0];
            origin[0] += originIncrement;
            cost[0] += insertionCostIncrement;
            if (!LegacyScores) score[0] += insertionScoreIncrement;
            for (int i = 1; i <= last; i++)
            {
                bool equal = compareAscii ? _ref[i - 1] == s2[j - 1] : (_ref[i - 1] & s2[j - 1]) != 0;
                if (equal)
                {
                    cCost = dCost; cOrigin = dOrigin; cScore = dScore + MatchScore;
                }
                else
                {
                    int curCost = cost[i], curScore = score[i], curOrigin = origin[i];
                    int prevCost = cost[i - 1], prevScore = score[i - 1], prevOrigin = origin[i - 1];
                    int costDiag = dCost + 1;
                    int costInsertion = curCost + insCost;
                    int costDeletion = prevCost + delCost;
                    if (costDiag <= costDeletion && costDiag <= costInsertion)
                    {
                        cCost = costDiag; cOrigin = dOrigin; cScore = dScore + MismatchScore;
                    }
                    else if (costDeletion <= costInsertion)
                    {
                        cCost = costDeletion; cOrigin = prevOrigin; cScore = prevScore + DeletionScore;
                    }
                    else
                    {
                        cCost = costInsertion; cOrigin = curOrigin; cScore = curScore + InsertionScore;
                    }
                }

                dCost = cost[i]; dScore = score[i]; dOrigin = origin[i];
                cost[i] = cCost; origin[i] = cOrigin; score[i] = cScore;
            }

            lastFilledI = last;
            while (last >= 0 && cost[last] > k)
                last--;
            if (last < m)
                last++;
            else if (_stopInQuery)
            {
                cCost = cost[m]; cScore = score[m]; cOrigin = origin[m];
                int length = m + Math.Min(cOrigin, 0);
                int curEffective = length;
                if (_wildcardRef)
                    curEffective = length < m ? length - (_nCounts[m] - _nCounts[m - length]) : _effectiveLength;
                bool acceptable = length >= _minOverlap && cCost <= curEffective * maxErrorRate;
                int bestLength = m + Math.Min(bestOrigin, 0);
                if (acceptable && (bestCost == m + n + 1
                    || (cOrigin <= bestOrigin + m / 2 && cScore > bestScore)
                    || (length > bestLength && cScore > bestScore)))
                {
                    bestScore = cScore; bestCost = cCost; bestOrigin = cOrigin; bestRefStop = m; bestQueryStop = j;
                    if (cCost == 0 && cOrigin >= 0)
                        break;
                }
            }
        }

        if (maxN == n)
        {
            int firstI = _stopInRef ? 0 : m;
            for (int i = lastFilledI; i >= firstI; i--)
            {
                int length = i + Math.Min(origin[i], 0);
                int c = cost[i], sc = score[i];
                int curEffective;
                if (_wildcardRef)
                {
                    if (length < m)
                    {
                        int refStart = -Math.Min(origin[i], 0);
                        curEffective = length - (_nCounts[i] - _nCounts[refStart]);
                    }
                    else
                        curEffective = _effectiveLength;
                }
                else
                    curEffective = length;

                bool acceptable = length >= _minOverlap && c <= curEffective * maxErrorRate;
                int bestLength = bestRefStop + Math.Min(bestOrigin, 0);
                // `cOrigin` is the stale Cython local `origin` (not origin[i]); reproduced as in the source
                if (acceptable && (bestCost == m + n + 1
                    || (cOrigin <= bestOrigin + m / 2 && sc > bestScore)
                    || (length > bestLength && sc > bestScore)))
                {
                    bestScore = sc; bestCost = c; bestOrigin = origin[i]; bestRefStop = i; bestQueryStop = n;
                }
            }
        }

        if (bestCost == m + n + 1)
            return null;
        int refStartOut, queryStartOut;
        if (bestOrigin >= 0) { refStartOut = 0; queryStartOut = bestOrigin; }
        else { refStartOut = -bestOrigin; queryStartOut = 0; }
        return (refStartOut, bestRefStop, queryStartOut, bestQueryStop, bestScore, bestCost);
    }
}

/// <summary>cutadapt <c>KmerFinder</c>: <c>(start, stop, kmers)</c> search sets of which at least one k-mer must occur inside the window.</summary>
public sealed class CutadaptKmerFilter
{
    private const int MaxWordSize = 64;
    private readonly (int Start, int? Stop, string[] Kmers)[] _entries;
    private readonly byte[]? _refTable, _queryTable;
    private readonly bool _cutadapt44;

    private CutadaptKmerFilter((int, int?, string[])[] entries, bool refWildcards, bool queryWildcards, bool cutadapt44)
    {
        _entries = entries;
        _cutadapt44 = cutadapt44;
        // _match_tables.py matches_lookup: (neither) upper-case equality; (ref) IUPAC vs ACGT; (query) ACGT vs IUPAC; (both) IUPAC vs IUPAC; compare with &
        if (refWildcards || queryWildcards)
        {
            _refTable = (refWildcards ? CutadaptMatchTables.Iupac : CutadaptMatchTables.Acgt).ToArray();
            _queryTable = (queryWildcards ? CutadaptMatchTables.Iupac : CutadaptMatchTables.Acgt).ToArray();
        }
    }

    /// <summary>
    /// Builds the filter of an adapter; <c>null</c> = cutadapt's <c>MockKmerFinder</c> (no filtering; also used when a k-mer is longer than 64 bases).
    /// </summary>
    /// <remarks>
    /// With error rates of 1 or more, <c>kmer_chunks</c> yields empty k-mers. The 5.x finder (shift-and, the default) never finds anything
    /// through one; the 4.4 finder (shift-or, <paramref name="cutadapt44"/>) finds one in every non-empty search window.
    /// </remarks>
    public static CutadaptKmerFilter? Create(string adapter, int minOverlap, double errorRate, bool backAdapter, bool frontAdapter, bool internalMatch,
        bool refWildcards, bool queryWildcards, bool cutadapt44 = false)
    {
        var entries = CreatePositionsAndKmers(adapter, minOverlap, errorRate, backAdapter, frontAdapter, internalMatch);
        if (entries.Any(e => e.Kmers.Any(k => k.Length > MaxWordSize)))
            return null;
        return new CutadaptKmerFilter(entries, refWildcards, queryWildcards, cutadapt44);
    }

    /// <summary>cutadapt <c>KmerFinder.kmers_present</c>.</summary>
    public bool KmersPresent(string read)
    {
        int n = read.Length;
        byte[]? q = null;
        byte[]? upper = null;
        if (_refTable is not null) q = CutadaptMatchTables.Translate(read, _queryTable!);
        else upper = CutadaptMatchTables.Upper(read);
        foreach (var (startRaw, stopRaw, kmers) in _entries)
        {
            int start = startRaw;
            if (start < 0)
                start = Math.Max(0, n + start);
            else if (start > n)
                continue;
            int stop;
            if (stopRaw is null)
                stop = n;
            else if (stopRaw < 0)
            {
                stop = n + stopRaw.Value;
                if (stop <= 0)
                    continue;
            }
            else
                stop = Math.Min(n, stopRaw.Value);
            if (stop - start <= 0)
                continue;
            foreach (string kmer in kmers)
            {
                // kmer_chunks of a sequence shorter than the chunk count yields "" (error rates >= 1); the version difference is in <remarks> of Create
                if (kmer.Length == 0 && !_cutadapt44)
                    continue;
                byte[] r = _refTable is not null ? CutadaptMatchTables.Translate(kmer, _refTable) : CutadaptMatchTables.Upper(kmer);
                for (int p = start; p + r.Length <= stop; p++)
                {
                    bool ok = true;
                    for (int i = 0; i < r.Length && ok; i++)
                        ok = _refTable is not null ? (r[i] & q![p + i]) != 0 : r[i] == upper![p + i];
                    if (ok)
                        return true;
                }
            }
        }

        return false;
    }

    // Python slice adapter[:n] clamps n to the adapter length
    private static string Prefix(string s, int n) => s[..Math.Min(n, s.Length)];

    private static string ReverseText(string s)
    {
        var a = s.ToCharArray();
        Array.Reverse(a);
        return new string(a);
    }

    // kmer_heuristic.py kmer_chunks: almost equal sized chunks, the first (len % chunks) chunks one longer
    private static IEnumerable<string> KmerChunks(string sequence, int chunks)
    {
        int size = sequence.Length / chunks, remainder = sequence.Length % chunks, offset = 0;
        var set = new HashSet<string>();
        for (int c = 0; c < chunks; c++)
        {
            int len = c < remainder ? size + 1 : size;
            set.Add(sequence.Substring(offset, len));
            offset += len;
        }

        return set;
    }

    // kmer_heuristic.py create_back_overlap_searchsets
    private static List<(int Start, int? Stop, HashSet<string> Kmers)> BackOverlapSearchSets(string adapter, int minOverlap, double errorRate)
    {
        int adapterLength = adapter.Length;
        var errorLengths = new List<(int Errors, int Length)>();
        int maxError = 0;
        var sets = new List<(int, int?, HashSet<string>)>();
        for (int i = 0; i <= adapterLength; i++)
            if ((int)(i * errorRate) > maxError)
            {
                errorLengths.Add((maxError, i - 1));
                maxError++;
            }

        errorLengths.Add((maxError, adapterLength));
        int minimumLength = minOverlap;
        foreach (var (maxErrors, length) in errorLengths)
        {
            if (minimumLength > length)
                continue;
            if (maxErrors == 0)
            {
                // directly matching 1-4-mers: a 3-mer evaluated in several positions has too high a false-positive probability
                const int minOverlapKmerLength = 5;
                if (minimumLength < minOverlapKmerLength)
                {
                    for (int i = minimumLength; i < minOverlapKmerLength; i++)
                        sets.Add((-i, null, new HashSet<string> { Prefix(adapter, i) }));
                    minimumLength = minOverlapKmerLength;
                }
            }

            sets.Add((-length, null, new HashSet<string>(KmerChunks(Prefix(adapter, minimumLength), maxErrors + 1))));
            minimumLength = length + 1;
        }

        return sets;
    }

    // kmer_heuristic.py create_positions_and_kmers (+ remove_redundant_kmers / minimize_kmer_search_list)
    private static (int Start, int? Stop, string[] Kmers)[] CreatePositionsAndKmers(string adapter, int minOverlap, double errorRate,
        bool backAdapter, bool frontAdapter, bool internalMatch)
    {
        // More chunks than bases only adds empty ones (already present once there is one chunk more than bases): the same set of k-mers
        // without a loop over the error count (errorRate 1e9: seconds per adapter; cutadapt itself runs out of memory) (F2840).
        int maxErrors = (int)Math.Min(adapter.Length * errorRate, adapter.Length);
        var searchSets = new List<(int Start, int? Stop, HashSet<string> Kmers)>();
        if (backAdapter)
            searchSets.AddRange(BackOverlapSearchSets(adapter, minOverlap, errorRate));
        if (frontAdapter)
        {
            // the front adapter code is the back adapter code on the reversed adapter with reversed k-mers and mirrored positions
            foreach (var (start, _, kmers) in BackOverlapSearchSets(ReverseText(adapter), minOverlap, errorRate))
                searchSets.Add((0, -start, new HashSet<string>(kmers.Select(ReverseText))));
        }

        if (internalMatch)
            searchSets.Add((0, null, new HashSet<string>(KmerChunks(adapter, maxErrors + 1))));

        var byKmer = new Dictionary<string, List<(int Start, int? Stop)>>();
        var order = new List<string>();
        foreach (var (start, stop, kmers) in searchSets)
            foreach (string kmer in kmers)
            {
                if (!byKmer.TryGetValue(kmer, out var list))
                    byKmer[kmer] = list = new List<(int, int?)>();
                if (list.Count == 0) order.Add(kmer);
                list.Add((start, stop));
            }

        var minimized = new List<(string Kmer, int Start, int? Stop)>();
        foreach (string kmer in order)
        {
            var positions = byKmer[kmer];
            if (positions.Count == 1)
            {
                minimized.Add((kmer, positions[0].Start, positions[0].Stop));
                continue;
            }

            if (positions.Contains((0, null)))
            {
                minimized.Add((kmer, 0, null));
                continue;
            }

            var front = positions.Where(p => p.Start == 0).ToList();
            var back = positions.Where(p => p.Stop is null).ToList();
            var middle = positions.Where(p => p.Start != 0 && p.Stop is not null).ToList();
            // cutadapt raises NotImplementedException for searches starting in the middle; they are kept as they are here
            foreach (var m in middle)
                minimized.Add((kmer, m.Start, m.Stop));
            if (front.Count > 0)
                minimized.Add((kmer, 0, front.Max(p => p.Stop!.Value)));
            if (back.Count > 0)
                minimized.Add((kmer, back.Min(p => p.Start), null));
        }

        return minimized.GroupBy(m => (m.Start, m.Stop)).Select(g => (g.Key.Start, g.Key.Stop, g.Select(m => m.Kmer).ToArray())).ToArray();
    }
}
