namespace Seqeron.Genomics.Alignment;

// ASSEMBLY-OLC-001 (B10 R3-WP5) — sub-quadratic exact overlap and containment detection over a generalized suffix array.
//
// Sources: Gusfield, "Algorithms on Strings, Trees and Sequences" (1997), §7.10 (all-pairs suffix-prefix problem on the
// generalized suffix tree of the reads, each read closed by a unique terminator); Ohlebusch & Gog (2010) "Efficient algorithms
// for the all-pairs suffix-prefix problem and the all-pairs substring-prefix problem", Inf. Process. Lett. 110(3):123-128
// (the same problem on a suffix array + LCP array = the lcp-interval tree of the concatenation T = S1$1 S2$2 … Sk$k).
// Substring (containment) queries are pattern searches by binary search on the suffix array (Manber & Myers 1993).
//
// The result is, row for row, that of the all-pairs FindOverlap / FindContainer scan when the minimum identity is 1.0
// (exact overlaps); the approximate-identity overlaps keep the pigeonhole seed filter of FindAllOverlapsCore, and (R3-WP9) the
// approximate containment uses the same pigeonhole argument on this suffix array (FindContainersApproximate).
public static partial class SequenceAssembler
{
    /// <summary>
    /// Generalized suffix array of a read set: the concatenation <c>S₀ $₀ S₁ $₁ … S_{k−1} $_{k−1}</c> with a distinct terminator
    /// <c>$ᵢ</c> per read (smaller than every base, ordered by read index), its suffix array (prefix doubling,
    /// O(N log² N)), inverse and LCP array (Kasai et al. 2001, O(N)). Because the terminators are unique no common prefix of two
    /// suffixes ever contains one, so every lcp-interval is a purely textual node of the generalized suffix tree.
    /// </summary>
    internal sealed class ReadSuffixArray
    {
        private readonly int _readCount;
        private readonly int[] _text;
        private readonly int[] _start;     // read -> start in text
        private readonly int[] _readOf;    // text position -> read (terminators included)
        private readonly int[] _sa;
        private readonly int[] _rank;
        private readonly int[] _lcp;       // _lcp[r] = lcp(sa[r-1], sa[r]) for 1 <= r < N, _lcp[0] = _lcp[N] = -1
        private int[]? _psv, _nsv;         // previous / next smaller value of _lcp (indices 0..N)

        /// <summary>Builds the index over <paramref name="reads"/> (already case-folded by the caller).</summary>
        public ReadSuffixArray(IReadOnlyList<string> reads)
        {
            _readCount = reads.Count;
            int total = 0;
            foreach (var r in reads)
                total += r.Length + 1;
            _text = new int[total];
            _start = new int[_readCount];
            _readOf = new int[total];
            int pos = 0;
            for (int i = 0; i < _readCount; i++)
            {
                _start[i] = pos;
                foreach (char c in reads[i])
                {
                    _readOf[pos] = i;
                    _text[pos++] = _readCount + c; // bases above every terminator
                }

                _readOf[pos] = i;
                _text[pos++] = i;                  // $_i
            }

            (_sa, _rank) = BuildSuffixArray(_text, _readCount + char.MaxValue + 1);
            _lcp = BuildLcp(_text, _sa, _rank);
        }

        /// <summary>Total length N of the concatenation.</summary>
        public int Length => _text.Length;

        /// <summary>Number of indexed strings (terminators <c>$₀ … $_{k−1}</c> are the symbols below this value).</summary>
        public int ReadCount => _readCount;

        /// <summary>Text position of the suffix of rank <paramref name="row"/>.</summary>
        public int SuffixStart(int row) => _sa[row];

        /// <summary>Symbol at <paramref name="position"/>: below <see cref="ReadCount"/> a terminator, else <c>ReadCount + base</c>.</summary>
        public int SymbolAt(int position) => _text[position];

        /// <summary>Read that holds the text position.</summary>
        public int ReadAt(int position) => _readOf[position];

        /// <summary>Text position of the first base of <paramref name="read"/>.</summary>
        public int ReadStart(int read) => _start[read];

        // Prefix doubling (Manber & Myers 1993): sort by (rank[i], rank[i+h]) with h = 1, 2, 4, ... until all ranks differ.
        private static (int[] Sa, int[] Rank) BuildSuffixArray(int[] text, int alphabetBound)
        {
            int n = text.Length;
            var sa = new int[n];
            var rank = new int[n];
            var tmp = new int[n];
            var keys = new long[n];
            for (int i = 0; i < n; i++)
            {
                sa[i] = i;
                rank[i] = text[i];
            }

            long bound = Math.Max(n, alphabetBound) + 2;
            for (int h = 1; h <= n; h <<= 1)
            {
                for (int i = 0; i < n; i++)
                    keys[i] = (long)rank[i] * bound + (i + h < n ? rank[i + h] + 1 : 0);
                for (int i = 0; i < n; i++)
                    sa[i] = i;
                Array.Sort(keys, sa);
                // new ranks: equal keys share a rank (dense, 0-based)
                int r = 0;
                tmp[sa[0]] = 0;
                for (int i = 1; i < n; i++)
                {
                    if (keys[i] != keys[i - 1])
                        r++;
                    tmp[sa[i]] = r;
                }

                Array.Copy(tmp, rank, n);
                if (r == n - 1)
                    break;
            }

            return (sa, rank);
        }

        private static int[] BuildLcp(int[] text, int[] sa, int[] rank)
        {
            int n = text.Length;
            var lcp = new int[n + 1];
            lcp[0] = -1;
            lcp[n] = -1;
            int h = 0;
            for (int i = 0; i < n; i++)
            {
                if (rank[i] > 0)
                {
                    int j = sa[rank[i] - 1];
                    while (i + h < n && j + h < n && text[i + h] == text[j + h])
                        h++;
                    lcp[rank[i]] = h;
                    if (h > 0)
                        h--;
                }
                else
                {
                    h = 0;
                }
            }

            return lcp;
        }

        private void EnsureSmallerValueArrays()
        {
            if (_psv is not null)
                return;
            int n = _text.Length;
            var psv = new int[n + 1];
            var nsv = new int[n + 1];
            var stack = new Stack<int>();
            for (int x = 0; x <= n; x++)
            {
                while (stack.Count > 0 && _lcp[stack.Peek()] >= _lcp[x])
                    stack.Pop();
                psv[x] = stack.Count > 0 ? stack.Peek() : -1;
                stack.Push(x);
            }

            stack.Clear();
            for (int x = n; x >= 0; x--)
            {
                while (stack.Count > 0 && _lcp[stack.Peek()] >= _lcp[x])
                    stack.Pop();
                nsv[x] = stack.Count > 0 ? stack.Peek() : n + 1;
                stack.Push(x);
            }

            _psv = psv;
            _nsv = nsv;
        }

        /// <summary>
        /// All-pairs suffix-prefix overlaps (exact): for every ordered pair (i, j), i ≠ j, the longest d with
        /// <c>minOverlap ≤ d ≤ min(|Sᵢ|, |Sⱼ|)</c> such that the last d bases of Sᵢ equal the first d bases of Sⱼ.
        /// Returned as (i, j, d) sorted by i then j (the order of the all-pairs scan).
        /// </summary>
        /// <remarks>
        /// Per Gusfield §7.10: a suffix X of Sᵢ equals a prefix of Sⱼ iff the leaf of Sⱼ (suffix at start(j)) lies below the locus
        /// of X and the suffix X$ᵢ is a child leaf of that locus. In the suffix array the suffixes of an lcp-interval of depth d that
        /// are followed by a terminator at offset d sort first (terminators are smallest), so they form a prefix of the interval.
        /// The ancestors of the leaf of Sⱼ are enumerated deepest first with the previous/next-smaller-value arrays of the LCP array
        /// (O(1) per ancestor); the first ancestor that lists i gives the longest overlap. The cost is O(N) for the ancestors plus
        /// the number of (i, j, d) suffix-prefix matches ≥ minOverlap; the all-pairs scan costs O(k² n) comparisons.
        /// </remarks>
        public List<(int I, int J, int Length)> AllPairsSuffixPrefix(int minOverlap, CancellationToken cancellationToken)
        {
            EnsureSmallerValueArrays();
            int n = _text.Length;
            var result = new List<(int, int, int)>();
            var stamp = new int[_readCount];
            Array.Fill(stamp, -1);

            for (int j = 0; j < _readCount; j++)
            {
                cancellationToken.ThrowIfCancellationRequested();
                int r0 = _rank[_start[j]];
                // lcp-interval [lb, rb] of the leaf of Sj: lcp[lb] < depth, lcp[lb+1..rb] >= depth, lcp[rb+1] < depth
                int lb = r0, rb = r0;
                while (true)
                {
                    // parent node: its depth is the larger neighbouring lcp; widen to the interval of that depth
                    int depth = Math.Max(_lcp[lb], _lcp[rb + 1]);
                    if (depth < minOverlap)
                        break;
                    int newLb = _lcp[lb] == depth ? _psv![lb] : lb;
                    int newRb = _lcp[rb + 1] == depth ? _nsv![rb + 1] - 1 : rb;
                    lb = newLb;
                    rb = newRb;

                    // suffixes followed by a terminator at offset `depth` sort first in the interval (terminators are smallest)
                    for (int q = lb; q <= rb; q++)
                    {
                        int p = _sa[q];
                        int at = p + depth;
                        if (at >= n || _text[at] >= _readCount)
                            break; // a base follows: the terminator group has ended
                        int i = _readOf[p];
                        if (i != j && stamp[i] != j)
                        {
                            stamp[i] = j;
                            result.Add((i, j, depth));
                        }
                    }
                }
            }

            result.Sort(static (a, b) => a.Item1 != b.Item1 ? a.Item1.CompareTo(b.Item1) : a.Item2.CompareTo(b.Item2));
            return result;
        }

        /// <summary>
        /// Suffix-array range [lo, hi) of the suffixes that start with <paramref name="pattern"/> (bases only),
        /// by two binary searches (Manber &amp; Myers 1993), O(|P| log N).
        /// </summary>
        private (int Lo, int Hi) PatternRange(string pattern)
        {
            int n = _text.Length;
            int Compare(int p)
            {
                // compares the suffix at p with the pattern on the first |P| symbols: <0 suffix smaller, 0 prefix match, >0 larger
                for (int k = 0; k < pattern.Length; k++)
                {
                    if (p + k >= n)
                        return -1;
                    int a = _text[p + k], b = _readCount + pattern[k];
                    if (a != b)
                        return a < b ? -1 : 1;
                }

                return 0;
            }

            int lo = 0, hi = n;
            while (lo < hi)
            {
                int mid = (lo + hi) >>> 1;
                if (Compare(_sa[mid]) < 0) lo = mid + 1; else hi = mid;
            }

            int start = lo;
            hi = n;
            while (lo < hi)
            {
                int mid = (lo + hi) >>> 1;
                if (Compare(_sa[mid]) <= 0) lo = mid + 1; else hi = mid;
            }

            return (start, lo);
        }

        /// <summary>
        /// Occurrences of <paramref name="pattern"/> as a substring of the indexed strings: (string index, offset) pairs.
        /// </summary>
        public IEnumerable<(int Read, int Offset)> Occurrences(string pattern)
        {
            var (lo, hi) = PatternRange(pattern);
            for (int q = lo; q < hi; q++)
            {
                int p = _sa[q];
                int r = _readOf[p];
                yield return (r, p - _start[r]);
            }
        }
    }

    /// <summary>
    /// Exact (identity 1.0) <see cref="FindContainer"/> for every read at once, via the generalized suffix array of the forward reads
    /// (followed by their reverse complements when <paramref name="reverse"/> is given): the container of read j is, among the strings
    /// that contain it and dominate it (strictly longer, or equal length and lower index), the longest one (lowest index on ties);
    /// the offset is its leftmost occurrence on the forward strand, else on the reverse strand. Identical to the O(k² n) scan.
    /// </summary>
    internal static (int Container, int Offset, bool Reversed)?[] FindContainersExact(
        IReadOnlyList<string> reads, string[]? reverse, int minOverlap)
    {
        int n = reads.Count;
        var all = FoldedStrands(reads, reverse);
        var index = new ReadSuffixArray(all);

        var result = new (int, int, bool)?[n];
        for (int j = 0; j < n; j++)
        {
            string read = reads[j];
            if (read.Length < minOverlap)
                continue;
            int bestHost = -1;
            foreach (var (entry, _) in index.Occurrences(all[j]))
            {
                int host = entry % n;
                if (host == j)
                    continue;
                int hostLen = reads[host].Length;
                if (!(hostLen > read.Length || (hostLen == read.Length && host < j)))
                    continue;
                if (bestHost < 0 || hostLen > reads[bestHost].Length || (hostLen == reads[bestHost].Length && host < bestHost))
                    bestHost = host;
            }

            if (bestHost < 0)
                continue;
            int forward = int.MaxValue, back = int.MaxValue;
            foreach (var (entry, offset) in index.Occurrences(all[j]))
            {
                if (entry % n != bestHost)
                    continue;
                if (entry < n) forward = Math.Min(forward, offset);
                else back = Math.Min(back, offset);
            }

            result[j] = forward != int.MaxValue ? (bestHost, forward, false) : (bestHost, back, true);
        }

        return result;
    }

    // Upper-cased forward reads followed by their reverse complements (when given): text e < n is read e, text e >= n is the reverse complement of read e - n.
    private static List<string> FoldedStrands(IReadOnlyList<string> reads, string[]? reverse)
    {
        int n = reads.Count;
        var all = new List<string>(reverse is null ? n : 2 * n);
        for (int i = 0; i < n; i++)
            all.Add(SequenceCase.ToUpperAscii(reads[i]));
        if (reverse is not null)
            for (int i = 0; i < n; i++)
                all.Add(SequenceCase.ToUpperAscii(reverse[i]));
        return all;
    }

    /// <summary>
    /// Largest number h of mismatches that a window of <paramref name="length"/> bases may have and still reach
    /// <paramref name="minIdentity"/>: h = max{h : (length − h)/length ≥ minIdentity}, evaluated with the same double expression
    /// as <c>WindowIdentity</c> so that the pigeonhole bound below is exact, not approximate.
    /// </summary>
    private static int MaxAllowedMismatches(int length, double minIdentity)
    {
        int h = Math.Min(length, (int)Math.Floor(length * (1.0 - minIdentity)) + 2);
        while (h > 0 && (double)(length - h) / length < minIdentity)
            h--;
        return h;
    }

    /// <summary>
    /// Approximate (identity &lt; 1) <see cref="FindContainer"/> for every read at once with an exact-seed filter that cannot lose a window
    /// (pigeonhole, the idea already used for the overlaps in <see cref="FindAllOverlapsCore"/>): a read of m bases that occurs in a host
    /// window with identity ≥ <paramref name="minIdentity"/> has at most h = <see cref="MaxAllowedMismatches"/>(m) mismatches there, so
    /// cutting the read into h + 1 disjoint segments of ⌊m/(h+1)⌋ bases leaves at least one segment that matches its window position
    /// EXACTLY. Every segment is looked up in the generalized suffix array of all reads (and reverse complements); each hit implies one
    /// candidate window (host, strand, start), which is verified with the original identity test. All qualifying windows are therefore
    /// verified, and the container, strand and offset are chosen by the rules of <see cref="FindContainer"/> (longest dominating host,
    /// lowest index on ties; best identity, forward strand and leftmost start on ties), so the result equals the O(k²·n) window scan
    /// read for read. A read for which no seed is guaranteed (⌊m/(h+1)⌋ &lt; 1, e.g. minIdentity ≈ 0) uses the scan.
    /// </summary>
    internal static (int Container, int Offset, bool Reversed)?[] FindContainersApproximate(
        IReadOnlyList<string> reads, string[]? reverse, int minOverlap, double minIdentity,
        CancellationToken cancellationToken = default)
    {
        int n = reads.Count;
        var all = FoldedStrands(reads, reverse);
        var index = new ReadSuffixArray(all);
        var result = new (int, int, bool)?[n];
        var seen = new HashSet<long>();
        for (int j = 0; j < n; j++)
        {
            cancellationToken.ThrowIfCancellationRequested();
            string read = reads[j];
            int m = read.Length;
            if (m < minOverlap)
                continue;
            int h = MaxAllowedMismatches(m, minIdentity);
            int seg = m / (h + 1);
            if (seg < 1)
            {
                result[j] = FindContainer(reads, reverse, j, minOverlap, minIdentity);
                continue;
            }

            seen.Clear();
            int bestHost = -1, bestStrand = 0, bestPos = -1;
            double bestId = -1;
            for (int t = 0; t <= h; t++)
            {
                int s = t * seg;
                foreach (var (entry, offset) in index.Occurrences(all[j].Substring(s, seg)))
                {
                    int host = entry % n;
                    if (host == j)
                        continue;
                    int hostLen = reads[host].Length;
                    if (!(hostLen > m || (hostLen == m && host < j)))
                        continue;
                    int strand = entry / n;
                    string window = strand == 0 ? reads[host] : reverse![host];
                    int p = offset - s;
                    if (p < 0 || p + m > window.Length || !seen.Add(((long)entry << 32) | (uint)p))
                        continue;
                    double id = WindowIdentity(window.AsSpan(p, m), read);
                    if (id < minIdentity)
                        continue;
                    if (bestHost >= 0 && host != bestHost)
                    {
                        int curLen = reads[bestHost].Length;
                        if (hostLen < curLen || (hostLen == curLen && host > bestHost))
                            continue; // FindContainer keeps the longest host, lowest index on ties
                        bestHost = -1;
                    }

                    bool better = bestHost < 0 || id > bestId
                        || (id == bestId && (strand < bestStrand || (strand == bestStrand && p < bestPos)));
                    if (better)
                    {
                        bestHost = host; bestStrand = strand; bestPos = p; bestId = id;
                    }
                }
            }

            if (bestHost >= 0)
                result[j] = (bestHost, bestPos, bestStrand == 1);
        }

        return result;
    }

    /// <summary>
    /// Approximate (identity &lt; 1) all-pairs suffix-prefix overlaps with a per-length pigeonhole seed on the generalized suffix array
    /// (R3-WP10). An overlap of length L with identity ≥ <paramref name="minIdentity"/> has at most h_L = <see cref="MaxAllowedMismatches"/>(L)
    /// mismatches (the same double expression as the verification), so cutting the prefix of read j into h_L + 1 disjoint segments of
    /// seg_L = ⌊L/(h_L + 1)⌋ bases leaves one segment that equals the aligned bases of read i EXACTLY. That segment sits at offset
    /// s = t·seg_L in read j and, because the overlap is a suffix of read i, at offset |Sᵢ| − L + s in read i. Each distinct
    /// (segment length, offset) of read j is looked up once (the occurrences do not depend on L); an occurrence (i, q) implies the
    /// single overlap length L = |Sᵢ| − q + s, which is kept only when seg_L, h_L and the multiple-of-seg condition accept that segment —
    /// the occurrence "lines up with the end of read i". Survivors are verified with the unchanged identity test, the longest L per
    /// (i, j) wins, and the edges are returned in the scan's order (i ascending, j ascending). Requires seg_L ≥ 1 for every L
    /// (<see cref="PigeonholeSeedLength"/> ≥ 1); otherwise the caller scans.
    /// </summary>
    internal static List<Overlap> FindAllOverlapsApproximate(
        IReadOnlyList<string> reads, int minOverlap, double minIdentity,
        CancellationToken cancellationToken, IProgress<double>? progress)
    {
        int n = reads.Count;
        var overlaps = new List<Overlap>();
        int maxLen = 0;
        for (int r = 0; r < n; r++)
            maxLen = Math.Max(maxLen, reads[r].Length);
        if (maxLen < minOverlap)
            return overlaps;

        var seg = new int[maxLen + 1];
        var hOf = new int[maxLen + 1];
        for (int length = minOverlap; length <= maxLen; length++)
        {
            hOf[length] = MaxAllowedMismatches(length, minIdentity);
            seg[length] = length / (hOf[length] + 1);
        }

        var upper = new string[n];
        for (int r = 0; r < n; r++)
            upper[r] = SequenceCase.ToUpperAscii(reads[r]);
        var index = new ReadSuffixArray(upper);

        // distinct segment lengths in use
        var segLengths = new SortedSet<int>();
        for (int length = minOverlap; length <= maxLen; length++)
            segLengths.Add(seg[length]);

        var found = new List<(int I, int J, int Length)>();
        var seen = new HashSet<long>();
        var candidates = new List<(int i, int length)>();
        for (int j = 0; j < n; j++)
        {
            cancellationToken.ThrowIfCancellationRequested();
            progress?.Report((double)j / n);
            string uj = upper[j];
            int lenj = uj.Length;
            if (lenj < minOverlap)
                continue;
            seen.Clear();
            candidates.Clear();
            foreach (int sl in segLengths)
            {
                for (int s = 0; s + sl <= lenj; s += sl)
                {
                    foreach (var (i, q) in index.Occurrences(uj.Substring(s, sl)))
                    {
                        if (i == j)
                            continue;
                        int length = upper[i].Length - q + s; // overlap length implied by the occurrence lining up with the end of read i
                        if (length < minOverlap || length > lenj || length > upper[i].Length)
                            continue;
                        if (seg[length] != sl || s / sl > hOf[length])
                            continue;
                        if (seen.Add(((long)i << 32) | (uint)length))
                            candidates.Add((i, length));
                    }
                }
            }

            candidates.Sort(static (x, y) => x.i != y.i ? x.i.CompareTo(y.i) : y.length.CompareTo(x.length));
            int lastI = -1;
            foreach (var (i, length) in candidates)
            {
                if (i == lastI)
                    continue;
                if (WindowIdentity(reads[i].AsSpan(reads[i].Length - length), reads[j].AsSpan(0, length)) >= minIdentity)
                {
                    found.Add((i, j, length));
                    lastI = i;
                }
            }
        }

        found.Sort(static (a, b) => a.I != b.I ? a.I.CompareTo(b.I) : a.J.CompareTo(b.J));
        foreach (var (i, j, length) in found)
            overlaps.Add(new Overlap(i, j, length, reads[i].Length - length, 0));
        return overlaps;
    }
}
