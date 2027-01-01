using System.Globalization;
using System.Text;

namespace Seqeron.Genomics.Alignment;

// ASSEMBLY-DBG-001 R28a: abyss-bloom-dbg of ABySS 2.3.7 (the unitig stage of `abyss-pe B=`): BloomDBG/bloom-dbg.h, RollingHash.h, RollingBloomDBG.h,
// Graph/ExtendPath.h, vendor/nthash and the counting / plain Bloom filters of vendor/btl_bloomfilter, single threaded (-j1; read as text only).

/// <summary>Options of <see cref="SequenceAssembler.AssembleAbyssBloomDbg"/> (<c>abyss-bloom-dbg</c>).</summary>
/// <param name="BloomBytes"><c>-b</c>: the memory budget in bytes (see <see cref="SequenceAssembler.ParseAbyssByteSize"/>).</param>
public sealed record AbyssBloomDbgOptions(long BloomBytes)
{
    /// <summary><c>-H</c>: number of hash functions.</summary>
    public int Hashes { get; init; } = 4;
    /// <summary><c>--kc</c>: k-mers seen fewer times are ignored.</summary>
    public int MinCoverage { get; init; } = 2;
    /// <summary><c>-t</c>: maximum branch length to trim, in k-mers (null = k).</summary>
    public int? Trim { get; init; }
    /// <summary><c>-K</c>: the length of each half of a paired spaced seed (0 = none).</summary>
    public int SingleKmer { get; init; }
    /// <summary><c>-s</c>: a symmetric spaced seed of length k (0 = ignored position); not together with <c>-K</c>.</summary>
    public string? SpacedSeed { get; init; }
}

public static partial class SequenceAssembler
{
    /// <summary>A size such as <c>500M</c> as ABySS <c>SIToBytes</c> reads it (k, M, G are powers of 1024).</summary>
    public static long ParseAbyssByteSize(string text)
    {
        ArgumentException.ThrowIfNullOrEmpty(text);
        int unit = text.Length > 0 && char.IsAsciiLetter(text[^1]) ? char.ToLowerInvariant(text[^1]) : 0;
        long factor = unit switch { 0 => 1, 'k' => 1L << 10, 'm' => 1L << 20, 'g' => 1L << 30, _ => 0 };
        if (factor == 0 || !double.TryParse(unit == 0 ? text : text[..^1], NumberStyles.Float, CultureInfo.InvariantCulture, out double size) || !(size > 0))
            throw new ArgumentException($"invalid size `{text}': a positive number with an optional unit k, M or G.", nameof(text));
        return (long)Math.Ceiling(size * factor);
    }

    /// <summary>
    /// ABySS 2.3.7 <c>abyss-bloom-dbg -k K -b B [-H --kc -t -K] -j1 reads</c>: all k-mers of the reads are counted in a counting Bloom filter, then every read whose
    /// k-mers are all solid and not yet assembled is extended in both directions on the implicit de Bruijn graph. Returns the FASTA
    /// (<c>&gt;id length k-mer-coverage read:ID</c>). Reads are taken as given (apply <see cref="TrimAbyssRead"/> for <c>-q</c> and masked ends).
    /// </summary>
    /// <param name="reads">The reads with their ids, in file order.</param>
    /// <param name="k">The k-mer length (4 to 192).</param>
    /// <param name="options">The Bloom filter and assembly options.</param>
    public static string AssembleAbyssBloomDbg(IReadOnlyList<(string Id, string Sequence)> reads, int k, AbyssBloomDbgOptions options)
    {
        ArgumentNullException.ThrowIfNull(reads);
        ArgumentNullException.ThrowIfNull(options);
        ArgumentOutOfRangeException.ThrowIfLessThan(k, 4);
        ArgumentOutOfRangeException.ThrowIfGreaterThan(k, 192);
        ArgumentOutOfRangeException.ThrowIfLessThan(options.Hashes, 1);
        ArgumentOutOfRangeException.ThrowIfGreaterThan(options.Hashes, 32);
        ArgumentOutOfRangeException.ThrowIfLessThan(options.MinCoverage, 1);
        ArgumentOutOfRangeException.ThrowIfGreaterThan(options.MinCoverage, 255);
        if (options.Trim < 0) throw new ArgumentException("options: the trim length must be non-negative.", nameof(options));
        if (options.SingleKmer < 0 || options.SingleKmer > k / 2) throw new ArgumentException("abyss-bloom-dbg: value of `-K' must be <= k/2", nameof(options));
        if (options.SpacedSeed is { } seed && (options.SingleKmer > 0 || seed.Length != k || seed.AsSpan().IndexOfAnyExcept('0', '1') >= 0 || !seed.SequenceEqual(seed.Reverse())))
            throw new ArgumentException("options: the spaced seed is a symmetric string of 0 and 1 of length k, not combined with K.", nameof(options));
        double cells = options.BloomBytes / 1.125;
        long counters = (long)Math.Round(cells, MidpointRounding.AwayFromZero);
        counters += (64 - counters % 64) % 64;
        if (counters <= 0 || counters > Array.MaxLength) throw new ArgumentException("options: the Bloom filter size is out of range (at most 2 GB of counters).", nameof(options));

        return new AbyssBloomAssembler(k, (int)counters, options).Run(reads);
    }

    /// <summary>ntHash split rotation: the low 33 and the high 31 bits rotate separately.</summary>
    private static ulong Srol(ulong v, int s)
    {
        ulong low = v & 0x1FFFFFFFF, high = v >> 33;
        int a = s % 33, b = s % 31;
        if (a != 0) low = ((low << a) | (low >> (33 - a))) & 0x1FFFFFFFF;
        if (b != 0) high = ((high << b) | (high >> (31 - b))) & 0x7FFFFFFF;
        return (high << 33) | low;
    }

    private static ulong Sror(ulong v)
    {
        ulong low = v & 0x1FFFFFFFF, high = v >> 33;
        low = (low >> 1) | ((low & 1) << 32);
        high = (high >> 1) | ((high & 1) << 30);
        return (high << 33) | low;
    }

    private sealed class AbyssBloomAssembler
    {
        private const int FpTrim = 5;
        private const string Bases = "ACGT";
        private static readonly ulong[] SeedTab = MakeSeedTab();
        private readonly int _k, _hashes, _minCov, _trim;
        private readonly bool[]? _mask;
        private readonly byte[] _counts;
        private readonly ulong[] _assembled;
        private readonly HashSet<Vertex> _contigEnds = [];
        private readonly StringBuilder _out = new();
        private long _contigId;

        private static ulong[] MakeSeedTab()
        {
            const ulong a = 0x3c8bfbb395c60474, c = 0x3193c18562a02b4c, g = 0x20323ed082572324, t = 0x295549f54be24456;
            var tab = new ulong[256];
            (tab['A'], tab['C'], tab['G'], tab['T']) = (a, c, g, t);
            return tab;
        }

        private static ulong Seed(char c) => SeedTab[c];

        private static ulong ComplementSeed(char c) => c switch { 'A' => SeedTab['T'], 'C' => SeedTab['G'], 'G' => SeedTab['C'], 'T' => SeedTab['A'], _ => 0 };

        /// <summary>A k-mer in one orientation with its rolling forward and reverse hashes.</summary>
        private sealed class Vertex(string kmer, ulong forward, ulong reverse, ulong hash, bool[]? mask) : IEquatable<Vertex>
        {
            public readonly string Kmer = kmer;
            public readonly ulong Forward = forward, Reverse = reverse, Hash = hash;
            private string? _canonical;

            private string Canonical
            {
                get
                {
                    if (_canonical != null) return _canonical;
                    string rc = DnaSequence.GetReverseComplementString(Kmer);
                    string c = string.CompareOrdinal(Kmer, rc) <= 0 ? Kmer : rc;
                    if (mask != null)
                        c = string.Create(c.Length, (c, mask), static (span, s) => { for (int i = 0; i < span.Length; i++) span[i] = s.mask[i] ? s.c[i] : '.'; });
                    return _canonical = c;
                }
            }

            public bool Equals(Vertex? o) => o != null && Hash == o.Hash
                && (ReferenceEquals(this, o) || string.Equals(Kmer, o.Kmer, StringComparison.Ordinal) || string.Equals(Canonical, o.Canonical, StringComparison.Ordinal));
            public override bool Equals(object? obj) => Equals(obj as Vertex);
            public override int GetHashCode() => Hash.GetHashCode();
        }

        public AbyssBloomAssembler(int k, int counters, AbyssBloomDbgOptions o)
        {
            _k = k;
            _hashes = o.Hashes;
            _minCov = o.MinCoverage;
            _trim = o.Trim ?? k;
            if (o.SingleKmer > 0)
            {
                _mask = new bool[k];
                for (int i = 0; i < o.SingleKmer; i++) _mask[i] = _mask[k - 1 - i] = true;
            }
            else if (o.SpacedSeed != null) _mask = o.SpacedSeed.Select(c => c == '1').ToArray();

            _counts = new byte[counters];
            _assembled = new ulong[counters / 64];
        }

        private Vertex Make(string kmer, ulong f, ulong r)
        {
            ulong hash;
            if (_mask == null) hash = Math.Min(f, r);
            else
            {
                ulong fs = f, rs = r;
                for (int i = 0; i < _k; i++)
                    if (!_mask[i])
                    {
                        fs ^= Srol(Seed(kmer[i]), _k - 1 - i);
                        rs ^= Srol(ComplementSeed(kmer[i]), i);
                    }

                hash = Math.Min(fs, rs);
            }

            return new Vertex(kmer, f, r, hash, _mask);
        }

        private Vertex Make(string kmer)
        {
            ulong f = 0, r = 0;
            for (int i = 0; i < _k; i++)
            {
                f = Srol(f, 1) ^ Seed(kmer[i]);
                r = Srol(r, 1) ^ ComplementSeed(kmer[_k - 1 - i]);
            }

            return Make(kmer, f, r);
        }

        private (ulong Forward, ulong Reverse) RightHashes(Vertex u, char c) => (
            Srol(u.Forward, 1) ^ Seed(c) ^ Srol(Seed(u.Kmer[0]), _k),
            Sror(u.Reverse ^ Srol(ComplementSeed(c), _k) ^ ComplementSeed(u.Kmer[0])));

        private (ulong Forward, ulong Reverse) LeftHashes(Vertex u, char c) => (
            Sror(u.Forward ^ Srol(Seed(c), _k) ^ Seed(u.Kmer[^1])),
            Srol(u.Reverse, 1) ^ ComplementSeed(c) ^ Srol(ComplementSeed(u.Kmer[^1]), _k));

        private Vertex Right(Vertex u, char c)
        {
            var (f, r) = RightHashes(u, c);
            return Make(string.Concat(u.Kmer.AsSpan(1), new ReadOnlySpan<char>(in c)), f, r);
        }

        private Vertex Left(Vertex u, char c)
        {
            var (f, r) = LeftHashes(u, c);
            return Make(string.Concat(new ReadOnlySpan<char>(in c), u.Kmer.AsSpan(0, _k - 1)), f, r);
        }

        private int Position(ulong hash, int i)
        {
            if (i > 0)
            {
                hash *= (ulong)i ^ unchecked((ulong)_k * 0x90b45d39fb6da1faUL);
                hash ^= hash >> 27;
            }

            return (int)(hash % (ulong)_counts.Length);
        }

        private int MinCount(ulong hash)
        {
            int min = 255;
            for (int i = 0; i < _hashes; i++) min = Math.Min(min, _counts[Position(hash, i)]);
            return min;
        }

        private void Count(ulong hash)
        {
            int min = MinCount(hash);
            if (min == 255) return;
            for (int i = 0; i < _hashes; i++)
            {
                int p = Position(hash, i);
                if (_counts[p] == min) _counts[p] = (byte)(min + 1);
            }
        }

        /// <summary>The k-mers of a sequence, skipping those with a non-ACGT base at a cared position (RollingHashIterator).</summary>
        private IEnumerable<Vertex> Kmers(string s)
        {
            if (s.Length < _k) yield break;
            Vertex? v = null;
            int bad = -1;
            for (int i = 0; i < _k - 1; i++)
                if (SeedTab[s[i]] == 0) bad = i;
            for (int pos = 0; pos + _k <= s.Length; pos++)
            {
                if (SeedTab[s[pos + _k - 1]] == 0) bad = pos + _k - 1;
                if (bad >= pos)
                {
                    bool good = _mask != null;
                    for (int i = 0; good && i < _k; i++)
                        if (_mask![i] && SeedTab[s[pos + i]] == 0) good = false;
                    if (!good) { v = null; continue; }
                    v = Make(s.Substring(pos, _k));
                }
                else v = v == null ? Make(s.Substring(pos, _k)) : Right(v, s[pos + _k - 1]);

                yield return v;
            }
        }

        private bool Solid(Vertex v) => MinCount(v.Hash) >= _minCov;

        private bool AllSolid(string s)
        {
            int valid = 0;
            foreach (var v in Kmers(s))
            {
                if (!Solid(v)) return false;
                valid++;
            }

            return valid >= s.Length - _k + 1;
        }

        private bool AllAssembled(string s)
        {
            int valid = 0;
            foreach (var v in Kmers(s))
            {
                for (int i = 0; i < _hashes; i++)
                {
                    int p = Position(v.Hash, i);
                    if ((_assembled[p >> 6] & (1UL << (p & 63))) == 0) return false;
                }

                valid++;
            }

            return valid >= s.Length - _k + 1;
        }

        // ---- graph ----

        private List<Vertex> Neighbors(Vertex u, bool forward)
        {
            var list = new List<Vertex>(2);
            foreach (char c in Bases)
            {
                // without a spaced seed the hash is known before the k-mer is built: most neighbours are not in the filter
                if (_mask == null)
                {
                    var (f, r) = forward ? RightHashes(u, c) : LeftHashes(u, c);
                    if (MinCount(Math.Min(f, r)) < _minCov) continue;
                }

                var v = forward ? Right(u, c) : Left(u, c);
                if (_mask == null || Solid(v)) list.Add(v);
            }

            return list;
        }

        private bool LookAhead(Vertex u, bool forward, int depth, int limit, HashSet<Vertex> visited)
        {
            visited.Add(u);
            if (depth >= limit) return true;
            foreach (var v in Neighbors(u, forward))
                if (!visited.Contains(v) && LookAhead(v, forward, depth + 1, limit, visited)) return true;
            return false;
        }

        private bool LookAhead(Vertex u, bool forward, int limit) => LookAhead(u, forward, 0, limit, []);

        /// <summary>A frame of <see cref="TrueBranch"/>: the edge <c>u -&gt; v</c> and the neighbours of <c>v</c> still to try.</summary>
        private struct BranchFrame
        {
            public Vertex U, V;
            public int Depth, Next;
            public bool Forward, Behind;
            public List<Vertex> Neighbors;
        }

        /// <summary>The longest path <see cref="TrueBranch"/> may hold (about 1 GB of memory; a 64 MB stack of <c>trueBranch</c> frames holds fewer).</summary>
        private const int MaxBranchPath = 1 << 21;

        /// <summary>
        /// Is the edge from <paramref name="u"/> to <paramref name="v"/> (in the direction) the start of a branch longer than the trim length?
        /// The depth-first search of <c>trueBranch</c> (ExtendPath.h) on an explicit stack: its depth restarts at each change of direction, so on a
        /// saturated Bloom filter the path has no useful bound (the real <c>abyss-bloom-dbg</c> dies of stack overflow there).
        /// <paramref name="visited"/> holds the path, and any branch that is long enough ends the whole search.
        /// </summary>
        private bool TrueBranch(Vertex u, Vertex v, bool forward, int trim, HashSet<Vertex> visited)
        {
            if (visited.Contains(v) || trim <= 0) return true;
            visited.Add(v);
            var stack = new Stack<BranchFrame>();
            stack.Push(new BranchFrame { U = u, V = v, Forward = forward, Neighbors = Neighbors(v, forward) });
            while (stack.Count > 0)
            {
                var f = stack.Pop();
                if (f.Next == f.Neighbors.Count)
                {
                    if (!f.Behind && (f.Depth >= FpTrim || LookAhead(f.V, f.Forward, FpTrim)))
                    {
                        f.Behind = true;
                        f.Next = 0;
                        f.Neighbors = Neighbors(f.V, !f.Forward);
                        stack.Push(f);
                    }
                    else visited.Remove(f.V);

                    continue;
                }

                var w = f.Neighbors[f.Next++];
                stack.Push(f);
                if (f.Behind && w.Equals(f.U)) continue;
                int depth = f.Behind ? 0 : f.Depth + 1;
                if (visited.Contains(w) || depth >= trim) return true;
                visited.Add(w);
                bool direction = f.Forward ^ f.Behind;
                if (stack.Count >= MaxBranchPath)
                    throw new InvalidOperationException("abyss-bloom-dbg: a branch search exceeded " + MaxBranchPath.ToString(CultureInfo.InvariantCulture)
                        + " k-mers; the Bloom filter is saturated (use a larger B).");
                stack.Push(new BranchFrame { U = f.V, V = w, Depth = depth, Forward = direction, Neighbors = Neighbors(w, direction) });
            }

            return false;
        }

        private enum Extension { AmbiguousIn, AmbiguousOut, DeadEnd, Cycle, Extended }

        private (Vertex V, Extension Result) Successor(Vertex u, bool forward)
        {
            var v = u;
            var neighbors = Neighbors(u, forward);
            long i = 0;
            while (true)
            {
                int branches = 0;
                foreach (var w in neighbors)
                    if (TrueBranch(u, w, forward, (int)i, []))
                    {
                        v = w;
                        if (++branches >= 2) break;
                    }

                if (branches == 0) return (v, Extension.DeadEnd);
                if (branches == 1) return (v, Extension.Extended);
                if (i == _trim) return (v, Extension.AmbiguousOut);
                i = i == 0 ? 1 : Math.Min(_trim, 2 * i);
            }
        }

        /// <summary><c>extendPath</c>: grows the path (a list in walking order) from its head; <paramref name="visited"/> holds its vertices.</summary>
        private Extension ExtendPath(List<Vertex> path, bool forward, HashSet<Vertex> visited)
        {
            bool lookBehind = false;
            while (true)
            {
                var head = path[^1];
                if (lookBehind)
                {
                    var (t, back) = Successor(head, !forward);
                    if (back == Extension.AmbiguousOut) return Extension.AmbiguousIn;
                    if (path.Count > 1 && (back == Extension.DeadEnd || !path[^2].Equals(t))) return Extension.AmbiguousIn;
                }

                var (v, result) = Successor(head, forward);
                if (result != Extension.Extended) return result;
                if (!visited.Add(v)) return Extension.Cycle;
                path.Add(v);
                lookBehind = true;
            }
        }

        private bool Ambiguous(Vertex u, bool forward) => Successor(u, forward).Result == Extension.AmbiguousOut;

        private bool Ambiguous(Vertex u, Vertex expected, bool forward)
        {
            var (v, result) = Successor(u, forward);
            return result == Extension.AmbiguousOut || (result == Extension.Extended && !v.Equals(expected));
        }

        private bool HasEdge(Vertex u, Vertex v) => Neighbors(u, true).Any(w => w.Equals(v));

        private void TrimBranchKmers(List<Vertex> path)
        {
            if (path.Count == 1) return;
            var front = path[0];
            var back = path[^1];
            if (HasEdge(back, front) && path.Count > 2)
            {
                // a circle or a hairpin: repeat the vertex next to the branch so that the branch k-mer stays on one end only
                bool circular = string.Equals(Left(front, back.Kmer[0]).Kmer, back.Kmer, StringComparison.Ordinal);
                bool branchStart = Ambiguous(front, true) || Ambiguous(front, false);
                bool branchEnd = Ambiguous(back, true) || Ambiguous(back, false);
                if (branchStart && !branchEnd) path.Add(circular ? front : ReverseVertex(front));
                else if (!branchStart && branchEnd) path.Insert(0, circular ? back : ReverseVertex(back));
            }

            bool first = Ambiguous(path[0], path[1], true);
            bool last = Ambiguous(path[^1], path[^2], false);
            if (first) path.RemoveAt(0);
            if (last) path.RemoveAt(path.Count - 1);
        }

        private Vertex ReverseVertex(Vertex v) => Make(DnaSequence.GetReverseComplementString(v.Kmer), v.Reverse, v.Forward);

        private string PathSequence(List<Vertex> path)
        {
            var seq = new char[path.Count + _k - 1];
            Array.Fill(seq, 'N');
            for (int i = 0; i < path.Count; i++)
                for (int j = 0; j < _k; j++)
                    if (_mask == null || _mask[j]) seq[i + j] = path[i].Kmer[j];
            return new string(seq);
        }

        private void Output(List<Vertex> path, string readId)
        {
            string seq = PathSequence(path);
            if (seq.Length < _k + FpTrim - 1)
            {
                var v1 = Make(Canonicalize(seq[.._k]));
                var v2 = Make(Canonicalize(seq[^_k..]));
                if (_contigEnds.Contains(v1) && _contigEnds.Contains(v2)) return;
                _contigEnds.Add(v1);
                _contigEnds.Add(v2);
            }
            else if (AllAssembled(seq)) return;

            foreach (var v in Kmers(seq))
                for (int i = 0; i < _hashes; i++)
                {
                    int p = Position(v.Hash, i);
                    _assembled[p >> 6] |= 1UL << (p & 63);
                }

            long coverage = 0;
            foreach (var v in Kmers(seq)) coverage += MinCount(v.Hash);
            _out.Append('>').Append(_contigId++).Append(' ').Append(seq.Length).Append(' ').Append((uint)coverage).Append(" read:").Append(readId).Append('\n')
                .Append(seq).Append('\n');
        }

        private static string Canonicalize(string s)
        {
            string rc = DnaSequence.GetReverseComplementString(s);
            return string.CompareOrdinal(s, rc) <= 0 ? s : rc;
        }

        private void Process(string id, string seq)
        {
            if (seq.Length < _k || seq.AsSpan().IndexOfAnyExcept("ACGT") >= 0) return;
            // blunt end: fewer than five k-mers lead into the first k-mer of the read or of its reverse complement
            if (!LookAhead(Make(seq[.._k]), false, FpTrim)) return;
            if (!LookAhead(Make(DnaSequence.GetReverseComplementString(seq)[.._k]), false, FpTrim)) return;
            if (!AllSolid(seq) || AllAssembled(seq)) return;
            var done = new HashSet<Vertex>();
            foreach (var start in Kmers(seq).ToList())
            {
                if (done.Contains(start)) continue;
                var left = new List<Vertex> { start };
                var leftResult = ExtendPath(left, false, [start]);
                left.Reverse();
                var path = left;
                // the right extension starts with the whole path as visited; its first step looks no further back than the start vertex
                var visited = new HashSet<Vertex>(path);
                var rightResult = ExtendPath(path, true, visited);
                bool tip = path.Count <= _trim
                    && ((leftResult == Extension.DeadEnd && rightResult is Extension.DeadEnd or Extension.AmbiguousIn)
                        || (rightResult == Extension.DeadEnd && leftResult is Extension.DeadEnd or Extension.AmbiguousIn));
                if (!tip)
                {
                    TrimBranchKmers(path);
                    Output(path, id);
                }

                done.UnionWith(path);
            }
        }

        public string Run(IReadOnlyList<(string Id, string Sequence)> reads)
        {
            var upper = reads.Select(r => (r.Id, Sequence: r.Sequence.ToUpperInvariant())).ToList();
            foreach (var r in upper)
                foreach (var v in Kmers(r.Sequence))
                    Count(v.Hash);
            foreach (var r in upper) Process(r.Id, r.Sequence);
            return _out.ToString();
        }
    }
}
