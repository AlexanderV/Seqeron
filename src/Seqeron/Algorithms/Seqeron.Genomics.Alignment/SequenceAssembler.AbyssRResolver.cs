using System.Globalization;
using System.Text;

namespace Seqeron.Genomics.Alignment;

// ASSEMBLY-SCAFFOLD-001 R28a: abyss-rresolver-short of ABySS 2.3.7 (RResolver/*.cpp), with the btllib 1.4.10 KmerBloomFilter / NtHash it links
// (libbtllib-dev headers and src/btllib/bloom_filter.cpp, read as text only); single threaded (-j1), spaced-seed error correction (-e) not offered.

/// <summary>Options of <see cref="SequenceAssembler.AbyssRResolver"/> (<c>abyss-rresolver-short</c>).</summary>
/// <param name="K"><c>-k</c>, the assembly k-mer size.</param>
/// <param name="BloomBytes"><c>-b</c>.</param>
public sealed record AbyssRResolverOptions(int K, long BloomBytes)
{
    /// <summary><c>-f</c>: factor of the Bloom filter size (abyss-pe passes 0.8).</summary>
    public double BloomFactor { get; init; } = 1.0;
    /// <summary><c>-t</c>: path support threshold.</summary>
    public int Threshold { get; init; } = 4;
    /// <summary><c>-x</c>: r-mers extracted per read.</summary>
    public int Extract { get; init; } = 4;
    /// <summary><c>-m</c>: minimum number of sliding window moves.</summary>
    public int MinTests { get; init; } = 18;
    /// <summary><c>-M</c>: maximum number of sliding window moves.</summary>
    public int MaxTests { get; init; } = 40;
    /// <summary><c>-n</c>: maximum number of branching paths.</summary>
    public int Branching { get; init; } = 75;
    /// <summary><c>-R</c>: longest read used.</summary>
    public int MaxReadSize { get; init; } = 350;
    /// <summary><c>-r</c>: explicit r values (one per read length).</summary>
    public IReadOnlyList<int>? RValues { get; init; }
    /// <summary><c>-a</c>: explicit coverage approximation factors.</summary>
    public IReadOnlyList<double>? ApproxFactors { get; init; }
    /// <summary><c>-h</c>: prefix of the histogram files (null = none).</summary>
    public string? HistogramPrefix { get; init; }
    /// <summary>The graph output format.</summary>
    public AbyssGraphFormat GraphFormat { get; init; } = AbyssGraphFormat.Dot;
}

/// <summary>Result of <see cref="SequenceAssembler.AbyssRResolver"/>: the <c>-c</c> contigs, the <c>-g</c> graph and the <c>-h</c> histogram files.</summary>
public sealed record AbyssRResolverResult(string Fasta, string Graph, IReadOnlyDictionary<string, string> Histograms);

public static partial class SequenceAssembler
{
    /// <summary>
    /// ABySS 2.3.7 <c>abyss-rresolver-short -j1</c>: resolves short repeats of a unitig graph by testing, in a Bloom filter of read r-mers (r &gt; k),
    /// which incoming and outgoing contigs of each repeat are joined by the reads; supported combinations get their own copy of the repeat and the
    /// unambiguous paths are merged.
    /// </summary>
    /// <param name="contigs">The contigs as FASTA (<c>&gt;id length coverage ...</c>).</param>
    /// <param name="graph">The contig overlap graph (adj, dot, gfa ...).</param>
    /// <param name="readFiles">The reads of each input file (FASTA sequences as they stand).</param>
    /// <param name="options">The options.</param>
    public static AbyssRResolverResult AbyssRResolver(
        string contigs, string graph, IReadOnlyList<IReadOnlyList<string>> readFiles, AbyssRResolverOptions options)
    {
        ArgumentNullException.ThrowIfNull(contigs);
        ArgumentNullException.ThrowIfNull(graph);
        ArgumentNullException.ThrowIfNull(readFiles);
        ArgumentNullException.ThrowIfNull(options);
        ArgumentOutOfRangeException.ThrowIfLessThan(options.K, 1);
        ArgumentOutOfRangeException.ThrowIfLessThan(options.BloomBytes, 1);
        if (options.Threshold < 1 || options.Extract < 1 || options.Branching < 1) throw new ArgumentException("options: t, x and n must be positive.", nameof(options));
        if (options.MinTests < 1 || options.MaxTests > 127 || options.MinTests > options.MaxTests) throw new ArgumentException("options: 1 <= m <= M <= 127.", nameof(options));
        if (!(options.BloomFactor > 0)) throw new ArgumentException("options: the Bloom factor must be positive.", nameof(options));
        var g = PoGraph.ReadAdj(graph, options.K);
        return new RResolver(g, contigs, options).Run(readFiles);
    }

    private sealed class RResolver
    {
        private const int MinMargin = 2;
        private const int HashNum = 7;

        private sealed class ReadBatch(int size)
        {
            public int Size = size;
            public readonly SortedSet<int> Sizes = [];
            public long Count;
            public double Factor = 4.00;
            public readonly List<int> R = [];
        }

        private readonly record struct Support(int Found, int Tests, int Calculated)
        {
            public static Support Unknown(long calculated = -1) => new(-1, -1, (int)Math.Min(calculated, 127));
            public bool IsUnknown => Tests == -1;
        }

        private readonly AbyssRResolverOptions _o;
        private PoGraph _g;
        private readonly List<string> _sequences = [];
        private readonly List<string> _comments = [];
        private readonly Dictionary<string, string> _histograms = new(StringComparer.Ordinal);
        private List<ReadBatch> _batches = [];
        private ReadBatch _current = new(0);
        private long _sampleSize;
        private byte[] _bloom = [];
        private int _r;
        private uint _nextName;
        private GlibcRandom? _random;

        public RResolver(PoGraph g, string contigs, AbyssRResolverOptions o)
        {
            _g = g;
            _o = o;
            foreach (var name in g.ContigNames)
                if (uint.TryParse(name, NumberStyles.None, CultureInfo.InvariantCulture, out uint v)) _nextName = Math.Max(_nextName, v + 1);
            var lines = contigs.Split('\n');
            for (int i = 0; i + 1 < lines.Length; i += 2)
            {
                if (lines[i].Length == 0 || lines[i][0] != '>') throw new ArgumentException("contigs: expected one header and one sequence line per record.", nameof(contigs));
                int space = lines[i].IndexOf(' ');
                string id = space < 0 ? lines[i][1..] : lines[i][1..space];
                if (!g.TryFindContig(id, out int index)) continue;
                if (index != _sequences.Count / 2) throw new ArgumentException("contigs: the contigs are not in the order of the graph.", nameof(contigs));
                _comments.Add(space < 0 ? "" : lines[i][(space + 1)..]);
                _sequences.Add(lines[i + 1]);
                _sequences.Add(DnaSequence.GetReverseComplementString(lines[i + 1]));
            }

            if (_sequences.Count == 0) throw new ArgumentException("contigs: no contig of the graph.", nameof(contigs));
            if (_sequences.Count != g.NumVertices) throw new ArgumentException("contigs: a contig of the graph is missing.", nameof(contigs));
        }

        public AbyssRResolverResult Run(IReadOnlyList<IReadOnlyList<string>> readFiles)
        {
            Resolve(readFiles);
            var fasta = new StringBuilder();
            for (int u = 0; u < _g.NumVertices; u += 2)
            {
                if (_g.Removed[u]) continue;
                fasta.Append('>').Append(_g.ContigNames[u / 2]);
                if (_comments[u / 2].Length > 0) fasta.Append(' ').Append(_comments[u / 2]);
                fasta.Append('\n').Append(_sequences[u]).Append('\n');
            }

            return new AbyssRResolverResult(fasta.ToString(), _g.Write(_o.GraphFormat, "abyss-rresolver-short", "abyss-rresolver-short"), _histograms);
        }

        // ---- read lengths ----

        private bool ReadStats(IReadOnlyList<IReadOnlyList<string>> files)
        {
            var all = new List<ReadBatch>();
            foreach (var file in files)
            {
                var hist = new SortedDictionary<int, long>();
                for (int i = 0; i < file.Count && i < 100000; i++)
                    if (file[i].Length <= _o.MaxReadSize) hist[file[i].Length] = hist.GetValueOrDefault(file[i].Length) + 1;
                foreach (var (size, count) in hist)
                {
                    var batch = all.Find(b => b.Size == size);
                    if (batch == null)
                    {
                        batch = new ReadBatch(size);
                        all.Add(batch);
                    }

                    batch.Count += count;
                }
            }

            _sampleSize = all.Sum(b => b.Count);
            if (all.Count == 0) return false;
            all = all.OrderBy(b => b.Size).ToList();
            var merged = new List<ReadBatch>();
            var skip = new HashSet<int>();
            for (int i = 0; i < all.Count - 1; i++)
            {
                if (skip.Contains(i)) continue;
                int merges = 0;
                all[i].Sizes.Add(all[i].Size);
                for (int j = i + 1; j < all.Count; j++)
                {
                    if (all[j].Size - all[i].Size > 2) continue;
                    all[i].Sizes.Add(all[j].Size);
                    if (all[i].Count <= all[j].Count) all[i].Size = all[j].Size;
                    all[i].Count += all[j].Count;
                    skip.Add(j);
                    if (++merges >= 3) break;
                }

                merged.Add(all[i]);
            }

            if (!skip.Contains(all.Count - 1))
            {
                all[^1].Sizes.Add(all[^1].Size);
                merged.Add(all[^1]);
            }

            if (merged.Max(b => b.Count) / (double)_sampleSize < 0.1) return false;
            _batches = merged.Where(b => b.Count / (double)_sampleSize >= 0.1).OrderBy(b => b.Size).ToList();

            var rValues = (_o.RValues ?? []).Order().ToList();
            if (rValues.Count > 0 && rValues.Count < _batches.Count)
                throw new InvalidOperationException($"{rValues.Count} r values provided, {_batches.Count} needed.");
            for (int i = 0; i < _batches.Count; i++)
            {
                var batch = _batches[i];
                if (rValues.Count > 0)
                {
                    int r = rValues[i];
                    if (r <= _o.K) throw new InvalidOperationException($"r size ({r}) must be larger than assembly k ({_o.K}).");
                    if (r > batch.Size - _o.Extract + 1) throw new InvalidOperationException($"r size ({r}) must be smaller than or equal to read size - extract + 1 ({batch.Size - _o.Extract + 1}).");
                    batch.R.Add(r);
                }
                else
                {
                    int r = Math.Min(_o.K + 60, Math.Min(batch.Size, batch.Size - _o.Extract + 1));
                    if (r > _o.K) batch.R.Add(r);
                }
            }

            var factors = (_o.ApproxFactors ?? []).Order().ToList();
            for (int i = 0; i < _batches.Count && i < factors.Count; i++) _batches[i].Factor = factors[i];
            return true;
        }

        // ---- btllib KmerBloomFilter with NtHash ----

        private static ulong Seed(char c) => c switch
        {
            'A' or 'a' => 0x3c8bfbb395c60474,
            'C' or 'c' => 0x3193c18562a02b4c,
            'G' or 'g' => 0x20323ed082572324,
            'T' or 't' => 0x295549f54be24456,
            _ => 0,
        };

        private static ulong ComplementSeed(char c) => c switch { 'A' or 'a' => Seed('T'), 'C' or 'c' => Seed('G'), 'G' or 'g' => Seed('C'), 'T' or 't' => Seed('A'), _ => 0 };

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

        /// <summary>Visits the canonical hashes of the ACGT r-mers of <paramref name="s"/>; stops when <paramref name="visit"/> returns false.</summary>
        private void Hashes(string s, Func<ulong, bool> visit)
        {
            ulong f = 0, rc = 0;
            int valid = 0;
            for (int i = 0; i < s.Length; i++)
            {
                if (Seed(s[i]) == 0) { valid = 0; continue; }
                if (valid >= _r)
                {
                    char o = s[i - _r];
                    f = Srol(f, 1) ^ Seed(s[i]) ^ Srol(Seed(o), _r);
                    rc = Sror(rc ^ Srol(ComplementSeed(s[i]), _r) ^ ComplementSeed(o));
                }
                else
                {
                    if (valid == 0) { f = 0; rc = 0; }
                    f = Srol(f, 1) ^ Seed(s[i]);
                    rc ^= Srol(ComplementSeed(s[i]), valid);
                }

                if (++valid >= _r && !visit(unchecked(f + rc))) return;
            }
        }

        private ulong Bit(ulong hash, int i)
        {
            if (i > 0)
            {
                hash *= (ulong)i ^ unchecked((ulong)_r * 0x90b45d39fb6da1faUL);
                hash ^= hash >> 27;
            }

            return hash % ((ulong)_bloom.Length * 8);
        }

        private void Insert(string s) => Hashes(s, h =>
        {
            for (int i = 0; i < HashNum; i++)
            {
                ulong bit = Bit(h, i);
                _bloom[bit / 8] |= (byte)(1 << (int)(bit % 8));
            }

            return true;
        });

        private int Contains(string s)
        {
            int found = 0;
            Hashes(s, h =>
            {
                for (int i = 0; i < HashNum; i++)
                {
                    ulong bit = Bit(h, i);
                    if ((_bloom[bit / 8] & (1 << (int)(bit % 8))) == 0) return true;
                }

                found++;
                return true;
            });
            return found;
        }

        private void BuildFilter(IReadOnlyList<IReadOnlyList<string>> files)
        {
            long bytes = (long)(_o.BloomFactor * _o.BloomBytes);
            bytes = (bytes + 7) / 8 * 8;
            if (bytes <= 0 || bytes > Array.MaxLength) throw new ArgumentException("options: the Bloom filter size is out of range (at most 2 GB).");
            _bloom = new byte[bytes];
            _sampleSize = 0;
            _current.Count = 0;
            foreach (var b in _batches) b.Count = 0;
            foreach (var file in files)
            {
                foreach (var read in file)
                {
                    var batch = _batches.Find(b => b.Sizes.Contains(read.Length));
                    if (batch != null) batch.Count++;
                    if (!_current.Sizes.Contains(read.Length)) continue;
                    _current.Count++;
                    string seq = read[..Math.Min(read.Length, _r + _o.Extract - 1)];
                    if (seq.Length >= _r) Insert(seq);
                }

                _sampleSize += file.Count;
            }
        }

        // ---- path support ----

        private double BaseCoverage(int node) => (double)_g.Coverage[node] * _o.K / (_sequences[node].Length - _o.K + 1);

        private double ExpectedSpacing(int left, int repeat, int right)
        {
            const long pathLength = 1000000;
            double pathBases = Math.Min(BaseCoverage(left), Math.Min(BaseCoverage(repeat), BaseCoverage(right))) * pathLength;
            double mean = 0;
            foreach (var b in _batches) mean += (double)b.Count / _sampleSize * (b.Size - _o.K + 1);
            double ratio = (double)_current.Count / _sampleSize * (_current.Size - _o.K + 1) / mean;
            double reads = pathBases * ratio / (double)(_o.K * (_current.Size - _o.K + 1));
            return Math.Max(1.0, (pathLength - _current.Size + 1) / reads);
        }

        private sealed record TreeNode(int Node, int Start, int Length, int MaxLength);

        private TreeNode MakeTreeNode(int node, int overlap, int maxLength, bool forward)
        {
            int size = _sequences[node].Length;
            int end = Math.Min(overlap + maxLength, size);
            if (overlap < 0 || end <= overlap) throw new InvalidOperationException("SequenceTreeNode: a contig is not longer than its overlap.");
            return new TreeNode(node, forward ? overlap : size - end, end - overlap, maxLength);
        }

        private IEnumerable<TreeNode> Children(TreeNode n, bool forward)
        {
            if (n.MaxLength <= n.Length) yield break;
            int u = forward ? n.Node : n.Node ^ 1;
            for (int i = 0; i < _g.Out[u].Count; i++)
            {
                int v = _g.Out[u][i];
                yield return MakeTreeNode(forward ? v : v ^ 1, -_g.Dist[u][i], n.MaxLength - n.Length, forward);
            }
        }

        private List<string> TreeSequences(int start, int overlap, int maxLength, bool forward, int maxPaths)
        {
            var traces = new List<List<TreeNode>> { new() { MakeTreeNode(start, overlap, maxLength, forward) } };
            var queue = new Queue<List<TreeNode>>();
            queue.Enqueue(traces[0]);
            int leaves = 1;
            while (queue.Count > 0)
            {
                var trace = queue.Dequeue();
                var children = Children(trace[^1], forward).ToList();
                if (children.Count > 0 && leaves + children.Count - 1 <= maxPaths)
                {
                    for (int i = 0; i < children.Count - 1; i++)
                    {
                        var copy = new List<TreeNode>(trace) { children[i] };
                        traces.Add(copy);
                        queue.Enqueue(copy);
                    }

                    trace.Add(children[^1]);
                    queue.Enqueue(trace);
                    leaves += children.Count - 1;
                }
            }

            return traces.Select(t =>
            {
                var sb = new StringBuilder();
                foreach (var n in forward ? t : Enumerable.Reverse(t)) sb.Append(_sequences[n.Node], n.Start, n.Length);
                return sb.ToString();
            }).ToList();
        }

        private Support TestCombination(string head, string repeat, string tail, int requested)
        {
            int planned = Math.Max(requested, _o.MinTests);
            int possible = head.Length + repeat.Length + tail.Length - _r + 1;
            if (possible < planned || planned > _o.MaxTests) return Support.Unknown();
            int margin = (_r + planned - 1 - repeat.Length + 1) / 2;
            if (head.Length < margin || tail.Length < margin) return Support.Unknown();
            string sequence = possible > planned + 1 ? head[^margin..] + repeat + tail[..margin] : head + repeat + tail;
            return sequence.Length >= _r
                ? new Support(Contains(sequence), sequence.Length - _r + 1, -1)
                : new Support(0, 0, -1);
        }

        private Support PathSupport(int left, int repeat, int right, int leftDistance, int rightDistance)
        {
            string middle = _sequences[repeat];
            long calculated = (long)Math.Round(ExpectedSpacing(left, repeat, right) * _current.Factor + _o.Threshold, MidpointRounding.AwayFromZero);
            long required = Math.Max(calculated, _o.MinTests);
            if (required > _o.MaxTests) return Support.Unknown(calculated);
            if (_r < required - 1 + MinMargin + middle.Length + MinMargin) return Support.Unknown(calculated);
            int margin = (_r + (int)required - 1 - middle.Length + 1) / 2;
            var heads = TreeSequences(left, -leftDistance, margin, false, 2 * _o.Branching);
            var tails = TreeSequences(right, -rightDistance, margin, true, 2 * _o.Branching);
            long n = _o.Branching, combinations = (long)heads.Count * tails.Count;
            if (combinations > n * n)
            {
                (_random ??= new GlibcRandom()).Shuffle(heads);
                _random.Shuffle(tails);
                if (heads.Count > n && tails.Count > n)
                {
                    heads.RemoveRange((int)n, heads.Count - (int)n);
                    tails.RemoveRange((int)n, tails.Count - (int)n);
                }
                else if (tails.Count <= n)
                {
                    int size = (int)(n * n / tails.Count);
                    if (size < heads.Count) heads.RemoveRange(size, heads.Count - size);
                }
                else
                {
                    int size = (int)(n * n / heads.Count);
                    if (size < tails.Count) tails.RemoveRange(size, tails.Count - size);
                }
            }

            if (heads.Any(h => h.Length < margin) || tails.Any(t => t.Length < margin)) return Support.Unknown(calculated);
            var max = Support.Unknown(calculated);
            bool unknown = false;
            foreach (var head in heads)
            {
                if (unknown) break;
                foreach (var tail in tails)
                {
                    var s = TestCombination(head, middle, tail, (int)required);
                    if (s.IsUnknown) { unknown = true; max = s; break; }
                    if (s.Found > max.Found) max = s;
                    else if (max.Found == 0 && s.Tests > max.Tests) max = max with { Tests = s.Tests };
                }
            }

            return max with { Calculated = (int)Math.Min(calculated, 127) };
        }

        private sealed class Resolution
        {
            public readonly SortedDictionary<int, SortedDictionary<int, SortedDictionary<int, Support>>> Repeats = [];
            public readonly SortedDictionary<int, long> Finds = [], Fractions = [], Calculated = [];
            public bool Failed;
        }

        private static void Add(SortedDictionary<int, long> histogram, int value) => histogram[value] = histogram.GetValueOrDefault(value) + 1;

        private int Distance(int u, int v) => _g.EdgeDistance(u, v);

        private Resolution ResolveRepeats()
        {
            var res = new Resolution();
            long repeats = 0, known = 0;
            for (int node = 0; node < _g.NumVertices; node += 2)
            {
                if (_g.Removed[node]) continue;
                int size = _sequences[node].Length, inDegree = _g.Out[node ^ 1].Count, outDegree = _g.Out[node].Count;
                if (_r < _o.MinTests - 1 + MinMargin + size + MinMargin || inDegree == 0 || outDegree == 0 || (inDegree <= 1 && outDegree <= 1)) continue;
                repeats++;
                var map = new SortedDictionary<int, SortedDictionary<int, Support>>();
                bool unknown = false;
                var ins = _g.Out[node ^ 1].Select(v => v ^ 1).ToList();
                foreach (int intig in ins)
                    foreach (int outig in _g.Out[node].ToList())
                    {
                        var s = PathSupport(intig, node, outig, Distance(intig, node), Distance(node, outig));
                        if (!map.TryGetValue(intig, out var row)) map[intig] = row = [];
                        row[outig] = s;
                        unknown |= s.IsUnknown;
                    }

                if (unknown)
                    foreach (var row in map.Values)
                        foreach (int outig in row.Keys.ToList())
                            if (!row[outig].IsUnknown) row[outig] = row[outig] with { Found = -1, Tests = -1 };
                res.Repeats[node] = map;
                foreach (var row in map.Values)
                    foreach (var s in row.Values)
                    {
                        if (!s.IsUnknown)
                        {
                            known++;
                            Add(res.Finds, s.Found);
                            Add(res.Fractions, (int)((double)s.Found / s.Tests * 100));
                        }

                        Add(res.Calculated, s.Calculated);
                    }
            }

            if (repeats > 0 && known > 0)
            {
                long supported = res.Finds.Where(f => f.Key >= _o.Threshold).Sum(f => f.Value);
                if ((double)supported / known < 0.15) res.Failed = true;
            }
            else res.Failed = true;
            return res;
        }

        // ---- graph modification ----

        private sealed class Instance(int node, int original, List<int> intigs, List<int> outigs)
        {
            public readonly int Node = node, Original = original;
            public readonly List<int> Intigs = intigs, Outigs = outigs;
            public Instance Reverse() => new(Node ^ 1, Original ^ 1, Outigs.Select(o => o ^ 1).ToList(), Intigs.Select(i => i ^ 1).ToList());
        }

        private void ProcessGraph(Resolution res, HashSet<(int, int, int)> supported, HashSet<(int, int, int)> unsupported)
        {
            var instances = new Dictionary<int, List<Instance>>();
            int lastId = _g.NumVertices / 2;
            foreach (var (repeat, map) in res.Repeats)
            {
                instances[repeat] = [];
                instances[repeat ^ 1] = [];
                foreach (var (intig, row) in map)
                    foreach (var (outig, support) in row)
                    {
                        if (support.IsUnknown || support.Found >= _o.Threshold) supported.Add((intig, repeat, outig));
                        else
                        {
                            unsupported.Add((intig, repeat, outig));
                            supported.Remove((intig, repeat, outig));
                        }
                    }
            }

            foreach (var (repeat, map) in res.Repeats)
            {
                var forward = instances[repeat];
                var reverse = instances[repeat ^ 1];
                foreach (var (intig, row) in map)
                {
                    var outigs = row.Where(p => p.Value.IsUnknown || p.Value.Found >= _o.Threshold).Select(p => p.Key).ToList();
                    var match = forward.Find(x => x.Outigs.Count == outigs.Count && outigs.All(x.Outigs.Contains));
                    if (match != null) match.Intigs.Add(intig);
                    else if (outigs.Count > 0)
                        forward.Add(new Instance(forward.Count == 0 ? repeat : 2 * lastId++ + (repeat & 1), repeat, [intig], outigs));
                }

                if (forward.Count > 0) reverse.AddRange(forward.Select(i => i.Reverse()));
                else
                {
                    var empty = new Instance(repeat, repeat, [], []);
                    forward.Add(empty);
                    reverse.Add(empty.Reverse());
                }
            }

            var remove = new List<(int, int)>();
            var add = new List<(int U, int V, int D)>();
            var copies = new List<(int Original, int Node)>();
            foreach (var repeat in res.Repeats.Keys)
                foreach (var instance in instances[repeat])
                {
                    var into = new List<(int Node, int Original)>();
                    var outOf = new List<(int Node, int Original)>();
                    foreach (int intig in instance.Intigs)
                        if (instances.TryGetValue(intig, out var list)) into.AddRange(list.Where(i => i.Outigs.Contains(repeat)).Select(i => (i.Node, i.Original)));
                        else into.Add((intig, intig));
                    foreach (int outig in instance.Outigs)
                        if (instances.TryGetValue(outig, out var list)) outOf.AddRange(list.Where(i => i.Intigs.Contains(repeat)).Select(i => (i.Node, i.Original)));
                        else outOf.Add((outig, outig));
                    if (instance.Node == instance.Original)
                    {
                        remove.AddRange(_g.Out[instance.Original ^ 1].Select(v => (v ^ 1, instance.Original)));
                        remove.AddRange(_g.Out[instance.Original].Select(v => (instance.Original, v)));
                    }
                    else copies.Add((instance.Original, instance.Node));

                    add.AddRange(into.Select(i => (i.Node, instance.Node, Distance(i.Original, instance.Original))));
                    add.AddRange(outOf.Select(o => (instance.Node, o.Node, Distance(instance.Original, o.Original))));
                }

            foreach (var (u, v) in remove)
                if (_g.HasEdge(u, v)) _g.RemoveEdge(u, v);
            foreach (var (original, node) in copies.OrderBy(c => c.Node))
            {
                _sequences.Add(_sequences[original]);
                _sequences.Add(_sequences[original ^ 1]);
                _comments.Add(_comments[original / 2]);
                if (_g.AddVertex(NextName(), _g.Length[original], _g.Coverage[original]) != (node & ~1)) throw new InvalidOperationException("vertex numbering");
            }

            foreach (var (u, v, d) in add.OrderBy(e => e.U).ThenBy(e => e.V))
                if (!_g.HasEdge(u, v)) _g.AddEdge(u, v, d);
        }

        private string NextName() => (_nextName++).ToString(CultureInfo.InvariantCulture);

        private void AssembleContigs()
        {
            int before = _g.NumVertices;
            var next = _g.Clone();
            var paths = new List<List<int>>();
            bool Contiguous(int u) => next.Out[u].Count == 1 && next.InDegree(next.Out[u][0]) == 1;
            bool Extends(int u) => Contiguous(u) && next.Out[u][0] != (u ^ 1);
            for (int u = 0; u < before; u++)
            {
                if (!Contiguous(u) || Contiguous(u ^ 1) || next.Out[u][0] == (u ^ 1)) continue;
                var path = new List<int>();
                int v = u;
                while (Extends(v))
                {
                    path.Add(v);
                    v = next.Out[v][0];
                }

                path.Add(v);
                next.Merge(path);
                next.RemoveVertexIfUnambiguous(path);
                paths.Add(path);
            }

            for (int i = 0; i < paths.Count; i++) next.ContigNames[before / 2 + i] = NextName();
            foreach (var path in paths)
            {
                var sequence = new StringBuilder(_sequences[path[0]]);
                uint coverage = 0;
                for (int i = 0; i < path.Count; i++)
                {
                    coverage += _g.Coverage[path[i]];
                    if (i == 0) continue;
                    int overlap = -Distance(path[i - 1], path[i]);
                    sequence.Append(_sequences[path[i]], overlap, _sequences[path[i]].Length - overlap);
                }

                var comment = new StringBuilder();
                comment.Append(CultureInfo.InvariantCulture, $"{sequence.Length} {coverage} {_g.NodeName(path[0])}");
                if (path.Count == 3) comment.Append(',').Append(_g.NodeName(path[1]));
                else if (path.Count > 3) comment.Append(",...");
                comment.Append(',').Append(_g.NodeName(path[^1]));
                _sequences.Add(sequence.ToString());
                _sequences.Add(DnaSequence.GetReverseComplementString(sequence.ToString()));
                _comments.Add(comment.ToString());
            }

            _g = next;
        }

        private static string Format(SortedDictionary<int, long> histogram) =>
            string.Concat(histogram.Select(h => string.Create(CultureInfo.InvariantCulture, $"{h.Key}\t{h.Value}\n")));

        private void Resolve(IReadOnlyList<IReadOnlyList<string>> files)
        {
            if (!ReadStats(files)) return;
            var supported = new HashSet<(int, int, int)>();
            var unsupported = new HashSet<(int, int, int)>();
            foreach (var batch in _batches.ToList())
            {
                // ReadSize::current is a copy taken here
                _current = new ReadBatch(batch.Size) { Count = batch.Count, Factor = batch.Factor };
                _current.Sizes.UnionWith(batch.Sizes);
                foreach (int r in batch.R)
                {
                    _r = r;
                    BuildFilter(files);
                    for (int j = 0; j < 2; j++)
                    {
                        int before = unsupported.Count;
                        var res = ResolveRepeats();
                        if (!res.Failed)
                        {
                            ProcessGraph(res, supported, unsupported);
                            AssembleContigs();
                            if (!string.IsNullOrEmpty(_o.HistogramPrefix))
                            {
                                string prefix = string.Create(CultureInfo.InvariantCulture, $"{_o.HistogramPrefix}-r{_r}-{j + 1}-");
                                _histograms[prefix + "finds.tsv"] = Format(res.Finds);
                                _histograms[prefix + "percent-finds.tsv"] = Format(res.Fractions)
                                    + (res.Fractions.Count == 0 || res.Fractions.Keys.Last() != 100 ? "100\t0\n" : "");
                                _histograms[prefix + "calculated-tests.tsv"] = Format(res.Calculated);
                            }
                        }

                        if (unsupported.Count == before) break;
                    }
                }
            }
        }

        /// <summary>glibc <c>rand()</c> with the default seed 1 (TYPE_3), used by <c>std::random_shuffle</c>.</summary>
        private sealed class GlibcRandom
        {
            private readonly int[] _state = new int[31];
            private int _front = 3, _rear;

            public GlibcRandom()
            {
                _state[0] = 1;
                for (int i = 1; i < 31; i++)
                {
                    long v = 16807L * _state[i - 1] % 2147483647;
                    _state[i] = (int)(v < 0 ? v + 2147483647 : v);
                }

                for (int i = 0; i < 310; i++) Next();
            }

            private int Next()
            {
                _state[_front] = unchecked(_state[_front] + _state[_rear]);
                int value = _state[_front];
                _front = (_front + 1) % 31;
                _rear = (_rear + 1) % 31;
                return (int)((uint)value >> 1);
            }

            public void Shuffle<T>(List<T> list)
            {
                for (int i = 1; i < list.Count; i++)
                {
                    int j = Next() % (i + 1);
                    (list[i], list[j]) = (list[j], list[i]);
                }
            }
        }
    }

    private sealed partial class PoGraph
    {
        public bool TryFindContig(string name, out int index) => _ids.TryGetValue(name, out index);

        public PoGraph Clone()
        {
            var g = new PoGraph { K = K };
            g.Out.AddRange(Out.Select(l => l.ToList()));
            g.Dist.AddRange(Dist.Select(l => l.ToList()));
            g.Removed.AddRange(Removed);
            g.ContigNames.AddRange(ContigNames);
            g.Length.AddRange(Length);
            g.Coverage.AddRange(Coverage);
            foreach (var p in _ids) g._ids[p.Key] = p.Value;
            return g;
        }
    }
}
