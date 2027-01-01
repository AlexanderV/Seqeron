using System.Globalization;
using System.Text;
using Seqeron.Genomics.Infrastructure;

namespace Seqeron.Genomics.Alignment;

// ASSEMBLY-SCAFFOLD-001 B10 P35: ABySS 2.3.7 abyss-sealer (Sealer/sealer.cc) with the parts of Konnector it uses (Konnector/konnector.h connectPairs,
// DBGBloom.h, DBGBloomAlgorithms.h), Bloom/BloomFilter.h and CascadingBloomFilter.h, Graph/BidirectionalBFS.h, ConstrainedBidiBFSVisitor.h,
// AllPathsSearch.h, HashGraph.h and Common/MemUtils.h; verified byte for byte (scaffolds, merged gaps, flanks, log, search trace) against the real binary.

/// <summary>Parameters of <see cref="SequenceAssembler.AbyssSealer"/>: the options of <c>abyss-sealer</c> with their defaults.</summary>
/// <param name="KmerSizes"><c>-k</c>, in the order given (<c>abyss-pe</c> passes 90, 80, 70, 60, 50, 40, 30): each k closes the gaps the earlier ones left.</param>
public sealed record AbyssSealerOptions(IReadOnlyList<int> KmerSizes)
{
    /// <summary>The k-mer sizes of <c>abyss-pe seal-scaffolds</c> (<c>sealer_ks</c>).</summary>
    public static IReadOnlyList<int> AbyssPeKmerSizes { get; } = [90, 80, 70, 60, 50, 40, 30];

    /// <summary><c>-b</c>: bytes of the two levels of the counting (cascading) Bloom filter; needed for every k without a prebuilt filter.</summary>
    public long? BloomSize { get; init; }
    /// <summary><c>-i</c>: prebuilt filters (the files of <c>abyss-bloom build</c>, see <see cref="SequenceAssembler.AbyssBuildKonnectorBloom"/>), for the first k-mer sizes in order.</summary>
    public IReadOnlyList<byte[]>? BloomFilters { get; init; }
    /// <summary><c>-L</c>: length of the scaftig ends used as pseudo reads.</summary>
    public int FlankLength { get; init; } = 100;
    /// <summary><c>-G</c>: the largest gap to fill.</summary>
    public int MaxGapLength { get; init; } = 800;
    /// <summary><c>-f</c>: minimum length of a merged sequence.</summary>
    public int MinFrag { get; init; }
    /// <summary><c>-F</c> (0 = not given): sets <c>-G</c> to <c>F - 2L</c>.</summary>
    public int MaxFrag { get; init; }
    /// <summary><c>-B</c> (null = no limit).</summary>
    public int? MaxBranches { get; init; }
    /// <summary><c>-C</c>: edges a search may traverse (null = no limit).</summary>
    public int? MaxCost { get; init; } = 100000;
    /// <summary><c>-P</c>: paths merged at most (0 to 100000; the binary aborts with <c>std::bad_alloc</c> on <c>nolimit</c>).</summary>
    public int MaxPaths { get; init; } = 2;
    /// <summary><c>-M</c>: mismatches between alternate paths (null = no limit); with more than two paths every consensus base counts as a mismatch.</summary>
    public int? MaxMismatches { get; init; }
    /// <summary><c>-m</c>: mismatches between path and flanks (null = no limit). As in the binary it only changes the counters: the gap is closed anyway.</summary>
    public int? MaxFlankMismatches { get; init; }
    /// <summary><c>-e</c>: correct one base of a flank that has no k-mer in the filter.</summary>
    public bool FixErrors { get; init; }
    /// <summary><c>--mask</c>: write the bases not in the flanks in lower case.</summary>
    public bool Mask { get; init; }
    /// <summary><c>--lower</c>: lower-case IUPAC letters are gaps too, and masked ends are kept.</summary>
    public bool Lower { get; init; }
    /// <summary><c>--chastity</c> (default): discard unchaste reads.</summary>
    public bool Chastity { get; init; } = true;
    /// <summary><c>--trim-masked</c>: remove lower-case ends of reads and scaffolds (the binary does by default, although its help says otherwise).</summary>
    public bool TrimMasked { get; init; } = true;
    /// <summary><c>-q</c>: trim read ends below this quality (0 = off).</summary>
    public int TrimQuality { get; init; }
    /// <summary>33 (default) or 64 (<c>--illumina-quality</c>).</summary>
    public int QualityOffset { get; init; } = 33;
    /// <summary><c>-s</c>: bytes of memory one search may use before it is abandoned (the binary's own estimate).</summary>
    public long SearchMemory { get; init; } = 500L * 1024 * 1024;
    /// <summary>The names printed in the log for <see cref="BloomFilters"/> (the <c>-i</c> paths).</summary>
    public IReadOnlyList<string>? BloomFilterNames { get; init; }
}

/// <summary>The files <c>abyss-sealer</c> writes.</summary>
/// <param name="Scaffolds"><c>PREFIX_scaffold.fa</c>.</param>
/// <param name="Merged"><c>PREFIX_merged.fa</c>: the merged sequence of every closed gap (<c>&gt;scaffold_position_newgaplength</c>).</param>
/// <param name="Log"><c>PREFIX_log.txt</c>.</param>
/// <param name="Flanks1"><c>PREFIX_flanks_1.fa</c> (<c>--print-flanks</c>).</param>
/// <param name="Flanks2"><c>PREFIX_flanks_2.fa</c>.</param>
/// <param name="Gaps">The <c>-g</c> file.</param>
/// <param name="Trace">The <c>-t</c> file: one line of search statistics per gap and k.</param>
/// <param name="GapsFound">Gaps counted in the scaffolds.</param>
/// <param name="GapsClosed">Gaps closed.</param>
public sealed record AbyssSealerResult(string Scaffolds, string Merged, string Log, string Flanks1, string Flanks2, string Gaps, string Trace, int GapsFound, int GapsClosed);

public static partial class SequenceAssembler
{
    private enum SealerResult { FoundPath, TooManyPaths, TooManyBranches, PathContainsCycle, MaxCostExceeded, ExceededMemLimit, NoPath }

    private static readonly string[] SealerResultLabels = ["FOUND_PATH", "TOO_MANY_PATHS", "TOO_MANY_BRANCHES", "PATH_CONTAINS_CYCLE", "MAX_COST_EXCEEDED", "EXCEEDED_MEM_LIMIT", "NO_PATH"];

    private const uint SealerNoLimit = uint.MaxValue;
    private const int SealerBloomLevels = 2;

    /// <summary>A Bloom filter of one hash function (<c>Konnector::BloomFilter</c>): <c>CityHash64WithSeed</c> of the packed canonical k-mer modulo the size.</summary>
    private sealed class KonnectorBloom(long size, ulong seed, byte[]? bits = null)
    {
        public long Size { get; } = size;
        public ulong Seed { get; } = seed;
        public byte[] Bits { get; } = bits ?? new byte[checked((int)((size + 7) / 8))];
        public bool this[long i] => (Bits[i >> 3] & (1 << (7 - (int)(i & 7)))) != 0;
        public void Set(long i) => Bits[i >> 3] |= (byte)(1 << (7 - (int)(i & 7)));

        public long Position(ReadOnlySpan<char> kmer)
        {
            int k = kmer.Length;
            bool canonical = true;
            for (int i = 0, j = k - 1; i < (k + 1) / 2; i++, j--)
            {
                int b = AbyssBaseCode(kmer[i]), rc = 3 - AbyssBaseCode(kmer[j]);
                if (b == rc) continue;
                canonical = rc > b;
                break;
            }

            Span<byte> packed = stackalloc byte[48];
            packed = packed[..((k + 3) / 4)];
            packed.Clear();
            for (int i = 0; i < k; i++)
            {
                int code = canonical ? AbyssBaseCode(kmer[i]) : 3 - AbyssBaseCode(kmer[k - 1 - i]);
                packed[i >> 2] |= (byte)(code << (2 * (3 - (i & 3))));
            }

            return (long)(CityHashLen16(CityHash64(packed) - CityK2, Seed) % (ulong)Size);
        }

        public bool Contains(ReadOnlySpan<char> kmer) => this[Position(kmer)];
    }

    private static int AbyssBaseCode(char c) => c switch { 'A' => 0, 'C' => 1, 'G' => 2, _ => 3 };

    /// <summary><c>Bloom::loadFile</c> of the reads into a cascading Bloom filter: a k-mer reaches a level when all lower ones already hold it.</summary>
    private static KonnectorBloom[] LoadKonnectorBloom(IReadOnlyList<string> reads, int k, long levelBits, int levels, ulong seed)
    {
        var filters = new KonnectorBloom[levels];
        for (int i = 0; i < levels; i++) filters[i] = new KonnectorBloom(levelBits, seed);
        foreach (string read in reads)
        {
            int invalid = -1; // the last position so far that is not A, C, G or T
            for (int end = 0; end < read.Length; end++)
            {
                if (read[end] is not ('A' or 'C' or 'G' or 'T')) invalid = end;
                int start = end - k + 1;
                if (start < 0 || invalid >= start) continue;
                long position = filters[0].Position(read.AsSpan(start, k));
                foreach (var filter in filters)
                {
                    if (filter[position]) continue;
                    filter.Set(position);
                    break;
                }
            }
        }

        return filters;
    }

    /// <summary>The reads as <c>FastaReader</c> hands them to the Bloom filter.</summary>
    private static List<string> SealerReads(IReadOnlyList<AbyssPeRead> reads, bool chastity, bool trimMasked, int trimQuality, int qualityOffset)
    {
        var result = new List<string>(reads.Count);
        foreach (var read in reads)
        {
            CheckAbyssRead(read, nameof(reads));
            if (chastity && read.Unchaste) continue;
            string sequence = trimMasked ? read.Sequence : read.Sequence.ToUpperInvariant();
            result.Add(TrimAbyssRead(sequence, read.Quality, trimQuality, 0, qualityOffset));
        }

        return result;
    }

    private static long SealerLevelBits(long bytes, int levels)
    {
        // ConcurrentBloomFilter of the OpenMP build: 1000 locks of size / 1000 rounded down to bytes (a smaller filter divides by zero)
        if (bytes <= 0 || bytes > (long)Array.MaxLength * levels) throw new ArgumentException("the Bloom filter size is out of range.");
        long bits = bytes * 8 / levels;
        if (bits / 1000 < 8) throw new ArgumentException($"the Bloom filter is too small: abyss-sealer needs at least 8000 bits per level ({1000 * levels} bytes).");
        return bits;
    }

    /// <summary>
    /// ABySS 2.3.7 <c>abyss-bloom build -t konnector -k K -b BYTES -l LEVELS [-h SEED]</c>: the file of the last level of the cascading Bloom filter of the
    /// reads (header <c>version, k, bits, range, seed</c> and the bits), as <c>abyss-sealer -i</c> loads it.
    /// </summary>
    /// <param name="reads">The reads (unchaste ones are discarded, lower-case ends trimmed).</param>
    /// <param name="k">The k-mer size (1 to 192).</param>
    /// <param name="bloomSize">The size in bytes of all levels together.</param>
    /// <param name="levels">The number of levels: a k-mer is in the file when it occurs at least this often.</param>
    /// <param name="hashSeed">The seed of the hash function.</param>
    public static byte[] AbyssBuildKonnectorBloom(IReadOnlyList<AbyssPeRead> reads, int k, long bloomSize, int levels = 1, ulong hashSeed = 0)
    {
        ArgumentNullException.ThrowIfNull(reads);
        ArgumentOutOfRangeException.ThrowIfLessThan(k, 1);
        ArgumentOutOfRangeException.ThrowIfGreaterThan(k, 192);
        ArgumentOutOfRangeException.ThrowIfLessThan(levels, 1);
        ArgumentOutOfRangeException.ThrowIfGreaterThan(levels, 255);
        var filter = LoadKonnectorBloom(SealerReads(reads, true, true, 0, 33), k, SealerLevelBits(bloomSize, levels), levels, hashSeed)[^1];
        byte[] header = Encoding.ASCII.GetBytes(string.Create(CultureInfo.InvariantCulture, $"5\n{k}\n{filter.Size}\t0\t{filter.Size - 1}\n{hashSeed}\n"));
        return [.. header, .. filter.Bits];
    }

    private static KonnectorBloom ReadKonnectorBloom(byte[] file, int k)
    {
        ArgumentNullException.ThrowIfNull(file);
        int position = 0;
        string Line()
        {
            int end = Array.IndexOf(file, (byte)'\n', position);
            if (end < 0) throw new ArgumentException("bloomFilters: truncated header.");
            string line = Encoding.ASCII.GetString(file, position, end - position);
            position = end + 1;
            return line;
        }

        if (Line() != "5") throw new ArgumentException("bloomFilters: the bloom filter version does not match the version 5 required.");
        if (!int.TryParse(Line(), NumberStyles.None, CultureInfo.InvariantCulture, out int fileK) || fileK != k)
            throw new ArgumentException($"bloomFilters: this k = {k} filter was built with another k-mer size.");
        var range = Line().Split('\t');
        if (range.Length != 3 || !long.TryParse(range[0], NumberStyles.None, CultureInfo.InvariantCulture, out long size)
            || range[1] != "0" || size <= 0 || range[2] != (size - 1).ToString(CultureInfo.InvariantCulture)
            || !ulong.TryParse(Line(), NumberStyles.None, CultureInfo.InvariantCulture, out ulong seed))
            throw new ArgumentException("bloomFilters: not a whole Bloom filter file (a window of -w cannot be loaded alone).");
        if (file.Length - position != (size + 7) / 8) throw new ArgumentException("bloomFilters: the bit array does not have the size of the header.");
        return new KonnectorBloom(size, seed, file[position..]);
    }

    #region graph search

    private static string SealerShift(string kmer, int code) => string.Concat(kmer.AsSpan(1), "ACGT".AsSpan(code, 1));

    private static string SealerPrepend(string kmer, int code) => string.Concat("ACGT".AsSpan(code, 1), kmer.AsSpan(0, kmer.Length - 1));

    /// <summary><c>HashGraph&lt;Kmer&gt;</c>: successors in insertion order, no parallel edges.</summary>
    private sealed class SealerTraversalGraph
    {
        public readonly Dictionary<string, List<string>> Vertices = new(StringComparer.Ordinal);
        private long _edges;

        public void AddEdge(string u, string v)
        {
            if (!Vertices.TryGetValue(u, out var successors))
            {
                successors = [];
                Vertices.Add(u, successors);
            }

            if (!successors.Contains(v))
            {
                successors.Add(v);
                _edges++;
            }

            if (!Vertices.ContainsKey(v)) Vertices.Add(v, []);
        }

        // sizeof(Kmer) = 48 (MAX_KMER 192), sizeof(pair<const Kmer, vector>) = 72
        public long MemorySize() => _edges * 48 + Vertices.Count * (72L + 24) + SealerEmptyBuckets(Vertices.Count);
    }

    private static long SealerEmptyBuckets(int count)
    {
        int buckets = LibstdcxxUnorderedKeys.BucketCountAfter(count);
        float load = (float)count / buckets;
        return (long)((1.0 - load) * buckets * 8);
    }

    /// <summary><c>ConstrainedBidiBFSVisitor</c> with <c>bidirectionalBFS</c> on the Bloom filter de Bruijn graph.</summary>
    private sealed class SealerSearch
    {
        private readonly KonnectorBloom _bloom;
        private readonly string _start, _goal;
        private readonly uint _maxPaths, _maxBranches, _maxCost;
        private readonly ushort _minPathLength, _maxPathLength;
        private readonly long _memLimit;
        private readonly ushort[] _maxDepth = new ushort[2];
        public readonly ushort[] MaxDepthVisited = new ushort[2];
        private readonly SealerTraversalGraph[] _graph = [new(), new()];
        private readonly Dictionary<string, ushort>[] _depth = [new(StringComparer.Ordinal), new(StringComparer.Ordinal)];
        private readonly HashSet<(string, string)> _commonSet = [];
        // std::unordered_set<Edge, EdgeHash> with maxPaths buckets; it is never rehashed before the search is abandoned
        private readonly LinkedList<(string U, string V)> _common = new();
        private readonly Dictionary<ulong, LinkedListNode<(string U, string V)>> _bucketHeads = [];
        private readonly ulong _buckets;
        private readonly List<List<string>> _found = [];
        private uint _cost;
        private int _memCheck;
        private bool _tooManyBranches, _maxCostExceeded, _tooManyPaths, _exceededMemLimit;

        public uint PeakActiveBranches { get; private set; }
        public ulong NodesVisited { get; private set; }
        public uint Cost => _cost;

        public SealerSearch(KonnectorBloom bloom, string start, string goal, uint maxPaths, ushort minPathLength, ushort maxPathLength,
            uint maxBranches, uint maxCost, long memLimit)
        {
            (_bloom, _start, _goal, _maxPaths, _minPathLength, _maxPathLength, _maxBranches, _maxCost, _memLimit) =
                (bloom, start, goal, maxPaths, minPathLength, maxPathLength, maxBranches, maxCost, memLimit);
            ushort maxDepth = unchecked((ushort)(maxPathLength - 1));
            _maxDepth[0] = (ushort)(maxDepth / 2 + maxDepth % 2);
            _maxDepth[1] = (ushort)(maxDepth / 2);
            _buckets = (ulong)LibstdcxxUnorderedKeys.BucketCountForHint((int)maxPaths);
            if (start == goal && 1 >= _minPathLength) _found.Add([start]);
        }

        public long MemorySize() => _graph[0].MemorySize() + _graph[1].MemorySize() + DepthSize(_depth[0]) + DepthSize(_depth[1]);

        // sizeof(pair<const Kmer, unsigned short>) = 50
        private static long DepthSize(Dictionary<string, ushort> map) => map.Count * (50L + 24) + SealerEmptyBuckets(map.Count);

        private bool Discover(int activeBranches)
        {
            if (_maxBranches != SealerNoLimit && (uint)activeBranches >= _maxBranches)
            {
                _tooManyBranches = true;
                return false;
            }

            NodesVisited++;
            PeakActiveBranches = Math.Max(PeakActiveBranches, (uint)activeBranches + 1);
            return true;
        }

        public void Run()
        {
            Queue<string>[] queue = [new(), new()];
            HashSet<string>[] seen = [new(StringComparer.Ordinal) { _start }, new(StringComparer.Ordinal) { _goal }];
            Discover(0);
            Discover(0);
            queue[0].Enqueue(_start);
            queue[1].Enqueue(_goal);
            int dir = 0;
            while (queue[0].Count > 0 || queue[1].Count > 0)
            {
                var q = queue[dir];
                string u = q.Dequeue();
                string next = dir == 0 ? SealerShift(u, 0) : SealerPrepend(u, 0);
                var chars = next.ToCharArray();
                int changed = dir == 0 ? chars.Length - 1 : 0;
                for (int code = 0; code < 4; code++)
                {
                    chars[changed] = "ACGT"[code];
                    if (!_bloom.Contains(chars)) continue;
                    string v = new(chars);
                    var edge = dir == 0 ? (u, v) : (v, u);
                    if (seen[1 - dir].Contains(v))
                    {
                        if (!CommonEdge(edge, dir)) return;
                    }
                    else if (!seen[dir].Contains(v))
                    {
                        if (!Discover(q.Count)) return;
                        int r = TreeEdge(edge, dir);
                        if (r < 0) return;
                        if (r == 0) continue;
                        seen[dir].Add(v);
                        q.Enqueue(v);
                    }
                    else if (!Traverse(edge, dir))
                    {
                        return;
                    }
                }

                if (dir == 1 && queue[0].Count > 0) dir = 0;
                else if (dir == 0 && queue[1].Count > 0) dir = 1;
            }
        }

        private bool CountCost()
        {
            if (_cost >= _maxCost)
            {
                _maxCostExceeded = true;
                return false;
            }

            _cost++;
            return true;
        }

        private bool Traverse((string U, string V) edge, int dir) => CountCost() && RecordEdge(edge, dir);

        /// <summary>-1 abort, 0 the target is beyond the depth limit, 1 visit the target.</summary>
        private int TreeEdge((string U, string V) edge, int dir)
        {
            if (!CountCost()) return -1;
            var (parent, child) = dir == 0 ? edge : (edge.V, edge.U);
            _depth[dir].TryAdd(parent, 0);
            ushort depth = _depth[dir][parent];
            if (depth == _maxDepth[dir]) return 0;
            ushort childDepth = unchecked((ushort)(depth + 1));
            _depth[dir][child] = childDepth;
            MaxDepthVisited[dir] = Math.Max(MaxDepthVisited[dir], childDepth);
            return RecordEdge(edge, dir) ? 1 : -1;
        }

        private bool CommonEdge((string U, string V) edge, int dir)
        {
            if (!CountCost()) return false;
            string parent = dir == 0 ? edge.U : edge.V;
            _depth[dir].TryAdd(parent, 0);
            if (_depth[dir][parent] >= _maxDepth[dir]) return true;
            if (_commonSet.Add(edge))
            {
                ulong bucket = (AbyssKmerHash(edge.U) ^ AbyssKmerHash(edge.V)) % _buckets;
                if (_bucketHeads.TryGetValue(bucket, out var head)) _bucketHeads[bucket] = _common.AddBefore(head, edge);
                else _bucketHeads[bucket] = _common.AddFirst(edge);
            }

            if ((uint)_commonSet.Count > _maxPaths)
            {
                _tooManyPaths = true;
                return false;
            }

            return RecordEdge(edge, 0) && RecordEdge(edge, 1);
        }

        private bool RecordEdge((string U, string V) edge, int dir)
        {
            if (++_memCheck >= 1000)
            {
                _memCheck = 0;
                if (MemorySize() > _memLimit)
                {
                    _exceededMemLimit = true;
                    return false;
                }
            }

            if (dir == 0) _graph[0].AddEdge(edge.V, edge.U);
            else _graph[1].AddEdge(edge.U, edge.V);
            return true;
        }

        public SealerResult PathsToGoal(out List<List<string>> paths)
        {
            paths = [];
            if (_tooManyPaths) return SealerResult.TooManyPaths;
            if (_tooManyBranches) return SealerResult.TooManyBranches;
            if (_maxCostExceeded) return SealerResult.MaxCostExceeded;
            if (_exceededMemLimit) return SealerResult.ExceededMemLimit;
            var result = BuildPaths();
            if (result == SealerResult.FoundPath) paths = _found;
            return result;
        }

        private SealerResult BuildPaths()
        {
            var overall = _found.Count > 0 ? SealerResult.FoundPath : SealerResult.NoPath;
            foreach (var edge in _common)
            {
                var result = BuildPaths(edge);
                if (result == SealerResult.FoundPath) overall = result;
                else if (result != SealerResult.NoPath) return result;
            }

            return overall;
        }

        private SealerResult BuildPaths((string U, string V) edge)
        {
            if (_cost > _maxCost)
            {
                _maxCostExceeded = true;
                return SealerResult.MaxCostExceeded;
            }

            var (code, left, cost) = AllPaths(_graph[0], edge.U, _start, unchecked(_maxPaths - (uint)_found.Count), _maxDepth[0], unchecked(_maxCost - _cost));
            _cost = unchecked(_cost + cost);
            if (code == SealerResult.FoundPath)
            {
                var (rightCode, right, rightCost) = AllPaths(_graph[1], edge.V, _goal, unchecked(_maxPaths - (uint)_found.Count) / (uint)left.Count, _maxDepth[1], unchecked(_maxCost - _cost));
                _cost = unchecked(_cost + rightCost);
                code = rightCode;
                if (code == SealerResult.FoundPath)
                {
                    bool added = false;
                    foreach (var toStart in left)
                        foreach (var toGoal in right)
                        {
                            int length = toStart.Count + toGoal.Count;
                            if (length < _minPathLength || length > _maxPathLength) continue;
                            var path = new List<string>(length);
                            for (int i = toStart.Count - 1; i >= 0; i--) path.Add(toStart[i]);
                            path.AddRange(toGoal);
                            _found.Add(path);
                            added = true;
                        }

                    code = added ? SealerResult.FoundPath : SealerResult.NoPath;
                }
            }

            if (code == SealerResult.MaxCostExceeded) _maxCostExceeded = true;
            else if (code == SealerResult.TooManyPaths) _tooManyPaths = true;
            return code;
        }

        /// <summary><c>allPathsSearch</c>: depth-first enumeration of the simple paths from <paramref name="start"/> to <paramref name="goal"/>.</summary>
        private static (SealerResult Code, List<List<string>> Paths, uint Cost) AllPaths(
            SealerTraversalGraph g, string start, string goal, uint maxPaths, uint maxDepth, uint maxCost)
        {
            var visited = new HashSet<string>(StringComparer.Ordinal) { start };
            var cycle = new HashSet<string>(StringComparer.Ordinal);
            var path = new List<string> { start };
            var edges = new List<(List<string> Successors, int Next)> { (g.Vertices[start], 0) };
            var paths = new List<List<string>>();
            uint cost = 0;
            while (path.Count > 0 && cost <= maxCost)
            {
                if (path[^1] == goal)
                {
                    if (maxPaths != SealerNoLimit && (uint)paths.Count >= maxPaths) return (SealerResult.TooManyPaths, paths, cost);
                    if (cycle.Count > 0) return (SealerResult.PathContainsCycle, paths, cost);
                    paths.Add([.. path]);
                }

                while (path.Count > 0)
                {
                    var (successors, next) = edges[^1];
                    if ((uint)(path.Count - 1) >= maxDepth || next == successors.Count)
                    {
                        visited.Remove(path[^1]);
                        cycle.Remove(path[^1]);
                        path.RemoveAt(path.Count - 1);
                        edges.RemoveAt(edges.Count - 1);
                        if (path.Count > 0) edges[^1] = (edges[^1].Successors, edges[^1].Next + 1);
                        continue;
                    }

                    string v = successors[next];
                    if (visited.Contains(v))
                    {
                        cycle.Add(v);
                        edges[^1] = (successors, next + 1);
                        continue;
                    }

                    path.Add(v);
                    edges.Add((g.Vertices[v], 0));
                    visited.Add(v);
                    cost++;
                    break;
                }
            }

            var code = paths.Count == 0 ? SealerResult.NoPath : SealerResult.FoundPath;
            if (cost > maxCost) code = SealerResult.MaxCostExceeded;
            return (code, paths, cost);
        }
    }

    #endregion

    #region connect pairs

    private sealed class SealerConnection
    {
        public SealerResult Result = SealerResult.NoPath;
        public uint Cost, Breadth, PathMismatches, ReadMismatches;
        public ulong Nodes;
        public ushort DepthForward, DepthReverse;
        public int? StartPosition, GoalPosition;
        public float PathIdentity, ReadIdentity;
        public long Memory;
        public List<string> Merged = [];
        public string Consensus = "";
    }

    /// <summary><c>getStartKmerPos</c> (forward): the k-mer nearest the end that starts a run of <paramref name="threshold"/> k-mers in the graph, else the longest run.</summary>
    private static int? SealerStartKmer(string sequence, int k, KonnectorBloom bloom, int threshold)
    {
        if (sequence.Length < k) return null;
        int count = 0, best = 0, bestPosition = 0, i;
        for (i = sequence.Length - k; i >= 0; i--)
        {
            var kmer = sequence.AsSpan(i, k);
            if (kmer.IndexOfAnyExcept("ACGT") >= 0 || !bloom.Contains(kmer))
            {
                if (count > best) (bestPosition, best) = (i + 1, count);
                count = 0;
            }
            else if (++count >= threshold)
            {
                return i;
            }
        }

        if (count > best) (bestPosition, best) = (i + 1, count);
        return best == 0 ? null : bestPosition;
    }

    /// <summary><c>correctSingleBaseError</c>: the substitution that puts the most k-mers (at least 4) of its window into the graph.</summary>
    private static string? SealerCorrectBase(string read, int k, KonnectorBloom bloom)
    {
        if (read.Length < k) return null;
        int bestScore = 0, bestPosition = 0;
        char bestBase = 'N';
        for (int i = 0; i < read.Length; i++)
        {
            int start = Math.Max(i - k + 1, 0), end = Math.Min(i + k - 1, read.Length - 1);
            var window = read[start..(end + 1)].ToCharArray();
            foreach (char b in "AGCT")
            {
                if (read[i] == b) continue;
                window[i - start] = b;
                int score = 0, invalid = -1;
                for (int last = 0; last < window.Length; last++)
                {
                    if (window[last] is not ('A' or 'C' or 'G' or 'T')) invalid = last;
                    int first = last - k + 1;
                    if (first >= 0 && invalid < first && bloom.Contains(window.AsSpan(first, k))) score++;
                }

                if (score > 3 && score > bestScore) (bestScore, bestPosition, bestBase) = (score, i, b);
            }
        }

        if (bestScore == 0) return null;
        return string.Concat(read.AsSpan(0, bestPosition), [bestBase], read.AsSpan(bestPosition + 1));
    }

    private static string SealerReverseComplement(string sequence)
    {
        var result = new char[sequence.Length];
        for (int i = 0; i < result.Length; i++)
        {
            char c = sequence[sequence.Length - 1 - i];
            char upper = char.ToUpperInvariant(c);
            char complement = upper switch
            {
                'A' => 'T', 'C' => 'G', 'G' => 'C', 'T' => 'A', 'M' => 'K', 'R' => 'Y', 'W' => 'W', 'S' => 'S', 'Y' => 'R', 'K' => 'M',
                'V' => 'B', 'H' => 'D', 'D' => 'H', 'B' => 'V', 'N' => 'N',
                _ => throw new ArgumentException($"unexpected character `{c}' in a scaftig."),
            };
            result[i] = c == upper ? complement : char.ToLowerInvariant(complement);
        }

        return new string(result);
    }

    /// <summary><c>maskNew</c>: upper-cases the bases of the merged sequence that agree with the reads and counts the others.</summary>
    private static (string Merged, uint Mismatches) SealerMaskNew(string read1, string read2, string merged, bool mask)
    {
        string r1 = read1, r2 = SealerReverseComplement(read2);
        var result = merged.ToCharArray();
        if (mask)
        {
            r1 = r1.ToLowerInvariant();
            r2 = r2.ToLowerInvariant();
            for (int i = 0; i < result.Length; i++) result[i] = char.ToLowerInvariant(result[i]);
        }

        uint mismatches = 0;
        if (r1.Length > result.Length || r2.Length > result.Length) throw new InvalidOperationException("maskNew assertion failed: the merged sequence is shorter than a flank.");
        foreach (var (read, offset) in new[] { (r1, 0), (r2, result.Length - r2.Length) })
            for (int i = 0; i < read.Length; i++)
            {
                if (read[i] == result[offset + i]) result[offset + i] = char.ToUpperInvariant(read[i]);
                else mismatches++;
            }

        return (new string(result), mismatches);
    }

    private static SealerConnection SealerConnect(int k, string read1, string read2, KonnectorBloom bloom, AbyssSealerOptions o, int maxMerged)
    {
        var result = new SealerConnection();
        if (read1.Length < k || read2.Length < k) return result;
        int? start = SealerStartKmer(read1, k, bloom, 3), goal = SealerStartKmer(read2, k, bloom, 3);
        string first = read1, second = read2;
        if (start == null && o.FixErrors && SealerCorrectBase(read1, k, bloom) is { } corrected1)
        {
            first = corrected1;
            start = SealerStartKmer(first, k, bloom, 1);
        }

        if (goal == null && o.FixErrors && SealerCorrectBase(read2, k, bloom) is { } corrected2)
        {
            second = corrected2;
            goal = SealerStartKmer(second, k, bloom, 1);
        }

        if (start is not { } s || goal is not { } g) return result;
        (result.StartPosition, result.GoalPosition) = (s, g);
        int maxPathLength = maxMerged - k + 1 - s - g;
        if (maxPathLength < 0) throw new InvalidOperationException("connectPairs assertion failed: the maximum merged length is shorter than the flanks.");
        int minPathLength = Math.Max(Math.Max(0, o.MinFrag - k + 1 - s - g), Math.Max(first.Length - k + 1 - s, second.Length - k + 1 - g));

        var search = new SealerSearch(bloom, first.Substring(s, k), SealerReverseComplement(second.Substring(g, k)), (uint)o.MaxPaths,
            unchecked((ushort)minPathLength), unchecked((ushort)maxPathLength), o.MaxBranches is { } mb ? (uint)mb : SealerNoLimit,
            o.MaxCost is { } mc ? (uint)mc : SealerNoLimit, o.SearchMemory);
        search.Run();
        result.Result = search.PathsToGoal(out var paths);
        (result.Cost, result.Nodes, result.Breadth) = (search.Cost, search.NodesVisited, search.PeakActiveBranches);
        (result.DepthForward, result.DepthReverse, result.Memory) = (search.MaxDepthVisited[0], search.MaxDepthVisited[1], search.MemorySize());
        if (result.Result != SealerResult.FoundPath) return result;

        var connecting = paths.Select(p =>
        {
            var sb = new StringBuilder(p[0]);
            for (int i = 1; i < p.Count; i++) sb.Append(p[i][^1]);
            return sb.ToString();
        }).ToList();
        string prefix = first[..s], suffix = SealerReverseComplement(second[..g]);
        int readPairLength = read1.Length + read2.Length;
        string consensus;
        if (connecting.Count == 1)
        {
            consensus = connecting[0];
            result.PathIdentity = 100.0f;
        }
        else
        {
            var (matches, size, aligned) = AbyssAlignSeqs(connecting);
            consensus = aligned;
            result.PathMismatches = (uint)size - matches;
            result.PathIdentity = 100.0f * (float)((uint)consensus.Length - result.PathMismatches) / consensus.Length;
        }

        (string merged, result.ReadMismatches) = SealerMaskNew(read1, read2, prefix + consensus + suffix, o.Mask);
        result.ReadIdentity = 100.0f * (float)unchecked((uint)readPairLength - result.ReadMismatches) / readPairLength;
        result.Consensus = merged;
        result.Merged = connecting.Count == 1 ? [merged] : connecting.Select(c => prefix + c + suffix).ToList();
        return result;
    }

    #endregion

    private readonly record struct SealerGap(int LeftStart, int LeftEnd, int RightStart, int RightEnd);

    private static readonly System.Buffers.SearchValues<char> SealerColourProbe = System.Buffers.SearchValues.Create("ACGTacgt0123");

    /// <summary>The scaffolds as <c>FastaReader</c> reads them.</summary>
    private static List<(string Id, string Comment, string Sequence)> SealerScaffolds(string fasta, AbyssSealerOptions o)
    {
        var records = new List<(string, string, string)>();
        var lines = fasta.Split('\n');
        int n = lines[^1].Length == 0 ? lines.Length - 1 : lines.Length;
        char Peek(int i) => i < n && lines[i].Length > 0 ? lines[i][0] : '\0';
        for (int i = 0; i < n;)
        {
            if (Peek(i) == '#') { i++; continue; }
            string header = lines[i++].TrimEnd('\r');
            if (header.Length == 0 || header[0] != '>') throw new ArgumentException("scaffoldFasta: expected a FASTA header.", nameof(fasta));
            var parts = header[1..].TrimStart().Split([' ', '\t'], 2);
            string id = parts[0], comment = parts.Length > 1 ? parts[1].TrimStart() : "";
            if (o.Chastity && comment.Length > 3 && comment[1] == ':' && comment[3] == ':' && comment[2] == 'Y')
            {
                while (i < n && Peek(i) != '>' && Peek(i) != '#') i++;
                continue;
            }

            if (comment.Length > 3 && comment[1] == ':' && comment[3] == ':' && id.Length > 2 && id[^2] != '/') id += "/" + comment[0];
            var sequence = new StringBuilder(i < n ? lines[i++].TrimEnd('\r') : "");
            while (i < n && Peek(i) != '>' && Peek(i) != '#') sequence.Append(lines[i++].TrimEnd('\r'));
            string s = sequence.ToString();
            if (s.Length == 0) throw new ArgumentException($"scaffoldFasta: sequence with ID `{id}' is empty.", nameof(fasta));
            if (s.AsSpan(1).IndexOfAny(SealerColourProbe) is int at and >= 0 && char.IsAsciiDigit(s[at + 1]))
                throw new ArgumentException($"scaffoldFasta: `{id}' is colour-space data, which is not supported.", nameof(fasta));
            if (!o.Lower) s = (o.TrimMasked ? TrimAbyssRead(s) : s).ToUpperInvariant();
            records.Add((id, comment, s));
        }

        return records;
    }

    private static readonly System.Buffers.SearchValues<char> SealerGapCharacters = System.Buffers.SearchValues.Create("Nn");
    private static readonly System.Buffers.SearchValues<char> SealerLowerGapCharacters = System.Buffers.SearchValues.Create("Nnatcgurykmswbdhvx");

    private static void FindSealerGaps(string id, string sequence, AbyssSealerOptions o, ref int gaps, SortedDictionary<(string Id, string Seq), SortedDictionary<(string Id, string Seq), SealerGap>> flanks)
    {
        var gap = o.Lower ? SealerLowerGapCharacters : SealerGapCharacters;
        for (int offset = 0; offset < sequence.Length;)
        {
            int start = sequence.AsSpan(offset).IndexOfAny(gap);
            if (start < 0) break;
            start += offset;
            gaps++;
            int end = sequence.AsSpan(start).IndexOfAnyExcept(gap);
            if (end < 0) break; // "sequence ends with an Nn"
            end += start;
            int rightEnd = sequence.AsSpan(end).IndexOfAny(gap);
            rightEnd = rightEnd < 0 ? sequence.Length : end + rightEnd;
            var found = new SealerGap(Math.Max(offset, start - o.FlankLength), start, end, Math.Min(rightEnd, end + o.FlankLength));
            var left = (id + "/1", sequence[found.LeftStart..found.LeftEnd].ToUpperInvariant());
            var right = (id + "/2", SealerReverseComplement(sequence[found.RightStart..found.RightEnd].ToUpperInvariant()));
            if (!flanks.TryGetValue(left, out var rights))
            {
                rights = new(SealerRecordComparer.Instance);
                flanks.Add(left, rights);
            }

            rights[right] = found;
            offset = end;
        }
    }

    private sealed class SealerRecordComparer : IComparer<(string Id, string Seq)>
    {
        public static readonly SealerRecordComparer Instance = new();
        public int Compare((string Id, string Seq) a, (string Id, string Seq) b)
        {
            int c = string.CompareOrdinal(a.Id, b.Id);
            return c != 0 ? c : string.CompareOrdinal(a.Seq, b.Seq);
        }
    }

    /// <summary>
    /// ABySS 2.3.7 <c>abyss-sealer -S scaffolds -k K... -b BYTES reads...</c>: closes the gaps of scaffolds. The ends of the two scaftigs of a gap are treated as
    /// a read pair and joined by Konnector's constrained bidirectional search on the implicit de Bruijn graph of a Bloom filter of the reads (k-mers seen at
    /// least twice); several paths are replaced by their consensus. Each k-mer size is tried on the gaps still open. The outputs are those of the binary with
    /// <c>-j1</c> (with more threads only the order of the <c>-g</c> and <c>-t</c> lines changes).
    /// </summary>
    /// <param name="scaffoldFasta"><c>-S</c>: the scaffolds.</param>
    /// <param name="reads">The reads of all read files, in order.</param>
    /// <param name="options">The options.</param>
    public static AbyssSealerResult AbyssSealer(string scaffoldFasta, IReadOnlyList<AbyssPeRead> reads, AbyssSealerOptions options)
    {
        ArgumentNullException.ThrowIfNull(scaffoldFasta);
        ArgumentNullException.ThrowIfNull(reads);
        ArgumentNullException.ThrowIfNull(options);
        var o = options;
        if (o.KmerSizes is not { Count: > 0 }) throw new ArgumentException("missing mandatory option `-k'", nameof(options));
        if (o.KmerSizes.Any(k => k is < 1 or > 192)) throw new ArgumentException("options: k must be 1 to 192.", nameof(options));
        int prebuilt = o.BloomFilters?.Count ?? 0;
        if (prebuilt > o.KmerSizes.Count) throw new ArgumentException("options: a k-mer size for each Bloom filter file is required.", nameof(options));
        if (prebuilt < o.KmerSizes.Count)
        {
            if (o.BloomSize is null) throw new ArgumentException("missing mandatory option `-b' (Bloom filter size)", nameof(options));
            if (reads.Count == 0) throw new ArgumentException("missing input file arguments", nameof(reads));
        }
        else if (reads.Count > 0)
        {
            throw new ArgumentException("the reads must be omitted when Bloom filters are given for all k-mer sizes.", nameof(reads));
        }

        if (o.FlankLength < 1) throw new ArgumentOutOfRangeException(nameof(options), "options: the flank length must be positive.");
        if (o.MaxGapLength < 0 || o.MinFrag < 0 || o.MaxFrag < 0 || o.TrimQuality < 0 || o.SearchMemory < 0
            || o.MaxBranches < 0 || o.MaxCost < 0 || o.MaxMismatches < 0 || o.MaxFlankMismatches < 0)
            throw new ArgumentOutOfRangeException(nameof(options), "options: limits must not be negative.");
        if (o.MaxPaths is < 0 or > LibstdcxxUnorderedKeys.MaxHint) throw new ArgumentOutOfRangeException(nameof(options), "options: max paths must be 0 to 100000.");
        if (o.QualityOffset is not (33 or 64)) throw new ArgumentOutOfRangeException(nameof(options), "options: the quality offset is 33 or 64.");
        long levelBits = prebuilt < o.KmerSizes.Count ? SealerLevelBits(o.BloomSize!.Value, SealerBloomLevels) : 0;
        int maxGap = o.MaxGapLength;
        if (o.MaxFrag > 0) maxGap = Math.Max(0, o.MaxFrag - 2 * o.FlankLength);
        int maxMerged = checked(maxGap + 2 * o.FlankLength);
        var reading = SealerReads(reads, o.Chastity, o.TrimMasked && !o.Lower, o.TrimQuality, o.QualityOffset);

        var log = new StringBuilder("Finding flanks\n");
        var trace = new StringBuilder("k\tread_id\tsearch_result\tsearch_cost\tnum_paths\tpath_lengths\tstart_kmer_pos\tend_kmer_pos\tnodes_visited\tmax_breadth\t"
            + "max_depth_forward\tmax_depth_reverse\tpath_mismatches\tpath_identity\tread_mismatches\tread_identity\tmem_usage\n");
        var gapText = new StringBuilder();
        var scaffolds = SealerScaffolds(scaffoldFasta, o);
        var flanks = new SortedDictionary<(string Id, string Seq), SortedDictionary<(string Id, string Seq), SealerGap>>(SealerRecordComparer.Instance);
        int gapsFound = 0;
        foreach (var (id, _, sequence) in scaffolds) FindSealerGaps(id, sequence, o, ref gapsFound, flanks);
        log.Append(CultureInfo.InvariantCulture, $"{gapsFound} gaps found\n{flanks.Count} flanks extracted\n\n");

        var flanks1 = new StringBuilder();
        var flanks2 = new StringBuilder();
        foreach (var (read1, rights) in flanks)
            foreach (var (read2, gap) in rights)
            {
                // read1.id.substr(0, read2.id.length() - 2): both ids have the length of the scaffold id plus 2
                flanks1.Append(CultureInfo.InvariantCulture, $">{read1.Id[..^2]}_{gap.LeftEnd}_{gap.RightStart - gap.LeftEnd}/1\n{read1.Seq}\n");
                flanks2.Append(CultureInfo.InvariantCulture, $">{read2.Id[..^2]}_{gap.LeftEnd}_{gap.RightStart - gap.LeftEnd}/2\n{read2.Seq}\n");
            }

        var closed = new Dictionary<string, SortedDictionary<int, (SealerGap Gap, string Seq)>>(StringComparer.Ordinal);
        int gapsClosed = 0;
        for (int i = 0; i < o.KmerSizes.Count; i++)
        {
            int k = o.KmerSizes[i];
            KonnectorBloom bloom;
            if (i < prebuilt)
            {
                log.Append("Loading bloom filter from `").Append(o.BloomFilterNames is { } names && i < names.Count ? names[i] : "k" + k.ToString(CultureInfo.InvariantCulture) + ".bloom").Append("'...\n");
                bloom = ReadKonnectorBloom(o.BloomFilters![i], k);
            }
            else
            {
                log.Append("Building bloom filter\n");
                bloom = LoadKonnectorBloom(reading, k, levelBits, SealerBloomLevels, 0)[^1];
            }

            log.Append(CultureInfo.InvariantCulture, $"Starting K run with k = {k}\nFlanks inserted into k run = {flanks.Count}\n");
            var counts = new int[10]; // no k-mer, no path, unique, multiple, too many paths, branches, path mismatches, read mismatches, cycle, cost
            int memoryExceeded = 0, unique = 0;
            var done = new List<(string Id, string Seq)>();
            foreach (var (read1, rights) in flanks)
            {
                bool success = false;
                foreach (var (read2, gap) in rights)
                {
                    var result = SealerConnect(k, read1.Seq, read2.Seq, bloom, o, maxMerged);
                    string name = string.Create(CultureInfo.InvariantCulture, $"{read1.Id[..read1.Id.LastIndexOf('/')]}_{gap.LeftEnd}_{gap.RightStart - gap.LeftEnd}");
                    WriteSealerTrace(trace, k, name, result);
                    bool tooDissimilar = o.MaxMismatches is { } mm && result.PathMismatches > (uint)mm;
                    bool tooFar = o.MaxFlankMismatches is { } fm && result.ReadMismatches > (uint)fm;
                    switch (result.Result)
                    {
                        case SealerResult.NoPath: counts[result.StartPosition != null && result.GoalPosition != null ? 1 : 0]++; break;
                        case SealerResult.FoundPath: counts[SealerFoundCounter(tooDissimilar, tooFar, result.Merged.Count)]++; break;
                        case SealerResult.TooManyPaths: counts[4]++; break;
                        case SealerResult.TooManyBranches: counts[5]++; break;
                        case SealerResult.PathContainsCycle: counts[8]++; break;
                        case SealerResult.MaxCostExceeded: counts[9]++; break;
                        default: memoryExceeded++; break;
                    }

                    if (result.Result != SealerResult.FoundPath || tooDissimilar) continue;
                    string merged = result.Consensus;
                    success = true;
                    string scaffold = read1.Id[..^2];
                    if (!closed.TryGetValue(scaffold, out var positions))
                    {
                        positions = [];
                        closed.Add(scaffold, positions);
                    }

                    positions[gap.LeftEnd] = (gap, merged);
                    unique++;
                    if (++gapsClosed % 100 == 0) log.Append(CultureInfo.InvariantCulture, $"{gapsClosed} gaps closed so far\n");
                    gapText.Append(CultureInfo.InvariantCulture, $">{scaffold}_{gap.LeftEnd}-{gap.RightStart} LN:i:{merged.Length}\n{merged}\n");
                }

                if (success) done.Add(read1);
            }

            foreach (var read1 in done) flanks.Remove(read1);
            log.Append(CultureInfo.InvariantCulture, $"{unique} unique gaps closed for k{k}\nNo start/goal kmer: {counts[0]}\nNo path: {counts[1]}\nUnique path: {counts[2]}\n");
            log.Append(CultureInfo.InvariantCulture, $"Multiple paths: {counts[3]}\nToo many paths: {counts[4]}\nToo many branches: {counts[5]}\nToo many path/path mismatches: {counts[6]}\n");
            log.Append(CultureInfo.InvariantCulture, $"Too many path/read mismatches: {counts[7]}\nContains cycle: {counts[8]}\nMax cost exceeded: {counts[9]}\nExceeded mem limit: {memoryExceeded}\n");
            log.Append(CultureInfo.InvariantCulture, $"Skipped: 0\n{flanks.Count} flanks left\nk{k} run complete\nTotal gaps closed so far = {gapsClosed}\n\n");
        }

        log.Append("K sweep complete\nCreating new scaffold with gaps closed...\n");
        var output = new StringBuilder();
        var mergedText = new StringBuilder();
        foreach (var (id, comment, sequence) in scaffolds)
        {
            output.Append('>').Append(id).Append(' ').Append(comment).Append('\n');
            string modified = sequence;
            if (closed.TryGetValue(id, out var positions))
                foreach (var (position, (gap, seq)) in positions.Reverse())
                {
                    int from = gap.LeftStart, total = gap.RightEnd - gap.LeftStart;
                    modified = string.Concat(modified.AsSpan(0, from), seq, modified.AsSpan(Math.Min(modified.Length, from + total)));
                    int newSize = seq.Length - (gap.LeftEnd - gap.LeftStart) - (gap.RightEnd - gap.RightStart);
                    mergedText.Append(CultureInfo.InvariantCulture, $">{id}_{position}_{newSize}\n{seq}\n");
                }

            output.Append(modified).Append('\n');
        }

        float percent = (float)100 * gapsClosed / gapsFound;
        string share = gapsFound == 0 ? "-nan" : ((double)percent).ToString("G6", CultureInfo.InvariantCulture);
        log.Append(CultureInfo.InvariantCulture, $"New scaffold complete\nGaps closed = {gapsClosed}\n{share}%\n\n");
        return new AbyssSealerResult(output.ToString(), mergedText.ToString(), log.ToString(), flanks1.ToString(), flanks2.ToString(),
            gapText.ToString(), trace.ToString(), gapsFound, gapsClosed);
    }

    private static int SealerFoundCounter(bool tooDissimilar, bool tooFar, int paths)
    {
        if (tooDissimilar) return 6;
        if (tooFar) return 7;
        return paths > 1 ? 3 : 2;
    }

    private static void WriteSealerTrace(StringBuilder trace, int k, string name, SealerConnection r)
    {
        static string F(float v) => ((double)v).ToString("G3", CultureInfo.InvariantCulture);
        trace.Append(CultureInfo.InvariantCulture, $"{k}\t{name}\t{SealerResultLabels[(int)r.Result]}\t{r.Cost}\t{r.Merged.Count}\t");
        trace.Append(r.Merged.Count == 0 ? "NA" : string.Join(",", r.Merged.Select(m => m.Length))).Append('\t');
        trace.Append(r.StartPosition?.ToString(CultureInfo.InvariantCulture) ?? "NA").Append('\t');
        trace.Append(r.GoalPosition?.ToString(CultureInfo.InvariantCulture) ?? "NA").Append('\t');
        trace.Append(CultureInfo.InvariantCulture, $"{r.Nodes}\t{r.Breadth}\t{r.DepthForward}\t{r.DepthReverse}\t{r.PathMismatches}\t{F(r.PathIdentity)}\t");
        trace.Append(CultureInfo.InvariantCulture, $"{r.ReadMismatches}\t{F(r.ReadIdentity)}\t{r.Memory}\n");
    }
}
