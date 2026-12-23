namespace Seqeron.Genomics.Chromosome;

public static partial class ChromosomeAnalyzer
{
    // SyRI 1.x constants (syri.py, tdfunc.pyx; MIT, see Resources/ChromosomeAnalyzer.LICENSE.md).
    private const int MaxExhaustiveCandidates = 49;
    private const int MinScoreIncrease = 1000;           // unique bases that justify one more event
    private const int SamplingRounds = 100;
    private const int SampledTopCandidates = 20;

    // Bounds of the running time, not from SyRI (which bounds the exhaustive search by wall-clock time).
    private const int MaxExhaustiveSets = 1 << 16;
    private const int MaxSampledCandidates = 1000;
    private const int MaxFullyEnumeratedBlocks = 64;

    // Blocks that moved together: collinear, with less gap than aligned sequence.
    private sealed class OutOfPlaceChain(List<OrientedBlock> blocks)
    {
        public List<OrientedBlock> Blocks { get; } = blocks;
        public bool IsInverted => Blocks[0].IsInverted;

        public Interval Region1 { get; } = blocks[0].Region1 with { End = blocks[^1].End1 };

        public Interval Region2 { get; } = blocks[0].Region2 with
        {
            Start = Math.Min(blocks[0].Region2.Start, blocks[^1].Region2.Start),
            End = Math.Max(blocks[0].Region2.End, blocks[^1].Region2.End),
        };

        // Not in use by the blocks in place.
        public bool IsFree1 { get; set; }
        public bool IsFree2 { get; set; }

        // Overlap group in each genome, and whether the chain is alone in it.
        public int Group1 { get; set; }
        public int Group2 { get; set; }
        public bool IsAlone1 { get; set; }
        public bool IsAlone2 { get; set; }

        // No other candidate competes for one of its free regions: always reported.
        public bool IsCertain => (IsFree1 && IsAlone1) || (IsFree2 && IsAlone2);

        public long FreeLength => (IsFree1 ? Length(Region1) : 0) + (IsFree2 ? Length(Region2) : 0);
        public long TotalLength => Length(Region1) + Length(Region2);

        private static long Length(Interval region) => region.End - region.Start;
    }

    // Regions of one genome in use, for coverage queries.
    private sealed class RegionIndex
    {
        private readonly Dictionary<string, (Interval[] Regions, long[] MaxEnds)> _byChromosome;

        public RegionIndex(IEnumerable<Interval> regions)
        {
            _byChromosome = regions.GroupBy(r => r.Chromosome).ToDictionary(g => g.Key, g =>
            {
                var sorted = g.OrderBy(r => r.Start).ThenBy(r => r.End).ToArray();
                var maxEnds = new long[sorted.Length];
                long max = long.MinValue;
                for (int i = 0; i < sorted.Length; i++)
                    maxEnds[i] = max = Math.Max(max, sorted[i].End);
                return (sorted, maxEnds);
            });
        }

        // getOverlapWithSynBlocks: length of the region that is not in use; a rest of less than 50 bp on both sides of a used
        // region does not count.
        public long FreeLength(Interval region)
        {
            long free = 0, position = region.Start;
            if (_byChromosome.TryGetValue(region.Chromosome, out var used))
            {
                int first = Array.BinarySearch(used.MaxEnds, region.Start);
                for (int i = first < 0 ? ~first : first; i < used.Regions.Length && used.Regions[i].Start < region.End; i++)
                {
                    var p = used.Regions[i];
                    if (p.End <= region.Start)
                        continue;
                    if (p.Start - position < CoordinateTolerance && region.End - p.End < CoordinateTolerance)
                    {
                        position = region.End;
                        break;
                    }

                    free += Math.Max(0, p.Start - position);
                    position = Math.Max(position, Math.Min(p.End, region.End));
                }
            }

            return free + region.End - position;
        }

        public bool IsFree(Interval region) => IsEnough(FreeLength(region), region.End - region.Start);

        public static bool IsEnough(long free, long length) => free > MinUniqueLength || free > MinUniqueFraction * length;
    }

    /// <summary>
    /// Merges out-of-place blocks into chains: <c>makeBlocksTree</c> and <c>getProfitableTrans</c> of SyRI.
    /// </summary>
    private sealed class OutOfPlaceChainer(RegionIndex used1, RegionIndex used2, long maxDistance)
    {
        // Every chain that is worth an event of its own, also the parts of longer chains: the choice between them comes later.
        // Blocks have the same chromosomes and orientation and are sorted by position. 'inPlace' are the blocks in place of the
        // same pair of chromosomes, null for non-homologous chromosomes.
        public IEnumerable<OutOfPlaceChain> FindChains(List<OrientedBlock> blocks, List<OrientedBlock>? inPlace)
        {
            var next = Connect(blocks, inPlace);
            foreach (int[] component in Components(next))
            {
                var chains = component.Length <= MaxFullyEnumeratedBlocks
                    ? EnumerateChains(blocks, component, next)
                    : ExtractBestChains(blocks, component, next);
                foreach (var chain in chains)
                    yield return new OutOfPlaceChain(chain);
            }
        }

        private List<int>[] Connect(List<OrientedBlock> blocks, List<OrientedBlock>? inPlace)
        {
            // Blocks in place before and after each block; only blocks that share a space between them can move together.
            int[] left = [], right = [];
            if (inPlace is not null)
            {
                left = blocks.Select(b => inPlace.FindLastIndex(p => Follows(p, b))).ToArray();
                right = blocks.Select(b => inPlace.FindIndex(p => Follows(b, p)))
                    .Select(k => k < 0 ? inPlace.Count : k).ToArray();
            }

            var next = new List<int>[blocks.Count];
            for (int i = 0; i < blocks.Count; i++)
            {
                next[i] = [];
                for (int j = i + 1; j < blocks.Count; j++)
                {
                    bool follows = blocks[i].IsInverted ? FollowsInverted(blocks[i], blocks[j]) : Follows(blocks[i], blocks[j]);
                    if (follows && Gap1(blocks[i], blocks[j]) < maxDistance && Gap2(blocks[i], blocks[j]) < maxDistance
                        && (inPlace is null || ShareSpace(i, j)))
                        next[i].Add(j);
                }
            }

            return next;

            bool ShareSpace(int i, int j) =>
                (right[i] - 1 >= left[j] + 1 && right[i] <= right[j]) || (left[i] >= left[j] && left[i] + 1 <= right[j] - 1);
        }

        private static long Gap1(OrientedBlock previous, OrientedBlock next) => next.Start1 - previous.End1;

        private static long Gap2(OrientedBlock previous, OrientedBlock next) =>
            next.IsInverted ? previous.Start2 - next.End2 : next.Start2 - previous.End2;

        private static IEnumerable<int[]> Components(List<int>[] next)
        {
            var parents = new DisjointSets(next.Length);
            for (int i = 0; i < next.Length; i++)
            {
                foreach (int j in next[i])
                    parents.Union(i, j);
            }

            return Enumerable.Range(0, next.Length).GroupBy(parents.Find).Select(g => g.ToArray());
        }

        // Highest-scoring chain between every two blocks.
        private IEnumerable<List<OrientedBlock>> EnumerateChains(List<OrientedBlock> blocks, int[] component, List<int>[] next)
        {
            var from = new int[blocks.Count];
            foreach (int first in component)
            {
                var paths = new Dictionary<int, PathTotals> { [first] = Extend(default, null, blocks[first]) };
                from[first] = -1;
                foreach (int i in component)
                {
                    if (!paths.TryGetValue(i, out var path))
                        continue;
                    foreach (int j in next[i])
                    {
                        if (paths.TryGetValue(j, out var known) && known.Score >= path.Score + blocks[j].Score)
                            continue;
                        paths[j] = Extend(path, blocks[i], blocks[j]);
                        from[j] = i;
                    }

                    if (path.IsWorthwhile)
                        yield return Trace(blocks, from, i);
                }
            }
        }

        // All pairs would be too many. The highest-scoring chain is taken, then that of the rest, and so on.
        private IEnumerable<List<OrientedBlock>> ExtractBestChains(List<OrientedBlock> blocks, int[] component, List<int>[] next)
        {
            var remaining = component.ToList();
            var from = new int[blocks.Count];
            while (remaining.Count > 0)
            {
                var paths = remaining.ToDictionary(i => i, i => Extend(default, null, blocks[i]));
                foreach (int i in remaining)
                    from[i] = -1;

                int best = -1;
                foreach (int i in remaining)
                {
                    var path = paths[i];
                    if (path.IsWorthwhile && (best < 0 || path.Score > paths[best].Score))
                        best = i;
                    foreach (int j in next[i])
                    {
                        if (!paths.TryGetValue(j, out var known) || known.Score >= path.Score + blocks[j].Score)
                            continue;
                        paths[j] = Extend(path, blocks[i], blocks[j]);
                        from[j] = i;
                    }
                }

                if (best < 0)
                    yield break;
                yield return Trace(blocks, from, best);

                var taken = new HashSet<int>();
                for (int i = best; i >= 0; i = from[i])
                    taken.Add(i);
                remaining.RemoveAll(taken.Contains);
            }
        }

        private readonly record struct PathTotals(
            double Score, long Aligned1, long Aligned2, long Gaps1, long Gaps2, long Free1, long Free2)
        {
            // More aligned sequence than gaps, and enough of it not in use in one of the genomes.
            public bool IsWorthwhile => Aligned1 > Gaps1 && Aligned2 > Gaps2
                && (RegionIndex.IsEnough(Free1, Aligned1) || RegionIndex.IsEnough(Free2, Aligned2));
        }

        private PathTotals Extend(PathTotals path, OrientedBlock? previous, OrientedBlock block) => new(
            path.Score + block.Score,
            path.Aligned1 + block.End1 - block.Start1 + 1,
            path.Aligned2 + block.End2 - block.Start2 + 1,
            path.Gaps1 + (previous is null ? 0 : Math.Max(0, Gap1(previous, block))),
            path.Gaps2 + (previous is null ? 0 : Math.Max(0, Gap2(previous, block))),
            path.Free1 + used1.FreeLength(block.Region1),
            path.Free2 + used2.FreeLength(block.Region2));
    }

    /// <summary>
    /// Chooses among overlapping candidates: <c>getmeblocks</c>, <c>getBestClusterSubset</c> and <c>getTransClasses</c> of SyRI.
    /// </summary>
    /// <remarks>
    /// In a valid set every candidate has a region of its own: free, and not covered by another member. Of two sets the one with
    /// more free sequence is better, but every additional event has to add more than 1000 bp.
    /// </remarks>
    private sealed class OutOfPlaceSelector
    {
        private readonly List<OutOfPlaceChain> _chains;

        // Chains by position in the first genome.
        public OutOfPlaceSelector(List<OutOfPlaceChain> chains)
        {
            _chains = chains;
            FormGroups(c => c.Region1, (c, group) => c.Group1 = group, (c, alone) => c.IsAlone1 = alone);
            FormGroups(c => c.Region2, (c, group) => c.Group2 = group, (c, alone) => c.IsAlone2 = alone);
        }

        public IEnumerable<List<OutOfPlaceChain>> Select()
        {
            var sets = new DisjointSets(_chains.Count);
            foreach (var groupOf in new Func<OutOfPlaceChain, int>[] { c => c.Group1, c => c.Group2 })
            {
                foreach (var group in Enumerable.Range(0, _chains.Count).GroupBy(i => groupOf(_chains[i])))
                {
                    int first = group.First();
                    foreach (int i in group)
                        sets.Union(first, i);
                }
            }

            return Enumerable.Range(0, _chains.Count).GroupBy(sets.Find)
                .Select(cluster => cluster.Select(i => _chains[i]).Where(c => c.IsFree1 || c.IsFree2).ToList())
                .Where(cluster => cluster.Count > 0)
                .Select(SelectBest);
        }

        // makeTransGroupList
        private void FormGroups(
            Func<OutOfPlaceChain, Interval> region, Action<OutOfPlaceChain, int> setGroup, Action<OutOfPlaceChain, bool> setAlone)
        {
            var groups = new List<List<OutOfPlaceChain>>();
            string? chromosome = null;
            long start = 0, end = 0;
            foreach (var chain in _chains.OrderBy(c => region(c).Chromosome, StringComparer.Ordinal)
                .ThenBy(c => region(c).Start).ThenBy(c => region(c).End))
            {
                var r = region(chain);
                long overlap = end - r.Start;
                bool joins = r.Chromosome == chromosome && overlap >= 0
                    && (r.End < end + CoordinateTolerance || r.End - end < 0.5 * overlap || r.Start - start < 0.5 * overlap);
                if (!joins)
                {
                    groups.Add([]);
                    (chromosome, start, end) = r;
                }

                groups[^1].Add(chain);
                end = Math.Max(end, r.End);
                setGroup(chain, groups.Count - 1);
            }

            foreach (var group in groups)
            {
                foreach (var chain in group)
                    setAlone(chain, group.Count == 1);
            }
        }

        private static List<OutOfPlaceChain> SelectBest(List<OutOfPlaceChain> cluster)
        {
            if (cluster.Count == 1)
                return cluster;
            if (cluster.Count > MaxSampledCandidates)
                return SelectLongest(cluster);

            var candidates = new Cluster(cluster);
            return (candidates.SearchExhaustively() ?? candidates.Sample()).ConvertAll(i => cluster[i]);
        }

        private static List<OutOfPlaceChain> SelectLongest(List<OutOfPlaceChain> cluster)
        {
            var chosen = new List<OutOfPlaceChain>();
            foreach (var chain in cluster.OrderByDescending(c => c.IsCertain).ThenByDescending(c => c.TotalLength))
            {
                if (chain.IsCertain
                    || (chain.IsFree1 && !chosen.Any(c => Covers(c.Region1, chain.Region1)))
                    || (chain.IsFree2 && !chosen.Any(c => Covers(c.Region2, chain.Region2))))
                    chosen.Add(chain);
            }

            return chosen;
        }

        // getmeblocks: the other candidate contains the region or overlaps most of it.
        public static bool Covers(Interval other, Interval region)
        {
            if (region.Chromosome != other.Chromosome || other.End < region.Start || other.Start > region.End)
                return false;
            if (other.Start - CoordinateTolerance < region.Start && other.End + CoordinateTolerance > region.End)
                return true;
            long overlap = Math.Min(region.End, other.End) - Math.Max(region.Start, other.Start);
            return overlap > MaxCandidateOverlap * (region.End - region.Start);
        }

        // Candidates that compete with each other, by index.
        private sealed class Cluster
        {
            private readonly List<OutOfPlaceChain> _items;
            private readonly List<int>[] _covering1;     // candidates that cover the free region of a candidate, per genome
            private readonly List<int>[] _covering2;
            private readonly List<int>[] _covered;       // candidates of which it covers a free region
            private readonly int[] _order1;
            private readonly int[] _order2;

            public Cluster(List<OutOfPlaceChain> items)
            {
                _items = items;
                int n = items.Count;
                _covering1 = Enumerable.Range(0, n).Select(_ => new List<int>()).ToArray();
                _covering2 = Enumerable.Range(0, n).Select(_ => new List<int>()).ToArray();
                _covered = Enumerable.Range(0, n).Select(_ => new List<int>()).ToArray();
                for (int i = 0; i < n; i++)
                {
                    for (int j = 0; j < n; j++)
                    {
                        if (i == j)
                            continue;
                        bool in1 = items[i].IsFree1 && Covers(items[j].Region1, items[i].Region1);
                        bool in2 = items[i].IsFree2 && Covers(items[j].Region2, items[i].Region2);
                        if (in1)
                            _covering1[i].Add(j);
                        if (in2)
                            _covering2[i].Add(j);
                        if (in1 || in2)
                            _covered[j].Add(i);
                    }
                }

                _order1 = OrderBy(c => c.Region1);
                _order2 = OrderBy(c => c.Region2);

                int[] OrderBy(Func<OutOfPlaceChain, Interval> region) => Enumerable.Range(0, n)
                    .OrderBy(i => region(items[i]).Chromosome, StringComparer.Ordinal).ThenBy(i => region(items[i]).Start).ToArray();
            }

            // bruteSubsetSelector. Null when there are too many valid sets.
            public List<int>? SearchExhaustively()
            {
                if (_items.Count > MaxExhaustiveCandidates)
                    return null;

                ulong[] covering1 = Array.ConvertAll(_covering1, ToMask);
                ulong[] covering2 = Array.ConvertAll(_covering2, ToMask);
                ulong certain = ToMask(Enumerable.Range(0, _items.Count).Where(i => _items[i].IsCertain));

                var sets = new List<ulong> { certain };
                for (int i = 0; i < _items.Count; i++)
                {
                    if (_items[i].IsCertain)
                        continue;
                    for (int k = sets.Count - 1, count = sets.Count; k >= 0; k--)
                    {
                        ulong set = sets[count - 1 - k] | 1UL << i;
                        if (IsValid(set))
                            sets.Add(set);
                    }

                    if (sets.Count > MaxExhaustiveSets)
                        return null;
                }

                ulong best = 0;
                long bestScore = 0;
                foreach (ulong set in sets)
                {
                    if (set == 0)
                        continue;
                    long score = Score(i => (set >> i & 1) != 0);
                    if (best == 0 || IsBetter(score, System.Numerics.BitOperations.PopCount(set), bestScore, System.Numerics.BitOperations.PopCount(best)))
                        (best, bestScore) = (set, score);
                }

                return Enumerable.Range(0, _items.Count).Where(i => (best >> i & 1) != 0).ToList();

                static ulong ToMask(IEnumerable<int> members) => members.Aggregate(0UL, (mask, i) => mask | 1UL << i);

                bool IsValid(ulong set)
                {
                    for (ulong rest = set & ~certain; rest != 0; rest &= rest - 1)
                    {
                        int i = System.Numerics.BitOperations.TrailingZeroCount(rest);
                        bool owns1 = _items[i].IsFree1 && (covering1[i] & set) == 0;
                        bool owns2 = _items[i].IsFree2 && (covering2[i] & set) == 0;
                        if (!owns1 && !owns2)
                            return false;
                    }

                    return true;
                }
            }

            // greedySubsetSelector: the best of 100 sets that are built up from long candidates, picked with a probability
            // proportional to their length. The first set always takes the longest one. The random numbers have a fixed seed.
            public List<int> Sample()
            {
                var random = new Random(1);
                List<int> best = [];
                long bestScore = 0;
                for (int round = 0; round < SamplingRounds; round++)
                {
                    var set = new GrowingSet(this);
                    while (set.IsOpen)
                    {
                        var top = set.LongestOpen();
                        set.Add(round == 0 ? top[0] : PickByLength(top, random));
                    }

                    var members = set.Chosen;
                    var isMember = members.ToHashSet();
                    long score = Score(isMember.Contains);
                    if (best.Count == 0 || IsBetter(score, members.Count, bestScore, best.Count))
                        (best, bestScore) = (members, score);
                }

                best.Sort();
                return best;
            }

            private int PickByLength(List<int> top, Random random)
            {
                double target = random.NextDouble() * top.Sum(i => (double)_items[i].TotalLength);
                foreach (int i in top)
                {
                    target -= _items[i].TotalLength;
                    if (target < 0)
                        return i;
                }

                return top[^1];
            }

            // updateBestComb
            private static bool IsBetter(long score, int count, long bestScore, int bestCount) =>
                score - bestScore > MinScoreIncrease
                || (score > bestScore && count <= bestCount)
                || (bestScore - score < MinScoreIncrease && count < bestCount);

            // Free sequence covered by the members in both genomes.
            private long Score(Func<int, bool> isMember)
            {
                return Union(_order1, i => _items[i].IsFree1, i => _items[i].Region1)
                    + Union(_order2, i => _items[i].IsFree2, i => _items[i].Region2);

                long Union(int[] order, Func<int, bool> isFree, Func<int, Interval> region)
                {
                    long length = 0, end = 0;
                    string? chromosome = null;
                    foreach (int i in order)
                    {
                        if (!isMember(i) || !isFree(i))
                            continue;
                        var r = region(i);
                        if (r.Chromosome != chromosome)
                            (chromosome, end) = (r.Chromosome, r.Start);
                        length += Math.Max(0, r.End - Math.Max(r.Start, end));
                        end = Math.Max(end, r.End);
                    }

                    return length;
                }
            }

            private sealed class GrowingSet
            {
                private readonly Cluster _cluster;
                private readonly bool[] _isChosen;
                private readonly bool[] _isRejected;
                private readonly List<int> _open;        // by decreasing length

                public GrowingSet(Cluster cluster)
                {
                    _cluster = cluster;
                    int n = cluster._items.Count;
                    _isChosen = new bool[n];
                    _isRejected = new bool[n];
                    _open = Enumerable.Range(0, n).OrderByDescending(i => cluster._items[i].TotalLength).ToList();
                    foreach (int i in _open.Where(i => cluster._items[i].IsCertain))
                        Choose(i);
                    Settle();
                }

                public List<int> Chosen { get; } = [];

                public bool IsOpen => _open.Count > 0;

                public List<int> LongestOpen() => _open.GetRange(0, Math.Min(SampledTopCandidates, _open.Count));

                public void Add(int candidate)
                {
                    Choose(candidate);
                    Settle();
                }

                private void Choose(int i)
                {
                    _isChosen[i] = true;
                    Chosen.Add(i);
                }

                // Rejects what no longer fits and takes what nothing competes with any more.
                private void Settle()
                {
                    bool changed = true;
                    while (changed)
                    {
                        changed = false;
                        foreach (int i in _open)
                        {
                            if (!_isChosen[i] && !Fits(i))
                                changed = _isRejected[i] = true;
                        }

                        _open.RemoveAll(i => _isChosen[i] || _isRejected[i]);
                        foreach (int i in _open)
                        {
                            if (_cluster._covering1[i].TrueForAll(k => _isRejected[k])
                                && _cluster._covering2[i].TrueForAll(k => _isRejected[k]) && Fits(i))
                            {
                                Choose(i);
                                changed = true;
                            }
                        }
                    }
                }

                private bool Fits(int candidate) => OwnsRegion(candidate, candidate)
                    && _cluster._covered[candidate].TrueForAll(i =>
                        !_isChosen[i] || _cluster._items[i].IsCertain || OwnsRegion(i, candidate));

                private bool OwnsRegion(int i, int added) =>
                    (_cluster._items[i].IsFree1 && !_cluster._covering1[i].Exists(k => _isChosen[k] || k == added))
                    || (_cluster._items[i].IsFree2 && !_cluster._covering2[i].Exists(k => _isChosen[k] || k == added));
            }
        }
    }

    private sealed class DisjointSets(int count)
    {
        private readonly int[] _parents = Enumerable.Range(0, count).ToArray();

        public int Find(int i)
        {
            while (_parents[i] != i)
                i = _parents[i] = _parents[_parents[i]];
            return i;
        }

        public void Union(int i, int j) => _parents[Find(j)] = Find(i);
    }
}
