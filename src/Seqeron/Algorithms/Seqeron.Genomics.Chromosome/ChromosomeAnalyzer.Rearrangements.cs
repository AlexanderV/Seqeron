namespace Seqeron.Genomics.Chromosome;

public static partial class ChromosomeAnalyzer
{
    // SyRI 1.x constants (syri.py, synsearchFunctions.pyx, findsv.pyx).
    private const int CoordinateTolerance = 50;          // threshold
    private const int MinUniqueLength = 1000;            // --unic
    private const double MinUniqueFraction = 0.5;        // --unip
    private const double MaxCandidateOverlap = 0.8;      // --tdmaxolp
    private const double InversionCostFactor = 1.1;      // an inversion must score 10 % more than what it displaces
    private const int AllowedOverlap = 5;                // --allow-offset
    private const double SimilarOverlapFraction = 0.1;   // overlaps of similar size in both genomes are no variant

    // Not from SyRI, see the remarks of DetectRearrangements.
    private const int GapAsymmetryRatio = 2;

    /// <summary>
    /// Detects rearrangements of the second genome relative to the first from synteny blocks.
    /// </summary>
    /// <remarks>
    /// <para>Applies the model of SyRI (Goel et al. 2019, Genome Biol. 20:277) to blocks instead of alignments, with block
    /// length × identity as score (unknown identity counts as 1):</para>
    /// <list type="number">
    /// <item>Chromosomes with the same names in both genomes are homologous; otherwise the pairs with the longest blocks in common
    /// are. Homologues without any '+' block are compared in reverse orientation.</item>
    /// <item>The best-scoring collinear chain of '+' blocks of homologues is syntenic.</item>
    /// <item><b>Inversion</b>: '-' blocks in place, when they score more than 1.1 times the syntenic blocks they displace.</item>
    /// <item><b>Translocation</b>: any other block, also between non-homologous chromosomes. <b>Duplication</b>: the same, but with
    /// one of its two regions already in use by another block. If both are in use the block is ignored. A region is in use
    /// unless more than 1000 bp or more than half of it is free.</item>
    /// <item>Between neighbouring blocks of one syntenic or inverted chain with no rearranged block between them: an overlap
    /// in genome 1 only is a tandem <b>Duplication</b>, one in genome 2 only a <b>Deletion</b> (copy lost), and distances that
    /// differ more than twofold are a <b>Deletion</b> or an <b>Insertion</b> of the difference.</item>
    /// </list>
    /// <para>Differences from SyRI: overlapping translocation candidates are chosen by decreasing length instead of by random
    /// sampling, and are not merged into larger ones. SyRI reports a distance on both sides as a highly diverged region; the
    /// twofold rule replaces that, because blocks do not tell whether the sequence between them is conserved.</para>
    /// <para>Not seen: sequence without blocks, and rearrangements inside a block, such as a deletion shorter than the
    /// maximum gap of <see cref="FindSyntenyBlocks"/>.</para>
    /// </remarks>
    /// <param name="syntenyBlocks">Blocks between two genomes, for example from <see cref="FindSyntenyBlocks"/>.</param>
    /// <returns>One event per rearranged region, by position on the first genome.</returns>
    /// <exception cref="ArgumentNullException"><paramref name="syntenyBlocks"/> is null.</exception>
    /// <exception cref="ArgumentException">A block ends before it starts, its strand is not '+' or '-', or its identity is
    /// negative or infinite.</exception>
    public static IEnumerable<ChromosomalRearrangement> DetectRearrangements(
        IEnumerable<SyntenyBlock> syntenyBlocks)
    {
        ArgumentNullException.ThrowIfNull(syntenyBlocks);

        var blocks = syntenyBlocks.ToList();
        foreach (var b in blocks)
        {
            if (b.Species1End < b.Species1Start || b.Species2End < b.Species2Start)
                throw new ArgumentException($"Block {Locate(b)} ends before it starts.", nameof(syntenyBlocks));
            if (b.Strand is not ('+' or '-'))
                throw new ArgumentException($"Block {Locate(b)} has strand '{b.Strand}'.", nameof(syntenyBlocks));
            if (b.SequenceIdentity < 0 || double.IsInfinity(b.SequenceIdentity))
                throw new ArgumentException($"Block {Locate(b)} has identity {b.SequenceIdentity}.", nameof(syntenyBlocks));
        }

        blocks.Sort(CompareBlocks);
        return new RearrangementCaller(blocks).Run();
    }

    private static string Locate(SyntenyBlock b) =>
        $"{b.Species1Chromosome}:{b.Species1Start}-{b.Species1End}/{b.Species2Chromosome}:{b.Species2Start}-{b.Species2End}";

    private static int CompareBlocks(SyntenyBlock a, SyntenyBlock b)
    {
        int order = string.CompareOrdinal(a.Species1Chromosome, b.Species1Chromosome);
        if (order == 0) order = a.Species1Start.CompareTo(b.Species1Start);
        if (order == 0) order = a.Species1End.CompareTo(b.Species1End);
        if (order == 0) order = string.CompareOrdinal(a.Species2Chromosome, b.Species2Chromosome);
        if (order == 0) order = a.Species2Start.CompareTo(b.Species2Start);
        if (order == 0) order = a.Species2End.CompareTo(b.Species2End);
        if (order == 0) order = a.Strand.CompareTo(b.Strand);
        return order != 0 ? order : a.SequenceIdentity.CompareTo(b.SequenceIdentity);
    }

    private readonly record struct Interval(string Chromosome, long Start, long End);

    // A block in the orientation of its homologous pair: Start2/End2 are mirrored when the homologue is reversed.
    private sealed record OrientedBlock(SyntenyBlock Source, long Start2, long End2, bool IsInverted)
    {
        public long Start1 => Source.Species1Start;
        public long End1 => Source.Species1End;
        public double Identity => double.IsNaN(Source.SequenceIdentity) ? 1.0 : Source.SequenceIdentity;
        public double Score => (End1 - Start1 + 1 + End2 - Start2 + 1) * Identity;
        public Interval Region1 => new(Source.Species1Chromosome, Source.Species1Start, Source.Species1End);
        public Interval Region2 => new(Source.Species2Chromosome, Source.Species2Start, Source.Species2End);
    }

    // The best chain of inverted blocks from First to Last (indices), and the syntenic blocks on both sides of it.
    private readonly record struct InversionCandidate(int First, int Last, double Profit, int LeftNeighbour, int RightNeighbour);

    private sealed record Inversion(List<OrientedBlock> Blocks, int LeftNeighbour, int RightNeighbour)
    {
        public long Start1 => Blocks[0].Start1;
        public long End1 => Blocks[^1].End1;
    }

    private sealed class RearrangementCaller(List<SyntenyBlock> blocks)
    {
        private readonly List<ChromosomalRearrangement> _events = [];
        private readonly List<Interval> _placed1 = [];       // regions in use, per genome
        private readonly List<Interval> _placed2 = [];
        private readonly List<List<OrientedBlock>> _chains = [];
        private readonly List<(Interval Region1, Interval Region2, List<OrientedBlock>? Chain)> _rearranged = [];

        public List<ChromosomalRearrangement> Run()
        {
            var homologues = PairHomologues();

            foreach (var pair in blocks.GroupBy(b => (b.Species1Chromosome, b.Species2Chromosome)))
            {
                if (homologues.Contains(pair.Key))
                    CallWithinHomologues(Orient(pair.ToList()));
            }

            PlaceRemaining(blocks
                .Where(b => !homologues.Contains((b.Species1Chromosome, b.Species2Chromosome)))
                .Select(b => new OrientedBlock(b, b.Species2Start, b.Species2End, b.Strand == '-')));

            foreach (var chain in _chains)
                CallBetweenNeighbours(chain);

            return _events
                .OrderBy(e => e.Chromosome1, StringComparer.Ordinal).ThenBy(e => e.Position1)
                .ThenBy(e => e.Type, StringComparer.Ordinal)
                .ToList();
        }

        private HashSet<(string, string)> PairHomologues()
        {
            var names1 = blocks.Select(b => b.Species1Chromosome).ToHashSet();
            if (names1.SetEquals(blocks.Select(b => b.Species2Chromosome)))
                return names1.Select(name => (name, name)).ToHashSet();

            var paired = new HashSet<(string, string)>();
            var used1 = new HashSet<string>();
            var used2 = new HashSet<string>();
            var byCoverage = blocks
                .GroupBy(b => (Name1: b.Species1Chromosome, Name2: b.Species2Chromosome))
                .Select(g => (g.Key.Name1, g.Key.Name2, Length: CoveredLength(g)))
                .OrderByDescending(p => p.Length)
                .ThenBy(p => p.Name1, StringComparer.Ordinal).ThenBy(p => p.Name2, StringComparer.Ordinal);
            foreach (var (name1, name2, _) in byCoverage)
            {
                if (used1.Contains(name1) || used2.Contains(name2))
                    continue;
                used1.Add(name1);
                used2.Add(name2);
                paired.Add((name1, name2));
            }

            return paired;
        }

        // Length of the first genome covered by the blocks, which are sorted by start.
        private static long CoveredLength(IEnumerable<SyntenyBlock> sorted)
        {
            long length = 0, end = long.MinValue;
            foreach (var b in sorted)
            {
                if (b.Species1End <= end)
                    continue;
                length += b.Species1End - Math.Max(b.Species1Start, end);
                end = b.Species1End;
            }

            return length;
        }

        private static List<OrientedBlock> Orient(List<SyntenyBlock> pair)
        {
            if (pair.Any(b => b.Strand == '+'))
                return pair.ConvertAll(b => new OrientedBlock(b, b.Species2Start, b.Species2End, b.Strand == '-'));

            long mirror = pair.Max(b => (long)b.Species2End);
            return pair.ConvertAll(b => new OrientedBlock(b, mirror - b.Species2End, mirror - b.Species2Start, false));
        }

        private void CallWithinHomologues(List<OrientedBlock> pair)
        {
            var syntenic = FindSyntenicPath(pair.Where(b => !b.IsInverted).ToList());
            var inversions = FindInversions(pair.Where(b => b.IsInverted).ToList(), syntenic);

            var inPlace = Enumerable.Range(0, syntenic.Count)
                .Where(k => !inversions.Any(i => k > i.LeftNeighbour && k < i.RightNeighbour))
                .Select(k => syntenic[k])
                .ToList();
            _chains.Add(inPlace);
            foreach (var b in inPlace)
                Place(b.Region1, b.Region2);

            foreach (var inversion in inversions)
            {
                string chromosome1 = inversion.Blocks[0].Source.Species1Chromosome;
                string chromosome2 = inversion.Blocks[0].Source.Species2Chromosome;
                int start2 = inversion.Blocks.Min(b => b.Source.Species2Start);
                int end2 = inversion.Blocks.Max(b => b.Source.Species2End);
                var region1 = new Interval(chromosome1, inversion.Start1, inversion.End1);
                var region2 = new Interval(chromosome2, start2, end2);

                Place(region1, region2);
                _rearranged.Add((region1, region2, inversion.Blocks));
                _chains.Add(inversion.Blocks);
                _events.Add(new ChromosomalRearrangement(
                    "Inversion", chromosome1, (int)inversion.Start1, null, (int)inversion.End1,
                    (int)(inversion.End1 - inversion.Start1),
                    $"Inversion of {chromosome1}:{inversion.Start1}-{inversion.End1} ({chromosome2}:{start2}-{end2})"));
            }

            var used = inPlace.Concat(inversions.SelectMany(i => i.Blocks)).ToHashSet(ReferenceEqualityComparer.Instance);
            PlaceRemaining(pair.Where(b => !used.Contains(b)));
        }

        private static bool Follows(OrientedBlock previous, OrientedBlock next) =>
            next.Start1 - previous.Start1 > CoordinateTolerance && next.End1 - previous.End1 > CoordinateTolerance
            && next.Start2 - previous.Start2 > CoordinateTolerance && next.End2 - previous.End2 > CoordinateTolerance;

        private static bool FollowsInverted(OrientedBlock previous, OrientedBlock next) =>
            next.Start1 - previous.Start1 > CoordinateTolerance && next.End1 - previous.End1 > CoordinateTolerance
            && previous.Start2 - next.Start2 > CoordinateTolerance && previous.End2 - next.End2 > CoordinateTolerance;

        // Highest-scoring chain in which every block follows its predecessor. Blocks are sorted by position.
        private static List<OrientedBlock> FindSyntenicPath(List<OrientedBlock> items)
        {
            var total = new double[items.Count];
            var from = new int[items.Count];
            int best = -1;
            for (int j = 0; j < items.Count; j++)
            {
                from[j] = -1;
                double previous = 0;
                for (int i = 0; i < j; i++)
                {
                    if (total[i] > previous && Follows(items[i], items[j]))
                    {
                        previous = total[i];
                        from[j] = i;
                    }
                }

                total[j] = previous + items[j].Score;
                if (best < 0 || total[j] > total[best])
                    best = j;
            }

            return Trace(items, from, best);
        }

        private static List<OrientedBlock> Trace(List<OrientedBlock> items, int[] from, int last)
        {
            var chain = new List<OrientedBlock>();
            for (int j = last; j >= 0; j = from[j])
                chain.Add(items[j]);
            chain.Reverse();
            return chain;
        }

        private static List<Inversion> FindInversions(List<OrientedBlock> inverted, List<OrientedBlock> syntenic)
        {
            var cumulative = new double[syntenic.Count + 1];
            for (int k = 0; k < syntenic.Count; k++)
                cumulative[k + 1] = cumulative[k] + syntenic[k].Score;

            // Syntenic blocks that lie before and after an inverted block in both genomes.
            int[] left = inverted.Select(b => syntenic.FindLastIndex(s => Follows(s, b))).ToArray();
            int[] right = inverted.Select(b => syntenic.FindIndex(s => Follows(b, s)))
                .Select(k => k < 0 ? syntenic.Count : k).ToArray();

            var candidates = new List<InversionCandidate>();
            for (int first = 0; first < inverted.Count; first++)
            {
                var (revenue, _) = ChainFrom(inverted, first);
                for (int last = first; last < inverted.Count; last++)
                {
                    int l = Math.Min(left[first], left[last]);
                    int r = Math.Max(right[first], right[last]);
                    double cost = r > l + 1 ? cumulative[r] - cumulative[l + 1] : 0;
                    if (revenue[last] > InversionCostFactor * cost && HasRoom(syntenic, l, r, inverted[first], inverted[last]))
                        candidates.Add(new InversionCandidate(first, last, revenue[last] - cost, l, r));
                }
            }

            return FindMostProfitable(candidates, inverted)
                .ConvertAll(c => new Inversion(
                    Trace(inverted, ChainFrom(inverted, c.First).From, c.Last), c.LeftNeighbour, c.RightNeighbour));
        }

        // Best chains from one inverted block to all later ones; the revenue is -infinity for blocks that cannot be reached.
        private static (double[] Revenue, int[] From) ChainFrom(List<OrientedBlock> inverted, int first)
        {
            var total = new double[inverted.Count];
            var revenue = new double[inverted.Count];
            var from = new int[inverted.Count];
            Array.Fill(total, double.NegativeInfinity);
            Array.Fill(revenue, double.NegativeInfinity);
            total[first] = revenue[first] = inverted[first].Score;
            from[first] = -1;

            for (int last = first + 1; last < inverted.Count; last++)
            {
                for (int i = first; i < last; i++)
                {
                    if (total[i] + inverted[last].Score > total[last] && FollowsInverted(inverted[i], inverted[last]))
                    {
                        total[last] = total[i] + inverted[last].Score;
                        revenue[last] = revenue[i] + inverted[last].Score - SharedScore(inverted[i], inverted[last]);
                        from[last] = i;
                    }
                }
            }

            return (revenue, from);
        }

        // Most profitable set of inversions that follow each other in both genomes. Candidates are sorted by start; those that
        // end before the current one starts are kept in a prefix-maximum tree over their end in genome 2.
        private static List<InversionCandidate> FindMostProfitable(List<InversionCandidate> candidates, List<OrientedBlock> inverted)
        {
            long[] ends2 = candidates.Select(c => inverted[c.First].End2).Distinct().Order().ToArray();
            var tree = new int[ends2.Length + 1];
            Array.Fill(tree, -1);
            var waiting = new PriorityQueue<int, long>();
            var total = new double[candidates.Count];
            var from = new int[candidates.Count];
            int best = -1;

            for (int j = 0; j < candidates.Count; j++)
            {
                long limit1 = inverted[candidates[j].First].Start1 + CoordinateTolerance;
                long limit2 = inverted[candidates[j].Last].Start2 + CoordinateTolerance;
                while (waiting.TryPeek(out int i, out long end1) && end1 < limit1)
                {
                    waiting.Dequeue();
                    for (int k = Array.BinarySearch(ends2, inverted[candidates[i].First].End2) + 1; k < tree.Length; k += k & -k)
                        tree[k] = Better(tree[k], i);
                }

                int previous = -1;
                int position = Array.BinarySearch(ends2, limit2);
                for (int k = position < 0 ? ~position : position; k > 0; k -= k & -k)
                    previous = Better(previous, tree[k]);

                from[j] = previous;
                total[j] = candidates[j].Profit + (previous < 0 ? 0 : total[previous]);
                best = Better(best, j);
                waiting.Enqueue(j, inverted[candidates[j].Last].End1);
            }

            var chain = new List<InversionCandidate>();
            for (int j = best; j >= 0; j = from[j])
                chain.Add(candidates[j]);
            chain.Reverse();
            return chain;

            int Better(int a, int b)
            {
                if (a < 0 || b < 0)
                    return Math.Max(a, b);
                return total[a] > total[b] || (total[a].Equals(total[b]) && a < b) ? a : b;
            }
        }

        // Overlapping parts of neighbouring blocks count once, with the higher identity.
        private static double SharedScore(OrientedBlock a, OrientedBlock b) =>
            (Math.Max(0, a.End1 - b.Start1) + Math.Max(0, b.End2 - a.Start2)) * Math.Min(a.Identity, b.Identity);

        // The space between the syntenic neighbours must hold enough of the inversion.
        private static bool HasRoom(List<OrientedBlock> syntenic, int left, int right, OrientedBlock first, OrientedBlock last)
        {
            long start = left >= 0 ? syntenic[left].End1 : 0;
            long end = right < syntenic.Count ? syntenic[right].Start1 : last.End1;
            return end - start > MinUniqueLength || end - start >= MinUniqueFraction * (last.End1 - first.Start1);
        }

        private void Place(Interval region1, Interval region2)
        {
            _placed1.Add(region1);
            _placed2.Add(region2);
        }

        private void PlaceRemaining(IEnumerable<OrientedBlock> candidates)
        {
            // Regions are free with respect to the blocks in place, and additionally not taken by a longer candidate.
            var inPlace1 = _placed1.OrderBy(p => p.Start).ThenBy(p => p.End).ToList();
            var inPlace2 = _placed2.OrderBy(p => p.Start).ThenBy(p => p.End).ToList();
            var chosen1 = new List<Interval>();
            var chosen2 = new List<Interval>();

            foreach (var b in candidates.OrderByDescending(b => b.End1 - b.Start1 + b.End2 - b.Start2))
            {
                bool free1 = IsFree(b.Region1, inPlace1) && !chosen1.Any(c => IsTakenBy(b.Region1, c));
                bool free2 = IsFree(b.Region2, inPlace2) && !chosen2.Any(c => IsTakenBy(b.Region2, c));
                if (!free1 && !free2)
                    continue;

                chosen1.Add(b.Region1);
                chosen2.Add(b.Region2);
                Place(b.Region1, b.Region2);
                _rearranged.Add((b.Region1, b.Region2, null));

                string type = free1 && free2 ? "Translocation" : "Duplication";
                var s = b.Source;
                _events.Add(new ChromosomalRearrangement(
                    type, s.Species1Chromosome, s.Species1Start, s.Species2Chromosome, s.Species2Start,
                    s.Species1End - s.Species1Start,
                    $"{(b.IsInverted ? "Inverted " + type.ToLowerInvariant() : type)}: {s.Species1Chromosome}:{s.Species1Start}-{s.Species1End}"
                    + $" at {s.Species2Chromosome}:{s.Species2Start}-{s.Species2End}"));
            }
        }

        // getOverlapWithSynBlocks: enough of the region is not covered by the sorted regions in place.
        private static bool IsFree(Interval region, List<Interval> placed)
        {
            long unique = 0, position = region.Start;
            foreach (var p in placed)
            {
                if (p.Chromosome != region.Chromosome || p.Start >= region.End || p.End <= region.Start)
                    continue;

                if (p.Start - position < CoordinateTolerance && region.End - p.End < CoordinateTolerance)
                {
                    position = region.End;
                    break;
                }

                unique += Math.Max(0, p.Start - position);
                position = Math.Max(position, Math.Min(p.End, region.End));
            }

            unique += region.End - position;
            return unique > MinUniqueLength || unique > MinUniqueFraction * (region.End - region.Start);
        }

        // getmeblocks: the other candidate contains the region or overlaps most of it.
        private static bool IsTakenBy(Interval region, Interval other)
        {
            if (region.Chromosome != other.Chromosome || other.End < region.Start || other.Start > region.End)
                return false;
            if (other.Start - CoordinateTolerance < region.Start && other.End + CoordinateTolerance > region.End)
                return true;
            long overlap = Math.Min(region.End, other.End) - Math.Max(region.Start, other.Start);
            return overlap > MaxCandidateOverlap * (region.End - region.Start);
        }

        private void CallBetweenNeighbours(List<OrientedBlock> chain)
        {
            for (int i = 1; i < chain.Count; i++)
            {
                var previous = chain[i - 1];
                var next = chain[i];
                if (HasRearrangementBetween(previous, next, chain))
                    continue;

                long gap1 = next.Start1 - previous.End1;
                long gap2 = next.IsInverted ? previous.Start2 - next.End2 : next.Start2 - previous.End2;
                CallGap(previous, next, gap1, gap2);
            }
        }

        private bool HasRearrangementBetween(OrientedBlock previous, OrientedBlock next, List<OrientedBlock> chain) =>
            _rearranged.Any(r => !ReferenceEquals(r.Chain, chain)
                && (LiesBetween(r.Region1, previous.Region1, next.Region1) || LiesBetween(r.Region2, previous.Region2, next.Region2)));

        private static bool LiesBetween(Interval region, Interval a, Interval b) =>
            region.Chromosome == a.Chromosome
            && region.Start < Math.Max(a.Start, b.Start) && region.End > Math.Min(a.End, b.End);

        private void CallGap(OrientedBlock previous, OrientedBlock next, long gap1, long gap2)
        {
            // Bases between the blocks are gap − 1; a few shared bases are tolerated.
            bool overlaps1 = gap1 - 1 < -AllowedOverlap;
            bool overlaps2 = gap2 - 1 < -AllowedOverlap;

            if (overlaps1 && overlaps2)
            {
                if (Math.Abs(gap1 - gap2) < SimilarOverlapFraction * Math.Max(-gap1, -gap2))
                    return;
                overlaps1 = gap1 < gap2;
                overlaps2 = !overlaps1;
            }

            if (overlaps1)
                AddTandemDuplication(previous, next, -gap1);
            else if (overlaps2)
                AddLostCopy(previous, next, -gap2);
            else
                CallUnequalDistance(previous, next, Math.Max(0, gap1), Math.Max(0, gap2));
        }

        private void AddTandemDuplication(OrientedBlock previous, OrientedBlock next, long size)
        {
            var s = next.Source;
            _events.Add(new ChromosomalRearrangement(
                "Duplication", s.Species1Chromosome, s.Species1Start, s.Species2Chromosome, s.Species2Start, (int)size,
                $"Tandem duplication: {s.Species1Chromosome}:{s.Species1Start}-{previous.End1} is in both neighbouring blocks"));
        }

        // The overlap in genome 2, projected onto the ends of both blocks in genome 1.
        private void AddLostCopy(OrientedBlock previous, OrientedBlock next, long size)
        {
            long start = previous.End1 - Project(previous, size);
            long end = next.Start1 + Project(next, size);
            string chromosome = next.Source.Species1Chromosome;
            _events.Add(new ChromosomalRearrangement(
                "Deletion", chromosome, (int)start, null, (int)end, (int)size,
                $"Copy lost in species 2: the ends of {chromosome}:{start}-{end} share one copy"));

            static long Project(OrientedBlock block, long overlap) =>
                (long)Math.Round((double)overlap / (block.End2 - block.Start2) * (block.End1 - block.Start1));
        }

        private void CallUnequalDistance(OrientedBlock previous, OrientedBlock next, long distance1, long distance2)
        {
            string chromosome1 = next.Source.Species1Chromosome;
            if (distance1 > GapAsymmetryRatio * distance2)
            {
                _events.Add(new ChromosomalRearrangement(
                    "Deletion", chromosome1, (int)previous.End1, null, (int)next.Start1, (int)(distance1 - distance2),
                    $"Deletion in species 2: {chromosome1}:{previous.End1}-{next.Start1}"));
            }
            else if (distance2 > GapAsymmetryRatio * distance1)
            {
                string chromosome2 = next.Source.Species2Chromosome;
                int start2 = Math.Min(previous.Source.Species2End, next.Source.Species2End);
                int end2 = Math.Max(previous.Source.Species2Start, next.Source.Species2Start);
                _events.Add(new ChromosomalRearrangement(
                    "Insertion", chromosome1, (int)previous.End1, chromosome2, start2, (int)(distance2 - distance1),
                    $"Insertion in species 2: {chromosome2}:{start2}-{end2}"));
            }
        }
    }
}
