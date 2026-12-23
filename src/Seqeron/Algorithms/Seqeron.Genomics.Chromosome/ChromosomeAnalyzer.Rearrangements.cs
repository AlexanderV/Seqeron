namespace Seqeron.Genomics.Chromosome;

public static partial class ChromosomeAnalyzer
{
    // SyRI 1.x constants (syri.py, synsearchFunctions.pyx, findsv.pyx; MIT, see Resources/ChromosomeAnalyzer.LICENSE.md).
    private const int CoordinateTolerance = 50;          // threshold
    private const int MinUniqueLength = 1000;            // --unic
    private const double MinUniqueFraction = 0.5;        // --unip
    private const double MaxCandidateOverlap = 0.8;      // --tdmaxolp
    private const double InversionCostFactor = 1.1;      // an inversion must score 10 % more than what it displaces
    private const int AllowedOverlap = 5;                // --allow-offset
    private const double SimilarOverlapFraction = 0.1;   // overlaps of similar size in both genomes are no variant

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
    /// <item>All other blocks, also between non-homologous chromosomes, are out of place. Collinear neighbours are merged when
    /// they are less than <paramref name="maxMergeDistance"/> apart and have more aligned sequence than gaps.</item>
    /// <item>Overlapping candidates are chosen as a set: each needs a free region that no other member covers, the free sequence
    /// covered is to be as large as possible, and every additional event has to add more than 1000 bp. A region is free when more
    /// than 1000 bp or more than half of it is not used by blocks in place. Up to 49 candidates are searched exhaustively.</item>
    /// <item>A chosen candidate is a <b>Translocation</b> when both its regions are its own, otherwise a <b>Duplication</b>.</item>
    /// <item>Between neighbouring blocks of one chain, syntenic ones only with no rearranged block between them: an overlap in
    /// genome 1 only is a tandem <b>Duplication</b>, one in genome 2 only a <b>Deletion</b> (copy lost). Distances are compared as
    /// set by <paramref name="gapAsymmetryRatio"/>.</item>
    /// </list>
    /// <para>Differences from SyRI: with the default ratio, clearly unequal distances are deletions or insertions; SyRI calls every
    /// distance on both sides a highly diverged region (ratio <see cref="double.PositiveInfinity"/> with
    /// <paramref name="reportDivergedRegions"/>). Groups of 50 and more candidates are sampled as in SyRI, but with a fixed seed;
    /// above 1000 candidates the longest are taken first. On published SyRI results for two pairs of Arabidopsis genomes 96 % and
    /// 93 % of the rearrangements are the same (docs/Evidence/CHROM-SYNT-001-Evidence.md).</para>
    /// <para>Not seen: sequence without blocks, and rearrangements inside a block, such as a deletion shorter than the
    /// maximum gap of <see cref="FindSyntenyBlocks"/>.</para>
    /// </remarks>
    /// <param name="syntenyBlocks">Blocks between two genomes, for example from <see cref="FindSyntenyBlocks"/>.</param>
    /// <param name="gapAsymmetryRatio">A distance between neighbouring blocks more than this many times that in the other genome is
    /// a deletion or an insertion of the difference; at least 1. With infinity only when the other distance is zero. Cutoffs of
    /// 1.75-2.05 separate distances with equal and with unequal gene content best between the genomes of rice and sorghum;
    /// genomes of very different size need more (Arabidopsis/grape 5-7), see docs/Evidence/CHROM-SYNT-001-Evidence.md.</param>
    /// <param name="reportDivergedRegions">Whether to report the remaining distances on both sides as <b>DivergedRegion</b>, the
    /// highly diverged region (HDR) of SyRI.</param>
    /// <param name="maxMergeDistance">Distance in bp from which translocated or duplicated blocks are not merged (SyRI:
    /// <c>--tdgaplen</c>, 500000).</param>
    /// <returns>One event per rearranged region, by position on the first genome.</returns>
    /// <exception cref="ArgumentNullException"><paramref name="syntenyBlocks"/> is null.</exception>
    /// <exception cref="ArgumentException">A block ends before it starts, its strand is not '+' or '-', or its identity is
    /// negative or infinite.</exception>
    /// <exception cref="ArgumentOutOfRangeException"><paramref name="gapAsymmetryRatio"/> is below 1 or NaN, or
    /// <paramref name="maxMergeDistance"/> is negative.</exception>
    public static IEnumerable<ChromosomalRearrangement> DetectRearrangements(
        IEnumerable<SyntenyBlock> syntenyBlocks,
        double gapAsymmetryRatio = 2,
        bool reportDivergedRegions = false,
        int maxMergeDistance = 500_000)
    {
        ArgumentNullException.ThrowIfNull(syntenyBlocks);
        if (!(gapAsymmetryRatio >= 1))
            throw new ArgumentOutOfRangeException(nameof(gapAsymmetryRatio), gapAsymmetryRatio, "The ratio must be at least 1.");
        ArgumentOutOfRangeException.ThrowIfNegative(maxMergeDistance);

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
        return new RearrangementCaller(blocks, gapAsymmetryRatio, reportDivergedRegions, maxMergeDistance).Run();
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

    private static bool Follows(OrientedBlock previous, OrientedBlock next) =>
        next.Start1 - previous.Start1 > CoordinateTolerance && next.End1 - previous.End1 > CoordinateTolerance
        && next.Start2 - previous.Start2 > CoordinateTolerance && next.End2 - previous.End2 > CoordinateTolerance;

    private static bool FollowsInverted(OrientedBlock previous, OrientedBlock next) =>
        next.Start1 - previous.Start1 > CoordinateTolerance && next.End1 - previous.End1 > CoordinateTolerance
        && previous.Start2 - next.Start2 > CoordinateTolerance && previous.End2 - next.End2 > CoordinateTolerance;

    // Distances between neighbours of one chain in both genomes; negative when they overlap.
    private static long Gap1(OrientedBlock previous, OrientedBlock next) => next.Start1 - previous.End1;

    private static long Gap2(OrientedBlock previous, OrientedBlock next) =>
        next.IsInverted ? previous.Start2 - next.End2 : next.Start2 - previous.End2;

    // For every block the last block in place before it and the first one after it in both genomes; −1 and the number of blocks
    // in place when there is none.
    private static (int[] Left, int[] Right) NeighboursInPlace(List<OrientedBlock> blocks, List<OrientedBlock> inPlace) => (
        blocks.Select(b => inPlace.FindLastIndex(p => Follows(p, b))).ToArray(),
        blocks.Select(b => inPlace.FindIndex(p => Follows(b, p))).Select(k => k < 0 ? inPlace.Count : k).ToArray());

    // Length covered by regions that are sorted by chromosome and start.
    private static long CoveredLength(IEnumerable<Interval> sorted)
    {
        long length = 0, end = long.MinValue;
        string? chromosome = null;
        foreach (var region in sorted)
        {
            if (region.Chromosome != chromosome)
                (chromosome, end) = (region.Chromosome, region.Start);
            length += Math.Max(0, region.End - Math.Max(region.Start, end));
            end = Math.Max(end, region.End);
        }

        return length;
    }

    private static List<T> Trace<T>(List<T> items, int[] from, int last)
    {
        var chain = new List<T>();
        for (int j = last; j >= 0; j = from[j])
            chain.Add(items[j]);
        chain.Reverse();
        return chain;
    }

    // The best chain of inverted blocks from First to Last (indices), and the syntenic blocks on both sides of it.
    private readonly record struct InversionCandidate(int First, int Last, double Profit, int LeftNeighbour, int RightNeighbour);

    private sealed record Inversion(List<OrientedBlock> Blocks, int LeftNeighbour, int RightNeighbour)
    {
        public long Start1 => Blocks[0].Start1;
        public long End1 => Blocks[^1].End1;
    }

    private sealed class RearrangementCaller(
        List<SyntenyBlock> blocks, double gapAsymmetryRatio, bool reportDivergedRegions, long maxMergeDistance)
    {
        private readonly List<ChromosomalRearrangement> _events = [];
        private readonly List<Interval> _placed1 = [];       // regions in use, per genome
        private readonly List<Interval> _placed2 = [];
        private readonly List<(List<OrientedBlock> Blocks, bool IsSyntenic)> _chains = [];
        private readonly List<(Interval Region1, Interval Region2, bool IsDuplication)> _rearranged = [];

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
                .Select(b => new OrientedBlock(b, b.Species2Start, b.Species2End, b.Strand == '-')), null);

            foreach (var (chain, isSyntenic) in _chains)
                CallBetweenNeighbours(chain, isSyntenic);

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
                .Select(g => (g.Key.Name1, g.Key.Name2, Length: CoveredLength(g.Select(b => new Interval(b.Species1Chromosome, b.Species1Start, b.Species1End)))))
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
            _chains.Add((inPlace, true));
            foreach (var b in inPlace)
                Place(b.Region1, b.Region2);

            var occupied = inPlace.ToList();
            foreach (var inversion in inversions)
            {
                string chromosome1 = inversion.Blocks[0].Source.Species1Chromosome;
                string chromosome2 = inversion.Blocks[0].Source.Species2Chromosome;
                int start2 = inversion.Blocks.Min(b => b.Source.Species2Start);
                int end2 = inversion.Blocks.Max(b => b.Source.Species2End);
                var region1 = new Interval(chromosome1, inversion.Start1, inversion.End1);
                var region2 = new Interval(chromosome2, start2, end2);

                Place(region1, region2);
                _rearranged.Add((region1, region2, false));
                _chains.Add((inversion.Blocks, false));
                occupied.Add(new OrientedBlock(
                    new SyntenyBlock(chromosome1, (int)inversion.Start1, (int)inversion.End1, chromosome2, start2, end2, '-', 0, double.NaN),
                    start2, end2, true));
                _events.Add(new ChromosomalRearrangement(
                    "Inversion", chromosome1, (int)inversion.Start1, null, (int)inversion.End1,
                    (int)(inversion.End1 - inversion.Start1),
                    $"Inversion of {chromosome1}:{inversion.Start1}-{inversion.End1} ({chromosome2}:{start2}-{end2})"));
            }

            var used = inPlace.Concat(inversions.SelectMany(i => i.Blocks)).ToHashSet(ReferenceEqualityComparer.Instance);
            occupied.Sort((a, b) => CompareBlocks(a.Source, b.Source));
            PlaceRemaining(pair.Where(b => !used.Contains(b)), occupied);
        }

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

        private static List<Inversion> FindInversions(List<OrientedBlock> inverted, List<OrientedBlock> syntenic)
        {
            var cumulative = new double[syntenic.Count + 1];
            for (int k = 0; k < syntenic.Count; k++)
                cumulative[k + 1] = cumulative[k] + syntenic[k].Score;

            // Syntenic blocks that lie before and after an inverted block in both genomes.
            var (left, right) = NeighboursInPlace(inverted, syntenic);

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

            return Trace(candidates, from, best);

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

        // 'inPlace' are the blocks in place of the same homologous pair, null for non-homologous chromosomes.
        private void PlaceRemaining(IEnumerable<OrientedBlock> remaining, List<OrientedBlock>? inPlace)
        {
            var used1 = new RegionIndex(_placed1);
            var used2 = new RegionIndex(_placed2);
            var chainer = new OutOfPlaceChainer(used1, used2, maxMergeDistance);
            var chains = remaining
                .GroupBy(b => (b.Source.Species1Chromosome, b.Source.Species2Chromosome, b.IsInverted))
                .SelectMany(group => chainer.FindChains(group.ToList(), inPlace))
                .OrderBy(c => c.Region1.Chromosome, StringComparer.Ordinal).ThenBy(c => c.Region1.Start).ThenBy(c => c.Region1.End)
                .ThenBy(c => c.Region2.Chromosome, StringComparer.Ordinal).ThenBy(c => c.Region2.Start).ThenBy(c => c.Region2.End)
                .ToList();
            foreach (var chain in chains)
            {
                chain.IsFree1 = used1.IsFree(chain.Region1);
                chain.IsFree2 = used2.IsFree(chain.Region2);
            }

            foreach (var chosen in new OutOfPlaceSelector(chains).Select())
            {
                var translocations = chosen.Where(c => IsTranslocation(c, chosen)).ToList();
                foreach (var chain in chosen)
                    AddOutOfPlace(chain, translocations);
            }
        }

        // getTransClasses: both regions are free, and no other chosen chain covers one of them.
        private static bool IsTranslocation(OutOfPlaceChain chain, List<OutOfPlaceChain> chosen)
        {
            if (!chain.IsFree1 || !chain.IsFree2)
                return false;
            var others = chosen.Where(c => !ReferenceEquals(c, chain));
            if (!chain.IsCertain)
            {
                return !others.Any(c => OutOfPlaceSelector.Covers(c.Region1, chain.Region1)
                    || OutOfPlaceSelector.Covers(c.Region2, chain.Region2));
            }

            return !others.Any(c => c.FreeLength >= chain.FreeLength
                && (chain.IsAlone1 ? !chain.IsAlone2 && c.Group2 == chain.Group2 : c.Group1 == chain.Group1));
        }

        private void AddOutOfPlace(OutOfPlaceChain chain, List<OutOfPlaceChain> translocations)
        {
            bool isTranslocation = translocations.Contains(chain);
            var (region1, region2) = (chain.Region1, chain.Region2);
            Place(region1, region2);
            _rearranged.Add((region1, region2, !isTranslocation));
            if (isTranslocation)
                _chains.Add((chain.Blocks, false));

            string type = isTranslocation ? "Translocation" : "Duplication";
            string label = chain.IsInverted ? "Inverted " + type.ToLowerInvariant() : type;
            if (!isTranslocation)
                label += IsCopyGain(chain, translocations) ? " (copy gained in species 2)" : " (copy lost in species 2)";
            _events.Add(new ChromosomalRearrangement(
                type, region1.Chromosome, (int)region1.Start, region2.Chromosome, (int)region2.Start,
                (int)(region1.End - region1.Start),
                $"{label}: {region1.Chromosome}:{region1.Start}-{region1.End}"
                + $" at {region2.Chromosome}:{region2.Start}-{region2.End}"));
        }

        // getDupGenome: the region of the first genome has another copy in the second one, and not the other way round.
        private static bool IsCopyGain(OutOfPlaceChain duplication, List<OutOfPlaceChain> translocations)
        {
            if (!duplication.IsFree1 || !duplication.IsFree2)
                return !duplication.IsFree1;
            if (duplication.IsAlone1 || duplication.IsAlone2)
                return !duplication.IsAlone1;
            return translocations.Exists(t => OutOfPlaceSelector.Covers(t.Region1, duplication.Region1));
        }

        private void CallBetweenNeighbours(List<OrientedBlock> chain, bool isSyntenic)
        {
            for (int i = 1; i < chain.Count; i++)
            {
                var previous = chain[i - 1];
                var next = chain[i];
                if (isSyntenic && HasRearrangementBetween(previous, next))
                    continue;

                CallGap(previous, next, Gap1(previous, next), Gap2(previous, next));
            }
        }

        // outSyn
        private bool HasRearrangementBetween(OrientedBlock previous, OrientedBlock next) =>
            _rearranged.Exists(r => LiesBetween(r.Region1, previous.Region1, next.Region1, r.IsDuplication)
                || LiesBetween(r.Region2, previous.Region2, next.Region2, r.IsDuplication));

        // By order of the starts. A duplication, which can overlap the blocks, must also take 50 bp of the space between them.
        private static bool LiesBetween(Interval region, Interval a, Interval b, bool isDuplication)
        {
            if (region.Chromosome != a.Chromosome)
                return false;
            var (first, second) = a.Start <= b.Start ? (a, b) : (b, a);
            if (IsBefore(region, first) || !IsBefore(region, second))
                return false;
            return !isDuplication
                || (region.End - first.End >= CoordinateTolerance
                    && second.Start - Math.Max(region.Start, first.End) >= CoordinateTolerance);

            static bool IsBefore(Interval x, Interval y) => x.Start != y.Start ? x.Start < y.Start : x.End < y.End;
        }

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
                AddTandemDuplication(previous, next, 1 - gap1);
            else if (overlaps2)
                AddLostCopy(previous, next, 1 - gap2);
            else
                CallUnequalDistance(previous, next, Math.Max(0, gap1 - 1), Math.Max(0, gap2 - 1));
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
            string chromosome2 = next.Source.Species2Chromosome;
            int start2 = Math.Min(previous.Source.Species2End, next.Source.Species2End);
            int end2 = Math.Max(previous.Source.Species2Start, next.Source.Species2Start);
            if (IsMuchLonger(distance1, distance2))
            {
                _events.Add(new ChromosomalRearrangement(
                    "Deletion", chromosome1, (int)previous.End1, null, (int)next.Start1, (int)(distance1 - distance2),
                    $"Deletion in species 2: {chromosome1}:{previous.End1}-{next.Start1}"));
            }
            else if (IsMuchLonger(distance2, distance1))
            {
                _events.Add(new ChromosomalRearrangement(
                    "Insertion", chromosome1, (int)previous.End1, chromosome2, start2, (int)(distance2 - distance1),
                    $"Insertion in species 2: {chromosome2}:{start2}-{end2}"));
            }
            else if (reportDivergedRegions && distance1 > 0 && distance2 > 0)
            {
                _events.Add(new ChromosomalRearrangement(
                    "DivergedRegion", chromosome1, (int)previous.End1, chromosome2, start2, (int)distance1,
                    $"Diverged region: {chromosome1}:{previous.End1}-{next.Start1} and {chromosome2}:{start2}-{end2}"));
            }
        }

        // An infinite ratio is only reached when the other distance is zero.
        private bool IsMuchLonger(long distance, long other) =>
            other == 0 ? distance > 0 : (double)distance / other > gapAsymmetryRatio;
    }
}
