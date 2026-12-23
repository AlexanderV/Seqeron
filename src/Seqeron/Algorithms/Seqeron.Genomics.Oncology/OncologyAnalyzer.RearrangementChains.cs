using Seqeron.Genomics.Infrastructure;

namespace Seqeron.Genomics.Oncology;

public static partial class OncologyAnalyzer
{
    #region Rearrangement chains / chromoplexy (ChainFinder), ONCO-SV-001

    // Source: Baca et al. (2013) Cell 153:666–677, "Identification of Chained Rearrangements and Deletions" and Extended
    // Experimental Procedures, "Detection of Chained Rearrangements and Deletions" (called "EEP" below). The method is restated
    // from that text; the authors' MATLAB program was not available. Points the text leaves open are listed in
    // docs/algorithms/Oncology/Complex_Rearrangement_Classification.md §5.5.

    private const int ChromoplecticRearrangements = 5;

    /// <summary>A segment of a copy-number profile on any monotone scale (log2 ratio or copies).</summary>
    /// <param name="Chromosome">Chromosome ("chr" prefix optional).</param>
    /// <param name="Start">First position (first probe) of the segment.</param>
    /// <param name="End">Last position (last probe) of the segment.</param>
    /// <param name="Level">Copy-number level; only comparisons between levels are used.</param>
    public readonly record struct CopyNumberLevelSegment(string Chromosome, long Start, long End, double Level);

    /// <summary>Settings of <see cref="FindRearrangementChains"/>; the defaults are the published ones.</summary>
    public sealed record ChainFinderOptions
    {
        /// <summary>FDR (Benjamini–Hochberg) at which two neighbouring breakpoints are linked.</summary>
        public double FalseDiscoveryRate { get; init; } = 0.01;

        /// <summary>Family-wise error rate (Holm) at which the independent scenarios of a cycle are rejected.</summary>
        public double FamilyWiseErrorRate { get; init; } = 0.01;

        /// <summary>Neighbouring breakpoints farther apart than this are not tested.</summary>
        public long MaxNeighborDistanceBp { get; init; } = 1_000_000;

        /// <summary>Window in which the tumours with a breakpoint are counted for the cohort breakpoint density.</summary>
        public long DensityWindowBp { get; init; } = 1_000_000;

        /// <summary>
        /// Chromosome lengths; null for GRCh37 (1–22, X, Y). SVs with a breakend on another chromosome are ignored.
        /// </summary>
        public IReadOnlyDictionary<string, long>? ChromosomeLengths { get; init; }

        /// <summary>Largest number of probes between a breakpoint and the deletion boundary it is paired with.</summary>
        public int MaxBoundaryProbes { get; init; } = 8;

        /// <summary>
        /// Probe positions of the copy-number platform per chromosome, for <see cref="MaxBoundaryProbes"/>. Without them
        /// <see cref="BoundaryToleranceBp"/> is needed when a copy-number profile is given.
        /// </summary>
        public IReadOnlyDictionary<string, IReadOnlyList<long>>? ProbePositions { get; init; }

        /// <summary>
        /// Distance in bp that replaces the probe rule when <see cref="ProbePositions"/> is null ("typically a span of several
        /// thousand base-pairs"). It has no default because it depends on the resolution of the profile.
        /// </summary>
        public long? BoundaryToleranceBp { get; init; }

        /// <summary>
        /// Highest level of a deleted segment; null (default) accepts any loss relative to the flanks, also inside a gained region.
        /// </summary>
        public double? MaxDeletedLevel { get; init; }

        /// <summary>Smallest number of rearrangements in a chain ("two or more other rearrangements").</summary>
        public int MinRearrangements { get; init; } = 3;

        /// <summary>
        /// Limit on the number of steps of each exact search (cycles of one edge; combinations of competing bridges). When it is
        /// reached the edge or bridge is not used and <see cref="ChainFinderResult.IsSearchComplete"/> is false.
        /// </summary>
        public int MaxSearchSteps { get; init; } = 20_000;
    }

    /// <summary>One end of an input rearrangement.</summary>
    /// <param name="Rearrangement">Index of the rearrangement in the input list.</param>
    /// <param name="End">1 or 2, as in <see cref="SomaticRearrangement"/>.</param>
    public readonly record struct BreakpointReference(int Rearrangement, int End);

    /// <summary>Two neighbouring breakpoints of different rearrangements.</summary>
    /// <param name="First">Breakpoint with the lower position.</param>
    /// <param name="Second">Next breakpoint on the chromosome.</param>
    /// <param name="DistanceBp">Distance L between them.</param>
    /// <param name="PValue">P = 1 − (1 − 2μ)^L, the probability that independent breaks fall this close.</param>
    /// <param name="QValue">Benjamini–Hochberg adjusted <paramref name="PValue"/>.</param>
    /// <param name="IsLinked">True when the two rearrangements are linked in the final graph (by this pair or by other evidence).</param>
    public sealed record NeighborBreakpointPair(
        BreakpointReference First, BreakpointReference Second, long DistanceBp, double PValue, double QValue, bool IsLinked);

    /// <summary>A deletion whose two boundaries coincide with breakpoints of two different rearrangements.</summary>
    /// <param name="Left">Breakpoint at the left boundary (strand '+').</param>
    /// <param name="Right">Breakpoint at the right boundary (strand '-').</param>
    /// <param name="Chromosome">Chromosome, without a "chr" prefix.</param>
    /// <param name="Start">Position of <paramref name="Left"/>.</param>
    /// <param name="End">Position of <paramref name="Right"/>.</param>
    /// <param name="IsUnique">No other candidate bridge competes with this one.</param>
    /// <param name="IsSelected">Unique, or part of every combination that uses the most breakpoints.</param>
    /// <param name="IsRetained">Selected, and its two rearrangements are linked in the final graph.</param>
    public sealed record DeletionBridge(
        BreakpointReference Left, BreakpointReference Right, string Chromosome, long Start, long End,
        bool IsUnique, bool IsSelected, bool IsRetained);

    /// <summary>A chain of interdependent rearrangements.</summary>
    /// <param name="Rearrangements">Input indices of the rearrangements.</param>
    /// <param name="ChromosomeCount">Number of chromosomes that they join.</param>
    /// <param name="DeletionBridges">Retained deletion bridges of the chain.</param>
    public sealed record RearrangementChain(
        IReadOnlyList<int> Rearrangements, int ChromosomeCount, IReadOnlyList<DeletionBridge> DeletionBridges)
    {
        /// <summary>Five or more rearrangements, the size from which Baca et al. counted "chromoplectic" chains.</summary>
        public bool IsChromoplectic => Rearrangements.Count >= ChromoplecticRearrangements;
    }

    /// <summary>Result of <see cref="FindRearrangementChains"/>.</summary>
    /// <param name="Chains">Chains, ordered by their first rearrangement.</param>
    /// <param name="NeighborPairs">All tested neighbour pairs, in genome order.</param>
    /// <param name="DeletionBridges">All candidate deletion bridges, in genome order.</param>
    /// <param name="IsSearchComplete">False when <see cref="ChainFinderOptions.MaxSearchSteps"/> stopped a search.</param>
    public sealed record ChainFinderResult(
        IReadOnlyList<RearrangementChain> Chains,
        IReadOnlyList<NeighborBreakpointPair> NeighborPairs,
        IReadOnlyList<DeletionBridge> DeletionBridges,
        bool IsSearchComplete);

    /// <summary>
    /// Finds chains of rearrangements that are unlikely to have arisen independently (chromoplexy) with the ChainFinder method of
    /// Baca et al. (2013).
    /// <para>Breakpoints are the nodes of a graph. Edges are the fusions, neighbouring breakpoints within 1 Mb and deletion
    /// bridges. For two neighbours at distance L the probability of an independent origin is P = 1 − (1 − 2μ)^L; μ is the number of
    /// breakpoints per base of the tumour, scaled by the share of cohort tumours with a breakpoint in the 1 Mb window. Neighbours
    /// are linked when P is rejected at FDR 1 %, or when they lie in a cycle for which every pairwise product of its P values is
    /// rejected at a family-wise error rate of 1 % (Holm).</para>
    /// </summary>
    /// <param name="rearrangements">Somatic SV calls of one tumour.</param>
    /// <param name="copyNumberProfile">Segmented copy-number profile of the tumour, or null to use adjacency only.</param>
    /// <param name="otherTumors">
    /// SV calls of the other tumours of the cohort, for the breakpoint density; the analysed tumour is added to them, as in the
    /// paper (57 tumours). Null: the density is uniform (μ is the same everywhere).
    /// </param>
    /// <param name="options">Settings; null for the published defaults.</param>
    /// <returns>The chains, with the evidence for each edge.</returns>
    /// <exception cref="ArgumentNullException"><paramref name="rearrangements"/> or a cohort entry is null.</exception>
    /// <exception cref="ArgumentException">an SV or segment is invalid or beyond the chromosome end, segments overlap, or a
    /// profile is given with neither probe positions nor a boundary tolerance.</exception>
    /// <exception cref="ArgumentOutOfRangeException">an option is outside its range.</exception>
    public static ChainFinderResult FindRearrangementChains(
        IReadOnlyList<SomaticRearrangement> rearrangements,
        IReadOnlyList<CopyNumberLevelSegment>? copyNumberProfile = null,
        IReadOnlyList<IReadOnlyList<SomaticRearrangement>>? otherTumors = null,
        ChainFinderOptions? options = null)
    {
        ArgumentNullException.ThrowIfNull(rearrangements);
        options ??= new ChainFinderOptions();
        ValidateChainFinderOptions(options, copyNumberProfile is not null);
        Dictionary<string, long> lengths = NormalizeChromosomeLengths(options.ChromosomeLengths);

        ChainBreakpoint[] breakpoints = ToChainBreakpoints(rearrangements, lengths);
        if (otherTumors is not null && otherTumors.Any(t => t is null))
        {
            throw new ArgumentNullException(nameof(otherTumors), "A cohort entry is null.");
        }

        var rate = new LocalBreakRate(
            breakpoints, otherTumors?.Select(t => ToChainBreakpoints(t, lengths)).ToArray(), lengths, options.DensityWindowBp);

        NeighborPair[] neighbors = TestNeighborPairs(breakpoints, rate, options);
        BridgeCandidate[] bridges = copyNumberProfile is null
            ? Array.Empty<BridgeCandidate>()
            : FindBridgeCandidates(breakpoints, copyNumberProfile, options);
        bool complete = SelectBridges(bridges, options.MaxSearchSteps);

        var linked = new DisjointSets(rearrangements.Count);
        complete &= LinkByCycles(breakpoints, neighbors, bridges, linked, options);
        LinkChainsByBridges(breakpoints, bridges, linked, options.MinRearrangements);
        bool AreLinked(ChainBreakpoint a, ChainBreakpoint b) => linked.Find(a.Reference.Rearrangement) == linked.Find(b.Reference.Rearrangement);

        var bridgeResults = bridges.Select(b => new DeletionBridge(
            b.Left.Reference, b.Right.Reference, b.Left.Chromosome, b.Left.Position, b.Right.Position, b.IsUnique, b.IsSelected,
            b.IsSelected && AreLinked(b.Left, b.Right))).ToArray();
        var chains = breakpoints.GroupBy(b => linked.Find(b.Reference.Rearrangement))
            .Select(g => (
                Members: g.Select(b => b.Reference.Rearrangement).Distinct().Order().ToArray(),
                Chromosomes: g.Select(b => b.Chromosome).Distinct(StringComparer.OrdinalIgnoreCase).Count(),
                Root: g.Key))
            .Where(c => c.Members.Length >= options.MinRearrangements)
            .OrderBy(c => c.Members[0])
            .Select(c => new RearrangementChain(c.Members, c.Chromosomes,
                bridgeResults.Where(b => b.IsRetained && linked.Find(b.Left.Rearrangement) == c.Root).ToArray()))
            .ToArray();

        return new ChainFinderResult(
            chains,
            neighbors.Select(n => new NeighborBreakpointPair(
                n.First.Reference, n.Second.Reference, n.Distance, n.PValue, n.QValue, AreLinked(n.First, n.Second))).ToArray(),
            bridgeResults,
            complete);
    }

    /// <summary>
    /// Genes disrupted by a chain (Baca et al. 2013): genes that overlap one of its deletion bridges, or lie within 10 kb of one of its
    /// breakpoints that is not the end of a deletion bridge.
    /// </summary>
    /// <param name="chain">A chain of <see cref="FindRearrangementChains"/>.</param>
    /// <param name="rearrangements">The rearrangements passed to that method.</param>
    /// <param name="genes">Gene positions of the same assembly.</param>
    /// <param name="marginBp">Margin around a breakpoint (published value 10 kb).</param>
    /// <returns>The disrupted genes, in input order.</returns>
    /// <exception cref="ArgumentNullException">an argument is null.</exception>
    /// <exception cref="ArgumentException">a gene interval is invalid.</exception>
    /// <exception cref="ArgumentOutOfRangeException"><paramref name="marginBp"/> is negative, or the chain has an index outside the list.</exception>
    public static IReadOnlyList<GeneLocus> GetGenesDisruptedByChain(
        RearrangementChain chain, IReadOnlyList<SomaticRearrangement> rearrangements, IReadOnlyList<GeneLocus> genes, long marginBp = 10_000)
    {
        ArgumentNullException.ThrowIfNull(chain);
        ArgumentNullException.ThrowIfNull(rearrangements);
        ArgumentNullException.ThrowIfNull(genes);
        ArgumentOutOfRangeException.ThrowIfNegative(marginBp);

        var regions = chain.DeletionBridges.Select(b => (b.Chromosome, b.Start, b.End)).ToList();
        var bridged = chain.DeletionBridges.SelectMany(b => new[] { b.Left, b.Right }).ToHashSet();
        foreach (int index in chain.Rearrangements)
        {
            if (index < 0 || index >= rearrangements.Count)
            {
                throw new ArgumentOutOfRangeException(nameof(chain), index, "The chain refers to a rearrangement that is not in the list.");
            }

            var sv = rearrangements[index];
            foreach (var (end, chromosome, position) in new[] { (1, sv.Chromosome1, sv.Position1), (2, sv.Chromosome2, sv.Position2) })
            {
                if (!bridged.Contains(new BreakpointReference(index, end)))
                {
                    regions.Add((NormalizeChromosomeName(chromosome), position - marginBp, position + marginBp));
                }
            }
        }

        return genes.Where(gene =>
        {
            ValidateClosedInterval(gene.Chromosome, gene.Start, gene.End, nameof(genes));
            string chromosome = NormalizeChromosomeName(gene.Chromosome);
            return regions.Any(r => SameChromosome(r.Item1, chromosome) && gene.Start <= r.Item3 && gene.End >= r.Item2);
        }).ToArray();
    }

    /// <summary>A graph node. Nodes 2i and 2i + 1 are the two ends of rearrangement i.</summary>
    private readonly record struct ChainBreakpoint(int Node, BreakpointReference Reference, string Chromosome, long Position, char Strand);

    private sealed class NeighborPair(ChainBreakpoint first, ChainBreakpoint second, double pValue)
    {
        public ChainBreakpoint First { get; } = first;
        public ChainBreakpoint Second { get; } = second;
        public long Distance => Second.Position - First.Position;
        public double PValue { get; } = pValue;
        public double QValue { get; set; }
    }

    /// <summary>A candidate bridge over the profile segments [FirstSegment, EndSegment).</summary>
    private sealed class BridgeCandidate(ChainBreakpoint left, ChainBreakpoint right, double[] levels, int firstSegment, int endSegment, double boundaryDistance)
    {
        public ChainBreakpoint Left { get; } = left;
        public ChainBreakpoint Right { get; } = right;
        public double[] Levels { get; } = levels;
        public int FirstSegment { get; } = firstSegment;
        public int EndSegment { get; } = endSegment;
        public double BoundaryDistance { get; } = boundaryDistance;
        public bool IsUnique { get; set; }
        public bool IsSelected { get; set; }
    }

    private static void ValidateChainFinderOptions(ChainFinderOptions options, bool hasProfile)
    {
        if (!(options.FalseDiscoveryRate > 0.0 && options.FalseDiscoveryRate < 1.0) || !(options.FamilyWiseErrorRate > 0.0 && options.FamilyWiseErrorRate < 1.0))
        {
            throw new ArgumentOutOfRangeException(nameof(options), "FalseDiscoveryRate and FamilyWiseErrorRate must be in (0, 1).");
        }

        if (options.MaxNeighborDistanceBp < 0 || options.MaxBoundaryProbes < 0 || options.BoundaryToleranceBp < 0
            || options.DensityWindowBp < 1 || options.MinRearrangements < 2 || options.MaxSearchSteps < 1)
        {
            throw new ArgumentOutOfRangeException(
                nameof(options), "Distances and probe counts must be ≥ 0, DensityWindowBp and MaxSearchSteps ≥ 1, MinRearrangements ≥ 2.");
        }

        if (options.MaxDeletedLevel is { } level && double.IsNaN(level))
        {
            throw new ArgumentOutOfRangeException(nameof(options), "MaxDeletedLevel must be a number.");
        }

        if (hasProfile && options.ProbePositions is null && options.BoundaryToleranceBp is null)
        {
            throw new ArgumentException("A copy-number profile needs ProbePositions or BoundaryToleranceBp.", nameof(options));
        }
    }

    private static Dictionary<string, long> NormalizeChromosomeLengths(IReadOnlyDictionary<string, long>? lengths)
    {
        lengths ??= GRCh37Arms.ToDictionary(a => a.Chromosome, a => a.Length);
        if (lengths.Count == 0 || lengths.Values.Any(l => l <= 0))
        {
            throw new ArgumentOutOfRangeException(nameof(lengths), "ChromosomeLengths must hold positive lengths.");
        }

        var normalized = new Dictionary<string, long>(StringComparer.OrdinalIgnoreCase);
        foreach (var (name, length) in lengths)
        {
            normalized.Add(NormalizeChromosomeName(name), length);
        }

        return normalized;
    }

    private static ChainBreakpoint[] ToChainBreakpoints(IReadOnlyList<SomaticRearrangement> rearrangements, Dictionary<string, long> lengths)
    {
        var breakpoints = new List<ChainBreakpoint>(2 * rearrangements.Count);
        for (int i = 0; i < rearrangements.Count; i++)
        {
            var sv = rearrangements[i];
            _ = NormalizeRearrangement(sv, i); // validation only: the ends keep their input order here
            var ends = new[]
            {
                new ChainBreakpoint(2 * i, new BreakpointReference(i, 1), NormalizeChromosomeName(sv.Chromosome1), sv.Position1, sv.Strand1),
                new ChainBreakpoint((2 * i) + 1, new BreakpointReference(i, 2), NormalizeChromosomeName(sv.Chromosome2), sv.Position2, sv.Strand2)
            };
            if (!ends.All(e => lengths.ContainsKey(e.Chromosome)))
            {
                continue;
            }

            if (ends.Any(e => e.Position > lengths[e.Chromosome]))
            {
                throw new ArgumentException($"Rearrangement {i}: a position is beyond the end of its chromosome.", nameof(rearrangements));
            }

            breakpoints.AddRange(ends);
        }

        return breakpoints.ToArray();
    }

    /// <summary>
    /// μ_local = μ_global · ρ (EEP). μ_global = breakpoints of the tumour / genome length. ρ = number of cohort tumours with a
    /// breakpoint in the window, scaled so that μ_local has the average μ_global over the genome.
    /// </summary>
    private sealed class LocalBreakRate
    {
        private readonly double _globalRate;
        private readonly long _window;
        private readonly double _meanDensity;
        private readonly Dictionary<(string Chromosome, long Window), int>? _tumorsPerWindow;

        public LocalBreakRate(ChainBreakpoint[] tumor, ChainBreakpoint[][]? otherTumors, Dictionary<string, long> lengths, long window)
        {
            double genomeLength = lengths.Values.Sum(l => (double)l);
            _globalRate = tumor.Length / genomeLength;
            _window = window;
            if (otherTumors is null)
            {
                return;
            }

            _tumorsPerWindow = otherTumors.Append(tumor)
                .SelectMany(t => t.Select(Key).Distinct())
                .GroupBy(k => k).ToDictionary(g => g.Key, g => g.Count());
            _meanDensity = _tumorsPerWindow.Sum(w =>
                (double)w.Value * Math.Min(window, lengths[w.Key.Chromosome] - (w.Key.Window * window))) / genomeLength;
        }

        private (string Chromosome, long Window) Key(ChainBreakpoint b) => (b.Chromosome.ToUpperInvariant(), Math.Max(0, b.Position - 1) / _window);

        public double At(ChainBreakpoint breakpoint)
            => _tumorsPerWindow is null ? _globalRate : _globalRate * _tumorsPerWindow[Key(breakpoint)] / _meanDensity;
    }

    /// <summary>P = 1 − (1 − 2μ)^L (EEP) without loss of precision: ln(1+x) = 2·atanh(x/(2+x)), 1 − e^y = −tanh(y/2)·(1 + e^y).</summary>
    private static double IndependentAdjacencyPValue(double localRate, long distance)
    {
        if (distance == 0)
        {
            return 0.0;
        }

        if (2.0 * localRate >= 1.0)
        {
            return 1.0;
        }

        double logSurvival = distance * 2.0 * Math.Atanh(-localRate / (1.0 - localRate));
        return Math.Clamp(-Math.Tanh(logSurvival / 2.0) * (1.0 + Math.Exp(logSurvival)), 0.0, 1.0);
    }

    private static NeighborPair[] TestNeighborPairs(ChainBreakpoint[] breakpoints, LocalBreakRate rate, ChainFinderOptions options)
    {
        var ordered = breakpoints.OrderBy(b => ChromosomeSortKey(b.Chromosome)).ThenBy(b => b.Chromosome, StringComparer.OrdinalIgnoreCase)
            .ThenBy(b => b.Position).ThenBy(b => b.Node).ToArray();
        var pairs = ordered.Zip(ordered.Skip(1), (a, b) => (a, b))
            .Where(p => SameChromosome(p.a.Chromosome, p.b.Chromosome)
                && p.a.Reference.Rearrangement != p.b.Reference.Rearrangement
                && p.b.Position - p.a.Position <= options.MaxNeighborDistanceBp)
            .Select(p => new NeighborPair(p.a, p.b,
                IndependentAdjacencyPValue(Math.Max(rate.At(p.a), rate.At(p.b)), p.b.Position - p.a.Position)))
            .ToArray();
        double[] qValues = StatisticsHelper.BenjaminiHochbergAdjust(pairs.Select(p => p.PValue).ToArray());
        for (int i = 0; i < pairs.Length; i++)
        {
            pairs[i].QValue = qValues[i];
        }

        return pairs;
    }

    /// <summary>
    /// Candidate deletion bridges (EEP, "Assignment of Deletion Bridges"): a '+' breakpoint near a boundary where the level drops and
    /// a '-' breakpoint near a later boundary where it rises, from different rearrangements. The profile between the two
    /// boundaries must stay below the higher flank, otherwise it is not one deleted interval.
    /// </summary>
    private static BridgeCandidate[] FindBridgeCandidates(
        ChainBreakpoint[] breakpoints, IReadOnlyList<CopyNumberLevelSegment> profile, ChainFinderOptions options)
    {
        var candidates = new List<BridgeCandidate>();
        foreach (var (chromosome, segments) in GroupLevelSegments(profile))
        {
            var local = breakpoints.Where(b => SameChromosome(b.Chromosome, chromosome)).OrderBy(b => b.Position).ThenBy(b => b.Node).ToArray();
            long[]? probes = options.ProbePositions is null
                ? null
                : options.ProbePositions.Where(p => SameChromosome(NormalizeChromosomeName(p.Key), chromosome)).SelectMany(p => p.Value).Order().ToArray();
            double tolerance = probes is null ? options.BoundaryToleranceBp!.Value : options.MaxBoundaryProbes;
            double[] levels = segments.Select(s => s.Level).ToArray();

            var atBoundary = Enumerable.Range(0, segments.Length).Select(k => k == 0
                ? Array.Empty<(ChainBreakpoint Breakpoint, double Distance)>()
                : local.Where(b => b.Strand == (levels[k] < levels[k - 1] ? '+' : '-'))
                    .Select(b => (Breakpoint: b, Distance: BoundaryDistance(b.Position, segments[k - 1].End, segments[k].Start, probes)))
                    .Where(b => b.Distance <= tolerance).ToArray()).ToArray();

            for (int first = 1; first < segments.Length; first++)
            {
                if (levels[first] > levels[first - 1] || atBoundary[first].Length == 0)
                {
                    continue;
                }

                double highest = double.NegativeInfinity;
                for (int end = first + 1; end < segments.Length; end++)
                {
                    highest = Math.Max(highest, levels[end - 1]);
                    if (highest > options.MaxDeletedLevel)
                    {
                        break;
                    }

                    if (levels[end] > levels[end - 1] && highest < Math.Max(levels[first - 1], levels[end]))
                    {
                        candidates.AddRange(
                            from left in atBoundary[first]
                            from right in atBoundary[end]
                            where left.Breakpoint.Position < right.Breakpoint.Position
                                && left.Breakpoint.Reference.Rearrangement != right.Breakpoint.Reference.Rearrangement
                            select new BridgeCandidate(left.Breakpoint, right.Breakpoint, levels, first, end, left.Distance + right.Distance));
                    }
                }
            }
        }

        // Boundaries closer together than the tolerance can give the same breakpoint pair twice; the best-fitting pair of boundaries stays.
        return candidates.GroupBy(c => (c.Left.Node, c.Right.Node)).Select(g => g.MinBy(c => c.BoundaryDistance)!)
            .OrderBy(c => ChromosomeSortKey(c.Left.Chromosome)).ThenBy(c => c.Left.Chromosome, StringComparer.OrdinalIgnoreCase)
            .ThenBy(c => c.Left.Position).ThenBy(c => c.Right.Position).ThenBy(c => c.Left.Node).ThenBy(c => c.Right.Node).ToArray();
    }

    private static List<(string Chromosome, CopyNumberLevelSegment[] Segments)> GroupLevelSegments(IReadOnlyList<CopyNumberLevelSegment> profile)
    {
        var grouped = new List<(string Chromosome, CopyNumberLevelSegment[] Segments)>();
        foreach (var segment in profile)
        {
            ValidateClosedInterval(segment.Chromosome, segment.Start, segment.End, nameof(profile));
            if (double.IsNaN(segment.Level))
            {
                throw new ArgumentException($"Segment on '{segment.Chromosome}' has no level.", nameof(profile));
            }
        }

        foreach (var group in profile.GroupBy(s => NormalizeChromosomeName(s.Chromosome), StringComparer.OrdinalIgnoreCase))
        {
            var merged = new List<CopyNumberLevelSegment>();
            foreach (var segment in group.OrderBy(s => s.Start).ThenBy(s => s.End))
            {
                if (merged.Count > 0 && segment.Start < merged[^1].End)
                {
                    throw new ArgumentException($"Copy-number segments overlap on chromosome '{group.Key}'.", nameof(profile));
                }

                if (merged.Count > 0 && merged[^1].Level.Equals(segment.Level))
                {
                    merged[^1] = merged[^1] with { End = segment.End };
                }
                else
                {
                    merged.Add(segment);
                }
            }

            grouped.Add((group.Key, merged.ToArray()));
        }

        return grouped;
    }

    /// <summary>
    /// Distance of a breakpoint from the boundary between two segments (0 inside the gap between them): bp, or the number of probes
    /// that would change sides if the boundary were moved to the breakpoint.
    /// </summary>
    private static double BoundaryDistance(long position, long previousEnd, long nextStart, long[]? probes)
    {
        if (position >= previousEnd && position <= nextStart)
        {
            return 0;
        }

        // Probes in (position, previousEnd] or in [nextStart, position).
        var (after, upTo) = position < previousEnd ? (position, previousEnd) : (nextStart - 1, position - 1);
        return probes is null ? upTo - after : ProbesUpTo(probes, upTo) - ProbesUpTo(probes, after);
    }

    /// <summary>Number of sorted probes at or below a position.</summary>
    private static int ProbesUpTo(long[] probes, long position)
    {
        int low = 0;
        int high = probes.Length;
        while (low < high)
        {
            int middle = (low + high) / 2;
            if (probes[middle] <= position)
            {
                low = middle + 1;
            }
            else
            {
                high = middle;
            }
        }

        return low;
    }

    /// <summary>
    /// Two bridges are mutually permissible when they share no breakpoint and, if they overlap, the overlap lies consistently
    /// lower than the rest of both deletions (EEP, "Finalization of the Graph").
    /// </summary>
    private static bool ArePermissible(BridgeCandidate a, BridgeCandidate b)
    {
        if (a.Left.Node == b.Left.Node || a.Right.Node == b.Right.Node)
        {
            return false;
        }

        if (!SameChromosome(a.Left.Chromosome, b.Left.Chromosome))
        {
            return true;
        }

        int from = Math.Max(a.FirstSegment, b.FirstSegment);
        int to = Math.Min(a.EndSegment, b.EndSegment);
        if (from >= to)
        {
            return true;
        }

        int unionFrom = Math.Min(a.FirstSegment, b.FirstSegment);
        int unionTo = Math.Max(a.EndSegment, b.EndSegment);
        double highestInside = a.Levels[from..to].Max();
        return a.Levels[unionFrom..from].Concat(a.Levels[to..unionTo]).All(level => highestInside < level);
    }

    /// <summary>
    /// Selects bridges without a competitor, and among competing ones those that belong to every permissible combination with
    /// the most breakpoints. Bridges share no breakpoint, so that is the largest independent set of the conflict graph.
    /// Returns false when the step limit was reached.
    /// </summary>
    private static bool SelectBridges(BridgeCandidate[] bridges, int maxSteps)
    {
        var conflicts = bridges.Select(_ => new HashSet<int>()).ToArray();
        var groups = new DisjointSets(bridges.Length);
        for (int i = 0; i < bridges.Length; i++)
        {
            for (int j = i + 1; j < bridges.Length; j++)
            {
                if (!ArePermissible(bridges[i], bridges[j]))
                {
                    conflicts[i].Add(j);
                    conflicts[j].Add(i);
                    groups.Union(i, j);
                }
            }
        }

        bool complete = true;
        foreach (var group in Enumerable.Range(0, bridges.Length).GroupBy(groups.Find))
        {
            int[] members = group.ToArray();
            if (members.Length == 1)
            {
                bridges[members[0]].IsUnique = bridges[members[0]].IsSelected = true;
                continue;
            }

            int steps = maxSteps;
            int best = LargestPermissibleCombination(members, bridges, conflicts, 0, 0, ref steps);
            foreach (int member in members)
            {
                // The bridge is in every best combination when leaving it out makes the best one smaller.
                bool needed = LargestPermissibleCombination(
                    members.Where(m => m != member).ToArray(), bridges, conflicts, 0, best - 1, ref steps) < best;
                bridges[member].IsSelected = needed && steps > 0;
            }

            if (steps <= 0)
            {
                complete = false;
                foreach (int member in members)
                {
                    bridges[member].IsSelected = false;
                }
            }
        }

        return complete;
    }

    private static int LargestPermissibleCombination(
        int[] open, BridgeCandidate[] bridges, HashSet<int>[] conflicts, int chosen, int best, ref int steps)
    {
        best = Math.Max(best, chosen);
        if (open.Length == 0 || --steps <= 0)
        {
            return best;
        }

        int bound = Math.Min(open.Select(o => bridges[o].Left.Node).Distinct().Count(), open.Select(o => bridges[o].Right.Node).Distinct().Count());
        if (chosen + bound <= best)
        {
            return best;
        }

        // Branch on the most contested bridge; a bridge without an open competitor can always be taken.
        int pivot = open.MaxBy(o => open.Count(conflicts[o].Contains));
        int competitors = open.Count(conflicts[pivot].Contains);
        if (competitors == 0)
        {
            return Math.Max(best, chosen + open.Length);
        }

        best = LargestPermissibleCombination(
            open.Where(o => o != pivot && !conflicts[pivot].Contains(o)).ToArray(), bridges, conflicts, chosen + 1, best, ref steps);
        return LargestPermissibleCombination(open.Where(o => o != pivot).ToArray(), bridges, conflicts, chosen, best, ref steps);
    }

    /// <summary>
    /// Links rearrangements by the rejected neighbour pairs and by cycles (EEP, "Evaluation of Graph Cycles"). Breakpoints of a cycle
    /// are linked by its edges, so it is enough to decide for each edge between rearrangements that are not linked yet whether an
    /// accepted cycle passes through it.
    /// Returns false when a search reached the step limit.
    /// </summary>
    private static bool LinkByCycles(
        ChainBreakpoint[] breakpoints, NeighborPair[] neighbors, BridgeCandidate[] bridges, DisjointSets linked, ChainFinderOptions options)
    {
        var graph = new ChainGraph();
        for (int i = 0; i < breakpoints.Length; i += 2)
        {
            graph.AddEdge(breakpoints[i].Node, breakpoints[i + 1].Node, null);
        }

        // A bridge comes first: it explains the pair without a P value, so a parallel neighbour edge is not added.
        var open = new List<(ChainBreakpoint A, ChainBreakpoint B)>();
        foreach (var bridge in bridges.Where(b => b.IsSelected))
        {
            graph.AddEdge(bridge.Left.Node, bridge.Right.Node, null);
            open.Add((bridge.Left, bridge.Right));
        }

        foreach (var pair in neighbors.OrderBy(p => p.PValue))
        {
            bool added = graph.AddEdge(pair.First.Node, pair.Second.Node, pair.PValue);
            if (pair.QValue <= options.FalseDiscoveryRate)
            {
                linked.Union(pair.First.Reference.Rearrangement, pair.Second.Reference.Rearrangement);
            }
            else if (added)
            {
                open.Add((pair.First, pair.Second));
            }
        }

        bool complete = true;
        foreach (var (a, b) in open)
        {
            if (linked.Find(a.Reference.Rearrangement) != linked.Find(b.Reference.Rearrangement)
                && graph.HasDependentCycle(a.Node, b.Node, options, ref complete))
            {
                linked.Union(a.Reference.Rearrangement, b.Reference.Rearrangement);
            }
        }

        return complete;
    }

    /// <summary>
    /// Selected bridges outside a cycle combine the chains that they link. A bridge with an end outside every chain links nothing,
    /// because nothing shows that its breakpoints arose together.
    /// </summary>
    private static void LinkChainsByBridges(ChainBreakpoint[] breakpoints, BridgeCandidate[] bridges, DisjointSets linked, int minRearrangements)
    {
        var chainSize = breakpoints.Select(b => b.Reference.Rearrangement).Distinct().GroupBy(linked.Find).ToDictionary(g => g.Key, g => g.Count());
        bool InChain(ChainBreakpoint b) => chainSize[linked.Find(b.Reference.Rearrangement)] >= minRearrangements;
        foreach (var bridge in bridges.Where(b => b.IsSelected && InChain(b.Left) && InChain(b.Right)).ToArray())
        {
            linked.Union(bridge.Left.Reference.Rearrangement, bridge.Right.Reference.Rearrangement);
        }
    }

    /// <summary>The breakpoint graph: at most one edge per breakpoint pair; the edge value is P for neighbour edges, null otherwise.</summary>
    private sealed class ChainGraph
    {
        private readonly Dictionary<int, Dictionary<int, double?>> _edges = new();

        public bool AddEdge(int a, int b, double? pValue)
        {
            bool added = Edges(a).TryAdd(b, pValue);
            if (added)
            {
                Edges(b).Add(a, pValue);
            }

            return added;
        }

        /// <summary>
        /// True when a cycle passes through the edge a–b for which the independent model is rejected. The search over simple paths is
        /// exact: adding an edge never turns a cycle that fails into one that passes, so a failing partial path is cut.
        /// </summary>
        public bool HasDependentCycle(int a, int b, ChainFinderOptions options, ref bool complete)
        {
            double alpha = options.FamilyWiseErrorRate;
            double? own = _edges[a][b];
            bool Usable(int from, int to, double? p) => !(own * p > alpha) && !((from == a && to == b) || (from == b && to == a));

            // The path that uses the smallest P values decides most cases without a search.
            var direct = CheapestPath(a, b, Usable);
            if (direct is null)
            {
                return false;
            }

            var pValues = new List<double>();
            if (own is { } ownP)
            {
                pValues.Add(ownP);
            }

            if (IsIndependenceRejected(pValues.Concat(direct).ToList(), alpha))
            {
                return true;
            }

            int steps = options.MaxSearchSteps;
            var search = new PathSearch(b, Usable, LargestUnavoidablePValue(b, Usable), alpha);
            bool found = Extend(a, new HashSet<int> { a }, pValues, search, ref steps);
            complete &= found || steps > 0;
            return found;
        }

        private Dictionary<int, double?> Edges(int node)
        {
            if (!_edges.TryGetValue(node, out var edges))
            {
                _edges[node] = edges = new Dictionary<int, double?>();
            }

            return edges;
        }

        /// <param name="Target">End of the path.</param>
        /// <param name="Usable">Edges that may be part of the cycle.</param>
        /// <param name="Unavoidable">For each node, a P value that every path to the target reaches or exceeds.</param>
        /// <param name="Alpha">Family-wise error rate.</param>
        private sealed record PathSearch(int Target, Func<int, int, double?, bool> Usable, Dictionary<int, double> Unavoidable, double Alpha);

        private bool Extend(int node, HashSet<int> visited, List<double> pValues, PathSearch search, ref int steps)
        {
            foreach (var (next, p) in _edges[node].OrderBy(e => e.Value ?? 0.0).ThenBy(e => e.Key))
            {
                if (visited.Contains(next) || !search.Usable(node, next, p) || !search.Unavoidable.TryGetValue(next, out double unavoidable))
                {
                    continue;
                }

                if (--steps <= 0)
                {
                    return false;
                }

                int count = pValues.Count;
                if (p is { } value)
                {
                    pValues.Add(value);
                }

                visited.Add(next);
                if (IsIndependenceRejected(unavoidable > 0.0 ? pValues.Append(unavoidable).ToList() : pValues, search.Alpha)
                    && (next == search.Target || Extend(next, visited, pValues, search, ref steps)))
                {
                    return true;
                }

                visited.Remove(next);
                pValues.RemoveRange(count, pValues.Count - count);
            }

            return false;
        }

        /// <summary>
        /// For every node that reaches the target: the smallest possible value of the largest P on a path to it (bottleneck path).
        /// </summary>
        private Dictionary<int, double> LargestUnavoidablePValue(int target, Func<int, int, double?, bool> usable)
        {
            var result = new Dictionary<int, double>();
            var queue = new PriorityQueue<int, double>();
            queue.Enqueue(target, 0.0);
            while (queue.TryDequeue(out int node, out double largest))
            {
                if (!result.TryAdd(node, largest))
                {
                    continue;
                }

                foreach (var (next, p) in _edges[node])
                {
                    if (usable(node, next, p) && !result.ContainsKey(next))
                    {
                        queue.Enqueue(next, Math.Max(largest, p ?? 0.0));
                    }
                }
            }

            return result;
        }

        /// <summary>P values on the path with the smallest sum of P values, or null when there is no path.</summary>
        private List<double>? CheapestPath(int from, int to, Func<int, int, double?, bool> usable)
        {
            var best = new Dictionary<int, double> { [from] = 0.0 };
            var previous = new Dictionary<int, int>();
            var done = new HashSet<int>();
            var queue = new PriorityQueue<int, double>();
            queue.Enqueue(from, 0.0);
            while (queue.TryDequeue(out int node, out double cost))
            {
                if (!done.Add(node))
                {
                    continue;
                }

                if (node == to)
                {
                    var pValues = new List<double>();
                    for (int current = to; current != from; current = previous[current])
                    {
                        if (_edges[current][previous[current]] is { } p)
                        {
                            pValues.Add(p);
                        }
                    }

                    return pValues;
                }

                foreach (var (next, p) in _edges[node].Where(e => usable(node, e.Key, e.Value)))
                {
                    double total = cost + (p ?? 0.0);
                    if (!best.TryGetValue(next, out double known) || total < known)
                    {
                        best[next] = total;
                        previous[next] = node;
                        queue.Enqueue(next, total);
                    }
                }
            }

            return null;
        }
    }

    /// <summary>
    /// Independent model of a cycle: two independent events need two neighbour pairs of the cycle to have arisen by chance, so each
    /// scenario has the probability P_i·P_j. True when Holm's procedure rejects all m scenarios. With fewer than two neighbour pairs
    /// there is no such scenario.
    /// </summary>
    /// <remarks>
    /// Holm rejects every hypothesis exactly when the k-th largest p-value is at most α/k for each k. Products of at most α/m satisfy
    /// that at any rank, so only the larger ones are listed; a long cycle has up to 10^5 products and this runs for every search step.
    /// </remarks>
    private static bool IsIndependenceRejected(List<double> pValues, double familyWiseErrorRate)
    {
        if (pValues.Count < 2)
        {
            return true;
        }

        double[] descending = pValues.ToArray();
        Array.Sort(descending, (x, y) => y.CompareTo(x));
        if (descending[0] * descending[1] > familyWiseErrorRate)
        {
            return false;
        }

        double alwaysRejected = familyWiseErrorRate / (descending.Length * (descending.Length - 1.0) / 2.0);
        var products = new List<double>();
        for (int i = 0; i < descending.Length - 1; i++)
        {
            for (int j = i + 1; j < descending.Length && descending[i] * descending[j] > alwaysRejected; j++)
            {
                products.Add(descending[i] * descending[j]);
            }
        }

        products.Sort((x, y) => y.CompareTo(x));
        return !products.Where((product, index) => product * (index + 1) > familyWiseErrorRate).Any();
    }

    #endregion
}
