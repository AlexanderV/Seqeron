using Seqeron.Genomics.Infrastructure;

namespace Seqeron.Genomics.Oncology;

public static partial class OncologyAnalyzer
{
    #region Chromothripsis from SV + copy-number calls (ShatterSeek) and chromoplexy (gGnome), ONCO-SV-001

    // References: Cortés-Ciriano et al. (2020) Nat. Genet. 52:331–341, Supplementary Note sections 1.1–1.7 (called "SN" below);
    // github.com/parklab/ShatterSeek commit 3b3f4cd (GPL-3 / academic use; nothing of it is copied, the published method is
    // restated here); Korbel & Campbell (2013) Cell 152:1226–1236; Hadi et al. (2020) Cell 183:197–210 and
    // github.com/mskilab-org/gGnome (chromoplexy). Where the ShatterSeek code departs from the SN text the SN is followed;
    // see docs/algorithms/Oncology/Complex_Rearrangement_Classification.md §5.4.

    /// <summary>Smallest interleaved cluster that any published confidence criterion accepts (SN §1.2, criterion ii).</summary>
    private const int MinInterleavedSvsWithTranslocations = 3;
    private const int MinInterchromosomalSvs = 4;
    private const int MinAmplificationProneSarcomaSvs = 40;
    private const int MinInterchromosomalLinks = 2;
    private const int MinBreakpointsForExponentialTest = 6;
    private const double CanonicalTwoStateFraction = 0.6;
    private const double PolyploidPloidy = 2.5;
    private const int OverlapPaddingBp = 1;

    /// <summary>The four fragment-join types, from the strands of the two joined breakends (lower coordinate first).</summary>
    public enum FragmentJoinType
    {
        /// <summary>Deletion-like, +/− (tail joined to head).</summary>
        DeletionLike,

        /// <summary>Duplication-like, −/+.</summary>
        DuplicationLike,

        /// <summary>Head-to-head inversion, +/+.</summary>
        HeadToHeadInversion,

        /// <summary>Tail-to-tail inversion, −/−.</summary>
        TailToTailInversion
    }

    /// <summary>
    /// A somatic rearrangement (one DNA junction). Strand convention as in PCAWG / ShatterSeek: '+' means that the sequence
    /// to the left of the breakpoint is joined, '−' the sequence to the right; a deletion is +/− with the lower position first.
    /// </summary>
    /// <param name="Chromosome1">Chromosome of the first breakend ("chr" prefix optional).</param>
    /// <param name="Position1">Position of the first breakend.</param>
    /// <param name="Strand1">'+' or '-'.</param>
    /// <param name="Chromosome2">Chromosome of the second breakend.</param>
    /// <param name="Position2">Position of the second breakend.</param>
    /// <param name="Strand2">'+' or '-'.</param>
    /// <param name="JunctionCopyNumber">Junction copy number, when known (used only by <see cref="DetectChromoplexy"/> and <see cref="ClassifyAmplicons"/>).</param>
    public readonly record struct SomaticRearrangement(
        string Chromosome1, long Position1, char Strand1,
        string Chromosome2, long Position2, char Strand2,
        double? JunctionCopyNumber = null);

    /// <summary>A total copy-number segment.</summary>
    /// <param name="Chromosome">Chromosome ("chr" prefix optional).</param>
    /// <param name="Start">First position.</param>
    /// <param name="End">Last position (≥ <paramref name="Start"/>).</param>
    /// <param name="TotalCopyNumber">Integer total copy number (≥ 0).</param>
    /// <param name="MinorCopyNumber">Minor-allele copy number, when known (used only to report LOH).</param>
    public readonly record struct TotalCopyNumberSegment(
        string Chromosome, long Start, long End, int TotalCopyNumber, int? MinorCopyNumber = null);

    /// <summary>Counts of the four fragment-join types.</summary>
    /// <param name="DeletionLike">+/− joins.</param>
    /// <param name="DuplicationLike">−/+ joins.</param>
    /// <param name="HeadToHead">+/+ joins.</param>
    /// <param name="TailToTail">−/− joins.</param>
    public readonly record struct FragmentJoinCounts(int DeletionLike, int DuplicationLike, int HeadToHead, int TailToTail)
    {
        /// <summary>Total number of joins.</summary>
        public int Total => DeletionLike + DuplicationLike + HeadToHead + TailToTail;
    }

    /// <summary>When a canonical chromothripsis event happened relative to whole-genome doubling (SN §1.7).</summary>
    public enum ChromothripsisTiming
    {
        /// <summary>Not canonical, or the two copy-number states do not decide.</summary>
        NotDetermined,

        /// <summary>The copy number alternates between two states of {0, 1, 2, 3}.</summary>
        WithoutPolyploidization,

        /// <summary>The copy number alternates between states ≥ 3 (e.g. 3-4-3-4).</summary>
        AfterPolyploidization,

        /// <summary>Polyploid tumour whose copy number alternates between multiples of 2 (e.g. 2-4-2-4).</summary>
        BeforePolyploidization
    }

    /// <summary>
    /// Settings of <see cref="DetectChromothripsis"/>; the defaults are the published ones.
    /// </summary>
    public sealed record ChromothripsisOptions
    {
        /// <summary>FDR level of the three statistical tests ("the level of significance was set to q ≤ 0.2", SN §1.1).</summary>
        public double FalseDiscoveryRate { get; init; } = 0.2;

        /// <summary>Margin around a region within which an interchromosomal SV links it to another region (SN §1.6: ±10 kb).</summary>
        public long LinkMarginBp { get; init; } = 10_000;

        /// <summary>
        /// Mappable length per chromosome, for the chromosomal enrichment test. Default: <see cref="MappableChromosomeLengthsHg19"/>.
        /// </summary>
        public IReadOnlyDictionary<string, long> MappableChromosomeLengths { get; init; } = MappableChromosomeLengthsHg19;

        /// <summary>Chromosomes of the length table that are not analysed (SN §1.1 excludes chromosome Y).</summary>
        public IReadOnlyCollection<string> ExcludedChromosomes { get; init; } = new[] { "Y", "M", "MT" };

        /// <summary>
        /// Set for Bone-Osteosarc, SoftTissue-Leiomyo and SoftTissue-Liposarc tumours, for which ≥ 40 SVs plus the fragment joins
        /// test are also high confidence (SN §1.2).
        /// </summary>
        public bool IsAmplificationProneSarcoma { get; init; }

        /// <summary>Tumour ploidy, when known; ≥ 2.5 is treated as polyploid for <see cref="ChromothripsisTiming"/>.</summary>
        public double? TumorPloidy { get; init; }
    }

    /// <summary>
    /// A chromothripsis candidate region: the largest cluster of interleaved intrachromosomal SVs of a chromosome (clusters
    /// that share the largest size are taken together, as in ShatterSeek), with the published statistics.
    /// </summary>
    public sealed record ChromothripsisRegion
    {
        /// <summary>Chromosome, without a "chr" prefix.</summary>
        public required string Chromosome { get; init; }

        /// <summary>Lowest breakpoint of the cluster.</summary>
        public required long Start { get; init; }

        /// <summary>Highest breakpoint of the cluster.</summary>
        public required long End { get; init; }

        /// <summary>Input indices of the interleaved intrachromosomal SVs of the cluster.</summary>
        public required IReadOnlyList<int> InterleavedSvs { get; init; }

        /// <summary>Input indices of the interchromosomal SVs with a breakend inside the region.</summary>
        public required IReadOnlyList<int> InterchromosomalSvs { get; init; }

        /// <summary>Fragment joins of both SV lists.</summary>
        public required FragmentJoinCounts FragmentJoins { get; init; }

        /// <summary>Copy-number segments of the region, adjacent segments of equal copy number merged.</summary>
        public required int CopyNumberSegmentCount { get; init; }

        /// <summary>Longest run of contiguous segments that alternate between two copy-number states.</summary>
        public required int LongestTwoStateOscillation { get; init; }

        /// <summary>Longest run in which segments two apart differ by at most one copy (oscillation over 2–3 states).</summary>
        public required int LongestThreeStateOscillation { get; init; }

        /// <summary>
        /// Number of alternating LOH / heterozygous blocks in the region (1 = no interspersion; Korbel &amp; Campbell criterion C);
        /// null when a segment has no minor copy number. Homozygous deletions are skipped. Reported only, as in the SN.
        /// </summary>
        public required int? AlternatingLohBlocks { get; init; }

        /// <summary>Fragment joins test: χ² goodness of fit to equal proportions. A high value supports chromothripsis.</summary>
        public required double FragmentJoinsPValue { get; init; }

        /// <summary>Chromosomal enrichment test: two-sided binomial test of the SVs that touch the chromosome.</summary>
        public required double ChromosomalEnrichmentPValue { get; init; }

        /// <summary>True when the chromosome has more SVs than its mappable length predicts.</summary>
        public required bool HasMoreSvsThanExpected { get; init; }

        /// <summary>
        /// Exponential distribution of breakpoints test on the distances between the breakpoints of the region
        /// (NaN with fewer than 6 breakpoints).
        /// </summary>
        public required double ExponentialPValue { get; init; }

        /// <summary>The same test on all breakpoints of the chromosome (reported only).</summary>
        public required double ChromosomeExponentialPValue { get; init; }

        /// <summary>FDR-adjusted <see cref="FragmentJoinsPValue"/> (NaN when the cluster has fewer than 3 SVs).</summary>
        public double FragmentJoinsQValue { get; init; } = double.NaN;

        /// <summary>FDR-adjusted <see cref="ChromosomalEnrichmentPValue"/>.</summary>
        public double ChromosomalEnrichmentQValue { get; init; } = double.NaN;

        /// <summary>FDR-adjusted <see cref="ExponentialPValue"/>.</summary>
        public double ExponentialQValue { get; init; } = double.NaN;

        /// <summary>Confidence of the chromothripsis call; <see cref="ChromothripsisConfidence.None"/> = not called.</summary>
        public ChromothripsisConfidence Confidence { get; init; }

        /// <summary>Called, and at least 60 % of the segments alternate between two states (SN §1.7).</summary>
        public bool IsCanonical { get; init; }

        /// <summary>Timing relative to whole-genome doubling, for canonical regions.</summary>
        public ChromothripsisTiming Timing { get; init; }

        /// <summary>Indices (in the result list) of the regions joined to this one by at least two interchromosomal SVs.</summary>
        public IReadOnlyList<int> LinkedRegions { get; init; } = Array.Empty<int>();

        /// <summary>
        /// Zero-based event number of a called region; called regions linked directly or transitively share it (SN §1.6).
        /// Null when the region is not called.
        /// </summary>
        public int? EventId { get; init; }
    }

    /// <summary>
    /// Mappable bases per chromosome of GRCh37/hg19 (the values used by the ShatterSeek chromosomal enrichment test).
    /// </summary>
    public static IReadOnlyDictionary<string, long> MappableChromosomeLengthsHg19 { get; } = new Dictionary<string, long>
    {
        ["1"] = 210181862, ["2"] = 224660708, ["3"] = 187465956, ["4"] = 179129184, ["5"] = 167768195, ["6"] = 160577989,
        ["7"] = 143711463, ["8"] = 136131726, ["9"] = 104708675, ["10"] = 122905892, ["11"] = 124433325, ["12"] = 125310633,
        ["13"] = 92114785, ["14"] = 84108694, ["15"] = 74186238, ["16"] = 71535725, ["17"] = 72385469, ["18"] = 71690944,
        ["19"] = 52661694, ["20"] = 57560546, ["21"] = 32742137, ["22"] = 31761384, ["X"] = 134942091, ["Y"] = 12028558,
        ["M"] = 10796
    };

    /// <summary>Chromosome lengths of GRCh38/hg38 (ShatterSeek uses the full lengths for this assembly).</summary>
    public static IReadOnlyDictionary<string, long> ChromosomeLengthsHg38 { get; } = new Dictionary<string, long>
    {
        ["1"] = 248956422, ["2"] = 242193529, ["3"] = 198295559, ["4"] = 190214555, ["5"] = 181538259, ["6"] = 170805979,
        ["7"] = 159345973, ["8"] = 145138636, ["9"] = 138394717, ["10"] = 133797422, ["11"] = 135086622, ["12"] = 133275309,
        ["13"] = 114364328, ["14"] = 107043718, ["15"] = 101991189, ["16"] = 90338345, ["17"] = 83257441, ["18"] = 80373285,
        ["19"] = 58617616, ["20"] = 64444167, ["21"] = 46709983, ["22"] = 50818468, ["X"] = 156040895, ["Y"] = 57227415,
        ["M"] = 16569
    };

    /// <summary>Fragment-join type of a rearrangement (intrachromosomal ends are ordered by position first).</summary>
    /// <exception cref="ArgumentException">a chromosome name is empty, a position is negative or a strand is not '+' / '-'.</exception>
    public static FragmentJoinType ClassifyFragmentJoin(SomaticRearrangement rearrangement)
        => JoinType(NormalizeRearrangement(rearrangement, 0));

    /// <summary>
    /// Detects chromothripsis from somatic SV and copy-number calls with the published ShatterSeek method (Cortés-Ciriano et al.
    /// 2020, Supplementary Note 1). Per chromosome, SVs whose spans overlap without nesting are connected; the largest connected
    /// component (or components, when tied) is the candidate region. Three tests are FDR-corrected over the candidates with at least three interleaved SVs:
    /// fragment joins (equal proportions of the four join types), chromosomal enrichment (binomial, by mappable length) and
    /// exponential distribution of breakpoints (Kolmogorov–Smirnov on inter-breakpoint distances).
    /// <para>High confidence: (i) ≥ 6 interleaved SVs, ≥ 7 contiguous segments oscillating between two copy-number states, the
    /// fragment joins test, and the enrichment or the exponential test; or (ii) ≥ 3 interleaved and ≥ 4 interchromosomal SVs,
    /// ≥ 7 segments and the fragment joins test. Low confidence: (i) with 4–6 segments.</para>
    /// </summary>
    /// <remarks>
    /// The authors reviewed every call visually and removed 8.5 % of the high-confidence ones (SN §1.3); the calls returned here are not reviewed.
    /// SVs with a breakend on a chromosome that is not analysed are ignored.
    /// </remarks>
    /// <param name="rearrangements">Somatic SV calls of one tumour.</param>
    /// <param name="segments">Total copy-number segments of the same tumour (any order, not overlapping).</param>
    /// <param name="options">Settings; null for the published defaults (hg19).</param>
    /// <returns>One candidate region per chromosome with an intrachromosomal SV, in chromosome order; those with a confidence other than None are the calls.</returns>
    /// <exception cref="ArgumentNullException">a list is null.</exception>
    /// <exception cref="ArgumentException">an SV or a segment is invalid, or segments overlap.</exception>
    /// <exception cref="ArgumentOutOfRangeException">an option is outside its range.</exception>
    public static IReadOnlyList<ChromothripsisRegion> DetectChromothripsis(
        IReadOnlyList<SomaticRearrangement> rearrangements,
        IReadOnlyList<TotalCopyNumberSegment> segments,
        ChromothripsisOptions? options = null)
    {
        ArgumentNullException.ThrowIfNull(rearrangements);
        ArgumentNullException.ThrowIfNull(segments);
        options ??= new ChromothripsisOptions();
        var lengths = ValidateChromothripsisOptions(options);
        var excluded = options.ExcludedChromosomes.Select(NormalizeChromosomeName).ToHashSet(StringComparer.OrdinalIgnoreCase);
        string[] analysed = lengths.Keys.Where(c => !excluded.Contains(c)).OrderBy(ChromosomeSortKey).ThenBy(c => c, StringComparer.OrdinalIgnoreCase).ToArray();
        var analysedSet = analysed.ToHashSet(StringComparer.OrdinalIgnoreCase);

        IndexedRearrangement[] svs = rearrangements.Select(NormalizeRearrangement)
            .Where(s => analysedSet.Contains(s.Sv.Chromosome1) && analysedSet.Contains(s.Sv.Chromosome2)).ToArray();
        var segmentsByChromosome = GroupCopyNumberSegments(segments);
        double totalLength = lengths.Values.Sum(l => (double)l);

        var regions = new List<ChromothripsisRegion>();
        foreach (string chromosome in analysed)
        {
            var cluster = LargestInterleavedCluster(svs.Where(s => s.IsIntrachromosomal && SameChromosome(s.Sv.Chromosome1, chromosome)).ToArray());
            if (cluster.Count == 0)
            {
                continue;
            }

            var touching = svs.Where(s => SameChromosome(s.Sv.Chromosome1, chromosome) || SameChromosome(s.Sv.Chromosome2, chromosome)).ToArray();
            double probability = lengths[chromosome] / totalLength;
            double enrichment = StatisticsHelper.BinomialTestTwoSidedPValue(touching.Length, svs.Length, probability);
            double chromosomeExponential = ExponentialBreakpointPValue(BreakpointsWithin(touching, chromosome, 0, long.MaxValue));
            var chromosomeSegments = segmentsByChromosome.GetValueOrDefault(chromosome, Array.Empty<TotalCopyNumberSegment>());

            regions.Add(DescribeCandidateRegion(chromosome, cluster, touching, chromosomeSegments) with
            {
                ChromosomalEnrichmentPValue = enrichment,
                HasMoreSvsThanExpected = touching.Length > svs.Length * probability,
                ChromosomeExponentialPValue = chromosomeExponential
            });
        }

        CallChromothripsisRegions(regions, segmentsByChromosome, options);
        LinkChromothripsisRegions(regions, svs, options.LinkMarginBp);
        return regions;
    }

    private readonly record struct IndexedRearrangement(int Index, SomaticRearrangement Sv)
    {
        public bool IsIntrachromosomal => SameChromosome(Sv.Chromosome1, Sv.Chromosome2);
    }

    private static bool SameChromosome(string a, string b) => string.Equals(a, b, StringComparison.OrdinalIgnoreCase);

    /// <summary>Genome order: numbered chromosomes, then X, Y, M, then any other name.</summary>
    private static int ChromosomeSortKey(string chromosome)
        => int.TryParse(chromosome, out int number) ? number : chromosome.ToUpperInvariant() switch
        {
            "X" => int.MaxValue - 3,
            "Y" => int.MaxValue - 2,
            "M" or "MT" => int.MaxValue - 1,
            _ => int.MaxValue
        };

    /// <summary>Validates an SV, strips "chr" and orders its ends in genome order, each strand staying with its breakend.</summary>
    private static IndexedRearrangement NormalizeRearrangement(SomaticRearrangement sv, int index)
    {
        if (string.IsNullOrWhiteSpace(sv.Chromosome1) || string.IsNullOrWhiteSpace(sv.Chromosome2))
        {
            throw new ArgumentException($"Rearrangement {index}: chromosome names must be non-empty.", nameof(sv));
        }

        if (sv.Position1 < 0 || sv.Position2 < 0)
        {
            throw new ArgumentException($"Rearrangement {index}: positions must be non-negative.", nameof(sv));
        }

        if (sv.Strand1 is not ('+' or '-') || sv.Strand2 is not ('+' or '-'))
        {
            throw new ArgumentException($"Rearrangement {index}: strands must be '+' or '-'.", nameof(sv));
        }

        string first = NormalizeChromosomeName(sv.Chromosome1);
        string second = NormalizeChromosomeName(sv.Chromosome2);
        bool swap;
        if (SameChromosome(first, second))
        {
            // Joining both sides of one base repeats that base: a one-base duplication (−/+), whatever the input order.
            swap = sv.Position1 > sv.Position2 || (sv.Position1 == sv.Position2 && sv.Strand1 == '+' && sv.Strand2 == '-');
        }
        else
        {
            int order = ChromosomeSortKey(first).CompareTo(ChromosomeSortKey(second));
            swap = (order != 0 ? order : string.Compare(first, second, StringComparison.OrdinalIgnoreCase)) > 0;
        }

        return new IndexedRearrangement(index, swap
            ? sv with
            {
                Chromosome1 = second, Position1 = sv.Position2, Strand1 = sv.Strand2,
                Chromosome2 = first, Position2 = sv.Position1, Strand2 = sv.Strand1
            }
            : sv with { Chromosome1 = first, Chromosome2 = second });
    }

    private static FragmentJoinType JoinType(IndexedRearrangement sv) => (sv.Sv.Strand1, sv.Sv.Strand2) switch
    {
        ('+', '-') => FragmentJoinType.DeletionLike,
        ('-', '+') => FragmentJoinType.DuplicationLike,
        ('+', '+') => FragmentJoinType.HeadToHeadInversion,
        _ => FragmentJoinType.TailToTailInversion
    };

    private static Dictionary<string, long> ValidateChromothripsisOptions(ChromothripsisOptions options)
    {
        if (!(options.FalseDiscoveryRate > 0.0 && options.FalseDiscoveryRate < 1.0))
        {
            throw new ArgumentOutOfRangeException(nameof(options), options.FalseDiscoveryRate, "FalseDiscoveryRate must be in (0, 1).");
        }

        ArgumentOutOfRangeException.ThrowIfNegative(options.LinkMarginBp);
        if (options.TumorPloidy is { } ploidy && !(ploidy > 0.0 && double.IsFinite(ploidy)))
        {
            throw new ArgumentOutOfRangeException(nameof(options), ploidy, "TumorPloidy must be positive and finite.");
        }

        ArgumentNullException.ThrowIfNull(options.MappableChromosomeLengths);
        ArgumentNullException.ThrowIfNull(options.ExcludedChromosomes);
        if (options.MappableChromosomeLengths.Count == 0 || options.MappableChromosomeLengths.Values.Any(l => l <= 0))
        {
            throw new ArgumentOutOfRangeException(nameof(options), "MappableChromosomeLengths must hold positive lengths.");
        }

        var lengths = new Dictionary<string, long>(StringComparer.OrdinalIgnoreCase);
        foreach (var (name, length) in options.MappableChromosomeLengths)
        {
            lengths.Add(NormalizeChromosomeName(name), length);
        }

        return lengths;
    }

    private static Dictionary<string, TotalCopyNumberSegment[]> GroupCopyNumberSegments(IReadOnlyList<TotalCopyNumberSegment> segments)
    {
        foreach (var segment in segments)
        {
            ValidateClosedInterval(segment.Chromosome, segment.Start, segment.End, nameof(segments));
            if (segment.TotalCopyNumber < 0 || segment.MinorCopyNumber is { } minor && (minor < 0 || 2 * (long)minor > segment.TotalCopyNumber))
            {
                throw new ArgumentException(
                    $"Segment on '{segment.Chromosome}' needs a total copy number ≥ 0 and a minor copy number in [0, total/2].", nameof(segments));
            }
        }

        var grouped = segments.GroupBy(s => NormalizeChromosomeName(s.Chromosome), StringComparer.OrdinalIgnoreCase)
            .ToDictionary(g => g.Key, g => g.OrderBy(s => s.Start).ThenBy(s => s.End).ToArray(), StringComparer.OrdinalIgnoreCase);
        foreach (var (chromosome, ordered) in grouped)
        {
            for (int i = 1; i < ordered.Length; i++)
            {
                if (ordered[i].Start < ordered[i - 1].End)
                {
                    throw new ArgumentException($"Copy-number segments overlap on chromosome '{chromosome}'.", nameof(segments));
                }
            }
        }

        return grouped;
    }

    /// <summary>
    /// Connected components of the graph that joins two intrachromosomal SVs when their spans overlap and neither contains the
    /// other; returns the SVs of the largest one, or of all that share the largest size (as ShatterSeek does; the published call of
    /// chromosome 3 of tumour DO17373 depends on it). Spans are padded by 1 bp on each side for the overlap,
    /// as in ShatterSeek; spans with a common end are nested.
    /// </summary>
    private static List<IndexedRearrangement> LargestInterleavedCluster(IndexedRearrangement[] svs)
    {
        var ordered = svs.OrderBy(s => s.Sv.Position1).ThenBy(s => s.Sv.Position2).ToArray();
        var sets = new DisjointSets(ordered.Length);
        for (int i = 0; i < ordered.Length; i++)
        {
            var a = ordered[i].Sv;
            for (int j = i + 1; j < ordered.Length && ordered[j].Sv.Position1 - OverlapPaddingBp <= a.Position2 + OverlapPaddingBp; j++)
            {
                var b = ordered[j].Sv;
                if (a.Position1 < b.Position1 && a.Position2 < b.Position2)
                {
                    sets.Union(i, j);
                }
            }
        }

        var clusters = Enumerable.Range(0, ordered.Length).GroupBy(sets.Find)
            .Select(g => g.Select(i => ordered[i]).ToList()).ToList();
        int largest = clusters.Count == 0 ? 0 : clusters.Max(c => c.Count);
        return clusters.Where(c => c.Count == largest).SelectMany(c => c).ToList();
    }

    private sealed class DisjointSets
    {
        private readonly int[] _parent;

        public DisjointSets(int count) => _parent = Enumerable.Range(0, count).ToArray();

        public int Find(int item)
        {
            while (_parent[item] != item)
            {
                _parent[item] = _parent[_parent[item]];
                item = _parent[item];
            }

            return item;
        }

        public void Union(int a, int b) => _parent[Find(b)] = Find(a);
    }

    private static ChromothripsisRegion DescribeCandidateRegion(
        string chromosome, List<IndexedRearrangement> cluster, IndexedRearrangement[] touching, TotalCopyNumberSegment[] chromosomeSegments)
    {
        long start = cluster.Min(s => s.Sv.Position1);
        long end = cluster.Max(s => s.Sv.Position2);
        var inter = touching.Where(s => !s.IsIntrachromosomal && HasBreakendWithin(s.Sv, chromosome, start, end)).ToArray();
        var regionSvs = cluster.Concat(inter).ToArray();
        FragmentJoinCounts joins = CountFragmentJoins(regionSvs);
        var segments = SegmentsOfRegion(chromosomeSegments, start, end);
        int[] states = MergedCopyNumbers(segments.Select(s => s.TotalCopyNumber).ToArray());

        return new ChromothripsisRegion
        {
            Chromosome = chromosome,
            Start = start,
            End = end,
            InterleavedSvs = cluster.Select(s => s.Index).Order().ToArray(),
            InterchromosomalSvs = inter.Select(s => s.Index).ToArray(),
            FragmentJoins = joins,
            CopyNumberSegmentCount = states.Length,
            LongestTwoStateOscillation = LongestOscillation(states, 0).Length,
            LongestThreeStateOscillation = LongestOscillation(states, 1).Length,
            AlternatingLohBlocks = CountAlternatingLohBlocks(segments),
            FragmentJoinsPValue = StatisticsHelper.ChiSquareUniformPValue(
                new long[] { joins.DeletionLike, joins.DuplicationLike, joins.HeadToHead, joins.TailToTail }),
            ExponentialPValue = ExponentialBreakpointPValue(BreakpointsWithin(regionSvs, chromosome, start, end)),
            ChromosomalEnrichmentPValue = double.NaN,
            HasMoreSvsThanExpected = false,
            ChromosomeExponentialPValue = double.NaN
        };
    }

    private static FragmentJoinCounts CountFragmentJoins(IndexedRearrangement[] svs)
    {
        var counts = svs.GroupBy(JoinType).ToDictionary(g => g.Key, g => g.Count());
        return new FragmentJoinCounts(
            counts.GetValueOrDefault(FragmentJoinType.DeletionLike),
            counts.GetValueOrDefault(FragmentJoinType.DuplicationLike),
            counts.GetValueOrDefault(FragmentJoinType.HeadToHeadInversion),
            counts.GetValueOrDefault(FragmentJoinType.TailToTailInversion));
    }

    private static bool HasBreakendWithin(SomaticRearrangement sv, string chromosome, long start, long end)
        => IsWithin(sv.Chromosome1, sv.Position1, chromosome, start, end) || IsWithin(sv.Chromosome2, sv.Position2, chromosome, start, end);

    private static bool IsWithin(string svChromosome, long position, string chromosome, long start, long end)
        => SameChromosome(svChromosome, chromosome) && position >= start && position <= end;

    private static double[] BreakpointsWithin(IndexedRearrangement[] svs, string chromosome, long start, long end)
        => svs.SelectMany(s => new[] { (s.Sv.Chromosome1, Position: s.Sv.Position1), (s.Sv.Chromosome2, Position: s.Sv.Position2) })
            .Where(b => IsWithin(b.Item1, b.Position, chromosome, start, end))
            .Select(b => (double)b.Position).Order().ToArray();

    /// <summary>
    /// Kolmogorov–Smirnov p-value of the distances between consecutive sorted breakpoints against the exponential distribution
    /// with the same mean; NaN with fewer than six breakpoints or when all coincide.
    /// </summary>
    private static double ExponentialBreakpointPValue(double[] sortedBreakpoints)
        => sortedBreakpoints.Length < MinBreakpointsForExponentialTest ? double.NaN : ExponentialGapPValue(Gaps(sortedBreakpoints));

    private static double[] Gaps(double[] sortedPositions)
        => sortedPositions.Skip(1).Zip(sortedPositions, (next, previous) => next - previous).ToArray();

    private static double ExponentialGapPValue(double[] gaps)
    {
        double mean = gaps.Average();
        return mean > 0.0 ? StatisticsHelper.KolmogorovSmirnovExponentialPValue(gaps, 1.0 / mean) : double.NaN;
    }

    /// <summary>
    /// The segments from the last one that starts at or before the region to the first one that ends at or after it
    /// (or the outermost segments when the profile does not reach that far), as in ShatterSeek.
    /// </summary>
    private static TotalCopyNumberSegment[] SegmentsOfRegion(TotalCopyNumberSegment[] segments, long start, long end)
    {
        int first = Math.Max(0, Array.FindLastIndex(segments, s => s.Start <= start));
        int last = Array.FindIndex(segments, s => s.End >= end);
        if (last < 0)
        {
            last = segments.Length - 1;
        }

        return last < first ? Array.Empty<TotalCopyNumberSegment>() : segments[first..(last + 1)];
    }

    /// <summary>Copy numbers with adjacent equal values merged (the ShatterSeek input requirement).</summary>
    private static int[] MergedCopyNumbers(IReadOnlyList<int> copyNumbers)
        => copyNumbers.Where((cn, i) => i == 0 || cn != copyNumbers[i - 1]).ToArray();

    /// <summary>
    /// Longest stretch of a merged copy-number profile in which every segment is within <paramref name="tolerance"/> copies of
    /// the segment two before it. Tolerance 0 is oscillation between two states, 1 the ShatterSeek "3 states" count. A profile
    /// without any change has no oscillation (length 0).
    /// </summary>
    private static (int Start, int Length) LongestOscillation(int[] mergedCopyNumbers, int tolerance)
    {
        if (mergedCopyNumbers.Length < 2)
        {
            return (0, 0);
        }

        var best = (Start: 0, Length: 2);
        int start = 0;
        for (int i = 2; i < mergedCopyNumbers.Length; i++)
        {
            if (Math.Abs((long)mergedCopyNumbers[i] - mergedCopyNumbers[i - 2]) > tolerance)
            {
                start = i - 1;
            }

            if (i - start + 1 > best.Length)
            {
                best = (start, i - start + 1);
            }
        }

        return best;
    }

    private static int? CountAlternatingLohBlocks(TotalCopyNumberSegment[] segments)
    {
        if (segments.Length == 0 || segments.Any(s => s.MinorCopyNumber is null))
        {
            return null;
        }

        return MergedCopyNumbers(segments.Where(s => s.TotalCopyNumber > 0)
            .Select(s => IsLohSegment(new AlleleSpecificSegment(
                s.Chromosome, s.Start, s.End, s.TotalCopyNumber - s.MinorCopyNumber!.Value, s.MinorCopyNumber.Value)) ? 1 : 0).ToArray()).Length;
    }

    /// <summary>Confidence tier of a number of contiguous segments oscillating between two states (SN §1.2).</summary>
    private static ChromothripsisConfidence OscillationConfidence(int oscillatingSegments) => oscillatingSegments switch
    {
        >= HighConfidenceOscillatingSegments => ChromothripsisConfidence.High,
        >= LowConfidenceOscillatingSegments => ChromothripsisConfidence.Low,
        _ => ChromothripsisConfidence.None
    };

    private static void CallChromothripsisRegions(
        List<ChromothripsisRegion> regions, Dictionary<string, TotalCopyNumberSegment[]> segmentsByChromosome, ChromothripsisOptions options)
    {
        double[] Adjust(Func<ChromothripsisRegion, double> pValue) => StatisticsHelper.BenjaminiHochbergAdjust(
            regions.Select(r => r.InterleavedSvs.Count >= MinInterleavedSvsWithTranslocations ? pValue(r) : double.NaN).ToArray(), ignoreNaN: true);

        double[] joinsQ = Adjust(r => r.FragmentJoinsPValue);
        double[] enrichmentQ = Adjust(r => r.ChromosomalEnrichmentPValue);
        double[] exponentialQ = Adjust(r => r.ExponentialPValue);

        for (int i = 0; i < regions.Count; i++)
        {
            var region = regions[i];
            bool joinsPass = joinsQ[i] > options.FalseDiscoveryRate;
            bool breakpointsPass = (enrichmentQ[i] <= options.FalseDiscoveryRate && region.HasMoreSvsThanExpected)
                || exponentialQ[i] <= options.FalseDiscoveryRate;
            ChromothripsisConfidence confidence = CallConfidence(region, joinsPass, breakpointsPass, options.IsAmplificationProneSarcoma);
            bool canonical = confidence != ChromothripsisConfidence.None
                && OscillationConfidence(region.LongestTwoStateOscillation) != ChromothripsisConfidence.None
                && region.LongestTwoStateOscillation >= CanonicalTwoStateFraction * region.CopyNumberSegmentCount;

            regions[i] = region with
            {
                FragmentJoinsQValue = joinsQ[i],
                ChromosomalEnrichmentQValue = enrichmentQ[i],
                ExponentialQValue = exponentialQ[i],
                Confidence = confidence,
                IsCanonical = canonical,
                Timing = canonical
                    ? InferChromothripsisTiming(
                        SegmentsOfRegion(segmentsByChromosome[region.Chromosome], region.Start, region.End), options.TumorPloidy)
                    : ChromothripsisTiming.NotDetermined
            };
        }
    }

    private static ChromothripsisConfidence CallConfidence(
        ChromothripsisRegion region, bool joinsPass, bool breakpointsPass, bool amplificationProneSarcoma)
    {
        if (!joinsPass)
        {
            return ChromothripsisConfidence.None;
        }

        int interleaved = region.InterleavedSvs.Count;
        int inter = region.InterchromosomalSvs.Count;
        if (amplificationProneSarcoma && interleaved + inter >= MinAmplificationProneSarcomaSvs)
        {
            return ChromothripsisConfidence.High;
        }

        ChromothripsisConfidence oscillation = OscillationConfidence(region.LongestTwoStateOscillation);
        if (interleaved >= MinChromothripsisSvBurden && breakpointsPass)
        {
            return oscillation;
        }

        return interleaved >= MinInterleavedSvsWithTranslocations && inter >= MinInterchromosomalSvs
            && oscillation == ChromothripsisConfidence.High
            ? ChromothripsisConfidence.High
            : ChromothripsisConfidence.None;
    }

    /// <summary>
    /// SN §1.7. In a polyploid tumour two even states precede the doubling; two states ≥ 3 follow it; a pair that satisfies both
    /// rules (4-6) is not decided. Otherwise two states of {0, 1, 2, 3} mean no polyploidization.
    /// </summary>
    private static ChromothripsisTiming InferChromothripsisTiming(TotalCopyNumberSegment[] segments, double? ploidy)
    {
        int[] states = MergedCopyNumbers(segments.Select(s => s.TotalCopyNumber).ToArray());
        int start = LongestOscillation(states, 0).Start;
        int low = Math.Min(states[start], states[start + 1]);
        int high = Math.Max(states[start], states[start + 1]);
        bool doubledStates = ploidy >= PolyploidPloidy && int.IsEvenInteger(low) && int.IsEvenInteger(high);
        bool lateStates = low >= 3;
        if (doubledStates)
        {
            return lateStates ? ChromothripsisTiming.NotDetermined : ChromothripsisTiming.BeforePolyploidization;
        }

        if (lateStates)
        {
            return ChromothripsisTiming.AfterPolyploidization;
        }

        return high <= 3 ? ChromothripsisTiming.WithoutPolyploidization : ChromothripsisTiming.NotDetermined;
    }

    private static void LinkChromothripsisRegions(List<ChromothripsisRegion> regions, IndexedRearrangement[] svs, long margin)
    {
        var links = Enumerable.Range(0, regions.Count).Select(_ => new List<int>()).ToArray();
        var events = new DisjointSets(regions.Count);
        var inter = svs.Where(s => !s.IsIntrachromosomal).ToArray();
        for (int i = 0; i < regions.Count; i++)
        {
            for (int j = i + 1; j < regions.Count; j++)
            {
                var (a, b) = (regions[i], regions[j]);
                if (inter.Count(s => HasBreakendWithin(s.Sv, a.Chromosome, a.Start - margin, a.End + margin)
                        && HasBreakendWithin(s.Sv, b.Chromosome, b.Start - margin, b.End + margin)) < MinInterchromosomalLinks)
                {
                    continue;
                }

                links[i].Add(j);
                links[j].Add(i);
                if (a.Confidence != ChromothripsisConfidence.None && b.Confidence != ChromothripsisConfidence.None)
                {
                    events.Union(i, j);
                }
            }
        }

        var eventIds = new Dictionary<int, int>();
        for (int i = 0; i < regions.Count; i++)
        {
            int? eventId = null;
            if (regions[i].Confidence != ChromothripsisConfidence.None)
            {
                int root = events.Find(i);
                eventIds.TryAdd(root, eventIds.Count);
                eventId = eventIds[root];
            }

            regions[i] = regions[i] with { LinkedRegions = links[i], EventId = eventId };
        }
    }

    /// <summary>
    /// Settings of <see cref="DetectChromoplexy"/>; the defaults are those of gGnome <c>chromoplexy()</c>.
    /// </summary>
    public sealed record ChromoplexyOptions
    {
        /// <summary>Minimum span of a "long distance" junction, and half the separation of major footprints.</summary>
        public long MinSpanBp { get; init; } = 10_000_000;

        /// <summary>Two breakends of opposite strand closer than this join their junctions into one chain.</summary>
        public long MaxBreakendDistanceBp { get; init; } = 10_000;

        /// <summary>Minimum number of junctions in the chain and of major footprints.</summary>
        public int MinJunctions { get; init; } = 3;

        /// <summary>Junctions with a higher copy number are ignored; a junction of unknown copy number is kept.</summary>
        public double MaxJunctionCopyNumber { get; init; } = 3;

        /// <summary>Padding used to count the other junctions near the chain.</summary>
        public long FootprintPaddingBp { get; init; } = 1_000_000;

        /// <summary>Deletion- and duplication-like junctions up to this span are ignored.</summary>
        public long MaxSmallEventSpanBp { get; init; } = 50_000;

        /// <summary>
        /// Minimum number of chromosomes in the chain. gGnome has no such rule (1); Cortés-Ciriano et al. (2020) required 3 for
        /// their chromoplexy calls.
        /// </summary>
        public int MinChromosomes { get; init; } = 1;
    }

    /// <summary>A chromoplexy chain.</summary>
    /// <param name="Junctions">Input indices of the long-distance junctions of the chain.</param>
    /// <param name="ChromosomeCount">Number of chromosomes that they join.</param>
    /// <param name="MajorFootprintCount">Breakpoint footprints separated by more than twice the minimum span.</param>
    /// <param name="MinorFootprintCount">Breakpoint footprints separated by more than twice the footprint padding.</param>
    /// <param name="OtherJunctionCount">Other junctions (small deletions / duplications excluded) near the chain.</param>
    public sealed record ChromoplexyEvent(
        IReadOnlyList<int> Junctions, int ChromosomeCount, int MajorFootprintCount, int MinorFootprintCount, int OtherJunctionCount)
    {
        /// <summary>Share of the junctions near the chain that belong to it; a low value means a complex locus.</summary>
        public double ChainFraction => Junctions.Count / (double)(Junctions.Count + OtherJunctionCount);
    }

    /// <summary>
    /// Detects chromoplexy (Baca et al. 2013: chains of balanced, interdependent rearrangements between distant loci) with the
    /// published rule set of gGnome <c>chromoplexy()</c> (Hadi et al. 2020): junctions whose breakends of opposite strand lie within
    /// 10 kb of each other form a chain; a chain of at least 3 junctions whose long-distance junctions (≥ 10 Mb or
    /// interchromosomal) leave at least 3 footprints separated by more than 20 Mb is reported.
    /// </summary>
    /// <remarks>This is a distance rule. <see cref="FindRearrangementChains"/> is the original statistical method (ChainFinder, Baca et al. 2013).</remarks>
    /// <param name="rearrangements">Somatic SV calls of one tumour.</param>
    /// <param name="options">Settings; null for the gGnome defaults.</param>
    /// <returns>The chains, ordered by their first junction.</returns>
    /// <exception cref="ArgumentNullException"><paramref name="rearrangements"/> is null.</exception>
    /// <exception cref="ArgumentException">an SV is invalid.</exception>
    /// <exception cref="ArgumentOutOfRangeException">an option is negative or NaN.</exception>
    public static IReadOnlyList<ChromoplexyEvent> DetectChromoplexy(
        IReadOnlyList<SomaticRearrangement> rearrangements, ChromoplexyOptions? options = null)
    {
        ArgumentNullException.ThrowIfNull(rearrangements);
        options ??= new ChromoplexyOptions();
        if (options.MinSpanBp < 0 || options.MaxBreakendDistanceBp < 0 || options.FootprintPaddingBp < 0 || options.MaxSmallEventSpanBp < 0
            || options.MinJunctions < 1 || options.MinChromosomes < 1 || !(options.MaxJunctionCopyNumber >= 0))
        {
            throw new ArgumentOutOfRangeException(nameof(options), "Distances and copy number must be ≥ 0 and minimum counts ≥ 1.");
        }

        IndexedRearrangement[] junctions = rearrangements.Select(NormalizeRearrangement).Where(j => !IsSmallSimpleEvent(j, options.MaxSmallEventSpanBp)).ToArray();
        var candidates = junctions.Where(j => !(j.Sv.JunctionCopyNumber > options.MaxJunctionCopyNumber)).ToArray();

        var events = new List<ChromoplexyEvent>();
        foreach (var chain in ChainReciprocalJunctions(candidates, options.MaxBreakendDistanceBp).Where(c => c.Count >= options.MinJunctions))
        {
            var distant = chain.Where(j => !j.IsIntrachromosomal || j.Sv.Position2 - j.Sv.Position1 >= options.MinSpanBp).ToArray();
            var breakends = distant.SelectMany(Breakends).ToArray();
            int majorFootprints = CountFootprints(breakends, options.MinSpanBp);
            int chromosomes = breakends.Select(b => b.Chromosome).Distinct(StringComparer.OrdinalIgnoreCase).Count();
            if (majorFootprints < options.MinJunctions || chromosomes < options.MinChromosomes)
            {
                continue;
            }

            var members = distant.Select(j => j.Index).ToHashSet();
            int others = junctions.Count(j => !members.Contains(j.Index) && Breakends(j).Any(b => breakends.Any(
                c => SameChromosome(b.Chromosome, c.Chromosome) && Math.Abs(b.Position - c.Position) <= options.FootprintPaddingBp)));
            events.Add(new ChromoplexyEvent(
                members.Order().ToArray(), chromosomes, majorFootprints, CountFootprints(breakends, options.FootprintPaddingBp), others));
        }

        return events.OrderBy(e => e.Junctions[0]).ToList();
    }

    private readonly record struct Breakend(string Chromosome, long Position, char Strand, int Junction);

    private static Breakend[] Breakends(IndexedRearrangement junction) => new[]
    {
        new Breakend(junction.Sv.Chromosome1, junction.Sv.Position1, junction.Sv.Strand1, junction.Index),
        new Breakend(junction.Sv.Chromosome2, junction.Sv.Position2, junction.Sv.Strand2, junction.Index)
    };

    private static bool IsSmallSimpleEvent(IndexedRearrangement junction, long maxSpan)
        => junction.IsIntrachromosomal
           && junction.Sv.Position2 - junction.Sv.Position1 <= maxSpan
           && JoinType(junction) is FragmentJoinType.DeletionLike or FragmentJoinType.DuplicationLike;

    /// <summary>Connected components of junctions that share a pair of breakends of opposite strand closer than the threshold.</summary>
    private static List<List<IndexedRearrangement>> ChainReciprocalJunctions(IndexedRearrangement[] junctions, long maxDistance)
    {
        var sets = new DisjointSets(junctions.Length);
        var breakends = junctions.SelectMany((j, i) => Breakends(j with { Index = i })).ToArray();
        foreach (var chromosome in breakends.GroupBy(b => b.Chromosome, StringComparer.OrdinalIgnoreCase))
        {
            var ordered = chromosome.OrderBy(b => b.Position).ToArray();
            for (int i = 0; i < ordered.Length; i++)
            {
                for (int j = i + 1; j < ordered.Length && ordered[j].Position - ordered[i].Position < maxDistance; j++)
                {
                    if (ordered[i].Strand != ordered[j].Strand)
                    {
                        sets.Union(ordered[i].Junction, ordered[j].Junction);
                    }
                }
            }
        }

        return Enumerable.Range(0, junctions.Length).GroupBy(sets.Find).Select(g => g.Select(i => junctions[i]).ToList()).ToList();
    }

    /// <summary>Number of merged intervals [position − padding, position + padding]; touching intervals merge.</summary>
    private static int CountFootprints(Breakend[] breakends, long padding)
    {
        int count = 0;
        foreach (var chromosome in breakends.GroupBy(b => b.Chromosome, StringComparer.OrdinalIgnoreCase))
        {
            long[] positions = chromosome.Select(b => b.Position).Order().ToArray();
            count += 1 + positions.Skip(1).Where((p, i) => p - positions[i] > (2 * padding) + 1).Count();
        }

        return count;
    }

    #endregion
}
