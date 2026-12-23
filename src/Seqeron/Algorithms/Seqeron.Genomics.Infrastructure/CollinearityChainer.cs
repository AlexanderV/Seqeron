namespace Seqeron.Genomics.Infrastructure;

/// <summary>
/// Collinear chaining of homologous gene pairs as in MCScanX (Wang et al. 2012, NAR 40:e49): dynamic programming over gene
/// ranks, extraction of non-overlapping chains by score, and the block E-value of Wang et al. 2006 (BMC Bioinformatics 7:447).
/// </summary>
/// <remarks>
/// Follows <c>read_data.cc</c> (match filter), <c>dagchainer.cc</c> and <c>permutation.cc</c> of github.com/wyp1125/MCScanX (BSD, see CollinearityChainer.LICENSE.md).
/// Chains with equal score and equal end coordinates are taken in anchor order; MCScanX leaves that order to
/// <c>std::sort</c>.
/// </remarks>
public static class CollinearityChainer
{
    /// <summary>Homologous gene pair on one pair of chromosomes.</summary>
    /// <param name="RankX">Order of the gene among all genes of the first chromosome.</param>
    /// <param name="RankY">Order of the gene among all genes of the second chromosome.</param>
    /// <param name="StartX">Start of the gene on the first chromosome.</param>
    /// <param name="EndX">End of the gene on the first chromosome.</param>
    /// <param name="StartY">Start of the gene on the second chromosome.</param>
    /// <param name="EndY">End of the gene on the second chromosome.</param>
    public readonly record struct Anchor(
        int RankX, int RankY, int StartX, int EndX, int StartY, int EndY);

    /// <summary>Chaining parameters. The defaults are those of MCScanX.</summary>
    /// <param name="MatchScore">Score of an anchor (MCScanX <c>-k</c>).</param>
    /// <param name="MatchSize">Number of anchors that sets the score cutoff MatchScore × MatchSize (<c>-s</c>).</param>
    /// <param name="GapPenalty">Score of one intervening gene, ≤ 0 (<c>-g</c>).</param>
    /// <param name="MaxGaps">Largest number of intervening genes between two anchors, on either chromosome (<c>-m</c>).</param>
    /// <param name="MaxEValue">Blocks with an E-value of at least this are dropped (<c>-e</c>); infinity keeps all.</param>
    /// <param name="OverlapWindow">Matches of one gene to partners at most this many genes apart are collapsed to the
    /// first one (<c>-w</c>).</param>
    /// <param name="MaxDistance">Not in MCScanX: largest distance in bp between two neighbouring anchors.</param>
    /// <param name="CutoffByAnchorCount">Not in MCScanX: report every chain with at least MatchSize anchors, however many
    /// genes intervene, instead of applying the score cutoff.</param>
    /// <param name="ReuseAnchors">Not in MCScanX: search inverted chains among all anchors, also those of every forward
    /// chain.</param>
    public sealed record Options(
        int MatchScore = 50,
        int MatchSize = 5,
        int GapPenalty = -1,
        int MaxGaps = 25,
        double MaxEValue = 1e-5,
        int OverlapWindow = 5,
        long MaxDistance = long.MaxValue,
        bool CutoffByAnchorCount = false,
        bool ReuseAnchors = false);

    /// <summary>Collinear chain.</summary>
    /// <param name="Anchors">Indices of the anchors in the input, by increasing rank on the first chromosome.</param>
    /// <param name="IsInverted">True when the ranks on the second chromosome decrease along the chain.</param>
    /// <param name="Score">MatchScore per anchor plus the gap penalties.</param>
    /// <param name="EValue">Expected number of such blocks by chance; at least 2 for a single anchor.</param>
    public sealed record Chain(IReadOnlyList<int> Anchors, bool IsInverted, long Score, double EValue);

    /// <summary>
    /// Finds the collinear chains of one pair of chromosomes: first those in the same orientation, then the inverted ones,
    /// each by decreasing score within an extraction round.
    /// </summary>
    /// <remarks>
    /// An anchor belongs to at most one chain per orientation. As in MCScanX, the inverted search can use the anchors of the
    /// forward chains found in the last round, so an anchor between a forward and an inverted segment can end both.
    /// A single anchor (possible with MatchSize 1) is reported once, as not inverted.
    /// <para>For a chromosome compared with itself, every anchor joins two genes of the same ranking, with RankX &lt; RankY. A
    /// chain in the same orientation whose two segments overlap is a tandem array, not a duplicated segment: it is dropped, and
    /// its anchors are not used again. The segments of an inverted chain cannot overlap. (MCScanX applies the test to the
    /// inverted search as well, but on mirrored ranks, and so loses blocks that do not overlap.)</para>
    /// </remarks>
    /// <param name="anchors">Homologous gene pairs of one pair of chromosomes.</param>
    /// <param name="options">Scores and cutoffs.</param>
    /// <param name="isSelfComparison">True when both chromosomes are the same one.</param>
    /// <exception cref="ArgumentException">An anchor of a self-comparison does not have RankX &lt; RankY.</exception>
    /// <exception cref="ArgumentNullException"><paramref name="anchors"/> or <paramref name="options"/> is null.</exception>
    /// <exception cref="ArgumentOutOfRangeException">An option is out of range.</exception>
    public static IReadOnlyList<Chain> FindChains(
        IReadOnlyList<Anchor> anchors, Options options, bool isSelfComparison = false)
    {
        ArgumentNullException.ThrowIfNull(anchors);
        ArgumentNullException.ThrowIfNull(options);
        Validate(options);
        if (isSelfComparison && anchors.Any(a => a.RankX >= a.RankY))
            throw new ArgumentException("In a self-comparison RankX must be less than RankY.", nameof(anchors));

        var chains = new List<Chain>();
        if (anchors.Count == 0)
            return chains;

        List<int> nodes = CollapseNearbyMatches(anchors, options.OverlapWindow);
        int maxRankY = nodes.Max(i => anchors[i].RankY);

        List<int> remaining = new Pass(anchors, nodes, options, inverted: false, maxRankY).Run(chains, isSelfComparison);
        new Pass(anchors, options.ReuseAnchors ? nodes : remaining, options, inverted: true, maxRankY).Run(chains, dropOverlapping: false);
        return chains;
    }

    private static void Validate(Options options)
    {
        ArgumentOutOfRangeException.ThrowIfLessThan(options.MatchScore, 1);
        ArgumentOutOfRangeException.ThrowIfLessThan(options.MatchSize, 1);
        ArgumentOutOfRangeException.ThrowIfGreaterThan(options.GapPenalty, 0);
        ArgumentOutOfRangeException.ThrowIfNegative(options.MaxGaps);
        ArgumentOutOfRangeException.ThrowIfNegative(options.OverlapWindow);
        ArgumentOutOfRangeException.ThrowIfNegative(options.MaxDistance);
        if (double.IsNaN(options.MaxEValue) || options.MaxEValue < 0)
            throw new ArgumentOutOfRangeException(nameof(options), options.MaxEValue, "The E-value cutoff must be non-negative.");
    }

    // filter_matches_x and filter_matches_y: tandem copies of a gene give one match, the first.
    // (MCScanX means to keep the lowest E-value but compares a constant, so the BLAST scores never matter.)
    private static List<int> CollapseNearbyMatches(IReadOnlyList<Anchor> anchors, int window)
    {
        var byX = Enumerable.Range(0, anchors.Count)
            .OrderBy(i => anchors[i].RankX).ThenBy(i => anchors[i].RankY);
        var kept = KeepFirstOfEachRun(byX, i => anchors[i].RankX, i => anchors[i].RankY);

        var byY = kept.OrderBy(i => anchors[i].RankY).ThenBy(i => anchors[i].RankX);
        return KeepFirstOfEachRun(byY, i => anchors[i].RankY, i => anchors[i].RankX);

        List<int> KeepFirstOfEachRun(IEnumerable<int> sorted, Func<int, int> gene, Func<int, int> partner)
        {
            var result = new List<int>();
            int previous = -1;
            foreach (int current in sorted)
            {
                bool sameRun = previous >= 0
                    && gene(previous) == gene(current)
                    && partner(current) - partner(previous) <= window;
                if (!sameRun)
                    result.Add(current);
                previous = current;
            }

            return result;
        }
    }

    /// <summary>One orientation: <c>print_chains</c> of dagchainer.cc.</summary>
    private sealed class Pass
    {
        private const int NoPredecessor = -1;

        private readonly IReadOnlyList<Anchor> _anchors;
        private readonly Options _options;
        private readonly bool _inverted;
        private readonly int[] _nodes;       // anchor indices sorted by (x, y)
        private readonly int[] _x;
        private readonly int[] _y;           // mirrored for the inverted orientation
        private readonly long[] _score;
        private readonly int[] _length;
        private readonly int[] _from;
        private readonly bool[] _used;

        public Pass(IReadOnlyList<Anchor> anchors, List<int> nodes, Options options, bool inverted, int maxRankY)
        {
            _anchors = anchors;
            _options = options;
            _inverted = inverted;
            _nodes = nodes.OrderBy(i => anchors[i].RankX).ThenBy(i => Y(i)).ToArray();
            _x = _nodes.Select(i => anchors[i].RankX).ToArray();
            _y = _nodes.Select(Y).ToArray();
            _score = new long[_nodes.Length];
            _length = new int[_nodes.Length];
            _from = new int[_nodes.Length];
            _used = new bool[_nodes.Length];

            int Y(int i) => inverted ? maxRankY - anchors[i].RankY + 1 : anchors[i].RankY;
        }

        /// <summary>Adds the chains and returns the anchors that were available in the last round.</summary>
        public List<int> Run(List<Chain> chains, bool dropOverlapping)
        {
            for (int j = 0; j < _nodes.Length; j++)
                FindBestPredecessor(j);

            while (true)
            {
                // Anchors still available when the round starts: also the background of the E-value.
                int[] available = Enumerable.Range(0, _nodes.Length).Where(j => !_used[j]).ToArray();
                if (ExtractRound(available, chains, dropOverlapping))
                    return available.Select(j => _nodes[j]).ToList();
                RepairBrokenPaths();
            }
        }

        private void FindBestPredecessor(int j)
        {
            _score[j] = _options.MatchScore;
            _length[j] = 1;
            _from[j] = NoPredecessor;

            for (int i = j - 1; i >= 0; i--)
            {
                int gapX = _x[j] - _x[i] - 1;
                int gapY = _y[j] - _y[i] - 1;
                if (gapX > _options.MaxGaps)
                    break;
                if (_used[i] || gapX < 0 || gapY < 0 || gapY > _options.MaxGaps || !IsWithinDistance(i, j))
                    continue;

                long score = _score[i] + _options.MatchScore + (long)Math.Max(gapX, gapY) * _options.GapPenalty;
                if (score > _score[j])
                {
                    _score[j] = score;
                    _length[j] = _length[i] + 1;
                    _from[j] = i;
                }
            }
        }

        private bool IsWithinDistance(int i, int j)
        {
            Anchor a = _anchors[_nodes[i]];
            Anchor b = _anchors[_nodes[j]];
            long distanceX = (long)b.StartX - a.EndX;
            long distanceY = _inverted ? (long)a.StartY - b.EndY : (long)b.StartY - a.EndY;
            return distanceX <= _options.MaxDistance && distanceY <= _options.MaxDistance;
        }

        // Takes chains by decreasing score until one runs into an anchor used in this round. Returns false in that case:
        // the scores are then outdated and the search has to go on with the remaining anchors.
        private bool ExtractRound(int[] available, List<Chain> chains, bool dropOverlapping)
        {
            var ends = available.Where(IsReportable)
                .OrderByDescending(j => _score[j])
                .ThenByDescending(j => _x[j] + _y[j]);

            foreach (int end in ends)
            {
                if (_used[end])
                    continue;

                var path = new List<int>();
                for (int j = end; j != NoPredecessor; j = _from[j])
                {
                    if (_used[j])
                        return false;
                    path.Add(j);
                }

                path.Reverse();
                foreach (int j in path)
                    _used[j] = true;

                if (_inverted && path.Count == 1)
                    continue; // one anchor has no orientation: the forward search has already taken it

                if (dropOverlapping && _y[path[0]] <= _x[path[^1]])
                    continue; // check_overlap

                double eValue = CalculateEValue(path, available);
                if (double.IsPositiveInfinity(_options.MaxEValue) || eValue < _options.MaxEValue)
                    chains.Add(new Chain(path.ConvertAll(j => _nodes[j]), _inverted, _score[end], eValue));
            }

            return true;
        }

        private bool IsReportable(int j) => _options.CutoffByAnchorCount
            ? _length[j] >= _options.MatchSize
            : _score[j] >= (long)_options.MatchScore * _options.MatchSize;

        // Removing anchors can only lower other scores, so a path without a removed anchor stays optimal.
        private void RepairBrokenPaths()
        {
            var broken = new bool[_nodes.Length];
            for (int j = 0; j < _nodes.Length; j++)
            {
                if (_used[j])
                {
                    broken[j] = true;
                }
                else if (_from[j] != NoPredecessor && broken[_from[j]])
                {
                    broken[j] = true;
                    FindBestPredecessor(j);
                }
            }
        }

        // E = 2 · P(N, m) · Π (l1ᵢ·l2ᵢ)/(L1·L2): N matches in the region, m anchors, l distances between neighbouring
        // anchors, L extents of the region. A single anchor has no distances (empty product). MCScanX evaluates 0 · log 0
        // there, and the NaN drops the chain whatever the cutoff.
        private double CalculateEValue(List<int> path, int[] available)
        {
            Anchor first = _anchors[_nodes[path[0]]];
            Anchor last = _anchors[_nodes[path[^1]]];
            int lowY = Math.Min(first.StartY, last.StartY);
            int highY = Math.Max(first.StartY, last.StartY);

            int matches = 0;
            foreach (int j in available)
            {
                Anchor a = _anchors[_nodes[j]];
                if (a.StartX >= first.StartX && a.StartX <= last.StartX && a.StartY >= lowY && a.StartY <= highY)
                    matches++;
            }

            double logRatios = LogDistanceRatios(a => a.StartX) + LogDistanceRatios(a => a.StartY);

            double logPermutations = StatisticsHelper.LogGamma(matches + 1.0) - StatisticsHelper.LogGamma(matches - path.Count + 1.0);
            return Math.Exp(Math.Log(2) + logPermutations + logRatios);

            // Σ ln(lᵢ/L) on one chromosome. Anchors that all start at one position have no extent: every ratio counts as 1.
            double LogDistanceRatios(Func<Anchor, int> start)
            {
                double extent = Math.Abs((double)start(last) - start(first));
                double sum = 0;
                for (int k = 1; k < path.Count && extent > 0; k++)
                {
                    double distance = Math.Abs((double)start(_anchors[_nodes[path[k]]]) - start(_anchors[_nodes[path[k - 1]]]));
                    sum += Math.Log(distance) - Math.Log(extent);
                }

                return sum;
            }
        }
    }
}
