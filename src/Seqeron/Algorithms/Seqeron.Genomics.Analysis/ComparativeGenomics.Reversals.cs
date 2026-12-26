namespace Seqeron.Genomics.Analysis;

/// <summary>
/// Reversal (inversion) distance between two gene orders.
/// </summary>
/// <remarks>
/// <para><b>Signed genomes</b> (gene strand known): exact Hannenhalli–Pevzner distance in linear time,
/// <c>d = n + 1 − c + t</c>, with <c>c</c> the cycles of the breakpoint graph of the extended permutation
/// (0, π, n+1) and <c>t</c> the cost of an optimal cover of the tree of unoriented components
/// (Hannenhalli &amp; Pevzner 1999, J. ACM 46:1–27; formulation and component algorithm of Bergeron,
/// Mixtacki &amp; Stoye, "The inversion distance problem", Theorems 10.24–10.25, Algorithm 2).</para>
/// <para><b>Unsigned genomes</b>: the problem is NP-hard (Caprara 1997). The distance is the minimum of
/// the signed distance over all sign assignments; genes inside a strip of three or more consecutive genes
/// can be given the strip's direction without losing optimality (Hannenhalli &amp; Pevzner 1996,
/// "To cut … or not to cut"), and the remaining signs are searched by branch and bound, pruned with Caprara's
/// alternating-cycle bound <c>d ≥ b − c</c> in its linear programming relaxation (Caprara, Lancia &amp; Ng 2001).
/// The answer is exact whenever the search completes; otherwise certified bounds are reported.</para>
/// <para><b>Linear genomes</b> (default): the ends are fixed (a reversal of the whole genome counts as one).</para>
/// <para><b>Circular genomes</b> (<c>circular: true</c>): a genome is a cyclic gene order, the same read from any
/// gene and in either direction (all strands flipped in the other direction). Both genomes are linearised at one
/// common gene, read in the direction that makes it agree with the second genome, and the other n − 1 genes are a
/// linear instance (Meidanis, Walter &amp; Dias 2000; GRIMM <c>-C</c>). Unsigned: the gene carries no strand, so the
/// distance is the smaller of the two reading directions.</para>
/// <para>Each genome is one chromosome.</para>
/// </remarks>
public static partial class ComparativeGenomics
{
    /// <summary>Default node budget of the exact unsigned search (of the order of ten seconds of work at most).</summary>
    public const long DefaultReversalSearchNodes = 5_000_000;

    /// <summary>Bounds on the unsigned reversal distance.</summary>
    /// <param name="LowerBound">Proven lower bound.</param>
    /// <param name="UpperBound">Distance realised by a sign assignment (an upper bound).</param>
    public readonly record struct ReversalDistanceBounds(int LowerBound, int UpperBound)
    {
        /// <summary>True when the bounds coincide, i.e. the distance is exact.</summary>
        public bool IsExact => LowerBound == UpperBound;
    }

    /// <summary>
    /// Exact reversal distance between two <b>unsigned</b> gene orders over the same genes: the minimum
    /// number of reversals of contiguous segments that turns one order into the other.
    /// </summary>
    /// <param name="permutation1">First gene order (distinct marker ids; the ids carry no strand).</param>
    /// <param name="permutation2">Second gene order over the same marker ids.</param>
    /// <param name="circular">Both genomes are one circular chromosome.</param>
    /// <returns>The reversal distance.</returns>
    /// <exception cref="ArgumentNullException">An order is null.</exception>
    /// <exception cref="ArgumentException">Different lengths, repeated ids or different marker sets.</exception>
    /// <exception cref="InvalidOperationException">
    /// The exact search did not finish within <see cref="DefaultReversalSearchNodes"/> nodes (the problem is
    /// NP-hard). Use <see cref="CalculateReversalDistanceBounds"/> with a larger budget, or
    /// <see cref="CalculateSignedReversalDistance"/> when gene strands are known.
    /// </exception>
    public static int CalculateReversalDistance(
        IReadOnlyList<int> permutation1,
        IReadOnlyList<int> permutation2,
        bool circular = false)
    {
        var bounds = CalculateReversalDistanceBounds(permutation1, permutation2, circular: circular);
        ThrowIfNotProven(bounds, DefaultReversalSearchNodes);
        return bounds.UpperBound;
    }

    private static void ThrowIfNotProven(ReversalDistanceBounds bounds, long maxSearchNodes)
    {
        if (!bounds.IsExact)
        {
            throw new InvalidOperationException(
                $"Exact unsigned reversal distance not proven within {maxSearchNodes} search nodes " +
                $"(it lies in [{bounds.LowerBound}, {bounds.UpperBound}]). Use CalculateReversalDistanceBounds " +
                "with a larger budget, or CalculateSignedReversalDistance if gene strands are known.");
        }
    }

    /// <summary>
    /// Unsigned reversal distance with an explicit search budget: exact
    /// (<see cref="ReversalDistanceBounds.IsExact"/>) when the branch and bound completes, otherwise the
    /// best lower and upper bounds established.
    /// </summary>
    /// <param name="permutation1">First gene order (distinct marker ids).</param>
    /// <param name="permutation2">Second gene order over the same marker ids.</param>
    /// <param name="maxSearchNodes">
    /// Search budget (≥ 0): a node costs one unit per started block of 128 genes, plus one unit per 500
    /// elementary operations of its linear program. Genomes with more than 4,000 genes whose sign is not fixed
    /// by a long strip are not searched (bounds only). The cycle bound at the root is computed whatever the
    /// budget (up to 200 breakpoints), so <c>maxSearchNodes: 0</c> returns it as the lower bound.
    /// </param>
    /// <param name="circular">Both genomes are one circular chromosome (each of the two reading directions gets
    /// the full budget).</param>
    public static ReversalDistanceBounds CalculateReversalDistanceBounds(
        IReadOnlyList<int> permutation1,
        IReadOnlyList<int> permutation2,
        long maxSearchNodes = DefaultReversalSearchNodes,
        bool circular = false)
    {
        ArgumentOutOfRangeException.ThrowIfNegative(maxSearchNodes);
        int[] extended = RelativeExtendedPermutation(permutation1, permutation2, signed: false);
        return SearchUnsigned(extended, maxSearchNodes, circular && permutation1.Count > 0).Bounds;
    }

    /// <summary>
    /// Bounds of the unsigned search and the signed linear instance realising the upper bound, with the cut gene
    /// and reading direction of a circular genome.
    /// </summary>
    private static (ReversalDistanceBounds Bounds, int[] Signed, int Cut, int Direction) SearchUnsigned(
        int[] extended, long maxSearchNodes, bool circular)
    {
        if (!circular)
        {
            var search = new UnsignedReversalSearch(extended, maxSearchNodes);
            var bounds = search.Run();
            return (bounds, search.BestSigned, 0, 1);
        }

        int cut = CutPosition(extended);
        var forward = new UnsignedReversalSearch(Linearize(extended, cut, +1), maxSearchNodes);
        var backward = new UnsignedReversalSearch(Linearize(extended, cut, -1), maxSearchNodes);
        var f = forward.Run();
        var r = backward.Run();
        var both = new ReversalDistanceBounds(
            Math.Min(f.LowerBound, r.LowerBound),
            Math.Min(f.UpperBound, r.UpperBound));
        return f.UpperBound <= r.UpperBound
            ? (both, forward.BestSigned, cut, 1)
            : (both, backward.BestSigned, cut, -1);
    }

    /// <summary>One reversal of a sorting scenario of <see cref="SortByReversals"/>.</summary>
    /// <param name="Start">0-based position of the first gene of the inverted segment.</param>
    /// <param name="End">
    /// 0-based position of its last gene (inclusive). On a circular genome the segment runs from
    /// <paramref name="Start"/> forward to <paramref name="End"/> and wraps past the last position when
    /// <c>End &lt; Start</c>.
    /// </param>
    /// <param name="Genome">The gene order after the reversal.</param>
    public sealed record UnsignedReversal(int Start, int End, IReadOnlyList<int> Genome);

    /// <summary>
    /// An optimal sorting scenario by reversals between two <b>unsigned</b> gene orders: exactly
    /// <see cref="CalculateReversalDistance"/> reversals that turn <paramref name="permutation1"/> into
    /// <paramref name="permutation2"/>. The exact search finds the gene strands of minimum signed distance, and
    /// that signed genome is sorted as by <see cref="SortBySignedReversals"/> (Hannenhalli &amp; Pevzner 1996,
    /// 1999). It is one of the optimal scenarios, not the only one.
    /// </summary>
    /// <param name="permutation1">First gene order (distinct marker ids; the ids carry no strand).</param>
    /// <param name="permutation2">Second gene order over the same marker ids.</param>
    /// <param name="circular">
    /// Both genomes are one circular chromosome; the last genome of the scenario is then
    /// <paramref name="permutation2"/> up to rotation and reflection (the same circle).
    /// </param>
    /// <param name="maxSearchNodes">Search budget, as in <see cref="CalculateReversalDistanceBounds"/>.</param>
    /// <returns>The reversals in order.</returns>
    /// <exception cref="ArgumentNullException">An order is null.</exception>
    /// <exception cref="ArgumentException">Different lengths, repeated ids or different marker sets.</exception>
    /// <exception cref="InvalidOperationException">The distance was not proven within the budget.</exception>
    public static IReadOnlyList<UnsignedReversal> SortByReversals(
        IReadOnlyList<int> permutation1,
        IReadOnlyList<int> permutation2,
        bool circular = false,
        long maxSearchNodes = DefaultReversalSearchNodes)
    {
        ArgumentOutOfRangeException.ThrowIfNegative(maxSearchNodes);
        int[] extended = RelativeExtendedPermutation(permutation1, permutation2, signed: false);
        circular &= permutation1.Count > 0;
        var (bounds, signed, cut, direction) = SearchUnsigned(extended, maxSearchNodes, circular);
        ThrowIfNotProven(bounds, maxSearchNodes);

        int[] genome = permutation1.ToArray();
        return SortingReversals(signed, genome.Length, circular, cut, direction)
            .Select(reversal =>
            {
                Reverse(genome, reversal.Start, reversal.Length);
                return new UnsignedReversal(
                    reversal.Start, (reversal.Start + reversal.Length - 1) % genome.Length, (int[])genome.Clone());
            })
            .ToList();
    }

    /// <summary>
    /// Breakpoint lower bound <c>⌈b/2⌉</c> on the unsigned reversal distance, where <c>b</c> counts the
    /// adjacent pairs of the extended relative permutation that are not consecutive (a reversal removes at
    /// most two breakpoints; Kececioglu &amp; Sankoff 1995). Linear time; not the distance itself. With
    /// <paramref name="circular"/> the adjacent pairs are those of the circle.
    /// </summary>
    public static int CalculateReversalDistanceLowerBound(
        IReadOnlyList<int> permutation1,
        IReadOnlyList<int> permutation2,
        bool circular = false)
    {
        int[] extended = RelativeExtendedPermutation(permutation1, permutation2, signed: false);

        // The circle's own adjacencies are counted, not those of a linear reading of it: a circle cut at a gene and
        // read against the mirrored target shows two frame breakpoints that the circle does not have.
        return circular ? CircularBreakpointLowerBound(extended) : BreakpointLowerBound(extended);
    }

    /// <summary>⌈b/2⌉ over the n circularly adjacent pairs of the relative permutation (genes n and 1 are adjacent).</summary>
    private static int CircularBreakpointLowerBound(int[] extended)
    {
        int n = extended.Length - 2;
        int breakpoints = 0;
        for (int i = 1; i <= n; i++)
        {
            int difference = Math.Abs(extended[i % n + 1] - extended[i]);
            if (difference != 1 && difference != n - 1)
                breakpoints++;
        }

        return (breakpoints + 1) / 2;
    }

    /// <summary>
    /// Exact reversal distance between two <b>signed</b> gene orders (Hannenhalli–Pevzner): each entry is a
    /// non-zero gene id whose sign is the gene's strand, and a reversal inverts a segment and flips its signs.
    /// </summary>
    /// <param name="permutation1">First gene order, e.g. <c>[-2, -3, 1, 6, -5, -4]</c>.</param>
    /// <param name="permutation2">Second gene order over the same genes, with their strands.</param>
    /// <param name="circular">Both genomes are one circular chromosome.</param>
    /// <returns>The reversal distance. Linear in the number of genes (plus relabelling).</returns>
    /// <exception cref="ArgumentNullException">An order is null.</exception>
    /// <exception cref="ArgumentException">
    /// Different lengths, a zero id, a repeated gene or different gene sets.
    /// </exception>
    public static int CalculateSignedReversalDistance(
        IReadOnlyList<int> permutation1,
        IReadOnlyList<int> permutation2,
        bool circular = false)
    {
        int[] extended = RelativeExtendedPermutation(permutation1, permutation2, signed: true);
        if (circular && permutation1.Count > 0)
        {
            int cut = CutPosition(extended);
            extended = Linearize(extended, cut, Math.Sign(extended[cut + 1]));
        }

        return SignedReversalDistance(extended);
    }

    /// <summary>One reversal of a sorting scenario of <see cref="SortBySignedReversals"/>.</summary>
    /// <param name="Start">0-based position of the first gene of the inverted segment.</param>
    /// <param name="End">
    /// 0-based position of its last gene (inclusive). On a circular genome the segment runs from
    /// <paramref name="Start"/> forward to <paramref name="End"/> and wraps past the last position when
    /// <c>End &lt; Start</c>.
    /// </param>
    /// <param name="Genome">The gene order after the reversal (signed ids).</param>
    public sealed record SignedReversal(int Start, int End, IReadOnlyList<int> Genome);

    /// <summary>
    /// An optimal sorting scenario by reversals between two <b>signed</b> gene orders: exactly
    /// <see cref="CalculateSignedReversalDistance"/> reversals that turn <paramref name="permutation1"/> into
    /// <paramref name="permutation2"/> (Hannenhalli &amp; Pevzner 1999). It is one of the optimal scenarios,
    /// not the only one.
    /// </summary>
    /// <remarks>
    /// While some genes <c>k</c>, <c>k+1</c> of the relative permutation have opposite strands, the reversal that
    /// makes them adjacent and leaves the most such pairs is applied (Bergeron 2001; Bergeron, Mixtacki &amp; Stoye,
    /// Theorem 10.21). Otherwise the remaining components are unoriented and one operation of an optimal cover of
    /// their tree is applied: cutting one component or merging two (Propositions 10.18, 10.19, Theorem 10.25).
    /// Reversals are produced on demand; each costs O(n²), a whole scenario O(n³).
    /// </remarks>
    /// <param name="permutation1">First gene order (non-zero gene ids, sign = strand).</param>
    /// <param name="permutation2">Second gene order over the same genes, with their strands.</param>
    /// <param name="circular">
    /// Both genomes are one circular chromosome; the last genome of the scenario is then
    /// <paramref name="permutation2"/> up to rotation and reflection (the same circle).
    /// </param>
    /// <returns>The reversals in order.</returns>
    /// <exception cref="ArgumentNullException">An order is null.</exception>
    /// <exception cref="ArgumentException">
    /// Different lengths, a zero id, a repeated gene or different gene sets.
    /// </exception>
    public static IEnumerable<SignedReversal> SortBySignedReversals(
        IReadOnlyList<int> permutation1,
        IReadOnlyList<int> permutation2,
        bool circular = false)
    {
        int[] extended = RelativeExtendedPermutation(permutation1, permutation2, signed: true);
        return SortBySignedReversalsIterator(extended, permutation1.ToArray(), circular);
    }

    private static IEnumerable<SignedReversal> SortBySignedReversalsIterator(int[] p, int[] genome, bool circular)
    {
        int n = genome.Length;
        int cut = 0, direction = 1;
        if (circular && n > 0)
        {
            cut = CutPosition(p);
            direction = Math.Sign(p[cut + 1]);
            p = Linearize(p, cut, direction);
        }

        foreach (var (start, length) in SortingReversals(p, n, circular, cut, direction))
        {
            Reverse(genome, start, length);
            for (int i = 0; i < length; i++)
                genome[(start + i) % n] = -genome[(start + i) % n];
            yield return new SignedReversal(start, (start + length - 1) % n, (int[])genome.Clone());
        }
    }

    /// <summary>
    /// The reversals sorting the signed linear instance <paramref name="p"/> (changed in place), as segments of a
    /// genome of <paramref name="n"/> genes.
    /// </summary>
    private static IEnumerable<(int Start, int Length)> SortingReversals(
        int[] p, int n, bool circular, int cut, int direction)
    {
        while (NextSortingReversal(p) is var (first, last))
        {
            int length = last - first + 1;
            Reverse(p, first, length);
            for (int i = first; i <= last; i++)
                p[i] = -p[i];

            // Position i of the linearised circle is genome position cut ± i; a reversal never moves the cut gene.
            int start = first - 1;
            if (circular)
                start = (direction > 0 ? cut + first : cut - last + n) % n;
            yield return (start, length);
        }
    }

    /// <summary>Inverts <paramref name="length"/> entries from <paramref name="start"/>, cyclically.</summary>
    private static void Reverse(int[] genome, int start, int length)
    {
        int n = genome.Length;
        for (int i = 0, j = length - 1; i < j; i++, j--)
        {
            int left = (start + i) % n, right = (start + j) % n;
            (genome[left], genome[right]) = (genome[right], genome[left]);
        }
    }

    /// <summary>
    /// Positions (first, last) of a reversal of the extended permutation that lowers the distance by one, or null
    /// when it is the identity.
    /// </summary>
    private static (int First, int Last)? NextSortingReversal(int[] p)
    {
        int last = p.Length - 1;
        var position = new int[p.Length];
        for (int i = 0; i <= last; i++)
            position[Math.Abs(p[i])] = i;

        // Oriented pairs (k, k+1): invert the elementary interval of maximal score.
        (int First, int Last)? best = null;
        int bestScore = -1;
        for (int k = 0; k < last; k++)
        {
            int a = position[k], b = position[k + 1];
            if ((p[a] < 0) == (p[b] < 0))
                continue;

            int i = Math.Min(a, b), j = Math.Max(a, b);
            var (from, to) = p[i] + p[j] == 1 ? (i, j - 1) : (i + 1, j);

            // Score: oriented pairs after the reversal, which flips the strand of the genes in from…to.
            int score = 0;
            bool previous = false; // gene 0, a frame
            for (int v = 1; v <= last; v++)
            {
                int at = position[v];
                bool negative = (p[at] < 0) != (at >= from && at <= to);
                if (negative != previous)
                    score++;
                previous = negative;
            }

            if (score > bestScore)
            {
                bestScore = score;
                best = (from, to);
            }
        }

        if (best is not null)
            return best;

        // Only unoriented components (and adjacencies) are left.
        var cover = CoverUnorientedComponents(p, chooseOperation: true);
        if (cover.Cost == 0)
            return null;

        int start = cover.First;
        if (cover.Second < 0)
        {
            // Cut: the elementary interval of the component's left frame element v and v + 1.
            int next = Array.IndexOf(p, p[start] + 1, start + 1);
            return (start + 1, next - 1);
        }

        // Merge: one endpoint in each component, at the point after its left frame element.
        return (Math.Min(start, cover.Second) + 1, Math.Max(start, cover.Second));
    }

    /// <summary>Position in permutation1 of the gene labelled ±1, the common gene at which circles are cut.</summary>
    private static int CutPosition(int[] extended)
    {
        int i = 1;
        while (Math.Abs(extended[i]) != 1)
            i++;
        return i - 1;
    }

    /// <summary>
    /// Linear instance of a circular one: the genes other than the cut gene, read forward (+1) or backward (−1,
    /// flipping the strands of a signed permutation) from it, relabelled 1…n−1 and framed.
    /// </summary>
    private static int[] Linearize(int[] extended, int cut, int direction)
    {
        int n = extended.Length - 2;

        // Unsigned entries are all positive and stay so; a signed genome read backwards flips every strand.
        bool flip = direction < 0 && Math.Sign(extended[cut + 1]) < 0;
        var linear = new int[n + 1];
        linear[n] = n;
        for (int k = 1; k < n; k++)
        {
            int value = extended[1 + (cut + direction * k + n) % n];
            int label = Math.Sign(value) * (Math.Abs(value) - 1);
            linear[k] = flip ? -label : label;
        }

        return linear;
    }

    /// <summary>
    /// Relabels permutation1 by permutation2 (which becomes +1..+n) and frames it with 0 and n+1.
    /// </summary>
    private static int[] RelativeExtendedPermutation(
        IReadOnlyList<int> permutation1,
        IReadOnlyList<int> permutation2,
        bool signed)
    {
        ArgumentNullException.ThrowIfNull(permutation1);
        ArgumentNullException.ThrowIfNull(permutation2);
        if (permutation1.Count != permutation2.Count)
            throw new ArgumentException("Permutations must have the same length");

        int n = permutation1.Count;
        var target = new Dictionary<int, int>(n);
        for (int i = 0; i < n; i++)
        {
            int gene = permutation2[i];
            if (signed && (gene == 0 || gene == int.MinValue))
                throw new ArgumentException("Signed gene ids must be non-zero", nameof(permutation2));

            int id = signed ? Math.Abs(gene) : gene;
            int label = signed && gene < 0 ? -(i + 1) : i + 1;
            if (!target.TryAdd(id, label))
                throw new ArgumentException($"Gene {id} occurs more than once", nameof(permutation2));
        }

        var extended = new int[n + 2];
        extended[n + 1] = n + 1;
        var used = new bool[n + 1];
        for (int i = 0; i < n; i++)
        {
            int gene = permutation1[i];
            if (signed && (gene == 0 || gene == int.MinValue))
                throw new ArgumentException("Signed gene ids must be non-zero", nameof(permutation1));

            if (!target.TryGetValue(signed ? Math.Abs(gene) : gene, out int label))
                throw new ArgumentException($"Gene {gene} is not in the second order", nameof(permutation1));

            int position = Math.Abs(label);
            if (used[position])
                throw new ArgumentException($"Gene {gene} occurs more than once", nameof(permutation1));
            used[position] = true;
            extended[i + 1] = signed && gene < 0 ? -label : label;
        }

        return extended;
    }

    private static int BreakpointLowerBound(int[] extended)
    {
        int breakpoints = 0;
        for (int i = 0; i + 1 < extended.Length; i++)
        {
            if (Math.Abs(extended[i + 1] - extended[i]) != 1)
                breakpoints++;
        }

        // A reversal removes at most two breakpoints, so d ≥ ⌈b/2⌉.
        return (breakpoints + 1) / 2;
    }

    /// <summary>Hannenhalli–Pevzner distance of a signed extended permutation (0, π, n+1).</summary>
    private static int SignedReversalDistance(int[] p)
    {
        int last = p.Length - 1; // n + 1; also the number of points (adjacent pairs)
        return last - CountBreakpointGraphCycles(p) + CoverUnorientedComponents(p, chooseOperation: false).Cost;
    }

    /// <summary>
    /// Cycles of the breakpoint graph: gene x is the vertex pair (2x−1, 2x), reversed when −x; the frames
    /// are the single vertices 0 and 2n+1. Black edges join neighbouring positions, grey edges 2k and 2k+1.
    /// </summary>
    private static int CountBreakpointGraphCycles(int[] p)
    {
        int last = p.Length - 1;
        var sequence = new int[2 * last];
        sequence[0] = 0;
        for (int i = 1; i < last; i++)
        {
            int v = Math.Abs(p[i]);
            sequence[2 * i - 1] = p[i] > 0 ? 2 * v - 1 : 2 * v;
            sequence[2 * i] = p[i] > 0 ? 2 * v : 2 * v - 1;
        }

        sequence[2 * last - 1] = 2 * last - 1;

        var slot = new int[sequence.Length];
        for (int i = 0; i < sequence.Length; i++)
            slot[sequence[i]] = i;

        var visited = new bool[sequence.Length];
        int cycles = 0;
        for (int start = 0; start < sequence.Length; start++)
        {
            if (visited[start])
                continue;

            cycles++;
            for (int s = start; !visited[s];)
            {
                int black = s ^ 1;
                visited[s] = visited[black] = true;
                s = slot[sequence[black] ^ 1];
            }
        }

        return cycles;
    }

    /// <summary>
    /// An optimal cover of the component tree: its cost t and, when asked, its first operation as the left frame
    /// positions of the component to cut (<c>Second</c> −1) or of the two components to merge.
    /// </summary>
    private readonly record struct ComponentCover(int Cost, int First = -1, int Second = -1);

    /// <summary>
    /// Optimal cover of the component tree (Bergeron–Mixtacki–Stoye Theorem 10.25; its cost equals hurdles plus
    /// the fortress term of Hannenhalli–Pevzner).
    /// </summary>
    private static ComponentCover CoverUnorientedComponents(int[] p, bool chooseOperation)
    {
        int size = p.Length;
        int n = size - 1;
        var componentEnd = new int[size]; // componentEnd[s] = right end of the component starting at s, or 0
        FindComponents(p, componentEnd);

        // Tree T_P: round nodes (components) and square nodes (maximal chains of linked components).
        var neighbors = new List<List<int>>();
        var unoriented = new List<bool>();
        var signs = new List<int>(); // per round node: 0 = no breakpoint yet, ±1 = common sign, 2 = oriented
        var starts = new List<int>(); // per round node: left frame position of the component (−1: square node)
        var open = new Stack<(int Node, int Chain, int End)>();

        int AddNode(int parent, int start = -1)
        {
            starts.Add(start);
            int id = neighbors.Count;
            neighbors.Add(new List<int>(2));
            unoriented.Add(false);
            signs.Add(0);
            if (parent >= 0)
            {
                neighbors[id].Add(parent);
                neighbors[parent].Add(id);
            }

            return id;
        }

        for (int i = 0; i < n; i++)
        {
            int endedChain = -1;
            if (open.Count > 0 && open.Peek().End == i)
                endedChain = open.Pop().Chain;

            if (componentEnd[i] > 0)
            {
                int parent = open.Count > 0 ? open.Peek().Node : -1;
                int chain = endedChain >= 0 ? endedChain : AddNode(parent);
                open.Push((AddNode(chain, i), chain, componentEnd[i]));
            }

            // The point p[i]·p[i+1] belongs to the smallest component containing both elements.
            if (p[i + 1] - p[i] != 1 && open.Count > 0)
            {
                int node = open.Peek().Node;
                int sign = PointSign(p[i], p[i + 1]);
                signs[node] = signs[node] == 0 || signs[node] == sign ? sign : 2;
            }
        }

        int count = neighbors.Count;
        for (int v = 0; v < count; v++)
            unoriented[v] = signs[v] is 1 or -1;

        // T': remove dangling oriented components and chains.
        var degree = new int[count];
        var removed = new bool[count];
        var prune = new Stack<int>();
        for (int v = 0; v < count; v++)
        {
            degree[v] = neighbors[v].Count;
            if (degree[v] <= 1 && !unoriented[v])
                prune.Push(v);
        }

        while (prune.Count > 0)
        {
            int v = prune.Pop();
            if (removed[v])
                continue;
            removed[v] = true;
            foreach (int u in neighbors[v])
            {
                if (!removed[u] && --degree[u] <= 1 && !unoriented[u])
                    prune.Push(u);
            }
        }

        int leaves = 0;
        int shortLeaf = -1;
        int longLeaf = -1, longEnd = -1; // a leaf and the farthest unoriented component of its branch
        for (int leaf = 0; leaf < count; leaf++)
        {
            if (removed[leaf] || degree[leaf] > 1)
                continue;

            leaves++;
            int onBranch = 0, farthest = leaf;
            for (int previous = -1, v = leaf; v >= 0 && degree[v] <= 2;)
            {
                if (unoriented[v])
                {
                    onBranch++;
                    farthest = v;
                }

                int next = -1;
                foreach (int u in neighbors[v])
                {
                    if (u != previous && !removed[u])
                        next = u;
                }

                previous = v;
                v = next;
            }

            if (onBranch == 1)
                shortLeaf = leaf;
            else
                (longLeaf, longEnd) = (leaf, farthest);
        }

        int cost = leaves % 2 == 0 || shortLeaf >= 0 ? leaves : leaves + 1;
        if (!chooseOperation || cost == 0)
            return new ComponentCover(cost);

        if (leaves % 2 != 0)
        {
            // Odd number of leaves: cut a short branch; in a fortress (none) merge the ends of a long branch.
            return shortLeaf >= 0
                ? new ComponentCover(cost, starts[shortLeaf])
                : new ComponentCover(cost, starts[longLeaf], starts[longEnd]);
        }

        // Even: in depth-first order of the 2k leaves, the paths leaf i — leaf i+k cover the tree.
        var order = new List<int>(leaves);
        var stack = new Stack<(int Node, int Parent)>();
        stack.Push((Array.IndexOf(removed, false), -1));
        while (stack.Count > 0)
        {
            var (v, parent) = stack.Pop();
            if (degree[v] <= 1)
                order.Add(v);
            foreach (int u in neighbors[v])
            {
                if (u != parent && !removed[u])
                    stack.Push((u, v));
            }
        }

        return new ComponentCover(cost, starts[order[0]], starts[order[leaves / 2]]);
    }

    /// <summary>Sign of the point a·b: +1 both positive, −1 both negative, 2 mixed.</summary>
    private static int PointSign(int a, int b)
    {
        if (a >= 0 && b > 0)
            return 1;
        return a < 0 && b < 0 ? -1 : 2;
    }

    /// <summary>
    /// Components of a signed permutation: intervals i…i+j (or −(i+j)…−i) holding exactly those genes and
    /// not a union of shorter such intervals (Bergeron, Heber &amp; Stoye 2002; Algorithm 2 of the chapter).
    /// </summary>
    private static void FindComponents(int[] p, int[] componentEnd)
    {
        int n = p.Length - 1;
        var max = new int[p.Length]; // nearest preceding unsigned element greater than π[i]
        var min = new int[p.Length]; // nearest preceding unsigned element smaller than π[i]
        var greater = new Stack<int>();
        var smaller = new Stack<int>();
        var direct = new Stack<int>();
        var reversed = new Stack<int>();
        greater.Push(n);
        smaller.Push(0);
        direct.Push(0);
        reversed.Push(0);
        max[0] = n;

        for (int i = 1; i <= n; i++)
        {
            int value = Math.Abs(p[i]);
            int previous = Math.Abs(p[i - 1]);

            if (previous > value)
                greater.Push(previous);
            else
                while (greater.Peek() < value)
                    greater.Pop();
            max[i] = greater.Peek();

            while (direct.Count > 0 && (Math.Abs(p[direct.Peek()]) > value || max[direct.Peek()] < value))
                direct.Pop();
            if (p[i] > 0 && direct.Count > 0)
            {
                int s = direct.Peek();
                if (p[s] >= 0 && max[i] == max[s] && i - s == value - Math.Abs(p[s]))
                    componentEnd[s] = i;
            }

            if (previous < value)
                smaller.Push(previous);
            else
                while (smaller.Peek() > value)
                    smaller.Pop();
            min[i] = smaller.Peek();

            while (reversed.Count > 1 && (Math.Abs(p[reversed.Peek()]) < value || min[reversed.Peek()] > value))
                reversed.Pop();
            if (p[i] < 0 && reversed.Count > 0)
            {
                int s = reversed.Peek();
                if (p[s] < 0 && min[i] == min[s] && i - s == Math.Abs(p[s]) - value)
                    componentEnd[s] = i;
            }

            if (p[i] > 0)
                direct.Push(i);
            else
                reversed.Push(i);
        }
    }

    /// <summary>
    /// Branch and bound over the signs of an unsigned extended permutation. Position i has the two slots
    /// 2i (left) and 2i+1 (right); black edges join slot 2i+1 to 2i+2, and a grey edge (k, k+1) is added as
    /// soon as both signs are known. A partial assignment is pruned when even the most cycles still possible
    /// cannot beat the best distance found (d ≥ n + 1 − c): first by a count of the open paths, then by the
    /// linear program over the alternating cycles of the breakpoint graph in which the unsigned genes are single
    /// vertices (<see cref="AlternatingCycleLp"/>; Caprara, Lancia &amp; Ng 2001, B&amp;P algorithm of Figure 3).
    /// </summary>
    private sealed class UnsignedReversalSearch
    {
        private const int MaxSearchDepth = 4_000;              // recursion depth = genes left to sign
        private const long MaxImprovementWork = 20_000_000;    // evaluations × genes of the first upper bound
        private const int MaxProgramEdges = 200;               // breakpoints above which the linear program is skipped
        private const long OperationsPerUnit = 500;            // linear-program work per unit of the search budget
        private readonly int[] _values;    // extended unsigned relative permutation
        private readonly int[] _position;  // position of each value
        private readonly int[] _sign;      // sign per value, 0 = not yet chosen
        private readonly int[] _pathEnd;   // other end of the open path ending at a slot, −1 when closed
        private readonly int[] _signed;    // scratch signed permutation
        private readonly Stack<(int A, int AValue, int B, int BValue)> _undo = new();
        private readonly int _points;
        private long _nodes;
        private bool _exhausted;
        private int _closed;
        private int _best;
        private int _target;

        /// <summary>A signing of the extended permutation whose distance is the upper bound of <see cref="Run"/>.</summary>
        public int[] BestSigned { get; private set; } = Array.Empty<int>();

        public UnsignedReversalSearch(int[] extended, long maxNodes)
        {
            _values = extended;
            _points = extended.Length - 1;
            _nodes = maxNodes;
            _position = new int[extended.Length];
            for (int i = 0; i < extended.Length; i++)
                _position[extended[i]] = i;
            _sign = new int[extended.Length];
            _signed = new int[extended.Length];
            _pathEnd = new int[2 * extended.Length];
            for (int i = 0; i < _points; i++)
            {
                _pathEnd[2 * i + 1] = 2 * i + 2;
                _pathEnd[2 * i + 2] = 2 * i + 1;
            }
        }

        public ReversalDistanceBounds Run()
        {
            var free = CanonicalSigns();
            int lower = BreakpointLowerBound(_values);
            var canonical = (int[])_sign.Clone();
            Array.Clear(_sign);
            Assign(0, 1);
            Assign(_points, 1);
            for (int v = 1; v < _points; v++)
            {
                if (canonical[v] != 0)
                    Assign(v, canonical[v]);
            }

            lower = Math.Max(lower, _points - CycleBound());
            _best = Improve(free);
            if (_best > lower && CycleProgram(double.PositiveInfinity, out _) is int programLower)
                lower = Math.Max(lower, programLower);
            _target = lower;
            if (_best > _target)
            {
                if (free.Count > MaxSearchDepth)
                    _exhausted = true;
                else
                    Search();
            }

            // A completed search proves that no assignment is better than the best one.
            return new ReversalDistanceBounds(_exhausted ? _target : _best, _best);
        }

        /// <summary>
        /// Signs genes in strips of length ≥ 3 by the strip direction; returns the genes left to choose.
        /// </summary>
        private List<int> CanonicalSigns()
        {
            var free = new List<int>();
            int start = 0;
            for (int i = 1; i <= _values.Length; i++)
            {
                if (i < _values.Length && Math.Abs(_values[i] - _values[i - 1]) == 1)
                    continue;

                int length = i - start;
                int direction = length >= 2 ? _values[start + 1] - _values[start] : 0;
                for (int j = start; j < i; j++)
                {
                    int v = _values[j];
                    if (v == 0 || v == _points)
                        continue;
                    if (length >= 3)
                        _sign[v] = direction;
                }

                start = i;
            }

            for (int v = 1; v < _points; v++)
            {
                if (_sign[v] == 0)
                    free.Add(v);
            }

            return free;
        }

        /// <summary>First upper bound: single sign flips as long as they shorten the distance.</summary>
        private int Improve(List<int> free)
        {
            for (int i = 0; i < _values.Length; i++)
            {
                int v = _values[i];
                _signed[i] = _sign[v] < 0 ? -v : v;
            }

            // Start from the sign suggested by each gene's neighbours.
            foreach (int v in free)
            {
                int i = _position[v];
                if (_values[i - 1] == v + 1 || _values[i + 1] == v - 1)
                    _signed[i] = -v;
            }

            int best = SignedReversalDistance(_signed);
            BestSigned = (int[])_signed.Clone();
            long work = 0;
            for (bool improved = true; improved;)
            {
                improved = false;
                foreach (int v in free)
                {
                    work += _values.Length;
                    if (work > MaxImprovementWork)
                        return best;

                    int i = _position[v];
                    _signed[i] = -_signed[i];
                    int d = SignedReversalDistance(_signed);
                    if (d < best)
                    {
                        best = d;
                        improved = true;
                        _signed.CopyTo(BestSigned, 0);
                    }
                    else
                    {
                        _signed[i] = -_signed[i];
                    }
                }
            }

            return best;
        }

        private void Search()
        {
            int v = NextGene();
            if (v < 0)
            {
                for (int i = 0; i < _values.Length; i++)
                    _signed[i] = _sign[_values[i]] * _values[i];
                int d = SignedReversalDistance(_signed);
                if (d < _best)
                {
                    _best = d;
                    BestSigned = (int[])_signed.Clone();
                }

                return;
            }

            // Prune with the cycle program; otherwise branch on the sign carrying the most weight in it.
            int first = 0;
            if (CycleProgram(_best, out var preferred) is int bound)
            {
                if (bound >= _best)
                    return;
                if (preferred is var (gene, sign))
                    (v, first) = (gene, sign);
            }

            // Otherwise try first the sign that closes more cycles.
            int undo = _undo.Count;
            Assign(v, 1);
            int boundPlus = CycleBound();
            Unassign(v, undo);
            Assign(v, -1);
            int boundMinus = CycleBound();
            Unassign(v, undo);
            if (first == 0)
                first = boundMinus > boundPlus ? -1 : 1;

            for (int k = 0; k < 2; k++)
            {
                int sign = k == 0 ? first : -first;
                if (_points - (sign > 0 ? boundPlus : boundMinus) >= _best)
                    continue;
                if (!Spend(1 + _values.Length / 128))
                    return;

                Assign(v, sign);
                Search();
                Unassign(v, undo);
                if (_exhausted || _best <= _target)
                    return;
            }
        }

        private bool Spend(long cost)
        {
            if (_nodes < cost)
                _exhausted = true;
            else
                _nodes -= cost;
            return !_exhausted;
        }

        /// <summary>
        /// Caprara's lower bound on the distance of every completion of the current signs: the number of points
        /// minus the adjacencies minus ⌊c⌋, with c the value of the cycle program on the breakpoint graph of the
        /// remaining edges. Null when the graph is too large. The program stops once it is known whether the bound
        /// reaches <paramref name="needed"/>; <paramref name="preferred"/> is then the unsigned gene and sign
        /// with the largest weight in its solution.
        /// </summary>
        private int? CycleProgram(double needed, out (int Gene, int Sign)? preferred)
        {
            preferred = null;

            // Vertices: one per unsigned gene, two (its slots) per signed gene.
            var vertex = new int[2 * (_points + 1)];
            int vertices = 0;
            for (int i = 0; i <= _points; i++)
            {
                vertex[2 * i] = vertices++;
                vertex[2 * i + 1] = _sign[_values[i]] == 0 ? vertex[2 * i] : vertices++;
            }

            // A black and a grey edge joining the same two vertices form a cycle of some maximum decomposition:
            // count it and drop both, which leaves the breakpoint graph (black edges at breakpoints only).
            var adjacent = new bool[_points];
            var grey = new List<(int U, int V)>(_points);
            var greyValue = new List<int>(_points);
            int adjacencies = 0;
            for (int k = 0; k < _points; k++)
            {
                int u = vertex[2 * _position[k] + (_sign[k] > 0 ? 1 : 0)];
                int w = vertex[2 * _position[k + 1] + (_sign[k + 1] < 0 ? 1 : 0)];
                int point = Math.Min(_position[k], _position[k + 1]);
                if (Math.Abs(_position[k] - _position[k + 1]) == 1
                    && Math.Min(u, w) == Math.Min(vertex[2 * point + 1], vertex[2 * point + 2])
                    && Math.Max(u, w) == Math.Max(vertex[2 * point + 1], vertex[2 * point + 2]))
                {
                    adjacent[point] = true;
                    adjacencies++;
                }
                else
                {
                    grey.Add((u, w));
                    greyValue.Add(k);
                }
            }

            if (grey.Count > MaxProgramEdges)
                return null;
            int rest = _points - adjacencies;
            if (rest == 0)
                return 0;

            var black = new List<(int U, int V)>(grey.Count);
            var blackPoint = new List<int>(grey.Count);
            for (int i = 0; i < _points; i++)
            {
                if (!adjacent[i])
                {
                    black.Add((vertex[2 * i + 1], vertex[2 * i + 2]));
                    blackPoint.Add(i);
                }
            }

            // Pruning needs rest − ⌊c⌋ ≥ needed, i.e. c < rest − needed + 1.
            double target = double.IsPositiveInfinity(needed) ? needed : rest - needed + 1;
            if (target <= 0)
                return null;

            var program = new AlternatingCycleLp(vertices, black.ToArray(), grey.ToArray());
            double cycles = program.Solve(double.IsPositiveInfinity(needed) ? double.NaN : target - 1e-6);
            if (!double.IsPositiveInfinity(needed))
                _nodes -= program.Work / OperationsPerUnit; // the next node finds the budget spent
            int bound = double.IsPositiveInfinity(cycles) ? 0 : rest - (int)Math.Floor(cycles + 1e-7);

            if (bound < needed && !double.IsPositiveInfinity(needed))
            {
                var weight = new Dictionary<(int, int), double>();
                program.ForEachUsedTurn((b, g, value) =>
                {
                    int i = blackPoint[b], k = greyValue[g];
                    for (int v = k; v <= k + 1; v++)
                    {
                        bool right = _position[v] == i;
                        if (_sign[v] != 0 || (!right && _position[v] != i + 1))
                            continue;

                        // Positive strand: the right side of v carries the grey edge to v+1, the left to v−1.
                        var key = (v, right == (k == v) ? 1 : -1);
                        weight[key] = weight.GetValueOrDefault(key) + value;
                    }
                });

                double most = 0;
                foreach (var (key, value) in weight)
                {
                    if (value > most + 1e-9 || (value > most - 1e-9 && preferred is var (g, _) && key.Item1 < g))
                        (preferred, most) = (key, value);
                }
            }

            return bound;
        }

        /// <summary>The unassigned gene that extends an open path, so that cycles close early.</summary>
        private int NextGene()
        {
            int any = -1;
            for (int v = 1; v < _points; v++)
            {
                if (_sign[v] != 0)
                    continue;
                if (_sign[v - 1] != 0 || _sign[v + 1] != 0)
                    return v;
                if (any < 0)
                    any = v;
            }

            return any;
        }

        /// <summary>
        /// Upper bound on the cycles of any completion: closed cycles, plus one for every open path whose two
        /// ends can still be joined by a single grey edge, plus one for every two other paths.
        /// </summary>
        private int CycleBound()
        {
            int single = 0, other = 0;
            // Slots 1…2(n+1) carry black edges (slot 0 and the last slot lie outside the frame).
            for (int slot = 1; slot <= 2 * _points; slot++)
            {
                int end = _pathEnd[slot];
                if (end < slot)
                    continue;
                if (CanJoin(slot, end))
                    single++;
                else
                    other++;
            }

            return _closed + single + other / 2;
        }

        private bool CanJoin(int a, int b)
        {
            int u = _values[a >> 1], v = _values[b >> 1];
            if (u > v)
            {
                (u, v) = (v, u);
                (a, b) = (b, a);
            }

            if (v - u != 1)
                return false;

            // Gene u is left by its right side when positive; gene u+1 is entered by its left side when positive.
            return (_sign[u] == 0 || (a & 1) == (_sign[u] > 0 ? 1 : 0))
                && (_sign[v] == 0 || (b & 1) == (_sign[v] > 0 ? 0 : 1));
        }

        private void Assign(int v, int sign)
        {
            _sign[v] = sign;
            if (v > 0 && _sign[v - 1] != 0)
                AddGreyEdge(v - 1);
            if (v < _points && _sign[v + 1] != 0)
                AddGreyEdge(v);
        }

        private void AddGreyEdge(int k)
        {
            int a = 2 * _position[k] + (_sign[k] > 0 ? 1 : 0);
            int b = 2 * _position[k + 1] + (_sign[k + 1] > 0 ? 0 : 1);
            int x = _pathEnd[a], y = _pathEnd[b];
            if (x == b)
            {
                _closed++;
                _undo.Push((a, x, b, y));
                _pathEnd[a] = _pathEnd[b] = -1;
            }
            else
            {
                _undo.Push((x, a, y, b));
                _pathEnd[x] = y;
                _pathEnd[y] = x;
                _pathEnd[a] = _pathEnd[b] = -1;
                _undo.Push((a, x, b, y));
            }
        }

        private void Unassign(int v, int undoCount)
        {
            while (_undo.Count > undoCount)
            {
                var (a, aValue, b, bValue) = _undo.Pop();
                if (_pathEnd[a] == -1 && _pathEnd[b] == -1 && aValue == b)
                    _closed--;
                _pathEnd[a] = aValue;
                _pathEnd[b] = bValue;
            }

            _sign[v] = 0;
        }
    }
}
