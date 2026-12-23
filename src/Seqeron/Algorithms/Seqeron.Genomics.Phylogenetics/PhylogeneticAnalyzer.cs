using System.Globalization;
using System.Text;

namespace Seqeron.Genomics.Phylogenetics;

/// <summary>
/// Provides phylogenetic tree construction and analysis algorithms.
/// Supports UPGMA, Neighbor-Joining, and distance matrix calculations.
/// </summary>
public static class PhylogeneticAnalyzer
{
    /// <summary>
    /// Represents a node in a phylogenetic tree.
    /// </summary>
    /// <remarks>
    /// <para>
    /// The tree model is <b>N-ary (multifurcating)</b>: an internal node holds an ordered
    /// collection of <see cref="Children"/> rather than a fixed left/right pair. A node with
    /// 0 children is a leaf (taxon); 2 children is the common bifurcation; ≥3 children is a
    /// <i>multifurcation</i> / <i>polytomy</i> — an unresolved or hard polytomy
    /// (Newick format; a node "is multifurcating if it has three or more immediate descendant lineages").
    /// This enables genuine Newick multifurcations <c>(A,B,C);</c> and the natural unrooted
    /// trifurcation of Neighbor-Joining (Saitou &amp; Nei 1987).
    /// </para>
    /// <para>
    /// <see cref="Left"/> and <see cref="Right"/> are convenience accessors over the first two
    /// children for the common binary case; reading them on a node with fewer children yields
    /// <c>null</c>, and assigning them rewrites <see cref="Children"/>[0]/[1] (growing the list
    /// as needed). Code that must handle multifurcations should traverse <see cref="Children"/>.
    /// </para>
    /// </remarks>
    public class PhyloNode
    {
        public string Name { get; set; } = "";
        public double BranchLength { get; set; }

        /// <summary>
        /// The ordered child subtrees. Empty for a leaf, 2 for a bifurcation, ≥3 for a multifurcation.
        /// </summary>
        public List<PhyloNode> Children { get; set; } = new();

        /// <summary>
        /// Convenience accessor for the first child (binary-tree compatibility).
        /// Returns <c>null</c> when there are no children. Setting to a non-null value places
        /// the node at <see cref="Children"/>[0]; setting to <c>null</c> removes the first child.
        /// </summary>
        public PhyloNode? Left
        {
            get => Children.Count > 0 ? Children[0] : null;
            set => SetChildAt(0, value);
        }

        /// <summary>
        /// Convenience accessor for the second child (binary-tree compatibility).
        /// Returns <c>null</c> when there are fewer than two children. Setting to a non-null value
        /// places the node at <see cref="Children"/>[1]; setting to <c>null</c> removes the second child.
        /// </summary>
        /// <exception cref="InvalidOperationException">A non-null value is assigned to a node
        /// without a first child (there is no second child without a first one).</exception>
        public PhyloNode? Right
        {
            get => Children.Count > 1 ? Children[1] : null;
            set => SetChildAt(1, value);
        }

        private void SetChildAt(int index, PhyloNode? value)
        {
            if (value == null)
            {
                if (Children.Count > index)
                    Children.RemoveAt(index);
                return;
            }
            if (index > Children.Count)
                throw new InvalidOperationException("Set Left (the first child) before Right.");
            if (index == Children.Count)
                Children.Add(value);
            else
                Children[index] = value;
        }

        /// <summary>A leaf is a node with no children (a terminal taxon/OTU).</summary>
        public bool IsLeaf => Children.Count == 0;

        /// <summary>
        /// The taxon names below this node. Unless assigned explicitly, it is filled on first access
        /// with the leaf names of the subtree in left-to-right order (empty for a node without
        /// children) and then kept, so storing it costs nothing for the nodes that are never asked
        /// (materialising it on every node would be quadratic in the depth of the tree).
        /// </summary>
        public List<string> Taxa
        {
            get => _taxa ??= IsLeaf ? new List<string>() : GetLeaves(this).Select(l => l.Name).ToList();
            set => _taxa = value;
        }

        private List<string>? _taxa;

        public PhyloNode() { }

        public PhyloNode(string name)
        {
            Name = name;
            Taxa = new List<string> { name };
        }
    }

    /// <summary>
    /// Result of phylogenetic tree construction.
    /// </summary>
    public readonly record struct PhylogeneticTree(
        PhyloNode Root,
        IReadOnlyList<string> Taxa,
        double[,] DistanceMatrix,
        string Method);

    /// <summary>
    /// Distance calculation methods.
    /// </summary>
    public enum DistanceMethod
    {
        /// <summary>Proportion of differing sites (p-distance).</summary>
        PDistance,
        /// <summary>Jukes-Cantor corrected distance.</summary>
        JukesCantor,
        /// <summary>Kimura 2-parameter distance.</summary>
        Kimura2Parameter,
        /// <summary>Number of differing positions (raw count).</summary>
        Hamming
    }

    /// <summary>
    /// Tree construction methods.
    /// </summary>
    public enum TreeMethod
    {
        /// <summary>Unweighted Pair Group Method with Arithmetic Mean.</summary>
        UPGMA,
        /// <summary>Neighbor-Joining algorithm.</summary>
        NeighborJoining
    }

    /// <summary>
    /// Builds a phylogenetic tree from aligned sequences.
    /// </summary>
    /// <param name="sequences">Named aligned sequences (must be same length).</param>
    /// <param name="distanceMethod">Method for calculating distances.</param>
    /// <param name="treeMethod">Method for tree construction.</param>
    /// <returns>The constructed phylogenetic tree.</returns>
    /// <exception cref="ArgumentException">Fewer than 2 sequences, unequal lengths, or a pair whose
    /// distance is not finite (<see cref="double.NaN"/>: no comparable site; +∞: saturated JC69/K80).
    /// Neither UPGMA nor NJ is defined for such a matrix (as ape <c>nj</c>, SciPy <c>linkage</c> and
    /// scikit-bio <c>upgma</c>, which reject it).</exception>
    /// <exception cref="ArgumentOutOfRangeException">Undefined <paramref name="distanceMethod"/> or
    /// <paramref name="treeMethod"/> value.</exception>
    public static PhylogeneticTree BuildTree(
        IReadOnlyDictionary<string, string> sequences,
        DistanceMethod distanceMethod = DistanceMethod.JukesCantor,
        TreeMethod treeMethod = TreeMethod.UPGMA)
    {
        if (sequences == null || sequences.Count < 2)
            throw new ArgumentException("At least 2 sequences required.", nameof(sequences));
        ValidateMethod(distanceMethod, nameof(distanceMethod));
        ValidateMethod(treeMethod, nameof(treeMethod));

        var taxa = sequences.Keys.ToList();
        var seqs = sequences.Values.ToList();

        // Validate alignment
        if (seqs.Any(s => s is null))
            throw new ArgumentException("Sequences cannot be null.", nameof(sequences));
        int length = seqs[0].Length;
        if (seqs.Any(s => s.Length != length))
            throw new ArgumentException("All sequences must have the same length (aligned).");

        // Calculate distance matrix
        var distMatrix = CalculateDistanceMatrix(seqs, distanceMethod);
        ValidateDistanceMatrix(taxa, distMatrix, nameof(sequences));

        // Build tree
        PhyloNode root = BuildRoot(taxa, distMatrix, treeMethod);

        return new PhylogeneticTree(root, taxa, distMatrix, treeMethod.ToString());
    }

    /// <summary>
    /// Builds a phylogenetic tree from a pre-computed distance matrix.
    /// Allows direct testing against known reference matrices (e.g., Wikipedia examples).
    /// </summary>
    /// <param name="taxa">Taxon names in the same order as the distance matrix.</param>
    /// <param name="distanceMatrix">Pre-computed distance matrix: finite, symmetric, zero diagonal.</param>
    /// <param name="treeMethod">Method for tree construction.</param>
    /// <returns>The constructed phylogenetic tree.</returns>
    /// <exception cref="ArgumentException">Fewer than 2 taxa, duplicate taxon names, wrong matrix
    /// dimensions, or a matrix that is not finite, symmetric and zero on the diagonal, or a branch length
    /// that exceeds the double range.</exception>
    /// <exception cref="ArgumentOutOfRangeException">Undefined <paramref name="treeMethod"/> value.</exception>
    public static PhylogeneticTree BuildTreeFromMatrix(
        IReadOnlyList<string> taxa,
        double[,] distanceMatrix,
        TreeMethod treeMethod = TreeMethod.UPGMA)
    {
        if (taxa == null || taxa.Count < 2)
            throw new ArgumentException("At least 2 taxa required.", nameof(taxa));
        if (distanceMatrix == null)
            throw new ArgumentException("Distance matrix is required.", nameof(distanceMatrix));
        if (distanceMatrix.GetLength(0) != taxa.Count || distanceMatrix.GetLength(1) != taxa.Count)
            throw new ArgumentException("Distance matrix dimensions must match the number of taxa.");
        if (taxa.Distinct(StringComparer.Ordinal).Count() != taxa.Count)
            throw new ArgumentException("Taxon names must be unique.", nameof(taxa));
        ValidateMethod(treeMethod, nameof(treeMethod));
        ValidateDistanceMatrix(taxa, distanceMatrix, nameof(distanceMatrix));

        PhyloNode root = BuildRoot(taxa.ToList(), distanceMatrix, treeMethod);

        return new PhylogeneticTree(root, taxa, distanceMatrix, treeMethod.ToString());
    }

    private static void ValidateMethod<TEnum>(TEnum value, string paramName) where TEnum : struct, Enum
    {
        if (!Enum.IsDefined(value))
            throw new ArgumentOutOfRangeException(paramName, value, $"Unknown {typeof(TEnum).Name}.");
    }

    /// <summary>Distances above this are rescaled before tree building (sums of them could overflow).</summary>
    private const double RescaleThreshold = 1e290;

    /// <summary>
    /// Runs the tree builder. UPGMA and NJ are homogeneous of degree one in the distances, so a matrix
    /// with huge (but finite) entries is divided by a power of two (exact in binary floating point) and
    /// the branch lengths are multiplied back; without it the NJ row sums / Q values and the UPGMA
    /// weighted averages overflow to infinity or NaN.
    /// </summary>
    private static PhyloNode BuildRoot(List<string> taxa, double[,] distMatrix, TreeMethod treeMethod)
    {
        double max = 0;
        foreach (double d in distMatrix)
            max = Math.Max(max, Math.Abs(d));

        int exponent = max > RescaleThreshold ? Math.ILogB(max) : 0;
        var input = distMatrix;
        if (exponent != 0)
        {
            input = new double[taxa.Count, taxa.Count];
            for (int i = 0; i < taxa.Count; i++)
                for (int j = 0; j < taxa.Count; j++)
                    input[i, j] = Math.ScaleB(distMatrix[i, j], -exponent);
        }

        PhyloNode root = treeMethod == TreeMethod.NeighborJoining
            ? BuildNeighborJoining(taxa, input)
            : BuildUPGMA(taxa, input);

        if (exponent != 0)
        {
            var pending = new Stack<PhyloNode>();
            pending.Push(root);
            while (pending.Count > 0)
            {
                var node = pending.Pop();
                node.BranchLength = Math.ScaleB(node.BranchLength, exponent);
                if (!double.IsFinite(node.BranchLength))
                    throw new ArgumentException(
                        "A branch length exceeds the double range; rescale the distances.", nameof(distMatrix));
                foreach (var child in node.Children)
                    pending.Push(child);
            }
        }

        return root;
    }

    /// <summary>Relative tolerance for the symmetry and zero-diagonal checks (round-off only).</summary>
    private const double MatrixTolerance = 1e-9;

    /// <summary>
    /// Rejects a matrix that is not a distance matrix both builders are defined on: every entry finite,
    /// symmetric, zero diagonal (the input contract of SciPy <c>linkage</c> / scikit-bio
    /// <c>DistanceMatrix</c>; ape <c>nj</c> likewise rejects missing and infinite values).
    /// </summary>
    private static void ValidateDistanceMatrix(IReadOnlyList<string> taxa, double[,] matrix, string paramName)
    {
        for (int i = 0; i < taxa.Count; i++)
        {
            for (int j = i; j < taxa.Count; j++)
            {
                double d = matrix[i, j];
                double mirror = matrix[j, i];
                if (!double.IsFinite(d) || !double.IsFinite(mirror))
                    throw new ArgumentException(
                        $"Distance between '{taxa[i]}' and '{taxa[j]}' is not finite (NaN: no comparable " +
                        "site; infinity: saturated JC69/K80 distance); no tree is defined. " +
                        "Use PDistance or remove the taxon.", paramName);

                double tolerance = MatrixTolerance * Math.Max(1.0, Math.Abs(d));
                if (i == j ? Math.Abs(d) > MatrixTolerance : Math.Abs(d - mirror) > tolerance)
                    throw new ArgumentException(
                        $"Distance matrix must be symmetric with a zero diagonal (entry [{i},{j}]).", paramName);
            }
        }
    }

    /// <summary>
    /// Calculates a symmetric, zero-diagonal distance matrix for aligned sequences by calling
    /// <see cref="CalculatePairwiseDistance"/> for every pair i &lt; j (same gap/ambiguity and
    /// saturation semantics, including <see cref="double.NaN"/> for a pair with no comparable site).
    /// </summary>
    /// <exception cref="ArgumentNullException">The list or one of its sequences is null.</exception>
    /// <exception cref="ArgumentOutOfRangeException">Undefined <paramref name="method"/> value.</exception>
    /// <exception cref="ArgumentException">Two sequences differ in length.</exception>
    public static double[,] CalculateDistanceMatrix(
        IReadOnlyList<string> alignedSequences,
        DistanceMethod method = DistanceMethod.JukesCantor)
    {
        ArgumentNullException.ThrowIfNull(alignedSequences);
        ValidateMethod(method, nameof(method));

        int n = alignedSequences.Count;
        var matrix = new double[n, n];

        for (int i = 0; i < n; i++)
        {
            for (int j = i + 1; j < n; j++)
            {
                double dist = CalculatePairwiseDistance(
                    alignedSequences[i], alignedSequences[j], method);
                matrix[i, j] = dist;
                matrix[j, i] = dist;
            }
        }

        return matrix;
    }

    /// <summary>
    /// Calculates the pairwise distance between two aligned nucleotide sequences.
    /// </summary>
    /// <remarks>
    /// <para>Sites are compared case-insensitively with <b>pairwise deletion</b>: a column is used only
    /// when both sequences carry one of A/C/G/T; gaps, IUPAC ambiguity codes and any other symbol
    /// exclude the column (as ape <c>dist.dna(pairwise.deletion = TRUE)</c> and scikit-bio's
    /// canonical-alphabet distances do). <c>U</c> is read as <c>T</c>, so RNA (and mixed DNA/RNA) input
    /// gives the DNA distances (EMBOSS <c>Ebases.iub</c> codes U as T; scikit-bio compares RNA U like any
    /// base; ape itself does not map U and would drop such columns). Consequently <see cref="DistanceMethod.Hamming"/> is the number
    /// of differences among comparable columns (ape model <c>"N"</c>), not the raw character Hamming
    /// distance of <c>SequenceExtensions.HammingDistance</c> / <c>ApproximateMatcher.HammingDistance</c>.</para>
    /// <para>p = differences / L (L = comparable columns); JC69 d = −¾·ln(1 − 4p/3) (Jukes &amp; Cantor 1969);
    /// K80 d = −½·ln((1 − 2P − Q)·√(1 − 2Q)) with P, Q the transition/transversion proportions (Kimura 1980).</para>
    /// <para>When L = 0 (no comparable column: empty, all-gap or all-ambiguous pair) p = 0/0 is undefined,
    /// so <see cref="DistanceMethod.PDistance"/>, <see cref="DistanceMethod.JukesCantor"/> and
    /// <see cref="DistanceMethod.Kimura2Parameter"/> return <see cref="double.NaN"/> (as ape and scikit-bio do);
    /// <see cref="DistanceMethod.Hamming"/> returns 0 (no difference was counted).
    /// When a JC69/K80 logarithm argument is ≤ 0 (saturation, e.g. p ≥ ¾) the result is
    /// <see cref="double.PositiveInfinity"/>.</para>
    /// </remarks>
    /// <exception cref="ArgumentNullException">A sequence is null.</exception>
    /// <exception cref="ArgumentException">The sequences differ in length.</exception>
    /// <exception cref="ArgumentOutOfRangeException">Undefined <paramref name="method"/> value.</exception>
    public static double CalculatePairwiseDistance(
        string seq1, string seq2, DistanceMethod method = DistanceMethod.JukesCantor)
    {
        ArgumentNullException.ThrowIfNull(seq1);
        ArgumentNullException.ThrowIfNull(seq2);
        ValidateMethod(method, nameof(method));
        if (seq1.Length != seq2.Length)
            throw new ArgumentException("Sequences must have the same length.");

        int differences = 0;
        int transitions = 0;
        int transversions = 0;
        int comparableSites = 0;

        for (int i = 0; i < seq1.Length; i++)
        {
            char c1 = NormalizeBase(seq1[i]);
            char c2 = NormalizeBase(seq2[i]);

            // Skip gaps and ambiguous bases (only compare A, C, G, T)
            if (c1 == '-' || c2 == '-') continue;
            if (!IsStandardBase(c1) || !IsStandardBase(c2)) continue;
            comparableSites++;

            if (c1 != c2)
            {
                differences++;
                if (IsTransition(c1, c2))
                    transitions++;
                else
                    transversions++;
            }
        }

        // No comparable site: the difference count is 0, but every proportion-based distance is
        // 0/0 and therefore undefined (ape dist.dna pairwise deletion and scikit-bio both yield NaN).
        if (comparableSites == 0)
            return method == DistanceMethod.Hamming ? 0 : double.NaN;

        double p = (double)differences / comparableSites;

        return method switch
        {
            DistanceMethod.Hamming => differences,
            DistanceMethod.PDistance => p,
            DistanceMethod.JukesCantor => JukesCantorDistance(p),
            DistanceMethod.Kimura2Parameter => Kimura2ParameterDistance(
                (double)transitions / comparableSites,
                (double)transversions / comparableSites),
            _ => throw new ArgumentOutOfRangeException(nameof(method), method, "Unknown DistanceMethod.")
        };
    }

    /// <summary>Upper-cases a site and reads uracil as thymine.</summary>
    private static char NormalizeBase(char c)
    {
        char upper = char.ToUpperInvariant(c);
        return upper == 'U' ? 'T' : upper;
    }

    private static bool IsStandardBase(char c) =>
        c == 'A' || c == 'C' || c == 'G' || c == 'T';

    private static bool IsTransition(char c1, char c2)
    {
        // Purines: A, G; Pyrimidines: C, T
        bool bothPurines = (c1 == 'A' || c1 == 'G') && (c2 == 'A' || c2 == 'G');
        bool bothPyrimidines = (c1 == 'C' || c1 == 'T') && (c2 == 'C' || c2 == 'T');
        return bothPurines || bothPyrimidines;
    }

    private static double JukesCantorDistance(double p)
    {
        // JC69 correction: d = -3/4 * ln(1 - 4p/3)
        double arg = 1 - (4 * p / 3);
        if (arg <= 0) return double.PositiveInfinity;
        return -0.75 * Math.Log(arg);
    }

    private static double Kimura2ParameterDistance(double s, double v)
    {
        // K80: d = -0.5 * ln((1 - 2S - V) * sqrt(1 - 2V))
        double arg1 = 1 - 2 * s - v;
        double arg2 = 1 - 2 * v;
        if (arg1 <= 0 || arg2 <= 0) return double.PositiveInfinity;
        return -0.5 * Math.Log(arg1 * Math.Sqrt(arg2));
    }

    /// <summary>
    /// Builds a tree using UPGMA (Unweighted Pair Group Method with Arithmetic Mean).
    /// Branch lengths are computed as incremental heights per the UPGMA definition:
    /// height(new_cluster) = d(i,j)/2; branch_length(child) = height(new) - height(child).
    /// Source: Wikipedia UPGMA, Sokal &amp; Michener (1958).
    /// </summary>
    private static PhyloNode BuildUPGMA(List<string> taxa, double[,] distMatrix)
    {
        int n = taxa.Count;

        var nodes = new Dictionary<int, PhyloNode>();
        var clusterSizes = new Dictionary<int, int>();
        var clusterHeights = new Dictionary<int, double>();

        // Initialize with leaf nodes (height 0)
        for (int i = 0; i < n; i++)
        {
            nodes[i] = new PhyloNode(taxa[i]);
            clusterSizes[i] = 1;
            clusterHeights[i] = 0.0;
        }

        // Working copy of the distance matrix; active cluster indices stay in ascending order
        var dist = (double[,])distMatrix.Clone();
        var active = Enumerable.Range(0, n).ToList();

        while (active.Count > 1)
        {
            // Find minimum distance pair (all distances are finite, see ValidateDistanceMatrix);
            // only the upper triangle a < b is read
            double minDist = double.PositiveInfinity;
            int minI = -1, minJ = -1;

            for (int ii = 0; ii < active.Count; ii++)
            {
                for (int jj = ii + 1; jj < active.Count; jj++)
                {
                    double d = dist[active[ii], active[jj]];
                    if (d < minDist)
                    {
                        minDist = d;
                        minI = active[ii];
                        minJ = active[jj];
                    }
                }
            }

            // New cluster height = d(i,j) / 2 (ultrametric property)
            double newHeight = minDist / 2;

            // Incremental branch lengths: height(new) - height(child)
            nodes[minI].BranchLength = Math.Max(0, newHeight - clusterHeights[minI]);
            nodes[minJ].BranchLength = Math.Max(0, newHeight - clusterHeights[minJ]);

            var newNode = new PhyloNode
            {
                Left = nodes[minI],
                Right = nodes[minJ]
            };

            // Update distances using UPGMA formula (proportional averaging)
            int newSize = clusterSizes[minI] + clusterSizes[minJ];
            foreach (int k in active)
            {
                if (k != minI && k != minJ)
                {
                    double newDist = (dist[minI, k] * clusterSizes[minI] + dist[minJ, k] * clusterSizes[minJ]) / newSize;
                    dist[k, minI] = newDist;
                    dist[minI, k] = newDist;
                }
            }

            // Replace minI with new cluster, remove minJ
            nodes[minI] = newNode;
            clusterSizes[minI] = newSize;
            clusterHeights[minI] = newHeight;
            active.Remove(minJ);
        }

        return nodes[active[0]];
    }

    /// <summary>
    /// Builds a tree using Neighbor-Joining algorithm.
    /// </summary>
    /// <remarks>
    /// Neighbor-Joining infers an <b>unrooted</b> tree, so the algorithm stops when three OTUs
    /// remain and connects them to a single central node — the characteristic
    /// <i>trifurcation</i> at the centre of the unrooted tree (Saitou &amp; Nei 1987; the
    /// three final branch lengths are obtained from the three pairwise distances via the
    /// standard additive system <c>L_ix = (d_ij + d_ik − d_jk)/2</c>). Under the N-ary
    /// <see cref="PhyloNode"/> model this final node carries three children rather than two,
    /// so an NJ tree round-trips through Newick as a genuine trifurcation.
    /// </remarks>
    private static PhyloNode BuildNeighborJoining(List<string> taxa, double[,] distMatrix)
    {
        int n = taxa.Count;
        var nodes = new List<PhyloNode>();

        // Initialize with leaf nodes
        for (int i = 0; i < n; i++)
        {
            nodes.Add(new PhyloNode(taxa[i]));
        }

        // Working distance matrix
        var dist = new double[n, n];
        Array.Copy(distMatrix, dist, distMatrix.Length);
        var active = Enumerable.Range(0, n).ToList();

        // Stop at three remaining OTUs: NJ yields an unrooted tree whose centre is a
        // trifurcation of the last three nodes (Saitou & Nei 1987).
        while (active.Count > 3)
        {
            int m = active.Count;

            // Calculate r values (sum of distances)
            var r = new double[n];
            foreach (int i in active)
            {
                r[i] = 0;
                foreach (int j in active)
                {
                    if (i != j) r[i] += dist[i, j];
                }
            }

            // Find minimum Q value
            double minQ = double.MaxValue;
            int minI = -1, minJ = -1;

            for (int ii = 0; ii < m; ii++)
            {
                for (int jj = ii + 1; jj < m; jj++)
                {
                    int i = active[ii];
                    int j = active[jj];
                    double q = (m - 2) * dist[i, j] - r[i] - r[j];
                    if (q < minQ)
                    {
                        minQ = q;
                        minI = i;
                        minJ = j;
                    }
                }
            }

            // Calculate branch lengths
            double distIJ = dist[minI, minJ];
            double branchI = (distIJ / 2) + (r[minI] - r[minJ]) / (2 * (m - 2));
            double branchJ = distIJ - branchI;

            // Create new node
            var newNode = new PhyloNode
            {
                Left = nodes[minI],
                Right = nodes[minJ]
            };

            // NJ may produce negative branch lengths (Wikipedia: INV-N02)
            nodes[minI].BranchLength = branchI;
            nodes[minJ].BranchLength = branchJ;

            // Update distances
            foreach (int k in active)
            {
                if (k != minI && k != minJ)
                {
                    double newDist = (dist[minI, k] + dist[minJ, k] - dist[minI, minJ]) / 2;
                    dist[minI, k] = newDist;
                    dist[k, minI] = newDist;
                }
            }

            nodes[minI] = newNode;
            active.Remove(minJ);
        }

        // Final step: connect the last three OTUs to one central node (NJ trifurcation).
        // The three branch lengths solve the additive 3-taxon system (Saitou & Nei 1987):
        //   L_i = (d_ij + d_ik − d_jk)/2, and symmetrically for j and k.
        if (active.Count == 3)
        {
            int i = active[0];
            int j = active[1];
            int k = active[2];

            double dij = dist[i, j];
            double dik = dist[i, k];
            double djk = dist[j, k];

            nodes[i].BranchLength = (dij + dik - djk) / 2;
            nodes[j].BranchLength = (dij + djk - dik) / 2;
            nodes[k].BranchLength = (dik + djk - dij) / 2;

            var root = new PhyloNode
            {
                Children = new List<PhyloNode> { nodes[i], nodes[j], nodes[k] }
            };

            return root;
        }

        // Two-taxon degenerate input: a single edge between the two leaves.
        if (active.Count == 2)
        {
            int i = active[0];
            int j = active[1];
            double branchLen = dist[i, j] / 2;

            var root = new PhyloNode
            {
                Children = new List<PhyloNode> { nodes[i], nodes[j] }
            };

            nodes[i].BranchLength = branchLen;
            nodes[j].BranchLength = branchLen;

            return root;
        }

        return nodes[active[0]];
    }

    /// <summary>
    /// Converts a tree to Newick format (PHYLIP / Olsen grammar), terminated by <c>;</c>.
    /// </summary>
    /// <remarks>
    /// <para>
    /// Leaf and internal labels are written so that they read back unchanged: a label containing
    /// a blank/whitespace, <c>( ) [ ] ' : ; ,</c> or <c>_</c> is single-quoted with <c>'</c>
    /// doubled (Olsen: unquoted labels may not contain those characters, and an unquoted
    /// underscore denotes a blank). Same quoting set as Biopython's and scikit-bio's writers
    /// combined.
    /// </para>
    /// <para>
    /// Branch lengths are written in the shortest invariant-culture form that parses back to the
    /// identical <see cref="double"/> (e.g. <c>0.1</c>, <c>1E-07</c>), so no precision is lost.
    /// The root's own length is written only when it is non-zero
    /// (<c>tree ==&gt; descendant_list [root_label] [: branch_length] ;</c>).
    /// </para>
    /// </remarks>
    /// <param name="node">Root of the tree; <c>null</c> yields an empty string.</param>
    /// <param name="includeBranchLengths">Whether to write <c>:length</c> annotations.</param>
    /// <exception cref="ArgumentException">A branch length to be written is NaN or infinite
    /// (Newick has no representation for it).</exception>
    public static string ToNewick(PhyloNode node, bool includeBranchLengths = true)
    {
        if (node == null) return "";

        var sb = new StringBuilder();
        AppendSubtree(node, sb, includeBranchLengths);
        if (includeBranchLengths && node.BranchLength != 0)
            AppendBranchLength(sb, node);
        sb.Append(';');
        return sb.ToString();
    }

    /// <summary>
    /// Writes a subtree (without the root's branch length). Uses an explicit stack, so the depth of
    /// the tree is limited by memory only.
    /// </summary>
    private static void AppendSubtree(PhyloNode root, StringBuilder sb, bool includeBranchLengths)
    {
        var path = new Stack<(PhyloNode Node, int NextChild)>();
        path.Push((root, 0));
        while (path.Count > 0)
        {
            var (node, next) = path.Pop();

            // N-ary: Internal → "(" BranchSet ")" Name, BranchSet being a comma-separated list of
            // Branch entries. A node with ≥3 children is a multifurcation.
            if (next < node.Children.Count)
            {
                sb.Append(next == 0 ? '(' : ',');
                path.Push((node, next + 1));
                path.Push((node.Children[next], 0));
                continue;
            }

            if (!node.IsLeaf)
                sb.Append(')');
            AppendLabel(sb, node.Name);
            if (includeBranchLengths && path.Count > 0)
                AppendBranchLength(sb, node);
        }
    }

    private static void AppendBranchLength(StringBuilder sb, PhyloNode node)
    {
        if (!double.IsFinite(node.BranchLength))
            throw new ArgumentException(
                $"Branch length of node '{node.Name}' is not finite; Newick cannot represent it.", nameof(node));

        sb.Append(':');
        sb.Append(node.BranchLength.ToString("R", CultureInfo.InvariantCulture));
    }

    private static void AppendLabel(StringBuilder sb, string label)
    {
        if (string.IsNullOrEmpty(label)) return;

        bool quote = false;
        foreach (char c in label)
        {
            if (char.IsWhiteSpace(c) || c is '(' or ')' or '[' or ']' or '\'' or ':' or ';' or ',' or '_')
            {
                quote = true;
                break;
            }
        }

        if (quote)
            sb.Append('\'').Append(label.Replace("'", "''")).Append('\'');
        else
            sb.Append(label);
    }

    /// <summary>
    /// Parses a Newick format tree string.
    /// Blanks, tabs, CR, LF and square-bracket comments (which may nest) are allowed between any
    /// two tokens and trees may span several lines — PHYLIP Newick spec (Felsenstein) and Olsen's
    /// grammar: "Comments are enclosed in square brackets and may appear anywhere newlines are
    /// permitted" — but never inside an unquoted label or a number. Single-quoted labels
    /// (<c>'...'</c>, <c>''</c> = literal quote) keep inner blanks, brackets and delimiters.
    /// Underscores in unquoted labels are kept as-is (as Biopython <c>Bio.Phylo</c> does); use
    /// <see cref="ParseNewick(string, bool)"/> for the PHYLIP underscore-is-blank convention.
    /// </summary>
    /// <remarks>
    /// The parser keeps the open descendant lists on an explicit stack, so any nesting depth is read
    /// (e.g. the ladder-shaped trees that UPGMA / Neighbor-Joining produce for thousands of taxa);
    /// time and memory are linear in the input length.
    /// </remarks>
    /// <param name="newick">One tree; the terminating <c>;</c> is optional.</param>
    /// <returns>The root node.</returns>
    /// <exception cref="ArgumentException">The input is null, empty or whitespace.</exception>
    /// <exception cref="FormatException">Unbalanced parentheses, trailing input, unterminated
    /// quoted label or comment, or a <c>:</c> not followed by a finite number.</exception>
    public static PhyloNode ParseNewick(string newick) => ParseNewick(newick, convertUnderscores: false);

    /// <summary>
    /// <see cref="ParseNewick(string)"/> with a choice of underscore convention.
    /// </summary>
    /// <param name="newick">One tree; the terminating <c>;</c> is optional.</param>
    /// <param name="convertUnderscores">When <c>true</c>, underscores in <em>unquoted</em> labels
    /// become blanks (PHYLIP: "an underscore character stands for a blank"; Olsen; scikit-bio's
    /// default <c>convert_underscores=True</c>). Quoted labels are never changed.</param>
    public static PhyloNode ParseNewick(string newick, bool convertUnderscores)
    {
        if (string.IsNullOrWhiteSpace(newick))
            throw new ArgumentException("Newick string is empty.");

        newick = newick.Trim();

        int pos = 0;
        var root = ParseDescendants(newick, ref pos, convertUnderscores);

        // Grammar alternative: Tree → Branch ";" (Olsen: tree ==> descendant_list [root_label] [:branch_length] ;)
        // Handle optional root branch length after the main subtree.
        ParseBranchLength(newick, ref pos, root);

        if (pos < newick.Length && newick[pos] == ';')
        {
            pos++;
            SkipNewickTrivia(newick, ref pos);
        }

        // Any remaining input is unconsumed trailing garbage and indicates a malformed tree.
        // Throw rather than silently ignoring it.
        if (pos < newick.Length)
            throw new FormatException(
                $"Malformed Newick string: unexpected trailing input '{newick[pos..]}' at position {pos}.");

        return root;
    }

    /// <summary>Parses one subtree (without its own branch length) using an explicit stack.</summary>
    private static PhyloNode ParseDescendants(string newick, ref int pos, bool convertUnderscores)
    {
        var open = new Stack<PhyloNode>(); // internal nodes whose descendant list is not closed yet

        while (true)
        {
            var node = new PhyloNode();
            SkipNewickTrivia(newick, ref pos);

            // N-ary descendant list: one or more children separated by commas. Newick grammar:
            // BranchSet → Branch | Branch "," BranchSet. A node with three or more children is a
            // genuine multifurcation (polytomy) and is parsed faithfully.
            if (pos < newick.Length && newick[pos] == '(')
            {
                pos++; // skip '('
                open.Push(node);
                continue; // parse the first child
            }

            // Leaf node
            node.Name = ParseLabel(newick, ref pos, convertUnderscores);
            node.Taxa.Add(node.Name);
            SkipNewickTrivia(newick, ref pos);

            // Attach the finished node to its parent, closing every descendant list that ends here.
            while (true)
            {
                if (open.Count == 0)
                    return node;

                // Parse branch length for this child
                ParseBranchLength(newick, ref pos, node);
                open.Peek().Children.Add(node);

                if (pos < newick.Length && newick[pos] == ',')
                {
                    pos++; // consume separator, parse the next child
                    break;
                }

                // Require the matching ')'. The Newick grammar (Olsen; Wikipedia) defines an
                // internal node as Internal → "(" BranchSet ")" Name: the closing parenthesis is
                // mandatory. An opened descendant list that is never closed (e.g. "(A,B" or
                // "((A,B);") is a malformed tree with unbalanced parentheses and must be rejected
                // rather than silently accepted as a (truncated/degenerate) tree.
                if (pos >= newick.Length || newick[pos] != ')')
                    throw new FormatException(
                        "Malformed Newick string: unbalanced parentheses — an opening '(' has no " +
                        $"matching ')' (unexpected end of descendant list at position {pos}).");
                pos++;
                SkipNewickTrivia(newick, ref pos);

                node = open.Pop();

                // Parse internal node name (if any)
                if (pos < newick.Length && newick[pos] != ':' && newick[pos] != ',' &&
                    newick[pos] != ')' && newick[pos] != ';')
                {
                    node.Name = ParseLabel(newick, ref pos, convertUnderscores);
                }
                SkipNewickTrivia(newick, ref pos);
            }
        }
    }

    /// <summary>Skips whitespace and (possibly nested) <c>[...]</c> comments between tokens.</summary>
    private static void SkipNewickTrivia(string newick, ref int pos)
    {
        int commentDepth = 0;
        int commentStart = 0;
        while (pos < newick.Length)
        {
            char c = newick[pos];
            if (c == '[')
            {
                if (commentDepth++ == 0) commentStart = pos;
            }
            else if (commentDepth > 0)
            {
                if (c == ']') commentDepth--;
            }
            else if (c is not (' ' or '\t' or '\r' or '\n'))
            {
                break;
            }
            pos++;
        }

        if (commentDepth > 0)
            throw new FormatException(
                $"Malformed Newick string: unterminated comment starting at position {commentStart}.");
    }

    private static string ParseLabel(string newick, ref int pos, bool convertUnderscores)
    {
        var sb = new StringBuilder();

        // Quoted label (Olsen: quoted_label ==> ' string '): inner blanks and metacharacters are
        // literal, '' is an escaped single quote.
        if (pos < newick.Length && newick[pos] == '\'')
        {
            int start = pos;
            pos++;
            while (true)
            {
                if (pos >= newick.Length)
                    throw new FormatException(
                        $"Malformed Newick string: unterminated quoted label starting at position {start}.");
                if (newick[pos] == '\'')
                {
                    if (pos + 1 < newick.Length && newick[pos + 1] == '\'')
                    {
                        sb.Append('\'');
                        pos += 2;
                        continue;
                    }
                    pos++;
                    break;
                }
                sb.Append(newick[pos++]);
            }
            return sb.ToString();
        }

        while (pos < newick.Length &&
               newick[pos] is not (' ' or '\t' or '\r' or '\n' or ':' or ',' or ')' or '(' or ';' or '['))
        {
            sb.Append(newick[pos]);
            pos++;
        }
        if (convertUnderscores)
            sb.Replace('_', ' ');
        return sb.ToString();
    }

    /// <summary>
    /// Reads an optional <c>: branch_length</c> at <paramref name="pos"/> into <paramref name="node"/>.
    /// </summary>
    private static void ParseBranchLength(string newick, ref int pos, PhyloNode node)
    {
        if (pos >= newick.Length || newick[pos] != ':')
            return;

        pos++;
        SkipNewickTrivia(newick, ref pos);

        int start = pos;
        while (pos < newick.Length &&
               newick[pos] is not (' ' or '\t' or '\r' or '\n' or ':' or ',' or ')' or '(' or ';' or '['))
            pos++;

        // Newick always uses '.' as the decimal separator regardless of the system locale
        // (Olsen: branch_length ==> signed_number | unsigned_number).
        if (!double.TryParse(newick.AsSpan(start, pos - start), NumberStyles.Float,
                CultureInfo.InvariantCulture, out double length) || !double.IsFinite(length))
            throw new FormatException(
                $"Malformed Newick string: invalid branch length '{newick[start..pos]}' at position {start}.");

        node.BranchLength = length;
        SkipNewickTrivia(newick, ref pos);
    }

    /// <summary>
    /// Gets all leaf (terminal) nodes of the tree in left-to-right (pre-order) traversal order.
    /// A leaf is a node with no children (<see cref="PhyloNode.IsLeaf"/>); in a phylogenetic tree
    /// the leaves are the taxa/operational taxonomic units.
    /// Source: a leaf is "a vertex with no children" (Tree (graph theory)); Biopython
    /// <c>Tree.get_terminals</c> returns "all of this tree's terminal (leaf) nodes".
    /// </summary>
    /// <param name="root">The root of the (sub)tree. A <c>null</c> root yields no leaves.</param>
    /// <returns>The leaf nodes; empty when <paramref name="root"/> is null.</returns>
    public static IEnumerable<PhyloNode> GetLeaves(PhyloNode root)
    {
        if (root == null) yield break;

        var pending = new Stack<PhyloNode>();
        pending.Push(root);
        while (pending.Count > 0)
        {
            var node = pending.Pop();
            if (node.IsLeaf)
            {
                yield return node;
                continue;
            }

            for (int c = node.Children.Count - 1; c >= 0; c--)
                pending.Push(node.Children[c]);
        }
    }

    /// <summary>
    /// The nodes of a (sub)tree in level order; the children of <c>Nodes[v]</c> are the consecutive
    /// entries starting at <c>FirstChild[v]</c>. Walking the list backwards therefore finishes every
    /// node after all of its children, without recursion (so tree depth is bounded by memory only).
    /// </summary>
    private static (List<PhyloNode> Nodes, List<int> FirstChild) Flatten(PhyloNode root)
    {
        var nodes = new List<PhyloNode> { root };
        var firstChild = new List<int>();
        for (int v = 0; v < nodes.Count; v++)
        {
            firstChild.Add(nodes.Count);
            nodes.AddRange(nodes[v].Children);
        }

        return (nodes, firstChild);
    }

    /// <summary>
    /// Calculates the total tree length: the sum of the branch lengths of every node in the
    /// (sub)tree rooted at <paramref name="root"/>. This is the quantity minimized by the
    /// minimum-evolution criterion (Rzhetsky &amp; Nei 1992).
    /// Source: DendroPy <c>Tree.length()</c> — "the sum of edge lengths of self"; Biopython
    /// <c>Tree.total_branch_length</c> — "the sum of all the branch lengths in this tree".
    /// </summary>
    /// <param name="root">The root of the (sub)tree.</param>
    /// <returns>
    /// The sum of all branch lengths; <c>0</c> for a null tree (no edges) and for a tree whose
    /// branch lengths are all zero. (DendroPy treats undefined edge lengths as 0; here the default
    /// <see cref="PhyloNode.BranchLength"/> is 0.)
    /// </returns>
    public static double CalculateTreeLength(PhyloNode root)
    {
        if (root == null) return 0;

        var (nodes, firstChild) = Flatten(root);
        var length = new double[nodes.Count];
        for (int v = nodes.Count - 1; v >= 0; v--)
        {
            double sum = nodes[v].BranchLength;
            for (int c = 0; c < nodes[v].Children.Count; c++)
                sum += length[firstChild[v] + c];
            length[v] = sum;
        }

        return length[0];
    }

    /// <summary>Height of an empty tree (no vertices), by convention.</summary>
    /// <remarks>
    /// "Conventionally, an empty tree (a tree with no vertices, if such are allowed) has depth and
    /// height −1." (Tree (graph theory) / Tree (abstract data type)).
    /// </remarks>
    private const int EmptyTreeHeight = -1;

    /// <summary>
    /// Gets the height (topological depth) of the tree: the number of edges on the longest
    /// downward path from <paramref name="root"/> to a leaf. The height of the tree is the height
    /// of its root.
    /// Source: "The height of a node is the length of the longest downward path to a leaf from that
    /// node. The height of the root is the height of the tree." (Tree (abstract data type)).
    /// </summary>
    /// <param name="root">The root of the tree.</param>
    /// <returns>
    /// The height in edges: <c>0</c> for a single-node (leaf-only) tree — "a tree with only a single
    /// node ... has depth and height zero" — and <c>-1</c> for a null/empty tree by the cited
    /// convention.
    /// </returns>
    public static int GetTreeDepth(PhyloNode root)
    {
        // Empty tree (null): height -1 by convention; a single leaf node has height 0.
        if (root == null) return EmptyTreeHeight;

        var (nodes, firstChild) = Flatten(root);
        var height = new int[nodes.Count];
        for (int v = nodes.Count - 1; v >= 0; v--)
        {
            for (int c = 0; c < nodes[v].Children.Count; c++)
                height[v] = Math.Max(height[v], 1 + height[firstChild[v] + c]);
        }

        return height[0];
    }

    /// <summary>
    /// Calculates the Robinson–Foulds distance between two <b>rooted</b> trees: the size of the
    /// symmetric difference of their sets of non-trivial clades (clusters).
    /// </summary>
    /// <remarks>
    /// <para>
    /// A clade is the set of leaf names below an internal node; single leaves and the full taxon
    /// set are trivial and excluded. Branch lengths are ignored. A multifurcation contributes only
    /// its own clade, and a node with a single child adds none.
    /// </para>
    /// <para>
    /// Computed with the linear-time interval (cluster-table) method of Day (1985): leaves are
    /// numbered in the depth-first order of the first tree, so each of its clades is a contiguous
    /// interval; a clade of the second tree is shared iff its numbers form such an interval.
    /// </para>
    /// <para>
    /// The metric is defined on trees over one set of uniquely labelled leaves (Robinson &amp; Foulds
    /// 1981), as enforced by ape <c>dist.topo</c> and phangorn <c>RF.dist</c>. Names are compared
    /// ordinally.
    /// </para>
    /// </remarks>
    /// <param name="tree1">Root of the first tree.</param>
    /// <param name="tree2">Root of the second tree.</param>
    /// <returns>The rooted RF distance (non-negative; even when both trees are binary).</returns>
    /// <exception cref="ArgumentNullException">Either tree is null.</exception>
    /// <exception cref="ArgumentException">A tree repeats a leaf name, or the two trees do not
    /// have identical leaf sets.</exception>
    public static int RobinsonFouldsDistance(PhyloNode tree1, PhyloNode tree2)
    {
        ArgumentNullException.ThrowIfNull(tree1);
        ArgumentNullException.ThrowIfNull(tree2);

        var (leaves1, _) = GetComparableLeaves(tree1, tree2);

        // Rooted at the given roots; a clade is trivial when it is one leaf or all n leaves.
        return ClusterSymmetricDifference(tree1, tree2, maxClusterSize: leaves1.Count - 1);
    }

    /// <summary>
    /// Returns the leaves of both trees after checking the precondition of the Robinson–Foulds
    /// metric: unique leaf names in each tree and the same leaf set in both.
    /// </summary>
    private static (List<PhyloNode> Leaves1, List<PhyloNode> Leaves2) GetComparableLeaves(
        PhyloNode tree1, PhyloNode tree2)
    {
        var leaves1 = GetLeaves(tree1).ToList();
        var leaves2 = GetLeaves(tree2).ToList();

        var names1 = new HashSet<string>(StringComparer.Ordinal);
        if (!leaves1.All(l => names1.Add(l.Name)))
            throw new ArgumentException("Leaf names must be unique within a tree.", nameof(tree1));

        var names2 = new HashSet<string>(StringComparer.Ordinal);
        if (!leaves2.All(l => names2.Add(l.Name)))
            throw new ArgumentException("Leaf names must be unique within a tree.", nameof(tree2));

        if (!names1.SetEquals(names2))
            throw new ArgumentException(
                "Robinson–Foulds distance is only defined for trees over the same leaf set.", nameof(tree2));

        return (leaves1, leaves2);
    }

    /// <summary>
    /// Day (1985): number of clusters of size 2..<paramref name="maxClusterSize"/> present in exactly
    /// one of the two trees. With <paramref name="referenceLeaf"/> set, both trees are first read
    /// as rooted at that leaf, which turns every unrooted split into the cluster on the far side.
    /// </summary>
    private static int ClusterSymmetricDifference(
        PhyloNode tree1, PhyloNode tree2, int maxClusterSize, string? referenceLeaf = null)
    {
        var index = new Dictionary<string, int>(StringComparer.Ordinal);

        // First tree assigns the leaf numbers, so each of its clusters is an interval [min, max].
        var table = new HashSet<(int Min, int Max)>();
        foreach (var (min, max, _) in CollectClusters(tree1, index, maxClusterSize, referenceLeaf))
            table.Add((min, max));

        int count2 = 0, shared = 0;
        foreach (var (min, max, size) in CollectClusters(tree2, index, maxClusterSize, referenceLeaf))
        {
            count2++;
            if (max - min + 1 == size && table.Contains((min, max)))
                shared++;
        }

        return table.Count + count2 - 2 * shared;
    }

    /// <summary>
    /// Enumerates the distinct non-trivial clusters of a tree (smallest and largest leaf number and
    /// size), numbering unseen leaf names in depth-first order. Iterative, so depth is unbounded.
    /// </summary>
    private static List<(int Min, int Max, int Size)> CollectClusters(
        PhyloNode root, Dictionary<string, int> index, int maxClusterSize, string? referenceLeaf)
    {
        // Undirected view of the tree, so that it can be traversed from any vertex.
        var vertices = new List<PhyloNode> { root };
        var neighbours = new List<List<int>> { new() };
        int start = 0;
        for (int v = 0; v < vertices.Count; v++)
        {
            if (referenceLeaf != null && vertices[v].IsLeaf && vertices[v].Name == referenceLeaf)
                start = v;

            foreach (var child in vertices[v].Children)
            {
                neighbours[v].Add(vertices.Count);
                neighbours.Add(new List<int> { v });
                vertices.Add(child);
            }
        }

        var parent = new int[vertices.Count];
        var order = new List<int>(vertices.Count);
        var stack = new Stack<int>();
        parent[start] = -1;
        stack.Push(start);
        while (stack.Count > 0)
        {
            int v = stack.Pop();
            order.Add(v);

            if (v != start && vertices[v].IsLeaf && !index.ContainsKey(vertices[v].Name))
                index.Add(vertices[v].Name, index.Count);

            foreach (int w in neighbours[v])
            {
                if (w == parent[v]) continue;
                parent[w] = v;
                stack.Push(w);
            }
        }

        var min = new int[vertices.Count];
        var max = new int[vertices.Count];
        var size = new int[vertices.Count];
        var branches = new int[vertices.Count];
        Array.Fill(min, int.MaxValue);
        var clusters = new List<(int Min, int Max, int Size)>();

        // Reverse preorder: every vertex is finished before its parent.
        for (int k = order.Count - 1; k >= 0; k--)
        {
            int v = order[k];
            if (v != start && vertices[v].IsLeaf)
            {
                min[v] = max[v] = index[vertices[v].Name];
                size[v] = 1;
            }
            else if (branches[v] >= 2 && size[v] >= 2 && size[v] <= maxClusterSize)
            {
                // Only branching vertices: a unary vertex repeats the cluster below it.
                clusters.Add((min[v], max[v], size[v]));
            }

            int p = parent[v];
            if (p < 0 || size[v] == 0) continue;
            min[p] = Math.Min(min[p], min[v]);
            max[p] = Math.Max(max[p], max[v]);
            size[p] += size[v];
            branches[p]++;
        }

        return clusters;
    }

    /// <summary>
    /// Calculates the <b>unrooted</b> Robinson–Foulds distance between two trees,
    /// as the symmetric difference of their sets of non-trivial <i>bipartitions</i>
    /// (splits) — the original Robinson &amp; Foulds (1981) metric.
    /// </summary>
    /// <remarks>
    /// <para>
    /// This is an additive alternative to <see cref="RobinsonFouldsDistance"/>, which
    /// compares rooted <i>clades</i>. Removing any internal edge of a tree partitions
    /// the leaf set into two complementary subsets; that unordered pair is a
    /// <i>bipartition</i> (split). The unrooted RF distance is
    /// <c>RF = |A\B| + |B\A|</c> over the bipartition sets A = splits(T1), B = splits(T2).
    /// </para>
    /// <para>
    /// <b>Root invariance.</b> A bipartition is an <i>unordered</i> {S, complement} pair,
    /// so it does not depend on where the tree is rooted. Two binary rooted trees that
    /// describe the same unrooted topology but are rooted on different edges therefore
    /// have unrooted RF = 0, even though their rooted-clade RF can be non-zero. This is the
    /// distinguishing behaviour of this metric.
    /// </para>
    /// <para>
    /// <b>Trivial splits are excluded.</b> Splits induced by terminal (leaf) edges —
    /// a single leaf versus all-but-one — are shared by every tree on the same taxa and
    /// carry no topological information, so only splits with at least 2 leaves on each side
    /// are counted. A <see cref="PhyloNode"/> tree is read as unrooted by ignoring the root
    /// placement: both trees are re-rooted at the same leaf and compared with the linear-time
    /// method of Day (1985). Multifurcations are allowed. Leaf names are compared ordinally.
    /// </para>
    /// </remarks>
    /// <param name="tree1">First tree.</param>
    /// <param name="tree2">Second tree.</param>
    /// <returns>The unrooted RF distance (non-negative; even when both trees are binary).</returns>
    /// <exception cref="ArgumentNullException">Either tree is null.</exception>
    /// <exception cref="ArgumentException">
    /// Either tree has fewer than 3 leaves (no non-trivial split is possible) or repeats a leaf
    /// name, or the two trees do not have identical leaf sets (the RF metric is only defined on a
    /// common taxon set).
    /// </exception>
    public static int CalculateUnrootedRobinsonFoulds(PhyloNode tree1, PhyloNode tree2)
    {
        ArgumentNullException.ThrowIfNull(tree1);
        ArgumentNullException.ThrowIfNull(tree2);

        if (GetLeaves(tree1).Take(3).Count() < 3 || GetLeaves(tree2).Take(3).Count() < 3)
            throw new ArgumentException(
                "Unrooted Robinson–Foulds distance requires at least 3 leaves per tree " +
                "(no non-trivial bipartition exists below that).");

        var (leaves1, _) = GetComparableLeaves(tree1, tree2);

        // Seen from the reference leaf, a split with >= 2 leaves on each side is a cluster of
        // 2..n-2 of the other leaves.
        return ClusterSymmetricDifference(
            tree1, tree2, maxClusterSize: leaves1.Count - 2, referenceLeaf: leaves1[0].Name);
    }

    /// <summary>
    /// Calculates the <b>normalized</b> unrooted Robinson–Foulds distance:
    /// <c>RF / (2n − 6)</c>, where <c>n</c> is the number of leaves. The denominator is the
    /// maximum possible unrooted RF for two fully-resolved (binary) trees on <c>n</c> leaves
    /// (each has <c>n − 3</c> internal edges, so the symmetric difference is at most
    /// <c>2(n − 3) = 2n − 6</c>). The result is in [0, 1] for binary trees.
    /// </summary>
    /// <param name="tree1">First tree.</param>
    /// <param name="tree2">Second tree.</param>
    /// <returns>Normalized RF in [0, 1] for binary trees; 0 when n &lt; 4 (no internal split possible).</returns>
    /// <exception cref="ArgumentNullException">Either tree is null.</exception>
    /// <exception cref="ArgumentException">Fewer than 3 leaves, or mismatched leaf sets.</exception>
    public static double CalculateNormalizedUnrootedRobinsonFoulds(PhyloNode tree1, PhyloNode tree2)
    {
        int rf = CalculateUnrootedRobinsonFoulds(tree1, tree2);

        int n = GetLeaves(tree1).Count();
        int denominator = 2 * n - 6;
        // n == 3 ⇒ denominator 0: only one unrooted topology exists, RF is always 0.
        if (denominator <= 0) return 0.0;

        return (double)rf / denominator;
    }

    /// <summary>
    /// Finds the most recent common ancestor of two taxa (leaf names, compared ordinally).
    /// Returns null when the root is null or either taxon does not exist in the tree.
    /// </summary>
    /// <exception cref="ArgumentException">A queried name labels more than one leaf, so the taxon
    /// (and hence the ancestor) is ambiguous.</exception>
    public static PhyloNode? FindMRCA(PhyloNode root, string taxon1, string taxon2)
    {
        if (root == null) return null;

        int matches1 = 0, matches2 = 0;
        foreach (var leaf in GetLeaves(root))
        {
            if (leaf.Name == taxon1) matches1++;
            if (leaf.Name == taxon2) matches2++;
        }

        if (matches1 > 1 || matches2 > 1)
            throw new ArgumentException(
                $"Taxon name '{(matches1 > 1 ? taxon1 : taxon2)}' labels more than one leaf.",
                matches1 > 1 ? nameof(taxon1) : nameof(taxon2));
        if (matches1 == 0 || matches2 == 0) return null;

        return FindMRCAInternal(root, taxon1, taxon2);
    }

    private static PhyloNode? FindMRCAInternal(PhyloNode root, string taxon1, string taxon2)
    {
        // The MRCA is the deepest node whose subtree contains both taxa. Bottom-up, each node gets
        // the hit of its subtree: if two (or more) distinct children have one, the split between the
        // taxa happens here; if exactly one has, that hit is propagated upward.
        var (nodes, firstChild) = Flatten(root);
        var hits = new PhyloNode?[nodes.Count];
        for (int v = nodes.Count - 1; v >= 0; v--)
        {
            var node = nodes[v];
            if (node.IsLeaf)
            {
                hits[v] = node.Name == taxon1 || node.Name == taxon2 ? node : null;
                continue;
            }

            for (int c = 0; c < node.Children.Count; c++)
            {
                var childHit = hits[firstChild[v] + c];
                if (childHit == null) continue;
                if (hits[v] != null)
                {
                    hits[v] = node;
                    break;
                }
                hits[v] = childHit;
            }
        }

        return hits[0];
    }

    /// <summary>
    /// Calculates the patristic distance (tree path length) between two taxa: the sum of the branch
    /// lengths on the path joining them (the branch above their MRCA is not part of it).
    /// Returns <see cref="double.NaN"/> when either taxon is missing.
    /// </summary>
    /// <exception cref="ArgumentException">A queried name labels more than one leaf.</exception>
    public static double PatristicDistance(PhyloNode root, string taxon1, string taxon2)
    {
        var mrca = FindMRCA(root, taxon1, taxon2);
        if (mrca == null) return double.NaN;

        double dist1 = DistanceToTaxon(mrca, taxon1);
        double dist2 = DistanceToTaxon(mrca, taxon2);

        return dist1 + dist2;
    }

    /// <summary>
    /// Sum of the branch lengths from the leaf <paramref name="taxon"/> up to (excluding)
    /// <paramref name="ancestor"/>; <see cref="double.NaN"/> when the leaf is not below it.
    /// </summary>
    private static double DistanceToTaxon(PhyloNode ancestor, string taxon)
    {
        var (nodes, firstChild) = Flatten(ancestor);
        var parent = new int[nodes.Count];
        for (int v = 0; v < nodes.Count; v++)
        {
            for (int c = 0; c < nodes[v].Children.Count; c++)
                parent[firstChild[v] + c] = v;
        }

        int leaf = nodes.FindIndex(n => n.IsLeaf && n.Name == taxon);
        if (leaf < 0) return double.NaN;

        double distance = 0;
        for (int v = leaf; v != 0; v = parent[v])
            distance += nodes[v].BranchLength;

        return distance;
    }

    /// <summary>Default number of bootstrap replicates (Felsenstein 1985 uses ≈100+ replicates).</summary>
    private const int DefaultBootstrapReplicates = 100;

    /// <summary>
    /// Default RNG seed for the column-resampling step. Fixed so that, for a given
    /// alignment and parameters, the returned support values are reproducible.
    /// </summary>
    private const int DefaultBootstrapSeed = 42;

    /// <summary>
    /// Felsenstein's phylogenetic bootstrap: estimates branch support by resampling
    /// alignment columns (sites) with replacement and rebuilding the tree on each replicate.
    /// </summary>
    /// <remarks>
    /// <para>
    /// Each replicate keeps all taxa and draws as many columns as the alignment has, with replacement
    /// (Felsenstein 1985), then rebuilds the tree with the same distance and tree methods. The support
    /// of a branch of the reference (original-data) tree is the proportion of replicate trees that
    /// contain it, in [0,1] (Lemoine et al. 2018; multiply by 100 for the percentage).
    /// </para>
    /// <para>
    /// What a "branch" is follows the rootedness of the tree, as ape <c>boot.phylo</c>
    /// (<c>rooted = is.rooted(phy)</c>) does: a <see cref="TreeMethod.UPGMA"/> tree is rooted, so
    /// <b>clades</b> are counted; a <see cref="TreeMethod.NeighborJoining"/> tree is unrooted, so
    /// <b>bipartitions</b> (splits) are counted, independently of where a replicate tree happens to be
    /// drawn from. A split is reported under the leaf set below that node of the reference tree.
    /// </para>
    /// <para>
    /// With <paramref name="jumble"/> (default, as ape <c>boot.phylo(jumble = TRUE)</c>) the order of
    /// the taxa is randomized in each replicate, so that ties in the distances are not always broken in
    /// favour of the input order, which would inflate the support of branches the data do not resolve.
    /// </para>
    /// <para>
    /// Keys are the leaf names of the clade in ordinal order joined by <c>|</c>. A name that contains
    /// <c>|</c> or begins with <c>'</c> is written in single quotes with inner quotes doubled, so a key
    /// always identifies one leaf set. The map is empty when the tree has no non-trivial branch
    /// (fewer than 3 taxa, or fewer than 4 for Neighbor-Joining).
    /// </para>
    /// </remarks>
    /// <param name="sequences">Named aligned sequences (≥2, equal length).</param>
    /// <param name="replicates">Number of bootstrap replicates (≥1).</param>
    /// <param name="distanceMethod">Distance method used to build each tree.</param>
    /// <param name="treeMethod">Tree-construction method used for the reference and replicate trees.</param>
    /// <param name="seed">RNG seed; a fixed value makes results reproducible.</param>
    /// <param name="jumble">Randomize the taxon order in each replicate (tie-breaking).</param>
    /// <returns>Map from clade key to bootstrap support in [0,1].</returns>
    /// <exception cref="ArgumentNullException">When <paramref name="sequences"/> is null.</exception>
    /// <exception cref="ArgumentException">When fewer than 2 sequences are supplied, <paramref name="replicates"/> &lt; 1,
    /// or the alignment or a resampled replicate yields a non-finite distance (see <see cref="BuildTree"/>).</exception>
    public static IReadOnlyDictionary<string, double> Bootstrap(
        IReadOnlyDictionary<string, string> sequences,
        int replicates = DefaultBootstrapReplicates,
        DistanceMethod distanceMethod = DistanceMethod.JukesCantor,
        TreeMethod treeMethod = TreeMethod.UPGMA,
        int seed = DefaultBootstrapSeed,
        bool jumble = true)
    {
        ArgumentNullException.ThrowIfNull(sequences);
        if (sequences.Count < 2)
            throw new ArgumentException("At least 2 sequences required.", nameof(sequences));
        if (replicates < 1)
            throw new ArgumentException("At least 1 replicate required.", nameof(replicates));

        // Build reference tree (validates the alignment).
        var refTree = BuildTree(sequences, distanceMethod, treeMethod);

        var taxa = sequences.Keys.ToList();
        var seqs = sequences.Values.ToList();
        int alignmentLength = seqs[0].Length;

        // Neighbor-Joining trees are unrooted: compare splits, read from a fixed reference leaf.
        bool unrooted = treeMethod == TreeMethod.NeighborJoining;
        string? referenceLeaf = unrooted ? taxa[0] : null;
        int maxClusterSize = taxa.Count - (unrooted ? 2 : 1);

        // Day (1985): leaves numbered along the reference tree, so each of its clusters is an interval.
        var index = new Dictionary<string, int>(StringComparer.Ordinal);
        CollectClusters(refTree.Root, index, maxClusterSize, referenceLeaf);
        var branches = GetReferenceBranches(refTree.Root, index, maxClusterSize, referenceLeaf);
        var supportCounts = branches.Keys.ToDictionary(interval => interval, _ => 0);

        var random = new Random(seed);
        var order = Enumerable.Range(0, taxa.Count).ToArray();
        var columns = new int[alignmentLength];
        var sb = new StringBuilder(alignmentLength);

        for (int rep = 0; rep < replicates; rep++)
        {
            // Resample alignmentLength columns with replacement (Felsenstein 1985:
            // pseudo-alignments are the same size as the original).
            for (int i = 0; i < alignmentLength; i++)
                columns[i] = random.Next(alignmentLength);

            if (jumble)
                random.Shuffle(order);

            var repTaxa = new List<string>(taxa.Count);
            var repSeqs = new List<string>(taxa.Count);
            foreach (int t in order)
            {
                sb.Clear();
                foreach (int col in columns)
                    sb.Append(seqs[t][col]);
                repTaxa.Add(taxa[t]);
                repSeqs.Add(sb.ToString());
            }

            // Build tree from resampled data
            var bootTree = BuildTreeFromMatrix(
                repTaxa, CalculateDistanceMatrix(repSeqs, distanceMethod), treeMethod);

            foreach (var (min, max, size) in CollectClusters(bootTree.Root, index, maxClusterSize, referenceLeaf))
            {
                if (max - min + 1 == size && supportCounts.ContainsKey((min, max)))
                    supportCounts[(min, max)]++;
            }
        }

        // Convert to proportions
        return supportCounts.ToDictionary(
            kvp => branches[kvp.Key],
            kvp => (double)kvp.Value / replicates,
            StringComparer.Ordinal);
    }

    /// <summary>
    /// The non-trivial branches of the reference tree: the interval of each one in the leaf numbering
    /// (for an unrooted tree, of the side without <paramref name="referenceLeaf"/>) and its output key.
    /// </summary>
    private static Dictionary<(int Min, int Max), string> GetReferenceBranches(
        PhyloNode root, Dictionary<string, int> index, int maxClusterSize, string? referenceLeaf)
    {
        var branches = new Dictionary<(int Min, int Max), string>();
        var pending = new Stack<PhyloNode>();
        pending.Push(root);
        while (pending.Count > 0)
        {
            var node = pending.Pop();
            foreach (var child in node.Children)
                pending.Push(child);

            var clade = GetLeaves(node).Select(l => l.Name).ToHashSet(StringComparer.Ordinal);
            if (clade.Count < 2 || clade.Count > maxClusterSize)
                continue;

            IEnumerable<string> side = referenceLeaf != null && clade.Contains(referenceLeaf)
                ? index.Keys.Where(name => !clade.Contains(name))
                : clade;
            var numbers = side.Select(name => index[name]).ToList();
            branches[(numbers.Min(), numbers.Max())] = FormatCladeKey(clade);
        }

        return branches;
    }

    /// <summary>Ordinally sorted, <c>|</c>-joined leaf names; names that would be ambiguous are quoted.</summary>
    private static string FormatCladeKey(IEnumerable<string> names) =>
        string.Join("|", names
            .OrderBy(n => n, StringComparer.Ordinal)
            .Select(n => n.Contains('|') || n.StartsWith('\'') ? "'" + n.Replace("'", "''") + "'" : n));
}
