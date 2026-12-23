namespace Seqeron.Genomics.Infrastructure
{
    /// <summary>
    /// Community detection by modularity optimisation: the method of Blondel VD, Guillaume J-L, Lambiotte R, Lefebvre E
    /// (2008), "Fast unfolding of communities in large networks", J Stat Mech P10008 (the Louvain algorithm).
    /// </summary>
    public static class LouvainCommunities
    {
        // Below this gain of modularity a further aggregation level is not worth making (value used by networkx).
        private const double MinModularityGain = 1e-7;

        /// <summary>
        /// Partitions the nodes of an undirected, unweighted graph.
        /// </summary>
        /// <param name="nodeCount">Number of nodes; they are numbered from 0.</param>
        /// <param name="edges">Edges between different nodes, each listed once.</param>
        /// <returns>Community of every node, numbered from 0 in the order of their first node. A node without edges is a
        /// community of its own.</returns>
        /// <remarks>Phase 1 moves single nodes to the neighbouring community with the largest gain of modularity until none
        /// can be improved; phase 2 makes every community a node of a new graph; both repeat until the modularity stops
        /// rising. The published method visits the nodes in arbitrary order. Here the order is that of their numbers and a
        /// tie keeps the node where it is or goes to the community met first, so the result is reproducible.</remarks>
        /// <exception cref="ArgumentNullException"><paramref name="edges"/> is null.</exception>
        /// <exception cref="ArgumentOutOfRangeException"><paramref name="nodeCount"/> is negative.</exception>
        /// <exception cref="ArgumentException">An edge is a loop or names a node that does not exist.</exception>
        public static int[] Find(int nodeCount, IReadOnlyList<(int A, int B)> edges)
        {
            ArgumentOutOfRangeException.ThrowIfNegative(nodeCount);
            ArgumentNullException.ThrowIfNull(edges);
            foreach (var (a, b) in edges)
            {
                if (a < 0 || b < 0 || a >= nodeCount || b >= nodeCount || a == b)
                    throw new ArgumentException($"({a}, {b}) is not an edge between two nodes of the graph.", nameof(edges));
            }

            int[] membership = Enumerable.Range(0, nodeCount).ToArray();
            if (edges.Count == 0)
                return membership;

            var graph = Graph.FromEdges(nodeCount, edges);
            double modularity = graph.Modularity(membership);
            while (true)
            {
                int[] communities = RenumberByFirstNode(graph.MoveNodes());
                double improved = graph.Modularity(communities);
                if (improved - modularity <= MinModularityGain)
                    return RenumberByFirstNode(membership);

                modularity = improved;
                for (int i = 0; i < nodeCount; i++)
                    membership[i] = communities[membership[i]];
                graph = graph.Aggregate(communities);
            }
        }

        private static int[] RenumberByFirstNode(int[] communities)
        {
            var numbers = new Dictionary<int, int>();
            foreach (int c in communities)
                numbers.TryAdd(c, numbers.Count);
            return communities.Select(c => numbers[c]).ToArray();
        }

        /// <summary>Weighted graph in compressed rows; a self-loop is kept apart as the weight inside a merged node.</summary>
        private sealed class Graph(int[] rowStart, int[] neighbours, double[] weights, double[] inner)
        {
            private readonly double[] _degree = Enumerable.Range(0, inner.Length)
                .Select(i => 2 * inner[i] + weights.AsSpan(rowStart[i], rowStart[i + 1] - rowStart[i]).ToArray().Sum())
                .ToArray();

            private int NodeCount => inner.Length;

            internal static Graph FromEdges(int nodeCount, IReadOnlyList<(int A, int B)> edges)
            {
                var rowStart = new int[nodeCount + 1];
                foreach (var (a, b) in edges)
                {
                    rowStart[a + 1]++;
                    rowStart[b + 1]++;
                }

                for (int i = 0; i < nodeCount; i++)
                    rowStart[i + 1] += rowStart[i];

                var next = rowStart[..nodeCount];
                var neighbours = new int[rowStart[nodeCount]];
                foreach (var (a, b) in edges)
                {
                    neighbours[next[a]++] = b;
                    neighbours[next[b]++] = a;
                }

                var weights = new double[neighbours.Length];
                Array.Fill(weights, 1);
                return new Graph(rowStart, neighbours, weights, new double[nodeCount]);
            }

            /// <summary>Q = Σ over communities of (weight inside / m − (total degree / 2m)²).</summary>
            internal double Modularity(int[] community)
            {
                double twoM = _degree.Sum();
                var inside = new double[NodeCount];
                var total = new double[NodeCount];
                for (int i = 0; i < NodeCount; i++)
                {
                    total[community[i]] += _degree[i];
                    inside[community[i]] += 2 * inner[i];
                    for (int e = rowStart[i]; e < rowStart[i + 1]; e++)
                    {
                        if (community[neighbours[e]] == community[i])
                            inside[community[i]] += weights[e];
                    }
                }

                return inside.Zip(total, (w, d) => w / twoM - d / twoM * (d / twoM)).Sum();
            }

            /// <summary>Phase 1: local moves until no single move raises the modularity.</summary>
            internal int[] MoveNodes()
            {
                double twoM = _degree.Sum();
                int[] community = Enumerable.Range(0, NodeCount).ToArray();
                double[] total = [.. _degree];
                var linkWeight = new double[NodeCount];
                var linked = new List<int>();

                bool moved = true;
                while (moved)
                {
                    moved = false;
                    for (int i = 0; i < NodeCount; i++)
                    {
                        int home = community[i];
                        linked.Clear();
                        for (int e = rowStart[i]; e < rowStart[i + 1]; e++)
                        {
                            int c = community[neighbours[e]];
                            if (linkWeight[c] == 0)
                                linked.Add(c);
                            linkWeight[c] += weights[e];
                        }

                        total[home] -= _degree[i];
                        int best = home;
                        double bestGain = Gain(home);
                        foreach (int c in linked)
                        {
                            double gain = Gain(c);
                            if (gain > bestGain + 1e-12 * twoM)
                                (best, bestGain) = (c, gain);
                        }

                        total[best] += _degree[i];
                        community[i] = best;
                        moved |= best != home;
                        foreach (int c in linked)
                            linkWeight[c] = 0;

                        // Blondel et al. eq. 2 without the terms that do not depend on the target community.
                        double Gain(int c) => linkWeight[c] - total[c] * _degree[i] / twoM;
                    }
                }

                return community;
            }

            /// <summary>Phase 2: one node per community.</summary>
            internal Graph Aggregate(int[] community)
            {
                int count = community.Max() + 1;
                var newInner = new double[count];
                var links = Enumerable.Range(0, count).Select(_ => new SortedDictionary<int, double>()).ToArray();
                for (int i = 0; i < NodeCount; i++)
                {
                    int c = community[i];
                    newInner[c] += inner[i];
                    for (int e = rowStart[i]; e < rowStart[i + 1]; e++)
                    {
                        int d = community[neighbours[e]];
                        if (d == c)
                            newInner[c] += weights[e] / 2;
                        else
                            links[c][d] = links[c].GetValueOrDefault(d) + weights[e];
                    }
                }

                var starts = new int[count + 1];
                for (int c = 0; c < count; c++)
                    starts[c + 1] = starts[c] + links[c].Count;
                return new Graph(
                    starts, links.SelectMany(l => l.Keys).ToArray(), links.SelectMany(l => l.Values).ToArray(), newInner);
            }
        }
    }
}
