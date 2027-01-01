using System.Globalization;
using System.Text;

namespace Seqeron.Genomics.Alignment;

// ASSEMBLY-SCAFFOLD-001 R25a: ABySS 2.3.7 SimpleGraph (SimpleGraph/SimpleGraph.cpp) on the shared constrained search, verified against the real binary.

/// <summary>Options of <see cref="SequenceAssembler.AbyssSimpleGraph"/>.</summary>
/// <param name="K"><c>-k</c> (required).</param>
/// <param name="MinPairs"><c>-n</c>: estimates with fewer pairs are ignored (default 0).</param>
/// <param name="SeedLength"><c>-s</c>: seed contigs shorter than this are skipped (default 0).</param>
/// <param name="DistanceError"><c>-d</c>: acceptable error added to three standard deviations (default 6).</param>
/// <param name="Scaffold"><c>--scaffold</c> (default): write paths with an ambiguous middle as <c>prefix mN suffix</c>.</param>
/// <param name="Extend"><c>--extend</c>: extend unambiguous paths (default off).</param>
/// <param name="MaxCost"><c>--max-cost</c>: the number of vertices the constrained search of one seed may visit before it gives up ("Too complex"; default 100000). The binary reads it as <c>unsigned</c> (−1 = 4294967295).</param>
public sealed record AbyssSimpleGraphOptions(int K, int MinPairs = 0, int SeedLength = 0, int DistanceError = 6, bool Scaffold = true, bool Extend = false, uint MaxCost = 100000);

/// <summary>Output of <see cref="SequenceAssembler.AbyssSimpleGraph"/>.</summary>
/// <param name="Paths">The <c>-o</c> file: seed name and path.</param>
/// <param name="Stdout">The statistics written to standard output.</param>
public sealed record AbyssSimpleGraphResult(IReadOnlyList<(string Id, string Path)> Paths, string Stdout);

public static partial class SequenceAssembler
{
    /// <summary>
    /// ABySS 2.3.7 <c>SimpleGraph -k K [-n N] [-s S] [-d D] [--no-scaffold] [--extend] [--max-cost=C] -j1 -o OUT ADJ DIST</c>: for every seed contig, searches the contig graph for the paths that reach all of its
    /// distance estimates within the allowed error; a unique path is emitted, several paths are collapsed to their common prefix and suffix around an <c>N</c> node.
    /// </summary>
    /// <param name="graphText">The contig graph (any ABySS format).</param>
    /// <param name="distText">The distance estimates (<c>.dist</c>).</param>
    /// <param name="options">The command line options.</param>
    public static AbyssSimpleGraphResult AbyssSimpleGraph(string graphText, string distText, AbyssSimpleGraphOptions options)
    {
        ArgumentNullException.ThrowIfNull(graphText);
        ArgumentNullException.ThrowIfNull(distText);
        ArgumentNullException.ThrowIfNull(options);
        ArgumentOutOfRangeException.ThrowIfLessThan(options.K, 1);
        ArgumentOutOfRangeException.ThrowIfNegative(options.MinPairs);
        ArgumentOutOfRangeException.ThrowIfNegative(options.SeedLength);
        ArgumentOutOfRangeException.ThrowIfNegative(options.DistanceError);
        int k = options.K;
        var g = PoGraph.ReadAdj(graphText, k);
        uint distanceError = (uint)options.DistanceError;
        int seedTooShort = 0, noEdges = 0, edgesRemoved = 0, attempted = 0, unique = 0, noPossible = 0, noValid = 0, repetitive = 0, multi = 0, tooManyCount = 0, tooComplexCount = 0;
        uint minNumPairs = uint.MaxValue, minNumPairsUsed = uint.MaxValue;
        var paths = new List<(string, string)>();

        int Distance(int u, int v)
        {
            int i = g.Out[u].IndexOf(v);
            if (i < 0) throw new InvalidOperationException("SimpleGraph asserts an edge along the path.");
            return g.Dist[u][i];
        }

        Dictionary<int, int> DistanceMap(int origin, List<int> path)
        {
            var map = new Dictionary<int, int>();
            var repeats = new HashSet<int>();
            int distance = 0;
            for (int i = 0; i < path.Count; i++)
            {
                int u = i == 0 ? origin : path[i - 1], v = path[i];
                distance += Distance(u, v);
                if (!map.TryAdd(v, distance)) repeats.Add(v);
                distance += (int)g.Length[v];
            }

            foreach (int v in repeats) map.Remove(v);
            return map;
        }

        uint PathLength(int origin, List<int> path, int prefix, int suffix)
        {
            if (prefix + suffix == path.Count) return 0;
            int length = (int)g.AddProp(path, prefix, path.Count - suffix).Length;
            int u = prefix == 0 ? origin : path[prefix - 1];
            length += Distance(u, path[prefix]);
            if (length <= 0) throw new InvalidOperationException("SimpleGraph asserts a positive path length.");
            return (uint)length;
        }

        List<int> AmbiguousPath(int origin, List<List<int>> solutions)
        {
            var first = solutions[0];
            int minLength = solutions.Min(s => s.Count);
            int prefix = 0;
            while (prefix < minLength && solutions.All(s => s[prefix] == first[prefix])) prefix++;
            int suffix = 0;
            while (suffix < minLength - prefix && solutions.All(s => s[s.Count - suffix - 1] == first[first.Count - suffix - 1])) suffix++;
            var result = first.Take(prefix).ToList();
            if (suffix > 0)
            {
                // max_element of ComparePathLength: the first of the longest paths
                var longest = solutions[0];
                uint longestLength = PathLength(origin, longest, 0, 0);
                foreach (var s in solutions.Skip(1))
                {
                    uint len = PathLength(origin, s, 0, 0);
                    if (longestLength < len || (longestLength == len && longest.Count < s.Count))
                    {
                        longest = s;
                        longestLength = len;
                    }
                }

                uint length = PathLength(origin, longest, prefix, suffix);
                int dist = (int)length + Distance(suffix == longest.Count ? origin : longest[longest.Count - 1 - suffix], longest[longest.Count - suffix]);
                int n = dist + k - 1;
                if (n <= 0) throw new InvalidOperationException("SimpleGraph asserts numN > 0.");
                result.Add(-n);
                result.AddRange(first.Skip(first.Count - suffix));
            }

            return result;
        }

        void Extend(List<int> path)
        {
            int u = path[^1];
            var seen = new HashSet<int>();
            while (g.Out[u].Count == 1 && seen.Add(u))
            {
                u = g.Out[u][0];
                path.Add(u);
            }
        }

        void HandleEstimate(int refId, List<(int Node, AbyssEstimate Est)> estimates, int strand, List<int> output)
        {
            if (estimates.Count == 0) return;
            int origin = 2 * refId + strand;
            uint minPairs = uint.MaxValue;
            var constraints = new List<(int Node, int Dist)>();
            foreach (var (v, est) in estimates)
            {
                minPairs = Math.Min(minPairs, est.Pairs);
                constraints.Add((v, est.Distance + (int)AbyssAllowedError(est.StdDev, distanceError)));
            }

            var solutions = ConstrainedSearch(g, origin, constraints, out uint visited, options.MaxCost);
            bool tooComplex = visited >= options.MaxCost;
            bool tooMany = solutions.Count > AbyssMaxPaths;

            var repeats = new HashSet<int>();
            foreach (var solution in solutions)
            {
                var count = new Dictionary<int, int> { [refId] = 1 };
                foreach (int n in solution) count[n / 2] = count.GetValueOrDefault(n / 2) + 1;
                foreach (var (id, c) in count)
                    if (c > 1) repeats.Add(id);
            }

            int possible = solutions.Count;
            solutions.RemoveAll(solution =>
            {
                var map = DistanceMap(origin, solution);
                int valid = 0, invalid = 0;
                foreach (var (v, est) in estimates)
                {
                    if (!map.TryGetValue(v, out int actual)) continue;
                    bool wrong = (uint)Math.Abs(actual - est.Distance) > AbyssAllowedError(est.StdDev, distanceError);
                    if (wrong && repeats.Contains(v / 2)) continue;
                    if (wrong) invalid++;
                    else valid++;
                }

                return !(invalid == 0 && valid > 0);
            });

            List<int>? best = null;
            int minDiff = 999999;
            foreach (var solution in solutions)
            {
                var map = DistanceMap(origin, solution);
                PathLength(origin, solution, 0, 0); // the length is printed (and asserted positive) for every solution
                int sum = 0;
                foreach (var (v, est) in estimates)
                {
                    if (repeats.Contains(v / 2)) continue;
                    if (!map.TryGetValue(v, out int actual)) throw new InvalidOperationException("SimpleGraph asserts that a solution reaches every estimate.");
                    sum += Math.Abs(actual - est.Distance);
                }

                if (sum < minDiff)
                {
                    minDiff = sum;
                    best = solution;
                }
            }

            attempted++;
            minNumPairs = Math.Min(minNumPairs, minPairs);
            if (tooComplex) tooComplexCount++;
            else if (tooMany) tooManyCount++;
            else if (possible == 0) noPossible++;
            else if (solutions.Count == 0) noValid++;
            else if (repeats.Contains(refId)) repetitive++;
            else if (solutions.Count > 1)
            {
                var path = AmbiguousPath(origin, solutions);
                if (path.Count > 0)
                {
                    if (options.Extend) Extend(path);
                    if (options.Scaffold)
                    {
                        output.AddRange(path);
                        minNumPairsUsed = Math.Min(minNumPairsUsed, minPairs);
                    }
                }

                multi++;
            }
            else
            {
                var path = best ?? throw new InvalidOperationException("SimpleGraph asserts a best solution.");
                if (options.Extend) Extend(path);
                output.AddRange(path);
                unique++;
                minNumPairsUsed = Math.Min(minNumPairsUsed, minPairs);
            }
        }

        foreach (var record in ParseAbyssDist(distText))
        {
            int refId = g.FindContig(record.Name);
            var strands = record.Strands.Select(s => s.Select(e => (Node: g.ParseNode(e.Node), Est: e.Estimate)).ToList()).ToArray();
            if (g.Length[2 * refId] < options.SeedLength)
            {
                seedTooShort++;
                continue;
            }

            for (int i = 0; i < 2; i++)
            {
                if (strands[i].Count == 0) continue;
                int before = strands[i].Count;
                strands[i].RemoveAll(e => e.Est.Pairs < options.MinPairs);
                edgesRemoved += before - strands[i].Count;
                if (strands[i].Count == 0) noEdges++;
            }

            for (int i = 0; i < strands[1].Count; i++) strands[1][i] = (strands[1][i].Node ^ 1, strands[1][i].Est);
            var out1 = new List<int>();
            HandleEstimate(refId, strands[1], 1, out1);
            out1.Reverse();
            for (int i = 0; i < out1.Count; i++)
                if (out1[i] >= 0) out1[i] ^= 1;
            out1.Add(2 * refId);
            HandleEstimate(refId, strands[0], 0, out1);
            if (out1.Count > 1) paths.Add((record.Name, string.Join(' ', out1.Select(g.NodeName))));
        }

        var sb = new StringBuilder();
        sb.Append(CultureInfo.InvariantCulture, $"Seed too short: {seedTooShort}\nSeeds with no edges: {noEdges}\nEdges removed: {edgesRemoved}\nTotal paths attempted: {attempted}\n")
          .Append(CultureInfo.InvariantCulture, $"Unique path: {unique}\nNo possible paths: {noPossible}\nNo valid paths: {noValid}\nRepetitive: {repetitive}\n")
          .Append(CultureInfo.InvariantCulture, $"Multiple valid paths: {multi}\nToo many solutions: {tooManyCount}\nToo complex: {tooComplexCount}\n")
          .Append(CultureInfo.InvariantCulture, $"\nThe minimum number of pairs in a distance estimate is {minNumPairs}.\n");
        if (minNumPairsUsed != uint.MaxValue)
        {
            sb.Append(CultureInfo.InvariantCulture, $"The minimum number of pairs used in a path is {minNumPairsUsed}.\n");
            if (minNumPairs < minNumPairsUsed)
                sb.Append(CultureInfo.InvariantCulture, $"Consider increasing the number of pairs threshold parameter, n, to {minNumPairsUsed}.\n");
        }

        return new AbyssSimpleGraphResult(paths, sb.ToString());
    }
}
