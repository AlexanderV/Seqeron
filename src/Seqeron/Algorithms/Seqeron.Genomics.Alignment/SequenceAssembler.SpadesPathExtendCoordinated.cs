using static Seqeron.Genomics.Alignment.SequenceAssembler.PeCore;

namespace Seqeron.Genomics.Alignment;

public static partial class SequenceAssembler
{
    internal static partial class PeExtend
    {
        /// <summary>
        /// <c>IdealBasedExtensionChooser</c> (<c>extension_chooser.hpp</c>): an <c>ExcludingExtensionChooser</c> that does not remove trivial path edges (the call of the base class is "commented for a reason") and excludes
        /// every path edge for which some candidate has no ideal paired info.
        /// </summary>
        internal sealed class IdealBasedChooser : SimpleChooser
        {
            public IdealBasedChooser(PeGraph g, PathCoverWeightCounter wc, double threshold, double priority) : base(g, wc, threshold, priority) { }

            protected override HashSet<int> Exclude(PePath path, List<(int Edge, int Distance)> edges)
            {
                var toExclude = new HashSet<int>();
                for (int index = path.Size - 1; index >= 0; index--)
                {
                    int pe = path.At(index);
                    foreach (var (e, _) in edges)
                        if (!HasIdeal(pe, e, path.LengthAt(index))) toExclude.Add(index);
                }

                return toExclude;
            }
        }

        /// <summary><c>JointExtensionChooser</c>: the candidates both choosers return (in the order of the first); it has no weight counter (<c>WeightCounterBased</c> is false).</summary>
        internal sealed class JointChooser : IExtensionChooser
        {
            private readonly IExtensionChooser _first, _second;
            public JointChooser(IExtensionChooser first, IExtensionChooser second) { _first = first; _second = second; }
            public bool WeightCounterBased => false;

            public List<(int Edge, int Distance)> Filter(PePath path, List<(int Edge, int Distance)> edges)
            {
                var answer = new List<(int, int)>();
                var r1 = _first.Filter(path, edges);
                var r2 = _second.Filter(path, edges);
                foreach (var a in r1)
                    foreach (var b in r2)
                        if (a.Edge == b.Edge)
                        {
                            if (a.Distance != b.Distance) throw new InvalidOperationException("VERIFY(ewd1.d_ == ewd2.d_) failed.");
                            answer.Add(a);
                        }

                return answer;
            }
        }

        /// <summary>
        /// <c>CoordinatedCoverageExtensionChooser</c> (<c>use_coordinated_coverage</c>): the path (longer than <c>min_path_len</c>, coverage above 10) leaves a repeat that is a component of short edges (<c>max_edge_length_repeat</c>)
        /// through the single long, coverage-compatible (<c>delta</c>) edge whose coverage fits the path.
        /// </summary>
        internal sealed class CoordinatedCoverageChooser : IExtensionChooser
        {
            private readonly PeGraph _g;
            private readonly GlobalIdealProvider _provider;
            private readonly int _maxEdgeLengthInRepeat;
            private readonly double _delta;
            private readonly long _minPathLength;

            public CoordinatedCoverageChooser(PeGraph g, GlobalIdealProvider provider, int maxEdgeLengthInRepeat, double delta, int minPathLength)
            {
                _g = g; _provider = provider; _maxEdgeLengthInRepeat = maxEdgeLengthInRepeat; _delta = delta; _minPathLength = minPathLength;
            }

            public bool WeightCounterBased => false;

            public List<(int Edge, int Distance)> Filter(PePath path, List<(int Edge, int Distance)> edges)
            {
                var none = new List<(int, int)>();
                if (edges.Count < 2) return none;
                if (path.Length < _minPathLength) return none;
                double pathCoverage = _provider.EstimatePathCoverage(path);
                if (XMath.Eq(pathCoverage, -1.0) || XMath.Le(pathCoverage, 10.0)) return none;
                foreach (var (e, _) in edges)
                    if (PathContainsVertex(path, _g.End(e))) return none;
                return FindExtensionThroughRepeat(edges, pathCoverage);
            }

            private bool PathContainsVertex(PePath path, string v)
            {
                for (int i = 0; i < path.Size; i++)
                    if (_g.End(path.At(i)) == v || _g.Start(path.At(i)) == v) return true;
                return false;
            }

            private bool Compatible(int e, double pathCoverage) => XMath.Ge(_g.Coverage(e), pathCoverage * _delta);

            private void UpdateCanBeProcessed(string v, Queue<string> queue, double pathCoverage)
            {
                foreach (int e in _g.Outgoing(v))
                    if (_g.Length(e) <= _maxEdgeLengthInRepeat && Compatible(e, pathCoverage)) queue.Enqueue(_g.End(e));
            }

            /// <summary><c>GetRepeatComponent</c>: the vertices reached through short compatible edges; <c>null</c> when a vertex is reached twice ("component is too complex").</summary>
            private HashSet<string>? GetRepeatComponent(string start, double pathCoverage)
            {
                var vertices = new HashSet<string>(StringComparer.Ordinal) { start };
                var queue = new Queue<string>();
                UpdateCanBeProcessed(start, queue, pathCoverage);
                while (queue.Count > 0)
                {
                    string v = queue.Dequeue();
                    if (vertices.Contains(v)) return null;
                    vertices.Add(v);
                    UpdateCanBeProcessed(v, queue, pathCoverage);
                }

                return vertices;
            }

            /// <summary>The lowest coverage among the long compatible edges ahead of <paramref name="ext"/>; <see cref="double.MaxValue"/> when there is none, negative to abort.</summary>
            private double AnalyzeExtension(int ext, double pathCoverage)
            {
                double answer = double.MaxValue;
                if (!Compatible(ext, pathCoverage)) return answer;
                if (_g.Length(ext) > _maxEdgeLengthInRepeat) return _g.Coverage(ext);
                var component = GetRepeatComponent(_g.End(ext), pathCoverage);
                if (component == null) return -1.0;
                foreach (string v in component)
                    foreach (int e in _g.Outgoing(v))
                        if (component.Contains(_g.End(e)) && _g.Length(e) > _maxEdgeLengthInRepeat) return -1.0;      // an edge of the induced component is long
                foreach (string v in component)
                {
                    bool exit = false;
                    foreach (int e in _g.Outgoing(v)) if (!component.Contains(_g.End(e))) { exit = true; break; }
                    if (!exit) continue;
                    foreach (int e in _g.Outgoing(v))
                        if (_g.Length(e) > _maxEdgeLengthInRepeat && Compatible(e, pathCoverage) && XMath.Ls(_g.Coverage(e), answer)) answer = _g.Coverage(e);
                }

                return answer;
            }

            private List<(int Edge, int Distance)> FindExtensionThroughRepeat(List<(int Edge, int Distance)> edges, double pathCoverage)
            {
                var good = new SortedDictionary<int, double>();
                foreach (var (e, _) in edges)
                {
                    double res = AnalyzeExtension(e, pathCoverage);
                    if (res == double.MaxValue) continue;
                    if (XMath.Ls(res, 0.0)) return new List<(int, int)>();
                    good[e] = res;
                }

                if (good.Count == 1)
                {
                    var (edge, ahead) = good.First();
                    if (XMath.Le(ahead, pathCoverage / _delta)) return edges.Where(x => x.Edge == edge).ToList();
                }

                return new List<(int, int)>();
            }
        }
    }
}
