namespace Seqeron.Genomics.Alignment;

public static partial class SequenceAssembler
{
    /// <summary>
    /// <c>ConsensusCore::PoaConsensus::FindConsensus(reads, GLOBAL_ALIGNMENT)</c>, the partial-order-alignment consensus SPAdes 3.15.5 uses to fill a gap from long reads (<c>hybrid_gap_closer.hpp</c>
    /// <c>PoaConsensus</c>; sources <c>ext/src/ConsensusCore/Poa/{PoaGraph.cpp,PoaConsensus.cpp,PoaConfig.cpp}</c>, Pacific Biosciences, read as text): the first sequence is a chain between the start and
    /// the end vertex; every further sequence is aligned globally to the graph (match 3, mismatch -5, insertion -4, deletion -4; ties keep the first candidate, predecessors in the order of their vertex
    /// numbers) and threaded into it (a matched base joins its vertex, a mismatched or inserted base becomes a new vertex); the consensus is the path of the largest sum of
    /// <c>2 · reads(v) − sequences − 0.0001</c>, the first best vertex in the depth-first topological order of <c>boost::topological_sort</c>.
    /// </summary>
    internal static class SpadesPoa
    {
        private const float Match = 3, Mismatch = -5, Missing = -4, Extra = -4;
        private const int Enter = 0, Exit = 1;

        private enum Move : byte { Invalid, End, Match, Mismatch, Delete, Extra }

        private sealed class Node
        {
            public char Base;
            public int Reads;
            public readonly SortedSet<int> In = new();        // setS adjacency lists: by vertex number, no parallel edges
            public readonly SortedSet<int> Out = new();
        }

        private sealed class Graph
        {
            public readonly List<Node> Nodes = new() { new Node { Base = '^' }, new Node { Base = '$' } };

            public int Add(char symbol)
            {
                Nodes.Add(new Node { Base = symbol, Reads = 1 });
                return Nodes.Count - 1;
            }

            public void Link(int from, int to)
            {
                Nodes[from].Out.Add(to);
                Nodes[to].In.Add(from);
            }

            /// <summary><c>boost::topological_sort</c>: depth-first search over the vertices in number order, out-edges in target order; the reverse of the finishing order.</summary>
            public int[] TopologicalOrder()
            {
                var order = new int[Nodes.Count];
                int free = Nodes.Count;
                var seen = new bool[Nodes.Count];
                var stack = new Stack<(int Vertex, IEnumerator<int> Next)>();
                for (int root = 0; root < Nodes.Count; root++)
                {
                    if (seen[root]) continue;
                    seen[root] = true;
                    stack.Push((root, Nodes[root].Out.GetEnumerator()));
                    while (stack.Count > 0)
                    {
                        var (vertex, next) = stack.Peek();
                        if (next.MoveNext())
                        {
                            int target = next.Current;
                            if (seen[target]) continue;
                            seen[target] = true;
                            stack.Push((target, Nodes[target].Out.GetEnumerator()));
                        }
                        else
                        {
                            stack.Pop();
                            next.Dispose();
                            order[--free] = vertex;
                        }
                    }
                }

                return order;
            }
        }

        private sealed record Column(float[] Score, Move[] Reaching, int[] Previous);

        public static string Consensus(IReadOnlyList<string> sequences)
        {
            var graph = new Graph();
            for (int i = 0; i < sequences.Count; i++)
            {
                if (sequences[i].Length == 0) throw new InvalidOperationException("Input sequences must have nonzero length.");
                if (i == 0) AddFirst(graph, sequences[i]);
                else Thread(graph, sequences[i]);
            }

            return BestPath(graph, sequences.Count);
        }

        private static void AddFirst(Graph graph, string sequence)
        {
            int previous = Enter;
            foreach (char symbol in sequence)
            {
                int v = graph.Add(symbol);
                graph.Link(previous, v);
                previous = v;
            }

            graph.Link(previous, Exit);
        }

        private static Column AlignColumn(Graph graph, int vertex, Column?[] columns, string sequence)
        {
            int length = sequence.Length;
            var column = new Column(new float[length + 1], new Move[length + 1], new int[length + 1]);
            var node = graph.Nodes[vertex];
            var predecessors = node.In;
            column.Score[0] = 0;
            column.Previous[0] = -1;
            if (predecessors.Count > 0)
            {
                float best = float.MinValue;
                foreach (int p in predecessors)
                {
                    float candidate = columns[p]!.Score[0] + Missing;
                    if (candidate > best)
                    {
                        best = candidate;
                        column.Previous[0] = p;
                        column.Reaching[0] = Move.Delete;
                    }
                }

                column.Score[0] = best;
            }

            for (int i = 1; i <= length; i++)
            {
                float best = float.MinValue;
                int previous = -1;
                var move = Move.Invalid;
                bool match = sequence[i - 1] == node.Base;
                foreach (int p in predecessors)
                {
                    var from = columns[p]!;
                    float candidate = from.Score[i - 1] + (match ? Match : Mismatch);
                    if (candidate > best)
                    {
                        best = candidate;
                        previous = p;
                        move = match ? Move.Match : Move.Mismatch;
                    }

                    candidate = from.Score[i] + Missing;
                    if (candidate > best)
                    {
                        best = candidate;
                        previous = p;
                        move = Move.Delete;
                    }
                }

                float extra = column.Score[i - 1] + Extra;
                if (extra > best)
                {
                    best = extra;
                    previous = vertex;
                    move = Move.Extra;
                }

                column.Score[i] = best;
                column.Reaching[i] = move;
                column.Previous[i] = previous;
            }

            return column;
        }

        private static void Thread(Graph graph, string sequence)
        {
            int length = sequence.Length;
            var columns = new Column?[graph.Nodes.Count];
            foreach (int v in graph.TopologicalOrder())
            {
                if (v != Exit)
                {
                    columns[v] = AlignColumn(graph, v, columns, sequence);
                    continue;
                }

                var end = new Column(new float[length + 1], new Move[length + 1], new int[length + 1]);
                float best = float.MinValue;
                foreach (int p in graph.Nodes[v].In)
                {
                    if (columns[p]!.Score[length] > best)
                    {
                        best = columns[p]!.Score[length];
                        end.Previous[length] = p;
                    }
                }

                end.Score[length] = best;
                end.Reaching[length] = Move.End;
                columns[v] = end;
            }

            int i = length;
            int visited = Exit, fork = Exit;
            int u = columns[Exit]!.Previous[length];
            while (!(u == Enter && i == 0))
            {
                var column = columns[u]!;
                int previous = column.Previous[i];
                switch (column.Reaching[i])
                {
                    case Move.Match:
                        if (fork >= 0)
                        {
                            graph.Link(u, fork);
                            fork = -1;
                        }

                        graph.Nodes[u].Reads++;
                        i--;
                        break;
                    case Move.Delete:
                        if (fork < 0) fork = visited;
                        break;
                    case Move.Extra:
                    case Move.Mismatch:
                        int added = graph.Add(sequence[i - 1]);
                        graph.Link(added, fork >= 0 ? fork : visited);
                        fork = added;
                        i--;
                        break;
                    default:
                        throw new InvalidOperationException("Unreachable move in the partial-order alignment traceback.");
                }

                visited = u;
                u = previous;
            }

            if (fork >= 0) graph.Link(Enter, fork);
        }

        private static string BestPath(Graph graph, int sequences)
        {
            var order = graph.TopologicalOrder();
            var reaching = new float[graph.Nodes.Count];
            var previous = new int[graph.Nodes.Count];
            int best = -1;
            float bestScore = float.MinValue;
            // the start vertex is first and the end vertex last in the order
            for (int k = 1; k + 1 < order.Length; k++)
            {
                int v = order[k];
                float score = 2 * graph.Nodes[v].Reads - 1 * sequences - 0.0001f;
                reaching[v] = score;
                previous[v] = -1;
                foreach (int p in graph.Nodes[v].In)
                {
                    float candidate = score + reaching[p];
                    if (candidate > reaching[v])
                    {
                        reaching[v] = candidate;
                        previous[v] = p;
                    }

                    if (candidate > bestScore)
                    {
                        best = v;
                        bestScore = candidate;
                    }
                }
            }

            var path = new List<char>();
            for (int v = best; v >= 0; v = previous[v]) path.Add(graph.Nodes[v].Base);
            path.Reverse();
            return new string(path.ToArray());
        }
    }
}
