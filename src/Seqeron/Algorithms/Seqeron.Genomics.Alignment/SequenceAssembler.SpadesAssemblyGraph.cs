using System.Globalization;

namespace Seqeron.Genomics.Alignment;

// spades.py --assembly-graph, ablab/spades v3.15.5: ext/src/gfa1/gfa.c (gfa_read), common/io/graph/gfa_reader.cpp (GFAReader::k, to_graph), assembly_graph/core/construction_helper.hpp
// (LinkEdges), projects/spades/load_graph.cpp and pipeline.cpp (the construction and simplification stages are replaced by LoadGraph).

public static partial class SequenceAssembler
{
    #region SPAdes --assembly-graph

    /// <summary>A GFA 1 graph as <c>gfa_read</c> leaves it: the segments in order of first mention and the arcs between oriented segments (<c>segment &lt;&lt; 1 | reverse</c>), complements added.</summary>
    internal sealed class SpadesGfaGraph
    {
        public sealed class Segment
        {
            public string Name = "";
            public string? Sequence;
            public int Coverage;        // KC:i
        }

        public required List<Segment> Segments { get; init; }
        public required List<(int From, int To, int FromOverlap, int ToOverlap)> Arcs { get; init; }
        /// <summary>The overlap of every link, the k of the graph.</summary>
        public int K { get; private set; }

        private const int Missing = int.MaxValue;

        public static SpadesGfaGraph Parse(string assemblyGraph)
        {
            ArgumentNullException.ThrowIfNull(assemblyGraph);
            var segments = new List<Segment>();
            var names = new Dictionary<string, int>(StringComparer.Ordinal);
            var arcs = new List<(int From, int To, int FromOverlap, int ToOverlap)>();
            int Id(string name)
            {
                if (names.TryGetValue(name, out int id)) return id;
                id = segments.Count;
                names.Add(name, id);
                segments.Add(new Segment { Name = name });
                return id;
            }

            foreach (string raw in assemblyGraph.Split('\n'))
            {
                string line = raw.EndsWith('\r') ? raw[..^1] : raw;
                if (line.Length < 3 || line[1] != '\t') continue;
                string[] f = line.Split('\t');
                if (line[0] == 'S' && f.Length >= 3)
                {
                    var s = segments[Id(f[1])];
                    s.Sequence = f[2].StartsWith('*') ? null : f[2];
                    s.Coverage = 0;
                    for (int i = 3; i < f.Length; i++)
                    {
                        if (f[i].Length < 5 || !f[i].StartsWith("KC:", StringComparison.Ordinal) || f[i][4] != ':') continue;
                        if (f[i][3] == 'i') s.Coverage = unchecked((int)GfaInteger(f[i], 5, out _));
                        break;        // gfa_aux_get: the first KC tag
                    }
                }
                else if (line[0] == 'L' && f.Length >= 6)
                {
                    if (!Orientation(f[2], out int from) || !Orientation(f[4], out int to) || !Overlap(f[5], out int ov, out int ow)) continue;
                    int v = Id(f[1]) << 1 | from, w = Id(f[3]) << 1 | to;
                    arcs.Add((v, w, ov, ow));
                }
                else if (line[0] == 'P' && f.Length >= 4)
                {
                    // paths are not used by the assembly, but their members take segment numbers
                    foreach (string item in f[2].Split(','))
                    {
                        if (item.Length == 0 || item[^1] is not ('+' or '-')) break;
                        Id(item[..^1]);
                    }
                }
            }

            foreach (var s in segments)
            {
                if (string.IsNullOrEmpty(s.Sequence))
                    throw new ArgumentException($"Assembly graph: segment '{s.Name}' has no sequence (spades-core needs the sequence of every segment).", nameof(assemblyGraph));
                s.Sequence = s.Sequence.ToUpperInvariant();
                if (s.Sequence.AsSpan().IndexOfAnyExcept("ACGT") >= 0)
                    throw new ArgumentException($"Assembly graph: segment '{s.Name}' holds a symbol other than A, C, G, T.", nameof(assemblyGraph));
            }

            var graph = new SpadesGfaGraph { Segments = segments, Arcs = arcs };
            graph.Complete();
            graph.DetermineK();
            return graph;
        }

        private static bool Orientation(string field, out int reverse)
        {
            reverse = field.StartsWith('+') ? 0 : 1;
            return field.Length > 0 && field[0] is '+' or '-';
        }

        private static long GfaInteger(string s, int at, out int end)
        {
            long value = 0;
            bool negative = at < s.Length && s[at] == '-';
            if (negative || (at < s.Length && s[at] == '+')) at++;
            while (at < s.Length && char.IsAsciiDigit(s[at])) value = Math.Min(value * 10 + (s[at++] - '0'), int.MaxValue);
            end = at;
            return negative ? -value : value;
        }

        /// <summary><c>gfa_parse_L</c>: a CIGAR, <c>ov:ow</c> or <c>:ow</c>; anything else (also <c>*</c> and a bare number) makes the line invalid and it is skipped.</summary>
        private static bool Overlap(string field, out int ov, out int ow)
        {
            ov = ow = Missing;
            if (field.Length == 0) return false;
            if (field[0] == ':')
            {
                if (field.Length > 1 && char.IsAsciiDigit(field[1])) ow = (int)GfaInteger(field, 1, out _);
                return true;
            }

            if (!char.IsAsciiDigit(field[0])) return false;
            int first = (int)GfaInteger(field, 0, out int q);
            if (q < field.Length && char.IsAsciiLetterUpper(field[q]))
            {
                ov = ow = 0;
                q = 0;
                do
                {
                    int l = (int)GfaInteger(field, q, out q);
                    char op = q < field.Length ? field[q] : '\0';
                    if (op is 'M' or 'D' or 'N') ov += l;
                    if (op is 'M' or 'I' or 'S') ow += l;
                    q++;
                }
                while (q < field.Length && char.IsAsciiDigit(field[q]));
                return true;
            }

            if (q < field.Length && field[q] == ':')
            {
                ov = first;
                if (q + 1 < field.Length && char.IsAsciiDigit(field[q + 1])) ow = (int)GfaInteger(field, q + 1, out _);
                return true;
            }

            return false;
        }

        /// <summary><c>gfa_arc_sort</c> (by vertex, then by the unaligned prefix; stable here), <c>gfa_fix_semi_arc</c> (missing overlap lengths) and <c>gfa_fix_symm</c> (the complement arcs).</summary>
        private void Complete()
        {
            void SortArcs()
            {
                var sorted = Arcs.OrderBy(a => a.From).ToList();
                Arcs.Clear();
                Arcs.AddRange(sorted);
            }

            SortArcs();
            var deleted = new bool[Arcs.Count];
            var byVertex = Enumerable.Range(0, Arcs.Count).ToLookup(i => Arcs[i].From);
            for (int i = 0; i < Arcs.Count; i++)
            {
                var a = Arcs[i];
                if (a.FromOverlap != Missing && a.ToOverlap != Missing) continue;
                int count = 0, partner = -1;
                foreach (int j in byVertex[a.To ^ 1])
                    if (!deleted[j] && Arcs[j].To == (a.From ^ 1)) { count++; partner = j; }
                var p = partner >= 0 ? Arcs[partner] : default;
                bool multiple = count == 1 && ((a.FromOverlap != Missing && p.ToOverlap != Missing && a.FromOverlap != p.ToOverlap)
                    || (a.ToOverlap != Missing && p.FromOverlap != Missing && a.ToOverlap != p.FromOverlap));
                if (count == 1 && !multiple)
                {
                    if (p.FromOverlap != Missing) a.ToOverlap = p.FromOverlap;
                    if (p.ToOverlap != Missing) a.FromOverlap = p.ToOverlap;
                    Arcs[i] = a;
                }
                else deleted[i] = true;
            }

            var kept = Arcs.Where((_, i) => !deleted[i]).ToList();
            Arcs.Clear();
            Arcs.AddRange(kept);
            var present = Arcs.ToHashSet();
            var complements = new List<(int, int, int, int)>();
            foreach (var a in Arcs)
            {
                var complement = (a.To ^ 1, a.From ^ 1, a.ToOverlap, a.FromOverlap);
                if (present.Add(complement)) complements.Add(complement);
            }

            Arcs.AddRange(complements);
            SortArcs();
        }

        /// <summary><c>GFAReader::k</c> with the checks of <c>LoadGraph::run</c>.</summary>
        private void DetermineK()
        {
            int k = -1;
            foreach (var a in Arcs)
            {
                if (a.FromOverlap != a.ToOverlap || a.FromOverlap < 0 || (k >= 0 && a.FromOverlap != k)) { k = -1; break; }
                k = a.FromOverlap;
            }

            if (k < 0)
                throw new ArgumentException("Assembly graph: failed to determine the GFA k-mer length (every link needs the same overlap, e.g. 55M, and there must be at least one link).");
            if (k % 2 != 1)
                throw new ArgumentException($"Assembly graph: GFA used k-mer length must be odd (k={k.ToString(CultureInfo.InvariantCulture)}).");
            foreach (var s in Segments)
                if (s.Sequence!.Length <= k)
                    throw new ArgumentException($"Assembly graph: segment '{s.Name}' is not longer than the overlap k={k.ToString(CultureInfo.InvariantCulture)}.");
            K = k;
        }
    }

    private sealed partial class SpadesGraph
    {
        /// <summary>The graph was loaded from an assembly graph: its vertices come from the links, not from the k-mers.</summary>
        private bool _loaded;

        /// <summary>
        /// <c>GFAReader::to_graph</c>: an edge pair per segment (ids in segment order), raw coverage = <c>KC</c> on both strands, no flanking coverage; every edge gets an end vertex of its own,
        /// then every link moves the start of the following edge to the end of the preceding one (<c>ConstructionHelper::LinkEdges</c>, the last link wins); vertices without edges are dropped.
        /// </summary>
        public static SpadesGraph Load(SpadesGfaGraph gfa, int flankRange)
        {
            int n = gfa.Segments.Count;
            var sequences = new (string Forward, string Reverse)[n];
            var self = new bool[n];
            // oriented edges 2i (segment) and 2i + 1 (its conjugate); start[] holds vertex numbers, v ^ 1 = the conjugate vertex
            var start = new int[2 * n];
            int vertices = 0;
            for (int i = 0; i < n; i++)
            {
                string s = gfa.Segments[i].Sequence!;
                sequences[i] = (s, SequenceExtensions.ReverseComplementAcgt(s, 'N'));
                self[i] = s == sequences[i].Reverse;
            }

            int Oriented(int i, int reverse) => self[i] ? 2 * i : 2 * i + reverse;
            int Conjugate(int e) => self[e >> 1] ? e : e ^ 1;
            for (int i = 0; i < n; i++)
            {
                start[Conjugate(2 * i)] = vertices ^ 1;        // end(e) = v1
                vertices += 2;
                if (self[i]) continue;
                start[2 * i] = vertices ^ 1;                   // end(conjugate e) = v2
                vertices += 2;
            }

            var arcs = gfa.Arcs.ToLookup(a => a.From);
            for (int i = 0; i < n; i++)
                for (int reverse = 0; reverse < 2; reverse++)
                {
                    int e1 = Oriented(i, reverse);
                    foreach (var arc in arcs[i << 1 | reverse])
                        start[Oriented(arc.To >> 1, arc.To & 1)] = start[Conjugate(e1)] ^ 1;
                }

            int k = gfa.K;
            var alive = new bool[vertices];
            var names = new string?[vertices];
            for (int e = 0; e < 2 * n; e++)
            {
                if (self[e >> 1] && (e & 1) != 0) continue;
                int v = start[e];
                alive[v] = alive[v ^ 1] = true;
                string s = (e & 1) == 0 ? sequences[e >> 1].Forward : sequences[e >> 1].Reverse;
                names[v] ??= s.Substring(0, k);
            }

            var graph = new SpadesGraph(k) { _flankRange = flankRange, _loaded = true };
            var objects = new SpadesVertex?[vertices];
            var taken = new HashSet<string>(StringComparer.Ordinal);
            for (int v = 0; v < vertices; v += 2)
            {
                if (!alive[v]) continue;
                string kmer = names[v] ?? SequenceExtensions.ReverseComplementAcgt(names[v + 1]!, 'N');
                string conjugate = SequenceExtensions.ReverseComplementAcgt(kmer, 'N');
                // two vertices of the graph may carry the same k-mer (no link joins their edges): the key keeps them apart
                string suffix = "";
                if (taken.Contains(kmer) || taken.Contains(conjugate)) suffix = "|" + (v / 2).ToString(CultureInfo.InvariantCulture);
                taken.Add(kmer);
                var first = new SpadesVertex(kmer + suffix);
                var second = new SpadesVertex(conjugate + suffix) { Conj = first };
                first.Conj = second;
                graph._vertices.Add(first.Name, first);
                graph._vertices.Add(second.Name, second);
                objects[v] = first;
                objects[v + 1] = second;
            }

            // ereserve(2 n), vreserve(4 n): the reclaiming id maps of the reference
            graph._edgeIds = new ReclaimingIds(2 * n);
            graph._vertexSlots = new ReclaimingIds(4 * n);
            for (int v = 0; v < vertices; v += 2)
                if (objects[v] is { } vertex)
                {
                    graph.SetVertexId(vertex, v);
                    graph.SetVertexId(vertex.Conj, v + 1);
                }

            for (int i = 0; i < n; i++)
            {
                var vs = objects[start[2 * i]]!;
                var ve = objects[start[Conjugate(2 * i)]]!.Conj;
                long coverage = gfa.Segments[i].Coverage;
                graph.AddPair(vs, ve, sequences[i].Forward, coverage, 0, 0, sequences[i].Reverse);
            }

            graph._nextId = graph._edges.Count;
            return graph;
        }

        /// <summary>The vertex keys of an edge of a loaded graph; null when they are its terminal k-mers anyway.</summary>
        private (string? Start, string? End) LoadedEnds(SpadesEdge e) => _loaded ? (e.Start.Name, e.End.Name) : (null, null);
    }

    /// <summary>The key of the conjugate of a vertex key (a k-mer, for a loaded graph optionally followed by <c>|n</c>).</summary>
    private static string SpadesConjugateVertex(string vertex)
    {
        string[] parts = vertex.Split('|');
        parts[0] = SequenceExtensions.ReverseComplementAcgt(parts[0], 'N');
        return string.Join('|', parts);
    }

    #endregion
}
