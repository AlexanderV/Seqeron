using System.Globalization;
using System.Text;

namespace Seqeron.Genomics.Alignment;

// ASSEMBLY-SCAFFOLD-001 R25a: ABySS 2.3.7 Overlap (Overlap/Overlap.cpp, Common/Estimate.h), verified against the real binary (apt abyss 2.3.7).

/// <summary>Options of <see cref="SequenceAssembler.AbyssOverlap"/>.</summary>
/// <param name="K"><c>-k</c> (required).</param>
/// <param name="MinOverlap"><c>-m</c>: shortest overlap accepted (default 5).</param>
/// <param name="Scaffold"><c>--scaffold</c> (default) / <c>--no-scaffold</c>: join blunt contigs without an overlap by a gap contig.</param>
/// <param name="MaskRepeat"><c>--mask-repeat</c> (default) / <c>--no-merge-repeat</c>: keep overlaps that look like a homopolymer or motif run.</param>
/// <param name="StrandSpecific"><c>--SS</c>.</param>
/// <param name="GraphFormat">Format of the <c>-g</c> graph (default ADJ).</param>
/// <param name="CommandLine">The command line printed in the SAM <c>@PG</c> line.</param>
public sealed record AbyssOverlapOptions(int K, int MinOverlap = 5, bool Scaffold = true, bool MaskRepeat = true, bool StrandSpecific = false,
    AbyssGraphFormat GraphFormat = AbyssGraphFormat.Adj, string CommandLine = "Overlap");

/// <summary>Output of <see cref="SequenceAssembler.AbyssOverlap"/>.</summary>
/// <param name="Fasta">The <c>-o</c> file: the new gap contigs (<c>&gt;id length 0 u v distance</c>).</param>
/// <param name="Graph">The updated contig graph (<c>-g</c>).</param>
/// <param name="Stdout">The statistics written to standard output.</param>
public sealed record AbyssOverlapResult(string Fasta, string Graph, string Stdout);

public static partial class SequenceAssembler
{
    /// <summary>A distance estimate of <c>.dist</c> / dot estimates (<c>DistanceEst</c>).</summary>
    private readonly record struct AbyssEstimate(int Distance, uint Pairs, float StdDev);

    private sealed record AbyssEstimateRecord(string Name, List<(string Node, AbyssEstimate Estimate)>[] Strands);

    /// <summary><c>allowedError</c>: 3 standard deviations plus the distance error (<c>-d</c>, 6).</summary>
    private static uint AbyssAllowedError(float stdDev, uint distanceError = 6) => (uint)MathF.Ceiling(3 * stdDev + distanceError);

    /// <summary>The records of a <c>.dist</c> file (<c>name node,d,n,sd ... ; node,d,n,sd ...</c>).</summary>
    private static List<AbyssEstimateRecord> ParseAbyssDist(string text)
    {
        var records = new List<AbyssEstimateRecord>();
        foreach (string raw in text.Split('\n'))
        {
            string line = raw.TrimEnd('\r');
            if (line.Trim().Length == 0) continue;
            int semicolon = line.IndexOf(';');
            if (semicolon < 0) throw new ArgumentException("dist: a line has no ';'.");
            var head = line[..semicolon].Split([' ', '\t'], StringSplitOptions.RemoveEmptyEntries);
            if (head.Length == 0) throw new ArgumentException("dist: a line has no contig name.");
            var record = new AbyssEstimateRecord(head[0], [[], []]);
            var parts = new[] { head.Skip(1).ToArray(), line[(semicolon + 1)..].Split([' ', '\t'], StringSplitOptions.RemoveEmptyEntries) };
            for (int s = 0; s < 2; s++)
            {
                foreach (string t in parts[s])
                {
                    var f = t.Split(',');
                    if (f.Length != 4
                        || !int.TryParse(f[1], NumberStyles.AllowLeadingSign, CultureInfo.InvariantCulture, out int d)
                        || !uint.TryParse(f[2], NumberStyles.None, CultureInfo.InvariantCulture, out uint n)
                        || !float.TryParse(f[3], NumberStyles.Float, CultureInfo.InvariantCulture, out float sd))
                        throw new ArgumentException($"dist: invalid estimate '{t}' (expected node,d,n,sd).");
                    record.Strands[s].Add((f[0], new AbyssEstimate(d, n, sd)));
                }
            }

            records.Add(record);
        }

        return records;
    }

    /// <summary>The edges of a DistanceEst dot graph (<c>"u" -&gt; "v" [d=.. e=.. n=..]</c>), in file order.</summary>
    private static List<(string U, string V, AbyssEstimate Estimate)> ParseAbyssDotEstimates(string text)
    {
        var edges = new List<(string, string, AbyssEstimate)>();
        foreach (var line in text.Split('\n'))
        {
            var tok = line.Split('"');
            if (tok.Length < 5 || !tok[2].Contains("->", StringComparison.Ordinal)) continue;
            int d = 0;
            uint n = 0;
            float sd = 0;
            foreach (var a in tok[4].Split([' ', '[', ']', ','], StringSplitOptions.RemoveEmptyEntries))
            {
                if (a.StartsWith("d=", StringComparison.Ordinal)) d = int.Parse(a.AsSpan(2), CultureInfo.InvariantCulture);
                else if (a.StartsWith("e=", StringComparison.Ordinal)) sd = float.Parse(a.AsSpan(2), CultureInfo.InvariantCulture);
                else if (a.StartsWith("n=", StringComparison.Ordinal)) n = uint.Parse(a.AsSpan(2), CultureInfo.InvariantCulture);
            }

            edges.Add((tok[1], tok[3], new AbyssEstimate(d, n, sd)));
        }

        return edges;
    }

    /// <summary>The scaffold graph of <c>Overlap</c>: a contig graph whose edges carry the estimate, the overlap and the repeat mask.</summary>
    private sealed class OverlapEdge
    {
        public AbyssEstimate Estimate;
        public uint Overlap = uint.MaxValue;
        public bool Set => Overlap != uint.MaxValue;
        public OverlapEdge Copy() => (OverlapEdge)MemberwiseClone();
    }

    private sealed class OverlapGraph(int vertices)
    {
        public readonly List<(int V, OverlapEdge E)>[] Out = Enumerable.Range(0, vertices).Select(_ => new List<(int, OverlapEdge)>()).ToArray();

        public int Find(int u, int v) => Out[u].FindIndex(x => x.V == v);

        public bool Has(int u, int v) => Find(u, v) >= 0;

        public void Add(int u, int v, OverlapEdge e)
        {
            Out[u].Add((v, e));
            if (u != (v ^ 1)) Out[v ^ 1].Add((u ^ 1, e.Copy()));
        }

        private void RemoveTo(int u, int v) => Out[u].RemoveAll(x => x.V == v);

        public void ClearOut(int u)
        {
            foreach (var (v, _) in Out[u].ToList())
                if ((v ^ 1) != u) RemoveTo(v ^ 1, u ^ 1);
            Out[u].Clear();
        }

        public bool ContiguousOut(int u) => Out[u].Count == 1 && Out[Out[u][0].V ^ 1].Count == 1;
    }

    /// <summary>
    /// ABySS 2.3.7 <c>Overlap -k K [-m M] [--no-scaffold] [--no-merge-repeat] [--SS] -g GRAPH -o OUT CONTIGS OVERLAP ESTIMATES</c>: for every distance estimate between two blunt contig ends whose
    /// gap may be negative, the exact sequence overlap is searched. Unambiguous overlapping pairs get an edge in the contig graph; the remaining unambiguous pairs are joined through a new
    /// contig (k−1 bases of each side around an <c>N</c> gap, a single <c>n</c> for a non-positive estimate).
    /// </summary>
    /// <param name="contigsFasta">The contigs, in the order of the graph.</param>
    /// <param name="overlapGraph">The contig overlap graph.</param>
    /// <param name="estimates">The distance estimates (<c>.dist</c> or DistanceEst dot).</param>
    /// <param name="options">The command line options.</param>
    public static AbyssOverlapResult AbyssOverlap(string contigsFasta, string overlapGraph, string estimates, AbyssOverlapOptions options)
    {
        ArgumentNullException.ThrowIfNull(contigsFasta);
        ArgumentNullException.ThrowIfNull(overlapGraph);
        ArgumentNullException.ThrowIfNull(estimates);
        ArgumentNullException.ThrowIfNull(options);
        ArgumentOutOfRangeException.ThrowIfLessThan(options.K, 2);
        ArgumentOutOfRangeException.ThrowIfNegative(options.MinOverlap);
        if (!Enum.IsDefined(options.GraphFormat)) throw new ArgumentException("options: unknown graph format.", nameof(options));
        int k = options.K;
        var contigs = ReadAbyssFasta(contigsFasta).Select(r => r.Sequence.ToUpperInvariant()).ToList();
        var g = PoGraph.ReadAdj(overlapGraph, k);
        if (contigs.Count < g.NumVertices / 2) throw new ArgumentException("Overlap: fewer contig sequences than graph vertices.", nameof(contigsFasta));
        var sg = new OverlapGraph(g.NumVertices);
        int nOverlap = 0, nScaffold = 0, nNone = 0, nTooShort = 0, nHomopolymer = 0, nMotif = 0, nAmbiguous = 0;

        string Sequence(int u) => (u & 1) == 1 ? ReverseComplementKeepCase(contigs[u / 2]) : contigs[u / 2];

        uint FindSequenceOverlap(int t, int h, out bool mask)
        {
            mask = false;
            string a = Sequence(t), b = Sequence(h);
            var found = new List<uint>(3);
            for (int len = Math.Min(a.Length, b.Length); len >= 1 && found.Count < 3; len--)
                if (a.AsSpan(a.Length - len).SequenceEqual(b.AsSpan(0, len)))
                    found.Add((uint)len);
            if (found.Count == 0) { nNone++; return 0; }
            if (found[0] < options.MinOverlap) { nTooShort++; return 0; }
            if (found.Count >= 3 && found[0] - found[1] == found[1] - found[2])
            {
                if (found[0] - found[1] == 1) nHomopolymer++;
                else nMotif++;
                mask = true;
            }

            return found[0];
        }

        if (estimates.AsSpan().TrimStart().StartsWith("d"))
        {
            foreach (var (un, vn, est) in ParseAbyssDotEstimates(estimates))
            {
                int u = g.ParseNode(un), v = g.ParseNode(vn);
                if (!sg.Has(u, v)) sg.Out[u].Add((v, new OverlapEdge { Estimate = est }));
            }

            for (int u = 0; u < sg.Out.Length; u++)
            {
                int i = 0;
                while (i < sg.Out[u].Count) // checking an edge may append to the lists of other vertices
                {
                    var (v, ep) = sg.Out[u][i];
                    if (CheckEdge(u, v, ep)) i++;
                    else sg.Out[u].RemoveAt(i);
                }
            }
        }
        else
        {
            foreach (var record in ParseAbyssDist(estimates))
            {
                int refId = g.FindContig(record.Name);
                for (int sense = 0; sense < 2; sense++)
                {
                    foreach (var (node, est) in record.Strands[sense])
                    {
                        int pair = g.ParseNode(node);
                        if (refId == pair / 2 || (est.Distance >= 0 && !options.Scaffold)) continue;
                        int t = sense == 1 ? pair : 2 * refId, h = sense == 1 ? 2 * refId : pair;
                        if (g.Out[t].Count > 0 || g.InDegree(h) > 0 || sg.Has(t, h)) continue;
                        bool mask = false;
                        uint overlap = est.Distance - (int)AbyssAllowedError(est.StdDev) <= 0 ? FindSequenceOverlap(t, h, out mask) : 0;
                        if (mask && !options.MaskRepeat) continue;
                        if (overlap > 0 || options.Scaffold) sg.Add(t, h, new OverlapEdge { Estimate = est, Overlap = overlap });
                    }
                }
            }
        }

        bool CheckEdge(int u, int v, OverlapEdge ep)
        {
            if (u == v || u == (v ^ 1)) throw new InvalidOperationException("Overlap asserts u != v and u != ~v.");
            if (ep.Set) return ep.Overlap > 0 || options.Scaffold;
            if (ep.Estimate.Distance >= 0 && !options.Scaffold) return false;
            if (g.Out[u].Count > 0 || g.InDegree(v) > 0) return false;
            bool mask = false;
            uint overlap = ep.Estimate.Distance - (int)AbyssAllowedError(ep.Estimate.StdDev) <= 0 ? FindSequenceOverlap(u, v, out mask) : 0;
            if (mask && !options.MaskRepeat) return false;
            if (overlap == 0 && !options.Scaffold) return false;
            ep.Overlap = overlap;
            int c = sg.Find(v ^ 1, u ^ 1);
            if (c >= 0) sg.Out[v ^ 1][c] = (u ^ 1, ep.Copy());
            else sg.Out[v ^ 1].Add((u ^ 1, ep.Copy()));
            return true;
        }

        // the canonical edges and the subgraph of the overlapping ones
        var edges = new List<(int U, int V, OverlapEdge E)>();
        var overlapping = new OverlapGraph(g.NumVertices);
        for (int u = 0; u < sg.Out.Length; u++)
        {
            foreach (var (v, e) in sg.Out[u])
            {
                if (u == v) throw new InvalidOperationException("Overlap asserts *u != v.");
                if (v < u) continue;
                edges.Add((u, v, e));
                if (e.Overlap > 0) overlapping.Add(u, v, e.Copy());
            }
        }

        foreach (var (t, h, e) in edges)
        {
            if (!overlapping.Has(t, h)) continue;
            if (overlapping.ContiguousOut(t))
            {
                nOverlap++;
                g.AddEdge(t, h, -(int)e.Overlap);
                sg.ClearOut(t);
                sg.ClearOut(h ^ 1);
            }
            else nAmbiguous++;
        }

        var fasta = new StringBuilder();
        long nextName = 0;
        foreach (var (t, h, _) in edges)
        {
            int at = sg.Find(t, h);
            if (at < 0) continue;
            var ep = sg.Out[t][at].E;
            if (ep.Overlap > 0) continue;
            if (!sg.ContiguousOut(t))
            {
                nAmbiguous++;
                continue;
            }

            int t1 = t, h1 = h;
            if (options.StrandSpecific && (t & 1) == 1 && (h & 1) == 1) (t1, h1) = (h ^ 1, t ^ 1);
            if (!options.Scaffold) throw new InvalidOperationException("Overlap asserts opt::scaffold for a gap contig.");
            nScaffold++;
            int distance = ep.Estimate.Distance;
            if (distance >= 100000) throw new InvalidOperationException("Overlap asserts distance < 100000.");
            string gap = distance <= 0 ? "n" : new string('N', distance);
            string useq = Sequence(t1), vseq = Sequence(h1);
            if (useq.Length < k - 1 || vseq.Length < k - 1) throw new InvalidOperationException("Overlap: a contig is shorter than k-1.");
            string seq = useq[^(k - 1)..] + gap + vseq[..(k - 1)];
            string id = CreateAbyssContigName(g, ref nextName);
            fasta.Append('>').Append(id).Append(' ').Append(seq.Length).Append(" 0 ").Append(g.NodeName(t1)).Append(' ').Append(g.NodeName(h1))
                 .Append(' ').Append(distance).Append('\n').Append(seq).Append('\n');
            g.AddNamedContig(id, (uint)seq.Length, 0);
            int w = g.NumVertices - 2;
            g.AddEdge(t1, w, g.DefaultDistance);
            g.AddEdge(w, h1, g.DefaultDistance);
        }

        string stdout = $"Overlap: {nOverlap}\nScaffold: {nScaffold}\nNo overlap: {nNone}\nInsignificant (<{options.MinOverlap}bp): {nTooShort}\n"
                        + $"Homopolymer: {nHomopolymer}\nMotif: {nMotif}\nAmbiguous: {nAmbiguous}\n";
        return new AbyssOverlapResult(fasta.ToString(), g.Write(options.GraphFormat, "Overlap", options.CommandLine), stdout);
    }
}
