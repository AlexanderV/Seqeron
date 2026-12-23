using System.Globalization;
using System.Text;

namespace Seqeron.Genomics.Alignment;

// ASSEMBLY-SCAFFOLD-001 R25a: ABySS 2.3.7 MergeContigs as a whole-graph tool (MergePaths/MergeContigs.cpp); the join itself is the literal port
// AbyssMergeJoin (F1372). Verified against the real binary (apt abyss 2.3.7).

/// <summary>Options of <see cref="SequenceAssembler.AbyssMergeContigs"/>.</summary>
/// <param name="K"><c>-k</c> (required).</param>
/// <param name="OnlyMerged"><c>--merged</c>: write only the merged contigs.</param>
/// <param name="WriteGraph"><c>-g FILE</c>: also return the updated graph.</param>
/// <param name="GraphFormat">Format of the <c>-g</c> graph (the binary's default is dot).</param>
/// <param name="CommandLine">The command line printed in the SAM <c>@PG</c> line.</param>
public sealed record AbyssMergeContigsOptions(int K, bool OnlyMerged = false, bool WriteGraph = false, AbyssGraphFormat GraphFormat = AbyssGraphFormat.Dot, string CommandLine = "MergeContigs");

/// <summary>Output of <see cref="SequenceAssembler.AbyssMergeContigs"/>.</summary>
/// <param name="Fasta">The <c>-o</c> file: the contigs in no path (input order, with their comments), then the merged paths
/// (<c>&gt;id length coverage first,...,last</c>).</param>
/// <param name="Graph">The <c>-g</c> graph (empty unless requested).</param>
/// <param name="Warnings">The "does not match the tail of the previous contig" warnings (a single <c>n</c> was inserted).</param>
public sealed record AbyssMergeContigsResult(string Fasta, string Graph, IReadOnlyList<string> Warnings);

public static partial class SequenceAssembler
{
    private const int AbyssMergeMinOverlap = 20;
    private const float AbyssMergeMinIdentity = 0.9f;

    /// <summary>
    /// ABySS 2.3.7 <c>MergeContigs -k K [--merged] [-g GRAPH] FASTA [OVERLAP] PATH</c>: writes the contigs that are in no path and spells every path. A join overlaps the next contig over the
    /// distance of the graph edge (k − 1 for an ambiguous node <c>nN</c>): exact column consensus (retried after removing a trailing <c>n</c>), else the overlap alignment of the two
    /// windows (at least 20 matches and 90% identity), else a single <c>n</c>. A path line without nodes removes that contig.
    /// </summary>
    /// <param name="fastaText">The contigs (letter case kept).</param>
    /// <param name="overlapGraph">The contig overlap graph in any ABySS format, or null (then every edge has distance −(k−1)); contigs absent from it are skipped.</param>
    /// <param name="pathText">The paths (<c>id TAB node node ...</c>).</param>
    /// <param name="options">The command line options.</param>
    public static AbyssMergeContigsResult AbyssMergeContigs(string fastaText, string? overlapGraph, string pathText, AbyssMergeContigsOptions options)
    {
        ArgumentNullException.ThrowIfNull(fastaText);
        ArgumentNullException.ThrowIfNull(pathText);
        ArgumentNullException.ThrowIfNull(options);
        ArgumentOutOfRangeException.ThrowIfLessThan(options.K, 2);
        if (!Enum.IsDefined(options.GraphFormat)) throw new ArgumentException("options: unknown graph format.", nameof(options));
        int k = options.K;
        var records = ReadAbyssFasta(fastaText);
        bool haveGraph = overlapGraph != null;
        var g = haveGraph ? PoGraph.ReadAdj(overlapGraph!, k) : new PoGraph { K = k };
        var contigs = new List<(string Comment, string Sequence)>();
        var byContig = new Dictionary<string, int>(StringComparer.Ordinal);
        foreach (var (id, comment, seq) in records)
        {
            if (haveGraph)
            {
                if (!g.HasContig(id)) continue;
                if (g.FindContig(id) != contigs.Count) throw new ArgumentException("MergeContigs asserts that the contigs are listed in the order of the graph.", nameof(fastaText));
            }
            else
            {
                g.AddNamedContig(id, (uint)seq.Length, 0);
            }

            byContig[id] = contigs.Count;
            contigs.Add((comment, seq));
        }

        if (contigs.Count == 0) throw new ArgumentException("MergeContigs: no contigs.", nameof(fastaText));

        var pathIds = new List<string>();
        var paths = new List<List<int>>();
        foreach (string raw in pathText.Split('\n'))
        {
            var tok = raw.Split([' ', '\t', '\r'], StringSplitOptions.RemoveEmptyEntries);
            if (tok.Length == 0) continue;
            pathIds.Add(tok[0]);
            paths.Add(tok.Skip(1).Select(t => g.ParseNode(t)).ToList());
        }

        var seen = new bool[contigs.Count];
        for (int i = 0; i < paths.Count; i++)
        {
            foreach (int node in paths[i])
                if (node >= 0 && node / 2 < seen.Length) seen[node / 2] = true;
            if (paths[i].Count == 0) seen[g.FindContig(pathIds[i])] = true;
        }

        var fasta = new StringBuilder();
        var warnings = new List<string>();
        if (!options.OnlyMerged)
        {
            for (int i = 0; i < contigs.Count; i++)
            {
                if (seen[i]) continue;
                fasta.Append('>').Append(g.ContigNames[i]);
                if (contigs[i].Comment.Length > 0) fasta.Append(' ').Append(contigs[i].Comment);
                fasta.Append('\n').Append(contigs[i].Sequence).Append('\n');
            }
        }

        string Sequence(int node)
        {
            if (node < 0)
            {
                string gap = new(-node < k ? 'n' : 'N', -node);
                return new string('N', k - 1) + gap;
            }

            string s = contigs[node / 2].Sequence;
            return (node & 1) == 1 ? ReverseComplementKeepCase(s) : s;
        }

        for (int pi = 0; pi < paths.Count; pi++)
        {
            var path = paths[pi];
            if (path.Count == 0) continue;
            var seq = new StringBuilder();
            uint coverage = 0;
            for (int i = 0; i < path.Count; i++)
            {
                if (path[i] >= 0) coverage += g.Coverage[path[i]];
                if (seq.Length == 0)
                {
                    seq.Append(Sequence(path[i]));
                    continue;
                }

                int d = g.EdgeDistance(path[i - 1], path[i]);
                if (d >= 0) throw new InvalidOperationException("MergeContigs asserts d < 0.");
                string next = Sequence(path[i]);
                if (next.Length < -d || seq.Length < -d) throw new InvalidOperationException("MergeContigs asserts an overlap within both sequences.");
                if (!AbyssMergeJoin(seq, next, -d, AbyssMergeMinOverlap, AbyssMergeMinIdentity, 'n'))
                    warnings.Add($"warning: the head of {g.NodeName(path[i])} does not match the tail of the previous contig");
            }

            fasta.Append('>').Append(pathIds[pi]).Append(' ').Append(seq.Length).Append(' ').Append(coverage.ToString(CultureInfo.InvariantCulture))
                 .Append(' ').Append(g.NodeName(path[0]));
            if (path.Count == 3) fasta.Append(',').Append(g.NodeName(path[1]));
            else if (path.Count > 3) fasta.Append(",...");
            if (path.Count > 1) fasta.Append(',').Append(g.NodeName(path[^1]));
            fasta.Append('\n').Append(seq).Append('\n');
        }

        string graph = "";
        if (options.WriteGraph)
        {
            for (int i = 0; i < paths.Count; i++)
            {
                if (paths[i].Count == 0) continue;
                int u = g.Merge(paths[i]);
                g.ContigNames[u / 2] = pathIds[i];
                g.Register(pathIds[i], u / 2);
            }

            for (int i = 0; i < paths.Count; i++)
            {
                if (paths[i].Count == 0)
                {
                    g.RemoveVertex(2 * g.FindContig(pathIds[i])); // without clear_vertex: a neighbour's edge to it makes the graph writers assert
                }
                else g.RemoveVertexIfUnambiguous(paths[i]);
            }

            graph = g.Write(options.GraphFormat, "MergeContigs", options.CommandLine);
        }

        return new AbyssMergeContigsResult(fasta.ToString(), graph, warnings);
    }

    private sealed partial class PoGraph
    {
        public bool HasContig(string name) => _ids.ContainsKey(name);

        public void Register(string name, int contig) => _ids[name] = contig;
    }
}
