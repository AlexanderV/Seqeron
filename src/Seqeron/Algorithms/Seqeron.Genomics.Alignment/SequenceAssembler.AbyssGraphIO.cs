using System.Globalization;
using System.Text;

namespace Seqeron.Genomics.Alignment;

// ASSEMBLY-SCAFFOLD-001 R25a: the graph file formats of ABySS 2.3.7 (Graph/GraphIO.h read_graph / write_graph; AdjIO.h, DotIO.h, GfaIO.h, AsqgIO.h,
// SAMIO.h, FastaIO.h; Common/ContigProperties.h operator<<), verified against the real AdjList / abyss-todot style binaries (apt abyss 2.3.7).

/// <summary>A graph file format of the ABySS graph tools.</summary>
public enum AbyssGraphFormat
{
    /// <summary><c>--adj</c>: the ABySS adjacency format.</summary>
    Adj,
    /// <summary><c>--dot</c> / <c>--gv</c>: GraphViz.</summary>
    Dot,
    /// <summary><c>--dot-meancov</c> (MergeContigs): GraphViz with the mean coverage <c>c=</c> instead of the k-mer coverage <c>C=</c>.</summary>
    DotMeanCov,
    /// <summary><c>--gfa</c> / <c>--gfa1</c>: GFA 1.</summary>
    Gfa1,
    /// <summary><c>--gfa2</c>: GFA 2.</summary>
    Gfa2,
    /// <summary><c>--asqg</c>.</summary>
    Asqg,
    /// <summary><c>--sam</c>: <c>@SQ</c> header lines and one alignment per overlap edge.</summary>
    Sam,
}

public static partial class SequenceAssembler
{
    private const string AbyssVersionText = "2.3.7";

    /// <summary>
    /// Converts a contig adjacency graph between the ABySS graph formats: the input format is detected from its first character as <c>read_graph</c> does (ADJ, GraphViz dot, GFA 1 / GFA 2,
    /// ASQG, a SAM header or a contig FASTA, which has vertices only) and the output is what the ABySS tools write with <c>--adj</c>, <c>--dot</c>, <c>--gfa1</c>, <c>--gfa2</c>,
    /// <c>--asqg</c> or <c>--sam</c>.
    /// </summary>
    /// <param name="graphText">The input graph.</param>
    /// <param name="k">The k-mer size <c>-k</c>: the default edge distance is <c>-(k-1)</c>.</param>
    /// <param name="format">The output format.</param>
    /// <param name="program">The program name of the SAM <c>@PG</c> line.</param>
    /// <param name="commandLine">The command line of the SAM <c>@PG</c> line.</param>
    public static string ConvertAbyssGraph(string graphText, int k, AbyssGraphFormat format, string program = "AdjList", string commandLine = "AdjList")
    {
        ArgumentNullException.ThrowIfNull(graphText);
        ArgumentNullException.ThrowIfNull(program);
        ArgumentNullException.ThrowIfNull(commandLine);
        ArgumentOutOfRangeException.ThrowIfLessThan(k, 1);
        if (!Enum.IsDefined(format)) throw new ArgumentException("unknown graph format.", nameof(format));
        return PoGraph.ReadAdj(graphText, k).Write(format, program, commandLine);
    }

    private sealed partial class PoGraph
    {
        /// <summary>The formats other than ADJ (<c>read_graph</c>).</summary>
        private static PoGraph ReadForeign(string text, int k)
        {
            var g = new PoGraph { K = k };
            try
            {
                if (text[0] == '@') g.ReadSamHeader(text);
                else if (text[0] is 'd' or 'g') g.ReadDot(text);
                else if (text[0] == '>') g.ReadFastaVertices(text);
                else if (text.StartsWith("HT", StringComparison.Ordinal)) g.ReadAsqg(text);
                else if (text.StartsWith("H\t", StringComparison.Ordinal)) g.ReadGfa(text);
                else throw new ArgumentException($"Unknown graph file format: `{text[..Math.Min(2, text.Length)]}'.");
            }
            catch (IndexOutOfRangeException e) // a record or header line with fields missing
            {
                throw new ArgumentException("graph: truncated record (a line has fewer fields than its record type needs).", e);
            }
            if (g.NumVertices == 0) throw new ArgumentException("The graph has no vertices.");
            return g;
        }

        private void AddNamed(string name, uint length, uint coverage)
        {
            _ids[name] = ContigNames.Count;
            AddVertex(name, length, coverage);
        }

        private static uint ParseUInt(string s, string what) =>
            uint.TryParse(s, NumberStyles.None, CultureInfo.InvariantCulture, out uint v) ? v : throw new ArgumentException($"invalid {what}: '{s}'.");

        private static int ParseInt(string s, string what) =>
            int.TryParse(s, NumberStyles.AllowLeadingSign, CultureInfo.InvariantCulture, out int v) ? v : throw new ArgumentException($"invalid {what}: '{s}'.");

        private static IEnumerable<string> Lines(string text) => text.Split('\n').Select(l => l.TrimEnd('\r')).Where(l => l.Length > 0);

        private void ReadSamHeader(string text)
        {
            foreach (string line in Lines(text))
            {
                if (line[0] != '@') break;
                var t = line.Split([' ', '\t'], StringSplitOptions.RemoveEmptyEntries);
                if (t[0] != "@SQ") continue;
                // ">> expect(\"LN:\") >> length >> coverage": a second number must follow the length, so the SAM the tools write cannot be read back
                if (t.Length < 4 || !t[1].StartsWith("SN:", StringComparison.Ordinal) || !t[2].StartsWith("LN:", StringComparison.Ordinal) || !uint.TryParse(t[3], out uint coverage))
                    throw new InvalidOperationException("read_sam_header: Assertion `ss' failed (a contig graph needs a length and a coverage after LN:).");
                AddNamed(t[1][3..], ParseUInt(t[2][3..], "LN"), coverage);
            }

            if (NumVertices == 0) throw new ArgumentException("error: no @SQ records in the SAM header");
        }

        private void ReadFastaVertices(string text)
        {
            string? name = null;
            uint coverage = 0, n = 0;
            void Flush()
            {
                if (name != null) AddNamed(name, n, coverage); // the length is that of the sequence
            }

            foreach (string line in Lines(text))
            {
                if (line[0] == '>')
                {
                    Flush();
                    var t = line[1..].Split([' ', '\t'], StringSplitOptions.RemoveEmptyEntries);
                    name = t[0];
                    coverage = t.Length > 2 && uint.TryParse(t[2], out uint c) ? c : 0;
                    n = 0;
                }
                else n += (uint)line.Length;
            }

            Flush();
        }

        private void ReadAsqg(string text)
        {
            foreach (string line in Lines(text))
            {
                var t = line.Split([' ', '\t'], StringSplitOptions.RemoveEmptyEntries);
                switch (t[0])
                {
                    case "HT":
                        break;
                    case "VT":
                        {
                            uint length = t[2] == "*" ? ParseUInt(t[3].Replace("LN:i:", "", StringComparison.Ordinal), "LN") : (uint)t[2].Length;
                            var kc = t.Skip(3).FirstOrDefault(f => f.StartsWith("KC:i:", StringComparison.Ordinal));
                            AddNamed(t[1], length, kc == null ? 0 : ParseUInt(kc[5..], "KC"));
                            break;
                        }

                    case "ED":
                        {
                            uint s1 = ParseUInt(t[3], "s1"), e1 = ParseUInt(t[4], "e1"), s2 = ParseUInt(t[6], "s2");
                            var ep = -(int)(e1 - s1 + 1);
                            int u = 2 * FindContig(t[1]) + (s1 == 0 ? 1 : 0);
                            int v = 2 * FindContig(t[2]) + (s2 > 0 ? 1 : 0);
                            if (!HasEdge(u, v)) AddEdge(u, v, ep);
                            break;
                        }

                    default:
                        throw new ArgumentException($"error: unknown record type: `{t[0]}'");
                }
            }
        }

        private void ReadGfa(string text)
        {
            bool addVertices = true;
            foreach (string line in Lines(text))
            {
                var t = line.Split('\t');
                switch (t[0])
                {
                    case "S" when addVertices:
                        {
                            uint length;
                            int next;
                            if (t[2].Length > 0 && char.IsAsciiDigit(t[2][0])) { length = ParseUInt(t[2], "length"); next = 4; } // GFA 2: length, sequence
                            else
                            {
                                string seq = t[2];
                                length = seq == "*" ? ParseUInt(t[3].Replace("LN:i:", "", StringComparison.Ordinal), "LN") : (uint)seq.Length;
                                next = seq == "*" ? 4 : 3;
                            }

                            uint coverage = next < t.Length && t[next].StartsWith("KC:i:", StringComparison.Ordinal) ? ParseUInt(t[next][5..], "KC") : 0;
                            AddNamed(t[1], length, coverage);
                            break;
                        }

                    case "L":
                        {
                            int u = 2 * FindContig(t[1]) + (t[2] == "-" ? 1 : 0);
                            int v = 2 * FindContig(t[3]) + (t[4] == "-" ? 1 : 0);
                            int d = t[5] == "*" ? DefaultDistance : -ParseInt(t[5].TrimEnd('M'), "overlap");
                            AddEdge(u, v, d);
                            break;
                        }

                    case "E":
                        {
                            int u = ParseNode(t[2]), v = ParseNode(t[3]);
                            int us = ParseInt(t[4].TrimEnd('$'), "ustart"), ue = ParseInt(t[5].TrimEnd('$'), "uend");
                            int vs = ParseInt(t[6].TrimEnd('$'), "vstart"), ve = ParseInt(t[7].TrimEnd('$'), "vend");
                            if (ue - us != ve - vs) throw new ArgumentException($"error: alignment contains gaps: {t[1]}\t{t[2]}\t{t[3]}");
                            AddEdge(u, v, -(ue - us));
                            break;
                        }

                    case "G":
                        AddEdge(ParseNode(t[2]), ParseNode(t[3]), ParseInt(t[4], "distance"));
                        break;
                    default:
                        break; // H, comments, containments, fragments, paths and sets are ignored
                }
            }
        }

        private void ReadDot(string text)
        {
            var tok = TokenizeDot(text);
            int i = 0;
            string Next() => i < tok.Count ? tok[i++] : throw new ArgumentException("dot: unexpected end of file.");
            void Expect(string e)
            {
                if (Next() != e) throw new ArgumentException($"dot: expected '{e}'.");
            }

            Dictionary<string, string> Attributes()
            {
                var d = new Dictionary<string, string>(StringComparer.Ordinal);
                Expect("[");
                while (true)
                {
                    string key = Next();
                    if (key == "]") return d;
                    if (key == ",") continue;
                    Expect("=");
                    d[key] = Next();
                }
            }

            Expect("digraph");
            string token;
            do token = Next();
            while (token != "{"); // the graph name
            int edgeDefault = DefaultDistance;
            while (i < tok.Count && tok[i] is "graph" or "edge" or "node")
            {
                string what = Next();
                var a = Attributes();
                if (what == "graph" && a.TryGetValue("k", out var kv) && ParseInt(kv, "k") != K)
                    throw new ArgumentException($"dot: the graph has k={kv} but -k is {K}.");
                if (what == "edge" && a.TryGetValue("d", out var dv)) edgeDefault = ParseInt(dv, "d");
                if (i < tok.Count && tok[i] == ";") i++;
            }

            bool addVertices = NumVertices == 0;
            var added = new List<(string Name, uint Length, uint Coverage)>();

            void FlushVertices()
            {
                if (!addVertices || added.Count == 0) return;
                for (int v = 0; v < added.Count; v += 2)
                {
                    // the two strands of a contig may be listed in either order (abyss-paired-dbg -g writes name- first for some contigs)
                    string first = added[v].Name;
                    if (v + 1 >= added.Count || first[^1] is not ('+' or '-') || added[v + 1].Name != first[..^1] + (first[^1] == '+' ? "-" : "+"))
                        throw new ArgumentException("dot: vertices must be listed as name+ name- pairs.");
                    AddNamed(first[..^1], added[v].Length, added[v].Coverage);
                }

                added.Clear();
            }

            while (i < tok.Count && tok[i] != "}")
            {
                string uname = Next();
                string c = Next();
                if (c == ";") added.Add((uname, 0, 0));
                else if (c == "[")
                {
                    i--;
                    var a = Attributes();
                    added.Add((uname, a.TryGetValue("l", out var l) ? ParseUInt(l, "l") : 0, a.TryGetValue("C", out var cv) ? ParseUInt(cv, "C") : 0));
                }
                else if (c == "->")
                {
                    FlushVertices();
                    int u = ParseNode(uname);
                    if (i < tok.Count && tok[i] == "{")
                    {
                        i++;
                        while (tok[i] != "}") AddDirected(u, ParseNode(Next()), edgeDefault);
                        i++;
                    }
                    else
                    {
                        int v = ParseNode(Next());
                        int d = edgeDefault;
                        if (i < tok.Count && tok[i] == "[" && Attributes().TryGetValue("d", out var dv)) d = ParseInt(dv, "d");
                        if (HasEdge(u, v)) throw new ArgumentException("error: parallel edges");
                        AddDirected(u, v, d);
                    }
                }
                else throw new ArgumentException($"error: Expected `[' or `->' and saw `{c}'.");

                if (i < tok.Count && tok[i] == ";") i++;
            }

            FlushVertices();
        }

        private static List<string> TokenizeDot(string text)
        {
            var tok = new List<string>();
            int i = 0;
            while (i < text.Length)
            {
                char c = text[i];
                if (char.IsWhiteSpace(c)) { i++; continue; }
                if (c == '"')
                {
                    int end = text.IndexOf('"', i + 1);
                    if (end < 0) throw new ArgumentException("dot: unterminated string.");
                    tok.Add(text[(i + 1)..end]);
                    i = end + 1;
                }
                else if (c is '[' or ']' or '{' or '}' or '=' or ';' or ',')
                {
                    tok.Add(c.ToString());
                    i++;
                }
                else if (c == '-' && i + 1 < text.Length && text[i + 1] == '>')
                {
                    tok.Add("->");
                    i += 2;
                }
                else
                {
                    int start = i++;
                    while (i < text.Length && !char.IsWhiteSpace(text[i]) && text[i] is not ('[' or ']' or '{' or '}' or '=' or ';' or ',' or '"')) i++;
                    tok.Add(text[start..i]);
                }
            }

            return tok;
        }

        /// <summary><c>write_graph</c> in the given format.</summary>
        public string Write(AbyssGraphFormat format, string program, string commandLine) => format switch
        {
            AbyssGraphFormat.Adj => WriteAdj(),
            AbyssGraphFormat.Dot => WriteDot(false),
            AbyssGraphFormat.DotMeanCov => WriteDot(true),
            AbyssGraphFormat.Gfa1 => WriteGfa1(),
            AbyssGraphFormat.Gfa2 => WriteGfa2(),
            AbyssGraphFormat.Asqg => WriteAsqg(),
            _ => WriteSam(program, commandLine),
        };

        private static string Num(long v) => v.ToString(CultureInfo.InvariantCulture);

        private string WriteDot(bool meanCoverage)
        {
            var sb = new StringBuilder("digraph adj {\n");
            sb.Append("graph [k=").Append(K).Append("]\nedge [d=").Append(DefaultDistance).Append("]\n");
            for (int u = 0; u < NumVertices; u++)
            {
                if (Removed[u]) continue;
                sb.Append('"').Append(NodeName(u)).Append("\" [l=").Append(Length[u]);
                if (meanCoverage)
                {
                    float coverage = (float)Coverage[u] / (uint)(Length[u] - K + 1);
                    sb.Append(" c=").Append(coverage.ToString("G6", CultureInfo.InvariantCulture).Replace("E+", "e+", StringComparison.Ordinal));
                }
                else sb.Append(" C=").Append(Coverage[u]);

                sb.Append("]\n");
            }

            for (int u = 0; u < NumVertices; u++)
            {
                if (Removed[u]) continue;
                for (int i = 0; i < Out[u].Count; i++)
                {
                    AssertTarget(Out[u][i]);
                    sb.Append('"').Append(NodeName(u)).Append("\" -> \"").Append(NodeName(Out[u][i])).Append('"');
                    if (Dist[u][i] != DefaultDistance) sb.Append(" [d=").Append(Dist[u][i]).Append(']');
                    sb.Append('\n');
                }
            }

            return sb.Append("}\n").ToString();
        }

        /// <summary>The edges written by the GFA / ASQG writers: one of each complementary pair.</summary>
        private IEnumerable<(int U, int V, int D)> CanonicalEdges()
        {
            for (int u = 0; u < NumVertices; u++)
            {
                if (Removed[u]) continue;
                for (int i = 0; i < Out[u].Count; i++)
                    if (u <= (Out[u][i] ^ 1)) yield return (u, Out[u][i], Dist[u][i]);
            }
        }

        private string WriteGfa1()
        {
            var sb = new StringBuilder("H\tVN:Z:1.0\n");
            for (int u = 0; u < NumVertices; u += 2)
            {
                if (Removed[u]) continue;
                sb.Append("S\t").Append(ContigNames[u / 2]).Append("\t*\tLN:i:").Append(Length[u]);
                if (Coverage[u] > 0) sb.Append("\tKC:i:").Append(Coverage[u]);
                sb.Append('\n');
            }

            foreach (var (u, v, d) in CanonicalEdges())
            {
                sb.Append("L\t").Append(ContigNames[u / 2]).Append('\t').Append((u & 1) == 1 ? '-' : '+')
                  .Append('\t').Append(ContigNames[v / 2]).Append('\t').Append((v & 1) == 1 ? '-' : '+');
                if (d <= 0) sb.Append('\t').Append(Num(-(long)d)).Append("M\n");
                else sb.Append("\t*\n");
            }

            return sb.ToString();
        }

        private static int Overlapping(int d) =>
            d <= 0 ? -d : throw new InvalidOperationException("write_gfa2 / write_asqg assert a distance <= 0.");

        private void AssertTarget(int v)
        {
            if (Removed[v]) throw new InvalidOperationException("write_graph: Assertion `!get(vertex_removed, g, v)' failed (an edge leads to a removed contig).");
        }

        private string WriteGfa2()
        {
            var sb = new StringBuilder("H\tVN:Z:2.0\n");
            for (int u = 0; u < NumVertices; u += 2)
            {
                if (Removed[u]) continue;
                sb.Append("S\t").Append(ContigNames[u / 2]).Append('\t').Append(Length[u]).Append("\t*");
                if (Coverage[u] > 0) sb.Append("\tKC:i:").Append(Coverage[u]);
                sb.Append('\n');
            }

            foreach (var (u, v, d) in CanonicalEdges())
            {
                AssertTarget(v);
                long overlap = Overlapping(d), ulen = Length[u], vlen = Length[v];
                bool us = (u & 1) == 1, vs = (v & 1) == 1;
                long ustart = us ? 0 : ulen - overlap, uend = us ? overlap : ulen;
                long vstart = !vs ? 0 : vlen - overlap, vend = !vs ? overlap : vlen;
                sb.Append("E\t*\t").Append(NodeName(u)).Append('\t').Append(NodeName(v));
                void Position(long p, long len)
                {
                    sb.Append('\t').Append(Num(p));
                    if (p == len) sb.Append('$');
                }

                Position(ustart, ulen);
                Position(uend, ulen);
                Position(vstart, vlen);
                Position(vend, vlen);
                sb.Append('\t').Append(Num(overlap)).Append("M\n");
            }

            return sb.ToString();
        }

        private string WriteAsqg()
        {
            var sb = new StringBuilder("HT\tVN:i:1\n");
            for (int u = 0; u < NumVertices; u += 2)
            {
                if (Removed[u]) continue;
                sb.Append("VT\t").Append(ContigNames[u / 2]).Append("\t*\tLN:i:").Append(Length[u]);
                if (Coverage[u] > 0) sb.Append("\tKC:i:").Append(Coverage[u]);
                sb.Append('\n');
            }

            foreach (var (u, v, d) in CanonicalEdges())
            {
                AssertTarget(v);
                long overlap = Overlapping(d), ulen = Length[u], vlen = Length[v];
                bool us = (u & 1) == 1, vs = (v & 1) == 1;
                sb.Append("ED\t").Append(ContigNames[u / 2]).Append(' ').Append(ContigNames[v / 2])
                  .Append(' ').Append(Num(us ? 0 : ulen - overlap)).Append(' ').Append(Num((us ? overlap : ulen) - 1)).Append(' ').Append(Num(ulen))
                  .Append(' ').Append(Num(!vs ? 0 : vlen - overlap)).Append(' ').Append(Num((!vs ? overlap : vlen) - 1)).Append(' ').Append(Num(vlen))
                  .Append(' ').Append(us != vs ? 1 : 0).Append(" -1\n");
            }

            return sb.ToString();
        }

        private string WriteSam(string program, string commandLine)
        {
            var sb = new StringBuilder("@HD\tVN:1.0\n@PG\tID:").Append(program).Append("\tVN:").Append(AbyssVersionText).Append("\tCL:").Append(commandLine).Append('\n');
            for (int u = 0; u < NumVertices; u += 2)
            {
                if (Removed[u]) continue;
                sb.Append("@SQ\tSN:").Append(ContigNames[u / 2]).Append("\tLN:").Append(Length[u]);
                if (Coverage[u] > 0) sb.Append("\tXC:").Append(Coverage[u]);
                sb.Append('\n');
            }

            for (int u = 0; u < NumVertices; u++)
            {
                for (int i = 0; i < Out[u].Count; i++)
                {
                    int v = Out[u][i], d = Dist[u][i];
                    AssertTarget(v);
                    if (Removed[u] || d > 0) continue;
                    long alen = -(long)d;
                    long pos = 1 + ((u & 1) == 1 ? 0 : Length[u] - alen);
                    sb.Append(ContigNames[v / 2]).Append('\t').Append((u & 1) == (v & 1) ? 0 : 16).Append('\t').Append(ContigNames[u / 2])
                      .Append('\t').Append(Num(pos)).Append("\t255\t");
                    long clip = Length[v] - alen;
                    if ((u & 1) == 1) sb.Append(Num(clip)).Append('H').Append(Num(alen)).Append("M\t");
                    else sb.Append(Num(alen)).Append('M').Append(Num(clip)).Append("H\t");
                    sb.Append("*\t0\t0\t*\t*\n");
                }
            }

            return sb.ToString();
        }
    }
}
