using System.Globalization;
using System.Reflection;
using System.Text;
using SuffixTree.Esa;
using Seqeron.Genomics.Chromosome;

// Orchestrator's independent differential driver for S3.9 (public API of the product; Genomics through its public FindSyntenicBlocks and, by reflection, the private MgapsClusterer).
// prod <cases> <out>   product Cluster / ClusterPooled on the anchors of each case (materialised, streaming, permuted input, List, enumerable: all must agree)
// geno <cases> <out>   Genomics MgapsClusterer by reflection on the same anchors (per group, or pooled and cut)
// e2e  <cases> <out> <work>  sequences -> Genomics FindSyntenicBlocks and the product's walk + ClusterPooled
sealed class Case
{
    public string Id = ""; public char Mode; public long C, S, D; public double F; public long[] Lengths = [];
    public List<Anchor> Anchors = new();
}

readonly struct CollectSink(List<string> into) : IChainSink
{
    public void Add(long documentId, Strand strand, ReadOnlySpan<ChainMatch> matches)
    {
        var sb = new StringBuilder();
        sb.Append("K ").Append(documentId).Append(' ').Append((int)strand).Append(' ').Append(matches.Length).Append(" |");
        foreach (var m in matches) sb.Append(' ').Append(m.ReferenceOffset).Append(' ').Append(m.QueryOffset).Append(' ').Append(m.Length).Append(' ').Append(m.Overlap).Append(' ').Append(m.ReferenceGap).Append(' ').Append(m.QueryGap).Append(" ;");
        into.Add(sb.ToString());
    }
}

static class P
{
    static string Ex(Exception e) => "X " + e.GetType().Name + " " + (e is ArgumentException ae ? ae.ParamName ?? "-" : "-");
    public static List<Case> Read(string path)
    {
        var res = new List<Case>(); Case? cur = null;
        foreach (var line in File.ReadLines(path))
        {
            var t = line.Split(' ', StringSplitOptions.RemoveEmptyEntries);
            if (t.Length == 0) continue;
            switch (t[0])
            {
                case "C": cur = new Case { Id = t[1], Mode = t[2][0], C = long.Parse(t[3]), S = long.Parse(t[4]), F = double.Parse(t[5], CultureInfo.InvariantCulture), D = long.Parse(t[6]) }; res.Add(cur); break;
                case "L": cur!.Lengths = t.Skip(2).Select(long.Parse).ToArray(); break;
                case "A": cur!.Anchors.Add(new Anchor(long.Parse(t[1]), long.Parse(t[2]), long.Parse(t[3]), long.Parse(t[4]), (Strand)int.Parse(t[5]))); break;
            }
        }
        return res;
    }

    public static string Fmt(ChainCluster c)
    {
        var sb = new StringBuilder();
        sb.Append("K ").Append(c.DocumentId).Append(' ').Append((int)c.Strand).Append(' ').Append(c.Matches.Count).Append(" |");
        foreach (var m in c.Matches) sb.Append(' ').Append(m.ReferenceOffset).Append(' ').Append(m.QueryOffset).Append(' ').Append(m.Length).Append(' ').Append(m.Overlap).Append(' ').Append(m.ReferenceGap).Append(' ').Append(m.QueryGap).Append(" ;");
        sb.Append(" || ").Append(c.ReferenceStart).Append(' ').Append(c.ReferenceEnd).Append(' ').Append(c.QueryStart).Append(' ').Append(c.QueryEnd).Append(' ').Append(c.Length);
        return sb.ToString();
    }

    static IEnumerable<Anchor> Lazy(List<Anchor> a) { foreach (var x in a) yield return x; }

    public static List<string> Run(Case c, string form, List<Anchor> anchors)
    {
        var opt = new ChainOptions(c.C, c.S, c.F, c.D);
        IReadOnlyList<ChainCluster> r;
        if (form == "array") r = c.Mode == 'D' ? MatchChaining.Cluster(anchors.ToArray(), opt) : MatchChaining.ClusterPooled(anchors.ToArray(), c.Lengths, opt);
        else if (form == "list") r = c.Mode == 'D' ? MatchChaining.Cluster(anchors, opt) : MatchChaining.ClusterPooled(anchors, c.Lengths, opt);
        else if (form == "lazy") r = c.Mode == 'D' ? MatchChaining.Cluster(Lazy(anchors), opt) : MatchChaining.ClusterPooled(Lazy(anchors), c.Lengths, opt);
        else
        {
            var into = new List<string>(); var sink = new CollectSink(into);
            if (c.Mode == 'D') MatchChaining.Cluster<CollectSink>(anchors.ToArray(), opt, ref sink); else MatchChaining.ClusterPooled<CollectSink>(anchors.ToArray(), c.Lengths, opt, ref sink);
            return into;
        }
        return r.Select(Fmt).ToList();
    }

    public static string Strip(string k) { int i = k.IndexOf(" || ", StringComparison.Ordinal); return i < 0 ? k : k[..i]; }

    public static void Prod(string cases, string outp)
    {
        using var w = new StreamWriter(outp);
        int mism = 0;
        foreach (var c in Read(cases))
        {
            w.WriteLine("C " + c.Id);
            try
            {
                var main = Run(c, "array", c.Anchors);
                var rng = new Random(c.Id.GetHashCode() ^ 12345);
                var perm = c.Anchors.OrderBy(_ => rng.Next()).ToList();
                var rev = Enumerable.Reverse(c.Anchors).ToList();
                var forms = new (string, List<string>)[]
                {
                    ("list", Run(c, "list", c.Anchors)), ("lazy", Run(c, "lazy", c.Anchors)),
                    ("perm", Run(c, "array", perm)), ("rev", Run(c, "array", rev)),
                };
                foreach (var (name, got) in forms) if (!got.SequenceEqual(main)) { w.WriteLine("MISMATCH " + name); mism++; }
                var stream = Run(c, "stream", c.Anchors);
                if (!stream.SequenceEqual(main.Select(Strip))) { w.WriteLine("MISMATCH stream"); mism++; }
                foreach (var k in main) w.WriteLine(k);
            }
            catch (Exception e) { w.WriteLine(Ex(e)); }
            w.WriteLine("E");
        }
        Console.WriteLine("prod done, form mismatches: " + mism);
    }

    // ---- Genomics MgapsClusterer by reflection ----
    public static void Geno(string cases, string outp)
    {
        var t = typeof(GenomeAssemblyAnalyzer).GetNestedType("MgapsClusterer", BindingFlags.NonPublic)!;
        var ctor = t.GetConstructors(BindingFlags.Public | BindingFlags.Instance)[0];
        var cluster = t.GetMethod("Cluster", BindingFlags.Public | BindingFlags.Instance)!;
        using var w = new StreamWriter(outp);
        foreach (var c in Read(cases))
        {
            w.WriteLine("C " + c.Id);
            try
            {
                var clusterer = ctor.Invoke([(int)c.D, c.S, c.C, c.F]);
                List<(Strand, long)> keys;
                var starts = new long[c.Lengths.Length + 1]; long at = 0;
                for (int i = 0; i < c.Lengths.Length; i++) { starts[i] = at; at += c.Lengths[i] + 1; } starts[c.Lengths.Length] = at;
                var groups = new SortedDictionary<(int, long), List<Anchor>>();
                foreach (var a in c.Anchors) { var key = ((int)a.Strand, c.Mode == 'D' ? a.DocumentId : 0); if (!groups.TryGetValue(key, out var l)) groups[key] = l = new(); l.Add(a); }
                foreach (var ((strand, doc), list) in groups)
                {
                    var triples = list.Select(a => ((int)(a.ReferenceOffset + (c.Mode == 'D' ? 0 : starts[a.DocumentId])), (int)a.QueryOffset, (int)a.Length)).ToList();
                    dynamic res = cluster.Invoke(clusterer, [triples])!;
                    foreach (var chain in res)
                    {
                        var ch = new List<(long, long, long)>();
                        foreach (var m in chain) ch.Add(((long)m.Item1, (long)m.Item2, (long)m.Item3));
                        if (c.Mode == 'D') Emit(w, doc, strand, ch, 0);
                        else
                        {
                            int i = 0;
                            while (i < ch.Count)
                            {
                                int rec = Rec(starts, ch[i].Item1); int j = i + 1;
                                while (j < ch.Count && Rec(starts, ch[j].Item1) == rec) j++;
                                Emit(w, rec, strand, ch.GetRange(i, j - i), starts[rec]); i = j;
                            }
                        }
                    }
                }
            }
            catch (Exception e) { w.WriteLine(Ex(e)); }
            w.WriteLine("E");
        }
    }
    static int Rec(long[] starts, long pos) { int idx = Array.BinarySearch(starts, 0, starts.Length - 1, pos); return idx >= 0 ? idx : ~idx - 1; }
    static void Emit(StreamWriter w, long doc, int strand, List<(long, long, long)> ch, long off)
    {
        var sb = new StringBuilder("K " + doc + " " + strand + " " + ch.Count + " |");
        foreach (var m in ch) sb.Append(' ').Append(m.Item1 - off).Append(' ').Append(m.Item2).Append(' ').Append(m.Item3).Append(" ;");
        w.WriteLine(sb.ToString());
    }
}

