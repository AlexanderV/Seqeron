using System.Globalization;
using System.Text;
using SuffixTree.Esa;
using Seqeron.Genomics.Chromosome;

static class E2E
{
    public static void Run(string cases, string outp, string work)
    {
        Directory.CreateDirectory(work);
        using var w = new StreamWriter(outp);
        string? id = null; int minc = 0, kmer = 0, maxGap = 0, ddiff = 0; double fac = 0; bool uniq = false; var refs = new List<string>(); string q = "";
        void Flush()
        {
            if (id is null) return;
            w.WriteLine("S " + id);
            try
            {
                var gb = GenomeAssemblyAnalyzer.FindSyntenicBlocks(refs.Select((s, i) => ("d" + i, s)), new[] { ("q", q) }, minc, kmer, maxGap, fac, ddiff, uniq).ToList();
                foreach (var b in gb) w.WriteLine($"G {b.Seq1[1..]} {b.Start1} {b.End1} {b.Seq2} {b.Start2} {b.End2} {(b.IsInverted ? 1 : 0)}");
            }
            catch (Exception e) { w.WriteLine("GX " + e.GetType().Name); }
            try
            {
                string fa = Path.Combine(work, "c.fa"); string target = Path.Combine(work, "c.sesa");
                var sb = new StringBuilder();
                for (int i = 0; i < refs.Count; i++) sb.Append('>').Append('d').Append(i).Append('\n').Append(refs[i]).Append('\n');
                File.WriteAllText(fa, sb.ToString());
                if (File.Exists(target)) File.Delete(target);
                EsaIndexBuilder.Build(IIndexInput.FromFasta(fa, new FastaOptions { Separator = '#' }), target, new EsaBuildOptions { Fsync = false });
                var anchors = new List<Anchor>();
                using (var tree = EsaSuffixTreeFactory.Open(target))
                {
                    var ci = CollectionIndex.Open(tree);
                    var sink = new AnchorSink(anchors);
                    ci.FindMaximalUniqueMatches(q, kmer, StrandMode.Both, StrandAlphabet.Dna, uniq ? global::SuffixTree.MumUniqueness.Both : global::SuffixTree.MumUniqueness.Reference, ref sink);
                }
                foreach (var a in anchors) w.WriteLine($"A {a.DocumentId} {a.ReferenceOffset} {a.QueryOffset} {a.Length} {(int)a.Strand}");
                var opt = new ChainOptions(minc, maxGap, fac, ddiff);
                var lens = refs.Select(r => (long)r.Length).ToArray();
                var pooled = MatchChaining.ClusterPooled(anchors, lens, opt);
                foreach (var c in pooled)
                {
                    long n = q.Length;
                    long s2 = c.QueryStart, e2 = c.QueryEnd - 1;
                    if (c.Strand == Strand.Reverse) (s2, e2) = (n - 1 - e2, n - 1 - s2);
                    w.WriteLine($"B {c.DocumentId} {c.ReferenceStart} {c.ReferenceEnd - 1} {s2} {e2} {(int)c.Strand}");
                }
                foreach (var c in pooled) w.WriteLine("PK " + P.Fmt(c).Replace("K ", "", StringComparison.Ordinal));
                foreach (var c in MatchChaining.Cluster(anchors, opt)) w.WriteLine("DK " + P.Fmt(c).Replace("K ", "", StringComparison.Ordinal));
            }
            catch (Exception e) { w.WriteLine("PX " + e.GetType().Name + " " + e.Message.Split('\n')[0]); }
            w.WriteLine("E");
            id = null; refs = new(); q = "";
        }
        foreach (var line in File.ReadLines(cases))
        {
            var t = line.Split(' ');
            if (t[0] == "S") { Flush(); id = t[1]; minc = int.Parse(t[2]); kmer = int.Parse(t[3]); maxGap = int.Parse(t[4]); fac = double.Parse(t[5], CultureInfo.InvariantCulture); ddiff = int.Parse(t[6]); uniq = t[7] == "1"; }
            else if (t[0] == "R") refs.Add(t.Length > 1 ? t[1] : "");
            else if (t[0] == "Q") q = t.Length > 1 ? t[1] : "";
        }
        Flush();
    }
}

