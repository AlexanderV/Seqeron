using System.Text;
using SuffixTree.Esa;

// Independent differential driver for S3.8 (public API only).
// build <dir>: for each case in <dir>/manifest.tsv (id, separator, fasta) builds containers base/all/s1..s7/w(asc)/wr(desc)/wm(mixed) into <dir>/c<id>.<tag>.sesa
// query <dir>: for each container answers <dir>/c<id>.q and writes <dir>/c<id>.<tag>.out
static string Ex(Exception e) => "EX:" + e.GetType().Name + ":" + (e is ArgumentException ae ? ae.ParamName ?? "" : "");

static void BuildOne(string fasta, char sep, string target, EsaBuildOptions o)
{
    if (File.Exists(target)) File.Delete(target);
    var fo = new FastaOptions { Separator = sep };
    EsaIndexBuilder.Build(IIndexInput.FromFasta(fasta, fo), target, o);
}

static void Add(string path, int kind)
{
    switch (kind)
    {
        case 1: EsaDerivedSections.AddDocArraySection(path, fsync: false); break;
        case 2: EsaDerivedSections.AddDocCountSection(path, fsync: false); break;
        case 3: EsaDerivedSections.AddDocBitsSection(path, fsync: false); break;
    }
}

if (args[0] == "build")
{
    string dir = args[1];
    foreach (string line in File.ReadLines(Path.Combine(dir, "manifest.tsv")))
    {
        var f = line.Split('\t');
        string id = f[0]; char sep = f[1][0]; string fa = Path.Combine(dir, f[2]);
        var baseO = new EsaBuildOptions { Fsync = false };
        string T(string tag) => Path.Combine(dir, $"c{id}.{tag}.sesa");
        try
        {
            BuildOne(fa, sep, T("base"), baseO);
            BuildOne(fa, sep, T("all"), baseO with { IncludeDocArray = true, IncludeDocCount = true, IncludeDocBits = true });
            bool mut = Environment.GetEnvironmentVariable("MUT") == "1";
            for (int s = 1; s <= 7; s++)
                if (!mut || s == 1 || s == 2 || s == 4) BuildOne(fa, sep, T("s" + s), baseO with { IncludeDocArray = (s & 1) != 0, IncludeDocCount = (s & 2) != 0, IncludeDocBits = (s & 4) != 0 });
            foreach (var (tag, order) in new[] { ("wa", new[] { 1, 2, 3 }), ("wd", new[] { 3, 2, 1 }), ("wm", new[] { 2, 3, 1 }) }.Where(x => Environment.GetEnvironmentVariable("MUT") != "1" || x.Item1 == "wm"))
            {
                File.Copy(T("base"), T(tag), true);
                foreach (int k in order) Add(T(tag), k);
                // idempotence: a second call writes 0 bytes
                long again = EsaDerivedSections.AddDocArraySection(T(tag), fsync: false);
                if (again != 0) Console.WriteLine($"case {id} {tag}: second AddDocArray wrote {again}");
            }
        }
        catch (Exception e) { Console.WriteLine($"case {id} BUILD {Ex(e)} {e.Message}"); }
    }
}
else if (args[0] == "query")
{
    string dir = args[1];
    string[] tags = Environment.GetEnvironmentVariable("MUT") == "1" ? ["base", "all", "s1", "s2", "s4", "wm"] : ["base", "all", "s1", "s2", "s3", "s4", "s5", "s6", "s7", "wa", "wd", "wm"];
    var dna = StrandAlphabet.Dna;
    foreach (string line in File.ReadLines(Path.Combine(dir, "manifest.tsv")))
    {
        var f = line.Split('\t');
        string id = f[0];
        string[] pats = File.ReadAllLines(Path.Combine(dir, $"c{id}.q"));
        foreach (string tag in tags)
        {
            string path = Path.Combine(dir, $"c{id}.{tag}.sesa");
            if (!File.Exists(path)) continue;
            var sb = new StringBuilder();
            try
            {
                using var tree = EsaSuffixTreeFactory.Open(path, new EsaOpenOptions { Validation = EsaValidationLevel.Structure });
                var ci = CollectionIndex.Open(tree);
                sb.Append("SEC ").Append((int)ci.Sections).Append(' ').Append(ci.Documents.HasDocBits ? 1 : 0).Append(' ').Append(ci.Documents.Count).Append(' ').Append(ci.Documents.TextLength).AppendLine();
                long n = ci.Documents.TextLength;
                for (long p = 0; p < n + 1; p++)
                {
                    string a; try { a = ci.Documents.DocumentOf(p).ToString(); } catch (Exception e) { a = Ex(e); }
                    string b; try { long d = ci.Documents.DocumentOf(p, out long off); b = d + "/" + off; } catch (Exception e) { b = Ex(e); }
                    sb.Append("D ").Append(p).Append(' ').Append(a).Append(' ').Append(b).AppendLine();
                }
                var buf = new long[ci.Documents.Count + 4];
                foreach (string pat in pats)
                {
                    foreach (var mode in new[] { StrandMode.Forward, StrandMode.Reverse, StrandMode.Both })
                    {
                        sb.Append("Q ").Append(pat).Append(' ').Append((int)mode).Append(' ');
                        try
                        {
                            long lc = ci.LongCount(pat, mode, dna);
                            long cd = ci.CountDocuments(pat, mode, dna);
                            int w = ci.ListDocuments(pat, mode, dna, 0, buf);
                            sb.Append(lc).Append(' ').Append(cd).Append(" L:").Append(string.Join(",", buf.Take(w)));
                            foreach (var (sk, sz) in new[] { (1, 2), (2, 3), (3, 1) })
                            {
                                var page = new long[sz];
                                int pw = ci.ListDocuments(pat, mode, dna, sk, page);
                                sb.Append(" P").Append(sk).Append(':').Append(string.Join(",", page.Take(pw)));
                            }
                        }
                        catch (Exception e) { sb.Append(Ex(e)); }
                        sb.AppendLine();
                    }
                }
            }
            catch (Exception e) { sb.Append("OPEN ").Append(Ex(e)).Append(' ').AppendLine(e.Message); }
            File.WriteAllText(Path.Combine(dir, $"c{id}.{tag}.out"), sb.ToString());
        }
    }
}
else if (args[0] == "open")
{
    // open <listfile>: for every path and level 0,1,2: open the tree, attach CollectionIndex, then read through each section
    var dna = StrandAlphabet.Dna;
    foreach (string path in File.ReadLines(args[1]))
        for (int level = 0; level <= 2; level++)
        {
            string t = "", c = "", q = "";
            EsaSuffixTree? tree = null;
            try
            {
                tree = EsaSuffixTreeFactory.Open(path, new EsaOpenOptions { Validation = (EsaValidationLevel)level });
                t = "OK";
                CollectionIndex? ci = null;
                try { ci = CollectionIndex.Open(tree); c = "OK"; } catch (Exception e) { c = Ex(e) + " " + e.Message.Replace('\n', ' '); }
                if (ci is not null)
                {
                    try
                    {
                        var buf = new long[ci.Documents.Count + 2];
                        long x = 0; foreach (var pat in new[] { "A", "C", "AC", "G", "T", "CA" }) { x += ci.CountDocuments(pat, StrandMode.Both, dna); x += ci.ListDocuments(pat, StrandMode.Both, dna, 0, buf); }
                        for (long p = 0; p < Math.Min(ci.Documents.TextLength, 64); p++) x += ci.Documents.DocumentOf(p);
                        q = "OK";
                    }
                    catch (Exception e) { q = Ex(e) + " " + e.Message.Replace('\n', ' '); }
                }
            }
            catch (Exception e) { t = Ex(e) + " " + e.Message.Replace('\n', ' '); }
            finally { tree?.Dispose(); }
            Console.WriteLine($"{path}\t{level}\tT:{t}\tC:{c}\tQ:{q}");
        }
}
else if (args[0] == "limits")
{
    foreach (long n in new long[] { 0, 1, 510, 511, 512, 1022, 1_000_000, 100_000_000, 500_000_000, 2_105_263_000, 2_108_235_199, 2_108_235_200 })
        Console.WriteLine($"DocArrayBuildBytes({n}) = {EsaDerivedSections.DocArrayBuildBytes(n)}");
    foreach (var (n, r) in new (long, long)[] { (1, 1), (1000, 5), (100_000_000, 24), (100_000_000, 1_048_575), (100_000_000, 4_194_304), (500_000_000, 26_695_117), (500_000_000, 26_695_118) })
        Console.WriteLine($"DocCountBuildBytes({n},{r}) = {EsaDerivedSections.DocCountBuildBytes(n, r)}");
    foreach (var (n, b) in new (long, long)[] { (100_000_000, 280_000_000), (500_000_000, 280_000_000), (1000, 280_000_000), (1000, 1_000_000), (100_000_000, 14_000_000), (1000, 40_000), (1000, 1) })
    {
        try { Console.WriteLine($"MaxDocCountBuildDocuments({n},{b}) = {EsaDerivedSections.MaxDocCountBuildDocuments(n, b)}"); } catch (Exception e) { Console.WriteLine($"MaxDocCountBuildDocuments({n},{b}) {Ex(e)}"); }
    }
    foreach (long b in new long[] { 280_000_000, 1_000_000, 100, 13_281_288, 13_281_289 })
    {
        try { Console.WriteLine($"MaxDocArrayTextLength({b}) = {EsaDerivedSections.MaxDocArrayTextLength(b)}"); } catch (Exception e) { Console.WriteLine($"MaxDocArrayTextLength({b}) {Ex(e)}"); }
    }
    Console.WriteLine($"DefaultBuildBudgetBytes={EsaDerivedSections.DefaultBuildBudgetBytes} MaxDocuments={EsaDerivedSections.MaxDocuments} MaxListed={CollectionIndex.MaxListedDocuments}");
    foreach (var f in new Func<string>[] {
        () => EsaDerivedSections.DocArrayBuildBytes(-1).ToString(), () => EsaDerivedSections.DocCountBuildBytes(-1, 1).ToString(), () => EsaDerivedSections.DocCountBuildBytes(5, 0).ToString(),
        () => EsaDerivedSections.DocCountBuildBytes(5, 4_294_967_295).ToString(), () => EsaDerivedSections.DocCountBuildBytes(5, 4_294_967_294).ToString(), () => EsaDerivedSections.MaxDocCountBuildDocuments(-1).ToString(),
        () => EsaDerivedSections.MaxDocArrayTextLength(0).ToString(), () => EsaDerivedSections.MaxDocArrayTextLength(-5).ToString(), () => EsaDerivedSections.MaxDocCountBuildDocuments(5, -5).ToString() })
    { try { Console.WriteLine("ok " + f()); } catch (Exception e) { Console.WriteLine(Ex(e)); } }
}
else if (args[0] == "refuse")
{
    // refuse <dir>: refusals of the builder options and of the writers, with the case c0 of <dir> (a separated collection) and a legacy build of the same file
    string dir = args[1]; string fa = Path.Combine(dir, "c0.fa"); char sep = File.ReadLines(Path.Combine(dir, "manifest.tsv")).First().Split('\t')[1][0];
    string tmp = Path.Combine(dir, "refuse_tmp"); Directory.CreateDirectory(tmp);
    string T(string n) => Path.Combine(tmp, n);
    void Try(string label, Action a) { try { a(); Console.WriteLine(label + " -> ok"); } catch (Exception e) { Console.WriteLine(label + " -> " + Ex(e) + " | " + e.Message.Replace('\n', ' ')); } }
    var bo = new EsaBuildOptions { Fsync = false };
    BuildOne(fa, sep, T("sep.sesa"), bo);
    if (File.Exists(T("legacy.sesa"))) File.Delete(T("legacy.sesa"));
    EsaIndexBuilder.Build(IIndexInput.FromFasta(fa, new FastaOptions()), T("legacy.sesa"), bo);
    foreach (var (name, o) in new (string, EsaBuildOptions)[] { ("array", bo with { IncludeDocArray = true }), ("count", bo with { IncludeDocCount = true }), ("bits", bo with { IncludeDocBits = true }) })
    {
        Try($"legacy build +{name}", () => { if (File.Exists(T("x.sesa"))) File.Delete(T("x.sesa")); EsaIndexBuilder.Build(IIndexInput.FromFasta(fa, new FastaOptions()), T("x.sesa"), o); });
        Try($"resume build +{name}", () => { if (File.Exists(T("x.sesa"))) File.Delete(T("x.sesa")); EsaIndexBuilder.Build(IIndexInput.FromFasta(fa, new FastaOptions { Separator = sep }), T("x.sesa"), o with { Resume = true }); });
        Try($"text file build +{name}", () => { if (File.Exists(T("x.sesa"))) File.Delete(T("x.sesa")); File.WriteAllText(T("t.txt"), "ACGTACGT"); EsaIndexBuilder.Build(IIndexInput.FromTextFile(T("t.txt")), T("x.sesa"), o); });
        Try($"writer on legacy +{name}", () => { File.Copy(T("legacy.sesa"), T("y.sesa"), true); if (name == "array") EsaDerivedSections.AddDocArraySection(T("y.sesa"), false); else if (name == "count") EsaDerivedSections.AddDocCountSection(T("y.sesa"), false); else EsaDerivedSections.AddDocBitsSection(T("y.sesa"), false); });
        Try($"writer on missing file +{name}", () => { if (name == "array") EsaDerivedSections.AddDocArraySection(T("nope.sesa"), false); else if (name == "count") EsaDerivedSections.AddDocCountSection(T("nope.sesa"), false); else EsaDerivedSections.AddDocBitsSection(T("nope.sesa"), false); });
        Try($"writer null path +{name}", () => { if (name == "array") EsaDerivedSections.AddDocArraySection(null!, false); else if (name == "count") EsaDerivedSections.AddDocCountSection(null!, false); else EsaDerivedSections.AddDocBitsSection(null!, false); });
        Try($"writer empty path +{name}", () => { if (name == "array") EsaDerivedSections.AddDocArraySection("", false); else if (name == "count") EsaDerivedSections.AddDocCountSection("", false); else EsaDerivedSections.AddDocBitsSection("", false); });
        Try($"writer cancelled +{name}", () => { File.Copy(T("sep.sesa"), T("z.sesa"), true); using var cts = new CancellationTokenSource(); cts.Cancel(); if (name == "array") EsaDerivedSections.AddDocArraySection(T("z.sesa"), false, cancellation: cts.Token); else if (name == "count") EsaDerivedSections.AddDocCountSection(T("z.sesa"), false, cancellation: cts.Token); else EsaDerivedSections.AddDocBitsSection(T("z.sesa"), false, cts.Token); Console.WriteLine("   file unchanged: " + File.ReadAllBytes(T("z.sesa")).SequenceEqual(File.ReadAllBytes(T("sep.sesa"))) + ", leftovers: " + string.Join(",", Directory.GetFiles(tmp, "z.sesa.*").Select(Path.GetFileName))); });
    }
    foreach (long budget in new long[] { -1, 0, 1, 1000 })
    {
        Try($"array budget {budget}", () => { File.Copy(T("sep.sesa"), T("z.sesa"), true); EsaDerivedSections.AddDocArraySection(T("z.sesa"), false, budgetBytes: budget); Console.WriteLine("   array budget file unchanged: " + File.ReadAllBytes(T("z.sesa")).SequenceEqual(File.ReadAllBytes(T("sep.sesa")))); });
        Try($"count budget {budget}", () => { File.Copy(T("sep.sesa"), T("z.sesa"), true); EsaDerivedSections.AddDocCountSection(T("z.sesa"), false, budgetBytes: budget); Console.WriteLine("   count budget file unchanged: " + File.ReadAllBytes(T("z.sesa")).SequenceEqual(File.ReadAllBytes(T("sep.sesa")))); });
    }
    // exact budget edge: DocArrayBuildBytes(n) accepted, one less refused
    {
        using var tree = EsaSuffixTreeFactory.Open(T("sep.sesa"));
        long n = CollectionIndex.Open(tree).Documents.TextLength; long need = EsaDerivedSections.DocArrayBuildBytes(n);
        Console.WriteLine($"n={n} DocArrayBuildBytes={need}");
        foreach (long b in new[] { need - 1, need })
            Try($"array budget exactly {b}", () => { tree.Dispose(); File.Copy(T("sep.sesa"), T("z.sesa"), true); EsaDerivedSections.AddDocArraySection(T("z.sesa"), false, budgetBytes: b); });
    }
    // disposed tree
    {
        var tree = EsaSuffixTreeFactory.Open(T("sep.sesa")); var ci = CollectionIndex.Open(tree); var map = ci.Documents; tree.Dispose();
        var buf = new long[8];
        Try("disposed Sections", () => _ = ci.Sections); Try("disposed HasDocBits", () => _ = map.HasDocBits);
        Try("disposed CountDocuments", () => ci.CountDocuments("A", StrandMode.Forward, StrandAlphabet.Dna)); Try("disposed ListDocuments", () => ci.ListDocuments("A", StrandMode.Forward, StrandAlphabet.Dna, 0, buf));
        Try("disposed DocumentOf", () => map.DocumentOf(0)); Try("disposed PrepareCounting", () => ci.PrepareCounting());
    }
}
else if (args[0] == "addtry")
{
    // addtry <listfile> <tmpdir>: every listed container gets each of the three writers (on a copy); the outcome is printed
    string tmp = args[2]; Directory.CreateDirectory(tmp);
    foreach (string path in File.ReadLines(args[1]))
        foreach (int kind in new[] { 1, 2, 3 })
        {
            string cp = Path.Combine(tmp, "w.sesa"); File.Copy(path, cp, true);
            string res;
            try { Add(cp, kind); res = "ok"; } catch (Exception e) { res = Ex(e) + " | " + e.Message.Replace('\n', ' '); }
            Console.WriteLine($"{Path.GetFileName(path)}\t{kind}\t{res}\t{(res == "ok" ? Convert.ToHexString(System.Security.Cryptography.SHA256.HashData(File.ReadAllBytes(cp)))[..16] : "")}");
        }
}
else if (args[0] == "limits2")
{
    foreach (long n in new long[] { 1, 1000, 100_000_000 })
    {
        long one = EsaDerivedSections.DocCountBuildBytes(n, 1), two = EsaDerivedSections.DocCountBuildBytes(n, 2);
        foreach (long b in new[] { one - 1, one, one + 1, two - 1, two, two + 7, two + 8 })
        { try { Console.WriteLine($"MaxDocCountBuildDocuments({n},{b}) = {EsaDerivedSections.MaxDocCountBuildDocuments(n, b)}"); } catch (Exception e) { Console.WriteLine($"MaxDocCountBuildDocuments({n},{b}) {Ex(e)}"); } }
        long a0 = EsaDerivedSections.DocArrayBuildBytes(0), an = EsaDerivedSections.DocArrayBuildBytes(n);
        foreach (long b in new[] { a0 - 1, a0, an - 1, an, an + 1 })
        { try { Console.WriteLine($"MaxDocArrayTextLength({b}) = {EsaDerivedSections.MaxDocArrayTextLength(b)}"); } catch (Exception e) { Console.WriteLine($"MaxDocArrayTextLength({b}) {Ex(e)}"); } }
    }
    foreach (long b in new long[] { 1_000_000_000, 10_000_000_000, 100_000_000_000, 1_000_000_000_000, 10_000_000_000_000, long.MaxValue / 2, long.MaxValue })
    {
        try { Console.WriteLine($"MaxDocCountBuildDocuments(1000,{b}) = {EsaDerivedSections.MaxDocCountBuildDocuments(1000, b)}"); } catch (Exception e) { Console.WriteLine($"MaxDocCountBuildDocuments(1000,{b}) {Ex(e)}"); }
        try { Console.WriteLine($"MaxDocCountBuildDocuments(1,{b}) = {EsaDerivedSections.MaxDocCountBuildDocuments(1, b)}"); } catch (Exception e) { Console.WriteLine($"MaxDocCountBuildDocuments(1,{b}) {Ex(e)}"); }
        try { Console.WriteLine($"MaxDocArrayTextLength({b}) = {EsaDerivedSections.MaxDocArrayTextLength(b)}"); } catch (Exception e) { Console.WriteLine($"MaxDocArrayTextLength({b}) {Ex(e)}"); }
    }
    foreach (var (n, r) in new (long, long)[] { (long.MaxValue / 2, 4_294_967_294), (long.MaxValue, 4_294_967_294), (1, 4_294_967_294), (1, 4_294_967_295) })
    { try { Console.WriteLine($"DocCountBuildBytes({n},{r}) = {EsaDerivedSections.DocCountBuildBytes(n, r)}"); } catch (Exception e) { Console.WriteLine($"DocCountBuildBytes({n},{r}) {Ex(e)}"); } }
}
else if (args[0] == "query2")
{
    string dir = args[1];
    string[] tags = Environment.GetEnvironmentVariable("MUT") == "1" ? ["base", "all", "s1", "s2", "s4", "wm"] : ["base", "all", "s1", "s2", "s3", "s4", "s5", "s6", "s7", "wa", "wd", "wm"];
    var dna = StrandAlphabet.Dna;
    foreach (string line in File.ReadLines(Path.Combine(dir, "manifest.tsv")))
    {
        var f = line.Split('\t'); string id = f[0]; char sep = f[1][0];
        string[] pats = File.ReadAllLines(Path.Combine(dir, $"c{id}.q")).Where(p => !p.Contains(sep)).ToArray();
        var queries = new List<string>();
        for (int i = 0; i + 2 < pats.Length && queries.Count < 10; i += 3) queries.Add(pats[i] + pats[i + 1] + pats[i + 2]);
        foreach (string tag in tags)
        {
            string path = Path.Combine(dir, $"c{id}.{tag}.sesa");
            if (!File.Exists(path)) continue;
            var sb = new StringBuilder();
            try
            {
                using var tree = EsaSuffixTreeFactory.Open(path, new EsaOpenOptions { Validation = EsaValidationLevel.Structure });
                var ci = CollectionIndex.Open(tree);
                var hits = new CollectionHit[400];
                foreach (string pat in pats)
                    foreach (var mode in new[] { StrandMode.Forward, StrandMode.Reverse, StrandMode.Both })
                    {
                        sb.Append("L ").Append(pat).Append(' ').Append((int)mode).Append(' ');
                        try { int w = ci.Locate(pat, mode, dna, 0, hits); sb.Append(w).Append(':').Append(string.Join(";", hits.Take(w).Select(h => $"{h.Document},{h.Offset},{(int)h.Strand},{h.StrandOffset},{h.Length}"))); int w2 = ci.Locate(pat, mode, dna, 2, hits); sb.Append(" skip2:").Append(w2).Append(':').Append(w2 > 0 ? $"{hits[0].Document},{hits[0].Offset}" : ""); }
                        catch (Exception e) { sb.Append(Ex(e)); }
                        sb.AppendLine();
                    }
                foreach (string q in queries)
                    foreach (var mode in new[] { StrandMode.Forward, StrandMode.Reverse, StrandMode.Both })
                    {
                        foreach (long minLen in new long[] { 1, 2, 3 })
                        {
                            sb.Append("M ").Append(q).Append(' ').Append((int)mode).Append(' ').Append(minLen).Append(' ');
                            try { var sink = new ListSink(); ci.FindMaximalExactMatches(q, minLen, mode, dna, ref sink); sb.Append(sink.Items.Count).Append(':').Append(string.Join(";", sink.Items)); }
                            catch (Exception e) { sb.Append(Ex(e)); }
                            sb.AppendLine();
                        }
                        foreach (var uq in Enum.GetValues<SuffixTree.MumUniqueness>())
                        {
                            sb.Append("U ").Append(q).Append(' ').Append((int)mode).Append(' ').Append(uq).Append(' ');
                            try { var sink = new ListSink(); ci.FindMaximalUniqueMatches(q, 1, mode, dna, uq, ref sink); sb.Append(sink.Items.Count).Append(':').Append(string.Join(";", sink.Items)); }
                            catch (Exception e) { sb.Append(Ex(e)); }
                            sb.AppendLine();
                        }
                    }
                try
                {
                    var kc = ci.KCommon(); sb.Append("K docs ").Append(kc.Documents);
                    for (long qd = 1; qd <= kc.Documents; qd++) sb.Append(" | ").Append(qd).Append(':').Append(kc.Length(qd)).Append(':').Append(string.Join(",", kc.Substrings(qd).Take(3)));
                    sb.AppendLine();
                }
                catch (Exception e) { sb.Append("K ").Append(Ex(e)).AppendLine(); }
            }
            catch (Exception e) { sb.Append("OPEN ").Append(Ex(e)).Append(' ').AppendLine(e.Message); }
            File.WriteAllText(Path.Combine(dir, $"c{id}.{tag}.out2"), sb.ToString());
        }
    }
}

struct ListSink : ICollectionMatchSink
{
    public List<string> Items;
    public ListSink() { Items = new List<string>(); }
    public void Add(in CollectionMatch m) => Items.Add($"{(int)m.Strand},{m.Document},{m.Offset},{m.QueryStart},{m.ForwardQueryStart},{m.Length}");
}
