using System.Globalization;
using System.Text.Json;
using System.Text.RegularExpressions;
using static Seqeron.Genomics.Chromosome.GenomeAssemblyAnalyzer;

namespace Seqeron.Genomics.Tests.Unit.Chromosome;

/// <summary>
/// ASSEMBLY-COMPARE-001 (B10 R16-WP3, A23-3): real MUMmer 3.23 (apt <c>mummer</c>) parity of the option matrices of <c>nucmer</c>, <c>show-coords</c>,
/// <c>show-snps</c>, <c>show-aligns</c>, <c>delta-filter</c>, of the <c>dnadiff</c> file set and of the <c>mummer</c> + <c>mgaps</c> stage pair. Every expected
/// value is the output of the real binary (tools/review/oracles/B10/mummer_suite_real_oracle.py); the C# side replays the same sequences / delta text.
/// The 3.23 behaviours that differ from the 4.0.1 port are asserted through the explicit 3.23 switches (<see cref="NucmerOptions.ShadowScanIncludesFirstAlignment"/>)
/// <see cref="DnadiffReportFormat.Mummer323"/>).
/// </summary>
[TestFixture]
public class GenomeAssemblyAnalyzer_MummerSuiteReal_R16WP3_Tests
{
    internal static List<(string Id, string Sequence)> Recs(JsonElement e) => e.EnumerateArray().Select(r => (r[0].GetString()!, r[1].GetString()!)).ToList();

    private static NucmerOptions Opts(JsonElement o)
    {
        string mode = o.TryGetProperty("mode", out var m) ? m.GetString()! : "mumreference";
        string strand = o.TryGetProperty("strand", out var s) ? s.GetString()! : "";
        return new NucmerOptions
        {
            MinMatch = o.TryGetProperty("minMatch", out var a) ? a.GetInt32() : 20,
            MinCluster = o.TryGetProperty("minCluster", out var b) ? b.GetInt32() : 65,
            MaxGap = o.TryGetProperty("maxGap", out var c) ? c.GetInt32() : 90,
            DiagonalFactor = o.TryGetProperty("diagFactor", out var d) ? d.GetDouble() : 0.12,
            DiagonalDifference = o.TryGetProperty("diagDiff", out var e) ? e.GetInt32() : 5,
            BreakLength = o.TryGetProperty("breakLen", out var f) ? f.GetInt32() : 200,
            Extend = !o.TryGetProperty("extend", out var g) || g.GetBoolean(),
            Optimize = !o.TryGetProperty("optimize", out var h) || h.GetBoolean(),
            Simplify = !o.TryGetProperty("simplify", out var i) || i.GetBoolean(),
            Banded = o.TryGetProperty("banded", out var j) && j.GetBoolean(),
            UniqueInBoth = mode == "mum",
            MaxMatch = mode == "maxmatch",
            ForwardOnly = strand == "f",
            ReverseOnly = strand == "r",
            ShadowScanIncludesFirstAlignment = true, // the apt binary is MUMmer 3.23 (F984)
        };
    }

    internal static List<NucmerAlignment> FromDelta(DeltaFile d) => d.Records.SelectMany(r => r.Alignments.Select(a => new NucmerAlignment(
        r.Reference, r.Query, (int)r.ReferenceLength, (int)r.QueryLength, (int)a.ReferenceStart, (int)a.ReferenceEnd, (int)a.QueryStart, (int)a.QueryEnd,
        (int)a.Errors, (int)a.SimilarityErrors, (int)a.NonAlphas, a.Delta.Select(x => (int)x).ToArray()))).ToList();

    internal static string Strs(JsonElement e) => e.GetString()!;

    internal static void Report(List<string> fails, string what)
    {
        Assert.That(fails, Is.Empty, what + ": " + fails.Count + " mismatches, first: " + string.Join("\n---\n", fails.Take(3)));
    }

    [Test]
    public void NucmerOptionMatrix_Delta_MatchesRealBinary()
    {
        var rows = OracleData.ReadRows("mummer_suite_nucopts_real_oracle.jsonl");
        var fails = new List<string>();
        int alignments = 0;
        foreach (var (c, i) in rows.Select((c, i) => (c, i)))
        {
            var got = FormatDelta(NucmerAlign(Recs(c.GetProperty("refs")), Recs(c.GetProperty("qrys")), Opts(c.GetProperty("options"))));
            alignments += got.Count(ch => ch == '>');
            if (got != Strs(c.GetProperty("delta")))
                fails.Add($"case {i} options {c.GetProperty("options")}\nexpected:\n{Strs(c.GetProperty("delta"))}\ngot:\n{got}");
        }

        Report(fails, "nucmer");
        Assert.That(rows, Has.Count.EqualTo(60));
        Assert.That(alignments, Is.GreaterThan(40));
    }

    private static (ShowCoordsOptions O, bool Ok) CoordsArgs(IReadOnlyList<string> args, string expectedOut)
    {
        bool b = false, B = false, c = false, d = false, H = false, k = false, l = false, o = false, q = false, r = false, g = false, G = false, T = false, w = false;
        double I = 0; long L = 0;
        var queue = new Queue<string>(args);
        while (queue.Count > 0)
        {
            string a = queue.Dequeue();
            for (int j = 1; j < a.Length; j++)
                switch (a[j])
                {
                    case 'b': b = true; break;
                    case 'B': B = true; break;
                    case 'c': c = true; break;
                    case 'd': d = true; break;
                    case 'H': H = true; break;
                    case 'k': k = true; break;
                    case 'l': l = true; break;
                    case 'o': o = true; break;
                    case 'q': q = true; break;
                    case 'r': r = true; break;
                    case 'g': g = true; break;
                    case 'G': G = true; break;
                    case 'T': T = true; break;
                    case 'w': w = true; break;
                    case 'I': I = double.Parse(queue.Dequeue(), CultureInfo.InvariantCulture); break;
                    case 'L': L = long.Parse(queue.Dequeue(), CultureInfo.InvariantCulture); break;
                }
        }

        var m = Regex.Match(expectedOut, @"\t([A-Z][a-z]{2} \d\d \d{4})\t");
        return (new ShowCoordsOptions
        {
            Brief = b, Btab = B, Coverage = c, Direction = d, NoHeader = H, Knockout = k, SequenceLengths = l, AnnotateOverlaps = o, SortByQuery = q,
            SortByReference = r, Las = g, WeightedLas = G, Tabular = T, ShowWarnings = w, MinIdentity = I, MinLength = L,
            BtabDate = m.Success ? m.Groups[1].Value : "Jan 01 2000",
        }, true);
    }

    [Test]
    public void ShowCoordsOptionMatrix_MatchesRealBinary()
    {
        var (texts, withRows) = ReplayShowCoords("mummer_suite_tools_real_oracle.jsonl");
        Assert.That(texts, Is.GreaterThan(800));
        Assert.That(withRows, Is.GreaterThan(500));
    }

    /// <summary>Replays the show-coords runs of a corpus (F1670: also the promer corpus); returns the number of runs and of runs with rows.</summary>
    internal static (int Texts, int WithRows) ReplayShowCoords(string corpus)
    {
        var fails = new List<string>();
        int texts = 0, withRows = 0;
        foreach (var (c, i) in OracleData.ReadRows(corpus).Select((c, i) => (c, i)))
        {
            var delta = ParseDeltaFile(Strs(c.GetProperty("delta")));
            foreach (var run in c.GetProperty("coords").EnumerateArray())
            {
                var args = run.GetProperty("args").EnumerateArray().Select(Strs).ToList();
                string expected = Strs(run.GetProperty("out"));
                var (o, _) = CoordsArgs(args, expected);
                var got = ShowCoords(delta, o);
                string warn = string.Concat(got.Warnings.Select(w => w + "\n"));
                texts++;
                if (got.Rows.Count > 0) withRows++;
                if (got.Text != expected || warn != Strs(run.GetProperty("err")))
                    fails.Add($"case {i} args {string.Join(' ', args)}\nexpected:\n{expected}{Strs(run.GetProperty("err"))}\ngot:\n{got.Text}{warn}");
            }
        }

        Report(fails, "show-coords");
        return (texts, withRows);
    }

    private static ShowSnpsOptions SnpArgs(IReadOnlyList<string> args)
    {
        bool q = false, C = false, I = false, l = false, T = false, H = false; int x = 0;
        var queue = new Queue<string>(args);
        while (queue.Count > 0)
        {
            string a = queue.Dequeue();
            for (int j = 1; j < a.Length; j++)
                switch (a[j])
                {
                    case 'q': q = true; break;
                    case 'C': C = true; break;
                    case 'I': I = true; break;
                    case 'l': l = true; break;
                    case 'T': T = true; break;
                    case 'H': H = true; break;
                    case 'x': x = int.Parse(queue.Dequeue(), CultureInfo.InvariantCulture); break;
                }
        }

        return new ShowSnpsOptions { SortByQuery = q, OmitAmbiguous = C, OmitIndels = I, ShowLength = l, Tabular = T, NoHeader = H, Context = x };
    }

    [Test]
    public void ShowSnpsOptionMatrix_MatchesRealBinary()
    {
        var (texts, records) = ReplayShowSnps("mummer_suite_tools_real_oracle.jsonl");
        Assert.That(texts, Is.GreaterThan(600));
        Assert.That(records, Is.GreaterThan(3000));
    }

    /// <summary>Replays the show-snps runs of a corpus (F1670: also the promer corpus); returns the number of runs and of SNP records.</summary>
    internal static (int Texts, int Records) ReplayShowSnps(string corpus)
    {
        var fails = new List<string>();
        int texts = 0, records = 0;
        foreach (var (c, i) in OracleData.ReadRows(corpus).Select((c, i) => (c, i)))
        {
            var refs = Recs(c.GetProperty("refs"));
            var qrys = Recs(c.GetProperty("qrys"));
            var alns = FromDelta(ParseDeltaFile(Strs(c.GetProperty("delta"))));
            foreach (var run in c.GetProperty("snps").EnumerateArray())
            {
                var args = run.GetProperty("args").EnumerateArray().Select(Strs).ToList();
                var o = SnpArgs(args);
                var snps = ShowSnps(alns, refs, qrys, o);
                string got = FormatShowSnps(snps, o, "reference.fa", "query.fa");
                texts++;
                records += snps.Count;
                if (got != Strs(run.GetProperty("out")))
                    fails.Add($"case {i} args {string.Join(' ', args)}\nexpected:\n{Strs(run.GetProperty("out"))}\ngot:\n{got}");
            }
        }

        Report(fails, "show-snps");
        return (texts, records);
    }

    private static DeltaFilterOptions FilterArgs(IReadOnlyList<string> args)
    {
        double i = 0, u = 0, o = 100; int l = 0; bool q = false, r = false, g = false, m = false, one = false;
        var queue = new Queue<string>(args);
        while (queue.Count > 0)
            switch (queue.Dequeue())
            {
                case "-i": i = double.Parse(queue.Dequeue(), CultureInfo.InvariantCulture); break;
                case "-l": l = int.Parse(queue.Dequeue(), CultureInfo.InvariantCulture); break;
                case "-u": u = double.Parse(queue.Dequeue(), CultureInfo.InvariantCulture); break;
                case "-o": o = double.Parse(queue.Dequeue(), CultureInfo.InvariantCulture); break;
                case "-q": q = true; break;
                case "-r": r = true; break;
                case "-g": g = true; break;
                case "-m": m = true; break;
                case "-1": one = true; break;
            }

        return new DeltaFilterOptions { MinIdentity = i, MinLength = l, MinUnique = u, MaxOverlap = o, QueryLis = q, ReferenceLis = r, GlobalLis = g, ManyToMany = m, OneToOne = one };
    }

    [Test]
    public void DeltaFilterOptionMatrix_MatchesRealBinary()
    {
        var fails = new List<string>();
        int texts = 0, changed = 0;
        foreach (var (c, i) in OracleData.ReadRows("mummer_suite_tools_real_oracle.jsonl").Select((c, i) => (c, i)))
        {
            string deltaText = Strs(c.GetProperty("delta"));
            var alns = FromDelta(ParseDeltaFile(deltaText));
            foreach (var run in c.GetProperty("filters").EnumerateArray())
            {
                var args = run.GetProperty("args").EnumerateArray().Select(Strs).ToList();
                string got = FormatDelta(DeltaFilter(alns, FilterArgs(args)));
                string expected = Strs(run.GetProperty("out"));
                texts++;
                if (expected != deltaText) changed++;
                if (got != expected)
                    fails.Add($"case {i} args {string.Join(' ', args)}\nexpected:\n{expected}\ngot:\n{got}");
            }
        }

        Report(fails, "delta-filter");
        Assert.That(texts, Is.GreaterThan(800));
        Assert.That(changed, Is.GreaterThan(300));
    }

    [Test]
    public void ShowAlignsOptionMatrix_MatchesRealBinary()
    {
        var (texts, ok) = ReplayShowAligns("mummer_suite_tools_real_oracle.jsonl");
        Assert.That(texts, Is.GreaterThan(150));
        Assert.That(ok, Is.GreaterThan(100));
    }

    /// <summary>Replays the show-aligns runs of a corpus (F1670: also the promer corpus); returns the number of runs and of runs that printed alignments.</summary>
    internal static (int Texts, int Ok) ReplayShowAligns(string corpus)
    {
        var fails = new List<string>();
        int texts = 0, ok = 0;
        foreach (var (c, i) in OracleData.ReadRows(corpus).Select((c, i) => (c, i)))
        {
            var refs = Recs(c.GetProperty("refs"));
            var qrys = Recs(c.GetProperty("qrys"));
            foreach (var run in c.GetProperty("aligns").EnumerateArray())
            {
                var args = run.GetProperty("args").EnumerateArray().Select(Strs).ToList();
                var o = new ShowAlignsOptions
                {
                    SortByQuery = args.Contains("-q"), SortByReference = args.Contains("-r"),
                    ScreenWidth = args.Contains("-w") ? int.Parse(args[args.IndexOf("-w") + 1], CultureInfo.InvariantCulture) : null,
                    Mummer323Layout = true,
                    MatrixType = args.Contains("-x") ? int.Parse(args[args.IndexOf("-x") + 1], CultureInfo.InvariantCulture) : 2,
                };
                string expected = Strs(run.GetProperty("out"));
                string err = Strs(run.GetProperty("err"));
                string got;
                string gotErr = "";
                try
                {
                    var r = ShowAligns(Strs(c.GetProperty("delta")), Strs(run.GetProperty("ref")), Strs(run.GetProperty("qry")), refs, qrys, o);
                    got = r.Text;
                    gotErr = string.Concat(r.Warnings.Select(w => w + "\n"));
                    ok++;
                }
                catch (ArgumentException e)
                {
                    got = "";
                    gotErr = "ERROR: " + e.Message.TrimEnd('.') + "\n"; // the CLI message has no final period
                }

                texts++;
                if (got != expected || gotErr != err)
                    fails.Add($"case {i} args {string.Join(' ', args)} {run.GetProperty("ref")} {run.GetProperty("qry")}\nexpected:\n{expected}{err}\ngot:\n{got}{gotErr}");
            }
        }

        Report(fails, "show-aligns");
        return (texts, ok);
    }

    private static string DiffText(IEnumerable<DnadiffFeature> features) => string.Concat(features.Select(f => f.Type switch
    {
        "GAP" => $"{f.Sequence}\tGAP\t{f.Start}\t{f.End}\t{f.Length}\t{f.GapOther}\t{f.GapDifference}\n",
        "SEQ" => $"{f.Sequence}\tSEQ\t{f.Start}\t{f.End}\t{f.Length}\t{f.PreviousSequence}\t{f.NextSequence}\n",
        _ => $"{f.Sequence}\t{f.Type}\t{f.Start}\t{f.End}\t{f.Length}\n",
    }));

    /// <summary>3.23 prints the SNP pair rows (and the unaligned id lists) in Perl hash order, which differs per run: compare the rows of each block as a set.</summary>
    private static string NormalizeReport(string text)
    {
        var blocks = text.Split("\n\n");
        bool snps = false;
        for (int i = 0; i < blocks.Length; i++)
        {
            if (blocks[i].Contains("[SNPs]")) snps = true;
            if (!snps) continue;
            var lines = blocks[i].Split('\n');
            int first = blocks[i].Contains("[SNPs]") ? 2 : 1;
            blocks[i] = string.Join("\n", lines.Take(first).Concat(lines.Skip(first).OrderBy(l => l, StringComparer.Ordinal)));
        }

        return string.Join("\n\n", blocks);
    }

    private static string SortedLines(string? text) => text is null ? "" : string.Concat(text.Split('\n', StringSplitOptions.RemoveEmptyEntries).OrderBy(l => l, StringComparer.Ordinal).Select(l => l + "\n"));

    [Test]
    public void DnadiffFileSet_MatchesRealBinary()
    {
        var fails = new List<string>();
        int aligned = 0, snpLines = 0;
        var rows = OracleData.ReadRows("mummer_suite_dnadiff_real_oracle.jsonl");
        foreach (var (c, i) in rows.Select((c, i) => (c, i)))
        {
            var refs = Recs(c.GetProperty("refs"));
            var qrys = Recs(c.GetProperty("qrys"));
            var files = c.GetProperty("files");
            string F(string k) => files.GetProperty(k).ValueKind == JsonValueKind.Null ? "" : files.GetProperty(k).GetString()!;
            var report = Dnadiff(FromDelta(ParseDeltaFile(Strs(c.GetProperty("delta")))), refs, qrys);
            void Check(string name, string got, string expected)
            {
                if (got != expected) fails.Add($"case {i} .{name}\nexpected:\n{expected}\ngot:\n{got}");
            }

            Check("report", NormalizeReport(FormatDnadiffReport(report, "reference.fa", "query.fa", mummer323Format: true)), NormalizeReport(F("report")));
            string one = FormatDelta(report.OneToOneAlignments);
            Check("1delta", one, F("1delta"));
            Check("mdelta", FormatDelta(report.ManyToManyAlignments.Select(a => a.Alignment)), F("mdelta"));
            var coordOpts = new ShowCoordsOptions { Tabular = true, NoHeader = true, SortByReference = true, Coverage = true, SequenceLengths = true };
            Check("1coords", ShowCoords(one, coordOpts).Text, F("1coords"));
            Check("mcoords", ShowCoords(FormatDelta(report.ManyToManyAlignments.Select(a => a.Alignment)), coordOpts).Text, F("mcoords"));
            var so = new ShowSnpsOptions { OmitAmbiguous = true, ShowLength = true, Tabular = true, NoHeader = true };
            string snps = FormatShowSnps(ShowSnps(report.OneToOneAlignments, refs, qrys, so), so, "reference.fa", "query.fa");
            Check("snps", snps, F("snps"));
            snpLines += snps.Count(ch => ch == '\n');
            Check("rdiff", DiffText(report.ReferenceFeatures), F("rdiff"));
            Check("qdiff", DiffText(report.QueryFeatures), F("qdiff"));
            Check("unref", SortedLines(string.Concat(report.UnalignedReferences.Select(id => $"{id}\tUNI\t1\t{refs.First(r => r.Id == id).Sequence.Length}\t{refs.First(r => r.Id == id).Sequence.Length}\n"))), SortedLines(F("unref")));
            Check("unqry", SortedLines(string.Concat(report.UnalignedQueries.Select(id => $"{id}\tUNI\t1\t{qrys.First(r => r.Id == id).Sequence.Length}\t{qrys.First(r => r.Id == id).Sequence.Length}\n"))), SortedLines(F("unqry")));
            if (report.ManyToMany.Count > 0) aligned++;
        }

        Report(fails, "dnadiff");
        Assert.That(rows, Has.Count.EqualTo(50));
        Assert.That(aligned, Is.GreaterThan(35));
        Assert.That(snpLines, Is.GreaterThan(100));
    }

    private static List<(int R, int Q, int Len, bool Rev)> ParseMummer(string text)
    {
        var res = new List<(int, int, int, bool)>();
        bool rev = false;
        foreach (string line in text.Split('\n', StringSplitOptions.RemoveEmptyEntries))
        {
            if (line.StartsWith('>')) { rev = line.Contains("Reverse"); continue; }
            var p = line.Split(' ', StringSplitOptions.RemoveEmptyEntries);
            res.Add((int.Parse(p[0], CultureInfo.InvariantCulture), int.Parse(p[1], CultureInfo.InvariantCulture), int.Parse(p[2], CultureInfo.InvariantCulture), rev));
        }

        return res;
    }

    [Test]
    public void MummerAnchors_And_MgapsClusters_MatchRealBinaries()
    {
        var fails = new List<string>();
        var rows = OracleData.ReadRows("mummer_suite_mgaps_real_oracle.jsonl");
        int anchors = 0, clusterRows = 0, clusters = 0;
        foreach (var (c, i) in rows.Select((c, i) => (c, i)))
        {
            var refs = Recs(c.GetProperty("refs"));
            var qrys = Recs(c.GetProperty("qrys"));
            string mode = Strs(c.GetProperty("mode"));
            var a = c.GetProperty("args");
            int l = a.GetProperty("l").GetInt32();
            var no = new NucmerOptions { MinMatch = l, UniqueInBoth = mode == "-mum", MaxMatch = mode == "-maxmatch" };
            // mummer prints the matches in reference order, FindNucmerAnchors in query order (mgaps sorts by query position itself): compare as sets
            var got = FindNucmerAnchors(refs, qrys, no).Select(x => (x.ReferenceStart, x.QueryStart, x.Length, x.Reverse)).OrderBy(x => x).ToList();
            var expected = ParseMummer(Strs(c.GetProperty("mummer"))).Select(x => (x.R, x.Q, x.Len, x.Rev)).OrderBy(x => x).ToList();
            anchors += expected.Count;
            if (!got.SequenceEqual(expected))
                fails.Add($"case {i} {mode} -l {l} anchors\nexpected: {string.Join(' ', expected)}\ngot: {string.Join(' ', got)}");
            if (mode == "-maxmatch") continue; // FindSyntenicBlocks has no --maxmatch switch
            // mgaps: clusters (blocks of '#'-separated runs per strand) -> extents, 0-based, query on the forward strand
            var exp = new List<(int, int, int, int, bool)>();
            bool rev = false;
            var cur = new List<(int R, int Q, int Len)>();
            void Flush()
            {
                if (cur.Count == 0) return;
                int n = qrys[0].Sequence.Length;
                int s1 = cur.Min(m => m.R) - 1, e1 = cur.Max(m => m.R + m.Len - 1) - 1, s2 = cur.Min(m => m.Q) - 1, e2 = cur.Max(m => m.Q + m.Len - 1) - 1;
                if (rev) (s2, e2) = (n - 1 - e2, n - 1 - s2);
                exp.Add((s1, e1, s2, e2, rev));
                cur.Clear();
            }

            foreach (string line in Strs(c.GetProperty("mgaps")).Split('\n', StringSplitOptions.RemoveEmptyEntries))
            {
                if (line.StartsWith('>')) { Flush(); rev = line.Contains("Reverse"); continue; }
                if (line.StartsWith('#')) { Flush(); continue; }
                var p = line.Split(' ', StringSplitOptions.RemoveEmptyEntries);
                cur.Add((int.Parse(p[0], CultureInfo.InvariantCulture), int.Parse(p[1], CultureInfo.InvariantCulture), int.Parse(p[2], CultureInfo.InvariantCulture)));
            }

            Flush();
            var blocks = FindSyntenicBlocks(refs, qrys, a.GetProperty("c").GetInt32(), l, a.GetProperty("s").GetInt32(), a.GetProperty("f").GetDouble(),
                a.GetProperty("d").GetInt32(), mode == "-mum").Select(b => (b.Start1, b.End1, b.Start2, b.End2, b.IsInverted)).OrderBy(x => x).ToList();
            clusterRows++;
            clusters += exp.Count;
            if (!blocks.SequenceEqual(exp.OrderBy(x => x)))
                fails.Add($"case {i} {mode} args {a} clusters\nexpected: {string.Join(' ', exp.OrderBy(x => x))}\ngot: {string.Join(' ', blocks)}");
        }

        Report(fails, "mummer/mgaps");
        Assert.That(rows, Has.Count.EqualTo(200));
        Assert.That(anchors, Is.GreaterThan(1500));
        Assert.That(clusterRows, Is.GreaterThan(120));
        Assert.That(clusters, Is.GreaterThan(150));
    }
}
