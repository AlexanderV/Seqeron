#pragma warning disable
#nullable disable
// ST-S3 work package S3-0, rows M14 and M15 (pre-registered in PROGRESS-S3.md): reverse-complement search on the QUERY side.
//
//   M14  the extra cost of the second strand: the time of count(p) + count(revcomp p) against count(p), the same for locate, the cost of the reverse complement itself, and what an
//        index of T + '#' + revcomp(T) (the other design) costs to build against T.
//   M15  the replay of the recorded MUMmer 3.23 corpus (`mummer -mum | -mumreference | -maxmatch -b -l L`, 200 rows, forward and reverse-strand matches) through the ESA with the
//        reverse strand done on the query side: the reference is indexed once, the query and its reverse complement are matched against it.
//
// commands:  strand --text dna_10m.txt [--reps 7]                             M14
//            corpus --file <mummer_suite_mgaps_real_oracle.jsonl.gz>           M15 (the file of the repository's tests, read in place)
using System.IO.Compression;
using System.Text.Json;

namespace SuffixTree.Esa.S3Probe;

internal static class StrandProbe
{
    internal static int Run(Opts o)
    {
        string file = o.Str("text");
        int reps = o.Int("reps", 7), nq = o.Int("queries", 100_000);
        byte[] text = Util.LoadText(Util.DataFile(file));
        string tag = text.Length >= 50_000_000 ? "1e8" : "1e7";
        double t0 = Util.Now();
        using EsaSuffixTree tree = Util.BuildIndex(text);
        Out.Hdr($"index of {text.Length} symbols built in {Util.Now() - t0:F1} s; RssAnon {Util.RssAnonMb():F0} MB");
        var rng = new Random(5);
        char[][] p20 = Cut(text, nq, 20, rng), p8 = Cut(text, nq, 8, rng);
        var page = new long[64];
        var tf = new List<double>(); var tb = new List<double>(); var tf2 = new List<double>();
        var lf = new List<double>(); var lb = new List<double>();
        long cf = 0, cb = 0, lcf = 0, lcb = 0;
        for (int round = -2; round < reps; round++)
        {
            double a = Util.Seconds(() => { long s = 0; foreach (var p in p20) s += tree.LongCount(p); cf = s; });
            double b = Util.Seconds(() =>
            {
                long s = 0; Span<char> rc = stackalloc char[64];
                foreach (var p in p20) { s += tree.LongCount(p); RevComp(p, rc); s += tree.LongCount(rc[..p.Length]); }
                cb = s;
            });
            double a2 = Util.Seconds(() => { long s = 0; foreach (var p in p20) s += tree.LongCount(p); });
            double c = Util.Seconds(() => { long s = 0; foreach (var p in p8) s += tree.Locate(p, 0, page); lcf = s; });
            double d = Util.Seconds(() =>
            {
                long s = 0; Span<char> rc = stackalloc char[64];
                foreach (var p in p8) { s += tree.Locate(p, 0, page); RevComp(p, rc); s += tree.Locate(rc[..p.Length], 0, page); }
                lcb = s;
            });
            if (round >= 0) { tf.Add(a); tb.Add(b); tf2.Add(a2); lf.Add(c); lb.Add(d); }
        }
        Out.Row("M14-" + tag, "count 20-mers forward only queries/s (1 thread)", nq / Util.Median(tf), "q/s", Util.Range(tf.Select(x => nq / x).ToList()) + $" reps {reps}");
        Out.Row("M14-" + tag, "count 20-mers both strands (pattern + revcomp) queries/s", nq / Util.Median(tb), "q/s", Util.Range(tb.Select(x => nq / x).ToList()));
        Out.Row("M14-" + tag, "(a) both / forward, count", Util.Median(tb) / Util.Median(tf), "ratio", "registered number: between 1.8 and 2.2");
        Out.Row("M14-" + tag, "null forward'/forward", Util.Median(tf2) / Util.Median(tf), "ratio");
        Out.Row("M14-" + tag, "locate 8-mers forward only patterns/s", nq / Util.Median(lf), "q/s", Util.Range(lf.Select(x => nq / x).ToList()));
        Out.Row("M14-" + tag, "locate 8-mers both strands patterns/s", nq / Util.Median(lb), "q/s");
        Out.Row("M14-" + tag, "(b) both / forward, locate", Util.Median(lb) / Util.Median(lf), "ratio", "registered number: <= 2.2");
        Out.Row("M14-" + tag, "answers: forward / both (checksums)", $"{cf} / {cb}", "-", $"locate {lcf} / {lcb}");
        // (d) the reverse complement itself
        var pat = Enumerable.Range(0, 32).Select(i => "ACGT"[i * 7 % 4]).ToArray();
        var dst = new char[32]; long guard = 0;
        var trc = new List<double>();
        for (int round = -1; round < 5; round++)
        {
            double s = Util.Seconds(() => { for (int i = 0; i < 2_000_000; i++) { RevComp(pat, dst); guard += dst[i & 31]; } });
            if (round >= 0) trc.Add(s / 2_000_000 * 1e9);
        }
        Out.Row("M14-" + tag, "(d) reverse complement of a 32-letter pattern by a table", Util.Median(trc), "ns", Util.Range(trc) + $" 2x10^6 per repeat, guard {guard}");
        // (c) the other design: an index of T + '#' + revcomp(T)
        if (tag == "1e7")
        {
            var both = new byte[text.Length * 2 + 1];
            Buffer.BlockCopy(text, 0, both, 0, text.Length);
            both[text.Length] = (byte)'#';
            for (int i = 0; i < text.Length; i++) both[text.Length + 1 + i] = (byte)Util.Comp((char)text[text.Length - 1 - i]);
            var ts = new List<double>(); var t2 = new List<double>();
            double peak1 = 0, peak2 = 0;
            for (int rep = -1; rep < 3; rep++)
            {
                double a = Util.Seconds(() => { using var t = Util.BuildIndex(text); peak1 = Math.Max(peak1, Util.RssAnonMb()); });
                double b = Util.Seconds(() => { using var t = Util.BuildIndex(both); peak2 = Math.Max(peak2, Util.RssAnonMb()); });
                if (rep >= 0) { ts.Add(a); t2.Add(b); }
            }
            Out.Row("M14-" + tag, "(c) in-memory build of T (4 letters) s", Util.Median(ts), "s", Util.Range(ts) + " 3 repeats");
            Out.Row("M14-" + tag, "(c) in-memory build of T + '#' + revcomp(T) (5 letters, 2n + 1 symbols) s", Util.Median(t2), "s", Util.Range(t2));
            Out.Row("M14-" + tag, "(c) time of the two-strand index over the one-strand index", Util.Median(t2) / Util.Median(ts), "ratio");
            Out.Row("M14-" + tag, "(c) in-memory bytes per symbol of T: 10.0 (S1 gate), of the two-strand index per symbol of T", 2 * 10.0 + 0.0, "B/symbol", "arithmetic: the arrays are n + 1 entries each, so 2n + 2 entries; RssAnon sampled after the builds: " + $"{peak1:F0} / {peak2:F0} MB");
        }
        return 0;
    }

    private static char[][] Cut(byte[] text, int count, int len, Random rng)
    {
        var r = new char[count][];
        for (int i = 0; i < count; i++)
        {
            int at = rng.Next(0, text.Length - len);
            r[i] = new char[len];
            for (int k = 0; k < len; k++) r[i][k] = (char)text[at + k];
        }
        return r;
    }

    private static readonly char[] Table = BuildTable();

    private static char[] BuildTable()
    {
        var t = new char[128];
        for (int i = 0; i < t.Length; i++) t[i] = Util.Comp((char)i);
        return t;
    }

    /// <summary>The reverse complement of <paramref name="s"/> into <paramref name="dst"/> by a 128-entry table (letters above 127 are copied).</summary>
    internal static void RevComp(ReadOnlySpan<char> s, Span<char> dst)
    {
        int n = s.Length;
        for (int i = 0; i < n; i++) { char c = s[n - 1 - i]; dst[i] = c < 128 ? Table[c] : c; }
    }

    // ================================================================================== M15

    internal static int Corpus(Opts o)
    {
        string path = o.Str("file");
        int rows = 0, bad = 0, fwd = 0, rev = 0, rowsRev = 0;
        string first = null;
        var modes = new Dictionary<string, int>();
        using var gz = new GZipStream(File.OpenRead(path), CompressionMode.Decompress);
        using var reader = new StreamReader(gz);
        string line;
        while ((line = reader.ReadLine()) != null)
        {
            if (line.Length == 0) continue;
            using JsonDocument doc = JsonDocument.Parse(line);
            JsonElement root = doc.RootElement;
            string reference = root.GetProperty("refs")[0][1].GetString();
            string query = root.GetProperty("qrys")[0][1].GetString();
            string mode = root.GetProperty("mode").GetString();
            int l = root.GetProperty("args").GetProperty("l").GetInt32();
            string recorded = root.GetProperty("mummer").GetString();
            rows++;
            modes[mode] = modes.GetValueOrDefault(mode) + 1;
            using EsaSuffixTree tree = EsaSuffixTreeFactory.CreateEsa(reference);
            var expectedF = new HashSet<(int, int, int)>(); var expectedR = new HashSet<(int, int, int)>();
            bool rv = false;
            foreach (string ln in recorded.Split('\n', StringSplitOptions.RemoveEmptyEntries))
            {
                if (ln.StartsWith('>')) { rv = ln.Contains("Reverse"); continue; }
                var p = ln.Split(' ', StringSplitOptions.RemoveEmptyEntries);
                (rv ? expectedR : expectedF).Add((int.Parse(p[0]), int.Parse(p[1]), int.Parse(p[2])));
            }
            string rcq = new string(Util.RevComp(query));
            var gotF = Matches(tree, query, l, mode); var gotR = Matches(tree, rcq, l, mode);
            bool eq = gotF.SetEquals(expectedF) && gotR.SetEquals(expectedR);
            fwd += expectedF.Count; rev += expectedR.Count;
            if (expectedR.Count > 0) rowsRev++;
            if (!eq) { bad++; first ??= $"row {rows} {mode} -l {l}: forward expected {expectedF.Count} got {gotF.Count}; reverse expected {expectedR.Count} got {gotR.Count}"; }
        }
        Out.Hdr($"M15: {rows} rows of the recorded corpus ({string.Join(", ", modes.Select(k => k.Key + " " + k.Value))})");
        Out.Row("M15", "rows", rows, "count");
        Out.Row("M15", "rows that differ", bad, "count");
        Out.Row("M15", "forward-strand matches compared", fwd, "count");
        Out.Row("M15", "reverse-strand matches compared", rev, "count", $"in {rowsRev} rows");
        if (first != null) Out.Hdr("first difference: " + first);
        return bad == 0 ? 0 : 1;
    }

    private static HashSet<(int, int, int)> Matches(EsaSuffixTree tree, string query, int l, string mode)
    {
        var list = mode switch
        {
            "-maxmatch" => tree.FindMaximalExactMatches(query, l),
            "-mum" => tree.FindMaximalUniqueMatches(query, l, MumUniqueness.Both),
            _ => tree.FindMaximalUniqueMatches(query, l, MumUniqueness.Reference),
        };
        var set = new HashSet<(int, int, int)>();
        foreach (var m in list) set.Add((m.PositionInText + 1, m.PositionInQuery + 1, m.Length));
        return set;
    }
}
