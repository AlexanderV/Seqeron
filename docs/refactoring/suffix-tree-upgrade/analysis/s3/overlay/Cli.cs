#pragma warning disable
#nullable disable
// ST-S3 work package S3-0: the command line and the helpers shared by the measurement programs of analysis/s3.
//
// WHAT THIS IS. A set of throw-away measurement programs (no product code, no test) that are compiled INTO A COPY of the sources of SuffixTree.Esa
// (taken with `git archive` of the head into a working directory by scripts/build_probe.sh), so that they can read the internal types that the
// production code uses (EsaIndex, EsaNavigator, EsaNavigationPack, ...). The repository's own sources are never changed. Every command prints
// rows `R <row> <metric> <value> <unit> <notes>` (tab separated) and `# ...` header lines with the method, the seeds and the repeat counts.
//
// HOW TO RERUN. scripts/build_probe.sh <work dir> builds the copy and publishes the program; then `dotnet <work dir>/bin/S3Probe.dll <command> [--key value ...]`.
// The commands are listed in README.md of this directory next to the result file that each one wrote.
using System.Diagnostics;
using System.Globalization;
using System.Text;

namespace SuffixTree.Esa.S3Probe;

public static class Cli
{
    public static int Run(string[] args)
    {
        if (args.Length == 0)
        {
            Console.Error.WriteLine("commands: ms-self | ms | forms | reads | smem | docs | batch | strand | corpus");
            return 2;
        }
        var o = Opts.Parse(args, 1);
        Out.Hdr($"command {string.Join(' ', args.Select(a => a.Contains('/') ? Path.GetFileName(a) : a))}");
        Out.Hdr($"host cores {Environment.ProcessorCount}; runtime {Environment.Version}; server GC {System.Runtime.GCSettings.IsServerGC}; load {Util.LoadAvg()}");
        switch (args[0])
        {
            case "ms-self": return MsProbe.SelfTest(o);
            case "shrink": return MsProbe.Shrink(o);
            case "ms": return MsProbe.Large(o);
            case "forms": return MsProbe.Forms(o);
            case "reads": return MsProbe.Reads(o);
            case "smem": return SmemProbe.Run(o);
            case "docs": return DocsProbe.Run(o);
            case "batch": return BatchProbe.Run(o);
            case "strand": return StrandProbe.Run(o);
            case "corpus": return StrandProbe.Corpus(o);
            default: Console.Error.WriteLine("unknown command " + args[0]); return 2;
        }
    }
}

internal sealed class Opts
{
    private readonly Dictionary<string, string> _v = new();
    internal static Opts Parse(string[] a, int from)
    {
        var o = new Opts();
        for (int i = from; i < a.Length; i++)
        {
            if (!a[i].StartsWith("--")) throw new ArgumentException("option expected: " + a[i]);
            string k = a[i][2..];
            string v = i + 1 < a.Length && !a[i + 1].StartsWith("--") ? a[++i] : "true";
            o._v[k] = v;
        }
        return o;
    }
    internal string Str(string k, string d = null) => _v.TryGetValue(k, out var s) ? s : d ?? throw new ArgumentException("--" + k + " is required");
    internal int Int(string k, int d) => _v.TryGetValue(k, out var s) ? int.Parse(s, CultureInfo.InvariantCulture) : d;
    internal long Long(string k, long d) => _v.TryGetValue(k, out var s) ? long.Parse(s, CultureInfo.InvariantCulture) : d;
    internal double Dbl(string k, double d) => _v.TryGetValue(k, out var s) ? double.Parse(s, CultureInfo.InvariantCulture) : d;
    internal bool Has(string k) => _v.ContainsKey(k);
}

internal static class Out
{
    internal static void Hdr(string s) => Console.WriteLine("# " + s);
    internal static void Row(string row, string metric, object value, string unit, string notes = "")
        => Console.WriteLine(string.Join('\t', "R", row, metric, Fmt(value), unit, notes));
    internal static string Fmt(object v) => v switch
    {
        double d => d.ToString("G6", CultureInfo.InvariantCulture),
        float f => f.ToString("G6", CultureInfo.InvariantCulture),
        _ => Convert.ToString(v, CultureInfo.InvariantCulture),
    };
}

internal static class Util
{
    internal static double Now() => Stopwatch.GetTimestamp() / (double)Stopwatch.Frequency;

    internal static double Seconds(Action a)
    {
        double t = Now();
        a();
        return Now() - t;
    }

    internal static double Median(IList<double> v)
    {
        var s = v.OrderBy(x => x).ToArray();
        return s.Length == 0 ? double.NaN : s.Length % 2 == 1 ? s[s.Length / 2] : 0.5 * (s[s.Length / 2 - 1] + s[s.Length / 2]);
    }

    internal static string Range(IList<double> v) => $"[{v.Min():G5}..{v.Max():G5}]";

    internal static string LoadAvg()
    {
        try { return File.ReadAllText("/proc/loadavg").Split(' ')[0]; } catch { return "n/a"; }
    }

    /// <summary>RssAnon of this process in MB (10^6 bytes) from /proc/self/status; -1 where it is not there.</summary>
    internal static double RssAnonMb()
    {
        try
        {
            foreach (string l in File.ReadLines("/proc/self/status"))
                if (l.StartsWith("RssAnon:")) return long.Parse(l.Split(' ', StringSplitOptions.RemoveEmptyEntries)[1], CultureInfo.InvariantCulture) * 1024.0 / 1e6;
        }
        catch { }
        return -1;
    }

    internal static byte[] LoadText(string path)
    {
        var b = File.ReadAllBytes(path);
        return b;
    }

    internal static string Dir(string key, string d) => Environment.GetEnvironmentVariable(key) ?? d ?? throw new InvalidOperationException("set " + key);

    internal static string DataFile(string name) => Path.Combine(Dir("SEQERON_BENCH_DIR", null), "data", name);

    /// <summary>The index of a DNA text in memory through the public packed-text path (the text is not a string).</summary>
    internal static EsaSuffixTree BuildIndex(ReadOnlySpan<byte> text)
    {
        using PackedDnaText packed = PackedDnaText.Pack(text);
        return EsaSuffixTreeFactory.CreateEsa(packed);
    }

    // ------------------------------------------------------------------------------------------------ queries

    internal static readonly char[] Acgt = { 'A', 'C', 'G', 'T' };

    internal static char[] RandomQuery(int m, int seed)
    {
        var r = new Random(seed);
        var q = new char[m];
        for (int i = 0; i < m; i++) q[i] = Acgt[r.Next(4)];
        return q;
    }

    /// <summary>A window of the text with substitutions at the given rate (a substituted letter is a different one).</summary>
    internal static char[] DivergedWindow(byte[] text, int m, double rate, int seed, out long offset)
    {
        var r = new Random(seed);
        offset = r.NextInt64(0, text.LongLength - m);
        var q = new char[m];
        for (int i = 0; i < m; i++)
        {
            char c = (char)text[offset + i];
            if (r.NextDouble() < rate)
            {
                char d;
                do d = Acgt[r.Next(4)]; while (d == c);
                c = d;
            }
            q[i] = c;
        }
        return q;
    }

    internal static char Comp(char c) => c switch
    {
        'A' => 'T', 'C' => 'G', 'G' => 'C', 'T' => 'A',
        'a' => 't', 'c' => 'g', 'g' => 'c', 't' => 'a',
        'N' => 'N', 'n' => 'n', 'R' => 'Y', 'Y' => 'R', 'K' => 'M', 'M' => 'K', 'B' => 'V', 'V' => 'B', 'D' => 'H', 'H' => 'D', 'S' => 'S', 'W' => 'W',
        _ => c,
    };

    internal static char[] RevComp(ReadOnlySpan<char> s)
    {
        var r = new char[s.Length];
        for (int i = 0; i < s.Length; i++) r[i] = Comp(s[s.Length - 1 - i]);
        return r;
    }
}
