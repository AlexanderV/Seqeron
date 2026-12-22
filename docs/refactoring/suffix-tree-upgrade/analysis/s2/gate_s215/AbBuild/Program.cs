using System.Diagnostics;
using System.Reflection;
using System.Runtime.Loader;

// The in-process A/B of the public in-memory build (S2.15 row G4.1c, added after the run; the method of analysis/bench/abapp applied to the time of EsaSuffixTreeFactory.Create(text)).
//   dotnet AbBuild.dll <text file> <blocks> <dirA> <dirB>
// dirA and dirB each hold a build of SuffixTree.Esa.dll and its dependencies (dotnet build .../SuffixTree.Esa.csproj -c Release -o <dir>); each is loaded in its own load context, so both sit in one process. One block = four
// builds of the whole text in the order A B B A (B A A B on odd blocks), a full collection before each build; the figure of a block is the speed ratio (time of the two A builds) / (time of the two B builds), i.e. > 1 when B is
// faster. Output: the median time of A and of B, the median of the per-block ratios, its quartiles, min, max, and the ratio of the medians. Run it with dirA = dirB for the null (the same build twice).
sealed class Ctx(string dir) : AssemblyLoadContext(false)
{
    protected override Assembly? Load(AssemblyName n)
    {
        string p = Path.Combine(dir, n.Name + ".dll");
        return File.Exists(p) ? LoadFromAssemblyPath(p) : null;
    }
}

static class P
{
    const BindingFlags All = BindingFlags.Public | BindingFlags.NonPublic | BindingFlags.Instance | BindingFlags.Static;

    static Func<string, object> Factory(string dir)
    {
        var ctx = new Ctx(dir);
        Assembly asm = ctx.LoadFromAssemblyPath(Path.Combine(dir, "SuffixTree.Esa.dll"));
        Type f = asm.GetType("SuffixTree.Esa.EsaSuffixTreeFactory")!;
        MethodInfo m = f.GetMethod("Create", All, null, new[] { typeof(string) }, null) ?? f.GetMethod("CreateEsa", All, null, new[] { typeof(string) }, null)!;
        return text => m.Invoke(null, new object[] { text })!;
    }

    static double Timed(Func<string, object> create, string text)
    {
        GC.Collect(); GC.WaitForPendingFinalizers(); GC.Collect();
        long t0 = Stopwatch.GetTimestamp();
        object tree = create(text);
        double s = (Stopwatch.GetTimestamp() - t0) / (double)Stopwatch.Frequency;
        (tree as IDisposable)?.Dispose();
        return s;
    }

    static double Q(List<double> v, double f) { var s = v.OrderBy(x => x).ToList(); return s[Math.Min(s.Count - 1, (int)(f * s.Count))]; }

    static int Main(string[] args)
    {
        if (args.Length != 4) { Console.Error.WriteLine("usage: AbBuild <text file> <blocks> <dirA> <dirB>"); return 2; }
        string text = File.ReadAllText(args[0]);
        int blocks = int.Parse(args[1]);
        var a = Factory(args[2]); var b = Factory(args[3]);
        for (int i = 0; i < 2; i++) { Timed(a, text); Timed(b, text); }   // warm-up: the JIT of both builds and the first tiers
        var ratios = new List<double>(); var ta = new List<double>(); var tb = new List<double>();
        for (int k = 0; k < blocks; k++)
        {
            double a1, a2, b1, b2;
            if (k % 2 == 0) { a1 = Timed(a, text); b1 = Timed(b, text); b2 = Timed(b, text); a2 = Timed(a, text); }
            else { b1 = Timed(b, text); a1 = Timed(a, text); a2 = Timed(a, text); b2 = Timed(b, text); }
            ratios.Add((a1 + a2) / (b1 + b2)); ta.Add(a1); ta.Add(a2); tb.Add(b1); tb.Add(b2);
        }
        double ma = Q(ta, 0.5), mb = Q(tb, 0.5);
        Console.WriteLine($"AB build  A {ma:F4} s  B {mb:F4} s  A/B median-of-blocks {Q(ratios, 0.5):F4}  p25 {Q(ratios, 0.25):F4} p75 {Q(ratios, 0.75):F4}  min {ratios.Min():F4} max {ratios.Max():F4}  ratio-of-medians {ma / mb:F4}  blocks {blocks}  text {text.Length}");
        return 0;
    }
}
