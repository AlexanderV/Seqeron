// Old-vs-new differential for the duplication sweep F5000-F5007: 1500 seeds each of NucmerAlign, PromerAlign (two option sets), AssembleOLC (one and both strands) and Scaffold (with and without
// combinatorial constraints); prints a SHA-256 per operation. Build once against the DLLs of the old revision and once against the new ones, run both and compare the output lines (10,500 cases equal).
// SPAdes paths were compared with spades_speed_driver.cs (modes default,meta,rna,outrna,noRR,sc,trusted,ko=21.33 on spades_speed_inputs.py 0 24).
using System.Collections; using System.Reflection; using System.Text; using System.Security.Cryptography; using System.Globalization;
using Seqeron.Genomics.Alignment; using Seqeron.Genomics.Chromosome;
CultureInfo.CurrentCulture = CultureInfo.InvariantCulture;
var all = new Dictionary<string, StringBuilder>(); int errors = 0; var counts = new Dictionary<string,int>(); var nonEmpty = new Dictionary<string,int>();
void Run(string name, int seed, Func<object> f) {
    object r; try { r = f(); } catch (Exception e) { r = e.GetType().Name + ": " + e.Message; errors++; }
    var t = Dumper.Dump(r); if (!all.TryGetValue(name, out var sb)) all[name] = sb = new StringBuilder();
    sb.Append(seed).Append(':').Append(t).Append('\n'); counts[name] = counts.GetValueOrDefault(name) + 1;
    if (t.Length > 60) nonEmpty[name] = nonEmpty.GetValueOrDefault(name) + 1;
}
string Rand(Random r, int n, string a = "ACGT") { var c = new char[n]; for (int i = 0; i < n; i++) c[i] = a[r.Next(a.Length)]; return new string(c); }
string Mutate(Random r, string s, double sub, double indel) { var sb = new StringBuilder(); foreach (var c in s) { if (r.NextDouble() < indel) { if (r.Next(2) == 0) continue; sb.Append(Rand(r, r.Next(1, 8))); } sb.Append(r.NextDouble() < sub ? "ACGT"[r.Next(4)] : c); } return sb.ToString(); }
string Rc(string s) => new(s.Reverse().Select(c => c switch { 'A' => 'T', 'C' => 'G', 'G' => 'C', 'T' => 'A', _ => c }).ToArray());
for (int seed = 0; seed < 1500; seed++) {
    var r = new Random(seed);
    var parts = new List<string>(); int np = r.Next(1, 7); for (int i = 0; i < np; i++) parts.Add(Rand(r, r.Next(60, 700)));
    var refSeq = string.Concat(parts);
    var q = new List<string>(parts);
    if (r.Next(2) == 0 && q.Count > 1) { int a = r.Next(q.Count), b = r.Next(q.Count); (q[a], q[b]) = (q[b], q[a]); }
    if (r.Next(2) == 0) { int a = r.Next(q.Count); q[a] = Rc(q[a]); }
    double sub = new[] { 0, .01, .05, .12, .2 }[r.Next(5)], ind = new[] { 0, .002, .01, .03 }[r.Next(4)];
    var qs = string.Concat(q.Select(p => Mutate(r, p, sub, ind) + (r.Next(3) == 0 ? Rand(r, r.Next(5, 400)) : "")));
    if (r.Next(5) == 0) qs = qs.Insert(r.Next(qs.Length), new string('N', r.Next(1, 50)));
    var refs = new (string, string)[] { ("r1", refSeq), ("r2", Mutate(r, refSeq.Substring(0, refSeq.Length / 2), sub, ind)) };
    var qrys = new (string, string)[] { ("q1", qs), ("q2", Rc(qs.Substring(qs.Length / 3))) };
    var brk = new[] { 200, 60, 20, 500 }[r.Next(4)];
    Run("nucmer", seed, () => GenomeAssemblyAnalyzer.NucmerAlign(refs, qrys, new GenomeAssemblyAnalyzer.NucmerOptions { BreakLength = brk, Optimize = r.Next(4) != 0, Extend = r.Next(10) != 0, Simplify = r.Next(3) != 0, MinCluster = new[] { 65, 30, 20 }[r.Next(3)], MinMatch = new[] { 20, 12 }[r.Next(2)] }));
    Run("promer", seed, () => GenomeAssemblyAnalyzer.PromerAlign(refs, qrys));
    Run("promer2", seed, () => GenomeAssemblyAnalyzer.PromerAlign(refs, qrys, new GenomeAssemblyAnalyzer.PromerOptions { BreakLength = brk / 3 + 1, Optimize = r.Next(2) != 0, MinMatch = 5, MinCluster = 12 }));
    // OLC / scaffold union-find
    var g = Rand(r, r.Next(100, 900)); if (r.Next(2) == 0) g += g.Substring(0, g.Length / 3) + Rand(r, 80);
    var reads = new List<string>(); int L = r.Next(20, 80); for (int i = 0, n = r.Next(2, 60); i < n; i++) { int p = r.Next(Math.Max(1, g.Length - L)); var rd = g.Substring(p, Math.Min(L + r.Next(-8, 9), g.Length - p)); if (r.Next(2) == 0) rd = Rc(rd); if (r.Next(6) == 0) rd = Mutate(r, rd, .03, 0); reads.Add(rd); }
    var prm = new SequenceAssembler.AssemblyParameters(MinOverlap: r.Next(5, 25), MinContigLength: 1, MinIdentity: r.Next(3) == 0 ? .9 : 1.0);
    Run("olc", seed, () => SequenceAssembler.AssembleOLC(reads, prm));
    Run("olcRc", seed, () => SequenceAssembler.AssembleOLC(reads, prm, includeReverseComplement: true));
    int nc = r.Next(2, 25); var contigs = Enumerable.Range(0, nc).Select(_ => Rand(r, r.Next(20, 200))).ToList();
    var links = Enumerable.Range(0, r.Next(1, 60)).Select(_ => { int a = r.Next(nc), b = r.Next(nc); if (a == b) b = (a + 1) % nc; return new SequenceAssembler.ScaffoldLink(a, b, r.Next(-30, 200), r.Next(2) == 0, r.Next(2) == 0, r.Next(1, 8), r.Next(3) == 0 ? r.Next(1, 60) : 0); }).ToList();
    Run("scaffold", seed, () => SequenceAssembler.Scaffold(contigs, links));
    Run("scaffoldCC", seed, () => { var m = typeof(SequenceAssembler).GetMethods().First(m => m.Name == "Scaffold" && m.GetParameters().Any(p => p.Name == "combinatorialConstraints")); var a = m.GetParameters().Select(p => p.Name == "contigs" ? (object)contigs : p.Name == "links" ? links : p.Name == "combinatorialConstraints" ? true : p.DefaultValue).ToArray(); return m.Invoke(null, a); });
}
foreach (var (n, sb) in all.OrderBy(x => x.Key)) Console.WriteLine($"{n}\t{counts[n]}\t{nonEmpty.GetValueOrDefault(n)}\t{sb.Length}\t{Convert.ToHexString(SHA256.HashData(Encoding.UTF8.GetBytes(sb.ToString())))[..16]}");
Console.WriteLine("errors " + errors);
static class Dumper
{
    public static string Dump(object o) { var sb = new StringBuilder(); Go(o, sb, new HashSet<object>(ReferenceEqualityComparer.Instance), new Dictionary<object, int>(ReferenceEqualityComparer.Instance), 0); return sb.ToString(); }
    static void Go(object o, StringBuilder sb, HashSet<object> stack, Dictionary<object, int> seen, int depth)
    {
        if (o == null) { sb.Append("null;"); return; }
        var t = o.GetType();
        if (t.IsPrimitive || t.IsEnum || o is string || o is decimal) { sb.Append(o is double d ? d.ToString("R") : o is float f ? f.ToString("R") : o.ToString()).Append(';'); return; }
        if (o is Delegate || o is Type) { sb.Append("fn;"); return; }
        if (!t.IsValueType) { if (seen.TryGetValue(o, out var n)) { sb.Append('#').Append(n).Append(';'); return; } seen[o] = seen.Count; }
        if (depth > 40) { sb.Append("deep;"); return; }
        if (o is IEnumerable en) { sb.Append('['); foreach (var x in en) Go(x, sb, stack, seen, depth + 1); sb.Append("]\n"); return; }
        sb.Append(t.Name).Append('{');
        foreach (var p in t.GetProperties(BindingFlags.Public | BindingFlags.Instance).Where(p => p.GetIndexParameters().Length == 0).OrderBy(p => p.MetadataToken))
        { sb.Append(p.Name).Append('='); object v; try { v = p.GetValue(o); } catch (Exception e) { v = "ERR " + e.InnerException?.GetType().Name; } Go(v, sb, stack, seen, depth + 1); }
        foreach (var f in t.GetFields(BindingFlags.Public | BindingFlags.Instance).OrderBy(p => p.MetadataToken)) { sb.Append(f.Name).Append('='); Go(f.GetValue(o), sb, stack, seen, depth + 1); }
        sb.Append("}\n");
    }
}
