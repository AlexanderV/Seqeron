// Old-vs-new differential of the SPAdes port's speed work (F4200-F4203): a console program that references the built assemblies of one revision, runs the listed modes on the
// inputs of spades_speed_inputs.py, writes every public property and field of each result (enumeration order included) and prints "case.mode <seconds> <length> <sha256>".
//   dotnet run -c Release -- <out dir> <mode,mode,...> <input.json>...        (build it once against the old DLLs and once against the new ones, then compare the out dirs byte for byte)
// Modes: default noRR single careful sc sccareful isolate meta plasmid rna sortedids trusted hammer.
// F4900 added: outdef outcareful outmeta outrna outsc rnaviral (with output files), metaplasmid metaviral mates hqmates long pairinfo dist corrected, and ks=/kr=/ko=<k.k.k> (explicit k lists:
// default / RNA / SortedSequence edge order). An argument @file lists input files. Times, GC pause and allocation go to stderr. Medium inputs: spades_speed_inputs_medium.py.
using System.Collections; using System.Diagnostics; using System.Reflection; using System.Text; using System.Text.Json; using System.Security.Cryptography; using System.Globalization;
using Seqeron.Genomics.Alignment;
CultureInfo.CurrentCulture = CultureInfo.InvariantCulture;
string outDir = args[0]; var modes = args[1].Split(','); Directory.CreateDirectory(outDir);
foreach (var file in args.Skip(2).SelectMany(f => f.StartsWith('@') ? File.ReadAllLines(f[1..]) : new[] { f }))
{
    var j = JsonDocument.Parse(File.ReadAllText(file)).RootElement;
    string[] A(string n) => j.GetProperty(n).EnumerateArray().Select(e => e.GetString()).ToArray();
    var r1 = A("r1"); var r2 = A("r2");
    var reads = new List<string>(); var pairs = new List<(int, int)>();
    for (int i = 0; i < r1.Length; i++) { reads.Add(r1[i]); reads.Add(r2[i]); pairs.Add((2 * i, 2 * i + 1)); }
    var lib = new SpadesPairedLibrary(300, 25, Pairs: pairs); var libs = new[] { lib };
    // mate pairs: the second half of the reads, outer orientation; pieces: concatenated mates standing in for long reads / contigs
    SpadesPairedLibrary[] MateLibs(SpadesLibraryType type) => new[] { new SpadesPairedLibrary(300, 25, Pairs: pairs.Take(pairs.Count / 2).ToList()), new SpadesPairedLibrary(600, 80, SpadesLibraryOrientation.ReverseForward, pairs.Skip(pairs.Count / 2).ToList(), type) };
    string[] Pieces() => Enumerable.Range(0, Math.Min(40, r1.Length / 7)).Select(i => r1[7 * i] + r2[7 * i + 3] + r1[7 * i + 1]).ToArray();
    foreach (var mode in modes)
    {
        object result; var sw = Stopwatch.StartNew(); var p0 = GC.GetTotalPauseDuration(); var a0 = GC.GetTotalAllocatedBytes(); var cpu0 = Process.GetCurrentProcess().TotalProcessorTime;
        try
        {
            object H(BayesHammerOptions o) { try { return SequenceAssembler.CorrectReadsBayesHammer(r1, A("q1"), r2, A("q2"), options: o); } catch (Exception e) { return e.GetType().Name + e.Message; } }
            result = mode switch
            {
                "default" => SequenceAssembler.AssembleDeBruijnSpadesPathExtend(reads, null, libs),
                "noRR" => SequenceAssembler.AssembleDeBruijnSpadesPathExtend(reads, null, libs, disableRepeatResolution: true),
                "single" => SequenceAssembler.AssembleDeBruijnSpades(reads, (IReadOnlyList<int>)null),
                "careful" => SequenceAssembler.AssembleDeBruijnSpades(reads, null, careful: true, pairedLibrary: lib),
                "sc" => SequenceAssembler.AssembleDeBruijnSpadesPathExtend(reads, null, libs, mode: SpadesAssemblyMode.SingleCell),
                "sccareful" => SequenceAssembler.AssembleDeBruijnSpades(reads, null, careful: true, pairedLibrary: lib, mode: SpadesAssemblyMode.SingleCell),
                "isolate" => SequenceAssembler.AssembleDeBruijnSpadesPathExtend(reads, null, libs, mode: SpadesAssemblyMode.Isolate),
                "meta" => SequenceAssembler.AssembleDeBruijnSpadesPathExtend(reads, null, libs, mode: SpadesAssemblyMode.Meta),
                "plasmid" => SequenceAssembler.AssembleDeBruijnSpadesPlasmid(reads, null, libs),
                "rna" => SequenceAssembler.AssembleDeBruijnSpadesRna(reads, libs),
                "sortedids" => SequenceAssembler.AssembleDeBruijnSpadesPathExtend(reads, null, libs, options: new SpadesSimplificationOptions { EdgeIdOrder = SpadesEdgeIdOrder.SortedSequence }),
                "trusted" => SequenceAssembler.AssembleDeBruijnSpadesPathExtend(reads, null, libs, contigLibraries: new[] { new SpadesContigLibrary(new[] { r1[0] + r1[1] + "NNNNNNNNNNNNNNNNNNNNNNNN" + r2[2], r1[3], r2[3] + r1[4] }) }),
                "outdef" => SequenceAssembler.AssembleDeBruijnSpades(reads, null, pairedLibrary: lib, outputFiles: true),
                "outcareful" => SequenceAssembler.AssembleDeBruijnSpades(reads, null, careful: true, pairedLibrary: lib, outputFiles: true),
                "outmeta" => SequenceAssembler.AssembleDeBruijnSpades(reads, null, pairedLibrary: lib, mode: SpadesAssemblyMode.Meta, outputFiles: true),
                "outrna" => SequenceAssembler.AssembleDeBruijnSpades(reads, null, pairedLibrary: lib, mode: SpadesAssemblyMode.Rna, outputFiles: true),
                "outsc" => SequenceAssembler.AssembleDeBruijnSpades(reads, null, pairedLibrary: lib, mode: SpadesAssemblyMode.SingleCell, outputFiles: true),
                "rnaviral" => SequenceAssembler.AssembleDeBruijnSpades(reads, null, pairedLibrary: lib, mode: SpadesAssemblyMode.RnaViral, outputFiles: true),
                "metaplasmid" => SequenceAssembler.AssembleDeBruijnSpadesMetaPlasmid(reads, libs),
                "metaviral" => SequenceAssembler.AssembleDeBruijnSpadesMetaPlasmid(reads, libs, viral: true),
                "mates" => SequenceAssembler.AssembleDeBruijnSpadesPathExtend(reads, null, MateLibs(SpadesLibraryType.MatePairs)),
                "hqmates" => SequenceAssembler.AssembleDeBruijnSpadesPathExtend(reads, null, MateLibs(SpadesLibraryType.HighQualityMatePairs)),
                "long" => SequenceAssembler.AssembleDeBruijnSpades(reads, null, pairedLibrary: lib, contigLibraries: new[] { new SpadesContigLibrary(Pieces(), SpadesContigLibraryType.PacBio), new SpadesContigLibrary(Pieces(), SpadesContigLibraryType.Untrusted) }, outputFiles: true),
                "pairinfo" => SequenceAssembler.AssembleDeBruijnSpadesPairInfo(reads, null, libs),
                "dist" => SequenceAssembler.AssembleDeBruijnSpadesDistances(reads, null, libs),
                "corrected" => SequenceAssembler.AssembleDeBruijnSpadesCorrectedPaired(r1, A("q1"), r2, A("q2"), null, lib with { Pairs = null }, careful: true, outputFiles: true),
                "hammer" => SequenceAssembler.CorrectReadsBayesHammer(r1, A("q1"), r2, A("q2")),
                "hopts" => new object[] {
                    H(new BayesHammerOptions { FilterSingletons = true }), H(new BayesHammerOptions { FilterSingletons = true, SingletonFilter = BayesHammerSingletonFilter.CountingQuotientFilter + 1 }),
                    H(new BayesHammerOptions { KmerOrder = BayesHammerKmerOrder.Ascending, MaxIterations = 3 }), H(new BayesHammerOptions { HammerMode = true }),
                    H(new BayesHammerOptions { InitialRefine = false, UseHammingDistance = true }), H(new BayesHammerOptions { UseCorrectThreshold = false, ExpandMaxIterations = 0 }),
                    H(new BayesHammerOptions { CorrectThreshold = 0.0, NonSingletonThreshold = 0.0, TrimQuality = 20, MaxIterations = 2 }),
                    SequenceAssembler.CorrectReadsBayesHammerLibraries(new[] { new BayesHammerLibrary(r1, A("q1"), r2, A("q2")), new BayesHammerLibrary(r1.Take(50).ToArray(), null, r2.Take(50).ToArray(), null, r1.Skip(50).Take(40).ToArray(), null) }),
                    SequenceAssembler.CorrectReadsBayesHammer(r1, null, r2, null) },
                _ when mode.StartsWith("ks=") => SequenceAssembler.AssembleDeBruijnSpades(reads, mode[3..].Split('.').Select(int.Parse).ToArray(), pairedLibrary: lib, outputFiles: true),
                _ when mode.StartsWith("kr=") => SequenceAssembler.AssembleDeBruijnSpades(reads, mode[3..].Split('.').Select(int.Parse).ToArray(), pairedLibrary: lib, mode: SpadesAssemblyMode.Rna),
                _ when mode.StartsWith("ko=") => SequenceAssembler.AssembleDeBruijnSpadesPathExtend(reads, mode[3..].Split('.').Select(int.Parse).ToArray(), libs, options: new SpadesSimplificationOptions { EdgeIdOrder = SpadesEdgeIdOrder.SortedSequence }),
                _ => throw new ArgumentException(mode)
            };
        }
        catch (Exception ex) { result = ex.GetType().Name + ": " + ex.Message; }
        sw.Stop();
        Console.Error.WriteLine($"gc pause {(GC.GetTotalPauseDuration() - p0).TotalSeconds:F1}s alloc {(GC.GetTotalAllocatedBytes() - a0) / 1e9:F1}GB cpu {(Process.GetCurrentProcess().TotalProcessorTime - cpu0).TotalSeconds:F1}s gen0/1/2 {GC.CollectionCount(0)}/{GC.CollectionCount(1)}/{GC.CollectionCount(2)}");
        var text = Dumper.Dump(result);
        var name = j.GetProperty("name").GetString() + "." + mode;
        File.WriteAllText(Path.Combine(outDir, name + ".txt"), text);
        Console.WriteLine($"{name}\t{sw.Elapsed.TotalSeconds:F2}\t{text.Length}\t{Convert.ToHexString(SHA256.HashData(Encoding.UTF8.GetBytes(text)))[..16]}{(result is string s ? "\t" + s[..Math.Min(150, s.Length)] : "")}");
        Console.Out.Flush();
    }
}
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
