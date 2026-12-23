using System.Reflection;
using System.Security.Cryptography;
using SuffixTree.Esa.External;
using SuffixTree.Esa.Tests.External;
using SuffixTree.Esa.Tests.TestSupport;

namespace SuffixTree.Esa.Tests.Builder;

/// <summary>The result of the public builder (work package S2.12, item 3 and test (g)): its fields are what the internal builder reports for the same build, the container is byte for byte the container of the internal builder, and the new public types expose no internal type.</summary>
[TestFixture]
public sealed class BuildResultTests
{
    private static readonly string s_text = BuilderSupport.Text;

    private static void AssertSameAsInternal(EsaBuildResult r, SesaBuildResult i, string target, string label)
    {
        Assert.That(r.TargetPath, Is.EqualTo(Path.GetFullPath(target)), $"{label}: TargetPath");
        Assert.That(r.TextLength, Is.EqualTo(i.N), $"{label}: TextLength");
        Assert.That(r.AlphabetSize, Is.EqualTo(i.Sigma), $"{label}: AlphabetSize");
        Assert.That(r.ContainerBytes, Is.EqualTo(i.FileSize), $"{label}: ContainerBytes");
        Assert.That(r.ContainerBytes, Is.EqualTo(new FileInfo(target).Length), $"{label}: ContainerBytes is the size of the file");
        Assert.That(r.NodeCount, Is.EqualTo(i.NodeCount), $"{label}: NodeCount");
        Assert.That(r.LongestRepeatLength, Is.EqualTo(i.LrsDepth), $"{label}: LongestRepeatLength");
        Assert.That(r.RecordCount, Is.EqualTo(i.DocMapRecords), $"{label}: RecordCount");
        Assert.That(r.IncludesPsi, Is.EqualTo(i.HasPsi), $"{label}: IncludesPsi");
        Assert.That(r.FormatMinor, Is.EqualTo(SesaOracle.Read(target).VersionMinor), $"{label}: FormatMinor is the version word of the file");
        Assert.That(r.Resumed, Is.EqualTo(i.Resume?.Accepted ?? false), $"{label}: Resumed");
        Assert.That(r.ResumedStages, Is.EqualTo(i.Resume?.Skipped ?? []), $"{label}: ResumedStages");
        Assert.That(r.ScratchPeakBytes, Is.GreaterThan(0), $"{label}: ScratchPeakBytes");
        Assert.That(r.RssAnonPeakMb is null || r.RssAnonPeakMb > 0, Is.True, $"{label}: RssAnonPeakMb");
        EsaBuildSeconds s = r.Seconds;
        double[] all = [s.Scan, s.Create, s.Pack, s.SampleRanks, s.SuffixArray, s.LcpChild, s.Bwt, s.Psi, s.Rmq, s.Checksums, s.Seal, s.Total];
        Assert.That(all.All(x => x >= 0 && double.IsFinite(x)), Is.True, $"{label}: every phase time is a finite number of seconds");
        Assert.That(s.Total, Is.GreaterThanOrEqualTo(s.Scan + s.Create + s.Pack + s.SampleRanks + s.SuffixArray + s.LcpChild + s.Bwt + s.Psi + s.Rmq + s.Checksums + s.Seal - 1e-6), $"{label}: Total covers the phases");
        Assert.That(s.Scan, Is.EqualTo(i.Seconds.Scan).Within(0.5), $"{label}: Scan (same order of seconds)");
    }

    [TestCase(true, false, null, 1)]
    [TestCase(true, false, null, 3)]
    [TestCase(false, false, null, 2)]
    [TestCase(true, true, null, 2)]
    [TestCase(true, false, EsaChildCodec.Packed, 2)]
    [TestCase(true, false, EsaChildCodec.Tagged, 2)]
    [HangLimit(60)]
    public void TheContainerAndTheResult_AreTheInternalBuildersForTheSameInputAndOptions(bool psi, bool rmq, EsaChildCodec? codec, int threads)
    {
        using var c = new ResumeCase(s_text);
        var options = new EsaBuildOptions { Threads = threads, IncludePsi = psi, IncludeRmq = rmq, ChildCodec = codec, Fsync = false };
        EsaBuildResult facade = EsaIndexBuilder.Build(IIndexInput.FromTextFile(c.Input), c.Target, options);
        byte[] viaFacade = BuilderSupport.ReadAll(c.Target);
        string other = Path.Combine(c.OutDir, "internal.sesa");
        SesaBuildResult direct = SesaBuilder.Build(c.Input, other, new SesaBuildOptions { Threads = threads, IncludePsi = psi, IncludeRmq = rmq, ChildCodec = codec is null ? null : (ChildCodec)(int)codec, Fsync = false });
        Assert.That(viaFacade, Is.EqualTo(BuilderSupport.ReadAll(other)), "the container through the facade is the container of the internal builder");
        Assert.That(viaFacade, Is.EqualTo(BuilderSupport.Reference(s_text, psi, rmq, codec is null ? null : (ChildCodec)(int)codec)));
        AssertSameAsInternal(facade, direct, c.Target, $"psi {psi} rmq {rmq} codec {codec} threads {threads}");
        Assert.That(facade.IncludesRmq, Is.EqualTo(rmq));
    }

    [TestCase(true, false)]
    [TestCase(true, true)]
    [TestCase(false, false)]
    [HangLimit(60)]
    public void EveryFieldOfTheResult_IsTheFieldOfWhatTheInternalBuilderReportedForThisVeryBuild(bool psi, bool rmq)
    {
        using var c = new ResumeCase(s_text);
        SesaBuildResult? seen = null;
        // the mapping of the result is a pure function that EsaIndexBuilder.Build itself calls: the internal result of the very same build is looked at on its way
        EsaBuildResult r = MappedBuild.Run(IIndexInput.FromTextFile(c.Input), c.Target, new EsaBuildOptions { Threads = 2, IncludePsi = psi, IncludeRmq = rmq, Fsync = false }, null, CancellationToken.None, observe: x => seen = x);
        SesaBuildResult i = seen!;
        Assert.That(i, Is.Not.Null);
        Assert.That((r.TargetPath, r.TextLength, r.AlphabetSize, r.ContainerBytes, r.NodeCount, r.LongestRepeatLength, r.RecordCount, r.IncludesPsi, r.IncludesRmq, r.FormatMinor, r.Resumed, r.ScratchPeakBytes),
            Is.EqualTo((i.TargetPath, i.N, i.Sigma, i.FileSize, i.NodeCount, i.LrsDepth, i.DocMapRecords, i.HasPsi, i.Sections.Any(x => x.Kind == SesaFormat.KindRmq), SesaFormat.MinorOf(i.Header, i.Sections), false, i.ScratchPeakBytes)));
        Assert.That(r.RssAnonPeakMb, Is.EqualTo(i.RssAnonPeakMb), "the peak of the anonymous memory is the builder's");
        if (OperatingSystem.IsLinux() && File.Exists("/proc/self/status")) Assert.That(r.RssAnonPeakMb, Is.Not.Null.And.GreaterThan(0), "where /proc tells, the result carries the figure");
        EsaBuildSeconds s = r.Seconds;
        SesaPhaseSeconds t = i.Seconds;
        double[] mine = [s.Scan, s.Create, s.Pack, s.SampleRanks, s.SuffixArray, s.LcpChild, s.Bwt, s.Psi, s.Rmq, s.Checksums, s.Seal, s.Total];
        double[] theirs = [t.Scan, t.Create, t.Pack, t.Ph1, t.Ph23, t.Ph45, t.Bwt, t.Psi, t.Rmq, t.Crc, t.Seal, t.Total];
        Assert.That(mine, Is.EqualTo(theirs), "each phase has the seconds of its own phase: Scan, Create, Pack, SampleRanks = PH1, SuffixArray = PH2 and PH3, LcpChild = PH4 and PH5, Bwt, Psi, Rmq, Checksums = the CRC pass, Seal, Total");
        double[] ran = [.. theirs.Where(x => x > 0)];
        Assert.That(ran.Distinct().Count(), Is.EqualTo(ran.Length), "the seconds of the phases that ran differ from one another, so that a swap of two of them would show");
        Assert.That(ran.Length, Is.GreaterThanOrEqualTo(psi ? 9 : 7));
    }

    [TestCase(true)]
    [TestCase(false)]
    public void AFastaBuild_ThroughTheFacade_IsTheInternalBuildersContainer_WithAndWithoutTheRecordTable(bool recordTable)
    {
        using var c = new ResumeCase(s_text);
        string fa = Path.Combine(c.OutDir, "..", "in.fa");
        File.WriteAllText(fa, ">first\n" + s_text[..1000] + "\n>second record\n" + s_text[1000..] + "\n");
        var fasta = new FastaOptions { RecordTable = recordTable };
        EsaBuildResult facade = EsaIndexBuilder.Build(IIndexInput.FromFasta(fa, fasta), c.Target, BuilderSupport.Quick());
        string other = Path.Combine(c.OutDir, "internal.sesa");
        SesaBuildResult direct = SesaBuilder.Build(IIndexInput.FromFasta(fa, fasta), other, new SesaBuildOptions { Threads = 2, Fsync = false });
        Assert.That(BuilderSupport.ReadAll(c.Target), Is.EqualTo(BuilderSupport.ReadAll(other)));
        AssertSameAsInternal(facade, direct, c.Target, $"FASTA, table {recordTable}");
        Assert.That(facade.RecordCount, Is.EqualTo(recordTable ? 2 : 0));
        Assert.That(facade.FormatMinor, Is.EqualTo(recordTable ? 1 : 0));
        if (!recordTable) Assert.That(BuilderSupport.ReadAll(c.Target), Is.EqualTo(BuilderSupport.Reference(s_text)), "without the table the FASTA container is the container of the cleaned text (ruling 8)");
    }

    [Test]
    public void AStreamBuild_ThroughTheFacade_IsTheContainerOfTheFile_AndLeavesTheScratchDirectoryEmpty()
    {
        using var c = new ResumeCase(s_text);
        string scratch = Directory.CreateTempSubdirectory("esa-work-").FullName;
        try
        {
            using var stream = new MemoryStream(System.Text.Encoding.Latin1.GetBytes(">r\n" + s_text + "\n"));
            EsaBuildResult r = EsaIndexBuilder.Build(IIndexInput.FromStream(stream, new FastaOptions { RecordTable = false }), c.Target, BuilderSupport.Quick(o => o with { ScratchDirectory = scratch }));
            Assert.That(BuilderSupport.ReadAll(c.Target), Is.EqualTo(BuilderSupport.Reference(s_text)));
            Assert.That(r.ScratchPeakBytes, Is.GreaterThanOrEqualTo(s_text.Length), "the spool of the stream is part of the scratch of the build");
            Assert.That(Directory.GetFileSystemEntries(scratch), Is.Empty);
            Assert.That(stream.CanRead, Is.True, "the caller keeps the stream");
        }
        finally
        {
            Directory.Delete(scratch, true);
        }
    }

    [Test]
    public void AResumedBuild_ReportsWhatItFound_AsTheInternalBuilderDoes()
    {
        using var c = new ResumeCase(s_text);
        Assert.Throws<InjectedFailureException>(() => SesaBuilder.Build(c.Input, c.Target, SesaRun.Tiny(2, 2) with { Resume = true, Hook = name => { if (name == SesaHooks.LcpChildBuilt) throw new InjectedFailureException(name); } }));
        EsaBuildResult r = EsaIndexBuilder.Build(IIndexInput.FromTextFile(c.Input), c.Target, BuilderSupport.Quick(o => o with { Resume = true }));
        Assert.That(r.Resumed, Is.True);
        Assert.That(r.ResumedStages, Is.EqualTo(new[] { "packed", "sa", "lcp" }));
        Assert.That(BuilderSupport.ReadAll(c.Target), Is.EqualTo(BuilderSupport.Reference(s_text)));
        File.Delete(c.Target);
        EsaBuildResult fresh = EsaIndexBuilder.Build(IIndexInput.FromTextFile(c.Input), c.Target, BuilderSupport.Quick(o => o with { Resume = true }));
        Assert.That((fresh.Resumed, fresh.ResumedStages), Is.EqualTo((false, Array.Empty<string>())));
    }

    [Test]
    public void TheEmptyText_BuildsTheEmptyContainer_AsTodaysBuilderDoes()
    {
        using var c = new ResumeCase(string.Empty);
        EsaBuildResult r = EsaIndexBuilder.Build(IIndexInput.FromTextFile(c.Input), c.Target, BuilderSupport.Quick());
        Assert.That((r.TextLength, r.AlphabetSize, r.RecordCount), Is.EqualTo((0L, 0, 0L)));
        Assert.That(new FileInfo(c.Target).Length, Is.EqualTo(r.ContainerBytes));
    }

    [Test]
    public void TheExamplesOfTheReadmeSection_RunAsTheyAreWritten()
    {
        // the calls of the section "Building a container" of the README, with the files of a temporary directory
        using var dir = new TempDir();
        string text = dir.File("genome.txt"), fa = dir.File("genome.fa"), gzPath = dir.File("genome.fa.gz"), sesa = dir.File("genome.sesa"), scratch = dir.Sub("scratch");
        Directory.CreateDirectory(scratch);
        File.WriteAllBytes(text, System.Text.Encoding.Latin1.GetBytes(s_text));
        File.WriteAllText(fa, ">r1\n" + s_text + "\n");
        using (var gzOut = new System.IO.Compression.GZipStream(File.Create(gzPath), System.IO.Compression.CompressionLevel.Fastest)) gzOut.Write(File.ReadAllBytes(fa));

        EsaBuildResult r = EsaIndexBuilder.Build(IIndexInput.FromTextFile(text), sesa);
        Assert.That($"{r.TextLength} letters, {r.ContainerBytes} bytes, {r.Seconds.Total:F1} s, RssAnon {r.RssAnonPeakMb:F0} MB", Does.StartWith($"{s_text.Length} letters"));
        EsaIndexBuilder.Build(IIndexInput.FromFasta(fa, new FastaOptions { NPolicy = FastaNPolicy.Keep }), sesa);
        using (var gz = new System.IO.Compression.GZipStream(File.OpenRead(gzPath), System.IO.Compression.CompressionMode.Decompress))
        {
            EsaIndexBuilder.Build(IIndexInput.FromStream(gz, new FastaOptions()), sesa, new EsaBuildOptions { ScratchDirectory = scratch });
        }
        Assert.That(Directory.GetFileSystemEntries(scratch), Is.Empty);
        using var cts = new CancellationTokenSource(TimeSpan.FromHours(2));
        var lines = new List<string>();
        var progress = new Progress<EsaBuildProgress>(p => lines.Add($"{p.Phase} {p.Fraction:P0} {p.Elapsed.TotalSeconds:F0} s"));
        EsaIndexBuilder.Build(IIndexInput.FromTextFile(text), sesa, new EsaBuildOptions { Threads = 8 }, progress, cts.Token);
        var resumable = new EsaBuildOptions { Resume = true };
        EsaIndexBuilder.Build(IIndexInput.FromTextFile(text), sesa, resumable);
        Assert.That(BuilderSupport.ReadAll(sesa), Is.EqualTo(BuilderSupport.Reference(s_text)), "the container of the last call of the example");
        Assert.That(BuilderSupport.Names(dir.Path), Is.EqualTo(new[] { "genome.fa", "genome.fa.gz", "genome.sesa", "genome.txt", "scratch" }), "nothing but the container was made");
    }

    // ------------------------------------------------------------------ (i) the surface

    private static readonly Type[] s_newTypes = [typeof(EsaIndexBuilder), typeof(EsaBuildOptions), typeof(EsaChildCodec), typeof(EsaBuildResult), typeof(EsaBuildSeconds), typeof(EsaBuildPhase), typeof(EsaBuildProgress)];

    private static IEnumerable<Type> SignatureTypes(MethodBase m)
    {
        if (m is MethodInfo mi) yield return mi.ReturnType;
        foreach (ParameterInfo p in m.GetParameters()) yield return p.ParameterType;
    }

    private static IEnumerable<Type> Flatten(Type t)
    {
        if (t.HasElementType) foreach (Type e in Flatten(t.GetElementType()!)) yield return e;
        else if (t.IsGenericType)
        {
            yield return t.GetGenericTypeDefinition();
            foreach (Type a in t.GetGenericArguments()) foreach (Type e in Flatten(a)) yield return e;
        }
        else yield return t;
    }

    [Test]
    public void TheNewPublicTypes_ExposeNoInternalType_AndHaveNoPublicConstructorWhereTheyAreMadeByTheLibrary()
    {
        foreach (Type t in s_newTypes)
        {
            Assert.That(t.IsPublic, Is.True, t.Name);
            var seen = new List<Type>();
            foreach (MemberInfo member in t.GetMembers(BindingFlags.Public | BindingFlags.NonPublic | BindingFlags.Instance | BindingFlags.Static | BindingFlags.DeclaredOnly))
            {
                bool isPublic = member switch
                {
                    MethodBase mb => mb.IsPublic || mb.IsFamily || mb.IsFamilyOrAssembly,
                    FieldInfo f => f.IsPublic || f.IsFamily,
                    PropertyInfo p => (p.GetMethod?.IsPublic ?? false) || (p.SetMethod?.IsPublic ?? false),
                    _ => false,
                };
                if (!isPublic) continue;
                switch (member)
                {
                    case MethodBase mb: seen.AddRange(SignatureTypes(mb)); break;
                    case FieldInfo f: seen.Add(f.FieldType); break;
                    case PropertyInfo p: seen.Add(p.PropertyType); break;
                }
            }
            foreach (Type used in seen.SelectMany(Flatten).Distinct())
            {
                Assert.That(used.IsPublic || used.IsNestedPublic || used.IsPrimitive || used.Namespace is not null && !used.Namespace.StartsWith("SuffixTree.Esa.External", StringComparison.Ordinal) && (used.IsVisible || used.Assembly != typeof(EsaIndexBuilder).Assembly), Is.True, $"{t.Name} exposes the type {used.FullName}, which is not public");
                Assert.That(used.Namespace ?? string.Empty, Does.Not.StartWith("SuffixTree.Esa.External"), $"{t.Name} exposes {used.FullName}");
            }
        }
        Assert.That(typeof(EsaIndexBuilder).IsAbstract && typeof(EsaIndexBuilder).IsSealed, Is.True, "a static class");
        Assert.That(typeof(EsaBuildOptions).IsSealed && typeof(EsaBuildResult).IsSealed && typeof(EsaBuildSeconds).IsSealed, Is.True);
        Assert.That(typeof(EsaBuildResult).GetConstructors(BindingFlags.Public | BindingFlags.Instance), Is.Empty, "the library makes a result, a caller does not");
        Assert.That(typeof(EsaBuildSeconds).GetConstructors(BindingFlags.Public | BindingFlags.Instance), Is.Empty);
        Assert.That(typeof(EsaBuildResult).GetProperties().All(p => p.SetMethod is null), Is.True, "read-only data");
        Assert.That(typeof(EsaBuildSeconds).GetProperties().All(p => p.SetMethod is null), Is.True);
        Assert.That(typeof(EsaBuildOptions).GetProperties().Where(p => p.DeclaringType == typeof(EsaBuildOptions)).All(p => p.SetMethod is null || p.SetMethod.ReturnParameter.GetRequiredCustomModifiers().Any(m => m.Name == "IsExternalInit")), Is.True, "every property of the options is init-only");
        MethodInfo build = typeof(EsaIndexBuilder).GetMethod(nameof(EsaIndexBuilder.Build))!;
        Assert.That(typeof(EsaIndexBuilder).GetMethods().Count(m => m.Name == "Build"), Is.EqualTo(1), "one overload: the signature of ADR-005 section 7.3");
        Assert.That(build.GetParameters().Select(p => (p.ParameterType, p.Name)), Is.EqualTo(new (Type, string?)[]
        {
            (typeof(IIndexInput), "input"), (typeof(string), "target"), (typeof(EsaBuildOptions), "options"), (typeof(IProgress<EsaBuildProgress>), "progress"), (typeof(CancellationToken), "cancellation"),
        }));
        Assert.That(build.ReturnType, Is.EqualTo(typeof(EsaBuildResult)));
    }

    [Test]
    public void TheInternalBuilder_StaysInternal()
    {
        Assert.That(typeof(SesaBuilder).IsPublic, Is.False);
        Assert.That(typeof(SesaBuildOptions).IsPublic, Is.False);
        Assert.That(typeof(SesaBuildResult).IsPublic, Is.False);
        Assert.That(typeof(EsaIndexBuilder).GetMethods(BindingFlags.Public | BindingFlags.Static | BindingFlags.DeclaredOnly).Select(m => m.Name), Is.EqualTo(new[] { "Build" }));
    }
}

/// <summary>
/// The five reference containers of the gates of work package S2.12, built through the public builder (category Vectors, explicit: <c>SEQERON_BENCH_DIR=&lt;dir&gt; dotnet test ... --filter FullyQualifiedName~FacadeContainerHashTests</c>; the 5 x 10^8 container is the
/// measurement script's): SHA-256 of the whole file equal to the references of the S2.11 head (the text path), and the FASTA and stream builds of S2.11 under ruling 8 at 10^7.
/// </summary>
[TestFixture]
[Category("Vectors")]
[Explicit("Heavy: builds containers of 10^6 .. 10^8 symbols from the benchmark inputs; run with SEQERON_BENCH_DIR=<dir> --filter FullyQualifiedName~FacadeContainerHashTests (see PROGRESS-S2.md, S2.12)")]
public sealed class FacadeContainerHashTests
{
    private static string Data(string name)
    {
        string? dir = Environment.GetEnvironmentVariable("SEQERON_BENCH_DIR");
        Assert.That(dir, Is.Not.Null.And.Not.Empty, "SEQERON_BENCH_DIR must name the directory of the benchmark inputs (a missing input is a failure, never a skip)");
        string path = Path.Combine(dir!, "data", name);
        Assert.That(File.Exists(path), Is.True, path);
        return path;
    }

    private static string Sha(string path)
    {
        using FileStream stream = File.OpenRead(path);
        return Convert.ToHexStringLower(SHA256.HashData(stream));
    }

    [TestCase("dna_10m.txt", "21718e29fe670d499912bb8d0ab2f823c2357174c9307d8143a44a5d9de60026")]
    [TestCase("rep_10m.txt", "924545d61c412898f0bae579ff20e76798c459afe7317c1aae3a7b20523c9021")]
    [TestCase("prot_1m.txt", "e48fc4ce430b7e0975d94e2e870cd8cfebc4b06b26c4345dac2c266e4b4491d5")]
    [TestCase("dna_100m.txt", "d6717e642c1b1a1e51118b1d3c91154f0f1a61fcac89eb150b728c52b719b916")]
    public void TheContainerThroughTheFacade_IsTheReferenceContainer_ByteForByte(string input, string expected)
    {
        using var dir = new TempDir();
        string target = dir.File("out.sesa");
        HostMemory.Settle();
        EsaBuildResult r = EsaIndexBuilder.Build(IIndexInput.FromTextFile(Data(input)), target, new EsaBuildOptions { Threads = 4 });
        string sha = Sha(target);
        Assert.That(sha, Is.EqualTo(expected), $"the container of {input} through the facade");
        Assert.That(r.ContainerBytes, Is.EqualTo(new FileInfo(target).Length));
        Assert.That(r.RssAnonPeakMb is null or <= 320, Is.True, "A1: RssAnon at most 320 MB");
    }

    [TestCase("dna_10m.fa60.fa", "dna_10m.txt")]
    [TestCase("dna_10m.lower.fa", "dna_10m.txt")]
    [TestCase("dna_10m.crlf.fa", "dna_10m.txt")]
    public void TheFastaContainerWithoutTheRecordTable_ThroughTheFacade_IsTheContainerOfTheCleanedText_AndAStreamBuildIsTheSame(string fasta, string text)
    {
        using var dir = new TempDir();
        string scratch = dir.Sub("scratch");
        Directory.CreateDirectory(scratch);
        string reference = dir.File("text.sesa");
        EsaIndexBuilder.Build(IIndexInput.FromTextFile(Data(text)), reference, new EsaBuildOptions { Threads = 4 });
        string viaFasta = dir.File("fasta.sesa");
        EsaIndexBuilder.Build(IIndexInput.FromFasta(Data(fasta), new FastaOptions { RecordTable = false }), viaFasta, new EsaBuildOptions { Threads = 4 });
        Assert.That(Sha(viaFasta), Is.EqualTo(Sha(reference)), "ruling 8 through the facade");
        File.Delete(viaFasta);
        using FileStream stream = File.OpenRead(Data(fasta));
        string viaStream = dir.File("stream.sesa");
        EsaIndexBuilder.Build(IIndexInput.FromStream(stream, new FastaOptions { RecordTable = false }), viaStream, new EsaBuildOptions { Threads = 4, ScratchDirectory = scratch });
        Assert.That(Sha(viaStream), Is.EqualTo(Sha(reference)), "a stream through the facade");
        Assert.That(Directory.GetFileSystemEntries(scratch), Is.Empty);
    }
}
