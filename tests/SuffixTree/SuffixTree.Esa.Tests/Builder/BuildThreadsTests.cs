using System.Collections.Concurrent;
using System.Security.Cryptography;
using System.Text;
using SuffixTree.Esa.External;
using SuffixTree.Esa.Tests.External;
using SuffixTree.Esa.Tests.TestSupport;

namespace SuffixTree.Esa.Tests.Builder;

/// <summary>
/// <c>Threads</c> works for every value (work package S2.12b, item 2). The first version of the public builder accepted 1 to 256, and at a size that fills the arena budget every value from 8 up ended in the internal <c>ArenaBudgetExceededException</c> (the budget of 160 MiB per
/// phase is shared by the workers and each worker of the sort phases holds buffers of 24 bytes per record of a bucket, 24 MiB at the default sizes, so that six workers fit and the seventh does not): no test had used more than four threads at such a size, and the documentation said that
/// the memory of the build does not grow with the thread count. The rule now: <c>Threads</c> is an upper bound, the builder uses the smaller of it and what the memory bound allows in every parallel phase, no value is refused but one below 1, the container is the same bytes whatever the
/// value, and the result says what was used (<c>EsaBuildResult.ThreadsUsed</c>).
/// </summary>
[TestFixture]
public sealed class BuildThreadsTests
{
    /// <summary>
    /// The text that fills the budget: on the head of the start of this package, 2,500,000 letters build with eight threads and 4,000,000 do not (the root bucket of the sort splits into 7 or more buckets of 2^20 positions at about 3.1 million letters, and each of eight workers that takes one allocates
    /// its 24 MiB). The smallest size that fills the budget is a little above 3 million; 4,000,000 builds in a second or two per build and is clear of the edge.
    /// </summary>
    private const int Letters = 4_000_000;

    /// <summary>What the default sizes allow: 160 MiB of arena per phase over 24 bytes per record of a bucket of 2^20 records.</summary>
    private const int WorkersAtTheDefaultSizes = (int)((160L << 20) / (24L * (1 << 20)));

    private static readonly Lazy<string> s_text = new(() => StringFamilies.RandomDna(Letters, 51));
    private static readonly ConcurrentDictionary<string, string> s_reference = new();

    private static string Sha256Hex(string path)
    {
        using var fs = new FileStream(path, FileMode.Open, FileAccess.Read, FileShare.Read, 1 << 20);
        return Convert.ToHexString(SHA256.HashData(fs));
    }

    private static string WriteInput(TempDir dir, string name, string text)
    {
        string path = dir.File(name);
        File.WriteAllBytes(path, Encoding.Latin1.GetBytes(text));
        return path;
    }

    /// <summary>The SHA-256 of the container of the big text with the options that say what it holds: built once, with one thread (the oracle of every test here).</summary>
    private static string Reference(bool psi, bool rmq)
        => s_reference.GetOrAdd($"{psi}-{rmq}", _ =>
        {
            using var dir = new TempDir();
            string input = WriteInput(dir, "in.txt", s_text.Value);
            string target = dir.File("ref.sesa");
            EsaIndexBuilder.Build(IIndexInput.FromTextFile(input), target, new EsaBuildOptions { Threads = 1, Fsync = false, IncludePsi = psi, IncludeRmq = rmq });
            return Sha256Hex(target);
        });

    // ------------------------------------------------------------------ every value, at a size that fills the budget

    [TestCase(1)]
    [TestCase(2)]
    [TestCase(4)]
    [TestCase(5)]
    [TestCase(6)]
    [TestCase(8)]
    [TestCase(16)]
    [TestCase(64)]
    [TestCase(256)]
    [HangLimit(240)]
    public void ATextThatFillsTheBudget_GivesOneContainerWhateverTheThreads_AndThreadsUsedIsWithinThem(int threads)
    {
        using var dir = new TempDir();
        string input = WriteInput(dir, "in.txt", s_text.Value);
        string target = dir.File("x.sesa");
        EsaBuildResult r = EsaIndexBuilder.Build(IIndexInput.FromTextFile(input), target, new EsaBuildOptions { Threads = threads, Fsync = false });
        Assert.That(Sha256Hex(target), Is.EqualTo(Reference(psi: true, rmq: false)), $"{threads} threads: the container is the container of one thread, byte for byte");
        Assert.That(r.ThreadsUsed, Is.InRange(1, threads), "no more workers than the caller asked for");
        Assert.That(r.ThreadsUsed, Is.EqualTo(Math.Min(threads, WorkersAtTheDefaultSizes)), $"the workers are the smaller of the value and what the memory bound allows ({WorkersAtTheDefaultSizes} at the default sizes)");
        // The gate reads RssAnon of a whole process, and the test host also holds what other fixtures keep: the figure is taken from a build in a process of its own.
        if (r.RssAnonPeakMb is not null)
            Assert.That(OwnProcessBuild.RssAnonPeakMb(dir, input, threads, r.ThreadsUsed), Is.LessThanOrEqualTo(320), "A1: the anonymous resident memory of the build stays under 320 MB whatever the thread count");
        Assert.That(File.Exists(target + ".lock") || Directory.Exists(target + ".tmp.d") || File.Exists(target + ".tmp"), Is.False, "nothing of the build is left");
    }

    [Test]
    public void TheDefaultThreads_AreFour_AndFourWorkersRun_AtTheSizeThatFillsTheBudget()
    {
        using var dir = new TempDir();
        string input = WriteInput(dir, "in.txt", s_text.Value);
        string target = dir.File("x.sesa");
        EsaBuildResult r = EsaIndexBuilder.Build(IIndexInput.FromTextFile(input), target, new EsaBuildOptions { Fsync = false });
        Assert.That(new EsaBuildOptions().Threads, Is.EqualTo(4));
        Assert.That(r.ThreadsUsed, Is.EqualTo(4), "the bound of the memory does not touch the default path");
        Assert.That(Sha256Hex(target), Is.EqualTo(Reference(psi: true, rmq: false)));
    }

    // ------------------------------------------------------------------ no internal exception escapes, for any combination of options

    /// <summary>The kinds of input that the public builder reads: a text file, a FASTA file (without a record table, so that its container is the text container) and a stream.</summary>
    private enum Kind
    {
        TextFile,
        Fasta,
        Stream,
    }

    /// <summary>
    /// Every combination of Threads (1, 3, 8, 64: below, inside and above the bound of the memory), Resume, IncludePsi, IncludeRmq and the kind of input (a text file, a FASTA file, a stream) at the size that fills the budget: a build that the options permit gives the container of the
    /// reference, and a combination that the options forbid (RMQ with Resume; a stream with Resume) is refused with an argument exception; no exception of a type that is not public (<c>ArenaBudgetExceededException</c> is internal) escapes <c>EsaIndexBuilder.Build</c>. What was chosen: the four
    /// thread values, all eight combinations of the three flags and the three kinds of input, 4,000,000 letters, Fsync off (the fsync is not under test): 4 x 8 x 3 = 96 combinations, 64 of which build; a case per thread value, about half a minute each.
    /// </summary>
    [TestCase(1)]
    [TestCase(3)]
    [TestCase(8)]
    [TestCase(64)]
    [HangLimit(600)]
    public void NoInternalExceptionEscapes_ForAnyCombinationOfTheOptions_AtASizeThatFillsTheBudget(int threads)
    {
        using var dir = new TempDir();
        string text = WriteInput(dir, "in.txt", s_text.Value);
        string fasta = dir.File("in.fa");
        using (var w = new StreamWriter(fasta, append: false, new UTF8Encoding(false)))
        {
            w.Write(">record\n");
            for (int at = 0; at < s_text.Value.Length; at += 60) w.Write(s_text.Value.AsSpan(at, Math.Min(60, s_text.Value.Length - at)).ToString() + "\n");
        }
        string scratch = dir.Sub("scratch");
        Directory.CreateDirectory(scratch);
        byte[] bytes = Encoding.Latin1.GetBytes(s_text.Value);
        int built = 0, refused = 0;
        foreach (Kind kind in Enum.GetValues<Kind>())
        {
            foreach (bool resume in new[] { false, true })
            {
                foreach (bool psi in new[] { true, false })
                {
                    foreach (bool rmq in new[] { false, true })
                    {
                        string label = $"{kind}, {threads} threads, resume {resume}, psi {psi}, rmq {rmq}";
                        string target = dir.File($"t{built + refused}.sesa");
                        IIndexInput input = kind switch
                        {
                            Kind.TextFile => IIndexInput.FromTextFile(text),
                            Kind.Fasta => IIndexInput.FromFasta(fasta, new FastaOptions { RecordTable = false }),
                            _ => IIndexInput.FromStream(new MemoryStream(bytes)),
                        };
                        var options = new EsaBuildOptions { Threads = threads, Resume = resume, IncludePsi = psi, IncludeRmq = rmq, Fsync = false, ScratchDirectory = scratch };
                        bool allowed = !(rmq && resume) && !(kind == Kind.Stream && resume);
                        EsaBuildResult? r = null;
                        Exception? e = BuilderSupport.Run(() => r = EsaIndexBuilder.Build(input, target, options));
                        if (e is not null)
                        {
                            Type type = e.GetType();
                            Assert.That(type.IsVisible || type.Assembly != typeof(EsaIndexBuilder).Assembly, Is.True, $"{label}: an exception of the internal type {type.FullName} escaped: {e.Message}");
                        }
                        if (!allowed)
                        {
                            Assert.That(e, Is.InstanceOf<ArgumentException>(), $"{label}: a combination that the options forbid is an argument exception ({BuilderSupport.Describe(e)})");
                            refused++;
                            continue;
                        }
                        Assert.That(e, Is.Null, $"{label}: {BuilderSupport.Describe(e)}");
                        Assert.That(r!.ThreadsUsed, Is.InRange(1, threads), label);
                        Assert.That(Sha256Hex(target), Is.EqualTo(Reference(psi, rmq)), $"{label}: the container");
                        File.Delete(target);
                        built++;
                    }
                }
            }
        }
        Assert.That((built, refused), Is.EqualTo((16, 8)), "per thread value: 3 kinds x 8 combinations = 24; forbidden: RMQ with Resume (2 per kind, 6) and a stream with Resume without RMQ (2 more) = 8; the other 16 build");
    }

    // ------------------------------------------------------------------ the range of the value

    [TestCase(0)]
    [TestCase(-1)]
    [TestCase(int.MinValue)]
    public void ThreadsBelowOne_IsTheOnlyRefusal_AnArgumentOutOfRangeException_ByName_AndNothingIsMade(int threads)
    {
        using var c = new ResumeCase(BuilderSupport.Text);
        string before = BuilderSupport.Snapshot(c.OutDir);
        ArgumentOutOfRangeException? e = Assert.Throws<ArgumentOutOfRangeException>(() => EsaIndexBuilder.Build(IIndexInput.FromTextFile(c.Input), c.Target, new EsaBuildOptions { Threads = threads }));
        Assert.That(e!.ParamName, Is.EqualTo("options"));
        Assert.That(e.Message, Does.Contain("EsaBuildOptions.Threads"));
        Assert.That(BuilderSupport.Snapshot(c.OutDir), Is.EqualTo(before));
    }

    [TestCase(257)]
    [TestCase(1000)]
    public void ANumberOfThreadsAboveTheOldLimitOf256_IsAcceptedAndBounded_TheBuilderStartsNoMoreWorkersThanTheMemoryAllows(int threads)
    {
        // S2.12 refused 257 and more (EsaBuildOptions.MaxThreads); the number of threads is a performance parameter and the memory is the invariant
        using var c = new ResumeCase(BuilderSupport.Text);
        EsaBuildResult r = EsaIndexBuilder.Build(IIndexInput.FromTextFile(c.Input), c.Target, new EsaBuildOptions { Threads = threads, Fsync = false });
        Assert.That(BuilderSupport.ReadAll(c.Target), Is.EqualTo(BuilderSupport.Reference(BuilderSupport.Text)));
        Assert.That(r.ThreadsUsed, Is.EqualTo(WorkersAtTheDefaultSizes), "the bound of the memory");
    }

    [Test]
    public void TheOptionsHaveNoMaximumOfThreads()
    {
        Assert.That(typeof(EsaBuildOptions).GetField("MaxThreads"), Is.Null, "the constant of S2.12 is gone: a thread count is an upper bound, not a validated range");
    }

    // ------------------------------------------------------------------ the number of workers is the smaller of the value and the bound, per phase

    [Test]
    public void TheWorkersOfPh1AndOfPh2Ph3_AreTheSmallerOfTheThreadsAndWhatTheArenaCapAllows_AtTheDefaultSizes()
    {
        SaBuildParameters p = SaBuildRules.Resolve(100_000_000, new SaBuildOptions { ScratchDir = "x", Threads = 256 });
        Assert.That((p.DcsWorkers, p.SortWorkers), Is.EqualTo((WorkersAtTheDefaultSizes, WorkersAtTheDefaultSizes)), "256 threads: the bound of the memory");
        foreach (int threads in new[] { 1, 2, 4, 5, 6 })
        {
            SaBuildParameters q = SaBuildRules.Resolve(100_000_000, new SaBuildOptions { ScratchDir = "x", Threads = threads });
            Assert.That((q.DcsWorkers, q.SortWorkers), Is.EqualTo((threads, threads)), $"{threads} threads fit the memory");
        }
        SaBuildParameters seven = SaBuildRules.Resolve(100_000_000, new SaBuildOptions { ScratchDir = "x", Threads = 7 });
        Assert.That((seven.DcsWorkers, seven.SortWorkers), Is.EqualTo((6, 6)), "the seventh worker would exceed the budget");
    }

    [Test]
    public void ThePh4Workers_AreBoundedByTheArenaCapAlready_TwoAtTheDefaultSizes_AndNotRaisedByTheThreads()
    {
        // PH4 (B2) has had its own bound since S2.14 (77 MB per task at the reference geometry, 160 MiB of arena): this package leaves it as it is, and ThreadsUsed reports what it ran
        foreach (int threads in new[] { 1, 2, 4, 64, int.MaxValue })
        {
            LcpChildParameters p = LcpChildRules.Resolve(100_000_000, new LcpChildOptions { ScratchDir = "x", Threads = threads });
            Assert.That(p.LcpWorkers, Is.EqualTo(Math.Min(threads, 2)), $"{threads} threads");
        }
    }

    [Test]
    public void TheBoundOfTheMemory_IsExactlyTheCapOverTheFootprintOfAWorker_ToTheByte_AndNeverBelowOne()
    {
        const long worker = 24L * (1 << 20);
        SaBuildParameters Resolve(long cap, int threads = 256, SaBuildTuning? tuning = null) => SaBuildRules.Resolve(1_000_000, new SaBuildOptions { ScratchDir = "x", Threads = threads, ArenaCapBytes = cap, Tuning = tuning ?? new SaBuildTuning() });
        Assert.That(Resolve(6 * worker).SortWorkers, Is.EqualTo(6), "exactly the cap of six workers: six");
        Assert.That(Resolve((6 * worker) - 1).SortWorkers, Is.EqualTo(5), "a byte short of six: five");
        Assert.That(Resolve(7 * worker).SortWorkers, Is.EqualTo(7), "exactly seven");
        Assert.That(Resolve((7 * worker) - 1).DcsWorkers, Is.EqualTo(6));
        Assert.That(Resolve(0).SortWorkers, Is.EqualTo(1), "never fewer than one worker");
        Assert.That(Resolve(1).DcsWorkers, Is.EqualTo(1));
        Assert.That(Resolve(100 * worker, threads: 3).SortWorkers, Is.EqualTo(3), "the value is an upper bound: a large budget does not raise it");
        // the footprint is 24 bytes per record of a bucket: a smaller bucket lets more workers run
        var small = new SaBuildTuning { BucketCapacity = 1 << 10, DcsBucketCapacity = 1 << 10, DcsSortCapacity = 1 << 10 };
        Assert.That(Resolve(160L << 20, 256, small).SortWorkers, Is.EqualTo(256), "with buckets of 1,024 records the whole value fits");
        // PH1 holds two kinds of bucket buffers one after the other (the sample buckets and the sort of the reduced string): the larger one decides
        var mixed = new SaBuildTuning { DcsBucketCapacity = 1 << 20, DcsSortCapacity = 2 << 20 };
        Assert.That(Resolve(160L << 20, 256, mixed).DcsWorkers, Is.EqualTo(3), "48 MiB per worker: 160 / 48 = 3");
        var other = new SaBuildTuning { DcsBucketCapacity = 2 << 20, DcsSortCapacity = 1 << 20 };
        Assert.That(Resolve(160L << 20, 256, other).DcsWorkers, Is.EqualTo(3));
        Assert.That(Resolve(160L << 20, 256, new SaBuildTuning { BucketCapacity = 2 << 20 }).SortWorkers, Is.EqualTo(3), "PH2 / PH3 hold the leaf buffers of K = BucketCapacity records");
        Assert.That(Resolve(160L << 20, 256, new SaBuildTuning { BucketCapacity = 2 << 20 }).DcsWorkers, Is.EqualTo(6), "and PH1 does not hold them");
    }

    /// <summary>
    /// The phases have their own bounds: the sample buckets of PH1 and the leaf buckets of PH2 / PH3 are sized by tunings of their own, and PH4 has the number of workers of its own. With an arena cap of 200,000 bytes and eight threads, buckets of 4,096 records (98,304 bytes
    /// per worker) hold two workers and buckets of 64 records (1,536 bytes) hold the eight; <c>ThreadsUsed</c> is the largest of the three phases, whichever it is (the default sizes give PH1 and PH2 / PH3 the same bound, so a build at those sizes cannot tell which phase was counted).
    /// </summary>
    [TestCase(4096, 64, 1, 2, 8, 8)]
    [TestCase(64, 4096, 1, 8, 2, 8)]
    [TestCase(4096, 4096, 5, 2, 2, 5)]
    [HangLimit(60)]
    public void ThreadsUsed_IsTheLargestNumberOfWorkersOfAnyPhase_WhichDifferWhenTheirBucketsDo(int dcsBucket, int bucket, int lcpWorkers, int expectedPh1, int expectedPh23, int expectedUsed)
    {
        using var c = new ResumeCase(BuilderSupport.Text);
        SesaBuildOptions o = SesaRun.Tiny(3, 8) with
        {
            ArenaCapBytes = 200_000,
            MeasureRss = false,
            SaTuning = SaTiny.Tuning(3) with { DcsBucketCapacity = dcsBucket, DcsSortCapacity = 64, BucketCapacity = bucket },
            LcpTuning = LcpChildRun.TinyTuning(3) with { LcpWorkers = lcpWorkers, LcpChunk = 100 },
        };
        SesaBuildResult r = SesaBuilder.Build(c.Input, c.Target, o);
        Assert.That((r.Sa.Ph1Workers, r.Sa.Ph23Workers, r.Lcp.Lcp.Workers), Is.EqualTo((expectedPh1, expectedPh23, lcpWorkers)), "the workers that each phase started: the smaller of the threads and its own bound");
        Assert.That(r.ThreadsUsed, Is.EqualTo(expectedUsed), "the largest of them");
        Assert.That(BuilderSupport.ReadAll(c.Target), Is.EqualTo(BuilderSupport.Reference(BuilderSupport.Text)), "and the container is the container of every other thread count");
    }

    [Test]
    [HangLimit(60)]
    public void AResumedBuildThatReusesTheRankFile_CountsNoWorkerOfPh1_ButTheWorkersOfPh2Ph3()
    {
        using var c = new ResumeCase(BuilderSupport.Text);
        SesaBuildOptions Options(Action<string>? trace = null) => SesaRun.Tiny(3, 3) with { Resume = true, MeasureRss = false, SaTrace = trace };
        Assert.Throws<InjectedFailureException>(() => SesaBuilder.Build(c.Input, c.Target, Options(name => { if (name == "ph23") throw new InjectedFailureException(name); })));
        SesaBuildResult r = SesaBuilder.Build(c.Input, c.Target, Options());
        Assert.That(r.Resume!.Skipped, Is.EqualTo(new[] { "packed", "ranks" }), "PH1 left its rank file and PH2 / PH3 did not finish");
        Assert.That((r.Sa.Ph1Workers, r.Sa.Ph23Workers), Is.EqualTo((0, 3)), "the rank file was reused: PH1 started no worker; PH2 / PH3 started the three");
        Assert.That(r.ThreadsUsed, Is.EqualTo(3));
    }

    [Test]
    public void AResumedBuildThatFindsThePhasesThatAreParallelDone_ReportsOneWorker_TheOthersReportWhatTheyStarted()
    {
        using var c = new ResumeCase(BuilderSupport.Text);
        SesaBuildOptions Options(Action<string>? hook = null) => SesaRun.Tiny(3, 3) with { Resume = true, Hook = hook, MeasureRss = false };
        Assert.Throws<InjectedFailureException>(() => SesaBuilder.Build(c.Input, c.Target, Options(name => { if (name == SesaHooks.LcpChildBuilt) throw new InjectedFailureException(name); })));
        SesaBuildResult resumed = SesaBuilder.Build(c.Input, c.Target, Options());
        Assert.That(resumed.Resume!.Skipped, Is.EqualTo(new[] { "packed", "sa", "lcp" }));
        Assert.That(resumed.ThreadsUsed, Is.EqualTo(1), "PH1 to PH5 were not run again: the workers that ran are the calling thread's alone");
        Assert.That(EsaIndexBuilder.ToResult(resumed).ThreadsUsed, Is.EqualTo(1));
        File.Delete(c.Target);
        SesaBuildResult fresh = SesaBuilder.Build(c.Input, c.Target, Options());
        Assert.That(fresh.ThreadsUsed, Is.EqualTo(3), "a build that ran its sorts with three workers");
        Assert.That(EsaIndexBuilder.ToResult(fresh).ThreadsUsed, Is.EqualTo(3));
    }
}
