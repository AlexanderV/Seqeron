using System.Text;
using SuffixTree.Esa.External;
using SuffixTree.Esa.Tests.External;
using SuffixTree.Esa.Tests.TestSupport;

namespace SuffixTree.Esa.Tests.Builder;

/// <summary>
/// Pins for single-site mutants of the orchestrator's verification of S2.12 that the tests of the package did not kill (each test below is red against its mutant and green on the code): the look at the token in each of the two passes over an input
/// in memory (the tests of the cancellation had no input in memory), the seconds of the RMQ pyramid in the result, and a target whose lock file or temporary file is the input file itself.
/// </summary>
[TestFixture]
public sealed class BuildVerificationPinsTests
{
    private static readonly string s_text = BuilderSupport.Text;

    [TestCase(EsaBuildPhase.Scan)]
    [TestCase(EsaBuildPhase.Pack)]
    [HangLimit(60)]
    public void AnInputInMemory_HonoursARequestMadeInsideAPass_AtTheNextBlock_InBothPasses(EsaBuildPhase pass)
    {
        using var c = new ResumeCase(s_text);
        using var cts = new CancellationTokenSource();
        int inPass = 0, afterRequest = 0;
        bool requested = false;
        var progress = new RecordingProgress(r =>
        {
            if (r.Phase != pass || r.Fraction <= 0 || r.Fraction >= 1) return;
            if (requested)
            {
                afterRequest++;
                return;
            }
            if (++inPass == 3)
            {
                requested = true;
                cts.Cancel();
            }
        });
        OperationCanceledException? e = Assert.Throws<OperationCanceledException>(() => MappedBuild.Run(IIndexInput.FromMemory(Encoding.Latin1.GetBytes(s_text)), c.Target, BuilderSupport.Quick(), progress, cts.Token, o => o with { TextBlockSymbols = 64 }, progressInterval: TimeSpan.Zero));
        Assert.That(e!.CancellationToken, Is.EqualTo(cts.Token));
        Assert.That(requested, Is.True, $"the request was made inside the pass {pass}");
        Assert.That(afterRequest, Is.Zero, "no block of the pass was begun after the request: the next block looks at the token before it reports");
        BuilderSupport.AssertNothingLeft("after the cancel", c);
    }

    [TestCase(true)]
    [TestCase(false)]
    [HangLimit(60)]
    public void TheSecondsOfThePyramidOfTheRmq_AreInTheResult_OnlyWhenTheContainerHasOne(bool rmq)
    {
        using var c = new ResumeCase(s_text);
        EsaBuildResult r = EsaIndexBuilder.Build(IIndexInput.FromTextFile(c.Input), c.Target, BuilderSupport.Quick(o => o with { IncludeRmq = rmq }));
        Assert.That(r.IncludesRmq, Is.EqualTo(rmq));
        if (rmq) Assert.That(r.Seconds.Rmq, Is.GreaterThan(0).And.LessThanOrEqualTo(r.Seconds.Total), "the pyramid took time that the result reports");
        else Assert.That(r.Seconds.Rmq, Is.Zero, "no pyramid, no seconds");
    }

    [TestCase(".lock")]
    [TestCase(".tmp")]
    [HangLimit(60)]
    public void ATargetWhoseLockFileOrTemporaryFileIsTheInput_IsRefusedByName_AndTheInputIsLeftAlone(string suffix)
    {
        using var dir = new TempDir();
        string target = dir.File("x.sesa");
        string input = target + suffix;
        File.WriteAllText(input, s_text);
        string before = BuilderSupport.Snapshot(dir.Path);
        ArgumentException? e = Assert.Throws<ArgumentException>(() => EsaIndexBuilder.Build(IIndexInput.FromTextFile(input), target, BuilderSupport.Quick()));
        Assert.That(e!.ParamName, Is.EqualTo("target"));
        Assert.That(BuilderSupport.Snapshot(dir.Path), Is.EqualTo(before), "nothing was made, nothing was deleted: the input is the file that the build would have used as its lock or its temporary file");
        Assert.That(File.ReadAllText(input), Is.EqualTo(s_text));
    }

    [Test]
    [HangLimit(60)]
    public void ALockThatAnotherBuildHolds_IsRefusedWithTheExceptionOfTheOpenAsTheInnerOne_AndNamesTheTargetAndTheLock()
    {
        // S2.12c, the orchestrator's verification (a mutant of the refusal that drops its inner exception survived the package): the ordinary refusal keeps the exception of the open, as the refusal of an open that failed again and again does
        using var dir = new TempDir();
        string lockPath = dir.File("x.sesa.lock");
        using SesaBuildLock held = SesaBuildLock.Acquire(lockPath, "/some/where/x.sesa");
        IOException? e = Assert.Throws<IOException>(() => SesaBuildLock.Acquire(lockPath, "/some/where/x.sesa"));
        Assert.That(e!.Message, Does.Contain("another build holds the lock").And.Contain(lockPath).And.Contain("/some/where/x.sesa"));
        Assert.That(e.InnerException, Is.InstanceOf<IOException>(), "the exception of the open is kept");
        Assert.That(File.Exists(lockPath), Is.True, "the refused build removed nothing: the holder still has its lock");
    }
}
