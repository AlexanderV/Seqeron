using SuffixTree.Esa.External;
using SuffixTree.Esa.Tests.External;
using SuffixTree.Esa.Tests.TestSupport;

namespace SuffixTree.Esa.Tests.Builder;

/// <summary>The validation at the entry of <see cref="EsaIndexBuilder.Build"/> (work package S2.12, item 7): one case per rule, each with the name of the parameter, each leaving no file, none of them touching the target directory.</summary>
[TestFixture]
public sealed class BuildOptionsValidationTests
{
    private static readonly string s_text = BuilderSupport.Text;

    /// <summary>
    /// A refusal: the exception, the name of the parameter, a word of the message that names what the caller has to change (the public names, not those of the internal builder, whose rules for some of these cases are the same type of exception: a rule that only the second line
    /// enforced would let a build begin and end in an exception of another kind, another parameter or another message, and the check of the parameter name and of the message is what tells them apart), nothing made. The first version of the package also handed the internal builder
    /// a seam that failed the test if it was reached; the seam is gone with the other test hooks of production code, and what is pinned less sharply is a rule of the facade whose refusal by the internal builder has the same type, the same parameter name and the same word.
    /// </summary>
    private static void AssertRefused<T>(ResumeCase c, Func<EsaBuildResult> build, string? parameter, string label, string? message = null)
        where T : Exception
    {
        string before = BuilderSupport.Snapshot(c.OutDir);
        T? e = Assert.Throws<T>(() => build(), label);
        if (parameter is not null) Assert.That((e as ArgumentException)?.ParamName, Is.EqualTo(parameter), $"{label}: the parameter name ({e?.Message})");
        if (message is not null) Assert.That(e!.Message, Does.Contain(message), $"{label}: the message names what to change");
        Assert.That(BuilderSupport.Snapshot(c.OutDir), Is.EqualTo(before), $"{label}: nothing was created, deleted or written");
        Assert.That(File.Exists(c.Lock), Is.False, $"{label}: no lock file");
    }

    [Test]
    public void TheDefaultsAreTheDocumentedOnes()
    {
        var o = new EsaBuildOptions();
        Assert.That((o.Threads, o.Resume, o.Fsync, o.ScratchDirectory, o.IncludePsi, o.IncludeRmq, o.ChildCodec), Is.EqualTo((4, false, true, (string?)null, true, false, (EsaChildCodec?)null)));
        Assert.That(new EsaBuildOptions { Threads = 7 } with { Threads = 9 }, Is.EqualTo(new EsaBuildOptions { Threads = 9 }), "an immutable record: with-expressions make the changed copy");
    }

    [Test]
    public void ANullInput_AndANullTarget_AreArgumentNullExceptions_ByName()
    {
        using var c = new ResumeCase(s_text);
        AssertRefused<ArgumentNullException>(c, () => EsaIndexBuilder.Build(null!, c.Target), "input", "null input");
        AssertRefused<ArgumentNullException>(c, () => EsaIndexBuilder.Build(IIndexInput.FromTextFile(c.Input), null!), "target", "null target");
    }

    [TestCase("")]
    [TestCase("   ")]
    [TestCase("bad\0name.sesa")]
    public void AnEmptyOrUnusableTargetPath_IsAnArgumentException_ByName(string target)
    {
        using var c = new ResumeCase(s_text);
        AssertRefused<ArgumentException>(c, () => EsaIndexBuilder.Build(IIndexInput.FromTextFile(c.Input), target), "target", $"target '{target}'", target.Contains('\0') ? "null character" : "empty");
    }

    [Test]
    public void ATargetThatIsADirectory_OrEndsInASeparator_IsRefused_BeforeTheBuildRuns()
    {
        using var c = new ResumeCase(s_text);
        string dir = Path.Combine(c.OutDir, "folder");
        Directory.CreateDirectory(dir);
        File.WriteAllText(Path.Combine(dir, "keep.txt"), "x");
        AssertRefused<ArgumentException>(c, () => EsaIndexBuilder.Build(IIndexInput.FromTextFile(c.Input), dir), "target", "an existing directory");
        AssertRefused<ArgumentException>(c, () => EsaIndexBuilder.Build(IIndexInput.FromTextFile(c.Input), Path.Combine(c.OutDir, "new") + Path.DirectorySeparatorChar), "target", "a path that ends in a separator", "directory separator");
    }

    [Test]
    public void ATargetWhoseDirectoryDoesNotExist_IsAnArgumentException_AndNoDirectoryIsMade()
    {
        using var c = new ResumeCase(s_text);
        string missing = Path.Combine(c.OutDir, "no-such-dir", "x.sesa");
        AssertRefused<ArgumentException>(c, () => EsaIndexBuilder.Build(IIndexInput.FromTextFile(c.Input), missing), "target", "a missing directory");
        Assert.That(Directory.Exists(Path.Combine(c.OutDir, "no-such-dir")), Is.False);
    }

    [Test]
    public void ATargetEqualToTheInputFile_OrToItsTemporaryNames_IsAnArgumentException_AndTheInputIsNotTouched()
    {
        using var c = new ResumeCase(s_text);
        byte[] before = File.ReadAllBytes(c.Input);
        AssertRefused<ArgumentException>(c, () => EsaIndexBuilder.Build(IIndexInput.FromTextFile(c.Input), c.Input), "target", "text file as its own target");
        string dotted = Path.Combine(c.OutDir, "..", Path.GetFileName(c.OutDir), "..", Path.GetFileName(c.Input));
        AssertRefused<ArgumentException>(c, () => EsaIndexBuilder.Build(IIndexInput.FromTextFile(c.Input), dotted), "target", "the same file by another spelling");
        string fa = Path.Combine(c.OutDir, "g.fa");
        File.WriteAllText(fa, ">a\nACGT\n");
        AssertRefused<ArgumentException>(c, () => EsaIndexBuilder.Build(IIndexInput.FromFasta(fa), fa), "target", "FASTA file as its own target");
        string asTmp = c.Target + ".tmp";
        File.WriteAllText(asTmp, "ACGTACGT");
        AssertRefused<ArgumentException>(c, () => EsaIndexBuilder.Build(IIndexInput.FromTextFile(asTmp), c.Target), "target", "the input is the temporary file of the target");
        Assert.That(File.ReadAllText(asTmp), Is.EqualTo("ACGTACGT"));
        Assert.That(File.ReadAllBytes(c.Input), Is.EqualTo(before));
    }

    // work package S2.12b, item 2: S2.12 refused 257 and int.MaxValue (EsaBuildOptions.MaxThreads = 256). A thread count is an upper bound under the memory bound of the build and the only value that cannot be used is one below 1: 257 and int.MaxValue are accepted now (BuildThreadsTests)
    [TestCase(0)]
    [TestCase(-1)]
    [TestCase(int.MinValue)]
    public void ThreadsOutOfRange_IsAnArgumentOutOfRangeException_ByName(int threads)
    {
        using var c = new ResumeCase(s_text);
        AssertRefused<ArgumentOutOfRangeException>(c, () => EsaIndexBuilder.Build(IIndexInput.FromTextFile(c.Input), c.Target, new EsaBuildOptions { Threads = threads }), "options", $"Threads {threads}", "EsaBuildOptions.Threads");
    }

    // S2.12b: 256 was the largest value that S2.12 accepted; there is no largest value now, and the builder uses fewer workers than asked when the memory bound allows fewer (EsaBuildResult.ThreadsUsed)
    [TestCase(1)]
    [TestCase(256)]
    [TestCase(257)]
    public void TheLimitsOfThreads_AreAccepted(int threads)
    {
        using var c = new ResumeCase(s_text);
        EsaBuildResult r = EsaIndexBuilder.Build(IIndexInput.FromTextFile(c.Input), c.Target, new EsaBuildOptions { Threads = threads, Fsync = false });
        Assert.That(r.TextLength, Is.EqualTo(s_text.Length));
        Assert.That(BuilderSupport.ReadAll(c.Target), Is.EqualTo(BuilderSupport.Reference(s_text)));
    }

    [Test]
    public void AThreadCountOfIntMaxValue_PassesTheValidation_ItIsAnUpperBoundAndNotARange()
    {
        // proved without a build (a mutant that does not bound the workers would start two billion threads): the arguments are validated first, then the token is looked at; a token that is cancelled says that the value passed
        using var c = new ResumeCase(s_text);
        using var cts = new CancellationTokenSource();
        cts.Cancel();
        string before = BuilderSupport.Snapshot(c.OutDir);
        Assert.Throws<OperationCanceledException>(() => EsaIndexBuilder.Build(IIndexInput.FromTextFile(c.Input), c.Target, new EsaBuildOptions { Threads = int.MaxValue }, null, cts.Token));
        Assert.That(BuilderSupport.Snapshot(c.OutDir), Is.EqualTo(before));
    }

    [TestCase(2)]
    [TestCase(-1)]
    [TestCase(99)]
    public void AnUnknownChildCodec_IsAnArgumentOutOfRangeException_ByName(int codec)
    {
        using var c = new ResumeCase(s_text);
        AssertRefused<ArgumentOutOfRangeException>(c, () => EsaIndexBuilder.Build(IIndexInput.FromTextFile(c.Input), c.Target, new EsaBuildOptions { ChildCodec = (EsaChildCodec)codec }), "options", $"codec {codec}", "EsaBuildOptions.ChildCodec");
    }

    [Test]
    public void AScratchDirectoryThatIsMissing_IsAFile_OrCannotBeWrittenTo_IsAnArgumentException_ByName()
    {
        using var c = new ResumeCase(s_text);
        AssertRefused<ArgumentException>(c, () => EsaIndexBuilder.Build(IIndexInput.FromTextFile(c.Input), c.Target, new EsaBuildOptions { ScratchDirectory = Path.Combine(c.OutDir, "no-such-scratch") }), "options", "missing scratch directory", "does not exist");
        Assert.That(Directory.Exists(Path.Combine(c.OutDir, "no-such-scratch")), Is.False, "the scratch directory is not made for the caller");
        AssertRefused<ArgumentException>(c, () => EsaIndexBuilder.Build(IIndexInput.FromTextFile(c.Input), c.Target, new EsaBuildOptions { ScratchDirectory = c.Input }), "options", "a file as scratch directory", "is a file");
        AssertRefused<ArgumentException>(c, () => EsaIndexBuilder.Build(IIndexInput.FromTextFile(c.Input), c.Target, new EsaBuildOptions { ScratchDirectory = "" }), "options", "an empty scratch directory");
        if (OperatingSystem.IsLinux() && Directory.Exists("/proc/self"))
        {
            // a directory that exists and cannot be written to by anyone, root included
            AssertRefused<ArgumentException>(c, () => EsaIndexBuilder.Build(IIndexInput.FromTextFile(c.Input), c.Target, new EsaBuildOptions { ScratchDirectory = "/proc/self" }), "options", "a scratch directory that cannot be written to", "cannot be written to");
        }
    }

    [Test]
    public void TheCombinationsThatTheBuilderRefuses_AreArgumentExceptions_ByName_BeforeAnyFileIsMade()
    {
        using var c = new ResumeCase(s_text);
        AssertRefused<ArgumentException>(c, () => EsaIndexBuilder.Build(IIndexInput.FromTextFile(c.Input), c.Target, new EsaBuildOptions { IncludeRmq = true, Resume = true }), "options", "RMQ with Resume", "EsaBuildOptions.IncludeRmq");
        string work = Directory.CreateTempSubdirectory("esa-work-").FullName;
        try
        {
            using var stream = new MemoryStream(System.Text.Encoding.Latin1.GetBytes(s_text));
            AssertRefused<ArgumentException>(c, () => EsaIndexBuilder.Build(IIndexInput.FromStream(stream), c.Target, new EsaBuildOptions { ScratchDirectory = work, Resume = true }), "options", "a stream with Resume", "EsaBuildOptions.Resume");
            AssertRefused<ArgumentException>(c, () => EsaIndexBuilder.Build(IIndexInput.FromStream(stream), c.Target), "options", "a stream without a scratch directory", "EsaBuildOptions.ScratchDirectory");
            Assert.That(stream.Position, Is.Zero, "the stream was not read");
            Assert.That(Directory.GetFileSystemEntries(work), Is.Empty);
        }
        finally
        {
            Directory.Delete(work, true);
        }
    }

    [Test]
    public void ATextFileAboveTheDesignLimit_IsRefused_WithAMessageThatNamesTheLimit_BeforeAnyFileIsMade()
    {
        using var c = new ResumeCase(s_text);
        string sparse = Path.Combine(c.OutDir, "..", "huge-" + Guid.NewGuid().ToString("N") + ".txt");
        try
        {
            using (var fs = new FileStream(sparse, FileMode.Create)) fs.SetLength(PackedTextFormat.MaxSymbols + 1);
            AssertRefused<NotSupportedException>(c, () => EsaIndexBuilder.Build(IIndexInput.FromTextFile(sparse), c.Target), null, "above the limit");
            NotSupportedException? e = Assert.Throws<NotSupportedException>(() => EsaIndexBuilder.Build(IIndexInput.FromTextFile(sparse), c.Target));
            Assert.That(e!.Message, Does.Contain("MaxContainer4 = 4294967292"), "the message names the limit");
            // the facade judges the size of a text file BEFORE the lock is tried (the internal builder would take the lock first and fail on the file later, with the same exception): a build that another build holds the lock of still gets the refusal of the size
            using SesaBuildLock held = SesaBuildLock.Acquire(c.Lock, c.Target);
            Assert.Throws<NotSupportedException>(() => EsaIndexBuilder.Build(IIndexInput.FromTextFile(sparse), c.Target), "refused for its size, not for the lock");
        }
        finally
        {
            File.Delete(sparse);
        }
    }

    [Test]
    public void AMissingInputFile_IsAFileNotFoundException_BeforeAnyFileIsMade()
    {
        using var c = new ResumeCase(s_text);
        // the message is the facade's ("does not exist"): the internal builder also fails on the file, but only after it has taken the lock, with the message of the operating system
        AssertRefused<FileNotFoundException>(c, () => EsaIndexBuilder.Build(IIndexInput.FromTextFile(Path.Combine(c.OutDir, "nothing.txt")), c.Target), null, "missing text file", "does not exist");
        AssertRefused<FileNotFoundException>(c, () => EsaIndexBuilder.Build(IIndexInput.FromFasta(Path.Combine(c.OutDir, "nothing.fa")), c.Target), null, "missing FASTA file", "does not exist");
    }

    [Test]
    public void AnInputThatNoFactoryMade_IsAnArgumentException_ByName()
    {
        using var c = new ResumeCase(s_text);
        AssertRefused<ArgumentException>(c, () => EsaIndexBuilder.Build(new ForeignInput(), c.Target), "input", "a foreign IIndexInput");
    }

    [Test]
    public void ABuildThatIsRefused_LeavesAnExistingContainerAtTheTargetAlone()
    {
        using var c = new ResumeCase(s_text);
        File.WriteAllText(c.Target, "OLD CONTENT");
        Assert.Throws<ArgumentOutOfRangeException>(() => EsaIndexBuilder.Build(IIndexInput.FromTextFile(c.Input), c.Target, new EsaBuildOptions { Threads = 0 }));
        Assert.That(File.ReadAllText(c.Target), Is.EqualTo("OLD CONTENT"));
        Assert.That(BuilderSupport.Names(c.OutDir), Is.EqualTo(new[] { Path.GetFileName(c.Target) }));
    }

    private sealed class ForeignInput : IIndexInput
    {
        public string Description => "a foreign input";
    }
}
