using SuffixTree.Esa.External;
using SuffixTree.Esa.Tests.External;
using SuffixTree.Esa.Tests.TestSupport;

namespace SuffixTree.Esa.Tests.Builder;

/// <summary>The validation at the entry of <see cref="EsaIndexBuilder.Build"/> (work package S2.12, item 7): one case per rule, each with the name of the parameter, each leaving no file, none of them touching the target directory.</summary>
[TestFixture]
public sealed class BuildOptionsValidationTests
{
    private static readonly string s_text = BuilderSupport.Text;

    /// <summary>The public call, or the same call with the seam of the tests when there is one.</summary>
    private static EsaBuildResult Call(EsaBuildSeam? seam, IIndexInput input, string target, EsaBuildOptions? options = null)
        => seam is null ? EsaIndexBuilder.Build(input, target, options) : EsaIndexBuilder.BuildWith(input, target, options, null, seam, CancellationToken.None);

    /// <summary>
    /// A refusal: the exception, the name of the parameter, a word of the message that names what the caller has to change (the public names, not those of the internal builder), nothing made; and the facade refuses it ITSELF: the internal builder, which has
    /// rules of its own for some of these cases, is never reached (a rule that only the second line enforced would let a build begin and end in an exception of another kind or at another time).
    /// </summary>
    private static void AssertRefused<T>(ResumeCase c, Func<EsaBuildSeam?, EsaBuildResult> build, string? parameter, string label, string? message = null)
        where T : Exception
    {
        string before = BuilderSupport.Snapshot(c.OutDir);
        T? e = Assert.Throws<T>(() => build(null), label);
        if (parameter is not null) Assert.That((e as ArgumentException)?.ParamName, Is.EqualTo(parameter), $"{label}: the parameter name ({e?.Message})");
        if (message is not null) Assert.That(e!.Message, Does.Contain(message), $"{label}: the message names what to change");
        Assert.That(BuilderSupport.Snapshot(c.OutDir), Is.EqualTo(before), $"{label}: nothing was created, deleted or written");
        Assert.That(File.Exists(c.Lock), Is.False, $"{label}: no lock file");
        bool reached = false;
        var seam = new EsaBuildSeam { Experiment = o => { reached = true; return o; } };
        Assert.Throws<T>(() => build(seam), label);
        Assert.That(reached, Is.False, $"{label}: the facade refused it itself (the internal builder was not reached)");
        Assert.That(BuilderSupport.Snapshot(c.OutDir), Is.EqualTo(before), $"{label}: nothing was made by the second call either");
    }

    [Test]
    public void TheDefaultsAreTheDocumentedOnes()
    {
        var o = new EsaBuildOptions();
        Assert.That((o.Threads, o.Resume, o.Fsync, o.ScratchDirectory, o.IncludePsi, o.IncludeRmq, o.ChildCodec), Is.EqualTo((4, false, true, (string?)null, true, false, (EsaChildCodec?)null)));
        Assert.That(EsaBuildOptions.MaxThreads, Is.EqualTo(256));
        Assert.That(new EsaBuildOptions { Threads = 7 } with { Threads = 9 }, Is.EqualTo(new EsaBuildOptions { Threads = 9 }), "an immutable record: with-expressions make the changed copy");
    }

    [Test]
    public void ANullInput_AndANullTarget_AreArgumentNullExceptions_ByName()
    {
        using var c = new ResumeCase(s_text);
        AssertRefused<ArgumentNullException>(c, seam => Call(seam, null!, c.Target), "input", "null input");
        AssertRefused<ArgumentNullException>(c, seam => Call(seam, IIndexInput.FromTextFile(c.Input), null!), "target", "null target");
    }

    [TestCase("")]
    [TestCase("   ")]
    [TestCase("bad\0name.sesa")]
    public void AnEmptyOrUnusableTargetPath_IsAnArgumentException_ByName(string target)
    {
        using var c = new ResumeCase(s_text);
        AssertRefused<ArgumentException>(c, seam => Call(seam, IIndexInput.FromTextFile(c.Input), target), "target", $"target '{target}'", target.Contains('\0') ? "null character" : "empty");
    }

    [Test]
    public void ATargetThatIsADirectory_OrEndsInASeparator_IsRefused_BeforeTheBuildRuns()
    {
        using var c = new ResumeCase(s_text);
        string dir = Path.Combine(c.OutDir, "folder");
        Directory.CreateDirectory(dir);
        File.WriteAllText(Path.Combine(dir, "keep.txt"), "x");
        AssertRefused<ArgumentException>(c, seam => Call(seam, IIndexInput.FromTextFile(c.Input), dir), "target", "an existing directory");
        AssertRefused<ArgumentException>(c, seam => Call(seam, IIndexInput.FromTextFile(c.Input), Path.Combine(c.OutDir, "new") + Path.DirectorySeparatorChar), "target", "a path that ends in a separator", "directory separator");
    }

    [Test]
    public void ATargetWhoseDirectoryDoesNotExist_IsAnArgumentException_AndNoDirectoryIsMade()
    {
        using var c = new ResumeCase(s_text);
        string missing = Path.Combine(c.OutDir, "no-such-dir", "x.sesa");
        AssertRefused<ArgumentException>(c, seam => Call(seam, IIndexInput.FromTextFile(c.Input), missing), "target", "a missing directory");
        Assert.That(Directory.Exists(Path.Combine(c.OutDir, "no-such-dir")), Is.False);
    }

    [Test]
    public void ATargetEqualToTheInputFile_OrToItsTemporaryNames_IsAnArgumentException_AndTheInputIsNotTouched()
    {
        using var c = new ResumeCase(s_text);
        byte[] before = File.ReadAllBytes(c.Input);
        AssertRefused<ArgumentException>(c, seam => Call(seam, IIndexInput.FromTextFile(c.Input), c.Input), "target", "text file as its own target");
        string dotted = Path.Combine(c.OutDir, "..", Path.GetFileName(c.OutDir), "..", Path.GetFileName(c.Input));
        AssertRefused<ArgumentException>(c, seam => Call(seam, IIndexInput.FromTextFile(c.Input), dotted), "target", "the same file by another spelling");
        string fa = Path.Combine(c.OutDir, "g.fa");
        File.WriteAllText(fa, ">a\nACGT\n");
        AssertRefused<ArgumentException>(c, seam => Call(seam, IIndexInput.FromFasta(fa), fa), "target", "FASTA file as its own target");
        string asTmp = c.Target + ".tmp";
        File.WriteAllText(asTmp, "ACGTACGT");
        AssertRefused<ArgumentException>(c, seam => Call(seam, IIndexInput.FromTextFile(asTmp), c.Target), "target", "the input is the temporary file of the target");
        Assert.That(File.ReadAllText(asTmp), Is.EqualTo("ACGTACGT"));
        Assert.That(File.ReadAllBytes(c.Input), Is.EqualTo(before));
    }

    [TestCase(0)]
    [TestCase(-1)]
    [TestCase(257)]
    [TestCase(int.MaxValue)]
    public void ThreadsOutOfRange_IsAnArgumentOutOfRangeException_ByName(int threads)
    {
        using var c = new ResumeCase(s_text);
        AssertRefused<ArgumentOutOfRangeException>(c, seam => Call(seam, IIndexInput.FromTextFile(c.Input), c.Target, new EsaBuildOptions { Threads = threads }), "options", $"Threads {threads}");
    }

    [TestCase(1)]
    [TestCase(256)]
    public void TheLimitsOfThreads_AreAccepted(int threads)
    {
        using var c = new ResumeCase(s_text);
        EsaBuildResult r = EsaIndexBuilder.Build(IIndexInput.FromTextFile(c.Input), c.Target, new EsaBuildOptions { Threads = threads, Fsync = false });
        Assert.That(r.TextLength, Is.EqualTo(s_text.Length));
        Assert.That(BuilderSupport.ReadAll(c.Target), Is.EqualTo(BuilderSupport.Reference(s_text)));
    }

    [TestCase(2)]
    [TestCase(-1)]
    [TestCase(99)]
    public void AnUnknownChildCodec_IsAnArgumentOutOfRangeException_ByName(int codec)
    {
        using var c = new ResumeCase(s_text);
        AssertRefused<ArgumentOutOfRangeException>(c, seam => Call(seam, IIndexInput.FromTextFile(c.Input), c.Target, new EsaBuildOptions { ChildCodec = (EsaChildCodec)codec }), "options", $"codec {codec}");
    }

    [Test]
    public void AScratchDirectoryThatIsMissing_IsAFile_OrCannotBeWrittenTo_IsAnArgumentException_ByName()
    {
        using var c = new ResumeCase(s_text);
        AssertRefused<ArgumentException>(c, seam => Call(seam, IIndexInput.FromTextFile(c.Input), c.Target, new EsaBuildOptions { ScratchDirectory = Path.Combine(c.OutDir, "no-such-scratch") }), "options", "missing scratch directory", "does not exist");
        Assert.That(Directory.Exists(Path.Combine(c.OutDir, "no-such-scratch")), Is.False, "the scratch directory is not made for the caller");
        AssertRefused<ArgumentException>(c, seam => Call(seam, IIndexInput.FromTextFile(c.Input), c.Target, new EsaBuildOptions { ScratchDirectory = c.Input }), "options", "a file as scratch directory", "is a file");
        AssertRefused<ArgumentException>(c, seam => Call(seam, IIndexInput.FromTextFile(c.Input), c.Target, new EsaBuildOptions { ScratchDirectory = "" }), "options", "an empty scratch directory");
        if (OperatingSystem.IsLinux() && Directory.Exists("/proc/self"))
        {
            // a directory that exists and cannot be written to by anyone, root included
            AssertRefused<ArgumentException>(c, seam => Call(seam, IIndexInput.FromTextFile(c.Input), c.Target, new EsaBuildOptions { ScratchDirectory = "/proc/self" }), "options", "a scratch directory that cannot be written to", "cannot be written to");
        }
    }

    [Test]
    public void TheCombinationsThatTheBuilderRefuses_AreArgumentExceptions_ByName_BeforeAnyFileIsMade()
    {
        using var c = new ResumeCase(s_text);
        AssertRefused<ArgumentException>(c, seam => Call(seam, IIndexInput.FromTextFile(c.Input), c.Target, new EsaBuildOptions { IncludeRmq = true, Resume = true }), "options", "RMQ with Resume", "EsaBuildOptions.IncludeRmq");
        string work = Directory.CreateTempSubdirectory("esa-work-").FullName;
        try
        {
            using var stream = new MemoryStream(System.Text.Encoding.Latin1.GetBytes(s_text));
            AssertRefused<ArgumentException>(c, seam => Call(seam, IIndexInput.FromStream(stream), c.Target, new EsaBuildOptions { ScratchDirectory = work, Resume = true }), "options", "a stream with Resume", "EsaBuildOptions.Resume");
            AssertRefused<ArgumentException>(c, seam => Call(seam, IIndexInput.FromStream(stream), c.Target), "options", "a stream without a scratch directory", "EsaBuildOptions.ScratchDirectory");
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
            AssertRefused<NotSupportedException>(c, seam => Call(seam, IIndexInput.FromTextFile(sparse), c.Target), null, "above the limit");
            NotSupportedException? e = Assert.Throws<NotSupportedException>(() => EsaIndexBuilder.Build(IIndexInput.FromTextFile(sparse), c.Target));
            Assert.That(e!.Message, Does.Contain("MaxContainer4 = 4294967292"), "the message names the limit");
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
        AssertRefused<FileNotFoundException>(c, seam => Call(seam, IIndexInput.FromTextFile(Path.Combine(c.OutDir, "nothing.txt")), c.Target), null, "missing text file");
        AssertRefused<FileNotFoundException>(c, seam => Call(seam, IIndexInput.FromFasta(Path.Combine(c.OutDir, "nothing.fa")), c.Target), null, "missing FASTA file");
    }

    [Test]
    public void AnInputThatNoFactoryMade_IsAnArgumentException_ByName()
    {
        using var c = new ResumeCase(s_text);
        AssertRefused<ArgumentException>(c, seam => Call(seam, new ForeignInput(), c.Target), "input", "a foreign IIndexInput");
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
