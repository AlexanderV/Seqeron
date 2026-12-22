using System.Security.Cryptography;
using System.Text;
using SuffixTree.Esa.External;
using SuffixTree.Esa.Tests.External;

namespace SuffixTree.Esa.Tests.Ingest;

/// <summary>
/// Work package S2.17: a resumable build of a FASTA file with <see cref="SesaBuildOptions.RefuseOtherInput"/>. The state of the build that was interrupted is bound to the FASTA file (its size and the SHA-256 of the bytes that pass 1 read) and to the options of the ingest; a
/// state that is intact and is not of this file with these options makes the build throw <see cref="SesaResumeRefusedException"/> before anything is touched (the temporary container and the scratch are byte for byte as they were) and a state that is of this file is resumed.
/// What the tests of S2.11 (<see cref="IngestResumeTests"/>) pin for the library without the option stays: a changed input starts clean there. A damaged state is handled as the text path handles it, with the option and without.
/// </summary>
[TestFixture]
public sealed class IngestStrictResumeTests
{
    private sealed class Case : IDisposable
    {
        private readonly TempDir _dir = new();

        internal Case(byte[]? fasta = null)
        {
            Input = _dir.File("in.fa");
            File.WriteAllBytes(Input, fasta ?? Doc(1));
            OutDir = _dir.Sub("out");
            Work = _dir.Sub("work");
            Directory.CreateDirectory(OutDir);
            Directory.CreateDirectory(Work);
            Target = Path.Combine(OutDir, "x.sesa");
        }

        internal string Input { get; }

        internal string OutDir { get; }

        internal string Work { get; }

        internal string Target { get; }

        internal string State => Path.Combine(Work, "x.sesa.tmp.d", "state.json");

        public void Dispose() => _dir.Dispose();
    }

    private static string Seq(int seed, int length)
    {
        var rng = new Random(seed);
        return string.Concat(Enumerable.Range(0, length).Select(_ => "ACGT"[rng.Next(4)]));
    }

    private static string Wrap(string s, int width, string eol) => string.Concat(Enumerable.Range(0, (s.Length + width - 1) / width).Select(i => string.Concat(s.AsSpan(i * width, Math.Min(width, s.Length - (i * width))), eol)));

    /// <summary>Three records (CRLF at width 70; LF, lower case, width 60; LF at width 80) of 900, 700 and 500 letters; the same sizes for every seed.</summary>
    private static byte[] Doc(int seed) => Encoding.UTF8.GetBytes(">rec one\r\n" + Wrap(Seq(seed, 900), 70, "\r\n") + ">rec two\n" + Wrap(Seq(seed + 100, 700).ToLowerInvariant(), 60, "\n") + ">rec three\n" + Wrap(Seq(seed + 200, 500), 80, "\n"));

    private static SesaBuildOptions Opts(string work, bool strict, Action<string>? hook = null, bool resume = true) => SesaRun.Tiny(3, 2) with { Resume = resume, RefuseOtherInput = strict, WorkDirectory = work, MeasureRss = false, Hook = hook };

    private static Action<string> FailAt(string point) => p =>
    {
        if (p == point) throw new InjectedFailureException(p);
    };

    private static byte[] Reference(byte[] fasta, FastaOptions options)
    {
        using var c = new Case(fasta);
        SesaBuilder.Build(IIndexInput.FromFasta(c.Input, options), c.Target, Opts(c.Work, false, resume: false));
        return IngestBuild.ReadAll(c.Target);
    }

    /// <summary>Every file below the work directory and the output directory with its size and SHA-256: what a refusal must leave as it was.</summary>
    private static List<string> Snapshot(Case c) => [.. new[] { c.OutDir, c.Work }.SelectMany(d => Directory.EnumerateFiles(d, "*", SearchOption.AllDirectories)).OrderBy(f => f, StringComparer.Ordinal).Select(f => $"{f}\t{new FileInfo(f).Length}\t{Convert.ToHexString(SHA256.HashData(File.ReadAllBytes(f)))}")];

    private static void Interrupt(Case c, FastaOptions options, string point = SesaHooks.SaBuilt) =>
        Assert.Throws<InjectedFailureException>(() => SesaBuilder.Build(IIndexInput.FromFasta(c.Input, options), c.Target, Opts(c.Work, true, FailAt(point))));

    private static (SesaResumeRefusedException Refusal, List<string> Before, List<string> After) Refuse(Case c, FastaOptions options)
    {
        List<string> before = Snapshot(c);
        SesaResumeRefusedException e = Assert.Throws<SesaResumeRefusedException>(() => SesaBuilder.Build(IIndexInput.FromFasta(c.Input, options), c.Target, Opts(c.Work, true)))!;
        return (e, before, Snapshot(c));
    }

    private static void ResumesAndEquals(Case c, FastaOptions options, byte[] reference, params string[] kept)
    {
        SesaBuildResult r = SesaBuilder.Build(IIndexInput.FromFasta(c.Input, options), c.Target, Opts(c.Work, true));
        Assert.That(IngestBuild.ReadAll(c.Target), Is.EqualTo(reference), "the container of an uninterrupted build");
        foreach (string stage in kept) Assert.That(r.Resume?.Skipped, Does.Contain(stage), $"the stage {stage} of the interrupted build was kept");
    }

    private static byte[] Replace(byte[] doc, string from, string to) => Encoding.UTF8.GetBytes(Encoding.UTF8.GetString(doc).Replace(from, to, StringComparison.Ordinal));

    // ------------------------------------------------------------------------------------------------ a changed file is refused, with its name and the field

    public static IEnumerable<TestCaseData> ChangedFiles()
    {
        byte[] doc = Doc(1);
        string text = Encoding.UTF8.GetString(doc);
        int lastLetter = text.LastIndexOf("\n", text.Length - 2, StringComparison.Ordinal) + 3;
        byte[] Mutate(Func<string, string> f) => Encoding.UTF8.GetBytes(f(text));
        char Other(char ch) => ch == 'A' ? 'C' : 'A';
        yield return new TestCaseData(Mutate(t => t[..lastLetter] + Other(t[lastLetter]) + t[(lastLetter + 1)..]), "its content differs").SetName("OneLetterChangedInPlace_SameSize");
        yield return new TestCaseData(Replace(doc, ">rec two", ">rec twp"), "its content differs").SetName("OneHeaderByteChanged_SameSize");
        yield return new TestCaseData(Mutate(t => t[..^1] + "A\n"), "its size differs").SetName("OneLetterAppended_SizePlusOne");
        yield return new TestCaseData(Mutate(t => t + ">rec four\nACGT\n"), "its size differs").SetName("ARecordAddedAtTheEnd");
        yield return new TestCaseData(Mutate(t => t[..t.IndexOf(">rec three", StringComparison.Ordinal)]), "its size differs").SetName("TheLastRecordRemoved");
        yield return new TestCaseData(Doc(2), "its content differs").SetName("AnotherFastaOfTheSameSizeAndRecords");
        yield return new TestCaseData(Replace(doc, "\r\n", "\n"), "its size differs").SetName("CrlfTurnedIntoLf_TheSameLettersAndTable");
        yield return new TestCaseData(Mutate(t => t[..lastLetter] + char.ToLowerInvariant(t[lastLetter]) + t[(lastLetter + 1)..]), "its content differs").SetName("OneSoftMaskChangeUnderCaseFolding_TheSameCleanedText");
        yield return new TestCaseData(doc[..^1], "its size differs").SetName("TheFileCutByOneByte");
    }

    [TestCaseSource(nameof(ChangedFiles))]
    public void AFastaFileThatChangedSinceTheInterruptedBuild_IsRefusedByName_TheStateIsUntouched_AndTheRestoredFileResumes(byte[] changed, string field)
    {
        byte[] original = Doc(1);
        byte[] reference = Reference(original, new FastaOptions());
        using var c = new Case(original);
        Interrupt(c, new FastaOptions());
        File.WriteAllBytes(c.Input, changed);
        (SesaResumeRefusedException e, List<string> before, List<string> after) = Refuse(c, new FastaOptions());
        Assert.That(e.Message, Does.Contain(c.Input), "the file, as the caller named it");
        Assert.That(e.Message, Does.Contain(field), "the field that differs");
        Assert.That(e.Message.Contains("its size differs", StringComparison.Ordinal), Is.EqualTo(field == "its size differs"), "the size is named when it is the size, and only then");
        Assert.That(e.Message, Does.Contain(Path.Combine(c.Work, "x.sesa.tmp.d")).And.Contain(Path.Combine(c.OutDir, "x.sesa.tmp")), "the scratch directory with the state and the temporary container, which the refusal leaves as they were");
        Assert.That(after, Is.EqualTo(before), "the temporary container, the scratch and the state are byte for byte as they were");
        Assert.That(File.Exists(c.Target), Is.False, "no container was written");
        File.WriteAllBytes(c.Input, original);
        ResumesAndEquals(c, new FastaOptions(), reference, SesaStages.Packed, SesaStages.Sa);
    }

    // ------------------------------------------------------------------------------------------------ a changed option of the ingest is refused, by its name

    public static IEnumerable<TestCaseData> ChangedOptions()
    {
        yield return new TestCaseData(new FastaOptions { NPolicy = FastaNPolicy.Reject }, "--n-policy").SetName("TheNPolicyChanged");
        yield return new TestCaseData(new FastaOptions { Records = FastaRecords.First }, "--records").SetName("TheRecordModeChanged");
        yield return new TestCaseData(new FastaOptions { CaseFold = false }, "--no-case-fold").SetName("TheCaseFoldChanged");
        yield return new TestCaseData(new FastaOptions { RecordTable = false }, "--no-record-table").SetName("TheRecordTableChanged");
    }

    [TestCaseSource(nameof(ChangedOptions))]
    public void AnOptionOfTheIngestThatChanged_IsRefusedByItsName_TheStateIsUntouched_AndTheRestoredOptionResumes(FastaOptions changed, string name)
    {
        byte[] reference = Reference(Doc(1), new FastaOptions());
        using var c = new Case();
        Interrupt(c, new FastaOptions());
        (SesaResumeRefusedException e, List<string> before, List<string> after) = Refuse(c, changed);
        Assert.That(e.Message, Does.Contain(name), "the option, by its name on the command line");
        Assert.That(e.Message, Does.Contain(c.Input));
        Assert.That(after, Is.EqualTo(before));
        ResumesAndEquals(c, new FastaOptions(), reference, SesaStages.Packed, SesaStages.Sa);
    }

    [Test]
    public void AChangedOptionIsNamedBeforeTheChangedSizeOrHash_BecauseItIsTheCause()
    {
        using var c = new Case();
        Interrupt(c, new FastaOptions());
        SesaResumeRefusedException e = Refuse(c, new FastaOptions { Records = FastaRecords.First, NPolicy = FastaNPolicy.Reject }).Refusal;
        Assert.That(e.Message, Does.Contain("--n-policy").Or.Contain("--records"), "an option is named");
        Assert.That(e.Message, Does.Not.Contain("SHA-256"), "not the hash of the shorter prefix that the other mode read");
    }

    // ------------------------------------------------------------------------------------------------ a state that does not say which file it is of

    [Test]
    public void AStateWithoutTheInputMember_IsRefusedByAStrictBuild_AndResumedByAnother()
    {
        byte[] reference = Reference(Doc(1), new FastaOptions());
        using var c = new Case();
        Interrupt(c, new FastaOptions());
        Assert.That(SesaResumeFormat.TryParse(File.ReadAllBytes(c.State), out SesaResumeState? state), Is.True);
        Assert.That(state!.Input, Is.Not.Null, "a strict build of a FASTA file records the file");
        File.WriteAllBytes(c.State, SesaResumeFormat.Serialize(state with { Input = null }));
        (SesaResumeRefusedException e, List<string> before, List<string> after) = Refuse(c, new FastaOptions());
        Assert.That(e.Message, Does.Contain(c.Input).And.Contain("does not say which file"));
        Assert.That(after, Is.EqualTo(before));
        SesaBuildResult r = SesaBuilder.Build(IIndexInput.FromFasta(c.Input, new FastaOptions()), c.Target, Opts(c.Work, false));
        Assert.That(IngestBuild.ReadAll(c.Target), Is.EqualTo(reference));
        Assert.That(r.Resume?.Skipped, Does.Contain("sa"), "a build without the option trusts a state that verifies, as the head did");
    }

    [Test]
    public void TheStateOfATextBuild_IsRefusedByAStrictFastaBuild_OfTheSameLetters()
    {
        using var c = new Case();
        byte[] cleaned = IngestBuild.Cleaned(Doc(1), new FastaOptions { RecordTable = false });
        string text = Path.Combine(c.Work, "clean.txt");
        File.WriteAllBytes(text, cleaned);
        Assert.Throws<InjectedFailureException>(() => SesaBuilder.Build(text, c.Target, SesaRun.Tiny(3, 2) with { Resume = true, MeasureRss = false, WorkDirectory = c.Work, Hook = FailAt(SesaHooks.SaBuilt) }));
        Assert.That(SesaResumeFormat.TryParse(File.ReadAllBytes(c.State), out SesaResumeState? state), Is.True);
        Assert.That(state!.Input, Is.Null, "the state of a text build has no input member");
        (SesaResumeRefusedException e, List<string> before, List<string> after) = Refuse(c, new FastaOptions { RecordTable = false });
        Assert.That(e.Message, Does.Contain("does not say which file"));
        Assert.That(after, Is.EqualTo(before));
    }

    [Test]
    public void ATextBuild_WithTheOption_IsNeverRefused_TheOptionIsForAFastaFile()
    {
        using var c = new Case();
        string text = Path.Combine(c.Work, "clean.txt");
        File.WriteAllBytes(text, IngestBuild.Cleaned(Doc(1), new FastaOptions { RecordTable = false }));
        Assert.Throws<InjectedFailureException>(() => SesaBuilder.Build(text, c.Target, SesaRun.Tiny(3, 2) with { Resume = true, MeasureRss = false, WorkDirectory = c.Work, Hook = FailAt(SesaHooks.SaBuilt) }));
        SesaBuildResult r = SesaBuilder.Build(text, c.Target, SesaRun.Tiny(3, 2) with { Resume = true, RefuseOtherInput = true, MeasureRss = false, WorkDirectory = c.Work });
        Assert.That(r.Resume?.Skipped, Does.Contain("sa"));
        Assert.That(SesaOracle.FromBytes(IngestBuild.ReadAll(c.Target)).VersionMinor, Is.Zero);
    }

    // ------------------------------------------------------------------------------------------------ what is NOT a refusal

    [Test]
    public void AStrictBuild_OfTheSameFileAndOptions_ResumesAtEveryHookPoint_AndGivesTheUninterruptedContainer()
    {
        foreach (bool table in new[] { true, false })
        {
            var options = new FastaOptions { RecordTable = table };
            byte[] reference = Reference(Doc(1), options);
            foreach (string point in SesaHooks.All)
            {
                using var c = new Case();
                Interrupt(c, options, point);
                SesaBuildResult r = SesaBuilder.Build(IIndexInput.FromFasta(c.Input, options), c.Target, Opts(c.Work, true));
                Assert.That(IngestBuild.ReadAll(c.Target), Is.EqualTo(reference), $"table {table}, after {point}");
                if (point is not (SesaHooks.Start or SesaHooks.Scanned or SesaHooks.Created)) Assert.That(r.Resume?.Skipped, Does.Contain("packed"), $"table {table}, after {point}: the first stage was kept");
                Assert.That(Directory.GetFileSystemEntries(c.OutDir).Select(Path.GetFileName), Is.EqualTo(new[] { "x.sesa" }), "nothing but the target is left");
            }
        }
    }

    [Test]
    public void AStrictBuild_WithNoState_OrWithADamagedOne_IsNotRefused_AsTheTextPathHandlesThem()
    {
        byte[] reference = Reference(Doc(1), new FastaOptions());
        using (var none = new Case())
        {
            SesaBuildResult r = SesaBuilder.Build(IIndexInput.FromFasta(none.Input, new FastaOptions()), none.Target, Opts(none.Work, true));
            Assert.That(IngestBuild.ReadAll(none.Target), Is.EqualTo(reference));
            Assert.That(r.Resume?.StateFound, Is.False);
        }
        foreach (string damage in new[] { "cut", "flipped", "empty", "otherwriter" })
        {
            using var c = new Case();
            Interrupt(c, new FastaOptions());
            byte[] state = File.ReadAllBytes(c.State);
            byte[] bad = damage switch
            {
                "cut" => state[..(state.Length / 2)],
                "flipped" => [.. state.Select((b, i) => i == state.Length / 3 ? (byte)(b ^ 0x01) : b)],
                "empty" => [],
                _ => SesaResumeFormat.Serialize(Parse(state) with { Writer = "another writer 9" }),
            };
            File.WriteAllBytes(c.State, bad);
            SesaBuildResult r = SesaBuilder.Build(IIndexInput.FromFasta(c.Input, new FastaOptions()), c.Target, Opts(c.Work, true));
            Assert.That(IngestBuild.ReadAll(c.Target), Is.EqualTo(reference), damage);
            Assert.That(r.Resume?.StateFound, Is.True, damage);
            Assert.That(r.Resume?.Accepted, Is.False, damage + ": a state that cannot be trusted is not used");
        }
    }

    private static SesaResumeState Parse(byte[] file)
    {
        Assert.That(SesaResumeFormat.TryParse(file, out SesaResumeState? s), Is.True);
        return s!;
    }

    [Test]
    public void AChangedFile_WithoutTheOption_StartsClean_AsItAlwaysDid_AndAnEquivalentFileIsResumed()
    {
        byte[] original = Doc(1);
        using var c = new Case(original);
        Interrupt(c, new FastaOptions());
        byte[] other = Doc(2);
        File.WriteAllBytes(c.Input, other);
        SesaBuildResult r = SesaBuilder.Build(IIndexInput.FromFasta(c.Input, new FastaOptions()), c.Target, Opts(c.Work, false));
        Assert.That(IngestBuild.ReadAll(c.Target), Is.EqualTo(Reference(other, new FastaOptions())), "the container of the new file");
        Assert.That(r.Resume?.Skipped ?? [], Is.Empty, "the state of another input was discarded");

        using var d = new Case(original);
        Interrupt(d, new FastaOptions());
        byte[] lf = Replace(original, "\r\n", "\n");
        File.WriteAllBytes(d.Input, lf);
        SesaBuildResult s = SesaBuilder.Build(IIndexInput.FromFasta(d.Input, new FastaOptions()), d.Target, Opts(d.Work, false));
        Assert.That(IngestBuild.ReadAll(d.Target), Is.EqualTo(Reference(original, new FastaOptions())), "the same letters and table: the same container");
        Assert.That(s.Resume?.Skipped, Does.Contain("sa"), "the cleaned text and the table are the same: the stages are kept");
    }

    [Test]
    public void ABuildThatAcceptsAnEquivalentFile_RecordsTheBindingOfThatFile_NotTheOldOne()
    {
        byte[] original = Doc(1);
        using var c = new Case(original);
        Interrupt(c, new FastaOptions());
        byte[] lf = Replace(original, "\r\n", "\n");
        File.WriteAllBytes(c.Input, lf);
        Assert.Throws<InjectedFailureException>(() => SesaBuilder.Build(IIndexInput.FromFasta(c.Input, new FastaOptions()), c.Target, Opts(c.Work, false, FailAt(SesaHooks.PsiBuilt))));
        SesaInputBinding? now = Parse(File.ReadAllBytes(c.State)).Input;
        Assert.That(now, Is.Not.Null);
        Assert.That((now!.Bytes, now.Sha256), Is.EqualTo((lf.LongLength, Convert.ToHexStringLower(SHA256.HashData(lf)))), "the state describes the file that this run read");
    }

    // ------------------------------------------------------------------------------------------------ what the state holds

    [Test]
    public void TheStateOfAResumableFastaBuild_HoldsTheSizeTheHashAndTheOptions_OfTheFileThatPass1Read()
    {
        byte[] doc = Doc(1);
        using var c = new Case(doc);
        Interrupt(c, new FastaOptions { NPolicy = FastaNPolicy.Reject });
        SesaInputBinding? b = Parse(File.ReadAllBytes(c.State)).Input;
        Assert.That(b, Is.Not.Null);
        Assert.That(b!.Kind, Is.EqualTo("fasta"));
        Assert.That(b.Bytes, Is.EqualTo(doc.LongLength));
        Assert.That(b.Sha256, Is.EqualTo(Convert.ToHexStringLower(SHA256.HashData(doc))));
        Assert.That(b.Ingest, Is.EqualTo("case_fold=1;n_policy=reject;records=concatenate;record_table=1"));
    }

    [Test]
    public void TheFileIsNotHashed_WhenTheBuildDoesNotResume()
    {
        using var c = new Case();
        using (var ingest = new FastaFileSource(c.Input, new FastaOptions(), new IngestContext(Path.Combine(c.Work, "in"), true, null)))
        {
            ingest.Scan(new PackedTextWriterOptions());
            Assert.That(ingest.Identity, Is.Null, "no identity without RecordInput: a build without Resume reads the file as it did");
        }
        using (var again = new FastaFileSource(c.Input, new FastaOptions(), new IngestContext(Path.Combine(c.Work, "in2"), true, null)))
        {
            again.Scan(new PackedTextWriterOptions { RecordInput = true });
            Assert.That(again.Identity, Is.Not.Null);
        }
        SesaBuildResult r = SesaBuilder.Build(IIndexInput.FromFasta(c.Input, new FastaOptions()), c.Target, Opts(c.Work, true, resume: false));
        Assert.That(r.Resume, Is.Null);
        Assert.That(Directory.GetFileSystemEntries(c.Work), Is.Empty, "no state, nothing left");
    }

    [Test]
    public void ASourceThatIsScannedAgain_ForgetsTheIdentityOfTheScanBefore()
    {
        using var c = new Case();
        using var ingest = new FastaFileSource(c.Input, new FastaOptions(), new IngestContext(Path.Combine(c.Work, "in"), true, null));
        ingest.Scan(new PackedTextWriterOptions { RecordInput = true });
        Assert.That(ingest.Identity, Is.Not.Null);
        File.WriteAllBytes(c.Input, Doc(2));
        ingest.Scan(new PackedTextWriterOptions());
        Assert.That(ingest.Identity, Is.Null, "the second scan did not record the file: nothing of the first one is left");
        ingest.Scan(new PackedTextWriterOptions { RecordInput = true });
        Assert.That(ingest.Identity!.Sha256, Is.EqualTo(Convert.ToHexStringLower(SHA256.HashData(Doc(2)))), "and a third scan records the file as it is now");
    }

    [Test]
    public void TheCopyOfTheOptionsWithAProgressCallback_KeepsTheRequestForTheIdentity()
    {
        PackedTextWriterOptions copy = new PackedTextWriterOptions { RecordInput = true, BlockSymbols = 64 }.WithProgress((_, _) => { });
        Assert.That((copy.RecordInput, copy.BlockSymbols), Is.EqualTo((true, 64)));
        Assert.That(new PackedTextWriterOptions().WithProgress(null).RecordInput, Is.False);
    }

    [Test]
    public void TheHash_OfAFirstRecordMode_IsTheHashOfTheBytesThatWereRead_NotOfTheWholeFile()
    {
        byte[] doc = Doc(1);
        using var c = new Case(doc);
        const int Block = 64;
        using var ingest = new FastaFileSource(c.Input, new FastaOptions { Records = FastaRecords.First }, new IngestContext(Path.Combine(c.Work, "in"), true, null));
        ingest.Scan(new PackedTextWriterOptions { RecordInput = true, BlockSymbols = Block });
        SesaInputBinding b = ingest.Identity!;
        Assert.That(b.Bytes, Is.EqualTo(doc.LongLength), "the size is the size of the whole file");
        string[] prefixes = [.. Enumerable.Range(1, (doc.Length + Block - 1) / Block).Select(k => Convert.ToHexStringLower(SHA256.HashData(doc.AsSpan(0, Math.Min(doc.Length, k * Block)))))];
        int at = Array.IndexOf(prefixes, b.Sha256);
        Assert.That(at, Is.GreaterThanOrEqualTo(0), "a whole number of blocks of the file");
        int firstRecordEnd = Encoding.UTF8.GetString(doc).IndexOf(">rec two", StringComparison.Ordinal);
        Assert.That((at + 1) * Block, Is.GreaterThan(firstRecordEnd).And.LessThan(doc.Length), "the first record was read and the last block was not");
    }
}
