using SuffixTree.Esa.External;
using SuffixTree.Esa.Tests.External.Frozen;
using SuffixTree.Esa.Tests.Large;
using SuffixTree.Esa.Tests.TestSupport;
using SuffixTree.Persistent;

namespace SuffixTree.Esa.Tests.External;

/// <summary>
/// Work package S2.7, the migration test plan of ADR-005 section 6: golden files of the formats that exist, committed once and opened by every build of the family (<c>tests/SuffixTree/SuffixTree.Esa.Tests/Golden</c>). A v6 persistent tree; four containers of
/// SESA 1.0 as the builder writes them (tagged and packed CHILD, with and without PSI and RMQ, with an LCP overflow list); and their twins of SESA 1.1 (POS_WIDTH 5). Every file opens at every level of the current reader and answers its known answers; the files of 1.0
/// are what the builder writes today, byte for byte (a container that fits 4-byte positions is written as 1.0 and nothing in it moved); the files of 1.1 are what the re-encoder writes; the frozen reader of 1.0 reads the first and refuses the second by the message
/// of S1. Regenerating (a deliberate change of the format): <c>ESA_UPDATE_GOLDEN=1 dotnet test ... --filter FullyQualifiedName~GoldenContainerTests</c>. The 12 reference containers of <c>analysis/s1b-handoff/reference_hashes.tsv</c> (10^6 to 10^8 symbols) are
/// the gate of the package by the scripts of the hand-off, not a committed file.
/// </summary>
[TestFixture]
public class GoldenContainerTests
{
    private static string Dir => Path.Combine(CorpusManifest.RepositoryRoot(), "tests", "SuffixTree", "SuffixTree.Esa.Tests", "Golden");

    private static bool Updating => Environment.GetEnvironmentVariable("ESA_UPDATE_GOLDEN") == "1";

    private static readonly string Repeat600 = StringFamilies.Random(300, 4, 61) + StringFamilies.Random(300, 4, 61);

    /// <summary>name, text, psi, rmq, CHILD codec</summary>
    internal static readonly (string Name, string Text, bool Psi, bool Rmq, ChildCodec Codec)[] Containers =
    [
        ("banana.tagged", "banana", true, false, ChildCodec.Tagged),
        ("mississippi.packed.rmq", "mississippi", true, true, ChildCodec.Packed),
        ("abracadabra.nopsi", "abracadabra", false, false, ChildCodec.Tagged),
        ("repeat600.overflow", Repeat600, true, true, ChildCodec.Packed),
    ];

    public static IEnumerable<TestCaseData> Cases() => Containers.Select(c => new TestCaseData(c.Name).SetArgDisplayNames(c.Name));

    private static (string Name, string Text, bool Psi, bool Rmq, ChildCodec Codec) Find(string name) => Containers.First(c => c.Name == name);

    /// <summary>The container as the builder writes it for the text (the tiny parameters of the tests: the output does not depend on them).</summary>
    private static byte[] Build10(string text, bool psi, bool rmq, ChildCodec codec)
    {
        using var dir = new TempDir();
        string input = SesaRun.WriteInput(dir, text);
        string target = dir.File("out.sesa");
        SesaBuilder.Build(input, target, SesaRun.Tiny(2, psi: psi) with { ChildCodec = codec, IncludeRmq = rmq });
        return File.ReadAllBytes(target);
    }

    private static byte[] BuildV6(string text)
    {
        using var dir = new TempDir();
        string path = dir.File("t.v6");
        using (PersistentSuffixTree tree = PersistentSuffixTreeFactory.CreatePersistent(new StringTextSource(text), path)) Assert.That(tree.NodeCount, Is.GreaterThan(0));
        return File.ReadAllBytes(path);
    }

    private static void Sync(string file, byte[] expected)
    {
        string path = Path.Combine(Dir, file);
        if (Updating && (!File.Exists(path) || !File.ReadAllBytes(path).AsSpan().SequenceEqual(expected)))
        {
            Directory.CreateDirectory(Dir);
            File.WriteAllBytes(path, expected);
        }
    }

    private static byte[] Read(string file)
    {
        string path = Path.Combine(Dir, file);
        Assert.That(File.Exists(path), Is.True, $"the golden file {file} is committed (regenerate: ESA_UPDATE_GOLDEN=1)");
        return File.ReadAllBytes(path);
    }

    private static void AssertSame(byte[] actual, byte[] golden, string what)
    {
        if (actual.AsSpan().SequenceEqual(golden)) return;
        int at = 0;
        while (at < Math.Min(actual.Length, golden.Length) && actual[at] == golden[at]) at++;
        Assert.Fail($"{what}: {actual.Length} bytes against the golden {golden.Length}, the first difference at byte {at}");
    }

    // ------------------------------------------------------------------------------------------------ SESA 1.0

    [TestCaseSource(nameof(Cases))]
    public void TheGoldenContainerOf10_IsWhatTheBuilderWritesToday_ByteForByte_AndItIsVersion10(string name)
    {
        (string _, string text, bool psi, bool rmq, ChildCodec codec) = Find(name);
        byte[] built = Build10(text, psi, rmq, codec);
        Sync(name + ".sesa", built);
        byte[] golden = Read(name + ".sesa");
        AssertSame(built, golden, name);
        SesaOracle o = SesaOracle.FromBytes(golden);
        Assert.That((o.VersionMajor, o.VersionMinor, o.PosWidth), Is.EqualTo((1, 0, 4)), "a container that fits 4-byte positions is written as 1.0");
        Assert.That(Build10(text, psi, rmq, codec), Is.EqualTo(built), "the builder is deterministic");
    }

    [TestCaseSource(nameof(Cases))]
    public void TheGoldenContainerOf10_OpensAtEveryLevel_InBothAccessModes_AndAnswersTheKnownAnswers(string name)
    {
        (string _, string text, bool _, bool _, ChildCodec _) = Find(name);
        using var dir = new TempDir();
        using EsaSuffixTree memory = EsaSuffixTree.Build(text);
        foreach (EsaValidationLevel level in new[] { EsaValidationLevel.Header, EsaValidationLevel.Sections, EsaValidationLevel.Structure })
        foreach (EsaAccessMode access in new[] { EsaAccessMode.Checked, EsaAccessMode.Trusted })
        {
            using EsaSuffixTree tree = SesaTestFile.OpenImage(dir, Read(name + ".sesa"), level, access, sha: true);
            Assert.That(tree.TextLength, Is.EqualTo(text.Length));
            Assert.That(tree.NodeCountLong, Is.EqualTo(memory.NodeCountLong));
            foreach (string pattern in new[] { "a", "an", "ana", "ss", "issi", "abra", text[..Math.Min(5, text.Length)], text[^3..], "zzz" })
            {
                Assert.That(tree.FindAllOccurrences(pattern), Is.EqualTo(memory.FindAllOccurrences(pattern)), $"{name} '{pattern}' {level} {access}");
                Assert.That(tree.CountOccurrences(pattern), Is.EqualTo(memory.CountOccurrences(pattern)));
            }
            Assert.That(tree.LongestRepeatedSubstring(), Is.EqualTo(memory.LongestRepeatedSubstring()));
        }
    }

    [Test]
    public void TheGoldenBanana_HasTheAnswersOfTheDefinition()
    {
        using var dir = new TempDir();
        using EsaSuffixTree tree = SesaTestFile.OpenImage(dir, Read("banana.tagged.sesa"), EsaValidationLevel.Structure);
        Assert.That(tree.FindAllOccurrences("an").OrderBy(x => x), Is.EqualTo(new[] { 1, 3 }));
        Assert.That(tree.CountOccurrences("a"), Is.EqualTo(3));
        Assert.That(tree.CountOccurrences("na"), Is.EqualTo(2));
        Assert.That(tree.LongestRepeatedSubstring(), Is.EqualTo("ana"));
        Assert.That(tree.NodeCount, Is.EqualTo(11));
    }

    // ------------------------------------------------------------------------------------------------ SESA 1.1

    [TestCaseSource(nameof(Cases))]
    public void TheGoldenContainerOf11_IsWhatTheEncoderWrites_ItOpensAtEveryLevel_AndTheReaderOf10RefusesItAtTheWidth(string name)
    {
        byte[] golden10 = Read(name + ".sesa");
        byte[] encoded = Sesa5Encoder.Encode(golden10);
        Sync(name + ".sesa11", encoded);
        byte[] golden11 = Read(name + ".sesa11");
        AssertSame(encoded, golden11, name + " 1.1");
        SesaOracle o = SesaOracle.FromBytes(golden11);
        Assert.That((o.VersionMajor, o.VersionMinor, o.PosWidth), Is.EqualTo((1, 1, 5)));
        using var dir = new TempDir();
        (string _, string text, bool _, bool _, ChildCodec _) = Find(name);
        using EsaSuffixTree reference = SesaTestFile.OpenImage(dir, golden10, EsaValidationLevel.Structure, name: "ref.sesa");
        foreach (EsaValidationLevel level in new[] { EsaValidationLevel.Header, EsaValidationLevel.Sections, EsaValidationLevel.Structure })
        {
            using EsaSuffixTree tree = SesaTestFile.OpenImage(dir, golden11, level, sha: true, name: "w5.sesa");
            Assert.That(tree.FindAllOccurrences("an"), Is.EqualTo(reference.FindAllOccurrences("an")));
            Assert.That(tree.LongestRepeatedSubstring(), Is.EqualTo(reference.LongestRepeatedSubstring()));
            Assert.That(tree.NodeCountLong, Is.EqualTo(reference.NodeCountLong), text);
        }
        Assert.That(FrozenRefusal(golden11), Is.EqualTo("POS_WIDTH is 5: 4 or 8"), "the golden refusal of the frozen reader of 1.0");
    }

    private static unsafe string FrozenRefusal(byte[] image)
    {
        fixed (byte* p = image)
        {
            try
            {
                Sesa10HeaderReader.Parse(p, image.Length);
                return "opened";
            }
            catch (InvalidDataException e)
            {
                return e.Message;
            }
        }
    }

    [TestCaseSource(nameof(Cases))]
    public void TheGoldenContainerOf11_GoesBackToTheGoldenContainerOf10_ByteForByte_WhenItsChildTableIsPacked(string name)
    {
        (string _, string text, bool psi, bool rmq, ChildCodec codec) = Find(name);
        byte[] back = Sesa4Decoder.Decode(Read(name + ".sesa11"));
        // the tagged codec has no form at width 5: the way back gives the packed twin of the container, which is what the builder writes for the text with the packed codec
        byte[] expected = codec == ChildCodec.Packed ? Read(name + ".sesa") : Build10(text, psi, rmq, ChildCodec.Packed);
        AssertSame(back, expected, name + " back from 1.1");
    }

    // ------------------------------------------------------------------------------------------------ v6

    [Test]
    public void TheGoldenV6File_IsWhatTheV6WriterWritesToday_AndTheDispatcherOpensIt()
    {
        byte[] built = BuildV6("banana");
        Sync("banana.v6", built);
        byte[] golden = Read("banana.v6");
        AssertSame(built, golden, "v6");
        using var dir = new TempDir();
        string path = dir.File("g.v6");
        File.WriteAllBytes(path, golden);
        using var tree = (IDisposable)SuffixIndexFactory.Open(path);
        var suffixTree = (ISuffixTree)tree;
        Assert.That(suffixTree.CountOccurrences("an"), Is.EqualTo(2));
        Assert.That(suffixTree.NodeCount, Is.EqualTo(11));
        Assert.That(suffixTree.FindAllOccurrences("na").OrderBy(x => x), Is.EqualTo(new[] { 2, 4 }));
        // the long entry says what it cannot do for a v6 file, and names the limit that makes the v6 tree a 32-bit one
        NotSupportedException e = Assert.Throws<NotSupportedException>(() => SuffixIndexFactory.OpenIndex(path))!;
        Assert.That(e.Message, Does.Contain("v6").And.Contain("Open").And.Contain($"MaxUkkonenText = {IndexLimits.MaxUkkonenText}"));
    }
}
