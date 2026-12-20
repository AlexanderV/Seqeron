using System.Text;
using SuffixTree.Esa.External;

namespace SuffixTree.Esa.Tests.External;

/// <summary>
/// Work package S2.17: the member <c>input</c> of <c>state.json</c> (which FASTA file a resumable build read: its size, the SHA-256 of the bytes that pass 1 read, the options of the ingest). It is written for a FASTA build only, so the state of a text build is the
/// bytes that the head wrote (the golden text below was taken from the head before the package changed anything), it parses back to what was written, and a state that is cut, flipped or edited is never read as another state.
/// </summary>
[TestFixture]
public sealed class SesaResumeInputBindingTests
{
    private const string Ingest = "case_fold=1;n_policy=keep;records=concatenate;record_table=1";

    private static SesaInputBinding Binding(string ingest = Ingest) => new(SesaInputBinding.FastaKind, 1_234_567, new string('b', 16) + new string('1', 48), ingest);

    private static SesaResumeState TextState() => new()
    {
        N = 12345,
        Bits = 2,
        Sigma = 4,
        Sha256 = new string('a', 32) + new string('0', 32),
        Letters = [65, 67, 71, 84],
        Counts = [3000, 3000, 3345, 3000],
        Psi = true,
        ChildCodec = "tagged",
        ReservedLength = 987_654,
        Stages =
        [
            new SesaStageRecord(SesaStages.Packed, [new SesaFileCheck("text", true, 4096, 3100, 0xDEADBEEF), new SesaFileCheck("alphabet", true, 8192, 8, 1), new SesaFileCheck("counts", true, 8200, 32, 2)], new Dictionary<string, long>()),
            new SesaStageRecord(SesaStages.Sa, [new SesaFileCheck("sa", true, 16384, 49384, 0x0BADF00D)], new Dictionary<string, long>()),
        ],
    };

    private static SesaResumeState FastaState() => TextState() with { Input = Binding() };

    /// <summary>The state of <see cref="TextState"/> as the head serialised it (taken before the package changed the writer).</summary>
    private const string GoldenTextState =
        "{\"format\":\"sesa-resume\",\"version\":1,\"writer\":\"SuffixTree.Esa.External.SesaBuilder 1\",\"n\":12345,\"bits\":2,\"sigma\":4,\"sha256\":\"aaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaa00000000000000000000000000000000\",\"letters\":[65,67,71,84],\"counts\":[3000,3000,3345,3000],\"psi\":true,\"child_codec\":\"tagged\",\"reserved_length\":987654,\"stages\":[{\"name\":\"packed\",\"files\":[{\"role\":\"text\",\"container\":true,\"offset\":4096,\"length\":3100,\"crc32c\":\"deadbeef\"},{\"role\":\"alphabet\",\"container\":true,\"offset\":8192,\"length\":8,\"crc32c\":\"00000001\"},{\"role\":\"counts\",\"container\":true,\"offset\":8200,\"length\":32,\"crc32c\":\"00000002\"}],\"values\":{}},{\"name\":\"sa\",\"files\":[{\"role\":\"sa\",\"container\":true,\"offset\":16384,\"length\":49384,\"crc32c\":\"0badf00d\"}],\"values\":{}}],\"crc32c\":\"1b00524d\"}\n";

    private static string Json(byte[] file) => Encoding.UTF8.GetString(file);

    [Test]
    public void TheStateOfAFastaBuild_CarriesItsInput_InFourMembersBeforeTheStages_AndParsesBackToItself()
    {
        byte[] file = SesaResumeFormat.Serialize(FastaState());
        Assert.That(SesaResumeFormat.TryParse(file, out SesaResumeState? back), Is.True);
        Assert.That(back!.Input, Is.EqualTo(Binding()));
        Assert.That(back.Input!.Kind, Is.EqualTo("fasta"));
        Assert.That(SesaResumeFormat.Serialize(back), Is.EqualTo(file), "serialising again gives the same bytes");
        string json = Json(file);
        Assert.That(json, Does.Contain($"\"input\":{{\"kind\":\"fasta\",\"bytes\":1234567,\"sha256\":\"{Binding().Sha256}\",\"ingest\":\"{Ingest}\"}}"), "the four members, in this order");
        Assert.That(json.IndexOf("\"input\"", StringComparison.Ordinal), Is.LessThan(json.IndexOf("\"stages\"", StringComparison.Ordinal)), "before the stages");
        using var doc = System.Text.Json.JsonDocument.Parse(file);
        Assert.That(doc.RootElement.EnumerateObject().Last().Name, Is.EqualTo("crc32c"), "the CRC is still the last member");
        Assert.That(doc.RootElement.GetProperty("input").EnumerateObject().Select(p => p.Name), Is.EqualTo(new[] { "kind", "bytes", "sha256", "ingest" }));
    }

    [Test]
    public void TheStateOfATextBuild_HasNoInputMember_AndIsByteForByteTheStateOfTheHead()
    {
        string json = Json(SesaResumeFormat.Serialize(TextState()));
        Assert.That(json, Does.Not.Contain("input"));
        Assert.That(json, Is.EqualTo(GoldenTextState));
    }

    [Test]
    public void AStateOfTheHead_WithoutTheInputMember_ParsesWithANullInput()
    {
        Assert.That(SesaResumeFormat.TryParse(Encoding.UTF8.GetBytes(GoldenTextState), out SesaResumeState? state), Is.True);
        Assert.That(state!.Input, Is.Null);
        Assert.That(state.N, Is.EqualTo(12345L));
    }

    [Test]
    public void EveryCutAndEverySingleByteFlipOfTheStateOfAFastaBuild_IsRefused()
    {
        byte[] file = SesaResumeFormat.Serialize(FastaState());
        for (int cut = 0; cut < file.Length - 1; cut++)
        {
            Assert.That(SesaResumeFormat.TryParse(file.AsSpan(0, cut), out SesaResumeState? s), Is.False, $"a file cut to {cut} bytes");
            Assert.That(s, Is.Null);
        }
        for (int at = 0; at < file.Length; at++)
        {
            for (int bit = 0; bit < 8; bit++)
            {
                byte[] bad = (byte[])file.Clone();
                bad[at] ^= (byte)(1 << bit);
                Assert.That(SesaResumeFormat.TryParse(bad, out _), Is.False, $"byte {at} bit {bit} flipped");
            }
        }
    }

    [Test]
    public void AnInputThatNoHonestWriterMakes_IsRefusedEvenWithAValidCrc()
    {
        string good = Json(SesaResumeFormat.Serialize(FastaState()));
        string body = good[..good.LastIndexOf(",\"crc32c\"", StringComparison.Ordinal)];
        byte[] Sealed(string b) => SesaResumeFormat.Seal(Encoding.UTF8.GetBytes(b));
        Assert.That(SesaResumeFormat.TryParse(Sealed(body), out _), Is.True, "the helper reproduces the writer's own file");
        string input = body[body.IndexOf("\"input\"", StringComparison.Ordinal)..];
        input = input[..(input.IndexOf('}') + 1)];
        string bits = Binding().Sha256;
        var edits = new (string Name, string From, string To)[]
        {
            ("another kind", "\"kind\":\"fasta\"", "\"kind\":\"text\""),
            ("an empty kind", "\"kind\":\"fasta\"", "\"kind\":\"\""),
            ("a negative size", "\"bytes\":1234567", "\"bytes\":-1"),
            ("a size that is a string", "\"bytes\":1234567", "\"bytes\":\"1234567\""),
            ("a short hash", bits, bits[..63]),
            ("a long hash", bits, bits + "0"),
            ("an upper-case hash", bits, bits.ToUpperInvariant().Replace('1', 'B')),
            ("a hash that is not hex", bits, new string('g', 64)),
            ("an empty list of options", $"\"ingest\":\"{Ingest}\"", "\"ingest\":\"\""),
            ("options that are a number", $"\"ingest\":\"{Ingest}\"", "\"ingest\":5"),
            ("a missing kind", "\"kind\":\"fasta\",", string.Empty),
            ("a missing size", "\"bytes\":1234567,", string.Empty),
            ("a missing hash", $"\"sha256\":\"{bits}\",", string.Empty),
            ("missing options", $",\"ingest\":\"{Ingest}\"", string.Empty),
            ("an extra member", $"\"ingest\":\"{Ingest}\"", $"\"ingest\":\"{Ingest}\",\"extra\":1"),
            ("an input that is null", input, "\"input\":null"),
            ("an input that is a string", input, "\"input\":\"fasta\""),
            ("an input that is an array", input, "\"input\":[1]"),
        };
        foreach ((string name, string from, string to) in edits)
        {
            Assert.That(body, Does.Contain(from), name);
            Assert.That(SesaResumeFormat.TryParse(Sealed(body.Replace(from, to, StringComparison.Ordinal)), out SesaResumeState? parsed), Is.False, name);
            Assert.That(parsed, Is.Null, name);
        }
    }

    [Test]
    public void TheKindOfAnInput_IsWrittenAsItIs_NotAssumed_SoThatAKindThatIsNotFastaIsRefusedOnTheWayBack()
    {
        byte[] file = SesaResumeFormat.Serialize(TextState() with { Input = Binding() with { Kind = "text" } });
        Assert.That(Json(file), Does.Contain("\"kind\":\"text\""));
        Assert.That(SesaResumeFormat.TryParse(file, out SesaResumeState? parsed), Is.False);
        Assert.That(parsed, Is.Null);
    }

    [Test]
    public void AnEmptyFile_HasASize_ItIsZero_AndZeroRoundTrips()
    {
        byte[] file = SesaResumeFormat.Serialize(TextState() with { Input = Binding() with { Bytes = 0 } });
        Assert.That(SesaResumeFormat.TryParse(file, out SesaResumeState? parsed), Is.True);
        Assert.That(parsed!.Input!.Bytes, Is.Zero);
    }

    [Test]
    public void TheIngestOfAFastaFile_NamesEveryOptionThatChangesWhatIsBuilt()
    {
        Assert.That(SesaInputBinding.IngestOf(new FastaOptions()), Is.EqualTo(Ingest));
        Assert.That(SesaInputBinding.IngestOf(new FastaOptions { CaseFold = false, NPolicy = FastaNPolicy.Reject, Records = FastaRecords.First, RecordTable = false }), Is.EqualTo("case_fold=0;n_policy=reject;records=first;record_table=0"));
        Assert.That(SesaInputBinding.IngestOf(new FastaOptions { NPolicy = FastaNPolicy.Reject }), Is.EqualTo("case_fold=1;n_policy=reject;records=concatenate;record_table=1"));
        Assert.That(SesaInputBinding.IngestOf(new FastaOptions { Records = FastaRecords.First }), Is.EqualTo("case_fold=1;n_policy=keep;records=first;record_table=1"));
        Assert.That(SesaInputBinding.IngestOf(new FastaOptions { CaseFold = false }), Is.EqualTo("case_fold=0;n_policy=keep;records=concatenate;record_table=1"));
        Assert.That(SesaInputBinding.IngestOf(new FastaOptions { RecordTable = false }), Is.EqualTo("case_fold=1;n_policy=keep;records=concatenate;record_table=0"));
    }
}
