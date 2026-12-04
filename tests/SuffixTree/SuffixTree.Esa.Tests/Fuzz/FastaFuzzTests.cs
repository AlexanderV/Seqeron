using System.Globalization;
using System.Text;
using SuffixTree.Esa.External;
using SuffixTree.Esa.Tests.External;
using SuffixTree.Esa.Tests.Ingest;
using SuffixTree.Esa.Tests.TestSupport;

namespace SuffixTree.Esa.Tests.Fuzz;

/// <summary>
/// Seeded fuzz of the FASTA reader and the builds over it (work package S2.11, test (i)). Category <c>Fuzz</c>, <c>[Explicit]</c>; environment <c>ESA_FUZZ_SEED</c> and <c>ESA_FUZZ_SCALE</c> as for the other fuzz classes. A case is a random FASTA byte string (random
/// line lengths, LF and CRLF mixed, lone CRs, blank lines, case, garbage bytes of every kind, records of every length, a byte order mark, an unterminated last line) and random options; the reader, fed in random pieces (at random cuts), must give what the reference
/// parser gives: the cleaned text, the table, or the same error at the same line and byte offset. Some cases are built (through a file, and through a stream that gives its bytes in random pieces) and the container is the container of the cleaned text.
/// </summary>
[TestFixture]
[Category("Fuzz")]
[Explicit("Fuzz of the FASTA reader; run with --filter FullyQualifiedName~FastaFuzzTests (see PROGRESS-S2.md, S2.11)")]
public class FastaFuzzTests
{
    private const string Letters = "ACGTACGTACGTNacgtnRYKMSWBDHV-*";

    [Test]
    public void RandomFasta_InRandomPieces_IsWhatTheReferenceParserSays_20000Cases() => RunReader(20_000, 301);

    [Test]
    public void RandomFasta_BuiltByFileAndByStream_IsTheContainerOfTheCleanedText_120Cases() => RunBuild(120, 302);

    private static ulong Seed => ulong.Parse(Environment.GetEnvironmentVariable("ESA_FUZZ_SEED") ?? "1", CultureInfo.InvariantCulture);

    private static long Cases(long cases) => Math.Max(1, (long)(cases * double.Parse(Environment.GetEnvironmentVariable("ESA_FUZZ_SCALE") ?? "1", CultureInfo.InvariantCulture)));

    /// <summary>One random FASTA byte string; <paramref name="garbage"/> is the chance (per 1000 bytes) of a byte that the grammar refuses.</summary>
    internal static byte[] Make(SplitMix64 rng, int garbage)
    {
        var bytes = new List<byte>();
        if (rng.NextInt(12) == 0) bytes.AddRange([0xEF, 0xBB, 0xBF]);
        int records = rng.NextInt(6);
        if (rng.NextInt(15) == 0) AddLine(rng, bytes, ">", garbage); // sometimes sequence before the first header: it is garbage of the line kind
        for (int r = 0; r < records; r++)
        {
            bytes.Add((byte)'>');
            int nameLength = rng.NextInt(5) == 0 ? 0 : rng.NextInt(30);
            for (int i = 0; i < nameLength; i++)
            {
                int pick = rng.NextInt(40);
                if (pick == 0) bytes.AddRange(Encoding.UTF8.GetBytes("é✓"));
                else if (pick == 1 && garbage > 0) bytes.Add((byte)(0x80 + rng.NextInt(128)));
                else if (pick == 2 && garbage > 0) bytes.Add((byte)'\r');
                else bytes.Add((byte)('a' + rng.NextInt(26)));
            }
            Terminate(rng, bytes, garbage);
            int lines = rng.NextInt(6);
            for (int l = 0; l < lines; l++)
            {
                if (rng.NextInt(8) == 0) Terminate(rng, bytes, 0); // a blank line
                int length = rng.NextInt(4) == 0 ? rng.NextInt(200) : rng.NextInt(70);
                for (int i = 0; i < length; i++)
                {
                    if (garbage > 0 && rng.NextInt(1000) < garbage) bytes.Add(Garbage(rng));
                    else bytes.Add((byte)Letters[rng.NextInt(Letters.Length)]);
                }
                Terminate(rng, bytes, garbage);
            }
        }
        if (rng.NextInt(10) == 0 && bytes.Count > 0 && bytes[^1] == (byte)'\n') bytes.RemoveAt(bytes.Count - 1); // an unterminated last line
        return [.. bytes];
    }

    private static void AddLine(SplitMix64 rng, List<byte> bytes, string first, int garbage)
    {
        bytes.AddRange(Encoding.ASCII.GetBytes(first == ">" ? string.Empty : first));
        for (int i = 0; i < 1 + rng.NextInt(10); i++) bytes.Add((byte)Letters[rng.NextInt(Letters.Length)]);
        Terminate(rng, bytes, garbage);
    }

    private static void Terminate(SplitMix64 rng, List<byte> bytes, int garbage)
    {
        int pick = rng.NextInt(20);
        if (pick == 0 && garbage > 0) bytes.Add((byte)'\r'); // a lone CR where the line ends
        else if (pick < 8) bytes.AddRange("\r\n"u8);
        else bytes.Add((byte)'\n');
    }

    private static byte Garbage(SplitMix64 rng) => rng.NextInt(8) switch
    {
        0 => (byte)' ',
        1 => (byte)'\t',
        2 => (byte)rng.NextInt(0x20),
        3 => 0x7F,
        4 => (byte)'\r',
        5 => (byte)'>',
        6 => (byte)';',
        _ => (byte)(0x80 + rng.NextInt(128)),
    };

    private static FastaOptions Options(SplitMix64 rng) => new()
    {
        CaseFold = rng.NextInt(4) != 0,
        NPolicy = rng.NextInt(4) == 0 ? FastaNPolicy.Reject : FastaNPolicy.Keep,
        Records = rng.NextInt(5) == 0 ? FastaRecords.First : FastaRecords.Concatenate,
    };

    private static int[] Cuts(SplitMix64 rng, int length)
    {
        int count = rng.NextInt(6);
        return [.. Enumerable.Range(0, count).Select(_ => rng.NextInt(length + 1)).Order()];
    }

    private static void RunReader(long cases, ulong salt)
    {
        long count = Cases(cases);
        for (long i = 0; i < count; i++)
        {
            ulong h = Seed ^ (salt * 0xA24BAED4963EE407UL) ^ ((ulong)i * 0x9FB21C651E98DF25UL);
            var rng = new SplitMix64(new SplitMix64(h).Next());
            int garbage = rng.NextInt(3) switch { 0 => 0, 1 => 4, _ => 30 };
            byte[] file = Make(rng, garbage);
            FastaOptions options = Options(rng);
            int[] cuts = Cuts(rng, file.Length);
            FastaParse expected = FastaReference.Parse(file, options);
            FastaParse actual = FastaRun.ParseCut(file, options, cuts);
            string? difference = actual.Difference(expected);
            Assert.That(difference, Is.Null, $"case {i} (seed {Seed}, salt {salt}): {file.Length} bytes, options {options}, cuts [{string.Join(',', cuts)}]\n{Convert.ToHexString(file)}");
            FastaParse oneByOne = FastaRun.Parse(file, options, 1);
            Assert.That(oneByOne.Difference(expected), Is.Null, $"case {i}: one byte at a time");
        }
    }

    private static void RunBuild(long cases, ulong salt)
    {
        long count = Cases(cases);
        using var dir = new TempDir();
        int built = 0;
        for (long i = 0; i < count; i++)
        {
            ulong h = Seed ^ (salt * 0xA24BAED4963EE407UL) ^ ((ulong)i * 0x9FB21C651E98DF25UL);
            var rng = new SplitMix64(new SplitMix64(h).Next());
            byte[] file = Make(rng, 0);
            FastaOptions options = Options(rng) with { RecordTable = rng.NextInt(2) == 0 };
            FastaParse expected = FastaReference.Parse(file, options);
            if (expected.Error is not null || expected.Text.Length == 0) continue;
            SesaBuildOptions o = SesaRun.Tiny((int)(i % 17)) with { MeasureRss = false };
            IngestBuild.Built text = IngestBuild.FromText(dir, expected.Text, o, $"t{i}");
            IngestBuild.Built viaFile = IngestBuild.FromFasta(dir, file, options, o, $"f{i}");
            IngestBuild.AssertRuling8(text.Container, viaFile.Container, options.RecordTable, $"case {i} by file");
            var stream = new ChunkedStream(file, 1 + rng.NextInt(40));
            IngestBuild.Built viaStream = IngestBuild.FromInput(dir, IIndexInput.FromStream(stream, options), o, $"s{i}");
            Assert.That(viaStream.Container, Is.EqualTo(viaFile.Container), $"case {i}: the stream gives the container of the file");
            if (options.RecordTable) Assert.That(IngestBuild.RecordsOf(viaFile.Container).Select(r => (r.NameText, r.Start, r.Length)), Is.EqualTo(expected.Records.Select(r => (r.NameText, r.Start, r.Length))), $"case {i}: the table");
            built++;
            foreach (string d in Directory.GetDirectories(dir.Path)) Directory.Delete(d, true);
            foreach (string f in Directory.GetFiles(dir.Path)) File.Delete(f);
        }
        Assert.That(built, Is.GreaterThan(count / 10), "most random inputs are valid FASTA with letters: the build path was exercised");
    }
}
