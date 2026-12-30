using System.Security.Cryptography;
using System.Text;
using NUnit.Framework;
using static Seqeron.Genomics.Chromosome.GenomeAssemblyAnalyzer;

namespace Seqeron.Genomics.Tests.Unit.Chromosome;

/// <summary>
/// ASSEMBLY-REPEAT-001 (R33a): WindowMasker counts of unit size above 12 (hash-only files can be converted and used), the
/// optimised formats without a 28-bit key limit. All hashes and intervals are the output of the installed
/// <c>windowmasker</c> (BLAST+ 2.12.0; <c>-mk_counts -unit u -smem m -sformat f</c>, <c>-convert</c>, <c>-ustat</c>) on the
/// deterministic corpus below; units 15/16 and keys of 28/29 bits (30/31 with
/// <c>--huge</c>) are checked by <c>tools/review/oracles/B10/windowmasker_large_units.py</c>.
/// </summary>
[TestFixture]
public class GenomeAssemblyAnalyzer_WindowMaskerLargeUnits_Tests
{
    private static List<(string Id, string Sequence)> Corpus()
    {
        long x = 33;
        char Base()
        {
            x = (x * 1103515245 + 12345) % (1L << 31);
            return "ACGT"[(int)((x >> 16) & 3)];
        }

        string Run(int n) => new(Enumerable.Range(0, n).Select(_ => Base()).ToArray());
        string repeat = Run(200);
        var result = new List<(string, string)>();
        for (int i = 0; i < 3; i++)
        {
            string head = Run(1500);
            result.Add(($"s{i}", head + string.Concat(Enumerable.Repeat(repeat, i + 2)) + string.Concat(Enumerable.Repeat("CAG", 60))));
        }

        return result;
    }

    private static string Sha(byte[] data) => Convert.ToHexString(SHA256.HashData(data)).ToLowerInvariant();

    private const WindowMaskerCountsFormat Ascii = WindowMaskerCountsFormat.Ascii, Binary = WindowMaskerCountsFormat.Binary,
        OAscii = WindowMaskerCountsFormat.OAscii, OBinary = WindowMaskerCountsFormat.OBinary;

    [TestCase(13, 4, "da1de819fe5a97c65e065521438d4a426f2470ebeccdc47efe6b19738217b4e0", "867866a4cf60090dbe773842b388f7e8abbcc2568c88e80bbb14edb14dafee29",
        "08c540192f37a1dacbba2c26574d04b4eafc56465d4b3d136b26b0af71e6d5b9", "da85a03b25ad2ed149af396d3e5fc8b55f218398c77e0ab383e8f64fb785e915",
        "399bbc79d1daba04213698fc6a200e64469c5d216e563849ee09609c3d9e72f8")]
    [TestCase(14, 16, "c387e1c395b6bd4ba1a975b3d32e219e80b7babcf5ae037767821f285b040727", "75e6e729cb69a0891bbb49c7909df3ce305941024b9645bba0301403ab512d41",
        "72b1828042f3ad570698c8a228bdbbd3c7df109fb3121eff8348ab36898fc30f", "5eef0ae24b52883a45b2bf70d37d079966a38555ea3e80e417bfbd4a94647082",
        "2903390240490cc46b3d5e6f38c75126c6d1331f42895aa9a8d8a30a5e0aa12a")]
    public void LargeUnit_MkCounts_Convert_AndUstat_MatchWindowMasker(
        int unit, int smem, string mkAscii, string convertedAscii, string binary, string oascii, string obinary)
    {
        var corpus = Corpus();
        var counts = GenerateWindowMaskerCounts(corpus, unit);
        Assert.Multiple(() =>
        {
            Assert.That(Sha(counts.ToBytes(Ascii, smem)), Is.EqualTo(mkAscii), "mk ascii");
            Assert.That(Sha(counts.ToBytes(Binary, smem)), Is.EqualTo(binary), "mk binary");
            Assert.That(Sha(counts.ToBytes(OAscii, smem)), Is.EqualTo(oascii), "mk oascii");
            Assert.That(Sha(counts.ToBytes(OBinary, smem)), Is.EqualTo(obinary), "mk obinary");
        });

        foreach (var source in new[] { OAscii, OBinary })
        {
            var read = ParseWindowMaskerCounts(counts.ToBytes(source, smem));
            var converted = ConvertWindowMaskerCounts(read);
            Assert.Multiple(() =>
            {
                Assert.That(Sha(converted.ToBytes(Ascii, smem)), Is.EqualTo(convertedAscii), $"{source} -> ascii");
                Assert.That(Sha(converted.ToBytes(Binary, smem)), Is.EqualTo(binary), $"{source} -> binary");
                Assert.That(Sha(converted.ToBytes(OAscii, smem)), Is.EqualTo(oascii), $"{source} -> oascii");
                Assert.That(Sha(converted.ToBytes(OBinary, smem)), Is.EqualTo(obinary), $"{source} -> obinary");
                Assert.That(read.Entries(), Is.EqualTo(counts.Entries()), $"{source} entries");
                Assert.That(read.UnitCount, Is.EqualTo(counts.UnitCount));
                Assert.That(FindRepetitiveRegions(corpus, counts: read).Select(h => $"{h.SequenceId}:{h.Start}-{h.End}"),
                    Is.EqualTo(new[] { "s0:1500-2079", "s1:1500-2279", "s2:1500-2479" }), $"-ustat {source}");
            });
        }
    }

    /// <summary>
    /// Unit 16 where the writer picks <c>roff = 32 - k</c>: units that differ only in the first or last base collide
    /// under every smaller offset.
    /// </summary>
    private static List<(string Id, string Sequence)> OffsetWrapCorpus(bool quad)
    {
        long x = 33;
        string Run(int n) => new(Enumerable.Range(0, n).Select(_ =>
        {
            x = (x * 1103515245 + 12345) % (1L << 31);
            return "ACGT"[(int)((x >> 16) & 3)];
        }).ToArray());

        string head = Run(600), repeat = Run(100), mid = Run(14);
        string[] units = quad
            ? ["A" + mid + "A", "G" + mid + "A", "C" + mid + "A", "A" + mid + "C"]
            : ["A" + mid + "A", "G" + mid + "A"];
        return
        [
            ("s0", head + repeat + repeat + repeat),
            ("s1", string.Join("N", units.SelectMany(u => new[] { u, u, u }))),
        ];
    }

    private static string ShaOfFile(WindowMaskerCounts counts, WindowMaskerCountsFormat format, int smem)
    {
        using var sha = SHA256.Create();
        using (var hashing = new CryptoStream(Stream.Null, sha, CryptoStreamMode.Write))
        using (var buffered = new BufferedStream(hashing, 1 << 20))
            counts.WriteTo(buffered, format, smem);
        return Convert.ToHexString(sha.Hash!).ToLowerInvariant();
    }

    /// <summary>
    /// F4150: at <c>roff + k = 32</c> the toolkit's <c>hash_code</c> shifts a 32-bit unit by 32, which the binary runs
    /// as a shift by 0. Hashes are the files of <c>windowmasker -mk_counts -unit 16 -smem 129</c> (key 25 bits, offset 7,
    /// 2 collision bits; a 128 MiB table).
    /// </summary>
    [Test]
    public void OffsetPlusKeyOf32Bits_SmallSmem_MatchesWindowMasker()
    {
        var corpus = OffsetWrapCorpus(quad: true);
        var counts = GenerateWindowMaskerCounts(corpus, 16);
        using var file = new MemoryStream();
        counts.WriteTo(file, OAscii, 129);
        Assert.That(Sha(file.ToArray()), Is.EqualTo("9920f4522c00b185a1d3c6b7ca9c5a4fcdbdbcead13fcbd5b5078a1ceea0fdeb"));

        file.Position = 0;
        var read = ReadWindowMaskerCounts(file);
        Assert.Multiple(() =>
        {
            Assert.That(counts.UnitCount, Is.EqualTo(89));
            // The values table keeps 7 bits of the secondary key: -convert of the real tool writes 88 of the 89 units.
            Assert.That(read.UnitCount, Is.EqualTo(88));
            Assert.That(read.Entries(), Is.SubsetOf(counts.Entries()));
            Assert.That(FindRepetitiveRegions(corpus, counts: read).Select(h => $"{h.SequenceId}:{h.Start}-{h.End}"),
                Is.EqualTo(new[] { "s0:600-899" }), "-ustat");
        });
    }

    /// <summary>F4150 at the default <c>-smem 512</c> (key 27 bits, offset 5); a 512 MiB table.</summary>
    [Test]
    [Explicit("512 MiB hash table, about 270 MB of oascii text")]
    public void OffsetPlusKeyOf32Bits_DefaultSmem_MatchesWindowMasker()
    {
        var counts = GenerateWindowMaskerCounts(OffsetWrapCorpus(quad: false), 16);
        Assert.Multiple(() =>
        {
            Assert.That(ShaOfFile(counts, OAscii, 512), Is.EqualTo("366340f51ee3c84ed088007707b264cbd9970822e4f35cc5792248c771788437"));
            Assert.That(ShaOfFile(counts, OBinary, 512), Is.EqualTo("a2143acb32558646d378fee268e24bc87774b8029d047e8fbad87b1111763caf"));
        });
    }

    [Test]
    public void ReadWindowMaskerCounts_Stream_ReadsEveryFormat_AndWriteToEqualsToBytes()
    {
        var counts = GenerateWindowMaskerCounts(Corpus(), 8, metadata: "note");
        foreach (var format in new[] { Ascii, Binary, OAscii, OBinary })
        {
            using var file = new MemoryStream();
            file.Write("xx"u8);
            counts.WriteTo(file, format, 1);
            Assert.That(file.ToArray().Skip(2), Is.EqualTo(counts.ToBytes(format, 1)));
            file.Position = 2;
            var read = ReadWindowMaskerCounts(file);
            Assert.That((read.UnitSize, read.THigh, read.Metadata, read.SourceFormat), Is.EqualTo((8, counts.THigh, "note", format)));
            Assert.That(read.Entries(), Is.EqualTo(counts.Entries()));
        }
    }

    [Test]
    public void Smem_WrapsAtSixteenBits_AsTheToolkit()
    {
        var counts = GenerateWindowMaskerCounts(Corpus(), 10);
        Assert.Multiple(() =>
        {
            Assert.That(counts.ToOBinary(65536 + 512), Is.EqualTo(counts.ToOBinary(512)));
            Assert.Throws<InvalidOperationException>(() => counts.ToOAscii(65536), "Uint2 0: 'insufficient memory'");
        });
    }

    [Test]
    public void TruncatedOptimisedFiles_Throw()
    {
        var counts = GenerateWindowMaskerCounts(Corpus(), 8);
        byte[] bin = counts.ToOBinary(1);
        string text = Encoding.ASCII.GetString(counts.ToBytes(OAscii, 1));
        Assert.Multiple(() =>
        {
            Assert.Throws<InvalidDataException>(() => ParseWindowMaskerCounts(bin.AsSpan(0, bin.Length / 2).ToArray()));
            Assert.Throws<InvalidDataException>(() => ParseWindowMaskerCounts(text[..(text.Length / 2)]));
            Assert.Throws<ArgumentException>(() => ReadWindowMaskerCounts(new NonSeekable()));
        });
    }

    private sealed class NonSeekable : MemoryStream
    {
        public override bool CanSeek => false;
    }
}
