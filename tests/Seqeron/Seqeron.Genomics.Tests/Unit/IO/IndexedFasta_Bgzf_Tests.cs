// IO-FAIDX-001 — Indexed FASTA/FASTQ: BGZF input and .gzi random access (research-grade, alpha, not for clinical or diagnostic use)
// Evidence: docs/Evidence/IO-FAIDX-001-Evidence.md
// TestSpec: tests/TestSpecs/IO-FAIDX-001.md
// Sources:
//   - htslib bgzf.c (bgzf_index_dump_hfile, bgzf_index_load_hfile, bgzf_useek, bgzf_read_block): https://raw.githubusercontent.com/samtools/htslib/1.19/bgzf.c
//   - htslib faidx.c (fai_build3_core, fai_load3_core): https://raw.githubusercontent.com/samtools/htslib/1.19/faidx.c
//   - htslib hts.h (HTS_POS_MAX) / hts.c (hts_parse_region)
//   - Oracle: tools/review/oracles/B27/iofaidx_oracle.py (samtools / htslib / bgzip 1.19), rows "bgzf" and "gzip"
using System.Buffers.Binary;
using System.Text;
using System.Text.Json;

namespace Seqeron.Genomics.Tests.Unit.IO;

[TestFixture]
public class IndexedFasta_Bgzf_Tests
{
    private sealed record BgzfCase(string Id, byte[] Data, string Fai, byte[] Gzi, IReadOnlyList<(string Region, string Seq)> Fetches);

    private static readonly string[] CaseIds = ["split_records", "empty_blocks", "no_eof_marker", "fastq_split", "bgzip_multiblock"];

    private static JsonElement Row(string kind, string id) => OracleData.ReadRows("samtools_faidx_oracle.jsonl")
        .Single(r => r.GetProperty("row").GetString() == kind && r.GetProperty("id").GetString() == id);

    private static BgzfCase Case(string id)
    {
        var row = Row("bgzf", id);
        return new BgzfCase(id,
            row.GetProperty("data").GetBytesFromBase64(),
            row.GetProperty("fai").GetString()!,
            row.GetProperty("gzi").GetBytesFromBase64(),
            row.GetProperty("fetches").EnumerateArray()
                .Select(f => (f.GetProperty("region").GetString()!, f.GetProperty("seq").GetString()!))
                .ToList());
    }

    /// <summary>A stream that returns at most one byte per read, as a network or pipe-backed stream may.</summary>
    private sealed class TrickleStream(byte[] data) : MemoryStream(data, writable: false)
    {
        public override int Read(byte[] buffer, int offset, int count) => base.Read(buffer, offset, Math.Min(count, 1));

        public override int Read(Span<byte> buffer) => base.Read(buffer[..Math.Min(buffer.Length, 1)]);
    }

    #region BuildIndex and GziIndex on BGZF input

    // M23 - samtools indexes a BGZF file by the offsets of the uncompressed text (faidx.c fai_build3_core).
    [TestCaseSource(nameof(CaseIds))]
    public void BuildIndex_Bgzf_EqualsSamtoolsFai(string id)
    {
        var oracle = Case(id);

        var index = IndexedFasta.BuildIndex(new MemoryStream(oracle.Data));

        Assert.That(IndexedFasta.WriteFai(index), Is.EqualTo(oracle.Fai), $"samtools faidx {id}");
    }

    // M24 - .gzi bytes: count, then (compressed, uncompressed) offset of every non-empty block but the first,
    // little-endian uint64 (bgzf.c bgzf_index_dump_hfile; bgzf_read_block skips empty blocks).
    [TestCaseSource(nameof(CaseIds))]
    public void GziIndex_Build_WritesTheSamtoolsBytes(string id)
    {
        var oracle = Case(id);
        using var written = new MemoryStream();

        GziIndex.Build(new MemoryStream(oracle.Data)).Write(written);

        Assert.That(written.ToArray(), Is.EqualTo(oracle.Gzi), $"samtools .gzi {id}");
    }

    // M24 - reading samtools' .gzi and writing it again gives the same bytes (bgzf_index_load_hfile).
    [TestCaseSource(nameof(CaseIds))]
    public void GziIndex_Read_RoundTripsSamtoolsBytes(string id)
    {
        var oracle = Case(id);
        using var written = new MemoryStream();

        var gzi = GziIndex.Read(new MemoryStream(oracle.Gzi));
        gzi.Write(written);

        Assert.Multiple(() =>
        {
            Assert.That(written.ToArray(), Is.EqualTo(oracle.Gzi), $"round trip {id}");
            Assert.That(gzi.Entries, Has.Count.EqualTo((oracle.Gzi.Length - 8) / 16), "one entry per 16 bytes");
        });
    }

    // M24 - hand computation: blocks of 3, 13, 13, 10, 1 bytes at compressed offsets 0, 31, 68, 106, 142 (oracle script
    // sizes) give uncompressed offsets 3, 16, 29, 39.
    [Test]
    public void GziIndex_Build_ListsBlockStartOffsets()
    {
        var entries = GziIndex.Build(new MemoryStream(Case("split_records").Data)).Entries;

        Assert.That(entries.Select(e => e.UncompressedOffset), Is.EqualTo(new long[] { 3, 16, 29, 39 }), "bgzf.c");
    }

    // S14 - a .gzi shorter than its count, a count that cannot be true and descending offsets are refused.
    [Test]
    public void GziIndex_Read_Malformed_ThrowsInvalidData()
    {
        static byte[] Words(params ulong[] values)
        {
            var bytes = new byte[values.Length * 8];
            for (int i = 0; i < values.Length; i++)
                BinaryPrimitives.WriteUInt64LittleEndian(bytes.AsSpan(i * 8), values[i]);
            return bytes;
        }

        byte[][] malformed =
        [
            [], [1, 0], Words(1), Words(2, 31, 3), Words(ulong.MaxValue), Words(1, ulong.MaxValue, 3),
            Words(1, 31, ulong.MaxValue), Words(2, 68, 16, 31, 3),
        ];

        Assert.Multiple(() =>
        {
            foreach (byte[] bytes in malformed)
            {
                Assert.That(() => GziIndex.Read(new MemoryStream(bytes)), NUnit.Framework.Throws.TypeOf<InvalidDataException>(),
                    $"bgzf_index_load_hfile fails: {Convert.ToHexString(bytes)}");
            }
        });
    }

    #endregion

    #region Fetch from BGZF

    // M25 - regions that cross, start and end on block boundaries, with samtools' .gzi (bgzf_useek).
    [TestCaseSource(nameof(CaseIds))]
    public void Fetch_BgzfWithSamtoolsGzi_EqualsSamtools(string id)
    {
        var oracle = Case(id);
        var fasta = new IndexedFasta(new MemoryStream(oracle.Data), IndexedFasta.ReadFai(oracle.Fai),
            GziIndex.Read(new MemoryStream(oracle.Gzi)));

        Assert.Multiple(() =>
        {
            foreach (var (region, seq) in oracle.Fetches)
                Assert.That(fasta.Fetch(region), Is.EqualTo(seq), $"samtools faidx {id} {region}");
            // Backwards again: the position of the previous fetch must not matter.
            foreach (var (region, seq) in oracle.Fetches.Reverse())
                Assert.That(fasta.Fetch(region), Is.EqualTo(seq), $"samtools faidx {id} {region} (second pass)");
        });
    }

    // M25 - without a .gzi the block offsets are computed, as samtools creates a missing .gzi (fai_load3_core).
    [TestCaseSource(nameof(CaseIds))]
    public void Fetch_BgzfWithoutGzi_EqualsSamtools(string id)
    {
        var oracle = Case(id);
        var fasta = new IndexedFasta(new MemoryStream(oracle.Data), IndexedFasta.ReadFai(oracle.Fai));

        Assert.Multiple(() =>
        {
            foreach (var (region, seq) in oracle.Fetches)
                Assert.That(fasta.Fetch(region), Is.EqualTo(seq), $"samtools faidx {id} {region}");
        });
    }

    // S15 - a .gzi that omits blocks still locates the bytes (the reader runs forward from the last listed block).
    [Test]
    public void Fetch_BgzfSparseGzi_ReadsForward()
    {
        var oracle = Case("bgzip_multiblock");
        var fasta = new IndexedFasta(new MemoryStream(oracle.Data), IndexedFasta.ReadFai(oracle.Fai), new GziIndex([]));

        Assert.Multiple(() =>
        {
            foreach (var (region, seq) in oracle.Fetches)
                Assert.That(fasta.Fetch(region), Is.EqualTo(seq), $"samtools faidx {region}");
        });
    }

    // S16 - partial reads: every read returns one byte (plain and BGZF, index construction and fetch).
    [Test]
    public void BuildIndexAndFetch_OneBytePerRead_EqualsSamtools()
    {
        var oracle = Case("split_records");
        var plain = IndexedFastaOracle.Case("basic_uneven_last");

        var compressed = new IndexedFasta(new TrickleStream(oracle.Data), IndexedFasta.BuildIndex(new TrickleStream(oracle.Data)));
        var text = new IndexedFasta(new TrickleStream(Encoding.ASCII.GetBytes(plain.Content)),
            IndexedFasta.BuildIndex(new TrickleStream(Encoding.ASCII.GetBytes(plain.Content))));

        Assert.Multiple(() =>
        {
            foreach (var (region, seq) in oracle.Fetches)
                Assert.That(compressed.Fetch(region), Is.EqualTo(seq), $"samtools faidx {region}");
            Assert.That(text.Fetch("chr2"), Is.EqualTo("TTTTCCCCGGAAAAC"), "oracle basic_uneven_last");
        });
    }

    // M26 - plain gzip has no blocks to seek to; samtools: "Cannot index files compressed with gzip, please use bgzip".
    [Test]
    public void PlainGzip_IsRefused()
    {
        var row = Row("gzip", "plain_gzip");
        byte[] data = row.GetProperty("data").GetBytesFromBase64();

        Assert.Multiple(() =>
        {
            Assert.That(row.GetProperty("status").GetString(), Is.EqualTo("error"), "oracle precondition");
            Assert.That(() => IndexedFasta.BuildIndex(new MemoryStream(data)),
                NUnit.Framework.Throws.TypeOf<FormatException>().With.Message.Contains("bgzip"), "faidx.c fai_build3_core");
            Assert.That(() => new IndexedFasta(new MemoryStream(data), []),
                NUnit.Framework.Throws.ArgumentException.With.Message.Contains("bgzip"), "no random access into gzip");
            Assert.That(() => GziIndex.Build(new MemoryStream(data)), NUnit.Framework.Throws.TypeOf<InvalidDataException>(),
                "not BGZF");
        });
    }

    // S17 - a .gzi given for an uncompressed file, truncated BGZF data and an index that reaches past the end.
    [Test]
    public void Fetch_BgzfErrors_AreReported()
    {
        var oracle = Case("split_records");
        var index = IndexedFasta.ReadFai(oracle.Fai);
        byte[] truncated = oracle.Data[..90];
        var tooLong = new[] { index[0] with { Length = 1_000_000_000 } };

        Assert.Multiple(() =>
        {
            Assert.That(() => new IndexedFasta(new MemoryStream(">a\nAC\n"u8.ToArray()), [], new GziIndex([])),
                NUnit.Framework.Throws.ArgumentException, "a .gzi belongs to a BGZF file");
            Assert.That(() => new IndexedFasta(new MemoryStream(truncated), index, GziIndex.Read(new MemoryStream(oracle.Gzi))).Fetch("b"),
                NUnit.Framework.Throws.TypeOf<InvalidDataException>(), "truncated block");
            Assert.That(() => new IndexedFasta(new MemoryStream(oracle.Data), tooLong).Fetch("a"),
                NUnit.Framework.Throws.TypeOf<InvalidDataException>(), "faidx.c fai_retrieve: unexpected end of file");
            Assert.That(() => GziIndex.Build(null!), NUnit.Framework.Throws.ArgumentNullException, "ASSUMPTION A1");
            Assert.That(() => GziIndex.Read(null!), NUnit.Framework.Throws.ArgumentNullException, "ASSUMPTION A1");
            Assert.That(() => new GziIndex(null!), NUnit.Framework.Throws.ArgumentNullException, "ASSUMPTION A1");
        });
    }

    #endregion

    #region Region coordinates and names at the limits of htslib

    // M27 - an open-ended region ends at HTS_POS_MAX = (INT_MAX << 32) | INT_MAX = 9223372034707292159 (hts.h); a start
    // beyond it is refused (hts.c "*beg >= *end"). Outcomes confirmed with samtools faidx 1.19.2.
    [Test]
    public void Fetch_StartAtTheCoordinateLimit_FollowsHtsPosMax()
    {
        const string content = ">s\nACGT\n";
        var fasta = new IndexedFasta(new MemoryStream(Encoding.ASCII.GetBytes(content)), IndexedFasta.BuildIndex(content));

        Assert.Multiple(() =>
        {
            Assert.That(fasta.Fetch("s:9223372034707292159"), Is.Empty, "samtools: zero length sequence, exit 0");
            Assert.That(fasta.Fetch("s:1-9223372036854775807"), Is.EqualTo("ACGT"), "samtools: whole sequence");
            foreach (string region in new[] { "s:9223372034707292160", "s:9223372036854775807-", "s:99999999999999999999" })
                Assert.That(() => fasta.Fetch(region), NUnit.Framework.Throws.ArgumentException, $"samtools exit 1: {region}");
        });
    }

    // S18 - htslib keeps names as C strings: a NUL ends the name, so the second record is a duplicate.
    // Oracle: samtools faidx 1.19.2 writes the single line "a 4 5 4 5" for these bytes.
    [Test]
    public void BuildIndex_NulInName_EndsTheName()
    {
        var index = IndexedFasta.BuildIndex(">a\0x\nACGT\n>a\nAC\n");

        Assert.That(IndexedFasta.WriteFai(index), Is.EqualTo("a\t4\t5\t4\t5\n"), "samtools faidx 1.19.2");
    }

    // S19 - a name that is not UTF-8 cannot be held in a .NET string without changing it (two such names would even
    // collide), so it is refused; samtools keeps the bytes (deliberate deviation).
    [Test]
    public void BuildIndex_NameNotUtf8_ThrowsFormatException()
    {
        using var stream = new MemoryStream([(byte)'>', 0x80, (byte)'\n', (byte)'A', (byte)'\n', (byte)'>', 0x81, (byte)'\n', (byte)'C', (byte)'\n']);

        Assert.That(() => IndexedFasta.BuildIndex(stream),
            NUnit.Framework.Throws.TypeOf<FormatException>().With.Message.Contains("UTF-8"), "ASSUMPTION A8");
    }

    #endregion
}
