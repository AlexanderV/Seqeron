using System.Buffers.Binary;
using SuffixTree.Esa.External;
using SuffixTree.Esa.Tests.Large;

namespace SuffixTree.Esa.Tests.External;

/// <summary>
/// Work package S2.8: the damage of every section that the structure pass reads (the text, the counts, the suffix array, the LCP array and its overflow list, the child table, PSI, the RMQ levels, BUILD_INFO, the statistics of the header), sealed again so that only the
/// Structure level sees it, on a container of 1,800 symbols that has all of them (an overflow list among them), at both widths of the stored position and at chunks of 1,000, 64 and 7 positions with a stack of 3 frames: the damage is found in whichever stage reads
/// the section, never accepted, and the work directory is left empty. The corpus of <see cref="StructureDamageCorpusTests"/> is the exhaustive one per section; this is the one over every kind.
/// </summary>
[TestFixture]
public class StructureEverySectionTests
{
    [TearDown]
    public void RestoreTuning() => SesaVerifierTuning.Reset();

    private static byte[] Image(int width)
    {
        byte[] image = SesaTestFile.Image(LcpChildCase.Of(Width5Texts.Overflow1800), psi: true, codec: ChildCodec.Packed, rmq: true);
        return width == 5 ? Sesa5Encoder.Encode(image) : image;
    }

    private static ulong Get(byte[] image, OracleSection s, long index, int bytes) => bytes == 5 ? Sesa5Image.Pos40At(image, s.Offset, index) : BinaryPrimitives.ReadUInt32LittleEndian(image.AsSpan((int)(s.Offset + (4 * index))));

    private static void Put(byte[] image, OracleSection s, long index, ulong value, int bytes)
    {
        for (int j = 0; j < bytes; j++) image[s.Offset + (bytes * index) + j] = (byte)(value >> (8 * j));
    }

    private static unsafe void Open(byte[] image, string work)
    {
        fixed (byte* p = image)
        {
            using SesaFile file = SesaFile.FromMemory(p, image.Length, new EsaOpenOptions { Validation = EsaValidationLevel.Structure, VerifyTextSha256 = true, WorkDirectory = work });
        }
    }

    [Test]
    public void TheValidContainer_IsAccepted_AtEveryChunk([Values(4, 5)] int width, [Values(1_000, 64, 7)] int chunk)
    {
        using var dir = new TempDir();
        SesaVerifierTuning.ChunkSymbols = chunk;
        SesaVerifierTuning.StackEntries = 3;
        SesaVerifierTuning.TupleBufferBytes = 120;
        byte[] image = Image(width);
        Assert.That(SesaOracle.FromBytes(image).Find(SesaFormat.KindLcpOverflow), Is.Not.Null, "the text has an overflow list");
        Assert.DoesNotThrow(() => Open(image, dir.Sub("work")));
    }

    [Test]
    public void TheDamageOfEverySection_IsRefused_ByTheStructureLevel_AtBothWidths_AndEveryChunk([Values(4, 5)] int width, [Values(1_000, 64, 7)] int chunk)
    {
        using var dir = new TempDir();
        string work = dir.Sub("work");
        SesaVerifierTuning.ChunkSymbols = chunk;
        SesaVerifierTuning.StackEntries = 3;
        SesaVerifierTuning.TupleBufferBytes = 120;
        byte[] image = Image(width);
        SesaOracle oracle = SesaOracle.FromBytes(image);
        OracleSection sa = oracle.Get(SesaFormat.KindSa), child = oracle.Get(SesaFormat.KindChild), psi = oracle.Get(SesaFormat.KindPsi), lcp = oracle.Get(SesaFormat.KindLcp), overflow = oracle.Get(SesaFormat.KindLcpOverflow), rmq = oracle.Get(SesaFormat.KindRmq);
        OracleSection counts = oracle.Get(SesaFormat.KindCounts), text = oracle.Get(SesaFormat.KindText), info = oracle.Get(SesaFormat.KindBuildInfo);
        long n = Width5Texts.Overflow1800.Length;
        var cases = new List<(string Label, Action<byte[]> Damage)>
        {
            ("SA[0] is not n", i => Put(i, sa, 0, 3, width)),
            ("a position twice", i => Put(i, sa, 700, Get(i, sa, 699, width), width)),
            ("a position above n", i => Put(i, sa, 5, (ulong)n + 3, width)),
            ("two neighbours swapped", i => { ulong a = Get(i, sa, 900, width), b = Get(i, sa, 901, width); Put(i, sa, 900, b, width); Put(i, sa, 901, a, width); }),
            ("a child cell raised", i => Put(i, child, 600, Get(i, child, 600, width) + 1, width)),
            ("a child cell set where the scan defines none", i => Put(i, child, Enumerable.Range(1, 1_800).First(k => Get(i, child, k, width) == 0), 1, width)),
            ("PSI[0] is not 0", i => Put(i, psi, 0, 1, width)),
            ("a PSI entry", i => Put(i, psi, 1_234, Get(i, psi, 1_234, width) ^ 1, width)),
            ("the primary row of PSI", i => BinaryPrimitives.WriteInt64LittleEndian(i.AsSpan(128 + (64 * psi.Index) + 40), psi.Param0 + 1)),
            ("an LCP value of the base array", i => i[lcp.Offset + 300]++),
            ("an LCP value that is an escape", i => i[lcp.Offset + Enumerable.Range(2, 1_800).First(k => i[lcp.Offset + k] == 255)] = 254),
            ("the value of a pair of the overflow list", i => Put(i, overflow, 1, Get(i, overflow, 1, width) + 1, width)),
            ("the rank of a pair of the overflow list", i => Put(i, overflow, 0, Get(i, overflow, 0, width) + 1, width)),
            ("an RMQ entry of level 0", i => Put(i, rmq, 3, Get(i, rmq, 3, width) + 1, width)),
            ("an RMQ entry of the top level", i => Put(i, rmq, oracle.Get(SesaFormat.KindRmq).Count - 1, Get(i, rmq, oracle.Get(SesaFormat.KindRmq).Count - 1, width) + 1, width)),
            ("a symbol of the text", i => i[text.Offset + 11] ^= 0x40),
            ("COUNTS (one more of a letter, one less of the next)", i => { Span<byte> a = i.AsSpan((int)counts.Offset, 8), b = i.AsSpan((int)counts.Offset + 8, 8); BinaryPrimitives.WriteUInt64LittleEndian(a, BinaryPrimitives.ReadUInt64LittleEndian(a) + 1); BinaryPrimitives.WriteUInt64LittleEndian(b, BinaryPrimitives.ReadUInt64LittleEndian(b) - 1); }),
            ("BUILD_INFO is not UTF-8", i => i[info.Offset] = 0xFF),
            ("the node count", i => BinaryPrimitives.WriteInt64LittleEndian(i.AsSpan(24), BinaryPrimitives.ReadInt64LittleEndian(i.AsSpan(24)) + 1)),
            ("the node count, one less", i => BinaryPrimitives.WriteInt64LittleEndian(i.AsSpan(24), BinaryPrimitives.ReadInt64LittleEndian(i.AsSpan(24)) - 1)),
            ("LRS_DEPTH", i => BinaryPrimitives.WriteInt64LittleEndian(i.AsSpan(56), BinaryPrimitives.ReadInt64LittleEndian(i.AsSpan(56)) - 1)),
            ("LRS_RANK", i => BinaryPrimitives.WriteInt64LittleEndian(i.AsSpan(64), BinaryPrimitives.ReadInt64LittleEndian(i.AsSpan(64)) + 1)),
        };
        foreach ((string label, Action<byte[]> damage) in cases)
        {
            byte[] damaged = (byte[])image.Clone();
            damage(damaged);
            SesaTestFile.Reseal(damaged);
            Assert.Throws<InvalidDataException>(() => Open(damaged, work), $"width {width}, chunk {chunk}: {label}");
        }
        Assert.That(Directory.Exists(work) ? Directory.GetFileSystemEntries(work) : [], Is.Empty, "the work directory is left as it was");
    }
}
