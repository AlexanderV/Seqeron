using System.Buffers.Binary;
using System.Text;
using SuffixTree.Esa.External;
using SuffixTree.Esa.Tests.External;

namespace SuffixTree.Esa.Tests.Ingest;

/// <summary>
/// An independent encoder and decoder of the DOCMAP payload (ADR-005 section 7.2, "The byte layout of DOCMAP"), written from the layout and nothing else: no type of the product is used. For <c>r</c> records and a position width <c>w</c> the payload is the <c>r</c> starts,
/// the <c>r + 1</c> offsets of the names (the last is the size of the name area) and the name area, every number little endian in <c>w</c> bytes, and at <c>w = 5</c> three zero bytes of padding.
/// </summary>
internal static class DocMapOracle
{
    internal static long Length(long records, long namesBytes, int w) => (w * ((2 * records) + 1)) + namesBytes + (w == 5 ? 3 : 0);

    internal static void Put(Span<byte> at, long value, int w)
    {
        for (int j = 0; j < w; j++) at[j] = (byte)(value >> (8 * j));
    }

    internal static long Get(ReadOnlySpan<byte> at, int w)
    {
        long v = 0;
        for (int j = w - 1; j >= 0; j--) v = (v << 8) | at[j];
        return v;
    }

    internal static byte[] Encode(IReadOnlyList<FastaRecord> records, int w = 4)
    {
        long names = records.Sum(r => (long)r.Name.Length);
        var payload = new byte[Length(records.Count, names, w)];
        long nameOffset = 0;
        for (int i = 0; i < records.Count; i++)
        {
            Put(payload.AsSpan(w * i), records[i].Start, w);
            Put(payload.AsSpan(w * (records.Count + i)), nameOffset, w);
            records[i].Name.CopyTo(payload, (w * ((2 * records.Count) + 1)) + (int)nameOffset);
            nameOffset += records[i].Name.Length;
        }
        Put(payload.AsSpan(w * (2 * records.Count)), nameOffset, w);
        return payload;
    }

    /// <summary>The records of a payload (the length of a record from the next start, or <paramref name="textLength"/> for the last).</summary>
    internal static List<FastaRecord> Decode(ReadOnlySpan<byte> payload, long count, int w, long namesBytes, long textLength)
    {
        long areaAt = w * ((2 * count) + 1);
        var list = new List<FastaRecord>();
        for (long i = 0; i < count; i++)
        {
            long start = Get(payload[(int)(w * i)..], w);
            long next = i + 1 < count ? Get(payload[(int)(w * (i + 1))..], w) : textLength;
            long from = Get(payload[(int)(w * (count + i))..], w), to = Get(payload[(int)(w * (count + i + 1))..], w);
            list.Add(new FastaRecord(payload.Slice((int)(areaAt + from), (int)(to - from)).ToArray(), start, next - start));
        }
        _ = namesBytes;
        return list;
    }
}

/// <summary>Builds containers from FASTA (through <see cref="SesaBuilder.Build(IIndexInput, string, SesaBuildOptions)"/>) and from the cleaned text (the text path), and compares them by the rule of the package.</summary>
internal static class IngestBuild
{
    internal sealed record Built(string Target, byte[] Container, SesaBuildResult Result, string OutDir, string Work);

    internal static byte[] ReadAll(string path)
    {
        using var fs = new FileStream(path, FileMode.Open, FileAccess.Read, FileShare.ReadWrite | FileShare.Delete);
        var bytes = new byte[fs.Length];
        fs.ReadExactly(bytes);
        return bytes;
    }

    private static string Fresh(TempDir dir, string prefix, string tag, out string target)
    {
        string outDir = dir.Sub($"{prefix}-out{tag}");
        Directory.CreateDirectory(outDir);
        target = Path.Combine(outDir, "index.sesa");
        return outDir;
    }

    /// <summary>The container of the text file of <paramref name="cleaned"/> (the text path, as it is today).</summary>
    internal static Built FromText(TempDir dir, byte[] cleaned, SesaBuildOptions options, string tag = "")
    {
        string input = dir.File($"clean{tag}.txt");
        File.WriteAllBytes(input, cleaned);
        string outDir = Fresh(dir, "text", tag, out string target);
        SesaBuildResult r = SesaBuilder.Build(input, target, options);
        return new Built(target, ReadAll(target), r, outDir, string.Empty);
    }

    /// <summary>The container of a FASTA file made from <paramref name="fasta"/>.</summary>
    internal static Built FromFasta(TempDir dir, byte[] fasta, FastaOptions fastaOptions, SesaBuildOptions options, string tag = "")
    {
        string input = dir.File($"in{tag}.fa");
        File.WriteAllBytes(input, fasta);
        string outDir = Fresh(dir, "fasta", tag, out string target);
        string work = dir.Sub($"work{tag}");
        Directory.CreateDirectory(work);
        SesaBuildResult r = SesaBuilder.Build(IIndexInput.FromFasta(input, fastaOptions), target, options with { WorkDirectory = work });
        return new Built(target, ReadAll(target), r, outDir, work);
    }

    /// <summary>The container of any input (a stream, memory).</summary>
    internal static Built FromInput(TempDir dir, IIndexInput input, SesaBuildOptions options, string tag = "")
    {
        string outDir = Fresh(dir, "any", tag, out string target);
        string work = dir.Sub($"work{tag}");
        Directory.CreateDirectory(work);
        SesaBuildResult r = SesaBuilder.Build(input, target, options with { WorkDirectory = work });
        return new Built(target, ReadAll(target), r, outDir, work);
    }

    /// <summary>
    /// The reading of the identity gate (ruling 8 of the package): with <paramref name="table"/> false the container of the FASTA is, the whole file, the container of the cleaned text; with it true every other section is byte for byte the section of the container of the
    /// cleaned text (payload and the CRC of its entry, and every other field of its entry but the offset), and the header differs only in the version word (minor 1), the section count (one more), the section table (the entry of DOCMAP; the offsets of the sections after it),
    /// FILE_SIZE and the header CRC. Nothing outside the sections is anything but zero.
    /// </summary>
    internal static void AssertRuling8(byte[] fromText, byte[] fromFasta, bool table, string label)
    {
        if (!table)
        {
            Assert.That(fromFasta.AsSpan().SequenceEqual(fromText), Is.True, $"{label}: without the table the container is byte for byte the container of the cleaned text");
            return;
        }
        SesaOracle a = SesaOracle.FromBytes(fromText), b = SesaOracle.FromBytes(fromFasta);
        Assert.That((a.VersionMajor, a.VersionMinor, b.VersionMajor, b.VersionMinor), Is.EqualTo((1, 0, 1, 1)), $"{label}: minor 0 without DOCMAP, 1 with it");
        Assert.That(b.SectionCount, Is.EqualTo(a.SectionCount + 1), $"{label}: one section more");
        Assert.That(b.Page.AsSpan(0, 8).SequenceEqual(a.Page.AsSpan(0, 8)), Is.True, $"{label}: magic");
        Assert.That(b.Page.AsSpan(8, 2).SequenceEqual(a.Page.AsSpan(8, 2)), Is.True, $"{label}: major");
        Assert.That(b.Page.AsSpan(12, 4).SequenceEqual(a.Page.AsSpan(12, 4)), Is.True, $"{label}: endian probe");
        Assert.That(b.Page.AsSpan(16, 8).SequenceEqual(a.Page.AsSpan(16, 8)), Is.True, $"{label}: TEXT_LEN");
        Assert.That(b.Page.AsSpan(24, 8).SequenceEqual(a.Page.AsSpan(24, 8)), Is.True, $"{label}: NODE_COUNT");
        Assert.That(b.Page.AsSpan(40, 8).SequenceEqual(a.Page.AsSpan(40, 8)), Is.True, $"{label}: SECTION_TABLE_OFFSET");
        Assert.That(b.Page.AsSpan(52, 4).SequenceEqual(a.Page.AsSpan(52, 4)), Is.True, $"{label}: SECTION_ENTRY_SIZE");
        Assert.That(b.Page.AsSpan(56, 120 - 56).SequenceEqual(a.Page.AsSpan(56, 120 - 56)), Is.True, $"{label}: LRS_DEPTH, LRS_RANK, POS_WIDTH, SIGMA, TEXT_SHA256, BUILD_FLAGS, the reserved bytes");
        Assert.That(b.Page.AsSpan(120, 4).SequenceEqual(a.Page.AsSpan(120, 4)), Is.True, $"{label}: reserved word");
        Assert.That(b.FileSize, Is.EqualTo(fromFasta.Length), $"{label}: FILE_SIZE");
        Assert.That(b.HeaderCrc, Is.EqualTo(b.ExpectedHeaderCrc()), $"{label}: HEADER_CRC32C");

        List<OracleSection> sa = a.Sections, sb = b.Sections;
        Assert.That(sb.Select(s => s.Kind).Where(k => k != 14), Is.EqualTo(sa.Select(s => s.Kind)), $"{label}: the other sections, in the same order");
        int docAt = sb.FindIndex(s => s.Kind == 14);
        Assert.That(docAt, Is.GreaterThan(0), $"{label}: a DOCMAP section");
        Assert.That(sb[docAt - 1].Kind, Is.EqualTo(13), $"{label}: DOCMAP follows COUNTS");
        Assert.That(sb[docAt + 1].Kind, Is.EqualTo(3), $"{label}: and precedes SA");
        OracleSection doc = sb[docAt];
        Assert.That((doc.Flags, doc.ElemWidth, doc.Codec, doc.Param1, doc.Reserved), Is.EqualTo((2, 4, 1, 0L, 0u)), $"{label}: DOCMAP entry: HAS_CRC, REQUIRED clear, width 4, codec 1");
        Assert.That(doc.Length, Is.EqualTo(DocMapOracle.Length(doc.Count, doc.Param0, 4)), $"{label}: DOCMAP LENGTH");
        Assert.That(doc.Crc, Is.EqualTo(SesaOracle.Crc32cBitwise(b.Payload(doc))), $"{label}: DOCMAP CRC");
        foreach (OracleSection s in sa)
        {
            OracleSection t = sb.Single(x => x.Kind == s.Kind);
            Assert.That((t.Flags, t.Length, t.Count, t.ElemWidth, t.Codec, t.Param0, t.Param1, t.Crc, t.Reserved), Is.EqualTo((s.Flags, s.Length, s.Count, s.ElemWidth, s.Codec, s.Param0, s.Param1, s.Crc, s.Reserved)), $"{label}: the entry of section {s.Kind}, offset aside");
            Assert.That(b.Payload(t).AsSpan().SequenceEqual(a.Payload(s)), Is.True, $"{label}: the payload of section {s.Kind}");
            if (s.Kind is 1 or 2 or 13) Assert.That(t.Offset, Is.EqualTo(s.Offset), $"{label}: section {s.Kind} comes before DOCMAP and does not move");
            else Assert.That(t.Offset, Is.GreaterThanOrEqualTo(s.Offset), $"{label}: section {s.Kind} comes after DOCMAP and moves up or stays");
        }
        var covered = new bool[fromFasta.Length];
        foreach (OracleSection s in sb) Array.Fill(covered, true, (int)s.Offset, (int)s.Length);
        for (int i = 4096; i < fromFasta.Length; i++)
        {
            if (!covered[i]) Assert.That(fromFasta[i], Is.Zero, $"{label}: the byte {i} between sections is not zero");
        }
    }

    /// <summary>The records of the DOCMAP section of the container, decoded by the oracle (an empty list when there is none).</summary>
    internal static List<FastaRecord> RecordsOf(byte[] container)
    {
        SesaOracle o = SesaOracle.FromBytes(container);
        OracleSection? doc = o.Find(14);
        return doc is null ? [] : DocMapOracle.Decode(o.Payload(doc), doc.Count, doc.ElemWidth, doc.Param0, o.TextLen);
    }

    /// <summary>The text of the container as letters (the packed TEXT, ALPHABET and the width decoded bit by bit).</summary>
    internal static byte[] TextOf(byte[] container)
    {
        SesaOracle o = SesaOracle.FromBytes(container);
        OracleSection text = o.Get(1);
        ushort[] letters = System.Runtime.InteropServices.MemoryMarshal.Cast<byte, ushort>(o.Payload(2)).ToArray();
        byte[] packed = o.Payload(text);
        int bits = (int)text.Param0;
        var result = new byte[o.TextLen];
        for (long i = 0; i < result.Length; i++)
        {
            int v = 0;
            for (int j = 0; j < bits; j++)
            {
                long bit = (i * bits) + j;
                v = (v << 1) | ((packed[bit >> 3] >> (7 - (int)(bit & 7))) & 1);
            }
            result[i] = (byte)letters[v];
        }
        return result;
    }

    /// <summary>The u32 at an offset of an image (the entry of a section: Count is at 24, Param0 at 40 of the entry).</summary>
    internal static void SetEntryField(byte[] image, int kind, int fieldOffset, long value, int bytes)
    {
        SesaOracle o = SesaOracle.FromBytes(image);
        OracleSection s = o.Get(kind);
        Span<byte> field = image.AsSpan(128 + (64 * s.Index) + fieldOffset, bytes);
        if (bytes == 8) BinaryPrimitives.WriteInt64LittleEndian(field, value);
        else if (bytes == 4) BinaryPrimitives.WriteInt32LittleEndian(field, (int)value);
        else throw new ArgumentOutOfRangeException(nameof(bytes), bytes, "4 or 8");
    }

    /// <summary>The cleaned bytes of a FASTA by the reference parser (the oracle of the identity tests).</summary>
    internal static byte[] Cleaned(byte[] fasta, FastaOptions options)
    {
        FastaParse p = FastaReference.Parse(fasta, options);
        Assert.That(p.Error, Is.Null, "the reference parser accepts the FASTA of the test");
        return p.Text;
    }

    internal static string Latin1(byte[] bytes) => Encoding.Latin1.GetString(bytes);
}
