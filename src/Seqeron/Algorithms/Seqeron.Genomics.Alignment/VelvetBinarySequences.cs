using System.Buffers.Binary;
using System.Globalization;
using System.Text;

namespace Seqeron.Genomics.Alignment;

// ASSEMBLY-DBG-001 (B10 R25b, F2360-F2364): Velvet's binary sequence store (velveth -create_binary / -reuse_binary, Velvet 1.2.10 binarySequences.c, readSet.c, run2.c),
// read as text from the published sources; verified byte for byte against the apt velveth/velvetg 1.2.10+dfsg1-8 (tools/review/oracles/B10/velvet_binary_real_oracle.py).

/// <summary>The two files <c>velveth -create_binary</c> writes instead of <c>Sequences</c>: <see cref="Data"/> = <c>CnyUnifiedSeq</c>, <see cref="Names"/> = <c>CnyUnifiedSeq.names</c>.</summary>
public sealed record VelvetBinarySequenceFiles(byte[] Data, string Names);

/// <summary>What <c>velvetg</c> / <c>velveth -reuse_binary</c> load from <c>CnyUnifiedSeq</c> (<c>importCnyReadSet</c>): the reads in 2 bits per base (every <c>N</c> was stored as <c>A</c>),
/// their categories, the mate pairs, the reference mappings of the alignment reads and the strandedness flag of the header.</summary>
public sealed record VelvetBinaryReadSet(
    IReadOnlyList<string> Sequences, IReadOnlyList<int> Categories, IReadOnlyList<(int Read1, int Read2)> Pairs,
    IReadOnlyList<IReadOnlyList<(int ReferenceId, long Position)>> Mappings, bool DoubleStranded);

/// <summary>Writer and reader of Velvet's binary sequence files.</summary>
public static class VelvetBinarySequences
{
    private const int HeaderSize = 72, Categories = 2, Reference = 6, ShortLengthLimit = 128;

    /// <summary>
    /// The files <c>velveth -create_binary</c> writes for the read files <paramref name="reads"/> and, after them, the <c>-sam</c> / <c>-bam</c> reads <paramref name="alignments"/>
    /// (the command line then lists <c>-reference</c> first). Header: <c>CSQ0</c>, strandedness, number of reads, <paramref name="timestamp"/> (Unix seconds; the program writes the
    /// current time), store size, minimum / maximum / total length. Records: a category record (<c>0xC0</c> + 4 bytes) before every file, then per read one length byte (below 128) or
    /// <c>0x80</c> + 4 bytes (<c>0xA0</c> with reference mappings), the bases 2 bits each, <c>A</c> for <c>N</c>, unused bits <c>10</c>; a mapped read ends with the count and the
    /// (signed reference id, position) pairs. The names file holds <c>&gt;name TAB index TAB category</c> and, after each <c>-reference</c> sequence, its <c>N</c> runs.
    /// </summary>
    /// <param name="reads">The FASTA / FASTQ / raw read files.</param>
    /// <param name="alignments">Reads of one SAM / BAM file, or null.</param>
    /// <param name="alignmentsPaired">The SAM / BAM file is <c>-shortPaired</c>.</param>
    /// <param name="strandSpecific"><c>-strand_specific</c>.</param>
    /// <param name="timestamp">Header time stamp.</param>
    /// <param name="emulatePackagedBzip2ForkFlush">F1650: the packaged <c>velveth</c> flushes the stdio buffer of the names file once more for every bzip2 <c>-fmtAuto</c> file, so the last
    /// (written bytes mod 4096) bytes of <c>.names</c> appear twice. <c>CnyUnifiedSeq</c> is not affected (it is written at explicit offsets), so <c>velvetg</c> reads every read once.</param>
    public static VelvetBinarySequenceFiles Write(
        VelvetReadSet reads, VelvetAlignmentReads? alignments = null, bool alignmentsPaired = false, bool strandSpecific = false, long timestamp = 0,
        bool emulatePackagedBzip2ForkFlush = false)
    {
        ArgumentNullException.ThrowIfNull(reads);
        var body = new MemoryStream();
        var names = new StringBuilder();
        ulong count = 0, min = ulong.MaxValue, max = 0, total = 0;

        void Category(int category)
        {
            body.WriteByte(0xC0);
            WriteUInt32((uint)category);
        }

        void WriteUInt32(uint value)
        {
            Span<byte> b = stackalloc byte[4];
            BinaryPrimitives.WriteUInt32LittleEndian(b, value);
            body.Write(b);
        }

        void Record(string name, string sequence, int category, IReadOnlyList<(int ReferenceId, long Position)>? mappings, bool mask)
        {
            count++;
            names.Append('>').Append(name).Append('\t').Append(count.ToString(CultureInfo.InvariantCulture)).Append('\t').Append(category.ToString(CultureInfo.InvariantCulture)).Append('\n');
            int length = sequence.Length;
            min = Math.Min(min, (ulong)length);
            max = Math.Max(max, (ulong)length);
            total += (ulong)length;
            bool mapped = mappings is { Count: > 0 };
            if (length >= ShortLengthLimit || mapped)
            {
                body.WriteByte((byte)(mapped ? 0xA0 : 0x80));
                WriteUInt32((uint)length);
            }
            else
            {
                body.WriteByte((byte)length);
            }

            for (int i = 0; i < length; i += 4)
            {
                int packed = 0;
                for (int j = 0; j < 4; j++)
                    packed |= (i + j < length ? Code(sequence[i + j]) : 2) << (2 * j);   // 0xAA fills the unused bits
                body.WriteByte((byte)packed);
            }

            if (mapped)
            {
                WriteUInt32((uint)mappings!.Count);
                foreach (var (id, position) in mappings)
                {
                    WriteUInt32(unchecked((uint)id));
                    WriteUInt32(unchecked((uint)position));
                }
            }

            if (!mask) return;
            int start = sequence.IndexOf('N');
            while (start >= 0)
            {
                int end = start;
                while (end + 1 < length && sequence[end + 1] == 'N') end++;
                names.Append(start.ToString(CultureInfo.InvariantCulture)).Append('\t').Append(end.ToString(CultureInfo.InvariantCulture)).Append('\n');
                start = sequence.IndexOf('N', end + 1);
            }
        }

        var starts = reads.FileStarts.Count > 0 ? reads.FileStarts : DerivedStarts(reads.Categories);
        var forked = emulatePackagedBzip2ForkFlush ? reads.ForkedDecompressorStarts : [];
        var insertions = new List<(int At, string Text)>();
        int next = 0, fork = 0;
        for (int i = 0; i <= reads.Sequences.Count; i++)
        {
            while (fork < forked.Count && forked[fork] == i)
            {
                fork++;
                // the names file holds only ASCII read names here, one character = one byte
                int pending = names.Length % 4096;
                if (pending == 0) continue;
                insertions.Add((names.Length, names.ToString(names.Length - pending, pending)));
            }

            while (next < starts.Count && starts[next].ReadsBefore == i)
                Category(starts[next++].Category);
            if (i < reads.Sequences.Count)
                Record(reads.Names[i], reads.Sequences[i], reads.Categories[i], null, reads.Categories[i] == Reference);
        }

        if (alignments is not null)
        {
            // readSAMFile: the file's category first, then a new category record whenever the category of the next read differs (a mate without partner)
            int previous = alignmentsPaired ? 1 : 0;
            Category(previous);
            for (int i = 0; i < alignments.Sequences.Count; i++)
            {
                if (alignments.Categories[i] != previous)
                {
                    previous = alignments.Categories[i];
                    Category(previous);
                }
                Record(alignments.Names[i], alignments.Sequences[i], alignments.Categories[i], alignments.Mappings[i], false);
            }
        }

        for (int i = insertions.Count - 1; i >= 0; i--)
            names.Insert(insertions[i].At, insertions[i].Text);

        var data = new byte[HeaderSize + body.Length];
        data[0] = Categories;
        "CSQ0"u8.CopyTo(data.AsSpan(4));
        data[8] = strandSpecific ? (byte)0 : (byte)1;
        var header = data.AsSpan(0, HeaderSize);
        BinaryPrimitives.WriteUInt64LittleEndian(header[16..], count);
        BinaryPrimitives.WriteUInt64LittleEndian(header[24..], unchecked((ulong)timestamp));
        BinaryPrimitives.WriteUInt64LittleEndian(header[32..], (ulong)body.Length);
        BinaryPrimitives.WriteUInt64LittleEndian(header[40..], min);
        BinaryPrimitives.WriteUInt64LittleEndian(header[48..], max);
        BinaryPrimitives.WriteUInt64LittleEndian(header[56..], total);
        data[64] = 1;
        body.ToArray().CopyTo(data, HeaderSize);
        return new VelvetBinarySequenceFiles(data, names.ToString());
    }

    private static int Code(char c) => c switch { 'C' or 'c' => 1, 'G' or 'g' => 2, 'T' or 't' => 3, _ => 0 };

    private static List<(int ReadsBefore, int Category)> DerivedStarts(IReadOnlyList<int> categories)
    {
        var starts = new List<(int, int)>();
        for (int i = 0; i < categories.Count; i++)
            if (i == 0 || categories[i] != categories[i - 1])
                starts.Add((i, categories[i]));
        return starts;
    }

    /// <summary>Reads <c>CnyUnifiedSeq</c> as <c>importCnyReadSet</c> does (<c>velvetg</c>, and <c>velveth -reuse_binary</c>).</summary>
    /// <exception cref="FormatException">Not a <c>CSQ0</c> file, an unfinished one, more than 2 categories or colour space, truncation or a failed consistency check.</exception>
    /// <exception cref="InvalidOperationException">A read longer than 32767 (recompile Velvet with LONGSEQUENCES).</exception>
    public static VelvetBinaryReadSet Read(byte[] data)
    {
        ArgumentNullException.ThrowIfNull(data);
        if (data.Length < HeaderSize || !data.AsSpan(4, 4).SequenceEqual("CSQ0"u8))
            throw new FormatException("Unknown format for file CnyUnifiedSeq");
        if (data[64] == 0)
            throw new FormatException("Corrupted file, CnyUnifiedSeq");
        if ((sbyte)data[0] > Categories)
            throw new FormatException($"CnyUnifiedSeq has {(sbyte)data[0]} categories, please rebuild velvet to match");
        if (data[9] != 0)
            throw new FormatException("CnyUnifiedSeq specifies color, please rebuild velvet to match");
        ulong count = BinaryPrimitives.ReadUInt64LittleEndian(data.AsSpan(16));
        ulong store = BinaryPrimitives.ReadUInt64LittleEndian(data.AsSpan(32));
        ulong min = BinaryPrimitives.ReadUInt64LittleEndian(data.AsSpan(40));
        ulong max = BinaryPrimitives.ReadUInt64LittleEndian(data.AsSpan(48));
        if (store > (ulong)(data.Length - HeaderSize) || count > store)
            throw new FormatException("Unable to read file CnyUnifiedSeq (truncated)");
        var body = data.AsMemory(HeaderSize, (int)store);
        int at = 0;

        ReadOnlySpan<byte> Take(int n)
        {
            if (n < 0 || n > body.Length - at)
                throw new FormatException("Unable to read file CnyUnifiedSeq (truncated)");
            var span = body.Span.Slice(at, n);
            at += n;
            return span;
        }

        uint UInt32() => BinaryPrimitives.ReadUInt32LittleEndian(Take(4));

        var sequences = new List<string>((int)count);
        var categories = new List<int>((int)count);
        var mappings = new List<IReadOnlyList<(int, long)>>((int)count);
        int category = 0;
        for (ulong read = 0; read < count; read++)
        {
            byte code = Take(1)[0];
            while ((code & 0xC0) == 0xC0)
            {
                category = unchecked((sbyte)UInt32());
                if (category is < 0 or > Reference)
                    throw new FormatException($"Illegal category {category}");
                code = Take(1)[0];
            }

            bool mapped = false;
            long length;
            if ((code & 0x80) == 0)
            {
                length = code & 0x7F;
            }
            else
            {
                length = UInt32();
                mapped = (code & 0x20) != 0;
            }

            if ((ulong)length > max || (ulong)length < min)
                throw new FormatException("Cny seq consistency check failed, len mismatch");
            if (length > short.MaxValue)
                throw new InvalidOperationException("Read is longer than the limit 32767 (recompile Velvet with LONGSEQUENCES).");
            var packed = Take((int)((length + 3) / 4));
            if ((length & 3) != 0)
            {
                int unused = (0xFF << (int)(length & 3) * 2) & 0xFF;
                if ((packed[^1] & unused) != (0xAA & unused))
                    throw new FormatException("Cny seq consistency check failed in advance");
            }

            var chars = new char[length];
            for (int i = 0; i < chars.Length; i++)
                chars[i] = "ACGT"[(packed[i >> 2] >> ((i & 3) * 2)) & 3];
            sequences.Add(new string(chars));
            categories.Add(category);
            var list = new List<(int, long)>();
            if (mapped)
            {
                uint n = UInt32();
                for (uint r = 0; r < n; r++)
                    list.Add((unchecked((int)UInt32()), unchecked((int)UInt32())));
            }

            mappings.Add(list);
        }

        return new VelvetBinaryReadSet(sequences, categories, VelvetAlignmentReader.PairsOfCategories(categories), mappings, data[8] != 0);
    }
}
