using System.Buffers.Binary;
using System.Runtime.InteropServices;
using System.Text;
using SuffixTree.Esa.External;
using SuffixTree.Esa.Tests.External;

namespace SuffixTree.Esa.Tests.Large;

/// <summary>
/// The way back of <see cref="Sesa5Encoder"/> (work package S2.7, the 4 -> 5 round trip of ADR-005 section 6): a SESA container of POS_WIDTH 5 whose positions fit 4 bytes becomes the container of POS_WIDTH 4 that the builder writes for the
/// same text, byte for byte: the 5-byte entries and the 10-byte overflow pairs are narrowed to 4 and 8 bytes, the sections are placed again by the plan of the product (<see cref="SesaLayout"/>: the reserve of BUILD_INFO, the LCP aligned for its
/// widest form), every CRC-32C and the header (version 1.0, POS_WIDTH 4) are written by <see cref="SesaFormat"/>. The input is read by <see cref="Sesa5Image"/>, which knows the layout of section 6.1 and nothing else. The tagged CHILD codec has no 5-byte
/// form, so a container that went 4 -> 5 comes back with the packed codec (the packed twin of the original); a container of codec 1 comes back identical to what it was.
/// </summary>
internal static class Sesa4Decoder
{
    /// <summary>The container of POS_WIDTH 4 for the container of POS_WIDTH 5 in <paramref name="image5"/>.</summary>
    /// <exception cref="InvalidDataException">The input is not a container of POS_WIDTH 5 (section 6.1).</exception>
    /// <exception cref="OverflowException">A position, a rank or a value of an escape does not fit 4 bytes (the text is above 2^32 - 4 symbols, or its repeat is longer than 2^32 - 2).</exception>
    internal static byte[] Decode(byte[] image5) => Decode(image5, keepWideLcp: false);

    /// <summary>
    /// As <see cref="Decode(byte[])"/>; with <paramref name="keepWideLcp"/> an LCP array of codec 4 stays codec 4 (the container is then a version 1.1 container of POS_WIDTH 4: the codec is a feature of 1.1 by itself), the sections placed in the order
    /// and at the first aligned offsets of the encoder (the plan of the product has no place for an 8-byte LCP array).
    /// </summary>
    internal static byte[] Decode(byte[] image5, bool keepWideLcp)
    {
        Sesa5Image i5 = Sesa5Image.Parse(image5);
        SesaOracle o = i5.Oracle;
        OracleSection lcpSection = o.Get(SesaFormat.KindLcp);
        if (lcpSection.Codec == 4 && !keepWideLcp) throw new InvalidDataException("LCP codec 4 has no form in a container of version 1.0");
        long n = o.TextLen;
        OracleSection textSection = o.Get(SesaFormat.KindText);
        byte[] text = o.Payload(textSection);
        byte[] alphabet = o.Payload(SesaFormat.KindAlphabet);
        int bits = (int)textSection.Param0;
        var letters = new byte[alphabet.Length / 2];
        for (int i = 0; i < letters.Length; i++) letters[i] = (byte)BinaryPrimitives.ReadUInt16LittleEndian(alphabet.AsSpan(2 * i));
        OracleSection? countsSection = o.Find(SesaFormat.KindCounts);
        OracleSection? psiSection = o.Find(SesaFormat.KindPsi);
        OracleSection? infoSection = o.Find(SesaFormat.KindBuildInfo);
        OracleSection? rmqSection = o.Find(SesaFormat.KindRmq);
        OracleSection? overflowSection = o.Find(SesaFormat.KindLcpOverflow);
        var info = new PackedTextInfo(n, bits, letters, new long[letters.Length], string.Empty);

        byte[] sa = Narrow(i5.Positions(SesaFormat.KindSa));
        OracleSection childSection = o.Get(SesaFormat.KindChild);
        byte[] child = Narrow(i5.Positions(SesaFormat.KindChild));
        byte[]? psi = psiSection is null ? null : Narrow(i5.Positions(SesaFormat.KindPsi));
        byte[]? rmq = rmqSection is null ? null : Narrow(i5.Positions(SesaFormat.KindRmq));
        byte[] lcp = o.Payload(lcpSection);
        var pairs = new byte[overflowSection is null ? 0 : 8 * overflowSection.Count];
        if (overflowSection is not null)
        {
            (ulong rank, ulong value)[] list = i5.Overflow();
            for (int i = 0; i < list.Length; i++)
            {
                BinaryPrimitives.WriteUInt32LittleEndian(pairs.AsSpan(8 * i), checked((uint)list[i].rank));
                BinaryPrimitives.WriteUInt32LittleEndian(pairs.AsSpan((8 * i) + 4), checked((uint)list[i].value));
            }
        }
        byte[]? infoBytes = infoSection is null ? null : Encoding.UTF8.GetBytes(Encoding.UTF8.GetString(o.Payload(infoSection)).Replace("format=SESA 1.1", "format=SESA 1.0", StringComparison.Ordinal));

        const int required = SesaFormat.FlagRequired | SesaFormat.FlagHasCrc;
        const int optional = SesaFormat.FlagHasCrc;
        long rows = n + 1;
        var sections = new List<SesaSection>();
        var payloads = new List<byte[]>();
        void Add(int kind, int flags, long offset, byte[] payload, long count, int elemWidth, int codec, long p0, long p1)
        {
            sections.Add(new SesaSection(kind, flags, offset, payload.Length, count, elemWidth, codec, p0, p1, Crc32C.Compute(payload)));
            payloads.Add(payload);
        }

        long fileLength;
        if (lcpSection.Codec != 4)
        {
            SesaPlan plan = SesaLayout.Plan(info, psi is not null, rmq is not null);
            LcpKind kind = lcpSection.Codec switch { 1 => LcpKind.U8, 2 => LcpKind.U16, _ => LcpKind.U32 };
            SesaTail tail = SesaLayout.PlaceTail(plan, kind, lcpSection.Param0);
            Add(SesaFormat.KindText, required, plan.TextOffset, text, n, 0, textSection.Codec, textSection.Param0, textSection.Param1);
            Add(SesaFormat.KindAlphabet, required, plan.AlphabetOffset, alphabet, letters.Length, 2, 1, 0, 0);
            if (countsSection is not null) Add(SesaFormat.KindCounts, optional, plan.CountsOffset, o.Payload(countsSection), countsSection.Count, 8, 1, 0, 0);
            Add(SesaFormat.KindSa, required, plan.SaOffset, sa, rows, 4, 1, 0, 0);
            Add(SesaFormat.KindChild, required, plan.ChildOffset, child, rows, 4, childSection.Codec, 0, 0);
            if (psi is not null) Add(SesaFormat.KindPsi, optional, plan.PsiOffset, psi, rows, 4, 1, psiSection!.Param0, 0);
            if (infoBytes is not null) Add(SesaFormat.KindBuildInfo, optional, plan.BuildInfoOffset, infoBytes, infoSection!.Count, 0, 1, 0, 0);
            Add(SesaFormat.KindLcp, required, plan.LcpOffset, lcp, rows, tail.LcpWidth, lcpSection.Codec, lcpSection.Param0, 0);
            if (overflowSection is not null) Add(SesaFormat.KindLcpOverflow, required, tail.OverflowOffset, pairs, overflowSection.Count, 8, 1, 0, 0);
            if (rmq is not null) Add(SesaFormat.KindRmq, optional, tail.RmqOffset, rmq, rmqSection!.Count, 4, 1, rmqSection.Param0, 0);
            fileLength = tail.FinalLength;
        }
        else
        {
            // a 1.1 container of POS_WIDTH 4: the sections follow one another at the first aligned offsets, in the order of the encoder
            long offset = SesaFormat.PageBytes;
            void Next(int kind, int flags, byte[] payload, long count, int elemWidth, int codec, long p0, long p1)
            {
                long at = SesaFormat.AlignedOffset(offset, payload.Length);
                Add(kind, flags, at, payload, count, elemWidth, codec, p0, p1);
                offset = at + payload.Length;
            }
            Next(SesaFormat.KindText, required, text, n, 0, textSection.Codec, textSection.Param0, textSection.Param1);
            Next(SesaFormat.KindAlphabet, required, alphabet, letters.Length, 2, 1, 0, 0);
            if (countsSection is not null) Next(SesaFormat.KindCounts, optional, o.Payload(countsSection), countsSection.Count, 8, 1, 0, 0);
            Next(SesaFormat.KindSa, required, sa, rows, 4, 1, 0, 0);
            Next(SesaFormat.KindChild, required, child, rows, 4, childSection.Codec, 0, 0);
            if (psi is not null) Next(SesaFormat.KindPsi, optional, psi, rows, 4, 1, psiSection!.Param0, 0);
            if (infoBytes is not null) Next(SesaFormat.KindBuildInfo, optional, infoBytes, infoSection!.Count, 0, 1, 0, 0);
            Next(SesaFormat.KindLcp, required, lcp, rows, 8, 4, 0, 0);
            if (rmq is not null) Next(SesaFormat.KindRmq, optional, rmq, rmqSection!.Count, 4, 1, rmqSection.Param0, 0);
            fileLength = offset;
        }

        var header = new SesaHeader
        {
            TextLength = n,
            NodeCount = o.NodeCount,
            FileSize = fileLength,
            LrsDepth = o.LrsDepth,
            LrsRank = o.LrsRank,
            PosWidth = 4,
            Sigma = o.Sigma,
            TextSha256 = o.TextSha256,
            BuildFlags = o.BuildFlags,
        };
        byte[] page = SesaFormat.EncodeHeaderPage(header, sections, withMagic: true);
        var file = new byte[fileLength];
        page.CopyTo(file, 0);
        for (int i = 0; i < sections.Count; i++) payloads[i].CopyTo(file, sections[i].Offset);
        return file;
    }

    /// <summary>The values as 4-byte little-endian entries (no padding).</summary>
    /// <exception cref="OverflowException">A value is 2^32 or more.</exception>
    private static byte[] Narrow(ulong[] values)
    {
        var bytes = new byte[4 * values.Length];
        for (int i = 0; i < values.Length; i++) BinaryPrimitives.WriteUInt32LittleEndian(bytes.AsSpan(4 * i), checked((uint)values[i]));
        return bytes;
    }

    /// <summary>The bytes of an <c>int[]</c> (for the tests that compare a section with an oracle).</summary>
    internal static byte[] Bytes(int[] values) => MemoryMarshal.AsBytes(values.AsSpan()).ToArray();
}
