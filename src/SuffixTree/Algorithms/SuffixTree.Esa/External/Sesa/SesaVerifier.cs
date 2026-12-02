using System.Diagnostics;

namespace SuffixTree.Esa.External;

/// <summary>
/// The memory and scratch limits of the structure pass (<see cref="SesaVerifier.CheckStructure"/>): how many text positions one pass over the suffix array serves, how many open intervals the child-table scan keeps in memory
/// before it spills the older ones to a temporary file, and where that file goes. The defaults are two 16 MiB arrays for a chunk, a stack array of 64 MiB of which only as many pages are touched as the tree is deep (500,000 entries, 8 MB, on the 10^8 texts of G2) and the permutation bitmap
/// (n / 8 bytes): the anonymous memory of the pass was 33.6 and 41.6 MB of buffers and a RssAnon peak of about 105 MB at 10^8; the tests set small values to cross every boundary on small texts.
/// </summary>
internal static class SesaVerifierTuning
{
    /// <summary>Text positions per chunk of the Phi pass: two <c>int</c> arrays of this many entries (8 bytes per position).</summary>
    internal static int ChunkSymbols { get; set; } = DefaultChunkSymbols;

    /// <summary>The default chunk: 4 Mi positions, two 16 MiB arrays.</summary>
    internal const int DefaultChunkSymbols = 1 << 22;

    /// <summary>Open intervals of the child-table scan kept in memory (16 bytes each); the older ones go to the spill file.</summary>
    internal static int StackEntries { get; set; } = 1 << 22;

    /// <summary>The directory of the spill file; null means the system's temporary directory.</summary>
    internal static string? SpillDirectory { get; set; }

    /// <summary>Bytes of a section that one call of the CRC takes (a span has an <c>int</c> length): a larger section is chained in pieces of this size; the default is 1 GiB, the tests set a few bytes.</summary>
    internal static long CrcPieceBytes { get; set; } = DefaultCrcPieceBytes;

    /// <summary>The default piece of the checksum pass: 1 GiB.</summary>
    internal const long DefaultCrcPieceBytes = 1L << 30;

    /// <summary>Bytes of the write buffer that each chunk file of the distribution keeps (a chunk is never given more than it can hold: R tuples).</summary>
    internal static int TupleBufferBytes { get; set; } = DefaultTupleBufferBytes;

    /// <summary>The default write buffer of a chunk: 32 KB (ADR-004 section 4.2).</summary>
    internal const int DefaultTupleBufferBytes = 32 * 1024;

    /// <summary>Test hook: use the 14-byte tuple of a text above 2^32 - 4 symbols for every text (the tuple of 5-byte positions is otherwise reached only above 4.29 Gsymbols, which no container of the tests holds).</summary>
    internal static bool WideTuple { get; set; }

    /// <summary>Test hook: called with <c>"b1"</c>, <c>"b2"</c>, <c>"b3"</c> when a step of the distributed Phi pass begins and <c>"end"</c> when it has ended; an exception thrown here fails the pass like a failing step.</summary>
    internal static Action<string>? Trace { get; set; }

    /// <summary>Restores the defaults.</summary>
    internal static void Reset()
    {
        Trace = null;
        WideTuple = false;
        TupleBufferBytes = DefaultTupleBufferBytes;
        ChunkSymbols = DefaultChunkSymbols;
        StackEntries = 1 << 22;
        SpillDirectory = null;
        CrcPieceBytes = DefaultCrcPieceBytes;
    }
}

/// <summary>
/// The section and structure levels of the validation (ADR-003 section 6, work package 1b.7f). <see cref="CheckSections"/> is the CRC-32C of every payload that has one, in one sequential pass over the mapping, and the
/// rule that every byte outside the payloads is zero. <see cref="CheckStructure"/> is the O(n) pass that proves the arrays agree with each other and with the text, with bounded working memory: the suffix array is a
/// permutation of 0..n with <c>SA[0] = n</c> (a bitmap of n + 1 bits), every adjacent pair is in strictly ascending order (compared from the stored LCP on, which a damaged order cannot satisfy), the LCP array equals what the Phi pass
/// recomputes from the suffix array and the text (Kasai's amortised scan in text order, the predecessor of every position found by sequential scans of the suffix array, one per chunk of the text), the child table equals the one the
/// LCP array defines (the lcp-interval scan with a stack that spills to a temporary file when it is deeper than the memory limit, every cell compared, the cells the scan does not define counted to be zero), the header
/// statistics are recomputed, the Psi array equals <c>ISA[SA[i] + 1]</c> (checked from the ranks of the Phi pass), every packed symbol is below sigma and the symbol counts equal a recount, and BUILD_INFO has the lines it claims.
/// An adversarial container that is consistent in every check cannot be told from a valid one; the threat model of this level is accidental damage and the damage that the tests of the reader inject (a file from an untrusted
/// source stays memory safe in <see cref="EsaAccessMode.Checked"/> mode either way).
/// </summary>
internal static unsafe class SesaVerifier
{
    /// <summary>The CRC-32C of every section payload that has one, and the zero bytes between the sections.</summary>
    internal static void CheckSections(SesaFile file, bool? hardwareCrc)
    {
        long t0 = Stopwatch.GetTimestamp();
        bool hardware = hardwareCrc ?? Crc32C.HardwareAccelerated;
        long bytes = 0;
        foreach (SesaSection s in file.Sections)
        {
            if ((s.Flags & SesaFormat.FlagHasCrc) == 0) continue;
            uint crc = Checksum(file.Data + s.Offset, s.Length, hardware);
            bytes += s.Length;
            if (crc != s.Crc) throw new InvalidDataException($"section {Name(s.Kind)} has CRC-32C {crc:X8} but the section table says {s.Crc:X8}: the file is damaged");
        }
        long end = SesaFormat.PageBytes;
        foreach (SesaSection s in file.Sections.OrderBy(x => x.Offset).ThenBy(x => x.Length))
        {
            if (s.Offset > end && !IsZero(file.Data + end, s.Offset - end))
                throw new InvalidDataException($"the bytes between offset {end} and the section {Name(s.Kind)} at {s.Offset} are not zero: the file is damaged");
            end = Math.Max(end, s.Offset + s.Length);
        }
        file.CheckRmqEntry(); // S2.5b: an RMQ entry that does not describe the pyramid of the container is damage that this level sees, not a surprise of the first navigation call
        file.SetReport(file.Report with { SectionsSeconds = Seconds(t0), SectionBytesChecksummed = bytes, HardwareCrc = hardware });
    }

    /// <summary>The bytes of the section table's gaps must be zero; the gap is scanned in blocks, so that a gap of any length (a damaged table can name one above 2^31 bytes) is a scan and never a narrowed span (risk R8).</summary>
    private static bool IsZero(byte* data, long length)
    {
        const long ZeroScanBlock = 1L << 24;
        for (long done = 0; done < length; done += ZeroScanBlock)
        {
            if (new ReadOnlySpan<byte>(data + done, (int)Math.Min(ZeroScanBlock, length - done)).IndexOfAnyExcept((byte)0) >= 0) return false;
        }
        return true;
    }

    private static uint Checksum(byte* data, long length, bool hardware)
    {
        long piece = Math.Clamp(SesaVerifierTuning.CrcPieceBytes, 1L, SesaVerifierTuning.DefaultCrcPieceBytes);
        uint crc = 0;
        for (long done = 0; done < length; done += piece)
        {
            long take = Math.Min(piece, length - done);
            var span = new ReadOnlySpan<byte>(data + done, (int)take);
            crc = hardware ? Crc32C.AppendHardware(crc, span) : Crc32C.AppendTable(crc, span);
        }
        return crc;
    }

    private static string Name(int kind) => kind switch
    {
        SesaFormat.KindText => "TEXT",
        SesaFormat.KindAlphabet => "ALPHABET",
        SesaFormat.KindSa => "SA",
        SesaFormat.KindLcp => "LCP",
        SesaFormat.KindLcpOverflow => "LCP_OVERFLOW",
        SesaFormat.KindChild => "CHILD",
        SesaFormat.KindBuildInfo => "BUILD_INFO",
        SesaFormat.KindPsi => "PSI",
        SesaFormat.KindCounts => "COUNTS",
        _ => $"kind {kind}",
    };

    /// <summary>The structure pass (<see cref="StructurePass"/>) over the arrays of the container, read at the stored width.</summary>
    /// <exception cref="InvalidDataException">An array of the container disagrees with another or with the text.</exception>
    /// <exception cref="NotSupportedException">The text is longer than <see cref="IndexLimits.MaxStructureLevel"/>.</exception>
    internal static void CheckStructure(SesaFile file)
    {
        long t0 = Stopwatch.GetTimestamp();
        StructureResult result = file.Parsed.Header.PosWidth == 5 ? RunStructure<Pos40<TrustedAccess>>(file) : RunStructure<Pos32<TrustedAccess>>(file);
        file.SetReport(file.Report with { StructureSeconds = Seconds(t0), BitmapBytes = result.BitmapBytes, BufferBytes = result.BufferBytes, SaScans = result.SaScans, ScratchPeakBytes = result.ScratchPeakBytes });
    }

    private static StructureResult RunStructure<TPos>(SesaFile file)
        where TPos : struct, IPosReader
    {
        SesaParsed ps = file.Parsed;
        long rows = ps.Header.TextLength + 1L;
        NavSections rmq = file.NavigationSections();
        SaView? levels = rmq.Rmq;
        return StructurePass.Run(new StructureInput<TPos>
        {
            N = ps.Header.TextLength,
            Sigma = ps.Header.Sigma,
            Letters = ps.Letters,
            Counts = ps.Counts64,
            TextSha256 = ps.Header.TextSha256,
            VerifyTextSha256 = file.Options.VerifyTextSha256,
            Text = file.TextReader,
            Lcp = file.Lcp,
            Sa = Positions<TPos>(file.Data + ps.Sa.Offset, rows),
            Child = Positions<TPos>(file.Data + ps.Child.Offset, rows),
            ChildTagged = ps.Child.Codec == SesaFormat.ChildCodecTagged,
            HasPsi = ps.Psi is not null,
            Psi = ps.Psi is { } psi ? Positions<TPos>(file.Data + psi.Offset, rows) : default,
            PsiPrimaryRow = ps.Psi?.Param0 ?? 0,
            NodeCount = ps.Header.NodeCount,
            LrsDepth = ps.Header.LrsDepth,
            LrsRank = ps.Header.LrsRank,
            RmqEntry = levels is { } v ? index => v[index] : null,
            RmqFanout = rmq.Fanout,
            BuildInfo = ps.Info is { } info ? file.Payload(info).ToArray() : null,
            BuildInfoLines = ps.Info?.Count ?? 0,
            WorkDirectory = file.Options.WorkDirectory,
        });
    }

    private static unsafe TPos Positions<TPos>(byte* section, long count)
        where TPos : struct, IPosReader
    {
        if (typeof(TPos) == typeof(Pos40<TrustedAccess>)) return (TPos)(object)new Pos40<TrustedAccess>(section, count);
        return (TPos)(object)new Pos32<TrustedAccess>(section, count);
    }

    private static double Seconds(long t0) => (Stopwatch.GetTimestamp() - t0) / (double)Stopwatch.Frequency;
}
