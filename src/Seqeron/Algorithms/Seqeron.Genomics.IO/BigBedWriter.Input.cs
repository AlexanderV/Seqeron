using System.Buffers.Binary;
using System.Globalization;
using System.Text;

namespace Seqeron.Genomics.IO;

/// <summary>How <see cref="BigBedWriter.ReadBedItems(TextReader, BigBedInputOptions)"/> reads BED input.</summary>
public sealed record BigBedInputOptions
{
    /// <summary>
    /// Columns are separated by single tabs, so a column may be empty or hold blanks (<c>bedToBigBed -tab</c>).
    /// Otherwise a column is a run of characters other than space, tab, VT, FF and CR.
    /// </summary>
    public bool TabSeparated { get; init; }

    /// <summary>
    /// Sort the lines first, as <c>LC_ALL=C sort -k1,1 -k2,2n</c>, which <c>bedToBigBed -sort</c> runs (byte order
    /// of the chromosome, numeric start, whole line). The whole input is held in memory.
    /// </summary>
    public bool Sort { get; init; }
}

public static partial class BigBedWriter
{
    private const uint TwoBitSignature = 0x1A412743;

    /// <summary>
    /// The items of a BED file as <c>bedToBigBed</c> reads it without <c>-tab</c> and <c>-sort</c>: a <c>.gz</c> or
    /// <c>.zip</c> file is decompressed (<c>.bz2</c> and <c>.Z</c> are not supported), and bytes that are not UTF-8
    /// are kept (<see cref="BigBedText"/>); see
    /// <see cref="ReadBedItems(TextReader, BigBedInputOptions)"/>.
    /// </summary>
    public static IEnumerable<BigBedItem> ReadBedItems(string bedPath) => ReadBedItems(bedPath, new BigBedInputOptions());

    /// <summary><see cref="ReadBedItems(TextReader, BigBedInputOptions)"/> over a file.</summary>
    public static IEnumerable<BigBedItem> ReadBedItems(string bedPath, BigBedInputOptions options)
    {
        ArgumentNullException.ThrowIfNull(bedPath);
        ArgumentNullException.ThrowIfNull(options);
        return Items(bedPath, options);

        static IEnumerable<BigBedItem> Items(string path, BigBedInputOptions options)
        {
            using var stream = CompressedTextInput.Open(path);
            // A byte order mark is not skipped: it is part of the first chromosome name, as for bedToBigBed.
            foreach (var item in Parse(ByteLines(stream), options))
                yield return item;
        }
    }

    /// <summary><see cref="ReadBedItems(string)"/> over BED text.</summary>
    public static IEnumerable<BigBedItem> ReadBedItems(TextReader reader) => ReadBedItems(reader, new BigBedInputOptions());

    /// <summary>
    /// The items of BED text as <c>bedToBigBed</c> reads it. Lines end with LF, CRLF or CR, whichever ends the
    /// first line. Empty lines and lines starting with <c>#</c> are skipped (and, before the first item, also
    /// white-space-only lines and indented comments), and every other line must have as many
    /// columns as the first. Without <see cref="BigBedInputOptions.TabSeparated"/>, columns are separated by white
    /// space and white-space-only lines are skipped; with it, by single tabs, so that a fourth column may be empty
    /// (<see cref="BigBedItem.HasEmptyName"/>).
    /// </summary>
    /// <exception cref="InvalidDataException">
    /// A line <c>bedToBigBed</c> fails on: fewer than three columns, a coordinate that is not an unsigned integer,
    /// another column count, leading white space without <c>-tab</c>, a NUL character, or <c>track</c> /
    /// <c>browser</c> lines before the data.
    /// </exception>
    public static IEnumerable<BigBedItem> ReadBedItems(TextReader reader, BigBedInputOptions options)
    {
        ArgumentNullException.ThrowIfNull(reader);
        ArgumentNullException.ThrowIfNull(options);
        return Parse(Lines(reader), options);
    }

    // The lines of a byte stream: split as Latin-1 (one char per byte), then each decoded as BigBedText.
    private static IEnumerable<string> ByteLines(Stream stream)
    {
        using var reader = new StreamReader(stream, Encoding.Latin1, detectEncodingFromByteOrderMarks: false);
        foreach (var line in Lines(reader))
            yield return BigBedText.GetString(Encoding.Latin1.GetBytes(line));
    }

    private static IEnumerable<BigBedItem> Parse(IEnumerable<string> lines, BigBedInputOptions options)
    {
        return Items(lines, options);

        static IEnumerable<BigBedItem> Items(IEnumerable<string> lines, BigBedInputOptions options)
        {
            if (options.Sort)
                lines = SortedLines(lines);

            int number = 0, columns = 0;
            bool header = true, directive = false;
            foreach (var line in lines)
            {
                number++;
                if (line.Length == 0 || line[0] == '#')
                    continue;
                // Before the first item kent also skips white-space-only lines and indented comments, with either
                // separator (lineFileRemoveInitialCustomTrackLines reads with lineFileNextReal).
                if (header && IsBlankOrComment(line))
                    continue;
                if (line.Contains('\0'))
                    throw new InvalidDataException($"Line {number} holds a NUL character.");

                if (!options.TabSeparated)
                {
                    var trimmed = line.AsSpan().TrimStart(WhiteSpace);
                    if (trimmed.Length == 0)
                        continue;
                    // bedToBigBed cannot index such a line (its zoom pass compares the chromosome at column 1).
                    if (trimmed.Length != line.Length)
                        throw new InvalidDataException($"Line {number} starts with white space.");
                }

                // Leading custom-track lines are skipped by the first pass of bedToBigBed only: it then fails.
                if (header && (line.StartsWith("track", StringComparison.Ordinal)
                               || line.StartsWith("browser", StringComparison.Ordinal)))
                {
                    directive = true;
                    continue;
                }

                header = false;
                if (directive)
                    throw new InvalidDataException(
                        "Track and browser lines are not BED items (bedToBigBed does not take them); remove them.");

                var fields = options.TabSeparated
                    ? line.Split('\t')
                    : line.Split(WhiteSpace, StringSplitOptions.RemoveEmptyEntries);
                if (fields.Length < 3
                    || !long.TryParse(fields[1], NumberStyles.None, CultureInfo.InvariantCulture, out long start)
                    || !long.TryParse(fields[2], NumberStyles.None, CultureInfo.InvariantCulture, out long end))
                    throw new InvalidDataException($"Line {number} is not a BED line.");
                if (columns == 0)
                    columns = fields.Length;
                if (fields.Length != columns)
                    throw new InvalidDataException($"Line {number} has {fields.Length} columns, the first one {columns}.");
                yield return new BigBedItem(fields[0], start, end, string.Join('\t', fields.Skip(3)))
                {
                    HasEmptyName = fields.Length == 4 && fields[3].Length == 0
                };
            }
        }
    }

    private static readonly char[] WhiteSpace = [' ', '\t', '\n', '\v', '\f', '\r'];

    private static bool IsBlankOrComment(string line)
    {
        var trimmed = line.AsSpan().TrimStart(WhiteSpace);
        return trimmed.Length == 0 || trimmed[0] == '#';
    }

    // kent lineFileNext: the first CR or LF decides how lines end (LF, CRLF or CR).
    private static IEnumerable<string> Lines(TextReader reader)
    {
        var line = new StringBuilder();
        var buffer = new char[4096];
        char separator = '\0'; // not yet known
        bool dos = false, afterFirstCr = false;
        int read;
        while ((read = reader.Read(buffer, 0, buffer.Length)) > 0)
        {
            for (int i = 0; i < read; i++)
            {
                char c = buffer[i];
                if (afterFirstCr)
                {
                    // The CR just read ended no line yet: CRLF input, or CR input.
                    afterFirstCr = false;
                    dos = c == '\n';
                    separator = dos ? '\n' : '\r';
                    if (!dos)
                    {
                        yield return line.ToString();
                        line.Clear();
                    }
                }

                if (separator == '\0')
                {
                    if (c == '\r')
                    {
                        afterFirstCr = true;
                        continue;
                    }

                    if (c == '\n')
                        separator = '\n';
                }

                if (c != separator)
                {
                    // In CRLF input the first CR was held back; it is dropped with the LF.
                    line.Append(c);
                    continue;
                }

                if (dos && line.Length > 0 && line[^1] == '\r')
                    line.Length--;
                yield return line.ToString();
                line.Clear();
            }
        }

        if (afterFirstCr || line.Length > 0)
            yield return line.ToString();
    }

    // bedToBigBed -sort writes every line followed by LF through `sort -k1,1 -k2,2n` and reads the result again.
    private static IEnumerable<string> SortedLines(IEnumerable<string> lines)
    {
        var sorted = lines.Select(SortKey.Of).ToList();
        sorted.Sort(SortKey.Compare);
        var text = new StringBuilder();
        foreach (var key in sorted)
            text.Append(key.Line).Append('\n');
        return Lines(new StringReader(text.ToString()));
    }

    // The keys of `LC_ALL=C sort -k1,1 -k2,2n`: field 1 with its leading blanks (bytes), the number at the start of
    // field 2, then the whole line (bytes).
    private readonly record struct SortKey(string Line, byte[] Bytes, int FirstLength, string Integer, string Fraction, int Sign)
    {
        public static SortKey Of(string line)
        {
            int i = 0;
            while (i < line.Length && IsBlank(line[i]))
                i++;
            while (i < line.Length && !IsBlank(line[i]))
                i++;
            int firstLength = BigBedText.GetBytes(line[..i]).Length;

            while (i < line.Length && IsBlank(line[i]))
                i++;
            bool negative = i < line.Length && line[i] == '-';
            if (negative)
                i++;
            int from = i;
            while (i < line.Length && char.IsAsciiDigit(line[i]))
                i++;
            string integer = line[from..i].TrimStart('0');
            string fraction = "";
            if (i < line.Length && line[i] == '.')
            {
                from = ++i;
                while (i < line.Length && char.IsAsciiDigit(line[i]))
                    i++;
                fraction = line[from..i].TrimEnd('0');
            }

            int sign = negative ? -1 : 1;
            if (integer.Length == 0 && fraction.Length == 0)
                sign = 0;
            return new SortKey(line, BigBedText.GetBytes(line), firstLength, integer, fraction, sign);
        }

        public static int Compare(SortKey x, SortKey y)
        {
            int result = x.Bytes.AsSpan(0, x.FirstLength).SequenceCompareTo(y.Bytes.AsSpan(0, y.FirstLength));
            if (result != 0)
                return result;
            result = x.Sign.CompareTo(y.Sign);
            if (result == 0 && x.Sign != 0)
            {
                result = x.Integer.Length.CompareTo(y.Integer.Length);
                if (result == 0)
                    result = string.CompareOrdinal(x.Integer, y.Integer);
                if (result == 0)
                    result = string.CompareOrdinal(x.Fraction, y.Fraction);
                result *= x.Sign;
            }

            return result != 0 ? result : x.Bytes.AsSpan().SequenceCompareTo(y.Bytes);
        }

        private static bool IsBlank(char c) => c is ' ' or '\t';
    }

    // ------------------------------------------------------------------ chromosome sizes

    /// <summary>
    /// Reads a <c>chrom.sizes</c> file (name and length per line); a <c>.gz</c> or <c>.zip</c> file is decompressed,
    /// as kent does.
    /// </summary>
    public static IReadOnlyDictionary<string, long> ReadChromosomeSizes(string filePath)
    {
        ArgumentNullException.ThrowIfNull(filePath);
        using var stream = CompressedTextInput.Open(filePath);
        return ReadChromosomeSizes(new StringReader(string.Join('\n', ByteLines(stream)).TrimStart('\uFEFF')));
    }

    /// <summary><see cref="ReadChromosomeSizes(string)"/> over <c>chrom.sizes</c> text.</summary>
    public static IReadOnlyDictionary<string, long> ReadChromosomeSizes(TextReader reader)
    {
        ArgumentNullException.ThrowIfNull(reader);
        var sizes = new Dictionary<string, long>(StringComparer.Ordinal);
        while (reader.ReadLine() is { } line)
        {
            var fields = line.Split((char[]?)null, StringSplitOptions.RemoveEmptyEntries);
            if (fields.Length == 0 || fields[0][0] == '#')
                continue;
            if (fields.Length < 2 || !long.TryParse(fields[1], NumberStyles.None, CultureInfo.InvariantCulture, out long size))
                throw new InvalidDataException($"Not a chrom.sizes line: {line}");
            sizes[fields[0]] = size;
        }

        return sizes;
    }

    /// <summary>
    /// The sequence lengths of a UCSC <c>.2bit</c> file (versions 0 and 1, either byte order), for use as the
    /// chromosome sizes, as <c>bedToBigBed -sizesIs2Bit</c> (kent <c>twoBitChromHash</c>).
    /// </summary>
    /// <exception cref="InvalidDataException">The file is not a .2bit file or is truncated.</exception>
    public static IReadOnlyDictionary<string, long> ReadTwoBitSizes(string filePath)
    {
        ArgumentNullException.ThrowIfNull(filePath);
        using var stream = File.OpenRead(filePath);
        var number = new byte[8];
        bool bigEndian = false;

        void Fill(Span<byte> bytes)
        {
            if (stream.ReadAtLeast(bytes, bytes.Length, throwOnEndOfStream: false) != bytes.Length)
                throw new InvalidDataException("Truncated .2bit file.");
        }

        uint U32()
        {
            Fill(number.AsSpan(0, 4));
            return bigEndian
                ? BinaryPrimitives.ReadUInt32BigEndian(number)
                : BinaryPrimitives.ReadUInt32LittleEndian(number);
        }

        uint signature = U32();
        if (signature == BinaryPrimitives.ReverseEndianness(TwoBitSignature))
            bigEndian = true;
        else if (signature != TwoBitSignature)
            throw new InvalidDataException("Not a .2bit file (wrong signature).");
        uint version = U32();
        if (version > 1)
            throw new InvalidDataException($"Unsupported .2bit version {version}.");
        uint count = U32();
        U32(); // reserved

        var index = new List<(string Name, long Offset)>();
        var name = new byte[255];
        for (uint i = 0; i < count; i++)
        {
            Fill(number.AsSpan(0, 1));
            int length = number[0];
            Fill(name.AsSpan(0, length));
            long offset;
            if (version == 0)
            {
                offset = U32();
            }
            else
            {
                Fill(number);
                offset = bigEndian
                    ? BinaryPrimitives.ReadInt64BigEndian(number)
                    : BinaryPrimitives.ReadInt64LittleEndian(number);
            }

            index.Add((BigBedText.GetString(name.AsSpan(0, length)), offset));
        }

        var sizes = new Dictionary<string, long>(StringComparer.Ordinal);
        foreach (var (sequence, offset) in index)
        {
            if (offset < 0 || offset > stream.Length)
                throw new InvalidDataException("Truncated .2bit file.");
            stream.Position = offset;
            sizes[sequence] = U32();
        }

        return sizes;
    }
}
