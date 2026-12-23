using System.Globalization;
using System.Text;

namespace Seqeron.Genomics.IO;

/// <summary>
/// One line of a <c>.fai</c> index (htslib <c>faidx.5</c>).
/// </summary>
/// <param name="Name">Sequence name: the header text up to the first whitespace.</param>
/// <param name="Length">Number of bases.</param>
/// <param name="Offset">Zero-based byte offset of the first base in the file.</param>
/// <param name="LineBases">Bases per sequence line.</param>
/// <param name="LineWidth">Bytes per sequence line, line terminator included.</param>
/// <param name="QualOffset">Byte offset of the first quality value (FASTQ only; <c>null</c> for FASTA).</param>
/// <remarks>Research-grade, alpha, not for clinical or diagnostic use.</remarks>
public sealed record FaiEntry(string Name, long Length, long Offset, int LineBases, int LineWidth, long? QualOffset);

/// <summary>
/// Random access to a plain-text FASTA or FASTQ file through a <c>.fai</c> index, following samtools / htslib
/// <c>faidx</c>: index construction, <c>.fai</c> text write / read and region fetch.
/// </summary>
/// <remarks>
/// <para>Research-grade, alpha, not for clinical or diagnostic use.</para>
/// <para>Sources (htslib / samtools 1.19):
/// format <see href="https://raw.githubusercontent.com/samtools/htslib/1.19/faidx.5">faidx.5</see>;
/// <see href="https://raw.githubusercontent.com/samtools/htslib/1.19/faidx.c">htslib faidx.c</see>
/// (<c>fai_build_core</c>, <c>fai_save</c>, <c>fai_read</c>, <c>fai_get_val</c>, <c>fai_retrieve</c>);
/// <see href="https://raw.githubusercontent.com/samtools/htslib/1.19/hts.c">htslib hts.c</see>
/// (<c>hts_parse_region</c>, <c>hts_parse_decimal</c>);
/// <see href="https://raw.githubusercontent.com/samtools/samtools/1.19/faidx.c">samtools faidx.c</see>
/// (reverse complement table). Evidence: <c>docs/Evidence/IO-FAIDX-001-Evidence.md</c>.</para>
/// <para>BGZF-compressed input (<c>.gzi</c> block seek) is not supported: decompress first. The <c>.fai</c> offsets of a
/// compressed file refer to the uncompressed text, so such an index can be used on the decompressed stream.</para>
/// <para>An instance moves the position of its stream and is therefore not thread-safe. The stream is owned by the
/// caller and is not disposed.</para>
/// </remarks>
public sealed class IndexedFasta
{
    /// <summary>Coordinate meaning "to the end of the sequence" (htslib <c>HTS_POS_MAX</c>).</summary>
    private const long ToEnd = long.MaxValue;

    private const int FastaColumns = 4;
    private const int FastqColumns = 5;

    private readonly Stream _stream;
    private readonly Dictionary<string, FaiEntry> _entries = new(StringComparer.Ordinal);

    /// <summary>
    /// Opens indexed access over <paramref name="stream"/>. Index offsets are byte positions from the start of the stream.
    /// </summary>
    /// <param name="stream">Readable and seekable uncompressed FASTA / FASTQ bytes.</param>
    /// <param name="index">The index of that file; of two entries with the same name the first is used (htslib).</param>
    /// <exception cref="ArgumentNullException">An argument or an index entry is null.</exception>
    /// <exception cref="ArgumentException">The stream cannot be read or cannot seek.</exception>
    public IndexedFasta(Stream stream, IEnumerable<FaiEntry> index)
    {
        ArgumentNullException.ThrowIfNull(stream);
        ArgumentNullException.ThrowIfNull(index);
        if (!stream.CanRead || !stream.CanSeek)
            throw new ArgumentException("The stream must be readable and seekable.", nameof(stream));

        _stream = stream;
        foreach (FaiEntry entry in index)
        {
            if (entry is null)
                throw new ArgumentNullException(nameof(index), "The index holds a null entry.");
            _entries.TryAdd(entry.Name, entry);
        }
    }

    /// <summary>
    /// Builds the index of a FASTA or FASTQ text. Offsets and line widths are counted in the bytes of the UTF-8 encoding
    /// of <paramref name="fastaText"/> (without a byte-order mark), so they fit the file only if the file holds exactly
    /// those bytes; for a file on disk prefer <see cref="BuildIndex(Stream)"/>.
    /// </summary>
    /// <param name="fastaText">Whole file content.</param>
    /// <returns>Index entries in file order.</returns>
    /// <exception cref="ArgumentNullException"><paramref name="fastaText"/> is null.</exception>
    /// <exception cref="FormatException">samtools would refuse to index the input (see <see cref="BuildIndex(Stream)"/>).</exception>
    public static IReadOnlyList<FaiEntry> BuildIndex(string fastaText)
    {
        ArgumentNullException.ThrowIfNull(fastaText);
        using var stream = new MemoryStream(Encoding.UTF8.GetBytes(fastaText), writable: false);
        return BuildIndex(stream);
    }

    /// <summary>
    /// Builds the index from file bytes, reading <paramref name="fasta"/> from its current position (offset 0 of the
    /// index) to the end; the port of htslib <c>fai_build_core</c>. As in samtools, an empty record before another one is
    /// left out, and of two records with the same name only the first is indexed.
    /// </summary>
    /// <param name="fasta">Uncompressed FASTA or FASTQ bytes.</param>
    /// <returns>Index entries in file order.</returns>
    /// <exception cref="ArgumentNullException"><paramref name="fasta"/> is null.</exception>
    /// <exception cref="FormatException">
    /// Uneven line lengths inside a record, a blank line inside a sequence, text outside a record, mixed '&gt;' and '@'
    /// records, a quality string that does not match its sequence, or no indexable last record.
    /// </exception>
    public static IReadOnlyList<FaiEntry> BuildIndex(Stream fasta)
    {
        ArgumentNullException.ThrowIfNull(fasta);
        return new IndexBuilder(fasta).Build();
    }

    /// <summary>
    /// Formats an index as <c>.fai</c> text: TAB separated, LF terminated, five columns, plus QUALOFFSET for entries
    /// that have one (htslib <c>fai_save</c>).
    /// </summary>
    /// <param name="index">Entries in file order.</param>
    /// <returns>The <c>.fai</c> text.</returns>
    /// <exception cref="ArgumentNullException"><paramref name="index"/> is null.</exception>
    public static string WriteFai(IEnumerable<FaiEntry> index)
    {
        ArgumentNullException.ThrowIfNull(index);
        using var writer = new StringWriter(CultureInfo.InvariantCulture);
        WriteFai(writer, index);
        return writer.ToString();
    }

    /// <summary>Writes an index as <c>.fai</c> text; see <see cref="WriteFai(IEnumerable{FaiEntry})"/>.</summary>
    /// <param name="writer">Destination; its <see cref="TextWriter.NewLine"/> is not used.</param>
    /// <param name="index">Entries in file order.</param>
    /// <exception cref="ArgumentNullException">An argument is null.</exception>
    public static void WriteFai(TextWriter writer, IEnumerable<FaiEntry> index)
    {
        ArgumentNullException.ThrowIfNull(writer);
        ArgumentNullException.ThrowIfNull(index);
        foreach (FaiEntry entry in index)
        {
            writer.Write(string.Create(CultureInfo.InvariantCulture,
                $"{entry.Name}\t{entry.Length}\t{entry.Offset}\t{entry.LineBases}\t{entry.LineWidth}"));
            if (entry.QualOffset is long qualOffset)
                writer.Write(string.Create(CultureInfo.InvariantCulture, $"\t{qualOffset}"));
            writer.Write('\n');
        }
    }

    /// <summary>Parses <c>.fai</c> text; see <see cref="ReadFai(TextReader)"/>.</summary>
    /// <param name="faiText">The <c>.fai</c> content.</param>
    /// <returns>Index entries in file order.</returns>
    /// <exception cref="ArgumentNullException"><paramref name="faiText"/> is null.</exception>
    /// <exception cref="FormatException">A line cannot be understood.</exception>
    public static IReadOnlyList<FaiEntry> ReadFai(string faiText)
    {
        ArgumentNullException.ThrowIfNull(faiText);
        using var reader = new StringReader(faiText);
        return ReadFai(reader);
    }

    /// <summary>
    /// Parses a <c>.fai</c> index (htslib <c>fai_read</c>): the name ends at the first whitespace and the numbers are
    /// whitespace separated.
    /// </summary>
    /// <remarks>
    /// htslib is told the format by its caller; here the first line decides it: with a fifth number (QUALOFFSET) the
    /// index is FASTQ, otherwise FASTA. In a FASTQ index every line needs five numbers. In a FASTA index only the first
    /// four are read, so a six-column line inside a five-column index is accepted and its sixth column is ignored
    /// (<c>QualOffset</c> is <c>null</c>), as <c>samtools faidx</c> does. Further columns are ignored in both formats.
    /// Of two lines with the same name the first is kept. Unlike <c>sscanf</c>, a number followed by other characters in
    /// the same column (for example <c>5x</c>) and negative numbers are refused.
    /// </remarks>
    /// <param name="reader">The <c>.fai</c> text.</param>
    /// <returns>Index entries in file order.</returns>
    /// <exception cref="ArgumentNullException"><paramref name="reader"/> is null.</exception>
    /// <exception cref="FormatException">A line has too few, non-numeric or out-of-range columns.</exception>
    public static IReadOnlyList<FaiEntry> ReadFai(TextReader reader)
    {
        ArgumentNullException.ThrowIfNull(reader);
        var entries = new List<FaiEntry>();
        var names = new HashSet<string>(StringComparer.Ordinal);
        bool? fastq = null;
        int lineNumber = 0;
        while (reader.ReadLine() is { } line)
        {
            lineNumber++;
            fastq ??= HasQualityColumn(line);
            FaiEntry entry = ParseFaiLine(line, fastq.Value, lineNumber);
            if (names.Add(entry.Name))
                entries.Add(entry);
        }

        return entries;
    }

    /// <summary>
    /// Returns bases <paramref name="start"/>..<paramref name="end"/> (1-based, inclusive) of a sequence, without line
    /// terminators and with the letters as stored. A region reaching past the end is truncated; one that starts past the
    /// end gives an empty string (htslib <c>fai_get_val</c>).
    /// </summary>
    /// <param name="name">Sequence name exactly as in the index (no region syntax).</param>
    /// <param name="start">First base, at least 1.</param>
    /// <param name="end">Last base, at least <paramref name="start"/>.</param>
    /// <param name="reverseComplement">
    /// Return the reverse complement, as <c>samtools faidx -i</c> (IUPAC, case kept, U to A, other characters unchanged;
    /// <see cref="SequenceExtensions.ReverseComplementKeepingCase(string)"/>).
    /// </param>
    /// <returns>The sequence.</returns>
    /// <exception cref="ArgumentNullException"><paramref name="name"/> is null.</exception>
    /// <exception cref="KeyNotFoundException">The index has no such sequence.</exception>
    /// <exception cref="ArgumentOutOfRangeException"><paramref name="start"/> is below 1.</exception>
    /// <exception cref="ArgumentException"><paramref name="start"/> is greater than <paramref name="end"/>.</exception>
    /// <exception cref="InvalidDataException">The index does not fit the file (for example the file is truncated).</exception>
    public string Fetch(string name, long start, long end, bool reverseComplement = false)
    {
        ArgumentNullException.ThrowIfNull(name);
        FaiEntry entry = Lookup(name);
        ArgumentOutOfRangeException.ThrowIfLessThan(start, 1);
        if (start > end)
            throw new ArgumentException($"Region start {start} is after its end {end}.", nameof(end));

        return Retrieve(entry, start - 1, end, reverseComplement);
    }

    /// <summary>
    /// Fetches a samtools region string (htslib <c>hts_parse_region</c>), coordinates 1-based and inclusive:
    /// <c>name</c>, <c>name:start-end</c>, <c>name:start</c> or <c>name:start-</c> (to the end), <c>name:-end</c> (from
    /// the first base), and <c>{name}</c> / <c>{name}:start-end</c> to quote a name that contains a colon. Numbers may
    /// hold thousands commas and the <c>k</c>, <c>M</c>, <c>G</c> or exponent forms of <c>hts_parse_decimal</c>.
    /// </summary>
    /// <remarks>
    /// Deliberate deviation: an explicit start of 0 is refused, where htslib 1.19 returns an empty sequence for
    /// <c>name:0-N</c> (and the whole sequence for <c>name:0</c>).
    /// </remarks>
    /// <param name="region">Region string.</param>
    /// <param name="reverseComplement">Return the reverse complement, as <c>samtools faidx -i</c>.</param>
    /// <returns>The sequence; see <see cref="Fetch(string, long, long, bool)"/> for truncation.</returns>
    /// <exception cref="ArgumentNullException"><paramref name="region"/> is null.</exception>
    /// <exception cref="KeyNotFoundException">The index has no such sequence.</exception>
    /// <exception cref="FormatException">Malformed region, or a name that could also be read as a range.</exception>
    /// <exception cref="ArgumentOutOfRangeException">The start is 0 or negative.</exception>
    /// <exception cref="ArgumentException">The start is after the end.</exception>
    /// <exception cref="InvalidDataException">The index does not fit the file.</exception>
    public string Fetch(string region, bool reverseComplement = false)
    {
        ArgumentNullException.ThrowIfNull(region);
        var (entry, begin, end) = ParseRegion(region);
        return Retrieve(entry, begin, end, reverseComplement);
    }

    private FaiEntry Lookup(string name) =>
        _entries.TryGetValue(name, out FaiEntry? entry)
            ? entry
            : throw new KeyNotFoundException($"Reference '{name}' is not in the index.");

    /// <summary>htslib <c>fai_get_val</c> clamping and <c>fai_retrieve</c>; 0-based half-open coordinates.</summary>
    private string Retrieve(FaiEntry entry, long begin, long end, bool reverseComplement)
    {
        end = Math.Min(end, entry.Length);
        begin = Math.Min(begin, end);

        if (entry.LineBases <= 0 || entry.LineWidth <= 0 || entry.Offset < 0 || begin < 0)
            throw new InvalidDataException($"Invalid index entry for '{entry.Name}'.");

        long count = end - begin;
        if (count == 0)
            return string.Empty;

        // Every base takes at least one byte, so this bounds the allocation by the file size.
        Int128 position = entry.Offset + (Int128)(begin / entry.LineBases) * entry.LineWidth + begin % entry.LineBases;
        if (position + count > _stream.Length)
            throw UnexpectedEndOfFile(entry);
        if (count > Array.MaxLength)
            throw new ArgumentOutOfRangeException(nameof(end), count, "The region is too long for one string.");

        _stream.Position = (long)position;
        var bases = new byte[count];
        var buffer = new byte[(int)Math.Min(count + count / entry.LineBases + 1, 1 << 16)];
        int filled = 0;
        while (filled < bases.Length)
        {
            int read = _stream.Read(buffer, 0, buffer.Length);
            if (read == 0)
                throw UnexpectedEndOfFile(entry);
            for (int i = 0; i < read && filled < bases.Length; i++)
            {
                if (IsGraphic(buffer[i]))
                    bases[filled++] = buffer[i];
            }
        }

        string sequence = Encoding.ASCII.GetString(bases);
        return reverseComplement ? SequenceExtensions.ReverseComplementKeepingCase(sequence) : sequence;
    }

    private static InvalidDataException UnexpectedEndOfFile(FaiEntry entry) =>
        new($"Unexpected end of file while reading '{entry.Name}': the index does not fit the file.");

    /// <summary>C <c>isgraph</c> in the "C" locale: the bytes htslib counts as bases.</summary>
    private static bool IsGraphic(int value) => value is > ' ' and < 127;

    /// <summary>C <c>isspace</c> in the "C" locale.</summary>
    private static bool IsSpace(int value) => value is ' ' or (>= '\t' and <= '\r');

    #region .fai lines

    private static string[] SplitFaiColumns(string line, out string name)
    {
        int nameEnd = 0;
        while (nameEnd < line.Length && !IsSpace(line[nameEnd]))
            nameEnd++;

        name = line[..nameEnd];
        return line[nameEnd..].Split([' ', '\t', '\n', '\v', '\f', '\r'], StringSplitOptions.RemoveEmptyEntries);
    }

    private static bool TryParseColumn(string text, out long value) =>
        long.TryParse(text, NumberStyles.AllowLeadingSign, CultureInfo.InvariantCulture, out value) && value >= 0;

    private static bool HasQualityColumn(string line)
    {
        string[] columns = SplitFaiColumns(line, out _);
        return columns.Length >= FastqColumns && TryParseColumn(columns[FastqColumns - 1], out _);
    }

    private static FaiEntry ParseFaiLine(string line, bool fastq, int lineNumber)
    {
        string[] columns = SplitFaiColumns(line, out string name);
        int required = fastq ? FastqColumns : FastaColumns;
        Span<long> values = stackalloc long[FastqColumns];
        bool valid = columns.Length >= required;
        for (int i = 0; valid && i < required; i++)
            valid = TryParseColumn(columns[i], out values[i]);

        if (!valid || values[2] > int.MaxValue || values[3] > int.MaxValue)
        {
            throw new FormatException(
                $"Could not understand {(fastq ? "FASTQ" : "FASTA")} index line {lineNumber}.");
        }

        return new FaiEntry(name, values[0], values[1], (int)values[2], (int)values[3], fastq ? values[4] : null);
    }

    #endregion

    #region Region strings

    /// <summary>
    /// htslib <c>hts_parse_region</c> with the flags of <c>faidx</c> (thousands separators on, single coordinate means
    /// "to the end"). Returns the entry and 0-based half-open coordinates, not yet clamped.
    /// </summary>
    private (FaiEntry Entry, long Begin, long End) ParseRegion(string region)
    {
        string text = region;
        int colon = -1;
        int quoted = 0;

        if (text.StartsWith('{'))
        {
            int close = text.IndexOf('}', StringComparison.Ordinal);
            if (close < 0)
                throw new FormatException($"Mismatching braces in region '{region}'.");
            text = text[1..];
            quoted = 1;
            if (close < text.Length && text[close] == ':')
                colon = close;
        }
        else
        {
            colon = text.LastIndexOf(':');
        }

        if (colon < 0)
            return (Lookup(text[..Math.Max(0, text.Length - quoted)]), 0, ToEnd);

        if (quoted == 0 && _entries.TryGetValue(text, out FaiEntry? whole))
        {
            string prefix = text[..colon];
            if (_entries.ContainsKey(prefix))
                throw new FormatException($"Range is ambiguous. Use {{{text}}} or {{{prefix}}}{text[colon..]} instead.");
            return (whole, 0, ToEnd);
        }

        FaiEntry entry = Lookup(text[..(colon - quoted)]);
        var (begin, end) = ParseRange(text[(colon + 1)..], region);
        return (entry, begin, end);
    }

    /// <summary>The part of <c>hts_parse_region</c> after the colon.</summary>
    private static (long Begin, long End) ParseRange(string range, string region)
    {
        long first = ParseDecimal(range, 0, out int next, out bool hasDigits);
        char following = CharAt(range, next);

        // "name:-end" (and an empty range) mean "from the first base".
        if (first <= 0 && (following is '\0' or ',' || char.IsAsciiDigit(following)))
        {
            if (hasDigits && first == 0 && !range.TrimStart().StartsWith('-'))
                throw StartOutOfRange(region);
            return (0, first == 0 ? ToEnd : -first);
        }

        if (first < 0)
            throw StartOutOfRange(region);

        long end = ToEnd;
        if (following == '-')
        {
            end = ParseDecimal(range, next + 1, out int after, out _);
            if (CharAt(range, after) is not ('\0' or ','))
                throw UnexpectedText(region);
            if (end == 0)
                end = ToEnd; // "name:start-" is "name:start-<end>"
        }
        else if (following != '\0')
        {
            throw UnexpectedText(region);
        }

        if (first == 0)
            throw StartOutOfRange(region);
        if (first > end)
            throw new ArgumentException($"Region start is after its end in '{region}'.", nameof(region));

        return (first - 1, end);
    }

    private static char CharAt(string text, int index) => index < text.Length ? text[index] : '\0';

    private static ArgumentOutOfRangeException StartOutOfRange(string region) =>
        new(nameof(region), region, "Region coordinates must be greater than 0.");

    private static FormatException UnexpectedText(string region) =>
        new($"Unexpected string in region '{region}'.");

    /// <summary>
    /// htslib <c>hts_parse_decimal</c>: sign, digits with thousands commas, decimal part, then an exponent or a
    /// <c>k</c>/<c>M</c>/<c>G</c> suffix. Without any digit <paramref name="next"/> stays at <paramref name="from"/>.
    /// Values saturate instead of overflowing.
    /// </summary>
    private static long ParseDecimal(string text, int from, out int next, out bool hasDigits)
    {
        int i = from;
        while (IsSpace(CharAt(text, i)))
            i++;

        bool negative = CharAt(text, i) == '-';
        if (negative || CharAt(text, i) == '+')
            i++;

        long value = 0;
        int digits = 0;
        int decimals = 0;
        for (; char.IsAsciiDigit(CharAt(text, i)) || CharAt(text, i) == ','; i++)
        {
            if (text[i] == ',')
                continue;
            value = PushDigit(value, text[i]);
            digits++;
        }

        if (CharAt(text, i) == '.')
        {
            for (i++; char.IsAsciiDigit(CharAt(text, i)); i++, digits++, decimals++)
                value = PushDigit(value, text[i]);
        }

        value = Scale(value, ParseExponent(text, ref i) - decimals);
        hasDigits = digits > 0;
        next = hasDigits ? i : from;
        return negative ? -value : value;
    }

    private static int ParseExponent(string text, ref int i)
    {
        char symbol = char.ToUpperInvariant(CharAt(text, i));
        int suffix = symbol switch
        {
            'K' => 3,
            'M' => 6,
            'G' => 9,
            _ => 0,
        };
        if (suffix != 0)
        {
            i++;
            return suffix;
        }

        if (symbol != 'E')
            return 0;

        i++;
        bool negative = CharAt(text, i) == '-';
        if (negative || CharAt(text, i) == '+')
            i++;

        long exponent = 0;
        for (; char.IsAsciiDigit(CharAt(text, i)); i++)
            exponent = Math.Min(PushDigit(exponent, text[i]), 1000);

        return (int)(negative ? -exponent : exponent);
    }

    private static long PushDigit(long value, char digit) =>
        value > (long.MaxValue - 9) / 10 ? long.MaxValue : value * 10 + (digit - '0');

    private static long Scale(long value, int exponent)
    {
        for (; exponent > 0 && value != 0 && value != long.MaxValue; exponent--)
            value = value > long.MaxValue / 10 ? long.MaxValue : value * 10;
        for (; exponent < 0 && value != 0; exponent++)
            value /= 10;
        return value;
    }

    #endregion

    #region Index construction (htslib fai_build_core)

    private enum ReadState
    {
        OutsideRecord,
        Name,
        Sequence,
        SequenceEnd,
        Quality,
    }

    private sealed class IndexBuilder(Stream input)
    {
        private readonly byte[] _buffer = new byte[1 << 16];
        private readonly List<FaiEntry> _entries = [];
        private readonly HashSet<string> _names = new(StringComparer.Ordinal);
        private int _buffered;
        private int _next;
        private long _consumed;

        private ReadState _state = ReadState.OutsideRecord;
        private bool? _fastq;
        private bool _complete;
        private int _lineNumber = 1;
        private string _name = string.Empty;
        private long _sequenceOffset;
        private long _qualityOffset;
        private long _sequenceLength;
        private long _qualityLength;
        private long _lineBytes;
        private long _lineBases;

        public IReadOnlyList<FaiEntry> Build()
        {
            int c;
            while ((c = Read()) >= 0)
            {
                switch (_state)
                {
                    case ReadState.OutsideRecord:
                        BetweenRecords(c);
                        break;
                    case ReadState.Name:
                        Header(c);
                        break;
                    case ReadState.Sequence:
                        SequenceLine(c);
                        break;
                    case ReadState.SequenceEnd:
                        PlusLine(c);
                        break;
                    default:
                        QualityLine(c);
                        break;
                }
            }

            if (!_complete)
                throw Error("The last record has no complete sequence, or the input holds no record");

            AddEntry();
            return _entries;
        }

        private int Read()
        {
            if (_next == _buffered)
            {
                _buffered = input.Read(_buffer, 0, _buffer.Length);
                _next = 0;
                if (_buffered == 0)
                    return -1;
            }

            _consumed++;
            return _buffer[_next++];
        }

        private void SkipLine()
        {
            int c;
            do
            {
                c = Read();
            }
            while (c >= 0 && c != '\n');
        }

        private FormatException Error(string message) => new($"{message} (line {_lineNumber}).");

        private void AddEntry()
        {
            // Of two records with one name only the first is indexed (fai_insert_index).
            if (!_names.Add(_name))
                return;

            if (_lineBytes > int.MaxValue)
                throw Error($"Line too long in sequence '{_name}'");

            _entries.Add(new FaiEntry(_name, _sequenceLength, _sequenceOffset, (int)_lineBases, (int)_lineBytes,
                _fastq == true ? _qualityOffset : null));
        }

        private void BetweenRecords(int c)
        {
            switch (c)
            {
                case '>':
                case '@':
                    bool fastq = c == '@';
                    if (_fastq is bool format && format != fastq)
                        throw Error("FASTA ('>') and FASTQ ('@') records are mixed");
                    _fastq = fastq;
                    _state = ReadState.Name;
                    break;
                case '\r':
                    if (Read() != '\n')
                        throw Error("Carriage return not followed by a new line");
                    _lineNumber++;
                    break;
                case '\n':
                    _lineNumber++;
                    break;
                default:
                    throw Error("Unexpected character outside a record");
            }
        }

        private void Header(int c)
        {
            if (_complete)
            {
                AddEntry();
                _complete = false;
            }

            var name = new List<byte>();
            do
            {
                if (!IsSpace(c))
                    name.Add((byte)c);
                else if (name.Count > 0 || c == '\n')
                    break;
            }
            while ((c = Read()) >= 0);

            _name = Encoding.UTF8.GetString([.. name]);
            if (c < 0)
                throw Error($"The last record '{_name}' has no sequence");
            if (c != '\n')
                SkipLine();

            _state = ReadState.Sequence;
            _sequenceLength = _qualityLength = _lineBases = _lineBytes = 0;
            _sequenceOffset = _consumed;
            _lineNumber++;
        }

        /// <summary>Reads the rest of a line: bytes including the terminator (also at end of file) and graphic bytes.</summary>
        private (long Bytes, long Bases) MeasureLine(int c)
        {
            long bytes = 0;
            long bases = 0;
            do
            {
                bytes++;
                if (IsGraphic(c))
                    bases++;
            }
            while ((c = Read()) >= 0 && c != '\n');

            return (bytes + 1, bases);
        }

        private void SequenceLine(int c)
        {
            if (_fastq == false)
            {
                if (c == '\n')
                {
                    _state = ReadState.OutsideRecord;
                    _lineNumber++;
                    return;
                }

                if (c == '>')
                {
                    _state = ReadState.Name;
                    return;
                }

                _complete = true;
            }
            else if (c == '+')
            {
                StartQuality();
                return;
            }
            else if (c == '\n')
            {
                throw Error($"Empty line in sequence '{_name}'");
            }

            var (bytes, bases) = MeasureLine(c);
            _sequenceLength += bases;

            if (_lineBytes == 0)
            {
                _lineBytes = bytes;
                _lineBases = bases;
            }
            else if (bytes < _lineBytes)
            {
                // Only the last line of a record may be shorter.
                _state = _fastq == true ? ReadState.SequenceEnd : ReadState.OutsideRecord;
            }
            else if (bytes > _lineBytes)
            {
                throw Error($"Different line length in sequence '{_name}'");
            }

            _lineNumber++;
        }

        private void StartQuality()
        {
            SkipLine();
            _state = ReadState.Quality;
            _qualityOffset = _consumed;
            _lineNumber++;
        }

        private void PlusLine(int c)
        {
            if (c != '+')
                throw Error("Expected a '+' line");
            StartQuality();
        }

        private void QualityLine(int c)
        {
            if (c == '\n')
            {
                if (!_complete)
                    throw Error($"Empty line in the quality of '{_name}'");
                _state = ReadState.OutsideRecord;
                _lineNumber++;
                return;
            }

            if (c == '@' && _complete)
            {
                _state = ReadState.Name;
                return;
            }

            var (bytes, bases) = MeasureLine(c);
            _qualityLength += bases;

            if (bytes > _lineBytes)
                throw Error($"Quality line too long in '{_name}'");

            if (_qualityLength == _sequenceLength)
                _complete = true;
            else if (_qualityLength > _sequenceLength)
                throw Error($"Quality longer than sequence in '{_name}'");
            else if (bytes < _lineBytes)
                throw Error($"Quality line too short in '{_name}'");

            _lineNumber++;
        }
    }

    #endregion
}
