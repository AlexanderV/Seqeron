namespace Seqeron.Genomics.IO;

/// <summary>
/// Region queries on a BGZF-compressed, coordinate-sorted, tab-delimited file with a tabix or CSI index (VCF,
/// BED, GFF, SAM or any generic layout). Returns the lines <c>tabix file chr:start-end</c> (htslib 1.24
/// <c>tbx.c</c>) returns; the column layout comes from the index. For VCF records use
/// <see cref="IndexedVcfReader"/>.
/// </summary>
/// <remarks>Not thread-safe, and one query must be finished before the next starts.</remarks>
public sealed class TabixReader : IDisposable
{
    private readonly BgzfReader _data;
    private readonly TabixConfig _config;

    /// <summary>The loaded index.</summary>
    public TabixIndex Index { get; }

    /// <summary>Sequence names, in index order.</summary>
    public IReadOnlyList<string> SequenceNames => Index.SequenceNames;

    private TabixReader(BgzfReader data, TabixIndex index)
    {
        _data = data;
        Index = index;
        _config = index.Config
            ?? throw new InvalidDataException("The index has no column layout (a BCF index?); use IndexedVcfReader.");
        if ((_config.Preset & 0xffff) > 2)
            throw new NotSupportedException($"Tabix preset {_config.Preset & 0xffff} is not supported.");
    }

    /// <summary>
    /// Opens <paramref name="filePath"/> with <paramref name="indexPath"/>, or with the <c>.csi</c> or
    /// <c>.tbi</c> file next to it.
    /// </summary>
    public static TabixReader Open(string filePath, string? indexPath = null)
    {
        var index = TabixIndex.Load(indexPath ?? FindIndex(filePath));
        var data = BgzfReader.OpenComplete(filePath);
        try
        {
            return new TabixReader(data, index);
        }
        catch
        {
            data.Dispose();
            throw;
        }
    }

    // htslib looks for .csi first, then .tbi.
    internal static string FindIndex(string filePath)
    {
        foreach (var suffix in new[] { ".csi", ".tbi" })
        {
            if (File.Exists(filePath + suffix))
                return filePath + suffix;
        }

        throw new FileNotFoundException($"No .csi or .tbi index found for '{filePath}'.", filePath + ".tbi");
    }

    /// <summary>The header lines (as <c>tabix -H</c>): the leading lines that start with the meta character.</summary>
    public IEnumerable<string> ReadHeaderLines()
    {
        _data.SeekVirtual(0);
        while (_data.ReadLine() is { } line && line.Length > 0 && line[0] == _config.MetaChar)
            yield return line;
    }

    /// <summary>
    /// Lines of <paramref name="sequence"/> overlapping [<paramref name="start"/>, <paramref name="end"/>]
    /// (1-based, inclusive, whatever the file's own convention), in file order.
    /// </summary>
    public IEnumerable<string> Query(string sequence, long start = 1, long end = long.MaxValue)
    {
        ArgumentNullException.ThrowIfNull(sequence);
        return Overlapping(sequence, start, end);
    }

    private IEnumerable<string> Overlapping(string sequence, long start, long end)
    {
        int id = Index.GetSequenceId(sequence);
        long begin = Math.Max(start - 1, 0);
        if (id < 0 || end <= begin)
            yield break;

        // One base to the left: tbx places a record by its own end, see GetInterval.
        foreach (var (chunkBegin, chunkEnd) in Index.GetChunks(id, begin - 1, end))
        {
            _data.SeekVirtual(chunkBegin);
            while (_data.VirtualPosition < chunkEnd && _data.ReadLine() is { } line)
            {
                if (line.Length == 0 || line[0] == _config.MetaChar)
                    continue;
                if (GetInterval(line, _config) is not { } interval || interval.Sequence != sequence)
                    continue;
                if (interval.Begin >= end)
                    yield break; // sorted: nothing later overlaps
                if (interval.End > begin)
                    yield return line;
            }
        }
    }

    // htslib tbx_parse1: the sequence name and 0-based half-open interval of a data line, or null.
    internal static (string Sequence, long Begin, long End)? GetInterval(string line, TabixConfig config)
    {
        var fields = line.Split('\t');
        int preset = config.Preset & 0xffff;
        if (config.SequenceColumn < 1 || config.SequenceColumn > fields.Length
            || config.BeginColumn < 1 || config.BeginColumn > fields.Length)
            return null;

        if (!TryParseLeading(fields[config.BeginColumn - 1], out long begin))
            return null;
        long end = config.BeginColumn <= config.EndColumn ? begin : -1;
        if (!config.IsZeroBased)
            begin--;
        else if (config.BeginColumn <= config.EndColumn)
            end++;
        if (begin < 0) begin = 0;
        if (end < 1) end = 1;

        if (preset == 0 && config.EndColumn != config.BeginColumn
            && config.EndColumn >= 1 && config.EndColumn <= fields.Length)
        {
            if (!TryParseLeading(fields[config.EndColumn - 1], out end))
                return null;
        }
        else if (preset == 1 && fields.Length >= 6) // SAM: reference length of the CIGAR
        {
            long length = 0, operation = 0;
            foreach (char c in fields[5])
            {
                if (char.IsAsciiDigit(c)) { operation = operation * 10 + (c - '0'); continue; }
                if (char.ToUpperInvariant(c) is 'M' or 'D' or 'N') length += operation;
                operation = 0;
            }

            end = begin + Math.Max(length, 1);
        }
        else if (preset == 2 && fields.Length >= 4)
        {
            end = GetVcfEnd(fields, begin);
        }

        return end < 0 ? null : (fields[config.SequenceColumn - 1], begin, end);
    }

    // The VCF branch of tbx_parse1 (REF length, END, SVLEN of symbolic DEL/DUP/CNV/INV, gVCF FORMAT LEN).
    // As htslib, it ends a SVLEN-only allele one base before vcf.c's record end.
    private static long GetVcfEnd(string[] fields, long begin)
    {
        long referenceLength = fields[3].Length;
        long end = referenceLength > 0 ? begin + referenceLength : begin;
        var alts = fields.Length > 4 ? fields[4].Split(',') : [];
        bool referenceBlock = alts.Any(a => a is "<*>" or "<NON_REF>");
        long svLength = 0, formatLength = 0;

        if (fields.Length > 7)
        {
            var info = fields[7].Split(';');
            var endValue = info.FirstOrDefault(p => p.StartsWith("END=", StringComparison.Ordinal));
            if (endValue != null && endValue.Length > 4 && endValue[4] != '.'
                && TryParseLeading(endValue.AsSpan(4), out long infoEnd) && infoEnd > begin)
                end = infoEnd;

            var svlen = info.FirstOrDefault(p => p.StartsWith("SVLEN=", StringComparison.Ordinal));
            if (svlen != null)
            {
                var values = svlen[6..].Split(',');
                for (int i = 0; i < values.Length && i < alts.Length; i++)
                {
                    long value = 1;
                    if (VcfParser.SpansReference(alts[i]))
                        value = TryParseLeading(values[i], out long parsed) ? Math.Abs(parsed) : 0;
                    svLength = Math.Max(svLength, value);
                }
            }
        }

        if (referenceBlock && fields.Length > 9)
        {
            int position = Array.IndexOf(fields[8].Split(':'), "LEN");
            if (position >= 0)
            {
                for (int i = 9; i < fields.Length; i++)
                {
                    var values = fields[i].Split(':');
                    if (position < values.Length && TryParseLeading(values[position], out long length))
                        formatLength = Math.Max(formatLength, length);
                }
            }
        }

        return Math.Max(end, begin + Math.Max(referenceLength, Math.Max(svLength, formatLength)));
    }

    // strtoll(s, &end, 0) restricted to what coordinates use: leading blanks, sign, decimal/octal/hex digits.
    private static bool TryParseLeading(ReadOnlySpan<char> text, out long value)
    {
        value = 0;
        int i = 0;
        while (i < text.Length && char.IsWhiteSpace(text[i])) i++;
        bool negative = i < text.Length && text[i] == '-';
        if (i < text.Length && text[i] is '+' or '-') i++;
        int radix = 10;
        if (i + 2 < text.Length && text[i] == '0' && text[i + 1] is 'x' or 'X' && char.IsAsciiHexDigit(text[i + 2]))
        {
            radix = 16;
            i += 2;
        }
        else if (i < text.Length && text[i] == '0')
        {
            radix = 8;
        }

        int digits = 0;
        for (; i < text.Length; i++, digits++)
        {
            int digit = HexValue(text[i], radix);
            if (digit >= radix)
                break;
            value = value > (long.MaxValue - digit) / radix ? long.MaxValue : value * radix + digit;
        }

        if (negative) value = -value;
        return digits > 0;
    }

    // The value of a hexadecimal digit, or notADigit.
    private static int HexValue(char c, int notADigit)
    {
        if (!char.IsAsciiHexDigit(c))
            return notADigit;
        return c <= '9' ? c - '0' : (c | 0x20) - 'a' + 10;
    }

    /// <inheritdoc />
    public void Dispose() => _data.Dispose();
}
