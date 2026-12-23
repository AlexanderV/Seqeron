using System.Globalization;
using System.Text;

namespace Seqeron.Genomics.IO;

/// <summary>
/// Parser for VCF (Variant Call Format) files.
/// VCF is the standard format for storing genetic variation data.
/// </summary>
public static partial class VcfParser
{
    #region Records

    /// <summary>Represents a VCF variant record</summary>
    public readonly record struct VcfRecord(
        string Chrom,
        int Pos,
        string Id,
        string Ref,
        string[] Alt,
        double? Qual,
        string[] Filter,
        IReadOnlyDictionary<string, string> Info,
        string[]? Format = null,
        IReadOnlyList<IReadOnlyDictionary<string, string>>? Samples = null);

    /// <summary>Represents VCF header metadata</summary>
    public readonly record struct VcfHeader(
        string FileFormat,
        IReadOnlyList<VcfInfoField> InfoFields,
        IReadOnlyList<VcfFormatField> FormatFields,
        IReadOnlyList<VcfFilterField> FilterFields,
        IReadOnlyList<string> SampleNames,
        IReadOnlyDictionary<string, string> OtherMetadata)
    {
        /// <summary>
        /// All <c>##</c> meta-information lines as read, in file order. Keeps repeated keys
        /// (e.g. one <c>##contig</c> per contig; <see cref="OtherMetadata"/> holds only the last value of a key)
        /// and the extra attributes of structured lines. The writer reproduces them.
        /// </summary>
        public IReadOnlyList<string>? MetaLines { get; init; }
    }

    /// <summary>VCF INFO field definition</summary>
    public readonly record struct VcfInfoField(string Id, string Number, string Type, string Description);

    /// <summary>VCF FORMAT field definition</summary>
    public readonly record struct VcfFormatField(string Id, string Number, string Type, string Description);

    /// <summary>VCF FILTER field definition</summary>
    public readonly record struct VcfFilterField(string Id, string Description);

    /// <summary>How a region selects records (<c>bcftools --regions-overlap</c> / <c>--targets-overlap</c> 0, 1, 2).</summary>
    public enum VcfRegionOverlap
    {
        /// <summary>0 ("pos"): POS lies in the region (default of <c>bcftools view -t</c>).</summary>
        Position = 0,

        /// <summary>1 ("record"): POS..<see cref="GetRecordEnd"/> overlaps the region (default of <c>bcftools view -r</c>).</summary>
        Record = 1,

        /// <summary>2 ("variant"): as Record, after skipping the leading bases REF shares with every ALT.</summary>
        Variant = 2
    }

    /// <summary>Variant type classification</summary>
    public enum VariantType
    {
        SNP,
        MNP,
        Insertion,
        Deletion,
        Complex,
        Symbolic,
        Unknown,

        /// <summary>No variation: ALT is '.', equals REF, or is a reference-block allele (&lt;*&gt;, &lt;NON_REF&gt;).</summary>
        Reference
    }

    #endregion

    #region Parsing Methods

    /// <summary>
    /// Parses VCF records from a file. Plain text, gzip/BGZF compressed (<c>.vcf.gz</c>) and BCF2 input are read
    /// (BCF as <see cref="BcfReader"/>; indexed region queries: <see cref="IndexedVcfReader"/>).
    /// </summary>
    /// <remarks>
    /// <para>The records are streamed: the call opens the file and raises open errors (a missing file, a BGZF file
    /// without its end-of-file marker, a bad BCF header); errors further on, truncation included, are raised during
    /// enumeration. Each enumeration reads the file anew.</para>
    /// <para>A pipe, FIFO or <c>/dev/stdin</c> is opened once and its records can be enumerated once; a second
    /// enumeration throws <see cref="InvalidOperationException"/>.</para>
    /// </remarks>
    /// <exception cref="FileNotFoundException">The file does not exist.</exception>
    public static IEnumerable<VcfRecord> ParseFile(string filePath)
    {
        var path = Path.GetFullPath(filePath);
        var reader = OpenVcfText(path, out bool rereadable);
        if (rereadable)
            reader.Dispose();
        return new FileRecords(path, DataRecords, rereadable ? null : reader);
    }

    /// <summary>
    /// Parses VCF file with header.
    /// </summary>
    /// <remarks>The header is read by the call, the records are streamed as by <see cref="ParseFile"/>.</remarks>
    /// <exception cref="FileNotFoundException">The file does not exist.</exception>
    public static (VcfHeader Header, IEnumerable<VcfRecord> Records) ParseFileWithHeader(string filePath)
    {
        var path = Path.GetFullPath(filePath);
        var reader = OpenVcfText(path, out bool rereadable);
        try
        {
            var header = ParseHeader(reader, out var firstDataLine);
            if (!rereadable)
                return (header, new FileRecords(path, rest => RecordsAfterHeader(rest, header, firstDataLine), reader));

            reader.Dispose();
            return (header, new FileRecords(path, anew =>
            {
                var again = ParseHeader(anew, out var first);
                return RecordsAfterHeader(anew, again, first);
            }, pipe: null));
        }
        catch
        {
            reader.Dispose();
            throw;
        }
    }

    // The records of a file. A file is opened again by each enumeration; a pipe is read by its one enumeration.
    private sealed class FileRecords(string path, Func<TextReader, IEnumerable<VcfRecord>> parse, TextReader? pipe)
        : IEnumerable<VcfRecord>
    {
        private readonly bool _once = pipe != null;
        private TextReader? _pipe = pipe;

        public IEnumerator<VcfRecord> GetEnumerator()
        {
            var reader = _once
                ? Interlocked.Exchange(ref _pipe, null) ?? throw new InvalidOperationException(
                    $"'{path}' cannot be read again (a pipe or FIFO): its records can be enumerated once.")
                : OpenVcfText(path, out _);
            return Read(reader).GetEnumerator();
        }

        System.Collections.IEnumerator System.Collections.IEnumerable.GetEnumerator() => GetEnumerator();

        private IEnumerable<VcfRecord> Read(TextReader reader)
        {
            using (reader)
            {
                foreach (var record in parse(reader))
                    yield return record;
            }
        }
    }

    // The VCF text of a file (for BCF, what its records are in VCF). htslib detects compression and format from the
    // content, not from the file name.
    private static TextReader OpenVcfText(string filePath, out bool rereadable)
    {
        var data = OpenContent(filePath, out rereadable, out var bcf);
        return bcf == null
            ? new StreamReader(data)
            : new LineReader(BcfLines(bcf).Select(line => line.Line), bcf);
    }

    // Opens a file once: decompressed, and as a BcfReader when it holds BCF.
    private static Stream OpenContent(string filePath, out bool rereadable, out BcfReader? bcf)
    {
        var data = CompressedTextInput.OpenDetected(filePath, out rereadable);
        try
        {
            var input = CompressedTextInput.Peek(data, 3, out var magic);
            bcf = magic.AsSpan().SequenceEqual("BCF"u8) ? new BcfReader(new BufferedStream(input)) : null;
            return input;
        }
        catch
        {
            data.Dispose();
            throw;
        }
    }

    // The header lines, then one line per record.
    private static IEnumerable<(string Line, string Separator)> BcfLines(BcfReader bcf)
    {
        foreach (var line in SplitLines(new StringReader(bcf.HeaderText)))
            yield return line;

        foreach (var record in bcf.ReadVcfLines())
        {
            if (record.AsSpan().IndexOfAny('\r', '\n') < 0)
            {
                yield return (record, "\n");
            }
            else
            {
                foreach (var line in SplitLines(new StringReader(record + "\n")))
                    yield return line;
            }
        }
    }

    // A TextReader over lines that are already split.
    private sealed class LineReader(IEnumerable<string> lines, IDisposable? owned = null) : TextReader
    {
        private readonly IEnumerator<string> _lines = lines.GetEnumerator();

        public override string? ReadLine() => _lines.MoveNext() ? _lines.Current : null;

        protected override void Dispose(bool disposing)
        {
            if (disposing)
            {
                _lines.Dispose();
                owned?.Dispose();
            }

            base.Dispose(disposing);
        }
    }

    /// <summary>
    /// Parses VCF content with header.
    /// </summary>
    public static (VcfHeader Header, IEnumerable<VcfRecord> Records) ParseWithHeader(string content)
    {
        using var reader = new StringReader(content);
        var header = ParseHeader(reader, out var firstDataLine);
        return (header, RecordsAfterHeader(reader, header, firstDataLine).ToList());
    }

    private static IEnumerable<VcfRecord> RecordsAfterHeader(TextReader reader, VcfHeader header, string? firstDataLine)
    {
        var sampleNames = header.SampleNames.ToArray();
        for (var line = firstDataLine; line != null; line = reader.ReadLine())
        {
            if (!string.IsNullOrWhiteSpace(line) && !line.StartsWith('#'))
            {
                var record = ParseLine(line, sampleNames);
                if (record.HasValue)
                    yield return record.Value;
            }
        }
    }

    /// <summary>
    /// Parses VCF records from text content.
    /// </summary>
    public static IEnumerable<VcfRecord> Parse(string content)
    {
        if (string.IsNullOrEmpty(content))
            yield break;

        using var reader = new StringReader(content);
        foreach (var record in DataRecords(reader))
            yield return record;
    }

    // The records of VCF text; sample names come from the #CHROM line.
    private static IEnumerable<VcfRecord> DataRecords(TextReader reader)
    {
        string[]? sampleNames = null;

        string? line;
        while ((line = reader.ReadLine()) != null)
        {
            if (string.IsNullOrWhiteSpace(line))
                continue;

            if (line.StartsWith("##"))
                continue;

            if (line.StartsWith("#CHROM"))
            {
                var fields = line.Split('\t');
                if (fields.Length > 9)
                    sampleNames = fields.Skip(9).ToArray();
                continue;
            }

            if (line.StartsWith('#'))
                continue;

            var record = ParseLine(line, sampleNames);
            if (record.HasValue)
                yield return record.Value;
        }
    }

    private static VcfHeader ParseHeader(TextReader reader, out string? firstDataLine)
    {
        firstDataLine = null;
        var metaLines = new List<string>();
        string fileFormat = "VCFv4.3";
        var infoFields = new List<VcfInfoField>();
        var formatFields = new List<VcfFormatField>();
        var filterFields = new List<VcfFilterField>();
        var sampleNames = new List<string>();
        var otherMetadata = new Dictionary<string, string>();

        string? line;
        while ((line = reader.ReadLine()) != null)
        {
            if (string.IsNullOrWhiteSpace(line))
                continue;

            if (!line.StartsWith('#'))
            {
                // A file without a #CHROM line: hand the already consumed data line back to the caller.
                firstDataLine = line;
                break;
            }

            if (line.StartsWith("##"))
                metaLines.Add(line);

            if (line.StartsWith("##fileformat="))
            {
                fileFormat = line["##fileformat=".Length..];
            }
            else if (line.StartsWith("##INFO="))
            {
                var info = ParseMetadataLine(line["##INFO=".Length..]);
                if (info != null)
                {
                    infoFields.Add(new VcfInfoField(
                        info.GetValueOrDefault("ID", ""),
                        info.GetValueOrDefault("Number", "."),
                        info.GetValueOrDefault("Type", "String"),
                        info.GetValueOrDefault("Description", "")));
                }
            }
            else if (line.StartsWith("##FORMAT="))
            {
                var format = ParseMetadataLine(line["##FORMAT=".Length..]);
                if (format != null)
                {
                    formatFields.Add(new VcfFormatField(
                        format.GetValueOrDefault("ID", ""),
                        format.GetValueOrDefault("Number", "."),
                        format.GetValueOrDefault("Type", "String"),
                        format.GetValueOrDefault("Description", "")));
                }
            }
            else if (line.StartsWith("##FILTER="))
            {
                var filter = ParseMetadataLine(line["##FILTER=".Length..]);
                if (filter != null)
                {
                    filterFields.Add(new VcfFilterField(
                        filter.GetValueOrDefault("ID", ""),
                        filter.GetValueOrDefault("Description", "")));
                }
            }
            else if (line.StartsWith("#CHROM"))
            {
                var fields = line.Split('\t');
                if (fields.Length > 9)
                    sampleNames.AddRange(fields.Skip(9));
                firstDataLine = reader.ReadLine();
                break;
            }
            else if (line.StartsWith("##"))
            {
                var eqIdx = line.IndexOf('=');
                if (eqIdx > 2)
                {
                    var key = line[2..eqIdx];
                    var value = line[(eqIdx + 1)..];
                    otherMetadata[key] = value;
                }
            }
        }

        return new VcfHeader(fileFormat, infoFields, formatFields, filterFields, sampleNames, otherMetadata)
        {
            MetaLines = metaLines
        };
    }

    internal static Dictionary<string, string>? ParseMetadataLine(string content)
    {
        if (!content.StartsWith('<') || !content.EndsWith('>'))
            return null;

        content = content[1..^1];
        var result = new Dictionary<string, string>(StringComparer.OrdinalIgnoreCase);
        var parts = new List<string>();
        var current = new StringBuilder();
        bool inQuotes = false;

        int i = 0;
        while (i < content.Length)
        {
            char c = content[i++];
            // VCF 4.3 §1.4.2: inside a quoted value '"' is written \" and '\' is written \\.
            if (inQuotes && c == '\\' && i < content.Length && content[i] is '"' or '\\')
            {
                current.Append(content[i++]);
            }
            else if (c == '"')
            {
                inQuotes = !inQuotes;
            }
            else if (c == ',' && !inQuotes)
            {
                parts.Add(current.ToString());
                current.Clear();
            }
            else
            {
                current.Append(c);
            }
        }
        if (current.Length > 0)
            parts.Add(current.ToString());

        foreach (var part in parts)
        {
            var eqIdx = part.IndexOf('=');
            if (eqIdx > 0)
            {
                var key = part[..eqIdx].Trim();
                var value = part[(eqIdx + 1)..].Trim();
                result[key] = value;
            }
        }

        return result;
    }

    internal static VcfRecord? ParseLine(string line, string[]? sampleNames)
    {
        var fields = line.Split('\t');
        if (fields.Length < 8)
            return null;

        var chrom = fields[0];
        // POS is 1-based; 0 denotes a telomere (VCF 4.3 §1.6.1). Negative positions are rejected, as by htslib.
        if (!int.TryParse(fields[1], NumberStyles.Integer, CultureInfo.InvariantCulture, out int pos) || pos < 0)
            return null;

        var id = fields[2];
        var refAllele = fields[3];
        var altAlleles = fields[4].Split(',');

        double? qual = null;
        if (fields[5] != "." && TryParseFloat(fields[5], out double q))
            qual = q;

        var filters = fields[6] == "." ? Array.Empty<string>() : fields[6].Split(';');

        var info = ParseInfo(fields[7]);

        string[]? format = null;
        List<IReadOnlyDictionary<string, string>>? samples = null;

        if (fields.Length > 9 && sampleNames != null)
        {
            format = fields[8] == "." ? [] : fields[8].Split(':');
            samples = new List<IReadOnlyDictionary<string, string>>();

            for (int i = 9; i < fields.Length && i - 9 < sampleNames.Length; i++)
            {
                var sampleValues = fields[i].Split(':');
                var sampleDict = new Dictionary<string, string>(StringComparer.Ordinal);

                for (int j = 0; j < format.Length && j < sampleValues.Length; j++)
                {
                    sampleDict[format[j]] = sampleValues[j];
                }

                samples.Add(sampleDict);
            }
        }

        return new VcfRecord(chrom, pos, id, refAllele, altAlleles, qual, filters, info, format, samples);
    }

    private static Dictionary<string, string> ParseInfo(string infoString)
    {
        // INFO keys are case-sensitive identifiers (htslib treats "AA" and "aa" as different fields).
        var info = new Dictionary<string, string>(StringComparer.Ordinal);

        if (string.IsNullOrEmpty(infoString) || infoString == ".")
            return info;

        foreach (var part in infoString.Split(';'))
        {
            var eqIdx = part.IndexOf('=');
            if (eqIdx > 0)
            {
                info[part[..eqIdx]] = part[(eqIdx + 1)..];
            }
            else
            {
                info[part] = "true"; // Flag
            }
        }

        return info;
    }

    // VCF 4.3 §1.3: decimal/scientific notation, or INF/INFINITY/NAN in any case.
    private static bool TryParseFloat(string text, out double value)
    {
        var unsigned = text.Length > 0 && text[0] is '+' or '-' ? text[1..] : text;
        if (unsigned.Equals("inf", StringComparison.OrdinalIgnoreCase) ||
            unsigned.Equals("infinity", StringComparison.OrdinalIgnoreCase))
        {
            value = text[0] == '-' ? double.NegativeInfinity : double.PositiveInfinity;
            return true;
        }

        if (unsigned.Equals("nan", StringComparison.OrdinalIgnoreCase))
        {
            value = double.NaN;
            return true;
        }

        return double.TryParse(text, NumberStyles.Float, CultureInfo.InvariantCulture, out value);
    }

    #endregion

    #region Variant Classification

    /// <summary>
    /// Classifies one ALT allele of a record, as htslib does (<c>bcf_get_variant_type</c>, used by
    /// <c>bcftools view -v</c> and <c>bcftools stats</c>): bases shared by REF and ALT at the start and end are
    /// ignored, so <c>GTC&gt;GTCT</c> is an insertion and <c>AT&gt;GT</c> a SNP. <c>*</c>, symbolic alleles and
    /// breakends are <see cref="VariantType.Symbolic"/>; <c>.</c>, ALT equal to REF, <c>&lt;*&gt;</c> and
    /// <c>&lt;NON_REF&gt;</c> are <see cref="VariantType.Reference"/>. Bases are compared case-insensitively.
    /// </summary>
    public static VariantType ClassifyVariant(VcfRecord record, int altIndex = 0)
    {
        if (altIndex < 0 || altIndex >= record.Alt.Length)
            return VariantType.Unknown;

        return ClassifyAllele(record.Ref, record.Alt[altIndex]);
    }

    private static VariantType ClassifyAllele(string reference, string alt)
    {
        if (string.IsNullOrEmpty(reference) || string.IsNullOrEmpty(alt))
            return VariantType.Unknown;

        static bool Same(char x, char y) => char.ToUpperInvariant(x) == char.ToUpperInvariant(y);

        if (alt.Length == 1)
        {
            if (alt[0] == '*') return VariantType.Symbolic;
            if (alt[0] == '.') return VariantType.Reference;
            if (reference.Length == 1)
                return Same(reference[0], alt[0]) || alt[0] == 'X' ? VariantType.Reference : VariantType.SNP;
        }

        if (alt[0] == '<')
            return alt is "<X>" or "<*>" or "<NON_REF>" ? VariantType.Reference : VariantType.Symbolic;

        // Breakends: mate notation (t[p[, ]p]t, ...) and single breakends (.t, t.).
        if (alt[0] is '[' or ']' or '.' || alt[^1] is '[' or ']' or '.' || alt.Contains('[') || alt.Contains(']'))
            return VariantType.Symbolic;

        int r = 0;
        int a = 0;
        while (r < reference.Length && a < alt.Length && Same(reference[r], alt[a]))
        {
            r++;
            a++;
        }

        if (r == reference.Length)
            return a == alt.Length ? VariantType.Reference : VariantType.Insertion;
        if (a == alt.Length)
            return VariantType.Deletion;

        int re = reference.Length - 1;
        int ae = alt.Length - 1;
        while (re > r && ae > a && Same(reference[re], alt[ae]))
        {
            re--;
            ae--;
        }

        if (ae == a)
        {
            if (re == r) return VariantType.SNP;
            return Same(reference[re], alt[ae]) ? VariantType.Deletion : VariantType.Complex;
        }

        if (re == r)
            return Same(reference[re], alt[ae]) ? VariantType.Insertion : VariantType.Complex;

        return re - r == ae - a ? VariantType.MNP : VariantType.Complex;
    }

    private static bool HasAlleleOfType(VcfRecord record, Func<VariantType, bool> match)
    {
        foreach (var alt in record.Alt)
        {
            if (match(ClassifyAllele(record.Ref, alt)))
                return true;
        }

        return false;
    }

    private static bool IsIndelType(VariantType type) => type is VariantType.Insertion or VariantType.Deletion;

    /// <summary>
    /// Determines if any ALT allele of the record is a SNP (as <c>bcftools view -v snps</c>).
    /// </summary>
    public static bool IsSNP(VcfRecord record) => HasAlleleOfType(record, t => t == VariantType.SNP);

    /// <summary>
    /// Determines if any ALT allele of the record is an insertion or deletion (as <c>bcftools view -v indels</c>).
    /// </summary>
    public static bool IsIndel(VcfRecord record) => HasAlleleOfType(record, IsIndelType);

    /// <summary>
    /// Gets the length of the variant: |len(ALT) − len(REF)| for sequence alleles. A symbolic or breakend
    /// allele has no sequence, so its length is taken from INFO <c>SVLEN</c> (its value for this allele), or
    /// for a single-ALT record from INFO <c>END</c> − POS; it is 0 when neither is given, and for
    /// <c>*</c> and reference alleles.
    /// </summary>
    public static int GetVariantLength(VcfRecord record, int altIndex = 0)
    {
        var type = ClassifyVariant(record, altIndex);
        if (type == VariantType.Unknown || type == VariantType.Reference)
            return 0;

        var alt = record.Alt[altIndex];
        if (type != VariantType.Symbolic)
            return Math.Abs(alt.Length - record.Ref.Length);

        if (alt == "*")
            return 0;

        if (record.Info.TryGetValue("SVLEN", out var svlen))
        {
            var values = svlen.Split(',');
            if (altIndex < values.Length &&
                int.TryParse(values[altIndex], NumberStyles.Integer, CultureInfo.InvariantCulture, out int length))
                return Math.Abs(length);
        }

        return record.Alt.Length == 1 && alt[0] == '<' && GetInfoInt(record, "END") is int end && end >= record.Pos
            ? end - record.Pos
            : 0;
    }

    #endregion

    #region Filtering Methods

    /// <summary>
    /// Filters variants by chromosome. Contig names are case-sensitive and matched exactly.
    /// </summary>
    public static IEnumerable<VcfRecord> FilterByChrom(IEnumerable<VcfRecord> records, string chrom)
    {
        return records.Where(r => r.Chrom.Equals(chrom, StringComparison.Ordinal));
    }

    /// <summary>
    /// Filters variants whose POS lies in [start, end] (1-based, inclusive), like <c>bcftools view -t</c>.
    /// Use the overload with <see cref="VcfRegionOverlap"/> to select records that overlap the region.
    /// </summary>
    public static IEnumerable<VcfRecord> FilterByRegion(
        IEnumerable<VcfRecord> records,
        string chrom,
        int start,
        int end)
    {
        return records.Where(r =>
            r.Chrom.Equals(chrom, StringComparison.Ordinal) &&
            r.Pos >= start && r.Pos <= end);
    }

    /// <summary>
    /// Filters variants by the region chrom:start-end (1-based, inclusive) as <c>bcftools view -r</c> with
    /// <c>--regions-overlap</c> <paramref name="overlap"/> (htslib 1.24). With
    /// <see cref="VcfRegionOverlap.Record"/> a deletion or SV that starts before <paramref name="start"/> but
    /// reaches into the region is kept. An empty region (end &lt; start) selects nothing.
    /// </summary>
    public static IEnumerable<VcfRecord> FilterByRegion(
        IEnumerable<VcfRecord> records,
        string chrom,
        int start,
        int end,
        VcfRegionOverlap overlap)
    {
        if (overlap == VcfRegionOverlap.Position)
            return FilterByRegion(records, chrom, start, end);
        if (overlap is not (VcfRegionOverlap.Record or VcfRegionOverlap.Variant))
            throw new ArgumentOutOfRangeException(nameof(overlap), overlap, "Unknown region overlap mode.");

        return records.Where(r =>
        {
            if (end < start || !r.Chrom.Equals(chrom, StringComparison.Ordinal))
                return false;

            long recordEnd = GetRecordEnd(r);
            long first = r.Pos;
            if (overlap == VcfRegionOverlap.Variant)
                first += SharedPrefixLength(r, recordEnd - r.Pos + 1);
            // For an insertion or a record without ALT, first can be recordEnd + 1; htslib applies the same test.
            return recordEnd >= start && first <= end;
        });
    }

    // htslib _set_variant_boundaries: the number of leading bases REF shares (case-sensitively) with every ALT,
    // at most rlen; a record without ALT shares all of them.
    private static long SharedPrefixLength(VcfRecord record, long recordLength)
    {
        long shared = recordLength;
        foreach (var alt in record.Alt)
        {
            if (alt == "." && record.Alt.Length == 1)
                break;

            int j = 0;
            while (j < record.Ref.Length && j < alt.Length && record.Ref[j] == alt[j])
                j++;
            shared = Math.Min(shared, j);
        }

        return shared;
    }

    /// <summary>
    /// Gets the last reference position (1-based, inclusive) covered by the record, i.e. POS + rlen − 1 of htslib
    /// 1.24: the largest of POS + len(REF) − 1, INFO <c>END</c>, POS + |<c>SVLEN</c>| of a symbolic
    /// <c>DEL</c>, <c>DUP</c>, <c>CNV</c> or <c>INV</c> allele, and, for a reference block
    /// (<c>&lt;*&gt;</c>, <c>&lt;NON_REF&gt;</c>), POS + FORMAT <c>LEN</c> − 1 over all samples.
    /// <c>END</c> and <c>SVLEN</c> are reserved keys and read as integers whether or not a header declares them.
    /// </summary>
    public static long GetRecordEnd(VcfRecord record)
    {
        long pos = record.Pos;
        long end = pos + record.Ref.Length - 1;

        if (record.Info.TryGetValue("END", out var endText) && TryParseFirstInt(endText, out long infoEnd))
            end = Math.Max(end, infoEnd);

        record.Info.TryGetValue("SVLEN", out var svlenText);
        var svlen = svlenText?.Split(',');
        bool referenceBlock = false;
        for (int i = 0; i < record.Alt.Length; i++)
        {
            var alt = record.Alt[i];
            if (alt is "<*>" or "<NON_REF>")
                referenceBlock = true;
            else if (svlen != null && i < svlen.Length && SpansReference(alt) && TryParseFirstInt(svlen[i], out long length))
                end = Math.Max(end, pos + Math.Abs(length));
        }

        if (referenceBlock && record.Samples != null)
        {
            foreach (var sample in record.Samples)
            {
                if (sample.TryGetValue("LEN", out var lenText) && TryParseFirstInt(lenText, out long length))
                    end = Math.Max(end, pos + length - 1);
            }
        }

        return end;
    }

    // htslib svlen_on_ref_for_vcf_alt: <DEL>, <DUP>, <CNV>, <INV> and their subtypes (<DUP:TANDEM>).
    internal static bool SpansReference(string alt) =>
        alt.Length >= 5 && alt[^1] == '>' && alt[4] is '>' or ':' &&
        alt.AsSpan(0, 4) is "<DEL" or "<DUP" or "<CNV" or "<INV";

    private static bool TryParseFirstInt(string text, out long value)
    {
        int comma = text.IndexOf(',');
        bool parsed = int.TryParse(comma < 0 ? text : text[..comma], NumberStyles.AllowLeadingSign,
            CultureInfo.InvariantCulture, out int first);
        value = first;
        return parsed;
    }

    /// <summary>
    /// Filters variants by quality score.
    /// </summary>
    public static IEnumerable<VcfRecord> FilterByQuality(
        IEnumerable<VcfRecord> records,
        double minQuality)
    {
        return records.Where(r => r.Qual.HasValue && r.Qual.Value >= minQuality);
    }

    /// <summary>
    /// Filters to only passing variants.
    /// </summary>
    public static IEnumerable<VcfRecord> FilterPassing(IEnumerable<VcfRecord> records)
    {
        // Per VCF spec: PASS = passed all filters; "." = no filtering applied (different states)
        return records.Where(IsPassing);
    }

    // FILTER identifiers are case-sensitive; only the reserved value PASS means "passed all filters".
    private static bool IsPassing(VcfRecord record) =>
        record.Filter.Length == 1 && record.Filter[0].Equals("PASS", StringComparison.Ordinal);

    /// <summary>
    /// Filters to records with at least one ALT allele of the given type (as <c>bcftools view -v</c>).
    /// </summary>
    public static IEnumerable<VcfRecord> FilterByType(IEnumerable<VcfRecord> records, VariantType type)
    {
        return records.Where(r => HasAlleleOfType(r, t => t == type));
    }

    /// <summary>
    /// Filters SNPs only.
    /// </summary>
    public static IEnumerable<VcfRecord> FilterSNPs(IEnumerable<VcfRecord> records)
    {
        return records.Where(IsSNP);
    }

    /// <summary>
    /// Filters indels only.
    /// </summary>
    public static IEnumerable<VcfRecord> FilterIndels(IEnumerable<VcfRecord> records)
    {
        return records.Where(IsIndel);
    }

    /// <summary>
    /// Filters by INFO field.
    /// </summary>
    public static IEnumerable<VcfRecord> FilterByInfo(
        IEnumerable<VcfRecord> records,
        string infoKey,
        Func<string, bool> predicate)
    {
        return records.Where(r =>
            r.Info.TryGetValue(infoKey, out var value) && predicate(value));
    }

    #endregion

    #region Genotype Analysis

    /// <summary>
    /// Gets genotype for a sample.
    /// </summary>
    public static string? GetGenotype(VcfRecord record, int sampleIndex) =>
        GetSampleValue(record, sampleIndex, "GT");

    private static string? GetSampleValue(VcfRecord record, int sampleIndex, string key)
    {
        if (record.Samples == null || sampleIndex < 0 || sampleIndex >= record.Samples.Count)
            return null;

        return record.Samples[sampleIndex].TryGetValue(key, out var value) ? value : null;
    }

    private static readonly char[] AlleleSeparators = ['/', '|'];

    // VCF 4.4 allows a leading phasing indicator ("|0|1").
    private static string[] SplitAlleles(string genotype) =>
        (genotype.Length > 0 && genotype[0] is '/' or '|' ? genotype[1..] : genotype).Split(AlleleSeparators);

    // All alleles called (none missing), or null. Ploidy is the number of entries (htslib bcf_gt_type).
    private static string[]? CalledAlleles(string? genotype)
    {
        if (string.IsNullOrEmpty(genotype))
            return null;

        var alleles = SplitAlleles(genotype);
        return alleles.Any(a => a.Length == 0 || a == ".") ? null : alleles;
    }

    /// <summary>
    /// Every allele of the genotype is called and is the reference (any ploidy, including haploid <c>0</c>).
    /// </summary>
    public static bool IsHomRefGenotype(string? genotype) =>
        CalledAlleles(genotype) is { } alleles && alleles.All(a => a == "0");

    /// <summary>
    /// Every allele of the genotype is called and is the same alternate allele (any ploidy, including haploid).
    /// </summary>
    public static bool IsHomAltGenotype(string? genotype) =>
        CalledAlleles(genotype) is { } alleles && alleles[0] != "0" && alleles.All(a => a == alleles[0]);

    /// <summary>
    /// Every allele of the genotype is called and at least two differ. A genotype with a missing allele is
    /// neither homozygous nor heterozygous.
    /// </summary>
    public static bool IsHetGenotype(string? genotype) =>
        CalledAlleles(genotype) is { } alleles && alleles.Any(a => a != alleles[0]);

    /// <summary>
    /// Determines if sample is homozygous reference.
    /// </summary>
    public static bool IsHomRef(VcfRecord record, int sampleIndex) =>
        IsHomRefGenotype(GetGenotype(record, sampleIndex));

    /// <summary>
    /// Determines if sample is homozygous alternate.
    /// </summary>
    public static bool IsHomAlt(VcfRecord record, int sampleIndex) =>
        IsHomAltGenotype(GetGenotype(record, sampleIndex));

    /// <summary>
    /// Determines if sample is heterozygous.
    /// </summary>
    public static bool IsHet(VcfRecord record, int sampleIndex) =>
        IsHetGenotype(GetGenotype(record, sampleIndex));

    /// <summary>
    /// Gets allele depth for a sample. Returns null when the sample has no AD value (absent or <c>.</c>);
    /// a single missing entry is reported as 0 (use <see cref="GetAlleleDepthValues"/> to keep it missing).
    /// </summary>
    public static int[]? GetAlleleDepth(VcfRecord record, int sampleIndex) =>
        GetAlleleDepthValues(record, sampleIndex)?.Select(v => v ?? 0).ToArray();

    /// <summary>
    /// Gets allele depth for a sample with missing (<c>.</c>) entries as null.
    /// Returns null when the sample has no AD value at all.
    /// </summary>
    public static int?[]? GetAlleleDepthValues(VcfRecord record, int sampleIndex)
    {
        var ad = GetSampleValue(record, sampleIndex, "AD");
        if (ad == null || ad == ".")
            return null;

        return ad.Split(',')
            .Select(s => int.TryParse(s, NumberStyles.Integer, CultureInfo.InvariantCulture, out int v) ? v : (int?)null)
            .ToArray();
    }

    /// <summary>
    /// Gets read depth for a sample.
    /// </summary>
    public static int? GetReadDepth(VcfRecord record, int sampleIndex) =>
        int.TryParse(GetSampleValue(record, sampleIndex, "DP"), NumberStyles.Integer, CultureInfo.InvariantCulture, out int depth)
            ? depth
            : null;

    /// <summary>
    /// Calculates the frequency of ALT allele <paramref name="altIndex"/> among all called alleles of all
    /// samples of the given records (AC/AN). Missing alleles are not counted; the called alleles of a partly
    /// missing genotype are (as <c>bcftools +fill-tags</c>).
    /// </summary>
    public static double? CalculateAlleleFrequency(IEnumerable<VcfRecord> records, int altIndex = 0)
    {
        int altCount = 0;
        int totalAlleles = 0;

        foreach (var record in records)
        {
            if (record.Samples == null) continue;

            for (int i = 0; i < record.Samples.Count; i++)
            {
                var gt = GetGenotype(record, i);
                if (gt == null) continue;

                foreach (var allele in SplitAlleles(gt))
                {
                    if (!int.TryParse(allele, NumberStyles.None, CultureInfo.InvariantCulture, out int a))
                        continue;
                    totalAlleles++;
                    if (a == altIndex + 1)
                        altCount++;
                }
            }
        }

        return totalAlleles > 0 ? (double)altCount / totalAlleles : null;
    }

    #endregion

    #region Statistics

    /// <summary>
    /// Calculates statistics for VCF records. As in <c>bcftools stats</c>, a record counts once under every
    /// type found among its ALT alleles, so the type counts may sum to more than the number of records.
    /// </summary>
    public static VcfStatistics CalculateStatistics(IEnumerable<VcfRecord> records)
    {
        var recordsList = records.ToList();

        var chromCounts = recordsList
            .GroupBy(r => r.Chrom, StringComparer.Ordinal)
            .ToDictionary(g => g.Key, g => g.Count());

        int passingCount = recordsList.Count(IsPassing);

        var qualities = recordsList.Where(r => r.Qual.HasValue).Select(r => r.Qual!.Value).ToList();
        double? meanQuality = qualities.Count > 0 ? qualities.Average() : null;

        return new VcfStatistics(
            recordsList.Count,
            recordsList.Count(IsSNP),
            recordsList.Count(IsIndel),
            recordsList.Count(r => HasAlleleOfType(r, t => t == VariantType.Complex)),
            passingCount,
            chromCounts,
            meanQuality);
    }

    /// <summary>VCF file statistics</summary>
    public readonly record struct VcfStatistics(
        int TotalVariants,
        int SnpCount,
        int IndelCount,
        int ComplexCount,
        int PassingCount,
        IReadOnlyDictionary<string, int> ChromosomeCounts,
        double? MeanQuality);

    /// <summary>
    /// Calculates the transition/transversion ratio over all SNP ALT alleles (the <c>ts/tv</c> of
    /// <c>bcftools stats</c>). Substitutions involving N or other ambiguity symbols are not counted.
    /// Returns null when there is no transversion.
    /// </summary>
    public static double? CalculateTiTvRatio(IEnumerable<VcfRecord> records)
    {
        int transitions = 0;
        int transversions = 0;

        foreach (var record in records)
        {
            for (int i = 0; i < record.Alt.Length; i++)
            {
                if (ClassifyVariant(record, i) != VariantType.SNP) continue;

                // A SNP written with padding bases (AT>GT, TA>TG) substitutes the first differing base.
                var alt = record.Alt[i];
                int k = 0;
                while (char.ToUpperInvariant(record.Ref[k]) == char.ToUpperInvariant(alt[k])) k++;

                switch (SubstitutionClassifier.Classify(record.Ref[k], alt[k]))
                {
                    case SubstitutionClass.Transition:
                        transitions++;
                        break;
                    case SubstitutionClass.Transversion:
                        transversions++;
                        break;
                }
            }
        }

        return transversions > 0 ? (double)transitions / transversions : null;
    }

    #endregion

    #region Writing

    /// <summary>
    /// Writes VCF records to a file.
    /// </summary>
    public static void WriteToFile(
        string filePath,
        IEnumerable<VcfRecord> records,
        VcfHeader? header = null,
        string[]? sampleNames = null)
    {
        // No UTF-8 BOM: htslib rejects a BOM-prefixed VCF and a BOM corrupts the first BED contig name (same defect as PARSE-FASTQ-001 F10).
        using var writer = new StreamWriter(filePath, false, new UTF8Encoding(encoderShouldEmitUTF8Identifier: false));
        WriteToStream(writer, records, header, sampleNames);
    }

    /// <summary>
    /// Writes VCF records to a TextWriter. Meta-information lines of the header are all written (those kept in
    /// <see cref="VcfHeader.MetaLines"/> verbatim unless the corresponding header field was changed). With
    /// sample columns, a record without genotypes gets <c>.</c> in FORMAT and in every sample column.
    /// </summary>
    public static void WriteToStream(
        TextWriter writer,
        IEnumerable<VcfRecord> records,
        VcfHeader? header = null,
        string[]? sampleNames = null)
    {
        // Write header
        writer.WriteLine($"##fileformat={header?.FileFormat ?? "VCFv4.3"}");

        var flagKeys = new HashSet<string>(StringComparer.Ordinal);
        var valueKeys = new HashSet<string>(StringComparer.Ordinal);

        if (header is { } h)
        {
            WriteMetaLines(writer, h);
            foreach (var info in h.InfoFields ?? [])
                (info.Type == "Flag" ? flagKeys : valueKeys).Add(info.Id);
        }

        // Column header
        var columns = new List<string> { "#CHROM", "POS", "ID", "REF", "ALT", "QUAL", "FILTER", "INFO" };

        var samples = sampleNames ?? header?.SampleNames?.ToArray() ?? Array.Empty<string>();
        if (samples.Length > 0)
        {
            columns.Add("FORMAT");
            columns.AddRange(samples);
        }

        writer.WriteLine(string.Join('\t', columns));

        // Write records
        foreach (var record in records)
        {
            writer.WriteLine(FormatRecord(record, samples, valueKeys));
        }
    }

    private static void WriteMetaLines(TextWriter writer, VcfHeader header)
    {
        var infos = (header.InfoFields ?? []).ToList();
        var formats = (header.FormatFields ?? []).ToList();
        var filters = (header.FilterFields ?? []).ToList();
        var other = header.OtherMetadata ?? new Dictionary<string, string>();
        var metaLines = header.MetaLines ?? [];

        // Last raw value of each unstructured/other key, to detect a changed OtherMetadata entry.
        var rawValues = new Dictionary<string, string>();
        foreach (var line in metaLines)
        {
            int eq = line.IndexOf('=');
            if (eq > 2) rawValues[line[2..eq]] = line[(eq + 1)..];
        }

        var changedKeys = new HashSet<string>();

        foreach (var line in metaLines)
        {
            int eq = line.IndexOf('=');
            var key = eq > 2 ? line[2..eq] : null;
            var fields = key is "INFO" or "FORMAT" or "FILTER" ? ParseMetadataLine(line[(eq + 1)..]) : null;

            if (key == "fileformat")
                continue;

            if (fields != null)
            {
                var id = fields.GetValueOrDefault("ID", "");
                var number = fields.GetValueOrDefault("Number", ".");
                var type = fields.GetValueOrDefault("Type", "String");
                var description = fields.GetValueOrDefault("Description", "");

                if (key == "INFO")
                    WriteStructured(writer, infos, f => f.Id == id, f => f == new VcfInfoField(id, number, type, description), line, Format);
                else if (key == "FORMAT")
                    WriteStructured(writer, formats, f => f.Id == id, f => f == new VcfFormatField(id, number, type, description), line, Format);
                else
                    WriteStructured(writer, filters, f => f.Id == id, f => f == new VcfFilterField(id, description), line, Format);
            }
            else if (key == null)
            {
                writer.WriteLine(line);
            }
            else if (other.TryGetValue(key, out var value))
            {
                if (value == rawValues[key])
                    writer.WriteLine(line);
                else if (changedKeys.Add(key))
                    writer.WriteLine($"##{key}={value}");
            }
        }

        foreach (var (key, value) in other)
        {
            if (!rawValues.ContainsKey(key))
                writer.WriteLine($"##{key}={value}");
        }

        foreach (var info in infos) writer.WriteLine(Format(info));
        foreach (var format in formats) writer.WriteLine(Format(format));
        foreach (var filter in filters) writer.WriteLine(Format(filter));
    }

    // Writes the header field matching a raw line (verbatim if unchanged) and marks it written.
    private static void WriteStructured<T>(
        TextWriter writer, List<T> pending, Predicate<T> sameId, Func<T, bool> unchanged, string rawLine, Func<T, string> format)
    {
        int index = pending.FindIndex(sameId);
        if (index < 0)
            return;

        writer.WriteLine(unchanged(pending[index]) ? rawLine : format(pending[index]));
        pending.RemoveAt(index);
    }

    private static string Quote(string text) => $"\"{text.Replace("\\", "\\\\").Replace("\"", "\\\"")}\"";

    private static string Format(VcfInfoField f) =>
        $"##INFO=<ID={f.Id},Number={f.Number},Type={f.Type},Description={Quote(f.Description)}>";

    private static string Format(VcfFormatField f) =>
        $"##FORMAT=<ID={f.Id},Number={f.Number},Type={f.Type},Description={Quote(f.Description)}>";

    private static string Format(VcfFilterField f) =>
        $"##FILTER=<ID={f.Id},Description={Quote(f.Description)}>";

    private static string FormatFloat(double value)
    {
        if (double.IsNaN(value)) return "nan";
        if (double.IsPositiveInfinity(value)) return "inf";
        if (double.IsNegativeInfinity(value)) return "-inf";
        return value.ToString("R", CultureInfo.InvariantCulture);
    }

    internal static string FormatRecord(VcfRecord record, string[] sampleNames, HashSet<string> valueKeys)
    {
        var parts = new List<string>
        {
            record.Chrom,
            record.Pos.ToString(CultureInfo.InvariantCulture),
            string.IsNullOrEmpty(record.Id) ? "." : record.Id,
            record.Ref,
            record.Alt.Length == 0 ? "." : string.Join(',', record.Alt),
            record.Qual is double qual ? FormatFloat(qual) : ".",
            record.Filter.Length == 0 ? "." : string.Join(';', record.Filter),
            FormatInfo(record.Info, valueKeys)
        };

        if (sampleNames.Length > 0)
        {
            var format = record.Samples != null ? record.Format : null;
            bool hasFormat = format is { Length: > 0 };
            parts.Add(hasFormat ? string.Join(':', format!) : ".");

            for (int i = 0; i < sampleNames.Length; i++)
            {
                if (!hasFormat || i >= record.Samples!.Count)
                {
                    parts.Add(".");
                    continue;
                }

                var sample = record.Samples[i];
                parts.Add(string.Join(':', format!.Select(f => sample.TryGetValue(f, out var v) ? v : ".")));
            }
        }

        return string.Join('\t', parts);
    }

    // The parser stores a flag as "true"; a key the header declares with a value type keeps its "=true".
    private static string FormatInfo(IReadOnlyDictionary<string, string> info, HashSet<string> valueKeys)
    {
        if (info.Count == 0)
            return ".";

        var parts = info.Select(kvp =>
            kvp.Value == "true" && !valueKeys.Contains(kvp.Key) ? kvp.Key : $"{kvp.Key}={kvp.Value}");

        return string.Join(';', parts);
    }

    #endregion

    #region Annotation Helpers

    /// <summary>
    /// Gets INFO field value.
    /// </summary>
    public static string? GetInfoValue(VcfRecord record, string key)
    {
        return record.Info.TryGetValue(key, out var value) ? value : null;
    }

    /// <summary>
    /// Gets INFO field as integer.
    /// </summary>
    public static int? GetInfoInt(VcfRecord record, string key)
    {
        var value = GetInfoValue(record, key);
        return int.TryParse(value, NumberStyles.Integer, CultureInfo.InvariantCulture, out int i) ? i : null;
    }

    /// <summary>
    /// Gets INFO field as double.
    /// </summary>
    public static double? GetInfoDouble(VcfRecord record, string key)
    {
        var value = GetInfoValue(record, key);
        return value != null && TryParseFloat(value, out double d) ? d : null;
    }

    /// <summary>
    /// Checks if INFO flag is set.
    /// </summary>
    public static bool HasInfoFlag(VcfRecord record, string key)
    {
        return record.Info.ContainsKey(key);
    }

    #endregion
}

