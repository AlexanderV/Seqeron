using System.Globalization;
using System.Text;
using System.Text.Json.Nodes;

namespace Seqeron.Genomics.Alignment;

/// <summary>Python's <c>Bio.StreamModeError</c> (a <c>ValueError</c>): the writer wants a binary stream, <see cref="AlignIo"/> writes text.</summary>
public sealed class PythonStreamModeErrorException(string message) : ArgumentException(message);

/// <summary>The result of <see cref="AlignIo.Write(IEnumerable{MultipleSeqAlignment}, string)"/>: the file text and the number of alignments written (<c>AlignIO.write</c> returns the count).</summary>
/// <param name="Text">The file text.</param>
/// <param name="Count">The number of alignments written.</param>
public readonly record struct AlignIoResult(string Text, int Count)
{
    /// <summary>The Python warnings the write raised, in order, as <c>"Category: message"</c> (the data-loss warnings of the FASTQ writers are <c>BiopythonWarning</c>s).</summary>
    public IReadOnlyList<string> Warnings { get; init; } = [];
}

/// <summary>
/// <c>Bio.AlignIO.write</c> and <c>format(alignment, fmt)</c> of Biopython 1.88 for the legacy <see cref="MultipleSeqAlignment"/> (B09 WP106, F397, R14-10c). The writers are the ones of <c>Bio/AlignIO</c> and are not the writers of
/// <see cref="AlignmentFormats"/> (<c>Bio.Align.write</c>): <c>clustal</c> (<c>CLUSTAL X (1.81)</c> / <c>CLUSTAL 2.x</c> header per alignment, 50 columns per block, 36-column names, the star line from <c>clustal_consensus</c> or
/// <see cref="MultipleSeqAlignment.StarInfo"/>), <c>phylip</c> (interleaved, 10-character names, <c>sanitize_name</c>), <c>phylip-sequential</c>, <c>phylip-relaxed</c> (names of the longest length plus one), <c>stockholm</c> (the Pfam writer: <c>#=GF SQ</c>, one <c>#=GS AC</c> /
/// <c>DE</c> / <c>DR</c> block and <c>#=GR</c> below every row, <c>#=GC</c> sorted), <c>nexus</c> (one alignment, through <see cref="BioNexus"/>), <c>maf</c> (<c>a score=0.00</c> blocks), <c>mauve</c> (XMFA) and the text writers
/// of <c>Bio.SeqIO</c> that <c>AlignIO.write</c> reaches for the rest of the formats: <c>fasta</c> (60 columns, descriptions that start with the identifier are not repeated), <c>fasta-2line</c>, <c>tab</c> and <c>pir</c>; every alignment of the
/// list is written by its own call, as the original does. The refusals are the original ones (empty or upper-case format name, a format that Biopython reads but cannot write, an unknown format, the binary writers of Bio.SeqIO
/// (<c>nib</c>, <c>sff</c>, <c>xdna</c>, <c>seqxml</c>) that raise <see cref="PythonStreamModeErrorException"/> on a text stream) with the exception types of the module listed on <see cref="Write(IEnumerable{MultipleSeqAlignment}, string)"/>.
/// Lengths, slices and padding are counted in code points like Python (WP108: sequences, identifiers and descriptions outside the Basic Multilingual Plane give the file text of the reference); annotation values of a type the original rejects
/// (<c>AttributeError</c> of a non-string Stockholm accession, <c>TypeError</c>) are rejected with the same exception type and message. The FASTQ writers (<c>fastq</c>, <c>fastq-sanger</c>, <c>fastq-solexa</c>, <c>fastq-illumina</c>), <c>qual</c> and <c>phd</c> are in <see cref="SeqIoQualityWriters"/> (F403); the Python warnings of a write are in <see cref="AlignIoResult.Warnings"/>.
/// The INSDC flat-file writers <c>embl</c>, <c>gb</c> / <c>genbank</c> and <c>imgt</c> are in <see cref="SeqIoInsdcWriter"/> (F404; the JSON convention of the record model for <c>Bio.SeqFeature.Reference</c> objects, <c>datetime.date</c> / <c>datetime.datetime</c> values and
/// undefined sequences is described there).
/// </summary>
public static class AlignIo
{
    private const string UnknownFormatPrefix = "Unknown format '";
    private const int PhylipIdWidth = 10;
    private const string PhylipNoDots = "PHYLIP format no longer allows dots in sequence";

    // the formats Bio.AlignIO / Bio.SeqIO read and do not write (the keys of both _FormatToIterator tables without a writer)
    private static readonly HashSet<string> ReadOnlyFormats = new(StringComparer.Ordinal)
    {
        "abi", "abi-trim", "ace", "cif-atom", "cif-seqres", "embl-cds", "emboss", "fasta-blast", "fasta-m10", "fasta-pearson", "gck", "genbank-cds", "gfa1", "gfa2", "ig", "msf", "pdb-atom", "pdb-seqres", "sff-trim", "snapgene", "swiss", "twobit", "uniprot-xml",
    };

    private static readonly HashSet<string> BinaryWriters = new(StringComparer.Ordinal) { "nib", "sff", "xdna", "seqxml" };

    private static readonly HashSet<string> InsdcWriters = new(StringComparer.Ordinal) { "gb", "genbank", "embl", "imgt" };

    private static readonly HashSet<string> QualityWriters = new(StringComparer.Ordinal) { "fastq", "fastq-sanger", "fastq-solexa", "fastq-illumina", "qual", "phd" };

    private static readonly HashSet<string> AlignIoFormats = new(StringComparer.Ordinal)
    {
        "clustal", "maf", "mauve", "nexus", "phylip", "phylip-sequential", "phylip-relaxed", "stockholm",
    };

    private static readonly Dictionary<string, string> StockholmGr = new(StringComparer.Ordinal)
    {
        ["secondary_structure"] = "SS", ["surface_accessibility"] = "SA", ["transmembrane"] = "TM", ["posterior_probability"] = "PP", ["ligand_binding"] = "LI", ["active_site"] = "AS", ["intron"] = "IN",
    };

    private static readonly Dictionary<string, string> StockholmGc = new(StringComparer.Ordinal) { ["reference_annotation"] = "RF", ["model_mask"] = "MM" };

    private static readonly Dictionary<string, string> StockholmGs = new(StringComparer.Ordinal) { ["organism"] = "OS", ["organism_classification"] = "OC", ["look"] = "LO" };

    /// <summary><c>format(alignment, format_spec)</c>: the empty specification gives <c>str(alignment)</c>, any other one <c>AlignIO.write([alignment], handle, format_spec)</c> and the text of the handle.</summary>
    /// <param name="alignment">The alignment.</param>
    /// <param name="format">The lower-case Biopython format name.</param>
    /// <returns>The text.</returns>
    /// <exception cref="ArgumentException">The <c>ValueError</c>s of the writers (see <see cref="Write(IEnumerable{MultipleSeqAlignment}, string)"/>).</exception>
    public static string Format(MultipleSeqAlignment alignment, string format)
    {
        ArgumentNullException.ThrowIfNull(alignment);
        ArgumentNullException.ThrowIfNull(format);
        return format.Length == 0 ? alignment.ToString() : Write([alignment], format).Text;
    }

    /// <summary><c>AlignIO.write(alignment, handle, format)</c> of a single alignment (Biopython wraps it in a list).</summary>
    /// <param name="alignment">The alignment.</param>
    /// <param name="format">The lower-case Biopython format name.</param>
    /// <returns>The text and the count.</returns>
    public static AlignIoResult Write(MultipleSeqAlignment alignment, string format)
    {
        ArgumentNullException.ThrowIfNull(alignment);
        return Write([alignment], format);
    }

    /// <summary><c>AlignIO.write(alignments, handle, format)</c>: the file text and the number of alignments.</summary>
    /// <param name="alignments">The alignments.</param>
    /// <param name="format">The lower-case Biopython format name (<c>clustal</c>, <c>maf</c>, <c>mauve</c>, <c>nexus</c>, <c>phylip</c>, <c>phylip-sequential</c>, <c>phylip-relaxed</c>, <c>stockholm</c>, <c>fasta</c>, <c>fasta-2line</c>, <c>tab</c>, <c>pir</c>).</param>
    /// <returns>The text and the count.</returns>
    /// <exception cref="ArgumentException">
    /// <c>ValueError</c>: an empty format ("Format required (lower case string)"), an upper-case one ("Format string 'X' should be lower case"), a format that is read but not written, an unknown format, an alignment without rows / columns
    /// ("Must have at least one sequence" / "Non-empty sequences are required"), repeated or white-space PHYLIP names, dots in PHYLIP sequences, a duplicate Stockholm identifier, two alignments for NEXUS; <see cref="PythonStreamModeErrorException"/> for the binary writers.
    /// </exception>
    /// <exception cref="InvalidOperationException"><c>AssertionError</c> of the Tab / Fasta / PIR writers (a tab, line feed or carriage return in a sequence or an identifier), <see cref="PythonIndexErrorException"/> (<c>IndexError</c>) for a description of white space only in a Fasta header.</exception>
    public static AlignIoResult Write(IEnumerable<MultipleSeqAlignment> alignments, string format)
    {
        ArgumentNullException.ThrowIfNull(alignments);
        ArgumentNullException.ThrowIfNull(format);
        if (format.Length == 0)
            throw new ArgumentException("Format required (lower case string)");
        if (format != format.ToLowerInvariant())
            throw new ArgumentException($"Format string '{format}' should be lower case");

        var list = alignments as IReadOnlyList<MultipleSeqAlignment> ?? [.. alignments];
        var sb = new StringBuilder();
        var warnings = new List<string>();
        int count;
        if (AlignIoFormats.Contains(format))
        {
            count = WriteAlignIoFormat(sb, list, format);
        }
        else if (format is "fasta" or "fasta-2line" or "tab" or "pir" || QualityWriters.Contains(format) || InsdcWriters.Contains(format))
        {
            count = 0;
            foreach (var alignment in list)
            {
                WriteSeqIo(sb, alignment, format, warnings);
                count++;
            }
        }
        else if (BinaryWriters.Contains(format))
        {
            // SeqIO.write(alignment, handle, "sff" ...): the writer is created per alignment and refuses a text stream
            if (list.Count > 0)
                throw new PythonStreamModeErrorException("File must be opened in binary mode.");
            count = 0;
        }
        else if (ReadOnlyFormats.Contains(format))
        {
            throw new ArgumentException($"Reading format '{format}' is supported, but not writing");
        }
        else
        {
            throw new ArgumentException(UnknownFormatPrefix + format + "'");
        }

        return new AlignIoResult(sb.ToString(), count) { Warnings = warnings };
    }

    private static int WriteAlignIoFormat(StringBuilder sb, IReadOnlyList<MultipleSeqAlignment> alignments, string format)
    {
        switch (format)
        {
            case "nexus":
                if (alignments.Count == 0)
                    return 0;
                if (alignments.Count > 1)
                    throw new ArgumentException("We can only write one Alignment to a Nexus file.");
                if (alignments[0].Any(r => r.UndefinedLength is not null))
                {
                    // the letters are read one row at a time after the molecule type was classified: the first undefined row ends the write
                    string datatype = AlignmentFormats.NexusDatatype(alignments[0].Select(r => r.Annotations));
                    foreach (var r in alignments[0])
                        AlignmentFormats.NexusCheckRow(datatype, r.Id, r.Seq);
                }

                sb.Append(AlignmentFormats.Format(alignments[0].ToBioAlignment(), AlignmentFileFormat.Nexus));
                return 1;
            case "maf":
                sb.Append("##maf version=1 scoring=none\n# generated by Biopython\n\n");
                foreach (var a in alignments)
                    WriteMaf(sb, a);
                return alignments.Count;
            case "mauve":
                var mauve = new MauveState();
                foreach (var a in alignments)
                    WriteMauve(sb, a, mauve);
                return alignments.Count;
            default:
                foreach (var a in alignments)
                {
                    switch (format)
                    {
                        case "clustal":
                            WriteClustal(sb, a);
                            break;
                        case "phylip":
                            WritePhylip(sb, a, PhylipIdWidth);
                            break;
                        case "phylip-sequential":
                            WritePhylipSequential(sb, a, PhylipIdWidth);
                            break;
                        case "phylip-relaxed":
                            WritePhylipRelaxed(sb, a);
                            break;
                        default:
                            WriteStockholm(sb, a);
                            break;
                    }
                }

                return alignments.Count;
        }
    }

    // ------------------------------------------------------------------ clustal ----

    private static void WriteClustal(StringBuilder output, MultipleSeqAlignment alignment)
    {
        RequireRows(alignment, "Must have at least one sequence");
        if (alignment.GetAlignmentLength() == 0)
            throw new ArgumentException("Non-empty sequences are required");
        string version = string.IsNullOrEmpty(alignment.ClustalVersion) ? "1.81" : alignment.ClustalVersion;
        output.Append(version.StartsWith("2.", StringComparison.Ordinal) ? $"CLUSTAL {version} multiple sequence alignment\n\n\n" : $"CLUSTAL X ({version}) multiple sequence alignment\n\n\n");
        int maxLength = alignment[0].Length;
        if (maxLength <= 0)
            throw new ArgumentException("Non-empty sequences are required");
        var columns = alignment.ColumnAnnotations;
        JsonNode? starInfo;
        if (columns.ContainsKey("clustal_consensus"))
            starInfo = columns["clustal_consensus"];
        else
            starInfo = alignment.StarInfo is null ? null : JsonValue.Create(alignment.StarInfo);
        string? stars = starInfo is JsonValue sv && sv.TryGetValue<string>(out var text) ? text : null;
        if (starInfo is JsonArray { Count: > 0 })
            throw new PythonTypeErrorException("can only concatenate str (not \"list\") to str");
        int current = 0;
        while (current != maxLength)
        {
            int show = current + 50 > maxLength ? maxLength - current : 50;
            foreach (var record in alignment)
            {
                string id = PythonText.Truncate(record.Id, 30);
                output.Append(PythonText.PadRight(id.Replace(' ', '_'), 36)).Append(Slice(record.Seq, current, current + show)).Append('\n');
            }

            if (!string.IsNullOrEmpty(stars))
                output.Append(' ', 36).Append(Slice(stars, current, current + show)).Append('\n');
            output.Append('\n');
            current += show;
        }

        output.Append('\n');
    }

    // Python text[start:stop] (no error beyond the end)
    private static string Slice(string text, int start, int stop) => PythonText.Slice(text, start, stop);

    private static void RequireRows(MultipleSeqAlignment alignment, string message)
    {
        if (alignment.Count == 0)
            throw new ArgumentException(message);
    }

    // ------------------------------------------------------------------- phylip ----

    // sanitize_name: strip, drop "[](),", ":;" -> "|", truncate
    private static string SanitizeName(string name, int width)
    {
        string result = PythonText.Strip(name);
        foreach (char c in "[](),")
            result = result.Replace(c.ToString(), "", StringComparison.Ordinal);
        foreach (char c in ":;")
            result = result.Replace(c, '|');
        return PythonText.Truncate(result, width);
    }

    private static List<string> PhylipNames(MultipleSeqAlignment alignment, int idWidth, bool checkDots)
    {
        var names = new List<string>();
        foreach (var record in alignment)
        {
            string name = SanitizeName(record.Id, idWidth);
            if (names.Contains(name))
                throw new ArgumentException($"Repeated name {PythonText.ReprString(name)} (originally {PythonText.ReprString(record.Id)}), possibly due to truncation");
            names.Add(name);
            if (checkDots && record.Seq.Contains('.', StringComparison.Ordinal))
                throw new ArgumentException(PhylipNoDots);
        }

        return names;
    }

    private static int PhylipLength(MultipleSeqAlignment alignment)
    {
        RequireRows(alignment, "Must have at least one sequence");
        int length = alignment.GetAlignmentLength();
        if (alignment.Any(r => r.Length != length))
            throw new ArgumentException("Sequences must all be the same length");
        if (length <= 0)
            throw new ArgumentException("Non-empty sequences are required");
        return length;
    }

    private static void WritePhylip(StringBuilder handle, MultipleSeqAlignment alignment, int idWidth)
    {
        int length = PhylipLength(alignment);
        var names = PhylipNames(alignment, idWidth, checkDots: true);
        handle.Append(' ').Append(alignment.Count.ToString(CultureInfo.InvariantCulture)).Append(' ').Append(length.ToString(CultureInfo.InvariantCulture)).Append('\n');
        int block = 0;
        while (true)
        {
            for (int r = 0; r < names.Count; r++)
            {
                string sequence = alignment[r].Seq;
                handle.Append(block == 0 ? PythonText.PadRight(names[r], idWidth) : new string(' ', idWidth));
                for (int chunk = 0; chunk < 5; chunk++)
                {
                    int i = block * 50 + chunk * 10;
                    handle.Append(' ').Append(Slice(sequence, i, i + 10));
                    if (i + 10 > length)
                        break;
                }

                handle.Append('\n');
            }

            block++;
            if (block * 50 >= length)
                break;
            handle.Append('\n');
        }
    }

    private static void WritePhylipSequential(StringBuilder handle, MultipleSeqAlignment alignment, int idWidth)
    {
        int length = PhylipLength(alignment);
        var names = PhylipNames(alignment, idWidth, checkDots: false);
        handle.Append(' ').Append(alignment.Count.ToString(CultureInfo.InvariantCulture)).Append(' ').Append(length.ToString(CultureInfo.InvariantCulture)).Append('\n');
        for (int r = 0; r < names.Count; r++)
        {
            string sequence = alignment[r].Seq;
            if (sequence.Contains('.', StringComparison.Ordinal))
                throw new ArgumentException(PhylipNoDots);
            handle.Append(PythonText.PadRight(names[r], idWidth)).Append(sequence).Append('\n');
        }
    }

    private static void WritePhylipRelaxed(StringBuilder handle, MultipleSeqAlignment alignment)
    {
        foreach (var record in alignment)
        {
            string name = PythonText.Strip(record.Id);
            if (name.Any(c => c is ' ' or '\t' or '\n' or '\r' or '\v' or '\f'))
                throw new ArgumentException($"Whitespace not allowed in identifier: {name}");
        }

        int idWidth = alignment.Count == 0 ? 1 : alignment.Max(r => PythonText.Length(PythonText.Strip(r.Id))) + 1;
        WritePhylip(handle, alignment, idWidth);
    }

    // --------------------------------------------------------------- stockholm ----

    private static string Clean(string text) => text.Replace('\n', ' ').Replace('\r', ' ');

    // text-valued annotation of a record: the original calls str.replace on it (AttributeError for anything else)
    private static string CleanText(JsonNode? value) => value is JsonValue v && v.TryGetValue<string>(out var s) ? Clean(s) : throw new PythonAttributeErrorException($"'{PythonText.TypeName(value)}' object has no attribute 'replace'");

    private static void WriteStockholm(StringBuilder handle, MultipleSeqAlignment alignment)
    {
        int count = alignment.Count;
        int length = alignment.GetAlignmentLength();
        var written = new List<string>();
        if (count == 0)
            throw new ArgumentException("Must have at least one sequence");
        if (length == 0)
            throw new ArgumentException("Non-empty sequences are required");
        handle.Append("# STOCKHOLM 1.0\n#=GF SQ ").Append(count.ToString(CultureInfo.InvariantCulture)).Append('\n');
        foreach (var record in alignment)
        {
            if (length != record.Length)
                throw new ArgumentException("Sequences must all be the same length");
            string seqName = record.Id;
            if (record.Annotations.TryGetPropertyValue("accession", out var accession) && accession is JsonValue av && av.TryGetValue<string>(out var accText) && record.Id == accText)
                seqName = record.Name;
            seqName = seqName.Replace(' ', '_');
            if (record.Annotations.ContainsKey("start") && record.Annotations.ContainsKey("end"))
            {
                string suffix = $"/{PythonText.Str(record.Annotations["start"])}-{PythonText.Str(record.Annotations["end"])}";
                if (!seqName.EndsWith(suffix, StringComparison.Ordinal))
                    seqName = seqName + suffix;
            }

            if (written.Contains(seqName))
                throw new ArgumentException($"Duplicate record identifier: {seqName}");
            written.Add(seqName);
            handle.Append(seqName).Append(' ').Append(record.Seq).Append('\n');
            if (record.Annotations.ContainsKey("accession"))
                handle.Append($"#=GS {seqName} AC {CleanText(record.Annotations["accession"])}\n");
            else if (record.Id.Length > 0)
                handle.Append($"#=GS {seqName} AC {Clean(record.Id)}\n");
            if (record.Description.Length > 0)
                handle.Append($"#=GS {seqName} DE {Clean(record.Description)}\n");
            foreach (string xref in record.DbXrefs)
                handle.Append($"#=GS {seqName} DR {Clean(xref)}\n");
            foreach (var kv in record.Annotations)
            {
                if (!StockholmGs.TryGetValue(kv.Key, out var code))
                    continue;
                string data = Clean(PythonText.Str(kv.Value));
                if (data.Length > 0)
                    handle.Append($"#=GS {seqName} {code} {data}\n");
            }

            foreach (var kv in record.LetterAnnotations)
            {
                if (!StockholmGr.TryGetValue(kv.Key, out var code) || PythonText.Length(PythonText.Str(kv.Value)) != record.Length)
                    continue;
                string data = Clean(PythonText.Str(kv.Value));
                if (data.Length > 0)
                    handle.Append($"#=GR {seqName} {code} {data}\n");
            }
        }

        foreach (var kv in alignment.ColumnAnnotations.OrderBy(k => k.Key, StringComparer.Ordinal))
        {
            if (StockholmGc.TryGetValue(kv.Key, out var gc))
                handle.Append($"#=GC {gc} {PythonText.Str(kv.Value)}\n");
            else if (StockholmGr.TryGetValue(kv.Key, out var gr))
                handle.Append($"#=GC {gr}_cons {PythonText.Str(kv.Value)}\n");
        }

        handle.Append("//\n");
    }

    // -------------------------------------------------------------------- maf ----

    private static bool IsNumber(JsonNode? node, double value) => node is JsonValue v && ((v.TryGetValue<bool>(out var b) && (b ? 1.0 : 0.0) == value) || (!v.TryGetValue<string>(out _) && double.TryParse(v.ToJsonString(), NumberStyles.Float, CultureInfo.InvariantCulture, out var d) && d == value));

    private static string PadLeft(string text, int width) => PythonText.PadLeft(text, width);

    private static void WriteMaf(StringBuilder handle, MultipleSeqAlignment alignment)
    {
        string anno = alignment.MafAnnotations is null
            ? "score=0.00"
            : string.Join(' ', alignment.MafAnnotations.Where(kv => kv.Key is "score" or "pass").Select(kv => $"{kv.Key}={PythonText.Str(kv.Value)}"));
        handle.Append("a ").Append(anno).Append('\n');
        foreach (var record in alignment)
        {
            var ann = record.Annotations;
            string strand = ann.TryGetPropertyValue("strand", out var s) && IsNumber(s, -1) ? "-" : "+";
            string start = ann.TryGetPropertyValue("start", out var st) ? PythonText.Str(st) : "0";
            string size = ann.TryGetPropertyValue("size", out var sz) ? PythonText.Str(sz) : PythonText.Length(record.Seq.Replace("-", "", StringComparison.Ordinal)).ToString(CultureInfo.InvariantCulture);
            string srcSize = ann.TryGetPropertyValue("srcSize", out var ss) ? PythonText.Str(ss) : "0";
            handle.Append("s ").Append(PythonText.PadRight(record.Id.Replace(' ', '_'), 40)).Append(' ').Append(PadLeft(start, 15)).Append(' ').Append(PadLeft(size, 5)).Append(' ').Append(strand).Append(' ')
                .Append(PadLeft(srcSize, 15)).Append(' ').Append(record.Seq).Append('\n');
        }

        handle.Append('\n');
    }

    // ------------------------------------------------------------------ mauve ----

    private sealed class MauveState
    {
        internal bool WroteHeader;
        internal bool WroteFirst;
    }

    // Python's value + 1 of an annotation value (ints and floats; a str or any other type is a TypeError)
    private static string PlusOne(JsonNode? value)
    {
        if (value is JsonValue v && !v.TryGetValue<string>(out _) && !v.TryGetValue<bool>(out _))
        {
            if (v.TryGetValue<long>(out var l))
                return (l + 1).ToString(CultureInfo.InvariantCulture);
            if (v.TryGetValue<double>(out var d))
                return AlignmentCoordinateFormats.PyStr(JsonValue.Create(d + 1));
        }

        if (value is JsonValue sv && sv.TryGetValue<string>(out _))
            throw new PythonTypeErrorException("can only concatenate str (not \"int\") to str");
        throw new PythonTypeErrorException($"unsupported operand type(s) for +: '{PythonText.TypeName(value)}' and 'int'");
    }

    private static string MauveIdLine(string seqName, string start, string end, string strand, string name, string id) => $"> {seqName}:{start}-{end} {strand} {name}.fa # {id}";

    private static void WriteMauve(StringBuilder handle, MultipleSeqAlignment alignment, MauveState state)
    {
        int count = alignment.Count;
        int length = alignment.GetAlignmentLength();
        if (count == 0)
            throw new ArgumentException("Must have at least one sequence");
        if (length == 0)
            throw new ArgumentException("Non-empty sequences are required");
        if (!state.WroteHeader)
        {
            state.WroteHeader = true;
            handle.Append("#FormatVersion Mauve1\n");
            for (int i = 1; i <= count; i++)
                handle.Append($"#Sequence{i.ToString(CultureInfo.InvariantCulture)}Entry\t{i.ToString(CultureInfo.InvariantCulture)}\n");
        }

        int index = 0;
        foreach (var record in alignment)
        {
            if (length != record.Length)
                throw new ArgumentException("Sequences must all be the same length");
            string seqName = PythonText.TryParseInt(record.Name, out var number) ? number.ToString(CultureInfo.InvariantCulture) : (index + 1).ToString(CultureInfo.InvariantCulture);
            var ann = record.Annotations;
            bool hasRange = ann.ContainsKey("start") && ann.ContainsKey("end");
            if (hasRange)
            {
                string suffix0 = $"/{PythonText.Str(ann["start"])}-{PythonText.Str(ann["end"])}";
                string suffix1 = $"/{PlusOne(ann["start"])}-{PythonText.Str(ann["end"])}";
                if (seqName.EndsWith(suffix0, StringComparison.Ordinal))
                    seqName = seqName[..^suffix0.Length];
                if (seqName.EndsWith(suffix1, StringComparison.Ordinal))
                    seqName = seqName[..^suffix1.Length];
            }

            string idLine;
            bool lacking;
            if (hasRange && ann.ContainsKey("strand"))
            {
                idLine = MauveIdLine(seqName, PlusOne(ann["start"]), PythonText.Str(ann["end"]), IsNumber(ann["strand"], 1) ? "+" : "-", record.Name, record.Id);
                lacking = false;
            }
            else
            {
                idLine = MauveIdLine(seqName, "0", "0", "+", record.Name, record.Id);
                lacking = true;
            }

            if ((idLine.Contains(":0-0 ", StringComparison.Ordinal) || idLine.Contains(":1-0 ", StringComparison.Ordinal)) && !lacking)
            {
                // an empty sequence is skipped, except in the first LCB, which lists every sequence for the Mauve GUI
                if (!state.WroteFirst)
                {
                    state.WroteFirst = true;
                    handle.Append(Clean(MauveIdLine(seqName, "0", "0", "+", record.Name, record.Id))).Append("\n\n");
                }
            }
            else
            {
                handle.Append(Clean(idLine)).Append('\n');
                for (int i = 0, n = PythonText.Length(record.Seq); i < n; i += 80)
                    handle.Append(Slice(record.Seq, i, i + 80)).Append('\n');
            }

            index++;
        }

        handle.Append("=\n");
    }

    // -------------------------------------------------------- Bio.SeqIO text writers ----

    private static void WriteSeqIo(StringBuilder handle, MultipleSeqAlignment alignment, string format, ICollection<string> warnings)
    {
        foreach (var record in alignment)
        {
            switch (format)
            {
                case "fasta":
                    WriteFastaRecord(handle, record, wrap: 60);
                    break;
                case "fasta-2line":
                    WriteFastaRecord(handle, record, wrap: 0);
                    break;
                case "tab":
                    WriteTabRecord(handle, record);
                    break;
                case "qual":
                    SeqIoQualityWriters.WriteQual(handle, record, warnings);
                    break;
                case "phd":
                    SeqIoQualityWriters.WritePhd(handle, record, warnings);
                    break;
                case "fastq" or "fastq-sanger" or "fastq-solexa" or "fastq-illumina":
                    SeqIoQualityWriters.WriteFastq(handle, record, format, warnings);
                    break;
                case "gb" or "genbank" or "embl" or "imgt":
                    SeqIoInsdcWriter.Write(handle, record, format, warnings);
                    break;
                default:
                    WritePirRecord(handle, record);
                    break;
            }
        }
    }

    private static void AssertNoLineBreak(string text)
    {
        if (text.Contains('\n', StringComparison.Ordinal) || text.Contains('\r', StringComparison.Ordinal))
            throw new InvalidOperationException("");
    }

    private static void WriteFastaRecord(StringBuilder handle, SeqRecord record, int wrap)
    {
        string id = Clean(record.Id);
        string description = Clean(record.Description);
        string title;
        if (description.Length > 0)
        {
            var words = PythonText.Split(description);
            if (words.Count == 0)
                throw new PythonIndexErrorException("list index out of range");
            title = words[0] == id ? description : $"{id} {description}";
        }
        else
        {
            title = id;
        }

        handle.Append('>').Append(title).Append('\n');
        string data = record.Seq;
        AssertNoLineBreak(data);
        if (wrap > 0)
        {
            for (int i = 0, n = PythonText.Length(data); i < n; i += wrap)
                handle.Append(Slice(data, i, i + wrap)).Append('\n');
        }
        else
        {
            handle.Append(data).Append('\n');
        }
    }

    private static void WriteTabRecord(StringBuilder handle, SeqRecord record)
    {
        string title = Clean(record.Id);
        string seq = record.Seq;
        if (title.Contains('\t', StringComparison.Ordinal) || seq.Contains('\t', StringComparison.Ordinal))
            throw new InvalidOperationException("");
        AssertNoLineBreak(seq);
        handle.Append(title).Append('\t').Append(seq).Append('\n');
    }

    private static bool PythonIn(string needle, JsonNode value) => value switch
    {
        JsonValue v when v.TryGetValue<string>(out var s) => s.Contains(needle, StringComparison.Ordinal),
        JsonArray a => a.Any(x => x is JsonValue xv && xv.TryGetValue<string>(out var xs) && xs == needle),
        JsonObject o => o.ContainsKey(needle),
        _ => throw new PythonTypeErrorException($"argument of type '{PythonText.TypeName(value)}' is not iterable"),
    };

    private static void WritePirRecord(StringBuilder handle, SeqRecord record)
    {
        string title = Clean(record.Id);
        string description;
        if (record.Name.Length > 0 && record.Description.Length > 0)
            description = Clean(record.Name + " - " + record.Description);
        else if (record.Name.Length > 0)
            description = Clean(record.Name);
        else
            description = Clean(record.Description);
        string code;
        if (!record.Annotations.TryGetPropertyValue("molecule_type", out var moleculeType) || moleculeType is null)
            code = "XX";
        else if (PythonIn("DNA", moleculeType))
            code = "D1";
        else if (PythonIn("RNA", moleculeType))
            code = "RL";
        else if (PythonIn("protein", moleculeType))
            code = "P1";
        else
            code = "XX";
        handle.Append('>').Append(code).Append(';').Append(title).Append('\n').Append(description).Append('\n');
        string data = record.Seq;
        AssertNoLineBreak(data);
        var line = new StringBuilder();
        for (int i = 0, n = PythonText.Length(data); i < n; i += 60)
            line.Append(Slice(data, i, i + 60)).Append('\n');
        if (line.Length > 0)
            line.Length--;
        handle.Append(line).Append("*\n");
    }
}
