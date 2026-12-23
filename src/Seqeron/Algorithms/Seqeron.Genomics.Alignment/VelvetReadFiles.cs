using System.IO.Compression;
using System.Text;

namespace Seqeron.Genomics.Alignment;

/// <summary>The file format flag of a <c>velveth</c> read file: <c>-fasta</c> / <c>-fasta.gz</c>, <c>-fastq</c> / <c>-fastq.gz</c> (<c>gzopen</c> reads plain and gzip-compressed files alike), <c>-raw</c>, <c>-raw.gz</c>, <c>-fmtAuto</c>.</summary>
public enum VelvetReadFormat
{
    /// <summary><c>-fasta</c> or <c>-fasta.gz</c> (the first character must be '&gt;').</summary>
    Fasta,

    /// <summary><c>-fastq</c> or <c>-fastq.gz</c> (the first character must be '@').</summary>
    Fastq,

    /// <summary><c>-raw</c>: one sequence per line, read with <c>fopen</c> (no decompression).</summary>
    Raw,

    /// <summary><c>-raw.gz</c>: one sequence per line, read with <c>gzgets</c> (plain files pass through).</summary>
    RawGz,

    /// <summary><c>-fmtAuto</c>: plain, else gzip (<c>pigz</c> / <c>gunzip</c>), else bzip2 (<c>pbunzip2</c> / <c>bunzip2</c>, <see cref="VelvetBzip2"/>), the first character decides FASTA ('&gt;') or FASTQ ('@').</summary>
    Auto,
}

/// <summary>
/// One read file of a <c>velveth</c> command line: <see cref="Content"/> is the file (possibly gzip-compressed), <see cref="Category"/> the category flag in force
/// (0 = <c>-short</c>, 1 = <c>-shortPaired</c>, 2 / 3 = <c>-short2</c> / <c>-shortPaired2</c>, 4 = <c>-long</c>, 5 = <c>-longPaired</c>, 6 = <c>-reference</c>; the numbers of <c>CATEGORIES</c> = 2, F1651), <see cref="RightMate"/> the second file of <c>-separate</c> (left file = <see cref="Content"/>); null = <c>-interleaved</c>
/// (the default: the two reads of a pair follow each other in the one file).
/// </summary>
public sealed record VelvetReadFile(byte[] Content, VelvetReadFormat Format = VelvetReadFormat.Fasta, int Category = 0, byte[]? RightMate = null);

/// <summary>
/// The reads <c>velveth</c> collects from the read files (<c>readSet.c</c>: <c>readFastXFile</c> with the kseq parser, <c>readFastXPair</c>, <c>readRawFile</c>, <c>readRawGZFile</c>, <c>writeSeqName</c>, <c>writeSequence</c>,
/// <c>velvetifySequence</c>): <see cref="Names"/> (the first word of the header; <c>RAW</c> for raw files), <see cref="Sequences"/> (upper case, every character other than A, C, G, T becomes <c>N</c>),
/// <see cref="Categories"/> and <see cref="Pairs"/> (the mate pairs of the paired categories, as <c>computeSecondInPair</c> derives them).
/// </summary>
public sealed record VelvetReadSet(IReadOnlyList<string> Names, IReadOnlyList<string> Sequences, IReadOnlyList<int> Categories, IReadOnlyList<(int Read1, int Read2)> Pairs)
{
    /// <summary>
    /// Text the packaged <c>velveth</c> writes twice (F1650, <see cref="VelvetReadFiles.Read"/> with <c>emulatePackagedBzip2ForkFlush</c>): per entry, the number of reads written before a bzip2 <c>-fmtAuto</c> file was opened and the
    /// tail of the stdio buffer of the <c>Sequences</c> file that the forked decompressor child flushed once more. Empty by default.
    /// </summary>
    public IReadOnlyList<(int ReadsBefore, string Text)> ForkFlushInsertions { get; init; } = [];

    /// <summary>One entry per read file, in command-line order (F2360): the number of reads before it and its category. The binary <c>CnyUnifiedSeq</c> file starts every file with a
    /// category record (<see cref="VelvetBinarySequences"/>). Filled by <see cref="VelvetReadFiles.Read"/>; empty = derived from the changes of <see cref="Categories"/>.</summary>
    public IReadOnlyList<(int ReadsBefore, int Category)> FileStarts { get; init; } = [];

    /// <summary>Per bzip2 <c>-fmtAuto</c> file (which the packaged <c>velveth</c> decompresses in a forked child) the number of reads before it; used by
    /// <see cref="VelvetBinarySequences.Write"/> to reproduce the fork flush in the <c>.names</c> file (F1650, F2362).</summary>
    public IReadOnlyList<int> ForkedDecompressorStarts { get; init; } = [];

    /// <summary>The <c>Sequences</c> file <c>velveth</c> writes (text mode): <c>&gt;name TAB index TAB category</c>, the sequence in lines of 60 (a sequence whose length is a multiple of 60, an empty one included, is followed by an empty line, as <c>writeSequence</c>'s <c>start &lt;= strlen</c> loop writes it).</summary>
    public string SequencesFileText()
    {
        var sb = new StringBuilder();
        for (int i = 0; i <= Names.Count; i++)
        {
            foreach (var (readsBefore, text) in ForkFlushInsertions)
                if (readsBefore == i)
                    sb.Append(text);
            if (i < Names.Count)
                AppendRead(sb, i);
        }

        return sb.ToString();
    }

    /// <summary>The <c>Sequences</c> text of the reads before read <paramref name="count"/> as written without any fork-flush insertion.</summary>
    internal string LogicalTextBefore(int count)
    {
        var sb = new StringBuilder();
        for (int i = 0; i < count; i++)
            AppendRead(sb, i);
        return sb.ToString();
    }

    private void AppendRead(StringBuilder sb, int i)
    {
        sb.Append('>').Append(Names[i]).Append('\t').Append(i + 1).Append('\t').Append(Categories[i]).Append('\n');
        string seq = Sequences[i];
        for (int start = 0; start <= seq.Length; start += 60)
            sb.Append(seq, start, Math.Min(60, seq.Length - start)).Append('\n');
    }
}

/// <summary>Read files of <c>velveth</c> in the formats and layouts of its command line (F1483); <see cref="VelvetReadSet.SequencesFileText"/> is the file <c>velveth</c> writes and <see cref="ReadSequencesFileText"/> is <c>importReadSet</c> (what <c>velvetg</c> and <c>-reuse_Sequences</c> read back).</summary>
public static class VelvetReadFiles
{
    /// <summary>Reads the files in command-line order (the read order of the <c>Sequences</c> file).</summary>
    /// <param name="files">The files of the command line.</param>
    /// <param name="emulatePackagedBzip2ForkFlush">F1650, opt-in (default false = the published text, which writes every read once): the packaged <c>velveth</c> 1.2.10 opens a bzip2 <c>-fmtAuto</c> file through a forked child
    /// that exits without <c>_exit</c> and so flushes its copy of the stdio buffer of the <c>Sequences</c> file once more. The file then holds the last (written bytes mod 4096) bytes twice, at the point where the bzip2 file is
    /// opened (probed with the real binary: 5 / 40 / 100 / 560 raw reads before one bzip2 FastA file, gzip and plain files never do it); the cut is usually inside a read, so <see cref="ReadSequencesFileText"/> then reads a longer read and duplicated reads.</param>
    public static VelvetReadSet Read(IEnumerable<VelvetReadFile> files, bool emulatePackagedBzip2ForkFlush = false)
    {
        ArgumentNullException.ThrowIfNull(files);
        var names = new List<string>();
        var sequences = new List<string>();
        var categories = new List<int>();
        var insertions = new List<(int, string)>();
        var fileStarts = new List<(int, int)>();
        var forked = new List<int>();
        foreach (var file in files)
        {
            // one forked decompressor per bzip2 file opened (both files of -separate, F2363)
            int forks = 0;
            if (file.Format == VelvetReadFormat.Auto)
            {
                if (VelvetBzip2.LooksLikeBzip2(file.Content)) forks++;
                if (file.RightMate is { } mate && VelvetBzip2.LooksLikeBzip2(mate)) forks++;
            }

            for (int f = 0; f < forks; f++)
                forked.Add(names.Count);
            if (emulatePackagedBzip2ForkFlush && forks > 0)
            {
                string written = new VelvetReadSet(names, sequences, categories, []).LogicalTextBefore(names.Count);
                int pending = written.Length % 4096;
                for (int f = 0; f < forks && pending > 0; f++)
                    insertions.Add((names.Count, written[^pending..]));
            }

            if (file.Category is < 0 or > 6)
                throw new ArgumentOutOfRangeException(nameof(files), "Category must be 0..6 (-short, -shortPaired, -short2, -shortPaired2, -long, -longPaired, -reference).");
            bool paired = file.Category % 2 == 1;
            if (file.RightMate is not null && !paired)
                throw new ArgumentException("A right mate file (-separate) belongs to a paired category.", nameof(files));
            fileStarts.Add((names.Count, file.Category));
            switch (file.Format)
            {
                case VelvetReadFormat.Raw:
                case VelvetReadFormat.RawGz:
                    if (file.RightMate is not null)
                        throw new NotSupportedException("Currently do not support -separate mode for RAW");
                    ReadRaw(Open(file.Content, file.Format == VelvetReadFormat.RawGz), names, sequences, categories, file.Category);
                    break;
                default:
                    if (file.RightMate is null)
                    {
                        ReadFastX(file.Format, file.Content, names, sequences, categories, file.Category);
                    }
                    else
                    {
                        ReadFastXPair(file.Format, file.Content, file.RightMate, names, sequences, categories, file.Category);
                    }

                    break;
            }
        }

        return new VelvetReadSet(names, sequences, categories, VelvetAlignmentReader.PairsOfCategories(categories)) { ForkFlushInsertions = insertions, FileStarts = fileStarts, ForkedDecompressorStarts = forked };
    }

    /// <summary><c>gzopen</c> / <c>gzgets</c>: a gzip stream (magic 1f 8b) is inflated, anything else passes through unchanged.</summary>
    private static byte[] Open(byte[] content, bool decompress)
    {
        if (!decompress || content.Length < 2 || content[0] != 0x1f || content[1] != 0x8b)
            return content;
        using var input = new MemoryStream(content);
        using var gz = new GZipStream(input, CompressionMode.Decompress);
        using var output = new MemoryStream();
        gz.CopyTo(output);
        return output.ToArray();
    }

    /// <summary><c>openFileAuto</c>: plain file whose first character is '&gt;' or '@', else the gzip decompressors (<c>pigz</c>, <c>gunzip</c>); bzip2 through <see cref="VelvetBzip2"/>.</summary>
    private static byte[] OpenAuto(byte[] content)
    {
        if (content.Length > 0 && content[0] is (byte)'>' or (byte)'@')
            return content;
        if (content.Length >= 2 && content[0] == 0x1f && content[1] == 0x8b)
        {
            byte[] inflated = Open(content, true);
            if (inflated.Length > 0 && inflated[0] is (byte)'>' or (byte)'@')
                return inflated;
        }
        else if (VelvetBzip2.LooksLikeBzip2(content))
        {
            byte[] decompressed;
            try
            {
                decompressed = VelvetBzip2.Decompress(content);
            }
            catch (InvalidDataException)
            {
                throw new FormatException("Unable to open file in auto mode (corrupt bzip2 data).");
            }

            if (decompressed.Length > 0 && decompressed[0] is (byte)'>' or (byte)'@')
                return decompressed;
        }

        throw new FormatException("Unable to open file in auto mode (neither plain, nor gzip-compressed FastA / FastQ).");
    }

    private static byte[] OpenFastX(VelvetReadFormat format, byte[] content)
    {
        if (format == VelvetReadFormat.Auto)
            return OpenAuto(content);
        byte[] data = Open(content, true);
        // openFastXFile: the first character (when there is one) must be '>' for FastA and '@' for FastQ
        if (data.Length > 0)
        {
            byte expected = format == VelvetReadFormat.Fasta ? (byte)'>' : (byte)'@';
            if (data[0] != expected)
                throw new FormatException($"The file does not seem to be in {(format == VelvetReadFormat.Fasta ? "FastA" : "FastQ")} format");
        }

        return data;
    }

    private static void ReadFastX(VelvetReadFormat format, byte[] content, List<string> names, List<string> sequences, List<int> categories, int category)
    {
        var kseq = new KSeq(OpenFastX(format, content));
        while (kseq.Read())
            Add(names, sequences, categories, kseq.Name, kseq.Sequence, category);
    }

    private static void ReadFastXPair(VelvetReadFormat format, byte[] left, byte[] right, List<string> names, List<string> sequences, List<int> categories, int category)
    {
        var kseq1 = new KSeq(OpenFastX(format, left));
        var kseq2 = new KSeq(OpenFastX(format, right));
        while (kseq1.Read())
        {
            Add(names, sequences, categories, kseq1.Name, kseq1.Sequence, category);
            if (!kseq2.Read())
                throw new FormatException("Right sequence file has too few sequences");
            Add(names, sequences, categories, kseq2.Name, kseq2.Sequence, category);
        }

        if (kseq2.Read())
            throw new FormatException("Right sequence file has too many sequences");
    }

    /// <summary><c>readRawFile</c> / <c>readRawGZFile</c>: <c>fgets(line, 5000)</c> per line; a line of 4999 or more characters ends the program ("Raw sequence files cannot contain reads longer than 4999 bp").</summary>
    private static void ReadRaw(byte[] data, List<string> names, List<string> sequences, List<int> categories, int category)
    {
        int position = 0;
        while (position < data.Length)
        {
            int end = Array.IndexOf(data, (byte)'\n', position);
            int length = end < 0 ? data.Length - position : end - position + 1;   // fgets keeps the line end
            if (length >= 4999)
                throw new FormatException("Raw sequence files cannot contain reads longer than 4999 bp");
            Add(names, sequences, categories, "RAW", Encoding.Latin1.GetString(data, position, length), category);
            position += length;
        }
    }

    private static void Add(List<string> names, List<string> sequences, List<int> categories, string name, string rawSequence, int category)
    {
        names.Add(name);
        sequences.Add(Velvetify(rawSequence));
        categories.Add(category);
    }

    /// <summary><c>velvetifySequence</c>: upper case A, C, G, T; a line end ends the string; every other character is N.</summary>
    private static string Velvetify(string s)
    {
        var sb = new StringBuilder(s.Length);
        foreach (char c in s)
        {
            if (c is '\n' or '\r')
                break;
            sb.Append(SequenceCase.ToUpperAscii(c) is 'A' or 'C' or 'G' or 'T' ? SequenceCase.ToUpperAscii(c) : 'N');
        }

        return sb.ToString();
    }

    /// <summary>The FastA / FastQ parser of <c>kseq.h</c> (<c>kseq_read</c>) over a byte buffer; a truncated quality string ends the reading like an end of file (<c>kseq_read</c> &lt; 0).</summary>
    private sealed class KSeq
    {
        private readonly byte[] _data;
        private int _position;
        private int _lastChar;

        public KSeq(byte[] data) => _data = data;

        public string Name { get; private set; } = "";

        public string Sequence { get; private set; } = "";

        private int GetC() => _position < _data.Length ? _data[_position++] : -1;

        /// <summary>Consumes characters up to and including the first <paramref name="a"/> or <paramref name="b"/>; returns it, -1 at the end of the data.</summary>
        private int SkipTo(char a, char b)
        {
            int c;
            do
            {
                c = GetC();
            }
            while (c != -1 && c != a && c != b);
            return c;
        }

        private static bool IsSpace(int c) => c is ' ' or '\t' or '\n' or '\v' or '\f' or '\r';

        public bool Read()
        {
            int c;
            if (_lastChar == 0)
            {
                c = SkipTo('>', '@');
                if (c == -1)
                    return false;
                _lastChar = c;
            }

            // ks_getuntil(ks, 0, &name, &c): the name runs up to the first white space; nothing left at the end of the file = no record
            if (_position >= _data.Length)
                return false;
            var name = new StringBuilder();
            c = 0;
            while (_position < _data.Length)
            {
                int b = _data[_position++];
                if (IsSpace(b))
                {
                    c = b;
                    break;
                }

                name.Append((char)b);
            }

            Name = name.ToString();
            if (c != '\n')
            {
                // the comment: the rest of the line
                SkipTo('\n', '\n');
            }

            var seq = new StringBuilder();
            while ((c = GetC()) != -1 && c != '>' && c != '+' && c != '@')
            {
                if (c > 32 && c < 127)   // isgraph
                    seq.Append((char)c);
            }

            if (c is '>' or '@')
                _lastChar = c;
            Sequence = seq.ToString();
            if (c != '+')
                return true;   // FastA
            if (SkipTo('\n', '\n') == -1)
                return false;
            int quality = 0;
            while ((c = GetC()) != -1 && quality < seq.Length)
            {
                if (c is >= 33 and <= 127)
                    quality++;
            }

            _lastChar = 0;
            return quality == seq.Length;
        }
    }

    /// <summary><c>importReadSet</c>: the reads and categories of a text <c>Sequences</c> file (what <c>velvetg</c> reads; <c>-reuse_Sequences</c> skips the read files and uses it as it is). <paramref name="refuseIrregular"/> (F1650, for the text of <see cref="VelvetReadFiles.Read"/> with <c>emulatePackagedBzip2ForkFlush</c>): a sequence line with a character other than A, C, G, T, N ends the program with "Irregular sequence file" (the real <c>velvetg</c> does when the duplicated buffer tail starts inside a header line; 8 of 140 probed rows). The M lines of mapped reads are skipped; a read whose header length plus sequence length exceeds 32767 ends the program ("longer than limit", LONGSEQUENCES), as the counting pass of <c>importReadSet</c> also adds the header line.</summary>
    public static (IReadOnlyList<string> Sequences, IReadOnlyList<int> Categories, IReadOnlyList<(int Read1, int Read2)> Pairs) ReadSequencesFileText(string text, bool refuseIrregular = false)
    {
        ArgumentNullException.ThrowIfNull(text);
        var sequences = new List<string>();
        var categories = new List<int>();
        StringBuilder? current = null;
        long counted = 0;
        foreach (string line in text.Split('\n'))
        {
            if (line.StartsWith('>'))
            {
                if (current is not null)
                    sequences.Add(current.ToString());
                current = new StringBuilder();
                string[] fields = line.Split('\t');
                categories.Add(fields.Length > 2 && int.TryParse(fields[2], out int cat) ? cat : 0);
                counted = line.Length;   // the counting pass runs the sequence-line branch on the header too: strlen(line) - 1 with the newline
                if (counted > short.MaxValue)
                    throw new InvalidOperationException("Read is longer than the limit 32767 (recompile Velvet with LONGSEQUENCES).");
            }
            else if (!line.StartsWith('M') && current is not null)
            {
                if (refuseIrregular && line.Any(c => c is not ('A' or 'C' or 'G' or 'T' or 'N')))
                    throw new InvalidOperationException("Irregular sequence file: are you sure your Sequence and Roadmap file come from the same source?");
                current.Append(line);
                counted += line.Length;
                if (counted > short.MaxValue)
                    throw new InvalidOperationException("Read is longer than the limit 32767 (recompile Velvet with LONGSEQUENCES).");
            }
        }

        if (current is not null)
            sequences.Add(current.ToString());
        return (sequences, categories, VelvetAlignmentReader.PairsOfCategories(categories));
    }
}
