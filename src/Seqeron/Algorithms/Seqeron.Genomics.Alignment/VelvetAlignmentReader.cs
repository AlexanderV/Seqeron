using System.IO.Compression;
using System.Text;

namespace Seqeron.Genomics.Alignment;

/// <summary>
/// The reads of a <c>velveth -sam</c> / <c>-bam</c> file as <c>readSAMFile</c> / <c>readBAMFile</c> (<c>readSet.c</c>, Velvet 1.2.10, opened as text) write them into the <c>Sequences</c> file:
/// <see cref="Sequences"/> (upper case, <c>N</c> for every character other than A, C, G, T), <see cref="Names"/> (qname plus <c>/1</c> / <c>/2</c> for the 0x40 / 0x80 flag), <see cref="Categories"/>
/// (1 = paired read of a <c>-shortPaired</c> file, 0 = single, including a pair member left without its mate), <see cref="Pairs"/> (mate indexes as <c>computeSecondInPair</c> derives them) and
/// <see cref="Mappings"/> (the <c>M</c> lines of every read: signed reference id, 0-based coordinate of the read start on the reference, F1251).
/// </summary>
public sealed record VelvetAlignmentReads(
    IReadOnlyList<string> Names, IReadOnlyList<string> Sequences, IReadOnlyList<int> Categories, IReadOnlyList<(int Read1, int Read2)> Pairs,
    IReadOnlyList<IReadOnlyList<(int ReferenceId, long Position)>> Mappings, int RecordCount);

/// <summary>
/// <c>velveth -sam</c> / <c>-bam</c> input (opt-in, F1251). The reference sequences are the FASTA of <c>-reference</c>; their header lines (<c>fillReferenceCoordinateTable</c>) give the names the SAM
/// RNAME / BAM reference list is matched against (a header <c>&gt;name:start-finish</c> declares a stretch of a larger sequence, start &gt; finish its reverse strand), the reference id of an <c>M</c> line is the
/// 1-based position of the header. Everything is ported as written, quirks included: consecutive records with the same qname and the same pairing flag are one read (the last record's sequence, the
/// <c>M</c> lines of all of them); a CIGAR is walked once per <c>M</c>/<c>=</c>/<c>X</c> operation that adds one mapping at the running position (<c>S</c>/<c>I</c> subtract their length, <c>D</c>/<c>N</c> add theirs, <c>M</c> itself does not advance);
/// a record with the 0x10 flag is reverse-complemented (an N becomes A) and its orientation multiplies the reference id; a pair member whose neighbour has another name is demoted to a single read.
/// </summary>
public static class VelvetAlignmentReader
{
    private sealed class RefCoord
    {
        public string Name = "";
        public long Start, Finish;
        public int Id;
        public int Positive;
    }

    private sealed class Table
    {
        private readonly List<RefCoord> _array = [];
        private readonly bool _doubleStrand;
        private readonly RefCoord[] _sorted;

        public Table(IReadOnlyList<string> headers, bool strandSpecific)
        {
            _doubleStrand = !strandSpecific;
            foreach (string header in headers)
            {
                string line = header.TrimStart('>');
                if (line.Contains(':'))
                {
                    var tokens = line.Split([':', '-', '\r', '\n', '\t', ' '], StringSplitOptions.RemoveEmptyEntries);
                    if (tokens.Length < 3 || !long.TryParse(tokens[1], out long start) || !long.TryParse(tokens[2], out long finish))
                        throw new FormatException($"Reference header '{header}' does not read name:start-finish.");
                    if (start <= finish)
                        Add(tokens[0], start, finish, 1);
                    else
                        Add(tokens[0], finish, start, 0);
                }
                else
                {
                    Add(line.TrimEnd('\r', '\n', ' ', '\t'), 1, -1, 1);
                }
            }

            // sortReferenceCoordinateTable: glibc qsort (merge sort). Under -strand_specific compareRefCoords is not a strict weak order, so the order of the table depends on the algorithm.
            _sorted = _array.ToArray();
            GlibcMergeSort.Sort(_sorted, Compare);
        }

        private int Compare(RefCoord a, RefCoord b)
        {
            int comp = string.CompareOrdinal(a.Name, b.Name);
            if (comp != 0)
                return comp;
            if (!_doubleStrand && a.Positive != b.Positive)
                return a.Positive > b.Positive ? 1 : 0;
            if (a.Finish > -1 && a.Finish < b.Start)
                return -1;
            if (b.Finish > -1 && a.Start > b.Finish)
                return 1;
            return 0;
        }

        private static RefCoord? Find(IReadOnlyList<RefCoord> array, int length, Func<RefCoord, int> compare)
        {
            long left = 0, right = length - 1;
            while (true)
            {
                long middle = (right + left) / 2;
                if (left > right)
                    return null;
                int c = compare(array[(int)middle]);
                if (c == 0)
                    return array[(int)middle];
                if (left == middle)
                    return null;
                if (c > 0)
                    right = middle;
                else
                    left = middle;
            }
        }

        private void Add(string name, long first, long last, int positive)
        {
            var probe = new RefCoord { Name = name, Start = first, Finish = last, Positive = positive };
            if (Find(_array, _array.Count, c => Compare(c, probe)) != null)
                throw new ArgumentException($"Overlapping reference coordinates: {name}:{first}-{last}.");
            _array.Add(new RefCoord { Name = name, Start = first, Finish = last, Id = _array.Count + 1, Positive = positive });
        }

        public RefCoord? Lookup(string name, long start, long finish, int orientation)
        {
            var probe = new RefCoord { Name = name, Start = start, Finish = finish, Positive = orientation };
            return Find(_sorted, _sorted.Length, c => Compare(c, probe));
        }
    }

    private sealed class Reader
    {
        private readonly Table _table;
        private readonly bool _paired;
        private readonly List<string> _names = [], _sequences = [];
        private readonly List<int> _categories = [];
        private readonly List<IReadOnlyList<(int, long)>> _mappings = [];
        private List<(int, long)> _buffer = [];
        private string _previousName = "", _previousPairing = "", _previousSequence = "";
        private bool _previousPaired;
        private int _readCount;
        private readonly bool _lastMappingOnly;

        public Reader(IReadOnlyList<string> referenceHeaders, bool paired, bool strandSpecific, bool lastMappingOnly)
        {
            _lastMappingOnly = lastMappingOnly;
            _table = new Table(referenceHeaders, strandSpecific);
            _paired = paired;
        }

        /// <summary>One alignment record (the part of the loops of <c>readSAMFile</c> / <c>readBAMFile</c> after the fields are parsed). <paramref name="sequence"/> is the SEQ as written, before the reverse complement of a 0x10 record.</summary>
        public void Record(string qname, int flag, string rname, long pos, string cigar, string sequence)
        {
            string qnamePairing = "";
            if ((flag & 0x40) != 0)
                qnamePairing = "/1";
            else if ((flag & 0x80) != 0)
                qnamePairing = "/2";
            int orientation = 1;
            if ((flag & 0x10) != 0)
            {
                orientation = -1;
                sequence = ReverseComplementC(sequence);
            }

            bool sameName = qname == _previousName;
            if (_readCount > 0 && (!sameName || qnamePairing != _previousPairing))
            {
                bool demote = _paired && !sameName && !_previousPaired;
                _previousPaired = _paired && sameName;
                Write(_paired && !demote ? 1 : 0);
            }

            if ((flag & 0x4) == 0 && _table.Lookup(rname, pos, pos + sequence.Length - 1, orientation) is { } refCoord)
                ReadCigar(cigar, orientation, pos, sequence, refCoord);
            _previousName = qname;
            _previousPairing = qnamePairing;
            _previousSequence = Velvetify(sequence);
            _readCount++;
        }

        public VelvetAlignmentReads Finish()
        {
            if (_readCount > 0)
                Write(_paired && _previousPaired ? 1 : 0);   // "cat % 2 && !previous_paired" demotes the last read
            return new VelvetAlignmentReads(_names, _sequences, _categories, SecondInPair(_categories), _mappings, _readCount);
        }

        /// <summary><c>reverseComplementSequence</c>: reversed, A/C/G/T (either case) complemented, anything else becomes A.</summary>
        private static string ReverseComplementC(string s) => SequenceExtensions.ReverseComplementAcgt(s, 'A', foldCase: true);

        /// <summary><c>velvetifySequence</c>: upper case ACGT, every other character N; a line end (or EOF byte) ends the string.</summary>
        private static string Velvetify(string s)
        {
            var sb = new StringBuilder(s.Length);
            foreach (char c in s)
            {
                if (c is '\n' or '\r' or '￿' or 'ÿ')
                    break;
                sb.Append(SequenceCase.ToUpperAscii(c) is 'A' or 'C' or 'G' or 'T' ? SequenceCase.ToUpperAscii(c) : 'N');
            }

            return sb.ToString();
        }

        /// <summary><c>computeSecondInPair</c> on the categories (only parity matters here): the pairs, with an unpaired odd read demoted by <paramref name="categories"/>'s caller already (the reader writes 0 for those).</summary>
        internal static List<(int, int)> SecondInPair(IReadOnlyList<int> categories)
        {
            var cats = categories.ToArray();
            var second = new bool[cats.Length];
            int previous = 0, phase = 0;
            for (int index = 0; index < cats.Length; index++)
            {
                int current = cats[index];
                if ((current & 1) != 0)
                {
                    if (previous == current)
                    {
                        if (phase == 0)
                        {
                            phase = 1;
                        }
                        else
                        {
                            second[index] = true;
                            phase = 0;
                        }
                    }
                    else
                    {
                        phase = 1;
                        if (index > 0 && (previous & 1) != 0 && !second[index - 1])
                            cats[index - 1] = cats[index - 1] / 2 * 2;
                    }
                }

                previous = current;
            }

            var pairs = new List<(int, int)>();
            for (int i = 1; i < cats.Length; i++)
                if (second[i])
                    pairs.Add((i - 1, i));
            return pairs;
        }

        private void Write(int category)
        {
            _names.Add(_previousName + _previousPairing);
            _sequences.Add(_previousSequence);
            _categories.Add(category);
            _mappings.Add(_buffer);
            _buffer = [];
        }

        private void ReadCigar(string cigar, int orientation, long pos, string sequence, RefCoord refCoord)
        {
            if (cigar == "*")
                return;
            long number = 0;
            foreach (char c in cigar)
            {
                if (c is 'M' or '=' or 'X')
                {
                    if (refCoord.Finish < 0 || pos < refCoord.Finish)
                        AddMapping(orientation, pos, sequence, refCoord);
                    number = 0;
                }
                else if (c is 'S' or 'I')
                {
                    pos -= number;
                    number = 0;
                }
                else if (c is 'D' or 'N')
                {
                    pos += number;
                    number = 0;
                }
                else if (c is 'H' or 'P')
                {
                    number = 0;
                }
                else if (c is >= '0' and <= '9')
                {
                    number = 10 * number + (c - '0');
                }
                else
                {
                    throw new FormatException($"Unknown CIGAR operation '{c}'.");
                }
            }
        }

        private void AddMapping(int orientation, long pos, string sequence, RefCoord refCoord)
        {
            if (_lastMappingOnly)
                _buffer.Clear();
            if (refCoord.Positive != 0)
                _buffer.Add((orientation * refCoord.Id, pos - refCoord.Start));
            else
                _buffer.Add((-orientation * refCoord.Id, refCoord.Finish - pos - sequence.Length));
        }
    }

    /// <summary><c>computeSecondInPair</c> on the categories of a read set: the mate pairs (read index of the first, of the second read) of the odd (paired) categories; an unpaired odd read is not part of a pair.</summary>
    internal static List<(int, int)> PairsOfCategories(IReadOnlyList<int> categories) => Reader.SecondInPair(categories);

    /// <summary>The size of the stack buffers of <c>readSAMFile</c> / <c>readBAMFile</c> (<c>char line[5000]</c>, <c>previous_seq[5000]</c>, <c>cigar[5000]</c>).</summary>
    private const int FixedBufferSize = 5000;

    /// <summary>
    /// <c>readSAMFile</c>: <paramref name="lines"/> are the lines of the SAM file (header lines start with '@'), <paramref name="referenceHeaders"/> the FASTA header lines of the <c>-reference</c> file (no references: the reads are loaded, nothing maps),
    /// <paramref name="paired"/> = <c>-shortPaired</c> (category 1) instead of <c>-short</c>. <paramref name="emulatePackagedFixedBuffers"/> (F1482, opt-in, default false = no limit on the line length): <c>readSAMFile</c> reads with
    /// <c>fgets(line, 5000, file)</c>, so a record line of 4999 or more characters arrives in pieces of at most 4999 characters and every piece is parsed as a record of its own; the piece after the first has no tabs, <c>sscanf(strtok(NULL, ...))</c>
    /// dereferences a null pointer and the real <c>velveth</c> dies with SIGSEGV. true throws <see cref="InvalidOperationException"/> at that point (and for a piece that reads as a record with a non-numeric position, whose <c>pos</c> is uninitialised in C).
    /// </summary>
    public static VelvetAlignmentReads ReadSam(IEnumerable<string> lines, IReadOnlyList<string> referenceHeaders, bool paired = false, bool strandSpecific = false, bool emulatePackagedMappingOverlap = false, bool emulatePackagedFixedBuffers = false)
    {
        ArgumentNullException.ThrowIfNull(lines);
        ArgumentNullException.ThrowIfNull(referenceHeaders);
        var reader = new Reader(referenceHeaders, paired, strandSpecific, emulatePackagedMappingOverlap);
        foreach (string raw in lines)
        {
            if (!emulatePackagedFixedBuffers)
            {
                ReadSamPiece(reader, raw, false);
                continue;
            }

            // fgets keeps the line end: the pieces of "raw\n", each of at most FixedBufferSize - 1 characters
            string text = raw + "\n";
            for (int start = 0; start < text.Length; start += FixedBufferSize - 1)
                ReadSamPiece(reader, text.Substring(start, Math.Min(FixedBufferSize - 1, text.Length - start)), true);
        }

        return reader.Finish();
    }

    private static void ReadSamPiece(Reader reader, string raw, bool emulate)
    {
        if (raw.StartsWith('@'))
            return;
        // fgets keeps the line end, strtok collapses adjacent tabs
        var t = (emulate ? raw : raw + "\n").Split('\t', StringSplitOptions.RemoveEmptyEntries);
        if (t.Length < 4)
        {
            if (emulate)
                throw new InvalidOperationException("The packaged velveth dies with a segmentation fault here: readSAMFile's fgets(line, 5000) split a record line of 4999 or more characters, and the next piece has no 4th tab-separated field (sscanf of a null pointer).");
            throw new FormatException("A SAM record needs at least the first four columns.");
        }

        if (t.Length < 10)
            return;   // "ignoring SAM record with too few fields"
        string seq = t[9];
        if (seq == "*")
            return;   // "ignoring SAM record with omitted SEQ field"
        int flag = ParseCInteger(t[1]);
        long pos;
        try
        {
            pos = ParseCInteger(t[3]);
        }
        catch (Exception e) when (emulate && e is FormatException or OverflowException)
        {
            throw new InvalidOperationException("The packaged velveth reads an uninitialised position: a piece of a split SAM line has a non-numeric 4th field.", e);
        }

        reader.Record(t[0], flag, t[2], pos, t[5], seq);
    }

    /// <summary>The <c>strtol(…, 0)</c> / <c>%lli</c> reading of a number: decimal, 0x hexadecimal or leading-0 octal.</summary>
    private static int ParseCInteger(string s)
    {
        s = s.Trim();
        bool negative = s.StartsWith('-');
        if (negative || s.StartsWith('+'))
            s = s[1..];
        long v;
        if (s.StartsWith("0x", StringComparison.OrdinalIgnoreCase))
            v = Convert.ToInt64(s[2..], 16);
        else if (s.Length > 1 && s[0] == '0')
            v = Convert.ToInt64(s, 8);
        else
            v = long.Parse(s);
        return checked((int)(negative ? -v : v));
    }

    /// <summary>
    /// <c>readBAMFile</c>: <paramref name="bam"/> is the (BGZF compressed) BAM stream. <paramref name="emulatePackagedFixedBuffers"/> (F1482, opt-in, default false = no limit): the record buffer grows, but <c>previous_seq[5000]</c> and
    /// <c>cigar[5000]</c> do not; a read of 5000 or more bases or a CIGAR text of 5000 or more characters makes the fortified <c>strcpy</c> / <c>strcat</c> of the real <c>velveth</c> abort ("buffer overflow detected", SIGABRT); true throws <see cref="InvalidOperationException"/>.
    /// </summary>
    public static VelvetAlignmentReads ReadBam(Stream bam, IReadOnlyList<string> referenceHeaders, bool paired = false, bool strandSpecific = false, bool emulatePackagedMappingOverlap = false, bool emulatePackagedFixedBuffers = false)
    {
        ArgumentNullException.ThrowIfNull(bam);
        ArgumentNullException.ThrowIfNull(referenceHeaders);
        var reader = new Reader(referenceHeaders, paired, strandSpecific, emulatePackagedMappingOverlap);
        using var gz = new GZipStream(bam, CompressionMode.Decompress, leaveOpen: true);
        var b4 = new byte[4];
        void Fill(byte[] buffer, int count)
        {
            int got = 0;
            while (got < count)
            {
                int n = gz.Read(buffer, got, count - got);
                if (n <= 0)
                    throw new FormatException("BAM stream truncated.");
                got += n;
            }
        }

        Fill(b4, 4);
        if (b4[0] != 'B' || b4[1] != 'A' || b4[2] != 'M' || b4[3] != 1)
            throw new FormatException("Not a BAM stream.");
        Fill(b4, 4);
        int textLength = BitConverter.ToInt32(b4);
        Fill(new byte[textLength], textLength);
        Fill(b4, 4);
        int refCount = BitConverter.ToInt32(b4);
        var refNames = new string[refCount];
        for (int i = 0; i < refCount; i++)
        {
            Fill(b4, 4);
            int nameLength = BitConverter.ToInt32(b4);
            var name = new byte[nameLength + 4];
            Fill(name, nameLength + 4);
            refNames[i] = Encoding.ASCII.GetString(name, 0, Array.IndexOf(name, (byte)0, 0, nameLength) is var z and >= 0 ? z : nameLength);
        }

        const string ops = "MIDNSHP=X", bases = "=ACMGRSVTWYHKDBN";
        while (true)
        {
            int first = gz.ReadByte();
            if (first < 0)
                break;
            b4[0] = (byte)first;
            var rest = new byte[3];
            Fill(rest, 3);
            Array.Copy(rest, 0, b4, 1, 3);
            int blockSize = BitConverter.ToInt32(b4);
            var buffer = new byte[4 + blockSize];
            var block = new byte[blockSize];
            Fill(block, blockSize);
            Array.Copy(block, 0, buffer, 4, blockSize);
            int readLength = BitConverter.ToInt32(buffer, 20);
            if (readLength == 0)
                continue;   // "ignoring BAM record with omitted SEQ field"
            int readNameLength = buffer[12];
            int flagNc = BitConverter.ToInt32(buffer, 16);
            int flag = flagNc >> 16;
            int cigarLength = flagNc & 0xffff;
            string qname = Encoding.ASCII.GetString(buffer, 36, Math.Max(0, Array.IndexOf(buffer, (byte)0, 36, readNameLength) - 36));
            int rawCigar = 36 + readNameLength;
            var cigar = new StringBuilder();
            for (int i = 0; i < cigarLength; i++)
            {
                uint packed = BitConverter.ToUInt32(buffer, rawCigar + 4 * i);
                if ((packed & 0xf) >= ops.Length)
                    throw new FormatException("Unknown BAM CIGAR operation.");
                cigar.Append(packed >> 4).Append(ops[(int)(packed & 0xf)]);
                if (emulatePackagedFixedBuffers && cigar.Length >= FixedBufferSize)
                    throw new InvalidOperationException("The packaged velveth aborts here (buffer overflow detected): the CIGAR text of a BAM record does not fit readBAMFile's cigar[5000].");
            }

            if (emulatePackagedFixedBuffers && readLength >= FixedBufferSize)
                throw new InvalidOperationException("The packaged velveth aborts here (buffer overflow detected): a BAM read of 5000 or more bases does not fit readBAMFile's previous_seq[5000].");

            int rawSeq = rawCigar + 4 * cigarLength;
            var seq = new StringBuilder(readLength);
            for (int i = 0; i < readLength; i++)
            {
                byte packed = buffer[rawSeq + i / 2];
                seq.Append(bases[(i & 1) == 0 ? packed >> 4 : packed & 0xf]);
            }

            int rId = BitConverter.ToInt32(buffer, 4);
            long pos = (long)BitConverter.ToInt32(buffer, 8) + 1;   // BAM coordinates are 0-based
            string rname = (flag & 0x4) == 0 && rId >= 0 && rId < refCount ? refNames[rId] : "";
            reader.Record(qname, flag, rname, pos, cigar.ToString(), seq.ToString());
        }

        return reader.Finish();
    }
}
