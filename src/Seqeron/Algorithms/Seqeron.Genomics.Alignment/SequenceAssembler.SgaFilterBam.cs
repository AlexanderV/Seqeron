using System.Buffers.Binary;
using System.Globalization;
using System.Text;
using Seqeron.Genomics.IO;

namespace Seqeron.Genomics.Alignment;

/// <summary>Switches of <c>sga filterBAM</c> with the defaults of SGA 0.10.15.</summary>
/// <remarks><c>-c</c> is not modelled: the program's FR-orientation filter is always on and the switch only swallows an argument.</remarks>
public sealed record SgaFilterBamOptions
{
    /// <summary><c>-a</c>: text of the ASQG contig graph; null = no graph filter. With a graph only the pairs that the program finds "short" are kept.</summary>
    public string? Asqg { get; init; }

    /// <summary><c>-d</c> (700): a pair is short when a fragment through the graph (or |insert size| on one contig) is shorter than this.</summary>
    public int MaxDistance { get; init; } = 700;

    /// <summary><c>-e</c> (1): a pair is dropped when NM / read length of a read is larger. NM is read only from the BAM types <c>c s i A</c>,
    /// so it never counts in a BAM written by samtools (unsigned types).</summary>
    public double MaxErrorRate { get; init; } = 1.0;

    /// <summary><c>-q</c> (10): smallest mapping quality of both reads.</summary>
    public int MinQuality { get; init; } = 10;

    /// <summary><c>-p</c>: the reads of the FM-index for the depth filter.</summary>
    public IReadOnlyList<string>? IndexReads { get; init; }

    /// <summary><c>-x</c> (off): with <see cref="IndexReads"/>, a pair on two contigs is dropped when a 31-mer of its first read occurs more often.</summary>
    public int MaxKmerDepth { get; init; } = -1;
}

/// <summary>Result of <see cref="SequenceAssembler.SgaFilterBam(byte[], SgaFilterBamOptions?, CancellationToken)"/>: the output BAM and the counters the program prints.</summary>
/// <param name="Bam">The filtered BAM file.</param>
/// <param name="TotalPairs">"Total pairs": the program counts the failing last read too, so this is the number of pairs + 1.</param>
/// <param name="PairsWritten">Pairs written.</param>
/// <param name="Unmapped">Dropped because a read is unmapped.</param>
/// <param name="ByDistance">"Filtered by distance": with a graph, every mapped pair.</param>
/// <param name="ByErrorRate">Dropped for the error rate.</param>
/// <param name="ByQuality">Dropped for the mapping quality.</param>
/// <param name="ByDepth">Dropped for the k-mer depth.</param>
/// <param name="ByOrientation">Dropped as forward-reverse pairs on one contig.</param>
/// <param name="CloseToEnd">Dropped as pairs on two contigs with a read within 500 bases of an end.</param>
public sealed record SgaFilterBamResult(
    byte[] Bam, int TotalPairs, int PairsWritten, int Unmapped, int ByDistance, int ByErrorRate, int ByQuality, int ByDepth, int ByOrientation, int CloseToEnd)
{
    /// <summary>The counter lines of the program's standard output.</summary>
    public string Report => string.Create(CultureInfo.InvariantCulture,
        $"Total pairs: {TotalPairs}\nTotal pairs output: {PairsWritten}\nTotal filtered because one pair is unmapped: {Unmapped}\n"
        + $"Total filtered by distance: {ByDistance}\nTotal filtered by error rate: {ByErrorRate}\nTotal filtered by quality: {ByQuality}\n"
        + $"Total filtered by depth: {ByDepth}\nTotal filtered by FR orientation: {ByOrientation}\nTotal filtered by alignment too close to contig end: {CloseToEnd}\n");
}

public static partial class SequenceAssembler
{
    #region sga filterBAM (SGA/filterBAM.cpp over BamTools 2.5.2)

    private const int SgaFilterKmerSize = 31;          // opt::kmerSize
    private const int SgaFilterMinDistanceToEnd = 500; // opt::minDistanceToEnd

    /// <summary>
    /// <c>sga filterBAM</c> (SGA 0.10.15): removes mate-pair alignments that would give wrong scaffold links. Reads are taken in pairs of consecutive
    /// primary records. A pair is dropped when a read is unmapped, its error rate or mapping quality fails, a 31-mer is too deep (pairs on two contigs),
    /// it looks forward-reverse on one contig, or a read lies within 500 bases of a contig end (pairs on two contigs); with a contig graph only the
    /// pairs connected by a fragment shorter than <see cref="SgaFilterBamOptions.MaxDistance"/> remain. The records are written as BamTools writes them
    /// (bin recomputed) under a header re-serialised in BamTools' tag order.
    /// </summary>
    /// <param name="bam">The BAM file (mates adjacent).</param>
    /// <param name="options">Switches (null = program defaults).</param>
    /// <param name="cancellationToken">Cancels between pairs.</param>
    /// <exception cref="InvalidDataException">Not a BAM file or a malformed record or header.</exception>
    /// <exception cref="InvalidOperationException">Where the program aborts: the two records of a pair have different names, a containment edge in the
    /// graph, a contig without vertex, a mapped read without reference.</exception>
    /// <exception cref="FormatException">A malformed ASQG record.</exception>
    public static SgaFilterBamResult SgaFilterBam(byte[] bam, SgaFilterBamOptions? options = null, CancellationToken cancellationToken = default)
    {
        ArgumentNullException.ThrowIfNull(bam);
        var opt = options ?? new SgaFilterBamOptions();
        var graph = opt.Asqg is null ? null : SgaLoadFilterGraph(opt.Asqg);
        var index = opt.IndexReads is null || opt.MaxKmerDepth <= 0 ? null : new ReadFmIndex(opt.IndexReads);
        var file = BamReader.ReadRaw(new MemoryStream(bam, writable: false));
        var header = SgaBamToolsHeader(file.HeaderText);

        var output = new List<byte[]>();
        int total = 0, wrote = 0, unmapped = 0, byDistance = 0, byErrorRate = 0, byQuality = 0, byDepth = 0, byOrientation = 0, closeToEnd = 0;
        int next = 0;

        // The next primary (not 0x100) record, or null at the end of the file.
        SgaBamRead? Read()
        {
            while (next < file.Records.Count)
            {
                var read = SgaBamRead.Parse(file.Records[next++]);
                if ((read.Flag & 0x100) == 0)
                    return read;
            }

            return null;
        }

        while (true)
        {
            total++;
            cancellationToken.ThrowIfCancellationRequested();
            if (Read() is not { } first || Read() is not { } second)
                break;
            if ((first.Flag & SamUnmapped) != 0 || (second.Flag & SamUnmapped) != 0)
            {
                unmapped++;
                continue;
            }

            if (first.Name != second.Name)
                throw new InvalidOperationException($"sga filterBAM: assertion record1.Name == record2.Name failed: {first.Name} {second.Name}.");

            bool passed = true;
            if (first.ErrorRate() > opt.MaxErrorRate || second.ErrorRate() > opt.MaxErrorRate)
            {
                passed = false;
                byErrorRate++;
            }

            if (first.MapQuality < opt.MinQuality || second.MapQuality < opt.MinQuality)
            {
                passed = false;
                byQuality++;
            }

            // the program looks at the first read twice
            if (passed && index != null && first.RefId != second.RefId && SgaMaxKmerDepth(index, first.Bases()) > opt.MaxKmerDepth)
            {
                passed = false;
                byDepth++;
            }

            if (first.RefId == second.RefId)
            {
                var (upstream, downstream) = first.Position < second.Position ? (first, second) : (second, first);
                if (!upstream.IsReverse && downstream.IsReverse)
                {
                    byOrientation++;
                    passed = false;
                }
            }

            if (passed && first.RefId != second.RefId)
            {
                int Distance(SgaBamRead r) => Math.Min(r.Position, Reference(r).Length - r.EndPosition);
                int d1 = Distance(first), d2 = Distance(second);
                if (d1 < SgaFilterMinDistanceToEnd || d2 < SgaFilterMinDistanceToEnd)
                {
                    passed = false;
                    closeToEnd++;
                }
            }

            if (graph != null)
            {
                passed = passed && graph.IsShortInsertPair(Reference(first).Name, Reference(second).Name, first, second, opt.MaxDistance);
                byDistance++;
            }

            if (passed)
            {
                output.Add(first.Encode());
                output.Add(second.Encode());
                wrote++;
            }
        }

        var stream = new MemoryStream();
        BamWriter.WriteRaw(stream, header, file.References, output);
        return new SgaFilterBamResult(stream.ToArray(), total, wrote, unmapped, byDistance, byErrorRate, byQuality, byDepth, byOrientation, closeToEnd);

        BamReference Reference(SgaBamRead r) => (uint)r.RefId < (uint)file.References.Count
            ? file.References[r.RefId]
            : throw new InvalidOperationException($"sga filterBAM: the mapped read '{r.Name}' has no reference.");
    }

    /// <summary><c>getMaxKmerDepth</c>.</summary>
    private static int SgaMaxKmerDepth(ReadFmIndex index, string bases)
    {
        if (bases.AsSpan().ContainsAnyExcept("ACGT"))
            return 0;
        int max = 0;
        for (int i = 0; i + SgaFilterKmerSize <= bases.Length; i++)
            max = Math.Max(max, index.CountOccurrencesBothStrands(bases.Substring(i, SgaFilterKmerSize)));
        return max;
    }

    /// <summary><c>SGUtil::loadASQG(file, 0, false)</c>: containment edges are refused, the edge limit is off.</summary>
    private static SgaGraph SgaLoadFilterGraph(string asqg)
    {
        var file = ParseAsqg(asqg);
        var graph = new SgaGraph(file.Options with { MaxEdges = int.MaxValue });
        foreach (var vertex in file.Vertices)
            graph.AddVertex(vertex);
        foreach (var o in file.Overlaps)
        {
            var overlap = new SgaOverlap(o.Id1, o.Id2, new SgaMatch(
                new SgaCoord(o.Start1, o.End1, o.Length1), new SgaCoord(o.Start2, o.End2, o.Length2), o.IsReverse, o.NumDiffs));
            // the assertion of createEdgesFromOverlap precedes the lookup of the vertices
            if (overlap.Match.IsContainment)
                throw new InvalidOperationException("sga filterBAM: assertion allowContained || !isContainment failed (containment edge in the graph).");
            graph.CreateEdgesFromOverlap(overlap, false, int.MaxValue);
        }

        graph.SuperRepeatVisitor();
        graph.DuplicateVisitor();
        return graph;
    }

    private sealed partial class SgaGraph
    {
        /// <summary><c>filterByGraph</c>: true when the two reads can lie on a fragment shorter than <paramref name="maxDistance"/>.</summary>
        public bool IsShortInsertPair(string contigX, string contigY, SgaBamRead first, SgaBamRead second, int maxDistance)
        {
            var x = Get(contigX);
            var y = Get(contigY);
            if (x is null || y is null)
                throw new InvalidOperationException($"sga filterBAM: assertion pX != NULL && pY != NULL failed ({contigX}, {contigY}).");
            if (ReferenceEquals(x, y))
                return Math.Abs((long)first.InsertSize) < maxDistance;

            bool antisenseX = first.IsReverse, antisenseY = second.IsReverse;
            int fromX = antisenseX ? first.EndPosition : first.Position;
            int toY = antisenseY ? second.EndPosition : second.Position;
            int covered = antisenseX ? fromX : x.Seq.Length - fromX;

            var tree = new SgaSearchTree<SgaVertex, SgaEdge>(x, y, antisenseX, maxDistance - covered, 10000,
                (v, dir) => v.GetEdges(dir), e => e.End, e => !e.Twin.Antisense, e => e.SeqLen);
            bool stepping;
            do
                stepping = tree.StepOnce();
            while (stepping);
            if (tree.Aborted)
                return false;
            foreach (var walk in tree.WalksToGoal())
                if (FragmentLength(x, y, walk, fromX, toY, antisenseX, antisenseY) < maxDistance)
                    return true;
            return false;
        }

        /// <summary>The length of <c>SGWalk::getFragmentString</c> (0 where it returns the empty string).</summary>
        private static int FragmentLength(SgaVertex x, SgaVertex y, List<SgaEdge> walk, int fromX, int toY, bool antisenseX, bool antisenseY)
        {
            var onX = antisenseX
                ? new SgaCoord { SeqLen = x.Seq.Length, Start = 0, End = fromX }
                : new SgaCoord { SeqLen = x.Seq.Length, Start = fromX, End = x.Seq.Length - 1 };
            if (!onX.IsValid)
                return 0;
            int length = onX.Length;
            for (int i = 0; i + 1 < walk.Count; i++)
                length += walk[i].SeqLen;

            var unmatched = walk[^1].Twin.MatchCoord.Complement();
            if (antisenseY)
                unmatched.End = toY;
            else
                unmatched.Start = toY;
            return unmatched.IsValid ? length + Math.Min(unmatched.Length, Math.Max(0, y.Seq.Length - unmatched.Start)) : 0;
        }
    }

    /// <summary>A BAM record as <c>BamTools::BamReader::GetNextAlignment</c> holds it.</summary>
    private sealed class SgaBamRead
    {
        private const string BaseCodes = "=ACMGRSVTWYHKDBN";

        public required byte[] Block;
        public int RefId, Position, MapQuality, Flag, MateRefId, MatePosition, InsertSize, Length, EndPosition;
        public required string Name;
        private int _seqAt, _tagsAt, _tagsEnd;
        private uint[] _cigar = [];
        private (int At, int End)? _removedTag; // the CG tag of a long CIGAR

        public bool IsReverse => (Flag & SamReverse) != 0;

        public static SgaBamRead Parse(byte[] block)
        {
            var data = block.AsSpan();
            int nameBytes = block[8], cigarCount = BinaryPrimitives.ReadUInt16LittleEndian(data[12..]);
            int length = BinaryPrimitives.ReadInt32LittleEndian(data[16..]);
            long seqAt = 32L + nameBytes + 4L * cigarCount;
            long tagsAt = seqAt + (length + 1L) / 2 + length;
            if (length < 0 || nameBytes < 1 || tagsAt > block.Length)
                throw new InvalidDataException("Malformed BAM record (fields exceed block_size).");
            int nameEnd = Array.IndexOf(block, (byte)0, 32, nameBytes);
            var read = new SgaBamRead
            {
                Block = block,
                Name = Encoding.Latin1.GetString(block, 32, (nameEnd < 0 ? 32 + nameBytes : nameEnd) - 32),
                RefId = BinaryPrimitives.ReadInt32LittleEndian(data),
                Position = BinaryPrimitives.ReadInt32LittleEndian(data[4..]),
                MapQuality = block[9],
                Flag = BinaryPrimitives.ReadUInt16LittleEndian(data[14..]),
                Length = length,
                MateRefId = BinaryPrimitives.ReadInt32LittleEndian(data[20..]),
                MatePosition = BinaryPrimitives.ReadInt32LittleEndian(data[24..]),
                InsertSize = BinaryPrimitives.ReadInt32LittleEndian(data[28..]),
                _seqAt = (int)seqAt,
                _tagsAt = (int)tagsAt,
                _tagsEnd = block.Length,
            };
            read._cigar = new uint[cigarCount];
            for (int i = 0; i < cigarCount; i++)
            {
                read._cigar[i] = BinaryPrimitives.ReadUInt32LittleEndian(data[(32 + nameBytes + 4 * i)..]);
                if ((read._cigar[i] & 15) > 8)
                    throw new InvalidDataException("Malformed BAM record (CIGAR operation code).");
            }

            read.RestoreLongCigar();
            read.EndPosition = read.Position;
            foreach (uint op in read._cigar)
                if ((op & 15) is 0 or 2 or 3 or 7 or 8) // M D N = X
                    read.EndPosition += (int)(op >> 4);
            return read;
        }

        /// <summary><c>Tag2Cigar</c>: a CIGAR stored as <c>kS...</c> with the operations in a <c>CG:B:I</c> tag.</summary>
        private void RestoreLongCigar()
        {
            if (RefId < 0 || Position < 0 || _cigar.Length == 0 || (_cigar[0] & 15) != 4 || _cigar[0] >> 4 != Length)
                return;
            if (FindTag('C', 'G') is not { } tag || tag.Type != 'B' || Block[tag.Value] != 'I')
                return;
            int count = BinaryPrimitives.ReadInt32LittleEndian(Block.AsSpan(tag.Value + 1));
            if (count == 0)
                return;
            _cigar = new uint[count];
            for (int i = 0; i < count; i++)
                _cigar[i] = BinaryPrimitives.ReadUInt32LittleEndian(Block.AsSpan(tag.Value + 5 + 4 * i));
            _removedTag = (tag.Value - 3, tag.End);
        }

        private static int ElementSize(char type) => type switch { 'c' or 'C' => 1, 's' or 'S' => 2, _ => 4 };

        /// <summary>The first tag of that name: type, offset of its value and offset behind it.</summary>
        private (char Type, int Value, int End)? FindTag(char first, char second)
        {
            int at = _tagsAt;
            while (at + 3 <= _tagsEnd)
            {
                bool wanted = Block[at] == first && Block[at + 1] == second;
                char type = (char)Block[at + 2];
                at += 3;
                long end = type switch
                {
                    'A' or 'c' or 'C' => at + 1,
                    's' or 'S' => at + 2,
                    'i' or 'I' or 'f' => at + 4,
                    'Z' or 'H' => Array.IndexOf(Block, (byte)0, at) is var z && z >= 0 ? z + 1 : long.MaxValue,
                    'B' when at + 5 <= _tagsEnd => at + 5 + (long)BinaryPrimitives.ReadInt32LittleEndian(Block.AsSpan(at + 1)) * ElementSize((char)Block[at]),
                    _ => long.MaxValue,
                };
                if (end > _tagsEnd || end < at)
                    throw new InvalidDataException("Malformed BAM record (auxiliary field).");
                if (wanted)
                    return (type, at, (int)end);
                at = (int)end;
            }

            return null;
        }

        /// <summary><c>getErrorRate</c>: <c>GetTag("NM", int&amp;)</c> accepts the types <c>c s i A</c> and copies their bytes into a zeroed int.</summary>
        public double ErrorRate()
        {
            if (FindTag('N', 'M') is not { } tag)
                return 0;
            int nm = tag.Type switch
            {
                'c' or 'A' => Block[tag.Value],
                's' => BinaryPrimitives.ReadUInt16LittleEndian(Block.AsSpan(tag.Value)),
                'i' => BinaryPrimitives.ReadInt32LittleEndian(Block.AsSpan(tag.Value)),
                _ => 0,
            };
            return tag.Type is 'c' or 'A' or 's' or 'i' ? (double)nm / Length : 0;
        }

        public string Bases()
        {
            var bases = new char[Length];
            for (int i = 0; i < Length; i++)
                bases[i] = BaseCodes[(Block[_seqAt + i / 2] >> ((~i & 1) * 4)) & 15];
            return new string(bases);
        }

        /// <summary><c>BamWriterPrivate::WriteAlignment</c>: the block with the bin recomputed, unused nibble and missing qualities normalised.</summary>
        public byte[] Encode()
        {
            var s = new MemoryStream(Block.Length + 16);
            Span<byte> word = stackalloc byte[4];
            void Write(int value, Span<byte> buffer)
            {
                BinaryPrimitives.WriteInt32LittleEndian(buffer, value);
                s.Write(buffer);
            }

            var name = Encoding.Latin1.GetBytes(Name);
            bool longCigar = _cigar.Length >= 65536;
            Write(RefId, word);
            Write(Position, word);
            Write(unchecked((int)((SgaBamBin(Position, EndPosition) << 16) | ((uint)MapQuality << 8) | (uint)(name.Length + 1))), word);
            Write(unchecked((int)(((uint)Flag << 16) | (uint)(longCigar ? 2 : _cigar.Length))), word);
            Write(Length, word);
            Write(MateRefId, word);
            Write(MatePosition, word);
            Write(InsertSize, word);
            s.Write(name);
            s.WriteByte(0);
            if (longCigar)
            {
                Write((Length << 4) | 4, word);
                Write(((EndPosition - Position) << 4) | 3, word);
            }
            else
            {
                foreach (uint op in _cigar)
                    Write(unchecked((int)op), word);
            }

            if (Length > 0)
            {
                int bytes = (Length + 1) / 2;
                s.Write(Block, _seqAt, bytes - 1);
                s.WriteByte((byte)(Block[_seqAt + bytes - 1] & (Length % 2 == 0 ? 0xFF : 0xF0)));
                var quality = Block.AsSpan(_seqAt + bytes, Length).ToArray();
                // BamTools holds the qualities as text: phred 222 reads as the "missing" mark, and a single '*' (phred 9) is written as missing
                if (quality[0] is 0xFF or 222 || (Length == 1 && quality[0] == '*' - 33))
                    quality.AsSpan().Fill(0xFF);
                s.Write(quality);
            }

            if (_removedTag is { } removed)
            {
                s.Write(Block, _tagsAt, removed.At - _tagsAt);
                s.Write(Block, removed.End, _tagsEnd - removed.End);
            }
            else
            {
                s.Write(Block, _tagsAt, _tagsEnd - _tagsAt);
            }

            if (longCigar)
            {
                s.Write("CGBI"u8);
                Write(_cigar.Length, word);
                foreach (uint op in _cigar)
                    Write(unchecked((int)op), word);
            }

            return s.ToArray();
        }

        /// <summary><c>CalculateMinimumBin</c> (end = start for a record that covers no reference base).</summary>
        private static uint SgaBamBin(int begin, int end)
        {
            --end;
            if (begin >> 14 == end >> 14) return (uint)(4681 + (begin >> 14));
            if (begin >> 17 == end >> 17) return (uint)(585 + (begin >> 17));
            if (begin >> 20 == end >> 20) return (uint)(73 + (begin >> 20));
            if (begin >> 23 == end >> 23) return (uint)(9 + (begin >> 23));
            if (begin >> 26 == end >> 26) return (uint)(1 + (begin >> 26));
            return 0;
        }
    }

    /// <summary>
    /// The header text as <c>BamReader::GetHeaderText</c> returns it (<c>SamFormatParser</c> + <c>SamFormatPrinter</c> of BamTools 2.5.2): lines grouped
    /// HD, SQ, RG, PG, CO with the known tags first in a fixed order, duplicates dropped, other lines and lines shorter than 5 characters lost; a missing
    /// required tag empties the whole header.
    /// </summary>
    /// <exception cref="InvalidDataException">A field shorter than 3 characters (the program dies with <c>std::out_of_range</c>).</exception>
    private static byte[] SgaBamToolsHeader(byte[] text)
    {
        int nul = Array.IndexOf(text, (byte)0);
        string header = Encoding.Latin1.GetString(text, 0, nul < 0 ? text.Length : nul);

        var hd = new SgaHeaderLine();
        var records = new Dictionary<string, List<SgaHeaderLine>> { ["@SQ"] = [], ["@RG"] = [], ["@PG"] = [] };
        var seen = new HashSet<(string, string)>();
        var comments = new List<string>();
        var lines = header.Split('\n');
        // std::getline yields no empty line behind a final '\n'; shorter lines are skipped anyway
        foreach (string line in lines)
        {
            if (line.Length < 5)
                continue;
            string token = line[..3], rest = line[4..];
            if (token == "@CO")
            {
                comments.Add(rest);
                continue;
            }

            if (token != "@HD" && !records.ContainsKey(token))
                continue;
            var record = token == "@HD" ? hd : new SgaHeaderLine();
            var fields = rest.Split('\t');
            int count = fields[^1].Length == 0 ? fields.Length - 1 : fields.Length;
            for (int i = 0; i < count; i++)
            {
                if (fields[i].Length < 3)
                    throw new InvalidDataException($"BAM header field '{fields[i]}' is shorter than 3 characters (BamTools dies with std::out_of_range).");
                record.Set(token, fields[i][..2], fields[i][3..]);
            }

            string[] required = token switch { "@HD" => ["VN"], "@SQ" => ["SN", "LN"], _ => ["ID"] };
            if (!Array.TrueForAll(required, record.Has))
                return [];
            if (token != "@HD" && seen.Add((token, record.Known[required[0]])))
                records[token].Add(record);
        }

        var output = new StringBuilder();
        if (hd.Has("VN"))
            hd.Print(output, "@HD");
        foreach (var (token, list) in records)
            foreach (var record in list)
                record.Print(output, token);
        foreach (string comment in comments)
            output.Append("@CO\t").Append(comment).Append('\n');
        return Encoding.Latin1.GetBytes(output.ToString());
    }

    private sealed class SgaHeaderLine
    {
        private static readonly Dictionary<string, string[]> Order = new()
        {
            ["@HD"] = ["VN", "SO", "GO"],
            ["@SQ"] = ["SN", "LN", "AS", "M5", "SP", "UR"],
            ["@RG"] = ["ID", "CN", "DS", "DT", "FO", "KS", "LB", "PG", "PI", "PL", "PU", "SM"],
            ["@PG"] = ["ID", "PN", "CL", "PP", "VN"],
        };

        public Dictionary<string, string> Known { get; } = new(StringComparer.Ordinal);
        private readonly List<(string Tag, string Value)> _custom = [];

        public void Set(string token, string tag, string value)
        {
            if (Order[token].Contains(tag, StringComparer.Ordinal))
                Known[tag] = value;
            else
                _custom.Add((tag, value));
        }

        public bool Has(string tag) => Known.TryGetValue(tag, out var value) && value.Length > 0;

        public void Print(StringBuilder output, string token)
        {
            output.Append(token);
            foreach (string tag in Order[token])
                if (Has(tag))
                    output.Append('\t').Append(tag).Append(':').Append(Known[tag]);
            foreach (var (tag, value) in _custom)
                output.Append('\t').Append(tag).Append(':').Append(value);
            output.Append('\n');
        }
    }

    #endregion
}
