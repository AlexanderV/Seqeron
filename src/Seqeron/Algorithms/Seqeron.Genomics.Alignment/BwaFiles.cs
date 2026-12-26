using Seqeron.Genomics.IO;

namespace Seqeron.Genomics.Alignment;

/// <summary>Which reads of a BAM file <c>bwa aln -b</c> takes (<c>-0</c> single-end, <c>-1</c> first, <c>-2</c> second read of a pair).</summary>
[Flags]
public enum BwaBamReads
{
    /// <summary><c>-b</c> alone: all reads.</summary>
    None = 0,

    /// <summary><c>-1</c></summary>
    First = 1,

    /// <summary><c>-2</c></summary>
    Second = 2,

    /// <summary><c>-0</c></summary>
    Single = 4,
}

// The file inputs of the bwa programs, through the canonical readers of Seqeron.Genomics.IO.
public sealed partial class BwaMemIndex
{
    /// <summary><c>bwa index</c> of a FASTA file (plain or gzip): the names are the first word of each title, the rest is kept as the comment.</summary>
    /// <param name="path">The FASTA file.</param>
    /// <param name="altContigs">Names of the ALT contigs, see <see cref="ParseAltFile"/>.</param>
    public static BwaMemIndex FromFasta(string path, IEnumerable<string>? altContigs = null)
    {
        ArgumentException.ThrowIfNullOrEmpty(path);
        var records = FastaParser.ParseFile(path, BwaFastaOptions).ToList();
        if (records.Count == 0) throw new InvalidDataException($"{path}: no FASTA record.");
        return new BwaMemIndex(records.Select(r => r.Id).ToList(), records.Select(r => r.Sequence).ToList(), records.Select(r => r.Description).ToList(), altContigs);
    }

    private static readonly FastaReadOptions BwaFastaOptions = new() { Alphabet = SequenceAlphabet.Any, PreserveCase = true };

    /// <summary>
    /// The reads of a FASTA or FASTQ file (plain or gzip, chosen by its first character), in file order, for <see cref="AlignAln"/>, <see cref="AlignSingleEnd"/>,
    /// <see cref="AlignPairedEnd"/> or <see cref="AlignBwaSw"/>. FASTQ records follow the strict Sanger definition of <see cref="FastqParser"/>.
    /// </summary>
    /// <exception cref="FormatException">A malformed record.</exception>
    /// <exception cref="InvalidDataException">The file is neither FASTA nor FASTQ.</exception>
    public static IReadOnlyList<BwaMemRead> ReadReads(string path)
    {
        ArgumentException.ThrowIfNullOrEmpty(path);
        int first;
        using (var reader = CompressedTextInput.OpenText(path))
        {
            do first = reader.Read();
            while (first >= 0 && char.IsWhiteSpace((char)first));
        }

        static string? Comment(string? text) => string.IsNullOrEmpty(text) ? null : text;
        return first switch
        {
            < 0 => [],
            '>' => FastaParser.ParseFile(path, BwaFastaOptions).Select(r => new BwaMemRead(r.Id, r.Sequence, null, Comment(r.Description))).ToList(),
            '@' => FastqParser.ParseFile(path, QualityEncoding.Phred33).Select(r => new BwaMemRead(r.Id, r.Sequence, r.QualityString, Comment(r.Description))).ToList(),
            _ => throw new InvalidDataException($"{path}: not a FASTA or FASTQ file."),
        };
    }

    /// <summary>The reads of a BAM file as <c>bwa aln -b</c> reads them (<c>bwa_read_bam</c>): reverse-strand records are turned back to the read orientation.</summary>
    /// <param name="path">The BAM file.</param>
    /// <param name="which"><c>-0</c>, <c>-1</c>, <c>-2</c>.</param>
    /// <exception cref="InvalidDataException">The file is not a BAM file, or is truncated.</exception>
    public static IReadOnlyList<BwaMemRead> ReadBamReads(string path, BwaBamReads which = BwaBamReads.None)
    {
        ArgumentException.ThrowIfNullOrEmpty(path);
        using var stream = new BinaryReader(CompressedTextInput.OpenDetected(path));
        byte[] Exact(int count)
        {
            var bytes = count >= 0 ? stream.ReadBytes(count) : null;
            return bytes != null && bytes.Length == count ? bytes : throw new InvalidDataException($"{path}: truncated BAM file.");
        }

        int Int() => BitConverter.ToInt32(Exact(4));
        if (!Exact(4).AsSpan().SequenceEqual("BAM\u0001"u8)) throw new InvalidDataException($"{path}: not a BAM file.");
        Exact(Int());
        for (int n = Int(); n > 0; n--)
        {
            Exact(Int());
            Int();
        }

        if (which == BwaBamReads.None) which = BwaBamReads.First | BwaBamReads.Second | BwaBamReads.Single;
        var reads = new List<BwaMemRead>();
        while (true)
        {
            var size = stream.ReadBytes(4);
            if (size.Length == 0) return reads;
            if (size.Length != 4) throw new InvalidDataException($"{path}: truncated BAM file.");
            var block = Exact(BitConverter.ToInt32(size));
            if (block.Length < 32) throw new InvalidDataException($"{path}: malformed BAM record.");
            int nameLength = block[8], cigarLength = BitConverter.ToUInt16(block, 12), flag = BitConverter.ToUInt16(block, 14), length = BitConverter.ToInt32(block, 16);
            bool read1 = (flag & 0x40) != 0, read2 = (flag & 0x80) != 0;
            if (!((which.HasFlag(BwaBamReads.First) && read1) || (which.HasFlag(BwaBamReads.Second) && read2) || (which.HasFlag(BwaBamReads.Single) && !read1 && !read2)))
                continue;
            int at = 32 + nameLength + 4 * cigarLength;
            if (nameLength < 1 || length < 0 || at + (length + 1L) / 2 + length > block.Length) throw new InvalidDataException($"{path}: malformed BAM record.");
            var bases = new char[length];
            var quality = new char[length];
            int qualityAt = at + (length + 1) / 2;
            for (int i = 0; i < length; i++)
            {
                int code = block[at + i / 2] >> ((~i & 1) * 4) & 15;
                bases[i] = code switch { 1 => 'A', 2 => 'C', 4 => 'G', 8 => 'T', _ => 'N' };
                quality[i] = (char)Math.Min(block[qualityAt + i] + 33, 126);
            }

            if ((flag & 0x10) != 0)
            {
                Array.Reverse(bases);
                Array.Reverse(quality);
                for (int i = 0; i < length; i++) bases[i] = bases[i] switch { 'A' => 'T', 'C' => 'G', 'G' => 'C', 'T' => 'A', _ => 'N' };
            }

            reads.Add(new BwaMemRead(System.Text.Encoding.UTF8.GetString(block, 32, nameLength - 1), new string(bases), new string(quality)));
        }
    }
}
