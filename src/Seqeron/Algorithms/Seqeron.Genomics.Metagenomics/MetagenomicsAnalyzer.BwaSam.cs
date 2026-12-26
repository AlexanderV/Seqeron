using System.Buffers;
using System.Text;
using Seqeron.Genomics.Alignment;

namespace Seqeron.Genomics.Metagenomics;

// `rgi bwt -a bwa`: the aligner step of RGI 6.0.8 (arpcard/rgi c3b6446, app/BWT.py) over the canonical BWA 0.7.17 port
// (BwaMemIndex, Seqeron.Genomics.Alignment):
//   paired      bwa mem -t {threads} {index} {read_one} {read_two}
//   unpaired    bwa mem -M -t {threads} {index} {read_one}
public static partial class MetagenomicsAnalyzer
{
    // bwa mem's chunk_size (mem_opt_init): a batch holds chunk_size * n_threads bases.
    private const long BwaBasesPerThread = 10_000_000;

    // C isspace(), where kseq ends a sequence name.
    private static readonly SearchValues<char> BwaNameEnd = SearchValues.Create(" \t\n\v\f\r");

    /// <summary>
    /// Runs BWA-MEM 0.7.17 on reads against a database of gene sequences with the command lines <c>rgi bwt -a bwa</c> uses
    /// (<c>bwa mem</c> with two read files, <c>bwa mem -M</c> with one) and returns the SAM text for
    /// <see cref="RgiBwtReport"/>.
    /// </summary>
    /// <param name="database">The reference (FASTA header, sequence). As in <c>bwa index</c>, the sequence name is the header
    /// up to the first white space.</param>
    /// <param name="reads">The reads; with <paramref name="mates"/> the first reads of the pairs, else unpaired reads
    /// (unlike the KMA run, an interleaved file is not treated as pairs: <c>rgi</c> passes it to <c>bwa</c> as single reads).
    /// <see cref="KmaRead.Name"/> is cut at the first white space and a trailing <c>/digit</c> is removed; without a name
    /// the read (both reads of a pair) is "read&lt;n&gt;", n from 1.</param>
    /// <param name="mates">The second reads of the pairs, in the same order. As in <c>bwa</c>, reads without a partner at
    /// the end of the longer file are ignored.</param>
    /// <param name="threads">The <c>--threads</c> of <c>rgi bwt</c> (RGI's default is the number of processors). <c>bwa</c>
    /// reads 10,000,000 bases per thread at a time and estimates the insert-size distribution of pairs per such batch.</param>
    /// <returns>The SAM stream: <c>@SQ</c> lines, the <c>@PG</c> line (without the command line) and the records.</returns>
    /// <exception cref="ArgumentNullException">If <paramref name="database"/> or <paramref name="reads"/> is null.</exception>
    /// <exception cref="ArgumentException">No reference sequence or an empty one, or the two names of a pair differ.</exception>
    /// <exception cref="ArgumentOutOfRangeException">If <paramref name="threads"/> is below 1.</exception>
    public static string BwaMapReadsToSam(
        IEnumerable<(string Name, string Sequence)> database,
        IEnumerable<KmaRead> reads,
        IEnumerable<KmaRead>? mates = null,
        int threads = 1)
    {
        ArgumentNullException.ThrowIfNull(database);
        ArgumentNullException.ThrowIfNull(reads);
        ArgumentOutOfRangeException.ThrowIfLessThan(threads, 1);

        var references = database.ToList();
        var index = new BwaMemIndex(
            references.Select(r => FirstWord(r.Name)).ToList(), references.Select(r => r.Sequence).ToList());
        var first = reads.ToList();
        var second = mates?.ToList();
        var samOptions = new BwaMemSamOptions
        {
            MarkSplitAsSecondary = second is null,
            BatchBases = BwaBasesPerThread * threads,
        };

        var sam = new StringBuilder();
        foreach (string line in index.SamHeader(samOptions))
            sam.Append(line).Append('\n');
        sam.Append("@PG\tID:bwa\tPN:bwa\tVN:0.7.17-r1188\n");

        if (second is null)
        {
            var input = first.Select((r, i) => BwaRead(r, i)).ToList();
            foreach (var records in index.AlignSingleEnd(input, samOptions: samOptions))
                Append(records);
        }
        else
        {
            var input = Enumerable.Range(0, Math.Min(first.Count, second.Count))
                .Select(i => (BwaRead(first[i], i), BwaRead(second[i], i))).ToList();
            foreach (var pair in index.AlignPairedEnd(input, samOptions: samOptions).Pairs)
            {
                Append(pair.First);
                Append(pair.Second);
            }
        }

        return sam.ToString();

        void Append(IReadOnlyList<BwaMemSamRecord> records)
        {
            foreach (var record in records)
                sam.Append(record.ToSamLine()).Append('\n');
        }

        static BwaMemRead BwaRead(KmaRead read, int i)
        {
            ArgumentNullException.ThrowIfNull(read);
            return new BwaMemRead(read.Name is { } name ? FirstWord(name) : $"read{i + 1}", read.Sequence, read.Qualities);
        }

        // kseq: the name ends at the first isspace() character.
        static string FirstWord(string header)
        {
            ArgumentNullException.ThrowIfNull(header);
            int end = header.AsSpan().IndexOfAny(BwaNameEnd);
            return end < 0 ? header : header[..end];
        }
    }
}
