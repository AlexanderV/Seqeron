// Port of parasail 2.6.2 src/parser.c parasail_sequences_from_file (kseq over zlib's gzread, contrib/kseq.h) and of the statistics of parasail/stats.h (BSD-style licence, THIRD-PARTY-NOTICES.md).
using System.Text;

namespace Seqeron.Genomics.Alignment;

/// <summary>
/// What <c>parasail_sequences_from_file</c> reports about the records of a sequence file (the members of <c>parasail_sequences_t</c>): the records of the FASTA / FASTQ file as <c>kseq</c> reads them (gzip included).
/// </summary>
/// <param name="Count">The number of records.</param>
/// <param name="Characters">The residues of all records.</param>
/// <param name="Shortest">The length of the shortest record (0 without records).</param>
/// <param name="Longest">The length of the longest record (0 without records).</param>
/// <param name="Mean">The mean record length, a <c>float</c> as in parasail.</param>
/// <param name="StandardDeviation">The sample standard deviation of the lengths (divisor <c>n - 1</c>), a <c>float</c>; not a number for one record, 0 without records.</param>
public sealed record ParasailSequenceStatistics(long Count, long Characters, long Shortest, long Longest, float Mean, float StandardDeviation)
{
    /// <summary>The statistics of a sequence file given as text.</summary>
    public static ParasailSequenceStatistics FromSequenceText(string content, CancellationToken cancellationToken = default)
    {
        ArgumentNullException.ThrowIfNull(content);
        return FromSequenceFile(Encoding.UTF8.GetBytes(content), cancellationToken);
    }

    /// <summary>The statistics of a sequence file given as bytes (plain or gzip-compressed).</summary>
    public static ParasailSequenceStatistics FromSequenceFile(byte[] content, CancellationToken cancellationToken = default)
    {
        ArgumentNullException.ThrowIfNull(content);
        long count = 0, characters = 0;
        double mean = 0, m2 = 0, shortest = 0, longest = 0;
        foreach (var record in ParasailSequenceFile.Read(content, cancellationToken))
        {
            // parasail's stats_sample_value (Welford)
            double x = record.Residues?.Length ?? 0;
            shortest = count == 0 ? x : Math.Min(shortest, x);
            longest = count == 0 ? x : Math.Max(longest, x);
            count++;
            double delta = x - mean;
            mean += delta / count;
            m2 += delta * (x - mean);
            characters += record.Residues?.Length ?? 0;
        }

        // stats_variance divides by (unsigned long)(n - 1): without records that is ULONG_MAX
        double variance = count == 0 ? 0 : m2 / (count - 1);
        return new ParasailSequenceStatistics(count, characters, (long)shortest, (long)longest, (float)mean, (float)Math.Sqrt(variance));
    }
}

/// <summary>The reader of parasail's programs: <c>gzopen</c> / <c>gzread</c> and <c>kseq</c> over the bytes of a file.</summary>
internal static class ParasailSequenceFile
{
    /// <summary>What <c>parasail_sequences_from_file</c> prints when the file cannot be opened.</summary>
    internal const string OpenFailure = "gzopen: No such file or directory\nparasail_sequences_from_file: failed\n";

    /// <summary>One record; a null member is an empty one.</summary>
    internal readonly record struct Record(string? Name, string? Residues, string? Quality);

    // parasail's strdup_rpl: the copy holds the C string (up to the first NUL) while the length stays kseq's; what the program reads behind the NUL is not defined, the port reads zeros there
    private static string Copy(string text)
    {
        int nul = text.IndexOf('\0', StringComparison.Ordinal);
        return nul < 0 ? text : text[..nul].PadRight(text.Length, '\0');
    }

    /// <summary>The records of the bytes of a file, one character per byte.</summary>
    internal static List<Record> Read(byte[] bytes, CancellationToken cancellationToken)
    {
        byte[] data = ParasailGzread.ReadAll(bytes, cancellationToken, out bool failed);
        var ks = new Minimap2Program.KSeq(Encoding.Latin1.GetString(data));
        var records = new List<Record>();
        while (ks.Read() >= 0)
        {
            cancellationToken.ThrowIfCancellationRequested();
            // a stream error inside a name or a quality ends kseq_read with that error (klib's kseq.h); at a plain end of the file the record is returned
            if (failed && ks.CutShort)
                break;
            records.Add(new Record(ks.Name.Length > 0 ? ks.Name : null, ks.Seq.Length > 0 ? Copy(ks.Seq) : null, ks.Qual.Length > 0 ? Copy(ks.Qual) : null));
        }

        return records;
    }
}
