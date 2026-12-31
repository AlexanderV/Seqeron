using Seqeron.Genomics.IO;

namespace Seqeron.Genomics.Annotation;

// EPIGEN-CHROM-001 (audit R6-A1) — binary BAM input of MACS3 3.1.0 `callpeak -f BAM | BAMPE` (and `hmmratac -f BAMPE`): IO/Parser.py BAMParser (tsize),
// _bam_load_fwtrack and _bam_load_petrack, over the records decoded by SeqeronIO's BamReader.
public static partial class EpigeneticsAnalyzer
{
    private const int BamExcludedFlags = 2820; // 4 unmapped + 256 secondary + 512 QC fail + 2048 supplementary

    // MACS3 _bam_load_fwtrack / _bam_load_petrack: the flag filter shared by both loaders.
    private static bool BamRecordKept(int flag) =>
        (flag & BamExcludedFlags) == 0 && ((flag & 1) == 0 || ((flag & 136) == 0 && (flag & 2) != 0));

    /// <summary>
    /// Single-end reads of a BAM file as <c>macs3 callpeak -f BAM</c> loads them (<c>_bam_load_fwtrack</c>): records with flag 4, 256, 512 or 2048, paired records that are
    /// not properly paired, have an unmapped mate or are the second of the pair, and records of reference <c>*</c> (<c>refID = −1</c>) are dropped; a <c>+</c> read starts
    /// at <c>pos</c>, a <c>-</c> read (flag 16) has its 5' end at <c>pos</c> plus the reference length of its CIGAR (<c>M D N = X</c>). Unlike the SAM text parser,
    /// the reference name is not cut at <c>.fa</c> and a read without sequence is kept.
    /// </summary>
    /// <param name="bam">The BAM bytes (BGZF).</param>
    /// <remarks>
    /// The tag size is that of <c>BAMParser.tsize</c>: the mean <c>l_seq</c> of the first 10 records of the file (kept or not), truncated; a file with fewer than 10
    /// records uses the records it has (MACS3 aborts there). A kept read without sequence has the tag size as its interval length.
    /// </remarks>
    /// <exception cref="InvalidDataException">The bytes are not a BAM file.</exception>
    /// <exception cref="FormatException">No record is kept, the tag size is 0, a reverse read has an invalid CIGAR or no positive 5' end.</exception>
    public static ParsedReads ParseBamReads(byte[] bam) => ParseBamReads(BamReader.Read(bam));

    /// <summary><see cref="ParseBamReads(byte[])"/> over a decoded file.</summary>
    public static ParsedReads ParseBamReads(BamFile file)
    {
        ArgumentNullException.ThrowIfNull(file);
        var records = file.Records;
        long sum = 0;
        int counted = Math.Min(10, records.Count);
        for (int i = 0; i < counted; i++)
            sum += records[i].Sequence == "*" ? 0 : records[i].Sequence.Length;
        int tagSize = counted == 0 ? 0 : (int)(sum / (double)counted);
        if (tagSize <= 0)
            throw new FormatException("The BAM file is not valid for peak calling: the tag size (mean l_seq of the first 10 records) is 0.");

        var reads = new List<ReadInterval>();
        foreach (var r in records)
        {
            if (!BamRecordKept(r.Flag) || r.ReferenceName == "*")
                continue;
            int length = r.Sequence == "*" ? tagSize : r.Sequence.Length;
            long position = r.Position - 1L;
            if ((r.Flag & 16) != 0)
            {
                if (!Cigar.TryParse(r.Cigar, out var operations, out _))
                    throw new FormatException($"BAM record '{r.ReadName}' with an invalid CIGAR '{r.Cigar}'.");
                long fiveEnd = position + Cigar.ReferenceLength(operations);
                if (fiveEnd <= 0 || fiveEnd > int.MaxValue)
                    throw new FormatException($"BAM reverse-strand read '{r.ReadName}' without a positive 5' end.");
                reads.Add(new ReadInterval(r.ReferenceName, (int)Math.Max(0, fiveEnd - length), (int)fiveEnd, true));
            }
            else
            {
                if (position < 0 || position + length > int.MaxValue)
                    throw new FormatException($"BAM read '{r.ReadName}' outside the 32-bit coordinate range.");
                reads.Add(new ReadInterval(r.ReferenceName, (int)position, (int)position + length));
            }
        }

        if (reads.Count == 0)
            throw new FormatException("No alignments found.");
        return new ParsedReads(reads, tagSize, PairedEnd: false);
    }

    /// <summary>
    /// Paired-end fragments of a BAM file as <c>macs3 callpeak -f BAMPE</c> and <c>macs3 hmmratac -f BAMPE</c> load them (<c>_bam_load_petrack</c>): the flag filter of
    /// <see cref="ParseBamReads(byte[])"/> (so only the first mate of a proper pair survives), reference <c>*</c> dropped, and each kept record yields the fragment
    /// <c>[min(pos, mate pos), + |TLEN|)</c> on its reference; the tag size is the mean fragment length (float32, truncated). Same rule as
    /// <see cref="ParseSamFragments(IEnumerable{string})"/> on the SAM text of the file.
    /// </summary>
    /// <param name="bam">The BAM bytes (BGZF).</param>
    /// <exception cref="InvalidDataException">The bytes are not a BAM file.</exception>
    /// <exception cref="FormatException">A kept record without a fragment (mate position 0, TLEN 0, or a start before position 1) or no fragment.</exception>
    public static ParsedReads ParseBamFragments(byte[] bam) => ParseBamFragments(BamReader.Read(bam));

    /// <summary><see cref="ParseBamFragments(byte[])"/> over a decoded file.</summary>
    public static ParsedReads ParseBamFragments(BamFile file)
    {
        ArgumentNullException.ThrowIfNull(file);
        var fragments = new List<ReadInterval>();
        long sum = 0;
        foreach (var r in file.Records)
        {
            if (!BamRecordKept(r.Flag) || r.ReferenceName == "*")
                continue;
            long start = Math.Min(r.Position - 1L, r.MatePosition - 1L);
            long length = Math.Abs((long)r.TemplateLength);
            if (start < 0 || length == 0 || start + length > int.MaxValue)
                throw new FormatException($"BAM record '{r.ReadName}' is not a paired-end fragment (start {start}, template length {length}).");
            fragments.Add(new ReadInterval(r.ReferenceName, (int)start, (int)(start + length)));
            sum += length;
        }

        if (fragments.Count == 0)
            throw new FormatException("No fragments found.");
        return new ParsedReads(fragments, (int)(float)((double)sum / fragments.Count), true);
    }
}
