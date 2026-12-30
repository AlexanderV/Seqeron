namespace Seqeron.Genomics.IO;

public static partial class SequenceIO
{
    // The SAM line of a record exactly as it is held, without the SAMv1 checks of FormatSamLine (a BAM record decoded by
    // BamReader may be one a strict SAM reader rejects, such as a SEQ that disagrees with the CIGAR; samtools prints it all the same).
    internal static string FormatSamLineUnchecked(SamRecord record) => FormatValidatedSamLine(record);
}
