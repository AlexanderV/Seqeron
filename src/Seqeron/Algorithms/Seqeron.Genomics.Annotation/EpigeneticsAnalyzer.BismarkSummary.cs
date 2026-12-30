using System.Text;
using System.Text.RegularExpressions;

namespace Seqeron.Genomics.Annotation;

// EPIGEN-BISULF-001 (audit R5-A2.5) — bismark2summary v0.24.2: the tab-delimited table (bismark_summary_report.txt) the script writes next to its HTML page.
// The HTML page (plot.ly bar charts around the same numbers, a template with logos) is a presentation of this table, not an algorithm, and is not reproduced.
public static partial class EpigeneticsAnalyzer
{
    /// <summary>A sample of <see cref="FormatBismarkSummaryReport"/>: the BAM file name and the text of the report files that sit next to it.</summary>
    /// <param name="BamFile">The BAM file name as given to <c>bismark2summary</c> (written to the table's first column; it ends in <c>.bam</c>, and in <c>_pe.bam</c> for pairs).</param>
    /// <param name="AlignmentReport">The text of <c>*_SE_report.txt</c> / <c>*_PE_report.txt</c> (<see cref="FormatBismarkAlignmentReport(BisulfiteGenome, IReadOnlyList{BisulfiteReadAlignment}, BismarkReportOptions?)"/>).</param>
    /// <param name="DeduplicationReport">The text of <c>*.deduplication_report.txt</c> (<c>_pe.deduplication_report.txt</c>), or <c>null</c> when the sample was not deduplicated.</param>
    /// <param name="SplittingReport">The text of <c>*_splitting_report.txt</c> (<see cref="GenerateExtractorFiles(BisulfiteGenome, IReadOnlyList{BisulfiteReadAlignment}, BismarkExtractorOptions?)"/>; the <c>deduplicated_</c> one for a deduplicated sample), or <c>null</c>; its cytosine counts replace those of the alignment report.</param>
    public sealed record BismarkSummarySample(string BamFile, string AlignmentReport, string? DeduplicationReport = null, string? SplittingReport = null);

    /// <summary>
    /// The summary table of <c>bismark2summary</c>: a header and one tab-separated row per sample with the numbers of reads (total, aligned, unaligned, ambiguous, no genomic sequence, duplicates removed,
    /// unique remaining) and cytosines (total, methylated and unmethylated in CpG, CHG, CHH) as the script reads them from the report texts — the last matching line of a report wins, a value absent from every
    /// report stays empty, the deduplication report replaces the aligned count, and a splitting report replaces the methylation counts of the alignment report.
    /// </summary>
    /// <param name="samples">The samples, in command-line order.</param>
    /// <returns>The text of <c>bismark_summary_report.txt</c>.</returns>
    /// <exception cref="ArgumentNullException">An argument is null.</exception>
    /// <exception cref="ArgumentException">A BAM file name does not end in <c>.bam</c>.</exception>
    public static string FormatBismarkSummaryReport(IReadOnlyList<BismarkSummarySample> samples)
    {
        ArgumentNullException.ThrowIfNull(samples);
        var text = new StringBuilder("File\tTotal Reads\tAligned Reads\tUnaligned Reads\tAmbiguously Aligned Reads\tNo Genomic Sequence\tDuplicate Reads (removed)\tUnique Reads (remaining)\tTotal Cs\t"
            + "Methylated CpGs\tUnmethylated CpGs\tMethylated chgs\tUnmethylated chgs\tMethylated CHHs\tUnmethylated CHHs\n");
        foreach (var sample in samples)
        {
            ArgumentNullException.ThrowIfNull(sample);
            ArgumentNullException.ThrowIfNull(sample.BamFile);
            ArgumentNullException.ThrowIfNull(sample.AlignmentReport);
            if (!sample.BamFile.EndsWith(".bam", StringComparison.Ordinal))
                throw new ArgumentException($"'{sample.BamFile}' is not a BAM file name.", nameof(samples));
            bool paired = sample.BamFile[..^4].EndsWith("_pe", StringComparison.Ordinal);
            string total = "", aligned = "", unaligned = "", ambiguous = "", noSequence = "", duplicates = "", unique = "";
            string totalC = "", meCpG = "", unCpG = "", meChg = "", unChg = "", meChh = "", unChh = "";

            foreach (var line in Lines(sample.AlignmentReport))
            {
                if (paired)
                {
                    Match(line, @"^Sequence pairs analysed in total:\s+([0-9]+)$", ref total);
                    Match(line, @"^Sequence pairs with no alignments under any condition:\s+([0-9]+)$", ref unaligned);
                    Match(line, @"^Sequence pairs did not map uniquely:\s+([0-9]+)$", ref ambiguous);
                    Match(line, @"^Sequence pairs which were discarded because genomic sequence could not be extracted:\s+([0-9]+)$", ref noSequence);
                    Match(line, @"^Number of paired-end alignments with a unique best hit:\s+([0-9]+)$", ref aligned);
                }
                else
                {
                    Match(line, @"^Sequences analysed in total:\s+([0-9]+)$", ref total);
                    Match(line, @"^Sequences with no alignments under any condition:\s+([0-9]+)$", ref unaligned);
                    Match(line, @"^Sequences did not map uniquely:\s+([0-9]+)$", ref ambiguous);
                    Match(line, @"^Sequences which were discarded because genomic sequence could not be extracted:\s+([0-9]+)$", ref noSequence);
                    Match(line, @"^Number of alignments with a unique best hit from the different alignments:\s+([0-9]+)$", ref aligned);
                }

                Match(line, @"^Total number of C's analysed:\s+([0-9]+)$", ref totalC);
                Match(line, @"^Total methylated C's in CpG context:\s+([0-9]+)", ref meCpG);
                Match(line, @"^Total methylated C's in CHG context:\s+([0-9]+)", ref meChg);
                Match(line, @"^Total methylated C's in CHH context:\s+([0-9]+)", ref meChh);
                Match(line, @"^Total unmethylated C's in CpG context:\s+([0-9]+)", ref unCpG);
                Match(line, @"^Total unmethylated C's in CHG context:\s+([0-9]+)", ref unChg);
                Match(line, @"^Total unmethylated C's in CHH context:\s+([0-9]+)", ref unChh);
            }

            if (sample.DeduplicationReport is not null)
            {
                foreach (var line in Lines(sample.DeduplicationReport))
                {
                    Match(line, @"^Total number of alignments analysed in .+:\s+([0-9]+)$", ref aligned);
                    Match(line, @"^Total number duplicated alignments removed:\s+([0-9]+)", ref duplicates);
                    Match(line, @"^Total count of deduplicated leftover sequences:\s+([0-9]+)", ref unique);
                }
            }

            if (sample.SplittingReport is not null)
            {
                foreach (var line in Lines(sample.SplittingReport))
                {
                    Match(line, @"^Total number of C's analysed:\s+([0-9]+)$", ref totalC);
                    Match(line, @"^Total methylated C's in CpG context:\s+([0-9]+)", ref meCpG);
                    Match(line, @"^Total methylated C's in CHG context:\s+([0-9]+)", ref meChg);
                    Match(line, @"^Total methylated C's in CHH context:\s+([0-9]+)", ref meChh);
                    Match(line, @"^Total C to T conversions in CpG context:\s+([0-9]+)", ref unCpG);
                    Match(line, @"^Total C to T conversions in CHG context:\s+([0-9]+)", ref unChg);
                    Match(line, @"^Total C to T conversions in CHH context:\s+([0-9]+)", ref unChh);
                }
            }

            text.Append(string.Join('\t', sample.BamFile, total, aligned, unaligned, ambiguous, noSequence, duplicates, unique, totalC, meCpG, unCpG, meChg, unChg, meChh, unChh)).Append('\n');
        }

        return text.ToString();

        // chomp'd lines: the text split at "\n"; the last element after a final newline is not a line.
        static IEnumerable<string> Lines(string report)
        {
            var parts = report.Split('\n');
            return report.EndsWith('\n') ? parts.SkipLast(1) : parts;
        }

        static void Match(string line, string pattern, ref string value)
        {
            var m = Regex.Match(line, pattern, RegexOptions.CultureInvariant);
            if (m.Success)
                value = m.Groups[1].Value;
        }
    }
}
