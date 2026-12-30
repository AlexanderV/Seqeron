using System.Globalization;
using System.Text;
using Seqeron.Genomics.Infrastructure;

namespace Seqeron.Genomics.Annotation;

// EPIGEN-BISULF-001 (audit R5-A1.3) — the "Final Alignment report" file of `bismark` (<input>_bismark_bt2_SE_report.txt / _PE_report.txt):
// print_final_analysis_report_single_end / _paired_ends of Bismark v0.24.2 and the option string of process_command_line.
public static partial class EpigeneticsAnalyzer
{
    /// <summary>
    /// The Bowtie 2 option string <c>bismark</c> prints in its report ("with the specified options: ..."): <c>-q</c> (<c>-f</c> for FASTA), <c>--phred64</c>, the search options that differ from the
    /// <c>--sensitive</c> defaults (<c>-N -L -D -R</c>), <c>--local</c>, <c>--score-min</c>, the gap penalties that differ from 5,3, <c>--ignore-quals</c> and, for pairs, <c>--no-mixed --no-discordant</c>,
    /// <c>--dovetail</c>, <c>--minins</c> (when positive) and <c>--maxins</c>.
    /// </summary>
    /// <param name="options">Alignment options; <c>null</c> = Bismark defaults.</param>
    /// <param name="paired">Paired-end run.</param>
    /// <param name="fastA">FASTA input.</param>
    /// <remarks>An option given on the command line with its default value (for example <c>--rdg 5,3</c>) is printed by the script but cannot be told from an unset one here; pass
    /// <see cref="BismarkReportOptions.AlignerOptions"/> to print such a string verbatim.</remarks>
    public static string BismarkAlignerOptions(BisulfiteAlignmentOptions? options = null, bool paired = false, bool fastA = false)
    {
        options ??= new BisulfiteAlignmentOptions();
        var parts = new List<string> { fastA ? "-f" : "-q" };
        if (options.QualityEncoding == BisulfiteQualityEncoding.Phred64)
            parts.Add("--phred64");
        if (options.Search is { } search)
        {
            if (search.SeedMismatches != 0)
                parts.Add("-N " + search.SeedMismatches.ToString(CultureInfo.InvariantCulture));
            if (search.SeedLength is { } seed)
                parts.Add("-L " + seed.ToString(CultureInfo.InvariantCulture));
            if (search.FailStreak != 15)
                parts.Add("-D " + search.FailStreak.ToString(CultureInfo.InvariantCulture));
            if (search.Rounds != 2)
                parts.Add("-R " + search.Rounds.ToString(CultureInfo.InvariantCulture));
        }

        if (options.Local)
            parts.Add("--local");
        var f = options.EffectiveScoreMin;
        parts.Add($"--score-min {f.Type},{f.Constant.ToString("R", CultureInfo.InvariantCulture)},{f.Coefficient.ToString("R", CultureInfo.InvariantCulture)}");
        if (options.ReadGap != (5, 3))
            parts.Add($"--rdg {options.ReadGap.Open},{options.ReadGap.Extend}");
        if (options.ReferenceGap != (5, 3))
            parts.Add($"--rfg {options.ReferenceGap.Open},{options.ReferenceGap.Extend}");
        parts.Add("--ignore-quals");
        if (paired)
        {
            parts.Add("--no-mixed");
            parts.Add("--no-discordant");
            if (options.Dovetail)
                parts.Add("--dovetail");
            if (options.MinFragmentLength > 0)
                parts.Add("--minins " + options.MinFragmentLength.ToString(CultureInfo.InvariantCulture));
            parts.Add("--maxins " + options.MaxFragmentLength.ToString(CultureInfo.InvariantCulture));
        }

        return string.Join(' ', parts);
    }

    /// <summary>
    /// The single-end alignment report of <c>bismark</c> (<c>*_SE_report.txt</c>): the run parameters, the counts of <see cref="SummarizeBisulfiteAlignments"/> (sequences analysed, unique best hit and mapping
    /// efficiency, no alignment, not unique, genomic sequence could not be extracted, per-strand counts) and the "Final Cytosine Methylation Report" totals and percentages of the methylation calls of the
    /// unique alignments (the same <c>methylation_call</c> as <see cref="FormatBismarkSam(BisulfiteGenome, IReadOnlyList{BisulfiteReadAlignment}, BismarkSamOptions?)"/>).
    /// </summary>
    /// <param name="genome">The genome the reads were aligned to.</param>
    /// <param name="alignments">Alignments from <see cref="AlignBisulfiteReads"/>.</param>
    /// <param name="options">Report options; <c>null</c> = defaults.</param>
    /// <returns>The report text, every line ending in <c>\n</c>.</returns>
    /// <exception cref="ArgumentNullException">An argument is null.</exception>
    public static string FormatBismarkAlignmentReport(
        BisulfiteGenome genome, IReadOnlyList<BisulfiteReadAlignment> alignments, BismarkReportOptions? options = null)
    {
        ArgumentNullException.ThrowIfNull(genome);
        ArgumentNullException.ThrowIfNull(alignments);
        options ??= new BismarkReportOptions();
        var alignment = options.Alignment ?? new BisulfiteAlignmentOptions();
        var summary = SummarizeBisulfiteAlignments(alignments);
        var cytosines = new int[8];
        foreach (var a in alignments)
        {
            if (a.Status != BisulfiteAlignmentStatus.Unique || a.Read is not { } read || a.Chromosome is null || a.Strand is not { } strand)
                continue;
            AddCounts(cytosines, BuildMate(genome.GetChromosome(a.Chromosome), strand, a.Position, a.Cigar!, read).Counts);
        }

        var text = new StringBuilder();
        text.Append($"Bismark report for: {options.InputFile} (version: {BismarkVersion})\n");
        text.Append(StrandOptionLine(alignment.Library, paired: false));
        text.Append($"Bismark was run with Bowtie 2 against the bisulfite genome of {options.GenomeFolder} with the specified options: {options.AlignerOptions ?? BismarkAlignerOptions(alignment, paired: false, options.FastA)}\n\n");
        text.Append("Final Alignment report\n======================\n");
        text.Append($"Sequences analysed in total:\t{summary.Sequences}\n");
        text.Append($"Number of alignments with a unique best hit from the different alignments:\t{summary.UniqueBest}\nMapping efficiency:\t{MappingEfficiency(summary)}%\n");
        text.Append($"Sequences with no alignments under any condition:\t{summary.Unaligned}\n");
        text.Append($"Sequences did not map uniquely:\t{summary.Ambiguous}\n");
        text.Append($"Sequences which were discarded because genomic sequence could not be extracted:\t{summary.ContextUnavailable}\n\n");
        text.Append("Number of sequences with unique best (first) alignment came from the bowtie output:\n");
        text.Append($"CT/CT:\t{summary.PerStrand[(int)BisulfiteStrand.OT]}\t((converted) top strand)\n");
        text.Append($"CT/GA:\t{summary.PerStrand[(int)BisulfiteStrand.OB]}\t((converted) bottom strand)\n");
        text.Append($"GA/CT:\t{summary.PerStrand[(int)BisulfiteStrand.CTOT]}\t(complementary to (converted) top strand)\n");
        text.Append($"GA/GA:\t{summary.PerStrand[(int)BisulfiteStrand.CTOB]}\t(complementary to (converted) bottom strand)\n\n");
        if (alignment.Library == BisulfiteLibrary.Directional)
            text.Append("Number of alignments to (merely theoretical) complementary strands being rejected in total:\t0\n\n");
        AppendCytosineReport(text, cytosines);
        if (alignments.Any(a => a.ReadName.Contains('\t')))
            text.Append("The sequence IDs in the provided file contain tab-stops which might prevent sequence alignments. If this happened, please replace all tab characters within the seqID field with spaces before running Bismark.\n\n");
        text.Append(CompletionLine(options.ElapsedSeconds));
        return text.ToString();
    }

    /// <summary>The paired-end alignment report of <c>bismark</c> (<c>*_PE_report.txt</c>); see <see cref="FormatBismarkAlignmentReport(BisulfiteGenome, IReadOnlyList{BisulfiteReadAlignment}, BismarkReportOptions?)"/>.</summary>
    /// <param name="genome">The genome the pairs were aligned to.</param>
    /// <param name="alignments">Alignments from <see cref="AlignBisulfiteReadPairs"/>.</param>
    /// <param name="options">Report options; <c>null</c> = defaults.</param>
    public static string FormatBismarkAlignmentReport(
        BisulfiteGenome genome, IReadOnlyList<BisulfitePairAlignment> alignments, BismarkReportOptions? options = null)
    {
        ArgumentNullException.ThrowIfNull(genome);
        ArgumentNullException.ThrowIfNull(alignments);
        options ??= new BismarkReportOptions();
        var alignment = options.Alignment ?? new BisulfiteAlignmentOptions();
        var summary = SummarizeBisulfitePairAlignments(alignments);
        var cytosines = new int[8];
        foreach (var a in alignments)
        {
            if (a.Status != BisulfiteAlignmentStatus.Unique || a.Read1 is not { } read1 || a.Read2 is not { } read2 || a.Chromosome is null || a.Strand is not { } strand)
                continue;
            string chromosome = genome.GetChromosome(a.Chromosome);
            AddCounts(cytosines, BuildMate(chromosome, strand, a.Position1, a.Cigar1!, read1).Counts);
            AddCounts(cytosines, BuildMate(chromosome, MateTwoStrand(strand), a.Position2, a.Cigar2!, read2).Counts);
        }

        var text = new StringBuilder();
        text.Append($"Bismark report for: {options.InputFile} and {options.InputFile2} (version: {BismarkVersion})\n");
        text.Append($"Bismark was run with Bowtie 2 against the bisulfite genome of {options.GenomeFolder} with the specified options: {options.AlignerOptions ?? BismarkAlignerOptions(alignment, paired: true, options.FastA)}\n");
        text.Append(StrandOptionLine(alignment.Library, paired: true)).Append('\n');
        text.Append("Final Alignment report\n======================\n");
        text.Append($"Sequence pairs analysed in total:\t{summary.Sequences}\n");
        text.Append($"Number of paired-end alignments with a unique best hit:\t{summary.UniqueBest}\nMapping efficiency:\t{MappingEfficiency(summary)}% \n");
        text.Append($"Sequence pairs with no alignments under any condition:\t{summary.Unaligned}\n");
        text.Append($"Sequence pairs did not map uniquely:\t{summary.Ambiguous}\n");
        text.Append($"Sequence pairs which were discarded because genomic sequence could not be extracted:\t{summary.ContextUnavailable}\n\n");
        text.Append("Number of sequence pairs with unique best (first) alignment came from the bowtie output:\n");
        text.Append($"CT/GA/CT:\t{summary.PerStrand[(int)BisulfiteStrand.OT]}\t((converted) top strand)\n");
        text.Append($"GA/CT/CT:\t{summary.PerStrand[(int)BisulfiteStrand.CTOT]}\t(complementary to (converted) top strand)\n");
        text.Append($"GA/CT/GA:\t{summary.PerStrand[(int)BisulfiteStrand.CTOB]}\t(complementary to (converted) bottom strand)\n");
        text.Append($"CT/GA/GA:\t{summary.PerStrand[(int)BisulfiteStrand.OB]}\t((converted) bottom strand)\n\n");
        if (alignment.Library == BisulfiteLibrary.Directional)
            text.Append("Number of alignments to (merely theoretical) complementary strands being rejected in total:\t0\n\n");
        AppendCytosineReport(text, cytosines);
        if (alignments.Any(a => a.PairName.Contains('\t')))
            text.Append("The sequence IDs in the provided file contain tab-stops which might prevent sequence alignments. If this happened, please replace all tab characters within the seqID field with spaces before running Bismark.\n\n");
        text.Append(CompletionLine(options.ElapsedSeconds));
        return text.ToString();
    }

    private static string StrandOptionLine(BisulfiteLibrary library, bool paired) => library switch
    {
        BisulfiteLibrary.Directional => "Option '--directional' specified (default mode): alignments to complementary strands (CTOT, CTOB) were ignored (i.e. not performed)\n",
        BisulfiteLibrary.Pbat => paired
            ? "Option '--pbat' specified: alignments to original strands (OT, OB) were ignored (i.e. not performed)\n"
            : "Option '--pbat' specified: alignments to original strands (OT and OB) strands were ignored (i.e. not performed)\n",
        _ => "Option '--non_directional' specified: alignments to all strands were being performed (OT, OB, CTOT, CTOB)\n",
    };

    private static void AddCounts(int[] total, int[] add)
    {
        for (int i = 0; i < total.Length; i++)
            total[i] += add[i];
    }

    // sprintf("%.1f", unique * 100 / sequences), 0 for an empty run.
    private static string MappingEfficiency(BisulfiteAlignmentReport summary) =>
        summary.Sequences == 0 ? "0" : PerlNumberFormat.Fixed(summary.UniqueBest * 100.0 / summary.Sequences, 1);

    private static string CompletionLine(long seconds) =>
        $"Bismark completed in {seconds / 86400}d {seconds / 3600 % 24}h {seconds / 60 % 60}m {seconds % 60}s\n";

    // counts: methylated CpG, CHG, CHH, unknown; unmethylated CpG, CHG, CHH, unknown.
    private static void AppendCytosineReport(StringBuilder text, int[] counts)
    {
        int total = counts[0] + counts[1] + counts[2] + counts[4] + counts[5] + counts[6];
        text.Append("Final Cytosine Methylation Report\n=================================\n");
        text.Append($"Total number of C's analysed:\t{total}\n\n");
        text.Append($"Total methylated C's in CpG context:\t{counts[0]}\n");
        text.Append($"Total methylated C's in CHG context:\t{counts[1]}\n");
        text.Append($"Total methylated C's in CHH context:\t{counts[2]}\n");
        text.Append($"Total methylated C's in Unknown context:\t{counts[3]}\n\n");
        text.Append($"Total unmethylated C's in CpG context:\t{counts[4]}\n");
        text.Append($"Total unmethylated C's in CHG context:\t{counts[5]}\n");
        text.Append($"Total unmethylated C's in CHH context:\t{counts[6]}\n");
        text.Append($"Total unmethylated C's in Unknown context:\t{counts[7]}\n\n");
        AppendPercent(text, "CpG context", counts[0], counts[4]);
        AppendPercent(text, "CHG context", counts[1], counts[5]);
        AppendPercent(text, "CHH context", counts[2], counts[6]);
        AppendPercent(text, "Unknown context (CN or CHN)", counts[3], counts[7]);
        text.Append("\n\n");
    }

    private static void AppendPercent(StringBuilder text, string context, int methylated, int unmethylated)
    {
        // sprintf("%.1f", 100 * m / (m + u)) is a string and so true even for "0.0"; only an empty denominator takes the "can't determine" branch.
        if (methylated + unmethylated > 0)
            text.Append($"C methylated in {context}:\t{PerlNumberFormat.Fixed(100.0 * methylated / (methylated + unmethylated), 1)}%\n");
        else
            text.Append($"Can't determine percentage of methylated Cs in {context} if value was 0\n");
    }
}
