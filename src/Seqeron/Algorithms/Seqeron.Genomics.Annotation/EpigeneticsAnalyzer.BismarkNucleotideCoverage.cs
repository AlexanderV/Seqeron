using System.Text;
using Seqeron.Genomics.Infrastructure;

namespace Seqeron.Genomics.Annotation;

// EPIGEN-BISULF-001 (audit R5-A2.3) — bam2nuc v0.24.2: mono- and di-nucleotide composition of the genomic sequence the reads of a Bismark BAM/SAM cover versus the whole genome
// (<name>.nucleotide_stats.txt) and the genome table genomic_nucleotide_frequencies.txt.
public static partial class EpigeneticsAnalyzer
{
    /// <summary>A row of <c>*.nucleotide_stats.txt</c>.</summary>
    /// <param name="Word">Mono- (A, C, G, T) or di-nucleotide (AA ... TT).</param>
    /// <param name="SampleCount">Occurrences in the genomic sequence covered by the reads.</param>
    /// <param name="SamplePercent">Percentage among the words of its length in the sample (<c>%.2f</c> in the file).</param>
    /// <param name="GenomicCount">Occurrences in the genome.</param>
    /// <param name="GenomicPercent">Percentage among the words of its length in the genome.</param>
    /// <param name="Coverage"><c>SampleCount / GenomicCount</c> (<c>%.3f</c> in the file).</param>
    public readonly record struct NucleotideCoverageRow(string Word, long SampleCount, double SamplePercent, long GenomicCount, double GenomicPercent, double Coverage);

    private static readonly string[] BamNucMonoWords = ["A", "C", "G", "T"];
    private static readonly string[] BamNucDiWords = ["AA", "AC", "AG", "AT", "CA", "CC", "CG", "CT", "GA", "GC", "GG", "GT", "TA", "TC", "TG", "TT"];

    /// <summary>
    /// The genome table <c>genomic_nucleotide_frequencies.txt</c> of <c>bam2nuc</c>: the count of every character other than <c>N</c> and of every two-character word without an <c>N</c>, within each
    /// chromosome, sorted as Perl sorts the keys (<c>sort keys</c>, ordinal), one <c>word TAB count</c> line each.
    /// </summary>
    /// <param name="genome">The genome (sequences are upper-cased, as the script does).</param>
    public static string FormatGenomicNucleotideFrequencies(BisulfiteGenome genome)
    {
        ArgumentNullException.ThrowIfNull(genome);
        var text = new StringBuilder();
        foreach (var (word, count) in GenomicWordCounts(genome).OrderBy(kv => kv.Key, StringComparer.Ordinal))
            text.Append(word).Append('\t').Append(count).Append('\n');
        return text.ToString();
    }

    /// <summary>
    /// The nucleotide coverage table of <c>bam2nuc</c> for a single-end run: for each unique alignment without an insertion, deletion, soft clip or skip, the genomic sequence under the read (read length from
    /// the alignment start), reverse-complemented for reads on the bottom strand (SAM FLAG 16), is counted; the 4 mono- and 16 di-nucleotide rows follow with their percentages and the coverage relative to the genome.
    /// </summary>
    /// <param name="genome">The genome the reads were aligned to.</param>
    /// <param name="alignments">Alignments from <see cref="AlignBisulfiteReads"/>; only unique ones are used.</param>
    /// <exception cref="InvalidOperationException">A count needed as a divisor is zero (the script dies with "Illegal division by zero").</exception>
    public static IReadOnlyList<NucleotideCoverageRow> NucleotideCoverage(BisulfiteGenome genome, IReadOnlyList<BisulfiteReadAlignment> alignments)
    {
        ArgumentNullException.ThrowIfNull(genome);
        ArgumentNullException.ThrowIfNull(alignments);
        var sample = new Dictionary<string, long>(StringComparer.Ordinal);
        foreach (var a in alignments)
        {
            if (a.Status == BisulfiteAlignmentStatus.Unique && a.Chromosome is not null && a.Strand is { } strand && a.Read is { } read && a.Cigar is not null)
                CountCovered(genome, sample, a.Chromosome, a.Position, read.Sequence.Length, a.Cigar, strand);
        }

        return NucleotideRows(genome, sample);
    }

    /// <summary>The nucleotide coverage table of <c>bam2nuc</c> for read pairs: both mates of each unique pair are counted (the script reverse-complements everything except FLAG 99 and 147, i.e. the mates of top-strand pairs OT/CTOT stay forward and those of OB/CTOB are reverse-complemented); see <see cref="NucleotideCoverage(BisulfiteGenome, IReadOnlyList{BisulfiteReadAlignment})"/>.</summary>
    /// <param name="genome">The genome the pairs were aligned to.</param>
    /// <param name="alignments">Alignments from <see cref="AlignBisulfiteReadPairs"/>; only unique ones are used.</param>
    public static IReadOnlyList<NucleotideCoverageRow> NucleotideCoverage(BisulfiteGenome genome, IReadOnlyList<BisulfitePairAlignment> alignments)
    {
        ArgumentNullException.ThrowIfNull(genome);
        ArgumentNullException.ThrowIfNull(alignments);
        var sample = new Dictionary<string, long>(StringComparer.Ordinal);
        foreach (var a in alignments)
        {
            if (a.Status != BisulfiteAlignmentStatus.Unique || a.Chromosome is null || a.Strand is not { } strand || a.Read1 is not { } read1 || a.Read2 is not { } read2 || a.Cigar1 is null || a.Cigar2 is null)
                continue;
            CountCovered(genome, sample, a.Chromosome, a.Position1, read1.Sequence.Length, a.Cigar1, strand);
            CountCovered(genome, sample, a.Chromosome, a.Position2, read2.Sequence.Length, a.Cigar2, strand);
        }

        return NucleotideRows(genome, sample);
    }

    /// <summary>The text of <c>*.nucleotide_stats.txt</c> for the rows of <see cref="NucleotideCoverage(BisulfiteGenome, IReadOnlyList{BisulfiteReadAlignment})"/>.</summary>
    /// <param name="rows">The 20 rows.</param>
    public static string FormatNucleotideCoverage(IReadOnlyList<NucleotideCoverageRow> rows)
    {
        ArgumentNullException.ThrowIfNull(rows);
        var text = new StringBuilder("(di-)nucleotide\tcount sample\tpercent sample\tcount genomic\tpercent genomic\tcoverage\n");
        foreach (var r in rows)
            text.Append($"{r.Word}\t{r.SampleCount}\t{PerlNumberFormat.Fixed(r.SamplePercent, 2)}\t{r.GenomicCount}\t{PerlNumberFormat.Fixed(r.GenomicPercent, 2)}\t{PerlNumberFormat.Fixed(r.Coverage, 3)}\n");
        return text.ToString();
    }

    private static void CountCovered(BisulfiteGenome genome, Dictionary<string, long> counts, string chromosome, int position, int length, string cigar, BisulfiteStrand strand)
    {
        // `next if ($cigar =~ /[IDSN]/)`
        if (cigar.AsSpan().IndexOfAny("IDSN") >= 0)
            return;
        string sequence = genome.GetChromosome(chromosome);
        int available = Math.Max(0, Math.Min(length, sequence.Length - position));
        string covered = sequence.Substring(position, available);
        if (strand is BisulfiteStrand.OB or BisulfiteStrand.CTOB)
            covered = SequenceExtensions.ReverseComplementAcgt(covered);
        CountWords(covered, counts);
    }

    // process_sequence: every character but N is counted; every two-character word without an N is counted.
    private static void CountWords(string sequence, Dictionary<string, long> counts)
    {
        for (int i = 0; i < sequence.Length; i++)
        {
            if (sequence[i] != 'N')
                Add(counts, sequence.Substring(i, 1));
            if (i + 2 <= sequence.Length && sequence.IndexOf('N', i, 2) < 0)
                Add(counts, sequence.Substring(i, 2));
        }

        static void Add(Dictionary<string, long> counts, string word) =>
            counts[word] = counts.TryGetValue(word, out var n) ? n + 1 : 1;
    }

    private static Dictionary<string, long> GenomicWordCounts(BisulfiteGenome genome)
    {
        var counts = new Dictionary<string, long>(StringComparer.Ordinal);
        foreach (var name in genome.ChromosomeNames)
            CountWords(genome.GetChromosome(name), counts);
        return counts;
    }

    private static List<NucleotideCoverageRow> NucleotideRows(BisulfiteGenome genome, Dictionary<string, long> sample)
    {
        var genomic = GenomicWordCounts(genome);
        long Get(Dictionary<string, long> d, string w) => d.TryGetValue(w, out var n) ? n : 0;
        var rows = new List<NucleotideCoverageRow>();
        foreach (var words in new[] { BamNucMonoWords, BamNucDiWords })
        {
            long sampleTotal = words.Sum(w => Get(sample, w));
            long genomicTotal = words.Sum(w => Get(genomic, w));
            foreach (var w in words)
            {
                long s = Get(sample, w), g = Get(genomic, w);
                if (sampleTotal == 0 || genomicTotal == 0 || g == 0)
                    throw new InvalidOperationException("bam2nuc divides by the sample, genome and per-word genome counts, one of which is zero (Perl: Illegal division by zero).");
                rows.Add(new NucleotideCoverageRow(w, s, 100.0 * s / sampleTotal, g, 100.0 * g / genomicTotal, (double)s / g));
            }
        }

        return rows;
    }
}
