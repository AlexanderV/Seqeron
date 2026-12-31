using System.Globalization;
using System.Text;

namespace Seqeron.Genomics.Alignment;

/// <summary>Switches of <c>sga-astat.py</c> with its defaults.</summary>
public sealed record SgaAStatOptions
{
    /// <summary><c>-m</c> (0): only contigs at least this long are written and used to re-estimate the arrival rate.</summary>
    public int MinLength { get; init; }

    /// <summary><c>-b</c> (20): longest contigs used for the initial arrival-rate estimate.</summary>
    public int BootstrapContigs { get; init; } = 20;

    /// <summary><c>-n</c> (3): bootstrap iterations over the contigs with an A-statistic above 30.</summary>
    public int Iterations { get; init; } = 3;

    /// <summary><c>-g</c> (0 = estimate): genome size.</summary>
    public long GenomeSize { get; init; }

    /// <summary><c>--no-duplicates</c>: count consecutive alignments with the same contig and position once.</summary>
    public bool NoDuplicates { get; init; }
}

/// <summary>One line of the <c>.astat</c> file.</summary>
/// <param name="Contig">Contig name.</param>
/// <param name="Length">Contig length.</param>
/// <param name="Positions">Positions that can start a read of the mean length (length − mean + 1).</param>
/// <param name="Reads">Aligned reads.</param>
/// <param name="CopyNumber">Reads / (positions · arrival rate).</param>
/// <param name="AStatistic">Myers' A-statistic, arrival rate · positions − reads · ln 2.</param>
public sealed record SgaAStatRecord(string Contig, long Length, double Positions, int Reads, double CopyNumber, double AStatistic);

/// <summary>Result of <see cref="SequenceAssembler.SgaAStat"/>.</summary>
/// <param name="AStat">Text of the standard output (the <c>.astat</c> file <c>sga scaffold -a</c> reads).</param>
/// <param name="Records">The lines of <paramref name="AStat"/>, longest contig first.</param>
/// <param name="ArrivalRate">Read arrival rate used for the final values.</param>
/// <param name="GenomeSize">Genome size used.</param>
public sealed record SgaAStatResult(string AStat, IReadOnlyList<SgaAStatRecord> Records, double ArrivalRate, long GenomeSize);

/// <summary>Switches of <c>sga-bam2de.pl</c> with its defaults.</summary>
public sealed record SgaBamToDeOptions
{
    /// <summary><c>-n</c> (5): minimum number of pairs to link two contigs.</summary>
    public int MinPairs { get; init; } = 5;

    /// <summary><c>-m</c> (200): minimum length of the seed contig.</summary>
    public int MinContigLength { get; init; } = 200;

    /// <summary><c>--mind</c> (−99): smallest distance tested.</summary>
    public int MinDistance { get; init; } = -99;

    /// <summary><c>--mina</c> (100): minimum alignment length of DistanceEst (lower it for reads shorter than 100).</summary>
    public int MinAlign { get; init; } = 100;

    /// <summary><c>-k</c> (99): passed to DistanceEst.</summary>
    public int Kmer { get; init; } = 99;
}

/// <summary>Result of <see cref="SequenceAssembler.SgaBamToDe"/>.</summary>
/// <param name="De">Text of <c>prefix.de</c> (input of <c>sga scaffold --pe</c>).</param>
/// <param name="Histogram">Text of <c>prefix.hist</c>: the fragment sizes seen at least 3 times.</param>
public sealed record SgaBamToDeResult(string De, string Histogram);

public static partial class SequenceAssembler
{
    #region sga-astat.py and sga-bam2de.pl (the scripts that feed sga scaffold in SGA's example pipelines)

    private const double SgaSingleCopyThreshold = 30;
    private const int SgaHistogramMinCount = 3;   // awk '$2 >= 3'

    /// <summary>
    /// <c>sga-astat.py</c> (SGA 0.10.15): Myers' A-statistic of every contig from the reads aligned to it. The arrival rate is estimated from the longest contigs
    /// and re-estimated from the contigs with an A-statistic above 30.
    /// </summary>
    /// <param name="samLines">SAM of the alignments (the script reads the same records from BAM): <c>@SQ</c> header lines and records in file order.</param>
    /// <param name="options">Switches (null = script defaults).</param>
    /// <exception cref="FormatException">A malformed header line or record.</exception>
    /// <exception cref="InvalidOperationException">No mapped read, or an arrival rate or genome size of zero (the script dies with a division by zero).</exception>
    public static SgaAStatResult SgaAStat(IEnumerable<string> samLines, SgaAStatOptions? options = null)
    {
        ArgumentNullException.ThrowIfNull(samLines);
        var opt = options ?? new SgaAStatOptions();
        ArgumentOutOfRangeException.ThrowIfNegative(opt.BootstrapContigs);
        ArgumentOutOfRangeException.ThrowIfNegative(opt.GenomeSize);

        var names = new List<string>();
        var lengths = new List<long>();
        var index = new Dictionary<string, int>(StringComparer.Ordinal);
        var reads = new List<int>();
        long totalReads = 0, sumReadLength = 0;
        int lastContig = -1;
        long lastPosition = -1;
        foreach (string line in samLines)
        {
            ArgumentNullException.ThrowIfNull(line);
            if (line.Length == 0)
                continue;
            if (line[0] == '@')
            {
                if (!line.StartsWith("@SQ\t", StringComparison.Ordinal))
                    continue;
                string? name = null;
                long length = -1;
                foreach (string field in line.Split('\t'))
                {
                    if (field.StartsWith("SN:", StringComparison.Ordinal))
                        name = field[3..];
                    else if (field.StartsWith("LN:", StringComparison.Ordinal))
                        length = long.Parse(field.AsSpan(3), NumberStyles.None, CultureInfo.InvariantCulture);
                }

                if (name is null || length < 0 || !index.TryAdd(name, names.Count))
                    throw new FormatException($"Bad @SQ line: {line}");
                names.Add(name);
                lengths.Add(length);
                reads.Add(0);
                continue;
            }

            var f = line.Split('\t');
            if (f.Length < 11)
                throw new FormatException($"A SAM record needs 11 columns: {line}");
            // htslib (the BAM the script reads) also marks a record without reference, position or CIGAR as unmapped
            if ((int.Parse(f[1], CultureInfo.InvariantCulture) & SamUnmapped) != 0 || f[2] == "*" || f[3] == "0" || f[5] == "*")
                continue;
            if (!index.TryGetValue(f[2], out int contig))
                throw new FormatException($"A mapped record names a contig without @SQ line: '{f[2]}'.");
            long position = long.Parse(f[3], CultureInfo.InvariantCulture) - 1;
            if (opt.NoDuplicates && contig == lastContig && position == lastPosition)
                continue;
            reads[contig]++;
            totalReads++;
            sumReadLength += f[9] == "*" ? 0 : f[9].Length;
            lastContig = contig;
            lastPosition = position;
        }

        if (totalReads == 0)
            throw new InvalidOperationException("sga-astat: no mapped read (division by zero).");
        double meanLength = (double)sumReadLength / totalReads;
        var order = Enumerable.Range(0, names.Count).OrderByDescending(i => lengths[i]).ToArray(); // stable, as list.sort(reverse=True)
        var positions = lengths.Select(l => l > meanLength ? l - meanLength + 1 : 0).ToArray();

        static double Rate(long count, double positionSum) => positionSum != 0
            ? count / positionSum
            : throw new InvalidOperationException("sga-astat: no position to estimate the arrival rate from (division by zero).");
        static long Size(long total, double rate) => rate != 0
            ? (long)(total / rate)
            : throw new InvalidOperationException("sga-astat: arrival rate 0 (division by zero).");

        long genomeSize = opt.GenomeSize;
        if (genomeSize == 0)
        {
            double positionSum = 0;
            long count = 0;
            foreach (int i in order.Take(opt.BootstrapContigs))
            {
                positionSum += positions[i];
                count += reads[i];
            }

            double rate = Rate(count, positionSum);
            genomeSize = Size(totalReads, rate);
            for (int round = 0; round < opt.Iterations; round++)
            {
                positionSum = 0;
                count = 0;
                foreach (int i in order)
                {
                    if (lengths[i] >= opt.MinLength && rate * positions[i] - reads[i] * Math.Log(2) > SgaSingleCopyThreshold)
                    {
                        positionSum += positions[i];
                        count += reads[i];
                    }
                }

                rate = Rate(count, positionSum);
                genomeSize = Size(totalReads, rate);
            }
        }

        if (genomeSize == 0)
            throw new InvalidOperationException("sga-astat: genome size 0 (division by zero).");
        double arrivalRate = (double)totalReads / genomeSize;
        var records = new List<SgaAStatRecord>();
        var text = new StringBuilder();
        foreach (int i in order)
        {
            if (lengths[i] < opt.MinLength || positions[i] <= 0)
                continue;
            var record = new SgaAStatRecord(names[i], lengths[i], positions[i], reads[i], reads[i] / (positions[i] * arrivalRate),
                arrivalRate * positions[i] - reads[i] * Math.Log(2));
            records.Add(record);
            text.Append(CultureInfo.InvariantCulture,
                $"{record.Contig}\t{record.Length}\t{(long)record.Positions}\t{record.Reads}\t{record.CopyNumber:F6}\t{record.AStatistic:F6}\n");
        }

        return new SgaAStatResult(text.ToString(), records, arrivalRate, genomeSize);
    }

    /// <summary>
    /// <c>sga-bam2de.pl</c> (SGA 0.10.15): distance estimates between contigs for <c>sga scaffold --pe</c>. It is the chain <c>abyss-fixmate -h</c>
    /// (<see cref="AbyssFixMate"/>), removal of the fragment sizes seen fewer than 3 times, coordinate sort and
    /// <c>DistanceEst -s -n --mind -k -l</c> (<see cref="EstimateAbyssDistances"/>).
    /// </summary>
    /// <param name="samLines">SAM of the read pairs aligned to the contigs (<c>@SQ</c> header lines and records), e.g. of <c>sga-align</c>
    /// (<c>bwa aln -o 0</c> + <c>bwa sampe -s</c>).</param>
    /// <param name="options">Switches (null = script defaults).</param>
    /// <exception cref="InvalidOperationException">No fragment size seen 3 times (DistanceEst stops on the empty histogram), or abyss-fixmate fails.</exception>
    public static SgaBamToDeResult SgaBamToDe(IEnumerable<string> samLines, SgaBamToDeOptions? options = null)
    {
        ArgumentNullException.ThrowIfNull(samLines);
        var opt = options ?? new SgaBamToDeOptions();
        ArgumentOutOfRangeException.ThrowIfLessThan(opt.MinContigLength, 1);
        ArgumentOutOfRangeException.ThrowIfLessThan(opt.MinPairs, 1);
        var sam = samLines as IReadOnlyList<string> ?? samLines.ToList();

        var fix = AbyssFixMate(sam);
        if (fix.Error != null)
            throw new InvalidOperationException(fix.Error);
        var histogram = fix.Histogram.Where(bin => bin.Value >= SgaHistogramMinCount).ToList();
        if (histogram.Count == 0)
            throw new InvalidOperationException("sga-bam2de: no fragment size is seen at least 3 times (DistanceEst: the histogram is empty).");

        var names = new List<string>();
        var lengths = new List<int>();
        foreach (string line in sam)
        {
            if (!line.StartsWith("@SQ\t", StringComparison.Ordinal))
                continue;
            var f = line.Split('\t');
            names.Add(f.First(x => x.StartsWith("SN:", StringComparison.Ordinal))[3..]);
            lengths.Add(int.Parse(f.First(x => x.StartsWith("LN:", StringComparison.Ordinal)).AsSpan(3), CultureInfo.InvariantCulture));
        }

        var alignments = ParseAbyssFixedAlignments(fix.Output, names);
        var records = names.Count < 2
            ? Array.Empty<AbyssDistanceRecord>()
            : EstimateAbyssDistances(lengths, histogram, alignments, new AbyssDistanceOptions
            {
                Kmer = opt.Kmer,
                SeedLength = opt.MinContigLength,
                MinPairs = opt.MinPairs,
                MinDistance = opt.MinDistance,
                MinAlign = opt.MinAlign,
            });
        return new SgaBamToDeResult(FormatAbyssDistances(records, names), FormatAbyssFixMateHistogram(histogram));
    }

    #endregion
}
