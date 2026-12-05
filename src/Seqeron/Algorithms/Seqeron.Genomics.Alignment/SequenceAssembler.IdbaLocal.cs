namespace Seqeron.Genomics.Alignment;

/// <summary>Insert-size estimate of idba_ud's <c>EstimateDistance</c>: mean and standard deviation of the 1 %-trimmed pair distance histogram.</summary>
/// <param name="Mean">Histogram mean after trimming (NaN without a usable pair).</param>
/// <param name="StdDev">Histogram standard deviation after trimming.</param>
/// <param name="Pairs">Number of pairs entered into the histogram (before trimming).</param>
/// <param name="IsValid">idba_ud accepts the library when <c>!(median &lt; 0 || median != median || sd != sd || sd &gt; 2 * median)</c> (<c>LocalAssembly</c>, <c>AddPairs</c>).</param>
public sealed record IdbaInsertDistance(double Mean, double StdDev, int Pairs, bool IsValid);

public static partial class SequenceAssembler
{
    /// <summary>
    /// idba_ud <c>EstimateDistance(align_file, mean, sd)</c> (<c>assembly_utility.cpp</c>, opened as text) on the reads aligned by
    /// <see cref="CorrectReadsIdba"/>'s <c>HashAligner</c>: the reads are consecutive mates (read 2i, read 2i+1); a pair counts when both mates
    /// have a unique alignment, the second mate reverse-complemented has the same contig and strand as the first, and its distance is
    /// <c>(ref_to₂ + len₂ − query_to₂) − (ref_from₁ − query_from₁)</c> in the strand's coordinates (the fragment end minus the fragment start).
    /// The histogram is trimmed by <c>Histgram::Trim(0.01)</c> (⌊size × 0.01 / 2 + 0.5⌋ elements from each end, whole values only) and the mean
    /// and <c>sqrt(Σx²/n − (Σx/n)²)</c> are reported. This is the insert-size input of IDBA's <c>LocalAssembler</c> (the local assembly itself is
    /// available through <see cref="IdbaContigGraphOptions"/> of <see cref="AssembleDeBruijnMultiK"/>).
    /// </summary>
    /// <param name="pairedReads">Reads, mates adjacent: (0,1), (2,3), …; an odd last read is ignored.</param>
    /// <param name="contigs">Contigs the library is aligned to.</param>
    /// <param name="minContigLength">IDBA <c>--min_contig</c>: shorter contigs are not indexed.</param>
    /// <param name="options">Aligner parameters; null = IDBA defaults.</param>
    public static IdbaInsertDistance EstimateIdbaInsertDistance(
        IReadOnlyList<string> pairedReads, IReadOnlyList<string> contigs, int minContigLength = IdbaDefaultMinContigLength,
        IdbaCorrectionOptions? options = null)
    {
        ArgumentNullException.ThrowIfNull(pairedReads);
        ArgumentNullException.ThrowIfNull(contigs);
        ArgumentOutOfRangeException.ThrowIfNegative(minContigLength);
        options ??= new IdbaCorrectionOptions();
        options.Validate();

        var fr = pairedReads.Select(r => r == null ? string.Empty : FoldToAcgt(r)).ToArray();
        var fc = contigs.Select(c => c == null ? string.Empty : FoldToAcgt(c)).ToArray();
        return IdbaInsertDistanceFromAlignments(fr, AlignReadsIdba(fr, fc, minContigLength, options));
    }

    /// <summary><c>EstimateDistance</c> over the alignments of consecutive mates.</summary>
    private static IdbaInsertDistance IdbaInsertDistanceFromAlignments(string[] fr, IdbaAlignment?[] alignments)
    {
        var histogram = new SortedDictionary<int, int>();
        int size = 0;
        for (int i = 0; i + 1 < fr.Length; i += 2)
        {
            if (alignments[i] is not { } r1 || alignments[i + 1] is not { } r2)
                continue;
            // record2.ReverseComplement(): ref_from/to mirrored, strand flipped (query_from = 0, query_to = length)
            bool reverse2 = !r2.IsReverse;
            int refTo2 = r2.ContigLength - r2.RefFrom;
            if (r1.ContigId != r2.ContigId || r1.IsReverse != reverse2)
                continue;
            histogram[refTo2 - r1.RefFrom] = histogram.GetValueOrDefault(refTo2 - r1.RefFrom) + 1;
            size++;
        }

        int pairs = size;
        // Histgram::Trim(0.01): whole values from each end while the running sum stays within trim_size
        uint trimSize = (uint)(size * 0.01 / 2 + 0.5);
        var trimValues = new List<int>();
        uint sum = 0;
        foreach (var (value, count) in histogram)
        {
            if (sum + count <= trimSize) { sum += (uint)count; trimValues.Add(value); }
            else break;
        }

        size -= (int)sum;
        sum = 0;
        foreach (var (value, count) in histogram.Reverse())
        {
            if (sum + count <= trimSize) { sum += (uint)count; trimValues.Add(value); }
            else break;
        }

        size -= (int)sum;
        foreach (int v in trimValues)
            histogram.Remove(v);

        double total = 0, squares = 0;
        foreach (var (value, count) in histogram)
        {
            total += 1.0 * value * count;
            squares += 1.0 * value * value * count;
        }

        double mean = total / (uint)size;
        double sd = Math.Sqrt(squares / (uint)size - total / (uint)size * (total / (uint)size));
        bool valid = !(mean < 0 || double.IsNaN(mean) || double.IsNaN(sd) || sd > 2 * mean);
        return new IdbaInsertDistance(mean, sd, pairs, valid);
    }
}
