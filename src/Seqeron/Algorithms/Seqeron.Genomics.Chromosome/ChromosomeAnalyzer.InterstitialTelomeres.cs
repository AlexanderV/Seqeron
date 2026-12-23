namespace Seqeron.Genomics.Chromosome;

public static partial class ChromosomeAnalyzer
{
    /// <summary>
    /// Array of telomeric repeats away from the chromosome ends.
    /// </summary>
    /// <param name="Start">First base (0-based).</param>
    /// <param name="End">Position after the last base.</param>
    /// <param name="Strand">'+' when the repeat reads as given on the sequence (TTAGGG), '-' for its reverse complement
    /// (CCCTAA).</param>
    /// <param name="RepeatCount">Exact copies of the repeat unit, without variants and partial units.</param>
    /// <param name="Purity">Fraction of the k-mers of the array that are a rotation of the unit or of a variant.</param>
    public readonly record struct InterstitialTelomericRepeat(int Start, int End, char Strand, int RepeatCount, double Purity)
    {
        /// <summary>Length in bp.</summary>
        public int Length => End - Start;
    }

    /// <summary>
    /// Finds interstitial telomeric repeats: arrays of the telomere repeat, on either strand, that are not part of the
    /// telomeres at the sequence ends.
    /// </summary>
    /// <remarks>
    /// <para>K-mers are scored as in <see cref="AnalyzeTelomeres"/> (+1 for a rotation of the unit, −<paramref
    /// name="penalty"/> otherwise; Li, seqtk telo). The arrays are all maximal scoring segments of these scores (Ruzzo &amp;
    /// Tompa 1999, ISMB 7:234), so two arrays are joined when the interruption costs less than either of them scores.
    /// At least four exact units are required by default, as in teloscope (vgl-hub); human short interstitial arrays
    /// start at about that size (Azzalin et al. 2001, Chromosoma 110:75).</para>
    /// <para>Left out are the arrays that overlap the terminal tract measured by <see cref="AnalyzeTelomeres"/>, whatever its
    /// length. Repeats in the wrong orientation at an end (e.g. TTAGGG at the 5' end) are no telomere and are reported.
    /// </para>
    /// </remarks>
    /// <param name="sequence">Chromosome sequence, case-insensitive. Null or empty → no arrays.</param>
    /// <param name="telomereRepeat">Repeat unit in 3'-end orientation, A/C/G/T only.</param>
    /// <param name="minRepeats">Minimum number of exact units (≥ 1).</param>
    /// <param name="penalty">Score penalty of a k-mer that is no rotation (≥ 1).</param>
    /// <param name="variantRepeats">Variant units that count as rotations too, see <see cref="AnalyzeTelomeres"/>.</param>
    /// <returns>Arrays by start position.</returns>
    /// <exception cref="ArgumentException">Invalid repeat or variant, see <see cref="AnalyzeTelomeres"/>.</exception>
    /// <exception cref="ArgumentOutOfRangeException"><paramref name="minRepeats"/> or <paramref name="penalty"/> &lt; 1.
    /// </exception>
    public static IReadOnlyList<InterstitialTelomericRepeat> FindInterstitialTelomericRepeats(
        string sequence,
        string telomereRepeat = HumanTelomereRepeat,
        int minRepeats = 4,
        int penalty = 1,
        IReadOnlyCollection<string>? variantRepeats = null)
    {
        ArgumentOutOfRangeException.ThrowIfLessThan(minRepeats, 1);
        ArgumentOutOfRangeException.ThrowIfLessThan(penalty, 1);
        var units = ValidateTelomereRepeats(telomereRepeat, variantRepeats);
        if (string.IsNullOrEmpty(sequence))
            return [];

        sequence = SequenceCase.ToUpperAscii(sequence);
        var ends = AnalyzeTelomeres("", sequence, telomereRepeat, searchLength: sequence.Length, penalty: penalty,
            variantRepeats: variantRepeats);
        int threePrimeStart = sequence.Length - ends.TelomereLength3Prime;

        var arrays = FindArrays(sequence, units, '+', penalty).Where(a => a.End <= threePrimeStart);
        var reverseUnits = units.ConvertAll(DnaSequence.GetReverseComplementString);
        if (!Rotations(units).SetEquals(Rotations(reverseUnits)))
        {
            arrays = arrays.Concat(
                FindArrays(sequence, reverseUnits, '-', penalty).Where(a => a.Start >= ends.TelomereLength5Prime));
        }

        return arrays.Where(a => a.RepeatCount >= minRepeats).OrderBy(a => a.Start).ThenBy(a => a.End).ToList();
    }

    private static IEnumerable<InterstitialTelomericRepeat> FindArrays(
        string sequence, List<string> units, char strand, int penalty)
    {
        int k = units[0].Length;
        foreach (var segment in MaximalHitSegments(sequence, k, Rotations(units), penalty))
        {
            int kmers = segment.LastHit - segment.FirstHit + 1;
            int end = segment.LastHit + k;
            yield return new InterstitialTelomericRepeat(
                segment.FirstHit, end, strand, CountUnits(sequence.AsSpan(segment.FirstHit, end - segment.FirstHit), units[0]),
                segment.Hits / (double)kmers);
        }

        static int CountUnits(ReadOnlySpan<char> array, string unit)
        {
            int count = 0;
            for (int i = array.IndexOf(unit); i >= 0; i = array.IndexOf(unit))
            {
                count++;
                array = array[(i + unit.Length)..];
            }

            return count;
        }
    }

    /// <summary>Scored k-mer range. Before and After are the cumulative scores in front of and behind it.</summary>
    /// <param name="Previous">Index of the nearest earlier candidate with a smaller Before, or −1.</param>
    private readonly record struct HitSegment(int FirstHit, int LastHit, int Hits, long Before, long After, int Previous);

    // Linear-time algorithm of Ruzzo & Tompa (1999) for all maximal scoring segments.
    private static IEnumerable<HitSegment> MaximalHitSegments(string sequence, int k, HashSet<string> kmers, int penalty)
    {
        var lookup = kmers.GetAlternateLookup<ReadOnlySpan<char>>();
        var candidates = new List<HitSegment>();
        long score = 0;
        for (int i = 0; i <= sequence.Length - k; i++)
        {
            if (!lookup.Contains(sequence.AsSpan(i, k)))
            {
                score -= penalty;
                continue;
            }

            var current = new HitSegment(i, i, 1, score, score + 1, -1);
            score++;
            int previous = candidates.Count - 1;
            while (true)
            {
                while (previous >= 0 && candidates[previous].Before >= current.Before)
                    previous = candidates[previous].Previous;

                if (previous < 0)
                {
                    // Nothing before can be extended any more: all of it is final.
                    foreach (HitSegment final in candidates)
                        yield return final;
                    candidates.Clear();
                    candidates.Add(current);
                    break;
                }

                HitSegment left = candidates[previous];
                if (left.After >= current.After)
                {
                    candidates.Add(current with { Previous = previous });
                    break;
                }

                // Hits between the two follow from the score: hits − penalty · misses = After − Before.
                long length = current.LastHit - left.FirstHit + 1;
                long hits = (current.After - left.Before + penalty * length) / (penalty + 1);
                current = new HitSegment(left.FirstHit, current.LastHit, (int)hits, left.Before, current.After, -1);
                candidates.RemoveRange(previous, candidates.Count - previous);
                previous = left.Previous;
            }
        }

        foreach (HitSegment final in candidates)
            yield return final;
    }
}
