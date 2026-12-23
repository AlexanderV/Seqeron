using System.Text.Json.Serialization;

namespace Seqeron.Genomics.Chromosome;

public static partial class ChromosomeAnalyzer
{
    #region Cytogenetic Bands

    /// <summary>
    /// Mean GC content of the Giemsa-dark bands of each staining intensity (Niimura &amp; Gojobori 2002: 36.5, 38.0, 40.3 and
    /// 41.8 % for solid black, light black, dark gray and light gray), with the UCSC cytoBand names of the four levels.
    /// </summary>
    private static readonly (string Stain, double MeanGc)[] DarkStains =
        [("gpos100", 0.365), ("gpos75", 0.380), ("gpos50", 0.403), ("gpos25", 0.418)];

    /// <summary>
    /// Cytogenetic band (G-band).
    /// </summary>
    /// <param name="Chromosome">Chromosome name as given.</param>
    /// <param name="Start">0-based start.</param>
    /// <param name="End">0-based end, exclusive.</param>
    /// <param name="Name">Chromosome name, arm and number of the band counted from the centromere (1p1, 1p2, …; 1q1, …),
    /// "1cen" for the centromere, or "" when the centromere position is not known.</param>
    /// <param name="Stain">UCSC cytoBand colour: gpos100, gpos75, gpos50 or gpos25 (dark), gneg (light), acen
    /// (centromere).</param>
    /// <param name="GcContent">GC fraction of the A/C/G/T bases of the band; NaN for a centromere without any.</param>
    public readonly record struct CytogeneticBand(
        string Chromosome,
        int Start,
        int End,
        string Name,
        string Stain,
        [property: JsonNumberHandling(JsonNumberHandling.AllowNamedFloatingPointLiterals)] double GcContent);

    /// <summary>
    /// Predicts the G-band pattern of a chromosome from its sequence by "in silico chromosome staining" (Niimura Y,
    /// Gojobori T (2002), PNAS 99:797-802, PMC117385).
    /// </summary>
    /// <remarks>
    /// <para>A position is Giemsa-dark when the GC content of a local window around it is lower than that of a regional
    /// window, and light otherwise: dark bands are GC-poor relative to their flanks, not below a fixed GC content. The
    /// default windows, 2.5 and 9.3 Mb moved in steps of 10 kb, are the published optimum for human 850-level bands. Each arm is
    /// stained by itself; windows are cut at its ends, and N does not count.</para>
    /// <para>The intensity of a dark band is the level whose published mean GC content is closest to that of the band. The means
    /// are human.</para>
    /// <para>Not called are positions with no A/C/G/T in the local window (large assembly gaps) and positions whose two windows
    /// both hold the whole arm: there is no contrast in an arm of up to half the local window, and little in one of a
    /// few Mb.</para>
    /// <para>Agreement with the UCSC cytoBand track on GRCh38: 71.8 % of the euchromatic sequence gets the right dark/light
    /// call (Cohen's kappa 0.43; 50 % for shuffled sequence), and 54 % of the correctly dark sequence the right one of the four
    /// intensities, 94 % the right or a neighbouring one. It is weakest at chromosome ends and for bands shorter than the local
    /// window.</para>
    /// <para>Numbers count the predicted bands outwards from the centromere, dark and light alike, which is the ISCN direction.
    /// They are not ISCN band designations: those number bands within regions set by cytological landmarks, which a
    /// sequence does not show.</para>
    /// </remarks>
    /// <param name="chromosomeName">Name copied into the result and the band names.</param>
    /// <param name="sequence">Chromosome sequence from the short-arm end, case-insensitive. Null or empty → no bands.</param>
    /// <param name="centromereStart">0-based start of the centromere. Null: position not known, the sequence is stained as one arm
    /// and the bands have no names. 0 with a centromere of length 0: telocentric, one long arm.</param>
    /// <param name="centromereEnd">0-based end of the centromere, exclusive; null for a point at
    /// <paramref name="centromereStart"/>. The interval is reported as "acen" and left out of the staining.</param>
    /// <param name="localWindow">Local window in bp.</param>
    /// <param name="regionalWindow">Regional window in bp, longer than the local window.</param>
    /// <param name="step">Distance of neighbouring windows in bp, at most the local window. Band borders are multiples of it from
    /// the start of the arm.</param>
    /// <returns>Bands by start position. Neighbouring bands touch except where nothing is called.</returns>
    /// <exception cref="ArgumentOutOfRangeException">The centromere is not inside the sequence, or a window or the step is out of
    /// range.</exception>
    /// <exception cref="ArgumentException"><paramref name="centromereEnd"/> without <paramref name="centromereStart"/>.
    /// </exception>
    public static IReadOnlyList<CytogeneticBand> PredictGBands(
        string chromosomeName,
        string sequence,
        int? centromereStart = null,
        int? centromereEnd = null,
        int localWindow = 2_500_000,
        int regionalWindow = 9_300_000,
        int step = 10_000)
    {
        ArgumentOutOfRangeException.ThrowIfNegativeOrZero(localWindow);
        ArgumentOutOfRangeException.ThrowIfLessThanOrEqual(regionalWindow, localWindow);
        ArgumentOutOfRangeException.ThrowIfNegativeOrZero(step);
        ArgumentOutOfRangeException.ThrowIfGreaterThan(step, localWindow);
        if (centromereEnd.HasValue && !centromereStart.HasValue)
            throw new ArgumentException("A centromere end needs a centromere start.", nameof(centromereEnd));
        if (string.IsNullOrEmpty(sequence))
            return [];

        if (centromereStart is not { } start)
            return StainArm(0, sequence.Length).ConvertAll(b => NameBand(b, ""));

        int end = centromereEnd ?? start;
        if (start < 0 || start > sequence.Length)
            throw new ArgumentOutOfRangeException(nameof(centromereStart), start, "Must be inside the sequence.");
        if (end < start || end > sequence.Length)
            throw new ArgumentOutOfRangeException(nameof(centromereEnd), end, "Must be between the centromere start and the sequence end.");

        var shortArm = StainArm(0, start);
        var longArm = StainArm(end, sequence.Length);
        var bands = new List<CytogeneticBand>();
        bands.AddRange(shortArm.Select((b, i) => NameBand(b, $"{chromosomeName}p{shortArm.Count - i}")));
        if (end > start)
        {
            var (gc, valid) = sequence.AsSpan(start, end - start).CountGcAndValidNucleotides();
            bands.Add(new CytogeneticBand(chromosomeName, start, end, $"{chromosomeName}cen", "acen", gc / (double)valid));
        }

        bands.AddRange(longArm.Select((b, i) => NameBand(b, $"{chromosomeName}q{i + 1}")));
        return bands;

        CytogeneticBand NameBand((int Start, int End, bool IsDark, double Gc) band, string name) => new(
            chromosomeName, band.Start, band.End, name,
            band.IsDark ? DarkStains.MinBy(s => Math.Abs(s.MeanGc - band.Gc)).Stain : "gneg",
            band.Gc);

        List<(int Start, int End, bool IsDark, double Gc)> StainArm(int armStart, int armEnd)
        {
            var local = new SlidingGcWindow(sequence, armStart, armEnd);
            var regional = new SlidingGcWindow(sequence, armStart, armEnd);
            var stained = new List<(int Start, int End, bool IsDark, double Gc)>();
            bool? previous = null;
            for (long position = armStart; position < armEnd; position += step)
            {
                long centre = position + step / 2;
                local.MoveTo(centre - localWindow / 2, centre + localWindow / 2);
                regional.MoveTo(centre - regionalWindow / 2, centre + regionalWindow / 2);

                bool? isDark = local.Valid == 0 || local.Length == regional.Length
                    ? null
                    : local.Gc * regional.Valid < regional.Gc * local.Valid;
                int stepEnd = (int)Math.Min(position + step, armEnd);
                if (isDark == previous && isDark.HasValue)
                    stained[^1] = stained[^1] with { End = stepEnd };
                else if (isDark.HasValue)
                    stained.Add(((int)position, stepEnd, isDark.Value, double.NaN));
                previous = isDark;
            }

            // A band inside a gap, called from the bases beside it, says nothing about a real sequence.
            return stained
                .Select(b => (Band: b, Count: sequence.AsSpan(b.Start, b.End - b.Start).CountGcAndValidNucleotides()))
                .Where(x => x.Count.ValidCount > 0)
                .Select(x => x.Band with { Gc = x.Count.GcCount / (double)x.Count.ValidCount })
                .ToList();
        }
    }

    /// <summary>GC count of a window that only moves forward, cut at the ends of an arm.</summary>
    private sealed class SlidingGcWindow
    {
        private readonly string _sequence;
        private readonly int _armStart;
        private readonly int _armEnd;
        private int _start;
        private int _end;

        internal SlidingGcWindow(string sequence, int armStart, int armEnd)
        {
            (_sequence, _armStart, _armEnd) = (sequence, armStart, armEnd);
            _start = _end = armStart;
        }

        internal long Gc { get; private set; }
        internal long Valid { get; private set; }
        internal int Length => _end - _start;

        internal void MoveTo(long start, long end)
        {
            int newStart = (int)Math.Clamp(start, _armStart, _armEnd), newEnd = (int)Math.Clamp(end, _armStart, _armEnd);
            Count(_end, newEnd, 1);
            Count(_start, newStart, -1);
            (_start, _end) = (newStart, newEnd);
        }

        private void Count(int from, int to, int sign)
        {
            var (gc, valid) = _sequence.AsSpan(from, to - from).CountGcAndValidNucleotides();
            Gc += sign * gc;
            Valid += sign * valid;
        }
    }

    #endregion
}
