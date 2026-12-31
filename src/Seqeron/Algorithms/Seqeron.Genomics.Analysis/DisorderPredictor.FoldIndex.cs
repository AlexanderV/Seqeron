using Seqeron.Genomics.Infrastructure;

namespace Seqeron.Genomics.Analysis;

// FoldIndex / charge-hydropathy predictor of natively unfolded regions (Uversky, Gillespie & Fink 2000 Proteins 41:415-427,
// doi:10.1002/1097-0134(20001115)41:3<415::AID-PROT130>3.0.CO;2-7; server: Prilusky et al. 2005 Bioinformatics 21:3435-3438,
// doi:10.1093/bioinformatics/bti537). A sequence is "intrinsically unfolded" when its mean net charge <R> (absolute value of the
// mean of +1 K/R, -1 D/E, 0 else, pH 7) is above the boundary of the Uversky plot, <R> > 2.785 <H> - 1.151, <H> being the mean
// Kyte-Doolittle hydropathy rescaled to 0-1; FoldIndex = 2.785 <H> - |<R>| - 1.151 per sliding window (default 51), negative =
// unfolded. Reference implementation: the FoldIndex block (lines 687-744) of Sherlocc 1.0 sherlocc.pl (Chartier, Gaudreault &
// Najmanovich 2012; github.com/mtthchrtr/sherlocc commit b3b4d15), the oracle of tests/.../Disorder/foldindex_sherlocc_oracle.tsv
// (tools/review/oracles/B15/foldindex/). No weights or licences are involved: the method has two constants and the canonical
// Kyte-Doolittle table (ProteinPhysicochemistry.KyteDoolittle).
public static partial class DisorderPredictor
{
    /// <summary>The slope of the Uversky charge-hydropathy boundary (<c>&lt;R&gt; = 2.785 &lt;H&gt; - 1.151</c>).</summary>
    public const double FoldIndexSlope = 2.785;

    /// <summary>The intercept of the Uversky charge-hydropathy boundary.</summary>
    public const double FoldIndexIntercept = 1.151;

    /// <summary>
    /// Result of <see cref="PredictFoldIndex"/>: the window, the per-residue FoldIndex of the window centred on each residue
    /// (<see cref="double.NaN"/> where the window does not fit, Sherlocc's "na") and the unfolded regions (runs of negative score,
    /// 0-based half-open residue intervals).
    /// </summary>
    public sealed record FoldIndexResult(int Window, double[] Scores, IReadOnlyList<DomainInterval> Unfolded);

    /// <summary>
    /// FoldIndex of every sliding window of a protein (Prilusky 2005 server; the FoldIndex block of Sherlocc's <c>sherlocc.pl</c>).
    /// </summary>
    /// <param name="sequence">Protein sequence of the 20 standard amino acids (case-insensitive).</param>
    /// <param name="window">Window size (the server and Sherlocc default: 51). An even window is placed as Sherlocc does:
    /// <c>(window - 1) / 2</c> residues (rounded down) on the right of the centre, the rest on the left.</param>
    /// <param name="sherloccRounding">Reproduce Sherlocc's output exactly: hydropathy rescaled and rounded to the three decimals of its
    /// table, window means and the final value printed with <c>%.3f</c> (Perl, exact decimal rounding). Default false: unrounded
    /// Uversky formula on <c>(KD + 4.5) / 9</c>, which differs from Sherlocc by less than 0.004.</param>
    /// <param name="minimumUnfoldedLength">Shortest reported unfolded region, in window centres (default 1: every run of negative values;
    /// Sherlocc's "conservative" intervals are longer than 25, i.e. 26).</param>
    /// <exception cref="ArgumentException">The sequence is null/empty or has a non-standard residue.</exception>
    /// <exception cref="ArgumentOutOfRangeException"><paramref name="window"/> or <paramref name="minimumUnfoldedLength"/> is below 1.</exception>
    public static FoldIndexResult PredictFoldIndex(string sequence, int window = 51, bool sherloccRounding = false, int minimumUnfoldedLength = 1)
    {
        ArgumentException.ThrowIfNullOrEmpty(sequence);
        ArgumentOutOfRangeException.ThrowIfLessThan(window, 1);
        ArgumentOutOfRangeException.ThrowIfLessThan(minimumUnfoldedLength, 1);

        int n = sequence.Length;
        var hydro = new double[n];
        var charge = new int[n];
        for (int i = 0; i < n; i++)
        {
            char aa = SequenceCase.ToUpperAscii(sequence[i]);
            if (!ProteinPhysicochemistry.KyteDoolittle.TryGetValue(aa, out double kd))
                throw new ArgumentException($"Invalid amino acid detected: {aa}", nameof(sequence));
            double h = (kd + 4.5) / 9.0;
            hydro[i] = sherloccRounding ? RoundPerl3(h) : h;
            charge[i] = ResidueCharge(aa);
        }

        int right = (window - 1) / 2, left = window - 1 - right;
        var scores = new double[n];
        Array.Fill(scores, double.NaN);
        for (int x = left; x < n - right; x++)
        {
            double hydroSum = 0;
            int chargeSum = 0;
            for (int i = x - left; i <= x + right; i++)
            {
                hydroSum += hydro[i];
                chargeSum += charge[i];
            }
            double meanHydro = hydroSum / window, meanCharge = Math.Abs(chargeSum) / (double)window;
            if (sherloccRounding)
            {
                meanHydro = RoundPerl3(meanHydro);
                meanCharge = RoundPerl3(meanCharge);
            }
            double value = FoldIndexSlope * meanHydro - meanCharge - FoldIndexIntercept;
            scores[x] = sherloccRounding ? RoundPerl3(value) : value;
        }

        var unfolded = new List<DomainInterval>();
        int runStart = -1;
        for (int x = 0; x <= n; x++)
        {
            bool negative = x < n && scores[x] < 0;
            if (negative && runStart < 0) runStart = x;
            else if (!negative && runStart >= 0)
            {
                if (x - runStart >= minimumUnfoldedLength) unfolded.Add(new DomainInterval(runStart, x));
                runStart = -1;
            }
        }
        return new FoldIndexResult(window, scores, unfolded);
    }

    // Net charge at pH 7 as Sherlocc's %charge: K, R +1; D, E -1; everything else (H included) 0.
    private static int ResidueCharge(char aa)
    {
        if (aa is 'K' or 'R') return 1;
        return aa is 'D' or 'E' ? -1 : 0;
    }

    // Perl sprintf("%.3f", v) read back (exact decimal rounding of the binary value).
    private static double RoundPerl3(double value) => double.Parse(PerlNumberFormat.FixedSigned(value, 3), System.Globalization.CultureInfo.InvariantCulture);
}
