using System.Globalization;

namespace Seqeron.Genomics.Annotation;

public static partial class SpliceSitePredictor
{
    #region U12 vs U2 intron typing (data-driven log-likelihood-ratio model, B11 F63)

    // Model: U12 vs U2 log-likelihood ratios in bits, trained clean-room from the counts of the IAOD human
    // intron collection (Moyer, Larue, Hershberger, Roy & Padgett 2020, NAR 48:7066, doi:10.1093/nar/gkaa464,
    // CC-BY): 681 U12 introns and a fixed-seed random subset of 30,000 U2 introns (GRCh38). Provenance, the
    // training/cross-validation procedure and the NOTICE are in Data/u12_typing_model.LICENSE.md; the
    // generator is docs/Evidence/SPLICE-PREDICT-001/u12_train.py.
    //  - 5' ss: position matrices over the first 12 intron nucleotides, score = sum log2(f_U12 / f_U2).
    //  - Branch site: 9-nt matrix learned by EM from the unlabelled 8-21 nt window (seed UUCCUUAAC only),
    //    score = max over the 14 placements of sum log2(f_U12 / f_bg), bg = U2 composition of the window.
    //  - Typing: U12 iff donor bits > DonorBits AND branch bits > BranchBits (thresholds chosen on held-out
    //    5-fold cross-validation data at >= 99.99% specificity on U2 introns).
    private const int U12DonorWindowLength = 12;
    private const int U12BranchMotifLength = 9;
    private const int U12BranchToAcceptorMinDistance = 8;
    private const int U12BranchToAcceptorMaxDistance = 21;
    // Index of the branch adenosine inside the 9-nt motif (UUCCUUAAC: second A).
    private const int U12BranchSiteBranchIndex = 7;
    private const string U12ModelResourceName = "Seqeron.Genomics.Annotation.Data.u12_typing_model.txt";

    /// <summary>
    /// Decision rule that types an intron as U12-dependent from its two log-likelihood ratios (bits, U12 vs U2):
    /// the intron is U12 iff <c>donor bits &gt; <see cref="DonorBits"/></c> AND
    /// <c>branch-site bits &gt; <see cref="BranchBits"/></c> (strict: a value equal to the threshold is not U12).
    /// </summary>
    /// <param name="DonorBits">Minimum (exclusive) <see cref="U12DonorLogOdds"/>, in bits.</param>
    /// <param name="BranchBits">Minimum (exclusive) <see cref="U12BranchLogOdds"/>, in bits.</param>
    /// <param name="RequireCompatibleTermini">When true (default) only AU-AC and GU-AG introns can be typed U12
    /// (Dietrich, Incorvaia &amp; Padgett 1997); false also accepts AU-AG / GU-AC pairs (about 7% of the annotated
    /// IAOD U12 introns have another terminus pair).</param>
    /// <remarks>
    /// <see cref="Default"/> holds the thresholds derived from the IAOD cross-validation (see
    /// <c>Data/u12_typing_model.LICENSE.md</c>): the maximum-sensitivity pair with at most 3 U2 false positives among 30,000
    /// held-out U2 introns (specificity at least 99.99%); out-of-fold sensitivity about 94% (all U12 introns, no terminus rule).
    /// </remarks>
    public readonly record struct U12TypingThresholds(
        double DonorBits, double BranchBits, bool RequireCompatibleTermini = true)
    {
        /// <summary>Data-derived default thresholds (embedded model).</summary>
        public static U12TypingThresholds Default => U12ModelHolder.Model.DefaultThresholds;

        /// <summary>Thresholds of a named operating point (<see cref="U12TypingPreset"/>).</summary>
        /// <exception cref="ArgumentOutOfRangeException">Undefined preset value.</exception>
        public static U12TypingThresholds FromPreset(U12TypingPreset preset) => preset switch
        {
            U12TypingPreset.Balanced => Default,
            U12TypingPreset.Strict => new U12TypingThresholds(9.0, 6.0),
            _ => throw new ArgumentOutOfRangeException(nameof(preset), preset, "Unknown U12 typing preset."),
        };

        /// <summary>
        /// Legacy-compatible thresholds from a 0-1 site score: both log-odds must exceed
        /// <c>log2(p / (1 - p))</c> (the bits whose <see cref="U12SiteScore"/> is <paramref name="minSiteScore"/>);
        /// 0 accepts any site, 1 accepts none.
        /// </summary>
        public static U12TypingThresholds FromSiteScore(double minSiteScore)
        {
            if (double.IsNaN(minSiteScore))
                throw new ArgumentOutOfRangeException(nameof(minSiteScore), minSiteScore, "Site score must be a number in [0, 1].");
            double bits;
            if (minSiteScore <= 0)
                bits = double.NegativeInfinity;
            else if (minSiteScore >= 1)
                bits = double.PositiveInfinity;
            else
                bits = Math.Log2(minSiteScore / (1.0 - minSiteScore));
            return new U12TypingThresholds(bits, bits);
        }

        /// <summary>
        /// Thresholds from optional overrides: the legacy 0-1 site score (<see cref="FromSiteScore"/>) when given,
        /// else the <paramref name="preset"/> (default <see cref="Default"/>); then the explicit bit thresholds (when given) replace the donor / branch part.
        /// </summary>
        /// <exception cref="ArgumentOutOfRangeException">A site score or a bit threshold is NaN.</exception>
        public static U12TypingThresholds Resolve(
            double? minSiteScore = null, double? donorBits = null, double? branchBits = null,
            bool requireCompatibleTermini = true, U12TypingPreset? preset = null)
        {
            if (donorBits is double nd && double.IsNaN(nd))
                throw new ArgumentOutOfRangeException(nameof(donorBits), donorBits, "Donor bits must be a number.");
            if (branchBits is double nb && double.IsNaN(nb))
                throw new ArgumentOutOfRangeException(nameof(branchBits), branchBits, "Branch bits must be a number.");
            var t = minSiteScore is double p ? FromSiteScore(p) : FromPreset(preset ?? U12TypingPreset.Balanced);
            return t with
            {
                DonorBits = donorBits ?? t.DonorBits,
                BranchBits = branchBits ?? t.BranchBits,
                RequireCompatibleTermini = requireCompatibleTermini,
            };
        }
    }

    /// <summary>Named U12 typing operating points (<see cref="U12TypingThresholds.FromPreset"/>).</summary>
    public enum U12TypingPreset
    {
        /// <summary>Cross-validation operating point (<see cref="U12TypingThresholds.Default"/>: donor &gt; 7.0, branch &gt; 0.75 bits;
        /// out-of-fold sensitivity 94.0%, 2 false positives in 30,000 U2 introns).</summary>
        Balanced = 0,

        /// <summary>Fewer U12-like decoys in raw donor x acceptor scans: donor &gt; 9, branch &gt; 6 bits
        /// (measured out-of-fold sensitivity 78.9%).</summary>
        Strict = 1,
    }

    /// <summary>
    /// Monotone map of a U12 log-likelihood ratio (bits) to a 0-1 site score:
    /// <c>2^b / (1 + 2^b)</c>, the posterior probability of U12 at equal prior (same map as the MaxEntScan
    /// confidence of <see cref="FindDonorSites(string, double, bool, DonorScoringModel, ShapiroSenapathyCategory)"/>).
    /// </summary>
    public static double U12SiteScore(double bits) => 1.0 / (1.0 + Math.Pow(2.0, -bits));

    private sealed class U12Model
    {
        public double[,] DonorBits { get; }      // [position 0..11, base A C G T] = log2(f_U12 / f_U2)
        public double[,] BranchBits { get; }     // [position 0..8, base] = log2(f_U12 / f_bg)
        public U12TypingThresholds DefaultThresholds { get; }

        public U12Model(double[,] donor, double[,] branch, U12TypingThresholds thresholds)
        {
            DonorBits = donor; BranchBits = branch; DefaultThresholds = thresholds;
        }

        public static U12Model Load()
        {
            var assembly = typeof(SpliceSitePredictor).Assembly;
            using Stream stream = assembly.GetManifestResourceStream(U12ModelResourceName)
                ?? throw new InvalidOperationException($"Embedded U12 typing model '{U12ModelResourceName}' was not found.");
            using var reader = new StreamReader(stream);

            var sections = new Dictionary<string, List<double[]>>(StringComparer.Ordinal);
            var scalars = new Dictionary<string, double>(StringComparer.Ordinal);
            string? current = null;
            string? line;
            while ((line = reader.ReadLine()) is not null)
            {
                if (line.Length == 0 || line[0] == '#')
                    continue;
                if (line[0] == '@')
                {
                    current = line.Substring(1).Split(' ')[0];
                    sections[current] = new List<double[]>();
                    continue;
                }
                string[] parts = line.Split('\t');
                if (current == "thresholds")
                    scalars[parts[0]] = double.Parse(parts[1], CultureInfo.InvariantCulture);
                else
                    sections[current ?? throw new InvalidDataException("U12 model row before section header.")]
                        .Add(parts.Select(p => double.Parse(p, CultureInfo.InvariantCulture)).ToArray());
            }

            var donor = LogRatio(sections["donor_u12"], sections["donor_u2"], U12DonorWindowLength);
            var bgRow = sections["branch_bg"][0];
            var bg = new List<double[]>();
            for (int k = 0; k < U12BranchMotifLength; k++) bg.Add(bgRow);
            var branch = LogRatio(sections["branch_u12"], bg, U12BranchMotifLength);
            return new U12Model(donor, branch, new U12TypingThresholds(scalars["donor_bits"], scalars["branch_bits"]));
        }

        private static double[,] LogRatio(List<double[]> num, List<double[]> den, int rows)
        {
            if (num.Count != rows || den.Count != rows)
                throw new InvalidDataException("Malformed U12 typing model matrix.");
            var m = new double[rows, 4];
            for (int k = 0; k < rows; k++)
                for (int b = 0; b < 4; b++)
                    m[k, b] = Math.Log2(num[k][b] / den[k][b]);
            return m;
        }
    }

    private static class U12ModelHolder
    {
        public static readonly U12Model Model = U12Model.Load();
    }

    // A/C/G/T/U (either case) -> 0..3; -1 otherwise (the shared NucleotideColumn table on the upper-cased base).
    private static int U12BaseIndex(char c) => NucleotideColumn(c is >= 'a' and <= 'z' ? (char)(c - 32) : c);

    /// <summary>
    /// U12-vs-U2 5' splice-site log-likelihood ratio, in bits: <c>sum_k log2(f_U12[k][b_k] / f_U2[k][b_k])</c>
    /// over the first 12 intron nucleotides (positions +1..+12; the GU/AU dinucleotide included).
    /// </summary>
    /// <remarks>
    /// Matrices are the add-0.5 smoothed position frequencies of the 681 IAOD human U12 introns and the
    /// 30,000-intron U2 subset (see <c>Data/u12_typing_model.LICENSE.md</c>). One matrix serves both the GT-AG
    /// and AT-AC subtypes (the first two columns carry the subtype); separate matrices were not better in
    /// cross-validation.
    /// </remarks>
    /// <param name="window">The first 12 intron nucleotides (DNA or RNA, case-insensitive), exactly 12 nt of A/C/G/T/U.</param>
    /// <returns>Bits; positive favours U12.</returns>
    /// <exception cref="ArgumentNullException"><paramref name="window"/> is <c>null</c>.</exception>
    /// <exception cref="ArgumentException"><paramref name="window"/> is not exactly 12 nt or has a non-A/C/G/T/U character.</exception>
    public static double U12DonorLogOdds(string window)
    {
        ArgumentNullException.ThrowIfNull(window);
        if (window.Length != U12DonorWindowLength)
            throw new ArgumentException($"The U12 donor window must be exactly {U12DonorWindowLength} nt.", nameof(window));
        return U12DonorBitsAt(window, 0)
            ?? throw new ArgumentException("The U12 donor window contains a non-A/C/G/T/U character.", nameof(window));
    }

    /// <summary>
    /// U12-vs-U2 branch-site log-likelihood ratio, in bits: the maximum, over the 14 placements whose branch
    /// adenosine lies 8-21 nt upstream of the last intron nucleotide (Levine &amp; Durbin 2001), of
    /// <c>sum_k log2(f_U12[k][b_k] / f_bg[b_k])</c> for the 9-nt branch-site matrix (consensus UUCCUUAAC,
    /// learned by EM from the IAOD U12 introns), background = U2 composition of the window.
    /// </summary>
    /// <param name="window">The 3' end of the intron: ends with the last intron nucleotide (the C/G of AC/AG);
    /// at least 16 nt (the shortest window containing a placement); only the last 29 nt are examined.
    /// DNA or RNA, case-insensitive.</param>
    /// <returns>Bits; positive favours U12.</returns>
    /// <exception cref="ArgumentNullException"><paramref name="window"/> is <c>null</c>.</exception>
    /// <exception cref="ArgumentException"><paramref name="window"/> is shorter than 16 nt or its last 29 nt contain a non-A/C/G/T/U character.</exception>
    public static double U12BranchLogOdds(string window)
    {
        ArgumentNullException.ThrowIfNull(window);
        int minLength = U12BranchToAcceptorMinDistance + U12BranchSiteBranchIndex + 1;
        if (window.Length < minLength)
            throw new ArgumentException($"The U12 branch window must be at least {minLength} nt.", nameof(window));
        int examined = U12BranchToAcceptorMaxDistance + U12BranchSiteBranchIndex + 1;
        int from = Math.Max(0, window.Length - examined);
        for (int i = from; i < window.Length; i++)
            if (U12BaseIndex(window[i]) < 0)
                throw new ArgumentException("The U12 branch window contains a non-A/C/G/T/U character.", nameof(window));
        return U12BranchBitsAt(window, window.Length - 1)!.Value;
    }

    // Donor log-odds of the 12-nt window at 'position'; null when it runs off the sequence or has a non-ACGU base.
    private static double? U12DonorBitsAt(string sequence, int position)
    {
        if (position < 0 || position + U12DonorWindowLength > sequence.Length)
            return null;
        var m = U12ModelHolder.Model.DonorBits;
        double bits = 0;
        for (int k = 0; k < U12DonorWindowLength; k++)
        {
            int b = U12BaseIndex(sequence[position + k]);
            if (b < 0) return null;
            bits += m[k, b];
        }
        return bits;
    }

    // Best branch-site log-odds over the placements whose branch A lies 8-21 nt upstream of lastIntronIndex;
    // placements off the sequence or containing a non-ACGU base are skipped; null when none is scorable.
    private static double? U12BranchBitsAt(string sequence, int lastIntronIndex)
    {
        var m = U12ModelHolder.Model.BranchBits;
        double? best = null;
        for (int d = U12BranchToAcceptorMinDistance; d <= U12BranchToAcceptorMaxDistance; d++)
        {
            int start = lastIntronIndex - d - U12BranchSiteBranchIndex;
            if (start < 0 || start + U12BranchMotifLength > sequence.Length)
                continue;
            double bits = 0;
            bool ok = true;
            for (int k = 0; k < U12BranchMotifLength; k++)
            {
                int b = U12BaseIndex(sequence[start + k]);
                if (b < 0) { ok = false; break; }
                bits += m[k, b];
            }
            if (ok && (best is null || bits > best))
                best = bits;
        }
        return best;
    }

    #endregion
}
