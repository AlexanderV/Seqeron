using System.Text;
using Seqeron.Genomics.Infrastructure;

namespace Seqeron.Genomics.Analysis;

// metapredict domain decomposition (idptools/metapredict 3.1.1, MIT, metapredict/backend/domain_definition.py `get_domains`, whose
// Cython twin backend/cython/domain_definition.pyx is line-for-line the same algorithm; both were run and asserted identical on the
// 160 oracle cases): the per-residue disorder score is Savitzky-Golay smoothed (cubic, window 2*minimum_IDR_size made odd, scipy
// mode 'interp'), clipped to [0, 1], binarised at the threshold, gaps of up to `gap_closure` residues between disordered stretches
// are filled, disordered stretches shorter than `minimum_IDR_size` are removed (by the reference's own string replacement, kept
// bug-compatible), the remaining gaps are re-evaluated with relaxed thresholds (0.75 / 0.35 / 0.25 x threshold for gaps shorter than
// minimum_folded_domain / 35 / 20) and adjacent disordered domains are merged.
public static partial class DisorderPredictor
{
    /// <summary>A half-open residue interval <c>[Start, End)</c> (0-based, Python slicing) of a disordered region or folded domain.</summary>
    public readonly record struct DomainInterval(int Start, int End);

    /// <summary>
    /// Result of the metapredict domain decomposition: the per-residue <paramref name="Scores"/> that were decomposed, the smoothed score
    /// used for the boundaries (<c>get_domains()[0]</c>), the disordered regions (IDRs) and the folded domains; the two interval sets are
    /// complementary and cover the sequence.
    /// </summary>
    public sealed record DisorderDomainsResult(double[] Scores, double[] SmoothedScores, IReadOnlyList<DomainInterval> Disordered, IReadOnlyList<DomainInterval> Folded);

    /// <summary>
    /// Disordered regions and folded domains from a per-residue disorder score (<c>metapredict.predict_disorder_domains_from_external_scores</c>;
    /// the decomposition behind <c>predict_disorder_domains</c>). Evaluated in double precision on the scores as given; the smoothing
    /// weights are solved by <see cref="StatisticsHelper.SavitzkyGolayWeights"/>, so a smoothed value that lies within about 1e-15 of
    /// the threshold (e.g. a constant profile exactly at the threshold) can fall on the other side than scipy's rounding puts it.
    /// </summary>
    /// <param name="scores">Per-residue disorder scores (any predictor; metapredict's own are rounded to 4 decimals before this step).</param>
    /// <param name="disorderThreshold">Residues scoring above it can belong to an IDR, in [0, 1] (metapredict default 0.5 for external scores, 0.42 for V1).</param>
    /// <param name="minimumIdrSize">Shortest possible IDR (hard limit), also sets the smoothing window 2 x size (default 12).</param>
    /// <param name="minimumFoldedDomain">Gaps shorter than this are re-evaluated with the relaxed threshold (not a hard limit; default 50).</param>
    /// <param name="gapClosure">Largest gap between two disordered stretches that is closed (default 10).</param>
    /// <param name="overrideFoldedDomainMinSize">Use <paramref name="minimumFoldedDomain"/> instead of the fixed 35 / 20 residue limits of the relaxed re-evaluation.</param>
    /// <exception cref="ArgumentException"><paramref name="scores"/> is null or empty.</exception>
    /// <exception cref="ArgumentOutOfRangeException">A score or the threshold is not finite, the threshold is outside [0, 1], or a size is negative.</exception>
    public static DisorderDomainsResult PredictDisorderDomains(IReadOnlyList<double> scores, double disorderThreshold = 0.5, int minimumIdrSize = 12,
        int minimumFoldedDomain = 50, int gapClosure = 10, bool overrideFoldedDomainMinSize = false)
    {
        ArgumentNullException.ThrowIfNull(scores);
        if (scores.Count == 0) throw new ArgumentException("Scores cannot be empty.", nameof(scores));
        ArgumentGuard.ThrowIfNotFinite(disorderThreshold);
        if (disorderThreshold is < 0.0 or > 1.0)
            throw new ArgumentOutOfRangeException(nameof(disorderThreshold), disorderThreshold, "The disorder threshold must lie in [0, 1].");
        ArgumentOutOfRangeException.ThrowIfNegative(minimumIdrSize);
        ArgumentOutOfRangeException.ThrowIfNegative(minimumFoldedDomain);
        ArgumentOutOfRangeException.ThrowIfNegative(gapClosure);

        var disorder = new double[scores.Count];
        for (int i = 0; i < disorder.Length; i++)
        {
            if (!double.IsFinite(scores[i]))
                throw new ArgumentOutOfRangeException(nameof(scores), scores[i], $"Score {i} is not finite.");
            disorder[i] = scores[i];
        }

        var smoothed = Smooth(disorder, minimumIdrSize);
        var (idrs, folded) = BuildDomains(smoothed, disorderThreshold, minimumIdrSize, minimumFoldedDomain, gapClosure, overrideFoldedDomainMinSize);
        return new DisorderDomainsResult(disorder, smoothed, idrs, folded);
    }

    /// <summary>
    /// <c>metapredict.predict_disorder_domains(sequence, ...)</c>: the network's disorder score (<see cref="PredictMetapredict"/>, rounded to 4
    /// decimals in single precision as <c>predict()</c> does by default) decomposed by <see cref="PredictDisorderDomains"/>.
    /// </summary>
    /// <param name="sequence">Protein sequence of the 20 standard amino acids (case-insensitive).</param>
    /// <param name="network">The caller's disorder network (<see cref="MetapredictNetwork.LoadFromPath(string, MetapredictVersion)"/>).</param>
    /// <param name="disorderThreshold">Null: the network's <see cref="MetapredictNetwork.DefaultThreshold"/> (0.42 for V1, 0.5 for V2/V3).</param>
    /// <param name="normalized">Clip the network output to [0, 1] before decomposing (metapredict default).</param>
    /// <exception cref="ArgumentException">The sequence is null/empty or has a non-standard residue, or the network is a pLDDT network.</exception>
    public static DisorderDomainsResult PredictMetapredictDomains(string sequence, MetapredictNetwork network, double? disorderThreshold = null, int minimumIdrSize = 12,
        int minimumFoldedDomain = 50, int gapClosure = 10, bool normalized = true)
    {
        var scores = PredictMetapredict(sequence, network, normalized);
        for (int i = 0; i < scores.Length; i++) scores[i] = RoundToFourDecimalsSingle(scores[i]);
        return PredictDisorderDomains(scores, disorderThreshold ?? network.DefaultThreshold, minimumIdrSize, minimumFoldedDomain, gapClosure);
    }

    // get_domains(): scipy.signal.savgol_filter(disorder, window, 3) [mode 'interp'] then np.clip(0, 1).
    private static double[] Smooth(double[] disorder, int minimumIdrSize)
    {
        int order = 3;
        int window = 2 * minimumIdrSize;
        if (window <= order) window = order + 2;
        if (disorder.Length <= window) window = disorder.Length;      // the reference warns and shrinks the window to the sequence length
        if (window % 2 == 0) window--;
        if (order >= window) order = window - 1;
        var smoothed = StatisticsHelper.SavitzkyGolayFilter(disorder, window / 2, window / 2, order, 0, SavitzkyGolayEdgeMode.Interp);
        for (int i = 0; i < smoothed.Length; i++) smoothed[i] = Math.Clamp(smoothed[i], 0.0, 1.0);
        return smoothed;
    }

    // build_domains_from_values() (pure-Python and Cython versions agree).
    private static (DomainInterval[] Idrs, DomainInterval[] Folded) BuildDomains(double[] values, double threshold, int minimumIdr, int minimumFolded, int gapClosure, bool overrideMin)
    {
        int n = values.Length;
        int foldedMin1 = overrideMin ? minimumFolded : 35, foldedMin2 = overrideMin ? minimumFolded : 20;
        var b = new int[n];
        for (int i = 0; i < n; i++) b[i] = values[i] > threshold ? 1 : 0;

        if (n < minimumIdr || n < 3 * gapClosure + 1)
        {
            // too short to decompose: one IDR if the fraction of disordered residues reaches the threshold, else one folded domain
            double fraction = (double)b.Sum() / n;
            return fraction >= threshold ? (new[] { new DomainInterval(0, n) }, Array.Empty<DomainInterval>()) : (Array.Empty<DomainInterval>(), new[] { new DomainInterval(0, n) });
        }

        // Part 1: close gaps of g = 1..gapClosure residues between two stretches of g disordered residues
        for (int g = 1; g <= gapClosure; g++)
        {
            int i = 0;
            while (true)
            {
                int p1 = i, p2 = i + g, p3 = i + 2 * g, p4 = i + 3 * g;
                int window = Sum(b, p1, p4);
                if (window == 0) i = p4;
                else if (window == 3 * g) i = p3;                     // jump to p3 (not p4): keeps the positions needed for filling
                else
                {
                    if (Sum(b, p1, p2) == g && Sum(b, p3, p4) == g)
                        for (int k = p2; k < p3; k++) b[k] = 1;
                    i++;
                }
                if (i + 3 * g >= n) break;
            }
        }

        // Part 2: remove IDRs shorter than minimum_IDR_size with the reference's own '-0110-' string replacement (n.b. one pass per length,
        // non-overlapping, left to right; e.g. '01010' keeps its middle 1) so the output is bug-compatible with metapredict
        var sb = new StringBuilder(n + 2).Append('-');
        foreach (int x in b) sb.Append(x == 1 ? '1' : '0');
        string s = sb.Append('-').ToString();
        for (int len = 1; len <= minimumIdr; len++)
        {
            string ones = new('1', len), zeros = new('0', len);
            s = s.Replace("0" + ones + "0", "0" + zeros + "0", StringComparison.Ordinal);
            s = s.Replace("-" + ones + "0", "-" + zeros + "0", StringComparison.Ordinal);
            s = s.Replace("0" + ones + "-", "0" + zeros + "-", StringComparison.Ordinal);
            s = s.Replace("-" + ones + "-", "-" + zeros + "-", StringComparison.Ordinal);
        }
        for (int i = 1; i < s.Length - 1; i++) b[i - 1] = s[i] - '0';

        // Part 3: boundaries of the disordered stretches and of the gaps between them
        var domains = new List<(int Start, int End)>();
        var gaps = new List<(int Start, int End)>();
        bool inside = b[0] == 1;
        int start = 0, gapStart = inside ? -1 : 0;
        for (int idx = 0; idx < n; idx++)
        {
            if (b[idx] == 1)
            {
                if (inside) continue;
                gaps.Add((gapStart, idx));
                inside = true;
                start = idx;
            }
            else if (inside)
            {
                inside = false;
                domains.Add((start, idx));
                gapStart = idx;
            }
        }
        if (inside) domains.Add((start, n)); else gaps.Add((gapStart, n));

        // Part 4: re-evaluate the gaps with relaxed thresholds (coiled coils look less disordered inside IDRs)
        var realGaps = new List<DomainInterval>();
        foreach (var (gs, ge) in gaps)
        {
            int length = ge - gs;
            if ((length < minimumFolded && Mean(values, gs, ge) > threshold * 0.75)
                || (length < foldedMin1 && Mean(values, gs, ge) > threshold * 0.35)
                || (length < foldedMin2 && Mean(values, gs, ge) > threshold * 0.25))
                domains.Add((gs, ge));
            else
                realGaps.Add(new DomainInterval(gs, ge));
        }

        // merge domains that have become adjacent: drop each equal pair of a sorted boundary list (end of one = start of the next)
        var flat = new List<int>();
        foreach (var (a, e) in domains) { flat.Add(a); flat.Add(e); }
        flat.Sort();
        var valid = new List<int>();
        for (int i = 0; i < flat.Count - 1;)
        {
            if (flat[i] == flat[i + 1]) i += 2;
            else valid.Add(flat[i++]);
        }
        if (flat.Count > 0) valid.Add(flat[^1]);
        var merged = new List<DomainInterval>();
        for (int i = 0; i + 1 < valid.Count; i += 2) merged.Add(new DomainInterval(valid[i], valid[i + 1]));
        return (merged.ToArray(), realGaps.ToArray());
    }

    // numpy slice sum: indices past the end are ignored.
    private static int Sum(int[] b, int from, int to)
    {
        int sum = 0;
        for (int i = from; i < Math.Min(to, b.Length); i++) sum += b[i];
        return sum;
    }

    private static double Mean(double[] values, int from, int to)
    {
        double sum = 0;
        for (int i = from; i < to; i++) sum += values[i];
        return sum / (to - from);
    }
}
