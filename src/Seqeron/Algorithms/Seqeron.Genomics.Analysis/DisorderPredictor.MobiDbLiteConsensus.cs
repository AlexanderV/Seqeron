using System.Text.RegularExpressions;

namespace Seqeron.Genomics.Analysis;

// MobiDB-lite long-disorder consensus (Necci et al. 2021 Bioinformatics 36:5533-5534; Mehdiabadi et al. 2025 Bioinformatics
// 41:btaf297; BioComputingUP/MobiDB-lite main, src/mobidb_lite/consensus.py: predict(), dilate(), erode(),
// merge_long_disordered_regions(), get_regions()).
public static partial class DisorderPredictor
{
    /// <summary>The eight predictors whose agreement defines the MobiDB-lite disorder consensus (<c>_CONSENSUS</c>).</summary>
    public enum MobiDbLitePredictor
    {
        /// <summary>DisEMBL hot loops (<c>disembl-hl</c>); state threshold 0.086.</summary>
        DisEmblHotLoops,
        /// <summary>DisEMBL REM465 (<c>disembl-rem465</c>); threshold 0.5.</summary>
        DisEmblRem465,
        /// <summary>ESpritz-D, DisProt-trained BRNN (<c>espritz-d</c>); threshold 0.5072.</summary>
        EspritzD,
        /// <summary>ESpritz-N, NMR-trained BRNN (<c>espritz-n</c>); threshold 0.3089.</summary>
        EspritzN,
        /// <summary>ESpritz-X, X-ray-trained BRNN (<c>espritz-x</c>); threshold 0.1434.</summary>
        EspritzX,
        /// <summary>GlobPlot (<c>globplot</c>); threshold 0.</summary>
        GlobPlot,
        /// <summary>IUPred 1.0 long (<c>iupred-l</c>); threshold 0.5.</summary>
        IupredLong,
        /// <summary>IUPred 1.0 short (<c>iupred-s</c>); threshold 0.5.</summary>
        IupredShort
    }

    /// <summary>Per-predictor score thresholds turning scores into disorder states (<c>_THRESHOLDS</c>); state = score ≥ threshold.</summary>
    public static IReadOnlyDictionary<MobiDbLitePredictor, double> MobiDbLiteStateThresholds { get; } =
        new Dictionary<MobiDbLitePredictor, double>
        {
            [MobiDbLitePredictor.DisEmblHotLoops] = 0.086,
            [MobiDbLitePredictor.DisEmblRem465] = 0.5,
            [MobiDbLitePredictor.EspritzD] = 0.5072,
            [MobiDbLitePredictor.EspritzN] = 0.3089,
            [MobiDbLitePredictor.EspritzX] = 0.1434,
            [MobiDbLitePredictor.GlobPlot] = 0,
            [MobiDbLitePredictor.IupredLong] = 0.5,
            [MobiDbLitePredictor.IupredShort] = 0.5
        };

    /// <summary>Consensus agreement threshold (<c>_THRESHOLDS["mobidblite"]</c>): at least 5 of 8 predictors (0.625).</summary>
    public const double MobiDbLiteConsensusThreshold = 0.625;

    /// <summary>Minimum length of a reported consensus disordered region (<c>get_regions(min_length = 20)</c>).</summary>
    public const int MobiDbLiteMinRegionLength = 20;

    private const int MobiDbLiteConsensusMorphology = 3;
    private static readonly Regex MobiDbLiteLongRegionMerge = new("1{21,}0{1,10}1{21,}", RegexOptions.Compiled | RegexOptions.CultureInvariant);

    /// <summary>Result of <see cref="PredictMobiDbLiteConsensus"/>.</summary>
    /// <param name="Agreement">Fraction of the used predictors that call each residue disordered (<c>scores["mobidblite"]</c>).</param>
    /// <param name="PredictorsUsed">Number of predictors whose scores entered the agreement.</param>
    /// <param name="States">Per-residue '1' (disordered) / '0' after dilation, erosion and the merge of long IDRs.</param>
    /// <param name="Regions">Consensus IDRs of at least 20 residues (0-based inclusive).</param>
    /// <param name="Subregions">MobiDB-lite disorder-flavor sub-regions (≥ 10 residues) inside the IDRs.</param>
    public sealed record MobiDbLiteConsensusResult(
        double[] Agreement,
        int PredictorsUsed,
        string States,
        IReadOnlyList<(int Start, int End)> Regions,
        IReadOnlyList<FlavorSubregion> Subregions);

    /// <summary>
    /// The MobiDB-lite long-disorder consensus (<c>consensus.py:predict</c>): every predictor's score is turned into a state
    /// with its own threshold (<see cref="MobiDbLiteStateThresholds"/>); a residue is disordered when at least
    /// <see cref="MobiDbLiteConsensusThreshold"/> (5/8) of the predictors agree; mathematical-morphology dilation then erosion
    /// (context 3), merging of IDRs of ≥ 21 residues separated by ≤ 10 ordered ones, and a ≥ 20-residue length filter give the
    /// regions; disorder-flavor sub-regions come from <see cref="PredictFlavorSubregionsMobiDbLite"/>.
    /// </summary>
    /// <remarks>
    /// <para>The scores of the eight predictors are inputs: DisEMBL (<see cref="PredictDisEmbl"/>), GlobPlot
    /// (<see cref="PredictGlobPlot"/>) and IUPred 1.0 (<see cref="PredictIupred1"/>) are implemented here from their open algorithms
    /// with the caller's licensed parameter files; ESpritz-D/-N/-X are computed by <see cref="PredictEspritz"/> (BRNN 3.01 forward
    /// pass of the caller's non-commercial model files; conventions the closed <c>disbin</c> programs alone can confirm are listed there).
    /// The low-complexity track of the sub-regions is SEG (12, 2.2, 2.5) unless given.</para>
    /// <para>As in MobiDB-lite, a predictor whose score vector is missing or has the wrong length is excluded; unless
    /// <paramref name="force"/> is set (<c>--force</c>) all eight are required.</para>
    /// </remarks>
    /// <param name="sequence">Protein sequence (case-insensitive).</param>
    /// <param name="scores">Per-residue scores keyed by predictor; null or wrongly sized entries count as failed predictors.</param>
    /// <param name="force">Use the available subset when some predictors are missing (MobiDB-lite <c>--force</c>).</param>
    /// <param name="threshold">Agreement threshold (default 0.625).</param>
    /// <param name="roundScores">Round scores to three decimals before the state threshold (MobiDB-lite <c>--round</c>).</param>
    /// <param name="lowComplexityMask">Per-residue SEG mask for the sub-regions; null = computed with SEG.</param>
    /// <param name="release">MobiDB-lite release the flavor sub-regions follow (default 4.0).</param>
    /// <exception cref="ArgumentException"><paramref name="sequence"/> is null or empty, or the mask length differs.</exception>
    /// <exception cref="ArgumentNullException"><paramref name="scores"/> is null.</exception>
    /// <exception cref="ArgumentOutOfRangeException"><paramref name="threshold"/> is NaN or infinite.</exception>
    /// <exception cref="InvalidOperationException">No predictor is usable, or some are missing and <paramref name="force"/> is false.</exception>
    public static MobiDbLiteConsensusResult PredictMobiDbLiteConsensus(
        string sequence,
        IReadOnlyDictionary<MobiDbLitePredictor, IReadOnlyList<double>?> scores,
        bool force = false,
        double threshold = MobiDbLiteConsensusThreshold,
        bool roundScores = false,
        IReadOnlyList<bool>? lowComplexityMask = null,
        MobiDbLiteRelease release = MobiDbLiteRelease.V4)
    {
        if (string.IsNullOrEmpty(sequence))
            throw new ArgumentException("Sequence must be non-empty.", nameof(sequence));
        ArgumentNullException.ThrowIfNull(scores);
        ArgumentGuard.ThrowIfNotFinite(threshold);

        string seq = SequenceCase.ToUpperAscii(sequence);
        int length = seq.Length;
        var agreement = new int[length];
        int used = 0;
        var missing = new List<MobiDbLitePredictor>();
        foreach (var predictor in Enum.GetValues<MobiDbLitePredictor>())
        {
            if (!scores.TryGetValue(predictor, out var values) || values is null || values.Count != length)
            {
                missing.Add(predictor);
                continue;
            }
            used++;
            double limit = MobiDbLiteStateThresholds[predictor];
            for (int i = 0; i < length; i++)
            {
                double s = roundScores ? Math.Round(values[i], 3, MidpointRounding.ToEven) : values[i];
                if (s >= limit) agreement[i]++;
            }
        }

        if (used == 0)
            throw new InvalidOperationException("MobiDB-lite consensus: no predictor produced scores of the sequence length.");
        if (missing.Count > 0 && !force)
            throw new InvalidOperationException(
                "MobiDB-lite consensus: predictor(s) " + string.Join(", ", missing) +
                " missing or of the wrong length; pass force = true to use the available subset (MobiDB-lite --force).");

        var average = new double[length];
        var states = new char[length];
        for (int i = 0; i < length; i++)
        {
            double score = (double)agreement[i] / used;
            average[i] = roundScores ? Math.Round(score, 3, MidpointRounding.ToEven) : score;
            states[i] = average[i] >= threshold ? '1' : '0';
        }

        // dilate(3), erode(3) = States.math_morphology(rmax = 3); merge_long_disordered_regions to a fixed point.
        string processed = MathMorphology(new string(states), MobiDbLiteConsensusMorphology, '1', '0');
        while (true)
        {
            string merged = MobiDbLiteLongRegionMerge.Replace(processed, m => new string('1', m.Length));
            if (merged == processed) break;
            processed = merged;
        }

        var regions = new List<(int Start, int End)>();
        int runStart = -1;
        for (int i = 0; i <= length; i++)
        {
            bool on = i < length && processed[i] == '1';
            if (on && runStart < 0) runStart = i;
            else if (!on && runStart >= 0)
            {
                if (i - runStart >= MobiDbLiteMinRegionLength)
                    regions.Add((runStart, i - 1));
                runStart = -1;
            }
        }

        IReadOnlyList<FlavorSubregion> subregions = regions.Count == 0
            ? Array.Empty<FlavorSubregion>()
            : PredictFlavorSubregionsMobiDbLite(seq, regions, lowComplexityMask, release);
        return new MobiDbLiteConsensusResult(average, used, processed, regions, subregions);
    }

    /// <summary>
    /// Scores of the MobiDB-lite consensus members that this library can compute: GlobPlot always, DisEMBL when
    /// <paramref name="disEmbl"/> is given, IUPred long/short when <paramref name="iupred1"/> is given, ESpritz-D/-N/-X when the
    /// matching ensemble is given (<see cref="EspritzEnsemble.LoadFromDirectory"/>; the ESpritz model files are the caller's).
    /// </summary>
    /// <param name="sequence">Protein sequence.</param>
    /// <param name="iupred1">IUPred 1.0 tables or null.</param>
    /// <param name="disEmbl">DisEMBL weights or null.</param>
    /// <param name="espritzD">ESpritz-D networks or null.</param>
    /// <param name="espritzN">ESpritz-N networks or null.</param>
    /// <param name="espritzX">ESpritz-X networks or null.</param>
    /// <exception cref="ArgumentException"><paramref name="sequence"/> is null or empty.</exception>
    public static IReadOnlyDictionary<MobiDbLitePredictor, IReadOnlyList<double>?> ComputeMobiDbLiteMemberScores(
        string sequence, Iupred1Parameters? iupred1 = null, DisEmblParameters? disEmbl = null,
        EspritzEnsemble? espritzD = null, EspritzEnsemble? espritzN = null, EspritzEnsemble? espritzX = null)
    {
        if (string.IsNullOrEmpty(sequence))
            throw new ArgumentException("Sequence must be non-empty.", nameof(sequence));
        var result = new Dictionary<MobiDbLitePredictor, IReadOnlyList<double>?>
        {
            [MobiDbLitePredictor.GlobPlot] = PredictGlobPlot(sequence)
        };
        if (iupred1 is not null)
        {
            result[MobiDbLitePredictor.IupredLong] = PredictIupred1(sequence, iupred1, shortMode: false);
            result[MobiDbLitePredictor.IupredShort] = PredictIupred1(sequence, iupred1, shortMode: true);
        }
        if (disEmbl is not null)
        {
            var (hotLoops, remark465) = PredictDisEmbl(sequence, disEmbl);
            result[MobiDbLitePredictor.DisEmblHotLoops] = hotLoops;
            result[MobiDbLitePredictor.DisEmblRem465] = remark465;
        }
        if (espritzD is not null) result[MobiDbLitePredictor.EspritzD] = PredictEspritz(sequence, espritzD);
        if (espritzN is not null) result[MobiDbLitePredictor.EspritzN] = PredictEspritz(sequence, espritzN);
        if (espritzX is not null) result[MobiDbLitePredictor.EspritzX] = PredictEspritz(sequence, espritzX);
        return result;
    }
}
