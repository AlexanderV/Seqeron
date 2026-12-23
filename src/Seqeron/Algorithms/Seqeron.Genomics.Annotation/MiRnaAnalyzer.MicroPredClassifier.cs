using System.Globalization;
using Seqeron.Genomics.Analysis;

namespace Seqeron.Genomics.Annotation;

/// <summary>
/// Published pre-miRNA classifier: microPred (Batuwita R, Palade V. 2009, "microPred: effective classification of
/// pre-miRNAs for human miRNA gene prediction", Bioinformatics 25(8):989-995, doi:10.1093/bioinformatics/btp107) with the
/// authors' own trained libsvm model and svm-scale range file (numbers only, see <c>MiRnaAnalyzer.MicroPredModel.cs</c> and
/// <c>docs/THIRD_PARTY_DATA.md</c>; Seqeron claims no authorship of them). The 21 selected features are computed from the
/// definitions of the package scripts (<c>filter_all.java</c>, <c>mfe14/mfe23.java</c>, <c>bpcount1/2.java</c>,
/// <c>RNAfoldfilter.java</c>, <c>melt.pl</c> and the miPred scripts <c>genRNAStats.pl</c>, <c>genRNARandomStats.pl</c>) on
/// this library's canonical helpers. OPT-IN: the other classifiers are unchanged.
/// </summary>
public static partial class MiRnaAnalyzer
{
    /// <summary>Number of microPred features of the SVM (the 21 best features of the paper).</summary>
    public const int MicroPredFeatureCount = 21;

    /// <summary>Number of dinucleotide shuffles of the package for the z-feature (<c>genRandomRNA.pl -n 1000 -m d</c>).</summary>
    public const int MicroPredDefaultShuffleCount = 1000;

    /// <summary>Seed of the shuffle RNG used when the caller supplies none (zD is statistical; fixed seed ⇒ reproducible).</summary>
    public const int MicroPredDefaultSeed = 1;

    /// <summary>Feature names in the SVM order of the package README.</summary>
    public static IReadOnlyList<string> MicroPredFeatureNames { get; } = new[]
    {
        "%(C+G)", "MFEI1", "MFEI2", "dG", "dQ", "dF", "zD", "NEFE", "Diff", "dS", "dS/L",
        "Avg_BP_Stems", "(A-U)/L", "(G-C)/L", "(G-U)/L", "%(A-U)/stems", "%(G-C)/stems", "%(G-U)/stems",
        "MFEI3", "MFEI4", "Diversity",
    };

    /// <summary>Result of <see cref="ClassifyPreMiRnaMicroPred"/>.</summary>
    /// <param name="Sequence">RNA sequence (upper case, T→U) the features refer to.</param>
    /// <param name="DotBracket">The structure the features refer to (MFE of the canonical fold, or the caller's).</param>
    /// <param name="FreeEnergy">ΔG° of that structure at 37 °C (kcal/mol, rounded to 0.01 like the package's RNAfold output).</param>
    /// <param name="Features">The 21 raw features in the SVM order (<see cref="MicroPredFeatureNames"/>).</param>
    /// <param name="ScaledFeatures">The features after <c>svm-scale -r range</c> (linear map of the training range to [−1, 1]).</param>
    /// <param name="DecisionValue">libsvm decision value Σ y·α·exp(−γ‖x−sv‖²) − ρ (γ = 0.0019531, 908 support vectors).</param>
    /// <param name="IsPreMiRna">True iff <paramref name="DecisionValue"/> &gt; 0 (libsvm label +1 = pre-miRNA candidate).</param>
    /// <param name="ShuffleCount">Number of shuffles behind zD.</param>
    public readonly record struct MicroPredResult(
        string Sequence,
        string DotBracket,
        double FreeEnergy,
        double[] Features,
        double[] ScaledFeatures,
        double DecisionValue,
        bool IsPreMiRna,
        int ShuffleCount);

    /// <summary>
    /// Classifies a hairpin candidate with the published microPred model (Batuwita &amp; Palade 2009): computes the 21
    /// features (<see cref="ComputeMicroPredFeatures"/>, including zD from <paramref name="shuffleCount"/> dinucleotide
    /// shuffles, <see cref="CalculateMicroPredShuffleZScore"/>), scales them with the package range file and evaluates the
    /// authors' RBF-SVM (<see cref="MicroPredDecisionValue"/>).
    /// <para>
    /// Differences from the package (all documented in <c>docs/algorithms/MiRNA/Pre_miRNA_Detection.md</c>): the package
    /// used RNAfold 1.6.4 and UNAfold 3.6 (Turner 1999 parameters), this library the Turner 2004 model (so the MFE structure
    /// differs for a minority of hairpins and ΔG, dS, NEFE shift slightly); the shuffles are drawn from a seeded
    /// <see cref="Random"/> (zD is statistical, ±0.03 at 1000 shuffles); dF is the reverse-engineered rule of F58. The decision
    /// values are therefore close to, not identical with, the package's. No pre-judgement is applied (the package has none);
    /// the model was trained on human pre-miRNAs against pseudo hairpins.
    /// </para>
    /// </summary>
    /// <param name="sequence">Candidate hairpin, RNA or DNA (case-insensitive). With <paramref name="dotBracket"/> null, characters other than A/C/G/T/U are dropped like the package's clean-up; with a structure the sequence must consist of A/C/G/T/U only.</param>
    /// <param name="dotBracket">Optional structure in <c>.()</c> notation of the same length (default: canonical MFE fold).</param>
    /// <param name="random">RNG of the shuffles (default <c>new Random(MicroPredDefaultSeed)</c>).</param>
    /// <param name="shuffleCount">Number of shuffles for zD (package: 1000; ≥ 2).</param>
    /// <param name="minLoopSize">Minimum hairpin loop size of the folder (NNDB minimum 3).</param>
    /// <param name="zeroDiversityLikePackage">The shipped package's <c>format1.java</c> writes only the first 20 of the 21 selected features, so its predictions use Diversity = 0 in the (scaled) feature space; the paper's model uses all 21. Default false = all 21 features; true = reproduce the shipped pipeline's behaviour.</param>
    /// <returns>The result; <c>null</c> when nothing remains of the sequence after the clean-up or when the features are undefined (a structure without base pairs, a graph without helix, a sequence without G/C: the package divides by these).</returns>
    /// <exception cref="ArgumentNullException"><paramref name="sequence"/> is null.</exception>
    /// <exception cref="ArgumentException">A structure is given and the sequence contains other characters than A/C/G/T/U, or the lengths differ, or the structure is not a valid <c>.()</c> structure of the sequence.</exception>
    /// <exception cref="ArgumentOutOfRangeException"><paramref name="shuffleCount"/> &lt; 2 or <paramref name="minLoopSize"/> is negative.</exception>
    public static MicroPredResult? ClassifyPreMiRnaMicroPred(
        string sequence,
        string? dotBracket = null,
        Random? random = null,
        int shuffleCount = MicroPredDefaultShuffleCount,
        int minLoopSize = 3,
        bool zeroDiversityLikePackage = false)
    {
        ArgumentNullException.ThrowIfNull(sequence);
        ArgumentOutOfRangeException.ThrowIfLessThan(shuffleCount, 2);
        ArgumentOutOfRangeException.ThrowIfNegative(minLoopSize);

        string rna = MicroPredNormalise(sequence, dotBracket);
        if (rna.Length == 0)
            return null;
        minLoopSize = FolderMinLoop(minLoopSize, rna);

        var pf = RnaSecondaryStructure.CalculatePartitionFunction(rna, minLoopSize);
        string structure = dotBracket ?? pf.MfeStructure;
        double freeEnergy = dotBracket is null
            ? pf.MfeFreeEnergy
            : RnaSecondaryStructure.CalculateFreeEnergy(rna, structure);

        double zD = MicroPredShuffleZ(rna, pf.EnsembleDiversity / 2.0, random ?? new Random(MicroPredDefaultSeed), shuffleCount, minLoopSize);
        double[]? features = MicroPredFeatures(rna, structure, freeEnergy, pf, zD);
        if (features is null)
            return null;

        double[] scaled = ScaleMicroPredFeatures(features);
        double dv = MicroPredScaledDecisionValue(scaled, zeroDiversityLikePackage);
        return new MicroPredResult(rna, structure, Math.Round(freeEnergy, 2), features, scaled, dv, dv > 0, shuffleCount);
    }

    /// <summary>
    /// The 21 microPred features of a hairpin in the SVM order (<see cref="MicroPredFeatureNames"/>), with zD supplied by
    /// the caller (see <see cref="CalculateMicroPredShuffleZScore"/>). Definitions (package scripts; <c>L</c> = length,
    /// <c>bp</c> = base pairs, <c>stems</c>/<c>loops</c> = edges/vertices of the tree graph of
    /// <see cref="CalculateMicroPredFiedlerValue"/>, <c>E</c> = ΔG° of the structure, <c>EFE</c> = ensemble free energy):
    /// %(C+G) = 100·(G+C)/L; MFEI1 = dG/%(C+G); MFEI2 = (E/L)/stems; MFEI3 = (E/L)/loops; MFEI4 = E/bp; dG = E/L;
    /// dQ = Q/L with Q = −Σ p·log₂p over the base-pair probabilities; dF; zD; NEFE = EFE/L; Diff = (E − EFE)/L;
    /// dS, dS/L (<see cref="CalculateMicroPredEntropy"/>); Avg_BP_Stems = bp/stems; (A-U)/L, (G-C)/L, (G-U)/L = pair
    /// counts per length; %(X)/stems = (100·pairs of type X/bp)/stems; Diversity = ½·(mean base-pair distance of the
    /// ensemble) = Σ p(1−p).
    /// </summary>
    /// <remarks>
    /// The package passes the values between its scripts as printed text, so each is rounded where the package prints it:
    /// %(C+G) 2 decimals, E 2 decimals (and 1 decimal inside <c>RNAspectral</c> for MFEI2/MFEI3), dG, dQ 4 decimals, dF 6, zD 4,
    /// EFE and the ensemble diversity 2, dS 1. The same roundings are applied here because the SVM was trained on such values.
    /// </remarks>
    /// <param name="sequence">RNA/DNA of A/C/G/T/U only.</param>
    /// <param name="dotBracket">Nested structure in <c>.()</c> notation of the same length.</param>
    /// <param name="zD">z-score of the ensemble base-pair distance against the shuffles.</param>
    /// <param name="minLoopSize">Minimum hairpin loop size of the partition function (NNDB minimum 3).</param>
    /// <returns>The features, or <c>null</c> when they are undefined (see <see cref="ClassifyPreMiRnaMicroPred"/>).</returns>
    /// <exception cref="ArgumentNullException">An argument is null.</exception>
    /// <exception cref="ArgumentException">Invalid sequence or structure.</exception>
    public static double[]? ComputeMicroPredFeatures(string sequence, string dotBracket, double zD, int minLoopSize = 3)
    {
        ArgumentNullException.ThrowIfNull(sequence);
        ArgumentNullException.ThrowIfNull(dotBracket);
        ArgumentOutOfRangeException.ThrowIfNegative(minLoopSize);
        string rna = MicroPredNormalise(sequence, dotBracket);
        if (rna.Length == 0)
            return null;
        var pf = RnaSecondaryStructure.CalculatePartitionFunction(rna, FolderMinLoop(minLoopSize, rna));
        double freeEnergy = RnaSecondaryStructure.CalculateFreeEnergy(rna, dotBracket);
        return MicroPredFeatures(rna, dotBracket, freeEnergy, pf, zD);
    }

    /// <summary>
    /// <c>zD</c> of microPred (<c>genRNARandomStats.pl</c>): z = (D − mean)/sd of the ensemble base-pair-distance sum
    /// D = Σ p(1−p) of the sequence against the same statistic of <paramref name="shuffleCount"/> dinucleotide shuffles
    /// (<see cref="DinucleotideShuffle"/>; the package used the Altschul–Erickson shuffle of <c>genRandomRNA.pl -m d</c> with
    /// 1000 shuffles). The shuffles are drawn sequentially from <paramref name="random"/> and folded in parallel, so the
    /// result depends on the seed only. sd is the population standard deviation (the package's Perl module
    /// <c>Statistics::Basic::StdDev</c>; the sample sd differs by 0.05 % at 1000 shuffles); a zero sd gives 0 (the package prints "undef").
    /// </summary>
    /// <param name="sequence">RNA/DNA of A/C/G/T/U only.</param>
    /// <param name="random">RNG (default <c>new Random(MicroPredDefaultSeed)</c>).</param>
    /// <param name="shuffleCount">Number of shuffles (package 1000; ≥ 2).</param>
    /// <param name="minLoopSize">Minimum hairpin loop size of the partition function (NNDB minimum 3).</param>
    /// <exception cref="ArgumentNullException"><paramref name="sequence"/> is null.</exception>
    /// <exception cref="ArgumentException">The sequence contains characters other than A/C/G/T/U.</exception>
    /// <exception cref="ArgumentOutOfRangeException"><paramref name="shuffleCount"/> &lt; 2 or <paramref name="minLoopSize"/> is negative.</exception>
    public static double CalculateMicroPredShuffleZScore(
        string sequence, Random? random = null, int shuffleCount = MicroPredDefaultShuffleCount, int minLoopSize = 3)
    {
        ArgumentNullException.ThrowIfNull(sequence);
        ArgumentOutOfRangeException.ThrowIfLessThan(shuffleCount, 2);
        ArgumentOutOfRangeException.ThrowIfNegative(minLoopSize);
        string rna = MicroPredNormalise(sequence, null, strict: true);
        if (rna.Length == 0)
            return 0.0;
        minLoopSize = FolderMinLoop(minLoopSize, rna);
        double nativeD = RnaSecondaryStructure.CalculatePartitionFunction(rna, minLoopSize).EnsembleDiversity / 2.0;
        return MicroPredShuffleZ(rna, nativeD, random ?? new Random(MicroPredDefaultSeed), shuffleCount, minLoopSize);
    }

    /// <summary>
    /// <c>svm-scale -r range</c> of the package: x' = −1 + 2·(x − min)/(max − min) per feature with the training range of
    /// the authors' range file (no clipping; a feature with max = min is left out, i.e. 0 — none occurs in this file).
    /// </summary>
    /// <param name="features">The 21 raw features.</param>
    /// <exception cref="ArgumentNullException"><paramref name="features"/> is null.</exception>
    /// <exception cref="ArgumentException">Not 21 values.</exception>
    public static double[] ScaleMicroPredFeatures(IReadOnlyList<double> features)
    {
        ArgumentNullException.ThrowIfNull(features);
        if (features.Count != MicroPredFeatureCount)
            throw new ArgumentException($"Expected {MicroPredFeatureCount} features.", nameof(features));
        var scaled = new double[MicroPredFeatureCount];
        for (int k = 0; k < scaled.Length; k++)
        {
            var (min, max) = MicroPredRanges[k];
            if (max == min)
                continue;
            if (features[k] == min)
                scaled[k] = -1.0;
            else if (features[k] == max)
                scaled[k] = 1.0;
            else
                scaled[k] = -1.0 + 2.0 * (features[k] - min) / (max - min);
        }
        return scaled;
    }

    /// <summary>
    /// libsvm decision value of the bundled microPred model for 21 raw features: scaling
    /// (<see cref="ScaleMicroPredFeatures"/>) then Σ<sub>i</sub> coef<sub>i</sub>·exp(−γ‖x − sv<sub>i</sub>‖²) − ρ with
    /// γ = 0.0019531, ρ = −4796.812363697747 (positive = pre-miRNA candidate).
    /// </summary>
    /// <param name="features">The 21 raw features (<see cref="MicroPredFeatureNames"/>).</param>
    /// <param name="zeroDiversityLikePackage">Use 0 for the scaled Diversity, as the shipped package pipeline does (see <see cref="ClassifyPreMiRnaMicroPred"/>).</param>
    /// <exception cref="ArgumentNullException"><paramref name="features"/> is null.</exception>
    /// <exception cref="ArgumentException">Not 21 values.</exception>
    public static double MicroPredDecisionValue(IReadOnlyList<double> features, bool zeroDiversityLikePackage = false)
        => MicroPredScaledDecisionValue(ScaleMicroPredFeatures(features), zeroDiversityLikePackage);

    private static double MicroPredScaledDecisionValue(double[] scaled, bool zeroDiversity)
    {
        const int n = MicroPredFeatureCount;
        double sum = 0;
        for (int s = 0; s < MicroPredSupportVectorCount; s++)
        {
            double d2 = 0;
            int off = s * n;
            for (int k = 0; k < n; k++)
            {
                double x = zeroDiversity && k == n - 1 ? 0.0 : scaled[k];
                double d = x - MicroPredSupportVectors[off + k];
                d2 += d * d;
            }
            sum += MicroPredCoefficients[s] * Math.Exp(-MicroPredGamma * d2);
        }
        return sum - MicroPredRho;
    }

    // Sequence clean-up: without a structure like the package (characters other than ACGU dropped); with a structure the
    // sequence must be pure ACGU and match it. strict: reject other characters even without a structure.
    private static string MicroPredNormalise(string sequence, string? dotBracket, bool strict = false)
    {
        if (dotBracket is null && !strict)
            return ToAcguRna(sequence, dropOthers: true)!;
        string? rna = ToAcguRna(sequence, dropOthers: false)
            ?? throw new ArgumentException("Sequence may contain only A, C, G, T/U.", nameof(sequence));
        if (dotBracket is not null)
        {
            if (dotBracket.Length != rna.Length)
                throw new ArgumentException("dotBracket must have the same length as the sequence.", nameof(dotBracket));
            foreach (char c in dotBracket)
                if (c != '.' && c != '(' && c != ')')
                    throw new ArgumentException("dotBracket may contain only '.', '(' and ')'.", nameof(dotBracket));
        }
        return rna;
    }

    // Value as the package prints it (C printf %.Nf, a decimal text later parsed back); null-free.
    private static double MicroPredPrinted(double value, int decimals)
        => double.Parse(value.ToString("F" + decimals, CultureInfo.InvariantCulture), CultureInfo.InvariantCulture);

    private static double MicroPredShuffleZ(string rna, double nativeD, Random random, int shuffleCount, int minLoopSize)
    {
        var shuffles = new string[shuffleCount];
        for (int i = 0; i < shuffles.Length; i++)
            shuffles[i] = DinucleotideShuffle(rna, random);
        var d = new double[shuffleCount];
        Parallel.For(0, shuffleCount, i =>
            d[i] = RnaSecondaryStructure.CalculatePartitionFunction(shuffles[i], minLoopSize).EnsembleDiversity / 2.0);

        double mean = 0;
        foreach (double v in d) mean += v;
        mean /= d.Length;
        double ss = 0;
        foreach (double v in d) ss += (v - mean) * (v - mean);
        double sd = Math.Sqrt(ss / d.Length);
        return sd > 0 ? (nativeD - mean) / sd : 0.0;
    }

    private static double[]? MicroPredFeatures(
        string rna, string dotBracket, double freeEnergy,
        RnaSecondaryStructure.PartitionFunctionResult pf, double zD)
    {
        int length = rna.Length;
        RnaSecondaryStructure.TryParseDotBracket(dotBracket, out var pairs);
        int bp = pairs.Count;
        if (bp == 0)
            return null;

        int au = 0, gc = 0, gu = 0;
        foreach (var (i, j) in pairs)
        {
            char a = rna[i], b = rna[j];
            if ((a == 'A' && b == 'U') || (a == 'U' && b == 'A')) au++;
            else if ((a == 'G' && b == 'C') || (a == 'C' && b == 'G')) gc++;
            else if ((a == 'G' && b == 'U') || (a == 'U' && b == 'G')) gu++;
        }

        var (loops, stems, fiedler) = MicroPredTreeGraph(dotBracket);
        if (stems == 0)
            return null;

        double q = 0;
        foreach (double p in pf.BasePairProbabilities.Values)
            if (p > 0)
                q += -p * Math.Log2(p);

        double mfe = MicroPredPrinted(freeEnergy, 2);                       // RNAfold output (.fold)
        double mfeSpectral = (double)Math.Round((decimal)mfe, 1, MidpointRounding.AwayFromZero); // RNAspectral reads one decimal
        double efe = MicroPredPrinted(pf.EnsembleFreeEnergy, 2);            // RNAfold -p2 output
        double diversity = MicroPredPrinted(pf.EnsembleDiversity, 2) / 2.0;
        double cg = MicroPredPrinted(100.0 * (rna.Count(c => c == 'G' || c == 'C')) / length, 2);
        double dG = MicroPredPrinted(mfe / length, 4);
        double dS = MicroPredPrinted(CalculateMicroPredEntropy(rna, dotBracket), 1);
        double nmfeSpectral = mfeSpectral / length;
        double percentAu = au * 100.0 / bp, percentGc = gc * 100.0 / bp, percentGu = gu * 100.0 / bp;

        var f = new[]
        {
            cg,
            dG / cg,
            nmfeSpectral / stems,
            dG,
            MicroPredPrinted(q / length, 4),
            MicroPredPrinted(fiedler, 6),
            MicroPredPrinted(zD, 4),
            efe / length,
            (mfe - efe) / length,
            dS,
            dS / length,
            (double)bp / stems,
            (double)au / length,
            (double)gc / length,
            (double)gu / length,
            percentAu / stems,
            percentGc / stems,
            percentGu / stems,
            nmfeSpectral / loops,
            mfe / bp,
            diversity,
        };
        return f.All(double.IsFinite) ? f : null;
    }
}
