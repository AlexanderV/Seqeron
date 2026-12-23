using Seqeron.Genomics.Infrastructure;

namespace Seqeron.Genomics.Oncology;

public static partial class OncologyAnalyzer
{
    #region singscore permutation test (ONCO-EXPR-001)

    // Sources: Foroutan et al. (2018) BMC Bioinformatics 19:404, Methods; Bioconductor singscore 1.29.0 (GPL-3), generateNull() and
    // getPvals(). Nothing of the package is copied, the rules are restated here.

    /// <summary>singscore advises this many random gene sets.</summary>
    public const int DefaultRandomSignatureCount = 1000;

    /// <summary>Scores closer than this are equal: sums of the same ranks in another order differ by rounding only.</summary>
    private const double SingscoreTieTolerance = 1e-12;

    /// <summary>A random gene set, or a pair of them without a common gene.</summary>
    /// <param name="Up">Stands for the up-regulated set.</param>
    /// <param name="Down">Stands for the down-regulated set; null when there is none.</param>
    public sealed record RandomSignature(IReadOnlyList<string> Up, IReadOnlyList<string>? Down);

    /// <summary>Result of <see cref="TestSingscore"/>.</summary>
    /// <param name="Score">Score of the signature.</param>
    /// <param name="NullScores">Total score of each random signature, in input order.</param>
    /// <param name="ExceedingCount">Random signatures that score higher.</param>
    /// <param name="PValue">One-sided p-value; at least 1 / number of random signatures.</param>
    public sealed record SingscoreTest(SingscoreResult Score, IReadOnlyList<double> NullScores, int ExceedingCount, double PValue);

    /// <summary>
    /// Draws random gene sets of the size of a signature, the same as <c>set.seed(seed)</c> followed by one
    /// <c>sample(genes, up + down)</c> per signature in R ≥ 3.6.
    /// </summary>
    /// <remarks>
    /// singscore draws the same way but on the random number streams of BiocParallel, so its own sets for a seed are different ones.
    /// </remarks>
    /// <param name="genes">All measured genes, unique; their order determines the result.</param>
    /// <param name="upSet">Up-regulated genes, or the whole signature. Genes that were not measured do not count.</param>
    /// <param name="downSet">Down-regulated genes, if known.</param>
    /// <param name="count">Number of random signatures.</param>
    /// <param name="seed">Seed of the generator.</param>
    /// <exception cref="ArgumentNullException"><paramref name="genes"/> or <paramref name="upSet"/> is null.</exception>
    /// <exception cref="ArgumentException">
    /// Duplicate genes, no measured gene in a set, or more signature genes than measured genes.
    /// </exception>
    /// <exception cref="ArgumentOutOfRangeException"><paramref name="count"/> &lt; 1.</exception>
    public static IReadOnlyList<RandomSignature> CreateRandomSignatures(
        IReadOnlyList<string> genes,
        IReadOnlyCollection<string> upSet,
        IReadOnlyCollection<string>? downSet = null,
        int count = DefaultRandomSignatureCount,
        int seed = 1)
    {
        ArgumentNullException.ThrowIfNull(genes);
        ArgumentNullException.ThrowIfNull(upSet);
        ArgumentOutOfRangeException.ThrowIfLessThan(count, 1);
        var measured = genes.ToHashSet();
        if (measured.Count != genes.Count)
        {
            throw new ArgumentException("Genes must be unique.", nameof(genes));
        }

        int up = upSet.Distinct().Count(measured.Contains);
        int down = downSet?.Distinct().Count(measured.Contains) ?? 0;
        if (up == 0 || (downSet is not null && down == 0) || up + down > genes.Count)
        {
            throw new ArgumentException("Each set needs a measured gene, and both together at most all of them.", nameof(upSet));
        }

        var random = new RDefaultRandom(seed);
        return Enumerable.Range(0, count).Select(_ =>
        {
            string[] drawn = Array.ConvertAll(random.SampleWithoutReplacement(genes.Count, up + down), i => genes[i]);
            return new RandomSignature(drawn[..up], downSet is null ? null : drawn[up..]);
        }).ToArray();
    }

    /// <summary>
    /// Permutation test of a <see cref="CalculateSingscore"/> score in one sample: is the signature more concordant with the sample than random
    /// gene sets of the same size (Foroutan et al. 2018)?
    /// </summary>
    /// <remarks>
    /// p = max(1, number of random signatures with a higher score) / number of random signatures, as singscore <c>getPvals</c>. A small p-value
    /// does not make the signature specific: any set of highly expressed genes, e.g. ribosomal genes, gives one.
    /// </remarks>
    /// <param name="sample">Expression per gene; finite.</param>
    /// <param name="randomSignatures">
    /// Random sets, e.g. from <see cref="CreateRandomSignatures"/>. The same ones can be used for all samples with the same genes.
    /// </param>
    /// <param name="upSet">Up-regulated genes, or the whole signature.</param>
    /// <param name="downSet">Down-regulated genes, if known.</param>
    /// <param name="stableGenes">As in <see cref="CalculateSingscore"/>.</param>
    /// <param name="centerScore">As in <see cref="CalculateSingscore"/>; does not change the p-value.</param>
    /// <param name="knownDirection">As in <see cref="CalculateSingscore"/>; also applied to the random signatures.</param>
    /// <returns>The test, or null when no gene of a given set is in the sample.</returns>
    /// <exception cref="ArgumentNullException">A required argument is null.</exception>
    /// <exception cref="ArgumentException">
    /// Invalid input of <see cref="CalculateSingscore"/>, no random signature, or one that does not have as many genes of the sample as the signature.
    /// </exception>
    public static SingscoreTest? TestSingscore(
        IReadOnlyDictionary<string, double> sample,
        IReadOnlyList<RandomSignature> randomSignatures,
        IReadOnlyCollection<string> upSet,
        IReadOnlyCollection<string>? downSet = null,
        IReadOnlyCollection<string>? stableGenes = null,
        bool centerScore = true,
        bool knownDirection = true)
    {
        ArgumentNullException.ThrowIfNull(randomSignatures);
        ValidateSingscoreInput(sample, upSet, downSet, knownDirection);
        string[] up = SignatureGenesIn(sample, upSet);
        string[]? down = downSet is null ? null : SignatureGenesIn(sample, downSet);
        if (up.Length == 0 || down is { Length: 0 })
        {
            return null;
        }

        var random = randomSignatures.Select(r => (Up: SignatureGenesIn(sample, r.Up), Down: r.Down is null ? null : SignatureGenesIn(sample, r.Down))).ToArray();
        if (random.Length == 0 || random.Any(r => r.Up.Length != up.Length || r.Down?.Length != down?.Length))
        {
            throw new ArgumentException(
                "Random signatures are required, each with as many genes of the sample as the signature.", nameof(randomSignatures));
        }

        Dictionary<string, double> ranks = RankForSingscore(sample, stableGenes, knownDirection);
        SingscoreResult score = Score(up, down);
        double[] nullScores = Array.ConvertAll(random, r => Score(r.Up, r.Down).TotalScore);
        int exceeding = nullScores.Count(s => s > score.TotalScore + SingscoreTieTolerance);
        return new SingscoreTest(score, nullScores, exceeding, Math.Max(1, exceeding) / (double)nullScores.Length);

        SingscoreResult Score(string[] upGenes, string[]? downGenes)
            => ScoreRankedSample(ranks, upGenes, downGenes, stableGenes is not null, centerScore, knownDirection);
    }

    #endregion
}
