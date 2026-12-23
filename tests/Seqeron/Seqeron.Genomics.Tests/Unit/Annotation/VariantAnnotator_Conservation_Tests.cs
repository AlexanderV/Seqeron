// VARIANT-ANNOT-001 - conservation scores.
// Expected values are the output of PHAST 1.6 (phyloP --method LRT --mode CONACC, phyloP --method GERP,
// phastCons) for the model and alignment below, the .mod RATE_MAT normalised to one substitution per site
// (PHAST uses the matrix as written; NeutralModel normalises).

using NUnit.Framework;
using Seqeron.Genomics.Annotation;
using static Seqeron.Genomics.Annotation.VariantAnnotator;

namespace Seqeron.Genomics.Tests.Unit.Annotation;

[TestFixture]
public class VariantAnnotator_Conservation_Tests
{
    private const double PrintedPrecision = 0.0015;

    private static readonly NeutralModel Model = new(
        "((hg:0.1,mm:0.3):0.05,(dog:0.2,(cow:0.15,pig:0.12):0.04):0.06,chk:0.8);",
        [0.3, 0.2, 0.2, 0.3],
        // AC, AG, AT, CG, CT, GT of the RATE_MAT (rate / target frequency).
        [0.181818 / 0.2, 0.590909 / 0.2, 0.181818 / 0.3, 0.181818 / 0.2, 0.854545 / 0.3, 0.272727 / 0.3]);

    // Rows hg AAAAAC, mm AAGAAC, dog AAACGC, cow AATAGN, pig AAAAT-, chk AGCAAC.
    private static List<(string, int, IReadOnlyList<char>)> Columns() => new[]
        {
            "AAAAAA", "AAAAAG", "AGATAC", "AACAAA", "AAGGTA", "CCCN-C"
        }
        .Select((column, i) => ("chr1", i + 1, (IReadOnlyList<char>)column.ToCharArray()))
        .ToList();

    [Test]
    public void CalculateConservation_PhyloP_MatchesPhast()
    {
        var scores = CalculateConservation(Columns(), Model).ToList();

        // Columns 3 and 5: the likelihood keeps rising with the scale, so the maximum-likelihood statistic gives
        // 1.231 and 0.755 (checked with SciPy); phyloP stops at local optima and prints -1.229 and -0.715.
        Assert.That(scores.Select(s => s.PhyloP),
            Is.EqualTo(new[] { 1.017, 0.170, -1.231, 0.052, -0.755, 1.126 }).Within(PrintedPrecision));
        Assert.That(scores.Select(s => s.ConservedSpeciesCount), Is.EqualTo(new[] { 6, 5, 3, 5, 3, 4 }));
    }

    [Test]
    public void CalculateConservation_GerpRejectedSubstitutions_MatchPhast()
    {
        var scores = CalculateConservation(Columns(), Model).ToList();

        // Columns 3 and 5 evolve more than three times faster than neutral: RS is bounded at −2N.
        Assert.That(scores[0].Gerp, Is.EqualTo(1.820).Within(PrintedPrecision));
        Assert.That(scores[1].Gerp, Is.EqualTo(0.623).Within(PrintedPrecision));
        Assert.That(scores[2].Gerp, Is.EqualTo(-2 * 1.820).Within(PrintedPrecision));
        Assert.That(scores[3].Gerp, Is.EqualTo(0.273).Within(PrintedPrecision));
        Assert.That(scores[4].Gerp, Is.EqualTo(-2 * 1.820).Within(PrintedPrecision));
        Assert.That(scores[5].Gerp, Is.EqualTo(1.510).Within(PrintedPrecision));
    }

    [Test]
    public void CalculateConservation_PhastCons_MatchesPhast()
    {
        var defaults = CalculateConservation(Columns(), Model).Select(s => s.PhastCons);
        var custom = CalculateConservation(Columns(), Model, expectedLength: 3, targetCoverage: 0.6, rho: 0.2)
            .Select(s => s.PhastCons);

        Assert.That(defaults, Is.EqualTo(new[] { 0.059, 0.037, 0.017, 0.019, 0.022, 0.049 }).Within(PrintedPrecision));
        Assert.That(custom, Is.EqualTo(new[] { 0.794, 0.447, 0.023, 0.289, 0.102, 0.785 }).Within(PrintedPrecision));
    }

    [Test]
    public void PredictConservedElements_ViterbiPath_MatchesPhastConsViterbi()
    {
        var elements = PredictConservedElements(Columns(), Model, expectedLength: 3, targetCoverage: 0.6, rho: 0.2);

        Assert.That(elements, Is.EqualTo(new[] { ("chr1", 1, 1), ("chr1", 6, 6) }));
    }

    [Test]
    public void CalculateConservation_ColumnWithoutData_ScoresZero()
    {
        var column = new[] { ("chr1", 1, (IReadOnlyList<char>)"NNNNNN".ToCharArray()) };

        var score = CalculateConservation(column, Model).Single();

        Assert.That((score.PhyloP, score.PhastCons, score.Gerp), Is.EqualTo((0.0, 0.0, 0.0)));
    }

    [Test]
    public void CalculateConservation_InvalidInput_Throws()
    {
        var shortColumn = new[] { ("chr1", 1, (IReadOnlyList<char>)"AA".ToCharArray()) };

        Assert.Throws<ArgumentException>(() => CalculateConservation(shortColumn, Model).ToList());
        Assert.Throws<ArgumentException>(() => CalculateConservation(Columns(), Model, new[] { "hg", "rat" }).ToList());
        Assert.Throws<ArgumentException>(() => NeutralModel.Hky85("(a,a);", [0.25, 0.25, 0.25, 0.25], 2));
    }
}
