// MIRNA-TARGET-001 / F63 — conservation filter of the 3'-compensatory finder (Friedman et al. 2009 Table 1:
// "branch length >= 1.0"): per-site branch length from a multi-species 3'UTR alignment + tree
// (CreateAlignedSiteBranchLengthScorer = the species whose aligned letters spell the site, ComputeBranchLengthScore).
// Oracle: hand-derived edge sums of small Newick trees (connecting-subtree length, Friedman Methods).

using static Seqeron.Genomics.Annotation.MiRnaAnalyzer;

namespace Seqeron.Genomics.Tests.Unit.Annotation;

[TestFixture]
[Category("MIRNA-TARGET-001")]
public class MiRnaAnalyzer_CompensatoryConservation_Tests
{
    private static readonly MiRna Let7a = CreateMiRna("let-7a", B13HeavyData.Let7a);

    // Reverse complement of let-7a nt 1..22 with the partner of nt 2 changed to U (G:U wobble): exactly one
    // 3'-compensatory 8mer, Start 34, End 41 (see MiRnaAnalyzer_GrimsonContext_Tests F61).
    private static readonly string Utr = BuildUtr();
    private const int SiteStart = 34, SiteEnd = 41;

    private static string BuildUtr()
    {
        char[] t = GetReverseComplement(Let7a.Sequence.Substring(0, 22)).ToCharArray();
        t[22 - 2] = 'U';
        return new string('A', 20) + new string(t) + new string('A', 20);
    }

    // A,B,D carry the site; C has a different letter inside it; F has an extra letter in a reference gap column.
    // Row layout: reference gap column inserted at ungapped index 38 (inside the site's alignment span).
    private static Dictionary<string, string> Alignment()
    {
        string withGap(string s) => s[..38] + "-" + s[38..];
        char[] c = Utr.ToCharArray();
        c[36] = c[36] == 'A' ? 'G' : 'A';
        return new Dictionary<string, string>
        {
            ["A"] = withGap(Utr),
            ["B"] = withGap(Utr).Replace('U', 't').ToLowerInvariant(),   // DNA, lower case
            ["C"] = withGap(new string(c)),
            ["D"] = withGap(Utr),
            ["F"] = Utr[..38] + "A" + Utr[38..],
        };
    }

    // Connecting subtree of A,B,D = 0.3 + 0.4 (leaves A,B) + 0.2 (AB node) + 0.1 (D) + 0.6 (CD node) + 0.1 (X node) = 1.7.
    private const string TreeNewick = "((A:0.3,B:0.4):0.2,((C:0.5,D:0.1):0.6,F:0.2):0.1);";

    private static Func<TargetSite, double> Scorer(Dictionary<string, string>? aln = null, string reference = "A") =>
        CreateAlignedSiteBranchLengthScorer(Utr, aln ?? Alignment(), reference, Seqeron.Genomics.Phylogenetics.PhylogeneticAnalyzer.ParseNewick(TreeNewick));

    [Test]
    public void Scorer_SpeciesWhoseLettersSpellTheSite_BranchLengthIsConnectingSubtree()
    {
        var site = FindThreePrimeCompensatorySites(Utr, Let7a).Single();
        Assert.That((site.Start, site.End), Is.EqualTo((SiteStart, SiteEnd)));
        // A (reference), B (DNA lower case), D; C has a mismatch, F an extra letter in the gap column.
        Assert.That(Scorer()(site), Is.EqualTo(1.7).Within(1e-12));
    }

    [Test]
    public void Scorer_ReferenceAloneOrNoTreeLeaf_IsZero()
    {
        var site = FindThreePrimeCompensatorySites(Utr, Let7a).Single();
        var only = new Dictionary<string, string> { ["A"] = Alignment()["A"], ["C"] = Alignment()["C"] };
        Assert.That(Scorer(only)(site), Is.EqualTo(0.0));
        var other = new Dictionary<string, string> { ["A"] = Alignment()["A"], ["Z"] = Alignment()["A"] };   // Z is not a leaf
        Assert.That(Scorer(other)(site), Is.EqualTo(0.0));
    }

    [Test]
    public void Filter_KeepsSiteAtOrAboveThreshold_DropsAbove()
    {
        var score = Scorer();
        Assert.That(FindThreePrimeCompensatorySites(Utr, Let7a, branchLengthScore: score).Count(), Is.EqualTo(1), "default 1.0");
        Assert.That(FindThreePrimeCompensatorySites(Utr, Let7a, branchLengthScore: score, minBranchLength: 1.7).Count(), Is.EqualTo(1), "score >= threshold");
        Assert.That(FindThreePrimeCompensatorySites(Utr, Let7a, branchLengthScore: score, minBranchLength: 1.7001), Is.Empty);
        Assert.That(CompensatoryMinBranchLength, Is.EqualTo(1.0), "Friedman 2009 Table 1");
    }

    [Test]
    public void Filter_NotConservedAlignment_RemovesSite_AndNoScorerIsUnchanged()
    {
        var aln = Alignment();
        aln.Remove("B"); aln.Remove("D");           // only A and the mismatching C remain -> no second species has the site
        Assert.That(FindThreePrimeCompensatorySites(Utr, Let7a, branchLengthScore: Scorer(aln)), Is.Empty);
        var plain = FindThreePrimeCompensatorySites(Utr, Let7a).ToList();
        var nullScorer = FindThreePrimeCompensatorySites(Utr, Let7a, branchLengthScore: null, minBranchLength: 1e9).ToList();
        Assert.That(plain, Has.Count.EqualTo(1));
        Assert.That(nullScorer, Is.EqualTo(plain), "threshold is ignored without a scorer");
    }

    [Test]
    public void Filter_CustomScorer_ReceivesTheSite_AndNaNIsRejected()
    {
        var seen = new List<TargetSite>();
        var kept = FindThreePrimeCompensatorySites(Utr, Let7a, branchLengthScore: s => { seen.Add(s); return 2.0; }).ToList();
        Assert.That(kept, Has.Count.EqualTo(1));
        Assert.That(seen.Single().Type, Is.EqualTo(TargetSiteType.ThreePrimeCompensatory));
        Assert.That(FindThreePrimeCompensatorySites(Utr, Let7a, branchLengthScore: _ => double.NaN), Is.Empty);
    }

    [TestCase(-0.1)]
    [TestCase(double.NaN)]
    [TestCase(double.PositiveInfinity)]
    public void Filter_InvalidThreshold_Throws(double min)
    {
        Assert.Throws<ArgumentOutOfRangeException>(() => FindThreePrimeCompensatorySites(Utr, Let7a, branchLengthScore: _ => 1, minBranchLength: min));
        Assert.DoesNotThrow(() => FindThreePrimeCompensatorySites(Utr, Let7a, minBranchLength: min), "ignored without a scorer");
    }

    [Test]
    public void Scorer_InvalidInputs_Throw()
    {
        var tree = Seqeron.Genomics.Phylogenetics.PhylogeneticAnalyzer.ParseNewick(TreeNewick);
        Assert.Throws<ArgumentNullException>(() => CreateAlignedSiteBranchLengthScorer(null!, Alignment(), "A", tree));
        Assert.Throws<ArgumentNullException>(() => CreateAlignedSiteBranchLengthScorer(Utr, null!, "A", tree));
        Assert.Throws<ArgumentNullException>(() => CreateAlignedSiteBranchLengthScorer(Utr, Alignment(), null!, tree));
        Assert.Throws<ArgumentNullException>(() => CreateAlignedSiteBranchLengthScorer(Utr, Alignment(), "A", null!));
        Assert.Throws<ArgumentException>(() => CreateAlignedSiteBranchLengthScorer(Utr, Alignment(), "Q", tree), "reference row missing");
        var q = Alignment(); q["Q"] = q["A"];
        Assert.Throws<ArgumentException>(() => CreateAlignedSiteBranchLengthScorer(Utr, q, "Q", tree), "reference not a leaf");
        Assert.Throws<ArgumentException>(() => CreateAlignedSiteBranchLengthScorer(Utr + "A", Alignment(), "A", tree), "row differs from mRnaSequence");
        var nul = Alignment(); nul["B"] = null!;
        Assert.Throws<ArgumentNullException>(() => CreateAlignedSiteBranchLengthScorer(Utr, nul, "A", tree));
        var score = Scorer();
        Assert.Throws<ArgumentOutOfRangeException>(() => score(new TargetSite(0, Utr.Length, "", "x", TargetSiteType.ThreePrimeCompensatory, 0, 0, 0, "")));
    }
}
