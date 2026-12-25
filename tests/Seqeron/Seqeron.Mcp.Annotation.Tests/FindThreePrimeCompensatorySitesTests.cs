using NUnit.Framework;
using Seqeron.Genomics.Annotation;
using Seqeron.Mcp.Annotation.Tools;

namespace Seqeron.Mcp.Annotation.Tests;

[TestFixture]
public class FindThreePrimeCompensatorySitesTests
{
    private static readonly MiRnaDto Let7a = ToDto(MiRnaAnalyzer.CreateMiRna("let-7a", MiRnaTestSequences.Let7a));

    private static MiRnaDto ToDto(MiRnaAnalyzer.MiRna m) => new(m.Name, m.Sequence, m.SeedSequence, m.SeedStart, m.SeedEnd);

    // reverse complement of let-7a nt 1..22 with the partner of nt 2 = U (G:U wobble), 20 A flanks: one 8mer, Start 34, End 41.
    private static readonly string Utr = BuildUtr();

    private static string BuildUtr()
    {
        char[] t = MiRnaAnalyzer.GetReverseComplement(MiRnaTestSequences.Let7a.Substring(0, 22)).ToCharArray();
        t[22 - 2] = 'U';
        return new string('A', 20) + new string(t) + new string('A', 20);
    }

    private const string Tree = "((A:0.3,B:0.4):0.2,((C:0.5,D:0.1):0.6,F:0.2):0.1);";

    // A, B, D, F carry the site, C has a different letter inside it: Bls(A,B,D,F) = 0.3+0.4+0.2 (A,B,AB node) + 0.1 (D) + 0.6 (CD node) + 0.2 (F) + 0.1 (X node) = 1.9.
    private static Dictionary<string, string> Alignment()
    {
        char[] c = Utr.ToCharArray();
        c[36] = c[36] == 'A' ? 'G' : 'A';
        return new() { ["A"] = Utr, ["B"] = Utr, ["C"] = new string(c), ["D"] = Utr, ["F"] = Utr };
    }

    [Test]
    public void FindThreePrimeCompensatorySites_Schema_ValidatesCorrectly()
    {
        Assert.DoesNotThrow(() => AnnotationTools.FindThreePrimeCompensatorySites(Utr, Let7a));
        Assert.Catch<ArgumentException>(() => AnnotationTools.FindThreePrimeCompensatorySites("", Let7a));
        Assert.Catch<ArgumentException>(() => AnnotationTools.FindThreePrimeCompensatorySites(null!, Let7a));
        Assert.Catch<ArgumentException>(() => AnnotationTools.FindThreePrimeCompensatorySites(Utr, null!));
        Assert.Catch<ArgumentException>(() => AnnotationTools.FindThreePrimeCompensatorySites(Utr, Let7a with { Sequence = "" }));
        Assert.Catch<ArgumentException>(() => AnnotationTools.FindThreePrimeCompensatorySites(Utr, Let7a, minScoreGu: -1));
        Assert.Catch<ArgumentException>(() => AnnotationTools.FindThreePrimeCompensatorySites(Utr, Let7a, minScoreMismatch: double.NaN));
        Assert.Catch<ArgumentException>(() => AnnotationTools.FindThreePrimeCompensatorySites(Utr, Let7a, minBranchLength: double.PositiveInfinity));
        // conservation arguments
        Assert.Catch<ArgumentException>(() => AnnotationTools.FindThreePrimeCompensatorySites(Utr, Let7a, newick: Tree), "tree without alignment");
        Assert.Catch<ArgumentException>(() => AnnotationTools.FindThreePrimeCompensatorySites(Utr, Let7a, targetScanBin: 1), "tree without alignment");
        Assert.Catch<ArgumentException>(() => AnnotationTools.FindThreePrimeCompensatorySites(Utr, Let7a, alignedUtrs: Alignment()), "no tree");
        Assert.Catch<ArgumentException>(() => AnnotationTools.FindThreePrimeCompensatorySites(Utr, Let7a, alignedUtrs: Alignment(), newick: Tree, targetScanBin: 1), "two trees");
        Assert.Catch<ArgumentException>(() => AnnotationTools.FindThreePrimeCompensatorySites(Utr, Let7a, alignedUtrs: new(), newick: Tree));
        Assert.Catch<ArgumentException>(() => AnnotationTools.FindThreePrimeCompensatorySites(Utr, Let7a, alignedUtrs: Alignment(), referenceSpecies: "Q", newick: Tree));
        Assert.Catch<ArgumentException>(() => AnnotationTools.FindThreePrimeCompensatorySites(Utr, Let7a, alignedUtrs: Alignment(), referenceSpecies: "", newick: Tree));
        Assert.Catch<ArgumentException>(() => AnnotationTools.FindThreePrimeCompensatorySites(Utr, Let7a, alignedUtrs: Alignment(), referenceSpecies: "A", newick: "(A:1,B:"));
        Assert.Catch<ArgumentException>(() => AnnotationTools.FindThreePrimeCompensatorySites(Utr + "A", Let7a, alignedUtrs: Alignment(), referenceSpecies: "A", newick: Tree), "reference row != mRNA");
        Assert.Catch<ArgumentException>(() => AnnotationTools.FindThreePrimeCompensatorySites(Utr, Let7a, alignedUtrs: Alignment(), referenceSpecies: "A", targetScanBin: 11));
    }

    [Test]
    public void FindThreePrimeCompensatorySites_Binding_FindsWobbleSite_WithoutConservation()
    {
        var r = AnnotationTools.FindThreePrimeCompensatorySites(Utr, Let7a);
        var site = r.Sites.Single();
        Assert.Multiple(() =>
        {
            Assert.That(site.Type, Is.EqualTo("ThreePrimeCompensatory"));
            Assert.That((site.Start, site.End, site.SeedMatchLength, site.Score), Is.EqualTo((34, 41, 6, 0.0)));
            Assert.That(r.BranchLengthScores, Is.Null);
        });
        Assert.That(AnnotationTools.FindThreePrimeCompensatorySites(Utr, Let7a, minScoreGu: 1000).Sites, Is.Empty, "G:U cut-off is a parameter");
    }

    [Test]
    public void FindThreePrimeCompensatorySites_Binding_ConservationFilter_Newick()
    {
        var kept = AnnotationTools.FindThreePrimeCompensatorySites(Utr, Let7a, alignedUtrs: Alignment(), referenceSpecies: "A", newick: Tree);
        Assert.That(kept.Sites, Has.Count.EqualTo(1));
        Assert.That(kept.BranchLengthScores!.Single(), Is.EqualTo(1.9).Within(1e-12), "A, B, D, F (C differs inside the site)");
        var dropped = AnnotationTools.FindThreePrimeCompensatorySites(Utr, Let7a, alignedUtrs: Alignment(), referenceSpecies: "A", newick: Tree, minBranchLength: 1.9001);
        Assert.That(dropped.Sites, Is.Empty);
        Assert.That(dropped.BranchLengthScores, Is.Empty);
    }

    [Test]
    public void FindThreePrimeCompensatorySites_Binding_ConservationFilter_TargetScanBin_DelegatesToLibrary()
    {
        // TargetScan bin trees use NCBI taxonomy ids; the reference 9606 plus chimp 9598 and mouse 10090 carry the site.
        var aln = new Dictionary<string, string> { ["9606"] = Utr, ["9598"] = Utr, ["10090"] = Utr };
        var r = AnnotationTools.FindThreePrimeCompensatorySites(Utr, Let7a, alignedUtrs: aln, targetScanBin: 3, minBranchLength: 0);
        double expected = MiRnaAnalyzer.ComputeBranchLengthScore(MiRnaAnalyzer.GetTargetScanBinTree(3), new[] { "9606", "9598", "10090" });
        Assert.That(expected, Is.GreaterThan(0));
        Assert.That(r.BranchLengthScores!.Single(), Is.EqualTo(expected));
        var direct = MiRnaAnalyzer.FindThreePrimeCompensatorySites(Utr, MiRnaAnalyzer.CreateMiRna("let-7a", MiRnaTestSequences.Let7a)).Single();
        Assert.That((r.Sites.Single().Start, r.Sites.Single().End, r.Sites.Single().Alignment), Is.EqualTo((direct.Start, direct.End, direct.Alignment)));
        Assert.That(AnnotationTools.FindThreePrimeCompensatorySites(Utr, Let7a, alignedUtrs: aln, targetScanBin: 3, minBranchLength: expected + 0.001).Sites, Is.Empty);
    }
}
