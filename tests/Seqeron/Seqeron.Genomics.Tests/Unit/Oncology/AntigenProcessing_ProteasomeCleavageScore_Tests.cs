// NEO-PROCESS-001 — ProteaSMM proteasomal cleavage score (constitutive / immuno matrices of the IEDB processing tool)
// Evidence: docs/Evidence/NEO-PROCESS-001-Evidence.md (S5 pt 3, S6 pt 2; hand computation H5; deviation D2)
// TestSpec: tests/TestSpecs/NEO-PROCESS-001.md (M10, M11, M14, INV-4)
// Source: Tenzer S et al. (2005). Cell Mol Life Sci 62:1025-1037. https://doi.org/10.1007/s00018-005-4528-2
//         IEDB MHC-I processing prediction (proteasome score), API https://tools-cluster-interface.iedb.org/tools_api/processing/
//         epytope 4.0.1 ProteaSMMConsecutive / ProteaSMMImmuno (BSD-3-Clause); oracle corpus neo_process_oracle.jsonl (kind iedb)
// Research-grade, alpha, not for clinical or diagnostic use.

using Seqeron.Genomics.Oncology;
using static Seqeron.Genomics.Tests.Unit.Oncology.AntigenProcessingOracle;

namespace Seqeron.Genomics.Tests.Unit.Oncology;

[TestFixture]
public class AntigenProcessing_ProteasomeCleavageScore_Tests
{
    [TestCase("immuno", ProteasomeType.Immuno)]
    [TestCase("constitutive", ProteasomeType.Constitutive)]
    public void M10_ProteasomeScore_MatchesIedbForInteriorWindows(string iedbName, ProteasomeType type)
    {
        double[] scores = AntigenProcessing.ProteasomeCleavageScores(M2, type);
        var rows = NetCtl("iedb").Where(r => Str(r, "proteasome") == iedbName).ToList();
        Assert.That(rows, Has.Count.EqualTo(354), "oracle: 8..11-mers of the 97-residue M2 protein per proteasome type");
        int compared = 0;
        foreach (var row in rows)
        {
            int end = Int(row, "end"); // 1-based C-terminal residue
            if (end > M2.Length - 4)
            {
                continue; // D2: fewer than 4 downstream residues, the service pads the window differently
            }
            compared++;
            Assert.That(scores[end - 1], Is.EqualTo(Num(row, "proteasome_score")).Within(1e-4),
                $"IEDB proteasome_score ({iedbName}) of {Str(row, "peptide")} ending at residue {end}; 4-decimal print, observed max 5.2e-5 (S5 pt 3)");
        }
        Assert.That(compared, Is.GreaterThan(300), "interior rows compared");
    }

    // H5: LLTEVETPI ends at residue 11; window residues 6..15 = EVETPIRNEW.
    [Test]
    public void M11_Hand_LLTEVETPI_Immuno()
    {
        Assert.That(M2.Substring(5, 10), Is.EqualTo("EVETPIRNEW"), "H5: window P6..P4' around the C-terminal I (residue 11)");
        Assert.That(AntigenProcessing.ProteasomeCleavageScore(M2, 10, ProteasomeType.Immuno), Is.EqualTo(0.82017208).Within(1e-8),
            "H5: 1.23437 + sum of the 10 immuno matrix entries = 0.82017208 (IEDB prints 0.8202)");
    }

    [Test]
    public void M11_Hand_LLTEVETPI_Constitutive()
    {
        Assert.That(AntigenProcessing.ProteasomeCleavageScore(M2, 10, ProteasomeType.Constitutive), Is.EqualTo(0.81205).Within(1e-5),
            "H5: 1.03283 + sum of the 10 constitutive matrix entries = 0.81205 (IEDB prints 0.8120)");
    }

    // The score is constant + sum of the matrix entries of the window (S6 pt 2), evaluated here from the public matrix accessor.
    [TestCase(ProteasomeType.Immuno)]
    [TestCase(ProteasomeType.Constitutive)]
    public void M11_Score_Equals_Constant_Plus_WindowSum(ProteasomeType type)
    {
        const string window = "EVETPIRNEW";
        double expected = AntigenProcessing.ProteasomeConstant(type);
        for (int j = 0; j < window.Length; j++)
        {
            expected += AntigenProcessing.ProteasomeMatrixValue(type, j, window[j]);
        }
        Assert.That(AntigenProcessing.ProteasomeCleavageScore(M2, 10, type), Is.EqualTo(expected).Within(1e-12), "S6 pt 2: con + sum_j M[j][window_j]");
    }

    // INV-4: shifting the context outside the window does not change the score.
    [Test]
    public void Inv4_Score_DependsOnlyOnTheWindow()
    {
        string a = "AAAAA" + "EVETPIRNEW" + "CCCCC";
        string b = "WWWWWWWW" + "EVETPIRNEW" + "YYYYYYYY";
        Assert.That(AntigenProcessing.ProteasomeCleavageScore(b, 8 + 5, ProteasomeType.Immuno),
            Is.EqualTo(AntigenProcessing.ProteasomeCleavageScore(a, 5 + 5, ProteasomeType.Immuno)), "INV-4");
        Assert.That(AntigenProcessing.ProteasomeCleavageScore(a, 10, ProteasomeType.Immuno),
            Is.EqualTo(AntigenProcessing.ProteasomeCleavageScore(M2, 10, ProteasomeType.Immuno)), "INV-4: same window EVETPIRNEW");
    }

    [Test]
    public void M14_WindowOutsideTheProtein()
    {
        int n = M2.Length;
        for (int i = 0; i < 5; i++)
        {
            Assert.That(AntigenProcessing.TryProteasomeCleavageScore(M2, i, ProteasomeType.Immuno, out double score), Is.False, $"index {i}: fewer than 5 upstream residues");
            Assert.That(score, Is.NaN);
        }
        for (int i = n - 4; i < n; i++)
        {
            Assert.That(AntigenProcessing.TryProteasomeCleavageScore(M2, i, ProteasomeType.Constitutive, out double score), Is.False, $"index {i}: fewer than 4 downstream residues");
            Assert.That(score, Is.NaN);
        }
        Assert.That(AntigenProcessing.TryProteasomeCleavageScore(M2, 5, ProteasomeType.Immuno, out double first), Is.True, "index 5 is the first full window");
        Assert.That(AntigenProcessing.TryProteasomeCleavageScore(M2, n - 5, ProteasomeType.Immuno, out double last), Is.True, "index n-5 is the last full window");
        Assert.That(first, Is.Not.NaN);
        Assert.That(last, Is.Not.NaN);

        double[] all = AntigenProcessing.ProteasomeCleavageScores(M2, ProteasomeType.Immuno);
        Assert.That(all, Has.Length.EqualTo(n));
        for (int i = 0; i < n; i++)
        {
            Assert.That(double.IsNaN(all[i]), Is.EqualTo(i < 5 || i > n - 5), $"index {i}: NaN exactly where the window leaves the protein");
        }
        Assert.That(all[5], Is.EqualTo(first));
        Assert.That(all[n - 5], Is.EqualTo(last));

        Assert.Throws<ArgumentOutOfRangeException>(() => AntigenProcessing.ProteasomeCleavageScore(M2, 4, ProteasomeType.Immuno), "window starts before the protein");
        Assert.Throws<ArgumentOutOfRangeException>(() => AntigenProcessing.ProteasomeCleavageScore(M2, n - 4, ProteasomeType.Immuno), "window ends after the protein");
        Assert.Throws<ArgumentOutOfRangeException>(() => AntigenProcessing.ProteasomeCleavageScore(M2, -1, ProteasomeType.Immuno));
        Assert.Throws<ArgumentOutOfRangeException>(() => AntigenProcessing.ProteasomeCleavageScore(M2, n, ProteasomeType.Immuno));
        Assert.Throws<ArgumentOutOfRangeException>(() => AntigenProcessing.ProteasomeCleavageScore(M2, 10, (ProteasomeType)5));
    }

    [Test]
    public void ShortProtein_HasNoFullWindow()
    {
        Assert.That(AntigenProcessing.ProteasomeCleavageScores("ACDEFGHIK", ProteasomeType.Immuno), Has.All.NaN, "9 residues < 10-residue window (Evidence corner 6)");
        Assert.That(AntigenProcessing.ProteasomeCleavageScores("ACDEFGHIKL", ProteasomeType.Immuno).Count(double.IsFinite), Is.EqualTo(1), "10 residues: exactly one window (index 5)");
    }

    [Test]
    public void InvalidInput_Throws()
    {
        Assert.Throws<ArgumentNullException>(() => AntigenProcessing.ProteasomeCleavageScores(null!, ProteasomeType.Immuno));
        Assert.Throws<ArgumentException>(() => AntigenProcessing.ProteasomeCleavageScores("", ProteasomeType.Immuno));
        Assert.Throws<ArgumentException>(() => AntigenProcessing.ProteasomeCleavageScores("ACDEFGHIKLXA", ProteasomeType.Immuno), "assumption 1");
        Assert.Throws<ArgumentException>(() => AntigenProcessing.TryProteasomeCleavageScore("ACDEFGH*KL", 5, ProteasomeType.Immuno, out _));
        Assert.Throws<ArgumentOutOfRangeException>(() => AntigenProcessing.ProteasomeConstant((ProteasomeType)9));
        Assert.Throws<ArgumentOutOfRangeException>(() => AntigenProcessing.ProteasomeMatrixValue(ProteasomeType.Immuno, 10, 'A'));
        Assert.Throws<ArgumentOutOfRangeException>(() => AntigenProcessing.ProteasomeMatrixValue(ProteasomeType.Immuno, -1, 'A'));
        Assert.That(AntigenProcessing.ProteasomeWindowLength, Is.EqualTo(10));
        Assert.That(AntigenProcessing.ProteasomeResiduesUpstream, Is.EqualTo(6));
    }
}
