// NEO-PROCESS-001 — TAP transport efficiency (Peters 2003 matrix, NetCTL / NetCTLpan rule)
// Evidence: docs/Evidence/NEO-PROCESS-001-Evidence.md (S1, S2, S4, S5, S6; hand computations H1-H3)
// TestSpec: tests/TestSpecs/NEO-PROCESS-001.md (M1-M7, M13, S1-S5, S7)
// Source: Larsen MV et al. (2005). Eur J Immunol 35:2295-2303. https://doi.org/10.1002/eji.200425811
//         Stranzl T et al. (2010). Immunogenetics 62:357-368. https://doi.org/10.1007/s00251-010-0441-4
//         Peters B et al. (2003). J Immunol 171:1741-1749 (matrix values: NetCTL 1.1 tap.logodds.mat = epytope 4.0.1 smmtap_9)
//         Oracles: NetCTL 1.1 tappred_mat / NetCTLpan 1.1 / IEDB processing API (IEDB_NetChop-3.0), corpus neo_process_oracle.jsonl
// Research-grade, alpha, not for clinical or diagnostic use.

using Seqeron.Genomics.Oncology;
using static Seqeron.Genomics.Tests.Unit.Oncology.AntigenProcessingOracle;

namespace Seqeron.Genomics.Tests.Unit.Oncology;

[TestFixture]
public class AntigenProcessing_TapTransportEfficiency_Tests
{
    private const double PrintedTap = 6e-4; // 3-decimal print of the original tools (rounding <= 5e-4)

    #region M1 - matrix content

    [Test]
    public void M1_TapMatrix_EqualsOracleMatricesRow()
    {
        JsonElementMatrixCheck("smmtap_9", 9, (p, r) => AntigenProcessing.TapMatrixValue(p, r), "TAP matrix (S6 pt 1 = NetCTL tap.logodds.mat, S4 pt 3)");
        Assert.That(NetCtl("tap_matrix_identity").Single().GetProperty("identical_to_netctl_tap_logodds_mat").GetBoolean(), Is.True,
            "oracle: smmtap_9 equals the NetCTL file (S4 pt 3 + S6 pt 1)");
    }

    [TestCase(ProteasomeType.Immuno, "proteasmm_i_10", 1.23437)]
    [TestCase(ProteasomeType.Constitutive, "proteasmm_c_10", 1.03283)]
    public void M1_ProteasomeMatrix_EqualsOracleMatricesRow(ProteasomeType type, string key, double constant)
    {
        JsonElementMatrixCheck(key, 10, (p, r) => AntigenProcessing.ProteasomeMatrixValue(type, p, r), $"{key} (S6 pt 2)");
        Assert.That(AntigenProcessing.ProteasomeConstant(type), Is.EqualTo(constant), $"{key} constant (S6 pt 2)");
        Assert.That(Matrix(key).GetProperty("-1").GetProperty("con").GetDouble(), Is.EqualTo(AntigenProcessing.ProteasomeConstant(type)), $"{key} constant == oracle");
    }

    private static void JsonElementMatrixCheck(string key, int positions, Func<int, char, double> actual, string what)
    {
        System.Text.Json.JsonElement matrix = Matrix(key);
        for (int p = 0; p < positions; p++)
        {
            foreach (char r in Alphabet)
            {
                double expected = matrix.GetProperty(p.ToString()).GetProperty(r.ToString()).GetDouble();
                Assert.That(actual(p, r), Is.EqualTo(expected), $"{what} position {p} residue {r} must equal the oracle value exactly");
            }
        }
    }

    #endregion

    #region M2/M3 - single 9-mers

    // H1: SYFPEITHI: 0.2*(-0.56 - 0.67 - 1.05) + (-0.52) = -0.976 raw; NetCTL sign is the negative.
    [Test]
    public void M2_TapScore_SYFPEITHI_Hand()
    {
        Assert.That(AntigenProcessing.TapScore("SYFPEITHI"), Is.EqualTo(0.976).Within(1e-12),
            "H1: -(0.2*(-0.56-0.67-1.05) + (-0.52)) = 0.976; original tappred_mat prints -0.9760 (S4 pt 3)");
    }

    [Test]
    public void M3_TapScore_Matches27TappredRows()
    {
        var rows = NetCtl("tappred");
        Assert.That(rows, Has.Count.EqualTo(27), "oracle: 2 + 25 9-mers (S4 pt 3)");
        foreach (var row in rows)
        {
            string peptide = Str(row, "peptide");
            Assert.That(AntigenProcessing.TapScore(peptide), Is.EqualTo(-Num(row, "raw")).Within(1e-9),
                $"tappred_mat raw score of {peptide} (negated for the NetCTL sign), S4 pt 3");
        }
    }

    #endregion

    #region M4 - NetCTLpan rows

    [TestCase(8)]
    [TestCase(9)]
    [TestCase(10)]
    [TestCase(11)]
    public void M4_TapTransportEfficiencies_MatchNetCtlPanM2(int length)
    {
        var rows = NetCtl("netctlpan").Where(r => Str(r, "protein") == "m2" && Int(r, "length") == length).ToList();
        double[] actual = AntigenProcessing.TapTransportEfficiencies(M2, length, TapPrecursorPolicy.PeptideOnly);
        Assert.That(rows, Has.Count.EqualTo(M2.Length - length + 1), "oracle: every window of M2");
        Assert.That(actual, Has.Length.EqualTo(rows.Count));
        foreach (var row in rows)
        {
            int start = Int(row, "start");
            Assert.That(M2.Substring(start - 1, length), Is.EqualTo(Str(row, "peptide")), "oracle row peptide");
            Assert.That(actual[start - 1], Is.EqualTo(Num(row, "tap")).Within(PrintedTap),
                $"NetCTLpan 1.1 tap of {Str(row, "peptide")} (length {length}, start {start}); S1 pt 3, S2 pt 3, S4 pt 4");
        }
    }

    #endregion

    #region M5/M6 - hand cases

    // H2: nonamer LLTEVETPI -0.516 -> 0.516; precursor SLLTEVETPI -0.636 -> 0.636; mean 0.576.
    [Test]
    public void M5_TapWithPrecursor_Hand()
    {
        Assert.That(AntigenProcessing.TapTransportEfficiency("LLTEVETPI", 'S'), Is.EqualTo(0.576).Within(1e-12),
            "H2: (0.516 + 0.636)/2 = 0.576 (NetCTLpan row start 3 prints 0.576)");
    }

    // H3: no precursor: -(0.2*(-0.38-0.34-0.11) + 0.72) = -0.554
    [Test]
    public void M6_ProteinStart_PeptideOnly_Hand()
    {
        Assert.That(AntigenProcessing.TapTransportEfficiency("MSLLTEVET", null, TapPrecursorPolicy.PeptideOnly), Is.EqualTo(-0.554).Within(1e-12),
            "H3: -(0.2*(-0.38-0.34-0.11) + 0.72) = -0.554 (NetCTLpan row start 1)");
    }

    #endregion

    #region M7 - NetCTL 1.1 zero pad

    [Test]
    public void M7_ZeroPad_Matches115RowsOfTheShippedExample()
    {
        var rows = NetCtl("netctl_test");
        double[] actual = AntigenProcessing.TapTransportEfficiencies(NetCtlExampleProtein, 9, TapPrecursorPolicy.ZeroPad);
        Assert.That(rows, Has.Count.EqualTo(115), "S4 pt 2: 115 rows");
        Assert.That(actual, Has.Length.EqualTo(115));
        foreach (var row in rows)
        {
            int start = Int(row, "start");
            Assert.That(NetCtlExampleProtein.Substring(start - 1, 9), Is.EqualTo(Str(row, "peptide")));
            Assert.That(actual[start - 1], Is.EqualTo(Num(row, "tap")).Within(PrintedTap),
                $"NetCTL 1.1 shipped test.out tap of {Str(row, "peptide")} (S4 pt 2)");
        }
        Assert.That(actual[0], Is.EqualTo(-1.881).Within(PrintedTap),
            "H3: ((-2.044) + (-1.718))/2 = -1.881 for MAGRSGDND with the pad-0 precursor (S4 pt 2)");
    }

    [Test]
    public void M7_ZeroPad_Hand_MAGRSGDND()
    {
        // H3: nonamer -(0.2*(-0.38-0.25+1.70) + 1.83) = -2.044; precursor -(0.2*(0 - 0.46 - 0.10) + 1.83) = -1.718.
        Assert.That(AntigenProcessing.TapTransportEfficiency("MAGRSGDND", null, TapPrecursorPolicy.ZeroPad), Is.EqualTo((-2.044 + -1.718) / 2).Within(1e-12),
            "H3 hand computation of the NetCTL 1.1 first row");
    }

    #endregion

    #region M13 - IEDB unit conversion

    [Test]
    public void M13_TapLog10Units_MatchesIedbForPeptidesWithPrecursor()
    {
        var rows = NetCtl("iedb").Where(r => Int(r, "start") > 1).ToList();
        Assert.That(rows, Is.Not.Empty);
        foreach (var row in rows)
        {
            int start = Int(row, "start");
            string peptide = M2.Substring(start - 1, Int(row, "length"));
            double actual = AntigenProcessing.ToLog10Units(AntigenProcessing.TapTransportEfficiency(peptide, M2[start - 2]));
            Assert.That(actual, Is.EqualTo(Num(row, "tap_score")).Within(3e-3),
                $"IEDB tap_score of {peptide} (start {start}) = ln-score / ln 10; residual is the unrounded service matrix (S5 pt 3, D1)");
        }
    }

    [Test]
    public void ToLog10Units_DividesByLn10()
    {
        Assert.That(AntigenProcessing.ToLog10Units(Math.Log(10.0)), Is.EqualTo(1.0).Within(1e-15), "ln(10)/ln(10) = 1 (S5 pt 3 unit conversion)");
        Assert.That(AntigenProcessing.ToLog10Units(0.576), Is.EqualTo(0.2501).Within(5e-5), "H2: 0.576/ln 10 = 0.2501");
    }

    #endregion

    #region SHOULD

    [TestCase("SYFPEIT")]            // length 7
    [TestCase("SYFPEITHIAKLMNP")]    // length 15
    public void S1_TapScore_LengthOutsideRange_Throws(string peptide)
    {
        Assert.Throws<ArgumentOutOfRangeException>(() => AntigenProcessing.TapScore(peptide), "assumption 2: TAP is defined for 8..14");
    }

    [Test]
    public void S1_TapScore_InvalidInput_Throws()
    {
        Assert.Throws<ArgumentNullException>(() => AntigenProcessing.TapScore(null!));
        Assert.Throws<ArgumentException>(() => AntigenProcessing.TapScore(""));
        Assert.Throws<ArgumentException>(() => AntigenProcessing.TapScore("SYFPEITHX"), "assumption 1: X has no matrix column");
        Assert.Throws<ArgumentException>(() => AntigenProcessing.TapScore("SYFPEITH*"));
        Assert.Throws<ArgumentException>(() => AntigenProcessing.TapScore("SYFPEIT1I"));
        Assert.Throws<ArgumentException>(() => AntigenProcessing.TapTransportEfficiency("SYFPEITHI", 'X'), "precursor residue must be standard");
        Assert.Throws<ArgumentOutOfRangeException>(() => AntigenProcessing.TapTransportEfficiency("SYFPEITHI", null, (TapPrecursorPolicy)7));
        Assert.Throws<ArgumentOutOfRangeException>(() => AntigenProcessing.TapScore("SYFPEITHI", -0.1));
        Assert.Throws<ArgumentOutOfRangeException>(() => AntigenProcessing.TapScore("SYFPEITHI", double.NaN));
        Assert.Throws<ArgumentOutOfRangeException>(() => AntigenProcessing.TapMatrixValue(9, 'A'));
        Assert.Throws<ArgumentException>(() => AntigenProcessing.TapMatrixValue(0, 'X'));
    }

    [Test]
    public void S2_TapScore_LowerCase_EqualsUpperCase()
    {
        Assert.That(AntigenProcessing.TapScore("syfpeithi"), Is.EqualTo(AntigenProcessing.TapScore("SYFPEITHI")), "assumption 1: lower case is upper-cased");
    }

    // 12-mer SYFPEITHIAKL: -(0.2*(-0.56-0.67-1.05) + m9[L] = -0.94) = 0.456 + 0.94 = 1.396;
    // 14-mer SYFPEITHIAAAAK: m9[K] = -0.45 -> 0.456 + 0.45 = 0.906.
    [Test]
    public void S3_TapScore_Longer_Peptides_Hand()
    {
        Assert.That(AntigenProcessing.TapScore("SYFPEITHIAKL"), Is.EqualTo(1.396).Within(1e-12), "INV-1 / assumption 2: 4 matrix entries of a 12-mer");
        Assert.That(AntigenProcessing.TapScore("SYFPEITHIAAAAK"), Is.EqualTo(0.906).Within(1e-12), "INV-1 / assumption 2: 4 matrix entries of a 14-mer");
    }

    // INV-1: only residues 1-3 and the last residue influence the score.
    [Test]
    public void S4_Interior_Residues_DoNotInfluence_TapScore()
    {
        double reference = AntigenProcessing.TapScore("SYFPEITHIK");
        Assert.That(AntigenProcessing.TapScore("SYFAAAAAAK"), Is.EqualTo(reference), "INV-1: residues 4..L-1 are not part of the score");
        Assert.That(AntigenProcessing.TapScore("SYFWWWWWWK"), Is.EqualTo(reference), "INV-1");
        Assert.That(AntigenProcessing.TapScore("SYGPEITHIK"), Is.Not.EqualTo(reference), "residue 3 does influence the score (matrix column 3)");
    }

    [Test]
    public void S5_ProteinShorterThanPeptide_ReturnsEmpty()
    {
        Assert.That(AntigenProcessing.TapTransportEfficiencies("ACDE", 8), Is.Empty, "no window of length 8 in 4 residues");
        Assert.That(AntigenProcessing.TapTransportEfficiencies("ACDEFGH", 8), Is.Empty, "n < L");
        Assert.That(AntigenProcessing.TapTransportEfficiencies("ACDEFGHI", 8), Has.Length.EqualTo(1), "n == L gives one window");
    }

    [Test]
    public void S7_WeightConstant_And_Policies()
    {
        Assert.That(AntigenProcessing.TapNTerminalWeight, Is.EqualTo(0.2), "Larsen 2005: N-terminal contribution down-weighted by 0.2");
        Assert.That(AntigenProcessing.TapMinPeptideLength, Is.EqualTo(8));
        Assert.That(AntigenProcessing.TapMaxPeptideLength, Is.EqualTo(14));
        // The two policies differ only at the protein start.
        string p = "MAGRSGDNDEELLKAV";
        double[] a = AntigenProcessing.TapTransportEfficiencies(p, 9, TapPrecursorPolicy.PeptideOnly);
        double[] b = AntigenProcessing.TapTransportEfficiencies(p, 9, TapPrecursorPolicy.ZeroPad);
        Assert.That(a[0], Is.Not.EqualTo(b[0]), "the first peptide has no precursor: policies differ");
        for (int i = 1; i < a.Length; i++)
        {
            Assert.That(a[i], Is.EqualTo(b[i]), $"start {i} has a precursor: policies agree");
        }
    }

    [Test]
    public void C4_Determinism()
    {
        Assert.That(AntigenProcessing.TapTransportEfficiencies(M2, 9), Is.EqualTo(AntigenProcessing.TapTransportEfficiencies(M2, 9)), "repeated calls are identical");
    }

    #endregion
}
