using NUnit.Framework;
using Seqeron.Mcp.Population.Tools;

namespace Seqeron.Mcp.Population.Tests;

/// <summary>
/// Schema + binding tests of ihs_unphased, nsl_from_haplotypes, ihh12_from_haplotypes, xpehh_scan, rehh_scan and
/// rehh_cross_population (audit items A18-A20). Reference values are the outputs of selscan 3.2.0, scikit-allel 1.3.13 and
/// rehh 3.2.3 on exactly these data (see PopulationGeneticsAnalyzer_SelectionScans_Tests).
/// </summary>
[TestFixture]
public class SelectionScanTests
{
    private static readonly int[] Positions = new[] { 10000, 11862, 13967, 15352, 17632, 18202, 21103, 51103, 53410, 54529, 56570, 58034, 59554, 61754, 62852, 65299, 66855, 68128 };
    private static readonly string[] Pop1 = new[] { "111111000001100111", "111110000001110111", "110110100000101010", "111110100000101010", "111111000001110111", "100011000000011010", "111100000001110101", "111100110000111010", "100011000000011010", "111110100000001010", "111111000001110111", "100011100000011010" };
    private static readonly string[] Pop2 = new[] { "111111100011110111", "100011000000011010", "111110100000101010", "111111000011111101", "111111000101110111", "110111000001110111", "111010100010101010", "111100100000100110", "111111000001110111", "111111000000010111" };
    private static readonly string[] Genotypes1 = new[] { "222221000002210222", "221220200000202020", "211122000001121121", "222200110001221111", "211121100000012020", "211122100001121121" };
    private static readonly double[] SelscanUnphasedLog10 = new[] { double.NaN, 0.251313, 0.141345, 0.27779, 0.437578, 0.689513, -0.290921, double.NaN, double.NaN, double.NaN, double.NaN, -0.469577, 0.0413927, 0.883965, 0.23515, -0.220722, double.NaN, -0.563148 };
    private static readonly double[] SelscanIhh12 = new[] { double.NaN, 0.0130124, 0.0128175, 0.0155333, 0.0197184, 0.0198985, 0.0308891, double.NaN, double.NaN, double.NaN, double.NaN, 0.0276686, 0.0200603, 0.0146934, 0.01653, 0.01653, double.NaN, 0.0131611 };
    private static readonly double[] SelscanXpEhhLog10 = new[] { double.NaN, -0.123753, -0.118414, -0.147988, -0.162346, -0.170911, 0.0049154, -0.0258959, double.NaN, 0.0847124, 0.323032, 0.278514, 0.234829, 0.06733, 0.264239, 0.252645, 0.148715, 0.213141 };
    private static readonly double[] SelscanNslA = new[] { double.NaN, -0.330067, 0.00194553, -0.255365, -0.136411, 0.0704386, -0.0763216, double.NaN, double.NaN, double.NaN, double.NaN, 0.289614, -0.111632, -0.0220521, -0.146124, 0.146124, double.NaN, 0.146124 };
    private static readonly double[] AllelNsl = new[] { double.NaN, -0.5923424814379799, 0.06899287148695142, -0.5091435375830059, -0.11421796949188724, 0.38738143267486885, -0.3473725512764188, double.NaN, double.NaN, double.NaN, double.NaN, 0.3950664008872658, -0.4837236939881992, 0.04652001563489291, -0.3127020172873009, 0.31270201728730096, double.NaN, -0.042501256039975156 };
    private static readonly double[] AllelXpEhh = new[] { -0.2436949586074245, -0.27958329691880585, -0.2651039840495358, -0.333540962173154, -0.37904934336557133, -0.40011824697363657, 0.00319424905121528, -0.06888994881922009, -0.021886805820345575, 0.20515184668838507, 0.7587107898526289, 0.6704358129257209, 0.5837109971096416, 0.1477085160341542, 0.7623691644522158, 0.7306599000365676, 0.46990747122122123, 0.6621779295685347 };
    private static readonly double[] RehhPhasedIhhFirst = new[] { 0.0, 22904.6, 10871.6, 22904.6, 9100.97625, 16427.4333333333, 41521.4571428571, 30303.8272727273, 25801.7060606061, 25801.7060606061, 25801.7060606061, 24268.3857142857, 32473.85, 10149.5875, 28827.3, 10560.4614583333, 0.0, 10560.4614583333 };
    private static readonly double[] RehhPhasedIhhSecond = new[] { 4992.25833333333, 8617.14722222222, 10969.055952381, 11048.5444444444, 13983.1777777778, 29840.9666666667, 30762.6, 0.0, 0.0, 0.0, 0.0, 45033.5, 18074.1892857143, 14040.4571428571, 10560.4614583333, 28827.3, 6155.64412878788, 14603.6 };
    private static readonly double[] RehhPhasedIes = new[] { 4992.25833333333, 4611.3946969697, 4337.44015151515, 5893.88787878788, 8770.74393939394, 8932.75159090909, 16331.1, 24768.7893939394, 25801.7060606061, 25801.7060606061, 25801.7060606061, 13003.7439393939, 9210.84242424242, 5555.19867424242, 6292.44109848485, 6292.44109848485, 4684.57407575757, 4123.05892424242 };
    private static readonly double[] RehhPhasedInes = new[] { 4992.25833333333, 9583.17692307692, 10888.0852941176, 11960.5487179487, 13825.85, 23134.2, 38050.8580645161, 30303.8272727273, 25801.7060606061, 25801.7060606061, 25801.7060606061, 30966.8096774194, 20615.3058823529, 13316.9970588235, 16456.6161290323, 16456.6161290323, 6155.64412878788, 11868.3258064516 };
    private static readonly double[] RehhPhasedIhs = new[] { double.NaN, 1.08387543982135, -0.741546635742401, 0.623971598050837, double.NaN, double.NaN, 1.29358756399338, double.NaN, double.NaN, double.NaN, double.NaN, -0.375511711598178, 0.359201812412548, -1.32550221454233, double.NaN, -1.07717647594139, double.NaN, 0.15910062354619 };
    private static readonly double[] RehhUnphasedIhhFirst = new[] { 0.0, 0.0, 0.0, 0.0, 9100.97625, 28654.1, 38596.85, 33506.60625, 28314.9208333333, 28314.9208333333, 28314.9208333333, 36305.1625, 22558.7, 50762.18125, 5507.6725, 26942.1625, 0.0, 26942.1625 };
    private static readonly double[] RehhUnphasedIhhSecond = new[] { 3346.1075, 6283.72875, 8236.8525, 20772.9333333333, 18449.8, 19857.66, 50762.18125, 0.0, 0.0, 0.0, 0.0, 38830.27625, 29956.8104166667, 2035.1725, 26942.1625, 5507.6725, 10890.10625, 5507.6725 };
    private static readonly double[] RehhUnphasedIes = new[] { 3346.1075, 6283.72875, 8236.8525, 20772.9333333333, 16499.1833333333, 23866.475, 42390.4770833333, 33506.60625, 28314.9208333333, 28314.9208333333, 28314.9208333333, 36970.8104166667, 27931.375, 12367.75, 19003.3104166667, 19003.3104166667, 10890.10625, 19003.3104166667 };
    private static readonly double[] RehhUnphasedInes = new[] { 3346.1075, 6283.72875, 8236.8525, 20772.9333333333, 16499.1833333333, 23866.475, 42390.4770833333, 33506.60625, 28314.9208333333, 28314.9208333333, 28314.9208333333, 36970.8104166667, 27931.375, 12367.75, 19003.3104166667, 19003.3104166667, 10890.10625, 19003.3104166667 };
    private static readonly double[] RehhUnphasedIhs = new[] { double.NaN, double.NaN, double.NaN, double.NaN, double.NaN, double.NaN, -0.964532134907183, double.NaN, double.NaN, double.NaN, double.NaN, -0.761562184538811, -0.707106781186547, 0.707106781186547, double.NaN, 0.863047159722997, double.NaN, 0.863047159722997 };
    private static readonly double[] RehhPhasedScaledGapIhhFirst = new[] { 0.0, 9580.85, 5385.35, 9580.85, 9100.97625, 4619.95, 3719.56428571429, 7847.87727272727, 7430.93939393939, 7430.93939393939, 7430.93939393939, 8730.94047619048, 12436.75, 5922.08333333333, 10873.35, 7499.70238095238, 0.0, 7499.70238095238 };
    private static readonly double[] RehhPhasedScaledGapIhhSecond = new[] { 4011.32727272727, 6273.80833333333, 7392.225, 6496.07222222222, 4939.91666666667, 6169.15, 3379.85, 0.0, 0.0, 0.0, 0.0, 12568.85, 6499.28571428571, 6410.10714285714, 7499.70238095238, 10873.35, 4303.76818181818, 6258.35 };
    private static readonly double[] RehhPhasedScaledGapIes = new[] { 4011.32727272727, 3630.46363636364, 3356.50909090909, 3751.69848484848, 3337.73636363636, 2149.25909090909, 1401.19848484848, 6398.02272727273, 7430.93939393939, 7430.93939393939, 7430.93939393939, 4230.97727272727, 3475.15909090909, 2845.08333333333, 3582.32575757576, 3582.32575757576, 3444.59848484848, 2883.08333333333 };
    private static readonly double[] RehhPhasedScaledGapInes = new[] { 4011.32727272727, 6528.19615384615, 7038.07058823529, 6733.36282051282, 5030.29565217391, 5394.55, 3609.97903225806, 7847.87727272727, 7430.93939393939, 7430.93939393939, 7430.93939393939, 9968.97580645161, 7547.07352941176, 6323.98529411765, 8587.97580645161, 8587.97580645161, 4303.76818181818, 7099.26612903226 };
    private static readonly double[] RehhPhasedScaledGapIhs = new[] { double.NaN, 0.529639409109608, -1.33360464896898, 0.441996229720129, double.NaN, double.NaN, 0.715250142923246, double.NaN, double.NaN, double.NaN, double.NaN, -0.847855006620626, 1.09752945413894, -0.735560443999689, double.NaN, -0.871985129578646, double.NaN, 1.00458999327603 };
    private static readonly double[] RehhPhasedRsbUnstandardized = new[] { -0.434644489783789, -0.03955092042934, -0.112222983192368, -0.359973705318808, -0.330124035987566, -0.299963217276336, -0.0258438253311633, 0.0902838773566359, -0.0705495236917831, -0.0630583748334592, 0.13936309070769, 0.731420543225394, 1.05065465050595, 0.305171394324867, 0.89231035026152, 1.00406322766569, 0.373576611159559, 0.747566200761707 };
    private static readonly double[] RehhPhasedRsbScore = new[] { -0.952496074166593, -0.146426944889281, -0.294692345538279, -0.800152885401242, -0.739253648275305, -0.677719604791439, -0.118461756215718, 0.118461756215718, -0.209670234779818, -0.194386807496042, 0.218593071529555, 1.4265075309141, 2.07780833368775, 0.556874849038676, 1.75475460129569, 1.98275260371978, 0.696435038950294, 1.45944786991574 };
    private static readonly double[] RehhPhasedXpEhhUnstandardized = new[] { -0.434644489783789, -0.489556025660055, -0.484971005333643, -0.549431638012542, -0.52799380545487, -0.546964200753139, -0.0300130937738727, -0.111405771388421, -0.0705495236917831, 0.184159970850312, 0.87780649660557, 0.915464189509804, 0.900624879418023, 0.316975584205435, 0.804830233742914, 0.765778528962813, 0.360349514637648, 0.58808871304794 };
    private static readonly double[] RehhPhasedXpEhhScore = new[] { -1.00641409066, -1.10306517353376, -1.09499497166317, -1.20845364390249, -1.17072041174825, -1.20411064968026, -0.294212875286905, -0.437474037152187, -0.365561996830885, 0.0827581616362574, 1.30366168902866, 1.36994387800118, 1.34382486008294, 0.316530039411466, 1.17521445627143, 1.10647863428371, 0.39287351219669, 0.793722619545565 };
    private static readonly double[] RehhUnphasedRsbUnstandardized = new[] { -1.12940615742719, -0.750091416065273, -0.757192635494899, -0.337549638444889, -0.289003259684246, -0.210452405093059, 0.082884686400891, 0.102744080870676, -0.0656096363761407, -0.00870558996462017, 0.0462991191573099, 1.51642650752821, 1.57059403790053, 0.722353288845141, 1.05713397220996, 0.709086864394149, 0.737321863847205, 1.04317199896193 };
    private static readonly double[] RehhUnphasedRsbScore = new[] { -1.53314193106151, -1.04608642030864, -1.05520467404127, -0.516366047500678, -0.45403052840756, -0.353168045537481, 0.0234886760214307, 0.0489889439044939, -0.167184056507729, -0.0941169532115149, -0.0234886760214307, 1.86421451063531, 1.93376781635969, 0.844592294761982, 1.27446426899898, 0.827557667756338, 0.863812552104727, 1.25653652913046 };
    private static readonly double[] RehhUnphasedXpEhhUnstandardized = new[] { -1.12940615742719, -0.750091416065273, -0.757192635494899, -0.337549638444889, -0.289003259684246, -0.210452405093059, 0.082884686400891, 0.102744080870676, -0.0656096363761407, -0.00870558996462017, 0.0462991191573099, 1.51642650752821, 1.57059403790053, 0.722353288845141, 1.05713397220996, 0.709086864394149, 0.737321863847205, 1.04317199896193 };
    private static readonly double[] RehhUnphasedXpEhhScore = new[] { -1.73839948256571, -1.25134397181284, -1.26046222554547, -0.721623599004877, -0.65928807991176, -0.55842559704168, -0.181768875482769, -0.156268607599705, -0.372441608011928, -0.299374504715714, -0.22874622752563, 1.65895695913111, 1.72851026485549, 0.639334743257783, 1.06920671749478, 0.622300116252139, 0.658555000600528, 1.05127897762626 };
    private static readonly double[] RehhPhasedRsbPValue = new[] { 0.3408454559901991, 0.8835843576038648, 0.7682289110281891, 0.4236222233653447, 0.4597529896010937, 0.49794949364882723, 0.9057017957971865, 0.9057017957971865, 0.8339250583397657, 0.8458730189978674, 0.8269670504060629, 0.15372189464772906, 0.03772701595869298, 0.577612939735052, 0.07930129205795634, 0.047395070558176, 0.4861564261470138, 0.1444418787123511 };
    private static readonly double[] RehhPhasedXpEhhPValue = new[] { 0.3142164182773479, 0.2699988634583549, 0.27351883941154453, 0.22687281636070633, 0.2417111778138622, 0.22854681426371704, 0.7685952427696063, 0.6617676009314186, 0.7146919371968745, 0.9340438371356407, 0.192348957260693, 0.1707044213264155, 0.17900502849277733, 0.751600228190965, 0.23990892806675623, 0.2685194067463268, 0.694412906004203, 0.4273569290327812 };
    private static readonly double[] RehhUnphasedRsbPValue = new[] { 0.12524088818787774, 0.29552113431219584, 0.29133172694843734, 0.6055987745643965, 0.6498068540814044, 0.7239624622589471, 0.9812604712202241, 0.9609281068476043, 0.867225228924948, 0.9250162534435001, 0.9812604712202241, 0.06229158642649934, 0.05314168147006559, 0.39833851260075703, 0.20249892794286128, 0.4079210505278481, 0.3876908713502657, 0.208921510464548 };
    private static readonly double[] RehhUnphasedXpEhhPValue = new[] { 0.08214044781605767, 0.21080900919540224, 0.20750266647678584, 0.47052592606280785, 0.5097107954273572, 0.5765537977949977, 0.8557641113412909, 0.8758212998208672, 0.7095640797785108, 0.7646543129186371, 0.8190661628372587, 0.09712446564253424, 0.08389678230527335, 0.5226051911639991, 0.28497653247950805, 0.5337445447691824, 0.5101815673487824, 0.29313047934538183 };


    private static readonly double Ln10 = Math.Log(10);
    private static double[] Map => Positions.Select(p => p * 1e-6).ToArray();

    private static void AssertNullable(double expected, double? actual, double tolerance, bool relative, string label)
    {
        if (double.IsNaN(expected)) Assert.That(actual, Is.Null, label);
        else
        {
            Assert.That(actual, Is.Not.Null, label);
            Assert.That(actual!.Value, Is.EqualTo(expected).Within(relative ? tolerance * Math.Max(1, Math.Abs(expected)) : tolerance), label);
        }
    }

    private static double? OrNull(Func<double?> f)
    {
        try { return f(); }
        catch (ArgumentException) { return null; }
    }

    [Test]
    public void IhsUnphased_MatchesSelscan()
    {
        for (int m = 0; m < Positions.Length; m++)
        {
            var r = PopulationTools.IhsUnphased(Genotypes1, Positions, m, minMaf: 0.1, includeEdges: true, mapPositions: Map);
            AssertNullable(SelscanUnphasedLog10[m] * Ln10, r.Score, 2e-5, false, $"marker {m}");
        }
    }

    [Test]
    public void IhsUnphased_RejectsBadGenotypes() =>
        Assert.Throws<ArgumentException>(() => PopulationTools.IhsUnphased(new[] { "013", "012" }, new[] { 1, 2, 3 }, 1));

    [Test]
    public void NslFromHaplotypes_MatchesScikitAllel()
    {
        for (int m = 0; m < Positions.Length; m++)
        {
            var r = OrNull(() => PopulationTools.NslFromHaplotypes(Pop1, m, minMaf: 0).UnstandardizedNsl);
            AssertNullable(AllelNsl[m], r, 1e-12, false, $"marker {m}");
        }
    }

    [Test]
    public void NslFromHaplotypes_ReportsSharedLengths()
    {
        var r = PopulationTools.NslFromHaplotypes(Pop1, 1, minMaf: 0);
        Assert.That(Math.Log(r.SlDerived!.Value / r.SlAncestral!.Value), Is.EqualTo(r.UnstandardizedNsl!.Value).Within(1e-12));
        Assert.Throws<ArgumentOutOfRangeException>(() => PopulationTools.NslFromHaplotypes(Pop1, 0, missingAlleles: "0"));
    }

    [Test]
    public void NslFromHaplotypes_SelscanConvention_MatchesSelscan()
    {
        // selscan 3.2.0 --nsl --maf 0.1 --trunc-ok --max-extend-nsl 0 (log10 -> ln)
        for (int m = 0; m < Positions.Length; m++)
        {
            var r = OrNull(() => PopulationTools.NslFromHaplotypes(Pop1, m, minMaf: 0.1, missingAlleles: "?", convention: "selscan",
                positions: Positions, includeEdges: true, maxExtend: null).UnstandardizedNsl);
            AssertNullable(SelscanNslA[m] * Math.Log(10), r, 2e-6, false, $"marker {m}");
        }
    }

    [Test]
    public void NslFromHaplotypes_SelscanConvention_Rules()
    {
        Assert.Throws<ArgumentException>(() => PopulationTools.NslFromHaplotypes(Pop1, 1, convention: "selscan"), "positions are required");
        Assert.Throws<ArgumentException>(() => PopulationTools.NslFromHaplotypes(Pop1, 1, convention: "bogus"));
        Assert.That(PopulationTools.NslFromHaplotypes(Pop1, 1, minMaf: 0, positions: Positions).UnstandardizedNsl, Is.EqualTo(AllelNsl[1]).Within(1e-12), "scikit-allel convention ignores positions");
    }

    [Test]
    public void Ihh12FromHaplotypes_MatchesSelscan()
    {
        for (int m = 0; m < Positions.Length; m++)
        {
            var r = OrNull(() => PopulationTools.Ihh12FromHaplotypes(Pop1, Positions, m, minMaf: 0.1, includeEdges: true, mapPositions: Map).Ihh12);
            AssertNullable(SelscanIhh12[m], r, 1e-5, true, $"marker {m}");
        }
    }

    [Test]
    public void Ihh12FromHaplotypes_RejectsMissingAlleles() =>
        Assert.Throws<ArgumentException>(() => PopulationTools.Ihh12FromHaplotypes(new[] { "01.", "010", "110", "100" }, new[] { 1, 2, 3 }, 1));

    [Test]
    public void XpehhScan_ScikitAllel_Default_MatchesReference()
    {
        var r = PopulationTools.XpehhScan(Pop1, Pop2, Positions, includeEdges: true, mapPositions: Map);
        for (int m = 0; m < Positions.Length; m++)
            AssertNullable(AllelXpEhh[m], r.Scores[m], 1e-12, false, $"marker {m}");
    }

    [Test]
    public void XpehhScan_Selscan_MatchesReference()
    {
        var r = PopulationTools.XpehhScan(Pop1, Pop2, Positions, method: "selscan", includeEdges: true, maxExtend: 1_000_000, mapPositions: Map);
        for (int m = 0; m < Positions.Length; m++)
            AssertNullable(SelscanXpEhhLog10[m] * Ln10, r.Scores[m], 2e-5, false, $"marker {m}");
    }

    [Test]
    public void XpehhScan_UnknownMethod_Throws() =>
        Assert.Throws<ArgumentException>(() => PopulationTools.XpehhScan(Pop1, Pop2, Positions, method: "bogus"));

    [Test]
    public void RehhScan_Phased_MatchesRehh()
    {
        var r = PopulationTools.RehhScan(Pop1, Positions, discardIntegrationAtBorder: false, freqBin: 0.1);
        Assert.That(r.Markers, Has.Count.EqualTo(Positions.Length));
        for (int m = 0; m < Positions.Length; m++)
        {
            var row = r.Markers[m];
            Assert.That(row.Position, Is.EqualTo(Positions[m]));
            AssertNullable(RehhPhasedIhhFirst[m], row.IhhFirst, 1e-9, true, $"ihhFirst {m}");
            AssertNullable(RehhPhasedIhhSecond[m], row.IhhSecond, 1e-9, true, $"ihhSecond {m}");
            AssertNullable(RehhPhasedIes[m], row.Ies, 1e-9, true, $"ies {m}");
            AssertNullable(RehhPhasedInes[m], row.Ines, 1e-9, true, $"ines {m}");
            AssertNullable(RehhPhasedIhs[m], row.Ihs, 1e-9, true, $"ihs {m}");
        }
    }

    [Test]
    public void RehhScan_Unphased_MatchesRehh()
    {
        var r = PopulationTools.RehhScan(Pop1, Positions, phased: false, discardIntegrationAtBorder: false, freqBin: 0.1);
        for (int m = 0; m < Positions.Length; m++)
        {
            AssertNullable(RehhUnphasedIhhFirst[m], r.Markers[m].IhhFirst, 1e-9, true, $"ihhFirst {m}");
            AssertNullable(RehhUnphasedIes[m], r.Markers[m].Ies, 1e-9, true, $"ies {m}");
            AssertNullable(RehhUnphasedIhs[m], r.Markers[m].Ihs, 1e-9, true, $"ihs {m}");
        }
    }

    [Test]
    public void RehhScan_DefaultDiscardsUndecayedCurves()
    {
        var r = PopulationTools.RehhScan(Pop1, Positions);
        Assert.That(r.Markers.All(x => x.Ihs is null), Is.True, "rehh default: integrals are discarded when EHH has not decayed at an edge");
    }

    [Test]
    public void RehhScan_InvalidArguments_Throw()
    {
        Assert.Throws<ArgumentException>(() => PopulationTools.RehhScan(Pop1.Take(11).ToArray(), Positions, phased: false));
        Assert.Throws<ArgumentException>(() => PopulationTools.RehhScan(new[] { "01a", "010" }, new[] { 1, 2, 3 }));
    }

    [TestCase("rsb")]
    [TestCase("xpehh")]
    public void RehhCrossPopulation_MatchesRehh(string statistic)
    {
        var r = PopulationTools.RehhCrossPopulation(Pop1, Positions, Pop2, Positions, statistic, discardIntegrationAtBorder: false);
        var expectedU = statistic == "rsb" ? RehhPhasedRsbUnstandardized : RehhPhasedXpEhhUnstandardized;
        var expectedS = statistic == "rsb" ? RehhPhasedRsbScore : RehhPhasedXpEhhScore;
        var expectedP = statistic == "rsb" ? RehhPhasedRsbPValue : RehhPhasedXpEhhPValue;
        Assert.That(r.Markers, Has.Count.EqualTo(Positions.Length));
        for (int m = 0; m < Positions.Length; m++)
        {
            AssertNullable(expectedU[m], r.Markers[m].Unstandardized, 1e-9, true, $"unstandardized {m}");
            AssertNullable(expectedS[m], r.Markers[m].Score, 1e-9, true, $"score {m}");
            AssertNullable(expectedP[m], r.Markers[m].PValue, 1e-9, true, $"p {m}");
        }
    }

    [Test]
    public void RehhCrossPopulation_InvalidArguments_Throw()
    {
        Assert.Throws<ArgumentException>(() => PopulationTools.RehhCrossPopulation(Pop1, Positions, Pop2, Positions, "bogus"));
        Assert.Throws<ArgumentException>(() => PopulationTools.RehhCrossPopulation(Pop1, Positions, Pop2, Positions.Select(p => p + 1).ToArray()));
    }
}
