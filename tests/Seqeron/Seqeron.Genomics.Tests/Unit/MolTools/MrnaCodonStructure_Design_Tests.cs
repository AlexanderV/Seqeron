// MRNA-CODON-STRUCT-001 - joint codon / secondary-structure design, LinearDesign class (research-grade, alpha, not for clinical or diagnostic use)
// Evidence: docs/Evidence/MRNA-CODON-STRUCT-001-Evidence.md
// TestSpec: tests/TestSpecs/MRNA-CODON-STRUCT-001.md
// Oracle:   tools/review/oracles/B32/mrna_codon_struct_oracle.py (TestData/MrnaCodonStruct/mrna_codon_struct_oracle.jsonl.gz;
//           original LinearDesign program run + exact brute force with ViennaRNA 2.8.0, dangles = 0)
// Source: Zhang H et al. (2023) Nature 621:396, eq. 1-7, Supplementary Fig. 2-4, 9. https://doi.org/10.1038/s41586-023-06127-z
//         Huang L et al. (2019) Bioinformatics 35:i295 (beam search). https://doi.org/10.1093/bioinformatics/btz375
//         LinearDesign README worked examples. https://github.com/LinearDesignSoftware/LinearDesign
//         Codon tables: Kazusa Codon Usage Database, species=9606 / species=4932 (Nakamura, Gojobori, Ikemura 2000, NAR 28:292).
//         https://www.kazusa.or.jp/codon/ - the oracle runs the tool with these tables, not with the ones inside its archive.
// The beam rule (A1), the 5' leader option (A6) and +infinity lambda (A4) are ASSUMPTIONS of the TestSpec: their tests carry Category("Assumption").

using System.Text.Json;
using CodonUsageTable = Seqeron.Genomics.MolTools.CodonOptimizer.CodonUsageTable;
using Rows = Seqeron.Genomics.Tests.Unit.MolTools.MrnaCodonStructure_OracleRows;

namespace Seqeron.Genomics.Tests.Unit.MolTools;

[TestFixture]
public class MrnaCodonStructure_Design_Tests
{
    private const double Obj = Rows.ObjectiveTolerance;

    private static string Ctx(JsonElement r) =>
        $"brute {Rows.Str(r, "protein")}/{Rows.Str(r, "table")}/lambda={Rows.Num(r, "lambda")}";

    private static IEnumerable<TestCaseData> BruteCases() =>
        Rows.Brute.Select((r, i) => new TestCaseData(i).SetName($"Brute_{i:D3}_{Ctx(r)}"));

    private static JsonElement BruteRow(int i) => Rows.Brute.ElementAt(i);

    private static JointDesignResult DesignRow(JsonElement r) =>
        MrnaCodonStructure.Design(Rows.Str(r, "protein"), Rows.Table(Rows.Str(r, "table")), Rows.Num(r, "lambda"));

    #region Design(protein, table, lambda): exact optimum (brute force oracle)

    // M5 / M10 - each of the 100 brute-force rows: Objective = brute-force global minimum (Zhang eq. 5; tool and ViennaRNA d0 agree 100/100).
    [TestCaseSource(nameof(BruteCases))]
    public void Design_BruteForceRow_ObjectiveIsGlobalOptimum(int index)
    {
        JsonElement r = BruteRow(index);
        string protein = Rows.Str(r, "protein");
        JointDesignResult d = DesignRow(r);
        string ctx = Ctx(r);

        Assert.That(d.Objective, Is.EqualTo(Rows.Num(r, "bruteObjective")).Within(Obj), $"{ctx}: objective = brute-force minimum over {Rows.Num(r, "codings")} codings (oracle brute.bruteObjective)");
        Rows.AssertValidDesign(protein, d.Sequence, d.Structure, ctx);
        Assert.That(d.Mfe, Is.EqualTo(MrnaCodonStructure.CalculateMfeNoDangles(d.Sequence)).Within(0.005), $"{ctx}: INV-5 Mfe of the design = dangle-free MFE of its own sequence");
        Assert.That(d.Mfe, Is.LessThanOrEqualTo(0.0), $"{ctx}: INV-5 Mfe <= 0");

        int count = (int)Rows.Num(r, "bruteArgminCount");
        if (count == 1)
            Assert.That(d.Sequence, Is.EqualTo(Rows.BruteArgmin(r)[0]), $"{ctx}: unique optimum (bruteArgminCount = 1) -> the sequence is that optimum");
        else if (count <= 8)
            Assert.That(Rows.BruteArgmin(r), Does.Contain(d.Sequence), $"{ctx}: tied optimum (count {count}) -> the sequence is one of bruteArgmin (INV-12)");
    }

    // M6 / INV-6 - lambda = 0 rows: Mfe = minimum MFE over all codings.
    [Test]
    public void Design_LambdaZero_MfeEqualsBruteBestMfe()
    {
        foreach (JsonElement r in Rows.Brute.Where(r => Rows.Num(r, "lambda") == 0.0))
            Assert.That(DesignRow(r).Mfe, Is.EqualTo(Rows.Num(r, "bruteBestMfe")).Within(0.005), $"{Ctx(r)}: lambda = 0 is MFE-only (Zhang eq. 4; oracle bruteBestMfe)");
    }

    // S4 / INV-12 - rows with several tied optima: sequence in the argmin set (count <= 8), objective equals the oracle's.
    [Test]
    public void Design_TiedOptima_SequenceInArgminSet_ObjectiveEqual()
    {
        var tied = Rows.Brute.Where(r => Rows.Num(r, "bruteArgminCount") > 1).ToList();
        Assert.That(tied, Is.Not.Empty, "oracle has 18 tied cases (Ev-Oracle: 2-48 tied optima)");
        foreach (JsonElement r in tied)
        {
            JointDesignResult d = DesignRow(r);
            Assert.That(d.Objective, Is.EqualTo(Rows.Num(r, "bruteObjective")).Within(Obj), $"{Ctx(r)}: tied optimum, objective is the defined quantity (Ev-Corner#2)");
            if (Rows.Num(r, "bruteArgminCount") <= 8)
                Assert.That(Rows.BruteArgmin(r), Does.Contain(d.Sequence), $"{Ctx(r)}: sequence is one of the tied optima");
        }
    }

    #endregion

    #region README reproduction

    // M7 - the four README proteins under the Kazusa tables: Design's objective equals the objective of the tool's own design
    // (oracle readme.toolObjective), and - since the sequence the README prints is a valid coding of the same protein - the exact
    // optimum is never worse than it (oracle readme.printedSequenceObjective).
    [Test]
    public void Design_ReadmeExamples_ObjectiveEqualsToolObjective()
    {
        var readme = Rows.OfKind("readme").ToList();
        Assert.That(readme, Has.Count.EqualTo(4), "README has 4 worked examples (Ev-Impl#9)");
        foreach (JsonElement r in readme)
        {
            string protein = Rows.Str(r, "protein");
            CodonUsageTable table = Rows.Table(Rows.Str(r, "table"));
            double lambda = Rows.Num(r, "lambda");
            string ctx = $"README {protein}/{Rows.Str(r, "table")}/{lambda}";
            JointDesignResult d = MrnaCodonStructure.Design(protein, table, lambda);

            Assert.That(d.Objective, Is.EqualTo(Rows.Num(r, "toolObjective")).Within(Obj), $"{ctx}: objective of the tool's design (oracle readme.toolObjective)");
            Assert.That(d.Objective, Is.LessThanOrEqualTo(Rows.Num(r, "printedSequenceObjective") + Obj),
                $"{ctx}: the exact optimum is not worse than the coding printed in the README (oracle readme.printedSequenceObjective)");
            Assert.That(MrnaCodonStructure.CalculateObjective(Rows.Str(r.GetProperty("tool"), "sequence"), table, lambda),
                Is.EqualTo(d.Objective).Within(Obj), $"{ctx}: the tool's design scores the same objective here");
        }
    }

    // M7 - MPNTLACP, lambda 3, human (Kazusa 9606): unique optimum AUGCCAAACACCCUGGCAUGCCCC, structure ((((((.......)))))).....;
    // MFE -6.0 (as printed in the README, which this protein/lambda reproduces under the Kazusa table), CAI 0.918 (oracle readme).
    [Test]
    public void Design_ReadmeMpntlacp_UniqueOptimum_SequenceStructureMfeCai()
    {
        JointDesignResult d = MrnaCodonStructure.Design("MPNTLACP", Rows.Table("human"), 3.0);

        Assert.That(d.Sequence, Is.EqualTo("AUGCCAAACACCCUGGCAUGCCCC"), "README example 2, unique optimum (oracle brute bruteArgminCount = 1)");
        Assert.That(d.Structure, Is.EqualTo("((((((.......)))))).....") , "oracle readme structure ((((((.......)))))).....");
        Assert.That(d.Mfe, Is.EqualTo(-6.0).Within(0.005), "folding free energy -6.00 kcal/mol (oracle readme, README printed value)");
        Assert.That(d.Cai, Is.EqualTo(0.918).Within(5e-4 + 1e-9), "oracle readme.cai_independent 0.918 (3 decimals)");
    }

    // S5 - table dependence at unique optima (oracle brute / readme): MNDTEAI.
    [Test]
    public void Design_TableDependence_UniqueOptima()
    {
        CodonUsageTable human = Rows.Table("human");
        CodonUsageTable yeast = Rows.Table("yeast");

        JointDesignResult h03 = MrnaCodonStructure.Design("MNDTEAI", human, 0.3);
        JointDesignResult y03 = MrnaCodonStructure.Design("MNDTEAI", yeast, 0.3);
        Assert.That(h03.Sequence, Is.EqualTo("AUGAACGAUACGGAGGCGAUC"), "human lambda 0.3 unique optimum (oracle brute)");
        Assert.That(h03.Cai, Is.EqualTo(0.686).Within(5e-4 + 1e-9), "oracle readme row 0 CAI 0.686");
        Assert.That(y03.Sequence, Is.EqualTo("AUGAAUGAUACGGAAGCGAUC"), "yeast lambda 0.3 unique optimum (oracle brute / readme row 3)");
        Assert.That(y03.Cai, Is.EqualTo(0.677).Within(5e-4 + 1e-9), "oracle readme row 3 CAI 0.677");
        Assert.That(h03.Mfe, Is.EqualTo(-1.1).Within(0.005), "human lambda 0.3 MFE -1.1 (oracle readme)");
        Assert.That(y03.Mfe, Is.EqualTo(-1.1).Within(0.005), "yeast lambda 0.3 MFE -1.1 (oracle readme)");

        Assert.That(MrnaCodonStructure.Design("MNDTEAI", yeast, 3.0).Sequence, Is.EqualTo("AUGAAUGAUACUGAAGCUAUU"), "yeast lambda 3 unique optimum (oracle brute)");
        Assert.That(MrnaCodonStructure.Design("MNDTEAI", human, 3.0).Sequence, Is.EqualTo("AUGAACGACACCGAGGCCAUC"), "human lambda 3 unique optimum (oracle brute)");
    }

    // S6 - MHCRLAGK*: the stop codon is a designed, scored codon (UAA/UAG/UGA); yeast lambda 1: unique optimum ends in UAA, CAI 0.677.
    [Test]
    public void Design_StopCodon_IsDesignedAndScored()
    {
        foreach (JsonElement r in Rows.Brute.Where(r => Rows.Str(r, "protein") == "MHCRLAGK*"))
        {
            JointDesignResult d = DesignRow(r);
            Assert.That(d.Sequence[^3..], Is.AnyOf("UAA", "UAG", "UGA"), $"{Ctx(r)}: '*' maps to the STOP lattice (Ev-Impl#1, #4)");
        }

        JointDesignResult y1 = MrnaCodonStructure.Design("MHCRLAGK*", Rows.Table("yeast"), 1.0);
        Assert.That(y1.Sequence, Is.EqualTo("AUGCACUGCCGUUUGGCAGGCAAAUAA"), "yeast lambda 1 unique optimum ends in UAA (oracle brute)");
        Assert.That(y1.Cai, Is.EqualTo(0.677).Within(5e-4 + 1e-9), "oracle brute: CAI 0.677 with the stop UAA scored (Ev-Impl#3)");
    }

    #endregion

    #region Hand cases (structure-free)

    // M8 - D3: MK (6 nt) has MFE 0 for every coding; objective = -lambda ln w(K codon). Human Lys (Kazusa 9606) AAA 0.43, AAG 0.57.
    [Test]
    public void Design_HandCase_MK_LambdaSigns()
    {
        CodonUsageTable human = Rows.Table("human");
        double lnWAaa = Math.Log(0.43 / 0.57); // -0.28185 (D3)

        JointDesignResult p = MrnaCodonStructure.Design("MK", human, 1.0);
        Assert.That(p.Sequence, Is.EqualTo("AUGAAG"), "D3: lambda > 0 -> AUGAAG");
        Assert.That(p.Mfe, Is.EqualTo(0.0).Within(1e-9), "D3: MFE = 0 for all 4,096 six-nucleotide sequences");
        Assert.That(p.Structure, Is.EqualTo("......"), "D3: no pair can form in 6 nt");
        Assert.That(p.Objective, Is.EqualTo(0.0).Within(1e-9), "D3: objective(AAG) = 0");

        JointDesignResult n = MrnaCodonStructure.Design("MK", human, -1.0);
        Assert.That(n.Sequence, Is.EqualTo("AUGAAA"), "D3: lambda < 0 -> AUGAAA (Extended Data Fig. 4: rare codons favoured)");
        Assert.That(n.Cai, Is.EqualTo(0.869).Within(5e-4 + 1e-9), "D3: CAI = sqrt(0.75439) = 0.869");
        Assert.That(n.Objective, Is.EqualTo(0.28185 * -1.0).Within(1e-4), "D3: objective(AAA) = +0.28185 lambda");
        Assert.That(n.Objective, Is.EqualTo(lnWAaa).Within(1e-9), "D3: objective(AAA, lambda -1) = ln(0.43/0.57)");

        JointDesignResult z = MrnaCodonStructure.Design("MK", human, 0.0);
        Assert.That(z.Sequence, Is.AnyOf("AUGAAG", "AUGAAA"), "D3: lambda = 0 ties both codings");
        Assert.That(z.Objective, Is.EqualTo(0.0).Within(1e-9), "D3: lambda = 0 objective 0");
    }

    // M8 - MK* lambda 1 -> AUGAAGUGA: stop UGA is the most frequent human stop, w = 0.47/0.47 = 1 (D3, tool confirmation).
    [Test]
    public void Design_HandCase_MKStop_Lambda1()
    {
        JointDesignResult d = MrnaCodonStructure.Design("MK*", Rows.Table("human"), 1.0);

        Assert.That(d.Sequence, Is.EqualTo("AUGAAGUGA"), "D3: MK* lambda 1 -> AUGAAGUGA (stop UGA w = 1)");
        Assert.That(d.Cai, Is.EqualTo(1.0).Within(1e-12), "D3: all three codons have w = 1");
    }

    // C3 - negative lambda: brute force over the 384 codings of MNDTEAI, with the objective recomputed from the table (hand-checked for MK above).
    [Test]
    public void Design_NegativeLambda_ObjectiveEqualsBruteForceMinimum()
    {
        CodonUsageTable human = Rows.Table("human");
        const double lambda = -1.0;
        string[][] families =
        [
            ["AUG"], ["AAU", "AAC"], ["GAU", "GAC"], ["ACU", "ACC", "ACA", "ACG"], ["GAA", "GAG"], ["GCU", "GCC", "GCA", "GCG"], ["AUU", "AUC", "AUA"]
        ];
        double best = double.PositiveInfinity;
        var codings = families.Aggregate((IEnumerable<string>)[""], (acc, fam) => acc.SelectMany(p => fam.Select(c => p + c))).ToList();
        Assert.That(codings, Has.Count.EqualTo(384), "D1: MNDTEAI has 1x2x2x4x2x4x3 = 384 codings");
        foreach (string s in codings)
            best = Math.Min(best, MrnaCodonStructure.CalculateObjective(s, human, lambda));

        Assert.That(MrnaCodonStructure.Design("MNDTEAI", human, lambda).Objective, Is.EqualTo(best).Within(Obj),
            "C3: lambda = -1 exact optimum equals the brute-force minimum over the 384 codings (D1, D3; objective recomputed from the table and the validated MFE of M3/M4)");
    }

    #endregion

    #region Parametric monotonicity

    // M9 / INV-7 - D5 (hand proof): for 0 <= l1 < l2, SumLogAdaptiveness and Mfe are non-decreasing in lambda for exact designs.
    [Test]
    public void Design_ParametricMonotonicity_OverLambdaGrid()
    {
        foreach (var group in Rows.Brute.GroupBy(r => (Rows.Str(r, "protein"), Rows.Str(r, "table"))))
        {
            double[] lambdas = group.Select(r => Rows.Num(r, "lambda")).OrderBy(x => x).ToArray();
            Assert.That(lambdas, Is.EqualTo(new[] { 0.0, 0.3, 1.0, 3.0, 10.0 }), $"{group.Key}: lambda grid of the oracle");
            CodonUsageTable table = Rows.Table(group.Key.Item2);
            JointDesignResult[] ds = lambdas.Select(l => MrnaCodonStructure.Design(group.Key.Item1, table, l)).ToArray();
            for (int k = 1; k < ds.Length; k++)
            {
                Assert.That(ds[k - 1].SumLogAdaptiveness, Is.LessThanOrEqualTo(ds[k].SumLogAdaptiveness + 1e-9), $"{group.Key} lambda {lambdas[k - 1]} < {lambdas[k]}: D5 L1 <= L2");
                Assert.That(ds[k - 1].Mfe, Is.LessThanOrEqualTo(ds[k].Mfe + 0.005), $"{group.Key} lambda {lambdas[k - 1]} < {lambdas[k]}: D5 M1 <= M2 (l1 >= 0)");
            }
        }
    }

    #endregion

    #region Medium proteins (insulin, GFP)

    private static JsonElement DesignRowOf(string protein, double lambda) =>
        Rows.OfKind("design").Single(r => Rows.Str(r, "protein") == protein && Rows.Num(r, "lambda") == lambda);

    private static string ProteinOf(JsonElement r) => Rows.Str(r, "proteinSequence");

    // At lambda > 0 the optimum is unique for these proteins and the CAI equals the oracle's. At lambda = 0 the CAI is NOT determined by the
    // objective: many codings share the minimum MFE (INV-12; TestSpec M11 "sequence not compared (ties)") and the oracle tool's CAI is that of one
    // arbitrary tied optimum (its sequence has the oracle MFE). The independent statement the source supports is that the designed CAI is
    // internally consistent and is not below the tool's tied optimum when the implementation reports the most codon-optimal of the tied codings
    // (unit tie policy ASM-06, the lambda -> 0+ limit); equality with one tool-specific tie is not asserted.
    private static void AssertCaiAgainstOracle(JointDesignResult d, double oracleCai, double lambda, string label)
    {
        Assert.That(d.Cai, Is.EqualTo(Math.Exp(d.SumLogAdaptiveness / (d.Sequence.Length / 3))).Within(1e-12), $"{label} lambda {lambda}: CAI = exp(sum ln w / codons)");
        if (lambda == 0.0)
            Assert.That(d.Cai, Is.GreaterThanOrEqualTo(oracleCai - 5e-4), $"{label} lambda 0: the tool's tied optimum has CAI {oracleCai}; the unit reports the most codon-optimal tied coding");
        else
            Assert.That(d.Cai, Is.EqualTo(oracleCai).Within(5e-4 + 1e-9), $"{label} lambda {lambda}: CAI (oracle caiIndependent)");
    }

    // M11 - insulin P01308 (110 aa): lambda 0 -> Mfe -247.3, CAI 0.739; lambda 4 -> Mfe -200.7, CAI 0.966, Objective -185.6684 (oracle design; tool = ViennaRNA d0).
    [TestCase(0.0)]
    [TestCase(4.0)]
    public void Design_Insulin_MatchesOracle(double lambda)
    {
        JsonElement r = DesignRowOf("insulin_P01308", lambda);
        string protein = ProteinOf(r);
        JointDesignResult d = MrnaCodonStructure.Design(protein, Rows.Table("human"), lambda);

        Assert.That(protein, Has.Length.EqualTo(110), "insulin precursor P01308, 110 aa (oracle design.length)");
        Assert.That(d.Mfe, Is.EqualTo(Rows.Num(r.GetProperty("tool"), "mfe")).Within(0.005), $"insulin lambda {lambda}: MFE (oracle design.tool.mfe = ViennaRNA d0)");
        AssertCaiAgainstOracle(d, Rows.Num(r, "caiIndependent"), lambda, "insulin");
        Assert.That(d.Objective, Is.EqualTo(Rows.Num(r, "toolObjective")).Within(Obj), $"insulin lambda {lambda}: objective (oracle toolObjective)");
        Rows.AssertValidDesign(protein, d.Sequence, d.Structure, $"insulin lambda {lambda}");
        Assert.That(d.Mfe, Is.EqualTo(MrnaCodonStructure.CalculateMfeNoDangles(d.Sequence)).Within(0.005), "INV-5");
    }

    // S2 - GFP P42212 (238 aa): lambda 0 -> -429.4 (CAI 0.757); lambda 4 -> -378.7 (CAI 0.921), Objective -300.6617 (oracle design). Time budget measured at U5.
    [TestCase(0.0)]
    [TestCase(4.0)]
    public void Design_Gfp_MatchesOracle(double lambda)
    {
        JsonElement r = DesignRowOf("gfp_P42212", lambda);
        string protein = ProteinOf(r);
        JointDesignResult d = MrnaCodonStructure.Design(protein, Rows.Table("human"), lambda);

        Assert.That(protein, Has.Length.EqualTo(238), "GFP P42212, 238 aa (oracle design.length)");
        Assert.That(d.Mfe, Is.EqualTo(Rows.Num(r.GetProperty("tool"), "mfe")).Within(0.005), $"GFP lambda {lambda}: MFE (oracle)");
        AssertCaiAgainstOracle(d, Rows.Num(r, "caiIndependent"), lambda, "GFP");
        Assert.That(d.Objective, Is.EqualTo(Rows.Num(r, "toolObjective")).Within(Obj), $"GFP lambda {lambda}: objective (oracle)");
        Rows.AssertValidDesign(protein, d.Sequence, d.Structure, $"GFP lambda {lambda}");
    }

    // S1 - beats the baselines (insulin, human, lambda 0): Mfe <= max-CAI MFE (-138.7), <= best of 300 random codings (-123.8), <= conventional / structure-reducing outputs; ratio >= 1.4.
    [Test]
    public void Design_Insulin_BeatsBaselines()
    {
        JsonElement r = DesignRowOf("insulin_P01308", 0.0);
        string protein = ProteinOf(r);
        CodonUsageTable human = Rows.Table("human");
        JointDesignResult d = MrnaCodonStructure.Design(protein, human, 0.0);

        double maxCai = Rows.Num(r, "maxCai_d0_mfe");
        Assert.That(maxCai, Is.EqualTo(-138.7), "oracle: max-CAI coding d0 MFE (paper baseline = conventional codon optimisation, Ev-Zhang#8)");
        Assert.That(d.Mfe, Is.LessThanOrEqualTo(maxCai), "S1(a): joint optimum <= max-CAI coding (exactness, INV-2)");
        Assert.That(d.Mfe, Is.LessThanOrEqualTo(Rows.Num(r, "random300_d0_mfe_min")), "S1(b): <= best of 300 random codings (oracle -123.8)");
        Assert.That(d.Mfe / maxCai, Is.GreaterThanOrEqualTo(1.4), "S1: MFE ratio (oracle 1.78; paper '1.8 times lower' on spike/gE, GFP 1.94)");

        string back = Rows.MaxCaiCoding(protein, "human");
        Assert.That(back, Is.EqualTo(Rows.Str(r, "maxCaiCoding")), "the max-CAI coding rebuilt from the table equals the oracle's");
        string reduced = CodonOptimizer.ReduceSecondaryStructure(back, human, scoring: CodonOptimizer.SecondaryStructureScoring.Turner2004Mfe);
        string conv = CodonOptimizer.OptimizeSequence(back, human, CodonOptimizer.OptimizationStrategy.MaximizeCAI).OptimizedSequence;
        Assert.That(d.Mfe, Is.LessThanOrEqualTo(MrnaCodonStructure.CalculateMfeNoDangles(reduced)),
            "S1(c): <= the repository's structure-REDUCING pass scored dangle-free (it works in the opposite direction, Evidence Repo)");
        Assert.That(d.Mfe, Is.LessThanOrEqualTo(MrnaCodonStructure.CalculateMfeNoDangles(conv)), "S1(c): <= conventional MaximizeCAI output");
    }

    #endregion

    #region Beam search (ASSUMPTION A1)

    private static readonly string[] BeamProteins = ["MNDTEAI", "MPNTLACP", "MGRSLVW", "MKCRQLY", "MSSLLRD", "MHCRLAGK*"];

    private static IEnumerable<TestCaseData> BeamCases() =>
        BeamProteins.SelectMany(p => new[] { 1, 2, 5, 50, 500 }.Select(b => new TestCaseData(p, b).SetName($"Beam_{p}_b{b}")));

    // S3 / INV-10 (A1) - objective(beam) >= objective(exact) = brute-force value; valid coding; reported Mfe >= MFE of its own sequence (Supp. Fig. 9: search error >= 0).
    [TestCaseSource(nameof(BeamCases))]
    [Category("Assumption")]
    public void Beam_Invariants_NeverBeatsExact(string protein, int b)
    {
        JsonElement row = Rows.Brute.Single(r => Rows.Str(r, "protein") == protein && Rows.Str(r, "table") == "human" && Rows.Num(r, "lambda") == 1.0);
        CodonUsageTable human = Rows.Table("human");
        JointDesignResult d = MrnaCodonStructure.Design(protein, human, 1.0, beamSize: b);

        Assert.That(d.Objective, Is.GreaterThanOrEqualTo(Rows.Num(row, "bruteObjective") - Obj), $"{protein} b={b}: INV-10 beam objective >= exact optimum (oracle brute)");
        Assert.That(d.BeamSize, Is.EqualTo(b), "result records the beam size");
        Assert.That(MrnaCodonStructure.CalculateObjective(d.Sequence, human, 1.0), Is.LessThanOrEqualTo(d.Objective + Obj),
            $"{protein} b={b}: INV-10 the reported structure cannot be better than the MFE of its own sequence");
        Assert.That(d.Mfe, Is.GreaterThanOrEqualTo(MrnaCodonStructure.CalculateMfeNoDangles(d.Sequence) - 0.005), $"{protein} b={b}: INV-10 Mfe(beam) >= MFE of its sequence");
        Rows.AssertValidDesign(protein, d.Sequence, d.Structure, $"{protein} b={b}");
    }

    // S3 - b >= 1000 on the tiny proteins equals the exact objective (the number of live items is far below 1000; A1 threshold).
    [TestCaseSource(nameof(BeamProteins))]
    [Category("Assumption")]
    public void Beam_LargeBeam_EqualsExact(string protein)
    {
        JsonElement row = Rows.Brute.Single(r => Rows.Str(r, "protein") == protein && Rows.Str(r, "table") == "human" && Rows.Num(r, "lambda") == 1.0);
        JointDesignResult d = MrnaCodonStructure.Design(protein, Rows.Table("human"), 1.0, beamSize: 1000);

        Assert.That(d.Objective, Is.EqualTo(Rows.Num(row, "bruteObjective")).Within(Obj), $"{protein}: b = 1000 -> exact (INV-10, A1; oracle brute)");
    }

    // S3 - insulin: beam b = 5 and 50 never beat the exact optimum (oracle toolObjective) and are valid codings.
    [TestCase(5)]
    [TestCase(50)]
    [Category("Assumption")]
    public void Beam_Insulin_NeverBeatsExact(int b)
    {
        JsonElement r = DesignRowOf("insulin_P01308", 4.0);
        string protein = ProteinOf(r);
        JointDesignResult d = MrnaCodonStructure.Design(protein, Rows.Table("human"), 4.0, beamSize: b);

        Assert.That(d.Objective, Is.GreaterThanOrEqualTo(Rows.Num(r, "toolObjective") - Obj), $"insulin b={b}: INV-10 beam objective >= exact -185.6684 (oracle design)");
        Rows.AssertValidDesign(protein, d.Sequence, d.Structure, $"insulin b={b}");
    }

    #endregion

    #region Determinism, cancellation, case

    // S8 / INV-11 - same input, same output; lower case equals upper case.
    [Test]
    public void Design_IsDeterministic_AndCaseInsensitive()
    {
        CodonUsageTable human = Rows.Table("human");
        JointDesignResult a = MrnaCodonStructure.Design("MPNTLACP", human, 3.0);
        JointDesignResult b = MrnaCodonStructure.Design("MPNTLACP", human, 3.0);
        JointDesignResult lower = MrnaCodonStructure.Design("mpntlacp", human, 3.0);

        Assert.That(b, Is.EqualTo(a), "INV-11 deterministic");
        Assert.That(lower.Sequence, Is.EqualTo(a.Sequence), "INV-11 case of the protein does not matter (Ev-Impl#1 upper-casing)");
        Assert.That(lower.Objective, Is.EqualTo(a.Objective).Within(1e-12), "INV-11 objective unchanged by case");
    }

    // S8 - a cancelled token throws OperationCanceledException (repository convention of CalculateMinimumFreeEnergy).
    [Test]
    public void Design_CancelledToken_Throws()
    {
        using var cts = new CancellationTokenSource();
        cts.Cancel();

        Assert.That(() => MrnaCodonStructure.Design("MNDTEAI", Rows.Table("human"), 0.0, null, cts.Token), NUnit.Framework.Throws.InstanceOf<OperationCanceledException>(), "S8 cancellation");
    }

    #endregion

    #region lambda = +infinity (A4) and 5' leader (A6)

    // C2 / A4 - lambda = +infinity: the max-CAI coding (CAI = 1 for tiny proteins; most frequent codon of each family, from the table rows).
    // Where a family's maximum frequency is attained by more than one codon (Kazusa human Arg: AGA and AGG both 0.21) the coding is
    // determined only up to that tie, so each codon is asserted to be ONE of the family's most frequent codons; where the maximum is
    // unique the codon itself is asserted.
    [Test]
    [Category("Assumption")]
    public void Assumption_A4_InfiniteLambda_IsMaxCaiCoding()
    {
        CodonUsageTable human = Rows.Table("human");
        var best = Rows.MaxFrequencyCodons("human");
        foreach (string protein in new[] { "MNDTEAI", "MPNTLACP", "MKCRQLY" })
        {
            JointDesignResult d = MrnaCodonStructure.Design(protein, human, double.PositiveInfinity);
            for (int i = 0; i < protein.Length; i++)
                Assert.That(best[protein[i]], Does.Contain(d.Sequence.Substring(3 * i, 3)),
                    $"{protein}[{i}] = {protein[i]}: lambda = +inf -> a most frequent codon of the family (A4)");
            Assert.That(d.Cai, Is.EqualTo(1.0).Within(1e-12), $"{protein}: CAI = 1 (INV-8)");
            if (protein.All(p => best[p].Length == 1))
                Assert.That(d.Sequence, Is.EqualTo(Rows.MaxCaiCoding(protein, "human")), $"{protein}: every family has a unique most frequent codon, so the coding is unique (A4)");
        }
    }

    // C4 / A6 - 5' leader option: the first 15 nt keep at least as many unpaired positions as the plain design; still a valid coding of the protein.
    [Test]
    [Category("Assumption")]
    public void Assumption_A6_LeaderUnpaired_FirstFifteenNtNotMorePaired()
    {
        CodonUsageTable human = Rows.Table("human");
        JointDesignResult plain = MrnaCodonStructure.Design("MPNTLACP", human, 3.0);
        JointDesignResult leader = MrnaCodonStructure.Design("MPNTLACP", human, 3.0, leaderUnpaired: true);

        int Unpaired(string s) => s[..15].Count(c => c == '.');
        Assert.That(Unpaired(plain.Structure), Is.LessThan(15), "premise: the unconstrained optimum pairs part of the first 15 nt (README structure ((((((.......))))))....., 8 of the first 15 nt paired)");
        Assert.That(Unpaired(leader.Structure), Is.GreaterThanOrEqualTo(Unpaired(plain.Structure)), "C4 / A6: Zhang Methods 'Additional design constraints' (a): most unpaired leader");
        Rows.AssertValidDesign("MPNTLACP", leader.Sequence, leader.Structure, "leader option");
    }

    #endregion
}
