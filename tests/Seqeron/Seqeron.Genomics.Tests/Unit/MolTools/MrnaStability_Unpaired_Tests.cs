// MRNA-STABILITY-001 - SUP / AUP of the McCaskill ensemble, AUP_init,14, cleavage-rate model, composite assessment
// (research-grade, alpha, not for clinical or diagnostic use)
// Evidence: docs/Evidence/MRNA-STABILITY-001-Evidence.md
// TestSpec: tests/TestSpecs/MRNA-STABILITY-001.md
// Oracle:   tools/review/oracles/B32/mrna_stability_oracle.py (ViennaRNA 2.8.0 fc.mfe/pf/bpp, Wayment-Steele Table 1 rows)
//           -> TestData/MrnaStability/mrna_stability_oracle.jsonl.gz
// Source: Wayment-Steele HK et al. (2021) Nucleic Acids Res 49:10604, eq. 4-7 and Table 1. https://doi.org/10.1093/nar/gkab764
//         Leppek K et al. (2022) Nat Commun 13:1536 (SUP, DegScore). https://doi.org/10.1038/s41467-022-28776-w
//         ViennaRNA 2.8.0 / Lorenz R et al. (2011) Algorithms Mol Biol 6:26. https://doi.org/10.1186/1748-7188-6-26
// Tolerances (A4, REVISED after the first measurement, see TestSpec change history): the repo engine implements the NNDB Turner-2004 model (0.01 kcal/mol tables
// plus the NNDB-only terms: 1-nt bulge degeneracy / special C, special GU closure, all-C loops, GGUC/CUGG) whereas ViennaRNA 2.8.0 default uses its own
// 0.1-kcal-rounded parameter file without those terms. The residual vs the DEFAULT file is documented by the finished batch B12
// (docs/Evidence/RNA-PARTITION-001-Evidence.md section 9, 10-150 nt, d2, 37 C): |dP_unpaired| max 0.15 / mean 0.035; |dG| max 0.54 without and 3.04 with the NNDB-only
// terms. The original 2e-3 / 0.05 kcal/mol (A4 before the run) contradicted that evidence. Bounds below are those documented residuals; 2e-3 returns when a
// ViennaRNA-default-parameter mode exists (request to B12, see the hand-off). Agreement with NNDB-precision ViennaRNA is established by B12 itself (mean |dG| 4e-4).
// ASSUMPTIONS of the TestSpec (A3, A4, A5, A6): their tests carry Category("Assumption").

using System.Text.Json;
using Seqeron.Genomics.Analysis;
using Seqeron.Genomics.MolTools;
using Rows = Seqeron.Genomics.Tests.Unit.MolTools.MrnaStability_OracleRows;

namespace Seqeron.Genomics.Tests.Unit.MolTools;

[TestFixture]
public class MrnaStability_Unpaired_Tests
{
    private const double AupTol = 0.05;        // documented mean |dP_unpaired| 0.035 (B12 section 9); measured max |dAUP| of the 100-mers 0.022, of the 621-nt CDS 0.0104
    private const double SupTolPerNt = AupTol; // SUP = N * AUP
    private const double AupInitTol = 0.15;    // 14-nt window: documented max |dP_unpaired| 0.15 (B12 section 9); one construct sits at 0.109
    private const double EnergyTol = 3.04;     // documented max |dG| incl. the NNDB-only terms (B12 section 9)
    private const double MinRankAgreementCds = 0.95;
    private const double MinRankAgreementAupInit = 0.90;
    private const double Ln2 = 0.69314718055994530942;

    public static IEnumerable<TestCaseData> ShortRows()
    {
        foreach (var r in Rows.OfKind("short"))
            yield return new TestCaseData(r).SetName($"Short_{Rows.Int(r, "id")}");
    }

    public static IEnumerable<TestCaseData> ConstructRows()
    {
        foreach (var r in Rows.OfKind("construct"))
            yield return new TestCaseData(r).SetName($"Construct_{Rows.Title(r)}");
    }

    public static IEnumerable<TestCaseData> HandRows()
    {
        foreach (var r in Rows.OfKind("hand"))
            yield return new TestCaseData(r).SetName($"Hand_{Rows.Str(r, "condition")}");
    }

    #region CalculateUnpairedProfile identities (M8, INV-7, INV-8)

    // M8 / INV-7 - open chain: no pair possible, p_unpaired = 1 everywhere, AUP = 1, SUP = N (D6)
    [Test]
    public void CalculateUnpairedProfile_OpenChain_AllUnpaired()
    {
        const string seq = "AAAAAAAAAA";

        var p = MrnaStability.CalculateUnpairedProfile(seq);

        Assert.That(p.PUnpaired.Count, Is.EqualTo(10), "one probability per position");
        Assert.That(p.PUnpaired, Has.All.EqualTo(1.0).Within(1e-12), "D6: open chain, p_unpaired(i) = 1");
        Assert.That(p.Sup, Is.EqualTo(10.0).Within(1e-9), "D6: SUP = N");
        Assert.That(p.Aup, Is.EqualTo(1.0).Within(1e-12), "D6: AUP = 1");
        Assert.That(p.MfeStructure, Is.EqualTo(".........."), "no pair");
        Assert.That(p.EnsembleFreeEnergy, Is.EqualTo(0.0).Within(1e-9), "only the open chain, Z = 1");
    }

    // M8 / INV-7, INV-8 - GGGAAACCC and two ViennaRNA oracle sequences
    [Test]
    public void CalculateUnpairedProfile_Identities_GggAaaCcc()
    {
        AssertIdentities("GGGAAACCC");
    }

    [TestCase(0)]
    [TestCase(9)]
    public void CalculateUnpairedProfile_Identities_ShortRows(int id)
    {
        AssertIdentities(Rows.Str(Rows.OfKind("short").Single(r => Rows.Int(r, "id") == id), "sequence"));
    }

    private static void AssertIdentities(string seq)
    {
        var p = MrnaStability.CalculateUnpairedProfile(seq);
        var pf = RnaSecondaryStructure.CalculatePartitionFunction(seq);
        int n = seq.Length;
        double sumP = pf.BasePairProbabilities.Values.Sum();

        Assert.That(p.PUnpaired.Count, Is.EqualTo(n), $"{seq}: N probabilities");
        Assert.That(p.PUnpaired, Has.All.InRange(-1e-12, 1.0 + 1e-12), $"{seq}: INV-7 0 <= p <= 1");
        Assert.That(p.Sup, Is.EqualTo(p.PUnpaired.Sum()).Within(1e-9), $"{seq}: INV-7 SUP = sum p_unpaired (Wayment-Steele eq. 4)");
        Assert.That(p.Aup, Is.EqualTo(p.Sup / n).Within(1e-12), $"{seq}: INV-7 AUP = SUP / N (eq. 5/6)");
        Assert.That(p.Aup, Is.InRange(0.0, 1.0), $"{seq}: INV-7 AUP in [0,1]");
        Assert.That(p.Sup, Is.EqualTo(n - 2 * sumP).Within(1e-9), $"{seq}: INV-8 SUP = N - 2 * sum_{{i<j}} P(i,j) (D6)");
    }

    #endregion

    #region Ensemble quantities vs ViennaRNA 2.8.0 (M9, M10)

    // M9 - 20 sequences of the tool's rand_seqs.csv (100-mers): AUP, SUP, ensemble free energy vs ViennaRNA 2.8.0 within the A4 tolerances
    [TestCaseSource(nameof(ShortRows))]
    [Category("Assumption")]
    public void CalculateUnpairedProfile_ShortRows_AgreeWithViennaRna(JsonElement row)
    {
        string seq = Rows.Str(row, "sequence");
        int n = seq.Length;
        string id = $"short row {Rows.Int(row, "id")}";

        var p = MrnaStability.CalculateUnpairedProfile(seq);

        Assert.That(p.Aup, Is.EqualTo(Rows.Num(row, "aup")).Within(AupTol), id + ": AUP vs ViennaRNA 2.8.0 (eq. 6, A4)");
        Assert.That(p.Sup, Is.EqualTo(Rows.Num(row, "sup")).Within(SupTolPerNt * n), id + ": SUP vs ViennaRNA 2.8.0 (eq. 4, A4)");
        Assert.That(p.EnsembleFreeEnergy, Is.EqualTo(Rows.Num(row, "ensemble_g")).Within(EnergyTol), id + ": ensemble free energy (kcal/mol, A4)");
        Assert.That(p.MfeFreeEnergy, Is.EqualTo(Rows.Num(row, "mfe")).Within(EnergyTol), id + ": MFE (kcal/mol, A4)");
        Assert.That(p.PUnpaired.Count, Is.EqualTo(n), id);
    }

    // M9 (U8, tightened independent of the ViennaRNA parameter file): the reported energies are internally consistent to machine precision, which the loosened
    // 3.04 kcal/mol bound alone could not show: (1) the ensemble free energy G = -RT ln Z never exceeds the energy of any single structure, so G <= MFE (Z >= exp(-MFE/RT));
    // (2) the reported MFE equals the free energy of the reported MFE structure re-evaluated by the loop-by-loop evaluator (a different code path from the DP).
    [TestCaseSource(nameof(ShortRows))]
    public void CalculateUnpairedProfile_ShortRows_EnergiesAreInternallyConsistent(JsonElement row)
    {
        string seq = Rows.Str(row, "sequence");
        string id = $"short row {Rows.Int(row, "id")}";

        var p = MrnaStability.CalculateUnpairedProfile(seq);

        Assert.That(p.EnsembleFreeEnergy, Is.LessThanOrEqualTo(p.MfeFreeEnergy + 1e-9), id + ": G_ensemble <= MFE (the MFE structure is one member of the ensemble)");
        Assert.That(RnaSecondaryStructure.CalculateFreeEnergy(seq, p.MfeStructure), Is.EqualTo(p.MfeFreeEnergy).Within(1e-6), id + ": MFE = free energy of the reported MFE structure");
        Assert.That(p.MfeStructure.Length, Is.EqualTo(seq.Length), id);
    }

    // M10 - the 24 Nluc CDS (621 nt) of Leppek 2022: AUP and SUP vs the oracle and AUP vs the authors' published value
    [TestCaseSource(nameof(ConstructRows))]
    [Category("Assumption")]
    public void CalculateUnpairedProfile_NlucConstructs_AgreeWithOracleAndPublishedValues(JsonElement row)
    {
        string cds = Rows.Str(row, "cds");
        var vienna = Rows.Node(row, "vienna");
        var published = Rows.Node(row, "published");
        string id = Rows.Title(row);

        var p = MrnaStability.CalculateUnpairedProfile(cds);

        Assert.That(p.Aup, Is.EqualTo(Rows.Num(vienna, "aup")).Within(AupTol), id + ": AUP vs ViennaRNA 2.8.0 (A4)");
        Assert.That(p.Sup, Is.EqualTo(Rows.Num(vienna, "sup")).Within(SupTolPerNt * cds.Length), id + ": SUP vs ViennaRNA 2.8.0 (A4)");
        Assert.That(p.Aup, Is.EqualTo(Rows.Num(published, "vienna_aup_cds")).Within(AupTol), id + ": AUP vs the authors' published AUP Vienna CDS (Ev-Vienna#2)");
        Assert.That(p.Sup, Is.EqualTo(Rows.Num(published, "vienna_sup_cds")).Within(SupTolPerNt * cds.Length), id + ": SUP vs the authors' published SUP Vienna CDS");
    }

    #endregion

    #region CalculateAupInit (M12, INV-10)

    // M12 - AUP_init,14 of the first 14 CDS nucleotides in the 883-nt UTR context vs the oracle and the authors' first-14 SUP / 14
    [TestCaseSource(nameof(ConstructRows))]
    [Category("Assumption")]
    public void CalculateAupInit_NlucConstructs_AgreeWithOracleAndPublishedValues(JsonElement row)
    {
        string construct = Rows.Str(row, "construct");
        int start = Rows.Int(row, "cds_start");
        string id = Rows.Title(row);

        double aupInit = MrnaStability.CalculateAupInit(construct, start);

        Assert.That(aupInit, Is.EqualTo(Rows.Num(Rows.Node(row, "vienna"), "construct_aup_init14")).Within(AupInitTol), id + ": ViennaRNA 2.8.0 first-14 mean p_unpaired (A4)");
        Assert.That(aupInit, Is.EqualTo(Rows.Num(Rows.Node(row, "published"), "vienna_sup_first14_in_hbb") / 14.0).Within(AupInitTol),
            id + ": published 'SUP CDS first 14 Vienna HBB' / 14 (Wayment-Steele, AUP_init,14)");
        Assert.That(aupInit, Is.InRange(0.0, 1.0), id + ": a mean of probabilities");
    }

    // M10 / M12 - what the loosened per-row bounds cannot show: the engine ranks the 24 designs like ViennaRNA 2.8.0 (same signal, different parameter file)
    [Test]
    [Category("Assumption")]
    public void NlucConstructs_EngineRanksLikeViennaRna_CdsAupAndAupInit()
    {
        var rows = Rows.OfKind("construct");
        var cdsAup = new List<double>();
        var viennaCdsAup = new List<double>();
        var aupInit = new List<double>();
        var viennaAupInit = new List<double>();
        foreach (var row in rows)
        {
            cdsAup.Add(MrnaStability.CalculateUnpairedProfile(Rows.Str(row, "cds")).Aup);
            viennaCdsAup.Add(Rows.Num(Rows.Node(row, "vienna"), "aup"));
            aupInit.Add(MrnaStability.CalculateAupInit(Rows.Str(row, "construct"), Rows.Int(row, "cds_start")));
            viennaAupInit.Add(Rows.Num(Rows.Node(row, "vienna"), "construct_aup_init14"));
        }

        double rhoCds = Rows.Spearman(cdsAup, viennaCdsAup);
        double rhoInit = Rows.Spearman(aupInit, viennaAupInit);

        TestContext.Out.WriteLine($"Spearman CDS AUP {rhoCds:F4}, AUP_init,14 {rhoInit:F4}");
        Assert.That(rhoCds, Is.GreaterThanOrEqualTo(MinRankAgreementCds), "A4: same ordering of the 24 CDS AUP as ViennaRNA 2.8.0");
        Assert.That(rhoInit, Is.GreaterThanOrEqualTo(MinRankAgreementAupInit), "A4: same ordering of the 24 AUP_init,14 as ViennaRNA 2.8.0");
    }

    // M12 - open-chain context: every nucleotide is unpaired, AUP_init,14 = 1
    [Test]
    public void CalculateAupInit_OpenChainContext_IsOne()
    {
        string construct = new string('A', 48); // A cannot pair with A: the open chain is the only structure

        Assert.That(MrnaStability.CalculateAupInit(construct, 20), Is.EqualTo(1.0).Within(1e-12), "D6: no pair possible");
    }

    // INV-10 - the mean of the unpaired profile over [cdsStart, cdsStart + window)
    [TestCase(0, 14)]
    [TestCase(20, 14)]
    [TestCase(86, 14)]
    [TestCase(10, 7)]
    [TestCase(30, 1)]
    public void CalculateAupInit_Invariant_MeanOfTheProfileWindow(int start, int window)
    {
        string seq = Rows.Str(Rows.OfKind("short").Single(r => Rows.Int(r, "id") == 3), "sequence");
        var profile = MrnaStability.CalculateUnpairedProfile(seq);

        double v = window == 14 ? MrnaStability.CalculateAupInit(seq, start) : MrnaStability.CalculateAupInit(seq, start, window);

        double expected = profile.PUnpaired.Skip(start).Take(window).Average();
        Assert.That(v, Is.EqualTo(expected).Within(1e-12), $"INV-10: mean p_unpaired over [{start},{start + window})");
    }

    // M14 - window must fit inside the construct (A5), no clipping
    [TestCase(-1, 14)]
    [TestCase(87, 14)]
    [TestCase(100, 14)]
    [TestCase(0, 101)]
    [Category("Assumption")]
    public void CalculateAupInit_WindowOutsideTheConstruct_Throws(int start, int window)
    {
        string seq = Rows.Str(Rows.OfKind("short").First(), "sequence");

        Assert.That(() => MrnaStability.CalculateAupInit(seq, start, window), NUnit.Framework.Throws.TypeOf<ArgumentOutOfRangeException>(),
            $"A5: cdsStart {start} + window {window} must satisfy 0 <= start and start + window <= {seq.Length}");
    }

    [Test]
    [Category("Assumption")]
    public void CalculateAupInit_WindowEndingExactlyAtTheEnd_IsValid()
    {
        string seq = Rows.Str(Rows.OfKind("short").First(), "sequence");

        double v = MrnaStability.CalculateAupInit(seq, seq.Length - 14);

        Assert.That(v, Is.InRange(0.0, 1.0), "A5: cdsStart + window == N is allowed");
    }

    #endregion

    #region Cleavage-rate model (M11, INV-9, C3)

    private static readonly (string Name, double T, double Ph, double Mg)[] Table1 =
    {
        ("cold chain", 5, 7.4, 0),
        ("cold chain, SAM RNA", 5, 7.4, 0),
        ("cold chain, pKa shifted", 5, 9.4, 0),
        ("temperature excursion", 37, 7.4, 0),
        ("manufacturing (IVT)", 37, 7.6, 14),
        ("physiological", 37, 7.4, 1),
    };

    // M11 - eq. 7 non-circular check: the cold-chain constant (derived from row 1) applied to the 12 000-nt SAM row gives 15.3e-7 = 3 x 5.1e-7
    [Test]
    public void EstimateCleavageRatePerMinute_ColdChainConstant_ReproducesTheSamRow()
    {
        var hand = Rows.OfKind("hand");
        double kUnpaired = Rows.Num(hand[0], "k_unpaired_per_nt_per_min");

        double cold = MrnaStability.EstimateCleavageRatePerMinute(4000, 0.4, kUnpaired);
        double sam = MrnaStability.EstimateCleavageRatePerMinute(12000, 0.4, kUnpaired);

        Assert.That(kUnpaired, Is.EqualTo(3.1875e-10).Within(1e-22), "D5: 5.1e-7 / (4000 * 0.4)");
        Assert.That(cold, Is.EqualTo(5.1e-7).Within(1e-18), "Table 1 row 1: 5.1e-7 min^-1");
        Assert.That(sam, Is.EqualTo(15.3e-7).Within(1e-18), "Table 1 SAM row: 15.3e-7 min^-1, not an input but a consequence of eq. 7 (length scaling)");
        Assert.That(sam / cold, Is.EqualTo(3.0).Within(1e-12), "12 000 / 4000 = 3");
    }

    // M11 - half-life = ln2 / k for all six printed rows; the printed days are rounded (k has two significant digits, row 5.4 d and 0.084 d), so the
    // comparison with the printed value allows 0.6 % (the TestSpec's 0.4 % is exceeded by the 0.084-day row: ln2 / 5.7e-3 min^-1 = 0.08445 d, +0.54 %).
    [TestCaseSource(nameof(HandRows))]
    public void HalfLifeFromRate_TableOneRows(JsonElement row)
    {
        double k = Rows.Num(row, "k_deg_per_min");
        string id = Rows.Str(row, "condition");

        double minutes = MrnaStability.HalfLifeFromRate(k);

        double days = minutes / 60.0 / 24.0;
        Assert.That(days, Is.EqualTo(Rows.Num(row, "half_life_days")).Within(1e-9 * Rows.Num(row, "half_life_days")), id + ": ln2 / k (oracle hand row)");
        Assert.That(days, Is.EqualTo(Rows.Num(row, "printed_half_life_days")).Within(0.006 * Rows.Num(row, "printed_half_life_days")),
            id + ": printed half-life of Wayment-Steele Table 1 (rounding of the printed k)");
    }

    // M11 - the six published conditions: T, pH, Mg2+ as printed; the derived k_unpaired reproduces the printed k_deg (N = 4000 or 12 000, AUP 0.4)
    [Test]
    public void PublishedConditions_ReproduceTableOne()
    {
        var hand = Rows.OfKind("hand");
        var conditions = MrnaStability.PublishedConditions;

        Assert.That(conditions.Count, Is.EqualTo(6), "Table 1 has six rows");
        for (int i = 0; i < 6; i++)
        {
            var c = conditions[i];
            Assert.That(c.Name, Is.Not.Empty, $"row {i}: name");
            Assert.That(c.TemperatureC, Is.EqualTo(Table1[i].T), $"row {i} ({Table1[i].Name}): temperature");
            Assert.That(c.Ph, Is.EqualTo(Table1[i].Ph), $"row {i} ({Table1[i].Name}): pH");
            Assert.That(c.MgMilliMolar, Is.EqualTo(Table1[i].Mg), $"row {i} ({Table1[i].Name}): Mg2+ (mM)");
            double rate = MrnaStability.EstimateCleavageRatePerMinute(Rows.Int(hand[i], "n"), Rows.Num(hand[i], "aup"), c.KUnpairedPerNtPerMin);
            Assert.That(rate, Is.EqualTo(Rows.Num(hand[i], "k_deg_per_min")).Within(1e-9 * Rows.Num(hand[i], "k_deg_per_min")),
                $"row {i} ({Table1[i].Name}): k_unpaired x N x AUP = printed k_deg (D5)");
            Assert.That(c.KUnpairedPerNtPerMin, Is.EqualTo(Rows.Num(hand[i], "k_unpaired_per_nt_per_min")).Within(1e-9 * c.KUnpairedPerNtPerMin),
                $"row {i}: derived k_unpaired (D5)");
        }
    }

    // C3 - the derived k_unpaired is the same for the cold-chain and the SAM row (eq. 7, length independence), to 1e-12 relative
    [Test]
    public void PublishedConditions_KUnpaired_IsLengthIndependent()
    {
        var c = MrnaStability.PublishedConditions;

        Assert.That(c[1].KUnpairedPerNtPerMin, Is.EqualTo(c[0].KUnpairedPerNtPerMin).Within(1e-12 * c[0].KUnpairedPerNtPerMin),
            "D5: 5.1e-7/(4000*0.4) = 15.3e-7/(12000*0.4) = 3.1875e-10 min^-1 nt^-1");
    }

    // INV-9 - linear in N and in AUP; half-life strictly decreasing in k; k = 0 -> +infinity (A3)
    [Test]
    public void EstimateCleavageRatePerMinute_Invariant_LinearInLengthAndAup()
    {
        const double k = 3.1875e-10;

        double baseRate = MrnaStability.EstimateCleavageRatePerMinute(1000, 0.25, k);

        Assert.That(baseRate, Is.EqualTo(k * 1000 * 0.25).Within(1e-20), "eq. 7: k_unpaired x N x AUP");
        Assert.That(MrnaStability.EstimateCleavageRatePerMinute(3000, 0.25, k), Is.EqualTo(3 * baseRate).Within(1e-18), "INV-9: linear in N");
        Assert.That(MrnaStability.EstimateCleavageRatePerMinute(1000, 0.75, k), Is.EqualTo(3 * baseRate).Within(1e-18), "INV-9: linear in AUP");
        Assert.That(MrnaStability.EstimateCleavageRatePerMinute(0, 0.25, k), Is.EqualTo(0.0), "N = 0 -> rate 0");
        Assert.That(MrnaStability.EstimateCleavageRatePerMinute(1000, 0.0, k), Is.EqualTo(0.0), "AUP = 0 -> rate 0");
    }

    [Test]
    public void HalfLifeFromRate_Invariant_Ln2OverKStrictlyDecreasing()
    {
        Assert.That(MrnaStability.HalfLifeFromRate(1.0), Is.EqualTo(Ln2).Within(1e-15), "ln2 / 1");
        Assert.That(MrnaStability.HalfLifeFromRate(0.5), Is.EqualTo(2 * Ln2).Within(1e-15), "ln2 / 0.5");
        Assert.That(MrnaStability.HalfLifeFromRate(2.0), Is.LessThan(MrnaStability.HalfLifeFromRate(1.0)), "INV-9: strictly decreasing");
        Assert.That(MrnaStability.HalfLifeFromRate(1e-9), Is.LessThan(MrnaStability.HalfLifeFromRate(1e-10)), "INV-9: strictly decreasing (small k)");
    }

    [Test]
    [Category("Assumption")]
    public void HalfLifeFromRate_ZeroRate_IsPositiveInfinity()
    {
        Assert.That(MrnaStability.HalfLifeFromRate(0.0), Is.EqualTo(double.PositiveInfinity), "INV-9 / A3: k = 0 -> +infinity (no source behaviour for a non-positive rate)");
    }

    // M14 - cleavage-rate arguments
    [TestCase(-1, 0.4, 1e-10)]
    [TestCase(10, -0.01, 1e-10)]
    [TestCase(10, 1.01, 1e-10)]
    [TestCase(10, 0.4, -1e-10)]
    public void EstimateCleavageRatePerMinute_InvalidArguments_Throw(int length, double aup, double k)
    {
        Assert.That(() => MrnaStability.EstimateCleavageRatePerMinute(length, aup, k), NUnit.Framework.Throws.TypeOf<ArgumentOutOfRangeException>(),
            $"length {length}, aup {aup}, k {k}: length >= 0, AUP in [0,1], k >= 0 (eq. 7 domain)");
    }

    [TestCase(0.0)]
    [TestCase(1.0)]
    public void EstimateCleavageRatePerMinute_AupBoundaries_AreValid(double aup)
    {
        Assert.That(() => MrnaStability.EstimateCleavageRatePerMinute(10, aup, 1e-10), NUnit.Framework.Throws.Nothing, "AUP in [0,1] is inclusive (Wayment-Steele: a number between 0 and 1)");
    }

    #endregion

    #region Monotone structure effect (S3) and composition (S4)

    // S3 - the ordering of DegScore between the least and the most paired oracle structure equals the ordering of the original code
    [Test]
    public void CalculateDegScore_PairedFraction_OrderingMatchesTheOriginalCode()
    {
        var rows = Rows.OfKind("short");
        double Paired(JsonElement r) => Rows.Str(r, "structure").Count(ch => ch != '.') / (double)Rows.Str(r, "structure").Length;
        var less = rows.OrderBy(Paired).First();
        var more = rows.OrderBy(Paired).Last();

        double Score(JsonElement r) => MrnaStability.CalculateDegScore(Rows.Str(r, "sequence"), Rows.Str(r, "structure")).Score;
        double oracleDiff = Rows.Num(Rows.Node(more, "plain"), "degscore") - Rows.Num(Rows.Node(less, "plain"), "degscore");
        double diff = Score(more) - Score(less);

        Assert.That(Paired(more), Is.GreaterThan(Paired(less)), "the selected rows differ in paired fraction (0.68 vs 0.40 in the corpus)");
        Assert.That(Math.Abs(oracleDiff), Is.GreaterThan(0.0), "non-vacuous: the oracle scores differ");
        Assert.That(Math.Sign(diff), Is.EqualTo(Math.Sign(oracleDiff)), "ordering larger vs smaller paired fraction equals the original code's ordering");
        Assert.That(diff, Is.EqualTo(oracleDiff).Within(1e-9), "and so does the difference itself (exact arithmetic)");
    }

    // S4 - AssessStability on one Nluc construct split at the CDS start (HBB-style UTR context)
    [Test]
    [Category("Assumption")]
    public void AssessStability_Composition_OnANlucConstruct()
    {
        var row = Rows.OfKind("construct")[0];
        string construct = Rows.Str(row, "construct");
        string cds = Rows.Str(row, "cds");
        int start = Rows.Int(row, "cds_start");
        string utr5 = construct[..start];
        string utr3 = construct[(start + cds.Length)..];
        var table = CodonOptimizer.Human;

        var report = MrnaStability.AssessStability(cds, utr5, utr3, table);

        Assert.That(utr5 + cds + utr3, Is.EqualTo(construct), "the oracle construct is UTR5 + CDS + UTR3");
        var expected = MrnaStability.CalculateDegScore(construct, startIndex: utr5.Length, endIndex: utr5.Length + cds.Length);
        Assert.That(report.DegScoreCds.Score, Is.EqualTo(expected.Score).Within(1e-9), "INV-3: DegScore of the whole construct summed over the CDS range");
        Assert.That(report.DegScoreCds.PerPosition.Count, Is.EqualTo(construct.Length), "the window sees the UTRs");
        var profile = MrnaStability.CalculateUnpairedProfile(construct);
        Assert.That(report.Unpaired.Aup, Is.EqualTo(profile.Aup).Within(1e-12), "Unpaired is the construct profile");
        Assert.That(report.Translation.AupInit14, Is.EqualTo(report.Unpaired.PUnpaired.Skip(utr5.Length).Take(14).Average()).Within(1e-12), "section 2 (U8): AUP_init,14 of the whole-construct fold = window mean of the report's own profile");
        Assert.That(report.Translation.AupInit14, Is.EqualTo(Rows.Num(Rows.Node(row, "vienna"), "construct_aup_init14")).Within(AupInitTol), "M12: the oracle's whole-construct AUP_init,14 (A4)");
        Assert.That(report.Translation.Cai, Is.EqualTo(CodonOptimizer.CalculateCAI(cds, table)), "INV-11");
        string limits = string.Join(" | ", report.Limitations).ToLowerInvariant();
        Assert.That(report.Limitations, Is.Not.Empty, "the report always carries its limitations");
        Assert.That(limits, Does.Contain("in-solution"), "Ev-Leppek#5: in-solution half-life, not in-cell");
        Assert.That(limits, Does.Contain("unmodified"), "Ev-Leppek#5: trained on unmodified RNA");
        Assert.That(limits, Does.Contain("ribosome-load"), "A6 / section 1.5: no ribosome-load model");
    }

    // S4 - the masked flag reaches the DegScore of the report
    [Test]
    public void AssessStability_MaskUridines_IsForwarded()
    {
        var row = Rows.OfKind("construct")[0];
        string cds = Rows.Str(row, "cds");

        var plain = MrnaStability.AssessStability(cds, null, null, CodonOptimizer.Human);
        var masked = MrnaStability.AssessStability(cds, null, null, CodonOptimizer.Human, maskUridines: true);

        Assert.That(plain.DegScoreCds.UridinesMasked, Is.False);
        Assert.That(masked.DegScoreCds.UridinesMasked, Is.True);
        Assert.That(masked.DegScoreCds.Score, Is.EqualTo(MrnaStability.CalculateDegScore(cds, maskUridines: true).Score).Within(1e-9),
            "no UTRs: the construct is the CDS; the mask is the same as in the direct call (INV-4)");
    }

    #endregion

    #region Large input guard (S6)

    // S6 - random sequences (fixed seed) complete within the engine limits; measured on the repo engine: 1000 nt about 9 s, 2000 nt about 85 s, 5000 nt
    // about 20 min (O(n^3)), so the 5000-nt case of the TestSpec is Explicit (hand-off note) and the fast tier runs 1000 nt.
    [Test]
    public void CalculateUnpairedProfile_OneThousandNucleotides_Completes()
    {
        AssertLargeInputCompletes(1000);
    }

    [Test]
    [Explicit("S6: 5000 nt takes about 20 minutes on the O(n^3) McCaskill engine - run manually")]
    public void CalculateUnpairedProfile_FiveThousandNucleotides_Completes()
    {
        AssertLargeInputCompletes(5000);
    }

    private static void AssertLargeInputCompletes(int n)
    {
        var rng = new Random(3206);
        string seq = new(Enumerable.Range(0, n).Select(_ => "ACGU"[rng.Next(4)]).ToArray());

        var p = MrnaStability.CalculateUnpairedProfile(seq);

        Assert.That(p.PUnpaired.Count, Is.EqualTo(n), "one probability per nucleotide");
        Assert.That(p.Aup, Is.InRange(0.0, 1.0), "INV-7");
    }

    [Test]
    public void CalculateUnpairedProfile_BeyondTheEngineLimit_PropagatesTheEngineException()
    {
        string seq = string.Concat(Enumerable.Repeat("GCAU", 11586)); // 46 344 nt > 46 340

        Assert.That(() => MrnaStability.CalculateUnpairedProfile(seq), NUnit.Framework.Throws.InstanceOf<ArgumentException>(),
            "RnaSecondaryStructure.CalculatePartitionFunction rejects sequences longer than 46 340 nt (engine contract)");
    }

    #endregion
}
