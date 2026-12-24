// ONCO-IMMUNE-001 — ESTIMATE single-sample enrichment scores against an independent base-R re-expression of the published
// algorithm (Yoshihara et al. 2013; ESTIMATE R package estimateScore(), tidyestimate::estimate_score()).
//
// The reference numbers come from tools/review/oracles/B26/estimate_oracle.R run on the inputs of estimate_inputs.py (982 genes:
// the 141 immune + 141 stromal ESTIMATE signature genes with their current HGNC symbols + 700 fillers, integer values
// floor(40 u) + bias -> massively tied). The same inputs are generated here (exact LCG arithmetic).
//
//   python3 estimate_inputs.py ImmuneAnalyzer.cs expr.tsv sets.tsv
//   LC_ALL=C Rscript estimate_oracle.R expr.tsv sets.tsv ref.tsv
//
// The package itself (GPL) was only READ; it is not part of the repository. The paper (CC BY-NC-SA 3.0) publishes the gene lists
// (Supplementary Data 1) and the purity formula; the unit tests compare numbers, not code.

namespace Seqeron.Genomics.Tests.Unit.Oncology;

[TestFixture]
[Category("ONCO-IMMUNE-001")]
public class ImmuneAnalyzer_EstimateReference_Tests
{
    private const double Tight = 1e-9;

    private static string Current(string gene) =>
        ImmuneAnalyzer.SignatureGeneSymbolAliases.TryGetValue(gene, out string? current) ? current : gene;

    private static readonly string[] ImmuneCurrent = ImmuneAnalyzer.DefaultImmuneSignatureGenes.Select(Current).ToArray();
    private static readonly string[] StromalCurrent = ImmuneAnalyzer.DefaultStromalSignatureGenes.Select(Current).ToArray();

    /// <summary>S1 (immune genes +15, seed 1), S2 (stromal genes +15, seed 2), S3 (flat, seed 3): gene → integer expression.</summary>
    private static Dictionary<string, double> Sample(string name)
    {
        (int seed, HashSet<string> boosted) = name switch
        {
            "S1_immune_high" => (1, ImmuneCurrent.ToHashSet()),
            "S2_stromal_high" => (2, StromalCurrent.ToHashSet()),
            "S3_flat" => (3, new HashSet<string>()),
            _ => throw new ArgumentOutOfRangeException(nameof(name)),
        };
        var universe = ImmuneCurrent.Concat(StromalCurrent).Concat(Enumerable.Range(0, 700).Select(i => $"F{i:0000}"));
        var u = new ReferenceLcg(seed);
        var profile = new Dictionary<string, double>();
        foreach (string gene in universe)
            profile[gene] = (int)(40 * u.Next()) + (boosted.Contains(gene) ? 15 : 0);
        return profile;
    }

    public readonly record struct EstimateRef(string Sample, double Stromal, double Immune, double Estimate, double Purity);

    // R: estimate_oracle.R expr.tsv sets.tsv ref.tsv  (all 982 genes ranked)
    private static readonly EstimateRef[] Full =
    {
        new("S1_immune_high", -61.994995189189282, 316.43799078166478, 254.44299559247548, 0.80069823336731749),
        new("S2_stromal_high", 310.3391633388436, -11.306014386854407, 299.03314895198918, 0.79676002058094497),
        new("S3_flat", 72.449947449809642, 47.896391034165454, 120.3463384839751, 0.81233431311191773),
    };

    // R: the same with only the first 300 fillers + the 282 signature genes in the expression matrix (ESTIMATE's common-gene filter).
    private static readonly EstimateRef[] Common =
    {
        new("S1_immune_high", -53.675919726073523, 197.73789798283221, 144.06197825675869, 0.81029919806509454),
        new("S2_stromal_high", 182.89551959916352, -35.632416878558374, 147.26310272060516, 0.8100237465869714),
        new("S3_flat", 49.626492467579787, 33.437024801328356, 83.063517268908143, 0.81551375914797009),
    };

    private static IEnumerable<TestCaseData> FullCases() =>
        Full.Select(r => new TestCaseData(r).SetName($"EstimateInfiltration_{r.Sample}_TiedData_MatchesRSsGsea"));

    // Tied integer data: ESTIMATE ranks with rank(ties.method = "average"). The superseded implementation ranked by position and
    // broke ties by dictionary order, which gave ESTIMATE scores 7.5 %, 6.8 % and 20 % too high on these samples
    // (273.43 / 319.42 / 144.41 instead of 254.44 / 299.03 / 120.35).
    [TestCaseSource(nameof(FullCases))]
    public void EstimateInfiltration_DefaultGeneLists_MatchesRSsGsea(EstimateRef expected)
    {
        var r = ImmuneAnalyzer.EstimateInfiltration(Sample(expected.Sample));
        Assert.Multiple(() =>
        {
            Assert.That(r.StromalScore, Is.EqualTo(expected.Stromal).Within(Tight), "stromal score");
            Assert.That(r.ImmuneScore, Is.EqualTo(expected.Immune).Within(Tight), "immune score");
            Assert.That(r.EstimateScore, Is.EqualTo(expected.Estimate).Within(Tight), "ESTIMATE score");
            Assert.That(r.TumorPurity, Is.EqualTo(expected.Purity).Within(1e-12), "Affymetrix purity cos(a + b·score)");
            Assert.That(r.OverlappingImmuneGenes, Is.EqualTo(141));
            Assert.That(r.OverlappingStromalGenes, Is.EqualTo(141));
        });
    }

    [TestCaseSource(nameof(FullCases))]
    public void EstimateInfiltration_ExplicitCurrentSymbolLists_MatchesRSsGsea(EstimateRef expected)
    {
        var r = ImmuneAnalyzer.EstimateInfiltration(Sample(expected.Sample), ImmuneCurrent, StromalCurrent);
        Assert.Multiple(() =>
        {
            Assert.That(r.StromalScore, Is.EqualTo(expected.Stromal).Within(Tight));
            Assert.That(r.ImmuneScore, Is.EqualTo(expected.Immune).Within(Tight));
        });
    }

    private static IEnumerable<TestCaseData> CommonCases() =>
        Common.Select(r => new TestCaseData(r).SetName($"EstimateInfiltration_{r.Sample}_CommonGeneFilter_MatchesRSsGsea"));

    // ESTIMATE ranks only the "common genes" (filterCommonGenes): the commonGenes overload ranks exactly the listed genes.
    [TestCaseSource(nameof(CommonCases))]
    public void EstimateInfiltration_CommonGenesOverload_MatchesRSsGseaOnTheFilteredMatrix(EstimateRef expected)
    {
        var common = ImmuneCurrent.Concat(StromalCurrent).Concat(Enumerable.Range(0, 300).Select(i => $"F{i:0000}")).ToList();
        var r = ImmuneAnalyzer.EstimateInfiltration(Sample(expected.Sample), null, null, common);
        Assert.Multiple(() =>
        {
            Assert.That(r.StromalScore, Is.EqualTo(expected.Stromal).Within(Tight));
            Assert.That(r.ImmuneScore, Is.EqualTo(expected.Immune).Within(Tight));
            Assert.That(r.EstimateScore, Is.EqualTo(expected.Estimate).Within(Tight));
            Assert.That(r.TumorPurity, Is.EqualTo(expected.Purity).Within(1e-12));
        });
    }

    [Test]
    public void EstimateInfiltration_CommonGenesOverload_NullSetEqualsTheDefaultOverload()
    {
        var profile = Sample("S3_flat");
        var a = ImmuneAnalyzer.EstimateInfiltration(profile);
        var b = ImmuneAnalyzer.EstimateInfiltration(profile, null, null, null);
        Assert.That(b, Is.EqualTo(a));
    }

    [Test]
    public void EstimateInfiltration_CommonGenesOverload_DisjointSetScoresZero()
    {
        var r = ImmuneAnalyzer.EstimateInfiltration(Sample("S1_immune_high"), null, null, new[] { "NOT_A_GENE" });
        Assert.Multiple(() =>
        {
            Assert.That(r.ImmuneScore, Is.EqualTo(0.0));
            Assert.That(r.StromalScore, Is.EqualTo(0.0));
            Assert.That(r.OverlappingImmuneGenes, Is.EqualTo(0));
        });
    }

    [Test]
    public void EstimateInfiltration_DoesNotDependOnTheEnumerationOrderOfTheProfile()
    {
        // Equal values are ordered by gene symbol, not by dictionary order: reversing the insertion order changes nothing.
        var profile = Sample("S2_stromal_high");
        var reversed = profile.Reverse().ToDictionary(kv => kv.Key, kv => kv.Value);
        var a = ImmuneAnalyzer.EstimateInfiltration(profile);
        var b = ImmuneAnalyzer.EstimateInfiltration(reversed);
        Assert.That(b, Is.EqualTo(a));
    }

    // ---- hand-computed tie case -------------------------------------------------------------------------------------------

    // Profile A = 2, B = 2, C = 1, D = 0 (N = 4). Ascending average ranks: D 1, C 2, A = B = (3 + 4) / 2 = 3.5 (R rank(ties.method =
    // "average")). Descending walk, ties in symbol order: A, B, C, D. Hit weight rank^0.25: p = 3.5^0.25 / (3.5^0.25 + 1) for the
    // tied gene, 1 / (3.5^0.25 + 1) for D.
    //   immune = {B, D}: walk A -0.5 | B +p | C -0.5 | D +(1-p)  -> running sums -0.5, p - 0.5, p - 1, 0 -> score 2p - 2
    //   stromal = {A, D}: walk A +p | B -0.5 | C -0.5 | D +(1-p) -> running sums p, p - 0.5, p - 1, 0 -> score 3p - 1.5
    [Test]
    public void EstimateInfiltration_TiedValues_UseAverageRankAndSymbolOrder_HandComputed()
    {
        var profile = new Dictionary<string, double> { ["D"] = 0, ["C"] = 1, ["B"] = 2, ["A"] = 2 };
        double t = Math.Pow(3.5, 0.25);
        double p = t / (t + 1.0);

        var r = ImmuneAnalyzer.EstimateInfiltration(profile, immuneGenes: new[] { "B", "D" }, stromalGenes: new[] { "A", "D" });

        Assert.Multiple(() =>
        {
            Assert.That(r.ImmuneScore, Is.EqualTo(2 * p - 2).Within(1e-12));
            Assert.That(r.StromalScore, Is.EqualTo(3 * p - 1.5).Within(1e-12));
            Assert.That(r.EstimateScore, Is.EqualTo(5 * p - 3.5).Within(1e-12));
            Assert.That(r.OverlappingImmuneGenes, Is.EqualTo(2));
        });
    }

    // ---- symbol aliases ---------------------------------------------------------------------------------------------------

    [Test]
    public void SignatureGeneSymbolAliases_AreTheSixHgncRenames()
    {
        Assert.That(ImmuneAnalyzer.SignatureGeneSymbolAliases, Is.EquivalentTo(new Dictionary<string, string>
        {
            ["FYB"] = "FYB1",
            ["WISP1"] = "CCN4",
            ["GPR124"] = "ADGRA2",
            ["LPPR4"] = "PLPPR4",
            ["TXNDC3"] = "NME8",
            ["ODZ4"] = "TENM4",
        }));
        // the default lists keep the symbols of the published lists; every alias is a default-list symbol
        var defaults = ImmuneAnalyzer.DefaultImmuneSignatureGenes.Concat(ImmuneAnalyzer.DefaultStromalSignatureGenes).ToHashSet();
        Assert.That(ImmuneAnalyzer.SignatureGeneSymbolAliases.Keys, Is.SubsetOf(defaults));
    }

    [Test]
    public void EstimateInfiltration_OriginalAndCurrentSymbol_GiveTheSameScore()
    {
        // A profile that spells the six renamed genes with the symbols of the published lists and one that uses the current HGNC
        // symbols are the same measurement: the ranking differs only in the position of equal-valued genes, which the symbols do
        // not influence for distinct values.
        var current = new Dictionary<string, double>();
        var original = new Dictionary<string, double>();
        int i = 0;
        foreach (string gene in ImmuneCurrent.Concat(StromalCurrent).Concat(Enumerable.Range(0, 200).Select(k => $"F{k:0000}")))
        {
            double v = 1000.0 - 1.37 * i++;                // distinct values
            current[gene] = v;
            string old = ImmuneAnalyzer.SignatureGeneSymbolAliases.FirstOrDefault(kv => kv.Value == gene).Key ?? gene;
            original[old] = v;
        }

        var a = ImmuneAnalyzer.EstimateInfiltration(current);
        var b = ImmuneAnalyzer.EstimateInfiltration(original);
        Assert.Multiple(() =>
        {
            Assert.That(a.OverlappingImmuneGenes, Is.EqualTo(141));
            Assert.That(b.OverlappingImmuneGenes, Is.EqualTo(141));
            Assert.That(b.OverlappingStromalGenes, Is.EqualTo(141));
            Assert.That(b.ImmuneScore, Is.EqualTo(a.ImmuneScore).Within(1e-9));
            Assert.That(b.StromalScore, Is.EqualTo(a.StromalScore).Within(1e-9));
        });
    }

    [Test]
    public void EstimateInfiltration_NaNExpression_IsTreatedAsNotMeasured()
    {
        // A NaN value is a missing measurement: the gene takes no rank and does not count towards N, so the result equals that of the
        // profile without the gene (and the gene is not an overlapping signature gene).
        var withNaN = new Dictionary<string, double> { ["A"] = 3, ["B"] = double.NaN, ["C"] = 1, ["D"] = 2, ["E"] = 0 };
        var without = new Dictionary<string, double> { ["A"] = 3, ["C"] = 1, ["D"] = 2, ["E"] = 0 };
        var a = ImmuneAnalyzer.EstimateInfiltration(withNaN, new[] { "A", "B" }, new[] { "D" });
        var b = ImmuneAnalyzer.EstimateInfiltration(without, new[] { "A", "B" }, new[] { "D" });
        Assert.Multiple(() =>
        {
            Assert.That(a, Is.EqualTo(b));
            Assert.That(a.OverlappingImmuneGenes, Is.EqualTo(1), "B is not measured");
        });
    }

    [Test]
    public void EstimateInfiltration_InfiniteExpression_IsAnOrdinaryExtremeValue()
    {
        var profile = new Dictionary<string, double> { ["A"] = double.PositiveInfinity, ["B"] = 5, ["C"] = double.NegativeInfinity, ["D"] = 1 };
        var r = ImmuneAnalyzer.EstimateInfiltration(profile, new[] { "A" }, new[] { "C" });
        Assert.Multiple(() =>
        {
            Assert.That(r.ImmuneScore, Is.GreaterThan(0.0), "the top-ranked gene is enriched at the top");
            Assert.That(r.StromalScore, Is.LessThan(0.0), "the bottom-ranked gene is enriched at the bottom");
        });
    }

    [Test]
    public void DefaultSignatureGeneLists_Have141DistinctGenesEach_AndAreDisjoint()
    {
        Assert.Multiple(() =>
        {
            Assert.That(ImmuneAnalyzer.DefaultImmuneSignatureGenes, Has.Count.EqualTo(141));
            Assert.That(ImmuneAnalyzer.DefaultStromalSignatureGenes, Has.Count.EqualTo(141));
            Assert.That(ImmuneAnalyzer.DefaultImmuneSignatureGenes.Distinct().Count(), Is.EqualTo(141));
            Assert.That(ImmuneAnalyzer.DefaultStromalSignatureGenes.Distinct().Count(), Is.EqualTo(141));
            Assert.That(ImmuneAnalyzer.DefaultImmuneSignatureGenes.Intersect(ImmuneAnalyzer.DefaultStromalSignatureGenes), Is.Empty);
        });
    }

    [Test]
    public void DefaultSignatureGeneLists_AreThePublishedSupplementaryData1Lists_InPublishedOrder()
    {
        // Yoshihara et al. (2013) Nat Commun 4:2612, Supplementary Data 1 (sheet "signatures": Stromal141_UP, Immune141_UP),
        // read from https://static-content.springer.com/esm/art%3A10.1038%2Fncomms3612/MediaObjects/41467_2013_BFncomms3612_MOESM488_ESM.xlsx.
        // tools/review/oracles/B26/estimate_signature_check.py compares all 141 + 141 genes: identical in content and order.
        // The first / last genes and the positions (0-based) of the six since-renamed symbols are asserted here.
        var stromal = ImmuneAnalyzer.DefaultStromalSignatureGenes;
        var immune = ImmuneAnalyzer.DefaultImmuneSignatureGenes;
        Assert.Multiple(() =>
        {
            Assert.That(stromal.Take(5), Is.EqualTo(new[] { "DCN", "PAPPA", "SFRP4", "THBS2", "LY86" }));
            Assert.That(stromal.TakeLast(3), Is.EqualTo(new[] { "IL1B", "SPON1", "CD200" }));
            Assert.That(immune.Take(5), Is.EqualTo(new[] { "LCP2", "LSP1", "FYB", "PLEK", "HCK" }));
            Assert.That(immune.TakeLast(3), Is.EqualTo(new[] { "CD52", "CD302", "CD27" }));
            Assert.That(stromal[22], Is.EqualTo("WISP1"));
            Assert.That(stromal[27], Is.EqualTo("GPR124"));
            Assert.That(stromal[42], Is.EqualTo("LPPR4"));
            Assert.That(stromal[125], Is.EqualTo("TXNDC3"));
            Assert.That(stromal[135], Is.EqualTo("ODZ4"));
            Assert.That(immune[2], Is.EqualTo("FYB"));
        });
    }

    // ---- purity: one cosine, NaN (never 0) where it is negative, no upper clamp, Affymetrix only (A1-6) -----------------------
    //
    // Reference: ESTIMATE estimateScore(platform) and tidyestimate 1.1.1 estimate_score(df, is_affymetrix): purity = cos(0.6049872018 +
    // 0.0001467884 * ESTIMATE), set to NA when < 0, computed only for Affymetrix data. A score can only leave the neighbourhood of 0 when N is
    // large (|score| <= about N), so the cosine's two ends need profiles of 4200 ... 16000 genes: tools/review/oracles/B26/estimate_purity_cases.py
    // builds them (141 + 141 signature genes with current HGNC symbols, signature value +-(1000000 + j), fillers F00000.. = i; all values
    // distinct) and scores them with estimate_oracle.R. The numbers below are its output.

    /// <summary>The N-gene profile of estimate_purity_cases.py: all signature genes above (top) or below (bottom) all fillers.</summary>
    private static Dictionary<string, double> PurityEndsProfile(int n, bool top)
    {
        var profile = new Dictionary<string, double>(n);
        int j = 0;
        foreach (string gene in ImmuneCurrent.Concat(StromalCurrent))
        {
            profile[gene] = top ? 1000000.0 + j : -1000000.0 - j;
            j++;
        }
        for (int i = 0; i < n - 282; i++)
            profile[$"F{i:00000}"] = i;
        return profile;
    }

    /// <summary>R output for one (N, side); Purity = NaN stands for R's NA.</summary>
    public readonly record struct PurityEndRef(int N, bool Top, double Stromal, double Immune, double Estimate, double Purity);

    private static readonly PurityEndRef[] PurityEnds =
    {
        // ESTIMATE score -4044.4: just right of the cosine's maximum (1 at -4121.49) - the upper end, no clamp needed
        new(4200, false, -2092.3248481521873, -1952.1117329493054, -4044.4365811014927, 0.99993603327646230),
        // ESTIMATE score 6055.9: inside the domain, small positive purity
        new(6200, true, 3100.0675653455364, 2955.7879215911057, 6055.8554869366417, 0.076804076794839485),
        // ESTIMATE score -6046.1: a large negative score is fine
        new(6200, false, -3092.3248481521873, -2953.7285028567458, -6046.0533510089335, 0.96036062784798026),
        // ESTIMATE score 7856.6 > 6579.60: cos < 0 -> NA (the superseded code returned exactly 0)
        new(8000, true, 4000.0522284975586, 3856.5234628272060, 7856.5756913247642, double.NaN),
        new(8000, false, -3992.3248481521873, -3854.4800262247145, -7846.8048743769014, 0.85417573435518634),
        // ESTIMATE score -15848.1 < -14822.58: cos < 0 -> NA, the lower end
        new(16000, false, -7992.3248481521860, -7855.7561274463196, -15848.080975598506, double.NaN),
        new(16000, true, 8000.0259992457459, 7857.7726214898985, 15857.798620735644, double.NaN),
    };

    private static IEnumerable<TestCaseData> PurityEndCases() =>
        PurityEnds.Select(r => new TestCaseData(r).SetName($"EstimateInfiltration_N{r.N}_{(r.Top ? "SignatureOnTop" : "SignatureOnBottom")}_MatchesRPurity"));

    [TestCaseSource(nameof(PurityEndCases))]
    public void EstimateInfiltration_PurityAtTheEndsOfTheCosine_MatchesR(PurityEndRef expected)
    {
        var r = ImmuneAnalyzer.EstimateInfiltration(PurityEndsProfile(expected.N, expected.Top));
        double scale(double x) => 1e-11 * Math.Max(1.0, Math.Abs(x));
        Assert.Multiple(() =>
        {
            Assert.That(r.StromalScore, Is.EqualTo(expected.Stromal).Within(scale(expected.Stromal)), "stromal score");
            Assert.That(r.ImmuneScore, Is.EqualTo(expected.Immune).Within(scale(expected.Immune)), "immune score");
            Assert.That(r.EstimateScore, Is.EqualTo(expected.Estimate).Within(scale(expected.Estimate)), "ESTIMATE score");
            if (double.IsNaN(expected.Purity))
            {
                Assert.That(double.IsNaN(r.TumorPurity), Is.True, "R: NA where cos(a + b·score) < 0 (not 0, not clamped)");
                Assert.That(Math.Cos(ImmuneAnalyzer.EstimatePurityCoefficientA + ImmuneAnalyzer.EstimatePurityCoefficientB * r.EstimateScore), Is.LessThan(0.0));
            }
            else
            {
                Assert.That(r.TumorPurity, Is.EqualTo(expected.Purity).Within(1e-11), "purity");
                Assert.That(r.TumorPurity, Is.InRange(0.0, 1.0), "the cosine cannot exceed 1: no upper clamp is needed");
            }
            Assert.That(r.OverlappingImmuneGenes, Is.EqualTo(141));
            Assert.That(r.OverlappingStromalGenes, Is.EqualTo(141));
        });
    }

    [Test]
    public void EstimateInfiltration_TumorPurity_IsExactlyEstimateTumorPurityOfTheEstimateScore()
    {
        // One cosine, not two: the result field is the value of the public transform (bit-identical, NaN included).
        var profiles = new[]
        {
            Sample("S1_immune_high"), Sample("S2_stromal_high"), Sample("S3_flat"),
            PurityEndsProfile(4200, false), PurityEndsProfile(8000, true), PurityEndsProfile(16000, false),
            new Dictionary<string, double>(),
        };
        foreach (var profile in profiles)
        {
            var r = ImmuneAnalyzer.EstimateInfiltration(profile);
            Assert.That(BitConverter.DoubleToInt64Bits(r.TumorPurity),
                Is.EqualTo(BitConverter.DoubleToInt64Bits(ImmuneAnalyzer.EstimateTumorPurity(r.EstimateScore))),
                $"N = {profile.Count}, score {r.EstimateScore}");
        }
    }

    [Test]
    public void EstimateTumorPurity_ReferenceScores_AreTheCosineWithoutAnyClamp()
    {
        // ESTIMATE score of the 8000-gene profile (R above): cos(0.6049872018 + 0.0001467884 * 7856.5756913247642) = cos(1.7583) = -0.187 < 0 -> NA
        Assert.Multiple(() =>
        {
            Assert.That(ImmuneAnalyzer.EstimateTumorPurity(7856.5756913247642), Is.NaN);
            Assert.That(ImmuneAnalyzer.EstimateTumorPurity(-15848.080975598506), Is.NaN);
            Assert.That(ImmuneAnalyzer.EstimateTumorPurity(-4044.4365811014927), Is.EqualTo(0.99993603327646230).Within(1e-12));
            Assert.That(ImmuneAnalyzer.EstimateTumorPurity(-4121.491901267403), Is.EqualTo(1.0).Within(1e-12), "the cosine peaks at 1 at -a/b");
        });
    }

    [Test]
    public void EstimateInfiltration_IsAffymetrixFalse_KeepsTheScoresAndLeavesPurityUndefined()
    {
        // tidyestimate estimate_score(df, is_affymetrix = FALSE): the three scores, no purity column.
        foreach (string name in new[] { "S1_immune_high", "S2_stromal_high", "S3_flat" })
        {
            var profile = Sample(name);
            var affy = ImmuneAnalyzer.EstimateInfiltration(profile, isAffymetrix: true);
            var other = ImmuneAnalyzer.EstimateInfiltration(profile, isAffymetrix: false);
            Assert.Multiple(() =>
            {
                Assert.That(other.ImmuneScore, Is.EqualTo(affy.ImmuneScore), name);
                Assert.That(other.StromalScore, Is.EqualTo(affy.StromalScore), name);
                Assert.That(other.EstimateScore, Is.EqualTo(affy.EstimateScore), name);
                Assert.That(other.OverlappingImmuneGenes, Is.EqualTo(affy.OverlappingImmuneGenes), name);
                Assert.That(other.OverlappingStromalGenes, Is.EqualTo(affy.OverlappingStromalGenes), name);
                Assert.That(affy.TumorPurity, Is.Not.NaN, name);
                Assert.That(other.TumorPurity, Is.NaN, name);
            });
        }
    }

    [Test]
    public void EstimateInfiltration_IsAffymetrixTrue_EqualsTheOverloadsWithoutThePlatformArgument()
    {
        var profile = Sample("S2_stromal_high");
        var common = ImmuneCurrent.Concat(StromalCurrent).Concat(Enumerable.Range(0, 300).Select(i => $"F{i:0000}")).ToList();
        Assert.Multiple(() =>
        {
            Assert.That(ImmuneAnalyzer.EstimateInfiltration(profile, isAffymetrix: true), Is.EqualTo(ImmuneAnalyzer.EstimateInfiltration(profile)));
            Assert.That(ImmuneAnalyzer.EstimateInfiltration(profile, true, ImmuneCurrent, StromalCurrent),
                Is.EqualTo(ImmuneAnalyzer.EstimateInfiltration(profile, ImmuneCurrent, StromalCurrent)));
            Assert.That(ImmuneAnalyzer.EstimateInfiltration(profile, true, null, null, common),
                Is.EqualTo(ImmuneAnalyzer.EstimateInfiltration(profile, null, null, common)));
            // the common-gene scores equal R's (Common table above) in both platform modes; only the purity differs
            Assert.That(ImmuneAnalyzer.EstimateInfiltration(profile, false, null, null, common).EstimateScore, Is.EqualTo(Common[1].Estimate).Within(Tight));
        });
    }

    [Test]
    public void EstimateInfiltration_IsAffymetrixOverload_EmptyAndNullProfile()
    {
        var empty = new Dictionary<string, double>();
        Assert.Multiple(() =>
        {
            Assert.That(ImmuneAnalyzer.EstimateInfiltration(empty, true).TumorPurity,
                Is.EqualTo(Math.Cos(ImmuneAnalyzer.EstimatePurityCoefficientA)).Within(1e-15), "documented: no ranked gene scores 0, purity = cos(a)");
            Assert.That(ImmuneAnalyzer.EstimateInfiltration(empty, false).TumorPurity, Is.NaN);
            Assert.That(ImmuneAnalyzer.EstimateInfiltration(empty, false).EstimateScore, Is.EqualTo(0.0));
            Assert.Throws<ArgumentNullException>(() => ImmuneAnalyzer.EstimateInfiltration(null!, true));
            Assert.Throws<ArgumentNullException>(() => ImmuneAnalyzer.EstimateInfiltration(null!, false));
        });
    }
}
