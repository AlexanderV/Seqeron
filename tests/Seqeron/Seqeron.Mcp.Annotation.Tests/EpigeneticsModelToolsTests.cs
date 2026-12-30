using System.Globalization;
using NUnit.Framework;
using Seqeron.Genomics.Annotation;
using Seqeron.Mcp.Annotation.Tools;

namespace Seqeron.Mcp.Annotation.Tests;

/// <summary>
/// Clock, ChromHMM model-layer and remaining epigenetics tools. Expected values are the reference values locked by the
/// library tests (R / biolearn / BioAge / ChromHMM.jar / scipy / Wikipedia oracles), not wrapper output.
/// </summary>
[TestFixture]
public class EpigeneticsModelToolsTests
{
    private static List<string[]> OracleRows(string resource)
    {
        using var stream = typeof(EpigeneticsModelToolsTests).Assembly.GetManifestResourceStream(resource)!;
        using var reader = new StreamReader(stream);
        var rows = new List<string[]>();
        for (string? line = reader.ReadLine(); line != null; line = reader.ReadLine())
            if (!line.StartsWith('#'))
                rows.Add(line.Split('\t'));
        return rows;
    }

    private static double G1(int i) => ((i * 7919 + 13) % 1000) / 1000.0;

    private static Dictionary<string, double> Profile(IReadOnlyDictionary<string, double> clock, Func<int, bool> keep)
    {
        var ids = clock.Keys.OrderBy(k => k, StringComparer.Ordinal).ToList();
        var profile = new Dictionary<string, double>();
        for (int i = 1; i <= ids.Count; i++)
            if (keep(i))
                profile[ids[i - 1]] = G1(i);
        return profile;
    }

    #region epigenetic_age / hybrid_impute_clock_matrix / horvath_anti_transform

    // R (StepwiseAnalysis.R line): full g1 profiles; biolearn 0.9.1: i mod 3 = 0 missing, imputed.
    [TestCase("horvath2013", 3.1727621534818597, double.NaN)]
    [TestCase("skin_blood", 50.179470931882989, 2.58145266306523)]
    [TestCase("phenoage", -13.764360562069996, 48.206142467632)]
    public void EpigeneticAge_EmbeddedClocks_MatchReference(string model, double full, double partial)
    {
        var clock = model switch
        {
            "horvath2013" => EpigeneticsAnalyzer.HorvathMultiTissueCoefficients,
            "skin_blood" => EpigeneticsAnalyzer.HorvathSkinBloodCoefficients,
            _ => EpigeneticsAnalyzer.PhenoAgeCoefficients
        };
        Assert.That(AnnotationTools.EpigeneticAge(Profile(clock, _ => true), model: model).Age,
            Is.EqualTo(full).Within(1e-9));
        var some = Profile(clock, i => i % 3 != 0);
        if (!double.IsNaN(partial))
            Assert.That(AnnotationTools.EpigeneticAge(some, model: model).Age, Is.EqualTo(partial).Within(1e-9));
        Assert.Throws<ArgumentException>(() => AnnotationTools.EpigeneticAge(some, model: model, missingCpGHandling: "Throw"));
    }

    [Test]
    public void EpigeneticAge_Horvath2013_ReferenceSetsAndMeans()
    {
        // R: gold standard with only cg00864867 = 1 measured -> 68.815661823977422; biolearn (Sesame) partial g1 -> 13.9112004726249.
        Assert.That(AnnotationTools.EpigeneticAge(new() { ["cg00864867"] = 1.0 }, model: "horvath2013").Age,
            Is.EqualTo(68.815661823977422).Within(1e-9));
        var some = Profile(EpigeneticsAnalyzer.HorvathMultiTissueCoefficients, i => i % 3 != 0);
        Assert.That(AnnotationTools.EpigeneticAge(some, model: "horvath2013", referenceSet: "sesame450k").Age,
            Is.EqualTo(13.9112004726249).Within(1e-9));
        // R4-A8: biolearn hybrid_impute with the sesameData EPIC.imputationDefault medians -> 13.808016052165403.
        Assert.That(AnnotationTools.EpigeneticAge(some, model: "horvath2013", referenceSet: "sesame_epic").Age,
            Is.EqualTo(13.808016052165403).Within(1e-9));
    }

    // R4-A8: biolearn 0.9.1 hybrid_impute with the EPIC reference, 5-sample matrix: skin & blood sample 0 -> 34.358020144832.
    [Test]
    public void HybridImputeClockMatrix_SesameEpicReference_ThenSkinBloodClock_MatchesBiolearn()
    {
        var ids = EpigeneticsAnalyzer.HorvathSkinBloodCoefficients.Keys.OrderBy(k => k, StringComparer.Ordinal).ToList();
        var samples = Enumerable.Range(0, 5).Select(j => Enumerable.Range(1, ids.Count)
            .Where(i => (i + j) % 4 != 0 && i % 11 != 0)
            .ToDictionary(i => ids[i - 1], i => ((i * 7919 + 13 + j * 4001) % 1000) / 1000.0)).ToList();

        var filled = AnnotationTools.HybridImputeClockMatrix(samples, "skin_blood", referenceSet: "sesame_epic").Samples;

        Assert.That(AnnotationTools.EpigeneticAge(new Dictionary<string, double>(filled[0]), model: "skin_blood", missingCpGHandling: "Throw").Age,
            Is.EqualTo(34.358020144832).Within(1e-9));
        Assert.Throws<ArgumentException>(() => AnnotationTools.HybridImputeClockMatrix(samples, "skin_blood", referenceSet: "x"));
    }

    // Caller table: age = 10 + 2*0.5 - 1*0.25 = 10.75 (linear); custom (anti.trafo) = 21*10.75 + 20 = 245.75.
    [Test]
    public void EpigeneticAge_CustomModels_HandlingAndValidation()
    {
        var measured = new Dictionary<string, double> { ["a"] = 0.5, ["b"] = double.NaN };
        var coefficients = new Dictionary<string, double> { ["a"] = 2.0, ["b"] = -1.0 };
        var means = new Dictionary<string, double> { ["b"] = 0.25 };
        Assert.That(AnnotationTools.EpigeneticAge(measured, coefficients, 10.0, model: "custom_linear",
            missingCpGHandling: "ImputeReferenceMeans", referenceMeans: means).Age, Is.EqualTo(10.75).Within(1e-12));
        Assert.That(AnnotationTools.EpigeneticAge(measured, coefficients, 10.0,
            missingCpGHandling: "ImputeReferenceMeans", referenceMeans: means).Age, Is.EqualTo(245.75).Within(1e-12));

        Assert.Throws<ArgumentException>(() => AnnotationTools.EpigeneticAge(measured));                       // custom without table
        Assert.Throws<ArgumentException>(() => AnnotationTools.EpigeneticAge(measured, coefficients, model: "phenoage"));
        Assert.Throws<ArgumentException>(() => AnnotationTools.EpigeneticAge(measured, intercept: 1.0, model: "skin_blood"));
        Assert.Throws<ArgumentException>(() => AnnotationTools.EpigeneticAge(measured, model: "skin_blood", normalizeBmiq: true));
        Assert.Throws<ArgumentException>(() => AnnotationTools.EpigeneticAge(measured, model: "nope"));
        Assert.Throws<ArgumentException>(() => AnnotationTools.EpigeneticAge(measured, coefficients, referenceSet: "x"));
        Assert.Throws<ArgumentException>(() => AnnotationTools.EpigeneticAge(measured, coefficients, missingCpGHandling: "x"));
    }

    // biolearn 0.9.1 hybrid_impute, 5-sample matrix: skin & blood sample 0 -> 36.473127672911.
    [Test]
    public void HybridImputeClockMatrix_ThenSkinBloodClock_MatchesBiolearn()
    {
        var ids = EpigeneticsAnalyzer.HorvathSkinBloodCoefficients.Keys.OrderBy(k => k, StringComparer.Ordinal).ToList();
        var samples = Enumerable.Range(0, 5).Select(j => Enumerable.Range(1, ids.Count)
            .Where(i => (i + j) % 4 != 0 && i % 11 != 0)
            .ToDictionary(i => ids[i - 1], i => ((i * 7919 + 13 + j * 4001) % 1000) / 1000.0)).ToList();

        var filled = AnnotationTools.HybridImputeClockMatrix(samples, "skin_blood").Samples;

        var first = new Dictionary<string, double>(filled[0]);
        Assert.That(AnnotationTools.EpigeneticAge(first, model: "skin_blood", missingCpGHandling: "Throw").Age,
            Is.EqualTo(36.473127672911).Within(1e-9));
        Assert.Throws<ArgumentException>(() => AnnotationTools.HybridImputeClockMatrix(samples, "custom"));
        Assert.Throws<ArgumentException>(() => AnnotationTools.HybridImputeClockMatrix(samples, "phenoage", ["a"]));
        // custom CpG list: 1 of 2 samples observed (< 0.8) -> reference mean everywhere.
        var custom = AnnotationTools.HybridImputeClockMatrix(
            [new() { ["A"] = 0.9 }, new()], "custom", ["A"], new() { ["A"] = 0.25 }).Samples;
        Assert.That(custom.Select(s => s["A"]), Is.EqualTo(new[] { 0.25, 0.25 }));
    }

    // Horvath 2013 anti.trafo: 21·e^0 − 1 = 20; 21·1 + 20 = 41; 21·e^-1 − 1.
    [Test]
    public void HorvathAntiTransform_PiecewiseValues()
    {
        Assert.That(AnnotationTools.HorvathAntiTransform(0).Age, Is.EqualTo(20.0).Within(1e-12));
        Assert.That(AnnotationTools.HorvathAntiTransform(1).Age, Is.EqualTo(41.0).Within(1e-12));
        Assert.That(AnnotationTools.HorvathAntiTransform(-1).Age, Is.EqualTo(21 * Math.Exp(-1) - 1).Within(1e-12));
        Assert.Throws<ArgumentException>(() => AnnotationTools.HorvathAntiTransform(double.NaN));
    }

    #endregion

    #region phenotypic_age / bmiq_calibrate

    // BioAge phenoage_calc.R orig = TRUE, executed in R (same four cases as the library test).
    [TestCase(42.0, 80.0, 5.0, 0.3, 30.0, 90.0, 13.0, 70.0, 6.5, 45.0, 39.969278367237123, 0.018934196045738205)]
    [TestCase(45.0, 70.0, 4.6, 0.2, 28.0, 88.0, 12.5, 60.0, 5.5, 30.0, 20.151246288788471, 0.0031963804581887079)]
    [TestCase(38.0, 110.0, 7.5, 3.0, 18.0, 98.0, 15.0, 120.0, 9.5, 70.0, 88.938949860236875, 0.79424698801902949)]
    [TestCase(48.0, 60.0, 4.2, 0.1, 35.0, 85.0, 11.9, 55.0, 5.0, 25.0, 7.4904463451329093, 0.0010217810689047147)]
    public void PhenotypicAge_MatchesBioAge(double albumin, double creat, double glucose, double crp, double lymph,
        double mcv, double rdw, double alp, double wbc, double age, double expectedAge, double expectedMortality)
    {
        var r = AnnotationTools.PhenotypicAge(age, albumin, creat, glucose, crp, lymph, mcv, rdw, alp, wbc);
        Assert.That(r.PhenotypicAge, Is.EqualTo(expectedAge).Within(1e-5));
        Assert.That(r.MortalityScore, Is.EqualTo(expectedMortality).Within(1e-12));
    }

    [Test]
    public void PhenotypicAge_InvalidInput_Throws() =>
        Assert.Throws<ArgumentOutOfRangeException>(() => AnnotationTools.PhenotypicAge(45, 42, 80, 5, 0.0, 30, 90, 13, 70, 6.5));

    // Unmodified NORMALIZATION.R BMIQcalibration in R on every 10th gold-standard probe (library test values).
    [Test]
    public void BmiqCalibrate_EqualsReference()
    {
        var gold = EpigeneticsAnalyzer.HorvathBmiqProbes.Select(p => EpigeneticsAnalyzer.HorvathBmiqGoldStandard[p]).ToArray();
        var sample = gold.Select((g, k) => Math.Min(Math.Max(0.06 + 0.86 * g + 0.08 * ((((k + 1) * 7919L) % 1009) / 1009.0 - 0.5), 0.005), 0.995))
            .Where((_, k) => k % 10 == 0).ToArray();

        var r = AnnotationTools.BmiqCalibrate(sample, gold.Where((_, k) => k % 10 == 0).ToArray());

        Assert.That(r.Beta, Has.Count.EqualTo(2137));
        Assert.That(r.Beta.Sum(), Is.EqualTo(559.67691322708856).Within(1e-6));
        Assert.That(r.Beta[0], Is.EqualTo(0.856058690762507624).Within(1e-9));
        Assert.That(r.GoldStandardFit.Weights, Has.Count.EqualTo(3));
        Assert.Throws<ArgumentException>(() => AnnotationTools.BmiqCalibrate([0.1, 0.9], [0.1]));
    }

    #endregion

    #region ChromHMM model layer

    private static int[][] OracleBins(string tag) => OracleRows("chromhmm_decode_oracle.tsv")
        .Single(r => r[0] == "bins" && r[1] == tag)[2].Split(',').Select(b => b.Select(c => c - '0').ToArray()).ToArray();

    [TestCase("15", "Roadmap15")]
    [TestCase("18", "Roadmap18")]
    public void SegmentChromatinStates_MatchesChromHmmSegmentsBed(string tag, string model)
    {
        var expected = OracleRows("chromhmm_decode_oracle.tsv").Where(r => r[0] == "seg" && r[1] == tag)
            .Select(r => (int.Parse(r[2], CultureInfo.InvariantCulture), int.Parse(r[3], CultureInfo.InvariantCulture),
                int.Parse(r[4], CultureInfo.InvariantCulture))).ToList();

        var result = AnnotationTools.SegmentChromatinStates(OracleBins(tag), model, chromosome: "c1", includePosteriors: true);

        Assert.That(result.Segments.Select(s => (s.Start, s.End, s.State)), Is.EqualTo(expected));
        Assert.That(result.Segments.All(s => s.Chromosome == "c1"), Is.True);
        Assert.That(result.Posteriors, Has.Length.EqualTo(OracleBins(tag).Length));
        Assert.That(result.Posteriors![0].Sum(), Is.EqualTo(1.0).Within(1e-12));
    }

    // numpy decode of the Roadmap model files (stationary prior): K27me3 -> ReprPC 0.5557 (18 states); no mark ->
    // Quies 0.7264289318774744 (15 states). Model text path: the written model decodes like the embedded one.
    [Test]
    public void PredictRoadmapChromatinState_MatchesNumpy_AndAcceptsModelText()
    {
        var k27 = AnnotationTools.PredictRoadmapChromatinState([0, 1, 0, 0, 0, 0]);
        Assert.That(k27.Marks, Is.EqualTo(new[] { "H3K27ac", "H3K27me3", "H3K36me3", "H3K4me1", "H3K4me3", "H3K9me3" }));
        Assert.That((k27.Mnemonic, k27.CollapsedState), Is.EqualTo(("ReprPC", "Repressed")));
        Assert.That(k27.Posterior, Is.EqualTo(0.5557).Within(5e-5));
        var quies = AnnotationTools.PredictRoadmapChromatinState([0, 0, 0, 0, 0], "Roadmap15");
        Assert.That((quies.Mnemonic, quies.CollapsedState), Is.EqualTo(("Quies", "LowSignal")));
        Assert.That(quies.Posterior, Is.EqualTo(0.7264289318774744).Within(1e-9));
        Assert.That(quies.Posteriors[quies.State - 1], Is.EqualTo(quies.Posterior));

        using var writer = new StringWriter();
        EpigeneticsAnalyzer.ChromHmmModel.Roadmap15CoreMarks.Write(writer);
        var fromText = AnnotationTools.PredictRoadmapChromatinState([0, 0, 0, 0, 0], modelText: writer.ToString());
        Assert.That((fromText.State, fromText.CollapsedState), Is.EqualTo((quies.State, (string?)null)));
        Assert.That(fromText.Posterior, Is.EqualTo(quies.Posterior).Within(1e-9));

        Assert.Throws<ArgumentException>(() => AnnotationTools.PredictRoadmapChromatinState([0, 1]));
        Assert.Throws<ArgumentException>(() => AnnotationTools.PredictRoadmapChromatinState([0, 0, 0, 0, 0], "Roadmap99"));
        Assert.Throws<ArgumentException>(() => AnnotationTools.PredictRoadmapChromatinState([0, 0, 0, 0, 0], "Roadmap15", prior: "x"));
    }

    // ChromHMM.jar BinarizeSignal: case "a" (defaults) and "b" (control, -w 3 -u 2).
    [Test]
    public void BinarizeReadCounts_MatchesChromHmmBinarizeSignal()
    {
        var rows = OracleRows("chromhmm_binarize_oracle.tsv").Where(r => r[0] is "a" or "b").ToList();
        Assert.That(rows, Is.Not.Empty);
        static int[] Ints(string s) => s.Split(',').Select(v => int.Parse(v, CultureInfo.InvariantCulture)).ToArray();
        foreach (var r in rows)
        {
            var calls = r[0] == "a"
                ? AnnotationTools.BinarizeReadCounts(Ints(r[3])).Calls
                : AnnotationTools.BinarizeReadCounts(Ints(r[3]), Ints(r[4]), pseudocountControl: 2, flankWidthControl: 3).Calls;
            Assert.That(string.Concat(calls), Is.EqualTo(r[5]), $"{r[0]}/{r[2]}");
        }
        Assert.Throws<ArgumentOutOfRangeException>(() => AnnotationTools.BinarizeReadCounts([1], poissonThreshold: 0));
    }

    [Test]
    public void ReorderChromatinModel_RelabelsSegments()
    {
        using var writer = new StringWriter();
        EpigeneticsAnalyzer.ChromHmmModel.Roadmap15CoreMarks.Write(writer);
        var order = Enumerable.Range(1, 15).Reverse().ToArray();

        var result = AnnotationTools.ReorderChromatinModel(writer.ToString(), order,
            segments: [new ChromatinSegmentDto("chr1", 0, 200, 1), new ChromatinSegmentDto("chr1", 200, 400, 15)]);

        Assert.That(result.Segments!.Select(s => s.State), Is.EqualTo(new[] { 15, 1 }));
        Assert.That(AnnotationTools.ReorderChromatinModel(writer.ToString(), order).Segments, Is.Null);
    }

    #endregion

    #region Imprinting, DMR annotation, Fisher, context, strand merge, control reads

    // scipy.stats.fisher_exact + BH (library test).
    [Test]
    public void PredictImprintedGenesFromAlleleCounts_MatchesScipy()
    {
        var r = AnnotationTools.PredictImprintedGenesFromAlleleCounts(
        [
            new("G1", 0, 10, 90, 10, 10, 90), new("G2", 0, 10, 60, 40, 50, 50), new("G3", 0, 10, 30, 70, 70, 30),
            new("G4", 0, 10, 5, 5, 1, 9), new("G5", 0, 10, 100, 0, 0, 100), new("G6", 0, 10, 45, 55, 50, 50)
        ]).Imprinted;

        Assert.That(r.Select(g => g.GeneId), Is.EqualTo(new[] { "G1", "G3", "G5" }));
        Assert.That(r.Select(g => g.ParentalOrigin), Is.EqualTo(new[] { "Maternal", "Paternal", "Maternal" }));
        Assert.That(r[0].PValue, Is.EqualTo(6.699175284224095e-33).Within(1e-41));
        Assert.That(r[0].QValue, Is.EqualTo(2.00975259e-32).Within(1e-39));
        Assert.Throws<ArgumentOutOfRangeException>(() => AnnotationTools.PredictImprintedGenesFromAlleleCounts([], 0));
    }

    [Test]
    public void AnnotateDmrs_LabelsOverlappingRegions()
    {
        var r = AnnotationTools.AnnotateDmrs(
            [new(100, 200, 0.5, 0.001, 4, "Hypermethylated", 0.002), new(5000, 5100, -0.5, 0.001, 4, "Hypomethylated")],
            [new("TP53", 150, 400)]).Regions;

        Assert.That(r.Select(x => x.Annotation), Is.EqualTo(new[] { "TP53", "Hypomethylated" }));
        Assert.That(r.Select(x => x.QValue), Is.EqualTo(new double?[] { 0.002, null }));
        Assert.Throws<ArgumentNullException>(() => AnnotationTools.AnnotateDmrs(null!, []));
    }

    // R fisher.test p; Wikipedia single-table probability 0.001346076 for [[1,9],[11,3]].
    [Test]
    public void FisherExactTest_MatchesRAndWikipedia()
    {
        var r = AnnotationTools.FisherExactTest(1, 9, 11, 3);
        Assert.That(r.TableProbability, Is.EqualTo(0.001346076).Within(1e-7));
        Assert.That(r.TwoSidedPValue, Is.EqualTo(0.0027594561852200836).Within(1e-12));
        Assert.Throws<ArgumentOutOfRangeException>(() => AnnotationTools.FisherExactTest(-1, 1, 1, 1));
    }

    // Bismark rules: ACG... top C@1 = CpG; its G@2 is the bottom-strand CpG cytosine; CAG = CHG; CAA = CHH.
    [TestCase("ACGT", 1, false, "CpG")]
    [TestCase("ACGT", 2, true, "CpG")]
    [TestCase("CAG", 0, false, "CHG")]
    [TestCase("CAA", 0, false, "CHH")]
    [TestCase("ACGT", 0, false, null)]
    public void GetMethylationContext_ClassifiesBothStrands(string sequence, int index, bool reverse, string? expected) =>
        Assert.That(AnnotationTools.GetMethylationContext(sequence, index, reverse).Context, Is.EqualTo(expected));

    [Test]
    public void GetMethylationContext_InvalidInput_Throws()
    {
        Assert.Throws<ArgumentException>(() => AnnotationTools.GetMethylationContext("", 0));
        Assert.Throws<ArgumentOutOfRangeException>(() => AnnotationTools.GetMethylationContext("ACG", 3));
    }

    // coverage2cytosine --merge_CpG arithmetic: top 3/4 + bottom 1/4 -> 4/8 at the top-strand C.
    [Test]
    public void MergeMethylationStrands_PoolsCounts_AndReturnsDiscordantPairs()
    {
        List<MethylationSiteDto> sites =
        [
            new(10, "CpG", "CG", 0.75, 4), new(11, "CpG", "CG", 0.25, 4, true)
        ];
        var merged = AnnotationTools.MergeMethylationStrands(sites);
        Assert.That(merged.Sites, Has.Count.EqualTo(1));
        Assert.That((merged.Sites[0].Position, merged.Sites[0].MethylationLevel, merged.Sites[0].Coverage), Is.EqualTo((10, 0.5, 8)));
        Assert.That(merged.DiscordantPairs, Is.Empty);

        var discordant = AnnotationTools.MergeMethylationStrands(sites, maxStrandDiscordance: 0.25);
        Assert.That(discordant.Sites, Is.Empty);
        Assert.That(discordant.DiscordantPairs, Has.Count.EqualTo(1));
    }

    // methylpy-style pooled count ratio: top read gives 1 of 2, bottom read 1 of 1 more -> 2/3 (library test).
    [Test]
    public void MethylationProfile_EstimatesRateFromControlReads()
    {
        var sites = new List<MethylationSiteDto> { new(10, "CpG", "CG", 1.0, 100), new(20, "CpG", "CG", 0.5, 2) };
        List<BisulfiteReadDto> control = [new("ATAGCTTA", 0), new("ACAGCTTA", 0, true)];

        var viaReads = AnnotationTools.MethylationProfile(sites, controlReference: "ACAGCTTA", controlReads: control);
        var viaRate = AnnotationTools.MethylationProfile(sites, nonConversionRate: 2.0 / 3.0);

        Assert.That(viaReads.CpGMethylation, Is.EqualTo(viaRate.CpGMethylation).Within(1e-15));
        Assert.That(viaReads.MethylatedCpGSites, Is.EqualTo(viaRate.MethylatedCpGSites));
        Assert.Throws<ArgumentException>(() => AnnotationTools.MethylationProfile(sites, controlReads: control));
        Assert.Throws<ArgumentException>(() => AnnotationTools.MethylationProfile(sites, 0.1, controlReference: "ACAGCTTA", controlReads: control));
        Assert.Throws<ArgumentException>(() => AnnotationTools.MethylationProfile(sites,
            controlReference: "ACAGCTTA", controlReads: control, controlContexts: ["x"]));
    }

    #endregion
}
