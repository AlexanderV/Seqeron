// EPIGEN-CHROM-001 — ChromHMM LearnModel (EM), OverlapEnrichment, NeighborhoodEnrichment, CompareModels, Reorder, MakeBrowserFiles
// Evidence: docs/Evidence/EPIGEN-CHROM-001-Evidence.md (B15 A9/A10, docs/Validation/review-2026-09/B15.md)
// Oracle: ChromHMM.jar v1.28 (Ernst & Kellis, unmodified, github.com/jernst98/ChromHMM) run on the files of
//         TestData/Epigenetics/ChromHmmLearn: 4 synthetic binarized files (cellA/cellB, chr1/chr2; 4 marks, 1% missing),
//         LearnModel -noimage -nobrowser -noenrich -nobed <options> in out <n> hg19; MakeSegmentation of jar_model_info;
//         OverlapEnrichment / NeighborhoodEnrichment -noimage; CompareModels -noimage; Reorder -noimage; MakeBrowserFiles.
//         jar_*.txt / jar_*.bed are the jar's files verbatim.

using System.Globalization;

namespace Seqeron.Genomics.Tests.Unit.Annotation;

using Analyzer = EpigeneticsAnalyzer;
using ChromHmmModel = EpigeneticsAnalyzer.ChromHmmModel;
using Init = EpigeneticsAnalyzer.ChromHmmInitialization;
using Options = EpigeneticsAnalyzer.ChromHmmLearnOptions;
using Ordering = EpigeneticsAnalyzer.ChromHmmStateOrdering;
using Segment = EpigeneticsAnalyzer.ChromosomeStateSegment;

[TestFixture]
public class EpigeneticsAnalyzer_ChromHmmLearn_Tests
{
    private static string Text(string name)
    {
        using var stream = typeof(EpigeneticsAnalyzer_ChromHmmLearn_Tests).Assembly.GetManifestResourceStream(
            "Seqeron.Genomics.Tests.TestData.Epigenetics.ChromHmmLearn." + name)!;
        using var reader = new StreamReader(stream);
        return reader.ReadToEnd().Replace("\r", "");
    }

    private static string[][] Rows(string name) =>
        Text(name).Split('\n', StringSplitOptions.RemoveEmptyEntries).Select(l => l.Split('\t')).ToArray();

    private static double D(string s) => double.Parse(s, CultureInfo.InvariantCulture);
    private static int I(string s) => int.Parse(s, CultureInfo.InvariantCulture);

    private static ChromHmmModel Model(string name)
    {
        using var reader = new StringReader(Text(name));
        return ChromHmmModel.Parse(reader);
    }

    // ChromHMM sorts the binary files by name before its seeded shuffle.
    private static readonly string[] Files = ["cellA_chr1", "cellA_chr2", "cellB_chr1", "cellB_chr2"];

    private static List<IReadOnlyList<IReadOnlyList<int>>> Data() => Files.Select(f =>
        (IReadOnlyList<IReadOnlyList<int>>)Rows(f + "_binary.txt").Skip(2)
            .Select(r => (IReadOnlyList<int>)r.Select(I).ToArray()).ToList()).ToList();

    private static string[] Marks() => Rows("cellA_chr1_binary.txt")[1];

    private static void AssertModel(ChromHmmModel actual, ChromHmmModel expected)
    {
        Assert.That(actual.StateCount, Is.EqualTo(expected.StateCount));
        Assert.That(actual.MarkNames, Is.EqualTo(expected.MarkNames));
        for (int i = 0; i < expected.StateCount; i++)
        {
            Assert.That(actual.GetInitialProbability(i), Is.EqualTo(expected.GetInitialProbability(i)).Within(1e-9), $"init {i}");
            for (int j = 0; j < expected.StateCount; j++)
                Assert.That(actual.GetTransitionProbability(i, j),
                    Is.EqualTo(expected.GetTransitionProbability(i, j)).Within(1e-9), $"transition {i},{j}");
            for (int m = 0; m < expected.MarkNames.Count; m++)
                Assert.That(actual.GetEmissionProbability(i, m),
                    Is.EqualTo(expected.GetEmissionProbability(i, m)).Within(1e-9), $"emission {i},{m}");
        }
    }

    #region LearnModel

    private static IEnumerable<TestCaseData> JarRuns()
    {
        var d = new Options();
        TestCaseData Case(string name, int states, Options o, double logLikelihood, int iterations, string marks) =>
            new TestCaseData(name, states, o, logLikelihood, iterations, marks).SetArgDisplayNames(name);

        const string emission = "H3K4me1,H3K4me3,H3K27me3,H3K36me3";
        // Log-likelihood and iteration count: header of each jar model file; mark order: header of its emissions table.
        yield return Case("info", 5, d, -3301.314075218736, 15, emission);
        yield return Case("batch", 5, d with { StandardEm = true }, -3301.3140179284323, 19, emission);
        yield return Case("random", 5, d with { Initialization = Init.Random, Seed = 7 }, -3522.332156301458, 200,
            "H3K27me3,H3K36me3,H3K4me1,H3K4me3");
        yield return Case("load", 5, d with { Initialization = Init.Load, InitialModel = Model("jar_model_info.txt") },
            -3301.0723558253926, 26, emission);
        yield return Case("pseudo", 6, d with { Pseudocounts = true, StateOrdering = Ordering.Transition },
            -3301.202117016624, 11, "H3K4me3,H3K4me1,H3K36me3,H3K27me3");
        yield return Case("nopl", 4,
            d with { Pseudocounts = true, NoPseudocountForLastMark = true, StandardEm = true, MaxIterations = 30 },
            -3535.2475037030185, 19, emission);
        yield return Case("many", 5, d with { ScaleEmissions = true, MaxIterations = 15 }, -3301.314075218695, 15, emission);
        yield return Case("sbeta", 5, d with { ScaleBeta = true, MaxIterations = 15, StateOrdering = Ordering.Fixed },
            -3301.314075218736, 15, emission);
        yield return Case("samp", 5,
            d with { StandardEm = true, SequencesPerIteration = 2, MaxIterations = 12, ConvergenceDifference = -1 },
            -1896.5458349734504, 12, "H3K4me1,H3K4me3,H3K36me3,H3K27me3");
        yield return Case("z", 7, d with { ZeroTransitionPower = 3, Initialization = Init.Random, Seed = 3, MaxIterations = 40 },
            -3560.2008996409345, 40, "H3K4me3,H3K4me1,H3K36me3,H3K27me3");
    }

    [TestCaseSource(nameof(JarRuns))]
    public void LearnChromHmmModel_ReproducesChromHmmJar(
        string name, int states, Options options, double logLikelihood, int iterations, string marks)
    {
        var result = Analyzer.LearnChromHmmModel(Data(), Marks(), states, options);

        AssertModel(result.Model, Model($"jar_model_{name}.txt"));
        Assert.Multiple(() =>
        {
            Assert.That(result.LogLikelihood, Is.EqualTo(logLikelihood).Within(1e-7));
            Assert.That(result.Iterations, Is.EqualTo(iterations));
            Assert.That(result.LogLikelihoodTrace, Has.Count.EqualTo(iterations));
            Assert.That(string.Join(",", result.MarkDisplayOrder.Select(i => Marks()[i])), Is.EqualTo(marks));
        });
    }

    [Test]
    public void LearnChromHmmModel_WriteParsesBackToTheSameModel()
    {
        var result = Analyzer.LearnChromHmmModel(Data(), Marks(), 5);
        var writer = new StringWriter();
        result.Model.Write(writer, 'E', result.LogLikelihood, result.Iterations);

        Assert.That(writer.ToString(), Does.StartWith("5\t4\tE\t-3301.31407521"));
        using var reader = new StringReader(writer.ToString());
        AssertModel(ChromHmmModel.Parse(reader), result.Model);
    }

    // The jar stops with "On this data the INFORMATION initialization strategy can only support 1 states" on such input.
    [Test]
    public void LearnChromHmmModel_InformationInitializationWithoutSplit_Throws()
    {
        var data = new List<IReadOnlyList<IReadOnlyList<int>>> { Enumerable.Repeat((IReadOnlyList<int>)new[] { 0 }, 10).ToList() };

        Assert.That(() => Analyzer.LearnChromHmmModel(data, ["m"], 2),
            NUnit.Framework.Throws.InvalidOperationException.With.Message.Contains("only support 1 states"));
    }

    [Test]
    public void LearnChromHmmModel_RejectsInvalidInput()
    {
        var data = Data();
        Assert.Multiple(() =>
        {
            Assert.That(() => Analyzer.LearnChromHmmModel([], Marks(), 2), NUnit.Framework.Throws.ArgumentException);
            Assert.That(() => Analyzer.LearnChromHmmModel(data, ["a"], 2), NUnit.Framework.Throws.ArgumentException);
            Assert.That(() => Analyzer.LearnChromHmmModel(data, Marks(), 0), NUnit.Framework.Throws.InstanceOf<ArgumentOutOfRangeException>());
            Assert.That(() => Analyzer.LearnChromHmmModel(data, Marks(), 2, new Options { Initialization = Init.Load }),
                NUnit.Framework.Throws.ArgumentException);
            Assert.That(() => Analyzer.LearnChromHmmModel(data, Marks(), 2, new Options { MaxIterations = 0 }),
                NUnit.Framework.Throws.InstanceOf<ArgumentOutOfRangeException>());
        });
    }

    #endregion

    #region Enrichment and model comparison

    private static List<Segment> Segments() => Rows("cellA_5_segments.bed")
        .Select(r => new Segment(r[0], I(r[1]), I(r[2]), I(r[3][1..]) - 1)).ToList();

    private static List<Analyzer.AnnotationSet> Annotations() => new[] { "genes.bed", "peaks.bed", "tiny.bed" }
        .Select(n => new Analyzer.AnnotationSet(n,
            Rows(n).Select(r => new Analyzer.AnnotationInterval(r[0], I(r[1]), I(r[2]), D(r[3]))).ToList()))
        .ToList();

    // The jar prints 5 decimals (10 for the "Base" row).
    private static void AssertRow(string[] row, IEnumerable<double> values, int skip)
    {
        var v = values.ToArray();
        Assert.That(v, Has.Length.EqualTo(row.Length - skip));
        for (int i = 0; i < v.Length; i++)
            Assert.That(v[i], Is.EqualTo(D(row[i + skip])).Within(5.1e-6), $"row {row[0]} column {i}");
    }

    [TestCase("def", false, false, false, true)]
    [TestCase("multi", false, true, false, true)]
    [TestCase("center", true, false, false, true)]
    [TestCase("centermulti", true, true, false, true)]
    [TestCase("signal", false, false, true, true)]
    [TestCase("binres", false, false, false, false)]
    public void OverlapEnrichment_MatchesChromHmmJar(string name, bool center, bool multi, bool signal, bool baseResolution)
    {
        var r = Analyzer.OverlapEnrichment(Segments(), Annotations(), new Analyzer.ChromHmmOverlapOptions
        {
            Center = center, MultiCount = multi, UseSignal = signal, BaseResolution = baseResolution
        });

        var table = Rows($"jar_overlap_{name}.txt");
        Assert.That(r.Categories, Is.EqualTo(table[0].Skip(2)));
        Assert.That(r.StateIndices, Has.Count.EqualTo(table.Length - 2));
        for (int i = 0; i < r.StateIndices.Count; i++)
        {
            Assert.That(r.StateIndices[i] + 1, Is.EqualTo(I(table[i + 1][0])));
            AssertRow(table[i + 1], new[] { r.GenomePercent[i] }.Concat(r.FoldEnrichment[i]), 1);
        }

        AssertRow(table[^1], r.CategoryGenomePercent, 2);
        if (!center)
        {
            Assert.That(r.NegativeLog10PValue, Is.Null);
            return;
        }

        var p = Rows($"jar_overlap_{name}_log10pvals.txt");
        for (int i = 0; i < r.StateIndices.Count; i++)
            AssertRow(p[i + 1], r.NegativeLog10PValue![i], 2);
    }

    private static List<Analyzer.AnchorPosition> Anchors() => Rows("anchors.txt")
        .Select(r => new Analyzer.AnchorPosition(r[0], I(r[1]), r[2][0], D(r[3]))).ToList();

    [TestCase("def", 10, 10, 200, true, false, 0)]
    [TestCase("nostrand", 3, 2, 200, false, false, 0)]
    [TestCase("signal", 4, 4, 400, true, true, 1)]
    public void NeighborhoodEnrichment_MatchesChromHmmJar(
        string name, int left, int right, int spacing, bool strand, bool signal, int offset)
    {
        var r = Analyzer.NeighborhoodEnrichment(Segments(), Anchors(), 200, left, right, spacing, strand, signal, offset);

        var table = Rows($"jar_neighborhood_{name}.txt");
        Assert.That(r.Offsets, Is.EqualTo(table[0].Skip(1).Select(I)));
        Assert.That(r.StateIndices, Has.Count.EqualTo(table.Length - 1));
        for (int i = 0; i < r.StateIndices.Count; i++)
            AssertRow(table[i + 1], r.FoldEnrichment[i], 1);
    }

    [Test]
    public void CompareModels_MatchesChromHmmJar()
    {
        // jar columns are sorted by state count: emissions_d (nopl, 4), _a (info, 5), _b (random, 5), _c (z, 7).
        var r = Analyzer.CompareModels(Model("jar_model_pseudo.txt"),
        [
            Model("jar_model_nopl.txt"), Model("jar_model_info.txt"),
            Model("jar_model_random.txt"), Model("jar_model_z.txt")
        ]);

        var table = Rows("jar_compare.txt");
        Assert.That(r, Has.Length.EqualTo(6));
        for (int s = 0; s < r.Length; s++)
            AssertRow(table[s + 1], r[s], 1);
    }

    [Test]
    public void EnrichmentUtilities_RejectUnusableInput()
    {
        var other = new Analyzer.AnnotationSet("other", [new("chrUn", 0, 100)]);
        Assert.Multiple(() =>
        {
            Assert.That(() => Analyzer.OverlapEnrichment(Segments(), [other]), NUnit.Framework.Throws.ArgumentException);
            Assert.That(() => Analyzer.OverlapEnrichment([new("chr1", 100, 300, 0)], Annotations()), NUnit.Framework.Throws.ArgumentException);
            Assert.That(() => Analyzer.NeighborhoodEnrichment(Segments(), [new("chrUn", 5)]), NUnit.Framework.Throws.ArgumentException);
            Assert.That(() => Analyzer.NeighborhoodEnrichment(Segments(), [new("chr1", 5, '.')]), NUnit.Framework.Throws.ArgumentException);
            Assert.That(() => Analyzer.CompareModels(Model("jar_model_info.txt"), [ChromHmmModel.Roadmap15CoreMarks]),
                NUnit.Framework.Throws.ArgumentException);
        });
    }

    #endregion

    #region Reorder and browser files

    [Test]
    public void ReorderStates_UserOrder_MatchesChromHmmJar()
    {
        // Reorder -o order.txt with "old new" lines 1>3, 2>1, 3>2, 4>5, 5>4, i.e. new position -> old state:
        var reordered = Model("jar_model_info.txt").ReorderStates([1, 2, 0, 4, 3]);

        AssertModel(reordered, Model("jar_reorder_user_model.txt"));
    }

    [Test]
    public void ReorderSegments_UserOrder_MatchesChromHmmJar()
    {
        var expected = Rows("jar_reorder_user_segments.bed")
            .Select(r => new Segment(r[0], I(r[1]), I(r[2]), I(r[3][1..]) - 1));

        Assert.Multiple(() =>
        {
            Assert.That(Analyzer.ReorderSegments(Segments(), [1, 2, 0, 4, 3]), Is.EqualTo(expected));
            Assert.That(() => Analyzer.ReorderSegments(Segments(), [0, 0, 1, 2, 3]), NUnit.Framework.Throws.ArgumentException);
            Assert.That(() => Analyzer.ReorderSegments(Segments(), [0, 1]), NUnit.Framework.Throws.ArgumentException);
        });
    }

    [Test]
    public void ReorderStates_TransitionOrdering_MatchesChromHmmJar()
    {
        var model = Model("jar_model_random.txt");

        AssertModel(model.ReorderStates(model.ComputeStateOrder(Ordering.Transition)), Model("jar_reorder_transition_model.txt"));
    }

    [Test]
    public void BrowserBed_DefaultColors_MatchesMakeBrowserFiles()
    {
        Assert.Multiple(() =>
        {
            Assert.That(Analyzer.ToBrowserDenseBed(Segments(), "mySeg"), Is.EqualTo(Text("jar_dense.bed")));
            Assert.That(Analyzer.ToBrowserExpandedBed(Segments(), "mySeg"), Is.EqualTo(Text("jar_expanded.bed")));
            // MakeBrowserFiles -n 18
            Assert.That(Analyzer.ToBrowserDenseBed(Segments(), "s", Analyzer.DefaultChromHmmStateColors(18)),
                Is.EqualTo(Text("jar_dense_18colors.bed")));
        });
    }

    [Test]
    public void BrowserBed_ColorAndLabelFiles_MatchesMakeBrowserFiles()
    {
        // MakeBrowserFiles -c col.tab -m lab.tab -nobrowserheader (labels for E1 and E3 only).
        string bed = Analyzer.ToBrowserDenseBed(Segments(), "mySeg",
            ["255,0,0", "255,69,0", "50,205,50", "0,128,0", "0,100,0"], ["TssA", "", "TxFlnk"], includeHeader: false);

        Assert.That(bed, Is.EqualTo(Text("jar_dense_labelled.bed")));
    }

    // https://egg2.wustl.edu/roadmap/data/byFileType/chromhmmSegmentations/ChmmModels/*/jointModel/final/colormap_*.tab
    [Test]
    public void RoadmapStateColors_MatchPublishedColormaps()
    {
        Assert.Multiple(() =>
        {
            Assert.That(Analyzer.Roadmap15StateColors, Has.Count.EqualTo(15));
            Assert.That(Analyzer.Roadmap15StateColors[2], Is.EqualTo("50,205,50"));
            Assert.That(Analyzer.Roadmap15StateColors[10], Is.EqualTo("233,150,122"));
            Assert.That(Analyzer.Roadmap18StateColors, Has.Count.EqualTo(18));
            Assert.That(Analyzer.Roadmap18StateColors[8], Is.EqualTo("255,195,77"));
            Assert.That(Analyzer.Roadmap18StateColors[17], Is.EqualTo("255,255,255"));
        });
    }

    #endregion
}
