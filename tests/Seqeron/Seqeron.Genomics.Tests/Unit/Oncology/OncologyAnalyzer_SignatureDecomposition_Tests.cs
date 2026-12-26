using System.IO.Compression;
using System.Text.Json;
using static Seqeron.Genomics.Oncology.OncologyAnalyzer;

namespace Seqeron.Genomics.Tests.Unit.Oncology;

/// <summary>
/// ONCO-SIG-002: decomposition of de-novo signatures and penalised refit, against <c>spa_analyze()</c> of SigProfilerAssignment
/// 1.1.6 called as SigProfilerExtractor calls it (TestData/Oncology/sigprofiler_assignment_oracle.py).
/// </summary>
[TestFixture]
public class OncologyAnalyzer_SignatureDecomposition_Tests
{
    private static readonly Dictionary<string, IReadOnlyList<double>> Cosmic = LoadCosmic();
    private static readonly Dictionary<int, JsonElement> Cases = Load();

    private static IEnumerable<int> CaseNumbers => Cases.Keys;

    private static Stream Resource(string name)
        => typeof(OncologyAnalyzer_SignatureDecomposition_Tests).Assembly.GetManifestResourceStream("Seqeron.Genomics.Tests.TestData." + name)!;

    private static Dictionary<string, IReadOnlyList<double>> LoadCosmic()
    {
        using var reader = new StreamReader(Resource("Cosmic.COSMIC_v3.4_SBS_GRCh37.txt"));
        return ReadSignatureMatrix(reader.ReadToEnd().Split('\n', StringSplitOptions.RemoveEmptyEntries))
            .ToDictionary(c => c.Name, c => (IReadOnlyList<double>)c.Values.Values.ToArray());
    }

    private static Dictionary<int, JsonElement> Load()
    {
        using var reader = new StreamReader(
            new GZipStream(Resource("Oncology.sigprofiler_assignment_oracle.jsonl.gz"), CompressionMode.Decompress));
        var cases = new Dictionary<int, JsonElement>();
        while (reader.ReadLine() is { } line)
        {
            JsonElement c = JsonDocument.Parse(line).RootElement;
            cases.Add(c.GetProperty("case").GetInt32(), c);
        }

        return cases;
    }

    private sealed record Input(double[][] Counts, NamedSignature[] DeNovo, NamedSignature[] References, SignatureAssignmentOptions Options, bool Mouse);

    private static Input Read(JsonElement c)
    {
        JsonElement references = c.GetProperty("references"), o = c.GetProperty("options");
        double[][] samples = c.GetProperty("v").Deserialize<double[][]>()!;
        var options = new SignatureAssignmentOptions
        {
            AddPenalty = o.GetProperty("add").GetDouble(),
            RemovePenalty = o.GetProperty("remove").GetDouble(),
            InitialRemovePenalty = o.GetProperty("initial").GetDouble(),
            NovelSignatureThreshold = o.GetProperty("novel").GetDouble(),
            ExcludedSignatures = o.GetProperty("exclude").Deserialize<string[]>()!,
        };
        if (!o.GetProperty("background").GetBoolean())
        {
            options = options with { BackgroundSignatures = [] };
        }

        if (!o.GetProperty("connected").GetBoolean())
        {
            options = options with { ConnectedSignatures = [] };
        }

        return new Input(
            Enumerable.Range(0, 96).Select(channel => samples.Select(s => s[channel]).ToArray()).ToArray(),
            c.GetProperty("denovo").EnumerateObject()
                .Select(p => new NamedSignature(p.Name, p.Value.EnumerateArray().Select(x => x.GetInt32() / 1e5).ToArray())).ToArray(),
            references.ValueKind == JsonValueKind.Array
                ? references.EnumerateArray().Select(x => new NamedSignature(x.GetString()!, Cosmic[x.GetString()!])).ToArray()
                : references.EnumerateObject().Select(p => new NamedSignature(p.Name, Dense(p.Value))).ToArray(),
            options,
            o.GetProperty("genome").GetString() == "mm10");
    }

    private static double[] Dense(JsonElement sparse)
    {
        var weights = new double[96];
        foreach (JsonProperty weight in sparse.EnumerateObject())
        {
            weights[int.Parse(weight.Name, System.Globalization.CultureInfo.InvariantCulture)] = weight.Value.GetDouble();
        }

        return weights;
    }

    /// <summary>The names at the two positions that SigProfilerAssignment hinders for the mouse genomes.</summary>
    private static string[] Hindered(Input input, IEnumerable<string> names)
        => input.Mouse ? names.Where((_, i) => i is 1 or 16).ToArray() : [];

    private static SignatureDecompositionResult Decompose(Input input)
        => DecomposeSignatures(input.DeNovo, input.References, input.Options with
        {
            AddPenalty = 0.05,
            RemovePenalty = 0.01,
            HinderedSignatures = Hindered(input, input.References.Select(s => s.Name).Except(input.Options.ExcludedSignatures)),
        });

    // The exclusion is for the references; in two cases a de-novo signature has the name of an excluded one, and the program refits it.
    private static SignatureAssignment Assign(Input input, IReadOnlyList<NamedSignature> signatures, double initial)
        => AssignSignatures(input.Counts, signatures, input.Options with
        {
            InitialRemovePenalty = initial,
            ExcludedSignatures = [],
            HinderedSignatures = Hindered(input, signatures.Select(s => s.Name)),
        });

    private static double Number(JsonElement e) => e.ValueKind switch
    {
        JsonValueKind.Null => double.NaN,
        JsonValueKind.String => double.PositiveInfinity,
        _ => e.GetDouble(),
    };

    [TestCaseSource(nameof(CaseNumbers))]
    public void DecomposeSignatures_GivesTheMixturesOfSigProfilerAssignment(int number)
    {
        JsonElement c = Cases[number], expected = c.GetProperty("decomposition");
        Input input = Read(c);

        SignatureDecompositionResult result = Decompose(input);

        string[] novel = expected.GetProperty("novel").Deserialize<string[]>()!;
        string[] used = input.References.Select(s => s.Name).Except(input.Options.ExcludedSignatures).ToArray();
        Assert.Multiple(() =>
        {
            Assert.That(
                result.Signatures.Select(s => s.Name), Is.EqualTo(expected.GetProperty("global").Deserialize<string[]>()!.Concat(novel)), "list");
            Assert.That(result.Decompositions.Where(d => d.IsNovel).Select(d => d.Name), Is.EqualTo(novel), "novel signatures");
        });
        for (int i = 0; i < input.DeNovo.Length; i++)
        {
            SignatureDecomposition actual = result.Decompositions[i];
            JsonElement fit = c.GetProperty("compositions")[i], exposures = fit.GetProperty("exposures");
            Assert.Multiple(() =>
            {
                Assert.That(actual.Name, Is.EqualTo(input.DeNovo[i].Name));
                Assert.That(
                    actual.Contributions.Select(x => x.Name),
                    Is.EqualTo(exposures.EnumerateObject().Select(x => used[int.Parse(x.Name, System.Globalization.CultureInfo.InvariantCulture)])));
                Assert.That(
                    actual.Contributions.Select(x => x.Percentage), Is.EqualTo(expected.GetProperty("percent")[i].Deserialize<double[]>()));
                Assert.That(actual.RelativeL1Error, Is.EqualTo(fit.GetProperty("l1").GetDouble() * 100).Within(1e-9));
                Assert.That(actual.RelativeL2Error, Is.EqualTo(fit.GetProperty("l2").GetDouble() * 100).Within(1e-9));
                Assert.That(actual.CosineSimilarity, Is.EqualTo(fit.GetProperty("cosine").GetDouble()).Within(1e-12));
                Assert.That(actual.KullbackLeiblerDivergence, Is.EqualTo(Number(fit.GetProperty("kl"))));
                Assert.That(actual.Correlation, Is.EqualTo(Number(fit.GetProperty("r"))));
            });
        }
    }

    [TestCaseSource(nameof(CaseNumbers))]
    public void AssignSignatures_GivesTheActivitiesOfSigProfilerAssignment(int number)
    {
        JsonElement c = Cases[number];
        Input input = Read(c);
        SignatureAssignment[] refits =
        [
            Assign(input, input.DeNovo, 0.0),
            Assign(input, Decompose(input).Signatures, input.Options.InitialRemovePenalty),
        ];

        for (int refit = 0; refit < refits.Length; refit++)
        {
            SignatureAssignment actual = refits[refit];
            double[][] activities = c.GetProperty("exposures")[refit].Deserialize<double[][]>()!;
            for (int s = 0; s < activities.Length; s++)
            {
                SampleFit fit = actual.SampleFits[s];
                double[] measures =
                [
                    fit.TotalMutations, fit.CosineSimilarity, fit.L1Norm, fit.RelativeL1Norm, fit.L2Norm, fit.RelativeL2Norm,
                    fit.KullbackLeiblerDivergence, fit.Correlation,
                ];
                Assert.Multiple(() =>
                {
                    Assert.That(actual.Exposures.Select(row => row[s]), Is.EqualTo(activities[s]), $"refit {refit} sample {s}");
                    Assert.That(
                        measures, Is.EqualTo(c.GetProperty("fits")[refit][s].EnumerateArray().Select(Number)).Within(1e-9), $"fit {refit} sample {s}");
                });
            }
        }
    }

    // For the mouse the hindered positions differ from step to step.
    private static IEnumerable<int> HumanCaseNumbers
        => Cases.Where(c => c.Value.GetProperty("options").GetProperty("genome").GetString() == "GRCh37").Select(c => c.Key);

    [TestCaseSource(nameof(HumanCaseNumbers))]
    public void DecomposeAndAssignSignatures_IsTheChainOfTheThreeSteps(int number)
    {
        Input input = Read(Cases[number]);

        SignatureAttribution chain = DecomposeAndAssignSignatures(input.Counts, input.DeNovo, input.References, input.Options);

        SignatureDecompositionResult decomposition = Decompose(input);
        Assert.Multiple(() =>
        {
            Assert.That(chain.DeNovo.Exposures, Is.EqualTo(Assign(input, input.DeNovo, 0.0).Exposures));
            Assert.That(chain.Decomposition.Signatures, Is.EqualTo(decomposition.Signatures));
            Assert.That(
                chain.Decomposed.Exposures, Is.EqualTo(Assign(input, decomposition.Signatures, input.Options.InitialRemovePenalty).Exposures));
            Assert.That(chain.Decomposed.Signatures, Is.EqualTo(decomposition.Signatures));
        });
    }

    // Three channels and references that are single channels: the relative L2 error without one of them is its count over the norm.
    private static NamedSignature Channel(string name, int channel, int channels = 3)
        => new(name, Enumerable.Range(0, channels).Select(i => i == channel ? 1.0 : 0.0).ToArray());

    private static readonly SignatureAssignmentOptions NoRules = new() { BackgroundSignatures = [], ConnectedSignatures = [] };

    [Test]
    public void DecomposeSignatures_SmallContribution_IsNotWorthTheAddPenalty()
    {
        // 0.70 : 0.26 : 0.04. The error falls from 0.053 to 0 with C, that of B from 0.35 to 0.053.
        var signature = new NamedSignature("N", [0.70, 0.26, 0.04]);
        NamedSignature[] references = [Channel("A", 0), Channel("B", 1), Channel("C", 2)];

        SignatureDecomposition strict = DecomposeSignatures([signature], references, NoRules with { AddPenalty = 0.06 }).Decompositions[0];
        SignatureDecomposition mild = DecomposeSignatures([signature], references, NoRules).Decompositions[0];

        double error = 0.04 / Math.Sqrt((0.70 * 0.70) + (0.26 * 0.26) + (0.04 * 0.04)) * 100.0;
        Assert.Multiple(() =>
        {
            Assert.That(strict.Contributions.Select(x => x.Name), Is.EqualTo(new[] { "A", "B" }));
            Assert.That(strict.RelativeL2Error, Is.EqualTo(error).Within(1e-9));
            Assert.That(strict.Contributions[0].Percentage, Is.EqualTo(Math.Round(Math.Round(5000 * 70.0 / 96.0) / 50.0, 2)));
            Assert.That(
                mild.Contributions,
                Is.EqualTo(new SignatureContribution[] { new("A", 70.0), new("B", 26.0), new("C", 4.0) }));
        });
    }

    [Test]
    public void DecomposeSignatures_HinderedSignature_NeedsMoreEvidence()
    {
        var signature = new NamedSignature("N", [0.6, 0.4, 0.0]);
        NamedSignature[] references = [Channel("A", 0), new("AB", [0.6, 0.35, 0.05])];

        string[] Used(params string[] hindered) => DecomposeSignatures([signature], references, NoRules with { HinderedSignatures = hindered, HinderedSignaturePenalty = 100.0 })
            .Decompositions[0].Contributions.Select(x => x.Name).ToArray();

        Assert.Multiple(() =>
        {
            Assert.That(Used(), Does.Contain("AB"));
            Assert.That(Used("AB"), Is.EqualTo(new[] { "A" }));
        });
    }

    [Test]
    public void DecomposeSignatures_NoCommonChannel_IsNovelWithoutContributions()
    {
        // The reference divides by the sum of the weights, 0, and stops.
        var signature = new NamedSignature("SBS96A", [0.0, 0.5, 0.5]);

        SignatureDecompositionResult result = DecomposeSignatures([signature], [Channel("A", 0), Channel("SBS1", 0)]);

        Assert.Multiple(() =>
        {
            Assert.That(result.Decompositions[0].Contributions, Is.Empty);
            Assert.That(result.Decompositions[0].IsNovel, Is.True);
            Assert.That(result.Decompositions[0].CosineSimilarity, Is.Zero);
            Assert.That(result.Signatures.Select(s => s.Name), Is.EqualTo(new[] { "SBS1", "SBS96A" }), "background and novel signature");
        });
    }

    [Test]
    public void DecomposeSignatures_OnlyBackgroundReferences_GivesTheirFit()
    {
        // The reference has nothing to add and stops (UnboundLocalError).
        var signature = new NamedSignature("SBS96A", [0.25, 0.75, 0.0]);

        SignatureDecompositionResult result = DecomposeSignatures([signature], [Channel("SBS1", 0), Channel("SBS5", 1)]);

        Assert.Multiple(() =>
        {
            Assert.That(
                result.Decompositions[0].Contributions,
                Is.EqualTo(new SignatureContribution[] { new("SBS1", 25.0), new("SBS5", 75.0) }));
            Assert.That(result.Decompositions[0].RelativeL2Error, Is.Zero.Within(1e-9));
            Assert.That(result.Decompositions[0].IsNovel, Is.False);
        });
    }

    [Test]
    public void AssignSignatures_SampleWithoutMutationsOrOverlap_HasNoExposure()
    {
        SignatureAssignment result = AssignSignatures(
            [[0.0, 0.0, 7.0], [0.0, 0.0, 3.0], [0.0, 5.0, 0.0]], [Channel("A", 0), Channel("B", 1)], NoRules);

        Assert.Multiple(() =>
        {
            Assert.That(result.Exposures[0], Is.EqualTo(new[] { 0.0, 0.0, 7.0 }));
            Assert.That(result.Exposures[1], Is.EqualTo(new[] { 0.0, 0.0, 3.0 }));
        });
    }

    /// <summary>
    /// A signature with a negative weight that explains the sample only together with another one, whose exposure is rounded to 0. The remaining one alone has no overlap with the sample. Executed
    /// SigProfilerAssignment 1.1.6 (the steps of process_sample): exposures [0, 4090] with the relative L2 error 1 after the initial removal; add_remove_signatures then fails on NaN, and process_sample
    /// keeps these exposures, also when a third signature would fit.
    /// </summary>
    [TestCase(false)]
    [TestCase(true)]
    public void AssignSignatures_RoundingLeavesNoOverlap_KeepsTheRoundedExposures(bool withThird)
    {
        NamedSignature[] signatures = [new("A", [214452.0, 0.0]), new("B", [-0.5, 1.0]), new("C", [3.0, 0.9])];
        SignatureAssignment result = AssignSignatures([[3231.0], [859.0]], withThird ? signatures : signatures[..2], NoRules);

        Assert.That(result.Exposures.Select(row => row[0]), Is.EqualTo(withThird ? new[] { 0.0, 4090.0, 0.0 } : new[] { 0.0, 4090.0 }));
    }

    [Test]
    public void AssignSignatures_NovelSignatureNamedLikeABackgroundSignature_IsNoBackground()
    {
        // SBS1 is not among the references. As a background signature it would keep its 1 of 100 mutations.
        double[][] counts = [[99.0], [1.0], [0.0], [0.0]];
        NamedSignature[] deNovo = [Channel("X", 0, 4), Channel("SBS1", 1, 4), Channel("Y", 2, 4)];

        SignatureAttribution result = DecomposeAndAssignSignatures(counts, deNovo, [Channel("R", 3, 4)]);

        Assert.Multiple(() =>
        {
            Assert.That(result.DeNovo.Exposures, Is.EqualTo(new[] { new[] { 99.0 }, [1.0], [0.0] }), "the first refit goes by the names");
            Assert.That(result.Decomposed.Signatures, Is.EqualTo(deNovo));
            Assert.That(result.Decomposed.Exposures, Is.EqualTo(new[] { new[] { 100.0 }, [0.0], [0.0] }));
        });
    }

    // numpy: roundConserveSum of single_sample.py, executed
    [TestCase(new[] { 1.2, 2.5, 3.3 }, new[] { 1.0, 3.0, 3.0 })]
    [TestCase(new[] { 0.5, 0.5, 0.5, 0.5 }, new[] { 0.0, 0.0, 1.0, 1.0 })]
    [TestCase(new[] { 4.0, 0.0 }, new[] { 4.0, 0.0 })]
    public void RoundConservingSum_LargestGainsGiveOneBack(double[] values, double[] expected)
        => Assert.That(RoundConservingSum(values), Is.EqualTo(expected));

    [Test]
    public void NameDeNovoSignatures_CountsInLetters()
    {
        double[][] signatures = Enumerable.Repeat(new double[96], 702).ToArray();

        IReadOnlyList<NamedSignature> named = NameDeNovoSignatures(signatures);

        Assert.Multiple(() =>
        {
            Assert.That(
                new[] { 0, 25, 26, 51, 52, 701 }.Select(i => named[i].Name),
                Is.EqualTo(new[] { "SBS96A", "SBS96Z", "SBS96AA", "SBS96AZ", "SBS96BA", "SBS96ZZ" }));
            Assert.That(NameDeNovoSignatures([[1.0]], "X")[0].Name, Is.EqualTo("XA"));
            Assert.Throws<ArgumentException>(() => NameDeNovoSignatures([.. signatures, new double[96]]));
            Assert.Throws<ArgumentNullException>(() => NameDeNovoSignatures(null!));
            Assert.Throws<ArgumentNullException>(() => NameDeNovoSignatures([], null!));
            Assert.That(Assert.Throws<ArgumentException>(() => NameDeNovoSignatures([null!]))!.ParamName, Is.EqualTo("signatures"));
            Assert.That(Assert.Throws<ArgumentException>(() => NameDeNovoSignatures([new double[96], null!]))!.ParamName, Is.EqualTo("signatures"));
            Assert.That(Assert.Throws<ArgumentException>(() => NameDeNovoSignatures([[1.0], null!], "X"))!.ParamName, Is.EqualTo("signatures"));
        });
    }

    private static IEnumerable<TestCaseData> InvalidDecompositions()
    {
        NamedSignature[] good = [Channel("A", 0)], other = [Channel("N", 0)];
        yield return new TestCaseData(null, good, NoRules, typeof(ArgumentNullException)).SetArgDisplayNames("no de-novo list");
        yield return new TestCaseData(other, null, NoRules, typeof(ArgumentNullException)).SetArgDisplayNames("no references");
        yield return new TestCaseData(Array.Empty<NamedSignature>(), good, NoRules, typeof(ArgumentException)).SetArgDisplayNames("empty list");
        yield return new TestCaseData(good, good, NoRules, typeof(ArgumentException)).SetArgDisplayNames("name in both lists");
        yield return new TestCaseData(other, new[] { good[0], good[0] }, NoRules, typeof(ArgumentException)).SetArgDisplayNames("name twice");
        yield return new TestCaseData(new[] { new NamedSignature("N", [1.0, -0.5, 0.0]) }, good, NoRules, typeof(ArgumentException)).SetArgDisplayNames("negative");
        yield return new TestCaseData(new[] { new NamedSignature("N", [0.0, 0.0, 0.0]) }, good, NoRules, typeof(ArgumentException)).SetArgDisplayNames("empty signature");
        yield return new TestCaseData(new[] { new NamedSignature("N", [1e-4, 0.0, 0.0]) }, good, NoRules, typeof(ArgumentException)).SetArgDisplayNames("less than one mutation");
        yield return new TestCaseData(new[] { default(NamedSignature) }, good, NoRules, typeof(ArgumentException)).SetArgDisplayNames("no name");
        yield return new TestCaseData(other, new[] { new NamedSignature("A", [1.0, double.NaN, 0.0]) }, NoRules, typeof(ArgumentException)).SetArgDisplayNames("not finite");
        yield return new TestCaseData(other, new[] { Channel("A", 0, 4) }, NoRules, typeof(ArgumentException)).SetArgDisplayNames("other channels");
        yield return new TestCaseData(other, good, NoRules with { ExcludedSignatures = ["A"] }, typeof(ArgumentException)).SetArgDisplayNames("all excluded");
        yield return new TestCaseData(other, good, NoRules with { ConnectedSignatures = [null!] }, typeof(ArgumentException)).SetArgDisplayNames("null group");
        yield return new TestCaseData(other, good, NoRules with { AddPenalty = -0.1 }, typeof(ArgumentOutOfRangeException)).SetArgDisplayNames("add penalty");
        yield return new TestCaseData(other, good, NoRules with { RemovePenalty = double.NaN }, typeof(ArgumentOutOfRangeException)).SetArgDisplayNames("remove penalty");
        yield return new TestCaseData(other, good, NoRules with { InitialRemovePenalty = double.PositiveInfinity }, typeof(ArgumentOutOfRangeException)).SetArgDisplayNames("initial penalty");
        yield return new TestCaseData(other, good, NoRules with { HinderedSignaturePenalty = -1.0 }, typeof(ArgumentOutOfRangeException)).SetArgDisplayNames("hindered penalty");
        yield return new TestCaseData(other, good, NoRules with { NovelSignatureThreshold = 1.1 }, typeof(ArgumentOutOfRangeException)).SetArgDisplayNames("threshold");
    }

    [TestCaseSource(nameof(InvalidDecompositions))]
    public void DecomposeSignatures_InvalidInput_Throws(
        NamedSignature[]? deNovo, NamedSignature[]? references, SignatureAssignmentOptions options, Type exception)
        => Assert.Throws(exception, () => DecomposeSignatures(deNovo!, references!, options));

    [Test]
    public void AssignSignatures_InvalidInput_Throws()
    {
        NamedSignature[] signatures = [Channel("A", 0)];
        Assert.Multiple(() =>
        {
            Assert.Throws<ArgumentNullException>(() => AssignSignatures(null!, signatures));
            Assert.Throws<ArgumentNullException>(() => AssignSignatures([[1.0], [1.0], [1.0]], null!));
            Assert.Throws<ArgumentException>(() => AssignSignatures([[1.0], [1.0]], signatures));
            Assert.Throws<ArgumentException>(() => AssignSignatures([[1.0], [-1.0], [1.0]], signatures));
            Assert.Throws<ArgumentOutOfRangeException>(() => AssignSignatures([[1.0], [1.0], [1.0]], signatures, NoRules with { AddPenalty = -1.0 }));
        });
    }
}
