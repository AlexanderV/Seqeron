using System.IO.Compression;
using System.Text.Json;
using static Seqeron.Genomics.Oncology.OncologyAnalyzer;

namespace Seqeron.Genomics.Tests.Unit.Oncology;

/// <summary>
/// ONCO-SIG-001 to -003: signatures with other channels than SBS-96, the fit to reference signatures (<c>cosmic_fit</c>), the exclusion
/// of signature subgroups and the probabilities per channel and per mutation, against <c>spa_analyze()</c> of SigProfilerAssignment
/// 1.1.6 (TestData/Oncology/sigprofiler_assignment_oracle.py, cases from 10000 on). Everything goes through the overloads with labels.
/// </summary>
[TestFixture]
public class OncologyAnalyzer_SignatureClasses_Tests
{
    private const int Subgroups = -1;
    private const int ChannelLists = -2;
    private static readonly Dictionary<int, JsonElement> Lines = Load();

    private static IEnumerable<int> CaseNumbers => Lines.Keys.Where(number => number >= 0);

    private static Dictionary<int, JsonElement> Load()
    {
        using Stream stream = typeof(OncologyAnalyzer_SignatureClasses_Tests).Assembly.GetManifestResourceStream(
            "Seqeron.Genomics.Tests.TestData.Oncology.sigprofiler_assignment_classes_oracle.jsonl.gz")!;
        using var reader = new StreamReader(new GZipStream(stream, CompressionMode.Decompress));
        var lines = new Dictionary<int, JsonElement>();
        while (reader.ReadLine() is { } line)
        {
            JsonElement c = JsonDocument.Parse(line).RootElement;
            lines.Add(c.GetProperty("case").GetInt32(), c);
        }

        return lines;
    }

    private static string[] Channels(string context)
        => Lines[ChannelLists].GetProperty("channels").GetProperty(context).Deserialize<string[]>()!;

    private sealed record Input(
        string Context,
        IReadOnlyDictionary<string, double>[] Catalogs,
        LabelledSignatureColumn[] DeNovo,
        LabelledSignatureColumn[] References,
        SignatureAssignmentOptions Options,
        ILookup<string, ClassifiedSbsVariant> Variants);

    private static Input Read(JsonElement c)
    {
        string context = c.GetProperty("context").GetString()!;
        JsonElement o = c.GetProperty("options");
        bool collapse = o.GetProperty("collapse").GetBoolean();
        string referenceContext = (c.GetProperty("case").GetInt32() % 10) is 5 or 8 ? "SBS96" : context;
        var options = new SignatureAssignmentOptions
        {
            AddPenalty = o.GetProperty("add").GetDouble(),
            RemovePenalty = o.GetProperty("remove").GetDouble(),
            InitialRemovePenalty = o.GetProperty("initial").GetDouble(),
            NovelSignatureThreshold = o.GetProperty("novel").GetDouble(),
            CollapseToSbs96 = collapse,
            ExcludedSignatures = o.GetProperty("exclude").ValueKind == JsonValueKind.Null
                ? []
                : [.. o.GetProperty("exclude").Deserialize<string[]>()!.SelectMany(group => SignatureSubgroups[group])],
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
            context,
            [.. Columns(c.GetProperty("v"), context).Select(sample => sample.Values)],
            Columns(c.GetProperty("denovo"), context),
            Columns(c.GetProperty("references"), referenceContext),
            options,
            c.GetProperty("variants").EnumerateArray().ToLookup(
                v => v[0].GetString()!,
                v => new ClassifiedSbsVariant(v[1].GetString()!, v[2].GetInt32(), 'C', 'A', v[3].GetString()![2..])));
    }

    // The labels in reverse order: the overloads align the channels by their labels.
    private static LabelledSignatureColumn[] Columns(JsonElement sparse, string context)
    {
        string[] channels = Channels(context);
        return sparse.EnumerateObject().Select(column =>
        {
            Dictionary<string, double> values = channels.Reverse().ToDictionary(label => label, _ => 0.0, StringComparer.Ordinal);
            foreach (JsonProperty value in column.Value.EnumerateObject())
            {
                values[channels[int.Parse(value.Name, System.Globalization.CultureInfo.InvariantCulture)]] = value.Value.GetDouble();
            }

            return new LabelledSignatureColumn(column.Name, values);
        }).ToArray();
    }

    private static double Number(JsonElement e) => e.ValueKind switch
    {
        JsonValueKind.Null => double.NaN,
        JsonValueKind.String => double.PositiveInfinity,
        _ => e.GetDouble(),
    };

    private static double[] Numbers(JsonElement row) => row.EnumerateArray().Select(Number).ToArray();

    /// <summary>Signatures, activities, fits and probabilities of one refit.</summary>
    private static void AssertRefit(SignatureAssignment actual, JsonElement step, int refit, string context)
    {
        Assert.That(actual.Signatures.Select(s => s.Name), Is.EqualTo(step.GetProperty("signatures")[refit].Deserialize<string[]>()), "signatures");
        string[] channels = Channels(actual.Channels.Count == Sbs96ChannelCount ? "SBS96" : context);
        int[] position = channels.Select(label => actual.Channels.ToList().IndexOf(label)).ToArray();
        Assert.That(position, Has.None.EqualTo(-1).And.Length.EqualTo(actual.Channels.Count), "channels");
        JsonElement activities = step.GetProperty("exposures")[refit];
        for (int s = 0; s < activities.GetArrayLength(); s++)
        {
            SampleFit fit = actual.SampleFits[s];
            double[] measures =
            [
                fit.TotalMutations, fit.CosineSimilarity, fit.L1Norm, fit.RelativeL1Norm, fit.L2Norm, fit.RelativeL2Norm,
                fit.KullbackLeiblerDivergence, fit.Correlation,
            ];
            IReadOnlyList<IReadOnlyList<double>> probabilities = actual.GetMutationTypeProbabilities(s);
            Assert.That(actual.Exposures.Select(row => row[s]), Is.EqualTo(activities[s].Deserialize<double[]>()), $"refit {refit} sample {s}");
            Assert.That(measures, Is.EqualTo(Numbers(step.GetProperty("fits")[refit][s])).Within(1e-9), $"fit {refit} sample {s}");
            Assert.That(
                position.SelectMany(p => probabilities[p]),
                Is.EqualTo(step.GetProperty("probabilities")[refit][s].EnumerateArray().SelectMany(Numbers)).Within(1e-12), $"probabilities {refit} sample {s}");
        }
    }

    /// <summary>The rows of all samples. The program sorts them by contig, as number or as text, and position; the library keeps the input order.</summary>
    private static void AssertMutations(SignatureAssignment actual, JsonElement expected, Input input)
    {
        var rows = new List<(string Sample, string Contig, int Position, double[] Probabilities)>();
        for (int s = 0; s < input.Catalogs.Length; s++)
        {
            string sample = $"S{s}";
            ClassifiedSbsVariant[] variants = [.. input.Variants[sample]];
            IReadOnlyList<VariantSignatureProbabilities> joined = actual.GetMutationProbabilities(s, variants);
            Assert.That(joined.Select(x => x.Variant), Is.EqualTo(variants), "input order");
            rows.AddRange(joined.Select(x => (sample, x.Variant.Contig, x.Variant.Position, x.Probabilities.ToArray())));
        }

        rows = Sort(rows);
        List<(string Sample, string Contig, int Position, double[] Probabilities)> written = Sort(expected.EnumerateArray().Select(
            x => (x[0].GetString()!, x[1].GetString()!, x[2].GetInt32(), x.EnumerateArray().Skip(3).Select(Number).ToArray())));
        Assert.That(rows.Select(x => (x.Sample, x.Contig, x.Position)), Is.EqualTo(written.Select(x => (x.Sample, x.Contig, x.Position))));
        Assert.That(rows.SelectMany(x => x.Probabilities), Is.EqualTo(written.SelectMany(x => x.Probabilities)).Within(1e-12), "probabilities per mutation");

        static List<(string Sample, string Contig, int Position, double[] Probabilities)> Sort(
            IEnumerable<(string Sample, string Contig, int Position, double[] Probabilities)> rows)
            => [.. rows.OrderBy(x => x.Sample, StringComparer.Ordinal).ThenBy(x => x.Contig, StringComparer.Ordinal).ThenBy(x => x.Position)
                .ThenBy(x => string.Join(' ', x.Probabilities.Select(p => p.ToString("F9", System.Globalization.CultureInfo.InvariantCulture))), StringComparer.Ordinal)];
    }

    [TestCaseSource(nameof(CaseNumbers))]
    public void DecomposeAndAssignSignatures_AllClasses_GivesTheResultOfSigProfilerAssignment(int number)
    {
        Input input = Read(Lines[number]);
        JsonElement expected = Lines[number].GetProperty("extracted"), mixtures = expected.GetProperty("decomposition");
        string[] novel = mixtures.GetProperty("novel").Deserialize<string[]>()!;
        string[] used = input.References.Select(s => s.Name).Except(input.Options.ExcludedSignatures).ToArray();

        SignatureAttribution actual = DecomposeAndAssignSignatures(input.Catalogs, input.DeNovo, input.References, input.Options);

        Assert.That(actual.Decomposition.Decompositions.Where(d => d.IsNovel).Select(d => d.Name), Is.EqualTo(novel), "novel signatures");
        for (int i = 0; i < input.DeNovo.Length; i++)
        {
            SignatureDecomposition row = actual.Decomposition.Decompositions[i];
            JsonElement fit = expected.GetProperty("compositions")[i];
            Assert.That(
                row.Contributions.Select(x => x.Name),
                Is.EqualTo(fit.GetProperty("exposures").EnumerateObject().Select(x => used[int.Parse(x.Name, System.Globalization.CultureInfo.InvariantCulture)])), row.Name);
            Assert.That(row.Contributions.Select(x => x.Percentage), Is.EqualTo(mixtures.GetProperty("percent")[i].Deserialize<double[]>()), row.Name);
            Assert.That(
                new[] { row.RelativeL1Error / 100, row.RelativeL2Error / 100, row.CosineSimilarity, row.KullbackLeiblerDivergence, row.Correlation },
                Is.EqualTo(new[] { "l1", "l2", "cosine", "kl", "r" }.Select(key => Number(fit.GetProperty(key)))).Within(1e-11), row.Name);
        }

        AssertRefit(actual.DeNovo, expected, 0, input.Context);
        AssertRefit(actual.Decomposed, expected, 1, input.Context);
        if (input.Variants.Count > 0)
        {
            // The program writes a row per mutation only for the refits with 96 channels.
            SignatureAssignment[] refits = [.. new[] { actual.DeNovo, actual.Decomposed }.Where(refit => refit.Channels.Count == Sbs96ChannelCount)];
            JsonElement files = expected.GetProperty("mutations");
            Assert.That(files.GetArrayLength(), Is.EqualTo(refits.Length));
            for (int i = 0; i < refits.Length; i++)
            {
                AssertMutations(refits[i], files[i], input);
            }
        }
    }

    [TestCaseSource(nameof(CaseNumbers))]
    public void AssignSignatures_ToTheReferences_IsCosmicFit(int number)
    {
        Input input = Read(Lines[number]);
        JsonElement expected = Lines[number].GetProperty("cosmic");

        SignatureAssignment actual = AssignSignatures(input.Catalogs, input.References, input.Options);

        AssertRefit(actual, expected, 0, input.Context);
        if (input.Variants.Count > 0 && actual.Channels.Count == Sbs96ChannelCount)
        {
            AssertMutations(actual, expected.GetProperty("mutations")[0], input);
        }
    }

    [TestCaseSource(nameof(CaseNumbers))]
    public void DecomposeSignatures_WithLabels_IsTheMiddleStepOfTheChain(int number)
    {
        Input input = Read(Lines[number]);
        SignatureAttribution chain = DecomposeAndAssignSignatures(input.Catalogs, input.DeNovo, input.References, input.Options);

        SignatureDecompositionResult actual = DecomposeSignatures(
            input.DeNovo, input.References, input.Options with { AddPenalty = 0.05, RemovePenalty = 0.01 });

        Assert.Multiple(() =>
        {
            Assert.That(actual.Decompositions.SelectMany(d => d.Contributions), Is.EqualTo(chain.Decomposition.Decompositions.SelectMany(d => d.Contributions)));
            Assert.That(actual.Channels, Is.EqualTo(chain.Decomposed.Channels));
            Assert.That(chain.Decomposition.Channels, Is.EqualTo(chain.Decomposed.Channels));
            Assert.That(actual.GetLabelledSignatures().Select(s => s.Name), Is.EqualTo(chain.Decomposed.Signatures.Select(s => s.Name)));
            Assert.That(
                actual.GetLabelledSignatures().SelectMany(s => ToChannelVector(s.Values, actual.Channels)),
                Is.EqualTo(chain.Decomposed.Signatures.SelectMany(s => s.Weights)));
        });
    }

    // The defaults of the options have to give what the program does by default: a case per class without other options.
    [Test]
    public void Oracle_CoversTheClassesAndOptions()
    {
        JsonElement[] cases = [.. CaseNumbers.Select(number => Lines[number])];
        int Count(Func<JsonElement, bool> predicate) => cases.Count(predicate);
        Assert.Multiple(() =>
        {
            foreach ((string context, int kinds) in new[] { ("SBS96", 1), ("DBS78", 1), ("ID83", 1), ("CNV48", 1), ("SV32", 1), ("SBS1536", 3), ("SBS288", 2) })
            {
                Assert.That(
                    cases.Where(c => c.GetProperty("context").GetString() == context).Select(c => c.GetProperty("case").GetInt32() % 10).Distinct().Count(),
                    Is.EqualTo(kinds), context);
            }

            Assert.That(Count(c => c.GetProperty("variants").GetArrayLength() > 0), Is.GreaterThanOrEqualTo(3), "cases with mutations");
            Assert.That(Count(c => c.GetProperty("options").GetProperty("exclude").ValueKind == JsonValueKind.Array), Is.GreaterThanOrEqualTo(3), "exclusions");
        });
    }

    [Test]
    public void SignatureSubgroups_AreThoseThatSigProfilerAssignmentLeavesOut()
    {
        JsonElement expected = Lines[Subgroups].GetProperty("subgroups");

        Assert.That(SignatureSubgroups.Keys, Is.EquivalentTo(expected.EnumerateObject().Select(group => group.Name)));
        foreach (JsonProperty group in expected.EnumerateObject())
        {
            Assert.That(SignatureSubgroups[group.Name], Is.EquivalentTo(group.Value.Deserialize<string[]>()!), group.Name);
        }
    }

    [Test]
    public void EnumerateSbs1536Channels_IsTheOrderOfTheMatrixFiles()
    {
        Assert.Multiple(() =>
        {
            Assert.That(EnumerateSbs1536Channels(), Is.EqualTo(Channels("SBS1536")));
            Assert.That(EnumerateSbs96ChannelsInFileOrder(), Is.EqualTo(Channels("SBS96")));
        });
    }

    // sigProfilerExtractor() 1.6.1 executed with matrices of these sizes: the names it gives to the first signature
    [TestCase(96, "SBS96A")]
    [TestCase(288, "SBS288A")]
    [TestCase(384, "SBS384A")]
    [TestCase(1536, "SBS1536A")]
    [TestCase(78, "DBS78A")]
    [TestCase(83, "ID83A")]
    [TestCase(48, "CNV48A")]
    [TestCase(32, "SV32A")]
    [TestCase(5, "CH5A")]
    [TestCase(100, "CH100A")]
    [TestCase(4608, "SBS4608A")] // read in the source, not executed
    public void DeNovoNames_GoByTheNumberOfChannels(int channels, string name)
    {
        IReadOnlyDictionary<string, int>[] catalogs =
            [.. Enumerable.Range(1, 2).Select(s => Enumerable.Range(0, channels).ToDictionary(c => $"c{c:D4}", c => (c * s % 7) + 1))];

        Assert.Multiple(() =>
        {
            Assert.That(NameDeNovoSignatures([new double[channels]])[0].Name, Is.EqualTo(name));
            Assert.That(ExtractSignatures(catalogs, 1, maxIterations: 1).GetLabelledSignatures().Single().Name, Is.EqualTo(name));
            Assert.That(NameDeNovoSignatures([]), Is.Empty);
        });
    }

    private static NamedSignature Channel(string name, int channel)
        => new(name, Enumerable.Range(0, 3).Select(i => i == channel ? 1.0 : 0.0).ToArray());

    [Test]
    public void AssignSignatures_ExcludedSignature_GetsNoMutations()
    {
        double[][] counts = [[60.0], [40.0], [0.0]];
        NamedSignature[] signatures = [Channel("SBS4", 0), Channel("SBS27", 1), Channel("SBS3", 2)];
        var options = new SignatureAssignmentOptions { ExcludedSignatures = SignatureSubgroups["Artifact_signatures"] };

        SignatureAssignment actual = AssignSignatures(counts, signatures, options);

        Assert.Multiple(() =>
        {
            Assert.That(actual.Signatures, Is.EqualTo(new[] { signatures[0], signatures[2] }));
            Assert.That(actual.Exposures, Is.EqualTo(new[] { new[] { 100.0 }, [0.0] }));
            Assert.That(AssignSignatures(counts, signatures).Exposures, Is.EqualTo(new[] { new[] { 60.0 }, [40.0], [0.0] }));
            Assert.Throws<ArgumentException>(() => AssignSignatures(counts, [signatures[1]], options));
        });
    }

    [Test]
    public void DecomposeAndAssignSignatures_ExclusionIsForTheReferencesOnly()
    {
        // A de-novo signature that has the name of an excluded one is refitted and stays, as it is novel.
        var options = new SignatureAssignmentOptions { ExcludedSignatures = ["SBS27", "SBS4"] };

        SignatureAttribution actual = DecomposeAndAssignSignatures(
            [[60.0], [40.0], [0.0]], [Channel("SBS27", 0), Channel("N", 1)], [Channel("SBS4", 0), Channel("SBS3", 1)], options);

        Assert.Multiple(() =>
        {
            Assert.That(actual.DeNovo.Exposures, Is.EqualTo(new[] { new[] { 60.0 }, [40.0] }));
            Assert.That(actual.Decomposed.Signatures.Select(s => s.Name), Is.EqualTo(new[] { "SBS3", "SBS27" }));
            Assert.That(actual.Decomposed.Exposures, Is.EqualTo(new[] { new[] { 40.0 }, [60.0] }));
        });
    }

    [Test]
    public void GetMutationTypeProbabilities_IsTheShareOfTheReconstruction()
    {
        // 10 and 30 mutations: channel 0 has 10*0.5 of A and 30*0.1 of B, channel 1 10*0.5 and 30*0.9, channel 2 nothing.
        var assignment = new SignatureAssignment(
            [new("A", [0.5, 0.5, 0.0]), new("B", [0.1, 0.9, 0.0])], [[10.0, 1.0], [30.0, 0.0]], [default, default]);

        IReadOnlyList<IReadOnlyList<double>> actual = assignment.GetMutationTypeProbabilities(0);

        Assert.Multiple(() =>
        {
            Assert.That(actual[0], Is.EqualTo(new[] { 5.0 / 8.0, 3.0 / 8.0 }).Within(1e-15));
            Assert.That(actual[1], Is.EqualTo(new[] { 5.0 / 32.0, 27.0 / 32.0 }).Within(1e-15));
            Assert.That(actual[2], Is.EqualTo(new[] { double.NaN, double.NaN }));
            Assert.That(assignment.GetMutationTypeProbabilities(1)[1], Is.EqualTo(new[] { 1.0, 0.0 }));
            Assert.Throws<ArgumentOutOfRangeException>(() => assignment.GetMutationTypeProbabilities(2));
            Assert.Throws<ArgumentOutOfRangeException>(() => assignment.GetMutationTypeProbabilities(-1));
        });
    }

    [Test]
    public void GetMutationProbabilities_JoinsByTheChannelsOfTheAssignment()
    {
        // The reference has G C at 3 and 4 between A and T: C>A at 4 is G[C>A]T within AG_TT, G>T at 3 folds to G[C>A]T within AG_TT.
        const string Bases = "AAGCTT";
        Sbs1536CatalogBuild build = Build1536ContextCatalog(
            [("1", 4, "C", "A"), ("1", 9, "C", "A"), ("1", 3, "G", "T")],
            (_, start, end) => start > Bases.Length ? string.Empty : Bases[((int)start - 1)..(int)Math.Min(end, Bases.Length)]);
        LabelledSignatureColumn One(string name, string channel, IReadOnlyList<string> channels)
            => new(name, channels.ToDictionary(label => label, label => label == channel ? 1.0 : 0.0));
        IReadOnlyList<string> wide = EnumerateSbs1536Channels(), narrow = EnumerateSbs96Channels();
        var options = new SignatureAssignmentOptions { AddPenalty = 0.0 };

        SignatureAssignment pentanucleotides = AssignSignatures([build.Catalog], [One("X", "AG[C>A]TT", wide), One("Y", "TG[C>A]TT", wide)], options);
        SignatureAssignment trinucleotides = AssignSignatures([build.Catalog], [One("X", "G[C>A]T", narrow), One("Y", "A[C>A]T", narrow)], options);

        Assert.Multiple(() =>
        {
            Assert.That(build.Classified.Select(v => (v.Position, v.ReferenceAllele, v.AlternateAllele, v.PentanucleotideChannel, v.TrinucleotideChannel)),
                Is.EqualTo(new[] { (4, 'C', 'A', "AG[C>A]TT", "G[C>A]T"), (3, 'G', 'T', "AG[C>A]TT", "G[C>A]T") }));
            Assert.That(pentanucleotides.Channels, Is.EqualTo(wide));
            Assert.That(trinucleotides.Channels, Is.EqualTo(EnumerateSbs96ChannelsInFileOrder()), "the catalog is added up to the channels of the signatures");
            foreach (SignatureAssignment assignment in new[] { pentanucleotides, trinucleotides })
            {
                Assert.That(assignment.Exposures, Is.EqualTo(new[] { new[] { 2.0 }, [0.0] }));
                Assert.That(assignment.GetMutationProbabilities(0, build.Classified).Select(x => x.Probabilities), Is.All.EqualTo(new[] { 1.0, 0.0 }));
                Assert.Throws<ArgumentNullException>(() => assignment.GetMutationProbabilities(0, null!));
                Assert.Throws<ArgumentException>(() => assignment.GetMutationProbabilities(0, [default]));
                Assert.Throws<ArgumentException>(() => assignment.GetMutationProbabilities(0, [new("1", 4, 'C', 'A', "G[C>A]T")]));
                Assert.Throws<ArgumentOutOfRangeException>(() => assignment.GetMutationProbabilities(1, build.Classified));
                Assert.Throws<InvalidOperationException>(() => (assignment with { Channels = [] }).GetMutationProbabilities(0, build.Classified));
            }

            Assert.Throws<ArgumentException>(
                () => AssignSignatures([build.Catalog], [One("X", "G[C>A]T", narrow)], options with { CollapseToSbs96 = false }), "not added up");
        });
    }

    [Test]
    public void CollapseToSbs96_AddsUpTheChannelsOfOneTrinucleotide()
    {
        IReadOnlyList<string> wide = EnumerateSbs1536Channels();
        Dictionary<string, int> counts = wide.Select((label, i) => (label, i)).ToDictionary(x => x.label, x => x.i, StringComparer.Ordinal);
        Dictionary<string, double> strands = Channels("SBS288").Select((label, i) => (label, i)).ToDictionary(x => x.label, x => (double)x.i, StringComparer.Ordinal);

        IReadOnlyDictionary<string, int> actual = CollapseToSbs96(counts);

        Assert.Multiple(() =>
        {
            Assert.That(actual.Keys, Is.EqualTo(EnumerateSbs96ChannelsInFileOrder()));
            Assert.That(actual, Is.EquivalentTo(counts.GroupBy(x => x.Key.Substring(1, 7)).ToDictionary(g => g.Key, g => g.Sum(x => x.Value))));
            Assert.That(CollapseToSbs96(strands), Is.EquivalentTo(strands.GroupBy(x => x.Key[2..]).ToDictionary(g => g.Key, g => g.Sum(x => x.Value))));
            Assert.Throws<ArgumentNullException>(() => CollapseToSbs96((IReadOnlyDictionary<string, int>)null!));
            Assert.Throws<ArgumentException>(() => CollapseToSbs96(actual), "96 channels");
            Assert.Throws<ArgumentException>(() => CollapseToSbs96(wide.ToDictionary(label => label.ToLowerInvariant(), _ => 1)), "other labels");
        });
    }

    [Test]
    public void Refits_WithLabels_AreThoseOfTheVectors()
    {
        var catalog = new Dictionary<string, int> { ["c"] = 50, ["a"] = 31, ["b"] = 19 };
        LabelledSignatureColumn[] signatures =
        [
            new("X", new Dictionary<string, double> { ["a"] = 0.7, ["b"] = 0.2, ["c"] = 0.1 }),
            new("Y", new Dictionary<string, double> { ["b"] = 0.1, ["c"] = 0.8, ["a"] = 0.1 }),
        ];
        double[] vector = [31, 19, 50];
        double[][] weights = [[0.7, 0.2, 0.1], [0.1, 0.1, 0.8]];
        var fit = new SigminerFitOptions { RelativeThreshold = 0.45 };

        SignatureExposureBootstrap actual = BootstrapExposureReplicates(
            catalog, signatures, 7, 3, BootstrapResampling.Binomial, RandomStream.NumPyRandomState, null, BootstrapRefit.SumConstrainedLeastSquares, fit);
        SignatureExposureBootstrap expected = BootstrapExposureReplicates(
            vector, weights, 7, 3, BootstrapResampling.Binomial, RandomStream.NumPyRandomState, null, BootstrapRefit.SumConstrainedLeastSquares, fit);
        SignatureExposureBootstrap plain = BootstrapExposureReplicates(vector, weights, 7, 3);
        Assert.Multiple(() =>
        {
            Assert.That(RefitExposures(catalog, signatures), Is.EqualTo(RefitExposures(vector, weights)));
            Assert.That(
                RefitExposures(catalog, signatures, BootstrapRefit.NonNegativeLeastSquares, fit),
                Is.EqualTo(RefitExposures(vector, weights, BootstrapRefit.NonNegativeLeastSquares, fit)));
            Assert.That(actual.Exposures, Is.EqualTo(expected.Exposures));
            Assert.That(actual.Errors, Is.EqualTo(expected.Errors));
            Assert.That(actual.Exposures, Is.Not.EqualTo(plain.Exposures), "the options have an effect");
            Assert.Throws<ArgumentNullException>(() => RefitExposures((IReadOnlyDictionary<string, int>)null!, signatures));
            Assert.Throws<ArgumentNullException>(() => BootstrapExposureReplicates(catalog, (IReadOnlyList<LabelledSignatureColumn>)null!));
            Assert.Throws<ArgumentException>(() => RefitExposures(new Dictionary<string, int> { ["a"] = 1 }, signatures));
        });
    }

    [Test]
    public void LabelledOverloads_InvalidInput_Throws()
    {
        IReadOnlyDictionary<string, int> catalog = new Dictionary<string, int> { ["a"] = 3, ["b"] = 1 };
        LabelledSignatureColumn[] good = [new("S1", new Dictionary<string, double> { ["a"] = 0.25, ["b"] = 0.75 })];
        LabelledSignatureColumn[] other = [new("S2", new Dictionary<string, double> { ["a"] = 0.5, ["c"] = 0.5 })];
        LabelledSignatureColumn[] none = [];
        Assert.Multiple(() =>
        {
            Assert.Throws<ArgumentNullException>(() => AssignSignatures((IEnumerable<IReadOnlyDictionary<string, int>>)null!, good));
            Assert.Throws<ArgumentNullException>(() => AssignSignatures([catalog], (IReadOnlyList<LabelledSignatureColumn>)null!));
            Assert.Throws<ArgumentException>(() => AssignSignatures([catalog], other));
            Assert.Throws<ArgumentException>(() => AssignSignatures([catalog], none));
            Assert.Throws<ArgumentException>(() => AssignSignatures([catalog, null!], good));
            Assert.Throws<ArgumentException>(() => AssignSignatures([catalog], [default(LabelledSignatureColumn)]));
            Assert.Throws<ArgumentNullException>(() => DecomposeSignatures(null!, good));
            Assert.Throws<ArgumentNullException>(() => DecomposeSignatures(good, null!));
            Assert.Throws<ArgumentException>(() => DecomposeSignatures(none, good));
            Assert.Throws<ArgumentException>(() => DecomposeSignatures(good, other));
            Assert.Throws<ArgumentException>(() => DecomposeSignatures([default(LabelledSignatureColumn)], good));
            Assert.Throws<ArgumentNullException>(() => DecomposeAndAssignSignatures((IEnumerable<IReadOnlyDictionary<string, int>>)null!, good, good));
            Assert.Throws<ArgumentNullException>(() => DecomposeAndAssignSignatures([catalog], null!, good));
            Assert.Throws<ArgumentNullException>(() => DecomposeAndAssignSignatures([catalog], good, null!));
            Assert.Throws<InvalidOperationException>(
                () => DecomposeSignatures([Channel("N", 0)], [Channel("R", 0)]).GetLabelledSignatures(), "no labels");
        });
    }
}
