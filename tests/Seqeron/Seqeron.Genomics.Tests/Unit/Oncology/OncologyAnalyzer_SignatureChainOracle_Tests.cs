// ONCO-SIG-001 to -004 (B23 review, WP24, A2-40 c): the whole signature chain in one test — called variants, the
// SBS96 catalog, the trinucleotide normalisation, de-novo extraction with the rank choice, reference matching, the
// refits, the bootstrap interval and the presence rule — against the original programs run in the same order
// (TestData/Oncology/signature_chain_oracle.py and signature_chain_oracle.R: SigProfilerMatrixGenerator 1.6.0,
// deconstructSigs 1.9.0, SigProfilerExtractor 1.6.1, scipy, sigminer 2.4.1, MSA). What is chained: the catalog this
// library builds in step 1 is the input of the normalisation, the extraction, the refits and the bootstrap, and the
// signatures it extracts in step 3 are the input of the matching, so a defect in an early step shows up here even when
// every step passes its own oracle. What is not chained (as in the generator, see the README of TestData/Oncology):
// the refit and the bootstrap fit the five fixed COSMIC references instead of the matched ones, the normalised
// catalog is compared but not fitted, and the NMF factors are injected, because the reference factorises in PyTorch.
// TestSpecs: tests/TestSpecs/ONCO-SIG-001.md … ONCO-SIG-004.md   Evidence: docs/Evidence/ONCO-SIG-002-Evidence.md

using System.Globalization;
using System.IO.Compression;
using System.Text.Json;
using static Seqeron.Genomics.Oncology.OncologyAnalyzer;

namespace Seqeron.Genomics.Tests.Unit.Oncology;

[TestFixture]
public class OncologyAnalyzer_SignatureChainOracle_Tests
{
    private sealed record OracleRank(
        int Rank, double[][] Signatures, double[][] Exposures, double[] Stability, double[] Total, double[] L2,
        double Minimum, double Average, double Frobenius);

    private sealed record OracleFits(double[][] Samples, double[] Summary);

    private sealed record ChainCase(
        int Case, Dictionary<string, string> Reference, string[][] Variants, int[][] Catalog, int[] Analyzed,
        string[] Channels, double[] Norm, string[] Names, int Min, int Max, int Runs, int Seed, int Replicates,
        int[] Kept, double[][][][] W, OracleRank[] Ranks, int Solution, bool Unstable, string[] P, double[][] Match,
        double[] Nnls, double[] Qp, double[][] Boot, double[][] Ci, JsonElement[][] Present, OracleFits[] Fits);

    private static readonly Dictionary<int, ChainCase> Cases = Load();

    private static readonly Dictionary<string, LabelledSignatureColumn> Cosmic = LoadCosmic();

    private static IEnumerable<int> CaseNumbers => Cases.Keys;

    private static Dictionary<int, ChainCase> Load()
    {
        using Stream raw = typeof(OncologyAnalyzer_SignatureChainOracle_Tests).Assembly.GetManifestResourceStream(
            "Seqeron.Genomics.Tests.TestData.Oncology.signature_chain_oracle.jsonl.gz")!;
        using var reader = new StreamReader(new GZipStream(raw, CompressionMode.Decompress));
        var options = new JsonSerializerOptions { PropertyNameCaseInsensitive = true };
        var cases = new Dictionary<int, ChainCase>();
        while (reader.ReadLine() is { } line)
        {
            ChainCase parsed = JsonSerializer.Deserialize<ChainCase>(line, options)!;
            cases.Add(parsed.Case, parsed);
        }

        return cases;
    }

    // The COSMIC v3.4 reference signatures the chain fits to, by name, from the file the other oracles use.
    private static Dictionary<string, LabelledSignatureColumn> LoadCosmic()
    {
        using Stream raw = typeof(OncologyAnalyzer_SignatureChainOracle_Tests).Assembly.GetManifestResourceStream(
            "Seqeron.Genomics.Tests.TestData.Cosmic.COSMIC_v3.4_SBS_GRCh37.txt")!;
        using var reader = new StreamReader(raw);
        return ReadSignatureMatrix(reader.ReadToEnd().Split('\n', StringSplitOptions.RemoveEmptyEntries))
            .ToDictionary(column => column.Name, StringComparer.Ordinal);
    }

    private static Func<string, long, long, string?> ReferenceOf(IReadOnlyDictionary<string, string> contigs)
        => (contig, start, end) =>
        {
            if (!contigs.TryGetValue(contig, out string? bases))
            {
                return null;
            }

            if (start > bases.Length)
            {
                return string.Empty;
            }

            long last = Math.Min(end, bases.Length);
            return bases.Substring((int)start - 1, (int)(last - start + 1));
        };

    private static (string Contig, int Position, string ReferenceAllele, string AlternateAllele) Variant(string line)
    {
        string[] fields = line.Split(' ');
        return (fields[0], int.Parse(fields[1], CultureInfo.InvariantCulture), fields[2], fields[3]);
    }

    /// <summary>
    /// The whole chain of one case. Every step is given what the previous step of this library produced; the expected
    /// values come from the original programs run in the same order on the same input.
    /// </summary>
    [TestCaseSource(nameof(CaseNumbers))]
    public void Chain_FromVariantsToTheActiveProcesses_IsThatOfTheReferenceTools(int number)
    {
        ChainCase c = Cases[number];
        IReadOnlyList<string> channels = EnumerateSbs96ChannelsInFileOrder();
        Assert.That(channels, Is.EqualTo(c.Channels), "the channel order of the COSMIC and .SBS96 files");

        // 1. Variants and a reference genome -> the SBS96 catalog of every sample (SigProfilerMatrixGenerator).
        var catalogs = new List<IReadOnlyDictionary<string, int>>();
        Assert.Multiple(() =>
        {
            for (int s = 0; s < c.Variants.Length; s++)
            {
                Sbs96CatalogBuild build = Build96ContextCatalog(
                    c.Variants[s].Select(Variant), ReferenceOf(c.Reference));
                catalogs.Add(build.Catalog);
                Assert.That(ToChannelVector(build.Catalog, channels), Is.EqualTo(c.Catalog[s]), $"catalog of sample {s}");
                Assert.That(build.Substitutions, Is.EqualTo(c.Analyzed[s]), $"total_analyzed of sample {s}");
            }
        });

        // 2. The catalog of sample 0, normalised by trinucleotide frequency (deconstructSigs exome2genome).
        IReadOnlyDictionary<string, double> normalised =
            NormalizeToTrinucleotideFrequencies(catalogs[0], TrinucleotideNormalization.ExomeToGenome);
        Assert.That(ToChannelVector(normalised, channels), Is.EqualTo(c.Norm).Within(1e-12).Percent,
            "getTriContextFraction(catalog, \"exome2genome\")");

        // 3. The catalogs of all samples -> de-novo extraction and the rank choice (SigProfilerExtractor). The NMF
        // factors are those of the oracle: the reference factorises in PyTorch, so both sides start from the same ones.
        // Only the entry point that takes the factors needs the matrix; it adds no labels, the labelled one does.
        double[][] matrix = [.. channels.Select(label => catalogs.Select(catalog => (double)catalog[label]).ToArray())];
        RankSelectionResult selection = SelectRank(
            matrix, c.Min, c.Max, c.Runs, new StabilityThresholds(0.8, 0.2, 1.0), c.Seed,
            RandomStream.NumPyPcg64Dxsm, true, NmfMatrixNormalization.GaussianMixture, null,
            (replicate, rank, run, _) =>
            {
                double[][] signatures = c.W[rank - c.Ranks[0].Rank][run];
                double[][] w = [.. replicate.Select((_, channel) => signatures.Select(s => s[channel]).ToArray())];
                return (w, [.. signatures.Select(_ => new double[replicate[0].Length])], 0.0, 0);
            }) with { Channels = channels };

        Assert.Multiple(() =>
        {
            Assert.That(selection.SampleIndices, Is.EqualTo(c.Kept), "samples with mutations");
            Assert.That(selection.PerRank.Select(r => r.Rank), Is.EqualTo(c.Ranks.Select(r => r.Rank)), "ranks evaluated");
            Assert.That(selection.SelectedRank, Is.EqualTo(c.Unstable ? c.Ranks[0].Rank : c.Solution), "selected rank");

            // The p-value column of stabVsRError: "N/A" and "Most Stab Sigs" stand for no comparison, numbers are
            // printed as {:.2e}.
            Assert.That(
                selection.PerRank.Select(r => double.IsNaN(r.RankSumPValue)
                    ? "" : r.RankSumPValue.ToString("0.00e+00", CultureInfo.InvariantCulture)),
                Is.EqualTo(c.P.Select(value => char.IsDigit(value[0]) ? value : "")), "rank-sum p-value");
            for (int i = 0; i < c.Ranks.Length; i++)
            {
                RankSolution solution = selection.Solutions[i];
                Assert.That(solution.Signatures, Is.EqualTo(c.Ranks[i].Signatures).Within(1e-12), $"signatures of rank {solution.Rank}");
                Assert.That(solution.Exposures, Is.EqualTo(c.Ranks[i].Exposures), $"exposures of rank {solution.Rank}");
                Assert.That(solution.SignatureStabilities, Is.EqualTo(c.Ranks[i].Stability), $"stabilities of rank {solution.Rank}");
                Assert.That(solution.SampleRelativeL2Errors, Is.EqualTo(c.Ranks[i].L2).Within(1e-9), $"L2_Norm_% of rank {solution.Rank}");
                Assert.That(solution.SampleFits.Select(Measures), Is.EqualTo(c.Fits[i].Samples).Within(1e-9), $"*_Samples_stats.txt of rank {solution.Rank}");
                Assert.That(Measures(selection.PerRank[i].SampleFits), Is.EqualTo(c.Fits[i].Summary).Within(1e-9), $"sample columns of All_solutions_stat.csv for rank {solution.Rank}");
            }
        });

        // 4. The signatures of the selected rank -> the closest COSMIC signature of each (SigProfilerExtractor cos_sim).
        LabelledSignatureColumn[] references = [.. c.Names.Select(name => Cosmic[name])];
        IReadOnlyList<SignatureMatch> matches = MatchToReferenceSignatures(selection.GetLabelledSignatures(), references);
        Assert.Multiple(() =>
        {
            Assert.That(matches, Has.Count.EqualTo(c.Match.Length), "one match per extracted signature");
            for (int m = 0; m < c.Match.Length; m++)
            {
                Assert.That(matches[m].ReferenceIndex, Is.EqualTo((int)c.Match[m][0]), $"nearest reference of signature {m}");
                Assert.That(matches[m].CosineSimilarity, Is.EqualTo(c.Match[m][1]).Within(1e-12), $"cosine of signature {m}");
            }
        });

        // 5. The catalog of sample 0 refitted to those COSMIC signatures: NNLS (scipy) and the sum-constrained fit
        // (sigminer sig_fit, method "QP").
        SignatureFitResult fit = FitSignatures(catalogs[0], references);
        double[][] weights = [.. references.Select(reference => ToChannelVector(reference.Values, channels).ToArray())];
        IReadOnlyList<double> quadratic = RefitExposures(
            [.. channels.Select(label => (double)catalogs[0][label])], weights, BootstrapRefit.SumConstrainedLeastSquares);
        Assert.Multiple(() =>
        {
            Assert.That(fit.Exposures, Is.EqualTo(c.Nnls).Within(1e-9), "scipy.optimize.nnls");
            // quadprog and the NNLS of this library solve the same sum-constrained problem; sigminer itself reports
            // its exposures rounded to 6 decimals, which is the precision compared here.
            Assert.That(quadratic, Is.EqualTo(c.Qp).Within(1e-6), "sigminer sig_fit(method = \"QP\")");
        });

        // 6. The same catalog resampled and refitted replicate by replicate (MSA --bootstrap_method binomial with the
        // seeds of run_NNLS.py --seed), and the percentile interval of the replicates (numpy.percentile).
        SignatureExposureBootstrap replicates = BootstrapExposureReplicates(
            ToChannelVector(catalogs[0], channels), weights, c.Replicates, c.Seed, BootstrapResampling.Binomial, RandomStream.NumPyRandomState);
        IReadOnlyList<ExposureConfidenceInterval> intervals = BootstrapExposures(
            catalogs[0], references, c.Replicates, 0.95, c.Seed, BootstrapResampling.Binomial,
            RandomStream.NumPyRandomState);
        Assert.Multiple(() =>
        {
            for (int b = 0; b < c.Boot.Length; b++)
            {
                Assert.That(
                    Enumerable.Range(0, c.Names.Length).Select(j => replicates.Exposures[j][b]),
                    Is.EqualTo(c.Boot[b]).Within(1e-9), $"exposures of replicate {b}");
            }

            for (int j = 0; j < c.Names.Length; j++)
            {
                Assert.That(intervals[j].Lower, Is.EqualTo(c.Ci[j][0]).Within(1e-9), $"2.5% percentile of {c.Names[j]}");
                Assert.That(intervals[j].Upper, Is.EqualTo(c.Ci[j][1]).Within(1e-9), $"97.5% percentile of {c.Names[j]}");
                Assert.That(intervals[j].Mean, Is.EqualTo(c.Ci[j][2]).Within(1e-9), $"mean exposure of {c.Names[j]}");
                Assert.That(intervals[j].PointEstimate, Is.EqualTo(c.Nnls[j]).Within(1e-9), $"point estimate of {c.Names[j]}");
            }
        });

        // 7. The exposures of step 5 -> the processes that are active (deconstructSigs presence rule, COSMIC aetiology).
        var exposures = c.Names.Select((name, j) => (name, fit.Exposures[j])).ToArray();
        MutationalProcessClassification classification = ClassifyMutationalProcess(exposures);
        var expected = c.Present
            .Select(entry => (Process: GetMutationalProcess(entry[0].GetString()!), Weight: entry[1].GetDouble()))
            .GroupBy(entry => entry.Process)
            .Select(group => new ProcessActivity(group.Key, group.Sum(entry => entry.Weight)))
            .OrderByDescending(activity => activity.Contribution)
            .ThenBy(activity => activity.Process)
            .ToArray();
        Assert.Multiple(() =>
        {
            Assert.That(classification.ActiveProcesses.Select(activity => activity.Process),
                Is.EqualTo(expected.Select(activity => activity.Process)), "active processes");
            Assert.That(classification.ActiveProcesses.Select(activity => activity.Contribution),
                Is.EqualTo(expected.Select(activity => activity.Contribution)).Within(1e-9), "contributions");
            Assert.That(classification.DominantProcess,
                Is.EqualTo(expected.Length == 0 ? MutationalProcess.Unknown : expected[0].Process), "dominant process");
        });
    }

    private static double[] Measures(SampleFit fit) =>
    [
        fit.TotalMutations, fit.CosineSimilarity, fit.L1Norm, fit.RelativeL1Norm, fit.L2Norm, fit.RelativeL2Norm,
        fit.KullbackLeiblerDivergence, fit.Correlation,
    ];

    private static double[] Measures(SampleFitSummary fits) =>
    [
        fits.MedianRelativeL1Norm, fits.MaximumRelativeL1Norm, fits.MedianRelativeL2Norm, fits.MaximumRelativeL2Norm,
        fits.MeanKullbackLeiblerDivergence, fits.MaximumKullbackLeiblerDivergence, fits.MeanCosineDistance,
        fits.MaximumCosineDistance, fits.MeanCorrelation, fits.MinimumCorrelation,
    ];

    /// <summary>
    /// The public path from variants to the decomposition without a conversion by the caller (F176): each labelled overload gives
    /// what the overload for vectors gives for the channels in the order of the COSMIC files, whatever order the labels come in.
    /// </summary>
    [Test]
    public void Chain_WithChannelLabels_IsThatOfTheVectorsInFileOrder()
    {
        ChainCase c = Cases[0];
        IReadOnlyList<string> channels = EnumerateSbs96ChannelsInFileOrder(), plot = EnumerateSbs96Channels();
        IReadOnlyDictionary<string, int>[] catalogs =
            [.. c.Variants.Select(sample => Build96ContextCatalog(sample.Select(Variant), ReferenceOf(c.Reference)).Catalog)];
        Assert.That(catalogs[0].Keys, Is.Not.EqualTo(channels), "the catalog has another order than the files");
        LabelledSignatureColumn[] references = [.. c.Names.Select(name => Cosmic[name])];
        double[][] matrix = [.. channels.Select((_, k) => c.Catalog.Select(sample => (double)sample[k]).ToArray())];
        double[][] weights = [.. references.Select(reference => channels.Select(label => reference.Values[label]).ToArray())];

        RankSelectionResult selection = SelectRank(catalogs, 1, 3, runs: 3, seed: 5, maxIterations: 200);
        RankSelectionResult positional = SelectRank(matrix, 1, 3, runs: 3, seed: 5, maxIterations: 200);
        SignatureExtractionResult extraction = ExtractSignatures(catalogs, 2, NmfObjective.KullbackLeibler, 200, seed: 7);
        SignatureExtractionResult positionalExtraction = ExtractSignatures(matrix, 2, NmfObjective.KullbackLeibler, 200, seed: 7);
        IReadOnlyList<LabelledSignatureColumn> labelled = extraction.GetLabelledSignatures();
        Assert.Multiple(() =>
        {
            Assert.That(selection.Channels, Is.EqualTo(channels));
            Assert.That(selection.SelectedRank, Is.EqualTo(positional.SelectedRank));
            Assert.That(selection.Solutions.Select(s => s.Signatures), Is.EqualTo(positional.Solutions.Select(s => s.Signatures)));
            Assert.That(selection.GetLabelledSignatures().Select(s => ToChannelVector(s.Values, channels)), Is.EqualTo(positional.GetSelectedSolution().Signatures));
            Assert.That(extraction.Channels, Is.EqualTo(channels));
            Assert.That(extraction.Signatures, Is.EqualTo(positionalExtraction.Signatures));
            Assert.That(extraction.Exposures, Is.EqualTo(positionalExtraction.Exposures));
            Assert.That(labelled.Select(s => s.Name), Is.EqualTo(new[] { "SBS96A", "SBS96B" }));
            Assert.That(labelled.Select(s => ToChannelVector(s.Values, channels)), Is.EqualTo(extraction.Signatures));
            Assert.That(positional.Channels, Is.Empty);
            Assert.That(positionalExtraction.Channels, Is.Empty);
            Assert.Throws<InvalidOperationException>(() => positional.GetLabelledSignatures());
            Assert.Throws<InvalidOperationException>(() => positionalExtraction.GetLabelledSignatures());
            Assert.Throws<InvalidOperationException>(() => default(SignatureExtractionResult).GetLabelledSignatures());
        });

        double[] counts = [.. c.Catalog[0].Select(count => (double)count)];
        IReadOnlyDictionary<string, double> labelledCounts = ToLabelledCatalog(counts, channels);
        SignatureFitResult fit = FitSignatures(catalogs[0], references), positionalFit = FitSignatures(counts, weights);
        GreedySignatureFitResult greedy = FitSignaturesGreedy(catalogs[0], references, TrinucleotideNormalization.ExomeToGenome, [0, 2, 3], 2, 0.1);
        GreedySignatureFitResult positionalGreedy = FitSignaturesGreedy(
            labelledCounts, [.. references.Select(reference => ToChannelVector(reference.Values, plot))], TrinucleotideNormalization.ExomeToGenome, [0, 2, 3], 2, 0.1);
        SignatureAttribution attribution = DecomposeAndAssignSignatures(catalogs, labelled, references);
        SignatureAttribution positionalAttribution = DecomposeAndAssignSignatures(
            matrix, NameDeNovoSignatures(positionalExtraction.Signatures), [.. references.Select((reference, j) => new NamedSignature(reference.Name, weights[j]))]);
        Assert.Multiple(() =>
        {
            Assert.That(fit.Exposures, Is.EqualTo(positionalFit.Exposures));
            Assert.That(fit.Reconstruction, Is.EqualTo(positionalFit.Reconstruction));
            Assert.That(FitSignatures(labelledCounts, references).Exposures, Is.EqualTo(fit.Exposures));
            Assert.That(greedy.Weights, Is.EqualTo(positionalGreedy.Weights));
            Assert.That(greedy.Product, Is.EqualTo(positionalGreedy.Product));
            Assert.That(MatchToReferenceSignatures(labelled, references, oneToOne: true), Is.EqualTo(MatchToReferenceSignatures(positionalExtraction.Signatures, weights, oneToOne: true)));
            Assert.That(BootstrapExposures(catalogs[0], references, 20, 0.9, 3), Is.EqualTo(BootstrapExposures(c.Catalog[0], weights, 20, 0.9, 3)));
            Assert.That(attribution.DeNovo.Exposures, Is.EqualTo(positionalAttribution.DeNovo.Exposures));
            Assert.That(attribution.Decomposed.Exposures, Is.EqualTo(positionalAttribution.Decomposed.Exposures));
            Assert.That(attribution.Decomposed.Signatures.Select(s => s.Name), Is.EqualTo(positionalAttribution.Decomposed.Signatures.Select(s => s.Name)));
        });
    }

    /// <summary>The overloads with labels only align the channels. Every optional argument goes on to the overload for vectors, and each value below changes the result there.</summary>
    [Test]
    public void LabelledOverloads_PassEveryOptionOn()
    {
        const int Runs = 4, Iterations = 60;
        double[][] m = Matrix(9), drop = Matrix(28); // seeds for which every option makes a difference
        IReadOnlyDictionary<string, double>[] c = Labelled(m), dropCatalogs = Labelled(drop);
        (string Option, RankSelectionResult Labelled, RankSelectionResult Vectors)[] selections =
        [
            ("objective", SelectRank(c, 1, 4, NmfObjective.Frobenius, Runs, maxIterations: Iterations), SelectRank(m, 1, 4, NmfObjective.Frobenius, Runs, maxIterations: Iterations)),
            ("runs", SelectRank(c, 1, 4, runs: 5, maxIterations: Iterations), SelectRank(m, 1, 4, runs: 5, maxIterations: Iterations)),
            ("ranks", SelectRank(c, 2, 3, runs: Runs, maxIterations: Iterations), SelectRank(m, 2, 3, runs: Runs, maxIterations: Iterations)),
            ("stabilityThreshold", SelectRank(c, 1, 4, runs: Runs, maxIterations: Iterations, stabilityThreshold: 0.999), SelectRank(m, 1, 4, runs: Runs, maxIterations: Iterations, stabilityThreshold: 0.999)),
            ("minStability", SelectRank(c, 1, 4, runs: Runs, maxIterations: Iterations, minStability: 0.999), SelectRank(m, 1, 4, runs: Runs, maxIterations: Iterations, minStability: 0.999)),
            ("maxIterations", SelectRank(c, 1, 4, runs: Runs, maxIterations: Iterations + 1), SelectRank(m, 1, 4, runs: Runs, maxIterations: Iterations + 1)),
            ("tolerance", SelectRank(c, 1, 4, runs: Runs, maxIterations: Iterations, tolerance: 0.01), SelectRank(m, 1, 4, runs: Runs, maxIterations: Iterations, tolerance: 0.01)),
            ("seed", SelectRank(c, 1, 4, runs: Runs, maxIterations: Iterations, seed: 1), SelectRank(m, 1, 4, runs: Runs, maxIterations: Iterations, seed: 1)),
            ("resample", SelectRank(c, 1, 4, runs: Runs, maxIterations: Iterations, resample: false), SelectRank(m, 1, 4, runs: Runs, maxIterations: Iterations, resample: false)),
            ("combinedStability", SelectRank(c, 1, 4, runs: Runs, maxIterations: Iterations, combinedStability: 1.999), SelectRank(m, 1, 4, runs: Runs, maxIterations: Iterations, combinedStability: 1.999)),
            ("normalization", SelectRank(c, 1, 4, runs: Runs, maxIterations: Iterations, normalization: NmfMatrixNormalization.None), SelectRank(m, 1, 4, runs: Runs, maxIterations: Iterations, normalization: NmfMatrixNormalization.None)),
            ("stream", SelectRank(c, 1, 4, runs: Runs, maxIterations: Iterations, stream: RandomStream.NumPyPcg64Dxsm), SelectRank(m, 1, 4, runs: Runs, maxIterations: Iterations, stream: RandomStream.NumPyPcg64Dxsm)),
            ("manualCutoff", SelectRank(c, 1, 4, runs: Runs, maxIterations: Iterations, manualCutoff: 300), SelectRank(m, 1, 4, runs: Runs, maxIterations: Iterations, manualCutoff: 300)),
            ("exome", SelectRank(c, 1, 4, runs: Runs, maxIterations: Iterations, exome: true), SelectRank(m, 1, 4, runs: Runs, maxIterations: Iterations, exome: true)),
            ("initialization", SelectRank(c, 1, 4, runs: Runs, maxIterations: Iterations, initialization: NmfInitialization.Nndsvd), SelectRank(m, 1, 4, runs: Runs, maxIterations: Iterations, initialization: NmfInitialization.Nndsvd)),
            ("clusteringDistance", SelectRank(c, 1, 4, runs: Runs, maxIterations: Iterations, clusteringDistance: SignatureDistance.Correlation), SelectRank(m, 1, 4, runs: Runs, maxIterations: Iterations, clusteringDistance: SignatureDistance.Correlation))
        ];
        string defaults = Text(SelectRank(m, 1, 4, runs: Runs, maxIterations: Iterations));
        RankSelectionResult withDrop = SelectRank(drop, 1, 4, runs: Runs, maxIterations: Iterations, allowStabilityDrop: true);

        SignatureExtractionResult start = ExtractSignatures(m, 3, NmfObjective.KullbackLeibler, 50, 0.001, 3, NmfInitialization.NndsvdAverage);
        LabelledSignatureColumn[] signatures = [.. NameDeNovoSignatures(start.Signatures).Select(s => new LabelledSignatureColumn(s.Name, Labels(s.Weights)))];
        double[] sample = [.. m.Select(row => row[0])];
        var options = new SignatureAssignmentOptions { InitialRemovePenalty = 0.5, AddPenalty = 1 };
        NamedSignature[] named = [.. NameDeNovoSignatures(start.Signatures)], namedReferences = [.. named.Select(x => new NamedSignature("R" + x.Name, x.Weights))];
        LabelledSignatureColumn[] references = [.. signatures.Select(x => new LabelledSignatureColumn("R" + x.Name, x.Values))];
        Assert.Multiple(() =>
        {
            foreach ((string option, RankSelectionResult labelled, RankSelectionResult vectors) in selections)
            {
                Assert.That(Text(labelled), Is.EqualTo(Text(vectors)), option);
                Assert.That(Text(vectors), Is.Not.EqualTo(defaults), option + " changes the result");
            }

            Assert.That(Text(SelectRank(dropCatalogs, 1, 4, runs: Runs, maxIterations: Iterations, allowStabilityDrop: true)), Is.EqualTo(Text(withDrop)));
            Assert.That(Text(withDrop), Is.Not.EqualTo(Text(SelectRank(drop, 1, 4, runs: Runs, maxIterations: Iterations))), "allowStabilityDrop changes the result");

            Assert.That(ExtractSignatures(c, 3, NmfObjective.KullbackLeibler, 50, 0.001, 3, NmfInitialization.NndsvdAverage).Signatures, Is.EqualTo(start.Signatures));
            Assert.That(BootstrapExposures(c[0], signatures, 30, 0.8, 5, BootstrapResampling.Poisson, RandomStream.NumPyRandomState),
                Is.EqualTo(BootstrapExposures(sample, start.Signatures, 30, 0.8, 5, BootstrapResampling.Poisson, RandomStream.NumPyRandomState)));
            IReadOnlyList<IReadOnlyList<double>> assigned = DecomposeAndAssignSignatures(m, named, namedReferences, options).Decomposed.Exposures;
            Assert.That(DecomposeAndAssignSignatures(c, signatures, references, options).Decomposed.Exposures, Is.EqualTo(assigned));
            Assert.That(assigned, Is.Not.EqualTo(DecomposeAndAssignSignatures(m, named, namedReferences).Decomposed.Exposures), "the penalties change the result");
        });

        static string Text(RankSelectionResult r) =>
            $"{r.SelectedRank}|{string.Join(';', r.PerRank)}|{string.Join(';', r.Solutions.SelectMany(s => s.Signatures).SelectMany(s => s))}";

        // the channels "a" to "h", in the dictionaries backwards
        static IReadOnlyDictionary<string, double> Labels(IReadOnlyList<double> values) => values.Select((value, k) => (Key: ((char)('a' + k)).ToString(), value)).Reverse().ToDictionary(x => x.Key, x => x.value);

        static IReadOnlyDictionary<string, double>[] Labelled(double[][] matrix) => [.. matrix[0].Select((_, j) => Labels([.. matrix.Select(row => row[j])]))];

        static double[][] Matrix(int seed)
        {
            // 7 samples of 3 processes over 8 channels, the last with twenty times the mutations
            var random = new Random(seed);
            double[][] weights = [.. Enumerable.Range(0, 3).Select(_ => Enumerable.Range(0, 8).Select(_ => Math.Pow(random.NextDouble(), 3)).ToArray())];
            double[][] exposures = [.. Enumerable.Range(0, 7).Select(j => Enumerable.Range(0, 3).Select(_ => ((random.Next(0, 400) * random.Next(0, 2)) + 5) * (j == 6 ? 20.0 : 1)).ToArray())];
            return [.. Enumerable.Range(0, 8).Select(k => exposures.Select(h => Math.Round(Enumerable.Range(0, 3).Sum(i => weights[i][k] * h[i]))).ToArray())];
        }
    }

    /// <summary>Channels are aligned by label and never by position: a label that is missing or additional on one side is refused.</summary>
    [Test]
    public void LabelledOverloads_RefuseOtherChannels()
    {
        var catalog = new Dictionary<string, int> { ["b"] = 3, ["a"] = 1 };
        LabelledSignatureColumn first = new("S1", new Dictionary<string, double> { ["a"] = 0.25, ["b"] = 0.75 });
        LabelledSignatureColumn second = new("S2", new Dictionary<string, double> { ["b"] = 0.5, ["a"] = 0.5 });
        LabelledSignatureColumn missing = new("S3", new Dictionary<string, double> { ["a"] = 1 });
        LabelledSignatureColumn other = new("S4", new Dictionary<string, double> { ["a"] = 0.5, ["c"] = 0.5 });
        LabelledSignatureColumn additional = new("S5", new Dictionary<string, double> { ["a"] = 0.5, ["b"] = 0.5, ["c"] = 0 });
        LabelledSignatureColumn[] signatures = [first, second], none = [];
        IReadOnlyDictionary<string, int>[] catalogs = [catalog, catalog];

        Assert.Multiple(() =>
        {
            Assert.That(FitSignatures(catalog, signatures).Exposures, Is.EqualTo(new[] { 4.0, 0.0 }).Within(1e-9));
            Assert.That(FitSignatures(catalog, signatures).Reconstruction, Is.EqualTo(new[] { 1.0, 3.0 }).Within(1e-9), "ordinal order of the labels");
            Assert.That(MatchToReferenceSignatures([second], [first, second])[0].ReferenceIndex, Is.EqualTo(1));
            foreach (LabelledSignatureColumn wrong in new[] { missing, other, additional, default })
            {
                Assert.Throws<ArgumentException>(() => FitSignatures(catalog, [first, wrong]), wrong.Name);
                Assert.Throws<ArgumentException>(() => BootstrapExposures(catalog, [first, wrong], 2), wrong.Name);
                Assert.Throws<ArgumentException>(() => MatchToReferenceSignatures([first], [first, wrong]), wrong.Name);
                Assert.Throws<ArgumentException>(() => MatchToReferenceSignatures([first, wrong], [first]), wrong.Name);
                Assert.Throws<ArgumentException>(() => DecomposeAndAssignSignatures(catalogs, [wrong], [first]), wrong.Name);
                Assert.Throws<ArgumentException>(() => DecomposeAndAssignSignatures(catalogs, [first], [wrong]), wrong.Name);
            }

            Assert.Throws<ArgumentException>(() => FitSignaturesGreedy(catalog, [first]), "not the 96 channels");
            Assert.Throws<ArgumentException>(() => FitSignatures(catalog, none));
            Assert.Throws<ArgumentException>(() => MatchToReferenceSignatures(none, signatures));
            Assert.Throws<ArgumentException>(() => MatchToReferenceSignatures(signatures, none));
            Assert.Throws<ArgumentException>(() => ExtractSignatures(Array.Empty<IReadOnlyDictionary<string, int>>(), 1));
            Assert.Throws<ArgumentException>(() => ExtractSignatures(new IReadOnlyDictionary<string, int>[] { catalog, null! }, 1));
            Assert.Throws<ArgumentException>(() => ExtractSignatures(new IReadOnlyDictionary<string, int>[] { catalog, new Dictionary<string, int> { ["a"] = 1, ["c"] = 1 } }, 1));
            Assert.Throws<ArgumentException>(() => SelectRank(new IReadOnlyDictionary<string, int>[] { catalog, new Dictionary<string, int> { ["a"] = 1 } }, 1, 1));
            Assert.Throws<ArgumentNullException>(() => ExtractSignatures((IEnumerable<IReadOnlyDictionary<string, int>>)null!, 1));
            Assert.Throws<ArgumentNullException>(() => SelectRank((IEnumerable<IReadOnlyDictionary<string, int>>)null!, 1, 1));
            Assert.Throws<ArgumentNullException>(() => FitSignatures((IReadOnlyDictionary<string, int>)null!, signatures));
            Assert.Throws<ArgumentNullException>(() => FitSignatures(catalog, (IReadOnlyList<LabelledSignatureColumn>)null!));
            Assert.Throws<ArgumentNullException>(() => FitSignaturesGreedy((IReadOnlyDictionary<string, int>)null!, signatures));
            Assert.Throws<ArgumentNullException>(() => MatchToReferenceSignatures((IReadOnlyList<LabelledSignatureColumn>)null!, signatures));
            Assert.Throws<ArgumentNullException>(() => MatchToReferenceSignatures(signatures, (IReadOnlyList<LabelledSignatureColumn>)null!));
        });
    }

    // What the stored cases cover; a regenerated file with other cases fails here and is read again by hand.
    [Test]
    public void Oracle_CoversTheStepsOfTheChain()
    {
        Assert.Multiple(() =>
        {
            Assert.That(Cases, Has.Count.EqualTo(12));
            Assert.That(Cases.Values.Sum(c => c.Variants.Sum(sample => sample.Length)), Is.EqualTo(4_508), "variants");
            Assert.That(Cases.Values.Count(c => c.Solution > 1), Is.EqualTo(4), "cases whose rank choice is above 1");
            Assert.That(Cases.Values.Count(c => c.Present.Length > 1), Is.EqualTo(5), "cases with more than one present signature");
            Assert.That(Cases.Values.Count(c => c.Catalog.Any(sample => sample.Sum() == 0)), Is.Zero, "every sample has mutations");
            Assert.That(Cases.Values.All(c => c.Analyzed.Zip(c.Catalog).All(pair => pair.First == pair.Second.Sum())),
                Is.True, "total_analyzed is the sum of the catalog");
        });
    }
}
