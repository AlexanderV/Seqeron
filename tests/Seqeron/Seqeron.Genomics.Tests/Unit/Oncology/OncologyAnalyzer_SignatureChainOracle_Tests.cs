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

    private sealed record ChainCase(
        int Case, Dictionary<string, string> Reference, string[][] Variants, int[][] Catalog, int[] Analyzed,
        string[] Channels, double[] Norm, string[] Names, int Min, int Max, int Runs, int Seed, int Replicates,
        int[] Kept, double[][][][] W, OracleRank[] Ranks, int Solution, bool Unstable, string[] P, double[][] Match,
        double[] Nnls, double[] Qp, double[][] Boot, double[][] Ci, JsonElement[][] Present);

    private static readonly Dictionary<int, ChainCase> Cases = Load();

    private static readonly Dictionary<string, double[]> Cosmic = LoadCosmic();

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
    private static Dictionary<string, double[]> LoadCosmic()
    {
        using Stream raw = typeof(OncologyAnalyzer_SignatureChainOracle_Tests).Assembly.GetManifestResourceStream(
            "Seqeron.Genomics.Tests.TestData.Cosmic.COSMIC_v3.4_SBS_GRCh37.txt")!;
        using var reader = new StreamReader(raw);
        string[] lines = reader.ReadToEnd().Split('\n', StringSplitOptions.RemoveEmptyEntries);
        string[] names = [.. lines[0].TrimEnd('\r').Split('\t').Skip(1).Select(name => name.Trim())];
        double[][] rows = [.. lines.Skip(1).Select(line => line.TrimEnd('\r').Split('\t').Skip(1)
            .Select(value => double.Parse(value, CultureInfo.InvariantCulture)).ToArray())];
        return names.Select((name, j) => (name, column: rows.Select(row => row[j]).ToArray()))
            .ToDictionary(entry => entry.name, entry => entry.column, StringComparer.Ordinal);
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
        double[][] matrix = [.. channels.Select(label => catalogs.Select(catalog => (double)catalog[label]).ToArray())];
        RankSelectionResult selection = SelectRank(
            matrix, c.Min, c.Max, c.Runs, new StabilityThresholds(0.8, 0.2, 1.0), c.Seed,
            RandomStream.NumPyPcg64Dxsm, true, NmfMatrixNormalization.GaussianMixture, null,
            (replicate, rank, run, _) =>
            {
                double[][] signatures = c.W[rank - c.Ranks[0].Rank][run];
                double[][] w = [.. replicate.Select((_, channel) => signatures.Select(s => s[channel]).ToArray())];
                return (w, [.. signatures.Select(_ => new double[replicate[0].Length])], 0.0, 0);
            });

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
            }
        });

        // 4. The signatures of the selected rank -> the closest COSMIC signature of each (SigProfilerExtractor cos_sim).
        double[][] references = [.. c.Names.Select(name => Cosmic[name])];
        IReadOnlyList<SignatureMatch> matches =
            MatchToReferenceSignatures(selection.GetSelectedSolution().Signatures, references);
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
        IReadOnlyList<double> counts = [.. channels.Select(label => (double)catalogs[0][label])];
        SignatureFitResult fit = FitSignatures(counts, references);
        IReadOnlyList<double> quadratic = RefitExposures(counts, references, BootstrapRefit.SumConstrainedLeastSquares);
        Assert.Multiple(() =>
        {
            Assert.That(fit.Exposures, Is.EqualTo(c.Nnls).Within(1e-9), "scipy.optimize.nnls");
            // quadprog and the NNLS of this library solve the same sum-constrained problem; sigminer itself reports
            // its exposures rounded to 6 decimals, which is the precision compared here.
            Assert.That(quadratic, Is.EqualTo(c.Qp).Within(1e-6), "sigminer sig_fit(method = \"QP\")");
        });

        // 6. The same catalog resampled and refitted replicate by replicate (MSA --bootstrap_method binomial with the
        // seeds of run_NNLS.py --seed), and the percentile interval of the replicates (numpy.percentile).
        IReadOnlyList<int> integers = ToChannelVector(catalogs[0], channels);
        SignatureExposureBootstrap replicates = BootstrapExposureReplicates(
            integers, references, c.Replicates, c.Seed, BootstrapResampling.Binomial, RandomStream.NumPyRandomState);
        IReadOnlyList<ExposureConfidenceInterval> intervals = BootstrapExposures(
            integers, references, c.Replicates, 0.95, c.Seed, BootstrapResampling.Binomial,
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
