using FsCheck;
using static Seqeron.Genomics.Oncology.OncologyAnalyzer;

namespace Seqeron.Genomics.Tests.Properties;

/// <summary>
/// Properties of the mutational signatures (ONCO-SIG-001 to -004) that hold for every input by the definition of the methods:
/// <list type="bullet">
/// <item>SigProfilerMatrixGenerator: a substitution is counted by the pyrimidine of the pair, so both strands of the genome give the same catalog, and the SBS-96 channel is the inner part of the SBS-1536 channel.</item>
/// <item>deconstructSigs: the counts are divided by their sum first, and <c>unknown</c> is 1 minus the weights; the factors of <c>exome2genome</c> and <c>genome2exome</c> are reciprocals.</item>
/// <item>SigProfilerExtractor and SigProfilerAssignment: signatures add up to 1, activities are whole numbers that <c>roundConserveSum</c> brings to the total of the sample, and samples are treated one by one.</item>
/// <item>Lee and Seung 2001, theorems 1 and 2: no update raises the objective. Kuhn 1955: no other assignment of the references has a larger sum of the cosines.</item>
/// <item>NumPy: numbers come from one stream in the order of the calls. Singular value decomposition: orthonormal vectors whose products give the matrix.</item>
/// </list>
/// </summary>
[TestFixture]
[Category("Property")]
[Category("Oncology")]
public class OncologySignatureProperties
{
    private static readonly IReadOnlyList<string> Sbs96 = EnumerateSbs96Channels();

    private static double[][] Profiles(Random random, int count, int channels) => [.. Enumerable.Range(0, count).Select(_ =>
    {
        // Few large and many small weights, as in the signatures of COSMIC.
        double[] weights = [.. Enumerable.Range(0, channels).Select(_ => Math.Pow(random.NextDouble(), 6) + 1e-4)];
        double sum = weights.Sum();
        return Array.ConvertAll(weights, w => w / sum);
    })];

    /// <summary>Counts of samples that are mixtures of the profiles, one row per channel.</summary>
    private static double[][] Counts(Random random, double[][] profiles, int samples)
    {
        double[][] exposures = [.. Enumerable.Range(0, samples).Select(_ => profiles.Select(_ => random.Next(3) == 0 ? 0.0 : random.Next(20, 3000)).ToArray())];
        return [.. Enumerable.Range(0, profiles[0].Length).Select(c => exposures.Select(e => Math.Round(e.Zip(profiles, (x, p) => x * p[c]).Sum() * (0.7 + (0.6 * random.NextDouble())))).ToArray())];
    }

    private static NamedSignature[] Named(double[][] profiles, string prefix) => [.. profiles.Select((p, i) => new NamedSignature($"{prefix}{i + 1}", p))];

    private static IEnumerable<double> Column(IReadOnlyList<IReadOnlyList<double>> rows, int column) => rows.Select(r => r[column]);

    [FsCheck.NUnit.Property(MaxTest = 200)]
    public Property BuildContextCatalogs_BothStrands_GiveTheSameCatalogs() => RandomSeeds.ForAll(seed =>
    {
        var random = new Random(seed);
        string genome = string.Concat(Enumerable.Range(0, random.Next(20, 120)).Select(_ => "ACGTACGTACGTACGTACGTN"[random.Next(21)])), opposite = DnaSequence.GetReverseComplementString(genome);
        (string Contig, int Position, string ReferenceAllele, string AlternateAllele)[] variants = [.. Enumerable.Range(0, random.Next(1, 80)).Select(_ =>
        {
            int length = random.Next(4) == 0 ? 2 : 1, position = random.Next(1, genome.Length - length + 2);
            string reference = genome.Substring(position - 1, length), alternate = string.Concat(reference.Select(_ => "ACGT"[random.Next(4)]));
            return (random.Next(20) == 0 ? "other" : "1", position, random.Next(15) == 0 ? alternate : reference, alternate);
        })];
        Sbs1536CatalogBuild all = Build1536ContextCatalog(variants, Reader(genome));
        Sbs96CatalogBuild inner = Build96ContextCatalog(variants, Reader(genome));
        Assert.That(Entries(CollapseToSbs96(all.Catalog)), Is.EqualTo(Entries(inner.Catalog)));
        Assert.That((inner.Substitutions, inner.Classified), Is.EqualTo((all.Substitutions, all.Classified)));
        Assert.That((all.Catalog.Values.Sum(), all.SkippedByReason.Values.Sum()), Is.EqualTo((all.Classified.Count, all.Skipped.Count)));

        Sbs1536CatalogBuild mirrored = Build1536ContextCatalog(variants.Select(v => (v.Contig, genome.Length + 2 - v.Position - v.ReferenceAllele.Length, DnaSequence.GetReverseComplementString(v.ReferenceAllele), DnaSequence.GetReverseComplementString(v.AlternateAllele))), Reader(opposite));
        Assert.That(Entries(mirrored.Catalog), Is.EqualTo(Entries(all.Catalog)));
        Assert.That(Entries(Build1536ContextCatalog(variants, Reader(genome.ToLowerInvariant())).Catalog), Is.EqualTo(Entries(all.Catalog)), "soft-masked bases");

        static (string, int)[] Entries(IReadOnlyDictionary<string, int> catalog) => [.. catalog.Select(x => (x.Key, x.Value)).OrderBy(x => x.Key, StringComparer.Ordinal)];

        static Func<string, long, long, string?> Reader(string sequence) => (contig, start, end) =>
            contig != "1" ? null : sequence[(int)Math.Clamp(start - 1, 0, sequence.Length)..(int)Math.Clamp(end, 0, sequence.Length)];
    });

    [FsCheck.NUnit.Property(MaxTest = 200)]
    public Property FitSignaturesGreedy_Counts_DependOnTheFractionsOnly() => RandomSeeds.ForAll(seed =>
    {
        var random = new Random(seed);
        double[][] profiles = Profiles(random, random.Next(2, 9), 96);
        double[] counts = [.. Column(Counts(random, profiles, 1), 0)];
        if (counts.Sum() == 0.0)
        {
            return;
        }

        TrinucleotideNormalization method = Enum.GetValues<TrinucleotideNormalization>()[random.Next(5)];
        int? limit = random.Next(2) == 0 ? null : random.Next(1, 5);
        GreedySignatureFitResult fit;
        try
        {
            fit = FitSignaturesGreedy(ToLabelledCatalog(counts, Sbs96), profiles, method, signaturesLimit: limit);
        }
        catch (InvalidOperationException)
        {
            // Every signature has a peak that the sample lacks.
            return;
        }

        Assert.That(fit.Weights, Is.All.GreaterThanOrEqualTo(0.0).And.All.LessThanOrEqualTo(1.0 + 1e-12));
        Assert.That(fit.Weights.Where(w => w != 0.0), Is.All.GreaterThanOrEqualTo(DefaultGreedySignatureCutoff));
        Assert.That(fit.Weights.Sum() + fit.Unknown, Is.EqualTo(1.0).Within(1e-12));
        Assert.That(fit.Weights.Count(w => w != 0.0), Is.LessThanOrEqualTo(limit ?? profiles.Length));
        Assert.That(fit.Tumor.Sum(), Is.EqualTo(1.0).Within(1e-12));
        for (int c = 0; c < 96; c++)
        {
            Assert.That(fit.Product[c], Is.EqualTo(fit.Weights.Select((w, j) => w * profiles[j][c]).Sum()).Within(1e-12));
            Assert.That(fit.Tumor[c] - fit.Product[c], Is.EqualTo(fit.Diff[c]).Within(1e-12));
        }

        // A power of two changes no digit of the counts.
        GreedySignatureFitResult scaled = FitSignaturesGreedy(ToLabelledCatalog([.. counts.Select(x => x * 1024.0)], Sbs96), profiles, method, signaturesLimit: limit);
        Assert.That(scaled.Weights, Is.EqualTo(fit.Weights));

        // Labels decide, not positions.
        LabelledSignatureColumn[] labelled = [.. profiles.Select((p, i) => new LabelledSignatureColumn($"S{i}", Shuffled(random, p)))];
        Assert.That(FitSignaturesGreedy(Shuffled(random, counts), labelled, method, signaturesLimit: limit).Weights, Is.EqualTo(fit.Weights));
    });

    private static Dictionary<string, double> Shuffled(Random random, IReadOnlyList<double> values) =>
        Sbs96.Zip(values).OrderBy(_ => random.Next()).ToDictionary(x => x.First, x => x.Second, StringComparer.Ordinal);

    [FsCheck.NUnit.Property(MaxTest = 200)]
    public Property NormalizeToTrinucleotideFrequencies_ExomeToGenomeAndBack_IsTheCatalog() => RandomSeeds.ForAll(seed =>
    {
        var random = new Random(seed);
        IReadOnlyDictionary<string, double> catalog = ToLabelledCatalog([.. Enumerable.Range(0, 96).Select(i => i == 0 ? 1.0 : random.Next(200))], Sbs96);
        IReadOnlyDictionary<string, double> plain = NormalizeToTrinucleotideFrequencies(catalog);
        foreach ((TrinucleotideNormalization there, TrinucleotideNormalization back) in new[]
        {
            (TrinucleotideNormalization.ExomeToGenome, TrinucleotideNormalization.GenomeToExome), (TrinucleotideNormalization.GenomeToExome, TrinucleotideNormalization.ExomeToGenome),
        })
        {
            IReadOnlyDictionary<string, double> result = NormalizeToTrinucleotideFrequencies(NormalizeToTrinucleotideFrequencies(catalog, there), back);
            Assert.That(result.Values.Sum(), Is.EqualTo(1.0).Within(1e-12));
            Assert.That(result.Keys.Select(k => result[k] - plain[k]), Is.All.EqualTo(0.0).Within(1e-13));
        }

        // Exome followed by the division by the genome is the way from exome to genome with the reciprocal order.
        IReadOnlyDictionary<string, double> exome = NormalizeToTrinucleotideFrequencies(catalog, TrinucleotideNormalization.Exome), genome = NormalizeToTrinucleotideFrequencies(catalog, TrinucleotideNormalization.Genome);
        IReadOnlyDictionary<string, double> fromGenome = NormalizeToTrinucleotideFrequencies(genome, TrinucleotideNormalization.ExomeToGenome);
        Assert.That(exome.Keys.Select(k => exome[k] - fromGenome[k]), Is.All.EqualTo(0.0).Within(1e-13));
    });

    [FsCheck.NUnit.Property(MaxTest = 100)]
    public Property ExtractSignatures_RandomMixtures_AreDistributionsAndNoUpdateRaisesTheObjective() => RandomSeeds.ForAll(seed =>
    {
        var random = new Random(seed);
        int channels = random.Next(6, 40), samples = random.Next(3, 12), rank = random.Next(1, Math.Min(5, samples + 1));
        double[][] counts = Counts(random, Profiles(random, rank + 1, channels), samples);
        NmfObjective objective = random.Next(2) == 0 ? NmfObjective.Frobenius : NmfObjective.KullbackLeibler;
        NmfInitialization start = Enum.GetValues<NmfInitialization>()[random.Next(5)];
        int runSeed = random.Next();
        if (counts.All(r => r.All(x => x == 0.0)))
        {
            return;
        }

        SignatureExtractionResult result = ExtractSignatures(counts, rank, objective, 60, 0.0, runSeed, start);
        double scale = counts.Sum(r => r.Sum(x => x * x));
        Assert.That(result.ObjectiveHistory.Zip(result.ObjectiveHistory.Skip(1)).Where(x => x.Second > x.First + (1e-12 * scale)), Is.Empty);
        Assert.That(result.Signatures.Select(s => s.Sum()).Where(s => s != 0.0), Is.All.EqualTo(1.0).Within(1e-9));
        Assert.That(result.Signatures.Concat(result.Exposures).SelectMany(x => x), Is.All.GreaterThanOrEqualTo(0.0));
        SignatureExtractionResult again = ExtractSignatures(counts, rank, objective, 60, 0.0, runSeed, start);
        Assert.That(again.Signatures, Is.EqualTo(result.Signatures));
        Assert.That(again.Exposures, Is.EqualTo(result.Exposures));
    });

    [FsCheck.NUnit.Property(MaxTest = 100)]
    public Property ExtractSignatures_NndsvdStart_SamplesInAnotherOrderHaveTheirExposures() => RandomSeeds.ForAll(seed =>
    {
        var random = new Random(seed);
        int samples = random.Next(4, 10), rank = random.Next(2, 4);
        double[][] counts = [.. Counts(random, Profiles(random, rank, 24), samples).Select(row => row.Select(x => x + random.Next(1, 40)).ToArray())];
        int[] order = [.. Enumerable.Range(0, samples).OrderBy(_ => random.Next())];
        NmfObjective objective = random.Next(2) == 0 ? NmfObjective.Frobenius : NmfObjective.KullbackLeibler;
        SignatureExtractionResult result = ExtractSignatures(counts, rank, objective, 20, 0.0, initialization: NmfInitialization.NndsvdAverage);
        SignatureExtractionResult permuted = ExtractSignatures([.. counts.Select(row => order.Select(s => row[s]).ToArray())], rank, objective, 20, 0.0, initialization: NmfInitialization.NndsvdAverage);
        for (int k = 0; k < rank; k++)
        {
            Assert.That(permuted.Signatures[k].Zip(result.Signatures[k], (a, b) => a - b), Is.All.EqualTo(0.0).Within(1e-7));
            Assert.That(permuted.Exposures[k].Select((x, i) => (x - result.Exposures[k][order[i]]) / 1000.0), Is.All.EqualTo(0.0).Within(1e-7));
        }
    });

    [FsCheck.NUnit.Property(MaxTest = 200)]
    public Property NndsvdFactors_RandomMatrices_AreNonNegativeAndNeedNoSeed() => RandomSeeds.ForAll(seed =>
    {
        var random = new Random(seed);
        double[][] v = Matrix(random, random.Next(2, 12), random.Next(2, 12), () => random.Next(4) == 0 ? 0.0 : random.Next(1, 500));
        int rank = random.Next(1, Math.Min(v.Length, v[0].Length) + 1);
        foreach (NmfInitialization start in new[] { NmfInitialization.Nndsvd, NmfInitialization.NndsvdAverage })
        {
            (double[][] w, double[][] h) = NndsvdFactors(v, rank, start, () => throw new InvalidOperationException("This start needs no random number."));
            Assert.That(w.Concat(h).SelectMany(x => x), Is.All.GreaterThanOrEqualTo(0.0).And.All.Not.NaN);
            (double[][] w2, double[][] h2) = NndsvdFactors(v, rank, start, () => 0.5);
            Assert.That(w2, Is.EqualTo(w));
            Assert.That(h2, Is.EqualTo(h));
        }

        var stream = new Random(seed);
        (double[][] w3, double[][] h3) = NndsvdFactors(v, rank, NmfInitialization.NndsvdMinimum, stream.NextDouble);
        double smallest = v.SelectMany(x => x).Where(x => x > 0.0).DefaultIfEmpty(0.0).Min();
        Assert.That(w3.Concat(h3).SelectMany(x => x), Is.All.GreaterThanOrEqualTo(smallest));
    });

    private static double[][] Matrix(Random random, int rows, int columns, Func<double> value) => [.. Enumerable.Range(0, rows).Select(_ => Enumerable.Range(0, columns).Select(_ => value()).ToArray())];

    [FsCheck.NUnit.Property(MaxTest = 300)]
    public Property SingularValueDecomposition_RandomMatrices_IsOrthonormalAndGivesTheMatrix() => RandomSeeds.ForAll(seed =>
    {
        var random = new Random(seed);
        double magnitude = Math.Pow(10.0, random.Next(-6, 7));
        double[][] a = Matrix(random, random.Next(1, 10), random.Next(1, 10), () => random.Next(4) == 0 ? 0.0 : ((random.NextDouble() * 2.0) - 1.0) * magnitude);
        if (random.Next(3) == 0 && a.Length > 1)
        {
            a[^1] = [.. a[0].Select(x => 2.0 * x)]; // a lower rank
        }

        SingularValueDecomposition.Result svd = SingularValueDecomposition.Compute(a);
        double tolerance = 1e-12 * magnitude * a.Length * a[0].Length;
        Assert.That(svd.Values, Has.Count.EqualTo(Math.Min(a.Length, a[0].Length)));
        Assert.That(svd.Values, Is.Ordered.Descending.And.All.GreaterThanOrEqualTo(0.0));
        for (int i = 0; i < a.Length; i++)
        {
            for (int j = 0; j < a[0].Length; j++)
            {
                Assert.That(svd.Values.Select((s, k) => s * svd.Left[k][i] * svd.Right[k][j]).Sum(), Is.EqualTo(a[i][j]).Within(tolerance));
            }
        }

        foreach (IReadOnlyList<double[]> vectors in new[] { svd.Left, svd.Right })
        {
            for (int k = 0; k < svd.Values.Count; k++)
            {
                for (int l = 0; l <= k; l++)
                {
                    double expected = k == l && svd.Values[k] > 0.0 ? 1.0 : 0.0;
                    Assert.That(vectors[k].Zip(vectors[l], (x, y) => x * y).Sum(), Is.EqualTo(expected).Within(1e-9));
                }
            }
        }

        SingularValueDecomposition.Result transposed = SingularValueDecomposition.Compute([.. Enumerable.Range(0, a[0].Length).Select(j => a.Select(row => row[j]).ToArray())]);
        Assert.That(transposed.Values.Zip(svd.Values, (x, y) => x - y), Is.All.EqualTo(0.0).Within(tolerance));
    });

    [FsCheck.NUnit.Property(MaxTest = 300)]
    public Property MatchToReferenceSignatures_OneToOne_HasTheLargestSumOfAllAssignments() => RandomSeeds.ForAll(seed =>
    {
        var random = new Random(seed);
        double[][] extracted = Profiles(random, random.Next(1, 6), 8), references = Profiles(random, random.Next(1, 7), 8);
        IReadOnlyList<SignatureMatch> matches = MatchToReferenceSignatures(extracted, references, oneToOne: true), nearest = MatchToReferenceSignatures(extracted, references);
        SignatureMatch[] matched = [.. matches.Where(m => m.ReferenceIndex >= 0)];
        Assert.That(matches.Select(m => m.ExtractedIndex), Is.EqualTo(Enumerable.Range(0, extracted.Length)));
        Assert.That(matched.Select(m => m.ReferenceIndex), Is.Unique);
        Assert.That(matched, Has.Length.EqualTo(Math.Min(extracted.Length, references.Length)));
        Assert.That(matched.Select(m => m.CosineSimilarity - Cosine(extracted[m.ExtractedIndex], references[m.ReferenceIndex])), Is.All.EqualTo(0.0).Within(1e-12));
        Assert.That(matched.Select(m => nearest[m.ExtractedIndex].CosineSimilarity - m.CosineSimilarity), Is.All.GreaterThanOrEqualTo(-1e-12));
        Assert.That(matched.Sum(m => m.CosineSimilarity), Is.EqualTo(Best(0, 0, extracted.Length - matched.Length)).Within(1e-12));

        // The best sum by trying all assignments; `left` signatures may stay without a reference.
        double Best(int i, int used, int left) => i == extracted.Length ? 0.0
            : Enumerable.Range(0, references.Length).Where(j => (used & (1 << j)) == 0).Select(j => Cosine(extracted[i], references[j]) + Best(i + 1, used | (1 << j), left))
                .Append(left > 0 ? Best(i + 1, used, left - 1) : double.NegativeInfinity).Max();

        static double Cosine(double[] a, double[] b) => a.Zip(b, (x, y) => x * y).Sum() / Math.Sqrt(a.Sum(x => x * x) * b.Sum(x => x * x));
    });

    [FsCheck.NUnit.Property(MaxTest = 60)]
    public Property DecomposeAndAssignSignatures_RandomMixtures_AssignWholeMutationsSampleBySample() => RandomSeeds.ForAll(seed =>
    {
        var random = new Random(seed);
        double[][] profiles = Profiles(random, random.Next(4, 9), 96);
        NamedSignature[] references = Named(profiles, "SBS");
        double[][] deNovoProfiles = [.. Enumerable.Range(0, random.Next(1, 4)).Select(_ => Mix(random.Next(profiles.Length), random.Next(profiles.Length), random.NextDouble()))];
        NamedSignature[] deNovo = Named(deNovoProfiles, "SBS96");
        double[][] counts = Counts(random, deNovoProfiles, random.Next(1, 6));
        int samples = counts[0].Length;
        string excluded = references[random.Next(references.Length)].Name;
        var options = new SignatureAssignmentOptions { ExcludedSignatures = random.Next(2) == 0 ? [] : [excluded] };
        SignatureAttribution result = DecomposeAndAssignSignatures(counts, deNovo, references, options);

        Assert.That(result.DeNovo.Signatures.Select(s => s.Name), Is.EqualTo(deNovo.Select(s => s.Name)));
        string[] allowed = [.. references.Select(s => s.Name).Except(options.ExcludedSignatures), .. result.Decomposition.Decompositions.Where(d => d.IsNovel).Select(d => d.Name)];
        Assert.That(result.Decomposed.Signatures.Select(s => s.Name), Is.Unique.And.SubsetOf(allowed));
        foreach (SignatureDecomposition d in result.Decomposition.Decompositions)
        {
            Assert.That(d.Contributions.Select(c => c.Percentage), Is.All.GreaterThan(0.0));
            Assert.That(d.Contributions.Sum(c => c.Percentage), Is.EqualTo(100.0).Within(0.005 * d.Contributions.Count));
            Assert.That(d.Contributions.Select(c => c.Name), Is.Unique.And.SubsetOf(allowed));
        }

        foreach (SignatureAssignment assignment in new[] { result.DeNovo, result.Decomposed })
        {
            for (int s = 0; s < samples; s++)
            {
                double total = Column(counts, s).Sum();
                double[] activities = [.. Column(assignment.Exposures, s)];
                Assert.That(activities, Is.All.Matches<double>(x => x == Math.Truncate(x)));
                if (total >= activities.Length)
                {
                    Assert.That(activities, Is.All.GreaterThanOrEqualTo(0.0));
                }

                // The values of the first pass are cut to whole numbers, each by less than 1.
                Assert.That(total - activities.Sum(), Is.InRange(0.0, activities.Length));
                foreach (IReadOnlyList<double> row in assignment.GetMutationTypeProbabilities(s).Where(row => !row.Any(double.IsNaN)))
                {
                    Assert.That(row.Sum(), Is.EqualTo(1.0).Within(1e-12));
                    Assert.That(total < activities.Length || row.All(p => p is >= 0.0 and <= 1.0));
                }
            }
        }

        int[] order = [.. Enumerable.Range(0, samples).OrderBy(_ => random.Next())];
        SignatureAttribution permuted = DecomposeAndAssignSignatures([.. counts.Select(row => order.Select(s => row[s]).ToArray())], deNovo, references, options);
        Assert.That(permuted.DeNovo.Exposures, Is.EqualTo(result.DeNovo.Exposures.Select(row => order.Select(s => row[s]).ToArray())));
        Assert.That(permuted.Decomposed.Exposures, Is.EqualTo(result.Decomposed.Exposures.Select(row => order.Select(s => row[s]).ToArray())));

        double[] Mix(int a, int b, double share) => [.. profiles[a].Zip(profiles[b], (x, y) => (share * x) + ((1.0 - share) * y))];
    });

    [FsCheck.NUnit.Property(MaxTest = 40)]
    public Property OverloadsWithLabels_ShuffledCatalogs_GiveTheResultOfTheMatrix() => RandomSeeds.ForAll(seed =>
    {
        var random = new Random(seed);
        double[][] profiles = Profiles(random, 5, 96);
        double[][] counts = Counts(random, profiles, 5);
        string[] ordinal = [.. Sbs96.Order(StringComparer.Ordinal)];
        int[] rows = [.. ordinal.Select(c => Sbs96.ToList().IndexOf(c))];
        double[][] sorted = [.. rows.Select(i => counts[i])];
        double[][] sortedProfiles = [.. profiles.Select(p => rows.Select(i => p[i]).ToArray())];
        Dictionary<string, double>[] catalogs = [.. Enumerable.Range(0, 5).Select(s => Shuffled(random, [.. Column(counts, s)]))];
        LabelledSignatureColumn[] labelled = [.. profiles.Select((p, i) => new LabelledSignatureColumn($"SBS{i + 1}", Shuffled(random, p)))];

        SignatureFitResult fit = FitSignatures(catalogs[0], labelled), byPosition = FitSignatures([.. Column(sorted, 0)], sortedProfiles);
        Assert.That(fit.Exposures, Is.EqualTo(byPosition.Exposures));
        Assert.That(fit.Reconstruction, Is.EqualTo(byPosition.Reconstruction));

        SignatureExtractionResult extracted = ExtractSignatures(catalogs, 2, maxIterations: 30), fromMatrix = ExtractSignatures(sorted, 2, maxIterations: 30);
        Assert.That(extracted.Channels, Is.EqualTo(ordinal));
        Assert.That(extracted.Signatures, Is.EqualTo(fromMatrix.Signatures));
        Assert.That(extracted.Exposures, Is.EqualTo(fromMatrix.Exposures));

        SignatureAssignment assigned = AssignSignatures(catalogs, labelled), assignedByPosition = AssignSignatures(sorted, Named(sortedProfiles, "SBS"));
        Assert.That(assigned.Exposures, Is.EqualTo(assignedByPosition.Exposures));
        Assert.That(assigned.SampleFits, Is.EqualTo(assignedByPosition.SampleFits));
    });

    [FsCheck.NUnit.Property(MaxTest = 12)]
    public Property SelectRank_OneSeed_GivesOneResultWithTheTotalsOfTheSamples() => RandomSeeds.ForAll(seed =>
    {
        var random = new Random(seed);
        double[][] counts = [.. Counts(random, Profiles(random, 2, 16), 6).Select(row => row.Select(x => x + 1.0).ToArray())];
        int runSeed = random.Next();
        RandomStream stream = Enum.GetValues<RandomStream>()[random.Next(4)];
        RankSelectionResult first = Select(), second = Select();
        Assert.That(second.SelectedRank, Is.EqualTo(first.SelectedRank));
        Assert.That(second.PerRank, Is.EqualTo(first.PerRank));
        Assert.That(first.PerRank.Select(r => r.Rank), Is.EqualTo(new[] { 1, 2, 3 }));
        foreach ((RankSolution a, RankSolution b) in first.Solutions.Zip(second.Solutions))
        {
            Assert.That(b.Signatures, Is.EqualTo(a.Signatures));
            Assert.That(b.Exposures, Is.EqualTo(a.Exposures));
            Assert.That(a.Signatures.Select(s => s.Sum()), Is.All.EqualTo(1.0).Within(1e-9));
            Assert.That(a.Exposures.Select(e => e.Sum()), Is.Ordered.Descending);
            for (int s = 0; s < first.SampleIndices.Count; s++)
            {
                Assert.That(Column(a.Exposures, s).Sum(), Is.EqualTo(Column(counts, first.SampleIndices[s]).Sum()));
            }
        }

        RankSelectionResult Select() => SelectRank(counts, 1, 3, runs: 4, maxIterations: 60, seed: runSeed, stream: stream);
    });

    [FsCheck.NUnit.Property(MaxTest = 200)]
    public Property ResampleCatalogs_MoreReplicates_ContinueTheStream() => RandomSeeds.ForAll(seed =>
    {
        var random = new Random(seed);
        int[] catalog = [.. Enumerable.Range(0, random.Next(1, 12)).Select(i => i == 0 ? 1 : random.Next(4) == 0 ? 0 : random.Next(1, 300))];
        int total = catalog.Sum(), fewer = random.Next(1, 4);
        foreach (RandomStream stream in Enum.GetValues<RandomStream>())
        {
            foreach (BootstrapResampling scheme in new[] { BootstrapResampling.Multinomial, BootstrapResampling.Poisson, BootstrapResampling.Binomial })
            {
                IReadOnlyList<IReadOnlyList<double>> all = ResampleCatalogs(catalog, 5, seed, scheme, stream);
                Assert.That(ResampleCatalogs(catalog, fewer, seed, scheme, stream), Is.EqualTo(all.Take(fewer)), $"{stream} {scheme}");
                Assert.That(ResampleCatalogs([.. catalog.Select(x => (double)x)], 5, seed, scheme, stream), Is.EqualTo(all), "whole numbers as double");
                Assert.That(all.SelectMany(x => x), Is.All.Matches<double>(x => x >= 0.0 && x == Math.Truncate(x)));
                Assert.That(all.SelectMany(r => r.Where((_, i) => catalog[i] == 0)), Is.All.Zero, "no mutation in an empty channel");
                Assert.That(scheme != BootstrapResampling.Multinomial || all.All(r => r.Sum() == total));
                Assert.That(scheme != BootstrapResampling.Binomial || all.All(r => r.All(x => x <= total)));
            }

            // A generator gives its numbers in the order of the calls, whatever the calls in between belong to.
            if (stream != RandomStream.DotNet)
            {
                NumPyRandom one = NumPyRandom.Create(stream, seed), other = NumPyRandom.Create(stream, seed);
                Assert.That(one.Multinomial(total, [0.25, 0.25, 0.5]), Is.EqualTo(other.Multinomial(total, [0.25, 0.25, 0.5])));
                double[] numbers = [.. Enumerable.Range(0, 7).Select(_ => one.NextDouble())];
                Assert.That(numbers, Is.EqualTo(Enumerable.Range(0, 7).Select(_ => other.NextDouble()).ToArray()).And.All.InRange(0.0, 1.0));
                int[] chosen = one.Choice(20, random.Next(1, 21)), shuffled = [.. Enumerable.Range(0, 20)];
                other.Shuffle(shuffled);
                Assert.That(chosen, Is.All.InRange(0, 19));
                Assert.That(shuffled.Order(), Is.EqualTo(Enumerable.Range(0, 20)));
            }
        }
    });

    [FsCheck.NUnit.Property(MaxTest = 100)]
    public Property RefitExposures_RandomMixtures_KeepTheNumberOfMutations() => RandomSeeds.ForAll(seed =>
    {
        var random = new Random(seed);
        double[][] profiles = Profiles(random, random.Next(1, 7), 24);
        double[] counts = [.. Column(Counts(random, profiles, 1), 0).Select((x, c) => x + (c == 0 ? 1.0 : 0.0))];
        foreach (BootstrapRefit refit in Enum.GetValues<BootstrapRefit>().Where(r => r != BootstrapRefit.NonNegativeLeastSquares))
        {
            IReadOnlyList<double> exposures = RefitExposures(counts, profiles, refit);
            Assert.That(exposures, Is.All.GreaterThanOrEqualTo(0.0), $"{refit}");

            // With few mutations the likelihood can do without any signature.
            bool canBeEmpty = refit is BootstrapRefit.LikelihoodStepwise or BootstrapRefit.LikelihoodRatioMinimalSet;
            Assert.That(exposures.Sum() / counts.Sum(), canBeEmpty && exposures.All(x => x == 0.0) ? Is.Zero : Is.EqualTo(1.0).Within(1e-9), $"{refit}");
        }

        // Of all exposures with this sum those of the constrained least squares have the smallest error.
        double[] best = [.. RefitExposures(counts, profiles)], other = [.. profiles.Select(_ => random.NextDouble())];
        Assert.That(Error(best), Is.LessThanOrEqualTo(Error([.. other.Select(x => x / other.Sum() * counts.Sum())]) + (1e-9 * counts.Sum(x => x * x))));

        double Error(double[] exposures) => counts.Select((x, c) => Math.Pow(x - exposures.Select((e, j) => e * profiles[j][c]).Sum(), 2)).Sum();
    });

    [FsCheck.NUnit.Property(MaxTest = 200)]
    public Property BootstrapExposurePValues_LargerThreshold_IsNoMoreCertain() => RandomSeeds.ForAll(seed =>
    {
        var random = new Random(seed);
        double[][] exposures = Matrix(random, random.Next(1, 5), random.Next(1, 30), () => random.Next(5) == 0 ? 0.0 : random.Next(1, 500));
        double[] thresholds = [.. Enumerable.Range(0, 6).Select(i => i * 0.15)];
        IReadOnlyList<IReadOnlyList<double>> values = BootstrapExposurePValues(exposures, thresholds);
        foreach (IReadOnlyList<double> row in values.Where(r => !double.IsNaN(r[0])))
        {
            Assert.That(row, Is.Ordered.And.All.InRange(0.0, 1.0));
        }

        IReadOnlyList<IReadOnlyList<double>> scaled = BootstrapExposurePValues([.. exposures.Select(r => r.Select((x, b) => x * Math.Pow(2.0, b % 5)).ToArray())], thresholds);
        Assert.That(scaled, Is.EqualTo(values), "only the shares within a replicate count");
    });
}
