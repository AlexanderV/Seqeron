using System.Globalization;
using static Seqeron.Genomics.Oncology.OncologyAnalyzer;

namespace Seqeron.Genomics.Tests.Fuzzing;

/// <summary>
/// Extreme and damaged inputs for the parts of the signature chain that were added to ONCO-SIG-001 to -004: the greedy fit of deconstructSigs, the trinucleotide factors, the matrix reader, the
/// context catalogs, assignment and decomposition, and the resampling. Allowed are a finite result or the documented exceptions. The values are 0, tiny, huge, equal, negative, infinite and NaN.
/// </summary>
[TestFixture]
[Category("Fuzzing")]
[Category("Oncology")]
public class OncologySignatureGreedyFuzzTests
{
    private static readonly IReadOnlyList<string> Channels = EnumerateSbs96Channels();

    private static double Value(Random random, bool isValid) => random.Next(isValid ? 6 : 9) switch
    {
        0 or 1 => 0.0,
        2 => 1.0,
        3 => random.Next(1, 1_000_000),
        4 => random.NextDouble() * 1e-12,
        5 => random.NextDouble(),
        6 => -random.NextDouble(),
        7 => double.PositiveInfinity,
        _ => double.NaN,
    };

    /// <summary>Weights that add up to 1, except when they are all 0 or an invalid value is among them.</summary>
    private static double[] Profile(Random random, int channels, bool isValid)
    {
        double[] weights = [.. Enumerable.Range(0, channels).Select(_ => Value(random, isValid: true))];
        double sum = weights.Sum();
        weights = [.. weights.Select(w => sum > 0.0 ? w / sum : w)];
        if (!isValid)
        {
            weights[random.Next(channels)] = Value(random, isValid: false);
        }

        return weights;
    }

    [Test]
    public void FitSignaturesGreedy_ExtremeValues_GivesFiniteWeightsOrADocumentedException()
    {
        int accepted = TextFuzzing.CountAccepted(2000, (random, _) =>
        {
            bool isValid = random.Next(3) > 0;
            double[][] signatures = [.. Enumerable.Range(0, random.Next(1, 6)).Select(_ => Profile(random, 96, isValid))];
            double[] counts = [.. Enumerable.Range(0, 96).Select(_ => Value(random, isValid || random.Next(96) > 0))];
            GreedySignatureFitResult fit = FitSignaturesGreedy(ToLabelledCatalog(counts, Channels), signatures, Enum.GetValues<TrinucleotideNormalization>()[random.Next(5)], signaturesLimit: random.Next(3) == 0 ? random.Next(0, 4) : null,
                signatureCutoff: random.Next(3) == 0 ? random.NextDouble() : DefaultGreedySignatureCutoff);
            Assert.That(fit.Weights.Concat(fit.Product).Concat(fit.Diff).Concat(fit.Tumor).Append(fit.Unknown), Is.All.Matches<double>(double.IsFinite));
            Assert.That(fit.Weights, Is.All.GreaterThanOrEqualTo(0.0));
        }, typeof(ArgumentException), typeof(InvalidOperationException));
        Assert.That(accepted, Is.InRange(500, 1950));
    }

    [Test]
    public void NormalizeToTrinucleotideFrequencies_AnyLabelsAndFactors_GivesFractionsOrAnArgumentException()
    {
        int accepted = TextFuzzing.CountAccepted(3000, (random, mutator) =>
        {
            bool isValid = random.Next(3) > 0;
            Dictionary<string, double> catalog = [];
            foreach (string channel in Channels.Where(_ => random.Next(3) > 0))
            {
                catalog[random.Next(isValid ? int.MaxValue : 40) == 0 ? mutator.Line(channel) : channel] = Value(random, isValid || random.Next(96) > 0);
            }

            IReadOnlyDictionary<string, double> result = random.Next(2) == 0 ? NormalizeToTrinucleotideFrequencies(catalog, Enum.GetValues<TrinucleotideNormalization>()[random.Next(5)])
                : NormalizeToTrinucleotideFrequencies(catalog, ExomeTrinucleotideCounts.Where(_ => isValid || random.Next(32) > 0).ToDictionary(x => x.Key, x => isValid || random.Next(32) > 0 ? 1.0 / x.Value : Value(random, isValid: false)));
            Assert.That(result.Keys, Is.EquivalentTo(catalog.Keys));
            Assert.That(result.Values, Is.All.InRange(0.0, 1.0));
            Assert.That(result.Values.Sum(), Is.EqualTo(1.0).Within(1e-9));
        }, typeof(ArgumentException));
        Assert.That(accepted, Is.InRange(1500, 2950));
    }

    [Test]
    public void ReadSignatureMatrix_DamagedLines_GivesCompleteColumnsOrAFormatException()
    {
        string[] lines = ["Type\tSBS1\tSBS2", .. Channels.Select((c, i) => string.Create(CultureInfo.InvariantCulture, $"{c}\t{(i + 1) / 4656.0}\t{1 / 96.0}"))];
        int accepted = TextFuzzing.CountAccepted(3000, (random, mutator) =>
        {
            IReadOnlyList<string> damaged = random.Next(2) == 0 ? mutator.Lines(lines, 0.02) : [.. lines.Select(l => random.Next(200) == 0 ? mutator.Line(l) : l)];
            IReadOnlyList<LabelledSignatureColumn> columns = ReadSignatureMatrix(damaged);
            Assert.That(columns, Is.Not.Empty);
            Assert.That(columns.Select(c => c.Values.Count), Is.All.EqualTo(damaged.Count(l => l.Length > 0 && l[0] != '#') - 1), "every line but the header is a channel of its own");
            Assert.That(columns, Is.All.Matches<LabelledSignatureColumn>(c => c.Values.Keys.SequenceEqual(columns[0].Values.Keys)));
        }, typeof(FormatException));
        Assert.That(accepted, Is.InRange(500, 2950));
        Assert.Throws<ArgumentException>(() => ReadSignatureMatrix(["Type\tSBS1", null!]));
    }

    [Test]
    public void BuildContextCatalogs_AnyVariants_CountOrReportEveryBase()
    {
        string[] alleles = ["A", "C", "G", "T", "AC", "GT", "CG", "", "-", "N", "a", "A,T", "ACG", ".", "*", "A-"];
        int counted = 0;
        int accepted = TextFuzzing.CountAccepted(3000, (random, mutator) =>
        {
            string genome = new(random.GetItems("ACGTacgtN".AsSpan(), random.Next(0, 60)));
            (string, int, string, string)[] variants = [.. Enumerable.Range(0, random.Next(0, 40)).Select(_ =>
            {
                int position = random.Next(10) == 0 ? random.GetItems([int.MinValue, -1, 0, int.MaxValue], 1)[0] : random.Next(-2, genome.Length + 5);
                string reference = position >= 1 && position <= genome.Length && random.Next(2) == 0 ? genome[(position - 1)..position].ToUpperInvariant() : alleles[random.Next(alleles.Length)];
                return (random.Next(10) == 0 ? mutator.Line("1") : "1", position, reference, alleles[random.Next(alleles.Length)]);
            })];
            Sbs1536CatalogBuild all = Build1536ContextCatalog(variants, Reference);
            Sbs96CatalogBuild inner = Build96ContextCatalog(variants, Reference);
            Assert.That((inner.Substitutions, inner.Skipped.Count), Is.EqualTo((all.Substitutions, all.Skipped.Count)));
            Assert.That(all.Substitutions, Is.EqualTo(all.Catalog.Values.Sum()));
            Assert.That(all.Classified.Count + all.Skipped.Count, Is.InRange(variants.Length, 2 * variants.Length));
            counted += all.Substitutions;

            string? Reference(string contig, long start, long end) => contig != "1" ? null : start > genome.Length || end < 1 ? "" : genome[(int)(Math.Max(1, start) - 1)..(int)Math.Min(end, genome.Length)];
        });
        Assert.That(accepted, Is.EqualTo(3000));
        Assert.That(counted, Is.GreaterThan(1000));
    }

    [Test]
    public void DecomposeAndAssignSignatures_ExtremeValues_GivesWholeNumbersOrAnArgumentException()
    {
        int accepted = TextFuzzing.CountAccepted(600, (random, _) =>
        {
            bool isValid = random.Next(3) > 0;
            int channels = random.Next(3) == 0 ? 96 : random.Next(1, 12), samples = random.Next(1, 4);
            NamedSignature[] deNovo = [.. Enumerable.Range(0, random.Next(1, 3)).Select(i => new NamedSignature("SBS96" + (char)('A' + i), Profile(random, channels, isValid)))];
            NamedSignature[] references = [.. Enumerable.Range(1, random.Next(1, 6)).Select(i => new NamedSignature("SBS" + i, Profile(random, channels, isValid)))];
            double[][] counts = [.. Enumerable.Range(0, channels).Select(_ => Enumerable.Range(0, samples).Select(_ => (double)(random.Next(3) == 0 ? 0 : random.Next(1, 5000))).ToArray())];
            SignatureAttribution result = DecomposeAndAssignSignatures(counts, deNovo, references);
            foreach (SignatureAssignment assignment in new[] { result.DeNovo, result.Decomposed })
            {
                Assert.That(assignment.Exposures.SelectMany(e => e), Is.All.Matches<double>(x => x == Math.Truncate(x)));
                for (int s = 0; s < samples; s++)
                {
                    Assert.That(assignment.Exposures.Sum(e => e[s]), Is.LessThanOrEqualTo(counts.Sum(row => row[s])));
                }
            }
        }, typeof(ArgumentException));
        Assert.That(accepted, Is.InRange(200, 590));
    }

    [Test]
    public void ResampleCatalogs_ExtremeCounts_GivesWholeNumbersOrAnArgumentException()
    {
        int accepted = TextFuzzing.CountAccepted(2000, (random, _) =>
        {
            bool isValid = random.Next(3) > 0;
            double[] catalog = [.. Enumerable.Range(0, random.Next(1, 20)).Select(_ => Value(random, isValid))];
            RandomStream stream = Enum.GetValues<RandomStream>()[random.Next(4)];
            BootstrapResampling scheme = new[] { BootstrapResampling.Multinomial, BootstrapResampling.Poisson, BootstrapResampling.Binomial }[random.Next(3)];
            IReadOnlyList<IReadOnlyList<double>> replicates = ResampleCatalogs(catalog, random.Next(0, 4), random.Next(-1, 1000), scheme, stream);
            Assert.That(replicates.SelectMany(r => r), Is.All.Matches<double>(x => x >= 0.0 && x == Math.Truncate(x)));
            Assert.That(replicates, Is.All.Matches<IReadOnlyList<double>>(r => r.Count == catalog.Length));
        }, typeof(ArgumentException));
        Assert.That(accepted, Is.InRange(500, 1900));
    }
}
