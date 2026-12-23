// ONCO-SIG-002 deconstructSigs whichSignatures port (B23 review, WP7, F41). Every expected number was produced by the real
// deconstructSigs 1.9.0 R code (R 4.3 Rscript sourcing R/whichSignatures.R, R/internal.scripts.R, R/golden_section_search.R,
// R/normalize.data.R unchanged, and loading data/signatures.cosmic.rda, tri.counts.{exome,genome}.rda): 225 fits on COSMIC-v2 (30 signatures):
// 25 catalogs x 9 parameter sets (default, signature.cutoff 0.02 / 0.1, tri.counts.method exome / genome /
// exome2genome / genome2exome, signatures.limit = 3, associated = 9 random signatures) plus 24 fits on COSMIC-v3.4 (86 signatures, repo
// TestData): 8 catalogs x 3 (default, cutoff 0.03, exome). Catalogs are random Poisson-like draws of 2-5 mixed signatures.
// TestSpec: tests/TestSpecs/ONCO-SIG-002.md   Evidence: docs/Evidence/ONCO-SIG-002-Evidence.md

using System.Globalization;
using Seqeron.Genomics.Infrastructure;

namespace Seqeron.Genomics.Tests.Unit.Oncology;

[TestFixture]
public class OncologyAnalyzer_GreedyFit_Tests
{
    private const string OracleResource = "Seqeron.Genomics.Tests.TestData.Oncology.deconstructsigs_whichsignatures_oracle.tsv";
    private const string CosmicV2Resource = "Seqeron.Genomics.Tests.TestData.Oncology.deconstructsigs_signatures_cosmic_v2.tsv";
    private const string CosmicV34Resource = "Seqeron.Genomics.Tests.TestData.Cosmic.COSMIC_v3.4_SBS_GRCh37.txt";

    private static IEnumerable<string> ReadLines(string resource)
    {
        using Stream stream = typeof(OncologyAnalyzer_GreedyFit_Tests).Assembly.GetManifestResourceStream(resource)
            ?? throw new InvalidOperationException($"Embedded resource '{resource}' not found.");
        using var reader = new StreamReader(stream);
        string? line;
        while ((line = reader.ReadLine()) != null)
        {
            if (line.Length > 0)
            {
                yield return line;
            }
        }
    }

    /// <summary>Signature rows in <see cref="OncologyAnalyzer.EnumerateSbs96Channels"/> order, aligned by label.</summary>
    private static IReadOnlyList<IReadOnlyList<double>> LoadSignatures(string resource, bool signaturesAreRows)
    {
        var order = OncologyAnalyzer.EnumerateSbs96Channels().Select((l, i) => (l, i)).ToDictionary(x => x.l, x => x.i);
        var lines = ReadLines(resource).ToList();
        string[] header = lines[0].Split('\t');
        var rows = new List<double[]>();
        if (signaturesAreRows)
        {
            // first column = signature name, header = channel labels
            foreach (string line in lines.Skip(1))
            {
                string[] f = line.Split('\t');
                var v = new double[96];
                for (int c = 1; c < f.Length; c++)
                {
                    v[order[header[c]]] = double.Parse(f[c], CultureInfo.InvariantCulture);
                }

                rows.Add(v);
            }
        }
        else
        {
            // COSMIC file: first column = channel label, header = signature names
            for (int s = 1; s < header.Length; s++)
            {
                rows.Add(new double[96]);
            }

            foreach (string line in lines.Skip(1))
            {
                string[] f = line.Split('\t');
                for (int s = 1; s < f.Length; s++)
                {
                    rows[s - 1][order[f[0]]] = double.Parse(f[s], CultureInfo.InvariantCulture);
                }
            }
        }

        return rows.Select(r => (IReadOnlyList<double>)r).ToList();
    }

    private static readonly Lazy<IReadOnlyList<IReadOnlyList<double>>> V2 = new(() => LoadSignatures(CosmicV2Resource, true));
    private static readonly Lazy<IReadOnlyList<IReadOnlyList<double>>> V34 = new(() => LoadSignatures(CosmicV34Resource, false));

    private static double[] Parse(string csv) => csv.Split(',').Select(s => double.Parse(s, CultureInfo.InvariantCulture)).ToArray();

    public static IEnumerable<TestCaseData> OracleRows()
    {
        foreach (string line in ReadLines(OracleResource).Skip(1))
        {
            string[] f = line.Split('\t');
            yield return new TestCaseData(f[0], f[1], f[2], f[3], f[4], f[5], f[6]).SetName($"whichSignatures_{f[0]}_{f[1]}_{f[2]}");
        }
    }

    [TestCaseSource(nameof(OracleRows))]
    [Description("Real deconstructSigs 1.9.0 whichSignatures given the exact tumor fractions R computed: weights, unknown and product agree " +
                 "to 1e-9 (same arithmetic; R's long-double sum() is emulated).")]
    public void FitSignaturesGreedy_Vector_MatchesRealDeconstructSigs(string set, string id, string param, string counts, string weights, string unknown, string tumor)
    {
        var sigs = set == "v2" ? V2.Value : V34.Value;
        (double cutoff, int? limit, IReadOnlyList<int>? associated, _) = Options(param);
        var fit = OncologyAnalyzer.FitSignaturesGreedy(Parse(tumor), sigs, associated, limit, cutoff);
        AssertMatches(fit, sigs, weights, unknown, 1e-9);
    }

    [TestCaseSource(nameof(OracleRows))]
    [Description("Same oracle from raw counts through NormalizeToTrinucleotideFrequencies. The F40 normalisation agrees with R to 1e-15 " +
                 "but not bit-for-bit, and the golden-section search (tolerance 1e-6) amplifies a 1-ulp input difference on its flat valley " +
                 "to <= ~2e-8 in the weights, so the tri.counts.method rows are compared to 1e-6 (the search tolerance), the rest to 1e-9.")]
    public void FitSignaturesGreedy_Counts_MatchesRealDeconstructSigs(string set, string id, string param, string counts, string weights, string unknown, string tumor)
    {
        var sigs = set == "v2" ? V2.Value : V34.Value;
        double[] c = Parse(counts);
        var catalog = OncologyAnalyzer.EnumerateSbs96Channels().Select((l, i) => (l, v: c[i])).ToDictionary(x => x.l, x => x.v);
        (double cutoff, int? limit, IReadOnlyList<int>? associated, OncologyAnalyzer.TrinucleotideNormalization method) = Options(param);
        var fit = OncologyAnalyzer.FitSignaturesGreedy(catalog, sigs, method, associated, limit, cutoff);
        double[] rTumor = Parse(tumor);
        for (int k = 0; k < 96; k++)
        {
            Assert.That(fit.Tumor[k], Is.EqualTo(rTumor[k]).Within(1e-15), $"tumor fraction channel {k}");
        }

        AssertMatches(fit, sigs, weights, unknown, method == OncologyAnalyzer.TrinucleotideNormalization.Default ? 1e-9 : 1e-6);
    }

    private static (double Cutoff, int? Limit, IReadOnlyList<int>? Associated, OncologyAnalyzer.TrinucleotideNormalization Method) Options(string param)
    {

        OncologyAnalyzer.TrinucleotideNormalization method = OncologyAnalyzer.TrinucleotideNormalization.Default;
        double cutoff = OncologyAnalyzer.DefaultGreedySignatureCutoff;
        int? limit = null;
        IReadOnlyList<int>? associated = null;
        if (param.StartsWith("tri=", StringComparison.Ordinal))
        {
            method = param[4..] switch
            {
                "exome" => OncologyAnalyzer.TrinucleotideNormalization.Exome,
                "genome" => OncologyAnalyzer.TrinucleotideNormalization.Genome,
                "exome2genome" => OncologyAnalyzer.TrinucleotideNormalization.ExomeToGenome,
                "genome2exome" => OncologyAnalyzer.TrinucleotideNormalization.GenomeToExome,
                _ => throw new InvalidOperationException(param),
            };
        }
        else if (param.StartsWith("cutoff=", StringComparison.Ordinal))
        {
            cutoff = double.Parse(param[7..], CultureInfo.InvariantCulture);
        }
        else if (param.StartsWith("limit=", StringComparison.Ordinal))
        {
            limit = int.Parse(param[6..], CultureInfo.InvariantCulture);
        }
        else if (param.StartsWith("associated=", StringComparison.Ordinal))
        {
            associated = param[11..].Split('|').Select(s => int.Parse(s, CultureInfo.InvariantCulture) - 1).ToList();
        }

        return (cutoff, limit, associated, method);
    }

    private static void AssertMatches(OncologyAnalyzer.GreedySignatureFitResult fit, IReadOnlyList<IReadOnlyList<double>> sigs, string weights, string unknown, double tol)
    {
        double[] expected = Parse(weights);

        Assert.Multiple(() =>
        {
            Assert.That(fit.Weights, Has.Count.EqualTo(sigs.Count));
            for (int j = 0; j < expected.Length; j++)
            {
                Assert.That(fit.Weights[j], Is.EqualTo(expected[j]).Within(tol), $"weight of signature {j + 1}");
            }

            Assert.That(fit.Unknown, Is.EqualTo(double.Parse(unknown, CultureInfo.InvariantCulture)).Within(tol), "unknown");
            Assert.That(fit.Weights.Sum() + fit.Unknown, Is.EqualTo(1.0).Within(1e-12));
            for (int k = 0; k < 96; k++)
            {
                double product = 0.0;
                for (int j = 0; j < sigs.Count; j++)
                {
                    product += fit.Weights[j] * sigs[j][k];
                }

                Assert.That(fit.Product[k], Is.EqualTo(product).Within(1e-12), $"product channel {k}");
                Assert.That(fit.Diff[k], Is.EqualTo(fit.Tumor[k] - fit.Product[k]).Within(1e-15), $"diff channel {k}");
            }
        });
    }

    [Test]
    [Description("deconstructSigs trace: a catalog equal to one signature has seed error 0, so the loop breaks at error_pre == 0 and weight = 1, unknown = 0.")]
    public void FitSignaturesGreedy_CatalogEqualToOneSignature_WeightOne()
    {
        var sigs = V2.Value;
        var fit = OncologyAnalyzer.FitSignaturesGreedy(sigs[4], sigs);

        Assert.Multiple(() =>
        {
            Assert.That(fit.Weights[4], Is.EqualTo(1.0).Within(1e-12));
            Assert.That(fit.Unknown, Is.EqualTo(0.0).Within(1e-12));
            Assert.That(fit.Weights.Where((_, i) => i != 4), Has.All.EqualTo(0.0));
        });
    }

    [Test]
    [Description("whichSignatures stop(): round(rowSums(tumor), 1) != 1 -> 'not normalized'; shape and range checks of the port.")]
    public void FitSignaturesGreedy_InvalidInput_Throws()
    {
        var sigs = V2.Value;
        var good = sigs[0].ToArray();
        Assert.Multiple(() =>
        {
            Assert.Throws<ArgumentException>(() => OncologyAnalyzer.FitSignaturesGreedy(good.Select(v => v * 2).ToArray(), sigs));
            Assert.Throws<ArgumentException>(() => OncologyAnalyzer.FitSignaturesGreedy(good.Take(95).ToArray(), sigs));
            Assert.Throws<ArgumentException>(() => OncologyAnalyzer.FitSignaturesGreedy(good, sigs, associated: new[] { 30 }));
            Assert.Throws<ArgumentException>(() => OncologyAnalyzer.FitSignaturesGreedy(good, sigs, signaturesLimit: 0));
            Assert.Throws<ArgumentNullException>(() => OncologyAnalyzer.FitSignaturesGreedy((IReadOnlyList<double>)null!, sigs));
            Assert.Throws<ArgumentException>(() => OncologyAnalyzer.FitSignaturesGreedy(
                new Dictionary<string, double> { ["A[C>A]A"] = 1 }, sigs));
        });
    }

    [Test]
    [Description("R: after the strong-peak filter (signature >= 0.2 where tumor < 0.01) nothing is left -> index error; the port throws.")]
    public void FitSignaturesGreedy_NoSignatureLeftAfterFilter_Throws()
    {
        // tumor concentrated in channel 0; the only candidate signature peaks (>= 0.2) elsewhere.
        var tumor = new double[96];
        tumor[0] = 1.0;
        var sig = new double[96];
        sig[5] = 1.0;
        Assert.Throws<InvalidOperationException>(() =>
            OncologyAnalyzer.FitSignaturesGreedy(tumor, new IReadOnlyList<double>[] { sig }));
    }
}
