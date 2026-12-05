using System.Reflection;
using System.Text.Json;
using NUnit.Framework;
using Seqeron.Genomics.Chromosome;
using static Seqeron.Genomics.Chromosome.GenomeAssemblyAnalyzer;

namespace Seqeron.Genomics.Tests.Unit.Chromosome;

/// <summary>
/// ASSEMBLY-COMPLETE-001 R4-WP11a (A21-41): GenomeScope <c>--transform_exp</c> != 1 (genomescope.R kmer_trans; nls_peak.R
/// <c>y_transform ~ x**transform_exp*length*predict</c>; estimate_genome_peak.R; score_model.R / report_results.R
/// <c>error_kmers = x**(-transform_exp)*(y_transform - pred)</c>). Oracle: tools/review/oracles/B10/genomescope_fit_oracle.py
/// (<c>transform</c> mode, TE variable) on 8 simulated spectra (transform_exp 0, 2, 3, 4; ploidy 1-4) embedded as
/// TestData/Assembly/genomescope_transform_oracle.jsonl. Planted parameters are recovered by both oracle and port.
/// </summary>
[TestFixture]
public class GenomeAssemblyAnalyzer_GenomeScopeTransform_Tests
{
    private sealed record Case(string Name, int Ploidy, int Te, int K, (int, long)[] Hist, JsonElement Expected, JsonElement Planted);

    private static IReadOnlyList<Case> LoadCases()
    {
        var asm = Assembly.GetExecutingAssembly();
        using var stream = asm.GetManifestResourceStream(
            asm.GetManifestResourceNames().Single(n => n.EndsWith("genomescope_transform_oracle.jsonl", StringComparison.Ordinal)))!;
        using var reader = new StreamReader(stream);
        var list = new List<Case>();
        string? line;
        while ((line = reader.ReadLine()) is not null)
        {
            if (line.Length == 0) continue;
            using var doc = JsonDocument.Parse(line);
            var r = doc.RootElement;
            list.Add(new Case(
                r.GetProperty("name").GetString()!, r.GetProperty("ploidy").GetInt32(), r.GetProperty("transformExp").GetInt32(), r.GetProperty("k").GetInt32(),
                r.GetProperty("hist").EnumerateArray().Select(h => (h[0].GetInt32(), h[1].GetInt64())).ToArray(),
                r.GetProperty("expected").Clone(), r.GetProperty("planted").Clone()));
        }

        return list;
    }

    private static readonly IReadOnlyList<Case> Cases = LoadCases();
    public static IEnumerable<string> CaseNames => Cases.Select(c => c.Name);

    [Test]
    public void Corpus_HasEightSpectra_WithVariedExponents()
    {
        Assert.That(Cases, Has.Count.EqualTo(8));
        Assert.That(Cases.Select(c => c.Te).Distinct().Order(), Is.EqualTo(new[] { 0, 2, 3, 4 }));
    }

    [TestCaseSource(nameof(CaseNames))]
    public void Fit_TransformExp_MatchesPythonOracle(string name)
    {
        var c = Cases.Single(x => x.Name == name);
        var fit = FitGenomeScopeModel(c.Hist, c.K, c.Ploidy, transformExp: c.Te);
        Assert.That(fit, Is.Not.Null);
        var e = c.Expected;
        Assert.Multiple(() =>
        {
            Assert.That(fit!.KmerCoverage, Is.EqualTo(e.GetProperty("kmercov").GetDouble()).Within(3e-3 * fit.KmerCoverage), "kmercov");
            Assert.That(fit.Repetitiveness, Is.EqualTo(e.GetProperty("d").GetDouble()).Within(5e-3), "d");
            Assert.That(fit.GenomeSize, Is.EqualTo(e.GetProperty("genome_size").GetDouble()).Within(5e-3 * fit.GenomeSize), "genome size");
            Assert.That(fit.Heterozygosity, Is.EqualTo(e.GetProperty("het").GetDouble()).Within(2e-3), "summed heterozygosity");
            Assert.That(fit.ErrorRate, Is.EqualTo(e.GetProperty("error_rate").GetDouble()).Within(1e-4), "error rate");
            Assert.That(fit.TotalKmers, Is.GreaterThan(0));
        });
    }

    [TestCaseSource(nameof(CaseNames))]
    public void Fit_TransformExp_RecoversPlantedParameters(string name)
    {
        var c = Cases.Single(x => x.Name == name);
        var fit = FitGenomeScopeModel(c.Hist, c.K, c.Ploidy, transformExp: c.Te)!;
        var pl = c.Planted;
        Assert.Multiple(() =>
        {
            Assert.That(fit.KmerCoverage, Is.EqualTo(pl.GetProperty("kmercov").GetDouble()).Within(0.01 * fit.KmerCoverage), "kmercov");
            Assert.That(fit.ModelLength, Is.EqualTo(pl.GetProperty("length").GetDouble()).Within(0.01 * fit.ModelLength), "length");
            Assert.That(fit.Repetitiveness, Is.EqualTo(pl.GetProperty("d").GetDouble()).Within(0.02), "d");
        });
    }

    [Test]
    public void TransformExp_One_IsTheDefault()
    {
        var c = Cases[0];
        var a = FitGenomeScopeModel(c.Hist, c.K, c.Ploidy)!;
        var b = FitGenomeScopeModel(c.Hist, c.K, c.Ploidy, transformExp: 1)!;
        Assert.That(b.Deviance, Is.EqualTo(a.Deviance));
        Assert.That(b.GenomeSize, Is.EqualTo(a.GenomeSize));
    }

    [Test]
    public void TransformExp_OutOfRange_Throws()
    {
        var c = Cases[0];
        Assert.Throws<ArgumentOutOfRangeException>(() => FitGenomeScopeModel(c.Hist, c.K, c.Ploidy, transformExp: 11));
        Assert.Throws<ArgumentOutOfRangeException>(() => FitGenomeScopeModel(c.Hist, c.K, c.Ploidy, transformExp: -11));
    }

    [Test]
    public void TransformExp_ChangesTheDeviance_ButNotTheTotals()
    {
        var c = Cases.Single(x => x.Name == "te2-diploid-low-het");
        var t2 = FitGenomeScopeModel(c.Hist, c.K, c.Ploidy, transformExp: 2)!;
        var t1 = FitGenomeScopeModel(c.Hist, c.K, c.Ploidy, transformExp: 1)!;
        Assert.That(t2.Deviance, Is.Not.EqualTo(t1.Deviance).Within(1.0), "residuals live in the x^t·y scale");
        Assert.That(t2.TotalKmers, Is.EqualTo(t1.TotalKmers), "T = sum(x*y) in the original scale");
    }
}
