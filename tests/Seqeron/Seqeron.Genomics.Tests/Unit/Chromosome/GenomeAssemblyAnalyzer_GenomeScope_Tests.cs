using System.Reflection;
using System.Text.Json;
using NUnit.Framework;
using Seqeron.Genomics.Chromosome;
using static Seqeron.Genomics.Chromosome.GenomeAssemblyAnalyzer;

namespace Seqeron.Genomics.Tests.Unit.Chromosome;

/// <summary>
/// ASSEMBLY-COMPLETE-001 (A11-4): GenomeScope 2.0 negative-binomial mixture fit. Expected values come from
/// tools/review/oracles/B10/genomescope_fit_oracle.py (independent Python transcription of the GenomeScope 2.0 driver,
/// scipy bounded trust-region least squares in place of nlsLM, coefficients transcribed from model_functions.R) on
/// simulated spectra; planted parameters are checked as well. See docs/Evidence/ASSEMBLY-COMPLETE-001-Evidence.md.
/// </summary>
[TestFixture]
public class GenomeAssemblyAnalyzer_GenomeScope_Tests
{
    private sealed record Case(string Name, int Ploidy, int K, (int, long)[] Hist, JsonElement Expected, JsonElement Planted);

    private static IReadOnlyList<Case> LoadCases()
    {
        var asm = Assembly.GetExecutingAssembly();
        using var stream = asm.GetManifestResourceStream(
            asm.GetManifestResourceNames().Single(n => n.EndsWith("genomescope_fit_oracle.jsonl", StringComparison.Ordinal)))!;
        using var reader = new StreamReader(stream);
        var list = new List<Case>();
        string? line;
        while ((line = reader.ReadLine()) is not null)
        {
            if (line.Length == 0) continue;
            using var doc = JsonDocument.Parse(line);
            var r = doc.RootElement;
            list.Add(new Case(
                r.GetProperty("name").GetString()!, r.GetProperty("ploidy").GetInt32(), r.GetProperty("k").GetInt32(),
                r.GetProperty("hist").EnumerateArray().Select(h => (h[0].GetInt32(), h[1].GetInt64())).ToArray(),
                r.GetProperty("expected").Clone(), r.GetProperty("planted").Clone()));
        }
        return list;
    }

    private static readonly IReadOnlyList<Case> Cases = LoadCases();

    private static void AssertRel(double actual, double expected, double relTol, string what)
        => Assert.That(actual, Is.EqualTo(expected).Within(Math.Abs(expected) * relTol), what);

    [TestCaseSource(nameof(CaseNames))]
    public void Fit_MatchesPythonOracle(string name)
    {
        var c = Cases.Single(x => x.Name == name);
        var fit = FitGenomeScopeModel(c.Hist, c.K, c.Ploidy);
        Assert.That(fit, Is.Not.Null);
        var e = c.Expected;
        AssertRel(fit!.KmerCoverage, e.GetProperty("kmercov").GetDouble(), 2e-4, "kmercov");
        AssertRel(fit.Repetitiveness, e.GetProperty("d").GetDouble(), 2e-3, "d");
        AssertRel(fit.Bias, e.GetProperty("bias").GetDouble(), 2e-3, "bias");
        AssertRel(fit.ModelLength, e.GetProperty("length").GetDouble(), 1e-3, "length");
        AssertRel(fit.GenomeSize, e.GetProperty("genome_size").GetDouble(), 1e-3, "genome size");
        AssertRel(fit.RepeatLength, e.GetProperty("repeat_len").GetDouble(), 5e-3, "repeat length");
        AssertRel(fit.UniqueLength, e.GetProperty("unique_len").GetDouble(), 2e-3, "unique length");
        AssertRel(fit.ErrorRate, e.GetProperty("error_rate").GetDouble(), 5e-3, "error rate");
        Assert.That(fit.Heterozygosity, Is.EqualTo(e.GetProperty("het").GetDouble()).Within(2e-4), "het");
        var hets = e.GetProperty("hets").EnumerateArray().Select(h => h.GetDouble()).ToArray();
        Assert.That(fit.Heterozygosities, Has.Count.EqualTo(hets.Length));
        for (int i = 0; i < hets.Length; i++)
            Assert.That(fit.Heterozygosities[i], Is.EqualTo(hets[i]).Within(2e-4), $"r{i + 1}");
    }

    [TestCaseSource(nameof(CaseNames))]
    public void Fit_RecoversPlantedParameters(string name)
    {
        var c = Cases.Single(x => x.Name == name);
        var fit = FitGenomeScopeModel(c.Hist, c.K, c.Ploidy)!;
        var pl = c.Planted;
        AssertRel(fit.KmerCoverage, pl.GetProperty("kmercov").GetDouble(), 0.01, "kmercov");
        AssertRel(fit.ModelLength, pl.GetProperty("length").GetDouble(), 0.01, "length");
        AssertRel(fit.Repetitiveness, pl.GetProperty("d").GetDouble(), 0.05, "d");
        Assert.That(fit.Heterozygosity, Is.EqualTo(pl.GetProperty("hets").EnumerateArray().Sum(h => h.GetDouble())).Within(1.5e-3), "het");
        Assert.That(fit.ErrorRate, Is.InRange(1e-4, 2e-3));
        Assert.That(fit.RepeatLength / fit.GenomeSize, Is.InRange(0.0, 0.6));
    }

    public static IEnumerable<string> CaseNames() => Cases.Select(c => c.Name);

    [Test]
    public void Fit_ExplicitInitialCoverage_AndMaxCoverage_GiveTheSameDiploidOptimum()
    {
        var c = Cases.Single(x => x.Name == "diploid-low-het");
        var auto = FitGenomeScopeModel(c.Hist, c.K, c.Ploidy)!;
        var hinted = FitGenomeScopeModel(c.Hist, c.K, c.Ploidy, initialKmerCoverage: 28)!;
        AssertRel(hinted.GenomeSize, auto.GenomeSize, 2e-3, "genome size");
        var capped = FitGenomeScopeModel(c.Hist, c.K, c.Ploidy, maxKmerCoverage: 150);
        Assert.That(capped, Is.Not.Null);
        AssertRel(capped!.KmerCoverage, auto.KmerCoverage, 0.01, "kmercov");
    }

    [Test]
    public void Fit_NoSignal_ReturnsNullOrFiniteEstimate()
    {
        var flat = Enumerable.Range(1, 60).Select(i => (i, 100L)).ToArray();
        var fit = FitGenomeScopeModel(flat, 21, 2);
        if (fit is not null)
            Assert.That(double.IsFinite(fit.GenomeSize) || double.IsNaN(fit.GenomeSize), Is.True);
    }

    [Test]
    public void Fit_InvalidArguments_Throw()
    {
        var h = Cases[0].Hist;
        Assert.Throws<ArgumentNullException>(() => FitGenomeScopeModel(null!, 21));
        Assert.Throws<ArgumentOutOfRangeException>(() => FitGenomeScopeModel(h, 0));
        Assert.Throws<ArgumentOutOfRangeException>(() => FitGenomeScopeModel(h, 21, 7));
        Assert.Throws<ArgumentOutOfRangeException>(() => FitGenomeScopeModel(h, 21, 0));
        Assert.Throws<ArgumentOutOfRangeException>(() => FitGenomeScopeModel(h, 21, 2, maxKmerCoverage: 0));
        Assert.Throws<ArgumentOutOfRangeException>(() => FitGenomeScopeModel(h, 21, 2, initialKmerCoverage: 0));
        Assert.Throws<ArgumentException>(() => FitGenomeScopeModel(h.Take(10), 21));
        Assert.Throws<ArgumentException>(() => FitGenomeScopeModel(new[] { (2, 5L), (1, 5L) }, 21));
        Assert.Throws<ArgumentException>(() => FitGenomeScopeModel(new[] { (1, -5L) }, 21));
        Assert.Throws<ArgumentException>(() => FitGenomeScopeModel(Enumerable.Range(1, 30).Select(i => (i, 0L)), 21));
    }

    [Test]
    public void Fit_IsDeterministic()
    {
        var c = Cases.Single(x => x.Name == "haploid");
        var a = FitGenomeScopeModel(c.Hist, c.K, c.Ploidy)!;
        var b = FitGenomeScopeModel(c.Hist, c.K, c.Ploidy)!;
        Assert.That(b, Is.EqualTo(a).Using<GenomeScopeEstimate>((x, y) => x.GenomeSize == y.GenomeSize && x.ErrorRate == y.ErrorRate ? 0 : 1));
    }
}
