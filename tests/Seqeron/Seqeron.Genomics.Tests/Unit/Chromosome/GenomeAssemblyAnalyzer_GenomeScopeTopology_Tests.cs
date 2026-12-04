using System.Reflection;
using System.Text.Json;
using NUnit.Framework;
using Seqeron.Genomics.Chromosome;
using static Seqeron.Genomics.Chromosome.GenomeAssemblyAnalyzer;

namespace Seqeron.Genomics.Tests.Unit.Chromosome;

/// <summary>
/// ASSEMBLY-COMPLETE-001 R2-WP7 (A19-19): GenomeScope 2.0 topologies >= 1 (model_functions.R predict{p}_{t}; nls_peak.R p_to_num_r;
/// estimate_genome_peak.R -t -1). Oracle: tools/review/oracles/B10/genomescope_fit_oracle.py (… topology) on 8 simulated spectra
/// (ploidy 2-6, topologies 1-3 and -1), embedded as TestData/Assembly/genomescope_topology_oracle.jsonl. The mixture coefficients
/// are machine-transcribed by genomescope_models_gen.py (topology 0 reproduces the earlier generation 2400/2400 on random inputs);
/// the invariants Σ_j j·α_j = p(1+d) (all k-mers) and p(1−d) (unique part) hold for every (ploidy, topology) pair.
/// </summary>
[TestFixture]
public class GenomeAssemblyAnalyzer_GenomeScopeTopology_Tests
{
    private sealed record Case(string Name, int Ploidy, int Topology, int K, (int, long)[] Hist, JsonElement Expected, JsonElement Planted);

    private static IReadOnlyList<Case> LoadCases()
    {
        var asm = Assembly.GetExecutingAssembly();
        using var stream = asm.GetManifestResourceStream(
            asm.GetManifestResourceNames().Single(n => n.EndsWith("genomescope_topology_oracle.jsonl", StringComparison.Ordinal)))!;
        using var reader = new StreamReader(stream);
        var list = new List<Case>();
        string? line;
        while ((line = reader.ReadLine()) is not null)
        {
            if (line.Length == 0) continue;
            using var doc = JsonDocument.Parse(line);
            var r = doc.RootElement;
            list.Add(new Case(
                r.GetProperty("name").GetString()!, r.GetProperty("ploidy").GetInt32(), r.GetProperty("topology").GetInt32(), r.GetProperty("k").GetInt32(),
                r.GetProperty("hist").EnumerateArray().Select(h => (h[0].GetInt32(), h[1].GetInt64())).ToArray(),
                r.GetProperty("expected").Clone(), r.GetProperty("planted").Clone()));
        }
        return list;
    }

    private static readonly IReadOnlyList<Case> Cases = LoadCases();
    private static readonly System.Collections.Concurrent.ConcurrentDictionary<string, GenomeScopeEstimate?> Fits = new();

    // one fit per case: the same fit serves the oracle and the planted-parameter checks (p = 5-6 fits are slow)
    private static GenomeScopeEstimate? FitOf(Case c)
        => Fits.GetOrAdd(c.Name, _ => FitGenomeScopeModel(c.Hist, c.K, c.Ploidy, topology: c.Topology));
    public static IEnumerable<string> CaseNames => Cases.Select(c => c.Name);

    [TestCaseSource(nameof(CaseNames))]
    public void Fit_Topology_MatchesPythonOracle(string name)
    {
        var c = Cases.Single(x => x.Name == name);
        var fit = FitOf(c);
        Assert.That(fit, Is.Not.Null);
        var e = c.Expected;
        Assert.Multiple(() =>
        {
            Assert.That(fit!.Topology, Is.EqualTo(e.GetProperty("topology").GetInt32()));
            Assert.That(fit.KmerCoverage, Is.EqualTo(e.GetProperty("kmercov").GetDouble()).Within(2e-3 * fit.KmerCoverage), "kmercov");
            Assert.That(fit.Repetitiveness, Is.EqualTo(e.GetProperty("d").GetDouble()).Within(5e-3), "d");
            Assert.That(fit.GenomeSize, Is.EqualTo(e.GetProperty("genome_size").GetDouble()).Within(5e-3 * fit.GenomeSize), "genome size");
            Assert.That(fit.Heterozygosity, Is.EqualTo(e.GetProperty("het").GetDouble()).Within(2e-3), "summed heterozygosity");
            Assert.That(fit.Heterozygosities, Has.Count.EqualTo(e.GetProperty("hets").GetArrayLength()));
        });
    }

    [TestCaseSource(nameof(CaseNames))]
    public void Fit_Topology_RecoversPlantedParameters(string name)
    {
        var c = Cases.Single(x => x.Name == name);
        var fit = FitOf(c)!;
        var pl = c.Planted;
        Assert.Multiple(() =>
        {
            Assert.That(fit.KmerCoverage, Is.EqualTo(pl.GetProperty("kmercov").GetDouble()).Within(0.01 * fit.KmerCoverage), "kmercov");
            Assert.That(fit.ModelLength, Is.EqualTo(pl.GetProperty("length").GetDouble()).Within(0.01 * fit.ModelLength), "length");
            Assert.That(fit.Repetitiveness, Is.EqualTo(pl.GetProperty("d").GetDouble()).Within(0.02), "d");
            Assert.That(fit.Heterozygosity, Is.EqualTo(pl.GetProperty("hets").EnumerateArray().Sum(h => h.GetDouble())).Within(3e-3), "summed heterozygosity");
            Assert.That(fit.Topology, Is.EqualTo(pl.GetProperty("topology").GetInt32()));
        });
    }

    [Test]
    public void Fit_InvalidTopology_Throws()
    {
        var hist = Cases[0].Hist;
        Assert.Throws<ArgumentOutOfRangeException>(() => FitGenomeScopeModel(hist, 21, 2, topology: 2));   // ploidy 2: 0..1
        Assert.Throws<ArgumentOutOfRangeException>(() => FitGenomeScopeModel(hist, 21, 4, topology: 3));   // ploidy 4: 0..2
        Assert.Throws<ArgumentOutOfRangeException>(() => FitGenomeScopeModel(hist, 21, 6, topology: 17));  // ploidy 6: 0..16
        Assert.Throws<ArgumentOutOfRangeException>(() => FitGenomeScopeModel(hist, 21, 2, topology: -2));
    }

    [Test]
    public void Alphas_AllPloidyTopologyPairs_ConserveKmerMass()
    {
        int[] maxTop = { 1, 1, 1, 2, 5, 16 };
        var rng = new Random(20261209);
        int pairs = 0;
        for (int p = 1; p <= 6; p++)
        {
            for (int t = 0; t <= maxTop[p - 1]; t++)
            {
                int nr = t == 0 ? new[] { 0, 1, 2, 4, 6, 10 }[p - 1] : p - 1;
                for (int rep = 0; rep < 20; rep++)
                {
                    var r = Enumerable.Range(0, nr).Select(_ => 1e-4 + rng.NextDouble() * 0.02).ToArray();
                    double d = rng.NextDouble() * 0.5;
                    foreach (bool unique in new[] { false, true })
                    {
                        var a = GenomeScopeMixtureCoefficients(p, t, r, 21, d, unique)!;
                        double mass = a.Select((v, j) => (j + 1) * v).Sum();
                        Assert.That(mass, Is.EqualTo(unique ? p * (1 - d) : p * (1 + d)).Within(1e-12), $"p {p} topology {t} unique {unique}");
                        Assert.That(a.All(v => v >= 0), Is.True);
                    }
                }
                pairs++;
            }
        }
        Assert.That(pairs, Is.EqualTo(2 + 2 + 2 + 3 + 6 + 17));
    }
}
