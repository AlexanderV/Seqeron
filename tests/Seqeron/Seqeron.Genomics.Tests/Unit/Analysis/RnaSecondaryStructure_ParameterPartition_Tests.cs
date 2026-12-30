// RNA-PARTITION-001 / RNA-ACCESS-001 — partition function and accessibility under a caller-supplied parameter set
// Evidence: docs/Evidence/RNA-PARTITION-001-Evidence.md (section "Parameter sets")
// TestSpec: tests/TestSpecs/RNA-PARTITION-001.md (PP-001 … PP-005)
// Sources: McCaskill (1990) Biopolymers 29:1105; Bernhart et al. (2006) Bioinformatics 22:614;
//          ViennaRNA 2.8.0 params.c (vrna_exp_params: SMOOTH dangles / mismatches, pf_smooth = 1) and its Python API
//          (oracle; tools/review/oracles/B12/gen_parameter_pf_oracle.py).

using System.IO.Compression;
using System.Text.Json;
using Seqeron.Genomics.Tests.Helpers;
using static Seqeron.Genomics.Analysis.RnaSecondaryStructure;

namespace Seqeron.Genomics.Tests.Unit.Analysis;

[TestFixture]
public class RnaSecondaryStructure_ParameterPartition_Tests
{
    private const double Tol = 1e-6;

    private static RnaEnergyParameters Model(string name)
    {
        if (name == "turner1999") return RnaEnergyParameters.Turner1999;
        var assembly = typeof(RnaSecondaryStructure_ParameterPartition_Tests).Assembly;
        using var reader = new StreamReader(new GZipStream(
            assembly.GetManifestResourceStream(assembly.GetManifestResourceNames()
                .Single(n => n.EndsWith("turner1999_synthetic.par.gz", StringComparison.Ordinal)))!,
            CompressionMode.Decompress));
        return RnaEnergyParameters.ParseViennaRnaParameterFile(reader.ReadToEnd(), "synthetic");
    }

    private static List<JsonElement> Oracle(string model, string kind) =>
        OracleData.ReadRows("parameter_pf_oracle.jsonl")
            .Where(r => r.GetProperty("model").GetString() == model && r.GetProperty("kind").GetString() == kind)
            .ToList();

    private static void ComparePairs(JsonElement row, IReadOnlyDictionary<(int I, int J), double> mine, List<string> failures)
    {
        string seq = row.GetProperty("seq").GetString()!;
        foreach (var pair in row.GetProperty("pairs").EnumerateArray())
        {
            var key = (pair[0].GetInt32(), pair[1].GetInt32());
            if (!mine.TryGetValue(key, out double p) || Math.Abs(p - pair[2].GetDouble()) > Tol)
                failures.Add($"{seq} pair {key}: {p} != {pair[2].GetDouble()}");
        }
    }

    // PP-001: ensemble free energy, unpaired and pair probabilities equal ViennaRNA fold_compound(seq).pf() / bpp()
    // with the same parameter file and model defaults, at 37, 10 and 60 °C.
    [TestCase("turner1999")]
    [TestCase("synthetic")]
    public void PartitionFunction_EqualsViennaRnaWithTheSameParameters(string model)
    {
        var parameters = Model(model);
        var rows = Oracle(model, "pf");
        Assert.That(rows, Has.Count.GreaterThanOrEqualTo(70));
        var failures = new List<string>();

        foreach (var row in rows)
        {
            string seq = row.GetProperty("seq").GetString()!;
            double t = row.GetProperty("t").GetDouble() + 273.15;
            double g = row.GetProperty("g").GetDouble();
            var mine = CalculatePartitionFunction(seq, parameters, temperature: t);
            // vrna_pf returns a float.
            if (Math.Abs(mine.EnsembleFreeEnergy - g) > 1e-5 + 2e-7 * Math.Abs(g))
                failures.Add($"{seq} at {t} K: G {mine.EnsembleFreeEnergy} != {g}");
            var expected = row.GetProperty("unpaired").EnumerateArray().Select(e => e.GetDouble()).ToArray();
            double worst = expected.Select((e, i) => Math.Abs(mine.UnpairedProbabilities[i] - e)).Max();
            if (worst > Tol)
                failures.Add($"{seq} at {t} K: unpaired differs by {worst}");
            ComparePairs(row, mine.BasePairProbabilities, failures);
        }

        Assert.That(failures, Is.Empty);
    }

    // PP-002: the sliding-window and whole-sequence accessibility equal ViennaRNA pfl_fold_up / pfl_fold.
    [TestCase("turner1999")]
    [TestCase("synthetic")]
    public void Accessibility_EqualsViennaRnaPflFold(string model)
    {
        var parameters = Model(model);
        var rows = Oracle(model, "pfl");
        Assert.That(rows, Has.Count.GreaterThanOrEqualTo(12));
        var failures = new List<string>();
        int whole = 0;

        foreach (var row in rows)
        {
            string seq = row.GetProperty("seq").GetString()!;
            int w = row.GetProperty("w").GetInt32(), l = row.GetProperty("l").GetInt32(), u = row.GetProperty("u").GetInt32();
            var mine = CalculateWindowedPartition(seq, parameters, w, l, u);
            var only = CalculateWindowedUnpairedProbabilities(seq, parameters, w, l, u);
            var expected = row.GetProperty("unpaired");
            bool wholeSequence = w == seq.Length && l == seq.Length;
            if (wholeSequence) whole++;
            for (int y = 0; y < seq.Length; y++)
                for (int k = 1; k <= u && k <= y + 1; k++)
                {
                    double e = expected[y][k - 1].GetDouble();
                    if (Math.Abs(mine.UnpairedProbabilities[y][k - 1] - e) > Tol
                        || only[y][k - 1] != mine.UnpairedProbabilities[y][k - 1])
                        failures.Add($"{seq} W={w} L={l} y={y} u={k}: {mine.UnpairedProbabilities[y][k - 1]} != {e}");
                    if (wholeSequence && y % 11 == 0 && (k == 1 || k == 4 || k == u))
                    {
                        double p = CalculateRegionUnpairedProbability(seq, parameters, y, k);
                        double open = CalculateRegionOpeningEnergy(seq, parameters, y, k);
                        if (Math.Abs(p - e) > Tol || Math.Abs(open + 0.00198717 * 310.15 * Math.Log(p)) > 1e-9)
                            failures.Add($"{seq} region y={y} u={k}: {p} ({open}) != {e}");
                    }
                }
            ComparePairs(row, mine.BasePairProbabilities, failures);
        }

        Assert.That(whole, Is.GreaterThan(0));
        Assert.That(failures, Is.Empty);
    }

    // PP-003: independent derivations agree for a set with a non-zero multiloop unpaired-base energy, in double and in
    // extended-exponent arithmetic (below 200 K): per-base unpaired probability from the outside recursion = constrained
    // inside ratio = whole-sequence window.
    [TestCase(310.15)]
    [TestCase(150.0)]
    public void MultiloopUnpairedEnergy_IsConsistentAcrossEntryPoints(double temperature)
    {
        var parameters = Model("synthetic");
        const string seq = "GGGAAGCGCAAAGCGCAAAGGCCAAAGGCCAACCCAUGCAUGGGAAACCCAUGC";
        var pf = CalculatePartitionFunction(seq, parameters, temperature: temperature);
        var window = CalculateWindowedPartition(seq, parameters, seq.Length, seq.Length, 3, temperature: temperature);
        var unpaired = CalculateUnpairedProbabilities(seq, parameters, temperature: temperature);
        Assert.Multiple(() =>
        {
            for (int i = 0; i < seq.Length; i++)
            {
                double p = CalculateRegionUnpairedProbability(seq, parameters, i, 1, temperature: temperature);
                Assert.That(pf.UnpairedProbabilities[i], Is.EqualTo(p).Within(1e-9), $"position {i}");
                Assert.That(window.UnpairedProbabilities[i][0], Is.EqualTo(p).Within(1e-9), $"position {i}");
                double region = i < 2 ? 0 : CalculateRegionUnpairedProbability(seq, parameters, i, 3, temperature: temperature);
                if (i >= 2) Assert.That(window.UnpairedProbabilities[i][2], Is.EqualTo(region).Within(1e-9), $"region {i}");
            }
            Assert.That(unpaired.EnsembleFreeEnergy, Is.EqualTo(pf.EnsembleFreeEnergy));
            var mfe = CalculateMfeStructure(seq, parameters, temperature: temperature);
            Assert.That(pf.MfeStructure, Is.EqualTo(mfe.DotBracket));
            Assert.That(pf.MfeFreeEnergy, Is.EqualTo(mfe.FreeEnergy));
            Assert.That(pf.EnsembleFreeEnergy, Is.LessThanOrEqualTo(mfe.FreeEnergy + 1e-9));
        });
    }

    // PP-004: the Turner 2004 parameter overloads are the existing functions, bit for bit.
    [TestCase(310.15)]
    [TestCase(330.0)]
    public void Turner2004Overloads_AreBitIdenticalToTheDefaultFunctions(double temperature)
    {
        var p = RnaEnergyParameters.Turner2004;
        const string seq = "GGGGAGCUCAACCGUUGCGGUCUAGCUAGGGAAACCCUAGCAUCGGAUCCGAUACGGUCC";
        var a = CalculatePartitionFunction(seq, temperature: temperature);
        var b = CalculatePartitionFunction(seq, p, temperature: temperature);
        var wa = CalculateWindowedPartition(seq, 40, 30, 10, temperature: temperature);
        var wb = CalculateWindowedPartition(seq, p, 40, 30, 10, temperature: temperature);
        Assert.Multiple(() =>
        {
            Assert.That(b.EnsembleFreeEnergy, Is.EqualTo(a.EnsembleFreeEnergy));
            Assert.That(b.UnpairedProbabilities, Is.EqualTo(a.UnpairedProbabilities));
            Assert.That(b.BasePairProbabilities, Is.EquivalentTo(a.BasePairProbabilities));
            Assert.That(wb.BasePairProbabilities, Is.EquivalentTo(wa.BasePairProbabilities));
            Assert.That(wb.UnpairedProbabilities.SelectMany(r => r), Is.EqualTo(wa.UnpairedProbabilities.SelectMany(r => r)));
            Assert.That(CalculateRegionUnpairedProbability(seq, p, 30, 8, temperature: temperature),
                Is.EqualTo(CalculateRegionUnpairedProbability(seq, 30, 8, temperature: temperature)));
            Assert.That(CalculateRegionOpeningEnergy(seq, p, 30, 8, temperature: temperature),
                Is.EqualTo(CalculateRegionOpeningEnergy(seq, 30, 8, temperature: temperature)));
        });
    }

    // PP-005: argument contract of the new overloads (that of the default functions, plus the null parameter set).
    [Test]
    public void ParameterOverloads_ValidateArguments()
    {
        var p = RnaEnergyParameters.Turner1999;
        const string seq = "GGGAAACCC";
        Assert.Multiple(() =>
        {
            Assert.That(() => CalculatePartitionFunction(seq, (RnaEnergyParameters)null!), NUnit.Framework.Throws.ArgumentNullException);
            Assert.That(() => CalculateUnpairedProbabilities(seq, (RnaEnergyParameters)null!), NUnit.Framework.Throws.ArgumentNullException);
            Assert.That(() => CalculateRegionUnpairedProbability(seq, null!, 4, 2), NUnit.Framework.Throws.ArgumentNullException);
            Assert.That(() => CalculateRegionOpeningEnergy(seq, null!, 4, 2), NUnit.Framework.Throws.ArgumentNullException);
            Assert.That(() => CalculateWindowedPartition(seq, null!, 9, 9, 2), NUnit.Framework.Throws.ArgumentNullException);
            Assert.That(() => CalculateWindowedUnpairedProbabilities(seq, null!, 9, 9, 2), NUnit.Framework.Throws.ArgumentNullException);
            Assert.That(() => CalculatePartitionFunction(null!, p), NUnit.Framework.Throws.ArgumentNullException);
            Assert.That(() => CalculatePartitionFunction(seq, p, temperature: 0),
                NUnit.Framework.Throws.TypeOf<ArgumentOutOfRangeException>());
            Assert.That(CalculatePartitionFunction(seq, p, int.MaxValue).EnsembleFreeEnergy, Is.Zero);
            Assert.That(CalculateRegionUnpairedProbability(seq, p, 4, 2, int.MaxValue), Is.EqualTo(1.0));
        });
    }
}
