using System.Diagnostics;
using System.Text;

namespace Seqeron.Genomics.Tests.Unit.Analysis;

[TestFixture]
[Category("Benchmark")]
public class RnaSecondaryStructure_MFE_Benchmark
{
    /// <summary>
    /// Benchmark of the canonical Turner-2004 MFE engine for various RNA lengths: the scalar
    /// <see cref="RnaSecondaryStructure.CalculateMinimumFreeEnergy"/> (fill only) against
    /// <see cref="RnaSecondaryStructure.CalculateMfeStructure"/> (fill + traceback). Both run the same DP, so the
    /// energies must agree; timings are printed only (no timing assertions, so the test cannot flake).
    /// Optimizations: flat ArrayPool buffer, pre-indexed base positions, sliding lower-bound pointers,
    /// pair-type lookup table.
    /// </summary>
    [Test]
    [Explicit("Benchmark — run manually")]
    public void MFE_Benchmark_AllScenarios()
    {
        var scenarios = new (string Name, int Length, double GcContent)[]
        {
            ("L=100  GC=50%", 100, 0.5),
            ("L=200  GC=50%", 200, 0.5),
            ("L=300  GC=50%", 300, 0.5),
            ("L=500  GC=50%", 500, 0.5),
            ("L=500  GC=70%", 500, 0.7),
            ("L=750  GC=50%", 750, 0.5),
            ("L=1000 GC=50%", 1000, 0.5),
        };

        const int warmup = 1;
        const int runs = 3;

        Console.WriteLine("=== RNA MFE Benchmark: fill only vs fill + traceback ===\n");
        Console.WriteLine($"{"Scenario",-20} {"MFE ms",12} {"MFE+fold ms",14} {"Ratio",10}");
        Console.WriteLine(new string('-', 70));

        foreach (var (name, length, gc) in scenarios)
        {
            string seq = GenerateReproducibleRna(length, gc, seed: length * 31 + (int)(gc * 100));

            for (int w = 0; w < warmup; w++)
            {
                RnaSecondaryStructure.CalculateMinimumFreeEnergy(seq);
                RnaSecondaryStructure.CalculateMfeStructure(seq);
            }

            var scalarTimes = new double[runs];
            double scalar = 0;
            for (int r = 0; r < runs; r++)
            {
                var sw = Stopwatch.StartNew();
                scalar = RnaSecondaryStructure.CalculateMinimumFreeEnergy(seq);
                sw.Stop();
                scalarTimes[r] = sw.Elapsed.TotalMilliseconds;
            }

            var foldTimes = new double[runs];
            RnaSecondaryStructure.MfeStructure folded = default;
            for (int r = 0; r < runs; r++)
            {
                var sw = Stopwatch.StartNew();
                folded = RnaSecondaryStructure.CalculateMfeStructure(seq);
                sw.Stop();
                foldTimes[r] = sw.Elapsed.TotalMilliseconds;
            }

            double scalarMedian = Median(scalarTimes);
            double foldMedian = Median(foldTimes);
            double ratio = scalarMedian > 0 ? foldMedian / scalarMedian : 0;
            Console.WriteLine($"{name,-20} {scalarMedian,12:F2} {foldMedian,14:F2} {ratio,9:F2}x  mfe={scalar:F2} fold={folded.FreeEnergy:F2}");

            // Both entry points run the same DP: identical energy, and a deterministic re-run.
            Assert.That(folded.FreeEnergy, Is.EqualTo(scalar).Within(1e-9),
                $"MFE and MFE structure energy must agree for {name}");
            Assert.That(RnaSecondaryStructure.CalculateMinimumFreeEnergy(seq), Is.EqualTo(scalar).Within(1e-9),
                $"MFE must be deterministic for {name}");
        }
    }

    private static string GenerateReproducibleRna(int length, double gcContent, int seed)
    {
        var rng = new Random(seed);
        var sb = new StringBuilder(length);
        for (int i = 0; i < length; i++)
        {
            double r = rng.NextDouble();
            if (r < gcContent / 2) sb.Append('G');
            else if (r < gcContent) sb.Append('C');
            else if (r < gcContent + (1 - gcContent) / 2) sb.Append('A');
            else sb.Append('U');
        }
        return sb.ToString();
    }

    private static double Median(double[] values)
    {
        var sorted = values.OrderBy(v => v).ToArray();
        int mid = sorted.Length / 2;
        return sorted.Length % 2 == 0 ? (sorted[mid - 1] + sorted[mid]) / 2 : sorted[mid];
    }
}
