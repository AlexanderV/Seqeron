using FsCheck;
using FsCheck.Fluent;
using Seqeron.Genomics.Analysis;
using static Seqeron.Genomics.Annotation.MiRnaAnalyzer;

namespace Seqeron.Genomics.Tests.Properties;

/// <summary>
/// Heavy-tier properties and fuzzing of the microPred classifier (MIRNA-CLASSIFY-001, F59). Every invariant follows from the
/// feature definitions (pair counts, base-pair probabilities, the affine svm-scale map), not from observed output.
/// </summary>
[TestFixture]
[Category("Property")]
[Category("Fuzzing")]
[Category("Annotation")]
public class B13HeavyMicroPredClassifier
{
    private static Arbitrary<string> HairpinArb() =>
        Gen.Choose(0, 1_000_000).Select(seed =>
        {
            var r = new Random(seed);
            int stem = r.Next(8, 25), loop = r.Next(4, 12);
            const string nt = "ACGU";
            var left = new char[stem];
            for (int i = 0; i < stem; i++) left[i] = nt[r.Next(4)];
            var right = left.Reverse().Select(c => c switch { 'A' => 'U', 'U' => r.Next(3) == 0 ? 'G' : 'A', 'C' => 'G', _ => r.Next(3) == 0 ? 'U' : 'C' }).ToArray();
            var mid = new string(Enumerable.Range(0, loop).Select(_ => nt[r.Next(4)]).ToArray());
            return new string(left) + mid + new string(right);
        }).ToArbitrary();

    // Pair-count identities of the 21 features for any MFE structure (canonical pairs only).
    [FsCheck.NUnit.Property(MaxTest = 30)]
    public Property Features_SatisfyDefinitionIdentitiesAndAreFinite()
        => Prop.ForAll(HairpinArb(), seq =>
        {
            var res = ClassifyPreMiRnaMicroPred(seq, random: new Random(3), shuffleCount: 3);
            if (res is null) return true.Label("undefined features (no pair / no G,C)");
            var r = res.Value;
            var f = r.Features;
            int bp = r.DotBracket.Count(c => c == '(');
            double len = seq.Length;
            bool finite = f.All(double.IsFinite) && r.ScaledFeatures.All(double.IsFinite) && double.IsFinite(r.DecisionValue);
            bool pairsPerLength = Math.Abs((f[12] + f[13] + f[14]) * len - bp) < 1e-9;           // AU + GC + GU = all pairs
            bool pairPercent = Math.Abs((f[15] + f[16] + f[17]) * bp / f[11] - 100.0) < 1e-9;     // sum of %X/stems · stems = 100
            bool ranges = f[0] >= 0 && f[0] <= 100 && f[4] >= 0 && f[20] >= 0 && f[11] >= 1 && f[5] >= 0 && f[5] <= 2 + 1e-9;
            return (finite && pairsPerLength && pairPercent && ranges).Label($"finite={finite} pairs={pairsPerLength} pct={pairPercent} ranges={ranges}");
        });

    // DNA / lower case input is the same hairpin.
    [FsCheck.NUnit.Property(MaxTest = 15)]
    public Property Classify_IsInvariantUnderDnaAndCase()
        => Prop.ForAll(HairpinArb(), seq =>
        {
            var a = ClassifyPreMiRnaMicroPred(seq, random: new Random(4), shuffleCount: 3);
            var b = ClassifyPreMiRnaMicroPred(seq.Replace('U', 't').ToLowerInvariant(), random: new Random(4), shuffleCount: 3);
            if (a is null || b is null) return (a is null && b is null).Label("both undefined");
            return (a.Value.Features.SequenceEqual(b.Value.Features) && a.Value.DecisionValue == b.Value.DecisionValue).Label("equal");
        });

    // svm-scale is increasing and acts feature by feature: changing feature k changes only scaled feature k.
    [FsCheck.NUnit.Property(MaxTest = 200)]
    public Property Scale_IsIncreasingAndPerFeature()
        => Prop.ForAll(Gen.Choose(0, 20).ToArbitrary(), Gen.Choose(-1000, 1000).ToArbitrary(), Gen.Choose(1, 500).ToArbitrary(), (k, a, d) =>
        {
            var x = new double[21];
            var y = (double[])x.Clone();
            x[k] = a / 10.0;
            y[k] = a / 10.0 + d / 10.0;
            var sx = ScaleMicroPredFeatures(x);
            var sy = ScaleMicroPredFeatures(y);
            bool increasing = sy[k] > sx[k];
            bool others = Enumerable.Range(0, 21).Where(i => i != k).All(i => sx[i] == sy[i]);
            return (increasing && others).Label($"k={k}");
        });

    // The decision value is a smooth function of the scaled features: a tiny change moves it little (RBF kernel, bounded coefficients).
    [FsCheck.NUnit.Property(MaxTest = 40)]
    public Property DecisionValue_IsContinuous()
        => Prop.ForAll(Gen.Choose(0, 1_000_000).ToArbitrary(), seed =>
        {
            var r = new Random(seed);
            var x = TrainingRowsForProperty().Select(v => v * (1 + (r.NextDouble() - 0.5) * 0.2)).ToArray();
            var y = x.Select(v => v * (1 + 1e-9)).ToArray();
            return (Math.Abs(MicroPredDecisionValue(x) - MicroPredDecisionValue(y)) < 1.0).Label("continuous");
        });

    private static double[] TrainingRowsForProperty() => new[]
    {
        42.5, -0.0104705882352941, -0.11125, -0.445, 0.1224, 0.518806, -1.4776, -0.471, 0.026, -795.4, -9.9425, 7.25, 0.175, 0.15, 0.0375,
        12.068965517241374, 10.344827586206875, 2.5862068965517, -0.089, -1.2275862068965517, 3.29,
    };

    // Fuzz: arbitrary text never crashes, it is either rejected with ArgumentException or classified / undefined.
    [FsCheck.NUnit.Property(MaxTest = 60)]
    public Property Fuzz_ArbitraryText_NeverCrashes()
        => Prop.ForAll(Gen.Elements('A', 'C', 'G', 'U', 'T', 'N', 'a', 'c', '-', 'X').ArrayOf().Select(a => new string(a)).ToArbitrary(), text =>
        {
            if (text.Length > 120) text = text[..120];
            try
            {
                var res = ClassifyPreMiRnaMicroPred(text, random: new Random(1), shuffleCount: 2);
                return (res is null || double.IsFinite(res.Value.DecisionValue)).Label("ok");
            }
            catch (ArgumentException)
            {
                return true.Label("rejected");
            }
        });
}
