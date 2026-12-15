using static Seqeron.Genomics.Annotation.SpliceSitePredictor;

namespace Seqeron.Genomics.Tests.Fuzzing;

/// <summary>
/// Heavy-tier fuzz tests of the B11 F63 U12 typing API: garbage, short or IUPAC input must succeed with well-formed output
/// or raise only the documented ArgumentException family.
/// </summary>
[TestFixture]
[Category("Fuzzing")]
[Category("Annotation")]
public class B11HeavyU12FuzzTests
{
    private static readonly string[] Alphabets = { "ACGT", "ACGUacgu", "ACGTN", "ACGTNRYSWKMBDHV", "ACGT*- 1\0é", "AU", "GT" };

    private static bool Valid(string s) => s.All(c => "ACGTUacgtu".Contains(c));

    [Test, CancelAfter(120_000)]
    public void LogOdds_AnyString_FiniteOrArgumentException_ExactlyWhenInvalid()
    {
        var r = new Random(6501);
        for (int iter = 0; iter < 3000; iter++)
        {
            string a = Alphabets[r.Next(Alphabets.Length)];
            string d = B11HeavyData.Dna(r, 0, 16, a), b = B11HeavyData.Dna(r, 0, 60, a);
            Check(() => U12DonorLogOdds(d), d.Length == 12 && Valid(d), $"donor '{d}'");
            // branch: >= 16 nt and the last 29 nt valid
            bool okB = b.Length >= 16 && Valid(b.Length > 29 ? b[^29..] : b);
            Check(() => U12BranchLogOdds(b), okB, $"branch '{b}'");
        }
        Assert.Throws<ArgumentNullException>(() => U12DonorLogOdds(null!));
        Assert.Throws<ArgumentNullException>(() => U12BranchLogOdds(null!));
    }

    private static void Check(Func<double> f, bool shouldSucceed, string what)
    {
        try
        {
            double v = f();
            Assert.That(shouldSucceed, Is.True, $"{what}: accepted but should throw");
            Assert.That(double.IsFinite(v), Is.True, $"{what}: finite");
        }
        catch (ArgumentException)
        {
            Assert.That(shouldSucceed, Is.False, $"{what}: threw but is valid");
        }
    }

    [Test, CancelAfter(180_000)]
    public void Scans_AnyString_WellFormed_OrArgumentException()
    {
        var r = new Random(6502);
        for (int iter = 0; iter < 400; iter++)
        {
            string s = B11HeavyData.Dna(r, 0, 300, Alphabets[r.Next(Alphabets.Length)]);
            double minScore = new[] { 0.0, 0.3, 0.5, 0.9, 1.0 }[r.Next(5)];
            try
            {
                foreach (var d in FindDonorSites(s, minScore, true).Where(x => x.Type == SpliceSiteType.U12Donor))
                {
                    Assert.That(d.Score, Is.InRange(minScore, 1.0));
                    Assert.That(d.Position + 12, Is.LessThanOrEqualTo(s.Length));
                }
                foreach (var a in FindAcceptorSites(s, minScore, true).Where(x => x.Type == SpliceSiteType.U12Acceptor))
                    Assert.That(a.Score, Is.InRange(minScore, 1.0));
                var seen = new HashSet<(int, int)>();
                foreach (var i in PredictIntrons(s, 30, 5000, 0.3))
                {
                    Assert.That(seen.Add((i.Start, i.End)), Is.True, "no duplicate (Start, End)");
                    Assert.That(i.End, Is.LessThan(s.Length));
                }
            }
            catch (ArgumentException) { }
        }
    }

    [Test]
    public void Thresholds_EdgeValues_OnlyDocumentedExceptions()
    {
        foreach (double p in new[] { -5.0, -0.0, 0.0, 1e-300, 0.5, 1 - 1e-16, 1.0, 7.0, double.PositiveInfinity, double.NegativeInfinity })
            Assert.DoesNotThrow(() => U12TypingThresholds.FromSiteScore(p), $"p={p}");
        Assert.Throws<ArgumentOutOfRangeException>(() => U12TypingThresholds.FromSiteScore(double.NaN));
        string s = new string('C', 30) + "AUAUCCUUUUGA" + new string('G', 20) + "UUCCUUAAC" + new string('G', 12) + "AC" + new string('C', 30);
        foreach (double b in new[] { double.NegativeInfinity, -1e9, 0, 1e9, double.PositiveInfinity })
            Assert.DoesNotThrow(() => PredictIntrons(s, 30, 5000, 0.5, new U12TypingThresholds(b, b)).ToList());
        Assert.That(PredictIntrons("", 30, 5000, 0.5, U12TypingThresholds.Default), Is.Empty);
        Assert.That(PredictIntrons(null!, 30, 5000, 0.5, U12TypingThresholds.Default), Is.Empty);
    }
}
