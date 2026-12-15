using Seqeron.Genomics.Tests.Properties;
using static Seqeron.Genomics.Annotation.SpliceSitePredictor;

namespace Seqeron.Genomics.Tests.Metamorphic;

/// <summary>
/// Heavy-tier metamorphic relations of the B11 F63 U12 typing in PredictIntrons: case / T=U normalisation, shift by a
/// site-free prefix, and extension by a site-free suffix leave the typed introns unchanged (positions move with the prefix).
/// </summary>
[TestFixture]
[Category("Metamorphic")]
[Category("Annotation")]
public class B11HeavyU12Metamorphic
{
    private static List<(int S, int E, IntronType T, double Sc)> Key(IEnumerable<Intron> introns, int shift = 0) =>
        introns.Select(i => (i.Start + shift, i.End + shift, i.Type, i.Score)).OrderBy(x => x.Item1).ThenBy(x => x.Item2).ToList();

    private static string Planted(Random r) =>
        B11HeavyU12Properties.PlantedIntron(r, r.Next(2) == 0 ? "AT" : "GT", r.Next(2) == 0 ? "AC" : "AG", r.Next(0, 3));

    [Test, CancelAfter(120_000)]
    public void PredictIntrons_CaseAndUracil_Invariant()
    {
        var r = new Random(6401);
        int u12 = 0;
        for (int iter = 0; iter < 40; iter++)
        {
            string s = Planted(r) + Planted(r);
            var baseline = Key(PredictIntrons(s, 30, 5000, 0.3));
            Assert.That(Key(PredictIntrons(s.ToLowerInvariant(), 30, 5000, 0.3)), Is.EqualTo(baseline));
            Assert.That(Key(PredictIntrons(B11HeavyData.ToRna(s), 30, 5000, 0.3)), Is.EqualTo(baseline));
            Assert.That(Key(PredictIntrons(B11HeavyData.MixCase(r, B11HeavyData.ToRna(s)), 30, 5000, 0.3)), Is.EqualTo(baseline));
            u12 += baseline.Count(x => x.T == IntronType.U12);
        }
        Assert.That(u12, Is.GreaterThan(10), "non-vacuous");
    }

    [Test, CancelAfter(120_000)]
    public void PredictIntrons_SiteFreePrefixAndSuffix_ShiftsOnly()
    {
        var r = new Random(6402);
        for (int iter = 0; iter < 40; iter++)
        {
            string s = Planted(r);
            // Sites within 3 nt of either end have a window that runs off the sequence (S&S -2..+6, +1) and may
            // become scorable when the sequence is extended: compare introns fully inside [3, len-3).
            int k = r.Next(1, 60);
            Func<IEnumerable<Intron>, int, int, IEnumerable<Intron>> inner = (xs, lo, hi) => xs.Where(i => i.Start >= lo && i.End < hi);
            var baseline = Key(inner(PredictIntrons(s, 30, 5000, 0.3), 3, s.Length - 3));
            Assert.That(Key(inner(PredictIntrons(new string('C', k) + s, 30, 5000, 0.3), k + 3, k + s.Length - 3)), Is.EqualTo(Key(inner(PredictIntrons(s, 30, 5000, 0.3), 3, s.Length - 3), k)), $"prefix {k}");
            Assert.That(Key(inner(PredictIntrons(s + new string('C', k), 30, 5000, 0.3), 3, s.Length - 3)), Is.EqualTo(baseline), $"suffix {k}");
        }
    }

    [Test, CancelAfter(120_000)]
    public void PredictIntrons_TighterU12Thresholds_OnlyRemoveU12Calls()
    {
        var r = new Random(6403);
        for (int iter = 0; iter < 40; iter++)
        {
            string s = Planted(r);
            var loose = new U12TypingThresholds(0.0, 0.0);
            var tight = new U12TypingThresholds(12.0, 6.0);
            var l = PredictIntrons(s, 30, 5000, 0.3, loose).Where(i => i.Type == IntronType.U12).Select(i => (i.Start, i.End)).ToHashSet();
            var t = PredictIntrons(s, 30, 5000, 0.3, tight).Where(i => i.Type == IntronType.U12).Select(i => (i.Start, i.End)).ToHashSet();
            Assert.That(t.IsSubsetOf(l), $"iter {iter}");
        }
    }
}
