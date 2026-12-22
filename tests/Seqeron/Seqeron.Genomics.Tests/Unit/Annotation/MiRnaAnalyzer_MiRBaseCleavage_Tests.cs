using Seqeron.Genomics.Annotation;
using static Seqeron.Genomics.Annotation.MiRnaAnalyzer;

namespace Seqeron.Genomics.Tests.Unit.Annotation;

/// <summary>
/// MIRNA-CLEAVAGE-001 — miRBase oracle for the Dicer/Drosha product positions of
/// <see cref="MiRnaAnalyzer.PredictDroshaDicerCleavage(string, int, string?, DicerCountingRule)"/>.
/// Oracle: miRBase release 23.1 mature 5p/3p coordinates on the hairpin (public domain; see
/// <see cref="MiRBaseCleavageFixture"/> header and docs/Evidence/MIRNA-CLEAVAGE-001-Evidence.md).
/// Part (a) arithmetic invariants of the fold (not circular); part (b) measured agreement locked as regression numbers
/// (NOT a quality target, the implementation was not tuned to them).
/// </summary>
[TestFixture]
public class MiRnaAnalyzer_MiRBaseCleavage_Tests
{
    private sealed record Row(string Name, string Flank5, string Hairpin, string Flank3, int[] Annot);

    private static readonly Row[] HairpinRows = MiRBaseCleavageFixture.Hairpins.Select(Parse).ToArray();
    private static readonly Row[] FlankedRows = MiRBaseCleavageFixture.Flanked.Select(Parse).ToArray();

    private static Row Parse(string line)
    {
        var f = line.Split('|');
        bool flanked = f.Length == 5;
        int[] a = f[^1].Split(',').Select(int.Parse).ToArray();
        return flanked ? new Row(f[0], f[1], f[2], f[3], a) : new Row(f[0], "", f[1], "", a);
    }

    /// <summary>One predicted vs annotated comparison (offsets = predicted − miRBase: 5p start, 5p end, 3p start, 3p end).</summary>
    private sealed record Outcome(Row Row, DroshaDicerCleavage? Cut, int Offset5, int[] Off, string? SkipReason);

    private static (string pri, int shift) Pri(Row r) => (r.Flank5 + r.Hairpin + r.Flank3, r.Flank5.Length);

    // Mode A — hairpin only: the miRBase hairpin is the substrate and the basal junction is the 5'-most paired base
    // of its canonical MFE fold (the first pair of the stem above the, here absent, ssRNA flank).
    private static readonly Lazy<Outcome[]> ModeA = new(() => HairpinRows.Select(r =>
    {
        string fold = RnaSecondaryStructure.CalculateMfeStructure(r.Hairpin).DotBracket;
        int j = fold.IndexOf('(');
        if (j < 0) return new Outcome(r, null, 0, [], "no pair");
        var cut = PredictDroshaDicerCleavage(r.Hairpin, j, fold);
        return Compare(r, cut, 0, ChainPairs(fold, j) < 12 ? "unbranched stem < 12 pairs" : "products off the hairpin / not on opposite arms");
    }).ToArray());

    /// <summary>Independent count of the pairs of the unbranched helix chain starting at pair (j, partner(j)) (loops and bulges crossed, branch ends it).</summary>
    private static int ChainPairs(string fold, int j)
    {
        var partner = Enumerable.Repeat(-1, fold.Length).ToArray();
        foreach (var (a, b) in RnaSecondaryStructure.ParseDotBracket(fold)) { partner[a] = b; partner[b] = a; }
        int n = 1, i = j, k = partner[j];
        while (true)
        {
            int x = i + 1; while (x < k && partner[x] < 0) x++;
            int y = k - 1; while (y > i && partner[y] < 0) y--;
            if (x >= k || partner[x] != y || y <= x) return n;
            n++; i = x; k = y;
        }
    }

    // Mode B — flanked pri-miRNA (UCSC hg38 ±30 nt) on its canonical MFE fold. The junction is placed on the pair that
    // lies 11 bp below the pair of the annotated 5p start (or the next paired base when that start is unpaired), exactly as
    // the DD1 oracle: the 5p START is therefore GIVEN, and only the Dicer-level products (5p end, 3p start, 3p end)
    // are predictions. Offset5 reports how far the annotated start is from the paired base used.
    private static readonly Lazy<Outcome[]> ModeB = new(() => FlankedRows.Select(r =>
    {
        var (pri, shift) = Pri(r);
        string fold = RnaSecondaryStructure.CalculateMfeStructure(pri).DotBracket;
        int target = shift + r.Annot[0];
        var pairs = RnaSecondaryStructure.ParseDotBracket(fold).ToDictionary(p => p.Item1, p => p.Item2);
        int p5 = target;
        while (p5 < pri.Length && !pairs.ContainsKey(p5)) p5++;
        if (p5 >= pri.Length) return new Outcome(r, null, 0, [], "5p start not paired on the 5' arm");
        for (int j = p5 - 1; j >= 0; j--)
        {
            if (!pairs.ContainsKey(j)) continue;
            var cut = PredictDroshaDicerCleavage(pri, j, fold);
            if (cut is { } c && c.DroshaCut5Prime == p5)
                return Compare(r, cut, shift, "products off the pri", p5 - target);
        }
        return new Outcome(r, null, 0, [], "no basal junction with 11 bp below the 5p start");
    }).ToArray());

    private static Outcome Compare(Row r, DroshaDicerCleavage? cut, int shift, string reason, int off5 = 0)
    {
        if (cut is not { } c) return new Outcome(r, null, 0, [], reason);
        int[] pred = [c.MatureStart - shift, c.MatureEnd - shift, c.StarStart - shift, c.StarEnd - shift];
        return new Outcome(r, c, off5, pred.Select((v, i) => v - r.Annot[i]).ToArray(), null);
    }

    private static double Median(IEnumerable<int> v)
    {
        var s = v.OrderBy(x => x).ToArray();
        return s.Length % 2 == 1 ? s[s.Length / 2] : (s[s.Length / 2 - 1] + s[s.Length / 2]) / 2.0;
    }

    private static string Summ(Outcome[] ok, int k)
    {
        var o = ok.Select(x => x.Off[k]).ToArray();
        return $"n={o.Length} exact={o.Count(x => x == 0)} pm1={o.Count(x => Math.Abs(x) <= 1)} pm2={o.Count(x => Math.Abs(x) <= 2)} " +
               $"mean={o.Average():F2} median={Median(o):F1}";
    }

    // ── (a) invariants of the fold, for every row of both modes ────────────────────────────────────────

    [Test]
    public void Fixture_Shape_MatchesGeneratorSelection()
    {
        Assert.That(MiRBaseCleavageFixture.Release, Is.EqualTo("miRBase 23.1"));
        Assert.That(HairpinRows, Has.Length.EqualTo(371));
        Assert.That(FlankedRows, Has.Length.EqualTo(93));
        foreach (var r in HairpinRows.Concat(FlankedRows))
        {
            Assert.That(r.Hairpin.Length, Is.InRange(55, 120), r.Name);
            Assert.That(r.Hairpin, Does.Match("^[ACGU]+$"), r.Name);
            Assert.That(r.Annot[1], Is.LessThan(r.Annot[2]), r.Name + " 5p entirely 5' of 3p");
        }
    }

    private static IEnumerable<Outcome> Predicted(Outcome[] all) => all.Where(o => o.Cut is not null);

    [TestCase("A")]
    [TestCase("B")]
    public void Prediction_OverhangArithmetic_HoldsOnTheFold(string mode)
    {
        foreach (var o in Predicted((mode == "A" ? ModeA : ModeB).Value))
        {
            var c = o.Cut!.Value;
            int[] partner = Enumerable.Repeat(-1, c.Sequence.Length).ToArray();
            foreach (var (i, j) in RnaSecondaryStructure.ParseDotBracket(c.Structure)) { partner[i] = j; partner[j] = i; }
            string id = mode + " " + o.Row.Name;
            Assert.Multiple(() =>
            {
                // Drosha: the 5' end is a pair base whose partner + 2 is the 3' end (2-nt 3' overhang, Han 2006)
                Assert.That(partner[c.DroshaCut5Prime], Is.GreaterThan(c.DroshaCut5Prime), id);
                Assert.That(c.DroshaCut3Prime, Is.EqualTo(partner[c.DroshaCut5Prime] + 2), id);
                // 5' counting: 22-nt 5p anchored at the Drosha 5' end; 3p ends at the Drosha 3' end
                Assert.That(c.MatureStart, Is.EqualTo(c.DroshaCut5Prime), id);
                Assert.That(c.MatureEnd - c.MatureStart + 1, Is.EqualTo(22), id);
                Assert.That(c.StarEnd, Is.EqualTo(c.DroshaCut3Prime), id);
                // the two products form a duplex with a 2-nt 3' overhang at both ends: the 5' end of each product is
                // paired with the base 2 nt 5' of the other product's 3' end (3' overhang = 2 unpaired nt)
                Assert.That(partner[c.MatureStart], Is.EqualTo(c.StarEnd - 2), id + " 5p 5' end ↔ 3p 3' end − 2");
                Assert.That(c.StarSequence, Is.EqualTo(c.Sequence.Substring(c.StarStart, c.StarEnd - c.StarStart + 1)), id);
                Assert.That(c.MatureEnd, Is.LessThan(c.StarStart), id);
                // find_star on the 5p 3' side: when the 3' end − 2 of 5p is paired, the 3p start is its partner
                if (partner[c.MatureEnd - 2] >= 0)
                    Assert.That(c.StarStart, Is.EqualTo(partner[c.MatureEnd - 2]), id + " 3p start = partner(5p end − 2)");
            });
        }
    }

    [TestCase("A")]
    [TestCase("B")]
    public void Prediction_ThreePrimeCounting_StarIs22NtAndPairsBackWithOverhang(string mode)
    {
        foreach (var o in Predicted((mode == "A" ? ModeA : ModeB).Value).Take(120))
        {
            var a = o.Cut!.Value;
            var (pri, shift) = (a.Sequence, 0);
            var c3 = PredictDroshaDicerCleavage(pri, a.BasalJunction, a.Structure, DicerCountingRule.ThreePrimeCounting);
            if (c3 is not { } c) continue;
            int[] partner = Enumerable.Repeat(-1, pri.Length).ToArray();
            foreach (var (i, j) in RnaSecondaryStructure.ParseDotBracket(a.Structure)) { partner[i] = j; partner[j] = i; }
            Assert.Multiple(() =>
            {
                Assert.That(c.StarEnd - c.StarStart + 1, Is.EqualTo(22), o.Row.Name);
                Assert.That(c.DroshaCut5Prime, Is.EqualTo(a.DroshaCut5Prime), o.Row.Name);
                Assert.That(c.DroshaCut3Prime, Is.EqualTo(a.DroshaCut3Prime), o.Row.Name);
                Assert.That(c.MatureStart, Is.EqualTo(partner[c.StarEnd - 2]).Or.EqualTo(a.MatureStart), o.Row.Name);
            });
        }
    }

    // ── (b) measured agreement with miRBase, locked as regression numbers ──────────────────────────────
    // Oracle = miRBase 23.1 mature coordinates on the hairpin. The implementation was NOT tuned to these numbers; they
    // are what the sourced rules (Han 2006 11 bp, Park 2011 22 nt / 2-nt overhang, miRDeep2 find_star) give on the
    // canonical MFE fold. A change of the fold (B12) or of a rule moves them and must be re-justified. Offsets are
    // predicted − miRBase in nt. Reference scale: miRBase 5p products are 22 nt in only a fraction of the rows
    // (see Annotated5pLength_Distribution), so an exact 5p end cannot exceed that fraction by a 22-nt ruler.

    private static string Skips(Outcome[] all) =>
        string.Join("; ", all.Where(o => o.Cut is null).GroupBy(o => o.SkipReason).OrderBy(g => g.Key).Select(g => g.Key + " " + g.Count()));

    [Test]
    public void ModeA_HairpinOnly_AgreementWithMiRBase_IsLocked()
    {
        var ok = Predicted(ModeA.Value).ToArray();
        Assert.Multiple(() =>
        {
            Assert.That(Skips(ModeA.Value), Is.EqualTo("products off the hairpin / not on opposite arms 98; unbranched stem < 12 pairs 4"));
            Assert.That(Summ(ok, 0), Is.EqualTo("n=269 exact=15 pm1=55 pm2=96 mean=0.93 median=1.0"), "5p start");
            Assert.That(Summ(ok, 1), Is.EqualTo("n=269 exact=18 pm1=48 pm2=95 mean=0.87 median=1.0"), "5p end");
            Assert.That(Summ(ok, 2), Is.EqualTo("n=269 exact=21 pm1=62 pm2=99 mean=-0.92 median=-1.0"), "3p start");
            Assert.That(Summ(ok, 3), Is.EqualTo("n=269 exact=23 pm1=68 pm2=105 mean=-0.80 median=-1.0"), "3p end");
        });
    }

    [Test]
    public void ModeB_Flanked_AgreementWithMiRBase_IsLocked()
    {
        var ok = Predicted(ModeB.Value).ToArray();
        Assert.Multiple(() =>
        {
            Assert.That(Skips(ModeB.Value), Is.EqualTo("no basal junction with 11 bp below the 5p start 31"));
            // the 5p start is GIVEN (junction placed so the Drosha cut hits the annotated start's pair); exact when that start is paired
            Assert.That(ok.Count(o => o.Offset5 == 0), Is.EqualTo(46));
            Assert.That(Summ(ok, 0), Is.EqualTo("n=62 exact=46 pm1=58 pm2=59 mean=0.37 median=0.0"), "5p start (given)");
            Assert.That(Summ(ok, 1), Is.EqualTo("n=62 exact=24 pm1=46 pm2=54 mean=0.56 median=0.0"), "5p end");
            Assert.That(Summ(ok, 2), Is.EqualTo("n=62 exact=22 pm1=49 pm2=56 mean=-0.48 median=0.0"), "3p start");
            Assert.That(Summ(ok, 3), Is.EqualTo("n=62 exact=25 pm1=46 pm2=55 mean=-0.32 median=0.0"), "3p end");
        });
    }

    [Test]
    public void Annotated5pLength_Distribution_BoundsTheExactEndAgreement()
    {
        var len = HairpinRows.Select(r => r.Annot[1] - r.Annot[0] + 1).ToArray();
        Assert.Multiple(() =>
        {
            Assert.That(len.Count(l => l == 22), Is.EqualTo(MeasuredLen22), "miRBase 5p products of exactly 22 nt");
            Assert.That(len.Count(l => l is >= 21 and <= 23), Is.EqualTo(MeasuredLen21To23));
            Assert.That(len.Min(), Is.EqualTo(MeasuredLenMin));
            Assert.That(len.Max(), Is.EqualTo(MeasuredLenMax));
        });
    }

    private const int MeasuredLen22 = 162, MeasuredLen21To23 = 298, MeasuredLenMin = 16, MeasuredLenMax = 26;
}
