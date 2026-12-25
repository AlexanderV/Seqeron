using static Seqeron.Genomics.Annotation.MiRnaAnalyzer;

namespace Seqeron.Genomics.Tests.Properties;

/// <summary>
/// Heavy-tier properties of the HairpIndex port (MIRNA-CLEAVAGE-001, F62) and of the Auyeung apical window. Every invariant is
/// implied by the definitions printed in the Roden et al. 2017 Supplemental Material (motif definitions, stem length = shorter arm,
/// minimum stem length, CNNC window 3..12 nt) or by Auyeung 2013 Fig. S7F (window P22..P24), not by observed output.
/// </summary>
[TestFixture]
[Category("Property")]
[Category("Annotation")]
public class B13HeavyHairpIndex
{
    // Random RNAfold-like structure: random stems (1..30 pairs), loops/bulges of 0..8 nt per side, optional multiloop branch, tails.
    private static string RandomStructure(Random r, int depth)
    {
        int stem = r.Next(1, 31);
        string open = new('(', stem), close = new(')', stem);
        int kind = depth <= 0 ? 0 : r.Next(5);
        switch (kind)
        {
            case 0:
                return open + new string('.', r.Next(3, 12)) + close;
            case 1:
            case 2:
                return open + new string('.', r.Next(0, 9)) + RandomStructure(r, depth - 1) + new string('.', r.Next(0, 9)) + close;
            default:
                return open + new string('.', r.Next(0, 4)) + RandomStructure(r, depth - 1) + new string('.', r.Next(1, 4)) +
                       RandomStructure(r, depth - 1) + new string('.', r.Next(0, 4)) + close;
        }
    }

    private static (string Seq, string Fold) RandomCase(Random r)
    {
        string fold = new string('.', r.Next(0, 40)) + RandomStructure(r, 3) + new string('.', r.Next(0, 40));
        var chars = new char[fold.Length];
        for (int i = 0; i < chars.Length; i++)
            chars[i] = "ACGU"[r.Next(4)];
        // bias towards the motifs so that the positive branches are exercised
        for (int k = 0; k < 6; k++)
        {
            int p = r.Next(0, Math.Max(1, chars.Length - 4));
            string motif = k % 3 == 0 ? "UGUG" : k % 3 == 1 ? "UGU" : "CAAC";
            for (int m = 0; m < motif.Length && p + m < chars.Length; m++)
                chars[p + m] = motif[m];
        }
        return (new string(chars), fold);
    }

    [Test, CancelAfter(120_000)]
    public void AnalyzeHairpIndex_RandomStructures_SatisfyDefinitionalInvariants()
    {
        var r = new Random(62);
        int hairpins = 0, withUgu = 0, withCnnc = 0, withBasalUg = 0;
        for (int iter = 0; iter < 2500; iter++)
        {
            var (seq, fold) = RandomCase(r);
            var result = AnalyzeHairpIndex(seq, fold);
            int n = seq.Length;
            int prevStart = -1;
            foreach (var h in result)
            {
                hairpins++;
                Assert.Multiple(() =>
                {
                    Assert.That(h.ApicalLoopStart, Is.InRange(0, n - 2));
                    Assert.That(h.ApicalLoopEnd, Is.InRange(h.ApicalLoopStart + 1, n - 1));
                    Assert.That(fold[h.ApicalLoopStart], Is.EqualTo('('), "apical pair 5' base");
                    Assert.That(fold[h.ApicalLoopEnd], Is.EqualTo(')'), "apical pair 3' base");
                    Assert.That(h.StemLength, Is.GreaterThanOrEqualTo(15), "minLength");
                    Assert.That(h.StemLength, Is.EqualTo(Math.Min(h.Stem5Length, h.Stem3Length)));
                    Assert.That(h.BasalJunction5, Is.InRange(0, h.ApicalLoopStart));
                    Assert.That(h.BasalJunction3, Is.InRange(h.ApicalLoopEnd, n - 1));
                    Assert.That(h.ApicalLoopStart, Is.GreaterThan(prevStart), "hairpins ordered 5' to 3'");
                    Assert.That(h.HasApicalUgu, Is.EqualTo(h.ApicalLoopStart + 3 <= n && seq.Substring(h.ApicalLoopStart, 3) == "UGU"));
                    Assert.That(h.HasApicalUgug, Is.EqualTo(h.ApicalLoopStart + 4 <= n && seq.Substring(h.ApicalLoopStart, 4) == "UGUG"));
                    if (h.HasApicalUgug)
                        Assert.That(h.HasApicalUgu, Is.True, "UGUG contains UGU");
                    if (h.HasBasalUg)
                    {
                        Assert.That(seq.Substring(h.BasalUgStart, 2), Is.EqualTo("UG"));
                        Assert.That(h.BasalUgStart + 1, Is.EqualTo(h.BasalJunction5), "the G is the stem base");
                    }
                    foreach (int d in h.CnncDistances)
                    {
                        Assert.That(d, Is.InRange(3, 12), "CNNC window");
                        Assert.That(seq[h.BasalJunction3 + d], Is.EqualTo('C'));
                        Assert.That(seq[h.BasalJunction3 + d + 3], Is.EqualTo('C'));
                    }
                    Assert.That(h.CnncDistances, Is.Ordered.Ascending);
                });
                prevStart = h.ApicalLoopStart;
                withUgu += h.HasApicalUgu ? 1 : 0;
                withCnnc += h.CnncDistances.Count > 0 ? 1 : 0;
                withBasalUg += h.HasBasalUg ? 1 : 0;
            }
        }
        // the generator must exercise every branch (otherwise the invariants above are vacuous)
        Assert.That(hairpins, Is.GreaterThan(500));
        Assert.That(withUgu, Is.GreaterThan(5));
        Assert.That(withCnnc, Is.GreaterThan(5));
        Assert.That(withBasalUg, Is.GreaterThan(0));
    }

    [Test, CancelAfter(120_000)]
    public void AnalyzeHairpIndex_DnaLowercaseInvariant_AndDeterministic()
    {
        var r = new Random(63);
        for (int iter = 0; iter < 600; iter++)
        {
            var (seq, fold) = RandomCase(r);
            string Key(string s) => string.Join("|", AnalyzeHairpIndex(s, fold).Select(h =>
                $"{h.ApicalLoopStart},{h.ApicalLoopEnd},{h.Stem5Length},{h.Stem3Length},{h.BasalJunction5},{h.BasalJunction3},{h.HasApicalUgug},{h.HasApicalUgu},{h.BasalUgStart},{string.Join('/', h.CnncDistances)}"));
            string rna = Key(seq);
            Assert.That(Key(seq.Replace('U', 'T')), Is.EqualTo(rna));
            Assert.That(Key(seq.ToLowerInvariant()), Is.EqualTo(rna));
            Assert.That(Key(seq), Is.EqualTo(rna), "deterministic");
        }
    }

    // A stem-length floor above the longest possible stem leaves no hairpin; raising the floor never creates hairpins out of nothing.
    [Test, CancelAfter(60_000)]
    public void AnalyzeHairpIndex_StemLengthFloor_AboveSequenceLength_GivesNoHairpin()
    {
        var r = new Random(64);
        for (int iter = 0; iter < 800; iter++)
        {
            var (seq, fold) = RandomCase(r);
            Assert.That(AnalyzeHairpIndex(seq, fold, new HairpIndexParameters(MinStemLength: seq.Length + 1)), Is.Empty);
        }
        Assert.That(AnalyzeHairpIndex(new string('A', 120), new string('.', 120)), Is.Empty, "no pair, no hairpin");
    }

    // Auyeung 2013 window: for every random pre-miRNA the result equals the direct definition and shifting the cut shifts the starts.
    [Test, CancelAfter(60_000)]
    public void FindApicalUguGugMotifs_RandomSequences_MatchDefinitionAndShiftWithTheCut()
    {
        var r = new Random(65);
        for (int iter = 0; iter < 3000; iter++)
        {
            int len = r.Next(1, 90);
            var chars = new char[len];
            for (int i = 0; i < len; i++) chars[i] = "ACGUUG"[r.Next(6)];
            string seq = new(chars);
            int cut = r.Next(0, len);
            var found = FindApicalUguGugMotifs(seq, cut);
            var expected = Enumerable.Range(0, len).Where(i =>
            {
                int p = i - cut + 1;
                return p is >= 22 and <= 24 && i + 3 <= len && (seq.Substring(i, 3) == "UGU" || seq.Substring(i, 3) == "GUG");
            }).ToList();
            Assert.That(found, Is.EqualTo(expected));
            // shift: prepend k bases and move the cut by k
            int k = r.Next(1, 20);
            Assert.That(FindApicalUguGugMotifs(new string('C', k) + seq, cut + k).Select(i => i - k), Is.EqualTo(expected));
            Assert.That(FindApicalUguGugMotifs(seq.Replace('U', 'T').ToLowerInvariant(), cut), Is.EqualTo(expected));
        }
    }
}
