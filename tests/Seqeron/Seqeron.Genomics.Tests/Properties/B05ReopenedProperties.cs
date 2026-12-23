namespace Seqeron.Genomics.Tests.Properties;

/// <summary>
/// Heavy-tier properties for the B05 reopened pass (docs/Validation/review-2026-09/B05.md "Reopened 2026-12-04",
/// F37, B05-R3 / D29).
/// <list type="bullet">
/// <item>NATIVE-SCAN  <see cref="MotifFinder.FindPromoterElementsByNativeCutoff(DnaSequence, bool)"/> = an independent
/// brute-force scan with the integer hundredths of <see cref="BucherNativeMatrix.GetWeights"/> (score ≥ cut-off ⇔ hit),
/// both strands for the orientation-independent CCAAT / GC boxes, order matrix → position → '+' before '-';
/// every hit's score = <see cref="BucherNativeMatrix.Score"/> of its site.</item>
/// <item>NATIVE-TSS   the TSS overload = the unfiltered hits restricted to the EPD preferred region (TSS = +1, no 0;
/// "position 0" on the site's own strand, whole motif for CCAAT), recomputed in the test.</item>
/// <item>ASCII-FOLD   for every pair of ASCII code units the case-insensitive comparisons of
/// <see cref="ApproximateMatcher.HammingDistance(string, string)"/> / FindWithMismatches equal the old invariant fold;
/// every non-ASCII, non-surrogate UTF-16 code unit is distinct from every ASCII letter in HammingDistance,
/// FindWithMismatches, FindDegenerateMotif (sequence: never matched; motif: rejected) and CreateAlphabetPwm (own row).</item>
/// </list>
/// Fixed seeds, bounded sizes.
/// </summary>
[TestFixture]
[Category("Property")]
[Category("Matching")]
public class B05ReopenedProperties
{
    private const int Seed = 20261222;

    private static readonly string[] Plants = { "TATAAAAG", "TATAAATA", "CCAAT", "ATTGG", "GGGGCGGGG", "CCCCGCCCC", "TCAGTCTT" };

    internal static string RandomPromoterLike(Random rng, int length)
    {
        var sb = new System.Text.StringBuilder(length + 16);
        while (sb.Length < length)
        {
            if (rng.Next(6) == 0)
                sb.Append(Plants[rng.Next(Plants.Length)]);
            else
                sb.Append("ACGT"[rng.Next(4)]);
        }
        return sb.ToString(0, length);
    }

    internal static string RevComp(string s)
    {
        var c = new char[s.Length];
        for (int i = 0; i < s.Length; i++)
            c[s.Length - 1 - i] = s[i] switch { 'A' => 'T', 'C' => 'G', 'G' => 'C', 'T' => 'A', var x => x };
        return new string(c);
    }

    private static int Row(char b) => b switch { 'A' => 0, 'C' => 1, 'G' => 2, 'T' => 3, _ => -1 };

    /// <summary>Σ W(b, i) in integer hundredths, from the published two-decimal weights.</summary>
    private static int Hundredths(BucherNativeMatrix m, string window)
    {
        var w = m.GetWeights();
        int s = 0;
        for (int i = 0; i < window.Length; i++)
            s += (int)Math.Round(w[Row(window[i]), i] * 100.0);
        return s;
    }

    private static List<PromoterMatrixHit> BruteForce(string seq, bool bothStrands)
    {
        var hits = new List<PromoterMatrixHit>();
        foreach (var m in MotifFinder.BucherNativeMatrices.All)
        {
            int cut = (int)Math.Round(m.CutOff * 100.0);
            for (int i = 0; i + m.Length <= seq.Length; i++)
            {
                string w = seq.Substring(i, m.Length);
                int plus = Hundredths(m, w);
                if (plus >= cut)
                    hits.Add(new PromoterMatrixHit(m.Name, m.MatrixId, i, '+', w, plus / 100.0, m.CutOff));
                if (bothStrands && m.OrientationIndependent)
                {
                    string rc = RevComp(w);
                    int minus = Hundredths(m, rc);
                    if (minus >= cut)
                        hits.Add(new PromoterMatrixHit(m.Name, m.MatrixId, i, '-', rc, minus / 100.0, m.CutOff));
                }
            }
        }
        return hits;
    }

    private static long Epd(int index, int tss) => (long)index - tss >= 0 ? (long)index - tss + 1 : (long)index - tss;

    private static bool InRegion(BucherNativeMatrix m, PromoterMatrixHit h, int tss)
    {
        var r = m.PreferredRegion;
        if (r.WholeMotif)
            return Epd(h.Position, tss) >= r.From && Epd(h.Position + m.Length - 1, tss) <= r.To;
        int reference = h.Strand == '+' ? h.Position - m.FirstPosition : h.Position + m.Length - 1 + m.FirstPosition;
        long rel = Epd(reference, tss);
        return rel >= r.From && rel <= r.To;
    }

    [Test]
    public void NativeCutoffScan_EqualsBruteForce_BothAndSingleStrand()
    {
        var rng = new Random(Seed);
        int totalHits = 0;
        for (int trial = 0; trial < 300; trial++)
        {
            string s = RandomPromoterLike(rng, rng.Next(0, 260));
            var dna = new DnaSequence(s);
            foreach (bool both in new[] { true, false })
            {
                var actual = MotifFinder.FindPromoterElementsByNativeCutoff(dna, both).ToList();
                var expected = BruteForce(s, both);
                Assert.That(actual, Is.EqualTo(expected), $"trial {trial} both={both} seq={s}");
                totalHits += actual.Count;
                foreach (var h in actual)
                {
                    var m = MotifFinder.BucherNativeMatrices.All.Single(x => x.Name == h.Name);
                    Assert.That(m.Score(h.Sequence), Is.EqualTo(h.Score), "hit score = matrix score of the site");
                    Assert.That(h.Score, Is.GreaterThanOrEqualTo(h.Threshold));
                }
            }
        }
        Assert.That(totalHits, Is.GreaterThan(1000), "the generator must exercise hits of the matrices");
    }

    [Test]
    public void NativeCutoffScan_MinusStrandHits_ArePlusStrandHitsOfReverseComplement()
    {
        var rng = new Random(Seed + 1);
        for (int trial = 0; trial < 200; trial++)
        {
            string s = RandomPromoterLike(rng, rng.Next(1, 220));
            string rc = RevComp(s);
            var both = MotifFinder.FindPromoterElementsByNativeCutoff(new DnaSequence(s), true).ToList();
            var rcPlus = MotifFinder.FindPromoterElementsByNativeCutoff(new DnaSequence(rc), false).ToList();
            foreach (var m in MotifFinder.BucherNativeMatrices.All.Where(x => x.OrientationIndependent))
            {
                var minus = both.Where(h => h.Name == m.Name && h.Strand == '-')
                    .Select(h => (h.Position, h.Sequence, h.Score)).OrderBy(t => t.Position).ToList();
                var mapped = rcPlus.Where(h => h.Name == m.Name)
                    .Select(h => (Position: s.Length - h.Position - m.Length, h.Sequence, h.Score)).OrderBy(t => t.Position).ToList();
                Assert.That(minus, Is.EqualTo(mapped), $"{m.Name} trial {trial}");
            }
            // Single-strand scan = the '+' hits of the both-strand scan.
            var single = MotifFinder.FindPromoterElementsByNativeCutoff(new DnaSequence(s), false).ToList();
            Assert.That(single, Is.EqualTo(both.Where(h => h.Strand == '+').ToList()));
        }
    }

    [Test]
    public void NativeCutoffScan_TssOverload_IsUnfilteredHitsInsidePreferredRegion()
    {
        var rng = new Random(Seed + 2);
        int kept = 0;
        for (int trial = 0; trial < 300; trial++)
        {
            string s = RandomPromoterLike(rng, rng.Next(0, 320));
            var dna = new DnaSequence(s);
            int tss = rng.Next(-60, s.Length + 260);
            bool both = rng.Next(2) == 0;
            var all = MotifFinder.FindPromoterElementsByNativeCutoff(dna, both).ToList();
            var filtered = MotifFinder.FindPromoterElementsByNativeCutoff(dna, tss, both).ToList();
            var expected = all.Where(h => InRegion(MotifFinder.BucherNativeMatrices.All.Single(m => m.Name == h.Name), h, tss)).ToList();
            Assert.That(filtered, Is.EqualTo(expected), $"trial {trial} tss {tss}");
            kept += filtered.Count;
        }
        Assert.That(kept, Is.GreaterThan(0));
        // Extreme TSS values never overflow.
        var d = new DnaSequence(RandomPromoterLike(rng, 200));
        Assert.That(MotifFinder.FindPromoterElementsByNativeCutoff(d, int.MinValue).ToList(), Is.Empty);
        Assert.That(MotifFinder.FindPromoterElementsByNativeCutoff(d, int.MaxValue).ToList(), Is.Empty);
    }

    [Test]
    public void NativeCutoffScan_InvariantUnderAsciiCase()
    {
        var rng = new Random(Seed + 3);
        for (int trial = 0; trial < 150; trial++)
        {
            string s = RandomPromoterLike(rng, rng.Next(0, 200));
            string mixed = new(s.Select(c => rng.Next(2) == 0 ? char.ToLowerInvariant(c) : c).ToArray());
            int tss = rng.Next(0, s.Length + 50);
            Assert.That(MotifFinder.FindPromoterElementsByNativeCutoff(new DnaSequence(mixed)).ToList(),
                Is.EqualTo(MotifFinder.FindPromoterElementsByNativeCutoff(new DnaSequence(s)).ToList()));
            Assert.That(MotifFinder.FindPromoterElementsByNativeCutoff(new DnaSequence(mixed), tss).ToList(),
                Is.EqualTo(MotifFinder.FindPromoterElementsByNativeCutoff(new DnaSequence(s), tss).ToList()));
            foreach (var m in MotifFinder.BucherNativeMatrices.All)
                if (s.Length >= m.Length)
                {
                    int i = rng.Next(0, s.Length - m.Length + 1);
                    Assert.That(m.Score(mixed.Substring(i, m.Length)), Is.EqualTo(m.Score(s.Substring(i, m.Length))));
                }
        }
    }

    [Test]
    public void AsciiFold_EveryAsciiPair_HammingAndMismatchScanEqualInvariantFold()
    {
        Assert.Multiple(() =>
        {
            for (char a = '\0'; a < (char)128; a++)
                for (char b = '\0'; b < (char)128; b++)
                {
                    int old = char.ToUpperInvariant(a) == char.ToUpperInvariant(b) ? 0 : 1;
                    string sa = a.ToString(), sb = b.ToString();
                    int d = ApproximateMatcher.HammingDistance(sa, sb);
                    if (d != old)
                        Assert.Fail($"HammingDistance U+{(int)a:X4} U+{(int)b:X4}: {d} != {old}");
                    int hits = ApproximateMatcher.FindWithMismatches(sa, sb, 0).Count();
                    if (hits != 1 - old)
                        Assert.Fail($"FindWithMismatches U+{(int)a:X4} U+{(int)b:X4}: {hits} hits");
                }
        });
    }

    [Test]
    public void AsciiFold_NoNonAsciiCodeUnit_MapsOntoAscii()
    {
        const string letters = "ACGTNSKIRYWMBDHVUXacgtnskiryuwmbdhvx";
        var failures = new List<string>();
        for (int code = 128; code <= 0xFFFF; code++)
        {
            char c = (char)code;
            if (char.IsSurrogate(c))
                continue;
            string cs = c.ToString();
            foreach (char l in letters)
            {
                string ls = l.ToString();
                if (ApproximateMatcher.HammingDistance(cs, ls) != 1 || ApproximateMatcher.HammingDistance(ls, cs) != 1)
                    failures.Add($"Hamming U+{code:X4} {l}");
                if (ApproximateMatcher.FindWithMismatches(cs, ls, 0).Any() || ApproximateMatcher.FindWithMismatches(ls, cs, 0).Any())
                    failures.Add($"FindWithMismatches U+{code:X4} {l}");
            }

            // Sequence side: a window holding the code unit never matches, not even motif N.
            var pos = MotifFinder.FindDegenerateMotif("A" + cs + "C", "N", CancellationToken.None).Select(m => m.Position).ToList();
            if (!pos.SequenceEqual(new[] { 0, 2 }))
                failures.Add($"FindDegenerateMotif sequence U+{code:X4}: [{string.Join(",", pos)}]");

            // Motif side: never an IUPAC code.
            try
            {
                MotifFinder.FindDegenerateMotif("ACGTS", cs, CancellationToken.None).ToList();
                failures.Add($"FindDegenerateMotif motif U+{code:X4} accepted");
            }
            catch (ArgumentException)
            {
            }

            // Alphabet PWM: its own row, never the row of an ASCII letter (no duplicate rejection either).
            var pwm = MotifFinder.CreateAlphabetPwm(new[] { cs }, "ACGTSKI" + cs);
            if (pwm[c, 0] != 3.0 || "ACGTSKIacgtski".Any(a => !double.IsNegativeInfinity(pwm[a, 0])))
                failures.Add($"CreateAlphabetPwm U+{code:X4}");

            if (failures.Count > 20)
                break;
        }
        Assert.That(failures, Is.Empty);
    }
}
