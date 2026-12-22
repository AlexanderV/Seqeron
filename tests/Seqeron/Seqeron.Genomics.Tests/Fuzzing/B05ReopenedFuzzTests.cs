namespace Seqeron.Genomics.Tests.Fuzzing;

/// <summary>
/// Heavy-tier fuzz tests for the B05 reopened pass (docs/Validation/review-2026-09/B05.md F36, F37, B05-R1/R2/R3):
/// random strings — ACGT, lower case, IUPAC codes, N, U, gaps, punctuation, control characters, non-ASCII letters
/// incl. the invariant-fold look-alikes U+017F / U+212A / U+0131 / U+0130, surrogates — fed to
/// <see cref="MotifFinder.FindPromoterElementsByNativeCutoff(DnaSequence, int, bool)"/> (via the
/// <see cref="DnaSequence"/> constructor), <see cref="BucherNativeMatrix.Score"/>,
/// <see cref="MotifFinder.FindDegenerateMotif(string, string, CancellationToken)"/> and
/// <see cref="MotifFinder.GenerateEmbossConsensus(IEnumerable{string}, bool, ConsensusResidueType, float?, int, float?, IReadOnlyList{float}?)"/>
/// must either give a well-formed result or throw a documented exception (ArgumentException and subtypes).
/// Fixed seeds.
/// </summary>
[TestFixture]
[Category("Fuzzing")]
[Category("Matching")]
public class B05ReopenedFuzzTests
{
    private const string Pool = "ACGTACGTACGTacgtNnRYSWKMBDHVrysw-.~*?UuXx \t\0|1\u017F\u212A\u0131\u0130\u00E9\u03B1\uD800\uDC00\uFFFF";

    private static string RandomString(Random rng, int length, string pool) =>
        new(Enumerable.Range(0, length).Select(_ => pool[rng.Next(pool.Length)]).ToArray());

    private static bool IsAcgtAscii(char c) => "ACGTacgt".Contains(c);

    [Test]
    public void NativeCutoff_RandomStrings_OnlyDocumentedExceptions_WellFormedHits()
    {
        var rng = new Random(37_001);
        int scanned = 0;
        for (int trial = 0; trial < 3000; trial++)
        {
            string pool = rng.Next(3) == 0 ? Pool : "ACGTacgt" + Pool[rng.Next(Pool.Length)];
            string s = RandomString(rng, rng.Next(0, 120), pool);
            DnaSequence dna;
            try
            {
                dna = new DnaSequence(s);
            }
            catch (ArgumentException)
            {
                Assert.That(s.All(IsAcgtAscii), Is.False, "only a non-ACGT string may be rejected");
                continue;
            }
            Assert.That(s.All(IsAcgtAscii), Is.True, $"non-ACGT accepted: {s}");
            scanned++;
            int tss = rng.Next(4) switch { 0 => int.MinValue, 1 => int.MaxValue, _ => rng.Next(-500, 500) };
            bool both = rng.Next(2) == 0;
            foreach (var hits in new[]
                     {
                         MotifFinder.FindPromoterElementsByNativeCutoff(dna, both).ToList(),
                         MotifFinder.FindPromoterElementsByNativeCutoff(dna, tss, both).ToList(),
                     })
            {
                foreach (var h in hits)
                {
                    var m = MotifFinder.BucherNativeMatrices.All.Single(x => x.Name == h.Name);
                    Assert.That(h.Position, Is.InRange(0, s.Length - m.Length));
                    Assert.That(h.Strand == '+' || (h.Strand == '-' && both && m.OrientationIndependent), Is.True);
                    Assert.That(h.Score, Is.GreaterThanOrEqualTo(m.CutOff).And.LessThanOrEqualTo(0.0));
                    Assert.That(h.Threshold, Is.EqualTo(m.CutOff));
                    Assert.That(h.Sequence.Length, Is.EqualTo(m.Length));
                }
            }
        }
        Assert.That(scanned, Is.GreaterThan(500));
        Assert.Throws<ArgumentNullException>(() => MotifFinder.FindPromoterElementsByNativeCutoff(null!));
        Assert.Throws<ArgumentNullException>(() => MotifFinder.FindPromoterElementsByNativeCutoff(null!, 0));
    }

    [Test]
    public void NativeMatrixScore_RandomWindows_NaNIffNonAcgt_ElseFiniteInRange()
    {
        var rng = new Random(37_002);
        foreach (var m in MotifFinder.BucherNativeMatrices.All)
        {
            var w = m.GetWeights();
            double min = Enumerable.Range(0, m.Length).Sum(j => Enumerable.Range(0, 4).Min(b => w[b, j]));
            for (int trial = 0; trial < 2000; trial++)
            {
                int len = rng.Next(5) == 0 ? rng.Next(0, 2 * m.Length + 2) : m.Length;
                string pool = rng.Next(2) == 0 ? Pool : "ACGTacgt" + Pool[rng.Next(Pool.Length)];
                string window = RandomString(rng, len, pool);
                if (len != m.Length)
                {
                    Assert.Throws<ArgumentException>(() => m.Score(window));
                    continue;
                }
                double score = m.Score(window);
                if (window.All(IsAcgtAscii))
                    Assert.That(score, Is.InRange(min - 1e-9, 1e-9), window);
                else
                    Assert.That(double.IsNaN(score), Is.True, $"non-ACGT window scored {score}: {window}");
            }
            Assert.Throws<ArgumentNullException>(() => m.Score(null!));
        }
    }

    [Test]
    public void FindDegenerateMotif_StringOverload_RandomInputs_OnlyArgumentException_HitsRespectNtSearchRule()
    {
        var rng = new Random(37_003);
        const string iupac = "ACGTRYSWKMBDHVN";
        int accepted = 0;
        for (int trial = 0; trial < 5000; trial++)
        {
            string seq = RandomString(rng, rng.Next(0, 60), rng.Next(2) == 0 ? Pool : "ACGTacgtNnRYS");
            string motif = RandomString(rng, rng.Next(0, 7), rng.Next(3) == 0 ? Pool : "ACGTRYSWKMBDHVNacgtrysn");
            List<MotifMatch> hits;
            try
            {
                hits = MotifFinder.FindDegenerateMotif(seq, motif, CancellationToken.None).ToList();
            }
            catch (ArgumentException)
            {
                Assert.That(seq.Length > 0 && motif.Length > 0 && motif.Any(c => !iupac.Contains(SequenceCase.ToUpperAscii(c))),
                    Is.True, $"rejected a valid motif '{motif}'");
                continue;
            }
            accepted++;
            if (seq.Length > 0 && motif.Length > 0)
                Assert.That(motif.All(c => iupac.Contains(SequenceCase.ToUpperAscii(c))), Is.True, $"accepted motif '{motif}'");
            string up = SequenceCase.ToUpperAscii(seq), mu = SequenceCase.ToUpperAscii(motif);
            var expected = new List<int>();
            for (int i = 0; motif.Length > 0 && i + motif.Length <= seq.Length; i++)
            {
                bool ok = true;
                for (int j = 0; j < motif.Length && ok; j++)
                    ok = "ACGT".Contains(up[i + j]) && IupacHelper.MatchesIupac(up[i + j], mu[j]);
                if (ok) expected.Add(i);
            }
            Assert.That(hits.Select(h => h.Position), Is.EqualTo(expected), $"seq '{seq}' motif '{motif}'");
            foreach (var h in hits)
                Assert.That(h.MatchedSequence.All(c => "ACGT".Contains(c)), Is.True);
        }
        Assert.That(accepted, Is.GreaterThan(1000));
    }

    [Test]
    public void GenerateEmbossConsensus_RandomRows_OnlyDocumentedExceptions()
    {
        var rng = new Random(37_004);
        int ok = 0;
        for (int trial = 0; trial < 3000; trial++)
        {
            int nseqs = rng.Next(0, 7);
            bool pad = rng.Next(2) == 0;
            int len = rng.Next(0, 25);
            string pool = rng.Next(3) == 0 ? Pool : "ACGTNacgtn-.~*?ARNDCQEGHILKMFPSTWYVBZXJOU";
            var rows = Enumerable.Range(0, nseqs)
                .Select(_ => RandomString(rng, pad && rng.Next(2) == 0 ? rng.Next(0, len + 1) : len, pool)).ToList();
            if (nseqs > 0 && rng.Next(40) == 0) rows[rng.Next(nseqs)] = null!;
            var type = (ConsensusResidueType)rng.Next(-1, 4);
            float? plurality = rng.Next(6) switch { 0 => null, 1 => float.NaN, 2 => float.PositiveInfinity, _ => rng.Next(-2, 8) };
            float? setcase = rng.Next(6) switch { 0 => null, 1 => float.NaN, _ => rng.Next(-2, 8) };
            int identity = rng.Next(-1, 5);
            IReadOnlyList<float>? weights = rng.Next(3) switch
            {
                0 => null,
                1 => Enumerable.Range(0, nseqs).Select(_ => (float)rng.Next(0, 4)).ToArray(),
                _ => Enumerable.Range(0, rng.Next(0, 8)).Select(_ => rng.Next(5) == 0 ? float.NaN : (float)rng.NextDouble() * 3 - 0.5f).ToArray(),
            };
            try
            {
                string cons = MotifFinder.GenerateEmbossConsensus(rows, pad, type, plurality, identity, setcase, weights);
                ok++;
                int expectedLen = rows.Count == 0 ? 0 : rows.Max(r => r.Length);
                Assert.That(cons.Length, Is.EqualTo(expectedLen));
                Assert.That(cons.All(c => c < 128), Is.True, "consensus symbols are ASCII");
            }
            catch (ArgumentException)
            {
            }
        }
        Assert.That(ok, Is.GreaterThan(100));
    }
}
