// B10 R22c (F2140-F2199 range, F2190+): the integer SSE filters of hmmsearch 3.4. p7_Pipeline thresholds the MSV score of impl_sse/msvfilter.c (8-bit, 1/3-bit units, the N/C/J loops
// replaced by -3 nats) and the Viterbi score of impl_sse/vitfilter.c (16-bit, 1/500-bit units, lazy-F D->D rule), not the generic float scores. The generic MSV differs from the 8-bit
// filter by up to 6 bits on tandem-repeat targets, which let the port report sequences hmmsearch drops at the Viterbi stage (F2002: 10 sequences only in the port, 1 only in hmmsearch).
// Oracle: tools/review/oracles/B10/hmmer_h74_oracle.py (seed 2000, 8 families x 400 repeat/overlap targets x 4 option sets), frozen as hmmer_h74_oracle.jsonl.gz.

namespace Seqeron.Genomics.Tests.Unit.Chromosome;

[TestFixture]
public class Plan7ProfileHmm_HmmsearchFiltersReal_R22c_Tests
{
    /// <summary>
    /// MSV bit scores of the real binary, read back as the smallest <c>--F1</c> that lets the sequence pass (bisection of 30 halvings in log P, <c>--nobias --F2 1 --F3 1</c>) and
    /// inverted through the Gumbel of the model (family 4: mu -9.4206, lambda 0.71841): "ADTPQFLAWS..." with k copies of TPQFLAWS between AD and HGLEIFIV.
    /// </summary>
    private static readonly (int Copies, double RealBits)[] RealMsvBits =
    {
        (1, 2.3238879989539285), (2, 4.509111626145819), (3, 6.556417731926903), (4, 7.857301523686296), (6, 10.651624069648673),
        (8, 12.000435260581337), (12, 10.515981059661122), (16, 9.22835000935428), (24, 6.77638698671522), (32, -1.1607321775156318),
    };

    [Test]
    public void MsvFilterScore_EqualsTheRealEightBitFilter_OnTandemRepeats()
    {
        var (hmms, _, _) = Plan7ProfileHmm_HmmsearchDefaultReal_R16WP18_Tests.Load("hmmer_h74_oracle.jsonl");
        var hmm = hmms[4];
        double maxGeneric = 0;
        foreach (var (copies, real) in RealMsvBits)
        {
            string seq = "AD" + string.Concat(Enumerable.Repeat("TPQFLAWS", copies)) + "HGLEIFIV";
            Assert.That(hmm.MsvFilterBitScore(seq), Is.EqualTo(real).Within(0.005), $"{copies} copies");
            maxGeneric = Math.Max(maxGeneric, Math.Abs(hmm.MsvBitScore(seq) - real));
        }

        // the generic float MSV the port used before is far from the filter on these targets (that is what let sequences through)
        Assert.That(maxGeneric, Is.GreaterThan(4.0));
    }

    /// <summary>
    /// Ten sequences that the port used to report alone fail a filter in the real binary (<c>Passed Vit filter: 0</c> or the bias filter): not passed by the integer filters, in the option set
    /// where hmmsearch dropped them (the bias filter on for <c>default</c> / <c>all</c>, off for <c>nobias</c>; f4_t59 is a weak period-9 repeat).
    /// </summary>
    [Test]
    public void RepeatTargetsThatHmmsearchDrops_AreNotPassedByTheFilters()
    {
        var (hmms, targets, _) = Plan7ProfileHmm_HmmsearchDefaultReal_R16WP18_Tests.Load("hmmer_h74_oracle.jsonl");
        foreach (var (fam, name, bias) in new[]
                 {
                     (4, "f4_t59", true), (2, "f2_t235", true), (2, "f2_t355", true), (7, "f7_t75", true), (7, "f7_t171", true), (3, "f3_t171", true),
                     (4, "f4_t259", false), (1, "f1_t51", false), (1, "f1_t307", false), (5, "f5_t203", false),
                 })
        {
            string seq = targets[fam].Single(t => t.Item1 == name).Item2;
            var f = hmms[fam].RunHmmerFilters(seq, new Plan7ProfileHmm.Plan7SearchOptions(true, 0.02, 1e-3, 1e-5, bias));
            Assert.That(f.Passed, Is.False, name);
        }
    }

    /// <summary>
    /// All 32 real runs (8 families x 4 option sets): no sequence is reported by one program only and domZ equals hmmsearch's. The domain definition of eight sequences still
    /// differs (stochastic-trace clustering, envelope borders; see F2002): the test pins that set so that nothing else can differ.
    /// </summary>
    [TestCase(0)] [TestCase(1)] [TestCase(2)] [TestCase(3)] [TestCase(4)] [TestCase(5)] [TestCase(6)] [TestCase(7)]
    public void HmmSearch_RepeatCorpus_SequenceSetAndDomZMatchHmmsearch(int family)
    {
        var known = new HashSet<string>
        {
            "f0_t275", "f0_t331", "f1_t49", "f1_t355", "f4_t307", "f5_t99", "f5_t331", "f6_t19", // domain definition (stochastic traceback with float32 matrices)
            "f2_t145", "f3_t369", "f5_t19",                                                       // score / bias differ by one printed digit (float32 rounding of a 0.05 bit tie)
        };
        var (hmms, targets, runs) = Plan7ProfileHmm_HmmsearchDefaultReal_R16WP18_Tests.Load("hmmer_h74_oracle.jsonl");
        var cache = new Dictionary<string, Plan7ProfileHmm.SequenceHit>();
        var unexpected = new List<string>();
        int n = 0, hits = 0;
        foreach (var run in runs.Where(r => r.Fam == family))
        {
            n++;
            var res = hmms[family].HmmSearch(targets[family], Plan7ProfileHmm_HmmsearchDefaultReal_R16WP18_Tests.OptionsOf(run.Args), cache);
            unexpected.AddRange(Plan7ProfileHmm_HmmsearchDefaultReal_R16WP18_Tests.Compare(run, res, out int h, out _)
                .Where(m => m.Contains("only") || m.Contains("domZ") || !known.Any(k => m.Contains(k + " ") || m.Contains(k + ":"))));
            hits += h;
        }

        TestContext.Out.WriteLine($"family {family}: runs {n} compared hits {hits} unexpected {unexpected.Count}\n" + string.Join("\n", unexpected.Take(40)));
        Assert.That(n, Is.EqualTo(4));
        Assert.That(hits, Is.GreaterThan(100));
        Assert.That(unexpected, Is.Empty);
    }
}
