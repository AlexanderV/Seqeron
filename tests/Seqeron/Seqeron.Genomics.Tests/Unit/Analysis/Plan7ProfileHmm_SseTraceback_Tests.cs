// B14 WP9 (closes B10 F2193): the single-precision striped Forward matrix and the 200 stochastic traces of a multi-domain region, bit for bit against hmmsearch 3.4.
// Oracle: tools/review/oracles/B14/hmmer_region_trace_oracle.py — hmmer-3.4 built from source with p7_domaindef.c region_trace_ensemble instrumented to print the FNV-1a hash of the
// Forward matrix and every sampled segment pair (its report is identical to that of the Debian hmmsearch 3.4 on the whole corpus).

using System.Text;
using Seqeron.Genomics.Tests.Unit.Chromosome;

namespace Seqeron.Genomics.Tests.Unit.Analysis;

[TestFixture]
public class Plan7ProfileHmm_SseTraceback_Tests
{
    /// <summary>The eight targets whose domain definition differed while the traceback read a double matrix (F2193).</summary>
    [TestCase("f0_t275", 3, 266, 0x55a9f7f22a8e745eUL, 3222, 0x5242ddaed1250826UL, "3-17,11-34,20-44,37-58,47-71,65-89,74-124,110-141,128-150,137-163,146-168,155-182,173-195,191-216,200-222,209-250,236-266")]
    [TestCase("f0_t331", 6, 51, 0x10fa08a3e61bc545UL, 644, 0xe25a5ca598807a98UL, "7-23,18-32,24-51")]
    [TestCase("f1_t49", 1, 269, 0x14b3722168eb28afUL, 400, 0xe65abb031b4e35d1UL, "1-155,150-269")]
    [TestCase("f1_t355", 1, 139, 0x2bd38e70e699715aUL, 1234, 0x3127e19f3a284d1eUL, "1-37,21-58,35-66,46-75,54-85,65-95,74-106,85-120,94-127,125-139")]
    [TestCase("f4_t307", 4, 150, 0x4f1db13ab2cf785bUL, 2238, 0x43a1bde5e211bffcUL, "4-23,18-32,23-51,32-68,61-88,70-97,78-103,93-112,105-132,113-138,136-150")]
    [TestCase("f5_t99", 2, 344, 0x5c734767661d6e97UL, 5595, 0xe1e1c14a87436512UL, "2-19,18-31,30-43,42-55,54-67,66-79,78-91,90-103,102-115,114-127,126-139,138-151,150-163,162-175,174-187,186-199,198-211,210-223,222-235,234-247,246-259,258-271,270-283,282-295,294-307,306-319,318-331,330-344")]
    [TestCase("f5_t331", 15, 167, 0x11f80f5a878eb99bUL, 3243, 0x0ef3874e4c2464c3UL, "15-24,22-33,32-42,41-51,50-60,58-69,68-78,78-87,86-96,95-105,104-114,113-123,122-133,131-141,140-150,149-159,158-167")]
    [TestCase("f6_t19", 1, 116, 0x82fd95ed2bef136cUL, 1180, 0x3216189d0fc4e5b6UL, "1-116")]
    public void RegionEnsemble_EqualsInstrumentedHmmsearch(string target, int start, int end, ulong forwardHash, int segments, ulong segmentHash, string envelopes)
    {
        int family = target[1] - '0';
        var (hmms, targets, _) = Plan7ProfileHmm_HmmsearchDefaultReal_R16WP18_Tests.Load("hmmer_h74_oracle.jsonl");
        string sequence = targets[family].Single(t => t.Item1 == target).Item2;

        var (hash, sampled) = hmms[family].DebugRegionEnsemble(sequence, start, end);
        string text = string.Join('\n', sampled.Select(s => $"{s.Sample} {s.SqFrom} {s.SqTo} {s.HmmFrom} {s.HmmTo}"));
        var inRegion = hmms[family].FindDomains(sequence).Where(d => d.EnvelopeStart >= start && d.EnvelopeEnd <= end);

        Assert.Multiple(() =>
        {
            Assert.That(hash, Is.EqualTo(forwardHash), "bytes of the Forward matrix");
            Assert.That(sampled, Has.Count.EqualTo(segments), "sampled B..E segments");
            Assert.That(Fnv1a(Encoding.ASCII.GetBytes(text)), Is.EqualTo(segmentHash), "sampled segment pairs");
            Assert.That(string.Join(',', inRegion.Select(d => $"{d.EnvelopeStart}-{d.EnvelopeEnd}")), Is.EqualTo(envelopes));
        });
    }

    /// <summary>
    /// O and U score as K and C, but Easel averages even a one-member degeneracy (<c>esl_abc_FExpectScore</c>: s * p / p in float), which changes the last bit of some match odds:
    /// f1_t49 with K written as O and C as U has another Forward matrix and the same traces. The alignment shows the letters of the input.
    /// </summary>
    [Test]
    public void PyrrolysineAndSelenocysteine_FollowEaselRounding()
    {
        var (hmms, targets, _) = Plan7ProfileHmm_HmmsearchDefaultReal_R16WP18_Tests.Load("hmmer_h74_oracle.jsonl");
        string sequence = targets[1].Single(t => t.Item1 == "f1_t49").Item2.Replace('K', 'O').Replace('C', 'U');

        var (hash, sampled) = hmms[1].DebugRegionEnsemble(sequence, 1, 269);
        var hits = hmms[1].FindDomainHits(sequence);

        Assert.Multiple(() =>
        {
            Assert.That(hash, Is.EqualTo(0x123403d52f1a1317UL));
            Assert.That(sampled, Has.Count.EqualTo(400));
            Assert.That(hits.Select(h => (h.AlignmentStart, h.AlignmentEnd, h.HmmFrom, h.HmmTo)), Is.EqualTo(new[] { (1, 152, 1, 152), (151, 269, 102, 220) }));
            Assert.That(hits[0].AlignedTarget, Does.Contain("O").And.Contain("U").And.Not.Contain("K").And.Not.Contain("C"));
        });
    }

    private static ulong Fnv1a(byte[] bytes)
    {
        ulong hash = 1469598103934665603UL;
        foreach (byte b in bytes) hash = unchecked((hash ^ b) * 1099511628211UL);
        return hash;
    }
}
