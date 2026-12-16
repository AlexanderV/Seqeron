// B10 R14c (F1191): the multi-k driver of velveth (`velveth DIR m,M,s`, run.c: DIR_k for every k = m, m + s, ... < M) against the real velveth / velvetg 1.2.10
// (apt package velvet 1.2.10+dfsg1-8). Oracle: tools/review/oracles/B10/velvet_multik_real_oracle.py (real binaries; frozen velvet_multik_real_oracle.jsonl.gz: 40 calls on 20 specs, 4 of them
// rejected by velveth, with the directories velveth created and the contigs of velvetg on each).

using System.Text.Json;

namespace Seqeron.Genomics.Tests.Unit.Alignment;

[TestFixture]
public class SequenceAssembler_VelvetMultiK_R14c_Tests
{
    private static string Rc(string s) => string.Concat(s.Reverse().Select(c => c switch { 'A' => 'T', 'C' => 'G', 'G' => 'C', 'T' => 'A', _ => c }));

    private static string Canon(string s) { string r = Rc(s); return string.CompareOrdinal(s, r) <= 0 ? s : r; }

    private static List<JsonElement> Rows(string kind) => OracleData.ReadRows("velvet_multik_real_oracle.jsonl").Where(r => r.GetProperty("kind").GetString() == kind).ToList();

    private static List<string> Strings(JsonElement e) => e.EnumerateArray().Select(x => x.GetString()!).ToList();

    /// <summary>The call of a corpus row's spec text: "k", "m,M" or "m,M,s".</summary>
    private static (int First, int? Last, int? Step) Parse(string spec)
    {
        var parts = spec.Split(',').Select(int.Parse).ToArray();
        return (parts[0], parts.Length > 1 ? parts[1] : null, parts.Length > 2 ? parts[2] : null);
    }

    [Test]
    public void Corpus_HasTheDocumentedShape()
    {
        Assert.Multiple(() =>
        {
            Assert.That(Rows("ok"), Has.Count.EqualTo(36));
            Assert.That(Rows("error"), Has.Count.EqualTo(4));
            Assert.That(Rows("ok").Select(r => r.GetProperty("spec").GetString()).Distinct().Count(), Is.EqualTo(18));
        });
    }

    /// <summary>F1191: the hash lengths equal the directories the real velveth created, in its order (even m decremented, M exclusive and clipped to 32, odd / non-positive steps, single k clipped to 31).</summary>
    [Test]
    public void HashLengths_EqualTheDirectoriesOfTheRealVelveth()
    {
        foreach (var r in Rows("ok"))
        {
            string spec = r.GetProperty("spec").GetString()!;
            var (first, last, step) = Parse(spec);
            var expected = r.GetProperty("ks").EnumerateArray().Select(x => x.GetInt32()).ToList();
            Assert.That(SequenceAssembler.VelvethHashLengths(first, last, step), Is.EqualTo(expected), spec);
        }
    }

    /// <summary>velveth rejects m &gt;= M ("hashLengthMin &lt; hashLengthMax is required") and creates no directory.</summary>
    [Test]
    public void HashLengths_WhereTheRealVelvethCreatesNoDirectory_Throw()
    {
        foreach (var r in Rows("error"))
        {
            var (first, last, step) = Parse(r.GetProperty("spec").GetString()!);
            Assert.Throws<ArgumentOutOfRangeException>(() => SequenceAssembler.VelvethHashLengths(first, last, step), r.GetProperty("spec").GetString()!);
        }
    }

    /// <summary>F1191: the driver's contigs for every k equal the real velvetg's on the directory DIR_k (40 calls, 3-6 hash lengths each).</summary>
    [Test]
    public void Contigs_OfEveryHashLength_EqualTheRealVelvetg()
    {
        int hashes = 0;
        foreach (var r in Rows("ok"))
        {
            string spec = r.GetProperty("spec").GetString()!;
            var (first, last, step) = Parse(spec);
            var reads = Strings(r.GetProperty("reads"));
            var run = SequenceAssembler.ResolveRepeatsWithLibrariesAtHashLengths(reads, [], first, last, step, null, cleanGraph: true, coverageCutoff: 0, autoCoverageCutoff: false, emulatePackagedVelvetgUnguardedRead: true);
            var expectedKs = r.GetProperty("ks").EnumerateArray().Select(x => x.GetInt32()).ToList();
            Assert.That(run.Select(x => x.K), Is.EqualTo(expectedKs), spec);
            foreach (var (k, contigs) in run)
            {
                var expected = Strings(r.GetProperty("contigs").GetProperty(k.ToString()));
                Assert.That(contigs.Select(c => Canon(c.ToUpperInvariant())).OrderBy(c => c, StringComparer.Ordinal).ToList(), Is.EqualTo(expected), $"{spec} k={k}");
                hashes++;
            }
        }

        Assert.That(hashes, Is.GreaterThan(80));
    }

    /// <summary>One k of the driver is the single-k run: same contigs as ResolveRepeatsWithLibraries with that k.</summary>
    [Test]
    public void Driver_PerK_IsTheSingleKRun()
    {
        var reads = Strings(Rows("ok")[0].GetProperty("reads"));
        var run = SequenceAssembler.ResolveRepeatsWithLibrariesAtHashLengths(reads, [], 11, 17, 2, null, cleanGraph: true);
        Assert.That(run.Select(x => x.K), Is.EqualTo(new[] { 11, 13, 15 }));
        foreach (var (k, contigs) in run)
            Assert.That(contigs, Is.EqualTo(SequenceAssembler.ResolveRepeatsWithLibraries(reads, [], k, null, cleanGraph: true)), $"k={k}");
    }

    [TestCase(1, null, null, new[] { 1 })]
    [TestCase(30, null, null, new[] { 29 })]
    [TestCase(41, null, null, new[] { 31 })]
    [TestCase(11, 17, null, new[] { 11, 13, 15 })]
    [TestCase(10, 16, 3, new[] { 9, 13 })]
    [TestCase(9, 100, 10, new[] { 9, 19, 29 })]
    [TestCase(31, 32, 2, new[] { 31 })]
    [TestCase(3, 9, -4, new[] { 3, 5, 7 })]
    public void HashLengths_Examples(int first, int? last, int? step, int[] expected)
        => Assert.That(SequenceAssembler.VelvethHashLengths(first, last, step), Is.EqualTo(expected));

    [TestCase(0, null)]
    [TestCase(-3, null)]
    [TestCase(0, 9)]
    [TestCase(9, 9)]
    [TestCase(9, 5)]
    [TestCase(40, 31)]
    public void HashLengths_Invalid_Throw(int first, int? last)
        => Assert.Throws<ArgumentOutOfRangeException>(() => SequenceAssembler.VelvethHashLengths(first, last));

    // ---- fuzz ----

    [TestCase(1)]
    [TestCase(2)]
    [TestCase(3)]
    public void Fuzz_HashLengths_AreOddIncreasingAndBelowTheEnd(int seed)
    {
        var rng = new Random(seed);
        for (int i = 0; i < 600; i++)
        {
            int first = rng.Next(1, 45), last = first + rng.Next(-3, 40), step = rng.Next(-4, 12);
            IReadOnlyList<int> ks;
            try { ks = SequenceAssembler.VelvethHashLengths(first, last, step); }
            catch (ArgumentOutOfRangeException)
            {
                Assert.That(Math.Min(last, 32), Is.LessThanOrEqualTo(SequenceAssembler.VelvethHashLength(first)), $"{first},{last},{step} rejected only when M <= m");
                continue;
            }

            Assert.That(ks, Is.Not.Empty);
            Assert.That(ks[0], Is.EqualTo(SequenceAssembler.VelvethHashLength(first)));
            Assert.That(ks.All(k => k % 2 == 1 && k <= 31 && k < Math.Min(last, 32)), Is.True, $"{first},{last},{step}");
            for (int j = 1; j < ks.Count; j++)
                Assert.That(ks[j] - ks[j - 1], Is.EqualTo(step <= 0 ? 2 : (step % 2 == 1 ? step + 1 : step)));
        }
    }
}
