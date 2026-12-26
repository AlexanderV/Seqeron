// ASSEMBLY-STRINGGRAPH-001 R33b: the remaining sga preprocess options (-p 1/2 with --pe-orphans, --phred64, --suffix, --discard-quality, -r/-c, --min-gc/--max-gc,
// --permute-ambiguous, -s, --seed). Sources read as text (jts/sga v0.10.15): SGA/preprocess.cpp, Util/SeqReader.cpp, Util/Util.cpp (getPairID), Util/Alphabet.cpp, Util/Quality.h.
// Oracle: tools/review/oracles/B10/sga_preprocess_options_real_oracle.py (apt sga 0.10.15).

using System.Text.Json;
using Seqeron.Genomics.Alignment;
using Seqeron.Genomics.Infrastructure;
using Seqeron.Genomics.Tests.Helpers;
using static Seqeron.Genomics.Alignment.SequenceAssembler;

namespace Seqeron.Genomics.Tests.Unit.Alignment;

[TestFixture]
public class SequenceAssembler_SgaPreprocessOptions_R33b_Tests
{
    private static List<SgaRead> Reads(JsonElement file) => file.EnumerateArray()
        .Select(r => new SgaRead(r[0].GetString()!, r[1].GetString()!) { Quality = r[2].GetString() }).ToList();

    private static List<(string, string, string)> Rows(IEnumerable<SgaRead> reads) => reads.Select(r => (r.Id, r.Sequence, r.Quality ?? string.Empty)).ToList();

    [Test]
    public void SgaPreprocess_AllOptions_EqualsRealSgaPreprocess()
    {
        int cases = 0, paired = 0, orphans = 0, permuted = 0, sampled = 0, adapters = 0;
        foreach (var row in OracleData.ReadRows("sga_preprocess_options_real_oracle.jsonl"))
        {
            var o = row.GetProperty("options");
            var options = new SgaPreprocessOptions
            {
                MinLength = o.GetProperty("minLength").GetInt32(), PrimerCheck = o.GetProperty("primerCheck").GetBoolean(),
                Phred64 = o.GetProperty("phred64").GetBoolean(), DiscardQuality = o.GetProperty("discardQuality").GetBoolean(),
                PermuteAmbiguous = o.GetProperty("permute").GetBoolean(), SampleFraction = o.GetProperty("sample").GetDouble(),
                Seed = o.GetProperty("seed").GetUInt32(), Suffix = o.GetProperty("suffix").GetString(),
                AdapterForward = o.GetProperty("adapters").GetBoolean() ? "GTGACTGGAGTTC" : null,
                AdapterReverse = o.GetProperty("adapters").GetBoolean() ? "ACACTCTTTCCCTACACG" : null,
                MinGc = o.GetProperty("minGc").ValueKind == JsonValueKind.Null ? null : o.GetProperty("minGc").GetDouble(),
                MaxGc = o.GetProperty("maxGc").ValueKind == JsonValueKind.Null ? null : o.GetProperty("maxGc").GetDouble(),
                DustFilter = o.GetProperty("dustFilter").GetBoolean(), QualityTrim = o.GetProperty("qualityTrim").GetInt32(),
                QualityFilter = o.GetProperty("qualityFilter").GetInt32(), HardClip = o.GetProperty("hardClip").GetInt32(),
            };
            var files = row.GetProperty("files").EnumerateArray().Select(Reads).ToList();
            int mode = o.GetProperty("peMode").GetInt32();
            IReadOnlyList<SgaRead> kept, lost;
            if (mode == 0)
            {
                (kept, lost) = (SgaPreprocess(files[0], options), Array.Empty<SgaRead>());
            }
            else
            {
                var result = mode == 1 ? SgaPreprocessPaired(files[0], files[1], options) : SgaPreprocessInterleaved(files[0], options);
                (kept, lost) = (result.Reads, result.Orphans);
                paired++;
            }

            string name = row.GetProperty("name").GetString()!;
            Assert.That(Rows(kept), Is.EqualTo(Rows(Reads(row.GetProperty("kept")))), name);
            Assert.That(Rows(lost), Is.EqualTo(Rows(Reads(row.GetProperty("orphans")))), name + " orphans");
            cases++;
            orphans += lost.Count;
            if (options.PermuteAmbiguous) permuted++;
            if (options.SampleFraction is > 0 and < 1) sampled++;
            if (options.AdapterForward is not null) adapters++;
        }

        Assert.That(new[] { cases, paired, orphans, permuted, sampled, adapters }, Is.All.GreaterThan(100));
    }

    [Test]
    public void GlibcRandom_SeedOne_IsTheCSequence()
    {
        // glibc rand() after srand(1) (and without srand).
        var random = new GlibcRandom(1);
        Assert.That(Enumerable.Range(0, 5).Select(_ => random.Next()),
            Is.EqualTo(new[] { 1804289383, 846930886, 1681692777, 1714636915, 1957747793 }));
        Assert.That(new GlibcRandom(0).Next(), Is.EqualTo(1804289383));
    }

    [Test]
    public void AdapterRemoval_CutsFirstForwardOccurrence_ElseReverse_WithQualities()
    {
        var options = new SgaPreprocessOptions { MinLength = 0, AdapterForward = "TTTT", AdapterReverse = "GGG" };
        var got = SgaPreprocess(new[]
        {
            new SgaRead("f", "ACTTTTACGGGTTTT") { Quality = "ABCDEFGHIJKLMNO" },
            new SgaRead("r", "ACGGGAC"),
        }, options);
        Assert.That(Rows(got), Is.EqualTo(new[] { ("f", "ACACGGGTTTT", "ABGHIJKLMNO"), ("r", "ACAC", "") }));
    }

    [Test]
    public void Paired_EqualIds_GetSuffixAndMateNumbers_FailedMateMakesAnOrphan()
    {
        var options = new SgaPreprocessOptions { MinLength = 4, Suffix = "_s" };
        var result = SgaPreprocessPaired(
            new[] { new SgaRead("p", "ACGTA"), new SgaRead("q", "ACGTA"), new SgaRead("x/1", "ACGTA") },
            new[] { new SgaRead("p", "CCGTA"), new SgaRead("q", "AC"), new SgaRead("y/2", "ACGTA") }, options);
        Assert.That(result.Reads.Select(r => r.Id), Is.EqualTo(new[] { "p_s/1", "p_s/2", "x/1", "y/2" }));
        Assert.That(result.Orphans.Select(r => r.Id), Is.EqualTo(new[] { "q_s/1" }));
        Assert.That(result.MismatchedPairReads, Is.EqualTo(2));
    }

    [Test]
    public void SingleEnd_PermuteGcPhred64DiscardQuality()
    {
        var permuted = SgaPreprocess(new[] { new SgaRead("a", "nryACGT.") }, new SgaPreprocessOptions { MinLength = 0, PermuteAmbiguous = true, Seed = 1, PrimerCheck = false });
        // rand() = 1804289383, 846930886, 1681692777, 1714636915, 1957747793 -> N: ACGT[3], R: AG[0], Y: CT[1], '.'->N: ACGT[3].
        Assert.That(permuted.Single().Sequence, Is.EqualTo("TATACGTT"));
        var gc = new SgaPreprocessOptions { MinLength = 0, MinGc = 0.5, PrimerCheck = false };
        Assert.That(SgaPreprocess(new[] { new SgaRead("lo", "AAAC"), new SgaRead("hi", "AACC") }, gc).Select(r => r.Id), Is.EqualTo(new[] { "hi" }));
        var p64 = new SgaPreprocessOptions { MinLength = 0, Phred64 = true };
        Assert.That(SgaPreprocess(new[] { new SgaRead("a", "ACGT") { Quality = "@Bhh" } }, p64).Single().Quality, Is.EqualTo("!#II"));
        Assert.That(SgaPreprocess(new[] { new SgaRead("a", "ACGT") { Quality = "IIII" } }, p64 with { Phred64 = false, DiscardQuality = true }).Single().Quality, Is.Null);
        Assert.Throws<ArgumentException>(() => SgaPreprocess(new[] { new SgaRead("a", "ACGT") { Quality = "!!!!" } }, p64));
        Assert.Throws<ArgumentException>(() => SgaPreprocess(new[] { new SgaRead("a", "ACGT") }, new SgaPreprocessOptions { AdapterForward = "A" }));
        Assert.Throws<ArgumentOutOfRangeException>(() => SgaPreprocess(new[] { new SgaRead("a", "ACGT") }, new SgaPreprocessOptions { SampleFraction = double.NaN }));
        Assert.Throws<ArgumentException>(() => SgaPreprocessPaired(new[] { new SgaRead("", "ACGT") }, new[] { new SgaRead("b", "ACGT") }));
    }
}
