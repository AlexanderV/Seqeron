// ASSEMBLY-COVER-001 R33b: bowtie2 --score-min with fewer than three tokens (2.5.2: bt2_search.cpp ARG_SCORE_MIN, aligner_seed_policy.cpp PARSE_FUNC / MIN=,
// bt2_search.cpp match-bonus check with SimpleFunc::alwaysPositive). Expected values cross-checked with the installed bowtie2 2.5.2
// (tools/review/oracles/B10/bowtie2_scoremin_real_oracle.py).

using Seqeron.Genomics.Alignment;
using Seqeron.Genomics.Tests.Helpers;
using static Seqeron.Genomics.Alignment.SequenceAssembler;

namespace Seqeron.Genomics.Tests.Unit.Alignment;

[TestFixture]
public class SequenceAssembler_ScoreMin_R33b_Tests
{
    [TestCase("C", false, 'C', -0.6, -0.6)]
    [TestCase("C", true, 'C', 20.0, 8.0)]
    [TestCase("L,-0.4", false, 'L', -0.4, -0.6)]
    [TestCase("L,-0.4", true, 'L', -0.4, 8.0)]
    [TestCase("L,,-0.2", false, 'L', -0.2, -0.6)]
    [TestCase("L,-0.4,", false, 'L', -0.4, -0.6)]
    [TestCase("S,x", false, 'S', 0.0, -0.6)]
    [TestCase("Linear,-1,-0.5", false, 'L', -1.0, -0.5)]
    public void ParseScoreMin_KeepsModeDefaultsForMissingParts(string text, bool local, char type, double c, double k)
    {
        var f = BowtieFunction.ParseScoreMin(text, local);
        Assert.That(f.Type, Is.EqualTo(type));
        Assert.That(f.Constant, Is.EqualTo(c).Within(1e-6));
        Assert.That(f.Coefficient, Is.EqualTo(k).Within(1e-6));
    }

    [TestCase("")]
    [TestCase(",L")]
    [TestCase("-0.6")]
    [TestCase("L,1,2,3")]
    public void ParseScoreMin_RejectsWhatBowtie2Rejects(string text) => Assert.Throws<ArgumentException>(() => BowtieFunction.ParseScoreMin(text));

    [Test]
    public void LocalMode_FloorThatCanBeNonPositive_IsRejected_AsByBowtie2()
    {
        string reference = "CAGTTGCAGGTCAAGCTAGGCTAACGGTTCAAGTCCATGGAC";
        foreach (string bad in new[] { "C,-20", "L,-0.4,,-0.3", "C,-30,5" })
            Assert.Throws<ArgumentException>(() => AlignRead(reference, reference[..30],
                options: new ReadPlacementOptions { Mode = PlacementMode.Local, ScoreMin = BowtieFunction.ParseScoreMin(bad, local: true) }), bad);
        Assert.That(AlignRead(reference, reference[..30], options: new ReadPlacementOptions { Mode = PlacementMode.Local, ScoreMin = BowtieFunction.ParseScoreMin("C,30", true) }), Is.Not.Null);
    }

    [Test]
    public void ShortScoreMin_AlignsTheSameReadsAsBowtie2()
    {
        int rows = 0, errors = 0;
        foreach (var row in OracleData.ReadRows("bowtie2_scoremin_real_oracle.jsonl"))
        {
            bool local = row.GetProperty("local").GetBoolean();
            string text = row.GetProperty("scoreMin").GetString()!;
            string reference = row.GetProperty("reference").GetString()!;
            var reads = row.GetProperty("reads").EnumerateArray().Select(r => (Name: r[0].GetString()!, Seq: r[1].GetString()!, Qual: r[2].GetString()!)).ToList();
            ReadPlacementOptions Options() => new()
            {
                Mode = local ? PlacementMode.Local : PlacementMode.EndToEnd,
                ScoreMin = BowtieFunction.ParseScoreMin(text, local),
            };
            rows++;
            if (row.GetProperty("error").GetBoolean())
            {
                errors++;
                Assert.Throws<ArgumentException>(() => AlignRead(reference, reads[0].Seq, options: Options()), text);
                continue;
            }

            var expected = row.GetProperty("records").EnumerateArray().Select(r => r.GetString()!).ToList();
            var got = reads.Select(r =>
            {
                var a = AlignRead(reference, r.Seq, quality: r.Qual, options: Options(), readName: r.Name);
                return a is { } x ? $"{r.Name} {(x.Reverse ? 16 : 0)} {x.Position + 1} {x.Mapq} {x.Cigar} {x.Score}" : $"{r.Name} *";
            }).ToList();
            Assert.That(got, Is.EqualTo(expected), $"{(local ? "local" : "end-to-end")} {text}");
        }

        Assert.That(rows, Is.GreaterThanOrEqualTo(40));
        Assert.That(errors, Is.GreaterThanOrEqualTo(3));
    }
}
