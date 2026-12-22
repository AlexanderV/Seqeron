// B10 R7-WP3 (F724-F726): Bowtie 2 --n-ceil function forms (SimpleFunc C/L/S/G, 1-3 tokens, minimum 0, min(nceil, rdlen)) and --ignore-quals.
// Oracle: tools/review/oracles/B10/bowtie2_heuristic_oracle.py `gen_nceil` (independent transcription of bt2_search.cpp ARG_N_CEIL, aligner_seed_policy.cpp
// PARSE_FUNC, simple_func.h and scoring.h initPens, read as TEXT): 150 single reads with 0-9 N columns.

using System.Text.Json;

namespace Seqeron.Genomics.Tests.Unit.Alignment;

[TestFixture]
public class SequenceAssembler_Bowtie2NCeil_R7WP3_Tests
{
    private static List<JsonElement> Rows() => OracleData.ReadRows("bowtie2_nceil_oracle.jsonl");

    [Test]
    public void NCeilForms_AndIgnoreQuals_MatchOracle()
    {
        int aligned = 0, ignoreQuals = 0, forms = 0;
        var seen = new HashSet<string>();
        foreach (var r in Rows())
        {
            string form = r.GetProperty("nceil").GetString()!;
            bool iq = r.GetProperty("ignore_quals").GetBoolean();
            var q = r.GetProperty("qual");
            var opts = new SequenceAssembler.ReadPlacementOptions
            {
                Heuristic = new SequenceAssembler.Bowtie2SearchOptions(), NCeil = SequenceAssembler.BowtieFunction.ParseNCeil(form), IgnoreQualities = iq,
            };
            string name = r.GetProperty("name").GetString()!;
            var got = SequenceAssembler.AlignRead(r.GetProperty("ref").GetString()!, r.GetProperty("read").GetString()!, opts, true,
                q.ValueKind == JsonValueKind.Null ? null : q.GetString(), 33, name);
            var e = r.GetProperty("expected");
            if (seen.Add(form)) forms++;
            if (iq) ignoreQuals++;
            if (e.ValueKind == JsonValueKind.Null)
            {
                Assert.That(got, Is.Null, $"case {name} ({form})");
                continue;
            }

            aligned++;
            Assert.That(got, Is.Not.Null, $"case {name} ({form})");
            Assert.Multiple(() =>
            {
                Assert.That(got!.Value.Position, Is.EqualTo(e.GetProperty("pos").GetInt32()), $"pos {name}");
                Assert.That(got.Value.ReferenceEnd, Is.EqualTo(e.GetProperty("end").GetInt32()), $"end {name}");
                Assert.That(got.Value.Reverse, Is.EqualTo(e.GetProperty("reverse").GetBoolean()), $"strand {name}");
                Assert.That(got.Value.Cigar, Is.EqualTo(e.GetProperty("cigar").GetString()), $"cigar {name}");
                Assert.That(got.Value.Score, Is.EqualTo(e.GetProperty("score").GetInt32()), $"score {name}");
                var sec = e.GetProperty("second");
                Assert.That(got.Value.SecondBestScore, Is.EqualTo(sec.ValueKind == JsonValueKind.Null ? (int?)null : sec.GetInt32()), $"second {name}");
                Assert.That(got.Value.Mapq, Is.EqualTo(e.GetProperty("mapq").GetInt32()), $"mapq {name}");
            });
        }

        Assert.That(aligned, Is.GreaterThanOrEqualTo(30));
        Assert.That(ignoreQuals, Is.GreaterThan(30));
        Assert.That(forms, Is.GreaterThanOrEqualTo(10));
    }

    [TestCase("L,0,0.15", 'L', 0.0, 0.15)]
    [TestCase("0,0.15", 'L', 0.0, 0.15)]
    [TestCase("3", 'L', 3.0, 0.15)]
    // F1350 (R16-WP4, real bowtie2 2.5.2): with one or two tokens "L," is always prepended (bt2_search.cpp ARG_N_CEIL), so "C,5" = "L,C,5": type L, the non-numeric token C reads as 0, coefficient 5
    [TestCase("C,5", 'L', 0.0, 5.0)]
    [TestCase("G,2", 'L', 0.0, 2.0)]
    [TestCase("Sqrt,1,0.5", 'S', 1.0, 0.5)]
    [TestCase("C,3,0.2", 'C', 3.0, 0.2)]
    [TestCase("1.5x", 'L', 1.5, 0.15)]
    public void ParseNCeil_FollowsArgNCeil(string text, char type, double constant, double coefficient)
    {
        var f = SequenceAssembler.BowtieFunction.ParseNCeil(text);
        Assert.That((f.Type, f.Constant), Is.EqualTo((type, constant)));
        Assert.That(f.Coefficient, Is.EqualTo(coefficient).Within(1e-6));
    }

    [Test]
    public void ParseNCeil_RejectsTooManyOrBadTokens()
    {
        Assert.Throws<ArgumentException>(() => SequenceAssembler.BowtieFunction.ParseNCeil("L,0,0.15,9"));
        Assert.Throws<ArgumentException>(() => SequenceAssembler.BowtieFunction.ParseNCeil("Q,1,2"));
        Assert.Throws<ArgumentException>(() => SequenceAssembler.BowtieFunction.ParseNCeil(""));
        // one or two tokens are never a type name: "Q,1" = "L,Q,1" and "L,x" = "L,L,x" parse (non-numeric tokens read as 0), as in the real binary
        Assert.That(SequenceAssembler.BowtieFunction.ParseNCeil("Q,1"), Is.EqualTo(new SequenceAssembler.BowtieFunction('L', 0, 1)));
        Assert.That(SequenceAssembler.BowtieFunction.ParseNCeil("L,x").Constant, Is.Zero);
    }

    [TestCase(100, 15)]
    [TestCase(20, 3)]
    public void NCeilValue_Linear015_IsTruncatedProduct(int length, int expected)
        => Assert.That(SequenceAssembler.BowtieFunction.ParseNCeil("L,0,0.15").NCeilValue(length), Is.EqualTo(expected));

    [Test]
    public void NCeilValue_ClampsAtZero_AndConstantIgnoresLength()
    {
        Assert.That(new SequenceAssembler.BowtieFunction('L', -50, 0.1).NCeilValue(100), Is.Zero);
        Assert.That(new SequenceAssembler.BowtieFunction('C', 7, 0.15).NCeilValue(1000), Is.EqualTo(7));
        Assert.That(SequenceAssembler.BowtieFunction.ParseNCeil("C,7,0.15").NCeilValue(1000), Is.EqualTo(7));
        Assert.That(SequenceAssembler.BowtieFunction.ParseNCeil("G,0,2").NCeilValue(100), Is.EqualTo((int)(2 * Math.Log(100))));
        // the cap at the read length (min(nceil, rdlen) of bt2_search.cpp) is applied by NCeilFor, not by the function value
        Assert.That(SequenceAssembler.BowtieFunction.ParseNCeil("C,100,0").NCeilValue(30), Is.EqualTo(100));
    }

    [Test]
    public void IgnoreQualities_MakesEveryMismatchCostTheMaximumPenalty()
    {
        string reference = "ACGTTGCAAGCTTAGGCCATATCGCGATTACGGATCCATGCAAGTCCGATTAGC";
        string read = reference.Substring(10, 30).Remove(15, 1).Insert(15, reference[25] == 'A' ? "C" : "A");
        string lowQual = new('#', 30); // Q2: minimum mismatch penalty 2
        var plain = SequenceAssembler.AlignRead(reference, read, SequenceAssembler.ReadPlacementOptions.EndToEnd, true, lowQual, 33, "r");
        var ign = SequenceAssembler.AlignRead(reference, read, SequenceAssembler.ReadPlacementOptions.EndToEnd with { IgnoreQualities = true }, true, lowQual, 33, "r");
        Assert.That(plain, Is.Not.Null);
        Assert.That(plain!.Value.Score, Is.EqualTo(-2));
        Assert.That(ign!.Value.Score, Is.EqualTo(-6));
    }
}
