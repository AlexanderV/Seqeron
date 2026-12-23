// ASSEMBLY-STRINGGRAPH-001 R10 (F816) — the removed-walk output of SGA's SGSmoothingVisitor (-variants.fa): the kept walk as variant-N/0 and every removed walk of the bubble as
// variant-N/i with IGD / ITD / MID / InternalCigar, plus the stdaln alignment and the antisense walk-string convention they depend on.
// Source: jts/sga master src/StringGraph/SGVisitors.cpp (SGSmoothingVisitor::visit: walkStrings / posStart / posEnd for both directions, aln_stdaln, gapPercent / totalPercent / maxIndel,
//         writeFastaRecord of m_outFile, m_numRemovedTotal), SGWalk.cpp getString (reverseAll for an antisense first edge), Edge.cpp getLabel, Util.cpp writeFastaRecord (80 columns),
//         assemble.cpp (one SGSmoothingVisitor object over all --bubble rounds; file prefix + "-variants.fa").
// Oracle: tools/review/oracles/B10/sga_variants_oracle.py — builds the walk strings natively from the model graph's Edge objects (not from oriented nodes), aligns with its own stdaln
//         transcription and writes the record text with Python's %g; sga_variants_oracle.jsonl: 140 graphs of 2-3 haplotypes (SNP / 1-3 base indel / double SNP between shared flanks, reads of
//         both strands), 90 of them with removed bubbles (78 simple, 16 complex); -d 0.05f / 0.15, -g 0.01f / 0.12, --max-indel 20 / 2 so that indel branches (I/D in the cigar, MID > 0) are logged too.

using System.Text.Json;
using Seqeron.Genomics.Alignment;
using static Seqeron.Genomics.Alignment.SequenceAssembler;

namespace Seqeron.Genomics.Tests.Unit.Alignment;

[TestFixture]
public class SequenceAssembler_SgaVariants_Tests
{
    private static SgaGraphResult Run(JsonElement c, int? rounds = null)
    {
        var vs = c.GetProperty("vertices").EnumerateArray().Select(v => new SgaVertexInput(v[0].GetString()!, v[1].GetString()!, v[2].GetBoolean())).ToList();
        var os = c.GetProperty("overlaps").EnumerateArray().Select(o => new SgaOverlapInput(
            o[0].GetString()!, o[1].GetString()!, o[2].GetInt32(), o[3].GetInt32(), o[4].GetInt32(), o[5].GetInt32(), o[6].GetInt32(), o[7].GetInt32(), o[8].GetBoolean(), o[9].GetInt32())).ToList();
        var opt = new SgaGraphOptions(c.GetProperty("errorRate").GetDouble(), c.GetProperty("minOverlap").GetInt32(), false, false, 0, 128, Simplify: false, FullAssemble: false, SmoothingRounds: rounds ?? c.GetProperty("rounds").GetInt32(),
            MaxBubbleDivergence: c.GetProperty("maxdiv").GetDouble(), MaxBubbleGapDivergence: c.GetProperty("maxgapdiv").GetDouble(), MaxBubbleIndelLength: c.GetProperty("maxindel").GetInt32(), HashOrder: false);
        return ProcessSgaStringGraph(vs, os, opt, false, true);
    }

    [Test]
    public void ProcessSgaStringGraph_VariantsFasta_MatchesOracle_140BubbleGraphs()
    {
        int cases = 0, withVariants = 0, records = 0, withIndel = 0, longRecords = 0;
        foreach (var c in SequenceAssembler_IdbaContigGraph_Tests.ResourceRows("sga_variants_oracle.jsonl"))
        {
            var got = Run(c);
            var exp = c.GetProperty("exp");
            Assert.That(got.SimpleBubblesRemoved, Is.EqualTo(exp.GetProperty("simple").GetInt32()), $"case {cases} simple");
            Assert.That(got.ComplexBubblesRemoved, Is.EqualTo(exp.GetProperty("complex").GetInt32()), $"case {cases} complex");
            string expected = exp.GetProperty("variants").GetString()!;
            Assert.That(got.VariantsFasta, Is.EqualTo(expected), $"case {cases} -variants.fa");
            var ev = exp.GetProperty("vertices").EnumerateArray().ToList();
            Assert.That(got.Vertices, Has.Count.EqualTo(ev.Count), $"case {cases} vertices");
            for (int i = 0; i < ev.Count; i++)
                Assert.That(got.Vertices[i].Sequence, Is.EqualTo(ev[i][3].GetString()), $"case {cases} vertex {i}");
            if (expected.Length > 0) withVariants++;
            records += expected.Split('\n').Count(l => l.StartsWith(">variant-", StringComparison.Ordinal));
            if (System.Text.RegularExpressions.Regex.IsMatch(expected, @"InternalCigar:\S*[ID]")) withIndel++;
            if (expected.Split('\n').Any(l => l.Length == 80)) longRecords++;
            cases++;
        }

        Assert.That(cases, Is.EqualTo(140));
        Assert.That(withVariants, Is.EqualTo(90));
        Assert.That(records, Is.GreaterThan(190));
        Assert.That(withIndel, Is.GreaterThan(8), "removed walks that differ from the kept one by a gap (I/D in the InternalCigar, MID > 0)");
        Assert.That(longRecords, Is.GreaterThan(40), "records wrapped at 80 columns");
    }

    [Test]
    public void ProcessSgaStringGraph_VariantsFasta_RecordGrammarAndNumbering()
    {
        var rows = SequenceAssembler_IdbaContigGraph_Tests.ResourceRows("sga_variants_oracle.jsonl");
        int checkedBubbles = 0;
        foreach (var c in rows)
        {
            string text = Run(c).VariantsFasta;
            if (text.Length == 0) continue;
            var records = new List<(string Header, string Seq)>();
            foreach (string block in text.Split('>', StringSplitOptions.RemoveEmptyEntries))
            {
                var lines = block.TrimEnd('\n').Split('\n');
                records.Add((lines[0], string.Concat(lines.Skip(1))));
                Assert.That(lines.Skip(1).Take(lines.Length - 2).All(l => l.Length == 80), Is.True, "all lines but the last are 80 columns");
                Assert.That(lines[^1].Length, Is.InRange(1, 80));
            }

            int bubble = -1, k = 0;
            foreach (var (header, seq) in records)
            {
                var m = System.Text.RegularExpressions.Regex.Match(header,
                    @"^variant-(\d+)/(\d+)(?: IGD:(\S+) ITD:(\S+) MID: (\d+) InternalCigar:(\S*))? (\d+)$");
                Assert.That(m.Success, Is.True, header);
                Assert.That(int.Parse(m.Groups[7].Value), Is.EqualTo(seq.Length), "the record header carries the sequence length");
                int n = int.Parse(m.Groups[1].Value), idx = int.Parse(m.Groups[2].Value);
                if (idx == 0)
                {
                    Assert.That(n, Is.EqualTo(bubble + 1), "variant-N numbers the removed bubbles 0, 1, 2 ... over all rounds");
                    Assert.That(m.Groups[3].Success, Is.False, "the kept walk has no figures");
                    bubble = n; k = 0; checkedBubbles++;
                }
                else
                {
                    Assert.That(n, Is.EqualTo(bubble));
                    Assert.That(idx, Is.EqualTo(++k));
                    Assert.That(m.Groups[3].Success && m.Groups[4].Success && m.Groups[5].Success, Is.True, header);
                    double igd = double.Parse(m.Groups[3].Value, System.Globalization.CultureInfo.InvariantCulture);
                    double itd = double.Parse(m.Groups[4].Value, System.Globalization.CultureInfo.InvariantCulture);
                    Assert.That(igd, Is.InRange(0.0, 0.12), "removed walks passed the gap limit (0.01f or 0.12 in this corpus)");
                    Assert.That(itd, Is.InRange(igd, 0.15), "total divergence includes the gap columns and passed the limit (0.05f or 0.15)");
                }
            }
        }

        Assert.That(checkedBubbles, Is.GreaterThan(80));
    }

    [Test]
    public void ProcessSgaStringGraph_NoSmoothing_NoVariants()
    {
        var c = SequenceAssembler_IdbaContigGraph_Tests.ResourceRows("sga_variants_oracle.jsonl").First(r => r.GetProperty("exp").GetProperty("variants").GetString()!.Length > 0);
        var opt = new SgaGraphOptions(0, c.GetProperty("minOverlap").GetInt32(), false, false, 0, 128, Simplify: true, SmoothingRounds: 0, FullAssemble: false, HashOrder: false);
        var vs = c.GetProperty("vertices").EnumerateArray().Select(v => new SgaVertexInput(v[0].GetString()!, v[1].GetString()!, v[2].GetBoolean())).ToList();
        var os = c.GetProperty("overlaps").EnumerateArray().Select(o => new SgaOverlapInput(
            o[0].GetString()!, o[1].GetString()!, o[2].GetInt32(), o[3].GetInt32(), o[4].GetInt32(), o[5].GetInt32(), o[6].GetInt32(), o[7].GetInt32(), o[8].GetBoolean(), o[9].GetInt32())).ToList();
        Assert.That(ProcessSgaStringGraph(vs, os, opt, false, true).VariantsFasta, Is.Empty);
    }

    // std::ostream << double, default precision 6 (%g): the figures IGD / ITD of a record.
    [TestCase(0.0, "0")]
    [TestCase(1.0, "1")]
    [TestCase(0.5, "0.5")]
    [TestCase(1.0 / 30, "0.0333333")]
    [TestCase(2.0 / 43, "0.0465116")]
    [TestCase(0.0001, "0.0001")]
    [TestCase(0.00001, "1e-05")]
    [TestCase(1.23456789e-7, "1.23457e-07")]
    [TestCase(100000.0, "100000")]
    [TestCase(1234567.0, "1.23457e+06")]
    [TestCase(0.05f, "0.05")]
    [TestCase(0.999999, "0.999999")]
    [TestCase(0.9999999, "1")]
    [TestCase(9.9999995e-5, "0.0001")]
    [TestCase(double.NaN, "-nan")]
    public void CppDouble_IsOstreamDefaultFormatting(double v, string expected) => Assert.That(CppDouble(v), Is.EqualTo(expected));
}
