// B10 R7-WP3 (F728): SGA ASQG text reader (SGUtil::loadASQG record loop, ASQG::*Record::parse, SQG tags, Overlap stream extraction) and writer (Bigraph::writeASQG).
// Oracle: tools/review/oracles/B10/sga_asqg_oracle.py (independent transcription of the jts/sga text; the graph model is sga_remodel_oracle.py): 130 graphs (header tag
// subsets, SS tags, CN / TE variants, load minimum overlap, max edges, identical removal, containment rounds) compared on the parsed structures AND the written text, plus 11 files SGA rejects.

using System.Text.Json;

namespace Seqeron.Genomics.Tests.Unit.Alignment;

[TestFixture]
public class SequenceAssembler_Asqg_R7WP3_Tests
{
    private static IEnumerable<JsonElement> Rows() => SequenceAssembler_IdbaContigGraph_Tests.ResourceRows("sga_asqg_oracle.jsonl");

    [Test]
    public void ParseAndProcess_MatchOracle_OnAllGraphs()
    {
        int ok = 0, errors = 0, withCn = 0, withWarning = 0, edgesWritten = 0, resolveCases = 0, resolveChanged = 0;
        foreach (var c in Rows())
        {
            string text = c.GetProperty("text").GetString()!;
            int load = c.GetProperty("loadMinOverlap").GetInt32(), maxEdges = c.GetProperty("maxEdges").GetInt32();
            bool exact = c.GetProperty("exact").GetBoolean();
            if (c.GetProperty("kind").GetString() == "error")
            {
                Assert.Throws<FormatException>(() => SequenceAssembler.ParseAsqg(text, load, maxEdges, exact), c.GetProperty("note").GetString()!);
                errors++;
                continue;
            }

            var file = SequenceAssembler.ParseAsqg(text, load, maxEdges, exact);
            var o = c.GetProperty("options");
            Assert.Multiple(() =>
            {
                Assert.That(file.Options.ErrorRate, Is.EqualTo(o.GetProperty("errorRate").GetDouble()), "ER");
                Assert.That(file.Options.MinOverlap, Is.EqualTo(o.GetProperty("minOverlap").GetInt32()), "OL");
                Assert.That(file.Options.HasTransitive, Is.EqualTo(o.GetProperty("hasTransitive").GetBoolean()), "TE");
                Assert.That(file.Options.ExactMode, Is.EqualTo(exact));
                Assert.That(file.Options.LoadMinOverlap, Is.EqualTo(load));
                Assert.That(file.Options.MaxEdges, Is.EqualTo(maxEdges));
                var cn = o.GetProperty("containmentHeader");
                Assert.That(file.Options.HasContainmentHeader, Is.EqualTo(cn.ValueKind == JsonValueKind.Null ? (bool?)null : cn.GetBoolean()), "CN");
                Assert.That(file.Vertices.Select(v => (v.Id, v.Sequence, v.SubstringContained)),
                    Is.EqualTo(c.GetProperty("vertices").EnumerateArray().Select(v => (v[0].GetString()!, v[1].GetString()!, v[2].GetBoolean()))));
                Assert.That(file.Overlaps.Select(v => (v.Id1, v.Id2, v.Start1, v.End1, v.Length1, v.Start2, v.End2, v.Length2, v.IsReverse, v.NumDiffs)),
                    Is.EqualTo(c.GetProperty("overlaps").EnumerateArray().Select(v => (v[0].GetString()!, v[1].GetString()!, v[2].GetInt32(), v[3].GetInt32(), v[4].GetInt32(),
                        v[5].GetInt32(), v[6].GetInt32(), v[7].GetInt32(), v[8].GetBoolean(), v[9].GetInt32()))));
                Assert.That(file.Warnings, Is.EqualTo(c.GetProperty("warnings").EnumerateArray().Select(w => w.GetString()!)));
            });
            int resolve = c.GetProperty("resolveSmallRepeatLength").GetInt32();
            bool ri = c.GetProperty("removeIdentical").GetBoolean(), rc = c.GetProperty("removeContained").GetBoolean();
            var run = SequenceAssembler.ProcessSgaAsqg(text, load, maxEdges, exact, ri, rc, resolve, simplify: false, smoothingRounds: 0, hashOrder: false, fullAssemble: false);
            string written = c.GetProperty("written").GetString()!;
            Assert.That(run.Asqg, Is.EqualTo(written), "written ASQG");
            if (resolve > 0)
            {
                resolveCases++;
                if (SequenceAssembler.ProcessSgaAsqg(text, load, maxEdges, exact, ri, rc, simplify: false, smoothingRounds: 0, hashOrder: false, fullAssemble: false).Asqg != written) resolveChanged++;
            }

            // the graph result agrees with the records written
            Assert.That(run.Graph.Vertices.Select(v => v.Id), Is.EqualTo(written.Split('\n').Where(l => l.StartsWith("VT\t")).Select(l => l.Split('\t')[1])));
            ok++;
            if (o.GetProperty("containmentHeader").ValueKind != JsonValueKind.Null) withCn++;
            if (file.Warnings.Count > 0) withWarning++;
            edgesWritten += written.Split('\n').Count(l => l.StartsWith("ED\t"));
        }

        Assert.That(ok, Is.GreaterThanOrEqualTo(120));
        Assert.That(errors, Is.EqualTo(11));
        Assert.That(withCn, Is.GreaterThan(30));
        Assert.That(withWarning, Is.GreaterThan(20));
        Assert.That(edgesWritten, Is.GreaterThan(1000));
        Assert.That(resolveCases, Is.GreaterThan(60));
        Assert.That(resolveChanged, Is.GreaterThanOrEqualTo(8), "the small-repeat visitor must change a share of the graphs");
    }

    [TestCase("1e-05", "1e-05")]
    [TestCase("0.000123456789", "0.000123457")]
    [TestCase("123456789", "1.23457e+08")]
    [TestCase("0.04", "0.04")]
    [TestCase("0.1", "0.1")]
    [TestCase("100000", "100000")]
    [TestCase("1234567", "1.23457e+06")]
    [TestCase("0.0001", "0.0001")]
    [TestCase("0.00009999", "9.999e-05")]
    [TestCase("0.05", "0.05")]
    [TestCase("1", "1")]
    public void WrittenHeader_ErrorRate_FormatsLikeCxxFloatOutput(string er, string expected)
    {
        string asqg = $"HT\tVN:i:1\tER:f:{er}\tOL:i:5\tTE:i:1\nVT\ta\tACGTACGTAC\n";
        var run = SequenceAssembler.ProcessSgaAsqg(asqg, exactMode: false, simplify: false, smoothingRounds: 0, hashOrder: false, fullAssemble: false);
        Assert.That(run.Asqg.Split('\n')[0], Is.EqualTo($"HT\tVN:i:1\tER:f:{expected}\tOL:i:5\tCN:i:0\tTE:i:1"));
    }

    [Test]
    public void Parse_HeaderlessFile_UsesLoadDefaults()
    {
        var f = SequenceAssembler.ParseAsqg("VT\ta\tACGT\nVT\tb\tCGTA\n");
        Assert.That(f.Options.MinOverlap, Is.Zero);
        Assert.That(f.Options.HasTransitive, Is.True, "no TE tag: transitive edges assumed");
        Assert.That(f.Options.HasContainmentHeader, Is.Null);
        Assert.That(f.Warnings, Is.EqualTo(new[] { "Warning: ASQG does not have transitive tag" }));
        Assert.That(f.Vertices, Has.Count.EqualTo(2));
    }

    [Test]
    public void Parse_ContainmentSubstringTag_AndEdgeFieldIsOneSpaceSeparatedTabField()
    {
        var f = SequenceAssembler.ParseAsqg("HT\tVN:i:1\tTE:i:0\nVT\ta\tACGTACGT\tSS:i:1\nVT\tb\tCGTACGTA\nED\ta b 1 7 8 0 6 8 0 2\n");
        Assert.That(f.Vertices[0].SubstringContained, Is.True);
        Assert.That(f.Vertices[1].SubstringContained, Is.False);
        Assert.That(f.Overlaps.Single(), Is.EqualTo(new SgaOverlapInput("a", "b", 1, 7, 8, 0, 6, 8, false, 2)));
        Assert.Throws<ArgumentNullException>(() => SequenceAssembler.ParseAsqg(null!));
    }
}
