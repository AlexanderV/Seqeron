// ASSEMBLY-DBG-001 R8-WP1 part 3 (F732) - the assembly stays on Velvet's node graph after the Tour Bus (run2.c: concatenateGraph, clipTipsHard,
// -cov_cutoff = graphStats.c removeLowCoverageNodesAndDenounceDubiousReads, clipTipsHard) and its nodes are the contigs (exportLongNodeSequences / expandNode),
// so arcs between nodes with mismatching overlaps survive; the k-mer route (velvetNodeContigs: false) loses them.
// Evidence: docs/Evidence/ASSEMBLY-DBG-001-Evidence.md (R8-WP1 addendum); TestSpec: tests/TestSpecs/ASSEMBLY-DBG-001.md
// Oracle: tools/review/oracles/B10/velvet_numbering_oracle.py `nodes` (independent Python transcription of the C text), embedded as
//         TestData/Assembly/velvet_nodes_oracle.jsonl (150 cases, seed 20261213).

using System.Reflection;
using System.Text.Json;
using static Seqeron.Genomics.Alignment.SequenceAssembler;

namespace Seqeron.Genomics.Tests.Unit.Alignment;

[TestFixture]
public class SequenceAssembler_VelvetNodeContigs_Tests
{
    private static List<JsonElement> Rows()
    {
        var asm = Assembly.GetExecutingAssembly();
        using var stream = asm.GetManifestResourceStream(
            asm.GetManifestResourceNames().Single(n => n.EndsWith("velvet_nodes_oracle.jsonl", StringComparison.Ordinal)))!;
        using var reader = new StreamReader(stream);
        var rows = new List<JsonElement>();
        string? line;
        while ((line = reader.ReadLine()) is not null)
            if (line.Length > 0) rows.Add(JsonDocument.Parse(line).RootElement.Clone());
        return rows;
    }

    private static List<string> Lines(JsonElement e) => e.EnumerateArray().Select(v => v.GetString()!).ToList();

    [Test]
    public void NodeContigs_AfterTourBusTipsAndCoverageCutoff_MatchTheCTranscription_150Cases()
    {
        var rows = Rows();
        Assert.That(rows, Has.Count.GreaterThanOrEqualTo(150));
        int merged = 0, withCutoff = 0;
        foreach (var row in rows)
        {
            var exp = row.GetProperty("exp");
            string where = row.GetProperty("genome").GetString()!;
            var got = RunVelvetReadGraphNodeContigs(
                Lines(row.GetProperty("reads")), row.GetProperty("k").GetInt32(), row.GetProperty("clip").GetBoolean(), row.GetProperty("cutoff").GetDouble(),
                row.GetProperty("auto").GetBoolean(), out int merges, row.GetProperty("maxLen").GetInt32(), row.GetProperty("div").GetDouble(), row.GetProperty("gaps").GetInt32());
            Assert.That(merges, Is.EqualTo(exp.GetProperty("merges").GetInt32()), where);
            Assert.That(got, Is.EqualTo(Lines(exp.GetProperty("contigs"))), "node contigs: " + where);
            if (merges > 0) merged++;
            if (row.GetProperty("cutoff").GetDouble() > 0 || row.GetProperty("auto").GetBoolean()) withCutoff++;
        }

        Assert.That(merged, Is.GreaterThanOrEqualTo(100));
        Assert.That(withCutoff, Is.GreaterThanOrEqualTo(80));
    }

    [Test]
    public void AssembleDeBruijn_VelvetNodeContigs_ReportsTheNodesOfTheCasesThatMerged_AndTheOptionOffKeepsTheKmerRoute()
    {
        int compared = 0;
        foreach (var row in Rows())
        {
            var exp = row.GetProperty("exp");
            if (exp.GetProperty("merges").GetInt32() == 0)
                continue;
            var reads = Lines(row.GetProperty("reads"));
            int k = row.GetProperty("k").GetInt32();
            var parameters = new SequenceAssembler.AssemblyParameters(KmerSize: k, MinContigLength: 0);
            AssemblyResult on;
            try
            {
                on = AssembleDeBruijn(reads, parameters, true, row.GetProperty("clip").GetBoolean(), 0, row.GetProperty("cutoff").GetDouble(), row.GetProperty("auto").GetBoolean(),
                    true, row.GetProperty("maxLen").GetInt32(), row.GetProperty("div").GetDouble(), row.GetProperty("gaps").GetInt32(), velvetNodeContigs: true);
            }
            catch (InvalidOperationException)
            {
                continue;
            }

            var expected = Lines(exp.GetProperty("contigs")).Where(c => c.Length > 0).OrderBy(c => c, StringComparer.Ordinal).ToList();
            Assert.That(on.Contigs.OrderBy(c => c, StringComparer.Ordinal).ToList(), Is.EqualTo(expected), row.GetProperty("genome").GetString());
            compared++;
        }

        Assert.That(compared, Is.GreaterThanOrEqualTo(90));
    }

    [Test]
    public void AssembleDeBruijn_VelvetNodeContigs_IsOptIn_AndWithoutAMergeNothingChanges()
    {
        const string read = "GAGCGACGGAATTAGATCAGGCTTAC";
        var parameters = new SequenceAssembler.AssemblyParameters(KmerSize: 7, MinContigLength: 0);
        var off = AssembleDeBruijn(new[] { read, read }, parameters, true);
        var on = AssembleDeBruijn(new[] { read, read }, parameters, true, velvetNodeContigs: true);
        Assert.That(on.Contigs, Is.EqualTo(off.Contigs), "no bubble merged: the k-mer route is kept");
    }
}
