// ASSEMBLY-DBG-001 R8-WP1 part 3 (F732) - the assembly stays on Velvet's node graph after the Tour Bus (run2.c: concatenateGraph, clipTipsHard,
// -cov_cutoff = graphStats.c removeLowCoverageNodesAndDenounceDubiousReads, clipTipsHard) and its nodes are the contigs (exportLongNodeSequences / expandNode),
// so arcs between nodes with mismatching overlaps survive; the k-mer route (velvetNodeContigs: false) loses them.
// R10-WP2 (F812): velvetNodeContigs is now the DEFAULT (Velvet has no other path); false = the earlier k-mer route, kept as the explicit documented deviation.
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
    private static List<JsonElement> Rows(string suffix = "velvet_nodes_oracle.jsonl")
    {
        var asm = Assembly.GetExecutingAssembly();
        using var stream = asm.GetManifestResourceStream(
            asm.GetManifestResourceNames().Single(n => n.EndsWith(suffix, StringComparison.Ordinal)))!;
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
    public void AssembleDeBruijn_VelvetNodeContigs_ReportsTheNodesOfTheCasesThatMerged_ByDefault_AndTheOptionOffKeepsTheKmerRoute()
    {
        int compared = 0, offDiffers = 0;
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
                    true, row.GetProperty("maxLen").GetInt32(), row.GetProperty("div").GetDouble(), row.GetProperty("gaps").GetInt32());   // default = node route
            }
            catch (InvalidOperationException)
            {
                continue;
            }

            var expected = Lines(exp.GetProperty("contigs")).Where(c => c.Length > 0).OrderBy(c => c, StringComparer.Ordinal).ToList();
            Assert.That(on.Contigs.OrderBy(c => c, StringComparer.Ordinal).ToList(), Is.EqualTo(expected), row.GetProperty("genome").GetString());
            compared++;
            var off = AssembleDeBruijn(reads, parameters, true, row.GetProperty("clip").GetBoolean(), 0, row.GetProperty("cutoff").GetDouble(), row.GetProperty("auto").GetBoolean(),
                true, row.GetProperty("maxLen").GetInt32(), row.GetProperty("div").GetDouble(), row.GetProperty("gaps").GetInt32(), velvetNodeContigs: false);
            if (!off.Contigs.OrderBy(c => c, StringComparer.Ordinal).SequenceEqual(expected)) offDiffers++;
        }

        Assert.That(compared, Is.GreaterThanOrEqualTo(90));
        Assert.That(offDiffers, Is.GreaterThanOrEqualTo(20), "the k-mer route (documented deviation) differs from Velvet's node contigs on a large share of the merged cases");
    }

    [Test]
    public void AssembleDeBruijn_VelvetNodeContigs_IsTheDefault_AndWithoutAMergeBothRoutesAgree()
    {
        const string read = "GAGCGACGGAATTAGATCAGGCTTAC";
        var parameters = new SequenceAssembler.AssemblyParameters(KmerSize: 7, MinContigLength: 0);
        var def = AssembleDeBruijn(new[] { read, read }, parameters, true);
        var on = AssembleDeBruijn(new[] { read, read }, parameters, true, velvetNodeContigs: true);
        var off = AssembleDeBruijn(new[] { read, read }, parameters, true, velvetNodeContigs: false);
        Assert.That(def.Contigs, Is.EqualTo(on.Contigs));
        Assert.That(on.Contigs, Is.EqualTo(off.Contigs), "no bubble merged: the k-mer route is used by both settings");
        // F711 / F880: Velvet makes no node for k-mers seen once at the end of a read, so a lone read gives NO contig (real velveth/velvetg 1.2.10: "Final graph has 0 nodes");
        // the node route is used for every odd-k read-order assembly. The documented k-mer route (velvetNodeContigs: false) still assembles it to itself.
        Assert.That(AssembleDeBruijn(new[] { read }, parameters, true).Contigs, Is.Empty);
        Assert.That(AssembleDeBruijn(new[] { read }, parameters, true, velvetNodeContigs: false).Contigs, Has.Count.EqualTo(1));
    }

    [Test]
    public void NodeContigs_AfterTourBusTipsAndCoverageCutoff_MatchTheCTranscription_500FurtherCases_R10()
    {
        // R10-WP2: 500 further cases (seed 20261215, pool 8000; 400 with a merging Tour Bus, 540 of the 3000 generated cases clip tips, 542 use a cut-off).
        var rows = Rows("velvet_nodes_oracle_r10.jsonl");
        Assert.That(rows, Has.Count.EqualTo(500));
        int merged = 0, viaDefault = 0;
        foreach (var row in rows)
        {
            var exp = row.GetProperty("exp");
            string where = row.GetProperty("genome").GetString()!;
            var reads = Lines(row.GetProperty("reads"));
            int k = row.GetProperty("k").GetInt32();
            var got = RunVelvetReadGraphNodeContigs(reads, k, row.GetProperty("clip").GetBoolean(), row.GetProperty("cutoff").GetDouble(),
                row.GetProperty("auto").GetBoolean(), out int merges, row.GetProperty("maxLen").GetInt32(), row.GetProperty("div").GetDouble(), row.GetProperty("gaps").GetInt32());
            Assert.That(merges, Is.EqualTo(exp.GetProperty("merges").GetInt32()), where);
            Assert.That(got, Is.EqualTo(Lines(exp.GetProperty("contigs"))), "node contigs: " + where);
            if (merges == 0) continue;
            merged++;
            try
            {
                var viaPipeline = AssembleDeBruijn(reads, new SequenceAssembler.AssemblyParameters(KmerSize: k, MinContigLength: 0), true, row.GetProperty("clip").GetBoolean(), 0,
                    row.GetProperty("cutoff").GetDouble(), row.GetProperty("auto").GetBoolean(), true, row.GetProperty("maxLen").GetInt32(), row.GetProperty("div").GetDouble(), row.GetProperty("gaps").GetInt32());
                Assert.That(viaPipeline.Contigs.OrderBy(c => c, StringComparer.Ordinal).ToList(), Is.EqualTo(Lines(exp.GetProperty("contigs")).Where(c => c.Length > 0).OrderBy(c => c, StringComparer.Ordinal).ToList()), "default pipeline: " + where);
                viaDefault++;
            }
            catch (InvalidOperationException)
            {
                // the dangling-heap-handle graphs (undefined behaviour in Velvet) keep the unitig-graph model
            }
        }

        Assert.That(merged, Is.GreaterThanOrEqualTo(380));
        Assert.That(viaDefault, Is.GreaterThanOrEqualTo(300));
    }
}
