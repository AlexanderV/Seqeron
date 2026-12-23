using NUnit.Framework;
using Seqeron.Genomics.Alignment;
using Seqeron.Mcp.Alignment.Tools;

namespace Seqeron.Mcp.Alignment.Tests;

/// <summary>R6-WP2: MCP wrappers of IDBA-UD pre-correction + scaffolding (assemble_idba_ud) and SGA containment removal with remodelling (process_sga_string_graph).</summary>
[TestFixture]
public class IdbaUdSgaToolsTests
{
    private static string Rc(string s) => string.Concat(s.Reverse().Select(c => c switch { 'A' => 'T', 'C' => 'G', 'G' => 'C', _ => 'A' }));

    private static string[] PairedReads(int seed, int genomeLength = 700, int pairs = 500)
    {
        var rng = new Random(seed);
        string g = new(Enumerable.Range(0, genomeLength).Select(_ => "ACGT"[rng.Next(4)]).ToArray());
        var reads = new List<string>();
        for (int i = 0; i < pairs; i++)
        {
            int s = rng.Next(0, g.Length - 250);
            string frag = g.Substring(s, 250);
            reads.Add(frag.Substring(0, 60));
            reads.Add(Rc(frag).Substring(0, 60));
        }

        return reads.ToArray();
    }

    [Test]
    public void AssembleIdbaUd_Binding_DelegatesToCore()
    {
        var reads = PairedReads(3);
        var dto = AlignmentTools.AssembleIdbaUd(reads, new[] { 17, 25, 33 }, minContigLength: 50, preCorrection: true, scaffold: true);
        var opts = new IdbaCorrectionOptions();
        var core = SequenceAssembler.AssembleIdbaUd(reads, new[] { 17, 25, 33 }, 50, 1, 2, true, opts,
            new IdbaContigGraphOptions(PreCorrection: true), new IdbaScaffoldOptions(3, 50, opts));
        Assert.Multiple(() =>
        {
            Assert.That(dto.Assembly.Contigs, Is.EqualTo(core.Assembly.Contigs));
            Assert.That(dto.ScaffoldLevels, Has.Length.EqualTo(core.Scaffolds!.Levels.Count));
            Assert.That(dto.FinalScaffolds, Is.EqualTo(core.Scaffolds!.Scaffolds));
        });
    }

    [Test]
    public void AssembleIdbaUd_NoScaffold_ReturnsNoLevels_AndMultiKPreCorrectionFlagReachesTheOptions()
    {
        var reads = PairedReads(4);
        var dto = AlignmentTools.AssembleIdbaUd(reads, new[] { 17, 25 }, minContigLength: 50, scaffold: false);
        Assert.That(dto.ScaffoldLevels, Is.Empty);
        Assert.That(dto.FinalScaffolds, Is.Empty);
        var multi = AlignmentTools.AssembleDeBruijnMultiK(reads, new[] { 17, 25, 33 }, 50, idbaContigGraph: true, idbaPreCorrection: true);
        var core = SequenceAssembler.AssembleDeBruijnMultiK(reads, new[] { 17, 25, 33 }, 50, contigGraph: new IdbaContigGraphOptions(PreCorrection: true));
        Assert.That(multi.Contigs, Is.EqualTo(core.Contigs));
        Assert.Throws<ArgumentException>(() => AlignmentTools.AssembleIdbaUd(reads, null!));
    }

    /// <summary>R10-WP18 (F971): one fixed insert size (sd = 0) makes the reference scaffolder read normal_cdf_table[INT_MIN] (real idba_ud 1.1.3 segfaults); the flag reaches the core.</summary>
    [Test]
    public void AssembleIdbaUd_ThrowOnReferenceUndefinedNormalCdf_ReachesTheScaffolder()
    {
        var rnd = new Random(5);
        string g = new(Enumerable.Range(0, 4000).Select(_ => "ACGT"[rnd.Next(4)]).ToArray());
        var reads = new List<string>();
        for (int st = 0; st + 400 <= g.Length; st += 7)
        {
            bool gap1 = st < 2100 && st + 60 > 1900, gap2 = st + 340 < 2100 && st + 400 > 1900;
            if (gap1 || gap2) continue;
            reads.Add(g.Substring(st, 60));
            reads.Add(Rc(g.Substring(st + 340, 60)));
        }

        var arr = reads.ToArray();
        var ks = new[] { 20, 30, 40 };
        Assert.That(AlignmentTools.AssembleIdbaUd(arr, ks).FinalScaffolds, Is.Not.Empty);
        Assert.Throws<InvalidOperationException>(() => AlignmentTools.AssembleIdbaUd(arr, ks, throwOnReferenceUndefinedNormalCdf: true));
    }

    [Test]
    public void ProcessSgaStringGraph_Binding_DelegatesToCore_AndRejectsNull()
    {
        string g = "TGCATCGGATCCAGTTCAGGCTAAGCTTGACCGATAGGCATTCAGCGTATGCCAGTAG";
        var vs = new[]
        {
            new SgaVertexInputDto("X", g[0..30]), new SgaVertexInputDto("Y", g[10..40], true), new SgaVertexInputDto("Z", g[20..50]), new SgaVertexInputDto("W", g[8..42]),
        };
        var os = new[]
        {
            new SgaOverlapInputDto("X", "Y", 10, 29, 30, 0, 19, 30, false), new SgaOverlapInputDto("Y", "Z", 10, 29, 30, 0, 19, 30, false),
            new SgaOverlapInputDto("X", "W", 8, 29, 30, 0, 21, 34, false), new SgaOverlapInputDto("W", "Z", 12, 33, 34, 0, 21, 30, false),
        };
        var dto = AlignmentTools.ProcessSgaStringGraph(vs, os, minOverlap: 5, exactMode: false, simplify: false, smoothingRounds: 0, fullAssemble: false);
        var core = SequenceAssembler.ProcessSgaStringGraph(
            vs.Select(v => new SgaVertexInput(v.Id, v.Sequence, v.SubstringContained)).ToList(),
            os.Select(o => new SgaOverlapInput(o.Id1, o.Id2, o.Start1, o.End1, o.Length1, o.Start2, o.End2, o.Length2, o.IsReverse)).ToList(),
            SgaGraphOptions.GraphPrimitives with { MinOverlap = 5 });
        Assert.Multiple(() =>
        {
            Assert.That(dto.Vertices.Select(v => v.Id), Is.EqualTo(core.Vertices.Select(v => v.Id)));
            Assert.That(dto.ContainedRemoved, Is.EqualTo(core.ContainedRemoved));
            Assert.That(dto.Vertices.Select(v => v.Edges.Length), Is.EqualTo(core.Vertices.Select(v => v.Edges.Count)));
            Assert.That(dto.Vertices.Select(v => v.Id), Is.EquivalentTo(new[] { "W", "X", "Z" }));
            Assert.That(AlignmentTools.ProcessSgaStringGraph(vs, os, minOverlap: 5, hashOrder: false, exactMode: false, simplify: false, smoothingRounds: 0, fullAssemble: false).Vertices.Select(v => v.Id), Is.EqualTo(new[] { "W", "X", "Z" }), "hashOrder = false: ascending id order (the earlier convention)");
        });
        Assert.Throws<ArgumentException>(() => AlignmentTools.ProcessSgaStringGraph(null!, os));
        Assert.Throws<ArgumentException>(() => AlignmentTools.ProcessSgaStringGraph(vs, null!));
    }

    /// <summary>R7-WP3 (F728): <c>process_sga_asqg</c> delegates to ProcessSgaAsqg (oracle sga_asqg_oracle.py, 130 graphs in the Genomics tests).</summary>
    [Test]
    public void ProcessSgaAsqg_DelegatesAndRejectsMalformedText()
    {
        string asqg = "HT\tVN:i:1\tER:f:0.05\tOL:i:4\tTE:i:0\nVT\ta\tACGTACGTAC\nVT\tb\tGTACGTACGT\nED\ta b 2 9 10 0 7 10 0 0\n";
        var dto = AlignmentTools.ProcessSgaAsqg(asqg, exactMode: false, simplify: false, smoothingRounds: 0, fullAssemble: false);
        var core = SequenceAssembler.ProcessSgaAsqg(asqg, exactMode: false, simplify: false, smoothingRounds: 0, fullAssemble: false);
        Assert.That(dto.Asqg, Is.EqualTo(core.Asqg));
        Assert.That(dto.Graph.Vertices.Select(v => v.Id), Is.EqualTo(core.Graph.Vertices.Select(v => v.Id)));
        Assert.That(dto.Asqg, Does.StartWith("HT\tVN:i:1\tER:f:0.05\tOL:i:4\tCN:i:0\tTE:i:0\nVT\ta\tACGTACGTAC\nVT\tb\tGTACGTACGT\n"));
        Assert.That(dto.Warnings, Is.Empty);
        Assert.That(AlignmentTools.ProcessSgaAsqg("VT\ta\tACGT\n", exactMode: false, simplify: false, smoothingRounds: 0, fullAssemble: false).Warnings, Is.EqualTo(new[] { "Warning: ASQG does not have transitive tag" }));
        Assert.Throws<ArgumentException>(() => AlignmentTools.ProcessSgaAsqg(""));
        Assert.Throws<ArgumentException>(() => AlignmentTools.ProcessSgaAsqg("XX\tfoo\n"));
    }
}
