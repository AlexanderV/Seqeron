using NUnit.Framework;
using Seqeron.Mcp.Alignment.Tools;

namespace Seqeron.Mcp.Alignment.Tests;

/// <summary>
/// B10 R13 (F1070-F1072): <c>assemble_sga_asqg</c> against the real <c>sga assemble</c> 0.10.15 (apt package sga 0.10.15-7). The input is the <c>sga overlap -m 30</c> ASQG of five disjoint
/// 160-base genomes (two 100-base reads each, alternate strands); the expected text is the real <c>sga assemble -m 30 -x 0 -b 0</c> <c>-contigs.fa</c>: five contigs numbered and ordered by the bucket
/// order of Bigraph's sparse_hash_map (contig-4, 0, 3, 2, 1), each on the strand the real simplify() produced. Wider evidence (23 assemblies, byte-equal contigs / variants / graph) is in
/// tests/Seqeron/Seqeron.Genomics.Tests SequenceAssembler_SgaHashOrder_R13_Tests.
/// </summary>
[TestFixture]
public class AssembleSgaAsqgTests
{
    private const string Asqg = "HT\tVN:i:1\tER:f:0\tOL:i:30\tIN:Z:reads.pp.fa\tCN:i:1\tTE:i:0\nVT\tr0\tGGATCACAGTCTACACTGCTCACTCCAACCCCGGCCCCTGAGTCCGAGGAGAGGGTGCTTCAGAGTATGTATACCACTGGGTAGGATACGGCGGAGGGCA\tSS:i:0\nVT\tr1\tCAGAGTATGTATACCACTGGGTAGGATACGGCGGAGGGCACGTCAATACGGTTCAATGCCCTACTGCATGCTCTTGTGGTTCATCTGCATGGAGAGGGTG\tSS:i:0\nVT\tr2\tGGCATGGGTGGGGGTGCTGGCCCGTGATCTGGACCTCCCATCCACAGCTCATTGTACCGAGTGTAGAGAGGGGCTTGTCCTTCCAGATAGCGTTTCTGTT\tSS:i:0\nVT\tr3\tAAAAATGTACTTGCCATCCCCGTTAACCGCAGTAGCATAGTCGATTAGCACCTACACCGAAACAGAAACGCTATCTGGAAGGACAAGCCCCTCTCTACAC\tSS:i:0\nVT\tr4\tTCGTAGATGTGCCTTGCTAACGAAAGTATTAAACACGTCCCTCACAATAGAATCATAGTTGGACGCGCGACGGCCGTTCCAGAAAATCTTTGAATACTCA\tSS:i:0\nVT\tr5\tGGACGCGCGACGGCCGTTCCAGAAAATCTTTGAATACTCAATCCTGCGGGTTCGGTGACCTAAAACCCATTGATTGTGTTACCCAGTTCGAGCGCATAGG\tSS:i:0\nVT\tr6\tGAATTCAGGTCCACACATGGCTGGATCCCCATGATATTCAAGAACTATACATTAAGTTGAACCTCCAGAACACATGTTTCAGTCACGTAGTGCCATCATC\tSS:i:0\nVT\tr7\tGGCTGGTCCGCGAGTCACGTTTTTTCCACGGCTCGATCATTGATGCTACATTCCGTGATCGATGATGGCACTACGTGACTGAAACATGTGTTCTGGAGGT\tSS:i:0\nVT\tr8\tTTTAGGTCTTCTACTTAACTACAACTGTTCCGCGGCGGCATTGCCCTTAACTAGCGTTACTAACTAGAGTTTTACTGACGGAAAGTGAGCAAAGGCTAAC\tSS:i:0\nVT\tr9\tTAACTAGAGTTTTACTGACGGAAAGTGAGCAAAGGCTAACGTTATTCCGTGAGCACGGGACATCCATTCTTCGTGAGCTACAGCTCGAGAATCAGCTTCT\tSS:i:0\nED\tr1 r0 0 39 100 60 99 100 0 0\nED\tr3 r2 60 99 100 60 99 100 1 0\nED\tr5 r4 0 39 100 60 99 100 0 0\nED\tr7 r6 60 99 100 60 99 100 1 0\nED\tr9 r8 0 39 100 60 99 100 0 0\n";
    private const string RealContigs = ">contig-4 160 0\nTTTAGGTCTTCTACTTAACTACAACTGTTCCGCGGCGGCATTGCCCTTAACTAGCGTTACTAACTAGAGTTTTACTGACGGAAAGTGAGCAAAGGCTAACGTTATTCCGTGAGCACGGGACATCCATTCTTCGTGAGCTACAGCTCGAGAATCAGCTTCT\n>contig-0 160 0\nGAATTCAGGTCCACACATGGCTGGATCCCCATGATATTCAAGAACTATACATTAAGTTGAACCTCCAGAACACATGTTTCAGTCACGTAGTGCCATCATCGATCACGGAATGTAGCATCAATGATCGAGCCGTGGAAAAAACGTGACTCGCGGACCAGCC\n>contig-3 160 0\nGGATCACAGTCTACACTGCTCACTCCAACCCCGGCCCCTGAGTCCGAGGAGAGGGTGCTTCAGAGTATGTATACCACTGGGTAGGATACGGCGGAGGGCACGTCAATACGGTTCAATGCCCTACTGCATGCTCTTGTGGTTCATCTGCATGGAGAGGGTG\n>contig-2 160 0\nTCGTAGATGTGCCTTGCTAACGAAAGTATTAAACACGTCCCTCACAATAGAATCATAGTTGGACGCGCGACGGCCGTTCCAGAAAATCTTTGAATACTCAATCCTGCGGGTTCGGTGACCTAAAACCCATTGATTGTGTTACCCAGTTCGAGCGCATAGG\n>contig-1 160 0\nAAAAATGTACTTGCCATCCCCGTTAACCGCAGTAGCATAGTCGATTAGCACCTACACCGAAACAGAAACGCTATCTGGAAGGACAAGCCCCTCTCTACACTCGGTACAATGAGCTGTGGATGGGAGGTCCAGATCACGGGCCAGCACCCCCACCCATGCC\n";

    [Test]
    public void AssembleSgaAsqg_HashOrder_EqualsRealSgaContigsFile()
    {
        var r = AlignmentTools.AssembleSgaAsqg(Asqg, minOverlap: 30, trimRounds: 0, smoothingRounds: 0);
        Assert.That(r.ContigsFasta, Is.EqualTo(RealContigs));
        Assert.That(r.Contigs.Select(c => c.Id), Is.EqualTo(new[] { "contig-4", "contig-0", "contig-3", "contig-2", "contig-1" }));
        Assert.That(r.Contigs.Select(c => c.Coverage), Is.All.EqualTo(2));
        Assert.That(r.VariantsFasta, Is.Empty);
        Assert.That(r.GraphAsqg, Does.StartWith("HT\tVN:i:1"));
    }

    [Test]
    public void AssembleSgaAsqg_IdOrder_GivesTheSameContigsInAnotherOrderOrStrand()
    {
        var real = AlignmentTools.AssembleSgaAsqg(Asqg, minOverlap: 30, trimRounds: 0, smoothingRounds: 0);
        var sorted = AlignmentTools.AssembleSgaAsqg(Asqg, minOverlap: 30, trimRounds: 0, smoothingRounds: 0, hashOrder: false);
        Assert.That(sorted.ContigsFasta, Is.Not.EqualTo(real.ContigsFasta));
        Assert.That(sorted.Contigs, Has.Length.EqualTo(5));
        Assert.That(sorted.Contigs.Select(c => c.Sequence.Length), Is.All.EqualTo(160));
    }

    [Test]
    public void AssembleSgaAsqg_RealDefaultsTrimShortContigs()
    {
        // -l 300 (default) removes every 160-base island, as the real program does.
        var r = AlignmentTools.AssembleSgaAsqg(Asqg, minOverlap: 30);
        Assert.That(r.Contigs, Is.Empty);
        Assert.That(r.ContigsFasta, Is.Empty);
    }

    [Test]
    public void ProcessSgaAsqg_Defaults_AreThoseOfSgaAssemble()
    {
        // real program: trim (-l 300) removes every 160-base island; with -x 0 the five contigs remain under their contig-N ids.
        Assert.That(AlignmentTools.ProcessSgaAsqg(Asqg, minOverlap: 30).Graph.Vertices, Is.Empty);
        var r = AlignmentTools.ProcessSgaAsqg(Asqg, minOverlap: 30, trimRounds: 0);
        Assert.That(r.Graph.Vertices.Select(v => v.Id), Is.EquivalentTo(new[] { "contig-0", "contig-1", "contig-2", "contig-3", "contig-4" }));
        Assert.That(r.Asqg, Is.EqualTo(AlignmentTools.AssembleSgaAsqg(Asqg, minOverlap: 30, trimRounds: 0).GraphAsqg));
        var primitive = AlignmentTools.ProcessSgaAsqg(Asqg, minOverlap: 30, exactMode: false, simplify: false, smoothingRounds: 0, fullAssemble: false);
        Assert.That(primitive.Graph.Vertices, Has.Length.EqualTo(10));
    }

    [Test]
    public void AssembleSgaAsqg_RejectsEmptyAsqg()
        => Assert.Throws<ArgumentException>(() => AlignmentTools.AssembleSgaAsqg("  "));

    [Test]
    public void AssembleSgaAsqg_MalformedAsqg_IsAnArgumentException()
        => Assert.Throws<ArgumentException>(() => AlignmentTools.AssembleSgaAsqg("XX\tfoo\n"));
}
