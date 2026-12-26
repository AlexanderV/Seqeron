using NUnit.Framework;
using Seqeron.Mcp.Alignment.Tools;
using Core = Seqeron.Genomics.Alignment;

namespace Seqeron.Mcp.Alignment.Tests;

/// <summary>B10 R34c: <c>assemble_spades_rna</c> and <c>mode = rna</c> (rnaSPAdes) of the SPAdes tools delegate to the core.</summary>
[TestFixture]
public class R34cSpadesRnaToolsTests
{
    private static string Rc(string x) => new(x.Reverse().Select(c => c switch { 'A' => 'T', 'C' => 'G', 'G' => 'C', _ => 'A' }).ToArray());

    /// <summary>One gene of three exons with a skipped-exon isoform, fragments of 250 bases every few positions.</summary>
    private static string[] Pairs()
    {
        var rng = new Random(3401);
        string Random(int n) => new(Enumerable.Range(0, n).Select(_ => "ACGT"[rng.Next(4)]).ToArray());
        string a = Random(400), b = Random(300), c = Random(400);
        var reads = new List<string>();
        foreach (var (transcript, step) in new[] { (a + b + c, 4), (a + c, 9) })
            for (int s = 0; s + 250 <= transcript.Length; s += step) { reads.Add(transcript.Substring(s, 100)); reads.Add(Rc(transcript.Substring(s + 150, 100))); }
        return reads.ToArray();
    }

    [Test]
    public void Tool_EqualsTheCore_AndTheModeOfTheOtherTools()
    {
        var reads = Pairs();
        var library = new Core.SpadesPairedLibrary(250, 10);
        var core = Core.SequenceAssembler.AssembleDeBruijnSpadesRna(reads, [library]);
        var tool = AlignmentTools.AssembleSpadesRna(reads, [new SpadesLibraryInput(250, 10)]);
        Assert.That(core.Transcripts.Select(t => t.Name), Is.EqualTo(new[] { "NODE_1_length_1099_cov_26.183810_g0_i0" }), "rnaspades.py 3.15.5 -t 1 on these reads");
        Assert.That(tool.KSizes, Is.EqualTo(new[] { 33, 49 }));
        Assert.That(tool.Transcripts.Select(t => (t.Name, t.Sequence)), Is.EqualTo(core.Transcripts.Select(t => (t.Name, t.Sequence))));
        Assert.That(tool.SoftFilteredTranscripts.Select(t => t.Name), Is.EqualTo(core.SoftFilteredTranscripts.Select(t => t.Name)));
        Assert.That(tool.HardFilteredTranscripts.Select(t => t.Name), Is.EqualTo(core.HardFilteredTranscripts.Select(t => t.Name)));

        var paths = AlignmentTools.EstimateSpadesPaths(reads, null, [new SpadesLibraryInput(250, 10)], mode: "rna");
        Assert.That(paths.Contigs.Select(c => c.Sequence), Is.EqualTo(core.Transcripts.Select(t => t.Sequence)));

        var assembled = AlignmentTools.AssembleDeBruijnSpades(reads, null, pairedInsertSize: 250, pairedInsertSizeDeviation: 10, mode: "rnaspades", qualities: Enumerable.Repeat(new string('I', 100), reads.Length).ToArray()!);
        var expected = Core.SequenceAssembler.AssembleDeBruijnSpades(reads, null, pairedLibrary: library, mode: Core.SpadesAssemblyMode.Rna);
        Assert.That(assembled.Contigs, Is.EqualTo(expected.Contigs), "no BayesHammer in RNA mode, also with qualities");

        var info = AlignmentTools.EstimateSpadesPairInfo(reads, null, [new SpadesLibraryInput(250, 10)], mode: "rna");
        Assert.That(info.MinEdgeLengthForEstimation, Is.GreaterThanOrEqualTo(500), "min_edge_length_for_is_count");
    }

    [Test]
    public void Tool_RefusesWhatSpadesPyRefuses()
    {
        var reads = Pairs();
        Assert.That(() => AlignmentTools.AssembleSpadesRna(reads, strandSpecificity: "xx"), Throws.InstanceOf<ArgumentException>());
        Assert.That(() => AlignmentTools.AssembleSpadesRna(reads, [new SpadesLibraryInput(2000, 100, Type: "mp")]), Throws.InstanceOf<ArgumentException>());
        Assert.That(() => AlignmentTools.AssembleDeBruijnSpades(reads, null, careful: true, mode: "rna"), Throws.InstanceOf<ArgumentException>());
        Assert.That(() => AlignmentTools.AssembleDeBruijnSpades(reads, null, bayesHammer: true, mode: "rna"), Throws.InstanceOf<ArgumentException>());
    }
}
