using NUnit.Framework;
using System.Text;
using Seqeron.Genomics.Alignment;
using Seqeron.Mcp.Alignment.Tools;

namespace Seqeron.Mcp.Alignment.Tests;

/// <summary>
/// R25b (F2340-F2364): the MCP wrappers expose cutadapt demultiplexing / side outputs / adapter index, SSPACE TAB libraries with evidence and dot graph, and
/// Velvet's binary sequence store, and delegate to the core (core oracles: real cutadapt 4.4, sspace 2.1.1, velvet 1.2.10).
/// </summary>
[TestFixture]
public class R25bToolsTests
{
    private static SequencingReadDto Read(string name, string sequence) => new(name, sequence, new string('I', sequence.Length));

    [Test]
    public void TrimReadPairs_Demultiplexes_AndReturnsFilesAndInfoText()
    {
        var reads = new[] { Read("a", "ACGTAGGGGGGGGGG"), Read("b", "TTTTTGGGGGGGGGG"), Read("c", "CCCCCCCCCCCC") };

        var r = AlignmentTools.TrimReadPairs(reads, adapters1: new[] { "-g first=^ACGTA", "-g ^TTTTT" }, output: "d_{name}.fq", infoFile: true);

        Assert.Multiple(() =>
        {
            Assert.That(r.Files!.Select(f => f.Path), Is.EquivalentTo(new[] { "d_first.fq", "d_1.fq", "d_unknown.fq" }));
            Assert.That(r.Files!.Single(f => f.Path == "d_first.fq").Reads.Single().Sequence, Is.EqualTo("GGGGGGGGGG"));
            Assert.That(r.Files!.Single(f => f.Path == "d_unknown.fq").Reads.Single().Name, Is.EqualTo("c"));
            Assert.That(r.InfoText, Does.StartWith("a\t0\t0\t5\t\tACGTA\tGGGGGGGGGG\tfirst\t"));
            Assert.That(r.Counts.Output, Is.EqualTo(3));
        });
        Assert.Throws<ArgumentException>(() => AlignmentTools.TrimReadPairs(reads, adapters1: new[] { "-g ^ACGTA" }, output: "d_{name}.fq", discardTrimmed: true));
    }

    [Test]
    public void TrimAdapters_AdapterIndex_LetsTheFirstAdapterWinAnAmbiguousAffix()
    {
        var adapters = new[] { "AAAAAA", "AAAAAC", "GGGGGG", "TTTTTT", "CCCCCC", "GTGTGT" }.Select(s => new AdapterInput(s, "anchored_front")).ToArray();

        var plain = AlignmentTools.TrimAdapters(new[] { "AAAAACGTGTAC" }, adapters, errorRate: 0.2, indels: false);
        var indexed = AlignmentTools.TrimAdapters(new[] { "AAAAACGTGTAC" }, adapters, errorRate: 0.2, indels: false, adapterIndex: true);

        Assert.Multiple(() =>
        {
            Assert.That(plain.Reads[0].Matches[0].AdapterIndex, Is.EqualTo(1));
            Assert.That(indexed.Reads[0].Matches[0].AdapterIndex, Is.EqualTo(0));
        });
    }

    [Test]
    public void SspaceScaffold_TabLibrary_ReturnsScaffoldsEvidenceAndDotGraph()
    {
        var random = new Random(25);
        string genome = new(Enumerable.Range(0, 1300).Select(_ => "ACGT"[random.Next(4)]).ToArray());
        var contigs = new[] { genome[..600], genome[700..] };
        var tab = new StringBuilder();
        for (int i = 0; i < 8; i++)
            tab.Append(System.Globalization.CultureInfo.InvariantCulture, $"left\t{450 + i}\t{500 + i}\tright\t{150 + i}\t{100 + i}\n");

        var r = AlignmentTools.SspaceScaffold(contigs, new[] { new SspaceLibraryDto("t", null, 350, 0.5, "FR", tab.ToString()) },
            contigNames: new[] { "left", "right" }, dotGraph: true);
        var core = SequenceAssembler.RunSspace(contigs,
            new[] { new SspaceLibrary("t", Array.Empty<(string, string)>(), 350, 0.5) { TabRecords = SequenceAssembler.ParseSspaceTabFile(tab.ToString()) } },
            new SspaceOptions { ContigNames = new[] { "left", "right" } });

        Assert.Multiple(() =>
        {
            Assert.That(r.Scaffolds, Is.EqualTo(core.Scaffolds));
            Assert.That(r.Scaffolds, Has.Length.EqualTo(1));
            Assert.That(r.Evidence, Is.EqualTo(core.Evidence));
            Assert.That(r.Evidence, Does.Contain("f_tig1|size600|links8|gaps"));
            Assert.That(r.DotGraph, Does.Contain("tig1 -> tig2"));
            Assert.That(r.Libraries[0].PairsUsed, Is.EqualTo(8));
        });
        Assert.Throws<ArgumentException>(() => AlignmentTools.SspaceScaffold(contigs, new[] { new SspaceLibraryDto("t", null, 350, 0.5) }));
    }

    [Test]
    public void ResolveRepeats_CreateBinary_AndCnyReadFile_GiveTheContigsOfTheTextReads()
    {
        var random = new Random(26);
        string genome = new(Enumerable.Range(0, 400).Select(_ => "ACGT"[random.Next(4)]).ToArray());
        string fasta = string.Concat(Enumerable.Range(0, 71).Select(i => $">r{i}\n{genome.Substring(i * 5, 45)}\n"));
        var text = new VelvetReadFileDto(Convert.ToBase64String(Encoding.ASCII.GetBytes(fasta)));

        var plain = AlignmentTools.ResolveRepeatsWithReadPairs([], 21, null, null, null, readFiles: [text], createBinary: true);
        var reused = AlignmentTools.ResolveRepeatsWithReadPairs([], 21, null, null, null,
            readFiles: [new VelvetReadFileDto(plain.BinarySequences!.CnyUnifiedSeqBase64, "cny")]);

        Assert.Multiple(() =>
        {
            Assert.That(plain.ContigCount, Is.GreaterThan(0));
            Assert.That(reused.Contigs, Is.EqualTo(plain.Contigs));
            Assert.That(plain.BinarySequences!.Names, Does.StartWith(">r0\t1\t0\n"));
            Assert.That(Convert.FromBase64String(plain.BinarySequences!.CnyUnifiedSeqBase64).AsSpan(4, 4).SequenceEqual("CSQ0"u8), Is.True);
        });
        Assert.Throws<ArgumentException>(() => AlignmentTools.ResolveRepeatsWithReadPairs([], 21, null, null, null, createBinary: true));
    }
}
