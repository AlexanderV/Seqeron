using NUnit.Framework;
using Seqeron.Genomics.Alignment;
using Seqeron.Mcp.Alignment.Tools;

namespace Seqeron.Mcp.Alignment.Tests;

/// <summary>
/// R15b (F1250-F1252): the MCP wrapper of the Pebble run exposes <c>velveth -strand_specific</c>, <c>-sam</c> / <c>-bam</c> input and the velvetg output files; the bindings delegate to the core
/// (oracle: real velveth / velvetg 1.2.10, velvet_sam_strand_real_oracle.py and velvet_files_real_oracle.py).
/// </summary>
[TestFixture]
public class VelvetSamStrandToolsTests
{
    private static string Genome(int seed, int length)
    {
        var rng = new Random(seed);
        return new string(Enumerable.Range(0, length).Select(_ => "ACGT"[rng.Next(4)]).ToArray());
    }

    private static string Rc(string s) => string.Concat(s.Reverse().Select(c => c switch { 'A' => 'T', 'C' => 'G', 'G' => 'C', _ => 'A' }));

    private static (string[] Sam, string[] Reference) SamFor(string genome)
    {
        var lines = new List<string> { "@HD\tVN:1.6", $"@SQ\tSN:chr1\tLN:{genome.Length}" };
        int i = 0;
        for (int p = 0; p + 40 <= genome.Length; p += 4, i++)
        {
            bool reverse = i % 3 == 0;
            lines.Add($"r{i}\t{(reverse ? 16 : 0)}\tchr1\t{p + 1}\t60\t40M\t*\t0\t0\t{genome.Substring(p, 40)}\t{new string('I', 40)}");
        }

        return (lines.ToArray(), ["chr1"]);
    }

    [Test]
    public void SamInput_Binding_DelegatesToCore()
    {
        string genome = Genome(11, 300);
        var (sam, headers) = SamFor(genome);
        var tool = AlignmentTools.ResolveRepeatsWithReadPairs([], 15, null, null, null, cleanGraph: true, references: [genome], samLines: sam, referenceNames: headers);
        var parsed = VelvetAlignmentReader.ReadSam(sam, headers);
        var core = SequenceAssembler.ResolveRepeatsWithLibraries(parsed.Sequences, [new PebbleLibrary(parsed.Pairs, null, null)], 15, null, cleanGraph: true, references: [genome],
            readMappings: parsed.Mappings.Select(m => (IReadOnlyList<(int, long)>?)m).ToList());
        Assert.That(tool.Contigs, Is.EqualTo(core.ToArray()));
        Assert.That(parsed.Mappings.Count(m => m.Count == 1), Is.GreaterThan(50));
    }

    [Test]
    public void BamAndSam_BothGiven_Throws()
    {
        var (sam, headers) = SamFor(Genome(12, 200));
        Assert.Throws<ArgumentException>(() => AlignmentTools.ResolveRepeatsWithReadPairs([], 15, null, null, null, samLines: sam, bamBase64: "AA==", referenceNames: headers));
    }

    [Test]
    public void SamInput_WithPairs_Throws()
    {
        var (sam, headers) = SamFor(Genome(13, 200));
        Assert.Throws<ArgumentException>(() => AlignmentTools.ResolveRepeatsWithReadPairs([new ReadPairDto("ACGTACGTACGTACGTACGT", "ACGTACGTACGTACGTACGA")], 15, null, null, null, samLines: sam, referenceNames: headers));
    }

    [Test]
    public void StrandSpecific_Binding_DelegatesToCore_AndOnTheOlderModelThrows()
    {
        string genome = Genome(14, 400);
        var pairs = new List<ReadPairDto>();
        for (int p = 0; p + 150 <= genome.Length; p += 6)
            pairs.Add(new ReadPairDto(genome.Substring(p, 40), genome.Substring(p + 110, 40)));
        var tool = AlignmentTools.ResolveRepeatsWithReadPairs(pairs.ToArray(), 15, 150, 15, null, cleanGraph: true, strandSpecific: true);
        var reads = pairs.SelectMany(p => new[] { p.Read1, p.Read2 }).ToList();
        var core = SequenceAssembler.ResolveRepeatsWithLibraries(reads, [new PebbleLibrary(Enumerable.Range(0, pairs.Count).Select(i => (2 * i, 2 * i + 1)).ToList(), 150, 15)], 15, null, cleanGraph: true, strandSpecific: true);
        Assert.That(tool.Contigs, Is.EqualTo(core.ToArray()));
        Assert.Throws<ArgumentException>(() => AlignmentTools.ResolveRepeatsWithReadPairs(pairs.ToArray(), 15, 150, 15, null, velvetNodeGraph: false, strandSpecific: true));
    }

    [Test]
    public void ExportFiles_Binding_CarriesTheFileTexts()
    {
        var reads = Enumerable.Range(0, 60).Select(i => Genome(15, 300).Substring(i * 4, 40)).ToArray();
        var tool = AlignmentTools.ResolveRepeatsWithReadPairs([], 15, null, null, null, extraReads: reads, cleanGraph: true, runReport: true, exportFiles: true);
        Assert.That(tool.Report!.StatsText, Does.StartWith("ID\tlgth\tout\tin\tlong_cov\tshort1_cov"));
        Assert.That(tool.Report.LastGraphText, Does.StartWith("1\t60\t15\t1\n"));
        Assert.That(tool.Report.AmosText, Does.Contain("{CTG"));
        Assert.That(tool.Report.Graph2Text, Is.Not.Null);
        Assert.Throws<ArgumentException>(() => AlignmentTools.ResolveRepeatsWithReadPairs([], 15, null, null, null, extraReads: reads, exportFiles: true));
    }
}
