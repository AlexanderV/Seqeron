using NUnit.Framework;
using Seqeron.Genomics.Chromosome;
using Seqeron.Mcp.Chromosome.Models;
using Seqeron.Mcp.Chromosome.Tools;

namespace Seqeron.Mcp.Chromosome.Tests;

/// <summary>R32d: NucmerAlignSam and FormatMisassembliesGff reach MCP callers through nucmer_align_assemblies (samFormat) and the QUAST report; protein-marker segFilter.</summary>
[TestFixture]
public class R32dNucmerSamGffTests
{
    private static string Random(int seed, int n)
    {
        var rng = new Random(seed);
        return new(Enumerable.Range(0, n).Select(_ => "ACGT"[rng.Next(4)]).ToArray());
    }

    [TestCase("short", false)]
    [TestCase("long", true)]
    public void NucmerAlignAssemblies_SamText_IsNucmerAlignSam(string format, bool longFormat)
    {
        string g = Random(1, 3000);
        var reference = new List<NamedSequence> { new("r", g) };
        var query = new List<NamedSequence> { new("q", g[..1500] + g[1800..]) };
        var tool = ChromosomeTools.NucmerAlignAssemblies(reference, query, samFormat: format);
        var core = GenomeAssemblyAnalyzer.NucmerAlignSam(new[] { ("r", g) }, new[] { ("q", query[0].Sequence) }, longFormat: longFormat);
        Assert.That(tool.Sam, Is.EqualTo(core));
        Assert.That(tool.Sam, Does.Contain("@SQ\tSN:r"));
    }

    [Test]
    public void EvaluateAssemblyReference_Report_CarriesTheQuastMisassemblyGff()
    {
        string g = Random(2, 20000);
        var reference = new List<NamedSequence> { new("r", g) };
        var assembly = new List<NamedSequence> { new("c", g[..4000] + g[12000..16000]) };
        var report = ChromosomeTools.EvaluateAssemblyReference(reference, assembly);
        Assert.That(report.MisassemblyEvents, Is.Not.Empty);
        Assert.That(report.MisassembliesGff, Is.EqualTo(GenomeAssemblyAnalyzer.FormatMisassembliesGff(report.MisassemblyEvents!)));
        Assert.That(report.MisassembliesGff, Does.StartWith("c\tQUAST\tpossible_assembly_error\t"));
        Assert.That(System.Text.Json.JsonSerializer.Serialize(report), Does.Contain("MisassembliesGff"));
    }

    [Test]
    public void ProteinMarkerTools_SegFilter_IsValidated()
    {
        var assembly = new List<NamedSequence> { new("s", Random(3, 300)) };
        Assert.DoesNotThrow(() => ChromosomeTools.FindProteinMarkerHits("MKVLAAGIVGLL", assembly, segFilter: "none"));
        Assert.Throws<ArgumentException>(() => ChromosomeTools.FindProteinMarkerHits("MKVLAAGIVGLL", assembly, segFilter: "seg"));
    }
}
