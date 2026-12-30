using NUnit.Framework;
using Seqeron.Genomics.Alignment;
using Seqeron.Mcp.Alignment.Tools;

namespace Seqeron.Mcp.Alignment.Tests;

/// <summary>B10 p11 (F4400-F4459): the <c>mode</c> values rnaviral, truseq, metaplasmid and metaviral of the SPAdes tools.</summary>
[TestFixture]
public class SpadesViralModesToolsTests
{
    private static string Rc(string s) => new(s.Reverse().Select(c => c switch { 'A' => 'T', 'C' => 'G', 'G' => 'C', _ => 'A' }).ToArray());

    /// <summary>Error-free 100-base pairs (insert 300) of one circular 3 kb replicon.</summary>
    private static string[] Reads()
    {
        var random = new Random(11);
        string genome = new(Enumerable.Range(0, 3000).Select(_ => "ACGT"[random.Next(4)]).ToArray());
        var reads = new List<string>();
        for (int i = 0; i < 600; i++)
        {
            string fragment = (genome + genome).Substring(random.Next(3000), 300);
            reads.Add(fragment[..100]);
            reads.Add(Rc(fragment[^100..]));
        }

        return reads.ToArray();
    }

    [TestCase("rnaviral", SpadesAssemblyMode.RnaViral)]
    [TestCase("truseq", SpadesAssemblyMode.Moleculo)]
    [TestCase("metaplasmid", SpadesAssemblyMode.MetaPlasmid)]
    [TestCase("metaviral", SpadesAssemblyMode.MetaViral)]
    public void Assemble_ModeValue_EqualsTheLibraryMode(string text, SpadesAssemblyMode mode)
    {
        var reads = Reads();
        var tool = AlignmentTools.AssembleDeBruijnSpades(reads, pairedInsertSize: 300, pairedInsertSizeDeviation: 10, mode: text);
        var library = SequenceAssembler.AssembleDeBruijnSpades(reads, null, pairedLibrary: new SpadesPairedLibrary(300, 10), mode: mode);
        Assert.That(tool.Contigs, Is.EqualTo(library.Contigs));
    }

    [Test]
    public void EstimatePaths_MetaPlasmid_ReturnsTheNamedRecords()
    {
        var result = AlignmentTools.EstimateSpadesPaths(Reads(), null, [new SpadesLibraryInput(300, 10)], mode: "metaplasmid");
        Assert.That(result.Contigs, Is.Not.Empty);
        Assert.That(result.Contigs.Select(c => c.Name), Has.All.Match("^NODE_[0-9]+_length_[0-9]+_cov_[0-9.]+_cutoff_[0-9]+_type_circular$"));
    }
}
