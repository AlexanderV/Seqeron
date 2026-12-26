using NUnit.Framework;
using Seqeron.Mcp.Alignment.Tools;
using Core = Seqeron.Genomics.Alignment;

namespace Seqeron.Mcp.Alignment.Tests;

/// <summary>
/// MCP binding of <c>spades.py --plasmid</c> (B10 r34a, F3200): <c>mode: plasmid</c> of the SPAdes tools delegates to <see cref="Core.SpadesAssemblyMode.Plasmid"/>; <c>estimate_spades_paths</c> adds the component,
/// the SPAdes header and the chromosome coverage. The values are locked against the real binary in <c>SequenceAssembler_DeBruijnSpadesR34a_Tests</c>.
/// </summary>
[TestFixture]
public class SpadesPlasmidTests
{
    private static string Rc(string s) => new(s.Reverse().Select(c => c switch { 'A' => 'T', 'C' => 'G', 'G' => 'C', _ => 'A' }).ToArray());

    /// <summary>A linear 12000-base chromosome at about 20x and a circular 3000-base plasmid at about 60x, error-free 100-base reads.</summary>
    private static (string[] Reads, string Plasmid) Sample()
    {
        var rng = new Random(34);
        string Sequence(int n) => new(Enumerable.Range(0, n).Select(_ => "ACGT"[rng.Next(4)]).ToArray());
        string chromosome = Sequence(12000), plasmid = Sequence(3000);
        var reads = new List<string>();
        foreach (var (molecule, coverage) in new[] { (chromosome, 20), (plasmid, 60) })
        {
            string template = molecule == plasmid ? molecule + molecule[..100] : molecule;
            for (int i = 0; i < molecule.Length * coverage / 100; i++)
            {
                string read = template.Substring(rng.Next(template.Length - 99), 100);
                reads.Add(rng.Next(2) == 0 ? read : Rc(read));
            }
        }

        return (reads.ToArray(), plasmid);
    }

    [Test]
    public void ModePlasmid_RemovesTheChromosome_AndNamesTheComponent()
    {
        var (reads, plasmid) = Sample();
        var core = Core.SequenceAssembler.AssembleDeBruijnSpades(reads, [21, 33, 55], mode: Core.SpadesAssemblyMode.Plasmid);
        var tool = AlignmentTools.AssembleDeBruijnSpades(reads, [21, 33, 55], mode: "plasmid");
        Assert.That(tool.Contigs, Is.EqualTo(core.Contigs));
        Assert.That(tool.Contigs, Has.Length.EqualTo(1));
        // the circle: every base once, plus the k = 55 overlap of the loop edge
        Assert.That(tool.Contigs[0], Has.Length.EqualTo(plasmid.Length + 55));
        Assert.That((plasmid + plasmid).Contains(tool.Contigs[0][..plasmid.Length]) || (Rc(plasmid) + Rc(plasmid)).Contains(tool.Contigs[0][..plasmid.Length]));
        // without the mode the chromosome stays
        Assert.That(AlignmentTools.AssembleDeBruijnSpades(reads, [21, 33, 55]).Contigs, Has.Length.EqualTo(2));

        var paths = AlignmentTools.EstimateSpadesPaths(reads, [21, 33, 55], libraries: [], mode: "plasmid");
        Assert.That(paths.Contigs, Has.Length.EqualTo(1));
        Assert.That(paths.Contigs[0].ComponentId, Is.EqualTo(0));
        Assert.That(paths.Contigs[0].Name, Does.StartWith($"NODE_1_length_{plasmid.Length + 55}_cov_").And.EndsWith("_component_0"));
        Assert.That(paths.ChromosomeCoverage, Is.GreaterThan(0));

        var plain = AlignmentTools.EstimateSpadesPaths(reads, [21, 33, 55], libraries: []);
        Assert.That(plain.ChromosomeCoverage, Is.Null);
        Assert.That(plain.Contigs.Select(c => (c.ComponentId, c.Name)), Is.All.EqualTo(((int?)null, (string?)null)));
    }

    [Test]
    public void UnknownMode_ListsPlasmid()
        => Assert.That(Assert.Throws<ArgumentException>(() => AlignmentTools.AssembleDeBruijnSpades(["ACGTACGTACGTACGTACGTACGT"], [21], mode: "plasmids"))!.Message,
            Does.Contain("plasmid"));
}
