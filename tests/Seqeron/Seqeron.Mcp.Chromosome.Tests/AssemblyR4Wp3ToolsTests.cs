using NUnit.Framework;
using Seqeron.Mcp.Chromosome.Models;
using Seqeron.Mcp.Chromosome.Tools;

namespace Seqeron.Mcp.Chromosome.Tests;

/// <summary>
/// R4-WP3 (A21-21) tools: <c>find_reference_alignments</c>, <c>parse_busco_score_cutoffs</c>, <c>parse_busco_length_cutoffs</c>,
/// <c>agp_component_type_of</c>. Sourced: NCBI AGP v2.1 column 6b (unknown-size gap = 100), BUSCO <c>_load_length</c> (sd 0 -> 1),
/// QUAST 1-based inclusive alignment coordinates.
/// </summary>
[TestFixture]
public class AssemblyR4Wp3ToolsTests
{
    private static string RandomDna(int n, int seed)
    {
        var rnd = new Random(seed);
        return new string(Enumerable.Range(0, n).Select(_ => "ACGT"[rnd.Next(4)]).ToArray());
    }

    [Test]
    public void FindReferenceAlignments_Binding_SubstringAlignsWithQuastCoordinates()
    {
        string reference = RandomDna(600, 7);
        var asm = new List<NamedSequence> { new("ctg", reference.Substring(100, 300)) };
        var r = ChromosomeTools.FindReferenceAlignments([new NamedSequence("chr", reference)], asm);
        Assert.That(r.Items, Has.Count.EqualTo(1));
        var a = r.Items[0];
        Assert.Multiple(() =>
        {
            Assert.That(a.Reference, Is.EqualTo("chr"));
            Assert.That(a.Contig, Is.EqualTo("ctg"));
            Assert.That((a.ReferenceStart, a.ReferenceEnd, a.ContigStart, a.ContigEnd), Is.EqualTo((101, 400, 1, 300)));
            Assert.That(a.Identity, Is.EqualTo(100.0));
        });
    }

    [Test]
    public void FindReferenceAlignments_Binding_ReverseStrandAndNoExtend()
    {
        string reference = RandomDna(600, 7);
        string sub = reference.Substring(100, 300);
        string rc = new(sub.Reverse().Select(c => c switch { 'A' => 'T', 'C' => 'G', 'G' => 'C', _ => 'A' }).ToArray());
        var r = ChromosomeTools.FindReferenceAlignments([new NamedSequence("chr", reference)], [new NamedSequence("ctg", rc)]);
        var a = r.Items.Single();
        Assert.That(a.ContigStart, Is.GreaterThan(a.ContigEnd), "reverse strand: contigStart > contigEnd");
        var noExt = ChromosomeTools.FindReferenceAlignments([new NamedSequence("chr", reference)], [new NamedSequence("ctg", sub)], extend: false, identity: 99.0);
        Assert.That(noExt.Items.Single().Identity, Is.EqualTo(99.0), "--noextend blocks carry the supplied identity");
        Assert.Throws<ArgumentOutOfRangeException>(() => ChromosomeTools.FindReferenceAlignments([], [], identity: 0));
    }

    [Test]
    public void ParseBuscoScoreCutoffs_Binding_ParsesPairsSkipsBlankLines()
    {
        var r = ChromosomeTools.ParseBuscoScoreCutoffs("10001at2\t45.5\n\n10002at2 120\n10001at2 50\n");
        Assert.Multiple(() =>
        {
            Assert.That(r.Items, Has.Count.EqualTo(2));
            Assert.That(r.Items.Single(i => i.Id == "10001at2").Score, Is.EqualTo(50.0), "a later line wins");
            Assert.That(r.Items.Single(i => i.Id == "10002at2").Score, Is.EqualTo(120.0));
            Assert.Throws<FormatException>(() => ChromosomeTools.ParseBuscoScoreCutoffs("onlyid\n"));
            Assert.Throws<ArgumentNullException>(() => ChromosomeTools.ParseBuscoScoreCutoffs(null!));
        });
    }

    [Test]
    public void ParseBuscoLengthCutoffs_Binding_ColumnsAndZeroSigma()
    {
        var r = ChromosomeTools.ParseBuscoLengthCutoffs("10001at2\t0\t12.5\t312.0\n10002at2\t0\t0\t450\n");
        Assert.Multiple(() =>
        {
            var a = r.Items.Single(i => i.Id == "10001at2");
            Assert.That((a.MeanLength, a.Sigma), Is.EqualTo((312.0, 12.5)));
            var b = r.Items.Single(i => i.Id == "10002at2");
            Assert.That((b.MeanLength, b.Sigma), Is.EqualTo((450.0, 1.0)), "sd 0 -> 1 (BUSCO _load_length)");
            Assert.Throws<FormatException>(() => ChromosomeTools.ParseBuscoLengthCutoffs("a b c\n"));
        });
    }

    [TestCase(100, "U", true)]
    [TestCase(99, "N", false)]
    [TestCase(101, "N", false)]
    [TestCase(10, "N", false)]
    public void AgpComponentTypeOf_Binding(int length, string type, bool unknown)
        => Assert.That(ChromosomeTools.AgpComponentTypeOf(length), Is.EqualTo(new AgpComponentTypeResult(type, unknown)));
}
