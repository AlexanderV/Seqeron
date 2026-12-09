// SPDX-License-Identifier: GPL-3.0-or-later
// Wrappers of the copyleft multiple-alignment assemblies (Kalign 3.3.5, GPL-3.0-or-later and others).
// Part of Seqeron.Mcp.MultipleAlignment, licensed under the GNU General Public License, version 3 or (at your option) any later version (see LICENSE in the project directory).
// This file is NOT covered by the MIT licence of the other Seqeron assemblies.
using Seqeron.Genomics.Infrastructure;
using Seqeron.Genomics.Alignment;
using Seqeron.Genomics.PartialOrderAlignment;
using Seqeron.Genomics.Kalign;
using Seqeron.Genomics.TCoffee;
using Seqeron.Genomics.ClustalW;
using NUnit.Framework;
using Seqeron.Mcp.Alignment.Tools;
using Seqeron.Mcp.MultipleAlignment.Tools;

namespace Seqeron.Mcp.MultipleAlignment.Tests;

/// <summary>clustalw_command (audit A2-14b / c / d, B09 F104-F106): the command line of ClustalW 2.1 as a tool; the files equal what the installed clustalw 2.1 writes for the documented examples.</summary>
[TestFixture]
public class ClustalWCommandToolTests
{
    private const string Fasta = ">human\nACGTACGTTTGACCAGTAGGCATCGATGGATTACA\n>chimp\nACGTACGATTGACCAGTAGCCATCGATGGATTACA\n>mouse\nACGTAGGATTGACCGTAGCCATCGATGGTTACAC\n>rat\nACGTAGGATTGACCGTAGCCATCGAAGGTTACAC\n";

    [Test]
    public void Align_WritesTheAlignmentAndTheGuideTree()
    {
        // clustalw -INFILE=ex.fa -TYPE=DNA -ALIGN -OUTPUT=CLUSTAL -SEQNOS=ON
        var r = MultipleAlignmentTools.ClustalWCommand(["-INFILE=ex.fa", "-TYPE=DNA", "-ALIGN", "-OUTPUT=CLUSTAL", "-SEQNOS=ON"], new Dictionary<string, string> { ["ex.fa"] = Fasta });
        Assert.Multiple(() =>
        {
            Assert.That(r.Files.Keys, Is.EquivalentTo(new[] { "ex.aln", "ex.dnd" }));
            Assert.That(r.Files["ex.aln"], Is.EqualTo("CLUSTAL 2.1 multiple sequence alignment\n\n\nmouse           ACGTAGGATTGACC-GTAGCCATCGATGG-TTACAC 34\nrat             ACGTAGGATTGACC-GTAGCCATCGAAGG-TTACAC 34\n"
                + "chimp           ACGTACGATTGACCAGTAGCCATCGATGGATTACA- 35\nhuman           ACGTACGTTTGACCAGTAGGCATCGATGGATTACA- 35\n                ***** * ****** **** ****** ** ***** \n"));
            Assert.That(r.Files["ex.dnd"], Is.EqualTo("(\n(\nhuman:0.05798,\nchimp:-0.00084)\n:0.05966,\nmouse:0.00000,\nrat:0.02941);\n"));
        });
    }

    [Test]
    public void UseTree_AlignsAlongTheGivenTree_AndRefusesBadTrees()
    {
        var files = new Dictionary<string, string> { ["ex.fa"] = Fasta, ["t.dnd"] = "((human:0.05,chimp:0.05):0.02,(mouse:0.03,rat:0.03):0.02);" };
        var r = MultipleAlignmentTools.ClustalWCommand(["ex.fa", "-USETREE=t.dnd", "-TYPE=DNA", "-OUTPUT=FASTA"], files);
        Assert.That(r.Files["ex.fasta"], Does.StartWith(">"));
        files["t.dnd"] = "(human,chimp,nobody);";
        Assert.Throws<Seqeron.Genomics.ClustalW.ClustalWTreeFileException>(() => MultipleAlignmentTools.ClustalWCommand(["ex.fa", "-USETREE=t.dnd", "-TYPE=DNA"], files));
    }

    [Test]
    public void BadArguments_AreRefused()
    {
        Assert.Throws<ArgumentException>(() => MultipleAlignmentTools.ClustalWCommand([]));
        Assert.Throws<ArgumentException>(() => MultipleAlignmentTools.ClustalWCommand(["-INFILE=ex.fa", "-BOGUS"], new Dictionary<string, string> { ["ex.fa"] = Fasta }));
        Assert.Throws<ArgumentException>(() => MultipleAlignmentTools.ClustalWCommand(["-INFILE=missing.fa", "-ALIGN"]));
    }

    [Test]
    public void Tree_WritesTheNeighbourJoiningTree_AndPim_AndNexus()
    {
        // clustalw -INFILE=ex.fa -TYPE=DNA -TREE -PIM -OUTPUTTREE=NEXUS (B09 F396: 2 700 oracle sets of the tree commands)
        var r = MultipleAlignmentTools.ClustalWCommand(["-INFILE=ex.fa", "-TYPE=DNA", "-TREE", "-PIM", "-OUTPUTTREE=NEXUS"], new Dictionary<string, string> { ["ex.fa"] = Fasta2 });
        Assert.Multiple(() =>
        {
            Assert.That(r.Files.Keys, Is.EquivalentTo(new[] { "ex.ph", "ex.tre", "ex.pim" }));
            Assert.That(r.Files["ex.ph"], Is.EqualTo("(\n(\nhuman:0.05798,\nchimp:-0.00084)\n:0.47143,\nmouse:0.02941,\nrat:0.00000);\n"));
            Assert.That(r.Files["ex.tre"], Does.StartWith("#NEXUS\n\nBEGIN TREES;"));
            Assert.That(r.Files["ex.pim"], Does.Contain("Percent Identity  Matrix - created by Clustal2.1"));
        });
    }

    [Test]
    public void Bootstrap_WritesTheBootstrapTree_WithTheNodeCount()
    {
        var r = MultipleAlignmentTools.ClustalWCommand(["-INFILE=ex.fa", "-TYPE=DNA", "-BOOTSTRAP=10", "-SEED=5"], new Dictionary<string, string> { ["ex.fa"] = Fasta2 });
        Assert.Multiple(() =>
        {
            Assert.That(r.Files.Keys, Is.EquivalentTo(new[] { "ex.phb" }));
            Assert.That(r.Files["ex.phb"], Does.Contain(":0.47143[10]"));
            Assert.That(r.Stdout, Is.Not.Null);
        });
    }

    [Test]
    public void InputFormats_PirIsRead_AndTheProgramsRefusalOfPhylipIsAToolError()
    {
        // the real clustalw 2.1 reads PIR / NBRF (B09 F396: 300 oracle sets) and refuses PHYLIP files ("No sequences in file. No alignment!", 300 oracle sets)
        const string pir = ">P1;seq1\nfirst\nACGTAC*\n>P1;seq2\nsecond\nACGTTC*\n";
        var r = MultipleAlignmentTools.ClustalWCommand(["-INFILE=x.pir", "-TYPE=DNA", "-CONVERT", "-OUTPUT=FASTA"], new Dictionary<string, string> { ["x.pir"] = pir });
        Assert.That(r.Files["x.fasta"], Does.Contain(">seq1\nACGTAC\n").And.Contain(">seq2\nACGTTC\n"));
        const string phylip = " 2 6\nseq1      ACGTAC\nseq2      ACGTTC\n";
        var e = Assert.Throws<Seqeron.Genomics.ClustalW.ClustalWInputException>(() => MultipleAlignmentTools.ClustalWCommand(["-INFILE=x.phy", "-TYPE=DNA", "-CONVERT", "-OUTPUT=FASTA"], new Dictionary<string, string> { ["x.phy"] = phylip }));
        Assert.That(e!.Message, Does.Contain("No sequences in file"));
        Assert.Throws<ArgumentException>(() => MultipleAlignmentTools.ClustalWCommand(["-INFILE=missing.fa", "-TREE"], new Dictionary<string, string> { ["ex.fa"] = Fasta2 }));
    }

    private const string Fasta2 = ">human\nACGTACGTTTGACCAGTAGGCATCGATGGATTACA\n>chimp\nACGTACGATTGACCAGTAGCCATCGATGGATTACA\n>mouse\nACGTAGGATTGACCGTAGCCATCGATGGTTACAC\n>rat\nACGTAGGATTGACCGTAGCCATCGAAGGTTACAC\n";
}
