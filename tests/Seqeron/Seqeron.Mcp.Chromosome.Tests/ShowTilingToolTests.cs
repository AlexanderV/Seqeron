using NUnit.Framework;
using Seqeron.Genomics.Chromosome;
using Seqeron.Mcp.Chromosome.Tools;

namespace Seqeron.Mcp.Chromosome.Tests;

/// <summary>
/// R20b (F1873-F1875): <c>show_tiling</c> and the PROMER-delta path of <c>show_snps_assemblies</c> delegate to GenomeAssemblyAnalyzer.ShowTiling / ShowSnpsOfDelta
/// (real MUMmer 3.23 outputs: 9620 + 15540 show-tiling runs and 1200 + 1440 promer show-snps runs are replayed in Seqeron.Genomics.Tests).
/// </summary>
[TestFixture]
public class ShowTilingToolTests
{
    // real nucmer 3.23 delta of four contigs of a 1930-bp reference (one chimeric contig with two alignments) and the real show-tiling output
    private const string Delta = "reference.fa query.fa\nNUCMER\n>r0 q3 1930 560\n1371 1930 1 560 0 0 0\n0\n>r0 qchim 1930 500\n526 776 1 251 0 0 0\n0\n1289 1539 250 500 0 0 0\n0\n"
        + ">r0 q2 1930 334\n1127 1460 1 334 5 5 0\n54\n-77\n0\n>r0 q0 1930 865\n1 865 1 865 10 10 0\n0\n";

    private const string Expected = ">r0 1930 bases\n1\t865\t-340\t865\t100.00\t98.84\t+\tq0\n526\t1025\t101\t500\t100.00\t100.00\t+\tqchim\n1127\t1460\t-90\t334\t100.00\t98.51\t+\tq2\n1371\t1930\t0\t560\t100.00\t100.00\t+\tq3\n";

    [Test]
    public void ShowTiling_DelegatesAndReturnsTheRealOutput()
    {
        var res = ChromosomeTools.ShowTiling(Delta);
        var direct = GenomeAssemblyAnalyzer.ShowTiling(Delta);
        Assert.That(res.Text, Is.EqualTo(Expected));
        Assert.That(res.Text, Is.EqualTo(direct.Text));
        Assert.That(res.Tiles.Select(t => (t.Query, t.Start, t.End, t.Gap)), Is.EqualTo(new[] { ("q0", 1L, 865L, -340L), ("qchim", 526L, 1025L, 101L), ("q2", 1127L, 1460L, -90L), ("q3", 1371L, 1930L, 0L) }));
        Assert.That(res.ContigList, Does.StartWith("##r0 4 1930 bases, 00000000 checksum.\n#q0(0) [] 865 bases, 00000000 checksum. {1 865} <1 865>\n"));
        Assert.That(res.Unusable, Is.Empty);
        Assert.That(res.PseudoMolecule, Is.Null);
    }

    [Test]
    public void ShowTiling_Options_AreForwarded()
    {
        var alignments = ChromosomeTools.ShowTiling(Delta, printAlignments: true).Text;
        Assert.That(alignments, Does.StartWith("1\t865\t1\t865\t865\t865\t98.84\t1930\t865\t44.82\t100.00\tr0\tq0\n"));
        Assert.That(alignments.Split('\n', StringSplitOptions.RemoveEmptyEntries), Has.Length.EqualTo(5), "qchim prints both alignments");
        // real show-tiling -i 99.5 -u / -t on the same delta: q0 (98.84 %) and q2 (98.51 %) fall below the identity threshold and are reported as unusable
        var strict = ChromosomeTools.ShowTiling(Delta, minIdentity: 99.5);
        Assert.That(strict.Text, Is.EqualTo(">r0 1930 bases\n526\t1025\t345\t500\t100.00\t100.00\t+\tqchim\n1371\t1930\t0\t560\t100.00\t100.00\t+\tq3\n"));
        Assert.That(strict.Unusable, Is.EqualTo("1\t865\t1\t865\t865\t865\t98.84\t1930\t865\t44.82\t100.00\tr0\tq0\n1127\t1460\t1\t334\t334\t334\t98.51\t1930\t334\t17.31\t100.00\tr0\tq2\n"));
        Assert.That(strict.ContigList, Is.EqualTo("##r0 2 1930 bases, 00000000 checksum.\n#qchim(525) [] 500 bases, 00000000 checksum. {1 500} <526 1025>\n#q3(1370) [] 560 bases, 00000000 checksum. {1 560} <1371 1930>\n"));
        var xml = ChromosomeTools.ShowTiling(Delta, xml: true, xmlDate: "Mon Dec 21 15:43:06 2026", commandLine: "show-tiling -x out.delta");
        Assert.That(xml.Text, Does.StartWith("<?xml version = \"1.0\" ?>\n<EVIDENCE ID = \"project_1\"\n        DATE = \"Mon Dec 21 15:43:06 2026\"\n     PROJECT = \"query.fa\"\n  PARAMETERS = \"show-tiling -x out.delta\">\n"));
        Assert.That(xml.Text, Does.Contain("<LINK ID = \"link_1\" SIZE = \"-340\" TYPE = \"MUMmer\">"));
    }

    [Test]
    public void ShowTiling_PseudoMolecule_IsReturnedWithQuerySequences()
    {
        // real show-tiling -p: a 20-bp contig at 5..24 of a 36-bp reference (tile 5-24, gap 12) gives the contig sequence in upper case
        const string reference = "ACGTTGCAAGCTTGCATGCCGATCGGATTACAGGCT";
        string delta = $"r.fa q.fa\nNUCMER\n>r0 q0 {reference.Length} 20\n5 24 1 20 0 0 0\n0\n";
        var res = ChromosomeTools.ShowTiling(delta, [new("q0", reference[4..24].ToLowerInvariant())]);
        Assert.That(res.Text, Is.EqualTo(">r0 36 bases\n5\t24\t12\t20\t100.00\t100.00\t+\tq0\n"));
        Assert.That(res.PseudoMolecule, Is.EqualTo(">pseudo_used_r0\nTGCAAGCTTGCATGCCGATC\n"));
    }

    [Test]
    public void ShowTiling_InvalidInput_ThrowsArgumentException()
    {
        Assert.Throws<ArgumentException>(() => ChromosomeTools.ShowTiling(""));
        Assert.Throws<ArgumentException>(() => ChromosomeTools.ShowTiling("a b\nBLAST\n"));
        Assert.Throws<ArgumentException>(() => ChromosomeTools.ShowTiling(Delta, minCoverage: 101));
        Assert.Throws<ArgumentException>(() => ChromosomeTools.ShowTiling(Delta, maxGap: -2));
        Assert.Throws<ArgumentException>(() => ChromosomeTools.ShowTiling(Delta, xml: true, xmlDate: "yesterday"));
    }

    [Test]
    public void ShowSnps_PromerDeltaText_ReportsAminoAcidSubstitutions()
    {
        // ATG AAA GCT vs ATG AAA GTT: Ala -> Val at amino acid 3 = nucleotide 7 of the forward frame
        const string reference = "ATGAAAGCT", query = "ATGAAAGTT";
        const string delta = "r.fa q.fa\nPROMER\n>r q 9 9\n1 9 1 9 1 1 0\n0\n";
        var res = ChromosomeTools.ShowSnpsAssemblies([new("r", reference)], [new("q", query)], deltaText: delta, tabular: true);
        var direct = GenomeAssemblyAnalyzer.ShowSnpsOfDelta(GenomeAssemblyAnalyzer.ParseDeltaFile(delta), [("r", reference)], [("q", query)],
            new GenomeAssemblyAnalyzer.ShowSnpsOptions { Tabular = true });
        Assert.That(res.Text, Is.EqualTo(direct.Text));
        Assert.That(res.Text, Is.EqualTo("r.fa q.fa\nPROMER\n\n[P1]\t[SUB]\t[SUB]\t[P2]\t[BUFF]\t[DIST]\t[R]\t[Q]\t[FRM]\t[TAGS]\n7\tA\tV\t7\t3\t3\t0\t0\t1\t1\tr\tq\n"), "equal to the real show-snps -T of the MUMmer 3.23 binary");
        var snp = res.Snps.Single();
        Assert.That((snp.ReferenceBase, snp.QueryBase, snp.ReferencePosition, snp.QueryPosition, snp.FrameReference, snp.FrameQuery), Is.EqualTo(('A', 'V', 7L, 7L, 1, 1)));
    }
}
