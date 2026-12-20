using NUnit.Framework;
using Seqeron.Genomics.Chromosome;
using Seqeron.Mcp.Chromosome.Tools;

namespace Seqeron.Mcp.Chromosome.Tests;

/// <summary>
/// R7-WP3: <c>show_coords</c> and <c>show_aligns</c> delegate to GenomeAssemblyAnalyzer.ShowCoords / ShowAligns
/// (oracle tools/review/oracles/B10/show_coords_oracle.py, 206 + 160 documents in the Genomics tests).
/// </summary>
[TestFixture]
public class ShowCoordsToolsTests
{
    private const string Delta = "a.fa b.fa\nNUCMER\n>r1 q1 12 12\n1 12 1 12 1 1 0\n0\n";

    [Test]
    public void ShowCoords_DelegatesWithOptions()
    {
        var res = ChromosomeTools.ShowCoords(Delta, tabular: true, noHeader: true, coverage: true, sequenceLengths: true);
        var direct = GenomeAssemblyAnalyzer.ShowCoords(Delta, new GenomeAssemblyAnalyzer.ShowCoordsOptions { Tabular = true, NoHeader = true, Coverage = true, SequenceLengths = true });
        Assert.That(res.Text, Is.EqualTo(direct.Text));
        Assert.That(res.Text, Is.EqualTo("1\t12\t1\t12\t12\t12\t91.67\t12\t12\t100.00\t100.00\tr1\tq1\n"));
        var row = res.Rows.Single();
        Assert.That((row.ReferenceStart, row.QueryEnd, row.ReferenceFrame, row.QueryFrame), Is.EqualTo((1L, 12L, 1, 1)));
        Assert.That(ChromosomeTools.ShowCoords(Delta, knockout: true).Warnings, Is.EqualTo(new[] { "WARNING: -k only applies to PROmer data, -k ignored" }));
    }

    [Test]
    public void ShowCoords_InvalidInput_ThrowsArgumentException()
    {
        Assert.Throws<ArgumentException>(() => ChromosomeTools.ShowCoords(""));
        Assert.Throws<ArgumentException>(() => ChromosomeTools.ShowCoords("a b\nBLAST\n"));
        Assert.Throws<ArgumentOutOfRangeException>(() => ChromosomeTools.ShowCoords(Delta, minIdentity: 101));
    }

    [Test]
    public void ShowAligns_DelegatesAndValidates()
    {
        var res = ChromosomeTools.ShowAligns(Delta, "r1", "q1", [new("r1", "ACGTACGTACGT")], [new("q1", "ACGTACCTACGT")], screenWidth: 40, markerWidth: 5);
        var direct = GenomeAssemblyAnalyzer.ShowAligns(Delta, "r1", "q1", [("r1", "ACGTACGTACGT")], [("q1", "ACGTACCTACGT")], new GenomeAssemblyAnalyzer.ShowAlignsOptions { ScreenWidth = 40, MarkerWidth = 5 });
        Assert.That(res.Text, Is.EqualTo(direct.Text));
        Assert.That(res.Text, Does.Contain("acgtacgtacgt").And.Contain("acgtacctacgt").And.Contain("      ^"));
        Assert.Throws<ArgumentException>(() => ChromosomeTools.ShowAligns("", "r1", "q1", [new("r1", "A")], [new("q1", "A")]));
        Assert.Throws<ArgumentException>(() => ChromosomeTools.ShowAligns(Delta, "zz", "q1", [new("r1", "ACGTACGTACGT")], [new("q1", "ACGTACGTACGT")]));
    }

    [Test]
    public void ShowAligns_Mummer323Layout_DelegatesToTheOption()
    {
        var res = ChromosomeTools.ShowAligns(Delta, "r1", "q1", [new("r1", "ACGTACGTACGT")], [new("q1", "ACGTACCTACGT")], screenWidth: 40, mummer323Layout: true);
        var direct = GenomeAssemblyAnalyzer.ShowAligns(Delta, "r1", "q1", [("r1", "ACGTACGTACGT")], [("q1", "ACGTACCTACGT")], new GenomeAssemblyAnalyzer.ShowAlignsOptions { ScreenWidth = 40, Mummer323Layout = true });
        Assert.That(res.Text, Is.EqualTo(direct.Text));
        Assert.That(res.Text, Does.Contain("\n\n--   END"));
        Assert.That(res.Text.Split('\n').Where(l => !l.StartsWith("--")), Has.None.Contains("|"));
    }
}
