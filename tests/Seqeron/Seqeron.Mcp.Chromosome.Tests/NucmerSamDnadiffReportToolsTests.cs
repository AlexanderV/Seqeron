using NUnit.Framework;
using Seqeron.Genomics.Chromosome;
using Seqeron.Mcp.Chromosome.Models;
using Seqeron.Mcp.Chromosome.Tools;

namespace Seqeron.Mcp.Chromosome.Tests;

/// <summary>
/// R4-WP11a: <c>nucmer_align_assemblies</c> <c>maxMatch</c> / <c>samFormat</c> (A21-39), <c>dnadiff_assemblies</c> <c>reportText</c> (A21-40) and
/// <c>fit_genomescope_model</c> <c>transformExp</c> (A21-41) delegate to GenomeAssemblyAnalyzer (oracles nucmer_anchor_oracle.py,
/// nucmer_sam_oracle.py, dnadiff_report_format_oracle.py, genomescope_fit_oracle.py).
/// </summary>
[TestFixture]
public class NucmerSamDnadiffReportToolsTests
{
    private static string Random(int seed, int n)
    {
        var rng = new Random(seed);
        return new(Enumerable.Range(0, n).Select(_ => "ACGT"[rng.Next(4)]).ToArray());
    }

    [Test]
    public void NucmerAlign_MaxMatch_AlignsRepeatCopies_AndConflictsWithMum()
    {
        string unit = Random(7, 300);
        string reference = Random(1, 200) + "G" + unit + "A" + Random(2, 250) + "G" + unit + "A" + Random(3, 200);
        string query = Random(4, 60) + "C" + unit + "C" + Random(5, 60);
        var def = ChromosomeTools.NucmerAlignAssemblies([new("R", reference)], [new("Q", query)]).Items;
        var max = ChromosomeTools.NucmerAlignAssemblies([new("R", reference)], [new("Q", query)], maxMatch: true).Items;
        Assert.That(def.Any(a => a.ReferenceEnd - a.ReferenceStart > 200), Is.False);
        Assert.That(max.Where(a => a.ReferenceEnd - a.ReferenceStart >= 290).Select(a => a.ReferenceStart).Distinct().Count(), Is.EqualTo(2));
        Assert.Throws<ArgumentException>(() => ChromosomeTools.NucmerAlignAssemblies([new("R", reference)], [new("Q", query)], maxMatch: true, uniqueInBoth: true));
    }

    [Test]
    public void NucmerAlign_SamFormat_ReturnsLibrarySam_AndValidates()
    {
        string r = Random(2, 800);
        string q = r[..300] + (r[300] == 'A' ? 'C' : 'A') + r[301..];
        var res = ChromosomeTools.NucmerAlignAssemblies([new("r", r)], [new("q", q)], samFormat: "long");
        string lib = GenomeAssemblyAnalyzer.NucmerAlignSam([("r", r)], [("q", q)], new GenomeAssemblyAnalyzer.NucmerOptions(), longFormat: true);
        Assert.That(res.Sam, Is.EqualTo(lib));
        Assert.That(res.Sam, Does.Contain("NM:i:1\tMD:Z:"));
        Assert.That(ChromosomeTools.NucmerAlignAssemblies([new("r", r)], [new("q", q)]).Sam, Is.Null);
        var shortSam = ChromosomeTools.NucmerAlignAssemblies([new("r", r)], [new("q", q)], samFormat: "short").Sam!;
        Assert.That(shortSam.Split('\n').First(l => l.StartsWith("q\t", StringComparison.Ordinal)).Split('\t')[9], Is.EqualTo("*"));
        Assert.Throws<ArgumentException>(() => ChromosomeTools.NucmerAlignAssemblies([new("r", r)], [new("q", q)], samFormat: "bam"));
    }

    [Test]
    public void Dnadiff_ReportText_DelegatesToFormatter()
    {
        string r = Random(3, 3000);
        string q = r[..1200] + (r[1200] == 'A' ? 'C' : 'A') + r[1201..];
        var res = ChromosomeTools.DnadiffAssemblies([new("r", r)], [new("q", q)], reportText: true, referenceName: "R.fa", queryName: "Q.fa");
        var direct = GenomeAssemblyAnalyzer.Dnadiff([("r", r)], [("q", q)]);
        Assert.That(res.ReportText, Is.EqualTo(GenomeAssemblyAnalyzer.FormatDnadiffReport(direct, "R.fa", "Q.fa")));
        Assert.That(res.ReportText, Does.StartWith("R.fa Q.fa\nNUCMER\n\n"));
        Assert.That(ChromosomeTools.DnadiffAssemblies([new("r", r)], [new("q", q)]).ReportText, Is.Null);
    }

    [Test]
    public void FitGenomeScope_TransformExp_IsForwarded_AndValidated()
    {
        var hist = Enumerable.Range(1, 150).Select(x => new KmerHistogramBin(x, (long)(1000 * Math.Exp(-0.5 * Math.Pow((x - 30.0) / 4, 2)) + 5000 * Math.Exp(-x / 1.5) + 1))).ToList();
        Assert.Throws<ArgumentException>(() => ChromosomeTools.FitGenomeScopeModel(hist, 21, transformExp: 11));
        var direct = GenomeAssemblyAnalyzer.FitGenomeScopeModel(hist.Select(b => (b.Coverage, b.Frequency)), 21, 2, transformExp: 2);
        if (direct is null)
            Assert.Throws<InvalidOperationException>(() => ChromosomeTools.FitGenomeScopeModel(hist, 21, transformExp: 2));
        else
        {
            var tool = ChromosomeTools.FitGenomeScopeModel(hist, 21, transformExp: 2);
            Assert.That(tool.GenomeSize, Is.EqualTo(direct.GenomeSize));
            Assert.That(tool.Deviance, Is.EqualTo(direct.Deviance));
        }
    }
}
