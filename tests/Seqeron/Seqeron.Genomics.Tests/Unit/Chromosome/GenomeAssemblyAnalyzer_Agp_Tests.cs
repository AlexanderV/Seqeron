using System.Reflection;
using System.Text.Json;
using NUnit.Framework;
using Seqeron.Genomics.Chromosome;
using static Seqeron.Genomics.Chromosome.GenomeAssemblyAnalyzer;

namespace Seqeron.Genomics.Tests.Unit.Chromosome;

/// <summary>
/// ASSEMBLY-GAPS-001 (R3-WP4b, A20-15c): <see cref="GenomeAssemblyAnalyzer.FormatAgp"/>, the AGP v2.1 text writer for
/// <see cref="GenomeAssemblyAnalyzer.AnalyzeScaffolds"/>. Sources: NCBI AGP Specification v2.1 and its example pages; oracle
/// tools/review/oracles/B10/agp_oracle.py (independent writer + validator of the column rules; TestData/Assembly/agp_oracle.jsonl).
/// </summary>
[TestFixture]
public class GenomeAssemblyAnalyzer_Agp_Tests
{
    private static IEnumerable<JsonElement> Rows()
    {
        var asm = Assembly.GetExecutingAssembly();
        using var stream = asm.GetManifestResourceStream(
            asm.GetManifestResourceNames().Single(n => n.EndsWith("agp_oracle.jsonl", StringComparison.Ordinal)))!;
        using var reader = new StreamReader(stream);
        var rows = new List<JsonElement>();
        string? line;
        while ((line = reader.ReadLine()) is not null)
            if (line.Length > 0) rows.Add(JsonDocument.Parse(line).RootElement.Clone());
        return rows;
    }

    private static readonly string[] CaseNames = Rows().Select(r => r.GetProperty("name").GetString()!).ToArray();

    [TestCaseSource(nameof(CaseNames))]
    public void FormatAgp_EqualsThePythonOracle(string name)
    {
        var row = Rows().Single(r => r.GetProperty("name").GetString() == name);
        var scaffolds = row.GetProperty("scaffolds").EnumerateArray().Select(x => (x[0].GetString()!, x[1].GetString()!)).ToList();
        var structures = AnalyzeScaffolds(scaffolds, row.GetProperty("minGapLength").GetInt32());
        string text = FormatAgp(structures, row.GetProperty("gapType").GetString()!, row.GetProperty("linkage").GetBoolean(),
            row.GetProperty("evidence").GetString()!, row.GetProperty("pragma").GetBoolean());
        Assert.That(text, Is.EqualTo(row.GetProperty("agp").GetString()));
    }

    [Test]
    public void OracleRows_CoverTheGapTypesAndBothComponentTypes()
    {
        Assert.That(CaseNames, Has.Length.GreaterThanOrEqualTo(40));
        var all = string.Concat(Rows().Select(r => r.GetProperty("agp").GetString()));
        Assert.That(all, Does.Contain("\tU\t100\t").And.Contain("\tN\t"));
        foreach (var t in new[] { "scaffold", "contig", "repeat", "contamination" })
            Assert.That(all, Does.Contain("\t" + t + "\t"));
    }

    [Test]
    public void FormatAgp_ReproducesTheSpecExampleLines_ScaffoldFromComponentWgs()
    {
        // NCBI "Scaffold from component (WGS)" example, first parts of EG1_scaffold2 (all orientation +).
        var contigs = new (string, int, int)[]
        {
            ("AADB02037552.1", 0, 40447), ("AADB02037553.1", 40661, 117641), ("AADB02037554.1", 117718, 145386),
        };
        var gaps = new[]
        {
            new GapInfo("EG1_scaffold2", 40448, 40660, 213, "N"), new GapInfo("EG1_scaffold2", 117642, 117717, 76, "N"),
        };
        var s = new ScaffoldStructure("EG1_scaffold2", contigs, gaps, 145386, 145386 - 289, 289);
        string text = FormatAgp([s], "scaffold", true, "paired-ends", includeVersionPragma: false);
        Assert.That(text, Is.EqualTo(
            "EG1_scaffold2\t1\t40448\t1\tW\tAADB02037552.1\t1\t40448\t+\n" +
            "EG1_scaffold2\t40449\t40661\t2\tN\t213\tscaffold\tyes\tpaired-ends\n" +
            "EG1_scaffold2\t40662\t117642\t3\tW\tAADB02037553.1\t1\t76981\t+\n" +
            "EG1_scaffold2\t117643\t117718\t4\tN\t76\tscaffold\tyes\tpaired-ends\n" +
            "EG1_scaffold2\t117719\t145387\t5\tW\tAADB02037554.1\t1\t27669\t+\n"));
    }

    [Test]
    public void FormatAgp_UnknownSizeGap_IsUOfLength100_AsInTheBacExample()
    {
        // NCBI example "chr37 ... 36 U 100 scaffold yes within_clone"
        var s = new ScaffoldStructure("chr37", [("c1", 0, 9), ("c2", 110, 129)], [new GapInfo("chr37", 10, 109, 100, "U")], 130, 30, 100);
        Assert.That(FormatAgp([s], "scaffold", true, "within_clone", false),
            Does.Contain("chr37\t11\t110\t2\tU\t100\tscaffold\tyes\twithin_clone\n"));
    }

    [Test]
    public void FormatAgp_BiologicalGapMayStartAChromosome_AsInTheBacExample()
    {
        // NCBI example "chr37 1 8000000 1 N 8000000 short_arm no na" (scaled down)
        var s = new ScaffoldStructure("chr37", [("c1", 80, 99)], [new GapInfo("chr37", 0, 79, 80, "N")], 100, 20, 80);
        Assert.That(FormatAgp([s], "short_arm", false, "na", false),
            Is.EqualTo("chr37\t1\t80\t1\tN\t80\tshort_arm\tno\tna\nchr37\t81\t100\t2\tW\tc1\t1\t20\t+\n"));
        Assert.Throws<ArgumentException>(() => FormatAgp([s], "scaffold", true, "paired-ends"), "a scaffold may not start with a gap");
    }

    [TestCase("scaffold", false, "na")]
    [TestCase("contig", true, "paired-ends")]
    [TestCase("telomere", true, "paired-ends")]
    [TestCase("contamination", false, "na")]
    [TestCase("contamination", true, "paired-ends")]
    [TestCase("scaffold", true, "na")]
    [TestCase("scaffold", true, "bogus")]
    [TestCase("scaffold", true, "na;paired-ends")]
    [TestCase("contig", false, "paired-ends")]
    [TestCase("nope", true, "paired-ends")]
    public void FormatAgp_InvalidGapColumns_Throw(string gapType, bool linkage, string evidence)
    {
        var s = AnalyzeScaffolds([("s", "ACGTACGTACNNNNNNNNNNNNACGTACGTAC")]);
        Assert.Throws<ArgumentException>(() => FormatAgp(s, gapType, linkage, evidence));
    }

    [Test]
    public void FormatAgp_NullAndEmptyScaffold()
    {
        Assert.Throws<ArgumentNullException>(() => FormatAgp(null!, "scaffold", true, "paired-ends"));
        Assert.Throws<ArgumentNullException>(() => FormatAgp([], null!, true, "paired-ends"));
        Assert.Throws<ArgumentException>(() => FormatAgp(AnalyzeScaffolds([("e", "")]), "scaffold", true, "paired-ends"));
        Assert.That(FormatAgp([], "scaffold", true, "paired-ends"), Is.EqualTo("##agp-version\t2.1\n"));
    }

    [Test]
    public void FormatAgp_SingletonScaffold_IsOneWLineWithPlusOrientation()
    {
        Assert.That(FormatAgp(AnalyzeScaffolds([("single", "ACGTACGTAC")]), "scaffold", true, "paired-ends", false),
            Is.EqualTo("single\t1\t10\t1\tW\tsingle_contig1\t1\t10\t+\n"));
    }
}
