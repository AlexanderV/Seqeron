using System.Globalization;
using System.Text.Json.Nodes;
using NUnit.Framework;
using Seqeron.Genomics.Metagenomics;
using static Seqeron.Genomics.Metagenomics.MetagenomicsAnalyzer;
using Throws = NUnit.Framework.Throws;

namespace Seqeron.Genomics.Tests.Unit.Metagenomics;

// RunResFinder / RunResFinderOnReads. Inputs and expected values are those of ResFinder 4.7.3 (PyPI), written by
// tools/review/oracles/B17/resfinder_run_fixture.py into the .Data.cs part (B17 WP26).
[TestFixture]
public partial class MetagenomicsAnalyzer_ResFinderRun_Tests
{
    private static ResFinderDatabase Database(string phenotypes = PhenotypesTxt) => ResFinderDatabase.Parse(
        new Dictionary<string, string>
        {
            ["aminoglycoside"] = Aminoglycoside, ["quinolone"] = Quinolone, ["beta-lactam"] = BetaLactam,
        },
        phenotypes, Classes, Config, Panels);

    private static PointFinderDatabase Points() => PointFinderDatabase.Parse(
        PointGenes, PointPhenotypes,
        new Dictionary<string, string> { ["geneA"] = PointGeneA, ["rnaB"] = PointRnaB, ["geneC-promoter-size-40bp"] = PointGeneC },
        PointRnaGenes, Classes);

    private static readonly (string, string)[] Contigs = [("c1", Contig_c1), ("c2", Contig_c2), ("c3", Contig_c3)];

    private static ResFinderRunOptions Options(string sample) => new()
    {
        Species = "ecoli", SampleName = sample, RunDate = new DateOnly(2026, 1, 2),
        PointFinder = new PointFinderOptions { IdentityThreshold = 0.8, CoverageThreshold = 0.6 },
    };

    // 100 bp reads every 4 bp of every contig, every second one of a contig reverse complemented (as the fixture script).
    private static List<KmaRead> Reads() => Contigs.SelectMany(c =>
        Enumerable.Range(0, ((c.Item2.Length - 100) / 4) + 1).Select(i =>
        {
            string read = c.Item2.Substring(i * 4, 100);
            if (i % 2 == 1)
                read = new string(read.Reverse().Select(b => b switch { 'A' => 'T', 'C' => 'G', 'G' => 'C', _ => 'A' }).ToArray());
            return new KmaRead(read, new string('I', read.Length));
        })).ToList();

    private static string Regions(string json) => string.Join('\n', JsonNode.Parse(json)!["seq_regions"]!.AsObject().Select(entry =>
    {
        var r = entry.Value!.AsObject();
        string F(string name) => (r[name]?.GetValue<double>() ?? 0).ToString("F6", CultureInfo.InvariantCulture);
        string Join(string name) => string.Join(',', r[name]!.AsArray().Select(v => (string)v!));
        return $"{entry.Key}|{string.Join(',', r["ref_database"]!.AsArray().Select(v => ((string)v!).Split('-')[0]))}|" +
               $"{F("identity")}|{F("coverage")}|{r["grade"]}|{(string?)r["query_id"] ?? "-"}:{r["query_start_pos"]?.ToString() ?? "0"}-" +
               $"{r["query_end_pos"]?.ToString() ?? "0"}|{r["ref_start_pos"]}-{r["ref_end_pos"]}|{F("depth")}|" +
               $"{Join("phenotypes")}|{Join("pmids")}|{Join("notes")}";
    }));

    private static string Phenotypes(string json) => string.Join('\n', JsonNode.Parse(json)!["phenotypes"]!.AsObject().Select(entry =>
    {
        var p = entry.Value!.AsObject();
        string Keys(string name) => string.Join(',', p[name]!.AsArray().Select(v => (string)v!).Order(StringComparer.Ordinal));
        return $"{entry.Key}|{p["amr_resistant"]}|{p["amr_species_relevant"]}|{p["grade"]}|{Keys("seq_regions")}|{Keys("seq_variations")}";
    }));

    // ResFinder takes the panel rows from a Python set: their order is not defined.
    private static IEnumerable<string> SortedLines(string text) => text.Split('\n').Order(StringComparer.Ordinal);

    private static void AssertMatches(ResFinderRunResult r, string summary, string regions, string phenotypes,
        string phenotypeTable, string panelTable, string[] files)
    {
        var f = r.ResFinderFiles!;
        Assert.Multiple(() =>
        {
            Assert.That(r.ResultSummary, Is.EqualTo(summary));
            Assert.That(Regions(r.Json), Is.EqualTo(regions));
            Assert.That(Phenotypes(r.Json), Is.EqualTo(phenotypes));
            Assert.That(r.PhenotypeTable, Is.EqualTo(phenotypeTable));
            Assert.That(SortedLines(r.SpeciesPhenotypeTable!), Is.EqualTo(SortedLines(panelTable)));
            Assert.That(f.ResultsTab, Is.EqualTo(files[0]));
            Assert.That(f.ResultsTable, Is.EqualTo(files[1]));
            Assert.That(f.Results, Is.EqualTo(files[2]));
            Assert.That(f.ResistanceGeneSequences, Is.EqualTo(files[3]));
            Assert.That(f.HitInGenomeSequences, Is.EqualTo(files[4]));
        });
    }

    [Test]
    public void RunResFinder_Contigs_MatchesResFinder()
    {
        var r = RunResFinder(Contigs, Database(), Options("contigs.fa"), Points());

        AssertMatches(r, ContigSummary, ContigRegions, ContigPhenotypes, ContigPhenotypeTable, ContigPanelTable,
            [ContigResultsTab, ContigResultsTable, ContigResults, ContigGeneSequences, ContigHitSequences]);
        var nalidixic = r.Phenotypes.Single(p => p.Antibiotic == "nalidixic acid");
        Assert.Multiple(() =>
        {
            // A point mutation resists but ResFinder never lists it as genetic background.
            Assert.That((nalidixic.Resistant, nalidixic.Match, nalidixic.Genes.Count), Is.EqualTo((true, 3, 0)));
            Assert.That(nalidixic.Variants, Is.EqualTo(new[] { "geneA;;1;;FIX001.1_12_l" }));
            Assert.That(r.Genes.Select(g => $"{g.Database} {g.Gene}"), Is.EqualTo(new[] { "beta-lactam blaT", "aminoglycoside aac(9)-T", "quinolone qnrT" }));
            Assert.That((string?)JsonNode.Parse(r.Json)!["run_date"], Is.EqualTo("2026-01-02"));
            Assert.That((string?)JsonNode.Parse(r.Json)!["provided_species"], Is.EqualTo("escherichia coli"));
        });
    }

    [Test]
    public void RunResFinderOnReads_MatchesResFinder()
    {
        var r = RunResFinderOnReads(Reads(), null, Database(), Options("r1.fq"), Points());

        AssertMatches(r, ReadSummary, ReadRegions, ReadPhenotypes, ReadPhenotypeTable, ReadPanelTable,
            [ReadResultsTab, ReadResultsTable, ReadResults, ReadGeneSequences, ReadHitSequences]);
    }

    [Test]
    public void RunResFinder_WithoutSpeciesAndPointDatabase_HasNoPanelTable()
    {
        var r = RunResFinder(Contigs, Database());

        Assert.Multiple(() =>
        {
            Assert.That(r.PointMutations, Is.Null);
            Assert.That(r.SpeciesPhenotypeTable, Is.Null);
            Assert.That(r.Phenotypes.All(p => p.SpeciesRelevant), Is.True);
            // Only the antibiotics of the loaded tables are listed: nalidixic acid is in the point table alone.
            Assert.That(r.Phenotypes.Select(p => p.Antibiotic), Has.No.Member("nalidixic acid"));
            Assert.That(JsonNode.Parse(r.Json)!.AsObject().ContainsKey("provided_species"), Is.False);
        });
    }

    [Test]
    public void RunResFinder_GeneWithoutPhenotypeRow_ThrowsAsResFinder()
    {
        string withoutQnr = string.Join('\n', PhenotypesTxt.Split('\n').Where(l => !l.StartsWith("qnrT", StringComparison.Ordinal)));

        Assert.That(() => RunResFinder(Contigs, Database(withoutQnr)), Throws.InvalidOperationException);
    }

    [Test]
    public void RunResFinder_InvalidArguments_Throw()
    {
        Assert.Multiple(() =>
        {
            Assert.That(() => RunResFinder(null!, Database()), Throws.ArgumentNullException);
            Assert.That(() => RunResFinder(Contigs, null!), Throws.ArgumentNullException);
            Assert.That(() => RunResFinderOnReads(null!, null, Database()), Throws.ArgumentNullException);
            Assert.That(() => RunResFinder(Contigs, Database(), new ResFinderRunOptions { IdentityThreshold = 1.1 }),
                Throws.InstanceOf<ArgumentOutOfRangeException>());
            Assert.That(() => RunResFinder(Contigs, Database(), new ResFinderRunOptions { AllowedOverlap = -1 }),
                Throws.InstanceOf<ArgumentOutOfRangeException>());
        });
    }
}
