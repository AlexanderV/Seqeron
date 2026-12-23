using System.Globalization;
using System.IO.Compression;
using Candidate = Seqeron.Genomics.Oncology.OncologyAnalyzer.FusionCandidate;

namespace Seqeron.Genomics.Tests.Unit.Oncology;

/// <summary>
/// ONCO-FUSION-001 (B23 A2-20): the final STAR-Fusion table (<c>fusion_predictions.tsv</c>) written from the returned calls alone, without a join back to the input rows.
/// The expected tables come from the unmodified scripts of STAR-Fusion and FusionFilter (TestData/Oncology/gen_starfusion_table.py): STAR-Fusion.filter with blast_and_promiscuity_filter.pl,
/// incorporate_FFPM_into_final_report.pl, filter_by_annotation_rules.pl, filter_likely_RT_artifacts.pl and filter_by_min_FFPM.pl, i.e. the whole cascade of <c>DetectFusions</c> in one run.
/// </summary>
[TestFixture]
[Category("ONCO-FUSION-001")]
public class OncologyAnalyzer_StarFusionTable_Tests
{
    private sealed class Case
    {
        public required string[] Parameters { get; init; }
        public Dictionary<string, OncologyAnalyzer.GeneSpan> Spans { get; } = new();
        public HashSet<string> Pairs { get; } = new();
        public List<Candidate> Candidates { get; } = new();
        public List<string> Table { get; } = new();
    }

    private static readonly Lazy<List<Case>> Cases = new(Load);

    private static List<Case> Load()
    {
        using Stream raw = typeof(OncologyAnalyzer_StarFusionTable_Tests).Assembly.GetManifestResourceStream("Seqeron.Genomics.Tests.TestData.Oncology.starfusion_table_oracle.tsv.gz")!;
        using var reader = new StreamReader(new GZipStream(raw, CompressionMode.Decompress));
        var cases = new List<Case>();
        while (reader.ReadLine() is { } line)
        {
            string[] t = line.Split('\t');
            switch (t[0])
            {
                case "CASE": cases.Add(new Case { Parameters = t[1..] }); break;
                case "SPAN": cases[^1].Spans[t[1]] = new OncologyAnalyzer.GeneSpan(t[2], long.Parse(t[3]), long.Parse(t[4])); break;
                case "PAIR": cases[^1].Pairs.Add(t[1]); break;
                case "IN": cases[^1].Candidates.Add(Parse(t[1..])); break;
                case "HEAD" or "OUT": cases[^1].Table.Add(line[(line.IndexOf('\t') + 1)..]); break;
            }
        }

        return cases;
    }

    // #FusionName JunctionReadCount SpanningFragCount SpliceType LeftGene LeftBreakpoint RightGene RightBreakpoint JunctionReads SpanningFrags LargeAnchorSupport
    // LeftBreakDinuc LeftBreakEntropy RightBreakDinuc RightBreakEntropy annots
    private static Candidate Parse(string[] c)
    {
        string[] genes = c[0].Split("--");
        return new Candidate(genes[0], genes[1], int.Parse(c[1]), 0, int.Parse(c[2]), NonReferenceSplice: c[3] != "ONLY_REF_SPLICE", LargeAnchorSupport: c[10] == "YES_LDAS",
            LeftBreakpoint: c[5], RightBreakpoint: c[7], Annotations: c[15], LeftBreakDinuc: c[11], RightBreakDinuc: c[13],
            JunctionReadIds: Reads(c[8]), SpanningFragmentIds: Reads(c[9]), LeftGene: c[4], RightGene: c[6],
            LeftBreakEntropy: double.Parse(c[12], CultureInfo.InvariantCulture), RightBreakEntropy: double.Parse(c[14], CultureInfo.InvariantCulture));

        static string[] Reads(string column) => column == "." ? [] : column.Split(',');
    }

    private static IReadOnlyList<OncologyAnalyzer.FusionCall> Detect(Case c) => OncologyAnalyzer.DetectFusions(c.Candidates, null, new OncologyAnalyzer.FusionFilterOptions(
        TotalRnaSeqFragments: long.Parse(c.Parameters[0]), MaxPromiscuity: int.Parse(c.Parameters[1]), AggregateNovelJunctionDist: int.Parse(c.Parameters[2]),
        MinFfpm: double.Parse(c.Parameters[3], CultureInfo.InvariantCulture), ArePartnersParalogs: (a, b) => c.Pairs.Contains(a + "--" + b), GeneSpanLookup: g => c.Spans[g]));

    // The table as STAR-Fusion writes it, from the calls only.
    private static List<string> Table(IReadOnlyList<OncologyAnalyzer.FusionCall> calls, bool ffpm)
    {
        static string Names(IReadOnlyCollection<string>? reads) => reads is { Count: > 0 } ? string.Join(",", reads.Order(StringComparer.Ordinal)) : ".";
        static string Fixed(double value, string format) => value.ToString(format, CultureInfo.InvariantCulture);
        const string Header = "#FusionName JunctionReadCount SpanningFragCount est_J est_S SpliceType LeftGene LeftBreakpoint RightGene RightBreakpoint JunctionReads SpanningFrags LargeAnchorSupport FFPM "
            + "LeftBreakDinuc LeftBreakEntropy RightBreakDinuc RightBreakEntropy annots";
        var table = new List<string> { string.Join('\t', Header.Split(' ').Where(h => ffpm || h != "FFPM")) };
        foreach (OncologyAnalyzer.FusionCall call in calls)
        {
            Candidate row = call.Candidate!.Value;
            var columns = new List<string>
            {
                $"{call.Gene5Prime}--{call.Gene3Prime}", $"{call.JunctionReads}", $"{call.DiscordantMates}", Fixed(call.EstimatedJunctionReads, "F2"), Fixed(call.EstimatedSpanningFragments, "F2"),
                row.NonReferenceSplice ? "INCL_NON_REF_SPLICE" : "ONLY_REF_SPLICE", row.LeftGene!, call.LeftBreakpoint!, row.RightGene!, call.RightBreakpoint!,
                Names(row.JunctionReadIds), Names(row.SpanningFragmentIds), row.LargeAnchorSupport == true ? "YES_LDAS" : "NO_LDAS"
            };
            if (ffpm)
            {
                columns.Add(Fixed(call.Ffpm, "G15"));
            }

            columns.AddRange([row.LeftBreakDinuc!, Fixed(row.LeftBreakEntropy!.Value, "F4"), row.RightBreakDinuc!, Fixed(row.RightBreakEntropy!.Value, "F4"), row.Annotations!]);
            table.Add(string.Join('\t', columns));
        }

        return table;
    }

    [Test]
    public void Table_WrittenFromTheCallsAlone_EqualsTheOutputOfTheOriginalScripts()
    {
        Assert.That(Cases.Value, Has.Count.EqualTo(12));
        Assert.That(Cases.Value.Sum(c => c.Table.Count - 1), Is.EqualTo(107), "fusions in the reference tables");
        Assert.Multiple(() =>
        {
            for (int i = 0; i < Cases.Value.Count; i++)
            {
                Case c = Cases.Value[i];
                Assert.That(Table(Detect(c), c.Parameters[0] != "0"), Is.EqualTo(c.Table), $"case {i}");
            }
        });
    }

    // merge_neighboring_nonref_splice makes rows that are in no input: only the call itself can carry their read names and anchor support.
    [Test]
    public void Candidate_OfAMergedCall_IsTheMergedRow()
    {
        int merged = 0;
        foreach (Case c in Cases.Value)
        {
            foreach (OncologyAnalyzer.FusionCall call in Detect(c))
            {
                Candidate row = call.Candidate!.Value;
                Assert.That((row.JunctionReadIds!.Count, row.SpanningFragmentIds!.Count), Is.EqualTo((call.JunctionReads, call.DiscordantMates)));
                merged += c.Candidates.Any(x => x.LeftGene == row.LeftGene && x.LeftBreakpoint == row.LeftBreakpoint && x.RightGene == row.RightGene && x.RightBreakpoint == row.RightBreakpoint
                    && x.SplitReads5Prime == call.JunctionReads && x.DiscordantMates == call.DiscordantMates) ? 0 : 1;
            }
        }

        Assert.That(merged, Is.GreaterThan(0));
    }

    // Two annotated genes with the same symbol at the same breakpoint: sort_fusions compares LeftGene (SYMBOL^ID), so the lower id is kept by select_highest_scoring_fusion_per_breakpoint.
    [Test]
    public void SameSymbolTwoGeneIds_TheOrderOfLeftGeneDecides()
    {
        var first = new Candidate("A", "B", 3, 0, 3, LeftBreakpoint: "chr1:1:+", RightBreakpoint: "chr2:1:+", LeftGene: "A^ENSG2", RightGene: "B^ENSG3");
        var second = first with { LeftGene = "A^ENSG1" };
        Assert.That(OncologyAnalyzer.DetectFusions([first, second]).Single().Candidate!.Value.LeftGene, Is.EqualTo("A^ENSG1"));
        Assert.That(OncologyAnalyzer.DetectFusions([second, first]).Single().Candidate!.Value.LeftGene, Is.EqualTo("A^ENSG1"));
        Assert.That(new OncologyAnalyzer.FusionCall("A", "B", 1, 1, 2, OncologyAnalyzer.FusionReadingFrame.Unknown).Candidate, Is.Null);
    }
}
