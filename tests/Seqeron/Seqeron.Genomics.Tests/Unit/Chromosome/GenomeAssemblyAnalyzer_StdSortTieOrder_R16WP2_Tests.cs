using System.Text.Json;
using Seqeron.Genomics.Alignment;
using static Seqeron.Genomics.Chromosome.GenomeAssemblyAnalyzer;

namespace Seqeron.Genomics.Tests.Unit.Chromosome;

/// <summary>
/// ASSEMBLY-COMPARE-001 (B10 R16-WP2, A23-1): the shared libstdc++ <c>std::sort</c> (<see cref="LibstdcxxSort"/>) at the sort sites of MUMmer
/// (<c>postnuc</c>/<c>postpro</c> <c>AscendingClusterSort</c>, <c>delta-filter</c> <c>EdgeletQCmp_t</c>/<c>EdgeletRCmp_t</c>, <c>show-diff</c>). The expected
/// values are the delta / delta-filter / show-diff files of the real MUMmer 3.23 binaries (apt <c>mummer</c>) on inputs whose clusters tie on the first
/// reference start (tools/review/oracles/B10/nucmer_real_oracle.py; promer: promer_real_oracle.py, test in <c>GenomeAssemblyAnalyzer_PromerAlign_Tests</c>).
/// </summary>
[TestFixture]
public class GenomeAssemblyAnalyzer_StdSortTieOrder_R16WP2_Tests
{
    private static List<(string, string)> Recs(JsonElement e) => e.EnumerateArray().Select(r => (r[0].GetString()!, r[1].GetString()!)).ToList();

    private static GenomeAssemblyAnalyzer.NucmerOptions Opts(JsonElement o)
    {
        string mode = o.GetProperty("mode").GetString()!;
        return new GenomeAssemblyAnalyzer.NucmerOptions
        {
            MinMatch = o.GetProperty("minMatch").GetInt32(),
            MinCluster = o.GetProperty("minCluster").GetInt32(),
            MaxGap = o.GetProperty("maxGap").GetInt32(),
            BreakLength = o.GetProperty("breakLen").GetInt32(),
            Extend = o.GetProperty("extend").GetBoolean(),
            Optimize = o.GetProperty("optimize").GetBoolean(),
            UniqueInBoth = mode == "mum",
            MaxMatch = mode == "maxmatch",
            ShadowScanIncludesFirstAlignment = true, // the apt binary is MUMmer 3.23 (F984)
        };
    }

    private static readonly Dictionary<string, DeltaFilterOptions> Filters = new()
    {
        ["m"] = new() { ManyToMany = true },
        ["1"] = new() { OneToOne = true },
        ["q"] = new() { QueryLis = true },
        ["r"] = new() { ReferenceLis = true },
        ["g"] = new() { GlobalLis = true },
    };

    private static string DiffText(IEnumerable<DnadiffFeature> features) => string.Concat(features.Select(f => f.Type switch
    {
        "GAP" => $"{f.Sequence}\tGAP\t{f.Start}\t{f.End}\t{f.Length}\t{f.GapOther}\t{f.GapDifference}\n",
        "SEQ" => $"{f.Sequence}\tSEQ\t{f.Start}\t{f.End}\t{f.Length}\t{f.PreviousSequence}\t{f.NextSequence}\n",
        _ => $"{f.Sequence}\t{f.Type}\t{f.Start}\t{f.End}\t{f.Length}\n",
    }));

    [Test]
    public void NucmerDeltaFilterShowDiff_ClusterTies_MatchRealBinaries()
    {
        var rows = OracleData.ReadRows("nucmer_real_oracle.jsonl");
        Assert.That(rows, Has.Count.EqualTo(40));
        int manyAlignments = 0, features = 0;
        foreach (var (c, i) in rows.Select((c, i) => (c, i)))
        {
            var refs = Recs(c.GetProperty("refs"));
            var qrys = Recs(c.GetProperty("qrys"));
            var aligns = NucmerAlign(refs, qrys, Opts(c.GetProperty("options")));
            Assert.That(FormatDelta(aligns), Is.EqualTo(c.GetProperty("delta").GetString()), $"case {i}: nucmer delta");
            if (aligns.Count > 16)
                manyAlignments++;
            foreach (var (key, fo) in Filters)
                Assert.That(FormatDelta(DeltaFilter(aligns, fo)), Is.EqualTo(c.GetProperty("filters").GetProperty(key).GetString()), $"case {i}: delta-filter -{key}");

            var report = Dnadiff(aligns, refs, qrys);
            Assert.That(DiffText(report.ReferenceFeatures), Is.EqualTo(c.GetProperty("diff_r").GetString()), $"case {i}: show-diff -r");
            Assert.That(DiffText(report.QueryFeatures), Is.EqualTo(c.GetProperty("diff_q").GetString()), $"case {i}: show-diff -q");
            features += report.ReferenceFeatures.Count + report.QueryFeatures.Count;
        }

        Assert.That(manyAlignments, Is.GreaterThanOrEqualTo(25), "the introsort path (more than 16 clusters / edgelets) is exercised");
        Assert.That(features, Is.GreaterThan(300));
    }

    [Test]
    public void LibstdcxxSort_SmallRanges_AreStable_AndLargeRanges_AreSortedPermutations()
    {
        // up to 16 elements libstdc++ runs only the insertion sort (stable); beyond that the result is a sorted permutation (fuzz over sizes, duplicate-heavy keys, depth-limit heap-sort path)
        var rng = new Random(23);
        for (int trial = 0; trial < 400; trial++)
        {
            int n = trial < 200 ? rng.Next(0, 17) : rng.Next(17, 400);
            int keys = rng.Next(1, 12);
            var items = Enumerable.Range(0, n).Select(id => (Key: rng.Next(keys), Id: id)).ToList();
            var sorted = items.ToList();
            LibstdcxxSort.Sort(sorted, (a, b) => a.Key < b.Key);
            Assert.That(sorted.Select(x => x.Key), Is.Ordered, $"trial {trial}");
            Assert.That(sorted.Select(x => x.Id).OrderBy(x => x), Is.EqualTo(Enumerable.Range(0, n)), $"trial {trial}: permutation");
            if (n <= 16)
                Assert.That(sorted, Is.EqualTo(items.OrderBy(x => x.Key).ToList()), $"trial {trial}: stable up to 16 elements");
        }
    }

    [Test]
    public void LibstdcxxSort_LargeTiedRange_DiffersFromStableOrder()
    {
        // the reason for the shared helper: 40 elements with one repeated key are NOT ordered like a stable sort (hand-checked against the algorithm: median-of-three pivot swaps equal keys)
        var items = Enumerable.Range(0, 40).Select(id => (Key: id % 2, Id: id)).ToList();
        LibstdcxxSort.Sort(items, (a, b) => a.Key < b.Key);
        Assert.That(items.Select(x => x.Key), Is.Ordered);
        Assert.That(items, Is.Not.EqualTo(Enumerable.Range(0, 40).Select(id => (Key: id % 2, Id: id)).OrderBy(x => x.Key).ToList()));
    }
}
