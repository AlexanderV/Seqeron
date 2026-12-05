using System.Reflection;
using System.Text.Json;
using Seqeron.Genomics.Chromosome;
using static Seqeron.Genomics.Chromosome.GenomeAssemblyAnalyzer;

namespace Seqeron.Genomics.Tests.Unit.Chromosome;

/// <summary>
/// ASSEMBLY-COMPARE-001 (B10 R1-WP25, A13-5): MUMmer 4 <c>dnadiff</c> statistics. Oracle rows:
/// tools/review/oracles/B10/dnadiff_oracle.py (independent transcription of dnadiff.pl MakeReport, show-coords, show-snps and
/// show-diff, run over the delta TEXT written by <see cref="FormatDelta"/>; TestData/Assembly/dnadiff_oracle.jsonl).
/// </summary>
[TestFixture]
public class GenomeAssemblyAnalyzer_Dnadiff_Tests
{
    private static IEnumerable<JsonElement> Rows(string name)
    {
        var asm = Assembly.GetExecutingAssembly();
        using var stream = asm.GetManifestResourceStream(
            asm.GetManifestResourceNames().Single(n => n.EndsWith(name, StringComparison.Ordinal)))!;
        using var reader = new StreamReader(stream);
        var rows = new List<JsonElement>();
        string? line;
        while ((line = reader.ReadLine()) is not null)
            if (line.Length > 0)
                rows.Add(JsonDocument.Parse(line).RootElement.Clone());
        return rows;
    }

    private static List<(string Id, string Sequence)> Records(JsonElement e)
        => e.EnumerateArray().Select(x => (x[0].GetString()!, x[1].GetString()!)).ToList();

    private static string Random(Random rng, int n) => new(Enumerable.Range(0, n).Select(_ => "ACGT"[rng.Next(4)]).ToArray());

    private static readonly string[] CaseNames = Rows("dnadiff_oracle.jsonl").Select(r => r.GetProperty("name").GetString()!).ToArray();

    /// <summary>Maintenance helper (explicit): reads DNADIFF_IN (inputs jsonl) and writes DNADIFF_OUT with the delta texts and cover flags.</summary>
    [Test, Explicit("Regenerates the oracle input rows; set DNADIFF_IN / DNADIFF_OUT.")]
    public void DumpCases()
    {
        string input = Environment.GetEnvironmentVariable("DNADIFF_IN")!, output = Environment.GetEnvironmentVariable("DNADIFF_OUT")!;
        using var w = new StreamWriter(output);
        foreach (var line in File.ReadLines(input).Where(l => l.Length > 0))
        {
            var e = JsonDocument.Parse(line).RootElement;
            var rep = Dnadiff(Records(e.GetProperty("ref")), Records(e.GetProperty("qry")));
            var o = new Dictionary<string, object?>
            {
                ["name"] = e.GetProperty("name").GetString(),
                ["ref"] = Records(e.GetProperty("ref")).Select(r => new[] { r.Id, r.Sequence }),
                ["qry"] = Records(e.GetProperty("qry")).Select(r => new[] { r.Id, r.Sequence }),
                ["delta1"] = FormatDelta(rep.OneToOneAlignments),
                ["deltaM"] = FormatDelta(rep.ManyToManyAlignments.Select(x => x.Alignment)),
                ["flags"] = rep.ManyToManyAlignments.Select(x => new[] { x.IsReferenceLis, x.IsQueryLis }),
            };
            w.WriteLine(JsonSerializer.Serialize(o));
        }
        Assert.That(File.Exists(output), Is.True);
    }

    [TestCaseSource(nameof(CaseNames))]
    public void Report_MatchesIndependentDnadiffOracle(string name)
    {
        var row = Rows("dnadiff_oracle.jsonl").Single(r => r.GetProperty("name").GetString() == name);
        var rep = Dnadiff(Records(row.GetProperty("ref")), Records(row.GetProperty("qry")));
        var x = row.GetProperty("expected");

        // The delta text (and flags) the oracle parsed are exactly what the C# alignments serialise to.
        Assert.That(FormatDelta(rep.OneToOneAlignments), Is.EqualTo(row.GetProperty("delta1").GetString()));
        Assert.That(FormatDelta(rep.ManyToManyAlignments.Select(a => a.Alignment)), Is.EqualTo(row.GetProperty("deltaM").GetString()));
        Assert.That(rep.ManyToManyAlignments.Select(a => new[] { a.IsReferenceLis, a.IsQueryLis }).SelectMany(a => a),
            Is.EqualTo(row.GetProperty("flags").EnumerateArray().SelectMany(f => f.EnumerateArray().Select(b => b.GetBoolean()))));

        Assert.Multiple(() =>
        {
            Assert.That(rep.ReferenceSequences, Is.EqualTo(x.GetProperty("refSeqs").GetInt32()));
            Assert.That(rep.QuerySequences, Is.EqualTo(x.GetProperty("qrySeqs").GetInt32()));
            Assert.That(rep.ReferenceAlignedSequences, Is.EqualTo(x.GetProperty("refASeqs").GetInt32()));
            Assert.That(rep.QueryAlignedSequences, Is.EqualTo(x.GetProperty("qryASeqs").GetInt32()));
            Assert.That(rep.ReferenceBases, Is.EqualTo(x.GetProperty("refBases").GetInt64()));
            Assert.That(rep.QueryBases, Is.EqualTo(x.GetProperty("qryBases").GetInt64()));
            Assert.That(rep.ReferenceAlignedBases, Is.EqualTo(x.GetProperty("refABases").GetInt64()), "ref aligned bases");
            Assert.That(rep.QueryAlignedBases, Is.EqualTo(x.GetProperty("qryABases").GetInt64()), "query aligned bases");
            AssertSummary(rep.OneToOne, x.GetProperty("one"));
            AssertSummary(rep.ManyToMany, x.GetProperty("many"));
            AssertSide(rep.Reference, x.GetProperty("ref"), rep.ReferenceFeatures);
            AssertSide(rep.Query, x.GetProperty("qry"), rep.QueryFeatures);
            Assert.That(rep.TotalSnps, Is.EqualTo(x.GetProperty("snps").GetInt32()));
            Assert.That(rep.TotalIndels, Is.EqualTo(x.GetProperty("indels").GetInt32()));
            Assert.That(rep.TotalGoodSnps, Is.EqualTo(x.GetProperty("gsnps").GetInt32()));
            Assert.That(rep.TotalGoodIndels, Is.EqualTo(x.GetProperty("gindels").GetInt32()));
            Assert.That(rep.VariantCounts, Is.EquivalentTo(x.GetProperty("counts").EnumerateObject().ToDictionary(p => p.Name, p => p.Value.GetInt32())));
            Assert.That(rep.GoodVariantCounts, Is.EquivalentTo(x.GetProperty("gcounts").EnumerateObject().ToDictionary(p => p.Name, p => p.Value.GetInt32())));
            Assert.That(rep.UnalignedReferences, Is.EqualTo(x.GetProperty("unref").EnumerateArray().Select(e => e.GetString())));
            Assert.That(rep.UnalignedQueries, Is.EqualTo(x.GetProperty("unqry").EnumerateArray().Select(e => e.GetString())));
        });
    }

    private static void AssertSummary(DnadiffAlignmentSummary s, JsonElement e)
    {
        Assert.That(s.Count, Is.EqualTo(e.GetProperty("count").GetInt32()));
        Assert.That(s.ReferenceTotalLength, Is.EqualTo(e.GetProperty("rlen").GetInt64()));
        Assert.That(s.QueryTotalLength, Is.EqualTo(e.GetProperty("qlen").GetInt64()));
        Assert.That(s.ReferenceAverageLength, Is.EqualTo(e.GetProperty("ravg").GetDouble()).Within(1e-9));
        Assert.That(s.QueryAverageLength, Is.EqualTo(e.GetProperty("qavg").GetDouble()).Within(1e-9));
        Assert.That(s.AverageIdentity, Is.EqualTo(e.GetProperty("idy").GetDouble()).Within(1e-9));
    }

    private static void AssertSide(DnadiffSideCounts c, JsonElement e, IReadOnlyList<DnadiffFeature> features)
    {
        Assert.That(c.Breakpoints, Is.EqualTo(e.GetProperty("brk").GetInt32()));
        Assert.That(c.Relocations, Is.EqualTo(e.GetProperty("rel").GetInt32()));
        Assert.That(c.Translocations, Is.EqualTo(e.GetProperty("trn").GetInt32()));
        Assert.That(c.Inversions, Is.EqualTo(e.GetProperty("inv").GetInt32()));
        Assert.That(c.Insertions, Is.EqualTo(e.GetProperty("ins").GetInt32()));
        Assert.That(c.InsertionSum, Is.EqualTo(e.GetProperty("insSum").GetInt64()));
        Assert.That(c.TandemInsertions, Is.EqualTo(e.GetProperty("tins").GetInt32()));
        Assert.That(c.TandemInsertionSum, Is.EqualTo(e.GetProperty("tinsSum").GetInt64()));
        var exp = e.GetProperty("features").EnumerateArray().Select(f => string.Join('|', f.EnumerateArray().Select(v => v.ToString()))).ToList();
        var act = features.Select(f => string.Join('|', f.Sequence, f.Type, f.Start, f.End, f.Length, f.GapOther, f.GapDifference,
            f.PreviousSequence ?? "", f.NextSequence ?? "")).ToList();
        Assert.That(act, Is.EqualTo(exp), "show-diff feature rows");
    }

    [Test]
    public void OracleCases_CoverEveryShowDiffFeatureType()
    {
        var types = Rows("dnadiff_oracle.jsonl").SelectMany(r => new[] { "ref", "qry" }.SelectMany(s =>
            r.GetProperty("expected").GetProperty(s).GetProperty("features").EnumerateArray().Select(f => f[1].GetString()))).ToHashSet();
        Assert.That(types, Is.SupersetOf(new[] { "BRK", "GAP", "INV", "JMP", "DUP", "SEQ" }));
    }

    [Test]
    public void IdenticalAssemblies_FullyAlignedPerfectIdentity()
    {
        string g = Random(new Random(11), 3000);
        var rep = Dnadiff([("r", g)], [("q", g)]);
        Assert.Multiple(() =>
        {
            Assert.That(rep.OneToOne.Count, Is.EqualTo(1));
            Assert.That(rep.OneToOne.AverageIdentity, Is.EqualTo(100.0));
            Assert.That(rep.ReferenceAlignedBases, Is.EqualTo(3000));
            Assert.That(rep.ReferenceAlignedPercent, Is.EqualTo(100.0));
            Assert.That(rep.QueryAlignedPercent, Is.EqualTo(100.0));
            Assert.That(rep.TotalSnps + rep.TotalIndels, Is.Zero);
            Assert.That(rep.Reference.Breakpoints + rep.Query.Breakpoints, Is.Zero);
            Assert.That(rep.ReferenceFeatures, Is.Empty);
            Assert.That(rep.UnalignedReferences, Is.Empty);
        });
    }

    [Test]
    public void SingleSubstitution_CountedAsGoodSnpWithBase()
    {
        string g = Random(new Random(12), 3000);
        var q = g.ToCharArray();
        q[1500] = q[1500] == 'A' ? 'C' : 'A';
        var rep = Dnadiff([("r", g)], [("q", new string(q))]);
        Assert.Multiple(() =>
        {
            Assert.That(rep.TotalSnps, Is.EqualTo(1));
            Assert.That(rep.TotalGoodSnps, Is.EqualTo(1));
            Assert.That(rep.TotalIndels, Is.Zero);
            Assert.That(rep.VariantCounts[$"{g[1500]}{q[1500]}"], Is.EqualTo(1));
            Assert.That(rep.OneToOne.AverageIdentity, Is.LessThan(100.0).And.GreaterThan(99.9));
        });
    }

    [Test]
    public void SingleBaseDeletionAndInsertion_AreIndelsWithDotSymbol()
    {
        string g = Random(new Random(13), 3000);
        string del = g.Remove(1000, 1) ;
        string ins = g.Insert(2000, "T");
        var rep = Dnadiff([("r", g)], [("q", del)]);
        Assert.That(rep.TotalIndels, Is.EqualTo(1));
        Assert.That(rep.VariantCounts.Keys.Single(), Is.EqualTo($"{g[1000]}."));
        rep = Dnadiff([("r", g)], [("q", ins)]);
        Assert.That(rep.TotalIndels, Is.EqualTo(1));
        Assert.That(rep.VariantCounts.Keys.Single(), Is.EqualTo(".T"));
    }

    [Test]
    public void UnrelatedRecords_AreUnalignedAndExcludedFromAlignedBases()
    {
        var rng = new Random(14);
        string g = Random(rng, 2500);
        var rep = Dnadiff([("r1", g), ("rU", Random(rng, 700))], [("q1", g), ("qU", Random(rng, 500))]);
        Assert.Multiple(() =>
        {
            Assert.That(rep.UnalignedReferences, Is.EqualTo(new[] { "rU" }));
            Assert.That(rep.UnalignedQueries, Is.EqualTo(new[] { "qU" }));
            Assert.That(rep.ReferenceAlignedBases, Is.EqualTo(2500));
            Assert.That(rep.ReferenceBases, Is.EqualTo(3200));
            Assert.That(rep.QueryAlignedBases, Is.EqualTo(2500));
            Assert.That(rep.ReferenceAlignedPercent, Is.EqualTo(2500.0 / 3200 * 100).Within(1e-9));
        });
    }

    [Test]
    public void EmptyAssemblies_GiveZeroReport()
    {
        var rep = Dnadiff([], []);
        Assert.Multiple(() =>
        {
            Assert.That(rep.ReferenceSequences, Is.Zero);
            Assert.That(rep.OneToOne.Count, Is.Zero);
            Assert.That(rep.OneToOne.AverageIdentity, Is.Zero);
            Assert.That(rep.ReferenceAlignedPercent, Is.Zero);
        });
    }

    [Test]
    public void InputValidation()
    {
        Assert.Throws<ArgumentNullException>(() => Dnadiff((IEnumerable<(string, string)>)null!, []));
        Assert.Throws<ArgumentNullException>(() => Dnadiff([], (IEnumerable<(string, string)>)null!));
        Assert.Throws<ArgumentException>(() => Dnadiff([("a", "ACGT"), ("a", "ACGT")], []));
        var bad = new NucmerAlignment("r", "q", 10, 10, 1, 5, 1, 5, 0, 0, 0, []);
        Assert.Throws<ArgumentException>(() => Dnadiff([bad], [("r", "ACGTACGTAC")], [("zz", "ACGTACGTAC")]));
        Assert.Throws<ArgumentException>(() => Dnadiff([bad], [("r", "ACGT")], [("q", "ACGTACGTAC")]));
        Assert.Throws<ArgumentNullException>(() => FormatDelta(null!));
    }

    [Test]
    public void FormatDelta_WritesMummerLayout()
    {
        var a = new NucmerAlignment("r", "q", 100, 90, 1, 100, 91, 2, 3, 3, 0, [5, -7]);
        Assert.That(FormatDelta([a], "R.fa", "Q.fa"), Is.EqualTo("R.fa Q.fa\nNUCMER\n>r q 100 90\n1 100 91 2 3 3 0\n5\n-7\n0\n"));
    }

    [Test]
    public void Report_IsDeterministic()
    {
        var rng = new Random(15);
        string g = Random(rng, 3500);
        var m = g[..1500] + Random(rng, 200) + g[1500..];
        var a = Dnadiff([("r", g)], [("q", m)]);
        var b = Dnadiff([("r", g)], [("q", m)]);
        Assert.That(FormatDelta(a.OneToOneAlignments), Is.EqualTo(FormatDelta(b.OneToOneAlignments)));
        Assert.That(a.QueryAlignedBases, Is.EqualTo(b.QueryAlignedBases));
        // the unique 200-base insertion in the query is the only inserted sequence (a GAP on the query side).
        Assert.That(a.Query.InsertionSum, Is.GreaterThanOrEqualTo(190));
    }
}
