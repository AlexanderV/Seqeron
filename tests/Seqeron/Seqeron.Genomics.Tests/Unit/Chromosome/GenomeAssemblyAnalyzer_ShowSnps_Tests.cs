using System.Reflection;
using System.Text.Json;
using Seqeron.Genomics.Chromosome;
using static Seqeron.Genomics.Chromosome.GenomeAssemblyAnalyzer;

namespace Seqeron.Genomics.Tests.Unit.Chromosome;

/// <summary>
/// ASSEMBLY-COMPARE-001 (B10 R4-WP6, A21-27a): MUMmer 4 <c>show-snps</c> (per-base SNP / insertion / deletion records from the nucmer
/// delta). Oracle rows: tools/review/oracles/B10/show_snps_oracle.py (independent Python transcription of show-snps.cc FindSNPs,
/// CheckSNPs, PrintHuman, PrintTabular and of the delta parser, run over delta TEXT + FASTA text; TestData/Assembly/show_snps_oracle.jsonl:
/// 170 cases x 6 flag sets).
/// </summary>
[TestFixture]
public class GenomeAssemblyAnalyzer_ShowSnps_Tests
{
    private static IEnumerable<JsonElement> Rows()
    {
        var asm = Assembly.GetExecutingAssembly();
        using var stream = asm.GetManifestResourceStream(
            asm.GetManifestResourceNames().Single(n => n.EndsWith("show_snps_oracle.jsonl", StringComparison.Ordinal)))!;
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

    private static NucmerAlignment Aln(string r, string q, int lenR, int lenQ, int rs, int re, int qs, int qe, params int[] delta)
        => new(r, q, lenR, lenQ, rs, re, qs, qe, 0, 0, 0, delta);

    private static ShowSnpsOptions Opts(JsonElement o) => new()
    {
        SortByQuery = o.TryGetProperty("q", out var q) && q.GetBoolean(),
        OmitAmbiguous = o.TryGetProperty("C", out var c) && c.GetBoolean(),
        OmitIndels = o.TryGetProperty("I", out var i) && i.GetBoolean(),
        Context = o.TryGetProperty("x", out var x) ? x.GetInt32() : 0,
        ShowLength = o.TryGetProperty("l", out var l) && l.GetBoolean(),
        Tabular = o.TryGetProperty("T", out var t) && t.GetBoolean(),
        NoHeader = o.TryGetProperty("H", out var h) && h.GetBoolean(),
    };

    [Test]
    public void OracleCases_EqualPythonTranscription_AllFlagSets()
    {
        int cases = 0, texts = 0, records = 0, indels = 0;
        foreach (var c in Rows())
        {
            cases++;
            var refs = Records(c.GetProperty("ref"));
            var qrys = Records(c.GetProperty("qry"));
            var alns = c.GetProperty("alns").EnumerateArray().Select(a => Aln(
                a.GetProperty("ref").GetString()!, a.GetProperty("qry").GetString()!,
                refs.Single(r => r.Id == a.GetProperty("ref").GetString()).Sequence.Length,
                qrys.Single(q => q.Id == a.GetProperty("qry").GetString()).Sequence.Length,
                a.GetProperty("rs").GetInt32(), a.GetProperty("re").GetInt32(), a.GetProperty("qs").GetInt32(), a.GetProperty("qe").GetInt32(),
                a.GetProperty("delta").EnumerateArray().Select(d => d.GetInt32()).ToArray())).ToList();
            var optSets = c.GetProperty("opts").EnumerateArray().ToList();
            var expected = c.GetProperty("expected").EnumerateArray().ToList();
            for (int k = 0; k < optSets.Count; k++)
            {
                var o = Opts(optSets[k]);
                var snps = ShowSnps(alns, refs, qrys, o);
                string text = FormatShowSnps(snps, o, "ref.fa", "qry.fa");
                Assert.That(text, Is.EqualTo(expected[k].GetString()), $"case {c.GetProperty("name").GetString()} flag set {k}");
                texts++;
                if (k == 0) { records += snps.Count; indels += snps.Count(s => s.IsIndel); }
            }
        }
        Assert.That(cases, Is.GreaterThanOrEqualTo(150));
        Assert.That((texts, records > 1000, indels > 300), Is.EqualTo((cases * 6, true, true)));
    }

    [Test]
    public void Substitution_Record_PositionsBufferDistanceCoverage()
    {
        var snps = ShowSnps(new[] { Aln("r", "q", 12, 12, 1, 12, 1, 12) }, new[] { ("r", "AAAACCCCGGGG") }, new[] { ("q", "AAAACTCCGGGG") });
        var s = snps.Single();
        Assert.That((s.ReferencePosition, s.ReferenceBase, s.QueryBase, s.QueryPosition, s.Buffer, s.Distance, s.ConflictReference,
            s.ConflictQuery, s.FrameReference, s.FrameQuery, s.IsIndel), Is.EqualTo((6L, 'C', 'T', 6L, 6L, 6L, 0, 0, 1, 1, false)));
    }

    [Test]
    public void Deletion_And_Insertion_Records_FollowDeltaSign()
    {
        // positive delta d: d-1 aligned columns, then a reference base missing in the query ('.' in the query column)
        var del = ShowSnps(new[] { Aln("r", "q", 10, 9, 1, 10, 1, 9, 5) }, new[] { ("r", "ACGTACGTAC") }, new[] { ("q", "ACGTCGTAC") }).Single();
        Assert.That((del.ReferencePosition, del.ReferenceBase, del.QueryBase, del.QueryPosition, del.Buffer, del.IsDeletion),
            Is.EqualTo((5L, 'A', '.', 4L, 5L, true)));
        // negative delta: an extra query base ('.' in the reference column)
        var ins = ShowSnps(new[] { Aln("r", "q", 9, 10, 1, 9, 1, 10, -5) }, new[] { ("r", "ACGTCGTAC") }, new[] { ("q", "ACGTACGTAC") }).Single();
        Assert.That((ins.ReferencePosition, ins.ReferenceBase, ins.QueryBase, ins.QueryPosition, ins.IsInsertion),
            Is.EqualTo((4L, '.', 'A', 5L, true)));
    }

    [Test]
    public void IupacCompatible_And_NWildcard_AreNoSnp_ButIncompatibleIs()
    {
        // R = A/G, N wildcard, Y = C/T vs A (incompatible), lower-case equal to upper-case
        var snps = ShowSnps(new[] { Aln("r", "q", 8, 8, 1, 8, 1, 8) }, new[] { ("r", "ARNYacgt") }, new[] { ("q", "AGAAACGT") });
        Assert.That(snps.Select(s => (s.ReferencePosition, s.ReferenceBase, s.QueryBase)), Is.EqualTo(new[] { (4L, 'Y', 'A') }));
    }

    [Test]
    public void ReverseQuery_PositionsAreForwardCoordinates_FrameMinusOne()
    {
        // q = reverse complement of r with one mismatch at reference position 3 (G -> A in the query strand)
        string r = "ACGTTGCA";
        string q = "TGAAACGT";   // rc(ACGTTGCA) = TGCAACGT with its third base C -> A
        var s = ShowSnps(new[] { Aln("r", "q", 8, 8, 1, 8, 8, 1) }, new[] { ("r", r) }, new[] { ("q", q) }).Single();
        Assert.That((s.ReferencePosition, s.ReferenceBase, s.QueryBase, s.QueryPosition, s.FrameReference, s.FrameQuery),
            Is.EqualTo((6L, 'G', 'T', 3L, 1, -1)));
    }

    [Test]
    public void SecondAlignment_MakesConflictCounters_AndDashC_DropsThem()
    {
        string r = "AAAACCCCGGGGTTTT", q = "AAAACTCCGGGGTTTT";
        var alns = new[] { Aln("r", "q", 16, 16, 1, 16, 1, 16), Aln("r", "q", 16, 16, 4, 10, 4, 10) };
        var all = ShowSnps(alns, new[] { ("r", r) }, new[] { ("q", q) });
        Assert.That(all.Select(s => (s.ReferencePosition, s.ConflictReference, s.ConflictQuery)), Is.EqualTo(new[] { (6L, 1, 1), (6L, 1, 1) }));
        var unique = ShowSnps(alns, new[] { ("r", r) }, new[] { ("q", q) }, new ShowSnpsOptions { OmitAmbiguous = true });
        Assert.That(unique, Is.Empty);
    }

    [Test]
    public void Context_SurroundsRecords_AndMarksSequenceEnds()
    {
        var s = ShowSnps(new[] { Aln("r", "q", 6, 6, 1, 6, 1, 6) }, new[] { ("r", "ACGTAC") }, new[] { ("q", "ACCTAC") },
            new ShowSnpsOptions { Context = 3 }).Single();
        Assert.That((s.ContextReference, s.ContextQuery), Is.EqualTo(("-ACGTAC", "-ACCTAC")));
    }

    [Test]
    public void SortByQuery_ReordersRecords_AndBufferUsesQueryPositions()
    {
        string r = "ACGTACGTACGTACGT", q = "ACCTACGTACGAACGT";
        var byRef = ShowSnps(new[] { Aln("r", "q", 16, 16, 1, 16, 1, 16) }, new[] { ("r", r) }, new[] { ("q", q) });
        var byQry = ShowSnps(new[] { Aln("r", "q", 16, 16, 1, 16, 1, 16) }, new[] { ("r", r) }, new[] { ("q", q) }, new ShowSnpsOptions { SortByQuery = true });
        Assert.That(byRef.Select(s => (s.ReferencePosition, s.Buffer)), Is.EqualTo(byQry.Select(s => (s.ReferencePosition, s.Buffer))));
        Assert.That(byRef.Select(s => s.Buffer), Is.EqualTo(new long[] { 3, 8 }));
    }

    [Test]
    public void Invalid_Input_Throws()
    {
        var a = Aln("r", "q", 6, 6, 1, 6, 1, 6);
        Assert.Throws<ArgumentException>(() => ShowSnps(new[] { a }, new[] { ("r", "ACGTA") }, new[] { ("q", "ACGTAC") }));
        Assert.Throws<ArgumentException>(() => ShowSnps(new[] { a }, new[] { ("r", "ACGTAC") }, new[] { ("x", "ACGTAC") }));
        Assert.Throws<ArgumentOutOfRangeException>(() => ShowSnps(new[] { a }, new[] { ("r", "ACGTAC") }, new[] { ("q", "ACGTAC") },
            new ShowSnpsOptions { Context = -1 }));
        Assert.Throws<ArgumentNullException>(() => ShowSnps(null!, new[] { ("r", "A") }, new[] { ("q", "A") }));
    }
}
