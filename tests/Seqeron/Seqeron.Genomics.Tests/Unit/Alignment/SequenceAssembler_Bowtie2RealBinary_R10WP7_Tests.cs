// B10 R10-WP7 (F860-F869): the Bowtie 2 placement paths against the REAL bowtie2 2.5.2 binary (apt package bowtie2 2.5.2-1).
// Oracle: tools/review/oracles/B10/bowtie2_real_oracle.py (runs `bowtie2 --local|--end-to-end -f -x ref`, FASTA reads so every quality is 'I');
// frozen rows: bowtie2_real_oracle.jsonl (set A 13 local reads of 150-3000 bases = the F775 probe, set B 240 mixed reads on a reference with a 3-copy repeat,
// set C 192 reads with a 1-4 base gap at read offsets 0-15, set D 120 reads on a two-copy repeat). Each row carries the real POS/CIGAR/AS/XS/MAPQ/strand and
// `agrees`: whether AlignRead with the heuristic search equalled the real binary when the corpus was frozen.
// Rows with agrees = false are tie placements between equal-scoring repeat copies of the 1-mismatch hits (the read-seeded random source of the real
// binary is not reproduced for them, F862, open); they must still agree in alignment score, strand and the set of reported fields' types.

using System.Reflection;
using System.Text.Json;

namespace Seqeron.Genomics.Tests.Unit.Alignment;

[TestFixture]
public class SequenceAssembler_Bowtie2RealBinary_R10WP7_Tests
{
    private sealed record Row(string Set, string Mode, string Name, string Read, JsonElement Real, bool? Agrees);

    private static (Dictionary<string, string> Refs, List<Row> Rows) Load()
    {
        var asm = Assembly.GetExecutingAssembly();
        using var stream = asm.GetManifestResourceStream(asm.GetManifestResourceNames().Single(n => n.EndsWith("bowtie2_real_oracle.jsonl", StringComparison.Ordinal)))!;
        using var reader = new StreamReader(stream);
        var refs = new Dictionary<string, string>();
        var rows = new List<Row>();
        string? line;
        while ((line = reader.ReadLine()) is not null)
        {
            if (line.Length == 0) continue;
            using var doc = JsonDocument.Parse(line);
            var r = doc.RootElement;
            string set = r.GetProperty("set").GetString()!;
            if (!r.TryGetProperty("mode", out var mode))
            {
                refs[set] = r.GetProperty("ref").GetString()!;
                continue;
            }

            rows.Add(new Row(set, mode.GetString()!, r.GetProperty("name").GetString()!, r.GetProperty("read").GetString()!, r.GetProperty("real").Clone(),
                r.TryGetProperty("agrees", out var a) ? a.GetBoolean() : null));
        }

        return (refs, rows);
    }

    private static SequenceAssembler.ReadAlignment? Align(Dictionary<string, string> refs, Row row) =>
        SequenceAssembler.AlignRead(refs[row.Set], row.Read,
            (row.Mode == "local" ? SequenceAssembler.ReadPlacementOptions.Local : SequenceAssembler.ReadPlacementOptions.EndToEnd)
            with { Heuristic = new SequenceAssembler.Bowtie2SearchOptions() },
            true, null, 33, row.Name);

    private static bool Equal(SequenceAssembler.ReadAlignment? got, JsonElement real)
    {
        if (real.ValueKind == JsonValueKind.Null) return got is null;
        if (got is not { } g) return false;
        int? xs = real.GetProperty("xs").ValueKind == JsonValueKind.Null ? null : real.GetProperty("xs").GetInt32();
        return g.Position + 1 == real.GetProperty("pos").GetInt32() && g.Cigar == real.GetProperty("cigar").GetString()
            && g.Score == real.GetProperty("as").GetInt32() && g.SecondBestScore == xs && g.Mapq == real.GetProperty("mapq").GetInt32()
            && g.Reverse == real.GetProperty("rev").GetBoolean();
    }

    /// <summary>F775: the real binary truncates local alignments of 2000+ bases (CIGAR such as 822M475I1M702S, AS 136) and the heuristic search reproduces it.</summary>
    [Test]
    public void F775_Local_LongReads_MatchRealBinary_Truncation()
    {
        var (refs, rows) = Load();
        var setA = rows.Where(r => r.Set == "A").ToList();
        Assert.That(setA, Has.Count.EqualTo(26));
        foreach (var row in setA)
            Assert.That(Equal(Align(refs, row), row.Real), Is.True, $"{row.Mode} {row.Name}");

        var truncated = setA.Where(r => r.Mode == "local" && r.Read.Length >= 2000).ToList();
        Assert.That(truncated, Has.Count.EqualTo(8));
        foreach (var row in truncated)
        {
            int perfect = 2 * row.Read.Length;
            Assert.That(row.Real.GetProperty("as").GetInt32(), Is.LessThan(perfect / 10), $"real score of {row.Name}");
            Assert.That(row.Real.GetProperty("cigar").GetString(), Does.Contain("S"), row.Name);
        }
    }

    /// <summary>Reads of up to 1900 bases are not truncated by the real binary (full-length local alignment).</summary>
    [Test]
    public void Local_ShortReads_AreFullLength_InRealBinary()
    {
        var (refs, rows) = Load();
        foreach (var row in rows.Where(r => r.Set == "A" && r.Mode == "local" && r.Read.Length < 2000))
        {
            Assert.That(row.Real.GetProperty("cigar").GetString(), Does.Match(@"^\d+M$"), row.Name);
            Assert.That(Equal(Align(refs, row), row.Real), Is.True, row.Name);
        }
    }

    /// <summary>F860: gap runs are left-normalised in the reported CIGAR (set C: gaps at read offsets 0-15 around the --gbar 4 barrier), 384/384 rows equal the real binary.</summary>
    [Test]
    public void GapPlacement_NearReadEnds_MatchesRealBinary()
    {
        var (refs, rows) = Load();
        var setC = rows.Where(r => r.Set == "C").ToList();
        Assert.That(setC, Has.Count.EqualTo(384));
        int gapped = 0;
        foreach (var row in setC)
        {
            var got = Align(refs, row);
            Assert.That(Equal(got, row.Real), Is.True, $"{row.Mode} {row.Name}");
            if (row.Real.GetProperty("cigar").GetString()!.Any(c => c is 'I' or 'D')) gapped++;
        }

        Assert.That(gapped, Is.GreaterThan(250));
    }

    /// <summary>Every row that agreed with the real binary when the corpus was frozen still does (A, B and C: 880 rows, D: exact reads).</summary>
    [Test]
    public void AgreeingRows_StillEqualRealBinary()
    {
        var (refs, rows) = Load();
        int checkedRows = 0;
        foreach (var row in rows.Where(r => r.Agrees == true))
        {
            Assert.That(Equal(Align(refs, row), row.Real), Is.True, $"{row.Set} {row.Mode} {row.Name}");
            checkedRows++;
        }

        Assert.That(checkedRows, Is.EqualTo(rows.Count(r => r.Agrees == true)));
        Assert.That(checkedRows, Is.GreaterThanOrEqualTo(1000));
    }

    /// <summary>
    /// F862 (R10-WP18, fixed): the rows that differed from the real binary at freeze time (which of several equal-scoring repeat copies is reported) are now equal in every field.
    /// Cause: <c>SwDriver::prioritizeSATups</c> (seedmms = 0) drops a seed hit that lies inside the extended boundaries of an earlier-ranked hit of the same strand with at least
    /// its range size (<c>seedExRangeFw_/Rc_</c>), which changes how many elements are resolved and therefore the random stream; the port had no such skip.
    /// </summary>
    [Test]
    public void FormerlyOpenRows_NowEqualRealBinary()
    {
        var (refs, rows) = Load();
        var open = rows.Where(r => r.Agrees == false).ToList();
        Assert.That(open, Has.Count.InRange(1, 200));
        foreach (var row in open)
            Assert.That(Equal(Align(refs, row), row.Real), Is.True, $"{row.Set} {row.Mode} {row.Name}");
    }

    /// <summary>F862 (R10-WP18): every frozen row (sets A-D, end-to-end and local) equals the real bowtie2 2.5.2 output in position, CIGAR, AS, XS, MAPQ and strand.</summary>
    [Test]
    public void AllFrozenRows_EqualRealBinary()
    {
        var (refs, rows) = Load();
        Assert.That(rows, Has.Count.GreaterThanOrEqualTo(1100));
        foreach (var row in rows)
            Assert.That(Equal(Align(refs, row), row.Real), Is.True, $"{row.Set} {row.Mode} {row.Name}");
    }

    /// <summary>The exhaustive default places every read the real binary places with the real alignment score (exhaustive = upper bound of the heuristic search).</summary>
    [Test]
    public void ExhaustiveDefault_ScoreEqualsRealBinary_ForShortEndToEndGapReads()
    {
        var (refs, rows) = Load();
        int n = 0;
        foreach (var row in rows.Where(r => r.Set == "C" && r.Mode == "end-to-end"))
        {
            var got = SequenceAssembler.AlignRead(refs[row.Set], row.Read, SequenceAssembler.ReadPlacementOptions.EndToEnd, true);
            Assert.That(got, Is.Not.Null, row.Name);
            Assert.That(got!.Value.Score, Is.EqualTo(row.Real.GetProperty("as").GetInt32()), row.Name);
            Assert.That(got.Value.Cigar, Is.EqualTo(row.Real.GetProperty("cigar").GetString()), $"gap placement {row.Name}");
            n++;
        }

        Assert.That(n, Is.EqualTo(192));
    }
}
