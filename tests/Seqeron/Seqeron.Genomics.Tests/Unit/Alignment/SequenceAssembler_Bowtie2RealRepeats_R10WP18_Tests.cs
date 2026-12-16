// B10 R10-WP18 (F862): Bowtie 2 tie placement among repeat copies against the REAL bowtie2 2.5.2 (apt package bowtie2 2.5.2-1).
// Oracle: tools/review/oracles/B10/bowtie2_real_repeats_oracle.py (12-kb reference, four repeat families with 2, 3, 5 and 9 copies, 500 reads x end-to-end / local).
// Sources read as text (BenLangmead/bowtie2 v2.5.2): aligner_sw_driver.cpp (prioritizeSATups seedExRange skip), aln_sink.cpp (selectByScore), random_util.h.

using System.Reflection;
using System.Text.Json;

namespace Seqeron.Genomics.Tests.Unit.Alignment;

[TestFixture]
public class SequenceAssembler_Bowtie2RealRepeats_R10WP18_Tests
{
    private static (string Ref, List<(string Mode, string Name, string Read, JsonElement Real)> Rows) Load()
    {
        var asm = Assembly.GetExecutingAssembly();
        using var stream = asm.GetManifestResourceStream(asm.GetManifestResourceNames().Single(n => n.EndsWith("bowtie2_real_repeats_oracle.jsonl", StringComparison.Ordinal)))!;
        using var reader = new StreamReader(stream);
        string reference = "";
        var rows = new List<(string, string, string, JsonElement)>();
        string? line;
        while ((line = reader.ReadLine()) is not null)
        {
            if (line.Length == 0) continue;
            using var doc = JsonDocument.Parse(line);
            var r = doc.RootElement;
            if (!r.TryGetProperty("mode", out var mode)) { reference = r.GetProperty("ref").GetString()!; continue; }
            rows.Add((mode.GetString()!, r.GetProperty("name").GetString()!, r.GetProperty("read").GetString()!, r.GetProperty("real").Clone()));
        }

        return (reference, rows);
    }

    private static bool Equal(SequenceAssembler.ReadAlignment? got, JsonElement real)
    {
        if (real.ValueKind == JsonValueKind.Null) return got is null;
        if (got is not { } g) return false;
        int? xs = real.GetProperty("xs").ValueKind == JsonValueKind.Null ? null : real.GetProperty("xs").GetInt32();
        return g.Position + 1 == real.GetProperty("pos").GetInt32() && g.Cigar == real.GetProperty("cigar").GetString()
            && g.Score == real.GetProperty("as").GetInt32() && g.SecondBestScore == xs && g.Mapq == real.GetProperty("mapq").GetInt32()
            && g.Reverse == real.GetProperty("rev").GetBoolean();
    }

    /// <summary>All 1000 rows (500 reads x end-to-end / local) of the repeat-family corpus equal the real binary: position (the tie placement), CIGAR, AS, XS, MAPQ, strand.</summary>
    [Test]
    public void RepeatFamilyReads_EqualRealBinary_AllRows()
    {
        var (reference, rows) = Load();
        Assert.That(rows, Has.Count.EqualTo(1000));
        var wrong = new List<string>();
        foreach (var (mode, name, read, real) in rows)
        {
            var got = SequenceAssembler.AlignRead(reference, read,
                (mode == "local" ? SequenceAssembler.ReadPlacementOptions.Local : SequenceAssembler.ReadPlacementOptions.EndToEnd)
                with { Heuristic = new SequenceAssembler.Bowtie2SearchOptions() }, true, null, 33, name);
            if (!Equal(got, real)) wrong.Add($"{mode} {name}");
        }

        Assert.That(wrong, Is.Empty, string.Join("; ", wrong.Take(20)));
    }

    /// <summary>The corpus really exercises ties: many reads have an equal-scoring second copy (XS = AS) in the real output.</summary>
    [Test]
    public void Corpus_ContainsManyEqualScoreRepeatHits()
    {
        var (_, rows) = Load();
        int ties = rows.Count(r => r.Real.ValueKind != JsonValueKind.Null && r.Real.GetProperty("xs").ValueKind != JsonValueKind.Null
            && r.Real.GetProperty("xs").GetInt32() == r.Real.GetProperty("as").GetInt32());
        Assert.That(ties, Is.GreaterThan(50));
    }
}
