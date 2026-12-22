// B10 R19b (F1356-F1359, F1600-F1619): Bowtie 2 multi-alignment reporting (-k <int> / -a), seed mismatches (-N 1), --dpad, --gbar and the --no-exact-upfront / --no-1mm-upfront flags
// against the REAL bowtie2 2.5.2 binary (apt package bowtie2 2.5.2-1, -p 1, --reorder, --show-rand-seed).
// Oracle: tools/review/oracles/B10/bowtie2_real_r19b_oracle.py (frozen rows: bowtie2_real_r19b_oracle.jsonl.gz; each "mk" row carries the option list, the read, its FASTQ quality and EVERY real
// SAM record of the read: FLAG, POS, MAPQ, CIGAR, AS, XS, XN, XM, XO, XG, NM, MD, ZS, YT). Records are compared field by field and in order.

using System.Text.Json;

namespace Seqeron.Genomics.Tests.Unit.Alignment;

[TestFixture]
public class SequenceAssembler_Bowtie2RealR19b_Tests
{
    private static readonly System.Globalization.CultureInfo Inv = System.Globalization.CultureInfo.InvariantCulture;

    /// <summary>Maps a bowtie2 option list onto the C# options: the R19b options here, everything else through the round-2 parser.</summary>
    private static SequenceAssembler_Bowtie2RealRound2_R16WP4_Tests.Parsed ParseArgs(IReadOnlyList<string> args)
    {
        int? k = null; bool all = false; int n = 0; int? dpad = null; bool noExact = false, no1mm = false;
        var rest = new List<string>();
        int i = 0;
        while (i < args.Count)
        {
            switch (args[i])
            {
                case "-k": k = int.Parse(args[i + 1], Inv); i++; break;
                case "-a": all = true; break;
                case "-N": n = int.Parse(args[i + 1], Inv); i++; break;
                case "--dpad": dpad = int.Parse(args[i + 1], Inv); i++; break;
                case "--no-exact-upfront": noExact = true; break;
                case "--no-1mm-upfront": no1mm = true; break;
                default: rest.Add(args[i]); break;
            }

            i++;
        }

        var p = SequenceAssembler_Bowtie2RealRound2_R16WP4_Tests.ParseArgs(rest);
        var h = p.Options.Heuristic! with
        {
            ReportLimit = all ? null : k, ReportAll = all, SeedMismatches = n, MaxHalf = dpad ?? p.Options.Heuristic!.MaxHalf, ExactUpFront = !noExact, OneMismatchUpFront = !no1mm,
        };
        return p with { Options = p.Options with { Heuristic = h } };
    }

    private static (Dictionary<string, string> Refs, List<JsonElement> Rows) Load()
    {
        var refs = new Dictionary<string, string>();
        var rows = new List<JsonElement>();
        foreach (var r in OracleData.ReadRows("bowtie2_real_r19b_oracle.jsonl"))
        {
            if (r.GetProperty("kind").GetString() == "ref") refs[r.GetProperty("set").GetString()!] = r.GetProperty("ref").GetString()!;
            else rows.Add(r);
        }

        return (refs, rows);
    }

    private static int? Opt(JsonElement e, string name) => e.GetProperty(name).ValueKind == JsonValueKind.Null ? null : e.GetProperty(name).GetInt32();

    private static string Fmt(IReadOnlyList<SequenceAssembler.ReportedAlignment> got) =>
        got.Count == 0 ? "unaligned" : string.Join(" | ", got.Select(g => $"{g.SamFlag} {g.Position + 1} Q{g.Mapq} {g.Cigar} {g.OptionalFields(true)}"));

    private static string FmtReal(JsonElement recs)
    {
        if (recs.GetArrayLength() == 0) return "unaligned";
        return string.Join(" | ", recs.EnumerateArray().Select(r =>
            $"{r.GetProperty("flag")} {r.GetProperty("pos")} Q{r.GetProperty("mapq")} {r.GetProperty("cigar").GetString()} AS{r.GetProperty("as")} XS{Opt(r, "xs")} XM{r.GetProperty("xm")} XO{r.GetProperty("xo")} XG{r.GetProperty("xg")} NM{r.GetProperty("nm")} MD{r.GetProperty("md").GetString()} ZS{r.GetProperty("zs")}"));
    }

    private static bool Equal(IReadOnlyList<SequenceAssembler.ReportedAlignment> got, JsonElement recs)
    {
        if (got.Count != recs.GetArrayLength()) return false;
        int i = 0;
        foreach (var r in recs.EnumerateArray())
        {
            var g = got[i++];
            if (g.SamFlag != r.GetProperty("flag").GetInt32() || g.Position + 1 != r.GetProperty("pos").GetInt32() || g.Mapq != r.GetProperty("mapq").GetInt32()
                || g.Cigar != r.GetProperty("cigar").GetString() || g.Score != r.GetProperty("as").GetInt32() || g.SecondBestScore != Opt(r, "xs")
                || g.Mismatches != r.GetProperty("xm").GetInt32() || g.GapOpens != r.GetProperty("xo").GetInt32() || g.GapExtensions != r.GetProperty("xg").GetInt32()
                || g.EditDistance != r.GetProperty("nm").GetInt32() || g.MdZ != r.GetProperty("md").GetString() || (long)g.ReadSeed != r.GetProperty("zs").GetInt64()
                || r.GetProperty("yt").GetString() != "UU")
                return false;
        }

        return true;
    }

    private static (int Rows, int Diffs, List<string> First) Run(string feature, Func<IReadOnlyList<string>, bool>? argFilter = null)
    {
        var (refs, rows) = Load();
        int n = 0, diffs = 0;
        var first = new List<string>();
        foreach (var row in rows)
        {
            if (row.GetProperty("feature").GetString() != feature) continue;
            var args = row.GetProperty("args").EnumerateArray().Select(a => a.GetString()!).ToList();
            if (argFilter is not null && !argFilter(args)) continue;
            n++;
            var p = ParseArgs(args);
            string read = row.GetProperty("read").GetString()!, qual = row.GetProperty("qual").GetString()!, name = row.GetProperty("name").GetString()!;
            var got = SequenceAssembler.AlignReadMulti(refs[row.GetProperty("set").GetString()!], read, p.Options, !p.NoRc, qual, 33, name);
            if (!Equal(got, row.GetProperty("recs")))
            {
                diffs++;
                if (first.Count < 12) first.Add($"[{string.Join(' ', args)}] {name} {read}\n   got  {Fmt(got)}\n   real {FmtReal(row.GetProperty("recs"))}");
            }
        }

        return (n, diffs, first);
    }

    private static void Check(string feature, Func<IReadOnlyList<string>, bool>? filter = null, int minRows = 100)
    {
        var (n, diffs, first) = Run(feature, filter);
        Assert.That(n, Is.GreaterThanOrEqualTo(minRows), "corpus rows of the feature");
        Assert.That(diffs, Is.EqualTo(0), $"{diffs}/{n} rows differ from the real bowtie2 2.5.2\n" + string.Join("\n", first));
    }

    [Test]
    public void KReporting_EndToEnd_EqualsRealBinary() => Check("k", a => !a.Contains("--local") && !a.Contains("-N"));

    [Test]
    public void KReporting_Local_EqualsRealBinary() => Check("k", a => a.Contains("--local") && !a.Contains("-N"));

    [Test]
    public void KReporting_WithSeedMismatch_EqualsRealBinary() => Check("k", a => a.Contains("-N"));

    [Test]
    public void SeedMismatch1_EndToEnd_EqualsRealBinary() => Check("n1", a => !a.Contains("--local"));

    [Test]
    public void SeedMismatch1_Local_EqualsRealBinary() => Check("n1", a => a.Contains("--local"));

    [Test]
    public void Dpad_EqualsRealBinary() => Check("dpad");

    [Test]
    public void GapBarrier_EqualsRealBinary() => Check("gbar");

    [Test]
    public void UpFrontFlags_EqualRealBinary() => Check("upfront");

    [Test]
    public void BaseOptions_FullRecord_EqualRealBinary() => Check("base");

    private static bool EqualMate(SequenceAssembler.MateAlignment? got, JsonElement real)
    {
        if (real.ValueKind == JsonValueKind.Null) return got is null;
        if (got is not { } g) return false;
        return g.Position + 1 == real.GetProperty("pos").GetInt32() && g.Cigar == real.GetProperty("cigar").GetString() && g.Score == real.GetProperty("as").GetInt32()
            && g.XsScore == Opt(real, "xs") && g.Mapq == real.GetProperty("mapq").GetInt32() && g.Reverse == real.GetProperty("rev").GetBoolean()
            && g.SamFlag == real.GetProperty("flag").GetInt32() && g.TemplateLength == real.GetProperty("tlen").GetInt32();
    }

    /// <summary>Read pairs through the shared seed search: -N 1, --no-exact-upfront, --no-1mm-upfront, --dpad, --gbar (8 option sets x 96 pairs): both mates' FLAG/POS/CIGAR/AS/XS/MAPQ/TLEN equal the real binary.</summary>
    [Test]
    public void PairedEnd_SeedMismatchAndUpFrontFlags_EqualRealBinary()
    {
        var (refs, rows) = Load();
        int n = 0;
        var bad = new List<string>();
        foreach (var row in rows.Where(r => r.GetProperty("feature").GetString() == "pe"))
        {
            n++;
            var args = row.GetProperty("args").EnumerateArray().Select(a => a.GetString()!).ToList();
            var p = ParseArgs(args);
            var got = SequenceAssembler.AlignReadPair(refs["P"], row.GetProperty("read1").GetString()!, row.GetProperty("read2").GetString()!, p.Options, p.Policy,
                row.GetProperty("name").GetString()!, row.GetProperty("name").GetString()!, row.GetProperty("qual1").GetString(), row.GetProperty("qual2").GetString());
            bool ok = got is null
                ? row.GetProperty("mate1").ValueKind == JsonValueKind.Null && row.GetProperty("mate2").ValueKind == JsonValueKind.Null
                : EqualMate(got.Mate1, row.GetProperty("mate1")) && EqualMate(got.Mate2, row.GetProperty("mate2"));
            if (!ok) bad.Add($"[{string.Join(' ', args)}] {row.GetProperty("name").GetString()}");
        }

        Assert.That(n, Is.GreaterThanOrEqualTo(700));
        Assert.That(bad, Is.Empty, $"{bad.Count}/{n} pairs differ: " + string.Join("; ", bad.Take(15)));
    }

    [Test]
    public void ReportLimit_RejectsInvalidValues()
    {
        var o = SequenceAssembler.ReadPlacementOptions.EndToEnd with { Heuristic = new SequenceAssembler.Bowtie2SearchOptions { ReportLimit = 0 } };
        Assert.Throws<ArgumentException>(() => SequenceAssembler.AlignReadMulti("ACGTACGTACGTACGTAAAACCCCGGGGTTTT", "ACGTACGTACGTAC", o));
        o = SequenceAssembler.ReadPlacementOptions.EndToEnd with { Heuristic = new SequenceAssembler.Bowtie2SearchOptions { SeedMismatches = 2 } };
        Assert.Throws<ArgumentException>(() => SequenceAssembler.AlignReadMulti("ACGTACGTACGTACGTAAAACCCCGGGGTTTT", "ACGTACGTACGTAC", o));
        // R21b (F1520): the heuristic is the default placement, so the plain options are accepted; the explicit exhaustive model has no -k/-a model.
        Assert.Throws<ArgumentException>(() => SequenceAssembler.AlignReadMulti("ACGT", "ACGT", SequenceAssembler.ReadPlacementOptions.Exhaustive));
        Assert.DoesNotThrow(() => SequenceAssembler.AlignReadMulti("ACGTACGTACGTACGTAAAACCCCGGGGTTTT", "ACGTACGTACGTAC", SequenceAssembler.ReadPlacementOptions.EndToEnd));
    }

    [Test]
    public void ReportLimit_PairedReads_AreRejected()
    {
        var o = SequenceAssembler.ReadPlacementOptions.EndToEnd with { Heuristic = new SequenceAssembler.Bowtie2SearchOptions { ReportLimit = 3 } };
        Assert.Throws<ArgumentException>(() => SequenceAssembler.AlignReadPair("ACGTACGTACGTACGTAAAACCCCGGGGTTTTACGT", "ACGTACGTACGTAC", "AAAACCCCGGGGTT", o));
    }
}
