// B10 R16-WP4 (F1350-F1359): Bowtie 2 placement against the REAL bowtie2 2.5.2 binary (apt package bowtie2 2.5.2-1), round 2: FASTQ reads with real quality strings,
// the option matrix (--mp/--ignore-quals/--np/--n-ceil/--rdg/--rfg/--gbar/--score-min/--ma/-L/-i/-D/-R/--trim5/--trim3/--phred64), the eight presets and paired-end runs
// (-I/-X, --fr/--rf/--ff, --no-mixed, --no-discordant, --dovetail, --no-contain, --no-overlap, --local).
// Oracle: tools/review/oracles/B10/bowtie2_real_round2_oracle.py (frozen rows: bowtie2_real_round2_oracle.jsonl.gz; "se" rows carry the option list, read, FASTQ quality and the
// real POS/CIGAR/AS/XS/MAPQ/strand; "pe" rows carry both mates' real FLAG/POS/CIGAR/AS/XS/MAPQ/TLEN and the YT:Z pair type).

using System.Text.Json;

namespace Seqeron.Genomics.Tests.Unit.Alignment;

[TestFixture]
public class SequenceAssembler_Bowtie2RealRound2_R16WP4_Tests
{
    internal sealed record Parsed(SequenceAssembler.ReadPlacementOptions Options, SequenceAssembler.Bowtie2PairedEndPolicy Policy, int Trim5, int Trim3, bool Phred64, bool NoRc);

    private static readonly System.Globalization.CultureInfo Inv = System.Globalization.CultureInfo.InvariantCulture;

    /// <summary>Maps a bowtie2 command-line option list onto the C# options (only the options of the round-2 matrix).</summary>
    internal static Parsed ParseArgs(IReadOnlyList<string> args)
    {
        bool local = args.Contains("--local");
        string? preset = null;
        foreach (string a in args)
            if (a is "--very-fast" or "--fast" or "--sensitive" or "--very-sensitive" or "--very-fast-local" or "--fast-local" or "--sensitive-local" or "--very-sensitive-local")
                preset = a;
        if (preset is not null && preset.EndsWith("-local", StringComparison.Ordinal)) local = true;
        var search = SequenceAssembler.Bowtie2SearchOptions.Preset(preset ?? "sensitive", local);
        var o = (local ? SequenceAssembler.ReadPlacementOptions.Local : SequenceAssembler.ReadPlacementOptions.EndToEnd) with { Heuristic = search };
        var pe = new SequenceAssembler.Bowtie2PairedEndPolicy();
        int trim5 = 0, trim3 = 0;
        bool p64 = false, noRc = false;
        int i = 0;
        string Next() => args[++i];
        for (; i < args.Count; i++)
        {
            string a = args[i];
            switch (a)
            {
                case "--local": case "--very-fast": case "--fast": case "--sensitive": case "--very-sensitive": case "--very-fast-local": case "--fast-local":
                case "--sensitive-local": case "--very-sensitive-local":
                    break;
                case "--ignore-quals": o = o with { IgnoreQualities = true }; break;
                case "--phred64": p64 = true; break;
                case "--norc": noRc = true; break;
                case "--nofw": o = o with { Heuristic = o.Heuristic! with { NoForward = true } }; break;
                case "--seed": o = o with { Heuristic = o.Heuristic! with { GlobalSeed = uint.Parse(Next(), Inv) } }; break;
                case "--mp":
                {
                    var t = Next().Split(',');
                    o = o with { MaxMismatchPenalty = int.Parse(t[0], Inv), MinMismatchPenalty = t.Length > 1 ? int.Parse(t[1], Inv) : Math.Min(o.MinMismatchPenalty, int.Parse(t[0], Inv)) };
                    break;
                }
                case "--np": o = o with { NPenalty = int.Parse(Next(), Inv) }; break;
                case "--rdg": { var t = Next().Split(','); o = o with { ReadGapOpen = int.Parse(t[0], Inv), ReadGapExtend = t.Length > 1 ? int.Parse(t[1], Inv) : o.ReadGapExtend }; break; }
                case "--rfg": { var t = Next().Split(','); o = o with { RefGapOpen = int.Parse(t[0], Inv), RefGapExtend = t.Length > 1 ? int.Parse(t[1], Inv) : o.RefGapExtend }; break; }
                case "--gbar": o = o with { GapBarrier = int.Parse(Next(), Inv) }; break;
                case "--ma": o = o with { MatchBonus = int.Parse(Next(), Inv) }; break;
                case "--score-min": o = o with { ScoreMin = SequenceAssembler.BowtieFunction.Parse(Next()) }; break;
                case "--n-ceil": o = o with { NCeil = SequenceAssembler.BowtieFunction.ParseNCeil(Next()) }; break;
                case "-L": o = o with { Heuristic = o.Heuristic! with { SeedLength = int.Parse(Next(), Inv) } }; break;
                case "-i": o = o with { Heuristic = o.Heuristic! with { IntervalFunction = SequenceAssembler.Bowtie2SearchOptions.ParseInterval(Next(), local) } }; break;
                case "-D": o = o with { Heuristic = o.Heuristic! with { FailStreak = int.Parse(Next(), Inv) } }; break;
                case "-R": o = o with { Heuristic = o.Heuristic! with { Rounds = int.Parse(Next(), Inv) } }; break;
                case "--trim5": trim5 = int.Parse(Next(), Inv); break;
                case "--trim3": trim3 = int.Parse(Next(), Inv); break;
                case "-I": pe = pe with { MinFragment = int.Parse(Next(), Inv) }; break;
                case "-X": pe = pe with { MaxFragment = int.Parse(Next(), Inv) }; break;
                case "--ff": pe = pe with { Orientation = SequenceAssembler.PairOrientation.ForwardForward }; break;
                case "--rf": pe = pe with { Orientation = SequenceAssembler.PairOrientation.ReverseForward }; break;
                case "--fr": pe = pe with { Orientation = SequenceAssembler.PairOrientation.ForwardReverse }; break;
                case "--no-mixed": pe = pe with { Mixed = false }; break;
                case "--no-discordant": pe = pe with { Discordant = false }; break;
                case "--dovetail": pe = pe with { Dovetail = true }; break;
                case "--no-contain": pe = pe with { Contain = false }; break;
                case "--no-overlap": pe = pe with { Overlap = false }; break;
                default: throw new ArgumentException($"unmapped bowtie2 option {a}");
            }
        }

        return new Parsed(o, pe, trim5, trim3, p64, noRc);
    }

    private static (Dictionary<string, string> Refs, List<JsonElement> Se, List<JsonElement> Pe) Load()
    {
        var refs = new Dictionary<string, string>();
        var se = new List<JsonElement>();
        var pe = new List<JsonElement>();
        foreach (var r in OracleData.ReadRows("bowtie2_real_round2_oracle.jsonl"))
        {
            switch (r.GetProperty("kind").GetString())
            {
                case "ref": refs[r.GetProperty("set").GetString()!] = r.GetProperty("ref").GetString()!; break;
                case "se": se.Add(r); break;
                case "pe": pe.Add(r); break;
            }
        }

        return (refs, se, pe);
    }

    private static List<string> Args(JsonElement row) => row.GetProperty("args").EnumerateArray().Select(a => a.GetString()!).ToList();

    private static string Describe(IReadOnlyList<string> args) => string.Join(' ', args);

    internal static SequenceAssembler.ReadAlignment? AlignSe(string reference, JsonElement row, Parsed p)
    {
        string read = row.GetProperty("read").GetString()!, qual = row.GetProperty("qual").GetString()!;
        int cut5 = Math.Min(p.Trim5, read.Length), cut3 = Math.Min(p.Trim3, read.Length - cut5);
        read = read.Substring(cut5, read.Length - cut5 - cut3);
        qual = qual.Substring(cut5, qual.Length - cut5 - cut3);
        if (read.Length == 0) return null;
        if (p.Phred64) qual = new string(qual.Select(c => (char)(c + 31)).ToArray());
        return SequenceAssembler.AlignRead(reference, read, p.Options, !p.NoRc, qual, p.Phred64 ? 64 : 33, row.GetProperty("name").GetString());
    }

    private static int? Opt(JsonElement e, string name) => e.GetProperty(name).ValueKind == JsonValueKind.Null ? null : e.GetProperty(name).GetInt32();

    internal static bool EqualSe(SequenceAssembler.ReadAlignment? got, JsonElement real)
    {
        if (real.ValueKind == JsonValueKind.Null) return got is null;
        if (got is not { } g) return false;
        return g.Position + 1 == real.GetProperty("pos").GetInt32() && g.Cigar == real.GetProperty("cigar").GetString() && g.Score == real.GetProperty("as").GetInt32()
            && g.SecondBestScore == Opt(real, "xs") && g.Mapq == real.GetProperty("mapq").GetInt32() && g.Reverse == real.GetProperty("rev").GetBoolean();
    }

    internal static string Fmt(SequenceAssembler.ReadAlignment? g) => g is { } a ? $"{a.Position + 1} {a.Cigar} AS{a.Score} XS{a.SecondBestScore} Q{a.Mapq} {(a.Reverse ? '-' : '+')}" : "unaligned";

    internal static string FmtReal(JsonElement r) => r.ValueKind == JsonValueKind.Null ? "unaligned"
        : $"{r.GetProperty("pos")} {r.GetProperty("cigar").GetString()} AS{r.GetProperty("as")} XS{Opt(r, "xs")} Q{r.GetProperty("mapq")} {(r.GetProperty("rev").GetBoolean() ? '-' : '+')}";

    private static bool EqualMate(SequenceAssembler.MateAlignment? got, JsonElement real)
    {
        if (real.ValueKind == JsonValueKind.Null) return got is null;
        if (got is not { } g) return false;
        return g.Position + 1 == real.GetProperty("pos").GetInt32() && g.Cigar == real.GetProperty("cigar").GetString() && g.Score == real.GetProperty("as").GetInt32()
            && g.XsScore == Opt(real, "xs") && g.Mapq == real.GetProperty("mapq").GetInt32() && g.Reverse == real.GetProperty("rev").GetBoolean()
            && g.SamFlag == real.GetProperty("flag").GetInt32() && g.TemplateLength == real.GetProperty("tlen").GetInt32();
    }

    private static string FmtMate(SequenceAssembler.MateAlignment? g) => g is { } a ? $"f{a.SamFlag} {a.Position + 1} {a.Cigar} AS{a.Score} XS{a.XsScore} Q{a.Mapq} T{a.TemplateLength}" : "unaligned";

    private static string FmtRealMate(JsonElement r) => r.ValueKind == JsonValueKind.Null ? "unaligned"
        : $"f{r.GetProperty("flag")} {r.GetProperty("pos")} {r.GetProperty("cigar").GetString()} AS{r.GetProperty("as")} XS{Opt(r, "xs")} Q{r.GetProperty("mapq")} T{r.GetProperty("tlen")}";

    private static SequenceAssembler.PairAlignment? AlignPe(string reference, JsonElement row, Parsed p) =>
        SequenceAssembler.AlignReadPair(reference, row.GetProperty("read1").GetString()!, row.GetProperty("read2").GetString()!, p.Options, p.Policy,
            row.GetProperty("name").GetString()!, row.GetProperty("name").GetString()!, row.GetProperty("qual1").GetString(), row.GetProperty("qual2").GetString());

    /// <summary>Single-end FASTQ rows: every field equal; mismatching rows are listed per option set (BT2_R2_REPORT=path writes the list while a defect is being investigated).</summary>
    [Test]
    public void SingleEnd_AllOptionSets_EqualRealBinary()
    {
        var (refs, se, _) = Load();
        var bad = new List<string>();
        foreach (var row in se)
        {
            var args = Args(row);
            var got = AlignSe(refs[row.GetProperty("set").GetString()!], row, ParseArgs(args));
            if (!EqualSe(got, row.GetProperty("real")))
                bad.Add($"{Describe(args)} | {row.GetProperty("set").GetString()} {row.GetProperty("name").GetString()} | got {Fmt(got)} | real {FmtReal(row.GetProperty("real"))}");
        }

        string? report = Environment.GetEnvironmentVariable("BT2_R2_REPORT");
        if (report is not null) File.WriteAllLines(report + ".se", bad);
        Assert.That(se, Has.Count.GreaterThan(4000));
        Assert.That(bad, Is.Empty, string.Join('\n', bad.Take(20)));
    }

    /// <summary>Paired-end rows (22 option sets): kind, both mates' FLAG/POS/CIGAR/AS/XS/MAPQ/TLEN equal the real binary.</summary>
    [Test]
    public void PairedEnd_AllOptionSets_EqualRealBinary()
    {
        var (refs, _, pe) = Load();
        var bad = new List<string>();
        foreach (var row in pe)
        {
            var args = Args(row);
            var got = AlignPe(refs[row.GetProperty("set").GetString()!], row, ParseArgs(args));
            bool ok = got is null
                ? row.GetProperty("mate1").ValueKind == JsonValueKind.Null && row.GetProperty("mate2").ValueKind == JsonValueKind.Null
                : EqualMate(got.Mate1, row.GetProperty("mate1")) && EqualMate(got.Mate2, row.GetProperty("mate2"));
            if (!ok)
                bad.Add($"{Describe(args)} | {row.GetProperty("name").GetString()} t{row.GetProperty("type")} yt={row.GetProperty("yt").GetString()} | got {got?.Kind} {FmtMate(got?.Mate1)} // {FmtMate(got?.Mate2)} | real {FmtRealMate(row.GetProperty("mate1"))} // {FmtRealMate(row.GetProperty("mate2"))}");
        }

        string? report = Environment.GetEnvironmentVariable("BT2_R2_REPORT");
        if (report is not null) File.WriteAllLines(report + ".pe", bad);
        Assert.That(pe, Has.Count.GreaterThan(2000));
        Assert.That(bad, Is.Empty, string.Join('\n', bad.Take(20)));
    }

    /// <summary>The frozen corpus really covers the option matrix: 52 single-end option sets (FASTQ qualities, presets, N handling, trims) and 22 paired option sets.</summary>
    [Test]
    public void Corpus_CoversTheOptionMatrix()
    {
        var (_, se, pe) = Load();
        var seSets = se.Select(r => Describe(Args(r))).Distinct().ToList();
        var peSets = pe.Select(r => Describe(Args(r))).Distinct().ToList();
        Assert.That(seSets, Has.Count.EqualTo(52));
        Assert.That(peSets, Has.Count.EqualTo(22));
        foreach (string needed in new[] { "--very-fast", "--fast", "--sensitive", "--very-sensitive", "--very-fast-local", "--fast-local", "--sensitive-local", "--very-sensitive-local",
                     "--ignore-quals", "--mp 4,2", "--np 3", "--n-ceil C,1", "-i C,6", "-i G,5,2", "--trim5 4", "--phred64", "--nofw", "--norc", "--seed 7" })
            Assert.That(seSets, Does.Contain(needed), needed);
        Assert.That(se.Count(r => r.GetProperty("real").ValueKind != JsonValueKind.Null), Is.GreaterThan(2500));
        Assert.That(se.Count(r => r.GetProperty("qual").GetString()!.Any(c => c != 'I')), Is.GreaterThan(3000), "reads carry real (non-I) quality strings");
        foreach (string kind in new[] { "CP", "DP", "UP" })
            Assert.That(pe.Count(r => r.GetProperty("yt").GetString() == kind), Is.GreaterThan(100), kind);
    }

    /// <summary>F1350: real <c>--n-ceil C,1</c> is the linear function 0 + 1*length (type L always prepended), so reads with two N columns that a constant ceiling of 1 would reject align (8 rows of the corpus).</summary>
    [Test]
    public void F1350_NCeil_C1_IsLinearInTheRealBinary()
    {
        var (refs, se, _) = Load();
        var rows = se.Where(r => Describe(Args(r)) == "--n-ceil C,1" && r.GetProperty("read").GetString()!.Count(c => c == 'N') >= 2 && r.GetProperty("real").ValueKind != JsonValueKind.Null).ToList();
        Assert.That(rows, Has.Count.GreaterThanOrEqualTo(8));
        foreach (var row in rows)
            Assert.That(EqualSe(AlignSe(refs[row.GetProperty("set").GetString()!], row, ParseArgs(Args(row))), row.GetProperty("real")), Is.True, row.GetProperty("name").GetString());
        Assert.That(SequenceAssembler.BowtieFunction.ParseNCeil("C,1").NCeilValue(50), Is.EqualTo(50));
    }

    /// <summary>F1353: <c>done[mate] = true; break;</c> - a first mate without seed hit gives the second mate no seeds in the round; with the default -R 2 (one round for a pair) mate 2 stays unaligned, -R 4 (two rounds) reaches it. 9 pairs of the corpus.</summary>
    [Test]
    public void F1353_MateWithoutSeedHits_EndsTheRoundForTheOtherMate()
    {
        var (refs, _, pe) = Load();
        var defaults = pe.Where(r => Describe(Args(r)) == "" && new[] { "P2", "P3", "P8", "P31", "P38", "P59", "P70", "P80", "P83" }.Contains(r.GetProperty("name").GetString())).ToList();
        Assert.That(defaults, Has.Count.EqualTo(9));
        foreach (var row in defaults)
        {
            Assert.That(row.GetProperty("mate1").ValueKind, Is.EqualTo(JsonValueKind.Null), row.GetProperty("name").GetString());
            Assert.That(row.GetProperty("mate2").ValueKind, Is.EqualTo(JsonValueKind.Null), row.GetProperty("name").GetString());
            var got = AlignPe(refs["P"], row, ParseArgs([]));
            Assert.That(got, Is.Null, row.GetProperty("name").GetString());
        }

        // the same pair with -R 4: the second round (offset interval/2) is reached and the pair aligns (verified with the real binary: P80 -> 42M3D15M / 75M, flags 99 / 147)
        var p80 = defaults.Single(r => r.GetProperty("name").GetString() == "P80");
        var more = AlignPe(refs["P"], p80, new Parsed(ParseArgs([]).Options with { Heuristic = ParseArgs([]).Options.Heuristic! with { Rounds = 4 } }, new SequenceAssembler.Bowtie2PairedEndPolicy(), 0, 0, false, false));
        Assert.That(more, Is.Not.Null);
        Assert.That(more!.Kind, Is.EqualTo(SequenceAssembler.PairAlignmentKind.Concordant));
        Assert.That((more.Mate1!.Value.SamFlag, more.Mate2!.Value.SamFlag, more.Mate1.Value.Cigar, more.Mate2.Value.Cigar), Is.EqualTo((99, 147, "42M3D15M", "75M")));
    }

    /// <summary>F1351 / F1352: a pair reported as two unpaired alignments (YT:Z:UP) carries the mate-reverse bit 0x20 from the other mate and no XS:i (the MAPQ still uses the unpaired second best).</summary>
    [Test]
    public void F1351_F1352_UnpairedMatesOfAPair_HaveMateStrandFlagAndNoXs()
    {
        var (refs, _, pe) = Load();
        int bothAligned = 0;
        foreach (var row in pe.Where(r => r.GetProperty("yt").GetString() == "UP" && r.GetProperty("mate1").ValueKind != JsonValueKind.Null && r.GetProperty("mate2").ValueKind != JsonValueKind.Null))
        {
            var got = AlignPe(refs["P"], row, ParseArgs(Args(row)));
            Assert.That(got, Is.Not.Null);
            Assert.That(got!.Kind, Is.EqualTo(SequenceAssembler.PairAlignmentKind.Unpaired));
            Assert.That(got.Mate1!.Value.SamFlag & 0x20, Is.EqualTo(got.Mate2!.Value.Reverse ? 0x20 : 0));
            Assert.That(got.Mate2.Value.SamFlag & 0x20, Is.EqualTo(got.Mate1.Value.Reverse ? 0x20 : 0));
            Assert.That(got.Mate1.Value.XsScore, Is.Null);
            Assert.That(got.Mate2.Value.XsScore, Is.Null);
            bothAligned++;
        }

        Assert.That(bothAligned, Is.GreaterThan(60));
    }

    [TestCase("very-fast", false, 5, 1, 22, 0.0, 2.5)]
    [TestCase("fast", false, 10, 2, 22, 0.0, 2.5)]
    [TestCase("sensitive", false, 15, 2, 22, 1.0, 1.15)]
    [TestCase("very-sensitive", false, 20, 3, 20, 1.0, 0.5)]
    [TestCase("very-fast-local", true, 5, 1, 25, 1.0, 2.0)]
    [TestCase("fast-local", true, 10, 2, 22, 1.0, 1.75)]
    [TestCase("sensitive-local", true, 15, 2, 20, 1.0, 0.75)]
    [TestCase("very-sensitive-local", true, 20, 3, 20, 1.0, 0.5)]
    [TestCase("--very-fast", true, 5, 1, 25, 1.0, 2.0)]
    public void Preset_FollowsPresetsCpp(string name, bool local, int d, int r, int seedLength, double constant, double coefficient)
    {
        var p = SequenceAssembler.Bowtie2SearchOptions.Preset(name, local);
        Assert.That((p.FailStreak, p.Rounds, p.SeedLength), Is.EqualTo((d, r, (int?)seedLength)));
        Assert.That((p.IntervalConstant, p.IntervalCoefficient), Is.EqualTo((constant, (double?)coefficient)));
        Assert.Throws<ArgumentException>(() => SequenceAssembler.Bowtie2SearchOptions.Preset("ultra"));
    }

    [TestCase("S,1,0.5", false, 'S', 1.0, 0.5)]
    [TestCase("C,6", false, 'C', 6.0, 1.15)]
    [TestCase("L,3,0.1", false, 'L', 3.0, 0.1)]
    [TestCase("G", true, 'G', 1.0, 0.75)]
    [TestCase("Sqrt,2", true, 'S', 2.0, 0.75)]
    public void ParseInterval_KeepsPresetPartsForMissingTokens(string text, bool local, char type, double constant, double coefficient)
    {
        var f = SequenceAssembler.Bowtie2SearchOptions.ParseInterval(text, local);
        Assert.That((f.Type, f.Constant, f.Coefficient), Is.EqualTo((type, constant, coefficient)));
        Assert.Throws<ArgumentException>(() => SequenceAssembler.Bowtie2SearchOptions.ParseInterval("Q,1", false));
        Assert.Throws<ArgumentException>(() => SequenceAssembler.Bowtie2SearchOptions.ParseInterval("S,1,2,3", false));
    }

    [Test]
    public void IntervalFunction_ReplacesTheSqrtForm_AndNoForwardForPairsIsAccepted()
    {
        var h = new SequenceAssembler.Bowtie2SearchOptions { IntervalFunction = new SequenceAssembler.BowtieFunction('C', 6, 99) };
        Assert.That(h.Interval(100, false), Is.EqualTo(6));
        Assert.That(new SequenceAssembler.Bowtie2SearchOptions { IntervalFunction = new SequenceAssembler.BowtieFunction('L', 3, 0.1) }.Interval(100, false), Is.EqualTo(13));
        Assert.That(new SequenceAssembler.Bowtie2SearchOptions { IntervalFunction = new SequenceAssembler.BowtieFunction('C', -4, 0) }.Interval(100, false), Is.EqualTo(1));
        Assert.That(new SequenceAssembler.Bowtie2SearchOptions().Interval(100, false), Is.EqualTo(12), "S,1,1.15 at 100 bases");
        var bad = new SequenceAssembler.Bowtie2SearchOptions { IntervalFunction = new SequenceAssembler.BowtieFunction('Q', 1, 1) };
        Assert.Throws<ArgumentException>(() => SequenceAssembler.AlignRead("ACGTACGTACGTAGCTAGCTAGCTAGGATCGA", "ACGTACGTACGTAGCT",
            SequenceAssembler.ReadPlacementOptions.EndToEnd with { Heuristic = bad }));
        // R20c (F1903): --nofw / --norc are applied to a pair through the mate orientation (compared with the real binary in SequenceAssembler_Bowtie2RealR20c_Tests), no longer rejected
        Assert.DoesNotThrow(() => SequenceAssembler.AlignReadPair("ACGTACGTACGTAGCTAGCTAGCTAGGATCGA", "ACGTACGTAC", "TCGATCCTAG",
            SequenceAssembler.ReadPlacementOptions.EndToEnd with { Heuristic = new SequenceAssembler.Bowtie2SearchOptions { NoForward = true } }));
    }
}
