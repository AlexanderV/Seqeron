// B10 R5-WP1 (F660-F669): Bowtie 2 --local in the heuristic search - SwAligner::align / nextAlignment local branch (aligner_sw.cpp), the SSE kernels
// aligner_swsse_loc_u8.cpp / aligner_swsse_loc_i16.cpp (fill, 8-bit saturation, gatherCellsNucleotidesLocalSse*, backtraceNucleotidesLocalSse*), the local
// up-front hits (aligner_seed.cpp oneMmSearch), the seed policy -L 20 -i S,1,0.75 (presets.cpp), Perfect = ma * len, the local gap bound (scoring.cpp) and
// the strand-aware redundancy cells of RedundantAlns::makeRuns (aligner_result.cpp). Oracle: tools/review/oracles/B10/bowtie2_heuristic_oracle.py
// (`gen_local`, `gen_local_ties`, `gen_local_onemm`, `gen_local_sat`), an independent Python transcription of the Bowtie 2 sources read as TEXT.
// Frozen cases: bowtie2_local_oracle.jsonl (220), bowtie2_local_ties_oracle.jsonl (150), bowtie2_local_onemm_oracle.jsonl (140),
// bowtie2_local_sat_oracle.jsonl (130, reads of 125-170 bases: the 8-bit kernel saturates, the 16-bit kernel and its RNG re-initialisation are used).

using System.Reflection;
using System.Text.Json;

namespace Seqeron.Genomics.Tests.Unit.Alignment;

[TestFixture]
public class SequenceAssembler_Bowtie2Local_R5WP1_Tests
{
    private static readonly SequenceAssembler.ReadPlacementOptions LocalHeuristic = new()
    {
        Mode = SequenceAssembler.PlacementMode.Local,
        Heuristic = new SequenceAssembler.Bowtie2SearchOptions(),
    };

    private static SequenceAssembler.ReadPlacementOptions OptionsOf(JsonElement root)
    {
        if (!root.TryGetProperty("opts", out var opts)) return LocalHeuristic;
        var o = new SequenceAssembler.ReadPlacementOptions
        {
            Mode = opts.GetProperty("local").GetBoolean() ? SequenceAssembler.PlacementMode.Local : SequenceAssembler.PlacementMode.EndToEnd,
            Heuristic = new SequenceAssembler.Bowtie2SearchOptions { Ungapped = opts.GetProperty("ungapped").GetBoolean() },
        };
        if (opts.TryGetProperty("rdg", out var rdg))
        {
            var rfg = opts.GetProperty("rfg");
            o = o with { ReadGapOpen = rdg[0].GetInt32(), ReadGapExtend = rdg[1].GetInt32(), RefGapOpen = rfg[0].GetInt32(), RefGapExtend = rfg[1].GetInt32() };
        }

        return o;
    }

    private static IEnumerable<(string Ref, string Read, string Name, string? Qual, JsonElement Expected, SequenceAssembler.ReadPlacementOptions Options)> Cases(string file)
    {
        var asm = Assembly.GetExecutingAssembly();
        using var stream = asm.GetManifestResourceStream(asm.GetManifestResourceNames().Single(n => n.EndsWith(file, StringComparison.Ordinal)))!;
        using var reader = new StreamReader(stream);
        string? line;
        while ((line = reader.ReadLine()) is not null)
        {
            if (line.Length == 0) continue;
            using var doc = JsonDocument.Parse(line);
            var r = doc.RootElement;
            var q = r.GetProperty("qual");
            yield return (r.GetProperty("ref").GetString()!, r.GetProperty("read").GetString()!, r.GetProperty("name").GetString()!,
                q.ValueKind == JsonValueKind.Null ? null : q.GetString(), r.GetProperty("expected").Clone(), OptionsOf(r));
        }
    }

    private static (int N, int Aligned, int SoftClipped, int WithN) Check(string file)
    {
        int n = 0, aligned = 0, soft = 0, withN = 0;
        foreach (var c in Cases(file))
        {
            n++;
            if (c.Read.Contains('N')) withN++;
            var got = SequenceAssembler.AlignRead(c.Ref, c.Read, c.Options, true, c.Qual, 33, c.Name);
            if (c.Expected.ValueKind == JsonValueKind.Null)
            {
                Assert.That(got, Is.Null, $"case {c.Name}");
                continue;
            }

            aligned++;
            Assert.That(got, Is.Not.Null, $"case {c.Name}");
            var e = c.Expected;
            if (e.GetProperty("cigar").GetString()!.Contains('S')) soft++;
            Assert.Multiple(() =>
            {
                Assert.That(got!.Value.Position, Is.EqualTo(e.GetProperty("pos").GetInt32()), $"pos {c.Name}");
                Assert.That(got.Value.ReferenceEnd, Is.EqualTo(e.GetProperty("end").GetInt32()), $"end {c.Name}");
                Assert.That(got.Value.Reverse, Is.EqualTo(e.GetProperty("reverse").GetBoolean()), $"strand {c.Name}");
                Assert.That(got.Value.Cigar, Is.EqualTo(e.GetProperty("cigar").GetString()), $"cigar {c.Name}");
                Assert.That(got.Value.Score, Is.EqualTo(e.GetProperty("score").GetInt32()), $"score {c.Name}");
                var sec = e.GetProperty("second");
                Assert.That(got.Value.SecondBestScore, Is.EqualTo(sec.ValueKind == JsonValueKind.Null ? (int?)null : sec.GetInt32()), $"second {c.Name}");
                Assert.That(got.Value.Mapq, Is.EqualTo(e.GetProperty("mapq").GetInt32()), $"mapq {c.Name}");
            });
        }

        return (n, aligned, soft, withN);
    }

    [Test]
    public void LocalHeuristic_SimulatedReads_MatchOracle_PositionCigarScoreSecondBestMapq()
    {
        var (n, aligned, soft, withN) = Check("bowtie2_local_oracle.jsonl");
        Assert.That(n, Is.GreaterThanOrEqualTo(120));
        Assert.That(aligned, Is.GreaterThan(100));
        Assert.That(soft, Is.GreaterThan(60), "soft-clipped alignments");
        Assert.That(withN, Is.GreaterThan(5));
    }

    [Test]
    public void LocalHeuristic_RepeatGapsWithSoftClips_MatchOracle_DominationStartCellAndTieRules()
    {
        var (n, aligned, soft, _) = Check("bowtie2_local_ties_oracle.jsonl");
        Assert.That(n, Is.GreaterThanOrEqualTo(120));
        Assert.That(aligned, Is.GreaterThan(100));
        Assert.That(soft, Is.GreaterThan(60));
    }

    [Test]
    public void LocalHeuristic_OneMismatchNeighbours_MatchOracle_LegalLocalRuleAndOrder()
    {
        var (n, aligned, _, withN) = Check("bowtie2_local_onemm_oracle.jsonl");
        Assert.That(n, Is.GreaterThanOrEqualTo(120));
        Assert.That(aligned, Is.GreaterThan(60));
        Assert.That(withN, Is.GreaterThan(10));
    }

    [Test]
    public void LocalHeuristic_LongReads_MatchOracle_EightBitSaturationSelectsTheSixteenBitKernel()
    {
        var (n, aligned, soft, _) = Check("bowtie2_local_sat_oracle.jsonl");
        Assert.That(n, Is.GreaterThanOrEqualTo(120));
        Assert.That(aligned, Is.GreaterThan(100));
        Assert.That(soft, Is.GreaterThan(60));
    }

    [Test]
    public void Ungapped_DefaultOfBowtie2_SeedDiagonalWithoutDp_MatchesOracle_EndToEndAndLocal()
    {
        // bt2_search.cpp doUngapped = true: with --rdg/--rfg 100,50 no gap is affordable, so SwAligner::ungappedAlign decides every seed hit
        // (local: a floored stretch, soft clipping, -1 = two distinct stretches -> DP); `ungapped: false` = --no-ungapped.
        var (n, aligned, soft, _) = Check("bowtie2_ungapped_oracle.jsonl");
        Assert.That(n, Is.GreaterThanOrEqualTo(120));
        Assert.That(aligned, Is.GreaterThan(80));
        Assert.That(soft, Is.GreaterThan(20));
    }

    private static void AssertMate(JsonElement e, SequenceAssembler.MateAlignment? mate, string id)
    {
        Assert.That(mate, Is.Not.Null, id);
        Assert.That(mate!.Value.Position, Is.EqualTo(e.GetProperty("pos").GetInt32()), $"pos {id}");
        Assert.That(mate.Value.ReferenceEnd, Is.EqualTo(e.GetProperty("end").GetInt32()), $"end {id}");
        Assert.That(mate.Value.Reverse, Is.EqualTo(e.GetProperty("reverse").GetBoolean()), $"strand {id}");
        Assert.That(mate.Value.Cigar, Is.EqualTo(e.GetProperty("cigar").GetString()), $"cigar {id}");
        Assert.That(mate.Value.Score, Is.EqualTo(e.GetProperty("score").GetInt32()), $"score {id}");
    }

    private static (int N, int Concordant, int Discordant, int Unpaired, int Soft) CheckPairs(string file, SequenceAssembler.ReadPlacementOptions options)
    {
        int n = 0, cp = 0, dp = 0, up = 0, soft = 0;
        var asm = Assembly.GetExecutingAssembly();
        using var stream = asm.GetManifestResourceStream(asm.GetManifestResourceNames().Single(f => f.EndsWith(file, StringComparison.Ordinal)))!;
        using var reader = new StreamReader(stream);
        string? line;
        while ((line = reader.ReadLine()) is not null)
        {
            if (line.Length == 0) continue;
            using var doc = JsonDocument.Parse(line);
            var c = doc.RootElement;
            string id = c.GetProperty("name").GetString()!;
            var got = SequenceAssembler.AlignReadPair(c.GetProperty("ref").GetString()!, c.GetProperty("read1").GetString()!, c.GetProperty("read2").GetString()!,
                options, new SequenceAssembler.Bowtie2PairedEndPolicy { MinFragment = c.GetProperty("minins").GetInt32(), MaxFragment = c.GetProperty("maxins").GetInt32() },
                id + "/1", id + "/2");
            n++;
            var exp = c.GetProperty("expected");
            if (exp.ValueKind == JsonValueKind.Null) { Assert.That(got, Is.Null, id); continue; }
            Assert.That(got, Is.Not.Null, id);
            string kind = exp.GetProperty("kind").GetString()!;
            if (kind == "UP")
            {
                up++;
                Assert.That(got!.Kind, Is.EqualTo(SequenceAssembler.PairAlignmentKind.Unpaired), id);
                foreach (var (key, mate) in new[] { ("mate1", got.Mate1), ("mate2", got.Mate2) })
                {
                    var e = exp.GetProperty(key);
                    if (e.ValueKind == JsonValueKind.Null) { Assert.That(mate, Is.Null, $"{key} {id}"); continue; }
                    AssertMate(e, mate, $"{key} {id}");
                    Assert.That(mate!.Value.Mapq, Is.EqualTo(e.GetProperty("mapq").GetInt32()), $"mapq {key} {id}");
                    var sec = e.GetProperty("second");
                    Assert.That(mate.Value.SecondBestScore, Is.EqualTo(sec.ValueKind == JsonValueKind.Null ? (int?)null : sec.GetInt32()), $"xs {key} {id}");
                }

                continue;
            }

            if (kind == "CP") cp++; else dp++;
            Assert.That(got!.Kind, Is.EqualTo(kind == "CP" ? SequenceAssembler.PairAlignmentKind.Concordant : SequenceAssembler.PairAlignmentKind.Discordant), id);
            AssertMate(exp.GetProperty("mate1"), got.Mate1, $"mate1 {id}");
            AssertMate(exp.GetProperty("mate2"), got.Mate2, $"mate2 {id}");
            if (got.Mate1!.Value.Cigar.Contains('S') || got.Mate2!.Value.Cigar.Contains('S')) soft++;
            Assert.That(got.Mate1!.Value.Mapq, Is.EqualTo(exp.GetProperty("mapq").GetInt32()), $"mapq {id}");
            Assert.That(got.Mate2!.Value.Mapq, Is.EqualTo(exp.GetProperty("mapq").GetInt32()), $"mapq2 {id}");
            var second = exp.GetProperty("second");
            Assert.That(got.SecondBestPairScore, Is.EqualTo(second.ValueKind == JsonValueKind.Null ? (int?)null : second.GetInt32()), $"pair second {id}");
            Assert.That(got.Mate1.Value.TemplateLength, Is.EqualTo(exp.GetProperty("tlen1").GetInt32()), $"tlen1 {id}");
            Assert.That(got.Mate2.Value.TemplateLength, Is.EqualTo(exp.GetProperty("tlen2").GetInt32()), $"tlen2 {id}");
            foreach (var (key, mate) in new[] { ("mate1", got.Mate1), ("mate2", got.Mate2) })
            {
                var xs = exp.GetProperty(key).GetProperty("xs");
                Assert.That(mate!.Value.SecondBestScore, Is.EqualTo(xs.ValueKind == JsonValueKind.Null ? (int?)null : xs.GetInt32()), $"xs {key} {id}");
            }
        }

        return (n, cp, dp, up, soft);
    }

    [Test]
    public void AlignReadPair_ExactCopiesBeyondTheFragmentWindow_MatchOracle_EndToEndFailStreakAndMateStreak()
    {
        // extendSeedsPaired, eeMode: `prm.nEeFail >= maxEeStreak` (soft limit, -D halved for pairs) and `mateStreaks_[i] >= maxMateStreak` (a range is abandoned after
        // 10 failed mate searches); the anchor mate has 11-20 exact copies further apart than -X.
        var (n, cp, _, _, _) = CheckPairs("bowtie2_pairs_ee_oracle.jsonl", new SequenceAssembler.ReadPlacementOptions { Heuristic = new SequenceAssembler.Bowtie2SearchOptions() });
        Assert.That(n, Is.GreaterThanOrEqualTo(120));
        Assert.That(cp, Is.EqualTo(n));
    }

    [Test]
    public void AlignReadPair_Local_MatchesOracle_SoftClippedMatesTlenAndPairMapq()
    {
        // --local pairs: mate rescue with the local DP, concordance on the aligned extents, TLEN over the soft-clipped coordinates, local pair MAPQ (perfect and
        // minimum scores summed), tightening with the summed perfect score; bowtie2_pairs_local_oracle.jsonl (130 pairs with adapters).
        var (n, cp, dp, up, soft) = CheckPairs("bowtie2_pairs_local_oracle.jsonl", LocalHeuristic);
        Assert.That(n, Is.GreaterThanOrEqualTo(120));
        Assert.That(cp, Is.GreaterThan(60));
        Assert.That(dp + up, Is.GreaterThan(5));
        Assert.That(soft, Is.GreaterThan(60));
    }

    [Test]
    public void LocalHeuristic_AgreesWithExhaustiveLocalModel_OnSimulatedReads_AndNeverExceedsIt()
    {
        // The heuristic is not the exhaustive optimum (seeds can miss, domination skips candidates): it can never score above the optimum and must reach it on most reads.
        int n = 0, sameScore = 0, samePosition = 0;
        foreach (var c in Cases("bowtie2_local_oracle.jsonl"))
        {
            var h = SequenceAssembler.AlignRead(c.Ref, c.Read, LocalHeuristic, true, c.Qual, 33, c.Name);
            var x = SequenceAssembler.AlignRead(c.Ref, c.Read, SequenceAssembler.ReadPlacementOptions.Local, true, c.Qual, 33, c.Name);
            if (h is null) continue;
            Assert.That(x, Is.Not.Null, c.Name);
            n++;
            Assert.That(h.Value.Score, Is.LessThanOrEqualTo(x!.Value.Score), c.Name);
            if (h.Value.Score == x.Value.Score) sameScore++;
            if (h.Value.Score == x.Value.Score && h.Value.Position == x.Value.Position && h.Value.Reverse == x.Value.Reverse) samePosition++;
        }

        Assert.That(n, Is.GreaterThan(100));
        Assert.That(sameScore / (double)n, Is.GreaterThan(0.85), $"same score {sameScore}/{n}");
        TestContext.Out.WriteLine($"local heuristic vs exhaustive: same score {sameScore}/{n}, same position + strand + score {samePosition}/{n}");
    }

    [Test]
    public void LocalHeuristic_OligoWithAdapters_IsSoftClippedAndScoredWithMatchBonus()
    {
        var rng = new Random(5);
        string reference = new(Enumerable.Range(0, 1200).Select(_ => "ACGT"[rng.Next(4)]).ToArray());
        string core = reference.Substring(500, 60);
        string read = "TTTTTTTTTT" + core + "GGGGGGGGGG"; // 10 + 60 + 10: the flanks are not in the reference
        var a = SequenceAssembler.AlignRead(reference, read, LocalHeuristic, true, null, 33, "adapter");
        Assert.That(a, Is.Not.Null);
        Assert.That(a!.Value.Position, Is.EqualTo(500));
        Assert.That(a.Value.ReferenceEnd, Is.EqualTo(560));
        Assert.That(a.Value.Cigar, Does.StartWith("10S").And.EndWith("10S"));
        Assert.That(a.Value.Score, Is.EqualTo(120)); // 60 matches * --ma 2
        Assert.That(a.Value.Reverse, Is.False);
    }

    [Test]
    public void LocalHeuristic_ExactReadScoresLengthTimesMatchBonus_AndMapqIsTheLocalTable()
    {
        var rng = new Random(9);
        string reference = new(Enumerable.Range(0, 900).Select(_ => "ACGT"[rng.Next(4)]).ToArray());
        string read = reference.Substring(100, 50);
        var a = SequenceAssembler.AlignRead(reference, read, LocalHeuristic, true, null, 33, "exact");
        Assert.That(a, Is.Not.Null);
        Assert.That(a!.Value.Score, Is.EqualTo(100));
        Assert.That(a.Value.Cigar, Is.EqualTo("50M"));
        Assert.That(a.Value.SecondBestScore, Is.Null);
        Assert.That(a.Value.Mapq, Is.EqualTo(44)); // local table, no second best, best over minimum >= 0.8 of the range
    }

    [Test]
    public void LocalHeuristic_ReadBelowTheScoreFilter_IsUnaligned()
    {
        // 10 bases: perfect score 20 < --score-min G,20,8 = 38 (Scoring::scoreFilter), whatever the reference holds.
        string reference = "ACGTTGCAAGCTTGGATCCAATTCGGCTAGCTAGGATCGATTTAGGC";
        Assert.That(SequenceAssembler.AlignRead(reference, reference.Substring(5, 10), LocalHeuristic, true, null, 33, "short"), Is.Null);
    }

    [Test]
    public void LocalHeuristic_IsDeterministicPerReadName()
    {
        var rng = new Random(21);
        string reference = new(Enumerable.Range(0, 1500).Select(_ => "ACGT"[rng.Next(4)]).ToArray());
        string read = string.Concat("ACGTACGTAC", reference.AsSpan(700, 70));
        var a = SequenceAssembler.AlignRead(reference, read, LocalHeuristic, true, null, 33, "r1");
        var b = SequenceAssembler.AlignRead(reference, read, LocalHeuristic, true, null, 33, "r1");
        Assert.That(a, Is.EqualTo(b));
        Assert.That(a, Is.Not.Null);
    }

    [Test]
    public void LocalHeuristic_SeedPolicyDefaultsToTheLocalPreset_AndExplicitValuesWin()
    {
        var o = new SequenceAssembler.Bowtie2SearchOptions();
        Assert.That(o.EffectiveSeedLength(false), Is.EqualTo(22));
        Assert.That(o.EffectiveSeedLength(true), Is.EqualTo(20));
        Assert.That(o.Interval(100, false), Is.EqualTo(12)); // 1 + 1.15 * sqrt(100) = 12.5
        Assert.That(o.Interval(100, true), Is.EqualTo(8));   // 1 + 0.75 * sqrt(100) = 8.5
        var explicitSeed = new SequenceAssembler.Bowtie2SearchOptions { SeedLength = 25, IntervalCoefficient = 2.0 };
        Assert.That(explicitSeed.EffectiveSeedLength(true), Is.EqualTo(25));
        Assert.That(explicitSeed.Interval(100, true), Is.EqualTo(21));
    }

    [Test]
    public void LocalGapBound_UsesTheMatchBonus_ScoringCpp()
    {
        // 50 bases, ma 2, minsc 20 + 8 ln 50 = 51: read gaps: 100 - 8, -3, ... ; reference gaps also lose 2 per replaced base (scoring.cpp maxRefGaps).
        var o = SequenceAssembler.ReadPlacementOptions.Local;
        int minsc = o.MinScore(50);
        Assert.That(minsc, Is.EqualTo(51));
        int gaps = SequenceAssembler.MaxGapsFor(o, minsc, 50);
        // read gaps: sc = 100: 100-8=92 (1), then -3 each until < 51: 92 - 3k >= 51 -> k <= 13 -> 15 loops incl. the first and the last failing one -> 14 gaps
        Assert.That(gaps, Is.EqualTo(14));
        // end-to-end (ma = 0): 0 - 8 < -30 after 1 gap... min score -30.6: -8 (1), -11, -14, -17, -20, -23, -26, -29 (8) ... -32 -> 8 gaps
        Assert.That(SequenceAssembler.MaxGapsFor(SequenceAssembler.ReadPlacementOptions.EndToEnd, SequenceAssembler.ReadPlacementOptions.EndToEnd.MinScore(50), 50), Is.EqualTo(8));
    }
}
