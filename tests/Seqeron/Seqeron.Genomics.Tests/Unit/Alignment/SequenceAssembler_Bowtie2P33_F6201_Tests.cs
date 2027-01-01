// ASSEMBLY-COVER-001 F6201-F6209 - Bowtie 2 2.5.2: RedundantAlns after a soft clip, StackedAln::leftAlign, one redAnchor_ per pair, -D 0 / -R 0 and the paired search loop.
// Sources (BenLangmead/bowtie2 v2.5.2, read as text): aligner_result.cpp (RedundantAlns::add / overlap, AlnRes::setShape, StackedAln::leftAlign), aln_sink.cpp, sam.cpp,
//   aligner_sw_driver.{cpp,h} (redAnchor_, extendSeedsPaired), bt2_search.cpp (failStreakTmp, prm, multiseed rounds), read.h (PerReadMetrics).
// Oracle: the apt bowtie2 2.5.2: tools/review/oracles/B10/bowtie2_p33_real_oracle.py -> TestData/Assembly/bowtie2_p33_real.jsonl.gz.

using System.Globalization;
using System.Text.Json;
using Seqeron.Genomics.Alignment;
using static Seqeron.Genomics.Alignment.SequenceAssembler;

namespace Seqeron.Genomics.Tests.Unit.Alignment;

[TestFixture]
public class SequenceAssembler_Bowtie2P33_F6201_Tests
{
    private static readonly JsonElement[] Rows = OracleData.ReadRows("bowtie2_p33_real.jsonl").ToArray();

    private static readonly CultureInfo Inv = CultureInfo.InvariantCulture;

    private static IEnumerable<TestCaseData> Cases()
        => Rows.Select((r, i) => new TestCaseData(i).SetName($"Real_{r.GetProperty("name").GetString()!.Replace('/', '_')}"));

    private static (ReadPlacementOptions Options, Bowtie2PairedEndPolicy Policy) Parse(IReadOnlyList<string> args)
    {
        bool local = args.Contains("--local");
        string preset = args.FirstOrDefault(a => a.StartsWith("--very-", StringComparison.Ordinal) || a.StartsWith("--fast", StringComparison.Ordinal) || a.StartsWith("--sensitive", StringComparison.Ordinal))?[2..]
            ?? (local ? "sensitive-local" : "sensitive");
        local |= preset.EndsWith("-local", StringComparison.Ordinal);
        var h = Bowtie2SearchOptions.Preset(preset, local);
        var o = local ? ReadPlacementOptions.Local : ReadPlacementOptions.EndToEnd;
        var pe = new Bowtie2PairedEndPolicy();
        int i = 0;
        string Next() => args[++i];
        int Int() => int.Parse(Next(), Inv);
        for (; i < args.Count; i++)
        {
            switch (args[i])
            {
                case "--local": break;
                case "-a": h = h with { ReportAll = true }; break;
                case "-k": h = h with { ReportLimit = Int() }; break;
                case "-D": h = h with { FailStreak = Int() }; break;
                case "-R": h = h with { Rounds = Int() }; break;
                case "-L": h = h with { SeedLength = Int() }; break;
                case "-N": h = h with { SeedMismatches = Int() }; break;
                case "--dpad": h = h with { MaxHalf = Int() }; break;
                case "--seed": h = h with { GlobalSeed = (uint)Int() }; break;
                case "--nofw": h = h with { NoForward = true }; break;
                case "--norc": h = h with { NoReverse = true }; break;
                case "--ignore-quals": o = o with { IgnoreQualities = true }; break;
                case "--ma": o = o with { MatchBonus = Int() }; break;
                case "--gbar": o = o with { GapBarrier = Int() }; break;
                case "--rdg": { var t = Next().Split(','); o = o with { ReadGapOpen = int.Parse(t[0], Inv), ReadGapExtend = int.Parse(t[1], Inv) }; break; }
                case "--rfg": { var t = Next().Split(','); o = o with { RefGapOpen = int.Parse(t[0], Inv), RefGapExtend = int.Parse(t[1], Inv) }; break; }
                case "-I": pe = pe with { MinFragment = Int() }; break;
                case "-X": pe = pe with { MaxFragment = Int() }; break;
                case "--ff": pe = pe with { Orientation = PairOrientation.ForwardForward }; break;
                case "--rf": pe = pe with { Orientation = PairOrientation.ReverseForward }; break;
                case "--fr": pe = pe with { Orientation = PairOrientation.ForwardReverse }; break;
                case "--dovetail": pe = pe with { Dovetail = true }; break;
                case "--no-contain": pe = pe with { Contain = false }; break;
                case "--no-overlap": pe = pe with { Overlap = false }; break;
                case "--no-mixed": pe = pe with { Mixed = false }; break;
                case "--no-discordant": pe = pe with { Discordant = false }; break;
                default:
                    if (args[i][2..] != preset && args[i][2..] + "-local" != preset) throw new ArgumentException($"unmapped option {args[i]}");
                    break;
            }
        }

        return (o with { Heuristic = h }, pe);
    }

    [TestCaseSource(nameof(Cases))]
    public void Records_EqualRealBowtie2(int index)
    {
        var row = Rows[index];
        string S(string name) => row.GetProperty(name).GetString()!;
        var (options, policy) = Parse(row.GetProperty("args").EnumerateArray().Select(x => x.GetString()!).ToList());
        var expected = row.GetProperty("recs").EnumerateArray().Select(x => x.GetString()!).ToList();

        List<string> actual = row.TryGetProperty("read2", out _)
            ? AlignReadPairMulti(S("ref"), S("read"), S("read2"), options, policy, S("rname"), S("rname2"), S("qual"), S("qual2"))
                .Select(x => string.Create(Inv, $"{x.SamFlag} {x.Position + 1} {x.Mapq} {x.Cigar} {x.Score} {x.SecondBestScore} {x.MdZ} {x.TemplateLength} {x.MatePosition + 1} {x.GapOpens}")).ToList()
            : AlignReadMulti(S("ref"), S("read"), options, quality: S("qual"), readName: S("rname"))
                .Select(x => string.Create(Inv, $"{x.SamFlag} {x.Position + 1} {x.Mapq} {x.Cigar} {x.Score} {x.SecondBestScore} {x.MdZ} 0 0 {x.GapOpens}")).ToList();

        Assert.That(actual, Is.EqualTo(expected), S("name"));
    }

    [Test]
    public void ZeroFailStreakAndRounds_AreAccepted_NegativeRejected()
    {
        const string reference = "ACGTACGGTCAGTTAGCCATGGATCCGATTACAGGCTTAACCGGTT";
        string read = reference.Substring(5, 30);
        ReadPlacementOptions With(int d, int r) => ReadPlacementOptions.EndToEnd with { Heuristic = new Bowtie2SearchOptions { FailStreak = d, Rounds = r } };

        Assert.Multiple(() =>
        {
            Assert.That(AlignReadMulti(reference, read, With(0, 0)), Has.Count.EqualTo(1), "-R 0 keeps the exact search");
            Assert.That(AlignReadPairMulti(reference, read, read, With(0, 0)), Is.Not.Null);
            Assert.That(() => AlignReadMulti(reference, read, With(-1, 2)), NUnit.Framework.Throws.ArgumentException);
            Assert.That(() => AlignReadMulti(reference, read, With(15, -1)), NUnit.Framework.Throws.ArgumentException);
        });
    }
}
