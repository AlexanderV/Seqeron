using System.Reflection;
using System.Reflection.Emit;
using System.Text.Json;
using SuffixTree.Esa.Tests.S3.Strands;

namespace SuffixTree.Esa.Tests.S3.Ms;

/// <summary>
/// S3.4, registered rows R2 (G1) and R7 (a): the matching statistics of the locus walk against <c>MatchingStatisticsByDefinition</c> (lengths, counts, positions), its twin <c>SuffixAutomatonMs</c>, the golden vector <c>ms.jsonl</c> and the
/// pattern search of the index, through every instantiation of the one loop (the public path, the 32-bit views, the long views), in memory and over an opened container, and on the three strand modes; <c>Fill</c> is a sink over the
/// one loop. Lines <c>S34-REPORT</c> print the counts of the registered row.
/// </summary>
[TestFixture]
public class MsEqualityTests
{
    private const int Cases = S3Cases.DefaultCases;

    private static string VectorFile => Path.Combine(MummerCorpus.RepositoryRoot, "docs", "refactoring", "suffix-tree-upgrade", "analysis", "s3", "s31", "vectors", "ms.jsonl");

    [Test]
    public void Fill_EqualsOracle_Lengths_Counts_Positions()
    {
        var tallies = new MsTallies();
        foreach (QueryCase c in S3Cases.QueryCases(S3Seeds.Default, Cases))
        {
            using EsaSuffixTree tree = MsRun.Memory(c.Text);
            MsChecks.Forward(tallies, c, tree, "memory");
            if (c.Index % MsRun.ContainerStride != 0) continue;
            using EsaSuffixTree? container = MsRun.Container(c.Text);
            if (container is not null) MsChecks.Forward(tallies, c, container, "container");
        }

        foreach (QueryCase c in S3Cases.LargerCases(S3Seeds.Default, 24))
        {
            using EsaSuffixTree tree = MsRun.Memory(c.Text);
            MsChecks.Forward(tallies, c, tree, "larger");
        }

        foreach (QueryCase c in S3Cases.Enumerated(2, 5, 5))
        {
            using EsaSuffixTree tree = MsRun.Memory(c.Text);
            MsChecks.Forward(tallies, c, tree, "enumerated");
        }

        tallies.Report("default", "memory-and-container");
        Assert.That(tallies.Differences, Is.Zero, tallies.First);
        Assert.That(tallies.Of("ms-public").Cases, Is.GreaterThanOrEqualTo(Cases));
        Assert.That(tallies.Of("fill").Cases, Is.GreaterThanOrEqualTo(Cases));
    }

    [Test]
    public void Stream_EqualsOracle_Intervals()
    {
        var tallies = new MsTallies();
        Tally tally = tallies.Of("intervals");
        foreach (QueryCase c in S3Cases.QueryCases(S3Seeds.Default, Cases, 60, 50))
        {
            using EsaSuffixTree tree = MsRun.Memory(c.Text);
            MsChecks.Intervals(tally, c, tree, $"{c} memory");
            if (c.Index % MsRun.ContainerStride != 0) continue;
            using EsaSuffixTree? container = MsRun.Container(c.Text);
            if (container is not null) MsChecks.Intervals(tally, c, container, $"{c} container");
        }

        tallies.Report("default", "memory-and-container");
        Assert.That(tally.Differences, Is.Zero, tally.First);
        Assert.That(tally.Cases, Is.GreaterThan(Cases));
    }

    [TestCase(false)]
    [TestCase(true)]
    public void TheStrandModes_EqualTheOracle_OnBothAlphabets(bool rna)
    {
        var tallies = new MsTallies();
        foreach (StrandCase c in StrandSupport.Cases(rna, S3Seeds.Default, Cases))
        {
            using EsaSuffixTree tree = MsRun.Memory(c.Text);
            MsChecks.Strands(tallies, c, tree, "memory");
            if (c.Index % MsRun.ContainerStride != 0) continue;
            using EsaSuffixTree? container = MsRun.Container(c.Text);
            if (container is not null) MsChecks.Strands(tallies, c, container, "container");
        }

        tallies.Report("default", rna ? "memory-rna" : "memory-dna");
        Assert.That(tallies.Differences, Is.Zero, tallies.First);
        Assert.That(tallies.Of("strands").Cases, Is.GreaterThanOrEqualTo(3L * Cases));
    }

    [Test]
    public void TheRecordedVector_ms_jsonl_IsReproduced()
    {
        int cases = 0;
        foreach (string line in File.ReadLines(VectorFile))
        {
            if (line.Length == 0) continue;
            using JsonDocument document = JsonDocument.Parse(line);
            JsonElement r = document.RootElement;
            if (r.GetProperty("id").GetString() == "format") continue;
            string text = r.GetProperty("text").GetString()!;
            string query = r.GetProperty("query").GetString()!;
            long[] ms = [.. r.GetProperty("ms").EnumerateArray().Select(e => e.GetInt64())];
            long[] count = [.. r.GetProperty("count").EnumerateArray().Select(e => e.GetInt64())];
            long[][] positions = [.. r.GetProperty("positions").EnumerateArray().Select(a => a.EnumerateArray().Select(e => e.GetInt64()).ToArray())];
            using EsaSuffixTree tree = MsRun.Memory(text);
            foreach (MsVariant v in MsRun.Variants)
            {
                if (!MsRun.Applies(tree, v)) continue;
                List<MsEvent> events = MsRun.Events(tree, query, v);
                Assert.That(events, Has.Count.EqualTo(ms.Length), $"{text} / {query} [{v}]");
                for (int i = 0; i < ms.Length; i++)
                {
                    Assert.That(events[i].Length, Is.EqualTo(ms[i]), $"{text} / {query} [{v}] ms[{i}]");
                    Assert.That(ms[i] == 0 ? 0 : events[i].Count, Is.EqualTo(count[i]), $"{text} / {query} [{v}] count[{i}]");
                    if (ms[i] == 0) continue;
                    var found = new long[events[i].Count];
                    MatchingStatistics.Locate(tree, events[i].Lo, events[i].Hi, 0, found);
                    Array.Sort(found);
                    Assert.That(found, Is.EqualTo(positions[i]), $"{text} / {query} [{v}] positions[{i}]");
                }
            }

            cases++;
        }

        TestContext.Out.WriteLine($"S34-REPORT definition=vector-ms stage=default cases={cases} differences=0");
        Assert.That(cases, Is.GreaterThanOrEqualTo(100), "the vector has at least 100 cases");
    }

    /// <summary>G6 (a): <c>Fill</c> writes what a sink over the same loop receives, on every case; the source of <c>Fill</c> has no loop of its own (its IL has no backward branch) and the engine has exactly one method that holds the loop.</summary>
    [Test]
    public void Fill_IsASinkOverTheOneLoop()
    {
        foreach (QueryCase c in S3Cases.QueryCases(S3Seeds.Default, 600))
        {
            using EsaSuffixTree tree = MsRun.Memory(c.Text);
            List<MsEvent> events = MsRun.Events(tree, c.Query, MsVariant.Public);
            var ints = new int[c.Query.Length];
            MatchingStatistics.Fill(tree, c.Query, ints);
            var longs = new long[c.Query.Length];
            var counts = new long[c.Query.Length];
            MatchingStatistics.Fill(tree, c.Query, Strand.Forward, null, longs, counts);
            (long[] expectedLengths, long[] expectedCounts) = MsRun.Arrays(events);
            Assert.That(ints.Select(i => (long)i), Is.EqualTo(expectedLengths), c.ToString());
            Assert.That(longs, Is.EqualTo(expectedLengths), c.ToString());
            Assert.That(counts, Is.EqualTo(expectedCounts), c.ToString());
        }

        MethodInfo[] fills = [.. typeof(MatchingStatistics).GetMethods(BindingFlags.Public | BindingFlags.Static).Where(m => m.Name == "Fill")];
        Assert.That(fills, Has.Length.GreaterThanOrEqualTo(3));
        foreach (MethodInfo fill in fills)
            Assert.That(HasBackwardBranch(fill.GetMethodBody()!.GetILAsByteArray()!), Is.False, $"{fill}: a loop of its own");

        MethodInfo[] loops = [.. typeof(MsEngine).GetMethods(BindingFlags.NonPublic | BindingFlags.Public | BindingFlags.Static | BindingFlags.DeclaredOnly).Where(m => m.Name == "Run" && m.GetParameters().Length == 5)];
        Assert.That(loops, Has.Length.EqualTo(1), "one loop method holds the walk");
        Assert.That(HasBackwardBranch(loops[0].GetMethodBody()!.GetILAsByteArray()!), Is.True, "and it is a loop");
    }

    private static readonly Dictionary<short, OpCode> OpCodeTable = typeof(OpCodes).GetFields(BindingFlags.Public | BindingFlags.Static)
        .Select(f => (OpCode)f.GetValue(null)!).ToDictionary(o => o.Value);

    private static bool HasBackwardBranch(byte[] il)
    {
        int i = 0;
        while (i < il.Length)
        {
            int start = i;
            short code = il[i++];
            if (code == 0xFE) code = (short)(0xFE00 | il[i++]);
            OpCode op = OpCodeTable[code];
            switch (op.OperandType)
            {
                case OperandType.InlineNone:
                    break;
                case OperandType.ShortInlineBrTarget:
                    if (i + 1 + (sbyte)il[i] <= start) return true;
                    i += 1;
                    break;
                case OperandType.ShortInlineI or OperandType.ShortInlineVar:
                    i += 1;
                    break;
                case OperandType.InlineBrTarget:
                    if (i + 4 + BitConverter.ToInt32(il, i) <= start) return true;
                    i += 4;
                    break;
                case OperandType.InlineVar:
                    i += 2;
                    break;
                case OperandType.InlineI8 or OperandType.InlineR:
                    i += 8;
                    break;
                case OperandType.InlineSwitch:
                    i += 4 + (4 * BitConverter.ToInt32(il, i));
                    break;
                default:
                    i += 4;
                    break;
            }
        }

        return false;
    }
}
