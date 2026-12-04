// ASSEMBLY-TRIM-001 R3-WP5 — cutadapt adapter trimming (TrimAdapters / FindAdapterMatch / AdapterSpec.Parse)
// Evidence: docs/Evidence/ASSEMBLY-TRIM-001-Evidence.md (R3-WP5 addendum); TestSpec: tests/TestSpecs/ASSEMBLY-TRIM-001.md
// Source: cutadapt src/cutadapt/_align.pyx, adapters.py, modifiers.py, parser.py, cli.py and doc/guide.rst (read as text).
// Oracle: tools/review/oracles/B10/adapter_trim_oracle.py (independent transcription of Aligner.locate + adapters.py;
//         600 generated cases embedded as TestData/Assembly/adapter_trim_oracle.jsonl); the guide examples are locked below.

using System.Reflection;
using System.Text.Json;
using static Seqeron.Genomics.Alignment.SequenceAssembler;

namespace Seqeron.Genomics.Tests.Unit.Alignment;

[TestFixture]
public class SequenceAssembler_AdapterTrimming_Tests
{
    private static IEnumerable<JsonElement> ResourceRows(string name)
    {
        var asm = Assembly.GetExecutingAssembly();
        using var stream = asm.GetManifestResourceStream(
            asm.GetManifestResourceNames().Single(n => n.EndsWith(name, StringComparison.Ordinal)))!;
        using var reader = new StreamReader(stream);
        var rows = new List<JsonElement>();
        string? line;
        while ((line = reader.ReadLine()) is not null)
            if (line.Length > 0) rows.Add(JsonDocument.Parse(line).RootElement.Clone());
        return rows;
    }

    private static AdapterType TypeOf(string s) => s switch
    {
        "back" => AdapterType.Back,
        "front" => AdapterType.Front,
        "anywhere" => AdapterType.Anywhere,
        "noninternal_back" => AdapterType.NonInternalBack,
        "noninternal_front" => AdapterType.NonInternalFront,
        "anchored_back" => AdapterType.AnchoredBack,
        "anchored_front" => AdapterType.AnchoredFront,
        _ => throw new ArgumentException(s),
    };

    // The guide writes 'ADAPTER' / 'mysequence' (not DNA), i.e. it uses cutadapt -N (no IUPAC wildcards): plain ASCII comparison.
    private static string GuideTrim(AdapterType type, string adapter, string read, int times = 1)
        => TrimAdapters(new[] { read }, new[] { new AdapterSpec(adapter, type) }, times: times, adapterWildcards: false)[0].Sequence;

    [Test]
    public void TrimAdapters_MatchesCutadaptOracle_On600GeneratedCases()
    {
        int cases = 0, withMatch = 0, multiRound = 0;
        foreach (var c in ResourceRows("adapter_trim_oracle.jsonl"))
        {
            var o = c.GetProperty("options");
            var specs = c.GetProperty("adapters").EnumerateArray().Select(a => new AdapterSpec(
                a.GetProperty("sequence").GetString()!, TypeOf(a.GetProperty("type").GetString()!),
                a.TryGetProperty("errorRate", out var er) ? er.GetDouble() : null,
                a.TryGetProperty("minOverlap", out var mo) ? mo.GetInt32() : null,
                a.TryGetProperty("rightmost", out var rm) && rm.GetBoolean())).ToList();
            var read = c.GetProperty("read").GetString()!;
            var got = TrimAdapters(new[] { read }, specs, o.GetProperty("errorRate").GetDouble(), o.GetProperty("minOverlap").GetInt32(),
                o.GetProperty("times").GetInt32(), o.GetProperty("indels").GetBoolean(),
                o.GetProperty("adapterWildcards").GetBoolean(), o.GetProperty("readWildcards").GetBoolean())[0];
            string label = $"case {cases}: read {read}";
            Assert.That(got.Sequence, Is.EqualTo(c.GetProperty("trimmed").GetString()), label);
            var exp = c.GetProperty("matches").EnumerateArray().Select(m => (
                m.GetProperty("adapter").GetInt32(), m.GetProperty("rstart").GetInt32(), m.GetProperty("rstop").GetInt32(),
                m.GetProperty("astart").GetInt32(), m.GetProperty("astop").GetInt32(), m.GetProperty("score").GetInt32(),
                m.GetProperty("errors").GetInt32())).ToList();
            Assert.That(got.Matches.Select(m => (m.AdapterIndex, m.ReadStart, m.ReadStop, m.AdapterStart, m.AdapterStop, m.Score, m.Errors)),
                Is.EqualTo(exp), label);
            cases++;
            if (exp.Count > 0) withMatch++;
            if (exp.Count > 1) multiRound++;
        }

        Assert.That(cases, Is.EqualTo(600));
        Assert.That(withMatch, Is.GreaterThanOrEqualTo(200));
        Assert.That(multiRound, Is.GreaterThanOrEqualTo(5));
    }

    // ---- worked examples printed in cutadapt doc/guide.rst -------------------------------------------------------

    [TestCase("mysequen", "mysequen")]
    [TestCase("mysequenceADAP", "mysequence")]
    [TestCase("mysequenceADAPTER", "mysequence")]
    [TestCase("mysequenceADAPTERsomethingelse", "mysequence")]
    [TestCase("ADAPTERsomething", "")]
    [TestCase("cccccADAPTERgggggADAPTERttttt", "ccccc")]
    public void Guide_RegularThreePrimeAdapter(string read, string expected)
        => Assert.That(GuideTrim(AdapterType.Back, "ADAPTER", read), Is.EqualTo(expected));

    [TestCase("ADAPTERmysequence", "mysequence")]
    [TestCase("DAPTERmysequence", "mysequence")]
    [TestCase("TERmysequence", "mysequence")]
    [TestCase("somethingADAPTERmysequence", "mysequence")]
    [TestCase("somethingADAPTER", "")]
    [TestCase("cccccADAPTERgggggADAPTERttttt", "gggggADAPTERttttt")]
    public void Guide_RegularFivePrimeAdapter(string read, string expected)
        => Assert.That(GuideTrim(AdapterType.Front, "ADAPTER", read), Is.EqualTo(expected));

    [Test]
    public void Guide_AnchoredFivePrime_FullAdapterAtStart_AndShortReadIsNotFound()
    {
        Assert.That(GuideTrim(AdapterType.AnchoredFront, "ADAPTER", "ADAPTERsomething"), Is.EqualTo("something"));
        // "If the read happens to be shorter than the adapter, partial occurrences such as ADAPT are not found."
        Assert.That(GuideTrim(AdapterType.AnchoredFront, "ADAPTER", "ADAPT"), Is.EqualTo("ADAPT"));
    }

    [Test]
    public void Guide_AnchoredFivePrime_IndelsRelaxTheFullMatchRequirement()
    {
        // "BADAPTERsomething: the B is an insertion; ADAPTE: the missing R is a deletion — assuming the maximum error rate is sufficiently high"
        var a = new[] { new AdapterSpec("ADAPTER", AdapterType.AnchoredFront) };
        var r = TrimAdapters(new[] { "BADAPTERsomething", "ADAPTE" }, a, errorRate: 0.2, adapterWildcards: false);
        Assert.That(r[0].Sequence, Is.EqualTo("something"));
        Assert.That(r[1].Sequence, Is.EqualTo(""));
        // "--no-indels disallows insertions and deletions entirely"
        var n = TrimAdapters(new[] { "BADAPTERsomething", "ADAPTE" }, a, errorRate: 0.2, indels: false, adapterWildcards: false);
        Assert.That(n[0].Sequence, Is.EqualTo("BADAPTERsomething"));
        Assert.That(n[1].Sequence, Is.EqualTo("ADAPTE"));
    }

    [TestCase("mysequenceADAP", "mysequenceADAP")]
    [TestCase("mysequenceADAPTER", "mysequence")]
    [TestCase("mysequenceADAPTERsomethingelse", "mysequenceADAPTERsomethingelse")]
    public void Guide_AnchoredThreePrime_OnlyTheFullSuffixIsTrimmed(string read, string expected)
        => Assert.That(GuideTrim(AdapterType.AnchoredBack, "ADAPTER", read), Is.EqualTo(expected));

    [TestCase("mysequenceADAP", "mysequence")]
    [TestCase("mysequenceADAPTER", "mysequence")]
    [TestCase("mysequenceADAPTERsomethingelse", "mysequenceADAPTERsomethingelse")]
    public void Guide_NonInternalThreePrime_ADAPTERX(string read, string expected)
        => Assert.That(GuideTrim(AdapterType.NonInternalBack, "ADAPTER", read), Is.EqualTo(expected));

    [TestCase("APTERmysequence", "mysequence")]
    [TestCase("ADAPTERmysequence", "mysequence")]
    [TestCase("somethingelseADAPTERmysequence", "somethingelseADAPTERmysequence")]
    public void Guide_NonInternalFivePrime_XADAPTER(string read, string expected)
        => Assert.That(GuideTrim(AdapterType.NonInternalFront, "ADAPTER", read), Is.EqualTo(expected));

    [TestCase("MYSEQUENCEADAPTERSOMETHING", "MYSEQUENCE")]
    [TestCase("MYSEQUENCEADAPTER", "MYSEQUENCE")]
    [TestCase("MYSEQUENCEADAP", "MYSEQUENCE")]
    [TestCase("MADAPTER", "M")]
    [TestCase("ADAPTERMYSEQUENCE", "MYSEQUENCE")]
    [TestCase("PTERMYSEQUENCE", "MYSEQUENCE")]
    [TestCase("TERMYSEQUENCE", "MYSEQUENCE")]
    public void Guide_FiveOrThreePrimeAdapter_B(string read, string expected)
        => Assert.That(GuideTrim(AdapterType.Anywhere, "ADAPTER", read), Is.EqualTo(expected));

    [Test]
    public void Guide_Times_RepeatedAnchoredFivePrimeAdapter_IsRemovedFiveTimes()
    {
        // "cutadapt -g ^ADAPTER -n 5": ADAPTERADAPTERADAPTERmysequence -> mysequence; a single round removes only one copy
        Assert.That(GuideTrim(AdapterType.AnchoredFront, "ADAPTER", "ADAPTERADAPTERADAPTERmysequence", times: 5), Is.EqualTo("mysequence"));
        Assert.That(GuideTrim(AdapterType.AnchoredFront, "ADAPTER", "ADAPTERADAPTERADAPTERmysequence"), Is.EqualTo("ADAPTERADAPTERmysequence"));
    }

    [Test]
    public void Guide_Errors_SubstitutionDeletionInsertionAreFound_AndErrorRateIsErrorsOverMatchedAdapterLength()
    {
        // "ADABTER (1 mismatch), ADAPTR (1 deletion), ADAPPTER (1 insertion)" with an appropriate error tolerance (7 bases: 1/7 = 0.143)
        var a = new[] { new AdapterSpec("ADAPTER", AdapterType.Back) };
        foreach (var read in new[] { "xxxxxADABTER", "xxxxxADAPTR", "xxxxxADAPPTER" })
            Assert.That(TrimAdapters(new[] { read }, a, errorRate: 0.15, adapterWildcards: false)[0].Sequence, Is.EqualTo("xxxxx"), read);
        // "a match of length 8 containing 1 error has an error rate of 0.125: not found at 0.1; length 10 with 1 error = 0.1: found"
        var eight = new[] { new AdapterSpec("ACGTACGT", AdapterType.Back) };
        Assert.That(TrimAdapters(new[] { "TTTTTTTACGTACGA" }, eight)[0].Sequence, Is.EqualTo("TTTTTTTACGTACGA"));
        var ten = new[] { new AdapterSpec("ACGTACGTAC", AdapterType.Back) };
        Assert.That(TrimAdapters(new[] { "TTTTTTTACGTACGTAT" }, ten)[0].Sequence, Is.EqualTo("TTTTTTT"));
    }

    [Test]
    public void Guide_NWildcards_AreSkippedWhenComputingTheErrorRate()
    {
        // "ACGTACNNNNNNNNGTACGT has 12 non-N characters: at -e 0.1 only one error is allowed (12 * 0.1 = 1.2 -> 1)"
        var a = new[] { new AdapterSpec("ACGTACNNNNNNNNGTACGT", AdapterType.Back) };
        string one = "TTTTT" + "ACGTACAAAAAAAAGTACGA";                                       // 1 mismatch in the last base
        string two = "TTTTT" + "ACGTACAAAAAAAAGTACAA";                                       // 2 mismatches
        Assert.That(TrimAdapters(new[] { one }, a)[0].Sequence, Is.EqualTo("TTTTT"));
        Assert.That(TrimAdapters(new[] { two }, a)[0].Sequence, Is.EqualTo(two));
    }

    [Test]
    public void Guide_MinimumOverlap_ShorterPartialAdapterIsNotTrimmed()
    {
        // "If a read contains a partial adapter sequence shorter than the minimum overlap length, no match will be found" (default 3)
        Assert.That(TrimAdapters(new[] { "TTTTTAC" }, new[] { new AdapterSpec("ACGTACGT") })[0].Sequence, Is.EqualTo("TTTTTAC"));
        Assert.That(TrimAdapters(new[] { "TTTTTACG" }, new[] { new AdapterSpec("ACGTACGT") })[0].Sequence, Is.EqualTo("TTTTT"));
        Assert.That(TrimAdapters(new[] { "TTTTTAC" }, new[] { new AdapterSpec("ACGTACGT") }, minOverlap: 2)[0].Sequence, Is.EqualTo("TTTTT"));
    }

    [Test]
    public void Guide_Anywhere_PartialAtTheNormallyForbiddenEndGivesEmptyRead_ForRegularBackAdapterItIsNotFound()
    {
        // "-a ADAPTER is not found when partial at the 5' end (APTERmysequence); -b finds it" (and then removes it as a 5' adapter)
        Assert.That(GuideTrim(AdapterType.Back, "ADAPTER", "APTERmysequence"), Is.EqualTo("APTERmysequence"));
        Assert.That(GuideTrim(AdapterType.Anywhere, "ADAPTER", "APTERmysequence"), Is.EqualTo("mysequence"));
        // 5' adapter, partial at the 3' end (mysequenceADAPT): not found by -g
        Assert.That(GuideTrim(AdapterType.Front, "ADAPTER", "mysequenceADAPT"), Is.EqualTo("mysequenceADAPT"));
    }

    [Test]
    public void Guide_MultipleAdapters_BestScoreWins_TieGoesToTheFirstAdapter()
    {
        // "Among the remaining matches, the one with the largest alignment score is chosen. If there is a tie, the first adapter wins."
        var specs = new[] { new AdapterSpec("ACGTACGT"), new AdapterSpec("TTTTACGTACGTAC") };
        // second adapter's 12-base full match (score 12) beats the first adapter's 8-base match (score 8)
        string read = "GGGGGTTTTACGTACGTAC";
        var r = TrimAdapters(new[] { read }, specs)[0];
        Assert.That(r.Matches.Single().AdapterIndex, Is.EqualTo(1));
        Assert.That(r.Sequence, Is.EqualTo("GGGGG"));
        // identical adapters: tie -> first
        var tie = TrimAdapters(new[] { "GGGGGACGTACGT" }, new[] { new AdapterSpec("ACGTACGT"), new AdapterSpec("ACGTACGT") })[0];
        Assert.That(tie.Matches.Single().AdapterIndex, Is.EqualTo(0));
    }

    [Test]
    public void Rightmost_PicksTheLastOccurrence()
    {
        // cutadapt guide "ACGT;rightmost": leftmost is the default; 5.2 supports rightmost for 3' adapters too
        string read = "cccccACGTAgggggACGTAttttt";
        var back = TrimAdapters(new[] { read }, new[] { new AdapterSpec("ACGTA", AdapterType.Back, Rightmost: true) })[0];
        Assert.That(back.Sequence, Is.EqualTo("cccccACGTAggggg"));
        var front = TrimAdapters(new[] { read }, new[] { new AdapterSpec("ACGTA", AdapterType.Front, Rightmost: true) })[0];
        Assert.That(front.Sequence, Is.EqualTo("ttttt"));
    }

    [Test]
    public void ErrorCount_AboveOne_IsConvertedPerAdapterToARate()
    {
        // guide: "with an adapter of length 10, using -e 2 will set the maximum error rate to 0.2"
        var a = new[] { new AdapterSpec("ACGTACGTAC", AdapterType.Back) };
        Assert.That(TrimAdapters(new[] { "TTTTTAGGTACGGAC" }, a, errorRate: 2)[0].Sequence, Is.EqualTo("TTTTT"));
        Assert.That(TrimAdapters(new[] { "TTTTTAGGTAAGGAC" }, a, errorRate: 2)[0].Sequence, Is.EqualTo("TTTTTAGGTAAGGAC"));
    }

    [Test]
    public void DefaultsAreCutadapts_E01_O3_Times1_IndelsOn_AdapterWildcardsOn_ReadWildcardsOff()
    {
        // read N does not match an ACGT adapter base (cutadapt: read wildcards off by default); adapter N matches any base.
        var plain = new[] { new AdapterSpec("ACGTACGTAC") };
        // two read N = two errors in 10 adapter bases (0.2 > 0.1): not found; with --match-read-wildcards they match: found
        Assert.That(TrimAdapters(new[] { "TTTTTACNTNCGTAC" }, plain)[0].Sequence, Is.EqualTo("TTTTTACNTNCGTAC"));
        Assert.That(TrimAdapters(new[] { "TTTTTACNTNCGTAC" }, plain, readWildcards: true)[0].Sequence, Is.EqualTo("TTTTT"));
        // one read N is one error in 10 bases (0.1): still found, with score 9 - 1 = 8
        Assert.That(FindAdapterMatch("TTTTTACGTNCGTAC", plain)!.Value.Score, Is.EqualTo(8));
        var wild = new[] { new AdapterSpec("ACGTNCGTAC") };
        Assert.That(TrimAdapters(new[] { "TTTTTACGTGCGTAC" }, wild)[0].Sequence, Is.EqualTo("TTTTT"));
        // IUPAC R = A/G
        Assert.That(TrimAdapters(new[] { "TTTTTACGTGCGTAC" }, new[] { new AdapterSpec("ACGTRCGTAC") })[0].Sequence, Is.EqualTo("TTTTT"));
        // U is T, I is N in the adapter; reads are upper-cased for comparison, input case is kept in the output
        Assert.That(TrimAdapters(new[] { "ttttacgtacgu".Replace('u', 't') }, new[] { new AdapterSpec("ACGUACGU") })[0].Sequence, Is.EqualTo("tttt"));
    }

    [Test]
    public void ActionNone_ReportsTheMatchAndKeepsTheRead()
    {
        var r = TrimAdapters(new[] { "TTTTTACGTACGTAC" }, new[] { new AdapterSpec("ACGTACGTAC") }, action: AdapterAction.None)[0];
        Assert.That(r.Sequence, Is.EqualTo("TTTTTACGTACGTAC"));
        Assert.That(r.Matches.Single(), Is.EqualTo(new AdapterMatch(0, AdapterType.Back, false, 5, 15, 0, 10, 10, 0)));
    }

    [Test]
    public void FindAdapterMatch_ReturnsIntervalsScoreAndErrors()
    {
        var m = FindAdapterMatch("TTTTTACGTACGTAC", new[] { new AdapterSpec("ACGTACGTAC") });
        Assert.That(m, Is.EqualTo(new AdapterMatch(0, AdapterType.Back, false, 5, 15, 0, 10, 10, 0)));
        // 1 mismatch: score 9 - 1 = 8, errors 1 (10 aligned bases, rate 0.1)
        var mm = FindAdapterMatch("TTTTTACGTACGTAG", new[] { new AdapterSpec("ACGTACGTAC") });
        Assert.That(mm, Is.EqualTo(new AdapterMatch(0, AdapterType.Back, false, 5, 15, 0, 10, 8, 1)));
        Assert.That(FindAdapterMatch("TTTTTTTTTTT", new[] { new AdapterSpec("ACGTACGTAC") }), Is.Null);
    }

    [Test]
    public void Parse_FollowsCutadaptPlacementNotation()
    {
        Assert.That(AdapterSpec.Parse("ACGT", fivePrime: false), Is.EqualTo(new AdapterSpec("ACGT", AdapterType.Back)));
        Assert.That(AdapterSpec.Parse("ACGTX", false).Type, Is.EqualTo(AdapterType.NonInternalBack));
        Assert.That(AdapterSpec.Parse("ACGT$", false).Type, Is.EqualTo(AdapterType.AnchoredBack));
        Assert.That(AdapterSpec.Parse("ACGT", true).Type, Is.EqualTo(AdapterType.Front));
        Assert.That(AdapterSpec.Parse("XACGT", true), Is.EqualTo(new AdapterSpec("ACGT", AdapterType.NonInternalFront)));
        Assert.That(AdapterSpec.Parse("^ACGT", true), Is.EqualTo(new AdapterSpec("ACGT", AdapterType.AnchoredFront)));
        Assert.That(AdapterSpec.Parse("N{3}ACGT", false).Sequence, Is.EqualTo("NNNACGT"));
        Assert.Throws<ArgumentException>(() => AdapterSpec.Parse("ACGT$", true));
        Assert.Throws<ArgumentException>(() => AdapterSpec.Parse("^ACGT", false));
        Assert.Throws<ArgumentException>(() => AdapterSpec.Parse("^ACGTX", true));
        Assert.Throws<ArgumentException>(() => AdapterSpec.Parse("^ACGT", true, minOverlap: 4));
        Assert.Throws<ArgumentException>(() => AdapterSpec.Parse("ACGTX", false, rightmost: true));
    }

    [Test]
    public void Validation_RejectsTheInputsCutadaptRejects()
    {
        var ok = new[] { new AdapterSpec("ACGT") };
        Assert.Throws<ArgumentNullException>(() => TrimAdapters(null!, ok));
        Assert.Throws<ArgumentNullException>(() => TrimAdapters(new[] { "A" }, null!));
        Assert.Throws<ArgumentOutOfRangeException>(() => TrimAdapters(new[] { "A" }, ok, minOverlap: 0));   // cli.py: overlap must be at least 1
        Assert.Throws<ArgumentOutOfRangeException>(() => TrimAdapters(new[] { "A" }, ok, errorRate: -0.1));
        Assert.Throws<ArgumentOutOfRangeException>(() => TrimAdapters(new[] { "A" }, ok, times: 0));
        Assert.Throws<ArgumentException>(() => TrimAdapters(new[] { "A" }, new[] { new AdapterSpec("") }));
        Assert.Throws<ArgumentException>(() => TrimAdapters(new[] { "A" }, new[] { new AdapterSpec("ACGZ") }));   // not an IUPAC code
        Assert.Throws<ArgumentException>(() => TrimAdapters(new[] { "A" }, new[] { new AdapterSpec("NNN") }));     // only N wildcards
        Assert.Throws<ArgumentException>(() => TrimAdapters(new[] { "A" }, new[] { new AdapterSpec("ACGT", AdapterType.AnchoredFront, MinOverlap: 3) }));
        Assert.Throws<ArgumentException>(() => TrimAdapters(new[] { "AĀ" }, ok));
        Assert.That(TrimAdapters(Array.Empty<string>(), ok), Is.Empty);
        Assert.That(TrimAdapters(new[] { "" }, ok)[0].Sequence, Is.EqualTo(""));
    }
}
