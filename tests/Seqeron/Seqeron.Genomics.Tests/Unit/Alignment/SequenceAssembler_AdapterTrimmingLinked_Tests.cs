// ASSEMBLY-TRIM-001 R3-WP9 — cutadapt linked adapters, --revcomp, --action trim/retain/mask/lowercase/crop/none, adapter notation and FASTA lists
// Evidence: docs/Evidence/ASSEMBLY-TRIM-001-Evidence.md (R3-WP9 addendum); TestSpec: tests/TestSpecs/ASSEMBLY-TRIM-001.md
// Source: cutadapt src/cutadapt/{parser,adapters,modifiers,cli,predicates}.py + doc/guide.rst, dnaio _core.pyx/_conversions.h (read as text).
// Oracle: tools/review/oracles/B10/adapter_trim_oracle.py (independent transcription); 520 generated cases embedded as
//         TestData/Assembly/adapter_trim_oracle_r3wp9.jsonl (notation parsing + matching + actions + revcomp end to end).

using System.Reflection;
using System.Text.Json;
using static Seqeron.Genomics.Alignment.SequenceAssembler;

namespace Seqeron.Genomics.Tests.Unit.Alignment;

[TestFixture]
public class SequenceAssembler_AdapterTrimmingLinked_Tests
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

    private static AdapterOption OptionOf(string s) => s switch { "back" => AdapterOption.Back, "front" => AdapterOption.Front, _ => AdapterOption.Anywhere };

    private static AdapterAction ActionOf(string s) => s switch
    {
        "trim" => AdapterAction.Trim, "retain" => AdapterAction.Retain, "mask" => AdapterAction.Mask,
        "lowercase" => AdapterAction.Lowercase, "crop" => AdapterAction.Crop, _ => AdapterAction.None,
    };

    private static IReadOnlyList<IAdapterSpec> Parse(string text, AdapterOption option = AdapterOption.Back)
        => ParseAdapters(text, option);

    private static string Trim(string read, string adapter, AdapterOption option = AdapterOption.Back, AdapterAction action = AdapterAction.Trim,
        int times = 1, bool wildcards = false, bool revcomp = false)
        => TrimAdapters(new[] { read }, Parse(adapter, option), adapterWildcards: wildcards, times: times, action: action, reverseComplement: revcomp)[0].Sequence;

    [Test]
    public void TrimAdapters_MatchesCutadaptOracle_On520NotationActionRevcompCases()
    {
        var rows = ResourceRows("adapter_trim_oracle_r3wp9.jsonl").ToList();
        Assert.That(rows.Count, Is.GreaterThanOrEqualTo(300));
        int withMatch = 0, linked = 0, rc = 0, rejected = 0;
        foreach (var c in rows)
        {
            var o = c.GetProperty("options");
            var files = c.GetProperty("files").EnumerateObject().ToDictionary(p => p.Name, p => p.Value.GetString()!);
            string context = c.ToString();
            Func<IReadOnlyList<IAdapterSpec>> build = () => c.GetProperty("specs").EnumerateArray()
                .SelectMany(s => ParseAdapters(s.GetProperty("text").GetString()!, OptionOf(s.GetProperty("option").GetString()!), p => files[p]))
                .ToList();
            Func<IReadOnlyList<AdapterTrimmedRead>> run = () => TrimAdapters(new[] { c.GetProperty("read").GetString()! }, build(),
                o.GetProperty("errorRate").GetDouble(), o.GetProperty("minOverlap").GetInt32(), o.GetProperty("times").GetInt32(),
                o.GetProperty("indels").GetBoolean(), o.GetProperty("adapterWildcards").GetBoolean(), o.GetProperty("readWildcards").GetBoolean(),
                ActionOf(o.GetProperty("action").GetString()!), o.GetProperty("revcomp").GetBoolean());
            if (c.TryGetProperty("error", out _))
            {
                Assert.Catch<ArgumentException>(() => run(), context);
                rejected++;
                continue;
            }

            var got = run()[0];
            Assert.That(got.Sequence, Is.EqualTo(c.GetProperty("sequence").GetString()), context);
            Assert.That(got.ReverseComplemented, Is.EqualTo(c.GetProperty("reverseComplemented").GetBoolean()), context);
            var want = c.GetProperty("matches").EnumerateArray().ToList();
            Assert.That(got.Matches, Has.Count.EqualTo(want.Count), context);
            for (int i = 0; i < want.Count; i++)
            {
                var w = want[i];
                var m = got.Matches[i];
                Assert.That(m.AdapterIndex, Is.EqualTo(w.GetProperty("adapter").GetInt32()), context);
                Assert.That(m.Score, Is.EqualTo(w.GetProperty("score").GetInt32()), context);
                Assert.That(m.Errors, Is.EqualTo(w.GetProperty("errors").GetInt32()), context);
                if (w.GetProperty("type").GetString() == "linked")
                {
                    linked++;
                    Assert.That(m.Type, Is.EqualTo(AdapterType.Linked), context);
                    var parts = w.GetProperty("parts").EnumerateArray().ToList();
                    Assert.That(m.Parts!, Has.Count.EqualTo(parts.Count), context);
                    for (int p = 0; p < parts.Count; p++)
                    {
                        Assert.That(m.Parts![p].ReadStart, Is.EqualTo(parts[p].GetProperty("rstart").GetInt32()), context);
                        Assert.That(m.Parts![p].ReadStop, Is.EqualTo(parts[p].GetProperty("rstop").GetInt32()), context);
                        Assert.That(m.Parts![p].AdapterStart, Is.EqualTo(parts[p].GetProperty("astart").GetInt32()), context);
                        Assert.That(m.Parts![p].AdapterStop, Is.EqualTo(parts[p].GetProperty("astop").GetInt32()), context);
                        Assert.That(m.Parts![p].Score, Is.EqualTo(parts[p].GetProperty("score").GetInt32()), context);
                    }

                    Assert.That(m.Parts!.Count > 0 && m.Parts![0].Removed5Prime ? 1 : 0, Is.EqualTo(w.GetProperty("nfront").GetInt32()), context);
                }
                else
                {
                    Assert.That(m.ReadStart, Is.EqualTo(w.GetProperty("rstart").GetInt32()), context);
                    Assert.That(m.ReadStop, Is.EqualTo(w.GetProperty("rstop").GetInt32()), context);
                    Assert.That(m.AdapterStart, Is.EqualTo(w.GetProperty("astart").GetInt32()), context);
                    Assert.That(m.AdapterStop, Is.EqualTo(w.GetProperty("astop").GetInt32()), context);
                }
            }

            if (want.Count > 0) withMatch++;
            if (got.ReverseComplemented) rc++;
        }

        Assert.Multiple(() =>
        {
            Assert.That(withMatch, Is.GreaterThanOrEqualTo(150));
            Assert.That(linked, Is.GreaterThanOrEqualTo(60));
            Assert.That(rc, Is.GreaterThanOrEqualTo(30));
            Assert.That(rejected, Is.GreaterThanOrEqualTo(1));
        });
    }

    // ---- doc/guide.rst "Linked adapters" worked example (literal FIRST contains I which cutadapt turns into N, so FARST is used) ----
    [Test]
    public void LinkedAdapter_GuideExample_AnchoredFiveRequired_ThreePrimeOptional()
    {
        var reads = new[] { "FARSTmysequenceSECONDextrabases", "FARSTmysequenceSEC", "FARSTmyseque", "anotherreadSECOND" };
        var result = TrimAdapters(reads, Parse("^FARST...SECOND"), adapterWildcards: false);
        Assert.That(result.Select(r => r.Sequence), Is.EqualTo(new[] { "mysequence", "mysequence", "myseque", "anotherreadSECOND" }));
        Assert.Multiple(() =>
        {
            Assert.That(result[0].Matches.Single().Type, Is.EqualTo(AdapterType.Linked));
            Assert.That(result[0].Matches.Single().Parts, Has.Count.EqualTo(2));
            Assert.That(result[2].Matches.Single().Parts, Has.Count.EqualTo(1), "only the 5' adapter was found");
            Assert.That(result[3].Matches, Is.Empty, "required anchored 5' adapter missing: not even the 3' adapter is searched");
        });
    }

    [Test]
    public void LinkedAdapter_RequiredFlags_DashA_DashG_AndOverrides()
    {
        // -a: only anchored/non-internal parts are required; -g: both; ;required / ;optional override
        var a = (LinkedAdapterSpec)Parse("^AAAA...CCCC", AdapterOption.Back).Single();
        Assert.That((a.FrontRequired, a.BackRequired, a.Front.Type, a.Back.Type), Is.EqualTo((true, false, AdapterType.AnchoredFront, AdapterType.Back)));
        var a2 = (LinkedAdapterSpec)Parse("AAAA...CCCC$", AdapterOption.Back).Single();
        Assert.That((a2.FrontRequired, a2.BackRequired, a2.Back.Type), Is.EqualTo((false, true, AdapterType.AnchoredBack)));
        var g = (LinkedAdapterSpec)Parse("AAAA...CCCC", AdapterOption.Front).Single();
        Assert.That((g.FrontRequired, g.BackRequired), Is.EqualTo((true, true)));
        var opt = (LinkedAdapterSpec)Parse("^AAAA;optional...CCCC", AdapterOption.Back).Single();
        Assert.That(opt.FrontRequired, Is.False);
        var req = (LinkedAdapterSpec)Parse("AAAA...CCCC;required", AdapterOption.Back).Single();
        Assert.That((req.FrontRequired, req.BackRequired), Is.EqualTo((false, true)));
        var name = (LinkedAdapterSpec)Parse("nm=AAAA;min_overlap=5...CCCC;e=0.2", AdapterOption.Back).Single();
        Assert.Multiple(() =>
        {
            Assert.That(name.Name, Is.EqualTo("nm"));
            Assert.That(name.Front.MinOverlap, Is.EqualTo(4), "min_overlap=5 is capped at the adapter length (parser.py)");
            Assert.That(name.Back.ErrorRate, Is.EqualTo(0.2));
        });
        // -g: both required, so a read with only the 3' adapter stays untouched; the same read is trimmed by -a with a non-anchored 5' adapter
        const string read = "TTTTCCCCGGGG";
        Assert.That(Trim(read, "ACGTACGT...CCCC", AdapterOption.Front, wildcards: true), Is.EqualTo(read));
        Assert.That(Trim(read, "ACGTACGT...CCCC", AdapterOption.Back, wildcards: true), Is.EqualTo("TTTT"));
    }

    [Test]
    public void LinkedAdapter_HalfAndNoMatchRules()
    {
        // 3' only (5' optional): trimmed; neither adapter: untouched; 3' required and missing: untouched even though 5' occurs
        Assert.That(Trim("GGGGACGTACGTTTTTTTTT", "ACGTACGTAA...CCCCCCCC", AdapterOption.Back, wildcards: true), Is.EqualTo("GGGGACGTACGTTTTTTTTT"));
        Assert.That(Trim("TTTTTTTTCCCCCCCCGG", "ACGTACGT...CCCCCCCC", AdapterOption.Back, wildcards: true), Is.EqualTo("TTTTTTTT"));
        Assert.That(Trim("ACGTACGTTTTTTTTTGG", "ACGTACGT...CCCCCCCC$", AdapterOption.Back, wildcards: true), Is.EqualTo("ACGTACGTTTTTTTTTGG"));
        Assert.That(Trim("ACGTACGTTTTTTTTTCCCCCCCC", "ACGTACGT...CCCCCCCC$", AdapterOption.Back, wildcards: true), Is.EqualTo("TTTTTTTT"));
    }

    [Test]
    public void Actions_RetainMaskLowercaseCropNone_OnThreePrimeAdapter()
    {
        const string read = "mysequenceADAPTERsomething";
        Assert.Multiple(() =>
        {
            Assert.That(Trim(read, "ADAPTER"), Is.EqualTo("mysequence"));
            Assert.That(Trim(read, "ADAPTER", action: AdapterAction.Retain), Is.EqualTo("mysequenceADAPTER"));
            Assert.That(Trim(read, "ADAPTER", action: AdapterAction.Mask), Is.EqualTo("mysequence" + new string('N', 16)));
            Assert.That(Trim(read, "ADAPTER", action: AdapterAction.Lowercase), Is.EqualTo("MYSEQUENCEadaptersomething"));
            Assert.That(Trim(read, "ADAPTER", action: AdapterAction.Crop), Is.EqualTo("ADAPTER"));
            Assert.That(Trim(read, "ADAPTER", action: AdapterAction.None), Is.EqualTo(read));
            // 5' adapter
            Assert.That(Trim("somethingADAPTERmysequence", "ADAPTER", AdapterOption.Front, AdapterAction.Retain), Is.EqualTo("ADAPTERmysequence"));
            Assert.That(Trim("somethingADAPTERmysequence", "ADAPTER", AdapterOption.Front, AdapterAction.Mask), Is.EqualTo(new string('N', 16) + "mysequence"));
            Assert.That(Trim("somethingADAPTERmysequence", "ADAPTER", AdapterOption.Front, AdapterAction.Crop), Is.EqualTo("ADAPTER"));
            // a read without a match: unchanged, except lowercase which upper-cases the read first (modifiers.py)
            Assert.That(Trim("acgtnnnn", "GGGGGGGG", action: AdapterAction.Lowercase, wildcards: true), Is.EqualTo("ACGTNNNN"));
            Assert.That(Trim("acgtnnnn", "GGGGGGGG", action: AdapterAction.Mask, wildcards: true), Is.EqualTo("acgtnnnn"));
        });
    }

    [Test]
    public void Actions_LinkedAdapter_RetainKeepsBothAdapters_MaskMarksOutside()
    {
        var spec = Parse("^FARST...SECOND");
        const string read = "FARSTmysequenceSECONDextrabases";
        Assert.Multiple(() =>
        {
            Assert.That(TrimAdapters(new[] { read }, spec, adapterWildcards: false, action: AdapterAction.Retain)[0].Sequence, Is.EqualTo("FARSTmysequenceSECOND"));
            Assert.That(TrimAdapters(new[] { read }, spec, adapterWildcards: false, action: AdapterAction.Mask)[0].Sequence,
                Is.EqualTo(new string('N', 5) + "mysequence" + new string('N', 16)));
            Assert.That(TrimAdapters(new[] { read }, spec, adapterWildcards: false, action: AdapterAction.Lowercase)[0].Sequence,
                Is.EqualTo("farst" + "MYSEQUENCE" + "secondextrabases"));
            Assert.Throws<ArgumentException>(() => TrimAdapters(new[] { read }, spec, adapterWildcards: false, action: AdapterAction.Crop));
        });
    }

    [Test]
    public void Actions_RetainAndCrop_RejectTimesAboveOne_NoneReportsAllRounds()
    {
        var spec = Parse("^ADAPTER", AdapterOption.Front);
        Assert.Throws<ArgumentException>(() => TrimAdapters(new[] { "ADAPTERmysequence" }, spec, times: 2, action: AdapterAction.Retain));
        Assert.Throws<ArgumentException>(() => TrimAdapters(new[] { "ADAPTERmysequence" }, spec, times: 2, action: AdapterAction.Crop));
        // cutadapt AdapterCutter.match_and_trim keeps searching the trimmed copy for all rounds also with action=None (regression of R3-WP5: broke after round 1)
        var r = TrimAdapters(new[] { "ADAPTERADAPTERADAPTERmysequence" }, spec, times: 5, adapterWildcards: false, action: AdapterAction.None)[0];
        Assert.That(r.Sequence, Is.EqualTo("ADAPTERADAPTERADAPTERmysequence"));
        Assert.That(r.Matches, Has.Count.EqualTo(3));
        // mask with several rounds: start offsets add up (adapters.py remainder)
        Assert.That(TrimAdapters(new[] { "ADAPTERADAPTERADAPTERmysequence" }, spec, times: 5, adapterWildcards: false, action: AdapterAction.Mask)[0].Sequence,
            Is.EqualTo(new string('N', 21) + "mysequence"));
    }

    [Test]
    public void Revcomp_ChoosesBetterOrientation_IupacAwareCaseKept()
    {
        // the adapter occurs reverse-complemented: ACGTTGCA -> TGCAACGT; reverse complement of the read is trimmed and returned
        const string adapter = "CCCCAAAATTTT";
        string rcAdapter = "AAAATTTTGGGG";
        string read = rcAdapter + "GGATCCATG";
        var forward = TrimAdapters(new[] { read }, Parse(adapter), adapterWildcards: true);
        Assert.That(forward[0].Matches, Is.Empty);
        var both = TrimAdapters(new[] { read }, Parse(adapter), adapterWildcards: true, reverseComplement: true)[0];
        Assert.Multiple(() =>
        {
            Assert.That(both.ReverseComplemented, Is.True);
            Assert.That(both.Sequence, Is.EqualTo("CATGGATCC"), "3' adapter removed from the reverse-complemented read");
            Assert.That(both.Matches, Has.Count.EqualTo(1));
        });
        // original orientation preferred on a tie / better forward match; no match anywhere: original read returned
        var fwd = TrimAdapters(new[] { "GGATCCATG" + adapter }, Parse(adapter), reverseComplement: true)[0];
        Assert.That((fwd.ReverseComplemented, fwd.Sequence), Is.EqualTo((false, "GGATCCATG")));
        var none = TrimAdapters(new[] { "ggatccatg" }, Parse(adapter), reverseComplement: true)[0];
        Assert.That((none.ReverseComplemented, none.Sequence, none.Matches.Count), Is.EqualTo((false, "ggatccatg", 0)));
        // dnaio NUCLEOTIDE_COMPLEMENTS (oracle revcomp): IUPAC complements (R<->Y, K<->M, B<->V, D<->H, N S W fixed), U -> A, case kept
        var table = TrimAdapters(new[] { "awsnbdhvkmryncgtAWSNBDHVKMRYGGGGTTTTT" }, Parse("AAAAACCCC", AdapterOption.Front), action: AdapterAction.None, reverseComplement: true)[0];
        Assert.That((table.ReverseComplemented, table.Sequence), Is.EqualTo((true, "AAAAACCCCRYKMBDHVNSWTacgnrykmbdhvnswt")));
    }

    [Test]
    public void Parser_NameParametersBracesAndEllipsis()
    {
        var s = (AdapterSpec)Parse("nm=AC{3}GT;e=0.2;o=2;noindels;rightmost").Single();
        Assert.That((s.Name, s.Sequence, s.ErrorRate, s.MinOverlap, s.Indels, s.Rightmost, s.Type), Is.EqualTo(("nm", "ACCCGT", (double?)0.2, (int?)2, (bool?)false, true, AdapterType.Back)));
        Assert.That(ExpandBraces("TGA{5}CT"), Is.EqualTo("TGAAAAACT"));
        // -a ADAPTER... is a 5' adapter; -a ...ADAPTER a 3' adapter; -g ADAPTER... a 5' adapter; -g ...ADAPTER and -b A...B are errors
        Assert.That(((AdapterSpec)Parse("ACGT...", AdapterOption.Back).Single()).Type, Is.EqualTo(AdapterType.Front));
        Assert.That(((AdapterSpec)Parse("...ACGT", AdapterOption.Back).Single()).Type, Is.EqualTo(AdapterType.Back));
        Assert.That(((AdapterSpec)Parse("ACGT...", AdapterOption.Front).Single()).Type, Is.EqualTo(AdapterType.Front));
        Assert.Multiple(() =>
        {
            Assert.Throws<ArgumentException>(() => Parse("...ACGT", AdapterOption.Front));
            Assert.Throws<ArgumentException>(() => Parse("AAAA...CCCC", AdapterOption.Anywhere));
            Assert.Throws<ArgumentException>(() => Parse("^ACGT;min_overlap=3"));
            Assert.Throws<ArgumentException>(() => Parse("^ACGT$", AdapterOption.Back));
            Assert.Throws<ArgumentException>(() => Parse("ACGT;bogus=1"));
            Assert.Throws<ArgumentException>(() => Parse("ACGT;e=0.1;max_errors=0.2"));
            Assert.Throws<ArgumentException>(() => Parse("ACGT;optional;required"));
            Assert.Throws<ArgumentException>(() => Parse("ACGT;indels;noindels"));
            Assert.Throws<ArgumentException>(() => Parse("ACGT;required"), "'required' only within linked adapters");
            Assert.Throws<ArgumentException>(() => Parse("ACGT;e="));
            Assert.Throws<ArgumentException>(() => Parse("A{3"));
            Assert.Throws<ArgumentException>(() => Parse("{3}A"));
            Assert.Throws<ArgumentException>(() => Parse("A{20000}"));
            Assert.Throws<ArgumentException>(() => Parse("^XACGT", AdapterOption.Front));
            Assert.Throws<ArgumentException>(() => Parse("ACGT;anywhere...CCCC"), "anywhere is not a linked-adapter parameter");
        });
        // ;anywhere makes a regular 3' adapter also match partially at the 5' end, the removal side stays 3'
        Assert.That(TrimAdapters(new[] { "GTAATTTTTTTTT" }, Parse("ACGTACGTAA;anywhere"))[0].Sequence, Is.EqualTo(""), "oracle: match read 0..4 / adapter 6..10, removal after the match start");
        Assert.That(TrimAdapters(new[] { "GTAATTTTTTTTT" }, Parse("ACGTACGTAA"))[0].Sequence, Is.EqualTo("GTAATTTTTTTTT"));
    }

    [Test]
    public void FastaList_NamesParametersAndAnchoring()
    {
        const string fasta = ">adapter1 first one\nACGTACGT;min_overlap=5\n>adapter2\nAACC\nGGTT;noindels\n";
        var plain = ParseAdapters("file:a.fa;e=0.2;o=4", AdapterOption.Back, p => { Assert.That(p, Is.EqualTo("a.fa")); return fasta; }).Cast<AdapterSpec>().ToList();
        Assert.Multiple(() =>
        {
            Assert.That(plain.Select(a => a.Name), Is.EqualTo(new[] { "adapter1", "adapter2" }));
            Assert.That(plain[0].Sequence, Is.EqualTo("ACGTACGT"));
            Assert.That(plain[0].MinOverlap, Is.EqualTo(5), "adapter-specific parameter overrides the file-specific one");
            Assert.That(plain[0].ErrorRate, Is.EqualTo(0.2), "file-specific parameter overrides the global one");
            Assert.That(plain[1].Sequence, Is.EqualTo("AACCGGTT"), "multi-line records are concatenated");
            Assert.That(plain[1].MinOverlap, Is.EqualTo(4));
            Assert.That(plain[1].Indels, Is.False);
        });
        var front = ParseAdapters("^file:a.fa", AdapterOption.Front, _ => ">x\nACGT\n").Cast<AdapterSpec>().Single();
        Assert.That((front.Type, front.Name), Is.EqualTo((AdapterType.AnchoredFront, "x")));
        var back = ParseAdapters("file$:a.fa", AdapterOption.Back, _ => ">x\nACGT\n").Cast<AdapterSpec>().Single();
        Assert.That(back.Type, Is.EqualTo(AdapterType.AnchoredBack));
        Assert.Throws<ArgumentException>(() => ParseAdapters("file:a.fa", AdapterOption.Back, _ => "ACGT\n"));
        Assert.Throws<ArgumentException>(() => ParseAdapters("file:a.fa;rightmost", AdapterOption.Back, _ => ">x\nACGT\n"));
        // the best of several FASTA adapters is chosen by score, ties by order (guide.rst "Multiple adapters")
        var multi = ParseAdapters("file:m.fa", AdapterOption.Back, _ => ">a\nAAAAAAAAAA\n>b\nCCCCCCCCCC\n");
        var r = TrimAdapters(new[] { "GGGGCCCCCCCCCCTTT" }, multi)[0];
        Assert.That((r.Sequence, r.Matches.Single().AdapterIndex), Is.EqualTo(("GGGG", 1)));
    }

    [Test]
    public void FindAdapterMatch_Linked_ReturnsLinkedMatchWithRetainedInterval()
    {
        var m = FindAdapterMatch("FARSTmysequenceSECONDextrabases", Parse("^FARST...SECOND"), adapterWildcards: false);
        Assert.That(m, Is.Not.Null);
        Assert.Multiple(() =>
        {
            Assert.That(m!.Value.Type, Is.EqualTo(AdapterType.Linked));
            Assert.That((m.Value.ReadStart, m.Value.ReadStop), Is.EqualTo((0, 21)), "retained_adapter_interval: from the 5' match start to the 3' match end");
            Assert.That(m.Value.Score, Is.EqualTo(5 + 6));
            Assert.That(m.Value.Parts![1].ReadStart, Is.EqualTo(10), "3' match coordinates are relative to the read after 5' removal");
        });
        Assert.Throws<ArgumentException>(() => TrimAdapters(new[] { "ACGT" }, new IAdapterSpec[] { new AdapterSpec("ACGT", AdapterType.Linked) }));
        Assert.Throws<ArgumentException>(() => TrimAdapters(new[] { "ACGT" }, new IAdapterSpec[] { new LinkedAdapterSpec(new AdapterSpec("ACGT"), new AdapterSpec("ACGT"), false, false) }));
    }
}
