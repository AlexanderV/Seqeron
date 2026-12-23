// ONCO-FUSION-001 — Arriba stages chained on one state, and their arguments (review campaign 2026-09, B23, WP15 / A2-2, A2-3, A2-5, A2-11, A2-12, A2-14).
// The chained expected values come from EXECUTING Arriba v2.5.1 (suhrig/arriba 02bfd7d, source/, unmodified, g++ -std=c++11 -O2): 14 read-level stages, find_fusions and 28 event stages in the order of
// main() on random genomes with soft-masked FastA files read by Arriba's own load_assembly. Data: TestData/Oncology/arriba_chain_oracle.txt.gz (harness15.cpp, run15.sh, select15.py next to it),
// read by ArribaChainOracle.cs. The read alphabet and the CIGAR syntax are those of htslib (hts.c, sam.c), executed through pysam 0.24.1; codons were translated with Biopython 1.89.
// TestSpec: tests/TestSpecs/ONCO-FUSION-001.md   Evidence: docs/Evidence/ONCO-FUSION-001-Evidence.md

using System.IO.Compression;
using Seqeron.Genomics.Oncology;
using static Seqeron.Genomics.Oncology.OncologyAnalyzer;

namespace Seqeron.Genomics.Tests.Unit.Oncology;

[TestFixture]
public class OncologyAnalyzer_ArribaChain_Tests
{
    // ------------------------------------------------------------------------------------------------ the chain (A2-14)

    private static readonly Lazy<string[]> OracleLines = new(() =>
    {
        using Stream raw = typeof(OncologyAnalyzer_ArribaChain_Tests).Assembly.GetManifestResourceStream("Seqeron.Genomics.Tests.TestData.Oncology.arriba_chain_oracle.txt.gz")!;
        using var reader = new StreamReader(new GZipStream(raw, CompressionMode.Decompress));
        return reader.ReadToEnd().Split('\n');
    });

    private static string AlternatingCase(string s) => string.Concat(s.Select((c, i) => i % 3 == 0 ? char.ToLowerInvariant(c) : c));

    private static IEnumerable<TestCaseData> ChainInputs()
    {
        yield return new TestCaseData(null, null).SetName("Chain_ReferenceAsInFasta_SoftMasked");
        yield return new TestCaseData((Func<string, string>)(s => s.ToUpperInvariant()), null).SetName("Chain_ReferenceUpperCase");
        yield return new TestCaseData((Func<string, string>)(s => s.ToLowerInvariant()), (Func<string, string>)AlternatingCase).SetName("Chain_ReferenceLowerCase_ReadsMixedCase");
    }

    /// <summary>
    /// Only the initial state is read from the oracle; every stage then works on what the C# stages before it left behind. Compared after every stage: the filter of every fragment, filter, read counts,
    /// e-value, confidence and genomic breakpoints of every event and the returned number; after the last stage also the read lists of every event.
    /// </summary>
    [TestCaseSource(nameof(ChainInputs))]
    public void ChainedStages_FromTheInitialStateOnly_EqualArriba(Func<string, string>? editReference, Func<string, string>? editRead)
    {
        List<ArribaChainOracle.CaseResult> cases = ArribaChainOracle.Replay(OracleLines.Value, editReference, editRead).ToList();

        Assert.Multiple(() =>
        {
            Assert.That(cases.SelectMany(c => c.Differences).Take(20), Is.Empty);
            Assert.That(cases.Select(c => c.Stages.Count), Is.EqualTo(Enumerable.Repeat(42, 14)));
            Assert.That(cases.Sum(c => c.Comparisons), Is.EqualTo(96465));
            Assert.That(cases.Sum(c => c.Events), Is.EqualTo(705));
            Assert.That(cases.Sum(c => c.TandemDuplications), Is.EqualTo(201));
            Assert.That(cases.Sum(c => c.FinalFilters.Count(f => f == ArribaFilter.None)), Is.EqualTo(46));
        });
    }

    [Test]
    public void ChainOracle_ContainsSoftMaskedReferencesAndTheEffectsOfTheFixedStages()
    {
        HashSet<string> effects = ArribaChainOracle.Replay(OracleLines.Value).SelectMany(c => c.Effects).ToHashSet();
        Assert.Multiple(() =>
        {
            Assert.That(OracleLines.Value.Where(l => l.StartsWith("SEQ ", StringComparison.Ordinal)).Count(l => l.Split(' ')[2].Any(char.IsAsciiLetterLower)), Is.GreaterThan(14));
            Assert.That(OracleLines.Value.Count(l => l.StartsWith("LEND ", StringComparison.Ordinal)), Is.EqualTo(29), "events whose read lists grew by merging");
            Assert.That(effects, Is.SupersetOf(new[]
            {
                "MergeAdjacent", "Intronic", "Homologs", "Mismappers", "TopExpressedViralContigs", "read:Mismatches", "read:Multimappers", "read:LowEntropy", "read:None",
                "internal_tandem_duplication+", "genomic_support+", "known_fusions+", "spliced+", "isoforms+"
            }));
        });
    }

    // ------------------------------------------------------------------------------------------------ small hand-made inputs

    private static readonly ArribaGene GeneA = new() { Contig = 0, Start = 1000, End = 5000, ForwardStrand = true, IsProteinCoding = true, Id = 1, Name = "A" };
    private static readonly ArribaGene GeneB = new() { Contig = 1, Start = 1000, End = 5000, ForwardStrand = true, IsProteinCoding = true, Id = 2, Name = "B" };

    private static ArribaAlignment Alignment(bool? exonic = null, int contig = 0, int start = 100, string cigar = "10M", string sequence = "ACGTACGTAC", bool forward = true) => new()
    {
        Contig = contig, Start = start, End = start + 9, ForwardStrand = forward, Cigar = ArribaAlignment.ParseCigar(cigar), Sequence = sequence, IsExonic = exonic
    };

    private static ArribaFragment Fragment(string name, ArribaFilter filter, params bool?[] exonic) =>
        new() { Name = name, Filter = filter, Alignments = exonic.Select(e => Alignment(e)).ToArray() };

    private static ArribaFragment SplitRead(string name, ArribaFilter filter = ArribaFilter.None, bool? exonic = null) => Fragment(name, filter, exonic, exonic, exonic);

    private static ArribaFusionEvent TandemDuplication(int breakpoint1, int breakpoint2, ArribaFilter filter = ArribaFilter.None) => new()
    {
        Gene1 = GeneA, Gene2 = GeneA, Breakpoint1 = breakpoint1, Breakpoint2 = breakpoint2, Direction1 = BreakpointDirection.Upstream, Direction2 = BreakpointDirection.Downstream,
        Exonic1 = true, Exonic2 = true, Filter = filter
    };

    private static ArribaFusionEvent Translocation(int breakpoint1 = 2000, int breakpoint2 = 3000) => new()
    {
        Gene1 = GeneA, Gene2 = GeneB, Contig1 = 0, Contig2 = 1, Breakpoint1 = breakpoint1, Breakpoint2 = breakpoint2, Direction1 = BreakpointDirection.Downstream, Direction2 = BreakpointDirection.Upstream
    };

    // ------------------------------------------------------------------------------------------------ merge_adjacent (A2-2)

    // merge_adjacent_fusions.cpp: split_read1_list and split_read2_list of the adjacent tandem duplications are inserted at the end of those of the remaining event, discordant_mate_list is not.
    [Test]
    public void MergeAdjacentFusions_TandemDuplications_AppendTheReadLists()
    {
        ArribaFusionEvent kept = TandemDuplication(2000, 2050, ArribaFilter.Hairpin), other = TandemDuplication(2003, 2052, ArribaFilter.Hairpin);
        ArribaFragment[] r = Enumerable.Range(0, 6).Select(i => SplitRead("r" + i, ArribaFilter.Hairpin)).ToArray();
        ArribaFragment mate = Fragment("m", ArribaFilter.Hairpin, null, null);
        kept.SplitReadList1.AddRange([r[0], r[1]]);
        kept.SplitReadList2.Add(r[2]);
        other.SplitReadList1.Add(r[3]);
        other.SplitReadList2.Add(r[4]);
        other.DiscordantMateList.Add(mate);

        MergeAdjacentFusions([kept, other]);

        Assert.Multiple(() =>
        {
            Assert.That(kept.SplitReadList1, Is.EqualTo(new[] { r[0], r[1], r[3] }));
            Assert.That(kept.SplitReadList2, Is.EqualTo(new[] { r[2], r[4] }));
            Assert.That(kept.DiscordantMateList, Is.Empty);
            Assert.That(other.Filter, Is.EqualTo(ArribaFilter.MergeAdjacent));
            Assert.That(kept.Filter, Is.EqualTo(ArribaFilter.Hairpin));
            Assert.That(other.SplitReadList1, Is.EqualTo(new[] { r[3] }), "the lists of the discarded event are copied, not moved");
        });
    }

    [Test]
    public void MergeAdjacentFusions_OtherEvents_KeepTheirReadLists()
    {
        ArribaFusionEvent kept = Translocation(), other = Translocation(2002, 3002);
        kept.SplitReads1 = 2;
        other.SplitReads1 = 1;
        kept.SplitReadList1.AddRange([SplitRead("a"), SplitRead("b")]);
        other.SplitReadList1.Add(SplitRead("c"));

        MergeAdjacentFusions([kept, other]);

        Assert.Multiple(() =>
        {
            Assert.That(other.Filter, Is.EqualTo(ArribaFilter.MergeAdjacent));
            Assert.That(kept.SplitReads1, Is.EqualTo(3));
            Assert.That(kept.SplitReadList1, Has.Count.EqualTo(2));
        });
    }

    // Two tandem duplications without any kept read: the one with more reads in its lists remains. The counts (for callers without lists) say the opposite and must not matter.
    [Test]
    public void MergeAdjacentFusions_TandemDuplications_UseTheSizeOfTheListsWhenFilled()
    {
        ArribaFusionEvent more = TandemDuplication(2000, 2050, ArribaFilter.Mismatches), fewer = TandemDuplication(2001, 2050, ArribaFilter.Mismatches);
        more.SplitReadList1.AddRange([SplitRead("a", ArribaFilter.Mismatches), SplitRead("b", ArribaFilter.Mismatches)]);
        fewer.SplitReadList2.Add(SplitRead("c", ArribaFilter.Mismatches));
        fewer.SplitReadList1Count = 9;

        MergeAdjacentFusions([more, fewer]);

        Assert.Multiple(() =>
        {
            Assert.That(fewer.Filter, Is.EqualTo(ArribaFilter.MergeAdjacent));
            Assert.That(more.Filter, Is.EqualTo(ArribaFilter.Mismatches));
            Assert.That(more.SplitReadList1, Has.Count.EqualTo(2));
            Assert.That(more.SplitReadList2, Has.Count.EqualTo(1));
        });
    }

    [Test]
    public void MergeAdjacentFusions_TandemDuplicationsWithoutLists_UseAndSumTheCounts()
    {
        ArribaFusionEvent more = TandemDuplication(2000, 2050, ArribaFilter.Mismatches), fewer = TandemDuplication(2001, 2050, ArribaFilter.Mismatches);
        (more.SplitReadList1Count, more.SplitReadList2Count, fewer.SplitReadList1Count, fewer.SplitReadList2Count) = (3, 1, 0, 2);
        fewer.HasExonicSplitRead = true;

        MergeAdjacentFusions([more, fewer]);

        Assert.Multiple(() =>
        {
            Assert.That(fewer.Filter, Is.EqualTo(ArribaFilter.MergeAdjacent));
            Assert.That((more.SplitReadList1Count, more.SplitReadList2Count), Is.EqualTo((3, 3)));
            Assert.That(more.HasExonicSplitRead, Is.True);
        });
    }

    // Two adjacent tandem duplications with 6 + 5 reads discarded as hairpins: only together they reach the 10 reads that recover_internal_tandem_duplication asks for.
    [Test]
    public void MergeAdjacentFusions_ThenRecoverTandemDuplication_CountsTheMergedReads()
    {
        ArribaFusionEvent kept = TandemDuplication(2000, 2050, ArribaFilter.RelativeSupport), other = TandemDuplication(2003, 2052, ArribaFilter.RelativeSupport);
        kept.SplitReadList1.AddRange(Enumerable.Range(0, 6).Select(i => SplitRead("k" + i, ArribaFilter.Hairpin, i == 0)));
        other.SplitReadList2.AddRange(Enumerable.Range(0, 5).Select(i => SplitRead("o" + i, ArribaFilter.Hairpin, false)));
        ArribaFusionEvent[] events = [kept, other];
        ArribaFragment[] fragments = events.SelectMany(e => e.SplitReadList1.Concat(e.SplitReadList2)).ToArray();
        var exons = new ArribaExonIndex([new ArribaExon { Gene = GeneA, Start = 1900, End = 2200, CodingRegionStart = 1900, CodingRegionEnd = 2200 }]);

        MergeAdjacentFusions(events);
        int remaining = RecoverArribaInternalTandemDuplication(events, fragments, new ArribaCoverage([10000]), exons);
        int remainingAfterIntronic = FilterArribaBothIntronic(events);

        Assert.Multiple(() =>
        {
            Assert.That(remaining, Is.EqualTo(1));
            Assert.That((kept.Filter, kept.SplitReads1, kept.SplitReads2), Is.EqualTo((ArribaFilter.None, 6, 5)));
            Assert.That(fragments.Select(f => f.Filter), Is.All.EqualTo(ArribaFilter.None));
            Assert.That(remainingAfterIntronic, Is.EqualTo(1), "a restored read overlaps an exon");
        });
    }

    // ------------------------------------------------------------------------------------------------ both_intronic (A2-3)

    [TestCase(ArribaFilter.None, true, false, ArribaFilter.None, TestName = "BothIntronic_KeptExonicRead_FlagsIgnored")]
    [TestCase(ArribaFilter.Multimappers, true, true, ArribaFilter.Intronic, TestName = "BothIntronic_ExonicReadDiscardedMeanwhile_FlagsIgnored")]
    [TestCase(ArribaFilter.None, false, true, ArribaFilter.Intronic, TestName = "BothIntronic_IntronicRead_FlagsIgnored")]
    [TestCase(ArribaFilter.None, null, true, ArribaFilter.None, TestName = "BothIntronic_ReadsWithoutTheInformation_FlagTrue")]
    [TestCase(ArribaFilter.None, null, false, ArribaFilter.Intronic, TestName = "BothIntronic_ReadsWithoutTheInformation_FlagFalse")]
    public void FilterArribaBothIntronic_ReadsTheLiveReadsOrTheFlags(ArribaFilter readFilter, bool? exonic, bool flag, ArribaFilter expected)
    {
        // the read is a split read of gene 1, of gene 2, or a discordant pair; one exonic alignment suffices
        for (int list = 0; list < 3; list++)
        {
            ArribaFusionEvent f = Translocation();
            f.HasExonicSplitRead = flag;
            bool? intronic = exonic is null ? null : false;
            (list == 0 ? f.SplitReadList1 : list == 1 ? f.SplitReadList2 : f.DiscordantMateList).Add(
                list < 2 ? Fragment("r", readFilter, intronic, intronic, exonic) : Fragment("r", readFilter, intronic, exonic));

            int remaining = FilterArribaBothIntronic([f]);

            Assert.That((f.Filter, remaining), Is.EqualTo((expected, expected == ArribaFilter.None ? 1 : 0)), $"list {list}");
        }
    }

    [Test]
    public void FilterArribaBothIntronic_WithoutLists_UsesTheFlags()
    {
        ArribaFusionEvent split = Translocation(), none = Translocation();
        split.HasExonicSplitRead = true;
        ArribaFusionEvent mates = new() { Gene1 = GeneA, Gene2 = GeneB, Contig2 = 1, HasExonicDiscordantRead = true };

        Assert.That(FilterArribaBothIntronic([split, none, mates]), Is.EqualTo(2));
        Assert.That(new[] { split, none, mates }.Select(f => f.Filter), Is.EqualTo(new[] { ArribaFilter.None, ArribaFilter.Intronic, ArribaFilter.None }));
    }

    [Test]
    public void FilterArribaBothIntronic_InformationForSomeAlignmentsOnly_Throws()
    {
        ArribaFusionEvent f = Translocation();
        f.SplitReadList1.Add(Fragment("r", ArribaFilter.None, true, null, false));
        Assert.That(Assert.Throws<ArgumentException>(() => FilterArribaBothIntronic([f]))!.ParamName, Is.EqualTo("events"));
    }

    // ------------------------------------------------------------------------------------------------ letters (A2-5)

    // Executed: pysam 0.24.1 (htslib 1.24; the table of 1.22.1, which Arriba v2.5.1 is linked with, is the same), sequence of a BAM record made from this SAM text.
    [Test]
    public void ArribaAlignment_Sequence_IsStoredInTheAlphabetOfBam()
    {
        Assert.That(Alignment(sequence: "ACGTNacgtnUuRrYyKkMmSsWwBbDdHhVv=.XxZz*-").Sequence, Is.EqualTo("ACGTNACGTNTTRRYYKKMMSSWWBBDDHHVV=NNNNNNN"));
        const string canonical = "ACGTRYKMSWBDHVN=";
        Assert.That(Alignment(sequence: canonical).Sequence, Is.SameAs(canonical));
    }

    private static string RandomBases(int seed, int length)
    {
        var random = new Random(seed);
        return string.Concat(Enumerable.Range(0, length).Select(_ => "ACGT"[random.Next(4)]));
    }

    [Test]
    public void IsArribaHomolog_IgnoresTheCaseOfTheReference()
    {
        ArribaGene gene = new() { Contig = 0, Start = 0, End = 600, ForwardStrand = true, Id = 1 }, copy = new() { Contig = 1, Start = 0, End = 600, ForwardStrand = true, Id = 2 };
        ArribaGene unrelated = new() { Contig = 2, Start = 0, End = 600, ForwardStrand = true, Id = 3 };
        string sequence = RandomBases(1, 640), other = RandomBases(2, 640);
        Assert.Multiple(() =>
        {
            Assert.That(IsArribaHomolog(gene, copy, g => g == gene ? sequence : sequence.ToLowerInvariant()), Is.True, "one copy soft-masked");
            Assert.That(IsArribaHomolog(gene, copy, _ => sequence.ToLowerInvariant()), Is.True, "both soft-masked");
            Assert.That(IsArribaHomolog(gene, unrelated, g => (g == gene ? sequence : other).ToLowerInvariant()), Is.False, "lower-case letters are not all the same base");
        });
    }

    [Test]
    public void DetectFusions_ArribaGeneSequence_IgnoresTheCaseOfTheReference()
    {
        string sequence = RandomBases(3, 640);
        var candidate = new FusionCandidate("A", "B", 10, 10, 10, LargeAnchorSupport: true, Geometry: new FusionBreakpointGeometry(
            "1", 300, BreakpointDirection.Downstream, 0, 600, false, "2", 300, BreakpointDirection.Upstream, 0, 600, false, Gene1Name: "A", Gene2Name: "B"));
        FusionFilterOptions Options(Func<string, string?> lookup) => new(ApplyRtArtifactFilter: false, ArribaGeneSequence: lookup);
        Assert.Multiple(() =>
        {
            Assert.That(DetectFusions([candidate], null, Options(g => g == "A" ? sequence : sequence.ToLowerInvariant())), Is.Empty);
            Assert.That(DetectFusions([candidate], null, Options(g => g == "A" ? sequence : RandomBases(4, 640).ToLowerInvariant())), Has.Count.EqualTo(1));
        });
    }

    [Test]
    public void FilterArribaMismatches_IgnoresTheCaseOfTheReferenceAndOfTheRead()
    {
        string contig = RandomBases(5, 3000);
        ArribaFragment Pair(Func<string, string> edit) => new()
        {
            Name = "r",
            Alignments = [
                new ArribaAlignment { Contig = 0, Start = 100, End = 149, ForwardStrand = true, Cigar = ArribaAlignment.ParseCigar("50M"), Sequence = edit(contig.Substring(100, 50)) },
                new ArribaAlignment { Contig = 0, Start = 2000, End = 2049, ForwardStrand = false, Cigar = ArribaAlignment.ParseCigar("50M"), Sequence = edit(contig.Substring(2000, 50)) }]
        };
        foreach (string reference in new[] { contig, contig.ToLowerInvariant() })
        {
            ArribaFragment matching = Pair(s => s.ToLowerInvariant()), mismatching = Pair(s => new string(s.Reverse().ToArray()));
            Assert.That(FilterArribaMismatches([matching, mismatching], new Dictionary<int, string> { [0] = reference }, [true]), Is.EqualTo(1));
            Assert.That((matching.Filter, mismatching.Filter), Is.EqualTo((ArribaFilter.None, ArribaFilter.Mismatches)));
        }
    }

    [Test]
    public void ArribaKmerIndex_SoftMaskedReference_SamePositionsAndNoMaskedOnes()
    {
        string contig = RandomBases(6, 300) + new string('N', 50) + RandomBases(7, 300);
        var a = new ArribaGene { Contig = 0, Start = 0, End = 600, Id = 1 };
        var b = new ArribaGene { Contig = 1, Start = 0, End = 600, Id = 2 };
        ArribaKmerIndex Index(string s) => new([new ArribaFusionEvent { Gene1 = a, Gene2 = b, Contig2 = 1 }], new Dictionary<int, string> { [0] = s, [1] = s }, 0);
        ArribaKmerIndex upper = Index(contig), lower = Index(contig.ToLowerInvariant());
        Assert.Multiple(() =>
        {
            for (int p = 0; p + 8 < 590; p += 7)
            {
                string kmer = contig.Substring(p, 8);
                IReadOnlyList<int> expected = upper.GetPositions(0, kmer);
                Assert.That(expected.Contains(p), Is.EqualTo(contig[p] != 'N'));
                Assert.That(lower.GetPositions(0, kmer), Is.EqualTo(expected));
                Assert.That(lower.GetPositions(0, kmer.ToLowerInvariant()), Is.EqualTo(expected));
            }
        });
    }

    [Test]
    public void IsLowEntropyFragment_IgnoresTheCaseOfTheRead()
    {
        string repeat = string.Concat(Enumerable.Repeat("CA", 25));
        var varied = new ArribaAlignedRead(RandomBases(8, 50), 0, 0, true);
        Assert.Multiple(() =>
        {
            Assert.That(IsLowEntropyFragment(new ArribaAlignedRead(repeat, 0, 0, true), varied), Is.True);
            Assert.That(IsLowEntropyFragment(new ArribaAlignedRead(repeat.ToLowerInvariant(), 0, 0, true), varied), Is.True);
            Assert.That(IsLowEntropyFragment(new ArribaAlignedRead(RandomBases(9, 50).ToLowerInvariant(), 0, 0, true), varied), Is.False, "lower-case letters are not all the same base");
        });
    }

    // ------------------------------------------------------------------------------------------------ CIGAR (A2-11)

    // Executed: pysam 0.24.1 (htslib 1.24) refuses the SAM record, "CIGAR length invalid", "CIGAR length too long", "Unrecognized CIGAR operator" or "No CIGAR operations".
    [TestCase("10")]
    [TestCase("M")]
    [TestCase("10M5")]
    [TestCase("-5M")]
    [TestCase("+5M")]
    [TestCase("99999999999M")]
    [TestCase("268435456M")]
    [TestCase("26843545500M")] // 32-bit arithmetic: 268435455 * 10 is negative, the last digit would start a new length
    [TestCase("10 M")]
    [TestCase("5M5m")]
    [TestCase("10Q")]
    [TestCase("10M*")]
    [TestCase("10MM")]
    [TestCase("*")] // accepted by SAM as "no CIGAR"; Arriba only looks at mapped reads
    [TestCase("٣M")] // Arabic-Indic digit
    public void ParseCigar_MalformedText_ThrowsFormatException(string cigar) => Assert.Throws<FormatException>(() => ArribaAlignment.ParseCigar(cigar));

    [Test]
    public void ParseCigar_AcceptsWhatHtslibAccepts()
    {
        Assert.Multiple(() =>
        {
            Assert.That(ArribaAlignment.ParseCigar("0M010M268435455N"), Is.EqualTo(new ArribaCigarElement[]
            {
                new(ArribaCigarOperation.Match, 0), new(ArribaCigarOperation.Match, 10), new(ArribaCigarOperation.ReferenceSkip, 268435455)
            }));
            Assert.Throws<ArgumentException>(() => ArribaAlignment.ParseCigar(""));
            Assert.Throws<ArgumentNullException>(() => ArribaAlignment.ParseCigar(null!));
        });
    }

    // ------------------------------------------------------------------------------------------------ arguments (A2-12)

    private static readonly ArribaExonIndex NoExons = new([]);
    private static readonly ArribaCoverage Coverage = new([3000, 3000]);
    private static readonly Dictionary<int, string> Assembly = new() { [0] = RandomBases(10, 3000), [1] = RandomBases(11, 3000) };

    // the first mate matches the reference, so that the stages go on to the second one
    private static ArribaFragment Pair(int contig2 = 1, int start2 = 200, string cigar = "10M", string sequence = "ACGTACGTAC") =>
        new() { Name = "p", Alignments = [Alignment(false, sequence: Assembly[0].Substring(100, 10)), Alignment(false, contig2, start2, cigar, sequence, false)] };

    private static ArribaFusionEvent WithPair(ArribaFragment pair)
    {
        ArribaFusionEvent f = Translocation();
        f.DiscordantMates = 1;
        f.DiscordantMateList.Add(pair);
        return f;
    }

    private static ArribaFusionEvent WithSplitRead(string cigar, string sequence, int start = 100, int contig = 0)
    {
        ArribaFusionEvent f = Translocation();
        f.SplitReads1 = 1;
        f.SplitReadList1.Add(new ArribaFragment { Name = "s", Alignments = [Alignment(false), Alignment(false, contig, start, cigar, sequence), Alignment(false, 1)] });
        return f;
    }

    private static IEnumerable<TestCaseData> InvalidArguments()
    {
        static TestCaseData Case(string name, Action call) => new TestCaseData(call).SetName("InvalidArgument_" + name);
        bool[] both = [true, true], one = [true], notViral = [false, false], viralSecond = [false, true];
        ArribaFragment noAlignment = new() { Name = "n", Alignments = [] };

        // null elements and fragments that are neither a pair nor a split read
        yield return Case("NullEvent_MinSupport", () => FilterArribaMinSupport([null!]));
        yield return Case("NullEvent_MergeAdjacent", () => MergeAdjacentFusions([null!]));
        yield return Case("NullEvent_Confidence", () => AssignArribaConfidence([null!], Coverage));
        yield return Case("NullEvent_KmerIndex", () => _ = new ArribaKmerIndex([null!], Assembly, 0));
        yield return Case("NullEvent_Blacklist", () => FilterArribaBlacklistedRanges([null!], [], new Dictionary<string, int>(), new Dictionary<string, ArribaGene>(), 0.3f, 100));
        yield return Case("NullFragment_Duplicates", () => FilterArribaDuplicates([null!]));
        yield return Case("NullFragment_TandemDuplication", () => RecoverArribaInternalTandemDuplication([], [null!], Coverage, NoExons));
        yield return Case("NullFragmentInList_Multimappers", () => FilterArribaMultimappers([], [WithPair(null!)], NoExons, Assembly));
        yield return Case("NoAlignment_Duplicates", () => FilterArribaDuplicates([noAlignment]));
        yield return Case("NoAlignment_InVitro", () => FilterArribaInVitro([], [noAlignment], 0.998f, (_, _) => [], Coverage));
        yield return Case("PairInSplitReadList_Mismappers", () =>
        {
            ArribaFusionEvent f = Translocation();
            f.SplitReadList1.Add(Pair());
            FilterArribaMismappers([f], new ArribaKmerIndex([f], Assembly, 0), Assembly, NoExons, 100);
        });
        yield return Case("NullGene", () => _ = new ArribaFusionEvent { Gene1 = null!, Gene2 = GeneB });
        yield return Case("NullAlignments", () => _ = new ArribaFragment { Name = "x", Alignments = null! });
        yield return Case("NullAlignment", () => _ = new ArribaFragment { Name = "x", Alignments = [null!, null!] });
        yield return Case("NullSequence", () => Alignment(sequence: null!));
        yield return Case("NullExon", () => _ = new ArribaExonIndex([null!]));
        yield return Case("NullLine_Blacklist", () => FilterArribaBlacklistedRanges([], [null!], new Dictionary<string, int>(), new Dictionary<string, ArribaGene>(), 0.3f, 100));
        yield return Case("NullLine_KnownFusions", () => RecoverArribaKnownFusions([], [null!], new Dictionary<string, int>(), new Dictionary<string, ArribaGene>(), Coverage, 100));
        yield return Case("NullLine_GenomicBreakpoints", () => ParseArribaGenomicBreakpoints([null!], new Dictionary<string, int>()));
        yield return Case("EmptyCigar_Alignment", () => _ = new ArribaAlignment { Cigar = [] });
        yield return Case("EmptyCigar_BamRecord", () => _ = new ArribaBamRecord { Cigar = [] });
        yield return Case("NegativeCigarLength", () => _ = new ArribaAlignment { Cigar = [new ArribaCigarElement(ArribaCigarOperation.Match, -1)] });
        yield return Case("LookupReturnsNull_InVitro", () => FilterArribaInVitro([Translocation()], [Pair()], 0.998f, (_, _) => null!, Coverage));

        // contigs that the lists, the coverage or the assembly do not have
        yield return Case("ContigNotInList_UninterestingContigs", () => FilterArribaUninterestingContigs([Pair()], one));
        yield return Case("ContigNotInList_ViralContigs", () => FilterArribaViralContigs([Pair()], one));
        yield return Case("NegativeContig_UninterestingContigs", () => FilterArribaUninterestingContigs([Pair(-1)], both));
        yield return Case("ContigNotInList_TopExpressed_Viral", () => FilterArribaTopExpressedViralContigs([Pair()], 5, [false], both, [1, 1], Assembly));
        yield return Case("ContigNotInList_TopExpressed_Interesting", () => FilterArribaTopExpressedViralContigs([Pair()], 5, notViral, one, [1, 1], Assembly));
        yield return Case("ContigNotInList_TopExpressed_Reads", () => FilterArribaTopExpressedViralContigs([Pair()], 5, viralSecond, both, [1], Assembly));
        yield return Case("CoverageHasFewerContigs", () => FilterArribaLowCoverageViralContigs([Pair()], new ArribaCoverage([3000]), viralSecond, 0.05f, 100));
        yield return Case("ContigNotInList_LowCoverage", () => FilterArribaLowCoverageViralContigs([Pair()], Coverage, [false], 0.05f, 100));
        yield return Case("InterestingContigNotInAssembly", () => FilterArribaMismatches([], new Dictionary<int, string>(), one));
        yield return Case("AlignmentContigNotInAssembly", () => FilterArribaMismatches([Pair()], new Dictionary<int, string> { [0] = Assembly[0] }, one));
        yield return Case("GeneContigNotInAssembly_KmerIndex", () => _ = new ArribaKmerIndex([Translocation()], new Dictionary<int, string> { [0] = Assembly[0] }, 0));
        yield return Case("SplitReadContigNotInAssembly_Mismappers", () =>
        {
            ArribaFusionEvent f = WithSplitRead("5S10M", "ACGTACGTACGTACG", contig: 7);
            FilterArribaMismappers([f], new ArribaKmerIndex([], Assembly, 0), Assembly, NoExons, 100);
        });

        // alignments beyond the end of the read or the contig (undefined behaviour or std::out_of_range in the original)
        yield return Case("ReadShorterThanCigar_Mismatches", () => FilterArribaMismatches([Pair(sequence: "ACG")], Assembly, both));
        yield return Case("BeyondContig_Mismatches", () => FilterArribaMismatches([Pair(start2: 2995)], Assembly, both));
        yield return Case("NegativeStart_Mismatches", () => FilterArribaMismatches([Pair(start2: -5)], Assembly, both));
        yield return Case("ReadShorterThanClip_Homopolymer", () => FilterArribaHomopolymer(WithSplitRead("20S10M", "ACGTACGTAC").SplitReadList1, NoExons));
        yield return Case("ReadShorterThanClip_Mismappers", () =>
        {
            ArribaFusionEvent f = WithSplitRead("50H10M", "ACGTACGTAC", start: 10);
            FilterArribaMismappers([f], new ArribaKmerIndex([], Assembly, 0), Assembly, NoExons, 100);
        });
        yield return Case("BeyondContig_Mismappers", () =>
        {
            ArribaFusionEvent f = WithSplitRead("5S10M", "ACGTACGTACGTACG", start: 4000);
            FilterArribaMismappers([f], new ArribaKmerIndex([], Assembly, 0), Assembly, NoExons, 100);
        });
        yield return Case("ReadShorterThanCigar_Multimappers", () =>
        {
            ArribaFragment a = new() { Name = "r,1", Alignments = Pair(sequence: "ACG").Alignments }, b = new() { Name = "r,2", Alignments = Pair().Alignments };
            FilterArribaMultimappers([a, b], [], NoExons, Assembly);
        });
        yield return Case("BeyondTrack_GetCoverage", () => Coverage.GetCoverage(0, 3100, BreakpointDirection.Downstream));
        yield return Case("BeyondTrack_GetCoverageUpstream", () => Coverage.GetCoverage(0, 5000, BreakpointDirection.Upstream));
        yield return Case("BeforeTrack_GetCoverage", () => Coverage.GetCoverage(0, -100, BreakpointDirection.Downstream));
        yield return Case("BeyondTrack_AddFragment", () => new ArribaCoverage([100]).AddFragment(new ArribaBamRecord { Position = 90, Cigar = ArribaAlignment.ParseCigar("50M") }, null, false));
        yield return Case("BeforeTrack_AddFragment", () => new ArribaCoverage([100]).AddFragment(new ArribaBamRecord { Position = -30, Cigar = ArribaAlignment.ParseCigar("50M") }, null, false));
        yield return Case("CoordinateTooLarge_DetectFusions", () => DetectFusions(
            [new FusionCandidate("A", "B", 10, 10, 10, LargeAnchorSupport: true, Geometry: new FusionBreakpointGeometry(
                "1", 5_000_000_000, BreakpointDirection.Downstream, 5_000_000_000, 5_000_000_600, false, "2", 300, BreakpointDirection.Upstream, 0, 600, false, Gene1Name: "A", Gene2Name: "B"))],
            null, new FusionFilterOptions(ApplyRtArtifactFilter: false, ArribaGeneSequence: _ => "ACGT")));
    }

    // Thrown by the library itself, not by an indexer, a slice or a dictionary of the framework.
    [TestCaseSource(nameof(InvalidArguments))]
    public void ArribaStages_InvalidArgument_ThrowArgumentException(Action call)
    {
        ArgumentException exception = Assert.Catch<ArgumentException>(() => call())!;
        string firstFrame = exception.StackTrace!.Split('\n').First(l => !l.Contains("ThrowIfNull", StringComparison.Ordinal) && !l.Contains(".Throw(", StringComparison.Ordinal));
        Assert.That(firstFrame, Does.Contain("Seqeron.Genomics"));
    }

    // coverage_t::get_coverage / fragment_starts_here / fragment_ends_here define these.
    [Test]
    public void ArribaCoverage_QueriesTheReferenceDefines_DoNotThrow()
    {
        var coverage = new ArribaCoverage([3000, 0]);
        coverage.Coverage[0][151] = 7; // 3000 / 20 + 2 windows: the last one
        Assert.Multiple(() =>
        {
            Assert.That(coverage.GetCoverage(0, 3000, BreakpointDirection.Downstream), Is.EqualTo(7));
            Assert.That(coverage.GetCoverage(0, -5, BreakpointDirection.Upstream), Is.Zero);
            Assert.That(coverage.GetCoverage(1, 100, BreakpointDirection.Downstream), Is.EqualTo(-1), "contig without sequence");
            Assert.That(coverage.GetCoverage(2, 100, BreakpointDirection.Downstream), Is.EqualTo(-1), "unknown contig");
            Assert.That(coverage.FragmentStartsHere(0, -100, 100), Is.False);
            Assert.That(coverage.FragmentEndsHere(0, 2900, 9000), Is.False);
        });
    }

    [Test]
    public void ArribaCoverage_AddFragment_MateOutsideTheTrack_CountsNothing()
    {
        var coverage = new ArribaCoverage([100]);
        var inside = new ArribaBamRecord { Position = 0, IsPaired = true, IsProperPair = true, Cigar = ArribaAlignment.ParseCigar("40M") };
        var outside = new ArribaBamRecord { Position = 90, IsPaired = true, IsProperPair = true, IsReverse = true, Cigar = ArribaAlignment.ParseCigar("50M") };
        Assert.That(Assert.Throws<ArgumentException>(() => coverage.AddFragment(inside, outside, false))!.ParamName, Is.EqualTo("mate2"));
        Assert.That(coverage.Coverage[0], Is.All.Zero);
        Assert.That(coverage.FragmentStarts[0], Is.All.False);
    }

    // ------------------------------------------------------------------------------------------------ PredictFusionProtein (A2-12)

    private static FusionProteinPrediction Predict(string cds5, string cds3) =>
        PredictFusionProtein(new FusionBreakpoint("A", "B", BreakpointSite.Cds, BreakpointSite.Cds, cds5.Length, 0), (cds5, cds3));

    // Executed: Bio.Seq.Seq(...).translate() of Biopython 1.89, which AGFusion calls: TranslationError "Codon '-AA' is invalid" etc.
    [TestCase("ATG", "-AA")]
    [TestCase("ATG", "--A")]
    [TestCase("ATG", "...")]
    [TestCase("ATG", "*AA")]
    [TestCase("ATGXXX", "GAT---")]
    [TestCase("ATG", "TAX")]
    public void PredictFusionProtein_CodonThatCannotBeTranslated_ThrowsArgumentException(string cds5, string cds3) =>
        Assert.That(Assert.Throws<ArgumentException>(() => Predict(cds5, cds3))!.ParamName, Is.EqualTo("transcripts"));

    [TestCase("ATG", "---AAA", "M-K")]
    [TestCase("ATG", "GCX", "MA")]
    [TestCase("ATG", "NNN", "MX")]
    [TestCase("AUG", "uuu", "MF")]
    public void PredictFusionProtein_CodonsBiopythonAccepts(string cds5, string cds3, string peptide) => Assert.That(Predict(cds5, cds3).Peptide, Is.EqualTo(peptide));
}
