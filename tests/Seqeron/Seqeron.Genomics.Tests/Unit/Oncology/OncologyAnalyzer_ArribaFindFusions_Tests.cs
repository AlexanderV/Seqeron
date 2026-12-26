// ONCO-FUSION-001 — from GTF file and chimeric alignments to events (review campaign 2026-09, B23, WP17 / A2-1, A2-7).
// The expected values of the replay come from EXECUTING Arriba v2.5.1 (suhrig/arriba 02bfd7d, source/, unmodified, g++ -std=c++11 -O2): read_annotation_gtf, mark_multimappers, detect_strandedness,
// assign_strands_from_strandedness, the annotation of the alignments in main(), filter_duplicates, estimate_fragment_length, filter_proximal_read_through, filter_low_entropy, find_fusions,
// filter_marginal_read_through, get_spliced_distance, calculate_intronic_fraction. Data: TestData/Oncology/arriba_find_fusions_oracle.txt.gz (harness17.cpp, run17.sh, select17.py next to it), read by
// ArribaFindFusionsOracle.cs. The checksums of the iteration order come from a program with std::unordered_map (g++ 13.3, libstdc++).
// TestSpec: tests/TestSpecs/ONCO-FUSION-001.md   Evidence: docs/Evidence/ONCO-FUSION-001-Evidence.md

using System.IO.Compression;
using Seqeron.Genomics.IO;
using Seqeron.Genomics.Oncology;
using static Seqeron.Genomics.Oncology.OncologyAnalyzer;

namespace Seqeron.Genomics.Tests.Unit.Oncology;

[TestFixture]
public class OncologyAnalyzer_ArribaFindFusions_Tests
{
    // ------------------------------------------------------------------------------------------------ the executed original

    private static readonly Lazy<List<ArribaFindFusionsOracle.CaseResult>> OracleCases = new(() =>
    {
        using Stream raw = typeof(OncologyAnalyzer_ArribaFindFusions_Tests).Assembly.GetManifestResourceStream("Seqeron.Genomics.Tests.TestData.Oncology.arriba_find_fusions_oracle.txt.gz")!;
        using var reader = new StreamReader(new GZipStream(raw, CompressionMode.Decompress));
        return ArribaFindFusionsOracle.Replay(reader.ReadToEnd().Split('\n', StringSplitOptions.RemoveEmptyEntries)).ToList();
    });

    /// <summary>
    /// Only GTF lines, contigs, alignments, parameters and randomly set filters are read from the oracle. Compared are genes with exonic lengths, dummy genes, exons and their links, multimapper flags, detected
    /// strandedness, genes, exonic flag and strand of every alignment, the filters after every stage, fragment length, and all fields and read lists of every event in the iteration order of fusions_t.
    /// </summary>
    [Test]
    public void FromGtfAndAlignmentsToEvents_EqualsArriba()
    {
        Assert.Multiple(() =>
        {
            Assert.That(OracleCases.Value.SelectMany(c => c.Differences).Take(20), Is.Empty);
            Assert.That(OracleCases.Value, Has.Count.EqualTo(52));
            Assert.That(OracleCases.Value.SelectMany(c => c.Comparisons).GroupBy(c => c.Key).ToDictionary(g => g.Key, g => g.Sum(c => c.Value)), Is.EquivalentTo(new Dictionary<string, int>
            {
                ["ANN"] = 24889, ["EXON"] = 64743, ["FOUND"] = 52, ["FSTAGE"] = 1825, ["FUS"] = 45356, ["GENE"] = 19548,
                ["IF"] = 1848, ["LENGTH"] = 61, ["LIST"] = 7097, ["MARGINAL"] = 104, ["MULTI"] = 104, ["SD"] = 6500, ["STRANDED"] = 52, ["SWAP"] = 52
            }));
        });
    }

    [Test]
    public void FindFusionsOracle_CoversTheKindsOfInput()
    {
        Assert.That(OracleCases.Value.SelectMany(c => c.Effects).ToHashSet(), Is.SupersetOf(new[]
        {
            "single-end", "split read", "discordant mates", "viral contig", "dummy gene", "alignment with several genes", "spliced", "mates swapped", "marginal read-through", "fragment length",
            "strandedness 0", "strandedness 1", "strandedness 2", "strands 00", "strands 01", "strands 10", "strands 11", "strands ambiguous", "directions 00", "directions 01", "directions 10", "directions 11",
            "transcript start ambiguous", "transcript starts in gene 1", "transcript starts in gene 2", "read filter duplicates", "read filter read_through", "read filter low_entropy", "event filter None",
            "event filter Duplicates", "event filter ReadThrough", "event filter LowEntropy"
        }));
    }

    // n distinct hashes of a 64-bit LCG shifted right; checksum of the insertion numbers in iteration order. Printed by a C++ program.
    [TestCase(1, 0, 0UL)]
    [TestCase(13, 0, 14951529333043841664UL)] // one bucket per element: before
    [TestCase(14, 0, 1325243596419525709UL)] // and after the first rehash
    [TestCase(29, 0, 11425382212276677556UL)]
    [TestCase(30, 0, 129436548838040333UL)]
    [TestCase(1000, 0, 1996813912773383744UL)]
    [TestCase(1000, 50, 15989534922914761798UL)] // small keys
    [TestCase(100000, 0, 11576523085737772242UL)]
    [TestCase(100000, 44, 17504114361003536106UL)]
    public void UnorderedMapOrder_EqualsLibstdcxx(int n, int shift, ulong expected)
    {
        var hashes = new List<ulong>();
        var seen = new HashSet<ulong>();
        ulong x = 20261223;
        while (hashes.Count < n)
        {
            x = unchecked(x * 6364136223846793005UL + 1442695040888963407UL);
            if (seen.Add(x >> shift))
            {
                hashes.Add(x >> shift);
            }
        }

        Assert.That(LibstdcxxUnorderedKeys.Order(hashes).Aggregate(0UL, (sum, i) => unchecked(sum * 1000003 + (ulong)i)), Is.EqualTo(expected));
    }

    // ------------------------------------------------------------------------------------------------ annotation

    private static string Exon(string contig, int start, int end, char strand, string gene, string transcript, string type = "exon") =>
        $"{contig}\tx\t{type}\t{start}\t{end}\t.\t{strand}\t.\tgene_id \"{gene}\"; transcript_id \"{transcript}\"; gene_name \"N{gene}\";";

    private static FusionGeneAnnotation Models(params string[] lines) => BuildFusionGeneAnnotation(GffParser.Parse(string.Join('\n', lines), GffParser.GffFormat.GTF));

    [Test]
    public void BuildArribaGeneAnnotation_NumbersContigsAndConvertsCoordinates()
    {
        FusionGeneAnnotation models = Models(
            Exon("chr2", 101, 200, '+', "a", "ta"), Exon("chr2", 301, 400, '+', "a", "ta"), Exon("chr2", 151, 400, '+', "a", "ta", "CDS"),
            Exon("GL1", 11, 20, '-', "b", "tb"), Exon("1", 951, 1001, '-', "c", "tc"), Exon("1", 951, 1000, '-', "d", "td"));
        ArribaGeneAnnotation annotation = BuildArribaGeneAnnotation(models, ["1", "2", "chrM"], new Dictionary<int, string> { [0] = new('A', 1000), [1] = new('A', 1000) });

        Assert.Multiple(() =>
        {
            Assert.That(annotation.Contigs, Is.EqualTo(new[] { "1", "2", "MT", "GL1" }));
            Assert.That(annotation.Genes.Select(g => (g.Id, g.Name, g.Contig, g.Start, g.End, g.ForwardStrand, g.IsProteinCoding, g.ExonicLength)), Is.EqualTo(new[]
            {
                (0, "Na", 1, 100, 399, true, true, 200), (1, "Nb", 3, 10, 19, false, false, 10), (2, "Nd", 0, 950, 999, false, false, 50) // c reaches beyond the end of its contig
            }));
            Assert.That(annotation.ExonIndex.Exons.Select(e => (e.Gene.Id, e.Start, e.End, e.HasPreviousExon, e.HasNextExon, e.NextExonStart, e.CodingRegionStart, e.CodingRegionEnd)), Is.EqualTo(new[]
            {
                (0, 100, 199, false, true, (int?)300, 150, 199), (0, 300, 399, true, false, null, 300, 399), (1, 10, 19, false, false, null, -1, -1), (2, 950, 999, false, false, null, -1, -1)
            }));
            Assert.That(annotation.Genes[0].Source, Is.SameAs(models.FindGene("a")));
            Assert.That(BuildArribaGeneAnnotation(models, []).Contigs, Is.EqualTo(new[] { "2", "GL1", "1" }), "without contig names and assembly");
            Assert.That(BuildArribaGeneAnnotation(models, []).Genes, Has.Count.EqualTo(4));
        });
    }

    /// <summary>A transcript identifier used in two genes: each gene keeps the bounds of its own exons, the exons of the transcript are linked (executed: harness17.cpp, contig 9).</summary>
    [Test]
    public void BuildFusionGeneAnnotation_TranscriptOfTwoGenes_GenesHaveTheirOwnBounds()
    {
        FusionGeneAnnotation models = Models(Exon("1", 101, 200, '+', "a", "t"), Exon("1", 1001, 1100, '+', "b", "t"), Exon("1", 1001, 1050, '+', "b", "t", "CDS"));
        ArribaGeneAnnotation annotation = BuildArribaGeneAnnotation(models, ["1"]);

        Assert.Multiple(() =>
        {
            Assert.That(models.Genes.Select(g => (g.GeneId, g.Start, g.End, g.IsProteinCoding)), Is.EqualTo(new[] { ("a", 101L, 200L, false), ("b", 1001L, 1100L, true) }));
            Assert.That(annotation.ExonIndex.Exons.Select(e => (e.Gene.Id, e.Start, e.HasPreviousExon, e.NextExonStart)), Is.EqualTo(new[] { (0, 100, false, (int?)1000), (1, 1000, true, null) }));
        });
    }

    private static readonly ArribaGene Gene = new() { Id = 0, Contig = 0, Start = 100, End = 699, ForwardStrand = true };

    private static ArribaExonIndex ThreeExons() => new(
    [
        new ArribaExon { Gene = Gene, Start = 100, End = 199, NextExonStart = 300 }, new ArribaExon { Gene = Gene, Start = 300, End = 399, HasPreviousExon = true, NextExonStart = 500 },
        new ArribaExon { Gene = Gene, Start = 500, End = 599, HasPreviousExon = true }
    ]);

    [TestCase(150, 550, 200)] // 50 bases of exon 1, exon 2, 51 bases of exon 3, minus 1
    [TestCase(550, 150, 200)]
    [TestCase(150, 250, 100)] // the next exon is behind the second position: no intron is skipped
    [TestCase(150, 150, 0)]
    public void GetSplicedDistance_LeavesOutIntrons(int position1, int position2, int expected)
    {
        Assert.Multiple(() =>
        {
            Assert.That(ThreeExons().GetSplicedDistance(0, position1, position2, Gene), Is.EqualTo(expected));
            Assert.That(ThreeExons().GetSplicedDistance(1, position1, position2, Gene), Is.EqualTo(Math.Abs(position1 - position2)), "contig without exons");
        });
    }

    [Test]
    public void GetSplicedDistance_NextExonUnknown_Throws()
    {
        var index = new ArribaExonIndex([new ArribaExon { Gene = Gene, Start = 100, End = 199, HasNextExon = true }]);
        Assert.Throws<InvalidOperationException>(() => index.GetSplicedDistance(0, 150, 550, Gene));
    }

    [Test]
    public void GetIntronicFraction_CountsBasesBeforeAndBetweenExons()
    {
        // 200 of 600 bases; the 100 bases behind the last exon do not count (as in Arriba)
        Assert.That(ThreeExons().GetIntronicFraction(Gene), Is.EqualTo(200f / 600f));
    }

    /// <summary>Overloads that take the exons instead of a callback.</summary>
    [Test]
    public void StagesWithExonIndex_UseSplicedDistanceAndIntronicFraction()
    {
        ArribaFusionEvent Event(int breakpoint2) => new()
        {
            Gene1 = Gene, Gene2 = Gene, Contig1 = 0, Contig2 = 0, Breakpoint1 = 150, Breakpoint2 = breakpoint2, Direction1 = BreakpointDirection.Upstream, Direction2 = BreakpointDirection.Downstream,
            SplitReads1 = 3, Exonic1 = true, Exonic2 = true
        };
        ArribaFusionEvent[] events = [Event(550), Event(190)]; // spliced distance 200 of 400, and 40 of 40
        int remaining = FilterArribaIntragenicBothExonic(events, ThreeExons());
        ArribaFusionEvent[] byIndex = [Event(550)], byCallback = [Event(550)];
        EstimateExpectedFusions(byIndex, 20_000_000, ThreeExons());
        EstimateExpectedFusions(byCallback, 20_000_000, _ => 200);

        // both genes point away from the fusion, 10 discordant mates, far apart: only the intronic fraction decides
        ArribaFusionEvent EndToEnd(int geneEnd)
        {
            ArribaGene g1 = new() { Id = 1, Contig = 0, Start = 0, End = geneEnd, ForwardStrand = true }, g2 = new() { Id = 2, Contig = 1, Start = 0, End = geneEnd, ForwardStrand = true };
            return new() { Gene1 = g1, Gene2 = g2, Contig1 = 0, Contig2 = 1, Direction1 = BreakpointDirection.Upstream, Direction2 = BreakpointDirection.Upstream, DiscordantMates = 10, Exonic1 = true, Exonic2 = true };
        }

        ArribaFilter FilterOf(ArribaFusionEvent e)
        {
            var exons = new ArribaExonIndex([new ArribaExon { Gene = e.Gene1, Start = 70, End = 99 }, new ArribaExon { Gene = e.Gene2, Start = 70, End = 99 }]);
            FilterArribaEndToEnd([e], exons);
            return e.Filter;
        }

        Assert.Multiple(() =>
        {
            Assert.That(events.Select(e => e.Filter), Is.EqualTo(new[] { ArribaFilter.None, ArribaFilter.IntragenicExonic }));
            Assert.That(remaining, Is.EqualTo(1));
            Assert.That(byIndex[0].EValue, Is.EqualTo(byCallback[0].EValue).And.GreaterThan(0));
            Assert.That(FilterOf(EndToEnd(99)), Is.EqualTo(ArribaFilter.EndToEnd), "70 of 100 bases are intronic");
            Assert.That(FilterOf(EndToEnd(199)), Is.EqualTo(ArribaFilter.None), "70 of 200");
        });
    }

    // ------------------------------------------------------------------------------------------------ fragments

    private static ArribaAlignment Alignment(int start, int end, bool forward, string? cigar = null, string sequence = "ACGTTGCATGCCATGATCGA", int contig = 0, bool first = false) =>
        new() { Contig = contig, Start = start, End = end, ForwardStrand = forward, Cigar = ArribaAlignment.ParseCigar(cigar ?? $"{end - start + 1}M"), Sequence = sequence, IsFirstInPair = first };

    private static ArribaFragment Fragment(string name, params ArribaAlignment[] alignments) => new() { Name = name, Alignments = alignments };

    /// <summary>One GTF file serves alignments, event and transcripts: exon 1 of A is joined to exon 2 of B by a split read, a second split read from the other side and a pair.</summary>
    [Test]
    public void GtfToEventToTranscripts()
    {
        FusionGeneAnnotation models = Models(
            Exon("1", 1001, 1100, '+', "a", "ta"), Exon("1", 2001, 2100, '+', "a", "ta"), Exon("2", 5001, 5100, '+', "b", "tb"), Exon("2", 6001, 6100, '+', "b", "tb"));
        ArribaGeneAnnotation annotation = BuildArribaGeneAnnotation(models, ["1", "2"]);
        ArribaFragment[] fragments =
        [
            Fragment("r1", Alignment(1040, 1059, true), Alignment(1090, 1099, false, "10M10S"), Alignment(6000, 6009, false, "10S10M", "", contig: 1)),
            Fragment("r2", Alignment(6040, 6059, false, contig: 1), Alignment(6000, 6009, true, "10S10M", contig: 1), Alignment(1090, 1099, true, "10M10S", "")),
            Fragment("r3", Alignment(6020, 6039, false, contig: 1), Alignment(1070, 1089, true)), Fragment("r4", Alignment(1070, 1089, true), Alignment(9000, 9019, false, contig: 1))
        ];
        ArribaGeneAnnotation withDummies = AnnotateArribaFragments(fragments, annotation);
        IReadOnlyList<ArribaFusionEvent> events = FindArribaFusions(fragments, withDummies.ExonIndex, DefaultArribaFragmentLength);
        ArribaFusionEvent e = events.Single(x => x.SplitReads1 > 0);
        FusionTranscriptResolution resolution = ResolveFusionTranscripts(
            models, e.Gene1.Source!, new(withDummies.Contigs[e.Contig1], e.Breakpoint1 + 1, e.Direction1), e.Gene2.Source!, new(withDummies.Contigs[e.Contig2], e.Breakpoint2 + 1, e.Direction2));

        Assert.Multiple(() =>
        {
            Assert.That((e.Gene1.Name, e.Gene2.Name, e.Breakpoint1, e.Breakpoint2, e.Direction1, e.Direction2), Is.EqualTo(("Na", "Nb", 1099, 6000, BreakpointDirection.Downstream, BreakpointDirection.Upstream)));
            Assert.That((e.SplitReads1, e.SplitReads2, e.DiscordantMates, e.Spliced1, e.Spliced2, e.TranscriptStartsInGene1, e.TranscriptStartAmbiguous), Is.EqualTo((1, 1, 1, true, true, true, false)));
            Assert.That((e.PredictedStrand1Forward, e.PredictedStrand2Forward, e.PredictedStrandsAmbiguous, e.AnchorStart1, e.AnchorStart2), Is.EqualTo((true, true, false, 1040, 6059)));
            Assert.That(fragments[2].Alignments[0].Contig, Is.Zero, "the mates of the pair are now in the order of the breakpoints");
            Assert.That(withDummies.Genes.Where(g => g.IsDummy).Select(g => (g.Id, g.Contig, g.Start, g.End, g.ExonicLength, g.Source)), Is.EqualTo(new[] { (2, 1, 9000, 9000, 10000, (FusionGene?)null) }));
            Assert.That(annotation.Genes, Has.Count.EqualTo(2), "the annotation of the run is not changed");
            Assert.That(events, Has.Count.EqualTo(3), "junction, pair at its own breakpoints, intergenic pair");
            Assert.That(resolution.Pairs.Select(p => (p.FivePrime.TranscriptId, p.ThreePrime?.TranscriptId)), Is.EqualTo(new (string, string?)[] { ("ta", "tb") }));
        });
    }

    [Test]
    public void FindArribaFusions_KeepsNoMoreReadsThanTheThreshold()
    {
        ArribaGeneAnnotation annotation = BuildArribaGeneAnnotation(Models(Exon("1", 1001, 1100, '+', "a", "ta"), Exon("2", 5001, 5100, '+', "b", "tb")), ["1", "2"]);
        ArribaFragment[] fragments = Enumerable.Range(0, 5).Select(i => Fragment($"r{i}", Alignment(1040, 1059, true), Alignment(1090, 1099, false, "10M10S"), Alignment(5000, 5009, false, "10S10M", "", contig: 1))).ToArray();
        fragments[0].Filter = ArribaFilter.Mismatches;
        AnnotateArribaFragments(fragments, annotation);
        ArribaFusionEvent e = FindArribaFusions(fragments, annotation.ExonIndex, 0, subsamplingThreshold: 2).Single();

        Assert.Multiple(() =>
        {
            Assert.That(e.SplitReads1, Is.EqualTo(2));
            Assert.That(e.SplitReadList1.Select(f => f.Name), Is.EqualTo(new[] { "r0", "r1", "r2" }), "discarded reads are in the list, but not in the number");
            Assert.That(e.Filter, Is.EqualTo(ArribaFilter.None));
        });
    }

    /// <summary>
    /// predict_fusion_strands: when both mates have the same strand and are equally near to both breakpoints, nobody knows which one supports breakpoint 1, and the pair does not count
    /// (<c>if (distance1 == distance2) continue;</c>). One base of difference decides. The expected values were printed by Arriba's <c>find_fusions</c> for these two pairs.
    /// </summary>
    [TestCase(500, true)]
    [TestCase(501, false)]
    public void FindArribaFusions_MatesEquallyNearToBothBreakpoints_SayNothingAboutTheStrand(int secondEnd, bool ambiguous)
    {
        var reverseGene = new ArribaGene { Id = 0, Contig = 0, Start = 100, End = 999, ForwardStrand = false }; // away from both breakpoints: no guess from the gene
        ArribaAlignment mate1 = Alignment(481, 500, true), mate2 = Alignment(secondEnd - 19, secondEnd, true);
        (mate1.PredictedStrandForward, mate2.PredictedStrandForward) = (true, false);
        foreach (ArribaAlignment a in new[] { mate1, mate2 })
        {
            (a.Genes, a.IsExonic) = ([reverseGene], true);
        }

        ArribaFusionEvent e = FindArribaFusions([Fragment("r", mate1, mate2)], new ArribaExonIndex([]), 0).Single();
        Assert.That((e.DiscordantMates, e.PredictedStrandsAmbiguous, e.TranscriptStartAmbiguous), Is.EqualTo((1, ambiguous, ambiguous)));
    }

    /// <summary>filter_low_entropy.cpp: split reads that look like a tandem duplication get the filter although another one has discarded them, unless that is the one for duplicates.</summary>
    [TestCase(ArribaFilter.None, true, ArribaFilter.LowEntropy)]
    [TestCase(ArribaFilter.Mismatches, true, ArribaFilter.LowEntropy)]
    [TestCase(ArribaFilter.Duplicates, true, ArribaFilter.Duplicates)]
    [TestCase(ArribaFilter.None, false, ArribaFilter.LowEntropy)]
    [TestCase(ArribaFilter.Mismatches, false, ArribaFilter.Mismatches)]
    public void FilterArribaLowEntropy_OverwritesOtherFiltersOfTandemDuplications(ArribaFilter before, bool duplicationLike, ArribaFilter after)
    {
        string repeat = string.Concat(Enumerable.Repeat("ACG", 10));
        int supplementaryEnd = duplicationLike ? 1100 : 1101; // up to 100 bases from the start of the split read
        ArribaFragment f = Fragment("r", Alignment(1040, 1069, false, sequence: repeat), Alignment(1000, 1014, true, "15S15M", repeat), Alignment(supplementaryEnd - 14, supplementaryEnd, true, "15M15S", ""));
        f.Filter = before;
        int remaining = FilterArribaLowEntropy([f]);
        Assert.That((f.Filter, remaining), Is.EqualTo((after, 0)));
    }

    [TestCase(1000, true)] // the forward mate ends 1000 bases before the gene of the reverse mate
    [TestCase(999, false)]
    public void FilterArribaReadThrough_ComparesWithTheOuterBoundsOfTheGenes(int minDistance, bool discarded)
    {
        ArribaGene Known(int id, int start, int end) => new() { Id = id, Contig = 0, Start = start, End = end, ForwardStrand = true };
        ArribaAlignment forward = Alignment(1980, 1999, true), reverse = Alignment(9000, 9019, false);
        forward.Genes = [Known(0, 1000, 2500), Known(1, 1900, 7000)];
        reverse.Genes = [Known(2, 5000, 9100), Known(3, 2999, 9050)];
        ArribaFragment f = Fragment("r", reverse, forward);
        Assert.That((FilterArribaReadThrough([f], minDistance), f.Filter), Is.EqualTo(discarded ? (0, ArribaFilter.ReadThrough) : (1, ArribaFilter.None)));
    }

    [TestCase(-150f, 40f, 0)] // the mates overlap
    [TestCase(20.5f, 10.25f, 51)]
    public void MaxMateGap_IsMeanPlusThreeDeviations(float mean, float deviation, int expected) =>
        Assert.That(new ArribaFragmentLength(mean, deviation, 100).MaxMateGap, Is.EqualTo(expected));

    [Test]
    public void EstimateArribaFragmentLength_NeedsTenThousandGaps()
    {
        ArribaFragment f = Fragment("r", Alignment(100, 119, true), Alignment(150, 159, false, "10M10S"), Alignment(5000, 5009, false, "10S10M", ""));
        f.Alignments[0].Genes = [Gene];
        ArribaExonIndex exons = ThreeExons();
        Assert.Multiple(() =>
        {
            Assert.That(EstimateArribaFragmentLength(Enumerable.Repeat(f, 9999).ToArray(), exons), Is.Null);
            Assert.That(EstimateArribaFragmentLength(Enumerable.Repeat(f, 10000).ToArray(), exons), Is.EqualTo(new ArribaFragmentLength(31, 0, 20)));
        });
    }

    // ------------------------------------------------------------------------------------------------ arguments

    private static ArribaFragment Pair(string name) => Fragment(name, Alignment(10, 29, true), Alignment(500, 519, false));

    private static ArribaFragment AnnotatedPair(string name, ArribaGene gene)
    {
        ArribaFragment f = Pair(name);
        foreach (ArribaAlignment a in f.Alignments)
        {
            (a.Genes, a.IsExonic) = ([gene], false);
        }

        return f;
    }

    private static IEnumerable<TestCaseData> InvalidArguments()
    {
        static TestCaseData Case(string name, TestDelegate action) => new TestCaseData(action).SetName("InvalidArgument_" + name);
        ArribaGeneAnnotation annotation = new([Gene], []);
        ArribaFragment same = Pair("a");
        ArribaAlignment shared = Alignment(10, 29, true);
        yield return Case("NamesDescend", () => MarkArribaMultimappers([Pair("b"), Pair("a")]));
        yield return Case("NameTwice", () => MarkArribaMultimappers([Pair("a"), Pair("a")]));
        yield return Case("NamesInLinguisticOrder", () => DetectArribaStrandedness([Pair("a"), Pair("B")], annotation));
        yield return Case("OneAlignment", () => AssignArribaStrands([Fragment("a", Alignment(1, 20, true))], ArribaStrandedness.No));
        yield return Case("Strandedness", () => AssignArribaStrands([Pair("a")], (ArribaStrandedness)3));
        yield return Case("AlignmentTwice", () => AnnotateArribaFragments([Fragment("a", shared, shared)], annotation));
        yield return Case("AnnotationWithDummyGenes", () => AnnotateArribaFragments([Pair("a")], new ArribaGeneAnnotation([new ArribaGene { IsDummy = true }], [])));
        yield return Case("NoGenesForFragmentLength", () => EstimateArribaFragmentLength([Fragment("a", Alignment(1, 20, true), Alignment(1, 20, false), Alignment(1, 20, false))], annotation.ExonIndex));
        yield return Case("NotAnnotated", () => FindArribaFusions([Pair("a")], annotation.ExonIndex, 200));
        yield return Case("TwoGenesWithOneId", () => FindArribaFusions([AnnotatedPair("a", Gene), AnnotatedPair("b", new ArribaGene())], annotation.ExonIndex, 200));
        yield return Case("NegativeMateGap", () => FindArribaFusions([], annotation.ExonIndex, -1));
        yield return Case("SubsamplingThresholdZero", () => FindArribaFusions([], annotation.ExonIndex, 200, 0));
        yield return Case("SubsamplingThresholdAboveShort", () => FindArribaFusions([], annotation.ExonIndex, 200, 32768));
        yield return Case("NegativeItdLength", () => FilterArribaLowEntropy([same], maxItdLength: -1));
        yield return Case("GeneIdIsNotThePosition", () => _ = new ArribaGeneAnnotation([new ArribaGene { Id = 1 }], []));
        yield return Case("NullGene", () => _ = new ArribaGeneAnnotation([null!], []));
        yield return Case("NullGeneInIndex", () => _ = new ArribaGeneIndex([null!]));
        yield return Case("ExonOfAnotherGene", () => _ = new ArribaGeneAnnotation([Gene], [new ArribaExon { Gene = new ArribaGene() }]));
        yield return Case("ContigTwice", () => BuildArribaGeneAnnotation(Models(Exon("1", 1, 9, '+', "a", "t")), ["1", "chr1"]));
        yield return Case("NullContig", () => BuildArribaGeneAnnotation(Models(Exon("1", 1, 9, '+', "a", "t")), [null!]));
        yield return Case("NullExonIndexSplicedDistance", () => FilterArribaIntragenicBothExonic([], (ArribaExonIndex)null!));
        yield return Case("NullExonIndexExpectedFusions", () => EstimateExpectedFusions([], 1, (ArribaExonIndex)null!));
        yield return Case("NullExonIndexIntronicFraction", () => FilterArribaEndToEnd([], (ArribaExonIndex)null!));
        yield return Case("NullCoverage", () => FilterArribaMarginalReadThrough([], null!));
    }

    [TestCaseSource(nameof(InvalidArguments))]
    public void InvalidArguments_ThrowArgumentException(TestDelegate action) => Assert.That(action, NUnit.Framework.Throws.InstanceOf<ArgumentException>());

    [Test]
    public void NoFragments_GiveNoEvents()
    {
        ArribaGeneAnnotation annotation = new([Gene], []);
        Assert.Multiple(() =>
        {
            Assert.That(AnnotateArribaFragments([], annotation), Is.SameAs(annotation));
            Assert.That(FindArribaFusions([], annotation.ExonIndex, 200), Is.Empty);
            Assert.That(DetectArribaStrandedness([], annotation), Is.EqualTo(ArribaStrandedness.No));
            Assert.That(MarkArribaMultimappers([]), Is.Zero);
        });
    }
}
