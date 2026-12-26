using System.Globalization;
using FsCheck;
using Seqeron.Genomics.Tests.Unit.Oncology;
using static Seqeron.Genomics.Oncology.OncologyAnalyzer;

namespace Seqeron.Genomics.Tests.Properties;

/// <summary>
/// Properties of the functions that were ported from Arriba v2.5.1 (ONCO-FUSION-001 and 003), read from its source:
/// <list type="bullet">
/// <item>The stages of <c>main()</c> only take events away, apart from the stages <c>internal_tandem_duplication</c>, <c>known_fusions</c>, <c>spliced</c>, <c>many_spliced</c>, <c>genomic_support</c> and <c>isoforms</c>, which only bring some back. A
/// filter looks at events with <c>FILTER_none</c> only, so a second pass changes nothing, and it returns the number of events that are left.</item>
/// <item><c>select_most_supported_breakpoints</c>: one event per pair of genes and directions, the one with the best kinds of support, then the most reads.</item>
/// <item><c>is_homolog</c>: the shorter gene is looked for in the longer one, so the order of two genes of different length has no effect; a copy of a gene is found on either strand; a lower identity finds more.</item>
/// <item><c>annotate_retained_protein_domains</c>: the segments of a name are added up and the share is rounded down; the two sides of a cut complement each other.</item>
/// <item>The table is made of the events: positions are 1-based there and 0-based in the event.</item>
/// </list>
/// </summary>
[TestFixture]
[Category("Property")]
[Category("Oncology")]
public class OncologyArribaProperties
{
    // ------------------------------------------------------------------------------------------------ whole runs

    private static ArribaRun Run(ArribaPipelineOracle.Input input, Func<ArribaOptions, ArribaOptions>? change = null) =>
        RunArriba(input.Assembly, input.AnnotationRecords, input.Records, input.ChimericRecords, change is null ? input.Options : change(input.Options));

    private static IEnumerable<TestCaseData> StoredInputs => ArribaPipelineOracle.StoredInputs.Value.Select(c => new TestCaseData(c.Input).SetArgDisplayNames(c.Name));

    private static readonly HashSet<string> RecoverStages =
        [.. new[] { ArribaFilter.InternalTandemDuplication, ArribaFilter.KnownFusions, ArribaFilter.Spliced, ArribaFilter.ManySpliced, ArribaFilter.GenomicSupport, ArribaFilter.Isoforms }.Select(GetArribaFilterName)];

    // These stages do not count events with a viral contig, or read-through events between two intergenic regions, although they leave them alone.
    private static readonly HashSet<string> StagesWithIncompleteCount = [.. new[] { ArribaFilter.Intronic, ArribaFilter.EndToEnd, ArribaFilter.MarginalReadThrough }.Select(GetArribaFilterName)];

    [TestCaseSource(nameof(StoredInputs))]
    public void RunArriba_EveryStage_OnlyDiscardsOrOnlyRecovers(object stored)
    {
        ArribaRun run = Run((ArribaPipelineOracle.Input)stored);
        Assert.Multiple(() =>
        {
            Assert.That(run.Remaining.Concat(run.Discarded), Is.EquivalentTo(run.Events), "every event is in one of the two lists");
            Assert.That(run.Remaining.Select(e => e.Filter), Is.All.EqualTo(ArribaFilter.None));
            Assert.That(run.Discarded.Select(e => e.Filter), Is.All.Not.EqualTo(ArribaFilter.None));

            ArribaStageCount[] stages = [.. run.Stages];
            int events = Array.FindIndex(stages, s => s.Name == "find_fusions"), fragments = Array.FindIndex(stages, s => s.Name == "mark_multimappers");
            Assert.That(stages[(fragments + 1)..events].Select(s => s.Count), Is.Ordered.Descending, "filters of fragments");
            ArribaStageCount[] ofEvents = [.. stages[events..].Where(s => s.Name != "mark_genomic_support")];
            foreach ((ArribaStageCount before, ArribaStageCount after) in ofEvents.Zip(ofEvents.Skip(1)))
            {
                if (RecoverStages.Contains(after.Name))
                {
                    Assert.That(after.Count, Is.GreaterThanOrEqualTo(before.Count), after.Name);
                }
                else if (!StagesWithIncompleteCount.Contains(before.Name))
                {
                    Assert.That(after.Count, Is.LessThanOrEqualTo(before.Count), after.Name);
                }
            }

            if (ofEvents[^1].Name == GetArribaFilterName(ArribaFilter.Isoforms))
            {
                Assert.That(ofEvents[^1].Count, Is.EqualTo(run.Remaining.Count), "the last stage");
            }
        });
    }

    [TestCaseSource(nameof(StoredInputs))]
    public void RunArriba_AllFiltersDisabled_DiscardsNothing(object stored)
    {
        var input = (ArribaPipelineOracle.Input)stored;

        // Without the filter for contigs of no interest every contig needs a sequence.
        (string Name, string Sequence)[] others = [.. (input.Alignments + "\n" + input.ChimericAlignments).Split('\n').Where(l => l.StartsWith("@SQ", StringComparison.Ordinal)).Select(l => l.Split('\t')).DistinctBy(f => f[1])
            .Select(f => (f[1][3..], new string('N', int.Parse(f[2][3..], CultureInfo.InvariantCulture)))).Concat(input.AnnotationRecords.Select(r => (r.Seqid, new string('N', 5000))).DistinctBy(r => r.Seqid)).DistinctBy(c => WithoutChr(c.Item1)).ExceptBy(input.Assembly.Select(c => WithoutChr(c.Name)), c => WithoutChr(c.Item1))];
        ArribaRun run = RunArriba([.. input.Assembly, .. others], input.AnnotationRecords, input.Records, input.ChimericRecords, input.Options with { DisabledFilters = Enum.GetValues<ArribaFilter>().ToHashSet() });
        Assert.That(run.Discarded, Is.Empty);
        Assert.That(run.Events, Is.Not.Empty);

        static string WithoutChr(string name) => (name.StartsWith("chr", StringComparison.Ordinal) ? name[3..] : name) is var contig && contig == "M" ? "MT" : contig;
    }

    /// <summary>The table and the transcripts are those of the events: 0-based positions become 1-based ones, and the bases next to the junction are the bases of the genome at the breakpoints.</summary>
    [Test]
    public void RunArriba_TableAndTranscripts_BelongToTheEvents()
    {
        (int Rows, int Bases) compared = ArribaPipelineOracle.StoredInputs.Value.Select(c => CompareTableWithEvents(Run(c.Input))).Aggregate((a, b) => (a.Item1 + b.Item1, a.Item2 + b.Item2));
        Assert.That(compared.Rows, Is.EqualTo(2796));
        Assert.That(compared.Bases, Is.GreaterThan(1000));
    }

    private static (int Rows, int Bases) CompareTableWithEvents(ArribaRun run)
    {
        int rowCount = 0, bases = 0;
        foreach (bool discarded in new[] { false, true })
        {
            IReadOnlyList<ArribaOutputRow> rows = GetArribaOutputRows(run, discarded);
            Assert.That(rows.Select(r => r.Event), Is.EquivalentTo(discarded ? run.Discarded : run.Remaining));
            rowCount += rows.Count;
            foreach (ArribaOutputRow row in rows)
            {
                ArribaFusionEvent e = row.Event!;
                string[] places = [Place(e.Contig1, e.Breakpoint1), Place(e.Contig2, e.Breakpoint2)];
                Assert.That(new[] { row.Breakpoint1, row.Breakpoint2 }, Is.EqualTo(e.TranscriptStartsInGene1 ? places : places.Reverse()));
                (int contig5, int at5, int contig3, int at3) = e.TranscriptStartsInGene1 ? (e.Contig1, e.Breakpoint1, e.Contig2, e.Breakpoint2) : (e.Contig2, e.Breakpoint2, e.Contig1, e.Breakpoint1);
                foreach (FusionTranscriptPair pair in PairsOf(e).Where(p => p.FusionCdna is not null))
                {
                    Assert.That(pair.FusionCdna, Is.EqualTo(pair.RetainedFivePrimeCdna + pair.RetainedThreePrimeCdna));
                    AssertBase(pair.FivePrime, contig5, at5, pair.RetainedFivePrimeCdna!, isLast: true);
                    AssertBase(pair.ThreePrime!, contig3, at3, pair.RetainedThreePrimeCdna!, isLast: false);
                }
            }
        }

        return (rowCount, bases);

        // Some stored alignments are hard-clipped in the primary record. Then the transcript cannot be put together, which is documented.
        IReadOnlyList<FusionTranscriptPair> PairsOf(ArribaFusionEvent e)
        {
            try
            {
                return ResolveFusionTranscripts(e, run).Pairs;
            }
            catch (ArgumentException x) when (x.Message.EndsWith("a primary alignment must not be hard-clipped.", StringComparison.Ordinal))
            {
                return [];
            }
        }

        string Place(int contig, int position) => string.Create(CultureInfo.InvariantCulture, $"{run.Reads.ContigNames[contig]}:{position + 1}");

        void AssertBase(FusionTranscript transcript, int contig, int position, string cdna, bool isLast)
        {
            // The random annotations have transcripts with overlapping exons, in which the breakpoint is not the end of the retained part.
            bool isDisjoint = transcript.Exons.Zip(transcript.Exons.Skip(1)).All(x => x.First.End < x.Second.Start);
            if (cdna.Length > 0 && isDisjoint && transcript.Exons.Any(x => x.Start <= position + 1 && position + 1 <= x.End))
            {
                bases++;
                char reference = char.ToUpperInvariant(run.Assembly[contig][position]);
                Assert.That(char.ToUpperInvariant(isLast ? cdna[^1] : cdna[0]), Is.EqualTo(transcript.OnForwardStrand ? reference : SequenceExtensions.GetComplementBase(reference)));
            }
        }
    }

    /// <summary>Which reads are mis-mapped does not depend on the threshold; the lower the share of them that is allowed, the more events are discarded.</summary>
    [Test]
    public void FilterArribaMismappers_LowerFraction_DiscardsAtLeastTheSameEvents()
    {
        int[] discarded = new int[4];
        foreach ((string name, ArribaPipelineOracle.Input input) in ArribaPipelineOracle.StoredInputs.Value.Where((_, i) => i % 3 == 0))
        {
            HashSet<int>? before = null;
            string? reads = null;
            foreach ((float fraction, int k) in new[] { 1f, 0.8f, 0.4f, 0f }.Select((f, k) => (f, k)))
            {
                ArribaRun run = Run(input, o => o with { DisabledFilters = new HashSet<ArribaFilter>(o.DisabledFilters) { ArribaFilter.Mismappers, ArribaFilter.Homologs, ArribaFilter.RelativeSupport, ArribaFilter.MinSupport } });
                var index = new ArribaKmerIndex(run.Events, run.Assembly, run.MaxMateGap + 200);
                int remaining = FilterArribaMismappers(run.Events, index, run.Assembly, run.Annotation.ExonIndex, run.MaxMateGap, fraction);
                Assert.That(remaining, Is.EqualTo(run.Events.Count(e => e.Filter == ArribaFilter.None)));
                HashSet<int> now = [.. Enumerable.Range(0, run.Events.Count).Where(i => run.Events[i].Filter == ArribaFilter.Mismappers)];
                string mismapped = string.Join(',', run.Reads.Fragments.Where(f => f.Filter == ArribaFilter.Mismappers).Select(f => f.Name));
                Assert.That(now.IsSupersetOf(before ?? []), $"{name} {fraction}");
                Assert.That(mismapped, Is.EqualTo(reads ?? mismapped), $"{name} {fraction}");
                (before, reads) = (now, mismapped);
                discarded[k] += now.Count;
            }
        }

        Assert.That(discarded, Is.Ordered);
        Assert.That(discarded[^1], Is.GreaterThan(discarded[0]));
    }

    // ------------------------------------------------------------------------------------------------ filters of events

    private static ArribaGene[] RandomGenes(Random random) =>
    [
        .. Enumerable.Range(0, 5).Select(i =>
        {
            int start = 20000 + random.Next(30000), length = random.Next(200, 6000);
            bool isDummy = random.Next(6) == 0;
            return new ArribaGene { Id = i, Contig = random.Next(2), Start = start, End = start + length, ForwardStrand = random.Next(2) == 0, IsDummy = isDummy, IsProteinCoding = !isDummy && random.Next(3) > 0, ExonicLength = length / 2 };
        })
    ];

    private static readonly ArribaFilter[] States = [ArribaFilter.None, ArribaFilter.None, ArribaFilter.None, .. Enum.GetValues<ArribaFilter>()];

    private static ArribaFusionEvent[] RandomEvents(Random random, ArribaGene[] genes) =>
    [
        .. Enumerable.Range(0, 40).Select(_ =>
        {
            // Positions on a coarse grid with small steps, so that events share breakpoints and lie next to each other.
            (int Contig, int Position, ArribaGene Gene)[] sides = [.. random.GetItems(genes, 2).Select(g => (g.Contig, Math.Min(g.End, g.Start + (random.Next(1 + (int)g.Length / 500) * 500) + random.Next(4)), g)).OrderBy(s => (s.Contig, s.Item2))];
            bool supported = random.Next(3) == 0;
            return new ArribaFusionEvent
            {
                Gene1 = sides[0].Gene, Gene2 = sides[1].Gene, Contig1 = sides[0].Contig, Contig2 = sides[1].Contig, Breakpoint1 = sides[0].Position, Breakpoint2 = sides[1].Position,
                Direction1 = (BreakpointDirection)random.Next(2), Direction2 = (BreakpointDirection)random.Next(2), SplitReads1 = random.Next(4), SplitReads2 = random.Next(4), DiscordantMates = random.Next(4),
                Exonic1 = random.Next(2) == 0, Exonic2 = random.Next(2) == 0, Spliced1 = random.Next(2) == 0, Spliced2 = random.Next(2) == 0, AnchorStart1 = sides[0].Position - random.Next(60), AnchorStart2 = sides[1].Position + random.Next(60),
                EValue = random.NextSingle(), Confidence = (ArribaConfidence)random.Next(3), Filter = States[random.Next(States.Length)], HasExonicSplitRead = random.Next(2) == 0,
                ClosestGenomicBreakpoint1 = supported ? sides[0].Position : -1, ClosestGenomicBreakpoint2 = supported ? sides[1].Position : -1
            };
        })
    ];

    private static string Sequence(ArribaGene gene) => new(new Random(gene.Id / 2).GetItems("ACGT".AsSpan(), 6100)); // the genes 0 and 1, and 2 and 3, are copies

    private static readonly Dictionary<string, int> ContigIds = new(StringComparer.Ordinal) { ["1"] = 0, ["2"] = 1 };

    private static readonly (ArribaFilter Filter, Func<IReadOnlyList<ArribaFusionEvent>, int> Apply)[] DiscardingStages =
    [
        (ArribaFilter.MinSupport, e => FilterArribaMinSupport(e, 4)), (ArribaFilter.NonCodingNeighbors, FilterArribaNonCodingNeighbors), (ArribaFilter.ShortAnchor, e => FilterArribaShortAnchor(e, 23)),
        (ArribaFilter.IntragenicExonic, e => FilterArribaIntragenicBothExonic(e, f => (f.Breakpoint2 - f.Breakpoint1) / 5)), (ArribaFilter.EndToEnd, e => FilterArribaEndToEnd(e, g => g.Length % 2 == 0 ? 0.9f : 0.1f)),
        (ArribaFilter.RelativeSupport, e => FilterArribaRelativeSupport(e, 0.4f)), (ArribaFilter.NoGenomicSupport, e => FilterArribaNoGenomicSupport(e)), (ArribaFilter.Intronic, e => FilterArribaBothIntronic(e)),
        (ArribaFilter.SelectBest, SelectMostSupportedBreakpoints), (ArribaFilter.Homologs, e => FilterArribaHomologs(e, Sequence)),
        (ArribaFilter.Blacklist, e => FilterArribaBlacklistedRanges(e, ["1:20000-30000\tlow_support", "2:1-40000\t1:1-30000", "+1:25001\tany", "2:1-60000\tread_through"], ContigIds, new Dictionary<string, ArribaGene>(), 0.3f, 200))
    ];

    private static readonly (string Name, Func<IReadOnlyList<ArribaFusionEvent>, int> Apply, bool IsIdempotent)[] RecoveringStages =
    [
        ("many_spliced", e => RecoverManySpliced(e, 2), true), ("genomic_support", RecoverArribaGenomicSupport, true),
        ("isoforms", RecoverIsoforms, false) // a recovered isoform can stand for its genes in the next pass
    ];

    /// <summary>The condition in <c>recover_genomic_support</c> (<c>filter_genomic_support.cpp</c>).</summary>
    private static readonly HashSet<ArribaFilter> RecoveredByGenomicSupport =
        [ArribaFilter.EndToEnd, ArribaFilter.Intronic, ArribaFilter.Mismappers, ArribaFilter.NoCoverage, ArribaFilter.InVitro, ArribaFilter.RelativeSupport];

    [FsCheck.NUnit.Property(MaxTest = 400)]
    public Property ArribaFilters_RandomEvents_OnlyDiscardAndChangeNothingInASecondPass() => RandomSeeds.ForAll(seed =>
    {
        foreach ((ArribaFilter filter, Func<IReadOnlyList<ArribaFusionEvent>, int> apply) in DiscardingStages)
        {
            var random = new Random(seed);
            ArribaFusionEvent[] events = RandomEvents(random, RandomGenes(random));
            ArribaFilter[] before = [.. events.Select(e => e.Filter)];
            int remaining = apply(events);
            ArribaFilter[] after = [.. events.Select(e => e.Filter)];
            Assert.That(remaining, Is.EqualTo(after.Count(f => f == ArribaFilter.None)), $"{filter}");
            // The blacklist also names itself as the filter of discarded events that the stage genomic_support could bring back.
            Assert.That(before.Zip(after).Zip(events).All(f => f.First.First == f.First.Second || (f.First.Second == filter && (f.First.First == ArribaFilter.None || (filter == ArribaFilter.Blacklist && f.Second.ClosestGenomicBreakpoint1 >= 0)))), $"{filter}");
            Assert.That(apply(events), Is.EqualTo(remaining), $"{filter} again");
            Assert.That(events.Select(e => e.Filter), Is.EqualTo(after), $"{filter} again");
        }

        foreach ((string name, Func<IReadOnlyList<ArribaFusionEvent>, int> apply, bool isIdempotent) in RecoveringStages)
        {
            var random = new Random(seed);
            ArribaFusionEvent[] events = RandomEvents(random, RandomGenes(random));
            ArribaFilter[] before = [.. events.Select(e => e.Filter)];
            int remaining = apply(events);
            ArribaFilter[] after = [.. events.Select(e => e.Filter)];
            Assert.That(remaining, Is.EqualTo(after.Count(f => f == ArribaFilter.None)), name);
            Assert.That(before.Zip(after).All(f => f.First == f.Second || f.Second == ArribaFilter.None), name);
            if (name == "genomic_support")
            {
                Assert.That(after, Is.EqualTo(before.Zip(events, (f, e) => e.ClosestGenomicBreakpoint1 >= 0 && RecoveredByGenomicSupport.Contains(f) ? ArribaFilter.None : f)));
            }

            if (isIdempotent)
            {
                Assert.That((apply(events), string.Join(' ', events.Select(e => e.Filter))), Is.EqualTo((remaining, string.Join(' ', after))), name + " again");
            }
        }
    });

    /// <summary>Merging takes the split reads of a discarded neighbour over. It may name another filter for an event that was discarded before (an internal tandem duplication), but brings none back.</summary>
    [FsCheck.NUnit.Property(MaxTest = 300)]
    public Property MergeAdjacentFusions_RandomEvents_KeepsOrAddsSplitReads() => RandomSeeds.ForAll(seed =>
    {
        var random = new Random(seed);
        ArribaFusionEvent[] events = RandomEvents(random, RandomGenes(random));
        (ArribaFilter Filter, int Reads)[] before = [.. events.Select(e => (e.Filter, e.SplitReads1 + e.SplitReads2))];
        int remaining = MergeAdjacentFusions(events);
        Assert.That(remaining, Is.EqualTo(events.Count(e => e.Filter == ArribaFilter.None)));
        foreach ((ArribaFusionEvent e, (ArribaFilter filter, int reads)) in events.Zip(before))
        {
            Assert.That(e.Filter == filter || e.Filter == ArribaFilter.MergeAdjacent);
            Assert.That(e.SplitReads1 + e.SplitReads2, Is.GreaterThanOrEqualTo(reads));
        }
    });

    [FsCheck.NUnit.Property(MaxTest = 300)]
    public Property ArribaThresholds_StricterValues_KeepASubset() => RandomSeeds.ForAll(seed =>
    {
        foreach ((string name, Func<IReadOnlyList<ArribaFusionEvent>, int, int> apply) in new (string, Func<IReadOnlyList<ArribaFusionEvent>, int, int>)[]
        {
            ("min_support", (e, k) => FilterArribaMinSupport(e, k)), ("short_anchor", (e, k) => FilterArribaShortAnchor(e, k * 8)), ("relative_support", (e, k) => FilterArribaRelativeSupport(e, 1f / (k + 1))),
            ("intragenic_exonic", (e, k) => FilterArribaIntragenicBothExonic(e, f => (f.Breakpoint2 - f.Breakpoint1) / 5, k * 0.1f)), ("many_spliced", (e, k) => RecoverManySpliced(e, k + 1))
        })
        {
            HashSet<int>? wider = null;
            for (int k = 0; k < 8; k++)
            {
                var random = new Random(seed);
                ArribaFusionEvent[] events = RandomEvents(random, RandomGenes(random));
                apply(events, k);
                HashSet<int> kept = [.. Enumerable.Range(0, events.Length).Where(i => events[i].Filter == ArribaFilter.None)];
                Assert.That(wider is null || kept.IsSubsetOf(wider), $"{name} {k}");
                wider = kept;
            }
        }
    });

    /// <summary>Restated from <c>select_best.cpp</c>: split reads in both genes, split reads in one gene and discordant mates, split reads in one gene, mates only; then the number of reads.</summary>
    [FsCheck.NUnit.Property(MaxTest = 300)]
    public Property SelectMostSupportedBreakpoints_RandomEvents_KeepsTheBestOfEveryPair() => RandomSeeds.ForAll(seed =>
    {
        var random = new Random(seed);
        ArribaFusionEvent[] events = RandomEvents(random, RandomGenes(random));
        ArribaFusionEvent[][] groups = [.. events.Where(e => e.Filter == ArribaFilter.None).GroupBy(e => (e.Gene1, e.Gene2, e.Direction1, e.Direction2)).Select(g => g.ToArray())];
        Assert.That(SelectMostSupportedBreakpoints(events), Is.EqualTo(groups.Length));
        foreach (ArribaFusionEvent[] group in groups)
        {
            ArribaFusionEvent kept = group.Single(e => e.Filter == ArribaFilter.None);
            Assert.That(Support(kept), Is.EqualTo(group.Max(Support)));
            Assert.That(group.Where(e => e != kept).Select(e => e.Filter), Is.All.EqualTo(ArribaFilter.SelectBest));
        }

        static (int, long) Support(ArribaFusionEvent e) => (((e.SplitReads1 > 0 ? 1 : 0) + (e.SplitReads2 > 0 ? 1 : 0), e.DiscordantMates > 0) switch { (2, _) => 3, (1, true) => 2, (1, false) => 1, _ => 0 }, e.SupportingReads);
    });

    // ------------------------------------------------------------------------------------------------ homologs

    [FsCheck.NUnit.Property(MaxTest = 300)]
    public Property IsArribaHomolog_CopiesOfAGene_AreFoundInAnyOrderOnBothStrands() => RandomSeeds.ForAll(seed =>
    {
        var random = new Random(seed);
        int length = random.Next(100, 800), extra = random.Next(1, 300);
        string copy = new(random.GetItems("ACGT".AsSpan(), length));
        bool isReverse = random.Next(2) == 0;
        string placed = isReverse ? string.Concat(Enumerable.Reverse(copy).Select(b => b switch { 'A' => 'T', 'C' => 'G', 'G' => 'C', _ => 'A' })) : copy;
        string[] contigs = [RandomBases(50) + copy + RandomBases(50), RandomBases(70) + placed + RandomBases(extra + 50)];
        var small = new ArribaGene { Contig = 0, Start = 50, End = 50 + length - 1, ForwardStrand = true };
        var big = new ArribaGene { Contig = 1, Start = 70, End = 70 + length - 1 + extra, ForwardStrand = !isReverse };
        var assembly = new Dictionary<int, string> { [0] = contigs[0], [1] = contigs[1] };
        var index = new ArribaKmerIndex([new ArribaFusionEvent { Gene1 = small, Gene2 = big }], assembly, 100);
        Assert.That(IsArribaHomolog(small, big, index, assembly), Is.True);
        Assert.That(IsArribaHomolog(small, big, g => contigs[g.Contig][g.Start..]), Is.True, "without index");

        // A gene of which only a part is copied: the answer changes once at most, from yes to no, as the identity rises.
        var partial = new ArribaGene { Contig = 0, Start = random.Next(50), End = Math.Min(contigs[0].Length - 1, 50 + length - 1 + random.Next(50)), ForwardStrand = random.Next(3) > 0 };
        bool[] answers = [.. new[] { 0.05f, 0.1f, 0.3f, 0.5f, 0.7f, 0.9f, 1f }.Select(identity => IsArribaHomolog(partial, big, index, assembly, identity))];
        Assert.That(answers.Select(a => a ? 0 : 1), Is.Ordered);
        if (partial.Length != big.Length)
        {
            Assert.That(new[] { 0.05f, 0.1f, 0.3f, 0.5f, 0.7f, 0.9f, 1f }.Select(identity => IsArribaHomolog(big, partial, index, assembly, identity)), Is.EqualTo(answers), "genes exchanged");
        }

        string RandomBases(int count) => new(random.GetItems("ACGT".AsSpan(), count));
    });

    // ------------------------------------------------------------------------------------------------ rules of the blacklist and of known fusions

    /// <summary>1-based ranges become 0-based ones, with or without <c>chr</c>; the strand is optional.</summary>
    [FsCheck.NUnit.Property(MaxTest = 300)]
    public Property ParseArribaBlacklistItem_Ranges_AreReadWithAndWithoutChr() => RandomSeeds.ForAll(seed =>
    {
        var random = new Random(seed);
        int contig = random.Next(2), start = random.Next(1, 1_000_000), end = start + (random.Next(3) == 0 ? 0 : random.Next(1000));
        string strand = random.GetItems(["", "+", "-"], 1)[0], range = start == end && random.Next(2) == 0 ? $"{start}" : $"{start}-{end}";
        foreach (string prefix in new[] { "", "chr" })
        {
            ArribaBlacklistItem? item = ParseArribaBlacklistItem($"{strand}{prefix}{contig + 1}:{range}", ContigIds, new Dictionary<string, ArribaGene>(), random.Next(2) == 0);
            Assert.That(item, Is.Not.Null);
            Assert.That((item!.Type, item.Contig, item.Start, item.End, item.StrandDefined, item.StrandDefined && item.ForwardStrand),
                Is.EqualTo((start == end ? ArribaBlacklistItemType.Position : ArribaBlacklistItemType.Range, contig, start - 1, end - 1, strand != "", strand == "+")));
        }
    });

    // ------------------------------------------------------------------------------------------------ transcripts and protein domains

    /// <summary>The cDNA of a pair, from the exons and the genome.</summary>
    [FsCheck.NUnit.Property(MaxTest = 400)]
    public Property ResolveFusionTranscripts_RandomGenes_KeepTheExonBasesUpToTheBreakpoints() => RandomSeeds.ForAll(seed =>
    {
        var random = new Random(seed);
        RandomFusionGenes genes = RandomFusionGenes.Create(random);
        FusionGeneAnnotation annotation = genes.BuildAnnotation();
        FusionGene[] partners = [annotation.FindGene("ID_G0")!, annotation.FindGene("ID_G1")!];
        long[] positions = [.. partners.Select(g => (long)random.Next((int)g.Start, (int)g.End + 1))];
        FusionTranscriptResolution result = ResolveFusionTranscripts(annotation, partners[0], At(0), partners[1], At(1), new FusionTranscriptOptions(genes.Bases));
        Assert.That((result.FivePrimeSense, result.ThreePrimeSense, result.Pairs.Count), Is.EqualTo((true, true, partners[0].Transcripts.Count * partners[1].Transcripts.Count)));
        Assert.That(result.Selected is null || result.Selected.ThreePrime is null || result.Pairs.Contains(result.Selected), "one of the pairs, or the 5' isoform alone when no 3' isoform is transcribed");
        foreach (FusionTranscriptPair pair in result.Pairs)
        {
            if (pair.FusionCdna is not null)
            {
                Assert.That(pair.RetainedFivePrimeCdna, Is.EqualTo(Bases(0, pair.FivePrime)));
                Assert.That(pair.RetainedThreePrimeCdna, Is.EqualTo(Bases(1, pair.ThreePrime!)));
            }

            Assert.That(pair.FivePrimeCdsLength, Is.InRange(0, pair.FivePrimeCds?.Length ?? 0));
            Assert.That(pair.ThreePrimeCdsOffset, Is.InRange(0, pair.ThreePrimeCds?.Length ?? 0));
            if (pair.Protein is { } protein)
            {
                Assert.That(protein.ChimericCds, Is.EqualTo(pair.FivePrimeCds![..pair.FivePrimeCdsLength] + pair.ThreePrimeCds![pair.ThreePrimeCdsOffset..]));
            }
        }

        FusionGenomicBreakpoint At(int partner) => new(partners[partner].Chromosome, positions[partner], partners[partner].OnForwardStrand == (partner == 0) ? BreakpointDirection.Downstream : BreakpointDirection.Upstream);

        string Bases(int partner, FusionTranscript transcript)
        {
            bool lower = At(partner).Direction == BreakpointDirection.Downstream;
            string bases = string.Concat(transcript.Exons.SelectMany(e => Enumerable.Range((int)e.Start, (int)(e.End - e.Start + 1))).Where(p => lower ? p <= positions[partner] : p >= positions[partner])
                .Select(p => genes.Contigs[partners[partner].Chromosome][p - 1]));
            return transcript.OnForwardStrand ? bases : string.Concat(Enumerable.Reverse(bases).Select(b => b switch { 'A' => 'T', 'C' => 'G', 'G' => 'C', _ => 'A' }));
        }
    });

    [FsCheck.NUnit.Property(MaxTest = 400)]
    public Property GetRetainedProteinDomains_RandomDomains_AddUpToTheWholeDomain() => RandomSeeds.ForAll(seed =>
    {
        var random = new Random(seed);
        FusionGeneAnnotation annotation = RandomFusionGenes.Create(random).BuildAnnotation();
        FusionGene gene = annotation.FindGene("ID_G0")!;

        // Disjoint segments with few names, or overlapping ones with a name each: in both cases every base of a name counts once.
        bool isDisjoint = random.Next(2) == 0;
        int[] cuts = [.. Enumerable.Range((int)gene.Start, (int)(gene.End - gene.Start + 1)).OrderBy(_ => random.Next()).Take(12).Order()];
        (string Name, int Start, int End)[] segments = isDisjoint
            ? [.. cuts.Chunk(2).Where(c => c.Length == 2).Select(c => ("D" + random.Next(3), c[0], c[1]))]
            : [.. Enumerable.Range(0, 6).Select(i => ("D" + i, random.GetItems(cuts, 2).Order().ToArray())).Select(s => (s.Item1, s.Item2[0], s.Item2[1]))];
        FusionProteinDomainAnnotation domains = LoadProteinDomains(segments.Select(s => $"chr1\tx\tprotein_domain\t{s.Start}\t{s.End}\t.\t.\t.\tgene_id=ID_G0;gene_name=G0;Name={s.Name}"), annotation);
        Assert.That((domains.Domains.Count, domains.SkippedRecords), Is.EqualTo((segments.Length, 0)));

        long position = random.Next((int)gene.Start, (int)gene.End);
        FusionTranscribedStrand strand = gene.OnForwardStrand ? FusionTranscribedStrand.Forward : FusionTranscribedStrand.Reverse;
        Dictionary<string, int> lower = Retained(position, BreakpointDirection.Downstream), higher = Retained(position + 1, BreakpointDirection.Upstream);
        if (!gene.IsProteinCoding)
        {
            Assert.That(lower.Count + higher.Count, Is.Zero);
            return;
        }

        foreach (IGrouping<string, (string Name, int Start, int End)> domain in segments.GroupBy(s => s.Name))
        {
            long total = domain.Sum(s => s.End - s.Start + 1L), below = domain.Sum(s => Math.Clamp(position - s.Start + 1, 0, s.End - s.Start + 1L));
            Assert.That(lower.GetValueOrDefault(domain.Key, -1), Is.EqualTo(below == 0 ? -1 : below * 100 / total));
            Assert.That(higher.GetValueOrDefault(domain.Key, -1), Is.EqualTo(below == total ? -1 : (total - below) * 100 / total));
        }

        Assert.That(GetRetainedProteinDomains(domains, gene, new FusionGenomicBreakpoint("chr1", position, BreakpointDirection.Downstream), gene.OnForwardStrand ? FusionTranscribedStrand.Reverse : FusionTranscribedStrand.Forward), Is.Empty, "other strand");

        Dictionary<string, int> Retained(long at, BreakpointDirection direction) =>
            GetRetainedProteinDomains(domains, gene, new FusionGenomicBreakpoint("chr1", at, direction), strand).ToDictionary(d => d.Name, d => d.RetainedPercent, StringComparer.Ordinal);
    });
}
