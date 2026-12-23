using System.Globalization;
using Seqeron.Genomics.Oncology;
using static Seqeron.Genomics.Oncology.OncologyAnalyzer;

namespace Seqeron.Genomics.Tests.Unit.Oncology;

/// <summary>
/// Replays the output of TestData/Oncology/harness15.cpp (Arriba v2.5.1, all stages in the order of <c>main()</c>) with the C# stages: only the initial state is read
/// (genome, annotation, coverage, fragments, events as <c>find_fusions</c> returns them); from there on every stage works on what the C# stages before it left behind.
/// </summary>
internal static class ArribaChainOracle
{
    /// <summary>The comparison of one case.</summary>
    internal sealed class CaseResult
    {
        public required string Id { get; init; }

        /// <summary>Events and events that are internal tandem duplications (<c>is_internal_tandem_duplication(100)</c>).</summary>
        public int Events, TandemDuplications;

        public int Fragments;

        /// <summary>Stage names in the order they ran.</summary>
        public List<string> Stages { get; } = new();

        /// <summary>Compared values: filters of fragments, states of events (filter, counts, e-value, confidence, genomic breakpoints) after a stage, returned numbers, read lists.</summary>
        public int Comparisons;

        /// <summary>One line per difference.</summary>
        public List<string> Differences { get; } = new();

        /// <summary>Indices of the events that differ after at least one stage, whose lists differ, and whose filter differs after the last stage.</summary>
        public HashSet<int> DifferentEvents { get; } = new();

        public HashSet<int> DifferentLists { get; } = new();

        public HashSet<int> DifferentFinalFilter { get; } = new();

        /// <summary>Indices of the internal tandem duplications.</summary>
        public HashSet<int> TandemDuplicationIndices { get; } = new();

        /// <summary>Arriba's final filter of every event.</summary>
        public ArribaFilter[] FinalFilters { get; set; } = Array.Empty<ArribaFilter>();

        /// <summary>Filters that the stages set on events or fragments, and "stage+" for a stage that recovered an event.</summary>
        public HashSet<string> Effects { get; } = new();
    }

    private const int MaxItdLength = 100;

    private static int I(string s) => int.Parse(s, CultureInfo.InvariantCulture);

    /// <param name="lines">Output of the harness.</param>
    /// <param name="editReference">Applied to every reference sequence (e.g. to change the case of the letters).</param>
    /// <param name="editRead">Applied to every read sequence.</param>
    public static IEnumerable<CaseResult> Replay(IEnumerable<string> lines, Func<string, string>? editReference = null, Func<string, string>? editRead = null)
    {
        var block = new List<string>();
        foreach (string line in lines)
        {
            if (line == "ENDCASE")
            {
                yield return ReplayCase(block, editReference ?? (s => s), editRead ?? (s => s));
                block.Clear();
            }
            else if (line.Length > 0 && line[0] != '#')
            {
                block.Add(line);
            }
        }
    }

    private static CaseResult ReplayCase(List<string> lines, Func<string, string> editReference, Func<string, string> editRead)
    {
        var result = new CaseResult { Id = lines[0].Split(' ')[1] };
        var parameters = new Dictionary<string, int>();
        var lengths = new List<int>();
        var viral = new List<bool>();
        var interesting = new List<bool>();
        var contigs = new Dictionary<string, int>();
        var assembly = new Dictionary<int, string>();
        ArribaCoverage? coverage = null;
        var genes = new List<ArribaGene>();
        var exons = new List<ArribaExon>();
        ArribaExonIndex? exonIndex = null;
        var fragments = new List<ArribaFragment>();
        var events = new List<ArribaFusionEvent>();
        int[] splicedDistances = Array.Empty<int>();
        float[] intronicFractions = Array.Empty<float>();
        var genomicSupport = new List<string>();
        var blacklist = new List<string>();
        var knownFusions = new List<string>();
        ArribaKmerIndex? kmerIndex = null;

        // the state Arriba is in
        int[] fragmentFilters = Array.Empty<int>();
        string[][] eventStates = Array.Empty<string[]>();
        var lists = new Dictionary<int, string>();
        string stage = "";
        int stageRemaining = 0;

        foreach (string line in lines)
        {
            string[] t = line.Split(' ');
            switch (t[0])
            {
                case "CONTIG":
                    contigs[t[2]] = I(t[1]);
                    interesting.Add(t[5] == "1");
                    lengths.Add(interesting[^1] ? I(t[3]) : 0); // not in the assembly: no coverage track
                    viral.Add(t[4] == "1");
                    break;
                case "SEQ":
                    assembly[I(t[1])] = editReference(t[2]);
                    break;
                case "COV":
                {
                    coverage ??= new ArribaCoverage(lengths);
                    int window = 0;
                    foreach (string run in t.Skip(2))
                    {
                        string[] v = run.Split('*');
                        for (int i = I(v[1]); i > 0; i--)
                        {
                            coverage.Coverage[I(t[1])][window++] = ushort.Parse(v[0], CultureInfo.InvariantCulture);
                        }
                    }

                    break;
                }
                case "FS":
                case "FE":
                    for (int i = 0; i < t[2].Length; i++)
                    {
                        (t[0] == "FS" ? coverage!.FragmentStarts : coverage!.FragmentEnds)[I(t[1])][i] = t[2][i] == '1';
                    }

                    break;
                case "PAR":
                    parameters[t[1]] = I(t[2]);
                    break;
                case "GENE":
                    genes.Add(new ArribaGene
                    {
                        Id = I(t[1]), Contig = I(t[2]), Start = I(t[3]), End = I(t[4]), ForwardStrand = t[5] == "1", IsProteinCoding = t[6] == "1", IsDummy = t[7] == "1",
                        ExonicLength = I(t[8]), Name = t[9]
                    });
                    break;
                case "EXON":
                    exons.Add(new ArribaExon
                    {
                        Gene = genes[I(t[1])], Start = I(t[2]), End = I(t[3]), HasPreviousExon = t[4] == "1", HasNextExon = t[5] == "1", CodingRegionStart = I(t[6]), CodingRegionEnd = I(t[7])
                    });
                    break;
                case "FRAG":
                    fragments.Add(ParseFragment(t, genes, editRead));
                    break;
                case "FSTAGE":
                {
                    exonIndex ??= new ArribaExonIndex(exons);
                    if (fragmentFilters.Length == 0)
                    {
                        fragmentFilters = new int[fragments.Count];
                    }

                    int remaining = RunReadStage(t[1]);
                    result.Stages.Add(t[1]);
                    ApplyFragmentChanges(t, 3);
                    CompareNumber(t[1], remaining, I(t[2]));
                    CompareFragments(t[1]);
                    break;
                }
                case "SWAP": // find_fusions orders the mates of discordant pairs by coordinate
                    for (int i = 0; i < fragments.Count; i++)
                    {
                        if (t[1][i] == '1')
                        {
                            ArribaFragment f = fragments[i];
                            fragments[i] = new ArribaFragment
                            {
                                Name = f.Name, IsMultimapper = f.IsMultimapper, IsDuplicate = f.IsDuplicate, Filter = f.Filter, Alignments = f.Alignments.Reverse().ToArray()
                            };
                        }
                    }

                    break;
                case "FUS":
                    events.Add(ParseEvent(t, genes));
                    break;
                case "LIST":
                    FillLists(events[I(t[1])], t, fragments);
                    lists[I(t[1])] = string.Join(' ', t.Skip(2));
                    break;
                case "SD":
                    splicedDistances = t.Skip(1).Select(I).ToArray();
                    break;
                case "IF":
                    intronicFractions = t.Skip(1).Select(s => float.Parse(s, CultureInfo.InvariantCulture)).ToArray();
                    break;
                case "GS":
                    genomicSupport.Add(line[3..]);
                    break;
                case "BL":
                    blacklist.Add(line[3..]);
                    break;
                case "KF":
                    knownFusions.Add(line[3..]);
                    break;
                case "ESTAGE":
                    if (eventStates.Length == 0)
                    {
                        eventStates = events.Select(e => StateOf(e)).ToArray();
                    }

                    stage = t[1];
                    stageRemaining = I(t[2]);
                    break;
                case "S":
                {
                    int i = I(t[1]);
                    bool wasDiscarded = eventStates[i][0] != "0";
                    eventStates[i] = t.Skip(2).ToArray();
                    if (wasDiscarded && t[2] == "0")
                    {
                        result.Effects.Add(stage + "+");
                    }

                    result.Effects.Add(((ArribaFilter)I(t[2])).ToString());
                    break;
                }
                case "R":
                {
                    int remaining = RunEventStage(stage);
                    result.Stages.Add(stage);
                    ApplyFragmentChanges(t, 1);
                    CompareNumber(stage, remaining, stageRemaining);
                    CompareEvents(stage);
                    CompareFragments(stage);
                    break;
                }
                case "LEND":
                    lists[I(t[1])] = string.Join(' ', t.Skip(2));
                    break;
            }
        }

        var indexOf = new Dictionary<ArribaFragment, int>();
        for (int i = 0; i < fragments.Count; i++)
        {
            indexOf[fragments[i]] = i;
        }

        for (int i = 0; i < events.Count; i++)
        {
            string Join(List<ArribaFragment> list) => string.Concat(list.Select(x => indexOf[x] + " "));
            string actual = $"{Join(events[i].SplitReadList1)}/ {Join(events[i].SplitReadList2)}/ {Join(events[i].DiscordantMateList)}".TrimEnd();
            result.Comparisons++;
            if (actual != lists[i].TrimEnd())
            {
                result.DifferentLists.Add(i);
                result.Differences.Add($"case {result.Id}, lists of event {i}: [{actual}], Arriba [{lists[i]}]");
            }

            if ((int)events[i].Filter != I(eventStates[i][0]))
            {
                result.DifferentFinalFilter.Add(i);
            }

            if (events[i].IsInternalTandemDuplication(MaxItdLength))
            {
                result.TandemDuplicationIndices.Add(i);
            }
        }

        result.Events = events.Count;
        result.TandemDuplications = result.TandemDuplicationIndices.Count;
        result.Fragments = fragments.Count;
        result.FinalFilters = eventStates.Select(s => (ArribaFilter)I(s[0])).ToArray();
        return result;

        void ApplyFragmentChanges(string[] t, int from)
        {
            for (int i = from; i < t.Length; i++)
            {
                if (t[i].Length > 0)
                {
                    string[] v = t[i].Split(':');
                    fragmentFilters[I(v[0])] = I(v[1]);
                    result.Effects.Add("read:" + (ArribaFilter)I(v[1]));
                }
            }
        }

        void CompareNumber(string name, int actual, int expected)
        {
            result.Comparisons++;
            if (actual != expected)
            {
                result.Differences.Add($"case {result.Id}, {name}: {actual} remaining, Arriba {expected}");
            }
        }

        void CompareFragments(string name)
        {
            for (int i = 0; i < fragments.Count; i++)
            {
                result.Comparisons++;
                if ((int)fragments[i].Filter != fragmentFilters[i])
                {
                    result.Differences.Add($"case {result.Id}, {name}, fragment {fragments[i].Name}: {fragments[i].Filter}, Arriba {(ArribaFilter)fragmentFilters[i]}");
                }
            }
        }

        void CompareEvents(string name)
        {
            for (int i = 0; i < events.Count; i++)
            {
                result.Comparisons++;
                string[] actual = StateOf(events[i]), expected = eventStates[i];
                bool same = true;
                for (int k = 0; k < actual.Length; k++)
                {
                    same &= k == 4 ? float.Parse(actual[k], CultureInfo.InvariantCulture).Equals(float.Parse(expected[k], CultureInfo.InvariantCulture)) : actual[k] == expected[k];
                }

                if (!same)
                {
                    result.DifferentEvents.Add(i);
                    result.Differences.Add($"case {result.Id}, {name}, event {i}: [{string.Join(' ', actual)}], Arriba [{string.Join(' ', expected)}]");
                }
            }
        }

        int RunReadStage(string name)
        {
            switch (name)
            {
                case "duplicates": return FilterArribaDuplicates(fragments);
                case "uninteresting_contigs": return FilterArribaUninterestingContigs(fragments, interesting);
                case "viral_contigs": return FilterArribaViralContigs(fragments, viral);
                case "top_expressed_viral_contigs":
                    return FilterArribaTopExpressedViralContigs(
                        fragments, parameters["top_viral_contigs"], viral, interesting, lengths.Select((_, i) => (ulong)parameters["viral_reads" + i]).ToArray(), assembly);
                case "low_coverage_viral_contigs": return FilterArribaLowCoverageViralContigs(fragments, coverage!, viral, 0.05f, 100);
                case "read_through": return FilterReadThrough(fragments);
                case "inconsistently_clipped": return FilterArribaInconsistentlyClipped(fragments);
                case "homopolymer": return FilterArribaHomopolymer(fragments, exonIndex!);
                case "small_insert_size": return FilterArribaSmallInsertSize(fragments);
                case "long_gap": return FilterArribaLongGap(fragments);
                case "same_gene": return FilterArribaSameGene(fragments);
                case "hairpin": return FilterArribaHairpin(fragments);
                case "mismatches": return FilterArribaMismatches(fragments, assembly, interesting, ViralSet());
                case "low_entropy": return FilterLowEntropy(fragments);
                default: throw new InvalidOperationException(name);
            }
        }

        int RunEventStage(string name)
        {
            int gap = parameters["max_mate_gap"];
            int SplicedDistance(ArribaFusionEvent e) => splicedDistances[events.IndexOf(e)];
            var names = genes.Where(g => g.Name != "-").ToDictionary(g => g.Name!);
            switch (name)
            {
                case "mark_genomic_support": return MarkArribaGenomicSupport(events, ParseArribaGenomicBreakpoints(genomicSupport, contigs));
                case "merge_adjacent": return MergeAdjacentFusions(events);
                case "multimappers": return FilterArribaMultimappers(fragments, events, exonIndex!, assembly);
                case "evalue":
                    EstimateExpectedFusions(events, (ulong)parameters["mapped_reads"], SplicedDistance);
                    return 0;
                case "non_coding_neighbors": return FilterArribaNonCodingNeighbors(events);
                case "intragenic_exonic": return FilterArribaIntragenicBothExonic(events, SplicedDistance);
                case "min_support": return FilterArribaMinSupport(events);
                case "relative_support": return FilterArribaRelativeSupport(events);
                case "internal_tandem_duplication": return RecoverArribaInternalTandemDuplication(events, fragments, coverage!, exonIndex!);
                case "intronic": return FilterArribaBothIntronic(events, ViralSet());
                case "known_fusions": return RecoverArribaKnownFusions(events, knownFusions, contigs, names, coverage!, gap);
                case "in_vitro":
                    return FilterArribaInVitro(events, fragments, DefaultArribaHighExpressionQuantile, (c, p) => genes.Where(g => g.Contig == c && g.Start <= p && p <= g.End).ToArray(), coverage!);
                case "spliced": return RecoverArribaBothSpliced(events, fragments, exonIndex!, coverage!);
                case "select_best": return SelectMostSupportedBreakpoints(events);
                case "marginal_read_through": return FilterMarginalReadThrough(events, coverage!);
                case "many_spliced": return RecoverManySpliced(events);
                case "confidence":
                    AssignArribaConfidence(events, coverage!);
                    return 0;
                case "no_genomic_support": return FilterArribaNoGenomicSupport(events, ViralSet());
                case "blacklist": return FilterArribaBlacklistedRanges(events, blacklist, contigs, names, DefaultArribaEvalueCutoff, gap);
                case "short_anchor": return FilterArribaShortAnchor(events);
                case "end_to_end": return FilterArribaEndToEnd(events, g => intronicFractions[g.Id], ViralSet());
                case "no_coverage": return FilterArribaNoCoverage(events, coverage!, exonIndex!);
                case "homologs":
                    kmerIndex = new ArribaKmerIndex(events, assembly, gap + 2 * parameters["read_length"]);
                    return FilterArribaHomologs(events, g =>
                    {
                        string contig = assembly[g.Contig];
                        return contig.Substring(g.Start, Math.Min((int)g.Length + 40, contig.Length - g.Start));
                    });
                case "mismappers": return FilterArribaMismappers(events, kmerIndex!, assembly, exonIndex!, gap);
                case "genomic_support": return RecoverArribaGenomicSupport(events);
                case "isoforms": return RecoverIsoforms(events);
                default: throw new InvalidOperationException(name);
            }
        }

        HashSet<int> ViralSet() => Enumerable.Range(0, viral.Count).Where(i => viral[i]).ToHashSet();
    }

    private static string[] StateOf(ArribaFusionEvent e) => string.Create(CultureInfo.InvariantCulture,
        $"{(int)e.Filter} {e.SplitReads1} {e.SplitReads2} {e.DiscordantMates} {e.EValue:R} {(int)e.Confidence} {e.ClosestGenomicBreakpoint1} {e.ClosestGenomicBreakpoint2}").Split(' ');

    private static ArribaFragment ParseFragment(string[] t, List<ArribaGene> genes, Func<string, string> editRead)
    {
        var alignments = new List<ArribaAlignment>();
        for (int i = I(t[4]), p = 5; i > 0; i--)
        {
            int numberOfGenes = I(t[p + 7]);
            alignments.Add(new ArribaAlignment
            {
                Contig = I(t[p]), Start = I(t[p + 1]), End = I(t[p + 2]), ForwardStrand = t[p + 3] == "1", Cigar = ArribaAlignment.ParseCigar(t[p + 4]),
                Sequence = t[p + 5] == "*" ? "" : editRead(t[p + 5]),
                IsExonic = t[p + 6] == "1",
                Genes = Enumerable.Range(p + 8, numberOfGenes).Select(k => genes[I(t[k])]).ToArray()
            });
            p += 8 + numberOfGenes;
        }

        return new ArribaFragment { Name = t[1], IsMultimapper = t[2] == "1", IsDuplicate = t[3] == "1", Alignments = alignments };
    }

    private static ArribaFusionEvent ParseEvent(string[] t, List<ArribaGene> genes)
    {
        static BreakpointDirection Direction(string s) => s == "1" ? BreakpointDirection.Upstream : BreakpointDirection.Downstream;
        return new ArribaFusionEvent
        {
            Gene1 = genes[I(t[2])], Gene2 = genes[I(t[3])], Contig1 = I(t[4]), Contig2 = I(t[5]), Breakpoint1 = I(t[6]), Breakpoint2 = I(t[7]), Direction1 = Direction(t[8]), Direction2 = Direction(t[9]),
            SplitReads1 = I(t[10]), SplitReads2 = I(t[11]), DiscordantMates = I(t[12]), Spliced1 = t[13] == "1", Spliced2 = t[14] == "1", Exonic1 = t[15] == "1", Exonic2 = t[16] == "1",
            AnchorStart1 = I(t[17]), AnchorStart2 = I(t[18]), Filter = (ArribaFilter)I(t[19]), TranscriptStartsInGene1 = t[20] == "1", TranscriptStartAmbiguous = t[21] == "1",
            PredictedStrand1Forward = t[22] == "1", PredictedStrand2Forward = t[23] == "1", PredictedStrandsAmbiguous = t[24] == "1"
        };
    }

    private static void FillLists(ArribaFusionEvent e, string[] t, List<ArribaFragment> fragments)
    {
        List<ArribaFragment>[] targets = { e.SplitReadList1, e.SplitReadList2, e.DiscordantMateList };
        int target = 0;
        foreach (string s in t.Skip(2))
        {
            if (s == "/")
            {
                target++;
            }
            else if (s.Length > 0)
            {
                targets[target].Add(fragments[I(s)]);
            }
        }
    }

    // filter_proximal_read_through on top of IsProximalReadThroughFragment (no list-level filter in the library)
    private static int FilterReadThrough(List<ArribaFragment> fragments)
    {
        int remaining = 0;
        foreach (ArribaFragment f in fragments.Where(f => f.Filter == ArribaFilter.None))
        {
            ArribaAlignment first = f.Alignments[f.IsSplitRead ? 1 : 0], other = f.Alignments[f.IsSplitRead ? 2 : 1];
            (ArribaAlignment forward, ArribaAlignment reverse) = first.ForwardStrand != f.IsSplitRead ? (first, other) : (other, first);
            if (IsProximalReadThroughFragment(f.IsSplitRead, forward.ForwardStrand == reverse.ForwardStrand, forward.Contig == reverse.Contig, forward.End, reverse.Start,
                    forward.Genes.Max(g => g.End), reverse.Genes.Min(g => g.Start)))
            {
                f.Filter = ArribaFilter.ReadThrough;
            }
            else
            {
                remaining++;
            }
        }

        return remaining;
    }

    // filter_low_entropy on top of IsLowEntropyFragment: split reads oriented like a tandem duplication are examined even if another filter (not: duplicates) discarded them
    private static int FilterLowEntropy(List<ArribaFragment> fragments)
    {
        foreach (ArribaFragment f in fragments)
        {
            bool duplicationLike = false;
            if (f.IsSplitRead)
            {
                ArribaAlignment split = f.Alignments[1], supplementary = f.Alignments[2];
                duplicationLike = split.ForwardStrand == supplementary.ForwardStrand && split.Contig == supplementary.Contig
                    && (split.ForwardStrand
                        ? split.Start < supplementary.End && split.Start + MaxItdLength >= supplementary.End
                        : split.End > supplementary.Start && split.End <= supplementary.Start + MaxItdLength);
            }

            if ((!duplicationLike || f.Filter == ArribaFilter.Duplicates) && f.Filter != ArribaFilter.None)
            {
                continue;
            }

            if (IsLowEntropyFragment(f.Alignments[0].ToAlignedRead(), f.Alignments[1].ToAlignedRead(), f.IsSplitRead ? f.Alignments[2].ToAlignedRead() : null))
            {
                f.Filter = ArribaFilter.LowEntropy;
            }
        }

        return fragments.Count(f => f.Filter == ArribaFilter.None);
    }

    // filter_marginal_read_through on top of IsMarginalReadThrough; read-through events between two intergenic regions stay but are not counted, as in Arriba
    private static int FilterMarginalReadThrough(List<ArribaFusionEvent> events, IArribaCoverage coverage)
    {
        static BreakpointDirection Opposite(BreakpointDirection d) => d == BreakpointDirection.Upstream ? BreakpointDirection.Downstream : BreakpointDirection.Upstream;
        int remaining = 0;
        foreach (ArribaFusionEvent f in events.Where(f => f.Filter == ArribaFilter.None))
        {
            if (f.IsReadThrough)
            {
                if (f.Gene1.IsDummy && f.Gene2.IsDummy)
                {
                    continue;
                }

                var geometry = new FusionBreakpointGeometry(
                    f.Contig1.ToString(CultureInfo.InvariantCulture), f.Breakpoint1, f.Direction1, f.Gene1.Start, f.Gene1.End, f.Gene1.ForwardStrand,
                    f.Contig2.ToString(CultureInfo.InvariantCulture), f.Breakpoint2, f.Direction2, f.Gene2.Start, f.Gene2.End, f.Gene2.ForwardStrand,
                    coverage.GetCoverage(f.Contig1, f.Breakpoint1, Opposite(f.Direction1)), coverage.GetCoverage(f.Contig2, f.Breakpoint2, Opposite(f.Direction2)), f.Gene1.IsDummy, f.Gene2.IsDummy);
                if (IsMarginalReadThrough(geometry, (int)f.SupportingReads))
                {
                    f.Filter = ArribaFilter.MarginalReadThrough;
                    continue;
                }
            }

            remaining++;
        }

        return remaining;
    }
}
