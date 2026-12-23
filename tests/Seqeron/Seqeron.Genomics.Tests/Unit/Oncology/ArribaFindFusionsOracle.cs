using System.Globalization;
using Seqeron.Genomics.IO;
using Seqeron.Genomics.Oncology;
using static Seqeron.Genomics.Oncology.OncologyAnalyzer;

namespace Seqeron.Genomics.Tests.Unit.Oncology;

/// <summary>
/// Replays the output of TestData/Oncology/harness17.cpp (Arriba v2.5.1 from the GTF file and the chimeric alignments to the events). Read are the GTF lines, the contigs, the fragments, the parameters and the
/// filters that the harness sets at random; everything else is made by the C# functions from what the C# functions before them left behind, and compared.
/// </summary>
internal static class ArribaFindFusionsOracle
{
    /// <summary>The comparison of one case.</summary>
    internal sealed class CaseResult
    {
        public required string Id { get; init; }

        /// <summary>Compared values by kind of line.</summary>
        public SortedDictionary<string, int> Comparisons { get; } = new(StringComparer.Ordinal);

        /// <summary>One line per difference.</summary>
        public List<string> Differences { get; } = new();

        /// <summary>What Arriba's output of this case contains.</summary>
        public HashSet<string> Effects { get; } = new(StringComparer.Ordinal);

        public void Compare(string kind, string expected, string actual)
        {
            string[] e = expected.Split(' '), a = actual.Split(' ');
            Comparisons[kind] = Comparisons.GetValueOrDefault(kind) + e.Length;
            if (expected != actual)
            {
                int at = Enumerable.Range(0, Math.Max(e.Length, a.Length)).First(i => i >= e.Length || i >= a.Length || e[i] != a[i]);
                Differences.Add($"case {Id}, {kind}, value {at}: expected {expected[..Math.Min(expected.Length, 200)]} | actual {actual[..Math.Min(actual.Length, 200)]}");
            }
        }
    }

    private static int I(string s) => int.Parse(s, CultureInfo.InvariantCulture);

    private static float F(string s) => float.Parse(s, CultureInfo.InvariantCulture);

    private static string Join(params object[] values) => string.Join(' ', values.Select(v => v is bool b ? b ? "1" : "0" : Convert.ToString(v, CultureInfo.InvariantCulture)));

    private static string Bits(IEnumerable<bool> values) => string.Concat(values.Select(v => v ? '1' : '0'));

    /// <param name="lines">Output of the harness.</param>
    public static IEnumerable<CaseResult> Replay(IEnumerable<string> lines)
    {
        var block = new List<string>();
        foreach (string line in lines.Where(l => !l.StartsWith('#')))
        {
            block.Add(line);
            if (line == "ENDCASE")
            {
                yield return ReplayCase(block);
                block.Clear();
            }
        }
    }

    private static CaseResult ReplayCase(List<string> lines)
    {
        var result = new CaseResult { Id = lines[0].Split(' ')[1] };
        ILookup<string, string> byKind = lines.ToLookup(l => l.Split(' ')[0], l => l.Contains(' ', StringComparison.Ordinal) ? l[(l.IndexOf(' ', StringComparison.Ordinal) + 1)..] : "");
        Dictionary<string, int> parameters = byKind["PAR"].Select(l => l.Split(' ')).ToDictionary(t => t[0], t => I(t[1]), StringComparer.Ordinal);

        // the annotation
        string[][] contigs = byKind["CONTIG"].Select(l => l.Split(' ')).ToArray();
        string[] assemblyContigs = contigs.Where(t => t[1] != "0").Select(t => t[0]).ToArray();
        Dictionary<int, string> assembly = assemblyContigs.Select((_, i) => i).ToDictionary(i => i, i => new string('A', I(contigs[i][1])));
        FusionGeneAnnotation genes = BuildFusionGeneAnnotation(GffParser.Parse(string.Join('\n', byKind["GTF"]), GffParser.GffFormat.GTF));
        ArribaGeneAnnotation annotation = BuildArribaGeneAnnotation(genes, assemblyContigs, assembly);

        // the alignments up to their annotation
        List<ArribaFragment> fragments = byKind["FRAG"].Select(l => ParseFragment(l.Split(' '))).ToList();
        int multimappers = MarkArribaMultimappers(fragments);
        result.Compare("MULTI", byKind["MULTI"].Single(), Join(multimappers, Bits(fragments.Select(f => f.IsMultimapper))));
        result.Compare("STRANDED", byKind["STRANDED"].Single(), Join((int)DetectArribaStrandedness(fragments, annotation)));
        AssignArribaStrands(fragments, (ArribaStrandedness)parameters["strandedness"]);
        ArribaGeneAnnotation known = annotation;
        annotation = AnnotateArribaFragments(fragments, annotation);
        CompareLines(result, "GENE", byKind, annotation.Genes.Select(g =>
            Join(g.Id, g.Contig, g.Start, g.End, g.ForwardStrand, g.IsProteinCoding, g.IsDummy, g.ExonicLength, string.IsNullOrEmpty(g.Name) ? "-" : g.Name)));
        CompareLines(result, "EXON", byKind, annotation.ExonIndex.Exons.Select(e => Join(e.Gene.Id, e.Start, e.End, e.HasPreviousExon, e.NextExonStart ?? -1, e.CodingRegionStart, e.CodingRegionEnd)));
        CompareLines(result, "ANN", byKind, fragments.Select((f, i) => Join(
            i, string.Join(' ', f.Alignments.Select(a => Join(a.IsExonic!, a.PredictedStrandForward is { } s ? s : "-", string.Join(',', a.Genes.Select(g => g.Id))))))));

        // the read-level filters
        var stages = byKind["FSTAGE"].Select(l => l.Split(' ')).ToDictionary(t => t[0], t => t, StringComparer.Ordinal);
        Filter("duplicates", () => FilterArribaDuplicates(fragments));
        string[] length = byKind["LENGTH"].Single().Split(' ');
        ArribaFragmentLength? estimate = EstimateArribaFragmentLength(Enumerable.Range(0, I(length[0])).Select(i => fragments[i % fragments.Count]).ToList(), annotation.ExonIndex);
        result.Compare("LENGTH", length[1], Join(estimate is not null));
        if (estimate is { } found)
        {
            result.Compare("LENGTH", Join(F(length[2]), F(length[3]), F(length[4])), Join(found.MateGapMean, found.MateGapStandardDeviation, found.ReadLengthMean));
            result.Effects.Add("fragment length");
        }

        Filter("read_through", () => FilterArribaReadThrough(fragments, parameters["min_read_through_distance"]));
        SetFilters(stages["random"], fragments);
        Filter("low_entropy", () => FilterArribaLowEntropy(fragments, maxItdLength: parameters["max_itd_length"]));

        // the events
        ArribaAlignment[] mate1 = fragments.Select(f => f.Alignments[0]).ToArray();
        IReadOnlyList<ArribaFusionEvent> events = FindArribaFusions(fragments, annotation.ExonIndex, parameters["max_mate_gap"], parameters["subsampling_threshold"]);
        result.Compare("SWAP", byKind["SWAP"].Single(), Bits(fragments.Select((f, i) => !ReferenceEquals(f.Alignments[0], mate1[i]))));
        result.Compare("FOUND", byKind["FOUND"].Single(), Join(events.Count(e => e.Filter == ArribaFilter.None)));
        CompareLines(result, "FUS", byKind, events.Select(e => Join(
            e.Gene1.Id, e.Gene2.Id, e.Contig1, e.Contig2, e.Breakpoint1, e.Breakpoint2, e.Direction1 == BreakpointDirection.Upstream, e.Direction2 == BreakpointDirection.Upstream, e.SplitReads1, e.SplitReads2, e.DiscordantMates, e.Spliced1, e.Spliced2,
            e.Exonic1, e.Exonic2, e.AnchorStart1, e.AnchorStart2, (int)e.Filter, e.TranscriptStartsInGene1, e.TranscriptStartAmbiguous, e.PredictedStrand1Forward, e.PredictedStrand2Forward,
            e.PredictedStrandsAmbiguous)));
        Dictionary<ArribaFragment, int> index = fragments.Select((f, i) => (f, i)).ToDictionary(x => x.f, x => x.i);
        string Indices(List<ArribaFragment> list) => string.Concat(list.Select(f => " " + index[f].ToString(CultureInfo.InvariantCulture)));
        CompareLines(result, "LIST", byKind, events.Select(e => $"{Indices(e.SplitReadList1)} /{Indices(e.SplitReadList2)} /{Indices(e.DiscordantMateList)}".TrimStart()));

        // functions on events and genes
        var coverage = new ArribaCoverage(assembly.Values.Select(s => s.Length).ToArray());
        foreach (string[] t in byKind["COV"].Select(l => l.Split(' ')))
        {
            ushort[] windows = coverage.Coverage[I(t[0])];
            for (int w = 0; w < windows.Length; w++)
            {
                windows[w] = (ushort)(w % 3 * I(t[1]));
            }
        }

        int remaining = FilterArribaMarginalReadThrough(events, coverage);
        result.Compare("MARGINAL", byKind["MARGINAL"].Single(), Join(remaining, Bits(events.Select(e => e.Filter == ArribaFilter.MarginalReadThrough))));
        CompareLines(result, "SD", byKind, byKind["SD"].Select(l => l.Split(' ')).Select(t => Join(
            t[0], t[1], t[2], t[3], annotation.ExonIndex.GetSplicedDistance(I(t[0]), I(t[1]), I(t[2]), annotation.Genes[I(t[3])]))));
        result.Compare("IF", Join(byKind["IF"].Single().Split(' ').Select(s => (object)F(s)).ToArray()), Join(known.Genes.Select(g => (object)annotation.ExonIndex.GetIntronicFraction(g)).ToArray()));
        AddEffects(result, byKind);
        return result;

        void Filter(string stage, Func<int> run)
        {
            ArribaFilter[] before = fragments.Select(f => f.Filter).ToArray();
            int left = run();
            result.Compare("FSTAGE", string.Join(' ', stages[stage]), string.Join(' ', new[] { stage, Join(left) }.Concat(
                fragments.Select((f, i) => (f.Filter, i)).Where(x => x.Filter != before[x.i]).Select(x => $"{x.i}:{(int)x.Filter}"))));
        }
    }

    private static void SetFilters(string[] stage, List<ArribaFragment> fragments)
    {
        foreach (string[] t in stage.Skip(2).Select(s => s.Split(':')))
        {
            fragments[I(t[0])].Filter = (ArribaFilter)I(t[1]);
        }
    }

    private static void CompareLines(CaseResult result, string kind, ILookup<string, string> expected, IEnumerable<string> actual)
    {
        string[] e = expected[kind].ToArray(), a = actual.ToArray();
        if (e.Length != a.Length)
        {
            result.Differences.Add($"case {result.Id}, {kind}: expected {e.Length} lines, actual {a.Length}");
        }

        for (int i = 0; i < Math.Min(e.Length, a.Length); i++)
        {
            result.Compare(kind, e[i], a[i]);
        }
    }

    private static ArribaFragment ParseFragment(string[] t)
    {
        var alignments = new List<ArribaAlignment>();
        for (int i = 0, p = 4; i < I(t[3]); i++, p += 7)
        {
            alignments.Add(new ArribaAlignment
            {
                Contig = I(t[p]), Start = I(t[p + 1]), End = I(t[p + 2]), ForwardStrand = t[p + 3] == "1", IsFirstInPair = t[p + 4] == "1", Cigar = ArribaAlignment.ParseCigar(t[p + 5]),
                Sequence = t[p + 6] == "*" ? "" : t[p + 6]
            });
        }

        return new ArribaFragment { Name = t[0], IsSingleEnd = t[1] == "1", IsDuplicate = t[2] == "1", Alignments = alignments };
    }

    // What the case covers, read from Arriba's output only.
    private static void AddEffects(CaseResult result, ILookup<string, string> expected)
    {
        HashSet<string> effects = result.Effects;
        effects.Add("strandedness " + expected["STRANDED"].Single());
        effects.UnionWith(expected["GENE"].Select(l => l.Split(' ')).Where(t => t[6] == "1").Select(_ => "dummy gene"));
        effects.UnionWith(expected["ANN"].SelectMany(l => l.Split(' ')).Where(t => t.Contains(',', StringComparison.Ordinal)).Select(_ => "alignment with several genes"));
        effects.UnionWith(expected["FRAG"].Select(l => l.Split(' ')).Select(t => t[1] == "1" ? "single-end" : t[3] == "3" ? "split read" : "discordant mates"));
        effects.UnionWith(expected["FSTAGE"].Select(l => l.Split(' ')).Where(t => t[0] != "random" && t.Length > 2).Select(t => "read filter " + t[0]));
        foreach (string[] t in expected["FUS"].Select(l => l.Split(' ')))
        {
            effects.Add("event filter " + (ArribaFilter)I(t[17]));
            effects.Add(t[19] == "1" ? "transcript start ambiguous" : t[18] == "1" ? "transcript starts in gene 1" : "transcript starts in gene 2");
            effects.Add($"strands {(t[22] == "1" ? "ambiguous" : t[20] + t[21])}");
            effects.Add($"directions {t[6]}{t[7]}");
            if (t[11] == "1" || t[12] == "1")
            {
                effects.Add("spliced");
            }

            if (t[2] == "3" || t[3] == "3")
            {
                effects.Add("viral contig");
            }
        }

        if (expected["SWAP"].Single().Contains('1', StringComparison.Ordinal))
        {
            effects.Add("mates swapped");
        }

        if (expected["MARGINAL"].Single().Split(' ').Last().Contains('1', StringComparison.Ordinal))
        {
            effects.Add("marginal read-through");
        }
    }
}
