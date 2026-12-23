namespace Seqeron.Genomics.Oncology;

/// <summary>
/// Arriba <c>in_vitro</c> (<c>filter_in_vitro.cpp</c>) and <c>spliced</c> (<c>recover_both_spliced.cpp</c>) stages, ported from <c>suhrig/arriba</c> v2.5.1.
/// Both rank genes by the number of chimeric reads (<c>find_top_expressed_genes</c>) and read the coverage track through <see cref="IArribaCoverage"/>.
/// </summary>
public static partial class OncologyAnalyzer
{
    #region Arriba in_vitro and spliced stages (ONCO-FUSION-001, review 2026-09 B23 WP10 / A1-35)

    /// <summary>
    /// <c>get_annotation_by_coordinate(contig, position, position, genes, gene_annotation_index)</c>: the genes overlapping the position, in the order of Arriba's
    /// gene annotation (sorted by contig, end, start; this is the order of the pointer-ordered <c>gene_set_t</c>, which decides ties between equally expressed genes).
    /// </summary>
    public delegate IReadOnlyList<ArribaGene> ArribaGenesAt(int contig, int position);

    /// <summary>Arriba default (<c>-q</c>, <c>options.high_expression_quantile</c> = 0.998 is passed literally by <c>main()</c> to <c>recover_both_spliced</c>).</summary>
    public const float DefaultArribaHighExpressionQuantile = 0.998f;

    // `find_top_expressed_genes`: chimeric reads per gene (genes of MATE1 and of MATE2 / SUPPLEMENTARY) and the read count at the quantile of the genes sorted by
    // (reads, id) (a strict total order, so `nth_element` and a full sort give the same element).
    private static Dictionary<ArribaGene, uint> FindTopExpressedGenes(IEnumerable<ArribaFragment> fragments, float highExpressionQuantile, out uint threshold)
    {
        var counts = new Dictionary<ArribaGene, uint>();
        foreach (ArribaFragment fragment in fragments)
        {
            foreach (ArribaGene g in fragment.Alignments[0].Genes)
            {
                counts[g] = counts.GetValueOrDefault(g) + 1;
            }

            foreach (ArribaGene g in fragment.Alignments[fragment.Alignments.Count == 2 ? 1 : 2].Genes)
            {
                counts[g] = counts.GetValueOrDefault(g) + 1;
            }
        }

        threshold = 0;
        if (counts.Count > 0)
        {
            var sorted = counts.Keys.ToList();
            sorted.Sort((x, y) => counts[x] != counts[y] ? counts[x].CompareTo(counts[y]) : x.Id.CompareTo(y.Id));
            uint quantile = (uint)(int)MathF.Floor(highExpressionQuantile * (float)sorted.Count);
            if (quantile >= sorted.Count)
            {
                quantile = (uint)sorted.Count - 1;
            }

            threshold = counts[sorted[(int)quantile]];
        }

        return counts;
    }

    private static int SplitListSize(ArribaFusionEvent f) =>
        Math.Max(f.SplitReadList1.Count + f.SplitReadList2.Count, f.SplitReadList1Count + f.SplitReadList2Count);

    /// <summary>
    /// Arriba <c>filter_in_vitro</c>: discards events with the signature of reverse-transcription artifacts (few split reads out of balance with discordant mates, both genes
    /// highly expressed, breakpoints inside exons, many exonic breakpoints between the gene pair). <paramref name="allFragments"/> = <c>chimeric_alignments</c> (expression proxy),
    /// <paramref name="genesAt"/> = lookup in the gene index, <paramref name="coverage"/> = coverage track. Events discarded by relative_support / min_support / homopolymer
    /// that are spliced are examined as well (so that the <c>spliced</c> stages cannot recover them). Returns the number of remaining events.
    /// </summary>
    public static int FilterArribaInVitro(
        IReadOnlyList<ArribaFusionEvent> events, IReadOnlyCollection<ArribaFragment> allFragments, float highExpressionQuantile, ArribaGenesAt genesAt, IArribaCoverage coverage)
    {
        ArgumentNullException.ThrowIfNull(events);
        ArgumentNullException.ThrowIfNull(allFragments);
        ArgumentNullException.ThrowIfNull(genesAt);
        ArgumentNullException.ThrowIfNull(coverage);
        const uint MinClippedLength = 3;
        const uint MaxExonicBreakpointsByGenePair = 8;

        var exonicBreakpoints = new Dictionary<(ArribaGene, ArribaGene), uint>();
        foreach (ArribaFusionEvent f in events)
        {
            if (!ReferenceEquals(f.Gene1, f.Gene2) && !f.Spliced1 && !f.Spliced2 && f.Exonic1 && f.Exonic2 && SplitListSize(f) > 0
                && f.Filter != ArribaFilter.MergeAdjacent && f.Filter != ArribaFilter.UninterestingContigs)
            {
                exonicBreakpoints[(f.Gene1, f.Gene2)] = exonicBreakpoints.GetValueOrDefault((f.Gene1, f.Gene2)) + 1;
                exonicBreakpoints[(f.Gene2, f.Gene1)] = exonicBreakpoints.GetValueOrDefault((f.Gene2, f.Gene1)) + 1;
            }
        }

        Dictionary<ArribaGene, uint> readCount = FindTopExpressedGenes(allFragments, highExpressionQuantile, out uint threshold);

        ArribaGene HigherExpressedGene(int contig, int breakpoint, ArribaGene highest)
        {
            uint highestExpression = readCount.GetValueOrDefault(highest);
            foreach (ArribaGene g in genesAt(contig, breakpoint))
            {
                uint expression = readCount.GetValueOrDefault(g);
                if (expression > highestExpression)
                {
                    highestExpression = expression;
                    highest = g;
                }
            }

            return highest;
        }

        foreach (ArribaFusionEvent f in events)
        {
            if (f.Filter != ArribaFilter.None
                && !((f.Spliced1 || f.Spliced2) && f.Filter is ArribaFilter.RelativeSupport or ArribaFilter.MinSupport or ArribaFilter.Homopolymer))
            {
                continue;
            }

            float potentialRtBreakpoints = 0;
            if (!f.Exonic1)
            {
                potentialRtBreakpoints += 0.5f;
            }
            else if (!f.Spliced1)
            {
                potentialRtBreakpoints += 1;
            }

            if (!f.Exonic2)
            {
                potentialRtBreakpoints += 0.5f;
            }
            else if (!f.Spliced2)
            {
                potentialRtBreakpoints += 1;
            }

            uint clipped1 = 0, clipped2 = 0;
            foreach (ArribaFragment mates in f.DiscordantMateList)
            {
                if (mates.Filter != ArribaFilter.None)
                {
                    continue;
                }

                foreach (ArribaAlignment mate in mates.Alignments)
                {
                    if (mate.ForwardStrand && mate.PostClipping >= MinClippedLength)
                    {
                        if (mate.Contig == f.Contig1 && mate.End == f.Breakpoint1)
                        {
                            clipped1++;
                        }
                        else if (mate.Contig == f.Contig2 && mate.End == f.Breakpoint2)
                        {
                            clipped2++;
                        }
                    }
                    else if (!mate.ForwardStrand && mate.PreClipping >= MinClippedLength)
                    {
                        if (mate.Contig == f.Contig1 && mate.Start == f.Breakpoint1)
                        {
                            clipped1++;
                        }
                        else if (mate.Contig == f.Contig2 && mate.Start == f.Breakpoint2)
                        {
                            clipped2++;
                        }
                    }
                }
            }

            uint totalSplitReads = unchecked(Math.Min(clipped1, clipped2) + (uint)f.SplitReads1 + (uint)f.SplitReads2);
            ArribaGene gene1 = HigherExpressedGene(f.Contig1, f.Breakpoint1, f.Gene1);
            ArribaGene gene2 = HigherExpressedGene(f.Contig2, f.Breakpoint2, f.Gene2);
            uint gene1Expression = readCount.GetValueOrDefault(gene1), gene2Expression = readCount.GetValueOrDefault(gene2);
            uint exonicPairs = Math.Max(
                exonicBreakpoints.GetValueOrDefault((gene1, gene2)),
                exonicBreakpoints.GetValueOrDefault((f.Gene1, f.Gene2)));
            int coverage1 = coverage.GetCoverage(f.Contig1, f.Breakpoint1, f.Direction1 == BreakpointDirection.Upstream ? BreakpointDirection.Downstream : BreakpointDirection.Upstream);
            int coverage2 = coverage.GetCoverage(f.Contig2, f.Breakpoint2, f.Direction2 == BreakpointDirection.Upstream ? BreakpointDirection.Downstream : BreakpointDirection.Upstream);
            uint supporting = f.SupportingReads;

            bool exception = supporting >= 10 && (int)supporting * 4 >= Math.Max(coverage1, coverage2)
                && coverage1 > (int)supporting && coverage2 > (int)supporting
                && (f.Spliced1 || f.Spliced2) && ((f.Spliced1 || !f.Exonic1) && (f.Spliced2 || !f.Exonic2));

            if (totalSplitReads <= 2 + 0.0001 * (gene1Expression + gene2Expression)
                && (totalSplitReads * 2 <= unchecked((uint)f.DiscordantMates) || totalSplitReads <= 2)
                && gene1Expression + gene2Expression > threshold
                && !exception
                && (potentialRtBreakpoints > 1
                    || (potentialRtBreakpoints > 0 && (gene1Expression > threshold || gene2Expression > threshold))
                    || gene1Expression > 2 * threshold || gene2Expression > 2 * threshold
                    || (gene1Expression > threshold && gene2Expression > threshold)
                    || exonicPairs > MaxExonicBreakpointsByGenePair
                    || supporting <= 1))
            {
                f.Filter = ArribaFilter.InVitro;
            }
        }

        return events.Count(f => f.Filter == ArribaFilter.None);
    }

    // `count_supporting_reads` of recover_both_spliced.cpp
    private static uint CountSupportingReads(
        ArribaFusionEvent f, Dictionary<ArribaGene, uint> readCount, ArribaExonIndex exonIndex, IArribaCoverage coverage, uint highExpressionThreshold, int maxExonSize, uint maxCoverage)
    {
        if (readCount.GetValueOrDefault(f.Gene1) > highExpressionThreshold || readCount.GetValueOrDefault(f.Gene2) > highExpressionThreshold)
        {
            return f.BothBreakpointsSpliced && f.DiscordantMates <= f.SplitReads1 + f.SplitReads2 ? 1u : 0u;
        }

        if (!f.BothBreakpointsSpliced)
        {
            // get_coverage returns -1 for contigs without coverage; Arriba stores it in an unsigned int (wraps), and the comparison is unsigned
            uint coverage1 = unchecked((uint)coverage.GetCoverage(f.Contig1, f.Breakpoint1, f.Direction1 == BreakpointDirection.Upstream ? BreakpointDirection.Downstream : BreakpointDirection.Upstream));
            uint coverage2 = unchecked((uint)coverage.GetCoverage(f.Contig2, f.Breakpoint2, f.Direction2 == BreakpointDirection.Upstream ? BreakpointDirection.Downstream : BreakpointDirection.Upstream));
            if (unchecked(coverage1 + coverage2) > unchecked(f.SupportingReads * maxCoverage))
            {
                return 0;
            }

            foreach (ArribaExon exon in exonIndex.GetExons(f.Contig1, f.Breakpoint1, f.Breakpoint1))
            {
                if (exon.End + 1 - exon.Start > maxExonSize)
                {
                    return 0;
                }
            }

            foreach (ArribaExon exon in exonIndex.GetExons(f.Contig2, f.Breakpoint2, f.Breakpoint2))
            {
                if (exon.End + 1 - exon.Start > maxExonSize)
                {
                    return 0;
                }
            }
        }

        uint multimappers = 0, uniqueMappers = 0;
        foreach (List<ArribaFragment> list in new[] { f.SplitReadList1, f.SplitReadList2, f.DiscordantMateList })
        {
            foreach (ArribaFragment fragment in list)
            {
                if (fragment.IsMultimapper)
                {
                    multimappers++;
                }
                else if (fragment.Filter == ArribaFilter.None)
                {
                    uniqueMappers++;
                }
            }
        }

        if (multimappers >= 0.5 * (f.SplitReadList1.Count + f.SplitReadList2.Count + f.DiscordantMateList.Count))
        {
            return 0;
        }

        return uniqueMappers == 0 ? 1u : uniqueMappers;
    }

    /// <summary>
    /// Arriba <c>recover_both_spliced</c> (filter name <c>spliced</c>): events discarded by relative_support, min_support or in_vitro with two spliced breakpoints
    /// (not intragenic, not read-through) are recovered when all events between the gene pair (and the reciprocal ones) have at least two supporting reads together,
    /// where the minimum number of supporting reads per recovered event rises until fewer than <paramref name="maxFusionsToRecover"/> events would be recovered.
    /// Arriba calls it with 200, 0.998, 1000, 1000. Returns the number of remaining events.
    /// </summary>
    public static int RecoverArribaBothSpliced(
        IReadOnlyList<ArribaFusionEvent> events, IReadOnlyCollection<ArribaFragment> allFragments, ArribaExonIndex exonIndex, IArribaCoverage coverage,
        int maxFusionsToRecover = 200, float highExpressionQuantile = 0.998f, int maxExonSize = 1000, uint maxCoverage = 1000)
    {
        ArgumentNullException.ThrowIfNull(events);
        ArgumentNullException.ThrowIfNull(allFragments);
        ArgumentNullException.ThrowIfNull(exonIndex);
        ArgumentNullException.ThrowIfNull(coverage);
        Dictionary<ArribaGene, uint> readCount = FindTopExpressedGenes(allFragments, highExpressionQuantile, out uint threshold);
        uint Count(ArribaFusionEvent e) => CountSupportingReads(e, readCount, exonIndex, coverage, threshold, maxExonSize, maxCoverage);

        var byGenePair = new Dictionary<(ArribaGene, ArribaGene, BreakpointDirection, BreakpointDirection), List<ArribaFusionEvent>>();
        foreach (ArribaFusionEvent f in events)
        {
            if (f.Filter != ArribaFilter.MergeAdjacent
                && (f.Filter is ArribaFilter.None or ArribaFilter.InVitro or ArribaFilter.Intronic or ArribaFilter.RelativeSupport or ArribaFilter.MinSupport
                    || (f.Filter == ArribaFilter.InconsistentlyClipped && f.BothBreakpointsSpliced))
                && Count(f) > 0)
            {
                var key = (f.Gene1, f.Gene2, f.Direction1, f.Direction2);
                if (!byGenePair.TryGetValue(key, out var list))
                {
                    byGenePair[key] = list = new List<ArribaFusionEvent>();
                }

                list.Add(f);
            }
        }

        static BreakpointDirection Opposite(BreakpointDirection d) => d == BreakpointDirection.Downstream ? BreakpointDirection.Upstream : BreakpointDirection.Downstream;

        int remaining = 0;
        var recoveredBySupport = new SortedDictionary<uint, uint>();
        uint minSupportingReads = 1;
        for (int mode = 0; mode <= 1; ++mode)
        {
            foreach (ArribaFusionEvent f in events)
            {
                if (f.Filter == ArribaFilter.None)
                {
                    if (mode == 1)
                    {
                        remaining++;
                    }

                    continue;
                }

                if (!f.BothBreakpointsSpliced || ReferenceEquals(f.Gene1, f.Gene2) || f.BreakpointOverlapsBothGenes || f.IsReadThrough)
                {
                    continue;
                }

                if (f.Filter != ArribaFilter.RelativeSupport && f.Filter != ArribaFilter.MinSupport && f.Filter != ArribaFilter.InVitro)
                {
                    continue;
                }

                uint sum = 0;
                if (byGenePair.TryGetValue((f.Gene1, f.Gene2, f.Direction1, f.Direction2), out var same))
                {
                    foreach (ArribaFusionEvent other in same)
                    {
                        sum += Count(other);
                    }
                }

                if (byGenePair.TryGetValue((f.Gene1, f.Gene2, Opposite(f.Direction1), Opposite(f.Direction2)), out var reciprocal))
                {
                    foreach (ArribaFusionEvent other in reciprocal)
                    {
                        if (!other.IsReadThrough
                            && (other.BothBreakpointsSpliced
                                || ((f.Direction1 == BreakpointDirection.Downstream) != (f.Breakpoint1 > other.Breakpoint1)
                                    && (f.Direction2 == BreakpointDirection.Downstream) != (f.Breakpoint2 > other.Breakpoint2))))
                        {
                            sum += Count(other);
                        }
                    }
                }

                if (sum >= 2)
                {
                    if (mode == 1)
                    {
                        uint addOne = f.Contig1 == f.Contig2 && Math.Abs(f.Breakpoint1 - f.Breakpoint2) < 1000000 ? 1u : 0u;
                        if (f.SupportingReads >= minSupportingReads + addOne)
                        {
                            f.Filter = ArribaFilter.None;
                            remaining++;
                        }
                    }
                    else
                    {
                        recoveredBySupport[f.SupportingReads] = recoveredBySupport.GetValueOrDefault(f.SupportingReads) + 1;
                    }
                }
            }

            if (mode == 0)
            {
                uint wouldBeRecovered = 0;
                foreach (var kv in recoveredBySupport.Reverse())
                {
                    wouldBeRecovered += kv.Value;
                    if (wouldBeRecovered >= (uint)maxFusionsToRecover)
                    {
                        minSupportingReads = kv.Key + 1;
                        break;
                    }
                }
            }
        }

        return remaining;
    }

    #endregion
}
