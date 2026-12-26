using System.Globalization;

namespace Seqeron.Genomics.Oncology;

/// <summary>
/// Arriba blacklist / known-fusion machinery ported from <c>suhrig/arriba</c> v2.5.1: <c>parse_range</c>, <c>parse_blacklist_item</c>, <c>matches_blacklist_item</c>,
/// <c>get_genome_bins_from_range</c>, <c>filter_blacklisted_ranges</c> (<c>filter_blacklisted_ranges.cpp</c>) and <c>recover_known_fusions.cpp</c> (whose list has the
/// format of the blacklist). The files are read as lines of text: the known fusions of Arriba come with the library (<c>GetBundledArribaKnownFusionLines</c>), the blacklist (<c>database/blacklist_*.tsv.gz</c>, 47-159 MB) comes from the caller.
/// </summary>
public static partial class OncologyAnalyzer
{
    #region Arriba blacklist and known fusions (ONCO-FUSION-001, review 2026-09 B23 WP10 / A1-35)

    /// <summary>Arriba <c>blacklist_item_type_t</c>.</summary>
    public enum ArribaBlacklistItemType
    {
        Range, Position, Gene, Any, SplitReadDonor, SplitReadAcceptor, SplitReadAny, DiscordantMates, ReadThrough, LowSupport, FilterSpliced, NotBothSpliced
    }

    /// <summary>One side of a blacklist / known-fusion line (<c>blacklist_item_t</c>); coordinates are 0-based like Arriba's.</summary>
    public sealed class ArribaBlacklistItem
    {
        /// <summary>Item type.</summary>
        public ArribaBlacklistItemType Type { get; set; }

        /// <summary>A strand prefix (+ or -) was given.</summary>
        public bool StrandDefined { get; set; }

        /// <summary>The prefix was <c>+</c> (valid when <see cref="StrandDefined"/>).</summary>
        public bool ForwardStrand { get; set; }

        /// <summary>Contig id.</summary>
        public int Contig { get; set; }

        /// <summary>Start (0-based).</summary>
        public int Start { get; set; }

        /// <summary>End (0-based).</summary>
        public int End { get; set; }

        /// <summary>The gene of a <see cref="ArribaBlacklistItemType.Gene"/> item.</summary>
        public ArribaGene? Gene { get; set; }
    }

    // `str_to_int` (common.hpp): strtol base 10 that must consume the whole text, no leading blank, no overflow (long = 64 bit), then truncated to int.
    private static bool ArribaStrToInt(string s, out int value)
    {
        value = 0;
        if (s.Length == 0 || s[0] == ' ')
        {
            return false;
        }

        int i = 0;
        while (i < s.Length && (s[i] is '\t' or '\n' or '\v' or '\f' or '\r'))
        {
            i++;
        }

        bool negative = false;
        if (i < s.Length && (s[i] == '+' || s[i] == '-'))
        {
            negative = s[i] == '-';
            i++;
        }

        int digitsStart = i;
        System.Numerics.BigInteger v = 0;
        while (i < s.Length && char.IsAsciiDigit(s[i]))
        {
            v = v * 10 + (s[i] - '0');
            i++;
        }

        if (i == digitsStart || i != s.Length)
        {
            return false;
        }

        if (negative)
        {
            v = -v;
        }

        if (v >= long.MaxValue || v <= long.MinValue)
        {
            return false;
        }

        value = unchecked((int)(long)v);
        return true;
    }

    private static string ArribaRemoveChr(string contig)
    {
        if (contig.StartsWith("chr", StringComparison.Ordinal))
        {
            contig = contig[3..];
        }

        return contig == "M" ? "MT" : contig;
    }

    // `parse_range`: [+-]contig:start[-end] (split at the last colon); `contigs` is the contig-name -> id map (std::map: ordered, ordinal).
    private static bool ArribaParseRange(string range, IReadOnlyDictionary<string, int> contigs, ArribaBlacklistItem item)
    {
        int separator = range.LastIndexOf(':');
        if (separator < 0 || separator == range.Length - 1)
        {
            return false;
        }

        string contigName = range[..separator];
        string startAndEnd = range[(separator + 1)..];
        if (contigName.Length == 0)
        {
            return false;
        }

        if (contigName[0] == '+' || contigName[0] == '-')
        {
            item.StrandDefined = true;
            item.ForwardStrand = contigName[0] == '+';
            contigName = contigName[1..];
        }
        else
        {
            item.StrandDefined = false;
        }

        contigName = ArribaRemoveChr(contigName);
        int contigId;
        if (contigName.Length >= 2 && contigName[^1] == '*')
        {
            // closest match: first contig name >= prefix in ordinal order must start with the prefix (Arriba dereferences end() otherwise: undefined behaviour, treated as not found)
            string prefix = contigName[..^1];
            string? best = null;
            foreach (string name in contigs.Keys)
            {
                if (string.CompareOrdinal(name, prefix) >= 0 && (best == null || string.CompareOrdinal(name, best) < 0))
                {
                    best = name;
                }
            }

            if (best == null || !best.StartsWith(prefix, StringComparison.Ordinal))
            {
                return false;
            }

            contigId = contigs[best];
        }
        else if (!contigs.TryGetValue(contigName, out contigId))
        {
            return false;
        }

        item.Contig = contigId;
        int dash = startAndEnd.IndexOf('-');
        if (dash >= 0)
        {
            string first = startAndEnd[..dash];
            string rest = startAndEnd[(dash + 1)..];
            if (rest.Length == 0)
            {
                return false; // second `>>` hits the end of the data
            }

            int secondDash = rest.IndexOf('-');
            if (secondDash >= 0)
            {
                rest = rest[..secondDash];
            }

            if (!ArribaStrToInt(first, out int start) || !ArribaStrToInt(rest, out int end))
            {
                return false;
            }

            item.Start = start - 1;
            item.End = end - 1;
        }
        else
        {
            if (!ArribaStrToInt(startAndEnd, out int start))
            {
                return false;
            }

            item.Start = start - 1;
            item.End = item.Start;
        }

        return true;
    }

    /// <summary>
    /// Arriba <c>parse_blacklist_item</c>: a keyword (only when <paramref name="allowKeyword"/>), a gene name, or a range / position
    /// <c>[+-]contig:start[-end]</c> (1-based; a trailing <c>*</c> on the contig selects the first contig with that prefix; <c>chr</c> is stripped, <c>M</c> becomes <c>MT</c>).
    /// Returns null when the text cannot be parsed (Arriba skips the line).
    /// </summary>
    public static ArribaBlacklistItem? ParseArribaBlacklistItem(
        string text, IReadOnlyDictionary<string, int> contigs, IReadOnlyDictionary<string, ArribaGene> genes, bool allowKeyword)
    {
        ArgumentNullException.ThrowIfNull(text);
        ArgumentNullException.ThrowIfNull(contigs);
        ArgumentNullException.ThrowIfNull(genes);
        if (text.Length == 0)
        {
            return null;
        }

        var item = new ArribaBlacklistItem();
        if (allowKeyword)
        {
            ArribaBlacklistItemType? keyword = text switch
            {
                "any" => ArribaBlacklistItemType.Any,
                "split_read_donor" => ArribaBlacklistItemType.SplitReadDonor,
                "split_read_acceptor" => ArribaBlacklistItemType.SplitReadAcceptor,
                "split_read_any" => ArribaBlacklistItemType.SplitReadAny,
                "discordant_mates" => ArribaBlacklistItemType.DiscordantMates,
                "read_through" => ArribaBlacklistItemType.ReadThrough,
                "low_support" => ArribaBlacklistItemType.LowSupport,
                "filter_spliced" => ArribaBlacklistItemType.FilterSpliced,
                "not_both_spliced" => ArribaBlacklistItemType.NotBothSpliced,
                _ => null
            };
            if (keyword != null)
            {
                item.Type = keyword.Value;
                return item;
            }
        }

        if (genes.TryGetValue(text, out ArribaGene? gene))
        {
            item.Type = ArribaBlacklistItemType.Gene;
            item.Gene = gene;
            item.Contig = gene.Contig;
            item.Start = gene.Start;
            item.End = gene.End;
            return item;
        }

        if (!ArribaParseRange(text, contigs, item))
        {
            return null;
        }

        item.Type = item.Start == item.End ? ArribaBlacklistItemType.Position : ArribaBlacklistItemType.Range;
        return item;
    }

    // `overlapping_fraction`: fraction of range1 that overlaps range2 (double expression narrowed to float).
    private static float ArribaOverlappingFraction(int start1, int end1, int start2, int end2)
    {
        if (start1 >= start2 && end1 <= end2)
        {
            return 1;
        }

        if (start1 < start2 && end1 > end2)
        {
            return (float)(1.0 * (end2 - start2) / (end1 - start1 + 1));
        }

        if (start1 >= start2 && start1 <= end2)
        {
            return (float)(1.0 * (end2 - start1) / (end1 - start1 + 1));
        }

        if (end1 >= start2 && end1 <= end2)
        {
            return (float)(1.0 * (end1 - start2) / (end1 - start1 + 1));
        }

        return 0;
    }

    /// <summary>
    /// Arriba <c>matches_blacklist_item</c>: does <paramref name="item"/> match breakpoint <paramref name="whichBreakpoint"/> (1 or 2) of the event?
    /// <paramref name="evalueCutoff"/> is used by <c>low_support</c> / <c>filter_spliced</c> only.
    /// </summary>
    /// <exception cref="ArgumentNullException"><paramref name="item"/> or <paramref name="fusion"/> is null.</exception>
    /// <exception cref="ArgumentOutOfRangeException"><paramref name="whichBreakpoint"/> is neither 1 nor 2, or the type of the item is no value of <see cref="ArribaBlacklistItemType"/>.</exception>
    public static bool MatchesArribaBlacklistItem(ArribaBlacklistItem item, ArribaFusionEvent fusion, int whichBreakpoint, int maxMateGap, float evalueCutoff = 0)
    {
        ArgumentNullException.ThrowIfNull(item);
        ArgumentNullException.ThrowIfNull(fusion);
        if (whichBreakpoint is not (1 or 2))
        {
            throw new ArgumentOutOfRangeException(nameof(whichBreakpoint), whichBreakpoint, "An event has the breakpoints 1 and 2.");
        }

        switch (item.Type)
        {
            case ArribaBlacklistItemType.Any:
                return true;
            case ArribaBlacklistItemType.SplitReadDonor:
                return (whichBreakpoint == 1 && fusion.DiscordantMates + fusion.SplitReads1 == 0)
                    || (whichBreakpoint == 2 && fusion.DiscordantMates + fusion.SplitReads2 == 0);
            case ArribaBlacklistItemType.SplitReadAcceptor:
                return (whichBreakpoint == 1 && fusion.DiscordantMates + fusion.SplitReads2 == 0)
                    || (whichBreakpoint == 2 && fusion.DiscordantMates + fusion.SplitReads1 == 0);
            case ArribaBlacklistItemType.SplitReadAny:
                return fusion.DiscordantMates == 0;
            case ArribaBlacklistItemType.DiscordantMates:
                return fusion.SplitReads1 + fusion.SplitReads2 == 0;
            case ArribaBlacklistItemType.ReadThrough:
                return fusion.IsReadThrough;
            case ArribaBlacklistItemType.LowSupport:
                return fusion.EValue > evalueCutoff;
            case ArribaBlacklistItemType.FilterSpliced:
                return fusion.EValue > evalueCutoff && fusion.Spliced1 && fusion.Spliced2;
            case ArribaBlacklistItemType.NotBothSpliced:
                return !fusion.Spliced1 || !fusion.Spliced2;
            case ArribaBlacklistItemType.Gene:
                return (whichBreakpoint == 1 && ReferenceEquals(fusion.Gene1, item.Gene))
                    || (whichBreakpoint == 2 && ReferenceEquals(fusion.Gene2, item.Gene));
            case ArribaBlacklistItemType.Position:
            case ArribaBlacklistItemType.Range:
            {
                int contig = whichBreakpoint == 1 ? fusion.Contig1 : fusion.Contig2;
                if (contig != item.Contig)
                {
                    return false;
                }

                if (item.StrandDefined && !fusion.PredictedStrandsAmbiguous)
                {
                    bool forward = whichBreakpoint == 1 ? fusion.PredictedStrand1Forward : fusion.PredictedStrand2Forward;
                    if (forward != item.ForwardStrand)
                    {
                        return false;
                    }
                }

                if (item.Type == ArribaBlacklistItemType.Range)
                {
                    ArribaGene gene = whichBreakpoint == 1 ? fusion.Gene1 : fusion.Gene2;
                    return ArribaOverlappingFraction(gene.Start, gene.End, item.Start, item.End) > 0.5;
                }

                int breakpoint = whichBreakpoint == 1 ? fusion.Breakpoint1 : fusion.Breakpoint2;
                if (breakpoint == item.Start)
                {
                    return true;
                }

                if (fusion.SplitReads1 + fusion.SplitReads2 == 0)
                {
                    BreakpointDirection direction = whichBreakpoint == 1 ? fusion.Direction1 : fusion.Direction2;
                    if ((direction == BreakpointDirection.Downstream && breakpoint <= item.Start && breakpoint >= item.Start - maxMateGap)
                        || (direction == BreakpointDirection.Upstream && breakpoint >= item.Start && breakpoint <= item.Start + maxMateGap))
                    {
                        return true;
                    }
                }

                return false;
            }
            default:
                throw new ArgumentOutOfRangeException(nameof(item), item.Type, "The item has an unknown type.");
        }
    }

    // `get_genome_bins_from_range`: bins of 100 kb (integer division truncates toward zero as in C++).
    private static void ArribaGenomeBins(int contig, int start, int end, List<(int Contig, int Position)> bins)
    {
        const int BucketSize = 100000;
        for (int position = start / BucketSize; position <= (end + BucketSize - 1) / BucketSize; ++position)
        {
            bins.Add((contig, position * BucketSize));
        }
    }

    // First two tab-separated columns of a data line (`tsv >> range1 >> range2`); a missing column stays empty.
    private static (string, string) ArribaTwoColumns(string line)
    {
        int t1 = line.IndexOf('\t');
        if (t1 < 0)
        {
            return (line, "");
        }

        string first = line[..t1];
        string rest = line[(t1 + 1)..];
        int t2 = rest.IndexOf('\t');
        return (first, t2 < 0 ? rest : rest[..t2]);
    }

    /// <summary>
    /// Arriba <c>filter_blacklisted_ranges</c> (<c>-b</c>): every line of <paramref name="blacklistLines"/> (tab-separated, <c>#</c> comments; first column a range /
    /// position / gene name, second column additionally a keyword) discards the events whose breakpoints match both items in either order. Only events that are not
    /// discarded, or that carry a closest genomic breakpoint (they can still be recovered by the genomic-support stage), are looked at. Returns the remaining events.
    /// </summary>
    public static int FilterArribaBlacklistedRanges(
        IReadOnlyList<ArribaFusionEvent> events, IEnumerable<string> blacklistLines, IReadOnlyDictionary<string, int> contigs,
        IReadOnlyDictionary<string, ArribaGene> genes, float evalueCutoff, int maxMateGap)
    {
        CheckArribaEvents(events);
        ArgumentNullException.ThrowIfNull(blacklistLines);
        ArgumentNullException.ThrowIfNull(contigs);
        ArgumentNullException.ThrowIfNull(genes);
        var byCoordinate = new Dictionary<(int, int), HashSet<ArribaFusionEvent>>();
        foreach (ArribaFusionEvent f in events)
        {
            if (f.Filter != ArribaFilter.None && f.ClosestGenomicBreakpoint1 < 0)
            {
                continue;
            }

            var bins = new List<(int, int)>();
            ArribaGenomeBins(f.Contig1, f.Breakpoint1, f.Breakpoint1, bins);
            ArribaGenomeBins(f.Contig2, f.Breakpoint2, f.Breakpoint2, bins);
            ArribaGenomeBins(f.Contig1, f.Gene1.Start, f.Gene1.End, bins);
            ArribaGenomeBins(f.Contig2, f.Gene2.Start, f.Gene2.End, bins);
            foreach (var bin in bins)
            {
                if (!byCoordinate.TryGetValue(bin, out var set))
                {
                    set = new HashSet<ArribaFusionEvent>();
                    byCoordinate[bin] = set;
                }

                set.Add(f);
            }
        }

        foreach (string? line in blacklistLines)
        {
            if (line is null)
            {
                throw new ArgumentException("A line is null.", nameof(blacklistLines));
            }

            if (line.Length == 0 || line[0] == '#')
            {
                continue;
            }

            (string range1, string range2) = ArribaTwoColumns(line);
            ArribaBlacklistItem? item1 = ParseArribaBlacklistItem(range1, contigs, genes, false);
            ArribaBlacklistItem? item2 = item1 == null ? null : ParseArribaBlacklistItem(range2, contigs, genes, true);
            if (item1 == null || item2 == null)
            {
                continue;
            }

            var bins = new List<(int, int)>();
            if (item1.Type is ArribaBlacklistItemType.Position or ArribaBlacklistItemType.Range or ArribaBlacklistItemType.Gene)
            {
                ArribaGenomeBins(item1.Contig, item1.Start - maxMateGap, item1.End + maxMateGap, bins);
            }

            if (item2.Type is ArribaBlacklistItemType.Position or ArribaBlacklistItemType.Range or ArribaBlacklistItemType.Gene)
            {
                ArribaGenomeBins(item2.Contig, item2.Start - maxMateGap, item2.End + maxMateGap, bins);
            }

            foreach (var bin in bins)
            {
                if (!byCoordinate.TryGetValue(bin, out var near))
                {
                    continue;
                }

                foreach (ArribaFusionEvent f in near.ToArray())
                {
                    if ((MatchesArribaBlacklistItem(item1, f, 1, maxMateGap, evalueCutoff) && MatchesArribaBlacklistItem(item2, f, 2, maxMateGap, evalueCutoff))
                        || (MatchesArribaBlacklistItem(item1, f, 2, maxMateGap, evalueCutoff) && MatchesArribaBlacklistItem(item2, f, 1, maxMateGap, evalueCutoff)))
                    {
                        f.Filter = ArribaFilter.Blacklist;
                        near.Remove(f);
                    }
                }
            }
        }

        return events.Count(f => f.Filter == ArribaFilter.None);
    }

    /// <summary>
    /// Arriba <c>recover_known_fusions</c> (<c>-k</c>): events discarded by min_support or relative_support (not intragenic ones) that match a line of the
    /// known-fusion list (same format as the blacklist; first column = 5' gene / range, second = 3') are recovered when both items are exact positions, or the event has
    /// at least two supporting reads, or both breakpoints are at splice-sites with total coverage below 200 and the breakpoints are more than 1 Mb apart or on
    /// different contigs. <paramref name="coverage"/> supplies the coverage (<see cref="IArribaCoverage"/>). Returns the number of remaining events.
    /// </summary>
    public static int RecoverArribaKnownFusions(
        IReadOnlyList<ArribaFusionEvent> events, IEnumerable<string> knownFusionLines, IReadOnlyDictionary<string, int> contigs,
        IReadOnlyDictionary<string, ArribaGene> genes, IArribaCoverage coverage, int maxMateGap)
    {
        CheckArribaEvents(events);
        ArgumentNullException.ThrowIfNull(knownFusionLines);
        ArgumentNullException.ThrowIfNull(contigs);
        ArgumentNullException.ThrowIfNull(genes);
        ArgumentNullException.ThrowIfNull(coverage);
        var byCoordinate = new Dictionary<(int, int), List<(ArribaBlacklistItem First, ArribaBlacklistItem Second)>>();
        foreach (string? line in knownFusionLines)
        {
            if (line is null)
            {
                throw new ArgumentException("A line is null.", nameof(knownFusionLines));
            }

            if (line.Length == 0 || line[0] == '#')
            {
                continue;
            }

            (string range1, string range2) = ArribaTwoColumns(line);
            ArribaBlacklistItem? item1 = ParseArribaBlacklistItem(range1, contigs, genes, false);
            ArribaBlacklistItem? item2 = item1 == null ? null : ParseArribaBlacklistItem(range2, contigs, genes, false);
            if (item1 == null || item2 == null)
            {
                continue;
            }

            var bins = new List<(int, int)>();
            ArribaGenomeBins(item1.Contig, item1.Start, item1.End, bins);
            ArribaGenomeBins(item2.Contig, item2.Start, item2.End, bins);
            foreach (var bin in bins)
            {
                if (!byCoordinate.TryGetValue(bin, out var list))
                {
                    list = new List<(ArribaBlacklistItem, ArribaBlacklistItem)>();
                    byCoordinate[bin] = list;
                }

                list.Add((item1, item2));
            }
        }

        foreach (ArribaFusionEvent f in events)
        {
            if (f.Filter == ArribaFilter.None || ReferenceEquals(f.Gene1, f.Gene2)
                || (f.Filter != ArribaFilter.RelativeSupport && f.Filter != ArribaFilter.MinSupport))
            {
                continue;
            }

            var bins = new List<(int, int)>();
            ArribaGenomeBins(f.Contig1, f.Breakpoint1, f.Breakpoint1, bins);
            ArribaGenomeBins(f.Contig2, f.Breakpoint2, f.Breakpoint2, bins);
            ArribaGenomeBins(f.Contig1, f.Gene1.Start, f.Gene1.End, bins);
            ArribaGenomeBins(f.Contig2, f.Gene2.Start, f.Gene2.End, bins);
            foreach (var bin in bins)
            {
                if (!byCoordinate.TryGetValue(bin, out var known))
                {
                    continue;
                }

                foreach (var (first, second) in known)
                {
                    int gene5 = f.TranscriptStartsInGene1 ? 1 : 2;
                    int gene3 = !f.TranscriptStartsInGene1 ? 1 : 2;
                    bool match = MatchesArribaBlacklistItem(first, f, gene5, maxMateGap) && MatchesArribaBlacklistItem(second, f, gene3, maxMateGap);
                    if (!match && MaySwapKnownFusion(f))
                    {
                        match = MatchesArribaBlacklistItem(first, f, gene3, maxMateGap) && MatchesArribaBlacklistItem(second, f, gene5, maxMateGap);
                    }

                    if (!match)
                    {
                        continue;
                    }

                    // `A && B || C || D && E && F` (the first two items are exact positions / at least two reads / both spliced with little coverage far apart)
                    if ((first.Type == ArribaBlacklistItemType.Position && second.Type == ArribaBlacklistItemType.Position)
                        || f.SupportingReads >= 2
                        || (f.BothBreakpointsSpliced
                            && coverage.GetCoverage(f.Contig1, f.Breakpoint1, f.Direction1 == BreakpointDirection.Upstream ? BreakpointDirection.Downstream : BreakpointDirection.Upstream)
                                + coverage.GetCoverage(f.Contig2, f.Breakpoint2, f.Direction2 == BreakpointDirection.Upstream ? BreakpointDirection.Downstream : BreakpointDirection.Upstream) < 200
                            && (f.Contig1 != f.Contig2 || Math.Abs(f.Breakpoint2 - f.Breakpoint1) > 1000000)))
                    {
                        f.Filter = ArribaFilter.None;
                    }
                }
            }
        }

        return events.Count(f => f.Filter == ArribaFilter.None);
    }

    /// <summary><c>recover_known_fusions</c> ignores the order of the genes when the start of the transcript is ambiguous, "unless the breakpoints are close to each other".</summary>
    private static bool MaySwapKnownFusion(ArribaFusionEvent f) =>
        f.TranscriptStartAmbiguous && !(f.Contig1 == f.Contig2 && Math.Abs(f.Breakpoint2 - f.Breakpoint1) < 1000000);

    #endregion
}
