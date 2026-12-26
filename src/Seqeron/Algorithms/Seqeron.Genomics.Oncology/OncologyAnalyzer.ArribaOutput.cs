using System.Globalization;

namespace Seqeron.Genomics.Oncology;

/// <summary>The tables <c>fusions.tsv</c> and <c>fusions.discarded.tsv</c> of Arriba, ported from <c>suhrig/arriba</c> v2.5.1 (<c>source/output_fusions.cpp</c>, <c>source/annotate_tags.cpp</c>).</summary>
public static partial class OncologyAnalyzer
{
    #region Arriba: the output tables (ONCO-FUSION-001, review 2026-09 B23 WP19 / A2-8)

    /// <summary>The first line of Arriba's tables (without line break).</summary>
    public const string ArribaOutputHeader =
        "#gene1\tgene2\tstrand1(gene/fusion)\tstrand2(gene/fusion)\tbreakpoint1\tbreakpoint2\tsite1\tsite2\ttype\tsplit_reads1\tsplit_reads2\tdiscordant_mates\tcoverage1\tcoverage2\tconfidence\treading_frame\ttags\t"
        + "retained_protein_domains\tclosest_genomic_breakpoint1\tclosest_genomic_breakpoint2\tgene_id1\tgene_id2\ttranscript_id1\ttranscript_id2\tdirection1\tdirection2\tfilters\tfusion_transcript\tpeptide_sequence\t"
        + "read_identifiers";

    /// <summary>
    /// One line of Arriba's tables. Gene 1 is the 5' gene (when the transcript start is not known, the gene with the lower coordinate). The texts are those of the file: <c>.</c> stands for "none" or "not known",
    /// positions are 1-based. <see cref="ToString"/> returns the line.
    /// </summary>
    public sealed record ArribaOutputRow
    {
        /// <summary>The event that the line describes; its gene 1 is the one with the lower coordinate, not the 5' gene.</summary>
        public required ArribaFusionEvent Event { get; init; }

        /// <summary><c>gene1</c>: name of the 5' gene; for an intergenic breakpoint the closest genes on both sides with their distances, e.g. <c>TMPRSS2(1200),ERG(350)</c>.</summary>
        public required string Gene1 { get; init; }

        /// <summary><c>gene2</c>: the same for the 3' gene.</summary>
        public required string Gene2 { get; init; }

        /// <summary><c>strand1(gene/fusion)</c>: strand of the gene and strand that is transcribed, e.g. <c>+/-</c> for antisense transcription.</summary>
        public required string Strand1 { get; init; }

        /// <summary><c>strand2(gene/fusion)</c>.</summary>
        public required string Strand2 { get; init; }

        /// <summary><c>breakpoint1</c>: <c>contig:position</c>.</summary>
        public required string Breakpoint1 { get; init; }

        /// <summary><c>breakpoint2</c>.</summary>
        public required string Breakpoint2 { get; init; }

        /// <summary><c>site1</c>: <c>CDS</c>, <c>5'UTR</c>, <c>3'UTR</c>, <c>UTR</c>, <c>exon</c>, <c>intron</c> or <c>intergenic</c>; with <c>/splice-site</c> behind it when the breakpoint is a splice site.</summary>
        public required string Site1 { get; init; }

        /// <summary><c>site2</c>.</summary>
        public required string Site2 { get; init; }

        /// <summary><c>type</c> (<see cref="GetArribaFusionType"/>).</summary>
        public required string Type { get; init; }

        /// <summary><c>split_reads1</c>: split reads with the longer segment in gene 1.</summary>
        public int SplitReads1 { get; init; }

        /// <summary><c>split_reads2</c>.</summary>
        public int SplitReads2 { get; init; }

        /// <summary><c>discordant_mates</c>.</summary>
        public int DiscordantMates { get; init; }

        /// <summary><c>coverage1</c>: reads next to the breakpoint, on the side that the fusion keeps; <c>null</c>: not known (<c>.</c>).</summary>
        public int? Coverage1 { get; init; }

        /// <summary><c>coverage2</c>.</summary>
        public int? Coverage2 { get; init; }

        /// <summary><c>confidence</c>.</summary>
        public ArribaConfidence Confidence { get; init; }

        /// <summary><c>reading_frame</c>: <c>in-frame</c>, <c>out-of-frame</c>, <c>stop-codon</c> or <c>.</c>.</summary>
        public required string ReadingFrame { get; init; }

        /// <summary><c>tags</c>: labels of the entries of <see cref="ArribaOptions.Tags"/> that match, separated by commas.</summary>
        public required string Tags { get; init; }

        /// <summary><c>retained_protein_domains</c>: domains of gene 1, a pipe, domains of gene 2.</summary>
        public required string RetainedProteinDomains { get; init; }

        /// <summary><c>closest_genomic_breakpoint1</c>: breakpoint of the matching structural variant and its distance, <c>contig:position(distance)</c>.</summary>
        public required string ClosestGenomicBreakpoint1 { get; init; }

        /// <summary><c>closest_genomic_breakpoint2</c>.</summary>
        public required string ClosestGenomicBreakpoint2 { get; init; }

        /// <summary><c>gene_id1</c>.</summary>
        public required string GeneId1 { get; init; }

        /// <summary><c>gene_id2</c>.</summary>
        public required string GeneId2 { get; init; }

        /// <summary><c>transcript_id1</c>: the isoform that fits the reads best.</summary>
        public required string TranscriptId1 { get; init; }

        /// <summary><c>transcript_id2</c>.</summary>
        public required string TranscriptId2 { get; init; }

        /// <summary><c>direction1</c>: where the other gene is joined, seen from the breakpoint.</summary>
        public BreakpointDirection Direction1 { get; init; }

        /// <summary><c>direction2</c>.</summary>
        public BreakpointDirection Direction2 { get; init; }

        /// <summary><c>filters</c>: the filter that discarded the event, and the filters that discarded reads of it with their number, e.g. <c>duplicates(3),relative_support</c>.</summary>
        public required string Filters { get; init; }

        /// <summary>
        /// <c>fusion_transcript</c>, assembled from the reads: <c>|</c> junction (two of them around non-template bases), lower case = differs from the reference, <c>[..]</c> insertion, <c>-</c> deletion, <c>?</c> ambiguous
        /// base, <c>___</c> intron, <c>...</c> not covered; with <see cref="ArribaOptions.FillSequenceGaps"/> also <c>(..)</c> filled in from the reference, <c>^</c> and <c>$</c> start and end of the transcript.
        /// </summary>
        public required string FusionTranscript { get; init; }

        /// <summary><c>peptide_sequence</c>: translation of the transcript, lower case = not the wild-type protein in its frame.</summary>
        public required string PeptideSequence { get; init; }

        /// <summary><c>read_identifiers</c>: names of the supporting reads, discarded ones included, separated by commas.</summary>
        public required string ReadIdentifiers { get; init; }

        /// <summary>The line of the file, without line break.</summary>
        public override string ToString()
        {
            static string Number(int? value) => value?.ToString(CultureInfo.InvariantCulture) ?? ".";
            static string Word(Enum value) => value.ToString().ToLowerInvariant();
            return string.Join('\t', Gene1, Gene2, Strand1, Strand2, Breakpoint1, Breakpoint2, Site1, Site2, Type, Number(SplitReads1), Number(SplitReads2), Number(DiscordantMates), Number(Coverage1), Number(Coverage2),
                Word(Confidence), ReadingFrame, Tags, RetainedProteinDomains, ClosestGenomicBreakpoint1, ClosestGenomicBreakpoint2, GeneId1, GeneId2, TranscriptId1, TranscriptId2, Word(Direction1), Word(Direction2), Filters,
                FusionTranscript, PeptideSequence, ReadIdentifiers);
        }
    }

    /// <summary>
    /// The rows of <c>fusions.tsv</c> in their order: by confidence, number of supporting reads and e-value, the events between two genes together at the place of the best one. For <c>fusions.discarded.tsv</c>
    /// (<paramref name="discarded"/>) the discarded events in the order of <see cref="ArribaRun.Discarded"/>; without <see cref="ArribaOptions.PrintExtraInfoForDiscardedFusions"/> these have no transcript, peptide, reading
    /// frame, transcript ids and read names.
    /// </summary>
    /// <param name="run">A finished run; tags, domains and the options <c>-X</c> and <c>-I</c> are those of <see cref="ArribaRun.Options"/>.</param>
    /// <param name="discarded">The discarded events instead of the remaining ones.</param>
    /// <exception cref="ArgumentException">
    /// A gene does not come from <see cref="BuildArribaGeneAnnotation"/>, no line of <see cref="ArribaOptions.ProteinDomains"/> belongs to a gene, or the bases of a read end before its CIGAR string does: a primary alignment is hard-clipped (Arriba ends with an exception).
    /// </exception>
    public static IReadOnlyList<ArribaOutputRow> GetArribaOutputRows(ArribaRun run, bool discarded = false)
    {
        ArgumentNullException.ThrowIfNull(run);
        var writer = new ArribaRowBuilder(run);
        IEnumerable<ArribaFusionEvent> events = discarded ? run.Discarded : SortArribaOutput(run.Remaining);
        return events.Select(f => writer.Build(f, !discarded || run.Options.PrintExtraInfoForDiscardedFusions)).ToArray();
    }

    /// <summary>Writes <c>fusions.tsv</c> or <c>fusions.discarded.tsv</c>: <see cref="ArribaOutputHeader"/> and <see cref="GetArribaOutputRows"/>, every line with <c>\n</c> at its end.</summary>
    /// <param name="writer">Receives the text.</param>
    /// <param name="run">A finished run.</param>
    /// <param name="discarded">The discarded events instead of the remaining ones.</param>
    public static void WriteArribaOutput(TextWriter writer, ArribaRun run, bool discarded = false)
    {
        ArgumentNullException.ThrowIfNull(writer);
        IReadOnlyList<ArribaOutputRow> rows = GetArribaOutputRows(run, discarded);
        writer.Write(ArribaOutputHeader + "\n");
        foreach (ArribaOutputRow row in rows)
        {
            writer.Write(row + "\n");
        }
    }

    // `sort_fusions_by_rank_of_best_t`. Events that differ in the directions only are equal for Arriba; here they stay in the order of `fusions_t`, as with its std::sort for up to 16 events.
    private static IEnumerable<ArribaFusionEvent> SortArribaOutput(IReadOnlyList<ArribaFusionEvent> events)
    {
        Comparer<ArribaFusionEvent> bySupport = Comparer<ArribaFusionEvent>.Create(CompareArribaSupport);
        Dictionary<(int, int), ArribaFusionEvent> best = events.GroupBy(f => (f.Gene1.Id, f.Gene2.Id)).ToDictionary(g => g.Key, g => g.Min(bySupport)!);
        return events.OrderBy(f => best[(f.Gene1.Id, f.Gene2.Id)], bySupport).ThenBy(f => f, bySupport);
    }

    /// <summary><c>sort_fusions_by_support</c>.</summary>
    private static int CompareArribaSupport(ArribaFusionEvent? x, ArribaFusionEvent? y)
    {
        (ArribaFusionEvent a, ArribaFusionEvent b) = (x!, y!);
        int order = b.Confidence.CompareTo(a.Confidence);
        order = order != 0 ? order : b.SupportingReads.CompareTo(a.SupportingReads);
        order = order != 0 ? order : a.EValue.CompareTo(b.EValue);
        return order != 0 ? order : (a.Gene1.Id, a.Gene2.Id, a.Breakpoint1, a.Breakpoint2).CompareTo((b.Gene1.Id, b.Gene2.Id, b.Breakpoint1, b.Breakpoint2));
    }

    /// <summary>
    /// <c>get_fusion_type</c>: the rearrangement that the breakpoints suggest (<c>translocation</c>, <c>deletion</c>, <c>inversion</c>, <c>duplication</c>), with <c>/read-through</c>, <c>/ITD</c>, <c>/non-canonical_splicing</c>,
    /// and with <c>/5'-5'</c> or <c>/3'-3'</c> when the genes are joined head to head or tail to tail.
    /// </summary>
    /// <remarks>
    /// An inversion that joins the 5' ends of two genes on the forward strand is called <c>inversion/3'-3'</c>, as in the original: its condition for <c>5'-5'</c> names "upstream and reverse strand" twice, apparently
    /// instead of "downstream and forward strand" the second time.
    /// </remarks>
    /// <param name="fusion">The event.</param>
    /// <param name="maxItdLength"><see cref="ArribaOptions.MaxItdLength"/>.</param>
    public static string GetArribaFusionType(ArribaFusionEvent fusion, int maxItdLength = DefaultArribaMaxItdLength)
    {
        ArgumentNullException.ThrowIfNull(fusion);
        ArribaGene gene1 = fusion.Gene1, gene2 = fusion.Gene2;
        bool upstream1 = fusion.Direction1 == BreakpointDirection.Upstream, upstream2 = fusion.Direction2 == BreakpointDirection.Upstream;
        bool isDummy = gene1.IsDummy || gene2.IsDummy, sameStrand = gene1.ForwardStrand == gene2.ForwardStrand;
        const string HeadToHead = "/5'-5'", TailToTail = "/3'-3'";
        string Joined(string type, bool isColinear, bool isHeadToHead)
        {
            string ends = isHeadToHead ? HeadToHead : TailToTail;
            return isDummy || isColinear ? type : type + ends;
        }

        if (fusion.Contig1 != fusion.Contig2)
        {
            return Joined("translocation", (upstream1 == upstream2) != sameStrand, upstream1 != gene1.ForwardStrand || upstream2 != gene2.ForwardStrand);
        }

        if (upstream1 == upstream2)
        {
            return Joined("inversion", !sameStrand, upstream1 && !gene1.ForwardStrand);
        }

        if (upstream2)
        {
            return Joined(fusion.IsReadThrough ? "deletion/read-through" : "deletion", sameStrand, gene1.ForwardStrand);
        }

        if (!isDummy && !sameStrand)
        {
            return Joined("duplication", false, !gene1.ForwardStrand);
        }

        if (ReferenceEquals(gene1, gene2) && fusion.Spliced1 && fusion.Spliced2)
        {
            return "duplication/non-canonical_splicing";
        }

        return fusion.IsInternalTandemDuplication(maxItdLength) ? "duplication/ITD" : "duplication";
    }

    /// <summary><c>is_in_frame</c> as text. It differs from <see cref="ClassifyFusionPeptide"/> for a peptide without junction, i.e. with a 3' part of less than two bases behind an incomplete codon.</summary>
    private static string ArribaReadingFrameText(string peptide)
    {
        if (peptide.Contains('|', StringComparison.Ordinal) || peptide == ".")
        {
            return ClassifyFusionPeptide(peptide) switch
            {
                FusionReadingFrame.InFrame => "in-frame",
                FusionReadingFrame.OutOfFrame => "out-of-frame",
                FusionReadingFrame.StopCodon => "stop-codon",
                _ => "."
            };
        }

        // The original searches a wild-type residue of the 5' gene behind the end of the string when there is none before (undefined, in practice found) and one of the 3' gene in the whole peptide.
        int stop = peptide.LastIndexOf('*');
        if (stop >= 0 && peptide.IndexOfAny(['m', 'M'], stop) < 0)
        {
            return "stop-codon";
        }

        return peptide.Any(char.IsAsciiLetterUpper) ? "in-frame" : "out-of-frame";
    }

    /// <summary>Makes the rows; holds what is the same for all of them.</summary>
    private sealed class ArribaRowBuilder
    {
        private readonly ArribaRun _run;
        private readonly Dictionary<(int Contig, int Position), List<(ArribaBlacklistItem FivePrime, ArribaBlacklistItem ThreePrime, string Tag)>> _tags = new();
        private readonly FusionProteinDomainAnnotation? _domains;

        public ArribaRowBuilder(ArribaRun run)
        {
            _run = run;
            if (run.Options.Tags is { } tags)
            {
                LoadTags(tags);
            }

            if (run.Options.ProteinDomains is { } domains)
            {
                // the genes that Arriba has loaded, without those that reach beyond the end of their contig
                _domains = LoadProteinDomains(domains, new FusionGeneAnnotation(run.Annotation.Genes.Where(g => g.Source is not null).Select(g => g.Source!).ToArray()));
                if (_domains.Domains.Count == 0)
                {
                    throw new ArgumentException("No protein domain belongs to a gene of the annotation.", nameof(run));
                }
            }
        }

        /// <summary><c>load_tags</c>.</summary>
        private void LoadTags(IEnumerable<string> lines)
        {
            Dictionary<string, int> contigs = _run.Reads.Contigs.Select((name, i) => (name, i)).ToDictionary(c => c.name, c => c.i, StringComparer.Ordinal);
            Dictionary<string, ArribaGene> genes = ArribaGenesByName(_run.Annotation);
            foreach (string[] columns in lines.Where(l => l.Length > 0 && l[0] != '#').Select(l => l.Split('\t')))
            {
                if (columns.Length < 3 || columns[2].Length == 0
                    || ParseArribaBlacklistItem(columns[0], contigs, genes, false) is not { } item5 || ParseArribaBlacklistItem(columns[1], contigs, genes, false) is not { } item3)
                {
                    continue;
                }

                var bins = new List<(int, int)>();
                ArribaGenomeBins(item5.Contig, item5.Start, item5.End, bins);
                ArribaGenomeBins(item3.Contig, item3.Start, item3.End, bins);
                foreach ((int, int) bin in bins.Distinct())
                {
                    if (!_tags.TryGetValue(bin, out var list))
                    {
                        _tags[bin] = list = new();
                    }

                    list.Add((item5, item3, ToArribaLabel(columns[2], ",")));
                }
            }
        }

        /// <summary><c>annotate_tags</c>: the first gene or range of a tag must match the 5' gene, the second one the 3' gene.</summary>
        private string TagsOf(ArribaFusionEvent f)
        {
            if (_tags.Count == 0)
            {
                return ".";
            }

            var bins = new List<(int, int)>();
            ArribaGenomeBins(f.Contig1, f.Breakpoint1, f.Breakpoint1, bins);
            ArribaGenomeBins(f.Contig2, f.Breakpoint2, f.Breakpoint2, bins);
            ArribaGenomeBins(f.Contig1, f.Gene1.Start, f.Gene1.End, bins);
            ArribaGenomeBins(f.Contig2, f.Gene2.Start, f.Gene2.End, bins);
            int gene5 = f.TranscriptStartsInGene1 ? 1 : 2;
            return Joined(bins.Distinct().SelectMany(b => _tags.GetValueOrDefault(b, []))
                .Where(t => MatchesArribaBlacklistItem(t.FivePrime, f, gene5, _run.MaxMateGap) && MatchesArribaBlacklistItem(t.ThreePrime, f, 3 - gene5, _run.MaxMateGap))
                .Select(t => t.Tag).Distinct().Order(StringComparer.Ordinal));
        }

        private static string Joined(IEnumerable<string> values) => string.Join(',', values) is { Length: > 0 } text ? text : ".";

        /// <summary>The columns of one of the two genes.</summary>
        private sealed record Partner(ArribaGene Gene, int Contig, int Breakpoint, BreakpointDirection Direction, int SplitReads, bool Forward, FusionTranscribedStrand Strand, int ClosestGenomicBreakpoint, bool IsSpliced);

        public ArribaOutputRow Build(ArribaFusionEvent f, bool withExtraInfo)
        {
            CheckGene(f.Gene1);
            CheckGene(f.Gene2);
            var gene1 = new Partner(f.Gene1, f.Contig1, f.Breakpoint1, f.Direction1, f.SplitReads1, f.PredictedStrand1Forward, f.TranscribedStrand1, f.ClosestGenomicBreakpoint1, f.Spliced1);
            var gene2 = new Partner(f.Gene2, f.Contig2, f.Breakpoint2, f.Direction2, f.SplitReads2, f.PredictedStrand2Forward, f.TranscribedStrand2, f.ClosestGenomicBreakpoint2, f.Spliced2);
            (Partner five, Partner three) = f.TranscriptStartsInGene1 ? (gene1, gene2) : (gene2, gene1);
            ArribaFragment[] reads = [.. f.SplitReadList1, .. f.SplitReadList2, .. f.DiscordantMateList];
            TranscriptColumns transcript = withExtraInfo ? AssembleTranscript(f, five, three) : new TranscriptColumns(".", ".", ".", null, null);
            return new ArribaOutputRow
            {
                Event = f, Gene1 = NameOf(five), Gene2 = NameOf(three), Strand1 = StrandOf(five), Strand2 = StrandOf(three),
                Breakpoint1 = PositionOf(five.Contig, five.Breakpoint), Breakpoint2 = PositionOf(three.Contig, three.Breakpoint), Site1 = SiteOf(five), Site2 = SiteOf(three),
                Type = GetArribaFusionType(f, _run.Options.MaxItdLength), SplitReads1 = five.SplitReads, SplitReads2 = three.SplitReads, DiscordantMates = f.DiscordantMates, Coverage1 = CoverageOf(five),
                Coverage2 = CoverageOf(three), Confidence = f.Confidence, ReadingFrame = transcript.ReadingFrame, Tags = TagsOf(f),
                RetainedProteinDomains = RetainedDomainsColumn(DomainsOf(five), DomainsOf(three)), ClosestGenomicBreakpoint1 = GenomicBreakpointOf(five), ClosestGenomicBreakpoint2 = GenomicBreakpointOf(three),
                GeneId1 = five.Gene.Source?.GeneId ?? ".", GeneId2 = three.Gene.Source?.GeneId ?? ".", TranscriptId1 = transcript.FivePrime?.TranscriptId ?? ".", TranscriptId2 = transcript.ThreePrime?.TranscriptId ?? ".",
                Direction1 = five.Direction, Direction2 = three.Direction, Filters = FiltersOf(f, reads), FusionTranscript = transcript.Sequence, PeptideSequence = transcript.Peptide,
                ReadIdentifiers = withExtraInfo ? Joined(reads.Select(r => r.Name.LastIndexOf(',') is >= 0 and var comma ? r.Name[..comma] : r.Name)) : "."
            };
        }

        private static void CheckGene(ArribaGene gene)
        {
            if (gene.Source is null && !gene.IsDummy)
            {
                throw new ArgumentException($"The gene {gene.Name ?? gene.Id.ToString(CultureInfo.InvariantCulture)} has no gene model; use an annotation from {nameof(BuildArribaGeneAnnotation)}.", nameof(gene));
            }
        }

        private string PositionOf(int contig, int position) => string.Create(CultureInfo.InvariantCulture, $"{_run.Reads.ContigNames[contig]}:{position + 1}");

        private string GenomicBreakpointOf(Partner p) => p.ClosestGenomicBreakpoint < 0
            ? "." : string.Create(CultureInfo.InvariantCulture, $"{PositionOf(p.Contig, p.ClosestGenomicBreakpoint)}({Math.Abs(p.Breakpoint - p.ClosestGenomicBreakpoint)})");

        // on the side that the fusion does not lose
        private int? CoverageOf(Partner p)
        {
            BreakpointDirection side = p.Direction == BreakpointDirection.Upstream ? BreakpointDirection.Downstream : BreakpointDirection.Upstream;
            int reads = _run.Reads.Coverage.GetCoverage(p.Contig, p.Breakpoint, side);
            return reads < 0 ? null : reads;
        }

        /// <summary><c>gene_to_name</c>: for an intergenic region the next genes on both sides with their distances from the breakpoint.</summary>
        private string NameOf(Partner p)
        {
            if (!p.Gene.IsDummy)
            {
                return p.Gene.Source!.GeneName;
            }

            IReadOnlyList<ArribaGene> genes = _run.Annotation.Genes;
            SortedList<int, List<int>> regions = _run.Annotation.GeneIndex.Regions(p.Contig);
            bool HasNoGene(int region) => regions.Values[region].Count == 0 || genes[regions.Values[region][0]].IsDummy;
            IEnumerable<ArribaGene> GenesOf(int region) => region < 0 || region >= regions.Count ? [] : regions.Values[region].Select(g => genes[g]).Where(g => !g.IsDummy);
            int after = ArribaRegionIndex.LowerBound(regions, p.Breakpoint), before = after - 1;
            while (before >= 0 && HasNoGene(before))
            {
                before--;
            }

            while (after < regions.Count && HasNoGene(after))
            {
                after++;
            }

            return Joined(GenesOf(before).Select(g => (g, p.Breakpoint - g.End)).Concat(GenesOf(after).Select(g => (g, g.Start - p.Breakpoint)))
                .Select(x => string.Create(CultureInfo.InvariantCulture, $"{x.g.Source!.GeneName}({x.Item2})")));
        }

        /// <summary><c>get_fusion_strand</c>.</summary>
        private static string StrandOf(Partner p)
        {
            static string Sign(bool isForward) => isForward ? "+" : "-";
            return (p.Gene.IsDummy ? "." : Sign(p.Gene.ForwardStrand)) + "/" + (p.Strand == FusionTranscribedStrand.Unknown ? "." : Sign(p.Forward));
        }

        /// <summary>
        /// <c>get_fusion_site</c>, without its test of <c>exonic</c>: a breakpoint is the first or the last base of an alignment, and <c>annotate_alignment</c> calls an alignment exonic when an exon of any gene
        /// contains one of the two (<see cref="ArribaAlignment.IsExonic"/>), so no exon contains the breakpoint of an event that is not exonic, which is "intron" in both cases.
        /// </summary>
        private static string SiteOf(Partner p)
        {
            if (p.Gene.IsDummy || p.Breakpoint < p.Gene.Start || p.Breakpoint > p.Gene.End)
            {
                return "intergenic";
            }

            string site = ClassifyArribaSite(p.Gene.Source!.Transcripts, p.Gene.Source, p.Breakpoint + 1L) switch
            {
                BreakpointSite.Cds => "CDS", BreakpointSite.FivePrimeUtr => "5'UTR", BreakpointSite.ThreePrimeUtr => "3'UTR", BreakpointSite.Utr => "UTR", BreakpointSite.Exon => "exon", _ => "intron"
            };
            return p.IsSpliced && site != "intron" ? site + "/splice-site" : site;
        }

        /// <summary><c>annotate_retained_protein_domains</c>.</summary>
        private IReadOnlyList<RetainedProteinDomain> DomainsOf(Partner p) => _domains is null || p.Gene.Source is null
            ? [] : GetRetainedProteinDomains(_domains, p.Gene.Source, new FusionGenomicBreakpoint(p.Gene.Source.Chromosome, p.Breakpoint + 1L, p.Direction), p.Strand);

        private static string FiltersOf(ArribaFusionEvent f, IEnumerable<ArribaFragment> reads)
        {
            var filters = new SortedDictionary<string, int>(StringComparer.Ordinal);
            if (f.Filter != ArribaFilter.None)
            {
                filters[GetArribaFilterName(f.Filter)] = 0;
            }

            foreach (IGrouping<ArribaFilter, ArribaFragment> discarded in reads.Where(r => r.Filter != ArribaFilter.None).GroupBy(r => r.Filter))
            {
                filters[GetArribaFilterName(discarded.Key)] = discarded.Count();
            }

            return Joined(filters.Select(x => x.Value == 0 ? x.Key : string.Create(CultureInfo.InvariantCulture, $"{x.Key}({x.Value})")));
        }

        private sealed record TranscriptColumns(string Sequence, string Peptide, string ReadingFrame, FusionTranscript? FivePrime, FusionTranscript? ThreePrime);

        /// <summary>The first pair of isoforms that is in frame, or the largest ones when none is.</summary>
        private TranscriptColumns AssembleTranscript(ArribaFusionEvent f, Partner five, Partner three)
        {
            (string sequence, List<int> positions) = AssembleArribaTranscript(f, _run.Assembly);
            IEnumerable<FusionTranscript?> Isoforms(Partner p, bool isFivePrimePart) =>
                SelectArribaTranscripts(sequence, positions, p.Gene, f.PredictedStrandsAmbiguous ? null : p.Forward, isFivePrimePart, _run.Annotation.ExonIndex).DefaultIfEmpty();

            FusionTranscript?[] isoforms3 = Isoforms(three, false).ToArray();
            IEnumerable<FusionTranscript?> isoforms5 = Isoforms(five, true).Take(isoforms3[0] is null ? 1 : int.MaxValue); // without a 3' isoform the original tries only one
            TranscriptColumns row = null!;
            foreach ((FusionTranscript? isoform5, FusionTranscript? isoform3) in isoforms5.SelectMany(_ => isoforms3, (a, b) => (a, b)))
            {
                (ArribaGene, FusionTranscript?, bool) part5 = (five.Gene, isoform5, five.Forward), part3 = (three.Gene, isoform3, three.Forward);
                (string filled, List<int> filledPositions) = _run.Options.FillSequenceGaps
                    ? FillArribaTranscriptGaps(sequence, positions, part5, part3, f.IsInternalTandemDuplication(_run.Options.MaxItdLength), _run.Assembly) : (sequence, positions);
                string peptide = TranslateArribaFusion(filled, filledPositions, part5, part3, _run.Assembly);
                string frame = ArribaReadingFrameText(peptide);
                row = new TranscriptColumns(filled, frame == "stop-codon" ? "." : peptide, frame, isoform5, isoform3);
                if (frame == "in-frame")
                {
                    break;
                }
            }

            return row;
        }
    }

    #endregion
}
