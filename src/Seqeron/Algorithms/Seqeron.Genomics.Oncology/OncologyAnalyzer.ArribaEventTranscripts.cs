using System.Globalization;

namespace Seqeron.Genomics.Oncology;

/// <content>
/// From an event of <c>RunArriba</c> to its isoforms, coding sequences, cDNA and protein domains. The order of the genes, the transcribed strands, the positions and the transcribed bases come from the event and its run.
/// </content>
public static partial class OncologyAnalyzer
{
    #region Arriba: isoforms and protein domains of an event (ONCO-FUSION-003, review 2026-09 B23 WP35 / A5-2)

    /// <summary>Arriba counts positions from 0, its output files and the gene models from 1.</summary>
    private static long ToOneBased(int position) => position + 1L;

    /// <summary>One of the two genes of an event.</summary>
    /// <param name="Gene">The gene or intergenic region.</param>
    /// <param name="Contig">Contig id.</param>
    /// <param name="Breakpoint">Breakpoint, 0-based.</param>
    /// <param name="Direction">Where the other gene is joined.</param>
    /// <param name="SplitReads">Split reads with their anchor in this gene.</param>
    /// <param name="Forward">Predicted strand, also when it is a guess.</param>
    /// <param name="Strand">Predicted strand; unknown when it is a guess.</param>
    /// <param name="ClosestGenomicBreakpoint">0-based position, -1: none.</param>
    /// <param name="IsSpliced">The breakpoint is a splice site.</param>
    private sealed record ArribaPartner(
        ArribaGene Gene, int Contig, int Breakpoint, BreakpointDirection Direction, int SplitReads, bool Forward, FusionTranscribedStrand Strand, int ClosestGenomicBreakpoint, bool IsSpliced)
    {
        /// <summary>The breakpoint in the convention of the gene models: 1-based.</summary>
        public FusionGenomicBreakpoint BreakpointOn(string contig) => new(contig, ToOneBased(Breakpoint), Direction);

        /// <summary>The gene model, the breakpoint and the strand for <c>ResolveFusionTranscripts</c>.</summary>
        /// <param name="contigNames">Contig names by id, for an intergenic region.</param>
        public FusionPartner ToFusionPartner(IReadOnlyList<string> contigNames) => new(Gene.Source, BreakpointOn(Gene.Source?.Chromosome ?? contigNames[Contig]), Strand);
    }

    /// <summary>The 5' and the 3' gene of an event; when the start of the transcript is not known, the gene with the lower coordinate and the other one.</summary>
    /// <exception cref="ArgumentException">A gene has no gene model.</exception>
    private static (ArribaPartner Five, ArribaPartner Three) ArribaPartnersOf(ArribaFusionEvent f)
    {
        foreach (ArribaGene gene in new[] { f.Gene1, f.Gene2 })
        {
            if (gene.Source is null && !gene.IsDummy)
            {
                throw new ArgumentException($"The gene {gene.Name ?? gene.Id.ToString(CultureInfo.InvariantCulture)} has no gene model; use an annotation from {nameof(BuildArribaGeneAnnotation)}.", nameof(f));
            }
        }

        var gene1 = new ArribaPartner(f.Gene1, f.Contig1, f.Breakpoint1, f.Direction1, f.SplitReads1, f.PredictedStrand1Forward, f.TranscribedStrand1, f.ClosestGenomicBreakpoint1, f.Spliced1);
        var gene2 = new ArribaPartner(f.Gene2, f.Contig2, f.Breakpoint2, f.Direction2, f.SplitReads2, f.PredictedStrand2Forward, f.TranscribedStrand2, f.ClosestGenomicBreakpoint2, f.Spliced2);
        return f.TranscriptStartsInGene1 ? (gene1, gene2) : (gene2, gene1);
    }

    /// <summary>The columns <c>fusion_transcript</c>, <c>peptide_sequence</c>, <c>reading_frame</c>, <c>transcript_id1</c> and <c>transcript_id2</c>.</summary>
    private sealed record ArribaTranscript(string Sequence, string Peptide, string ReadingFrame, FusionTranscript? FivePrime, FusionTranscript? ThreePrime);

    /// <summary>The first pair of isoforms that is in frame, or the largest ones when none is.</summary>
    private static ArribaTranscript DescribeArribaTranscript(ArribaFusionEvent f, ArribaPartner five, ArribaPartner three, (string Sequence, List<int> Positions, string AddedBases) assembled, ArribaRun run)
    {
        List<FusionTranscript> Isoforms(ArribaPartner p, bool isFivePrimePart) =>
            SelectArribaTranscripts(assembled.Sequence, assembled.Positions, p.Gene, f.PredictedStrandsAmbiguous ? null : p.Forward, isFivePrimePart, run.Annotation.ExonIndex);

        return SelectIsoformPair(Isoforms(five, true), Isoforms(three, false), (isoform5, isoform3) =>
        {
            (ArribaGene, FusionTranscript?, bool) part5 = (five.Gene, isoform5, five.Forward), part3 = (three.Gene, isoform3, three.Forward);
            (string sequence, List<int> positions) = run.Options.FillSequenceGaps
                ? FillArribaTranscriptGaps(assembled.Sequence, assembled.Positions, part5, part3, f.IsInternalTandemDuplication(run.Options.MaxItdLength), run.Assembly) : (assembled.Sequence, assembled.Positions);
            string peptide = TranslateArribaFusion(sequence, positions, part5, part3, run.Assembly);
            string frame = ArribaReadingFrameText(peptide);
            return new ArribaTranscript(sequence, frame == "stop-codon" ? "." : peptide, frame, isoform5, isoform3);
        }, row => row.ReadingFrame == "in-frame");
    }

    /// <summary>
    /// The isoforms, coding sequences, cDNA and proteins of an event of <see cref="RunArriba(IEnumerable{ValueTuple{string, string}}, FusionGeneAnnotation, ValueTuple{IO.SequenceIO.SamHeader, IEnumerable{IO.SequenceIO.SamRecord}}, ValueTuple{IO.SequenceIO.SamHeader, IEnumerable{IO.SequenceIO.SamRecord}}?, ArribaOptions?)"/>.
    /// Nothing has to be converted: which gene is the 5' gene, the transcribed strands, the breakpoints (0-based in the event, 1-based in <see cref="FusionGenomicBreakpoint"/>), the non-template bases, the bases that the reads show and
    /// the reference sequence come from the event and its run.
    /// </summary>
    /// <remarks>
    /// <para>
    /// <see cref="FusionTranscriptResolution.Selected"/> has the isoforms that Arriba names for the event (<c>transcript_id1</c>, <c>transcript_id2</c>), also for a discarded event, for which Arriba names them with
    /// <see cref="ArribaOptions.PrintExtraInfoForDiscardedFusions"/> only. The frame, the peptide and the sequences are those of the whole isoforms with the bases of the reference. <see cref="ArribaOutputRow.ReadingFrame"/> and
    /// <see cref="ArribaOutputRow.PeptideSequence"/> can differ from them, because they are read from the part of the transcript that the reads cover, with the variants of the sample.
    /// </para>
    /// <para>What an event cannot give:</para>
    /// <list type="bullet">
    /// <item><description>An intergenic 3' breakpoint or a 3' gene that is transcribed in antisense direction: no <see cref="FusionTranscriptResolution.Pairs"/>; <see cref="FusionTranscriptResolution.Selected"/> has the 5' isoform and no
    /// <see cref="FusionTranscriptPair.ThreePrime"/>, and frame and peptide are those of the 3' bases that the reads show up to the first gap. The name of an intergenic partner is <c>?</c>.</description></item>
    /// <item><description>An intergenic 5' breakpoint or a 5' gene that is transcribed in antisense direction: no pairs and no <see cref="FusionTranscriptResolution.Selected"/>; <see cref="FusionTranscriptResolution.ThreePrimeTranscript"/> has the
    /// 3' isoform, if there is one.</description></item>
    /// <item><description>No reads that are not duplicates, or reads that fit no isoform of the 5' gene: the pairs are given, but Arriba names no isoform and <see cref="FusionTranscriptResolution.Selected"/> is <see langword="null"/>.</description></item>
    /// <item><description>A gene on a contig that is not of interest (<see cref="ArribaOptions.InterestingContigs"/>): the run has no sequence for it (<see cref="ArribaRun.Assembly"/>), so there is no cDNA, CDS, protein or peptide, and the frame comes from the annotation alone.</description></item>
    /// <item><description>A transcribed strand that Arriba cannot predict: it does not know the 5' gene either. No pairs, no isoforms, frame <see cref="BreakpointFrameStatus.NotPredicted"/>; the sites are those of the gene with the lower
    /// coordinate and of the other one.</description></item>
    /// <item><description>No split reads: the breakpoints are not exact, <see cref="FusionTranscriptResolution.IsJunctionExact"/> is <see langword="false"/> and no frame is given, as in Arriba. (With
    /// <see cref="ArribaOptions.FillSequenceGaps"/> Arriba takes the ends of the exons for the junction; this function does not.)</description></item>
    /// <item><description>A read-through event whose 5' gene is a wrong guess: see the overload with <see cref="FusionTranscribedStrand"/>.</description></item>
    /// </list>
    /// </remarks>
    /// <param name="fusion">An event of the run.</param>
    /// <param name="run">The run.</param>
    /// <exception cref="ArgumentNullException">An argument is null.</exception>
    /// <exception cref="ArgumentException">The event is not from this run, a gene does not come from <see cref="BuildArribaGeneAnnotation"/>, or the bases of a read end before its CIGAR string does (see <see cref="GetArribaOutputRows"/>).</exception>
    public static FusionTranscriptResolution ResolveFusionTranscripts(ArribaFusionEvent fusion, ArribaRun run)
    {
        ArgumentNullException.ThrowIfNull(fusion);
        ArgumentNullException.ThrowIfNull(run);
        IReadOnlyList<ArribaGene> genes = run.Annotation.Genes;
        if (Array.Exists([fusion.Gene1, fusion.Gene2], g => g.Id < 0 || g.Id >= genes.Count || !ReferenceEquals(genes[g.Id], g)))
        {
            throw new ArgumentException("The event is not from this run.", nameof(fusion));
        }

        (ArribaPartner five, ArribaPartner three) = ArribaPartnersOf(fusion);
        (string Sequence, List<int> Positions, string AddedBases) assembled = AssembleArribaTranscript(fusion, run.Assembly);
        ArribaTranscript reported = DescribeArribaTranscript(fusion, five, three, assembled, run);
        var options = new FusionTranscriptOptions(ReadReference, TranscribedSegments3Prime: ThreePrimeSegments(three, assembled.Sequence, assembled.Positions),
            NonTemplateBases: string.Concat(assembled.AddedBases.Where(c => c is '?' || char.IsAsciiLetter(c))));
        return ResolveFusionTranscripts(five.ToFusionPartner(run.Reads.ContigNames), three.ToFusionPartner(run.Reads.ContigNames), options, isJunctionExact: fusion.SplitReadList1.Count + fusion.SplitReadList2.Count > 0,
            (_, isFivePrime) => [.. new[] { isFivePrime ? reported.FivePrime : reported.ThreePrime }.OfType<FusionTranscript>()]);

        string? ReadReference(string chromosome, long start, long end)
        {
            int contig = run.Reads.Contigs[five.Contig] == NormalizeContig(chromosome) ? five.Contig : three.Contig;
            return run.Assembly.TryGetValue(contig, out string? sequence) && start >= 1 && end <= sequence.Length ? sequence[(int)(start - 1)..(int)end] : null;
        }
    }

    /// <summary>As the overload with an <see cref="ArribaFusionEvent"/>, for the event of a row of <c>fusions.tsv</c> (<see cref="GetArribaOutputRows"/>).</summary>
    /// <param name="fusion">The row; <see cref="ArribaOutputRow.Event"/> is used.</param>
    /// <param name="run">The run.</param>
    /// <exception cref="ArgumentNullException">An argument or the event is null.</exception>
    /// <exception cref="ArgumentException">As for the overload with an event.</exception>
    public static FusionTranscriptResolution ResolveFusionTranscripts(ArribaOutputRow fusion, ArribaRun run)
    {
        ArgumentNullException.ThrowIfNull(fusion);
        return ResolveFusionTranscripts(fusion.Event, run);
    }

    /// <summary>
    /// The bases of the 3' part that the reads show between the breakpoint and the first gap, 1-based. Bases next to the breakpoint that differ from the reference have no position in the assembled transcript, but belong to it.
    /// </summary>
    private static List<(long Start, long End)> ThreePrimeSegments(ArribaPartner three, string sequence, List<int> positions)
    {
        var segments = new List<(long Start, long End)>();
        int junction = sequence.LastIndexOf('|');
        long last = ToOneBased(three.Breakpoint);
        for (int i = junction + 1; junction >= 0 && i < sequence.Length && !(sequence[i] == '.' && positions[i] == -1); i++)
        {
            if (positions[i] == -1)
            {
                continue;
            }

            // the bases from the breakpoint to the first one with a position, and then every exonic part of its own
            long position = ToOneBased(positions[i]);
            bool isContinued = segments.Count == 0 || Math.Abs(position - last) == 1;
            long first = isContinued ? last : position;
            segments.Add((Math.Min(first, position), Math.Max(first, position)));
            last = position;
        }

        return segments;
    }

    /// <summary><c>annotate_retained_protein_domains</c>.</summary>
    private static IReadOnlyList<RetainedProteinDomain> GetRetainedProteinDomains(FusionProteinDomainAnnotation domains, ArribaPartner partner) =>
        partner.Gene.Source is { } gene ? GetRetainedProteinDomains(domains, gene, partner.BreakpointOn(gene.Chromosome), partner.Strand) : [];

    /// <summary>
    /// The protein domains that both parts of an event retain, as in the column <c>retained_protein_domains</c>. The order of the genes, the strands and the breakpoints (0-based in the event) are taken from the event.
    /// </summary>
    /// <param name="domains">Domains of the gene models of the run: <c>LoadProteinDomains(lines, run.GeneModels)</c> or with the annotation that was given to <c>RunArriba</c>.</param>
    /// <param name="fusion">The event.</param>
    /// <returns>
    /// The domains of the 5' and of the 3' gene. The list of a gene is empty when its breakpoint is in an intergenic region, when it has no CDS, and when it is transcribed in antisense direction or in unknown direction. If it is not known which
    /// gene is the 5' gene, the transcribed strand is not known either.
    /// </returns>
    /// <exception cref="ArgumentNullException">An argument is null.</exception>
    /// <exception cref="ArgumentException">The domains were loaded for other gene models than those of the event, or a gene does not come from <see cref="BuildArribaGeneAnnotation"/>.</exception>
    public static (IReadOnlyList<RetainedProteinDomain> FivePrime, IReadOnlyList<RetainedProteinDomain> ThreePrime) GetRetainedProteinDomains(FusionProteinDomainAnnotation domains, ArribaFusionEvent fusion)
    {
        ArgumentNullException.ThrowIfNull(domains);
        ArgumentNullException.ThrowIfNull(fusion);
        (ArribaPartner five, ArribaPartner three) = ArribaPartnersOf(fusion);
        if (!domains.HasGeneModel(five.Gene.Source) || !domains.HasGeneModel(three.Gene.Source))
        {
            throw new ArgumentException($"The domains were loaded for other gene models than those of the event; use {nameof(ArribaRun)}.{nameof(ArribaRun.GeneModels)}.", nameof(domains));
        }

        return (GetRetainedProteinDomains(domains, five), GetRetainedProteinDomains(domains, three));
    }

    /// <summary>As the overload with an <see cref="ArribaFusionEvent"/>, for the event of a row of <c>fusions.tsv</c> (<see cref="GetArribaOutputRows"/>).</summary>
    /// <param name="domains">As for the overload with an event.</param>
    /// <param name="fusion">The row; <see cref="ArribaOutputRow.Event"/> is used.</param>
    /// <exception cref="ArgumentNullException">An argument or the event is null.</exception>
    /// <exception cref="ArgumentException">As for the overload with an event.</exception>
    public static (IReadOnlyList<RetainedProteinDomain> FivePrime, IReadOnlyList<RetainedProteinDomain> ThreePrime) GetRetainedProteinDomains(FusionProteinDomainAnnotation domains, ArribaOutputRow fusion)
    {
        ArgumentNullException.ThrowIfNull(fusion);
        return GetRetainedProteinDomains(domains, fusion.Event);
    }

    /// <summary>The column <c>retained_protein_domains</c> of an event: the domains of the 5' gene, a pipe, those of the 3' gene; <c>.</c> when there are none.</summary>
    /// <param name="domains">As for <see cref="GetRetainedProteinDomains(FusionProteinDomainAnnotation, ArribaFusionEvent)"/>.</param>
    /// <param name="fusion">The event.</param>
    /// <exception cref="ArgumentNullException">An argument is null.</exception>
    /// <exception cref="ArgumentException">As for <see cref="GetRetainedProteinDomains(FusionProteinDomainAnnotation, ArribaFusionEvent)"/>.</exception>
    public static string AnnotateRetainedProteinDomains(FusionProteinDomainAnnotation domains, ArribaFusionEvent fusion)
    {
        (IReadOnlyList<RetainedProteinDomain> five, IReadOnlyList<RetainedProteinDomain> three) = GetRetainedProteinDomains(domains, fusion);
        return RetainedDomainsColumn(five, three);
    }

    #endregion
}
