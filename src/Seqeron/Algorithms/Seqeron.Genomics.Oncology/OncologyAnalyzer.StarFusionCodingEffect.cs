using System.Globalization;
using System.Text.RegularExpressions;

namespace Seqeron.Genomics.Oncology;

/// <content>
/// STAR-Fusion <c>--examine_coding_effect</c>: port of <c>fusion_to_coding_region_effect.pl</c> and <c>FusionCodingEffect.pm</c> (FusionAnnotator 99f0118) with <c>build_prot_info_db.pl</c>, <c>index_pfam_domain_info.pl</c>, <c>Gene_obj::set_CDS_phases</c> and
/// <c>Longest_orf.pm</c> of the ctat-genome-lib-builder (c1efb86), which make the tables it reads. BSD 3-clause licence (Broad Institute).
/// </content>
public static partial class OncologyAnalyzer
{
    #region STAR-Fusion: effect of a fusion on the coding sequences (ONCO-FUSION-001)

    /// <summary>One 5' × 3' pair of coding sequences joined at the breakpoints (<see cref="PredictStarFusionCodingEffects"/>).</summary>
    /// <param name="LeftCdsId"><c>CDS_LEFT_ID</c>: transcript of the left gene.</param>
    /// <param name="LeftCdsEnd">Last base of the left CDS (1-based, stop codon included) that the fusion keeps; <c>CDS_LEFT_RANGE</c> is <c>1-LeftCdsEnd</c>.</param>
    /// <param name="RightCdsId"><c>CDS_RIGHT_ID</c>.</param>
    /// <param name="RightCdsStart">First base of the right CDS that the fusion keeps (1-based); <c>CDS_RIGHT_RANGE</c> is <c>RightCdsStart-RightCdsLength</c>.</param>
    /// <param name="RightCdsLength">Length of the right CDS.</param>
    /// <param name="IsInFrame"><c>PROT_FUSION_TYPE</c>: <c>INFRAME</c> or <c>FRAMESHIFT</c>, from the codon positions at the junction. A stop codon before the junction does not matter. (The third value <c>NA</c> of the original cannot occur.)</param>
    /// <param name="Model"><c>FUSION_MODEL</c>: contig, strand and coding segments of both parts, <c>[codon position]start-end[codon position]</c> in genome order, codon positions 0 to 2.</param>
    /// <param name="FusionCds"><c>FUSION_CDS</c>: left part in lower case, right part in upper case.</param>
    /// <param name="FusionProtein"><c>FUSION_TRANSL</c>: translation of the whole sequence in the frame of the left part, stop codons as <c>*</c>, codons with other letters than A, C, G, T as <c>X</c>.</param>
    /// <param name="LeftDomains"><c>PFAM_LEFT</c>: <c>name|start-end|E-value</c>, joined by <c>^</c>; <c>.</c> when there are none.</param>
    /// <param name="RightDomains"><c>PFAM_RIGHT</c>.</param>
    public sealed record StarFusionCodingEffect(
        string LeftCdsId, long LeftCdsEnd, string RightCdsId, long RightCdsStart, long RightCdsLength, bool IsInFrame, string Model, string FusionCds, string FusionProtein, string LeftDomains = ".", string RightDomains = ".");

    /// <summary>A Pfam domain of a protein (<see cref="ReadPfamDomainTable"/>).</summary>
    /// <param name="Name">Name of the model, column 1.</param>
    /// <param name="Start">First amino acid of the alignment, column 18 (1-based).</param>
    /// <param name="End">Last amino acid, column 19 (1-based, inclusive).</param>
    /// <param name="EValue">Column 12 (conditional E-value of the domain) as text.</param>
    public readonly record struct PfamDomainHit(string Name, long Start, long End, string EValue);

    /// <summary>Options of <see cref="PredictStarFusionCodingEffects"/>.</summary>
    /// <param name="PfamDomains">Domains by transcript identifier (<see cref="ReadPfamDomainTable"/>); <see langword="null"/> = none.</param>
    /// <param name="ConvertDomainPositions">
    /// The original compares the domain positions, which count amino acids, with the breakpoint in the CDS, which counts bases. So it lists domains of the left protein that end behind the breakpoint, and leaves out domains of the right protein.
    /// <see langword="false"/> (default) = as the original; <see langword="true"/> = the breakpoint is converted to the last complete (left) or first complete (right) amino acid before the comparison.
    /// </param>
    public sealed record StarFusionCodingEffectOptions(IReadOnlyDictionary<string, IReadOnlyList<PfamDomainHit>>? PfamDomains = null, bool ConvertDomainPositions = false);

    /// <summary>Reads the table that <c>hmmscan --domtblout</c> writes for the proteins of the annotation (<c>PFAM.domtblout.dat.gz</c> of the CTAT genome library). Comments, lines without a letter, digit or underscore and lines with less than 22 columns are left out, as in the original; white space at the end of a line does not count as a column.</summary>
    /// <param name="lines">Lines of the file.</param>
    /// <returns>The domains by query name (transcript identifier), in the order of the file.</returns>
    /// <exception cref="ArgumentNullException"><paramref name="lines"/> is null.</exception>
    /// <exception cref="ArgumentException">A line is null.</exception>
    /// <exception cref="FormatException">A position is not a whole number.</exception>
    public static IReadOnlyDictionary<string, IReadOnlyList<PfamDomainHit>> ReadPfamDomainTable(IEnumerable<string> lines)
    {
        ArgumentNullException.ThrowIfNull(lines);
        var domains = new Dictionary<string, List<PfamDomainHit>>(StringComparer.Ordinal);
        foreach (string line in lines)
        {
            // Perl's split drops empty fields at the end and keeps one at the start.
            string[] x = WhiteSpaceRegex().Split((line ?? throw new ArgumentException("A line is null.", nameof(lines))).TrimEnd(' ', '\t', '\n', '\v', '\f', '\r'));
            if (line.StartsWith('#') || x.Length < 22 || !line.Any(c => char.IsAsciiLetterOrDigit(c) || c == '_'))
            {
                continue;
            }

            if (!domains.TryGetValue(x[3], out List<PfamDomainHit>? hits))
            {
                domains[x[3]] = hits = [];
            }

            hits.Add(new PfamDomainHit(x[0], Position(x[17]), Position(x[18]), x[11]));
        }

        return domains.ToDictionary(d => d.Key, d => (IReadOnlyList<PfamDomainHit>)d.Value, StringComparer.Ordinal);

        static long Position(string text) => long.TryParse(text, NumberStyles.None, CultureInfo.InvariantCulture, out long value) ? value : throw new FormatException($"'{text}' is not a position in a protein.");
    }

    [GeneratedRegex(@"[ \t\n\v\f\r]+", RegexOptions.CultureInvariant)]
    private static partial Regex WhiteSpaceRegex();

    /// <summary>
    /// Joins the coding sequences of both genes at the breakpoints of a fusion, for every pair of isoforms (STAR-Fusion <c>--examine_coding_effect</c>). For <see cref="StarFusionOutputOptions.CodingEffects"/>.
    /// </summary>
    /// <remarks>
    /// <para>
    /// An isoform takes part when the breakpoint lies in one of its coding segments, stop codon included. The reading frame of a CDS is that of its longest open reading frame; a CDS whose longest one begins behind the third base is left out. UTRs and introns
    /// are not looked at: for these cases, and for Arriba's rules (stop codon before the junction, retained introns), use <see cref="ResolveFusionTranscripts(FusionGeneAnnotation, FusionGene, FusionGenomicBreakpoint, FusionGene, FusionGenomicBreakpoint, FusionTranscriptOptions)"/>.
    /// </para>
    /// <para>
    /// As in the original, a breakpoint on the first base of a coding segment of the left partner, or on the last base of a segment of the right partner, leaves this single base out of the fusion.
    /// </para>
    /// <para>
    /// The genes are found by the identifier behind the caret in <see cref="FusionCandidate.LeftGene"/> and <see cref="FusionCandidate.RightGene"/>, otherwise by symbol. Differences: a breakpoint without strand (a fusion with spanning fragments only) has the strand of
    /// its gene, while the original takes it for the reverse strand and joins the wrong parts of genes on the forward strand; effects that are equally good come in the order of the annotation, in the original in random order; the gene models follow the
    /// rules of <see cref="BuildFusionGeneAnnotation"/>, with one coding range per exon.
    /// </para>
    /// </remarks>
    /// <param name="call">A call of <see cref="DetectFusions(IEnumerable{FusionCandidate}, FusionDetectionThresholds?, FusionFilterOptions?)"/>.</param>
    /// <param name="annotation">Gene models.</param>
    /// <param name="referenceSequence">Returns the forward-strand bases of (contig, start, end), 1-based and inclusive, or <see langword="null"/> (or a <see cref="KeyNotFoundException"/>) for an unknown contig; the contig is written as in the annotation.</param>
    /// <param name="options">Options; <see langword="null"/> = defaults.</param>
    /// <returns>The effects, in-frame ones first, then by length of the translation. Empty when a gene or a breakpoint is not known, or no breakpoint lies in a coding segment.</returns>
    /// <exception cref="ArgumentNullException"><paramref name="annotation"/> or <paramref name="referenceSequence"/> is null.</exception>
    /// <exception cref="ArgumentException">The reference callback does not know the contig of a gene or returns the wrong number of bases.</exception>
    public static IReadOnlyList<StarFusionCodingEffect> PredictStarFusionCodingEffects(
        FusionCall call, FusionGeneAnnotation annotation, Func<string, long, long, string?> referenceSequence, StarFusionCodingEffectOptions? options = null)
    {
        ArgumentNullException.ThrowIfNull(annotation);
        ArgumentNullException.ThrowIfNull(referenceSequence);
        options ??= new StarFusionCodingEffectOptions();
        List<StarCds> left = CutAtBreakpoint(call.Candidate?.LeftGene ?? call.Gene5Prime, call.LeftBreakpoint, true), right = CutAtBreakpoint(call.Candidate?.RightGene ?? call.Gene3Prime, call.RightBreakpoint, false);
        return [.. left.SelectMany(a => right.Select(b => Join(a, b))).OrderBy(e => !e.IsInFrame).ThenByDescending(e => e.FusionProtein.Length)];

        List<StarCds> CutAtBreakpoint(string gene, string? breakpoint, bool isLeft)
        {
            return ParseStarBreakpoint(breakpoint) is not { } at
                ? []
                : [.. FindStarCodingTranscripts(annotation, StarGeneIdentifier(gene))
                    .Select(t => StarCds.Create(t.Gene, t.Transcript, referenceSequence)?.Cut(at.Position, at.Forward ?? t.Gene.OnForwardStrand, isLeft)).OfType<StarCds>()];
        }

        StarFusionCodingEffect Join(StarCds a, StarCds b)
        {
            StarCdsSegment last = a.Segments[^1], first = b.Segments[0];
            string sequence = a.Sequence[..(int)last.End].ToLowerInvariant() + b.Sequence[(int)(first.Start - 1)..].ToUpperInvariant();
            return new StarFusionCodingEffect(a.Id, last.End, b.Id, first.Start, b.Sequence.Length, (last.PhaseEnd + 1) % CodonLength == first.PhaseStart, a.Describe() + "<==>" + b.Describe(), sequence,
                TranslateStarFrame(sequence, SkippedBases(a.Segments[0].PhaseStart)), DescribeDomains(a.Id, last.End, SkippedBases(a.FirstPhase), true), DescribeDomains(b.Id, first.Start, SkippedBases(b.FirstPhase), false));
        }

        string DescribeDomains(string id, long breakpoint, int skipped, bool isLeft)
        {
            if (options.PfamDomains is null || !options.PfamDomains.TryGetValue(id, out IReadOnlyList<PfamDomainHit>? domains))
            {
                return ".";
            }

            long limit = breakpoint;
            if (options.ConvertDomainPositions)
            {
                // whole codons up to the breakpoint, or the first codon that begins at it or behind it
                limit = isLeft ? (breakpoint - skipped) / CodonLength : ((breakpoint - skipped + 1) / CodonLength) + 1;
            }

            var kept = new List<(long Start, string Text)>();
            foreach (PfamDomainHit hit in domains)
            {
                if (isLeft ? hit.End <= limit : hit.Start >= limit)
                {
                    kept.Add((hit.Start, string.Create(CultureInfo.InvariantCulture, $"{hit.Name}|{hit.Start}-{hit.End}|{hit.EValue}")));
                }
                else if (hit.Start < limit && limit < hit.End)
                {
                    kept.Add(isLeft
                        ? (hit.Start, string.Create(CultureInfo.InvariantCulture, $"{hit.Name}-PARTIAL|{hit.Start}-{limit}~|{hit.EValue}"))
                        : (limit, string.Create(CultureInfo.InvariantCulture, $"{hit.Name}-PARTIAL|~{limit}-{hit.End}|{hit.EValue}")));
                }
            }

            return kept.Count > 0 ? string.Join('^', kept.OrderBy(k => k.Start).Select(k => k.Text)) : ".";
        }
    }

    /// <summary>The part of <c>LeftGene</c> or <c>RightGene</c> behind the caret; the whole name when it has none.</summary>
    private static string StarGeneIdentifier(string gene) => gene[(gene.LastIndexOf('^') + 1)..];

    /// <summary>A breakpoint as STAR-Fusion writes it, <c>contig:position:strand</c>. Every strand other than <c>+</c> is the reverse one; a fusion with spanning fragments only has none.</summary>
    /// <returns><see langword="null"/> when the text has no position.</returns>
    private static (string Contig, long Position, bool? Forward)? ParseStarBreakpoint(string? text)
    {
        string[] x = (text ?? string.Empty).Split(':');
        if (x.Length < 2 || !long.TryParse(x[1], NumberStyles.None, CultureInfo.InvariantCulture, out long position))
        {
            return null;
        }

        return (x[0], position, x.Length > 2 ? x[2] == "+" : null);
    }

    /// <summary>
    /// The isoforms, coding sequences, cDNA and proteins of a call of the STAR-Fusion path, by the rules of Arriba and AGFusion
    /// (<see cref="ResolveFusionTranscripts(FusionGeneAnnotation, FusionGene, FusionGenomicBreakpoint, FusionGene, FusionGenomicBreakpoint, FusionTranscriptOptions)"/>). <see cref="PredictStarFusionCodingEffects"/> gives the effect as STAR-Fusion reports it.
    /// </summary>
    /// <remarks>
    /// <para>
    /// Position and transcribed strand are read from the text of the breakpoints as <see cref="PredictStarFusionCodingEffects"/> reads them: the left part ends at its breakpoint and the right part begins there, in the direction of the strand. A breakpoint
    /// without strand has the strand of its gene.
    /// </para>
    /// <para>
    /// The genes are found on the contig of the breakpoint by the identifier behind the caret in <see cref="FusionCandidate.LeftGene"/> and <see cref="FusionCandidate.RightGene"/>, otherwise by symbol. If a name has several loci there, the one around
    /// the breakpoint counts.
    /// </para>
    /// <para>
    /// Differences between the two functions for the same call: here a gene whose other strand is transcribed has no pairs, STAR-Fusion joins its coding segments in reverse order; here a breakpoint outside of the coding segments counts too; here the base at a
    /// breakpoint is always kept, STAR-Fusion drops it on the first base of a left and on the last base of a right coding segment; and here the frame comes from the annotation, in STAR-Fusion from the longest open reading frame.
    /// </para>
    /// </remarks>
    /// <param name="call">A call of <see cref="DetectFusions(IEnumerable{FusionCandidate}, FusionDetectionThresholds?, FusionFilterOptions?)"/>.</param>
    /// <param name="annotation">The gene models that the candidates were made with.</param>
    /// <param name="options">Reference sequence, transcribed segments, non-template bases; <see langword="null"/>: none.</param>
    /// <returns>
    /// The isoforms; <see langword="null"/> when a breakpoint has no position or a gene has no model on the contig of its breakpoint. For a call without junction reads (<see cref="FusionCandidate.NoJunctionReadsIdentified"/>) the positions are only the
    /// ends of a pair of mates: <see cref="FusionTranscriptResolution.IsJunctionExact"/> is <see langword="false"/> and no frame is given.
    /// </returns>
    /// <exception cref="ArgumentNullException"><paramref name="annotation"/> is null.</exception>
    /// <exception cref="ArgumentException">A transcribed segment is not on the retained side of the breakpoint, or the reference callback returns a sequence of the wrong length.</exception>
    public static FusionTranscriptResolution? ResolveFusionTranscripts(FusionCall call, FusionGeneAnnotation annotation, FusionTranscriptOptions? options = null)
    {
        ArgumentNullException.ThrowIfNull(annotation);
        if (Find(call.Candidate?.LeftGene ?? call.Gene5Prime, call.LeftBreakpoint, isFivePrime: true) is not { } five
            || Find(call.Candidate?.RightGene ?? call.Gene3Prime, call.RightBreakpoint, isFivePrime: false) is not { } three)
        {
            return null;
        }

        return ResolveFusionTranscripts(annotation, five, three, options ?? new FusionTranscriptOptions(), isJunctionExact: call.Candidate is not { NoJunctionReadsIdentified: true });

        FusionPartner? Find(string? name, string? breakpoint, bool isFivePrime)
        {
            if (name is null || ParseStarBreakpoint(breakpoint) is not { } at)
            {
                return null;
            }

            string identifier = StarGeneIdentifier(name);
            FusionGene[] onContig = [.. annotation.Genes.Where(g => NormalizeContig(g.Chromosome) == NormalizeContig(at.Contig))];
            FusionGene[] named = Array.FindAll(onContig, g => g.GeneId == identifier) is { Length: > 0 } byIdentifier ? byIdentifier : Array.FindAll(onContig, g => g.StarSymbol == identifier);
            if ((Array.Find(named, g => g.Start <= at.Position && at.Position <= g.End) ?? named.FirstOrDefault()) is not { } gene)
            {
                return null;
            }

            bool forward = at.Forward ?? gene.OnForwardStrand;
            return new FusionPartner(gene, new FusionGenomicBreakpoint(gene.Chromosome, at.Position, forward == isFivePrime ? BreakpointDirection.Downstream : BreakpointDirection.Upstream),
                forward ? FusionTranscribedStrand.Forward : FusionTranscribedStrand.Reverse);
        }
    }

    /// <summary><c>get_translation_phase</c>: bases before the first complete codon when the first base has this position in its codon.</summary>
    private static int SkippedBases(int codonPosition) => (CodonLength - codonPosition) % CodonLength;

    /// <summary><c>Nuc_translator::translate_sequence</c>: standard code, <c>X</c> for a codon with another letter, nothing for the bases at the end that are no codon.</summary>
    private static string TranslateStarFrame(string sequence, int start)
    {
        int codons = Math.Max(0, sequence.Length - start) / CodonLength;
        return string.Create(codons, (sequence, start), static (protein, x) =>
        {
            for (int i = 0; i < protein.Length; i++)
            {
                string codon = x.sequence.Substring(x.start + (i * CodonLength), CodonLength);
                protein[i] = codon.All(c => char.ToUpperInvariant(c) is 'A' or 'C' or 'G' or 'T') ? GeneticCode.Standard.Translate(codon) : 'X';
            }
        });
    }

    /// <summary>The entry of <c>ref_annot.prot_info.dbm</c>, by identifier or else by symbol. One identifier on several contigs: the first contig counts (<c>GTF_utils.pm</c>).</summary>
    private static IEnumerable<(FusionGene Gene, FusionTranscript Transcript)> FindStarCodingTranscripts(FusionGeneAnnotation annotation, string gene)
    {
        FusionGene? found = annotation.Genes.FirstOrDefault(g => g.GeneId == gene) ?? annotation.Genes.LastOrDefault(g => g.StarSymbol == gene && g.IsProteinCoding);
        return found is null ? [] : annotation.Genes.Where(g => g.GeneId == found.GeneId && g.Chromosome == found.Chromosome).SelectMany(g => g.Transcripts.Select(t => (g, t)));
    }

    /// <summary>A coding segment (<c>phased_segments</c>).</summary>
    /// <param name="GenomeStart">Lower genome coordinate.</param>
    /// <param name="GenomeEnd">Higher genome coordinate.</param>
    /// <param name="Start">First base in the CDS (1-based).</param>
    /// <param name="PhaseStart">Position of the first base in its codon, 0 to 2.</param>
    private readonly record struct StarCdsSegment(long GenomeStart, long GenomeEnd, long Start, int PhaseStart)
    {
        public long End => Start + GenomeEnd - GenomeStart;
        public int PhaseEnd => (int)((PhaseStart + GenomeEnd - GenomeStart) % CodonLength);
    }

    /// <summary>The coding sequence of an isoform with its segments in the direction of transcription (class <c>CDS_feature</c>).</summary>
    private sealed record StarCds(string Id, string Chromosome, bool Forward, string Sequence, int FirstPhase, IReadOnlyList<StarCdsSegment> Segments)
    {
        /// <summary><see langword="null"/> for an isoform without CDS or with a CDS whose reading frame is not found.</summary>
        public static StarCds? Create(FusionGene gene, FusionTranscript transcript, Func<string, long, long, string?> reference)
        {
            // CDS and stop codon records, cut into exons
            FusionExon[] exons = [.. gene.OwnExons(transcript)];
            var intervals = MergeAdjacent(exons.Where(e => e.IsCoding).Select(e => (e.CodingStart, e.CodingEnd)).Concat(transcript.StopCodon.Where(p => Array.Exists(exons, e => e.Contains(p))).Select(p => (p, p))));
            if (intervals.Count == 0)
            {
                return null;
            }

            if (!transcript.OnForwardStrand)
            {
                intervals.Reverse();
            }

            string sequence = (ReadTranscribedBases(reference, gene.Chromosome, transcript.OnForwardStrand, intervals.Select(i => transcript.OnForwardStrand ? i : (-i.End, -i.Start)))
                ?? throw new ArgumentException($"The reference callback does not know the contig {gene.Chromosome}.")).Sequence;
            if (FindStarReadingFrame(sequence) is not { } skipped)
            {
                return null;
            }

            var segments = new List<StarCdsSegment>(intervals.Count);
            long next = 1;
            int phase = SkippedBases(skipped);
            foreach ((long start, long end) in intervals)
            {
                var segment = new StarCdsSegment(start, end, next, phase);
                segments.Add(segment);
                next = segment.End + 1;
                phase = (segment.PhaseEnd + 1) % CodonLength;
            }

            return new StarCds(transcript.TranscriptId, gene.Chromosome, transcript.OnForwardStrand, sequence, segments[0].PhaseStart, segments);
        }

        /// <summary><c>split_cds_at_breakpoint</c>: the segments on the side of the breakpoint that the fusion keeps; the base at the breakpoint belongs to both sides when it lies inside a segment.</summary>
        /// <param name="position">Breakpoint, 1-based.</param>
        /// <param name="forward">Strand of the breakpoint.</param>
        /// <param name="isLeft">Left partner of the fusion.</param>
        /// <returns><see langword="null"/> when the breakpoint lies in no segment, or no segment is left.</returns>
        public StarCds? Cut(long position, bool forward, bool isLeft)
        {
            if (!Segments.Any(s => s.GenomeStart <= position && position <= s.GenomeEnd))
            {
                return null;
            }

            var kept = new List<StarCdsSegment>();
            foreach (StarCdsSegment s in Segments)
            {
                bool endsBefore = s.GenomeEnd <= position, beginsBehind = !endsBefore && s.GenomeStart >= position, lower = isLeft == forward;
                if (!endsBefore && !beginsBehind)
                {
                    // the part that begins at the breakpoint in the direction of transcription, or the part before it
                    long offset = Forward ? position - s.GenomeStart : s.GenomeEnd - position;
                    (long start, long end) = lower ? (s.GenomeStart, position) : (position, s.GenomeEnd);
                    kept.Add(lower == Forward ? s with { GenomeStart = start, GenomeEnd = end } : new StarCdsSegment(start, end, s.Start + offset, (int)((s.PhaseStart + offset) % CodonLength)));
                }
                else if (lower == endsBefore)
                {
                    kept.Add(s);
                }
            }

            // the original puts the segments into the order of the strand of the breakpoint
            if (forward != Forward)
            {
                kept.Reverse();
            }

            return kept.Count > 0 ? this with { Segments = kept } : null;
        }

        /// <summary><c>segments_to_string</c>.</summary>
        public string Describe() => string.Join('|', [Chromosome, Forward ? "+" : "-", .. Segments.OrderBy(s => s.GenomeStart).Select(s => Forward
            ? string.Create(CultureInfo.InvariantCulture, $"[{s.PhaseStart}]{s.GenomeStart}-{s.GenomeEnd}[{s.PhaseEnd}]")
            : string.Create(CultureInfo.InvariantCulture, $"[{s.PhaseEnd}]{s.GenomeStart}-{s.GenomeEnd}[{s.PhaseStart}]"))]);

        /// <summary>
        /// <c>_get_cds_start_pos</c> with <c>Longest_orf</c>: number of bases (0 to 2) before the first codon. The reading frames may be incomplete at both ends; of the three longest ones the first that covers the whole CDS and ends with a stop codon is
        /// preferred, otherwise the longest counts. <see langword="null"/> when it begins behind the third base, or there is none.
        /// </summary>
        private static int? FindStarReadingFrame(string sequence)
        {
            int length = sequence.Length;
            var stops = new List<int>[] { [], [], [] };
            var isStart = new bool[length + 1];
            for (int i = 0; i + CodonLength <= length; i++)
            {
                switch (sequence.AsSpan(i, CodonLength))
                {
                    case "TAA" or "TAG" or "TGA": stops[i % CodonLength].Add(i); break;
                    case "ATG": isStart[i] = true; break;
                }
            }

            int complete = length - CodonLength; // a stop codon begins here at the latest; the ends of incomplete frames lie behind it
            for (int i = Math.Max(0, length - CodonLength + 1); i <= length; i++)
            {
                stops[i % CodonLength].Add(i);
            }

            for (int i = 0; i < Math.Min(CodonLength, length + 1); i++)
            {
                isStart[i] = !stops[i].Contains(i);
            }

            var frames = new List<(int Start, int Length, bool HasStop)>();
            int[] next = [0, 0, 0], last = [-1, -1, -1];
            for (int start = 0; start <= length; start++)
            {
                int frame = start % CodonLength;
                if (!isStart[start] || start <= last[frame])
                {
                    continue;
                }

                while (next[frame] < stops[frame].Count && stops[frame][next[frame]] <= start)
                {
                    next[frame]++;
                }

                if (next[frame] < stops[frame].Count)
                {
                    int stop = last[frame] = stops[frame][next[frame]];
                    frames.Add((start, Math.Min(length, stop + CodonLength) - start, stop <= complete));
                }
            }

            // reverse sort by length: of equal ones the later first
            frames.Reverse();
            var longest = frames.OrderByDescending(f => f.Length).Take(3).ToList();
            if (longest.Count == 0)
            {
                return null;
            }

            int whole = longest.FindIndex(f => f.Length > length - CodonLength && f.Start < CodonLength && f.HasStop);
            int begin = longest[Math.Max(whole, 0)].Start;
            return begin < CodonLength ? begin : null;
        }
    }

    #endregion
}
