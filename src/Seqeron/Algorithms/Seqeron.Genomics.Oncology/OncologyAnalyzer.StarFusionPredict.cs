using System.Globalization;
using System.Numerics;
using System.Text.RegularExpressions;
using Seqeron.Genomics.Core;
using Seqeron.Genomics.Infrastructure;

namespace Seqeron.Genomics.Oncology;

/// <content>
/// The part of STAR-Fusion before its filters (commit b200123, <c>util/STAR-Fusion.map_chimeric_reads_to_genes</c>, <c>STAR-Fusion.handle_multimapping_reads</c>, <c>STAR-Fusion.predict</c>,
/// <c>append_breakpoint_junction_info.pl</c>): from the lines of STAR's <c>Chimeric.out.junction</c> and gene models to the candidates of <c>DetectFusions</c>.
/// STAR-Fusion is distributed under the BSD 3-clause licence (Copyright (c) 2015, STAR-Fusion, Broad Institute).
/// </content>
public static partial class OncologyAnalyzer
{
    #region STAR-Fusion: from Chimeric.out.junction to fusion candidates (ONCO-FUSION-001)

    /// <summary>STAR-Fusion <c>$LONG_ANCHOR_SIZE</c>: aligned bases next to the breakpoint that make a long anchor (<c>LargeAnchorSupport</c>).</summary>
    public const int StarFusionLongAnchorLength = 25;

    /// <summary>STAR-Fusion <c>$ANCHOR_SEQ_LENGTH</c>: exonic bases next to the breakpoint whose entropy is reported.</summary>
    private const int StarBreakpointAnchorLength = 15;

    /// <summary>STAR-Fusion <c>$MIN_MM_HOMOLOGY_CONGRUENCE</c> and <c>$MAX_PCT_LOCUS_OVERLAP</c>.</summary>
    private const double StarMinHomologyCongruence = 50, StarMaxLocusOverlap = 50;

    /// <summary>One alignment of STAR's <c>Chimeric.out.junction</c>. The columns that STAR-Fusion does not read (repeat lengths 8 and 9, scores 15 to 20) are left out.</summary>
    /// <param name="DonorChromosome">Column 1.</param>
    /// <param name="DonorIntronBase">Column 2: first base of the intron on the donor side (1-based), i.e. the base after the last aligned one in the direction of the read.</param>
    /// <param name="DonorStrand">Column 3, <c>+</c> or <c>-</c>.</param>
    /// <param name="AcceptorChromosome">Column 4.</param>
    /// <param name="AcceptorIntronBase">Column 5: first base of the intron on the acceptor side.</param>
    /// <param name="AcceptorStrand">Column 6.</param>
    /// <param name="JunctionType">Column 7: -1 = the junction lies between the mates (spanning fragment), otherwise a junction read (1 = GT/AG, 2 = CT/AC, 0 = other).</param>
    /// <param name="ReadName">Column 10.</param>
    /// <param name="DonorStart">Column 11: first aligned base of the donor segment on the forward strand.</param>
    /// <param name="DonorCigar">Column 12. STAR writes the gap between the mates as <c>p</c>, with a minus sign when the mates overlap.</param>
    /// <param name="AcceptorStart">Column 13.</param>
    /// <param name="AcceptorCigar">Column 14.</param>
    /// <param name="ReadGroup">Last column (<c>readgrp</c>); <see langword="null"/> when the file has none.</param>
    public readonly record struct StarChimericJunction(
        string DonorChromosome, long DonorIntronBase, char DonorStrand,
        string AcceptorChromosome, long AcceptorIntronBase, char AcceptorStrand,
        int JunctionType, string ReadName, long DonorStart, string DonorCigar, long AcceptorStart, string AcceptorCigar, string? ReadGroup = null);

    /// <summary>The content of a <c>Chimeric.out.junction</c> file (<see cref="ReadStarChimericJunctions"/>).</summary>
    /// <param name="Junctions">The alignments in file order.</param>
    /// <param name="TotalFragments"><c>Nreads</c> of the last line, the fragment total for <see cref="FusionFilterOptions.TotalRnaSeqFragments"/>; <see langword="null"/> when the file does not end with that line (older STAR).</param>
    /// <param name="SkippedLines">Lines with an unexpected number of columns.</param>
    public sealed record StarChimericJunctionFile(IReadOnlyList<StarChimericJunction> Junctions, long? TotalFragments, int SkippedLines);

    /// <summary>Regions of two genes with similar sequence (<see cref="StarFusionPredictOptions.SimilarRegions"/>); 1-based inclusive genome coordinates.</summary>
    /// <param name="GeneA">Regions in the gene whose symbol sorts first (ordinal).</param>
    /// <param name="GeneB">Regions in the other gene.</param>
    public sealed record StarSimilarRegions(IReadOnlyList<(long Start, long End)> GeneA, IReadOnlyList<(long Start, long End)> GeneB);

    /// <summary>Options of <see cref="PredictStarFusionCandidates"/>; the defaults are those of STAR-Fusion.</summary>
    /// <param name="ReferenceSequence">
    /// Returns the forward-strand bases of <c>(chromosome, start, end)</c> (1-based, inclusive, chromosome as in the junction file) for the breakpoint dinucleotides and entropies. At the end of a contig it returns
    /// the bases that exist (the start is never below 1, but can lie behind the end of the contig); <see langword="null"/> = unknown contig. Without it the four columns stay empty and <c>DetectFusions</c> cannot apply the RT-artifact filter.
    /// </param>
    /// <param name="AreGenesSimilar">Stands for <c>blast_pairs.idx</c> of the genome library: whether two gene symbols are listed as similar. Asked in both orders. <see langword="null"/> = no pair is.</param>
    /// <param name="SimilarRegions">
    /// Stands for <c>trans.blast.align_coords</c>: the similar regions of two genes, or <see langword="null"/>. Called with the symbols in ordinal order. Both files come from an all-against-all BLASTN of the transcripts.
    /// </param>
    /// <param name="MinPctMultimapping"><c>-M</c>, 1 to 100: a read is removed when at most this percentage of its alignments has a gene on both sides.</param>
    /// <param name="RemoveDuplicates">Of alignments with the same coordinates and CIGAR strings only the first counts (off = <c>--no_remove_dups</c>).</param>
    /// <param name="SpanningFuzz"><c>$FUZZ_DISTANCE</c>: bases by which a spanning fragment may extend beyond the breakpoint.</param>
    public sealed record StarFusionPredictOptions(
        Func<string, long, long, string?>? ReferenceSequence = null,
        Func<string, string, bool>? AreGenesSimilar = null,
        Func<string, string, StarSimilarRegions?>? SimilarRegions = null,
        int MinPctMultimapping = 50,
        bool RemoveDuplicates = true,
        int SpanningFuzz = 5);

    /// <summary>Result of <see cref="PredictStarFusionCandidates"/>.</summary>
    /// <param name="Candidates">
    /// The table <c>fusion_candidates.preliminary</c>, one row per gene pair and breakpoint: score (4·J + S), left and right breakpoint descending; equal rows (in the original in random order) by gene.
    /// </param>
    /// <param name="RemovedReads">The reads that <c>handle_multimapping_reads</c> removes, in file order, with the text of the original.</param>
    public sealed record StarFusionPrediction(IReadOnlyList<FusionCandidate> Candidates, IReadOnlyList<(string ReadName, string Reason)> RemovedReads);

    /// <summary>
    /// Reads the lines of STAR's <c>Chimeric.out.junction</c>: the current format (header and 21 columns; <c>--chimMultimapNmax</c> above 0) and the older one (14 columns, or 15 with a read group, no header).
    /// Comment lines are skipped, except for the read total in the last line.
    /// </summary>
    /// <remarks>
    /// STAR leaves out the last column (<c>readgrp</c>) of the data lines, but not of the header, when it ran without <c>--outSAMattrRGline</c>. STAR-Fusion always passes that option (<c>ID:GRPundef</c>), reads lines with 21 columns only and drops others without
    /// a message. Lines with 20 columns, and the older format, hold everything the algorithm needs and are read here; a missing read group means the same as <c>GRPundef</c>. Lines with any other number of columns (STARsolo adds two) are left out as in the original
    /// and counted in <see cref="StarChimericJunctionFile.SkippedLines"/>.
    /// </remarks>
    /// <param name="lines">Lines of the file, e.g. <c>File.ReadLines(path)</c>.</param>
    /// <exception cref="ArgumentNullException"><paramref name="lines"/> is null.</exception>
    /// <exception cref="ArgumentException">A line is null.</exception>
    /// <exception cref="FormatException">The header does not have 21 columns, or a coordinate, strand or junction type is malformed.</exception>
    public static StarChimericJunctionFile ReadStarChimericJunctions(IEnumerable<string> lines)
    {
        ArgumentNullException.ThrowIfNull(lines);
        var junctions = new List<StarChimericJunction>();
        long? total = null;
        int skipped = 0, number = 0;
        foreach (string raw in lines)
        {
            number++;
            string line = (raw ?? throw new ArgumentException("A line is null.", nameof(lines))).TrimEnd('\r');
            if (line.Length == 0)
            {
                continue;
            }

            total = null; // only the last line counts, as in get_num_total_rnaseq_frags
            if (line[0] == '#')
            {
                Match match = StarReadTotalRegex().Match(line);
                total = match.Success ? long.Parse(match.Groups[1].ValueSpan, NumberStyles.None, CultureInfo.InvariantCulture) : null;
                continue;
            }

            string[] x = line.Split('\t');
            if (x[0] == "chr_donorA")
            {
                if (x.Length != 21)
                {
                    throw new FormatException($"Line {number}: the header of Chimeric.out.junction has {x.Length} columns instead of 21.");
                }

                continue;
            }

            if (x.Length is not (14 or 15 or 20 or 21))
            {
                skipped++;
                continue;
            }

            junctions.Add(new StarChimericJunction(
                x[0], Number<long>(x[1], number), Strand(x[2], number), x[3], Number<long>(x[4], number), Strand(x[5], number), Number<int>(x[6], number), x[9],
                Number<long>(x[10], number), x[11], Number<long>(x[12], number), x[13], x.Length is 15 or 21 ? x[^1] : null));
        }

        return new StarChimericJunctionFile(junctions, total, skipped);

        static T Number<T>(string text, int line) where T : struct, IBinaryInteger<T> => T.TryParse(text, NumberStyles.AllowLeadingSign, CultureInfo.InvariantCulture, out T value)
            ? value
            : throw new FormatException($"Line {line}: '{text}' is not a whole number in the allowed range.");

        static char Strand(string text, int line) => text is "+" or "-" ? text[0] : throw new FormatException($"Line {line}: '{text}' is not a strand.");
    }

    [GeneratedRegex(@"^# Nreads (\d{1,18})\tNreadsUnique \d+\tNreadsMulti \d+", RegexOptions.CultureInvariant)]
    private static partial Regex StarReadTotalRegex();

    /// <summary>
    /// Gene spans by symbol and by identifier, as <c>gtf_to_gene_spans.pl</c> of the CTAT genome library makes them and <c>Gene_overlap_check.pm</c> reads them; for <see cref="FusionFilterOptions.GeneSpanLookup"/>.
    /// A symbol used by several genes has the span of the last one in the annotation (in the original of a random one).
    /// </summary>
    /// <exception cref="ArgumentNullException"><paramref name="annotation"/> is null.</exception>
    public static IReadOnlyDictionary<string, GeneSpan> GetFusionGeneSpans(FusionGeneAnnotation annotation)
    {
        ArgumentNullException.ThrowIfNull(annotation);
        var spans = new Dictionary<string, GeneSpan>(StringComparer.Ordinal);
        foreach (var gene in annotation.Genes.GroupBy(StarGeneKey, StringComparer.Ordinal))
        {
            // One identifier on several contigs or strands is one gene for the original: all coordinates, contig of the last exon record.
            var span = new GeneSpan(gene.MaxBy(g => g.LastExonRecord)!.Chromosome, gene.Min(g => g.Start), gene.Max(g => g.End));
            spans[StarGeneSymbol(gene.First())] = span;
            spans[gene.First().GeneId] = span;
        }

        return spans;
    }

    /// <summary>The identifier of the CTAT genome library, <c>SYMBOL^GENE_ID</c>; the identifier alone when the annotation has no symbol.</summary>
    private static string StarGeneKey(FusionGene gene) => gene.HasSymbol ? gene.GeneName + "^" + gene.GeneId : gene.GeneId;

    private static string StarGeneSymbol(FusionGene gene) => gene.HasSymbol ? gene.GeneName : gene.GeneId; // gene_name "" is no symbol

    /// <summary>
    /// Makes the fusion candidates of STAR-Fusion from the chimeric alignments of STAR. The result is the input of <see cref="DetectFusions(IEnumerable{FusionCandidate}, FusionDetectionThresholds?, FusionFilterOptions?)"/>.
    /// </summary>
    /// <remarks>
    /// <list type="number">
    /// <item><description><c>map_chimeric_reads_to_genes</c>: a segment belongs to every gene with an exon that it overlaps, on either strand. The distance is counted from the breakpoint to the end of the exon that faces it; the nearest exon of a gene counts.
    /// As in the original, exons of one or two bases, aligned blocks of one base and overlaps by a single end base do not count.</description></item>
    /// <item><description><c>handle_multimapping_reads</c>: consecutive lines with the same read name are the alignments of one read. The read is removed when too few alignments have genes on both sides, when both sides hit the same symbol, genes that overlap
    /// by more than half of the shorter one or regions with similar sequence, or when the genes of one side are neither similar nor overlapping in at least half of the pairs.</description></item>
    /// <item><description><c>predict</c>: every pair of genes with the same orientation relative to the read is a candidate; if both are antisense, donor and acceptor change places. Junction reads are counted per breakpoint. A spanning fragment supports every
    /// breakpoint of its gene pair that it flanks. A gene pair without junction reads gives one candidate with breakpoints without a strand.</description></item>
    /// <item><description><c>append_breakpoint_junction_info.pl</c> for every candidate (STAR-Fusion runs it after the filters): the two intronic bases next to each breakpoint and the entropy of the 15 exonic ones.</description></item>
    /// </list>
    /// <para>Kept from the original: the sign of a negative mate gap (<c>-20p</c>) is not read, so the blocks after it are placed as if the gap were positive.</para>
    /// <para>
    /// Contig names must be the same in the junction file and in the annotation, as in the original (<c>chr1</c> is not <c>1</c>: both occur in genomes that are joined from two species). Reads on contigs without gene models end in
    /// <see cref="StarFusionPrediction.RemovedReads"/>.
    /// </para>
    /// <para>
    /// A breakpoint whose 15 exonic or 2 intronic bases begin at position 0 of a contig has an empty dinucleotide and the entropy 0, as in the original; where they begin before it the original stops with an error, here the result is the same as for 0. (The RT-artifact
    /// filter drops such a candidate.) The gene models follow the rules of <see cref="BuildFusionGeneAnnotation"/>.
    /// </para>
    /// <para>All junction reads are counted in <see cref="FusionCandidate.SplitReads5Prime"/>: STAR-Fusion does not divide them between the partners.</para>
    /// </remarks>
    /// <param name="junctions">Alignments in the order of the file (<see cref="ReadStarChimericJunctions"/>).</param>
    /// <param name="annotation">Gene models (<see cref="BuildFusionGeneAnnotation"/>).</param>
    /// <param name="options">Options; <see langword="null"/> = defaults.</param>
    /// <exception cref="ArgumentNullException"><paramref name="junctions"/> or <paramref name="annotation"/> is null.</exception>
    /// <exception cref="ArgumentOutOfRangeException"><see cref="StarFusionPredictOptions.MinPctMultimapping"/> is outside 1 to 100, or <see cref="StarFusionPredictOptions.SpanningFuzz"/> is negative.</exception>
    /// <exception cref="ArgumentException">A contig, read name or CIGAR string of an alignment is null, a CIGAR string is malformed or has no aligned block, or the reference callback does not know a contig or returns too many bases.</exception>
    public static StarFusionPrediction PredictStarFusionCandidates(
        IEnumerable<StarChimericJunction> junctions, FusionGeneAnnotation annotation, StarFusionPredictOptions? options = null)
    {
        ArgumentNullException.ThrowIfNull(junctions);
        ArgumentNullException.ThrowIfNull(annotation);
        options ??= new StarFusionPredictOptions();
        if (options.MinPctMultimapping is < 1 or > 100)
        {
            throw new ArgumentOutOfRangeException(nameof(options), options.MinPctMultimapping, "The percentage of multimapping alignments must be between 1 and 100.");
        }

        if (options.SpanningFuzz < 0)
        {
            throw new ArgumentOutOfRangeException(nameof(options), options.SpanningFuzz, "The distance must not be negative.");
        }

        var exons = new StarExonIndex(annotation);
        var filter = new StarMultimapperFilter(options, GetFusionGeneSpans(annotation));
        var evidence = new StarFusionEvidence(options);
        var removed = new List<(string ReadName, string Reason)>();
        var read = new List<StarMappedAlignment>();
        foreach (StarChimericJunction junction in junctions)
        {
            if (junction.DonorChromosome is null || junction.AcceptorChromosome is null || junction.ReadName is null || junction.DonorCigar is null || junction.AcceptorCigar is null)
            {
                throw new ArgumentException("An alignment has a contig, a read name or a CIGAR string that is null.", nameof(junctions));
            }

            if (read.Count > 0 && read[0].Junction.ReadName != junction.ReadName)
            {
                FinishRead();
            }

            read.Add(MapStarAlignment(junction, exons));
        }

        if (read.Count > 0)
        {
            FinishRead();
        }

        return new StarFusionPrediction(evidence.MakeCandidates(), removed);

        void FinishRead()
        {
            if (filter.FindReasonToRemove(read) is { } reason)
            {
                removed.Add((read[0].Junction.ReadName, reason));
            }
            else
            {
                read.ForEach(evidence.Add);
            }

            read.Clear();
        }
    }

    /// <summary>A gene that a chimeric segment hits (<c>find_exon_junction_matches</c>).</summary>
    /// <param name="Gene">Identifier <c>SYMBOL^GENE_ID</c>.</param>
    /// <param name="Symbol">Part before the caret.</param>
    /// <param name="Delta">Distance from the breakpoint to the facing end of the nearest exon.</param>
    /// <param name="Sense">The read runs in the direction of the gene.</param>
    /// <param name="GeneForward">Strand of the exon.</param>
    internal readonly record struct StarGeneHit(string Gene, string Symbol, long Delta, bool Sense, bool GeneForward);

    /// <summary>One side of a chimeric alignment.</summary>
    /// <param name="Chromosome">Contig as in the junction file.</param>
    /// <param name="Breakpoint">Last aligned base before (donor) or first after the junction (acceptor).</param>
    /// <param name="AnchorLength">Length of the aligned block at the breakpoint.</param>
    /// <param name="Blocks">Aligned blocks (1-based, inclusive).</param>
    /// <param name="Hits">Genes, nearest first, then by identifier.</param>
    internal sealed record StarSegment(string Chromosome, long Breakpoint, long AnchorLength, IReadOnlyList<(long Start, long End)> Blocks, IReadOnlyList<StarGeneHit> Hits);

    internal sealed record StarMappedAlignment(StarChimericJunction Junction, StarSegment Left, StarSegment Right);

    internal static StarMappedAlignment MapStarAlignment(StarChimericJunction junction, StarExonIndex exons)
    {
        bool donorForward = junction.DonorStrand == '+', acceptorForward = junction.AcceptorStrand == '+';
        return new StarMappedAlignment(junction,
            Segment(junction.DonorChromosome, junction.DonorIntronBase + (donorForward ? -1 : 1), donorForward, true, junction.DonorStart, junction.DonorCigar),
            Segment(junction.AcceptorChromosome, junction.AcceptorIntronBase + (acceptorForward ? 1 : -1), acceptorForward, false, junction.AcceptorStart, junction.AcceptorCigar));

        StarSegment Segment(string chromosome, long breakpoint, bool forward, bool donor, long start, string cigar)
        {
            List<(long Start, long End)> blocks = ReadStarBlocks(start, cigar, junction.ReadName);
            // The aligned part ends (true) or begins (false) at the breakpoint, in genome coordinates.
            bool endsAtBreakpoint = donor == forward;
            (long anchorStart, long anchorEnd) = endsAtBreakpoint ? blocks[^1] : blocks[0];
            var nearest = new Dictionary<string, StarGeneHit>(StringComparer.Ordinal);
            foreach ((long blockStart, long blockEnd) in blocks)
            {
                foreach (StarExon exon in exons.FindOverlapping(chromosome, blockStart, blockEnd))
                {
                    long delta = Math.Abs(breakpoint - (endsAtBreakpoint ? exon.End : exon.Start));
                    if (!nearest.TryGetValue(exon.Gene, out StarGeneHit known) || delta < known.Delta)
                    {
                        nearest[exon.Gene] = new StarGeneHit(exon.Gene, exon.Symbol, delta, exon.Forward == forward, exon.Forward);
                    }
                }
            }

            StarGeneHit[] hits = [.. nearest.Values.OrderBy(h => h.Delta).ThenBy(h => h.Gene, StringComparer.Ordinal)];
            return new StarSegment(chromosome, breakpoint, anchorEnd - anchorStart + 1, blocks, hits);
        }
    }

    /// <summary><c>get_genome_coords_via_cigar</c>: the blocks of the M operations.</summary>
    private static List<(long Start, long End)> ReadStarBlocks(long start, string cigar, string readName)
    {
        var blocks = new List<(long Start, long End)>();
        long position = start;
        int at = 0;
        while (at < cigar.Length)
        {
            bool negative = cigar[at] == '-';
            int digits = negative ? at + 1 : at;
            int end = digits;
            while (end < cigar.Length && char.IsAsciiDigit(cigar[end]))
            {
                end++;
            }

            if (end == cigar.Length || !int.TryParse(cigar.AsSpan(digits, end - digits), NumberStyles.None, CultureInfo.InvariantCulture, out int length) || (negative && cigar[end] != 'p'))
            {
                throw Malformed();
            }

            switch (cigar[end])
            {
                case 'M':
                    blocks.Add((position, position + length - 1));
                    position += length;
                    break;
                case 'D' or 'N' or 'p':
                    position += length;
                    break;
                case 'I' or 'S' or 'H':
                    break;
                default:
                    throw Malformed();
            }

            at = end + 1;
        }

        return blocks.Count > 0 ? blocks : throw Malformed();

        ArgumentException Malformed() => new($"The CIGAR string '{cigar}' of read {readName} is malformed or has no aligned block.");
    }

    /// <summary>An exon of a gene; several transcripts with the same exon give one.</summary>
    internal sealed record StarExon(string Gene, string Symbol, long Start, long End, bool Forward);

    /// <summary>The exons of the annotation by contig (<c>build_interval_tree</c> on <c>ref_annot.gtf.mini.sortu</c>).</summary>
    internal sealed class StarExonIndex
    {
        /// <summary>By contig: the exons in ascending order, for each one the highest end so far and its place in the order in which the search tree of the original returns exons.</summary>
        private readonly Dictionary<string, (StarExon[] Exons, long[] HighestEnd, int[] Rank)> _contigs;

        public StarExonIndex(FusionGeneAnnotation annotation)
        {
            // The original recognises an exon it has seen by gene, coordinates and strand, without the contig: of a gene with the same coordinates on two contigs only the first contig (sort -k1,1) is kept.
            _contigs = annotation.Genes
                .SelectMany(g => g.Transcripts.SelectMany(g.OwnExons).Select(e => (Contig: g.Chromosome, Exon: new StarExon(StarGeneKey(g), StarGeneSymbol(g), e.Start, e.End, g.OnForwardStrand))))
                .OrderBy(e => e.Contig, StringComparer.Ordinal)
                .DistinctBy(e => e.Exon)
                .Where(e => e.Exon.End - e.Exon.Start > 1)
                .GroupBy(e => e.Contig, e => e.Exon, StringComparer.Ordinal)
                .ToDictionary(g => g.Key, g => Index(g), StringComparer.Ordinal);

            static (StarExon[] Exons, long[] HighestEnd, int[] Rank) Index(IEnumerable<StarExon> exons)
            {
                // sort -k 1,1 -k4,4g -k5,5g, equal ones by the rest of the line (the source column, which comes before the strand, is not part of the annotation)
                StarExon[] sorted = [.. exons.OrderBy(e => e.Start).ThenBy(e => e.End).ThenByDescending(e => e.Forward).ThenBy(e => e.Gene, StringComparer.Ordinal)];
                var highest = new long[sorted.Length];
                for (int i = 0; i < sorted.Length; i++)
                {
                    highest[i] = i > 0 ? Math.Max(highest[i - 1], sorted[i].End) : sorted[i].End;
                }

                return (sorted, highest, RankInTree(sorted.Length));
            }
        }

        /// <summary>
        /// Position in the walk node, left subtree, right subtree of the red-black tree in <c>interval_tree.h</c> of Set::IntervalTree 0.12. The exons are inserted in ascending order: each one becomes the right child of the one before, every node that
        /// <c>insert</c> looks at lies on the right edge of the tree, and only left rotations occur. The shape depends on the number of exons alone.
        /// </summary>
        internal static int[] RankInTree(int count)
        {
            // node i + 1 is exon i, 0 is nil
            int[] left = new int[count + 1], right = new int[count + 1], parent = new int[count + 1], rank = new int[count];
            var red = new bool[count + 1];
            int root = Math.Min(count, 1);
            for (int node = 2; node <= count; node++)
            {
                right[node - 1] = node;
                parent[node] = node - 1;
                red[node] = true;
                int x = node;
                while (red[parent[x]])
                {
                    int above = parent[x], top = parent[above], uncle = left[top];
                    red[above] = false;
                    red[top] = true;
                    if (red[uncle])
                    {
                        red[uncle] = false;
                        x = top;
                        continue;
                    }

                    // LeftRotate(top)
                    right[top] = left[above];
                    parent[left[above]] = top;
                    parent[above] = parent[top];
                    right[parent[top]] = above;
                    root = top == root ? above : root;
                    left[above] = top;
                    parent[top] = above;
                }

                red[root] = false;
            }

            var open = new Stack<int>([root]);
            int position = 0;
            while (position < count)
            {
                int node = open.Pop();
                if (node > 0)
                {
                    rank[node - 1] = position++;
                    open.Push(right[node]);
                    open.Push(left[node]);
                }
            }

            return rank;
        }

        /// <summary><c>Set::IntervalTree::fetch</c>: the last base of the query and of the exon do not belong to the intervals. The order matters when exons of one gene on both strands are equally far from the breakpoint.</summary>
        public IEnumerable<StarExon> FindOverlapping(string contig, long start, long end)
        {
            var found = new List<(int Rank, StarExon Exon)>();
            if (end > start && _contigs.TryGetValue(contig, out var index))
            {
                for (int i = SortedSearch.LowerBound(index.HighestEnd, start + 1); i < index.Exons.Length && index.Exons[i].Start < end; i++)
                {
                    if (index.Exons[i].End > start)
                    {
                        found.Add((index.Rank[i], index.Exons[i]));
                    }
                }
            }

            found.Sort((a, b) => a.Rank.CompareTo(b.Rank));
            return found.Select(f => f.Exon);
        }
    }

    /// <summary><c>STAR-Fusion.handle_multimapping_reads</c>.</summary>
    private sealed class StarMultimapperFilter(StarFusionPredictOptions options, IReadOnlyDictionary<string, GeneSpan> spans)
    {
        /// <summary><c>examine_reads</c>: why the read is removed, or <see langword="null"/>.</summary>
        public string? FindReasonToRemove(IReadOnlyList<StarMappedAlignment> alignments)
        {
            double paired = (double)alignments.Count(a => a.Left.Hits.Count > 0 && a.Right.Hits.Count > 0) / alignments.Count * 100;
            if (paired <= options.MinPctMultimapping)
            {
                return $"only Pct ({PerlFixed(paired, 2).ToString("F2", CultureInfo.InvariantCulture)}%) of alignments had paired gene anchors";
            }

            if (alignments.Select(FindSameLocus).FirstOrDefault(r => r is not null) is { } sameLocus)
            {
                return $"Contains selfie, homology, or repeat match ({sameLocus}).";
            }

            double left = ComputeHomologyCongruence(alignments.SelectMany(a => a.Left.Hits)), right = ComputeHomologyCongruence(alignments.SelectMany(a => a.Right.Hits));
            return left < StarMinHomologyCongruence || right < StarMinHomologyCongruence
                ? $"Fails mulitmapper homology congruence (Left: {PerlNumber(left)}, Right: {PerlNumber(right)})"
                : null;
        }

        // contains_selfie_or_homology_region_match, one alignment
        private string? FindSameLocus(StarMappedAlignment alignment)
        {
            foreach (string left in alignment.Left.Hits.Select(h => h.Symbol))
            {
                foreach (string right in alignment.Right.Hits.Select(h => h.Symbol))
                {
                    if (left == right)
                    {
                        return $"selfie: {left}";
                    }

                    double overlap = OverlapOfShorterGene(left, right);
                    if (overlap > StarMaxLocusOverlap)
                    {
                        return $"genes overlap on the genome ({PerlNumber(overlap)} of shorter len): {left}, {right}";
                    }

                    if (FindSimilarRegion(left, alignment.Left.Blocks, right, alignment.Right.Blocks) is { } region)
                    {
                        return $"alignment in seq-similar region between genes: {region}";
                    }
                }
            }

            return null;
        }

        // check_read_alignment_to_seq_similar_region
        private string? FindSimilarRegion(string left, IReadOnlyList<(long Start, long End)> leftBlocks, string right, IReadOnlyList<(long Start, long End)> rightBlocks)
        {
            if (string.CompareOrdinal(left, right) > 0)
            {
                (left, leftBlocks, right, rightBlocks) = (right, rightBlocks, left, leftBlocks);
            }

            if (options.SimilarRegions?.Invoke(left, right) is not { } regions)
            {
                return null;
            }

            return Describe(left, leftBlocks, regions.GeneA) ?? Describe(right, rightBlocks, regions.GeneB);

            string? Describe(string gene, IReadOnlyList<(long Start, long End)> blocks, IReadOnlyList<(long Start, long End)> similar)
            {
                foreach ((long start, long end) in blocks)
                {
                    foreach ((long similarStart, long similarEnd) in similar)
                    {
                        if (start < similarEnd && end > similarStart)
                        {
                            return $"{left}/{right} seq_similar overlap on {gene}: align[{similarStart}-{similarEnd}] overlaps seqSimRegion[{start}-{end}]";
                        }
                    }
                }

                return null;
            }
        }

        // compute_gene_homology_congruence: percentage of the gene pairs that are similar or overlap
        private double ComputeHomologyCongruence(IEnumerable<StarGeneHit> hits)
        {
            string[] symbols = [.. hits.Select(h => h.Symbol).Distinct(StringComparer.Ordinal)];
            int pairs = 0, related = 0;
            for (int i = 0; i < symbols.Length; i++)
            {
                for (int j = i + 1; j < symbols.Length; j++)
                {
                    pairs++;
                    related += AreSimilar(symbols[i], symbols[j]) || Overlap(spans[symbols[i]], spans[symbols[j]]) ? 1 : 0;
                }
            }

            return pairs == 0 ? 100 : (double)related / pairs * 100;
        }

        private bool AreSimilar(string a, string b) => options.AreGenesSimilar is { } similar && (similar(a, b) || similar(b, a));

        // Gene_overlap_check.pm
        private static bool Overlap(GeneSpan a, GeneSpan b) => a.Chromosome == b.Chromosome && a.Start < b.End && a.End > b.Start;

        private double OverlapOfShorterGene(string geneA, string geneB)
        {
            GeneSpan a = spans[geneA], b = spans[geneB];
            return Overlap(a, b)
                ? (double)(Math.Min(a.End, b.End) - Math.Max(a.Start, b.Start) + 1) / (Math.Min(a.End - a.Start, b.End - b.Start) + 1) * 100
                : 0;
        }

        private static string PerlNumber(double value) => value.ToString("G15", CultureInfo.InvariantCulture);
    }

    /// <summary><c>STAR-Fusion.predict</c> and <c>append_breakpoint_junction_info.pl</c>.</summary>
    private sealed class StarFusionEvidence(StarFusionPredictOptions options)
    {
        private readonly Dictionary<(string Left, string Right), GenePair> _pairs = new();
        private readonly HashSet<(string, long, string, string, long, string)> _alignments = new();
        private readonly Dictionary<(string Chromosome, long Position, bool Forward, bool Left), (string Dinucleotide, double Entropy)> _junctionBases = new();

        private sealed class GenePair
        {
            public (string Chromosome, long Position) LastLeft { get; set; }
            public (string Chromosome, long Position) LastRight { get; set; }
            public Dictionary<(BreakpointSide Left, BreakpointSide Right), JunctionEvidence> Junctions { get; } = new();
            public Dictionary<string, ((long Start, long End) Left, (long Start, long End) Right)> Spanning { get; } = new(StringComparer.Ordinal);
        }

        private readonly record struct BreakpointSide(string Chromosome, long Position, bool Forward)
        {
            public override string ToString() => $"{ToText((Chromosome, Position))}:{(Forward ? '+' : '-')}";
        }

        private sealed class JunctionEvidence
        {
            public HashSet<string> Reads { get; } = new(StringComparer.Ordinal);
            public bool AtReferenceJunctions { get; set; }
            public bool LongLeftAnchor { get; set; }
            public bool LongRightAnchor { get; set; }
        }

        private static string ToText((string Chromosome, long Position) side) => side.Chromosome + ":" + side.Position.ToString(CultureInfo.InvariantCulture);

        /// <summary><c>get_chimeric_reads_to_genes</c> for one alignment.</summary>
        public void Add(StarMappedAlignment alignment)
        {
            StarChimericJunction j = alignment.Junction;
            bool isNew = _alignments.Add((j.DonorChromosome, j.DonorStart, j.DonorCigar, j.AcceptorChromosome, j.AcceptorStart, j.AcceptorCigar));
            if (!isNew && options.RemoveDuplicates)
            {
                return;
            }

            // `$read_group =~ /^\D/ && $read_group ne "GRPundef"`
            string readName = j.ReadGroup is { Length: > 0 } group && !char.IsAsciiDigit(group[0]) && group != "GRPundef" ? $"&{group}@{j.ReadName}" : j.ReadName;
            foreach (StarGeneHit donor in alignment.Left.Hits)
            {
                foreach (StarGeneHit acceptor in alignment.Right.Hits)
                {
                    if (donor.Sense != acceptor.Sense)
                    {
                        continue;
                    }

                    if (donor.Sense)
                    {
                        AddPair(readName, j.JunctionType == -1, donor, alignment.Left, acceptor, alignment.Right);
                    }
                    else
                    {
                        AddPair(readName, j.JunctionType == -1, acceptor, alignment.Right, donor, alignment.Left);
                    }
                }
            }
        }

        private void AddPair(string readName, bool spanning, StarGeneHit left, StarSegment leftSegment, StarGeneHit right, StarSegment rightSegment)
        {
            if (!_pairs.TryGetValue((left.Gene, right.Gene), out GenePair? pair))
            {
                pair = new GenePair();
                _pairs.Add((left.Gene, right.Gene), pair);
            }

            pair.LastLeft = (leftSegment.Chromosome, leftSegment.Breakpoint);
            pair.LastRight = (rightSegment.Chromosome, rightSegment.Breakpoint);
            if (spanning)
            {
                pair.Spanning[readName] = ((leftSegment.Blocks[0].Start, leftSegment.Blocks[^1].End), (rightSegment.Blocks[0].Start, rightSegment.Blocks[^1].End));
                return;
            }

            var key = (new BreakpointSide(leftSegment.Chromosome, leftSegment.Breakpoint, left.GeneForward), new BreakpointSide(rightSegment.Chromosome, rightSegment.Breakpoint, right.GeneForward));
            if (!pair.Junctions.TryGetValue(key, out JunctionEvidence? junction))
            {
                junction = new JunctionEvidence();
                pair.Junctions.Add(key, junction);
            }

            junction.Reads.Add(readName);
            junction.AtReferenceJunctions |= left.Delta + right.Delta == 0;
            junction.LongLeftAnchor |= leftSegment.AnchorLength >= StarFusionLongAnchorLength;
            junction.LongRightAnchor |= rightSegment.AnchorLength >= StarFusionLongAnchorLength;
        }

        public IReadOnlyList<FusionCandidate> MakeCandidates()
        {
            var candidates = new List<FusionCandidate>();
            foreach (((string left, string right), GenePair pair) in _pairs)
            {
                if (pair.Junctions.Count == 0)
                {
                    candidates.Add(WithSpanningOnly(left, right, pair));
                }

                candidates.AddRange(pair.Junctions.Select(j => WithJunctionReads(left, right, j.Key.Left, j.Key.Right, j.Value, pair)));
            }

            return [.. candidates
                .OrderByDescending(c => 4L * c.SplitReads5Prime + c.DiscordantMates)
                .ThenByDescending(c => c.LeftBreakpoint, StringComparer.Ordinal).ThenByDescending(c => c.RightBreakpoint, StringComparer.Ordinal)
                .ThenBy(c => c.LeftGene, StringComparer.Ordinal).ThenBy(c => c.RightGene, StringComparer.Ordinal)];
        }

        private FusionCandidate WithSpanningOnly(string left, string right, GenePair pair)
        {
            string? noJunction = options.ReferenceSequence is null ? null : "?";
            return new FusionCandidate(SymbolOf(left), SymbolOf(right), 0, 0, pair.Spanning.Count, LargeAnchorSupport: false,
                LeftBreakpoint: ToText(pair.LastLeft), RightBreakpoint: ToText(pair.LastRight), LeftBreakDinuc: noJunction, RightBreakDinuc: noJunction,
                JunctionReadIds: [], SpanningFragmentIds: [.. pair.Spanning.Keys], LeftGene: left, RightGene: right, NoJunctionReadsIdentified: true);
        }

        private FusionCandidate WithJunctionReads(string left, string right, BreakpointSide leftSide, BreakpointSide rightSide, JunctionEvidence junction, GenePair pair)
        {
            string[] spanning = [.. pair.Spanning
                .Where(s => EndsBefore(leftSide.Position, leftSide.Forward, s.Value.Left) && EndsBefore(rightSide.Position, !rightSide.Forward, s.Value.Right))
                .Select(s => s.Key)];
            (string Dinucleotide, double Entropy)? leftBases = ReadJunctionBases(leftSide, true), rightBases = ReadJunctionBases(rightSide, false);
            return new FusionCandidate(SymbolOf(left), SymbolOf(right), junction.Reads.Count, 0, spanning.Length,
                NonReferenceSplice: !junction.AtReferenceJunctions, LargeAnchorSupport: junction.LongLeftAnchor && junction.LongRightAnchor,
                LeftBreakpoint: leftSide.ToString(), RightBreakpoint: rightSide.ToString(), LeftBreakDinuc: leftBases?.Dinucleotide, RightBreakDinuc: rightBases?.Dinucleotide,
                JunctionReadIds: [.. junction.Reads], SpanningFragmentIds: spanning, LeftGene: left, RightGene: right,
                LeftBreakEntropy: leftBases?.Entropy, RightBreakEntropy: rightBases?.Entropy);
        }

        // spanning_read_consistent_with_LEFT_breakpoint (towardsHigher = strand +) and ..._RIGHT_breakpoint (strand -)
        private bool EndsBefore(long breakpoint, bool towardsHigher, (long Start, long End) span) =>
            towardsHigher ? span.End - options.SpanningFuzz <= breakpoint : span.Start + options.SpanningFuzz >= breakpoint;

        private static string SymbolOf(string gene)
        {
            int caret = gene.IndexOf('^');
            return caret < 0 ? gene : gene[..caret];
        }

        // examine_breakpoint_seq
        private (string Dinucleotide, double Entropy)? ReadJunctionBases(BreakpointSide side, bool left)
        {
            if (options.ReferenceSequence is not { } reference)
            {
                return null;
            }

            var key = (side.Chromosome, side.Position, side.Forward, left);
            if (_junctionBases.TryGetValue(key, out var known))
            {
                return known;
            }

            // 15 exonic and 2 intronic bases in genome order. `samtools faidx` returns nothing for a region that starts at 0 and fails for a negative start.
            bool exonFirst = left == side.Forward;
            long start = exonFirst ? side.Position - StarBreakpointAnchorLength + 1 : side.Position - 2, end = start + StarBreakpointAnchorLength + 1;
            string bases = start < 1 ? string.Empty : reference(side.Chromosome, start, end)
                ?? throw new ArgumentException($"The reference callback does not know the contig {side.Chromosome}.");
            if (bases.Length > end - start + 1)
            {
                throw new ArgumentException($"The reference callback returned {bases.Length} bases for {side.Chromosome}:{start}-{end}.");
            }

            // substr with a negative or too large offset at the end of a contig
            int cut = Math.Min(exonFirst ? StarBreakpointAnchorLength : 2, bases.Length);
            string dinucleotide = exonFirst ? bases[Math.Max(0, bases.Length - 2)..] : bases[..cut], anchor = exonFirst ? bases[..cut] : bases[cut..];
            int[] counts = [.. anchor.GroupBy(c => SequenceCase.ToUpperAscii(c)).Select(g => g.Count())];
            return _junctionBases[key] = (side.Forward ? dinucleotide : SequenceExtensions.ReverseComplementKeepingCase(dinucleotide),
                counts.Length == 0 ? 0 : StatisticsHelper.ShannonIndex(counts) / Math.Log(2));
        }
    }

    #endregion
}
