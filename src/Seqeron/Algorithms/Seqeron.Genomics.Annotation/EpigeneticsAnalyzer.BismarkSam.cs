using System.Globalization;
using System.Text;
using Seqeron.Genomics.Core;
using Seqeron.Genomics.Infrastructure;

namespace Seqeron.Genomics.Annotation;

// EPIGEN-BISULF-001 (audit R5-A1) — the main outputs of the `bismark` script: the SAM text (header, FLAG / TLEN rules, NM:i MD:Z XM:Z XR:Z XG:Z [XA:Z XB:Z] [RG:Z] [YS:Z] tags)
// and the "Final Alignment report" text (_SE_report.txt / _PE_report.txt). Reference implementation: Bismark v0.24.2 `bismark`
// (subs single_end_SAM_output, paired_end_SAM_output, generate_SAM_header, methylation_call, extract_corresponding_genomic_sequence_*,
// print_final_analysis_report_single_end / _paired_ends, process_command_line for the aligner option string), run as oracle on the 300-read / 359-pair corpus.
public static partial class EpigeneticsAnalyzer
{
    #region Types

    /// <summary>
    /// Options of <see cref="FormatBismarkSam(BisulfiteGenome, IReadOnlyList{BisulfiteReadAlignment}, BismarkSamOptions?)"/> (the SAM-related flags of <c>bismark</c>).
    /// </summary>
    public sealed record BismarkSamOptions
    {
        /// <summary>The arguments printed after <c>bismark </c> in the <c>@PG ... CL:"bismark &lt;this&gt;"</c> header line (the command line is not known to the library).</summary>
        public string CommandLine { get; init; } = string.Empty;

        /// <summary><c>--sam-no-hd</c>: write no header lines.</summary>
        public bool NoHeader { get; init; }

        /// <summary>
        /// <c>--non_bs_mm</c>: add <c>XA:Z</c> (single-end; mate 1 and <c>XB:Z</c> of mate 2 for pairs), the number of non-bisulfite mismatches
        /// (<see cref="BisulfiteReadAlignment.NonBisulfiteMismatches"/>); not available for <see cref="BisulfiteAlignmentOptions.Local"/> alignments, as in Bismark.
        /// </summary>
        public bool NonBisulfiteMismatchTags { get; init; }

        /// <summary><c>--rg_tag</c>: add the <c>RG:Z</c> tag and the <c>@RG</c> header line (also implied by <see cref="ReadGroupId"/> / <see cref="ReadGroupSample"/>).</summary>
        public bool ReadGroup { get; init; }

        /// <summary><c>--rg_id</c> (default <c>SAMPLE</c>).</summary>
        public string? ReadGroupId { get; init; }

        /// <summary><c>--rg_sample</c> (default <c>SAMPLE</c>; Bismark requires <see cref="ReadGroupId"/> with it).</summary>
        public string? ReadGroupSample { get; init; }

        /// <summary><c>--strandID</c> (paired-end): add <c>YS:Z</c> with the strand of the pair (OT, CTOT, CTOB, OB).</summary>
        public bool StrandId { get; init; }

        /// <summary><c>--old_flag</c> (paired-end): the FLAG values of Bismark up to v0.8.2 (67 / 131 / 115 / 179) and <c>/1</c> <c>/2</c> appended to the read names; needs <c>--no_dovetail</c> (<see cref="BisulfiteAlignmentOptions.Dovetail"/> false).</summary>
        public bool OldFlag { get; init; }

        /// <summary>The alignment options of the run (used for <see cref="BisulfiteAlignmentOptions.Dovetail"/> in the TLEN rule); <c>null</c> = defaults.</summary>
        public BisulfiteAlignmentOptions? Alignment { get; init; }
    }

    /// <summary>Options of <see cref="FormatBismarkAlignmentReport(BisulfiteGenome, IReadOnlyList{BisulfiteReadAlignment}, BismarkReportOptions?)"/>.</summary>
    public sealed record BismarkReportOptions
    {
        /// <summary>The input file name printed in the first line (the read file; for pairs mate 1).</summary>
        public string InputFile { get; init; } = string.Empty;

        /// <summary>The mate 2 file of a paired-end run (printed as <c>&lt;1&gt; and &lt;2&gt;</c>).</summary>
        public string InputFile2 { get; init; } = string.Empty;

        /// <summary>The genome folder printed in the line "Bismark was run with Bowtie 2 against the bisulfite genome of ...".</summary>
        public string GenomeFolder { get; init; } = string.Empty;

        /// <summary>The alignment options of the run (library type, score function, gap penalties, quality encoding, fragment limits); <c>null</c> = defaults.</summary>
        public BisulfiteAlignmentOptions? Alignment { get; init; }

        /// <summary>
        /// The Bowtie 2 option string printed in the report; <c>null</c> = derived from <see cref="Alignment"/> (<see cref="BismarkAlignerOptions"/>).
        /// </summary>
        public string? AlignerOptions { get; init; }

        /// <summary>FASTA input (<c>-f</c> instead of <c>-q</c> in the option string).</summary>
        public bool FastA { get; init; }

        /// <summary>The run time printed in the last line (<c>Bismark completed in 0d 0h 0m Ns</c>), whole seconds.</summary>
        public long ElapsedSeconds { get; init; }
    }

    #endregion

    #region SAM text

    /// <summary>
    /// The SAM text of <c>bismark --sam</c> for single-end alignments: header (<c>@HD</c>, <c>@SQ</c> per chromosome in genome order, optional <c>@RG</c>, <c>@PG</c>) and one record per
    /// <see cref="BisulfiteAlignmentStatus.Unique"/> alignment (<c>FLAG</c> 0 / 16, <c>MAPQ</c> of Bismark's <c>calc_mapq</c>, the read and its qualities as aligned to the forward strand,
    /// tags <c>NM:i MD:Z XM:Z XR:Z XG:Z</c> [<c>XA:Z</c>] [<c>RG:Z</c>]).
    /// </summary>
    /// <param name="genome">The genome the reads were aligned to.</param>
    /// <param name="alignments">Alignments from <see cref="AlignBisulfiteReads"/>; reads that are not unique are not written (they go to the <c>--un</c> / <c>--ambiguous</c> files).</param>
    /// <param name="options">SAM options; <c>null</c> = defaults.</param>
    /// <returns>The lines without line terminators, header first.</returns>
    /// <remarks>
    /// <para>
    /// A literal port of <c>single_end_SAM_output</c>: <c>XM:Z</c> is the <c>methylation_call</c> string (including <c>U</c>/<c>u</c> for a context that touches an <c>N</c> or an inserted / clipped base),
    /// <c>NM:i</c> the mismatches of the read against the unconverted genome (an inserted or clipped base counts, <c>X</c> being the reference there) plus the deleted bases, <c>MD:Z</c> the SAM
    /// MD string of the same comparison (Bismark's hand-written deletion code gives the SAM-specification MD in 60 000 random gapped cases, so the specification algorithm is used), <c>XR/XG</c> the read and
    /// genome conversion. Reads without qualities (FASTA) get <c>I</c> throughout. The read name has spaces and tabs replaced by underscores.
    /// </para>
    /// </remarks>
    /// <exception cref="ArgumentNullException">An argument is null.</exception>
    /// <exception cref="ArgumentException">Inconsistent options (read-group sample without id, <c>XA</c> for a local alignment).</exception>
    public static IReadOnlyList<string> FormatBismarkSam(
        BisulfiteGenome genome, IReadOnlyList<BisulfiteReadAlignment> alignments, BismarkSamOptions? options = null)
    {
        ArgumentNullException.ThrowIfNull(genome);
        ArgumentNullException.ThrowIfNull(alignments);
        options ??= new BismarkSamOptions();
        var (readGroupId, readGroupSample) = ResolveReadGroup(options);
        var lines = new List<string>();
        if (!options.NoHeader)
            AppendSamHeader(lines, genome, options, readGroupId, readGroupSample);

        foreach (var a in alignments)
        {
            if (a.Status != BisulfiteAlignmentStatus.Unique || a.Read is not { } read || a.Chromosome is null || a.Strand is not { } strand)
                continue;
            var mate = BuildMate(genome.GetChromosome(a.Chromosome), strand, a.Position, a.Cigar!, read, genome.Slam);
            lines.Add(SingleEndRecord(a, mate, options, readGroupId));
        }

        return lines;
    }

    /// <summary>The paired-end form of <see cref="FormatBismarkSam(BisulfiteGenome, IReadOnlyList{BisulfiteReadAlignment}, BismarkSamOptions?)"/> (<c>paired_end_SAM_output</c>): two records per unique pair,
    /// <c>FLAG</c> 99 / 147 / 83 / 163 (67 / 131 / 115 / 179 with <see cref="BismarkSamOptions.OldFlag"/>), <c>RNEXT</c> <c>=</c>, <c>PNEXT</c> and <c>TLEN</c> by the script's rules.</summary>
    /// <param name="genome">The genome the pairs were aligned to.</param>
    /// <param name="alignments">Alignments from <see cref="AlignBisulfiteReadPairs"/>.</param>
    /// <param name="options">SAM options; <c>null</c> = defaults.</param>
    public static IReadOnlyList<string> FormatBismarkSam(
        BisulfiteGenome genome, IReadOnlyList<BisulfitePairAlignment> alignments, BismarkSamOptions? options = null)
    {
        ArgumentNullException.ThrowIfNull(genome);
        ArgumentNullException.ThrowIfNull(alignments);
        options ??= new BismarkSamOptions();
        var (readGroupId, readGroupSample) = ResolveReadGroup(options);
        bool dovetail = (options.Alignment ?? new BisulfiteAlignmentOptions()).Dovetail;
        if (options.OldFlag && dovetail)
            throw new ArgumentException("The option '--old_flag' may only be used without --dovetail (BisulfiteAlignmentOptions.Dovetail = false).", nameof(options));
        var lines = new List<string>();
        if (!options.NoHeader)
            AppendSamHeader(lines, genome, options, readGroupId, readGroupSample);

        foreach (var a in alignments)
        {
            if (a.Status != BisulfiteAlignmentStatus.Unique || a.Read1 is not { } read1 || a.Read2 is not { } read2 || a.Chromosome is null || a.Strand is not { } strand)
                continue;
            string chromosome = genome.GetChromosome(a.Chromosome);
            var mate1 = BuildMate(chromosome, strand, a.Position1, a.Cigar1!, read1, genome.Slam);
            var mate2 = BuildMate(chromosome, MateTwoStrand(strand), a.Position2, a.Cigar2!, read2, genome.Slam);
            AppendPairRecords(lines, a, mate1, mate2, options, readGroupId, dovetail);
        }

        return lines;
    }

    /// <summary>
    /// The BAM file <c>bismark --bam</c> writes (<c>samtools view -bSh</c> over the SAM of <see cref="FormatBismarkSam(BisulfiteGenome, IReadOnlyList{BisulfiteReadAlignment}, BismarkSamOptions?)"/>):
    /// the same records and header, binary-encoded by <see cref="BamWriter"/>. The uncompressed content equals what samtools makes of the SAM text; the compressed bytes depend on the deflate implementation.
    /// </summary>
    /// <param name="genome">The genome the reads were aligned to.</param>
    /// <param name="alignments">Alignments from <see cref="AlignBisulfiteReads"/>.</param>
    /// <param name="options">SAM options; <c>null</c> = defaults. <see cref="BismarkSamOptions.NoHeader"/> is refused: a BAM needs the <c>@SQ</c> lines (samtools fails the same way).</param>
    /// <param name="level">The deflate level of the BGZF blocks.</param>
    /// <exception cref="ArgumentException">The options ask for no header.</exception>
    public static byte[] FormatBismarkBam(
        BisulfiteGenome genome, IReadOnlyList<BisulfiteReadAlignment> alignments, BismarkSamOptions? options = null,
        System.IO.Compression.CompressionLevel level = System.IO.Compression.CompressionLevel.Optimal)
    {
        RequireBamHeader(options);
        return BamWriter.FromSamLines(FormatBismarkSam(genome, alignments, options), level);
    }

    /// <summary>The paired-end form of <see cref="FormatBismarkBam(BisulfiteGenome, IReadOnlyList{BisulfiteReadAlignment}, BismarkSamOptions?, System.IO.Compression.CompressionLevel)"/>.</summary>
    public static byte[] FormatBismarkBam(
        BisulfiteGenome genome, IReadOnlyList<BisulfitePairAlignment> alignments, BismarkSamOptions? options = null,
        System.IO.Compression.CompressionLevel level = System.IO.Compression.CompressionLevel.Optimal)
    {
        RequireBamHeader(options);
        return BamWriter.FromSamLines(FormatBismarkSam(genome, alignments, options), level);
    }

    private static void RequireBamHeader(BismarkSamOptions? options)
    {
        if (options?.NoHeader == true)
            throw new ArgumentException("A BAM file needs its header: --sam-no-hd cannot be combined with --bam.", nameof(options));
    }

    private static (string Id, string Sample) ResolveReadGroup(BismarkSamOptions options)
    {
        if (options.ReadGroupSample is not null && options.ReadGroupId is null)
            throw new ArgumentException("--rg_sample cannot be specified without --rg_id.", nameof(options));
        return (options.ReadGroupId ?? "SAMPLE", options.ReadGroupSample ?? "SAMPLE");
    }

    private static bool HasReadGroup(BismarkSamOptions options) => options.ReadGroup || options.ReadGroupId is not null;

    private static void AppendSamHeader(List<string> lines, BisulfiteGenome genome, BismarkSamOptions options, string readGroupId, string readGroupSample)
    {
        lines.Add("@HD\tVN:1.0\tSO:unsorted");
        foreach (var name in genome.ChromosomeNames)
            lines.Add($"@SQ\tSN:{name}\tLN:{genome.GetChromosome(name).Length.ToString(CultureInfo.InvariantCulture)}");
        if (HasReadGroup(options))
            lines.Add($"@RG\tPL:ILLUMINA\tID:{readGroupId}\tSM:{readGroupSample}");
        lines.Add($"@PG\tID:Bismark\tVN:{BismarkVersion}\tCL:\"bismark {options.CommandLine}\"");
    }

    /// <summary>The Bismark release the ports follow.</summary>
    private const string BismarkVersion = "v0.24.2";

    // The strand of mate 2 of a pair in the terms of a single read: mate 2 is read from the opposite strand (OT pair: mate 2 behaves like a CTOT read).
    private static BisulfiteStrand MateTwoStrand(BisulfiteStrand pair) => pair switch
    {
        BisulfiteStrand.OT => BisulfiteStrand.CTOT,
        BisulfiteStrand.OB => BisulfiteStrand.CTOB,
        BisulfiteStrand.CTOT => BisulfiteStrand.OT,
        _ => BisulfiteStrand.OB,
    };

    private static string SamName(string name) => System.Text.RegularExpressions.Regex.Replace(name, "[ \t]+", "_");

    private static string SingleEndRecord(BisulfiteReadAlignment a, MateSam mate, BismarkSamOptions options, string readGroupId)
    {
        var fields = new List<string>
        {
            SamName(a.ReadName), mate.Strand switch { BisulfiteStrand.OB or BisulfiteStrand.CTOB => "16", _ => "0" }, a.Chromosome!,
            (a.Position + 1).ToString(CultureInfo.InvariantCulture), a.Mapq.ToString(CultureInfo.InvariantCulture), a.Cigar!, "*", "0", "0", mate.Sequence, mate.Qualities,
            mate.Nm, mate.Md, mate.Xm, mate.Xr, mate.Xg,
        };
        if (options.NonBisulfiteMismatchTags)
            fields.Add("XA:Z:" + RequireMismatchCount(a.NonBisulfiteMismatches, a.ReadName));
        if (HasReadGroup(options))
            fields.Add("RG:Z:" + readGroupId);
        return string.Join('\t', fields);
    }

    private static string RequireMismatchCount(int? count, string name) =>
        (count ?? throw new ArgumentException($"The non-bisulfite mismatch count of '{name}' is not available (--non_bs_mm needs end-to-end alignments).", nameof(count))).ToString(CultureInfo.InvariantCulture);

    private static void AppendPairRecords(
        List<string> lines, BisulfitePairAlignment a, MateSam mate1, MateSam mate2, BismarkSamOptions options, string readGroupId, bool dovetail)
    {
        int index = a.Strand!.Value switch { BisulfiteStrand.OT => 0, BisulfiteStrand.CTOB => 1, BisulfiteStrand.CTOT => 2, _ => 3 };
        int flag1, flag2;
        if (!options.OldFlag)
            (flag1, flag2) = index switch { 0 => (99, 147), 1 => (163, 83), 2 => (147, 99), _ => (83, 163) };
        else
            (flag1, flag2) = index switch { 0 => (67, 131), 1 => (115, 179), 2 => (67, 131), _ => (115, 179) };

        // 1-based start and 1-based inclusive end of each mate (Bismark's position and end_position).
        long start1 = a.Position1 + 1, start2 = a.Position2 + 1, end1 = a.ReferenceEnd1, end2 = a.ReferenceEnd2;
        long tlen1 = 0, tlen2 = 0;
        if (start1 <= start2)
        {
            if (end2 >= end1)
            {
                if (flag1 == 83 && dovetail)
                {
                    tlen1 = start1 - end2 - 1;
                    tlen2 = end2 - start1 + 1;
                }
                else
                {
                    tlen1 = end2 - start1 + 1;
                    tlen2 = start1 - end2 - 1;
                }
            }
            else
            {
                tlen1 = end1 - start1 + 1;
                tlen2 = -(end1 - start1 + 1);
            }
        }
        else
        {
            if (end1 >= end2)
            {
                if (flag1 == 99 && dovetail)
                {
                    tlen1 = end1 - start2 + 1;
                    tlen2 = start2 - end1 - 1;
                }
                else
                {
                    tlen2 = end1 - start2 + 1;
                    tlen1 = start2 - end1 - 1;
                }
            }
            else
            {
                tlen1 = -(end2 - start2 + 1);
                tlen2 = end2 - start2 + 1;
            }
        }

        string id = SamName(a.PairName);
        string id1 = options.OldFlag ? id + "/1" : id;
        string id2 = options.OldFlag ? id + "/2" : id;
        lines.Add(PairRecord(id1, flag1, a.Chromosome!, start1, a.Mapq, a.Cigar1!, start2, tlen1, mate1, a.NonBisulfiteMismatches1, "XA", options, readGroupId, a.Strand.Value));
        lines.Add(PairRecord(id2, flag2, a.Chromosome!, start2, a.Mapq, a.Cigar2!, start1, tlen2, mate2, a.NonBisulfiteMismatches2, "XB", options, readGroupId, a.Strand.Value));
    }

    private static string PairRecord(
        string id, int flag, string chromosome, long start, int mapq, string cigar, long mateStart, long templateLength, MateSam mate,
        int? mismatches, string mismatchTag, BismarkSamOptions options, string readGroupId, BisulfiteStrand pairStrand)
    {
        var fields = new List<string>
        {
            id, flag.ToString(CultureInfo.InvariantCulture), chromosome, start.ToString(CultureInfo.InvariantCulture), mapq.ToString(CultureInfo.InvariantCulture), cigar, "=",
            mateStart.ToString(CultureInfo.InvariantCulture), templateLength.ToString(CultureInfo.InvariantCulture), mate.Sequence, mate.Qualities,
            mate.Nm, mate.Md, mate.Xm, mate.Xr, mate.Xg,
        };
        if (options.NonBisulfiteMismatchTags)
        {
            fields.Add($"{mismatchTag}:Z:" + RequireMismatchCount(mismatches, id));
            if (HasReadGroup(options))
                fields.Add("RG:Z:" + readGroupId);
        }
        else
        {
            if (HasReadGroup(options))
                fields.Add("RG:Z:" + readGroupId);
            if (options.StrandId)
                fields.Add("YS:Z:" + pairStrand);
        }

        return string.Join('\t', fields);
    }

    #endregion

    #region One mate: genomic sequence, methylation call, NM / MD

    /// <summary>The computed fields of one SAM record that depend on the genome.</summary>
    private readonly record struct MateSam(
        BisulfiteStrand Strand, string Sequence, string Qualities, string Nm, string Md, string Xm, string Xr, string Xg, int[] Counts);

    // Genomic string of one aligned read in the form of extract_corresponding_genomic_sequence_*: the reference bases of the M columns, 'X' for inserted / soft-clipped columns, nothing for D;
    // the two flanking bases on either side (the script appends / prepends only the side the strand needs), the reference with deleted bases (for MD) and the deleted-base count.
    // ReferencePositions: the 0-based chromosome position of every aligned (read) column, -1 for an inserted / soft-clipped column.
    // This is the one read-aligned pseudo-genome of Bismark's methylation_call: the SAM writer (BuildMate) and the extractor (CallsOfGappedRead) both read it.
    private readonly record struct AlignedGenomic(string Aligned, string Left, string Right, string WithDeletions, int Deleted, int[] ReferencePositions);

    // Reference base of the pseudo-genome: upper case, 'N' beyond the chromosome (Bismark drops such a read; the callers that reach this point with one see N).
    private static char PseudoGenomeBase(string chromosome, long position) =>
        position >= 0 && position < chromosome.Length ? SequenceCase.ToUpperAscii(chromosome[(int)position]) : 'N';

    private static AlignedGenomic ExtractAlignedGenomic(string chromosome, int position, IReadOnlyList<CigarOperation> operations)
    {
        var aligned = new StringBuilder();
        var withDeletions = new StringBuilder();
        var referencePositions = new List<int>();
        int pos = position, deleted = 0;
        foreach (var op in operations)
        {
            switch (op.Operation)
            {
                case 'M':
                    for (int k = 0; k < op.Length; k++, pos++)
                    {
                        char b = PseudoGenomeBase(chromosome, pos);
                        aligned.Append(b);
                        withDeletions.Append(b);
                        referencePositions.Add(pos);
                    }

                    break;
                case 'I':
                case 'S':
                    aligned.Append('X', op.Length);
                    withDeletions.Append('X', op.Length);
                    referencePositions.AddRange(Enumerable.Repeat(-1, op.Length));
                    break;
                case 'D':
                    for (int k = 0; k < op.Length; k++, pos++)
                        withDeletions.Append(PseudoGenomeBase(chromosome, pos));
                    deleted += op.Length;
                    break;
                default:
                    throw new ArgumentException($"The CIGAR contains an operation other than M, I, D or S: '{op.Operation}'.", nameof(operations));
            }
        }

        // Context bases beyond a chromosome end do not exist; Bismark drops such a read, the callers that reach this point with one see them as N.
        string left = new string(Enumerable.Range(position - 2, 2).Select(p => PseudoGenomeBase(chromosome, p)).ToArray());
        string right = new string(Enumerable.Range(pos, 2).Select(p => PseudoGenomeBase(chromosome, p)).ToArray());
        return new AlignedGenomic(aligned.ToString(), left, right, withDeletions.ToString(), deleted, [.. referencePositions]);
    }

    private static IReadOnlyList<CigarOperation> GappedOperations(string? cigar, int readLength)
    {
        if (cigar is null)
            return [new CigarOperation(readLength, 'M')];
        var parsed = ParseCigar(cigar, readLength, nameof(cigar));
        return parsed.Select(o => new CigarOperation(o.Count, o.Op)).ToList();
    }

    private static bool IsMinusStrand(BisulfiteStrand strand) => strand is BisulfiteStrand.OB or BisulfiteStrand.CTOT;

    private static bool IsCtRead(BisulfiteStrand strand) => strand is BisulfiteStrand.OT or BisulfiteStrand.OB;

    private static string BismarkConversions(BisulfiteStrand strand, out string genomeConversion)
    {
        genomeConversion = strand is BisulfiteStrand.OT or BisulfiteStrand.CTOT ? "CT" : "GA";
        return IsCtRead(strand) ? "CT" : "GA";
    }

    private static MateSam BuildMate(string chromosome, BisulfiteStrand strand, int position, string cigar, BisulfiteRead read, bool slam = false)
    {
        string forwardRead = read.Sequence;
        var operations = GappedOperations(cigar, forwardRead.Length);
        var genomic = ExtractAlignedGenomic(chromosome, position, operations);

        // The read as sequenced and the genomic string with two context bases as the script sees them (read orientation).
        bool minus = IsMinusStrand(strand);
        string sequenced = minus ? SequenceExtensions.ReverseComplementAcgt(forwardRead) : forwardRead;
        string unmodified = strand switch
        {
            BisulfiteStrand.OT => genomic.Aligned + genomic.Right,
            BisulfiteStrand.OB => SequenceExtensions.ReverseComplementAcgt(genomic.Left + genomic.Aligned),
            BisulfiteStrand.CTOT => SequenceExtensions.ReverseComplementAcgt(genomic.Aligned + genomic.Right),
            _ => genomic.Left + genomic.Aligned,
        };

        var (call, counts) = slam ? SlamMethylationCall(sequenced, unmodified, IsCtRead(strand)) : BismarkMethylationCall(sequenced, unmodified, IsCtRead(strand));
        string xm = minus ? SequenceExtensions.ReverseSequence(call) : call;
        string xr = BismarkConversions(strand, out string xg);

        string qualities = read.Qualities ?? new string('I', forwardRead.Length);
        // the aligned genomic string has one column per M, I and S base, so it is as long as the read (the canonical Hamming distance requires equal lengths)
        int nm = SequenceExtensions.HammingDistance(forwardRead.AsSpan(), genomic.Aligned.AsSpan()) + genomic.Deleted;
        string md = SamMdString(forwardRead, genomic.Aligned, operations, genomic.WithDeletions);
        return new MateSam(strand, forwardRead, qualities, "NM:i:" + nm.ToString(CultureInfo.InvariantCulture), "MD:Z:" + md, "XM:Z:" + xm, "XR:Z:" + xr, "XG:Z:" + xg, counts);
    }

    // MD:Z of Bismark's make_mismatch_string: matching columns are counted, a mismatching M column writes the count and the reference base (columns of an inserted or clipped base have no reference and
    // are skipped), a deletion writes the count, '^' and the deleted reference bases. The hand-written deletion code of the script equals this specification algorithm in 60 000 random gapped cases.
    private static string SamMdString(string read, string aligned, IReadOnlyList<CigarOperation> operations, string withDeletions)
    {
        var md = new StringBuilder();
        int matches = 0, readIndex = 0, withDeletionsIndex = 0;
        foreach (var op in operations)
        {
            switch (op.Operation)
            {
                case 'M':
                    for (int k = 0; k < op.Length; k++, readIndex++, withDeletionsIndex++)
                    {
                        if (read[readIndex] == aligned[readIndex])
                            matches++;
                        else
                        {
                            md.Append(matches.ToString(CultureInfo.InvariantCulture)).Append(aligned[readIndex]);
                            matches = 0;
                        }
                    }

                    break;
                case 'I':
                case 'S':
                    readIndex += op.Length;
                    withDeletionsIndex += op.Length;
                    break;
                default: // D
                    md.Append(matches.ToString(CultureInfo.InvariantCulture)).Append('^').Append(withDeletions, withDeletionsIndex, op.Length);
                    matches = 0;
                    withDeletionsIndex += op.Length;
                    break;
            }
        }

        return md.Append(matches.ToString(CultureInfo.InvariantCulture)).ToString();
    }

    // Bismark's methylation_call: the read as sequenced against the genomic string of the same orientation (read length + 2 context bases: after the read for a CT read, before it for a GA read).
    // Counts: methylated CpG, CHG, CHH, unknown; unmethylated CpG, CHG, CHH, unknown.
    private static (string Call, int[] Counts) BismarkMethylationCall(string read, string genomic, bool ctRead)
    {
        var counts = new int[8];
        var call = new char[read.Length];
        for (int i = 0; i < read.Length; i++)
        {
            char s = read[i];
            if (ctRead)
            {
                char g = genomic[i];
                bool methylated = s == g;
                if (g != 'C' || (!methylated && s != 'T'))
                {
                    call[i] = '.';
                    continue;
                }

                call[i] = ClassifyDownstream(genomic[i + 1], genomic[i + 2], 'G', methylated, counts);
            }
            else
            {
                char g = genomic[i + 2];
                bool methylated = s == g;
                if (g != 'G' || (!methylated && s != 'A'))
                {
                    call[i] = '.';
                    continue;
                }

                call[i] = ClassifyDownstream(genomic[i + 1], genomic[i], 'C', methylated, counts);
            }
        }

        return (new string(call), counts);
    }

    // Bismark's methylation_call_slam (--slam): not cytosines but the T of the read's strand are counted. A T that stayed T is 'z' ("not newly synthesized", counted as unmethylated CpG), a T read as C is 'Z'
    // (counted as methylated CpG); every other column is '.'. For a GA read the same on the A of the genomic string (read as G); the two context bases are not used.
    private static (string Call, int[] Counts) SlamMethylationCall(string read, string genomic, bool ctRead)
    {
        var counts = new int[8];
        var call = new char[read.Length];
        char reference = ctRead ? 'T' : 'A', changed = ctRead ? 'C' : 'G';
        for (int i = 0; i < read.Length; i++)
        {
            char g = genomic[ctRead ? i : i + 2];
            if (g != reference)
            {
                call[i] = '.';
            }
            else if (read[i] == g)
            {
                call[i] = 'z';
                counts[4]++;
            }
            else if (read[i] == changed)
            {
                call[i] = 'Z';
                counts[0]++;
            }
            else
            {
                call[i] = '.';
            }
        }

        return (new string(call), counts);
    }

    // The first / second context base after the cytosine on its strand (partner 'G' for a C on the read's strand, 'C' for the G of the opposite strand): CpG when the first is the partner, CHG when the second is,
    // otherwise CHH; an 'N' or 'X' (an inserted or clipped base) in either position makes the context unknown (U / u).
    private static char ClassifyDownstream(char first, char second, char partner, bool methylated, int[] counts)
    {
        int context = (int)BismarkContextOf(first, second, partner);
        char upper = "ZXHU"[context];
        counts[(methylated ? 0 : 4) + context]++;
        return methylated ? upper : char.ToLowerInvariant(upper);
    }

    // The context order of the methylation_call counts (CpG, CHG, CHH, unknown).
    private enum BismarkContext { CpG = 0, CHG = 1, CHH = 2, Unknown = 3 }

    // Bismark's methylation_call context rule, the one classifier of the SAM writer and of the extractor of gapped reads: the partner base next to the cytosine is CpG, an 'N' / 'X' (an inserted or clipped
    // base) in either position makes the context unknown, the partner in the second position is CHG, anything else CHH.
    private static BismarkContext BismarkContextOf(char first, char second, char partner)
    {
        if (first == partner)
            return BismarkContext.CpG;
        if (first is 'N' or 'X')
            return BismarkContext.Unknown;
        if (second == partner)
            return BismarkContext.CHG;
        return second is 'N' or 'X' ? BismarkContext.Unknown : BismarkContext.CHH;
    }

    #endregion
}
