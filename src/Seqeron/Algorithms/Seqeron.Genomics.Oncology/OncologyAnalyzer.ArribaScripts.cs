using System.Globalization;
using System.Text.RegularExpressions;
using Seqeron.Genomics.Core;
using Seqeron.Genomics.IO;

namespace Seqeron.Genomics.Oncology;

/// <summary>The scripts that Arriba provides for its results, ported from <c>suhrig/arriba</c> v2.5.1 (directory <c>scripts</c>): exon numbers, VCF file, supporting alignments, expression of viruses.</summary>
public static partial class OncologyAnalyzer
{
    #region Arriba: scripts for the results (ONCO-FUSION-001, review 2026-09 B23 WP30 / A3-8)

    // columns of ArribaOutputHeader, and of the table with exon numbers
    private const int ArribaGene1Column = 0, ArribaStrand1Column = 2, ArribaBreakpoint1Column = 4, ArribaSite1Column = 6, ArribaConfidenceColumn = 14, ArribaGeneId1Column = 20, ArribaTranscriptId1Column = 22,
        ArribaDirection1Column = 24, ArribaFusionTranscriptColumn = 27, ArribaExonNumber1Column = 30;

    /// <summary>The lines of <c>fusions.tsv</c> or <c>fusions.discarded.tsv</c>, <see cref="ArribaOutputHeader"/> first, without line breaks: the table that the ports of Arriba's scripts read.</summary>
    /// <param name="run">A finished run.</param>
    /// <param name="discarded">The discarded events instead of the remaining ones.</param>
    public static IReadOnlyList<string> GetArribaOutputLines(ArribaRun run, bool discarded = false) => [ArribaOutputHeader, .. GetArribaOutputRows(run, discarded).Select(row => row.ToString())];

    /// <summary>
    /// <c>annotate_exon_numbers.sh</c>: appends the columns <c>exon_number1</c> and <c>exon_number2</c> with the attribute <c>exon_number</c> of the exon of <c>transcript_id1</c> and <c>transcript_id2</c> in which the breakpoint lies, up to two bases outside of
    /// it included; <c>.</c> stands for none.
    /// </summary>
    /// <remarks>
    /// Two exons of a transcript that both fit (less than five bases apart) are rare; the last one of the file counts here, in the script the last one in the order in which the installed awk visits an array. The script compares positions as text, so that it
    /// misses an exon whose bounds have different numbers of digits (99990 to 100100); here they are compared as numbers. Of several attributes whose names end with
    /// <c>transcript_id</c> the script takes the last one; here the first one counts, as in the table.
    /// </remarks>
    /// <param name="fusions">Lines of <c>fusions.tsv</c> (<see cref="GetArribaOutputLines"/>).</param>
    /// <param name="annotation">Records of the GTF file; only those of the type <c>exon</c> with both attributes count.</param>
    /// <returns>The lines with the two columns.</returns>
    /// <exception cref="ArgumentNullException">An argument is null.</exception>
    /// <exception cref="ArgumentException">A line has less than the 30 columns of the table, or a breakpoint has no position.</exception>
    public static IReadOnlyList<string> AnnotateArribaExonNumbers(IEnumerable<string> fusions, IEnumerable<GffParser.GffRecord> annotation)
    {
        ArgumentNullException.ThrowIfNull(annotation);
        (string header, List<string[]> rows) = ReadArribaTable(fusions);
        HashSet<string> transcripts = [.. rows.SelectMany(row => new[] { row[ArribaTranscriptId1Column], row[ArribaTranscriptId1Column + 1] })];
        ILookup<string, (int Start, int End, string Number)> exons = annotation
            .Where(r => r.Type == "exon" && r.Attributes.ContainsKey("exon_number"))
            .Select(r => (Record: r, TranscriptId: GtfAttribute(r, GtfFeatureNames.Default.TranscriptId)))
            .Where(r => r.TranscriptId is not null && transcripts.Contains(r.TranscriptId))
            .ToLookup(r => r.TranscriptId!, r => (r.Record.Start, r.Record.End, r.Record.Attributes["exon_number"]), StringComparer.Ordinal);

        string ExonNumber(string[] row, int gene)
        {
            int position = SplitArribaBreakpoint(row[ArribaBreakpoint1Column + gene]).Position;
            return exons[row[ArribaTranscriptId1Column + gene]].Where(e => position >= e.Start - 2 && position <= e.End + 2).Select(e => e.Number).LastOrDefault() ?? ".";
        }

        return [header + "\texon_number1\texon_number2", .. rows.Select(row => string.Join('\t', [.. row, ExonNumber(row, 0), ExonNumber(row, 1)]))];
    }

    /// <summary><c>convert_fusions_to_vcf.sh</c> with the sequences of the assembly; see the other overload.</summary>
    /// <param name="writer">Receives the text.</param>
    /// <param name="fusions">Lines of <c>fusions.tsv</c>.</param>
    /// <param name="assembly">Names and sequences of the contigs, in the order of the FASTA file.</param>
    /// <param name="reference">Address of the FASTA file for the line <c>##reference</c>; the script writes <c>file://</c> and the full path.</param>
    /// <exception cref="ArgumentNullException">An argument is null.</exception>
    /// <exception cref="ArgumentException">As for the other overload, or a breakpoint lies outside of its contig.</exception>
    public static void WriteArribaVcf(TextWriter writer, IEnumerable<string> fusions, IEnumerable<(string Name, string Sequence)> assembly, string reference)
    {
        ArgumentNullException.ThrowIfNull(assembly);
        (string Name, string Sequence)[] contigs = [.. assembly];
        Dictionary<string, string> sequences = contigs.DistinctBy(c => c.Name).ToDictionary(c => c.Name, c => c.Sequence, StringComparer.Ordinal);
        WriteArribaVcf(writer, fusions, contigs.Select(c => (c.Name, c.Sequence.Length)), (contig, position) => sequences[contig][position - 1], reference);
    }

    /// <summary>
    /// <c>convert_fusions_to_vcf.sh</c>: writes the fusions as VCF 4.3, two breakend records (<c>1a</c> and <c>1b</c>) for each one, every line with <c>\n</c> at its end. QUAL stands for the confidence (low 0.5, medium 2, high 5); GENE_NAME and GENE_ID are
    /// empty for an intergenic breakpoint; the record has EXON_NUMBER when the table comes from <see cref="AnnotateArribaExonNumbers"/>. ALT contains the non-template bases, i.e. those between two pipes in <c>fusion_transcript</c>.
    /// </summary>
    /// <remarks>
    /// The script complements the non-template bases when gene 1 is transcribed from the reverse strand, for both records. In the record of gene 2 of an inversion they are therefore not on the forward strand, as in the original.
    /// </remarks>
    /// <param name="writer">Receives the text.</param>
    /// <param name="fusions">Lines of <c>fusions.tsv</c> (<see cref="GetArribaOutputLines"/>), or of the table with exon numbers.</param>
    /// <param name="contigs">Names and lengths of the contigs of the assembly in the order of the FASTA index; those of the breakpoints get a header line.</param>
    /// <param name="referenceBase">Base of a contig at a 1-based position.</param>
    /// <param name="reference">Address of the FASTA file for the line <c>##reference</c>; the script writes <c>file://</c> and the full path.</param>
    /// <exception cref="ArgumentNullException">An argument is null.</exception>
    /// <exception cref="ArgumentException">A line has too few columns, a breakpoint has no position, or it lies outside of the contigs.</exception>
    public static void WriteArribaVcf(TextWriter writer, IEnumerable<string> fusions, IEnumerable<(string Name, int Length)> contigs, Func<string, int, char> referenceBase, string reference)
    {
        ArgumentNullException.ThrowIfNull(writer);
        ArgumentNullException.ThrowIfNull(contigs);
        ArgumentNullException.ThrowIfNull(referenceBase);
        ArgumentNullException.ThrowIfNull(reference);
        (string header, List<string[]> rows) = ReadArribaTable(fusions);
        bool hasExonNumbers = header.Contains("exon_number", StringComparison.Ordinal);
        if (hasExonNumbers && rows.Exists(row => row.Length <= ArribaExonNumber1Column + 1))
        {
            throw new ArgumentException("A line of the table has no exon numbers.", nameof(fusions));
        }

        var breakpoints = rows.ConvertAll(row => (First: SplitArribaBreakpoint(row[ArribaBreakpoint1Column]), Second: SplitArribaBreakpoint(row[ArribaBreakpoint1Column + 1])));
        HashSet<string> used = [.. breakpoints.SelectMany(b => new[] { b.First.Contig, b.Second.Contig })];
        (string Name, int Length)[] usedContigs = [.. contigs.Where(c => used.Contains(c.Name))];
        Dictionary<string, int> lengths = usedContigs.DistinctBy(c => c.Name).ToDictionary(c => c.Name, c => c.Length, StringComparer.Ordinal);
        foreach ((string contig, int position) in breakpoints.SelectMany(b => new[] { b.First, b.Second }))
        {
            if (position < 1 || position > lengths.GetValueOrDefault(contig))
            {
                throw new ArgumentException($"The breakpoint {contig}:{position} lies outside of the contigs of the assembly.", nameof(fusions));
            }
        }

        writer.Write("##fileformat=VCFv4.3\n##reference=" + reference + "\n");
        writer.Write(string.Concat(usedContigs.Select(c => string.Create(CultureInfo.InvariantCulture, $"##contig=<ID={c.Name},length={c.Length}>\n"))));
        writer.Write("##FILTER=<ID=PASS,Description=\"All filters passed\">\n"
            + "##INFO=<ID=SVTYPE,Number=1,Type=String,Description=\"Type of structural variant\">\n"
            + "##INFO=<ID=MATEID,Number=.,Type=String,Description=\"ID of mate breakends\">\n"
            + "##INFO=<ID=GENE_NAME,Number=.,Type=String,Description=\"Name of gene hit by breakpoint\">\n"
            + "##INFO=<ID=GENE_ID,Number=.,Type=String,Description=\"ID of gene hit by breakpoint\">\n"
            + (hasExonNumbers ? "##INFO=<ID=EXON_NUMBER,Number=.,Type=Integer,Description=\"Exon hit by breakpoint\">\n" : "")
            + "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n");

        for (int i = 0; i < rows.Count; i++)
        {
            string[] row = rows[i];
            string inserted = ArribaNonTemplateBases(row);
            WriteBreakend(row, i + 1, 0, breakpoints[i].First, breakpoints[i].Second, inserted);
            WriteBreakend(row, i + 1, 1, breakpoints[i].Second, breakpoints[i].First, inserted);
        }

        void WriteBreakend(string[] row, int number, int gene, (string Contig, int Position) breakpoint, (string Contig, int Position) mate, string inserted)
        {
            string referenceAllele = char.ToUpperInvariant(referenceBase(breakpoint.Contig, breakpoint.Position)).ToString();
            string downstream = BreakpointDirection.Downstream.ToString().ToLowerInvariant();
            bool isDownstream = row[ArribaDirection1Column + gene] == downstream;
            // gene 1 is in front of the bases, gene 2 behind them; the text is turned round when the genome runs the other way
            string bases = gene == 0 ? referenceAllele + inserted : inserted + referenceAllele;
            bases = isDownstream == (gene == 1) ? string.Concat(bases.Reverse()) : bases;
            char bracket = row[ArribaDirection1Column + 1 - gene] == downstream ? ']' : '[';
            string joined = string.Create(CultureInfo.InvariantCulture, $"{bracket}{mate.Contig}:{mate.Position}{bracket}");
            bool isIntergenic = row[ArribaSite1Column + gene] == "intergenic";
            string quality = row[ArribaConfidenceColumn] switch { "low" => "0.5", "medium" => "2", "high" => "5", var other => other };
            string exonNumber = hasExonNumbers ? ";EXON_NUMBER=" + Regex.Replace(row[ArribaExonNumber1Column + gene], "^\\.$", "") : "";
            writer.Write(string.Create(CultureInfo.InvariantCulture,
                $"{breakpoint.Contig}\t{breakpoint.Position}\t{number}{"ab"[gene]}\t{referenceAllele}\t{(isDownstream ? bases + joined : joined + bases)}\t{quality}\tPASS\tSVTYPE=BND;MATEID={number}{"ba"[gene]}"
                + $";GENE_NAME={(isIntergenic ? "" : row[ArribaGene1Column + gene])};GENE_ID={(isIntergenic ? "" : row[ArribaGeneId1Column + gene])}{exonNumber}\n"));
        }
    }

    /// <summary>"get bases between two pipes in transcript sequence", "complement bases on reverse strand".</summary>
    private static string ArribaNonTemplateBases(string[] row)
    {
        string[] parts = row[ArribaFusionTranscriptColumn].Split('|');
        string bases = parts.Length < 3 ? "" : parts[^2].ToUpperInvariant();
        bool isReverse = row[ArribaStrand1Column].Split('/') is [_, "-", ..] or ["-"];
        return isReverse ? string.Concat(bases.Select(b => b switch { 'A' => 'T', 'T' => 'A', 'C' => 'G', 'G' => 'C', _ => b })) : bases;
    }

    /// <summary>Header and fields of a table of Arriba; empty lines at the end are left out.</summary>
    private static (string Header, List<string[]> Rows) ReadArribaTable(IEnumerable<string> fusions)
    {
        ArgumentNullException.ThrowIfNull(fusions);
        List<string> lines = [.. fusions];
        while (lines.Count > 0 && lines[^1].Length == 0)
        {
            lines.RemoveAt(lines.Count - 1);
        }

        List<string[]> rows = lines.Skip(1).Select(line => line.Split('\t')).ToList();
        return lines.Count > 0 && rows.TrueForAll(row => row.Length >= ArribaExonNumber1Column)
            ? (lines[0], rows)
            : throw new ArgumentException("The table has no header, or a line has less than the 30 columns of Arriba's table.", nameof(fusions));
    }

    private static (string Contig, int Position) SplitArribaBreakpoint(string breakpoint)
    {
        int colon = breakpoint.LastIndexOf(':');
        return colon >= 0 && int.TryParse(breakpoint.AsSpan(colon + 1), NumberStyles.None, CultureInfo.InvariantCulture, out int position)
            ? (breakpoint[..colon], position)
            : throw new ArgumentException($"The breakpoint '{breakpoint}' has no position.", nameof(breakpoint));
    }

    /// <summary>Bases next to a breakpoint in which <c>extract_fusion-supporting_alignments.sh</c> looks for alignments (<c>SEARCH_WINDOW</c>).</summary>
    private const int ArribaSupportSearchWindow = 1000000;

    /// <summary>
    /// <c>extract_fusion-supporting_alignments.sh</c>: the alignments of the reads of a fusion that overlap the million bases before and behind one of its breakpoints, sorted by position (forward strand first), records that agree in all fields once. The script
    /// writes them to a BAM file for each fusion.
    /// </summary>
    /// <remarks>As in the script a window reaches from the start of the contig to position 2 000 000 when the breakpoint is among the first million bases.</remarks>
    /// <param name="fusion">Row of the table; <see cref="ArribaOutputRow.Breakpoint1"/>, <see cref="ArribaOutputRow.Breakpoint2"/> and <see cref="ArribaOutputRow.ReadIdentifiers"/> are used.</param>
    /// <param name="alignments">Header and records of the alignment file; the order of the contigs is that of the header.</param>
    /// <exception cref="ArgumentNullException">An argument is null.</exception>
    /// <exception cref="ArgumentException">The header has no line for the contig of a breakpoint.</exception>
    public static IReadOnlyList<SequenceIO.SamRecord> GetArribaSupportingAlignments(ArribaOutputRow fusion, (SequenceIO.SamHeader Header, IEnumerable<SequenceIO.SamRecord> Records) alignments)
    {
        ArgumentNullException.ThrowIfNull(fusion);
        ArgumentNullException.ThrowIfNull(alignments.Header);
        ArgumentNullException.ThrowIfNull(alignments.Records);
        List<string> contigs = alignments.Header.GetReferenceSequences().Select(c => c.Name).ToList();
        var windows = new[] { fusion.Breakpoint1, fusion.Breakpoint2 }.Select(SplitArribaBreakpoint).Select(b => (b.Contig, Center: Math.Max(b.Position, ArribaSupportSearchWindow))).ToArray();
        if (Array.Find(windows, w => !contigs.Contains(w.Contig)) is { Contig: { } missing })
        {
            throw new ArgumentException($"The alignments have no contig {missing}.", nameof(alignments));
        }

        HashSet<string> names = [.. fusion.ReadIdentifiers.Split(',')];
        SequenceIO.SamRecord[] ofFusion = [.. alignments.Records.Where(r => names.Contains(r.ReadName))];

        static long End(SequenceIO.SamRecord record) => record.Position - 1 + Math.Max(1, record.Cigar == "*" || (record.Flag & SamUnmappedFlag) != 0 ? 1 : Cigar.ReferenceLength(Cigar.Parse(record.Cigar)));
        IEnumerable<SequenceIO.SamRecord> inWindows = windows.SelectMany(w =>
            ofFusion.Where(r => r.ReferenceName == w.Contig && r.Position <= w.Center + ArribaSupportSearchWindow && End(r) >= w.Center - ArribaSupportSearchWindow));
        return [.. inWindows.DistinctBy(SequenceIO.FormatSamLine, StringComparer.Ordinal).OrderBy(r => contigs.IndexOf(r.ReferenceName)).ThenBy(r => r.Position).ThenBy(r => r.Flag & SamReverseFlag)];
    }

    private const int SamPairedFlag = 0x1, SamProperPairFlag = 0x2, SamUnmappedFlag = 0x4, SamReverseFlag = 0x10;

    /// <summary>Options of <see cref="QuantifyArribaVirusExpression"/>: the environment variables of <c>quantify_virus_expression.sh</c>.</summary>
    /// <param name="ViralContigs"><c>VIRAL_CONTIGS</c>: regular expression for the names of viral contigs.</param>
    /// <param name="KmerLength">Length of the words by which related strains are recognized. (The script reads this value from the variable <c>MAX_LENGTH</c>.)</param>
    /// <param name="MaxSharedKmersPercent">A strain is left out when it shares more than this part (%) of its words with one of higher expression. (Variable <c>MAX_SHARED_KMERS</c>.)</param>
    /// <param name="MinCoveredGenomePercent"><c>MIN_COVERED_GENOME_PCT</c>: more than this part (%) of the genome must be covered.</param>
    /// <param name="MinCoveredGenomeBases"><c>MIN_COVERED_GENOME_BASES</c>: at least so many bases must be covered.</param>
    /// <param name="OtherMappedReads">
    /// Mapped records that are not among the given ones, for the total in RPKM. The script takes them from the BAM index, if there is one, and then reads the viral contigs only.
    /// </param>
    public sealed record ArribaVirusExpressionOptions(
        string ViralContigs = "^[AN]C_", int KmerLength = 12, double MaxSharedKmersPercent = 10, double MinCoveredGenomePercent = 5, double MinCoveredGenomeBases = 100, long OtherMappedReads = 0)
    {
        internal void Check()
        {
            static void NotNegative(double value, string name)
            {
                if (!(value >= 0))
                {
                    throw new ArgumentOutOfRangeException(name, value, $"{name} must be at least 0.");
                }
            }

            ArgumentNullException.ThrowIfNull(ViralContigs);
            if (KmerLength < 1)
            {
                throw new ArgumentException("The word length must be positive.", nameof(KmerLength));
            }

            NotNegative(MaxSharedKmersPercent, nameof(MaxSharedKmersPercent));
            NotNegative(MinCoveredGenomePercent, nameof(MinCoveredGenomePercent));
            NotNegative(MinCoveredGenomeBases, nameof(MinCoveredGenomeBases));
            NotNegative(OtherMappedReads, nameof(OtherMappedReads));
        }
    }

    /// <summary>One line of the result of <c>quantify_virus_expression.sh</c>.</summary>
    /// <param name="Virus"><c>VIRUS</c>: name of the contig.</param>
    /// <param name="GenomeSize"><c>GENOME_SIZE</c>.</param>
    /// <param name="CoveredBases"><c>COVERED_BASES</c>: positions with at least one high-quality alignment.</param>
    /// <param name="HighQualityAlignments"><c>HIGH_QUALITY_ALIGNMENTS</c>.</param>
    /// <param name="Rpkm"><c>RPKM</c>: alignments per 1000 bases of the genome and million mapped reads.</param>
    public sealed record ArribaVirusExpression(string Virus, int GenomeSize, int CoveredBases, int HighQualityAlignments, double Rpkm)
    {
        /// <summary><c>COVERED_GENOME_FRACTION</c>.</summary>
        public double CoveredGenomeFraction => (double)CoveredBases / GenomeSize;

        /// <summary>The line of the file, without line break; numbers have six significant digits, as awk prints them.</summary>
        public override string ToString() => string.Create(CultureInfo.InvariantCulture, $"{Virus}\t{GenomeSize}\t{CoveredBases}\t{AwkNumber(CoveredGenomeFraction)}\t{HighQualityAlignments}\t{AwkNumber(Rpkm)}");
    }

    /// <summary>The first line of the result of <c>quantify_virus_expression.sh</c>.</summary>
    public const string ArribaVirusExpressionHeader = "VIRUS\tGENOME_SIZE\tCOVERED_BASES\tCOVERED_GENOME_FRACTION\tHIGH_QUALITY_ALIGNMENTS\tRPKM";

    // An awk prints an integer in full and other numbers with OFMT, "%.6g".
    private static string AwkNumber(double value) => value == Math.Truncate(value) ? value.ToString("F0", CultureInfo.InvariantCulture) : value.ToString("G6", CultureInfo.InvariantCulture).Replace('E', 'e');

    // TANDEM_REPEAT_REGEX: a pair of bases eight times, each time with at most one base behind it
    [GeneratedRegex("([ACGT]{2}).?(?:\\1.?){6}\\1", RegexOptions.CultureInvariant)]
    private static partial Regex ArribaTandemRepeat();

    /// <summary>
    /// <c>quantify_virus_expression.sh</c>: expression of the viruses whose genomes are among the contigs, highest first. An alignment counts when it covers the whole read (only <c>M</c>, <c>X</c> and <c>N</c> in the CIGAR string), the read has no tandem repeat of a
    /// pair of bases, and both mates form a proper pair. Of related strains, which share reads, the one with the highest expression is reported.
    /// </summary>
    /// <remarks>
    /// The script counts the lines of the header other than <c>@SQ</c> as mapped reads, among them those that samtools adds; here only records count. The difference is that of a few reads in the total; <see cref="ArribaVirusExpressionOptions.OtherMappedReads"/> can make
    /// up for it.
    /// </remarks>
    /// <param name="alignments">Header and records of the alignment file; unmapped records are ignored.</param>
    /// <param name="options">Options; <see langword="null"/> = those of the script.</param>
    /// <exception cref="ArgumentNullException">Header, records or the expression for viral contigs are null.</exception>
    /// <exception cref="ArgumentException">The word length is below 1, the expression for viral contigs is invalid, or a viral alignment refers to a contig that the header does not have.</exception>
    /// <exception cref="ArgumentOutOfRangeException">A threshold is negative or not a number, or <see cref="ArribaVirusExpressionOptions.OtherMappedReads"/> is negative.</exception>
    public static IReadOnlyList<ArribaVirusExpression> QuantifyArribaVirusExpression(
        (SequenceIO.SamHeader Header, IEnumerable<SequenceIO.SamRecord> Records) alignments, ArribaVirusExpressionOptions? options = null)
    {
        ArgumentNullException.ThrowIfNull(alignments.Header);
        ArgumentNullException.ThrowIfNull(alignments.Records);
        options ??= new ArribaVirusExpressionOptions();
        options.Check();

        (string Name, int Length)[] contigs = [.. alignments.Header.GetReferenceSequences()];
        var viruses = contigs.Select((contig, id) => (contig, id)).DistinctBy(c => c.contig.Name).ToDictionary(c => c.contig.Name, c => new VirusCoverage(c.id, c.contig.Name, c.contig.Length), StringComparer.Ordinal);
        var viralContigs = new Regex(options.ViralContigs, RegexOptions.CultureInvariant);
        long mappedReads = options.OtherMappedReads;
        foreach (SequenceIO.SamRecord record in alignments.Records.Where(r => (r.Flag & SamUnmappedFlag) == 0))
        {
            mappedReads++;
            bool isPairedProperly = (record.Flag & SamProperPairFlag) != 0 || (record.Flag & SamPairedFlag) == 0;
            if (isPairedProperly && viralContigs.IsMatch(record.ReferenceName) && record.Cigar.All(c => char.IsAsciiDigit(c) || c is 'N' or 'M' or 'X') && !ArribaTandemRepeat().IsMatch(record.Sequence))
            {
                if (!viruses.TryGetValue(record.ReferenceName, out VirusCoverage? virus))
                {
                    throw new ArgumentException($"The header has no contig {record.ReferenceName}.", nameof(alignments));
                }

                virus.Add(record, options.KmerLength);
            }
        }

        // by expression, the contig that comes first in the header before others with the same one
        VirusCoverage[] expressed = [.. viruses.Values.Where(v => v.Reads > 0 && v.Length > 0).OrderByDescending(v => v.Rpkm(mappedReads)).ThenBy(v => v.Id)];
        return
        [
            .. expressed.Where((virus, rank) => !expressed.Take(rank).Any(other => other.Kmers.Count(virus.Kmers.Contains) > virus.Kmers.Count * options.MaxSharedKmersPercent / 100))
                .Where(v => v.Covered.Count >= options.MinCoveredGenomeBases && (double)v.Covered.Count / v.Length > options.MinCoveredGenomePercent / 100)
                .Select(v => new ArribaVirusExpression(v.Name, v.Length, v.Covered.Count, v.Reads, v.Rpkm(mappedReads)))
                .OrderByDescending(v => double.Parse(AwkNumber(v.Rpkm), CultureInfo.InvariantCulture)).ThenBy(v => v.ToString(), StringComparer.Ordinal), // `sort -k6,6gr`
        ];
    }

    /// <summary>Writes <see cref="ArribaVirusExpressionHeader"/> and the result of <see cref="QuantifyArribaVirusExpression"/>, every line with <c>\n</c> at its end.</summary>
    /// <param name="writer">Receives the text.</param>
    /// <param name="viruses">The lines.</param>
    /// <exception cref="ArgumentNullException">An argument is null.</exception>
    public static void WriteArribaVirusExpression(TextWriter writer, IEnumerable<ArribaVirusExpression> viruses)
    {
        ArgumentNullException.ThrowIfNull(writer);
        ArgumentNullException.ThrowIfNull(viruses);
        writer.Write(string.Concat(viruses.Select(v => v + "\n").Prepend(ArribaVirusExpressionHeader + "\n")));
    }

    /// <summary>What is counted for a virus.</summary>
    private sealed class VirusCoverage(int id, string name, int length)
    {
        public int Id => id;

        public string Name => name;

        public int Length => length;

        public int Reads { get; private set; }

        public HashSet<string> Kmers { get; } = new(StringComparer.Ordinal);

        public HashSet<long> Covered { get; } = [];

        public double Rpkm(long mappedReads) => 1000000000.0 * Reads / length / mappedReads;

        public void Add(SequenceIO.SamRecord record, int kmerLength)
        {
            Reads++;
            for (int i = 0; i + kmerLength < record.Sequence.Length; i++) // the script leaves out the last word of a read
            {
                Kmers.Add(record.Sequence.Substring(i, kmerLength));
            }

            long position = record.Position;
            foreach (CigarOperation operation in Cigar.Parse(record.Cigar))
            {
                if (operation.Operation != 'N')
                {
                    Covered.UnionWith(Enumerable.Range(0, operation.Length).Select(i => position + i));
                }

                position += operation.Length;
            }
        }
    }

    #endregion
}
