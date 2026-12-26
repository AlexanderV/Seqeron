using System.Globalization;
using System.Text;
using Seqeron.Genomics.IO;

namespace Seqeron.Genomics.Oncology;

public static partial class OncologyAnalyzer
{
    #region Protein domains retained in a fusion (ONCO-FUSION-003, Arriba retained_protein_domains)

    // Port of load_protein_domains / annotate_retained_protein_domains (suhrig/arriba v2.5.1, source/annotate_protein_domains.cpp) and of
    // the retained_protein_domains column of write_fusions_to_file (source/output_fusions.cpp). The domain records are supplied by the
    // caller, e.g. database/protein_domains_hg38_GRCh38_v2.5.1.gff3 of the Arriba release (Pfam domains projected on the genome).

    /// <summary>One genomic segment of a protein domain (a domain that spans several exons has several segments).</summary>
    /// <param name="Name">Domain name in Arriba's output spelling: blanks, commas, pipes, control and non-ASCII bytes are <c>_</c>.</param>
    /// <param name="Gene">Gene the domain belongs to.</param>
    /// <param name="Chromosome">Contig as written in the domain file.</param>
    /// <param name="Start">1-based first base.</param>
    /// <param name="End">1-based last base (inclusive).</param>
    public readonly record struct FusionProteinDomain(string Name, FusionGene Gene, string Chromosome, long Start, long End)
    {
        /// <summary>Number of bases of the segment.</summary>
        public long Length => End - Start + 1;
    }

    /// <summary>Protein domains assigned to the genes of a <see cref="FusionGeneAnnotation"/>.</summary>
    public sealed class FusionProteinDomainAnnotation
    {
        private readonly Dictionary<string, (long[] Boundaries, ILookup<FusionGene, FusionProteinDomain> ByGene)> _index;

        private readonly HashSet<FusionGene> _genes;

        /// <param name="domains">Domain segments of genes.</param>
        /// <param name="genes">All genes of the annotation, also those without domains.</param>
        /// <param name="skippedRecords"><see cref="SkippedRecords"/>.</param>
        /// <param name="others">Domain segments of no gene, which cut the segments of genes into intervals like the others.</param>
        internal FusionProteinDomainAnnotation(IReadOnlyList<FusionProteinDomain> domains, IEnumerable<FusionGene> genes, int skippedRecords, IEnumerable<(string Contig, long Start, long End)> others)
        {
            ILookup<string, (long, long)> otherSegments = others.ToLookup(o => NormalizeContig(o.Contig), o => (o.Start, o.End), StringComparer.Ordinal);
            _genes = [.. genes];
            Domains = domains;
            SkippedRecords = skippedRecords;
            _index = domains
                .GroupBy(d => NormalizeContig(d.Chromosome), StringComparer.Ordinal)
                .ToDictionary(g => g.Key,
                    g => (AnnotationIndexKeys(g.Select(d => (d.Start, d.End)).Concat(otherSegments[g.Key])), g.ToLookup(d => d.Gene)), StringComparer.Ordinal);
        }

        /// <summary>Loaded domain segments in file order.</summary>
        public IReadOnlyList<FusionProteinDomain> Domains { get; }

        /// <summary>
        /// Records that were not used: malformed line, <c>gene_name</c>, <c>gene_id</c> or <c>Name</c> missing, contig without annotated gene, unknown gene.
        /// </summary>
        public int SkippedRecords { get; }

        /// <summary>Whether the domains were loaded for this gene (<see langword="null"/>: an intergenic region, which has none).</summary>
        internal bool HasGeneModel(FusionGene? gene) => gene is null || _genes.Contains(gene);

        internal (long[] Boundaries, IEnumerable<FusionProteinDomain> Domains) Of(string contig, FusionGene gene) =>
            _index.TryGetValue(NormalizeContig(contig), out var entry) ? (entry.Boundaries, entry.ByGene[gene]) : ([], []);
    }

    /// <summary>A protein domain that is at least partly retained in a fusion.</summary>
    /// <param name="Name">Domain name.</param>
    /// <param name="RetainedPercent">Retained share of the domain, rounded down to whole percent.</param>
    public readonly record struct RetainedProteinDomain(string Name, int RetainedPercent)
    {
        /// <summary>Arriba's notation, e.g. <c>Protein_kinase_domain(100%)</c>.</summary>
        public override string ToString() => string.Create(CultureInfo.InvariantCulture, $"{Name}({RetainedPercent}%)");
    }

    /// <summary>The genomic strand that is transcribed next to a breakpoint: Arriba's <c>predicted_strand1/2</c>, or <see cref="Unknown"/> for <c>predicted_strands_ambiguous</c>.</summary>
    public enum FusionTranscribedStrand
    {
        /// <summary>The reads and the genes do not show the strand.</summary>
        Unknown,

        /// <summary>The forward strand.</summary>
        Forward,

        /// <summary>The reverse strand.</summary>
        Reverse
    }

    /// <summary>
    /// Assigns protein-domain records to genes, a port of Arriba's <c>load_protein_domains</c>. Used attributes: <c>Name</c> (domain),
    /// <c>gene_id</c> (compared without Ensembl version) and, when the identifier is unknown, <c>gene_name</c>. Columns 4/5 are 1-based
    /// inclusive; the strand column is not evaluated. As in Arriba the first attribute counts whose name ends with one of the three, so that <c>ref_gene_name</c> stands for <c>gene_name</c>.
    /// </summary>
    /// <param name="records">Domain records, e.g. <c>GffParser.ParseGff3(File.ReadLines(path))</c>.</param>
    /// <param name="annotation">Gene models the domains are assigned to.</param>
    /// <exception cref="ArgumentNullException">An argument is null.</exception>
    public static FusionProteinDomainAnnotation LoadProteinDomains(
        IEnumerable<GffParser.GffRecord> records, FusionGeneAnnotation annotation)
    {
        ArgumentNullException.ThrowIfNull(records);
        ArgumentNullException.ThrowIfNull(annotation);

        return LoadProteinDomains(annotation, hasIntergenicRegions: false, records: records.Select(record =>
        {
            string? Attribute(string name) => record.Attributes.Keys.FirstOrDefault(tag => tag.EndsWith(name, StringComparison.Ordinal)) is { } tag ? record.Attributes[tag] : null;
            return new ProteinDomainRecord(record.Seqid, record.Start, record.End, Attribute("gene_name"), Attribute("gene_id"), Attribute("Name") is { } name ? ToArribaLabel(name, ",|") : null);
        }));
    }

    /// <summary>
    /// Assigns the protein-domain records of a GFF3 document to genes. The lines are read as Arriba reads them (<c>get_gff3_attribute</c>: the text behind the first <c>name=</c>, up to the next semicolon), so attributes that break the rules of GFF3 do no harm: an
    /// empty value, a name that occurs twice, a part without <c>=</c>. Lines whose first base is below 1 or behind the last one, which GFF3 does not allow, are not used; Arriba keeps them.
    /// </summary>
    /// <param name="gff3Lines">Lines of the domain file.</param>
    /// <param name="annotation">Gene models the domains are assigned to.</param>
    /// <exception cref="ArgumentNullException">An argument is null.</exception>
    public static FusionProteinDomainAnnotation LoadProteinDomains(IEnumerable<string> gff3Lines, FusionGeneAnnotation annotation)
    {
        ArgumentNullException.ThrowIfNull(gff3Lines);
        ArgumentNullException.ThrowIfNull(annotation);
        return LoadProteinDomains(annotation, ReadArribaProteinDomains(gff3Lines), hasIntergenicRegions: false);
    }

    /// <summary>A record of the domain file; <see langword="null"/>: the attribute is missing.</summary>
    private readonly record struct ProteinDomainRecord(string Contig, long Start, long End, string? GeneName, string? GeneId, string? Label);

    private static IEnumerable<ProteinDomainRecord> ReadArribaProteinDomains(IEnumerable<string> gff3Lines) =>
        gff3Lines.Select(line => line?.TrimEnd('\r')).OfType<string>().Where(line => line.Length > 0 && line[0] != '#').Select(ReadArribaProteinDomain);

    private static ProteinDomainRecord ReadArribaProteinDomain(string line)
    {
        string[] columns = line.Split('\t');
        if (columns.Length < 9 || columns[0].Length == 0 || columns[6].Length == 0
            || !int.TryParse(columns[3], NumberStyles.AllowLeadingSign, CultureInfo.InvariantCulture, out int start) || !int.TryParse(columns[4], NumberStyles.AllowLeadingSign, CultureInfo.InvariantCulture, out int end)
            || start < 1 || end < start)
        {
            return default;
        }

        string? Attribute(string name)
        {
            int at = columns[8].IndexOf(name + "=", StringComparison.Ordinal);
            return at < 0 ? null : columns[8][(at + name.Length + 1)..].Split(';')[0];
        }

        return new ProteinDomainRecord(columns[0], start, end, Attribute("gene_name"), Attribute("gene_id"), Attribute("Name") is { } name ? ToArribaLabel(DecodeArribaPercentEncoding(name), ",|") : null);
    }

    /// <param name="annotation">Gene models.</param>
    /// <param name="records">Domain records.</param>
    /// <param name="hasIntergenicRegions">
    /// The intergenic regions of a sample are among the genes, as at the end of a run of Arriba. They have an empty identifier, so a record with <c>gene_id=;</c> belongs to one of them and not to the gene with its <c>gene_name</c>.
    /// </param>
    private static FusionProteinDomainAnnotation LoadProteinDomains(FusionGeneAnnotation annotation, IEnumerable<ProteinDomainRecord> records, bool hasIntergenicRegions)
    {
        var domains = new List<FusionProteinDomain>();
        var intergenic = new List<(string Contig, long Start, long End)>();
        int skipped = 0;
        foreach (ProteinDomainRecord record in records)
        {
            if (hasIntergenicRegions && record is { GeneName: not null, GeneId: "", Label: not null })
            {
                intergenic.Add((record.Contig, record.Start, record.End));
                skipped++;
            }
            else if (record is { GeneName: { } geneName, GeneId: { } geneId, Label: { } label }
                && annotation.HasContig(NormalizeContig(record.Contig))
                && annotation.FindGene(geneId, geneName) is { } gene)
            {
                domains.Add(new FusionProteinDomain(label, gene, record.Contig, record.Start, record.End));
            }
            else
            {
                skipped++;
            }
        }

        return new FusionProteinDomainAnnotation(domains, annotation.Genes, skipped, intergenic);
    }

    /// <summary>
    /// The protein domains of one fusion partner that are retained at least partly, sorted by name (ordinal): a port of Arriba's
    /// <c>annotate_retained_protein_domains</c>. The segments of all domains with one name are pooled:
    /// <c>⌊100 · retained bases / total bases⌋</c>. The result does not depend on the reading frame (Arriba lists the domains of an
    /// out-of-frame 3' partner too). It is empty for a gene without CDS and when another strand than that of the gene is transcribed, or it is not known which.
    /// <para>
    /// As in Arriba a segment is weighted by the number of disjoint intervals into which the domain segments of the contig cut it within
    /// the gene (<c>make_annotation_index</c>), so overlapping domains shift the percentage of a domain with several segments.
    /// </para>
    /// </summary>
    /// <param name="domains">Loaded domains.</param>
    /// <param name="gene">Fusion partner.</param>
    /// <param name="breakpoint">Breakpoint in the partner; its base is retained.</param>
    /// <param name="transcribedStrand">The strand that is transcribed next to the breakpoint, e.g. <see cref="ArribaFusionEvent.TranscribedStrand1"/>.</param>
    /// <exception cref="ArgumentNullException">A required argument is null.</exception>
    /// <exception cref="ArgumentException">The breakpoint is on another contig than the gene.</exception>
    public static IReadOnlyList<RetainedProteinDomain> GetRetainedProteinDomains(
        FusionProteinDomainAnnotation domains, FusionGene gene, FusionGenomicBreakpoint breakpoint, FusionTranscribedStrand transcribedStrand)
    {
        ArgumentNullException.ThrowIfNull(domains);
        ArgumentNullException.ThrowIfNull(gene);
        RequireSameContig(gene, breakpoint, nameof(breakpoint));
        if (!gene.IsProteinCoding || !IsSenseOrientation(gene, transcribedStrand))
        {
            return [];
        }

        (long[] boundaries, IEnumerable<FusionProteinDomain> segments) = domains.Of(breakpoint.Chromosome, gene);
        var pooled = new SortedDictionary<string, (long Total, long Retained)>(StringComparer.Ordinal);
        foreach (FusionProteinDomain segment in segments)
        {
            // Number of index intervals named by a position inside both the segment and the gene.
            int weight = SortedSearch.LowerBound(boundaries, Math.Min(segment.End, gene.End) + 1)
                - SortedSearch.LowerBound(boundaries, Math.Max(segment.Start, gene.Start));
            if (weight <= 0)
            {
                continue;
            }

            long retained = breakpoint.Direction == BreakpointDirection.Upstream
                ? segment.End - Math.Max(segment.Start, breakpoint.Position) + 1
                : Math.Min(segment.End, breakpoint.Position) - segment.Start + 1;
            (long total, long sum) = pooled.GetValueOrDefault(segment.Name);
            pooled[segment.Name] = (total + (weight * segment.Length), sum + (weight * Math.Max(0, retained)));
        }

        return [.. pooled.Where(d => d.Value.Retained > 0)
            .Select(d => new RetainedProteinDomain(d.Key, (int)(d.Value.Retained * 100 / d.Value.Total)))];
    }

    /// <summary>
    /// The retained domains of a partner whose transcribed strand follows from the breakpoint: the 5' part of a transcript ends at its breakpoint, the 3' part starts there. That is the strand that Arriba predicts, except for two kinds
    /// of events, for which the overload with <see cref="FusionTranscribedStrand"/> is needed: when Arriba cannot predict the strand it reports no domains; and for some read-through events without split reads it guesses
    /// that the gene with the lower coordinates is the 5' gene, although that gene is on the reverse strand and loses its start, and reports its domains.
    /// </summary>
    /// <param name="domains">Loaded domains.</param>
    /// <param name="gene">Fusion partner.</param>
    /// <param name="breakpoint">Breakpoint in the partner; its base is retained.</param>
    /// <param name="isFivePrimePartner">Whether the gene is the 5' partner (needed to recognise antisense orientation).</param>
    /// <exception cref="ArgumentNullException">A required argument is null.</exception>
    /// <exception cref="ArgumentException">The breakpoint is on another contig than the gene.</exception>
    public static IReadOnlyList<RetainedProteinDomain> GetRetainedProteinDomains(
        FusionProteinDomainAnnotation domains, FusionGene gene, FusionGenomicBreakpoint breakpoint, bool isFivePrimePartner) =>
        GetRetainedProteinDomains(domains, gene, breakpoint, TranscribedStrandAt(breakpoint, isFivePrimePartner));

    /// <summary>
    /// Arriba's <c>retained_protein_domains</c> column: the domains of the 5' partner, <c>|</c>, the domains of the 3' partner
    /// (comma-separated); <c>.</c> when neither partner retains a domain. Example: <c>HELP_motif(100%)|Protein_kinase_domain(100%)</c>.
    /// </summary>
    /// <param name="domains">Loaded domains.</param>
    /// <param name="gene5Prime">5' fusion partner.</param>
    /// <param name="breakpoint5Prime">Breakpoint in the 5' partner.</param>
    /// <param name="gene3Prime">3' fusion partner.</param>
    /// <param name="breakpoint3Prime">Breakpoint in the 3' partner.</param>
    public static string AnnotateRetainedProteinDomains(
        FusionProteinDomainAnnotation domains,
        FusionGene gene5Prime,
        FusionGenomicBreakpoint breakpoint5Prime,
        FusionGene gene3Prime,
        FusionGenomicBreakpoint breakpoint3Prime) =>
        AnnotateRetainedProteinDomains(domains, gene5Prime, breakpoint5Prime, TranscribedStrandAt(breakpoint5Prime, isFivePrimePartner: true),
            gene3Prime, breakpoint3Prime, TranscribedStrandAt(breakpoint3Prime, isFivePrimePartner: false));

    /// <summary>The same for given transcribed strands, as in Arriba (see <see cref="GetRetainedProteinDomains(FusionProteinDomainAnnotation, FusionGene, FusionGenomicBreakpoint, bool)"/> for the difference).</summary>
    /// <param name="domains">Loaded domains.</param>
    /// <param name="gene5Prime">5' fusion partner.</param>
    /// <param name="breakpoint5Prime">Breakpoint in the 5' partner.</param>
    /// <param name="transcribedStrand5Prime">Strand that is transcribed in the 5' partner.</param>
    /// <param name="gene3Prime">3' fusion partner.</param>
    /// <param name="breakpoint3Prime">Breakpoint in the 3' partner.</param>
    /// <param name="transcribedStrand3Prime">Strand that is transcribed in the 3' partner.</param>
    public static string AnnotateRetainedProteinDomains(
        FusionProteinDomainAnnotation domains,
        FusionGene gene5Prime,
        FusionGenomicBreakpoint breakpoint5Prime,
        FusionTranscribedStrand transcribedStrand5Prime,
        FusionGene gene3Prime,
        FusionGenomicBreakpoint breakpoint3Prime,
        FusionTranscribedStrand transcribedStrand3Prime) =>
        RetainedDomainsColumn(GetRetainedProteinDomains(domains, gene5Prime, breakpoint5Prime, transcribedStrand5Prime), GetRetainedProteinDomains(domains, gene3Prime, breakpoint3Prime, transcribedStrand3Prime));

    private static string RetainedDomainsColumn(IReadOnlyList<RetainedProteinDomain> fivePrime, IReadOnlyList<RetainedProteinDomain> threePrime) =>
        fivePrime.Count + threePrime.Count == 0 ? "." : $"{string.Join(',', fivePrime)}|{string.Join(',', threePrime)}";

    /// <summary>Arriba replaces every byte outside <c>'!'..'~'</c> and the characters that separate values in the output by <c>_</c>.</summary>
    private static string ToArribaLabel(string text, string separators) => ToArribaLabel(Encoding.UTF8.GetBytes(text), separators);

    private static string ToArribaLabel(IEnumerable<byte> text, string separators) =>
        string.Concat(text.Select(b => (char)b).Select(c => c is < '!' or > '~' || separators.Contains(c, StringComparison.Ordinal) ? '_' : c));

    /// <summary>"decode hex representations of special characters"; a <c>%</c> without two hexadecimal digits stays.</summary>
    private static List<byte> DecodeArribaPercentEncoding(string text)
    {
        byte[] bytes = Encoding.UTF8.GetBytes(text);
        var decoded = new List<byte>(bytes.Length);
        for (int next = 0; next < bytes.Length;)
        {
            bool isCode = bytes[next] == '%' && next + 2 < bytes.Length && char.IsAsciiHexDigit((char)bytes[next + 1]) && char.IsAsciiHexDigit((char)bytes[next + 2]);
            decoded.Add(isCode ? byte.Parse(bytes.AsSpan(next + 1, 2), NumberStyles.AllowHexSpecifier, CultureInfo.InvariantCulture) : bytes[next]);
            next += isCode ? 3 : 1;
        }

        return decoded;
    }

    #endregion
}
