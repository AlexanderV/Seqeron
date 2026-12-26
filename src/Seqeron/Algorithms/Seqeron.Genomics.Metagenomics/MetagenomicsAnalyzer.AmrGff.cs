using System.Globalization;
using System.Text;

namespace Seqeron.Genomics.Metagenomics;

// AMRFinderPlus -g / --annotation_format: port of gff.cpp (Annot), gff_check.cpp and the GFF handling of amrfinder.cpp
// (AMRFinderPlus 4.2.22).
public static partial class MetagenomicsAnalyzer
{
    /// <summary>Type of the GFF file of <c>amrfinder -g</c> (<c>--annotation_format</c>).</summary>
    public enum AmrAnnotationFormat
    {
        /// <summary>Bakta: protein id is <c>ID=</c>.</summary>
        Bakta,

        /// <summary>GenBank (default): <c>Name=</c>; <c>locus_tag=</c> for pseudogenes and when the protein FASTA defline has <c>[locus_tag=...]</c>.</summary>
        Genbank,

        /// <summary>MicroScope: <c>ID=</c>; protein deflines are <c>&gt;acc|ID:num|gene|</c>.</summary>
        Microscope,

        /// <summary>PATRIC: <c>ID=</c> plus <c>|locus_tag</c>; the contig prefix <c>accn|</c> is removed.</summary>
        Patric,

        /// <summary>NCBI PGAP: CDS rows, <c>Name=</c>, identifiers become <c>gnl|project|accession</c>.</summary>
        Pgap,

        /// <summary>Prodigal: <c>ID=</c>; protein deflines carry <c> ID=num;</c>.</summary>
        Prodigal,

        /// <summary>Prokka: <c>ID=</c>.</summary>
        Prokka,

        /// <summary>Pseudomonas Genome DB: <c>Alias=</c>; contig ids match the suffix after the last <c>|</c>.</summary>
        Pseudomonasdb,

        /// <summary>RAST: <c>ID=</c>.</summary>
        Rast,

        /// <summary>Standard: <c>Name=</c>.</summary>
        Standard,
    }

    /// <summary>The <c>--annotation_format</c> names of <c>amrfinder</c>.</summary>
    /// <param name="name">One of bakta, genbank, microscope, patric, pgap, prodigal, prokka, pseudomonasdb, rast, standard.</param>
    /// <exception cref="ArgumentException">If the name is unknown.</exception>
    public static AmrAnnotationFormat ParseAmrAnnotationFormat(string name) => name switch
    {
        "bakta" => AmrAnnotationFormat.Bakta,
        "genbank" => AmrAnnotationFormat.Genbank,
        "microscope" => AmrAnnotationFormat.Microscope,
        "patric" => AmrAnnotationFormat.Patric,
        "pgap" => AmrAnnotationFormat.Pgap,
        "prodigal" => AmrAnnotationFormat.Prodigal,
        "prokka" => AmrAnnotationFormat.Prokka,
        "pseudomonasdb" => AmrAnnotationFormat.Pseudomonasdb,
        "rast" => AmrAnnotationFormat.Rast,
        "standard" => AmrAnnotationFormat.Standard,
        _ => throw new ArgumentException($"Unknown GFF type: '{name}'.", nameof(name)),
    };

    /// <summary>
    /// Reads the protein locations of a GFF file as <c>amrfinder -g</c> does (parsing, <c>gff_check</c> and the protein / contig
    /// identifier matching of the annotation format). The result is the <c>annotation</c> argument of <see cref="FindAmrReport"/> /
    /// <see cref="ClassifyAmrReport"/>, whose protein and contig identifiers are the first word of the deflines given here.
    /// </summary>
    /// <param name="gff">Content of the GFF file.</param>
    /// <param name="proteins">Protein records: defline without <c>&gt;</c> (identifier and comment) and sequence. As in
    /// <c>amrfinder</c>, proteins with more than 20 X are not looked up.</param>
    /// <param name="contigs">Contig records (defline and sequence), or null without nucleotide input.</param>
    /// <param name="format"><c>--annotation_format</c>.</param>
    /// <param name="pgap"><c>--pgap</c> (the input is NCBI PGAP output); allowed with <see cref="AmrAnnotationFormat.Genbank"/>
    /// and <see cref="AmrAnnotationFormat.Pgap"/>.</param>
    /// <returns>The distinct loci of every protein, ordered by contig, start, end and strand.</returns>
    /// <exception cref="ArgumentNullException">If <paramref name="gff"/> or <paramref name="proteins"/> is null.</exception>
    /// <exception cref="ArgumentException">If identifiers are missing or repeated, a protein is not in the GFF file, a GFF contig is
    /// not among the contigs, or <paramref name="pgap"/> conflicts with the format.</exception>
    /// <exception cref="FormatException">If a GFF line is malformed.</exception>
    public static IReadOnlyList<AmrCodingSequence> ReadAmrGff(string gff, IReadOnlyList<(string Header, string Sequence)> proteins,
        IReadOnlyList<(string Header, string Sequence)>? contigs = null,
        AmrAnnotationFormat format = AmrAnnotationFormat.Genbank, bool pgap = false)
    {
        ArgumentNullException.ThrowIfNull(gff);
        ArgumentNullException.ThrowIfNull(proteins);
        if (!Enum.IsDefined(format))
            throw new ArgumentException($"Unknown GFF type: '{format}'.", nameof(format));
        if (pgap)
        {
            format = format is AmrAnnotationFormat.Genbank or AmrAnnotationFormat.Pgap
                ? AmrAnnotationFormat.Pgap
                : throw new ArgumentException($"--pgap conflicts with GFF type '{format}'.", nameof(pgap));
        }

        var proteinHeaders = new List<string>(proteins.Count);
        foreach (var (header, sequence) in proteins)
        {
            if (header is null || sequence is null)
                throw new ArgumentException("Every record needs a defline and a sequence.", nameof(proteins));
            if (sequence.Count(c => c is 'X' or 'x') <= AmrMaxProteinAmbiguities)
                proteinHeaders.Add(header.TrimEnd());
        }

        var contigIds = contigs?.Select(c => FastaIdentifier(c.Header, nameof(contigs))).ToList();

        // amrfinder.cpp: PGAP input is first read as "standard" GFF (PD-5318), else as PGAP with "lcl|" of the first contig
        bool lcl = false;
        if (format == AmrAnnotationFormat.Pgap)
        {
            try
            {
                return ReadAmrGff(gff, AmrAnnotationFormat.Standard, false, proteinHeaders, contigIds);
            }
            catch (Exception e) when (e is ArgumentException or FormatException)
            {
                lcl = contigIds is { Count: > 0 } && contigIds[0].StartsWith("lcl|", StringComparison.Ordinal);
            }
        }

        return ReadAmrGff(gff, format, lcl, proteinHeaders, contigIds);
    }

    private static string FastaIdentifier(string? header, string parameter)
    {
        var words = header?.Split((char[]?)null, 2, StringSplitOptions.RemoveEmptyEntries);
        return words is { Length: > 0 } ? words[0] : throw new ArgumentException("A FASTA defline has no identifier.", parameter);
    }

    private static List<AmrCodingSequence> ReadAmrGff(string gff, AmrAnnotationFormat format, bool lcl, List<string> proteinHeaders,
        List<string>? contigIds)
    {
        // gff_check: how the protein FASTA identifiers map to the GFF identifiers
        bool protMatch = format switch
        {
            AmrAnnotationFormat.Genbank => proteinHeaders.Count > 0 && proteinHeaders[0].Contains("[locus_tag=", StringComparison.Ordinal),
            AmrAnnotationFormat.Microscope or AmrAnnotationFormat.Prodigal => true,
            _ => false,
        };
        var loci = ReadGffLoci(gff, format, protMatch, lcl);

        var proteinIds = new List<string>(proteinHeaders.Count);
        var gffIds = new List<string>(proteinHeaders.Count);
        foreach (string header in proteinHeaders)
        {
            string id = FastaIdentifier(header, nameof(proteinHeaders));
            proteinIds.Add(id);
            gffIds.Add(protMatch ? GffProteinIdentifier(format, header, id) : id);
        }

        RequireUnique(proteinIds, "Duplicate FASTA ids", nameof(proteinHeaders));
        RequireUnique(gffIds, "GFF identifier is not unique", nameof(proteinHeaders));
        foreach (string id in gffIds)
        {
            if (!loci.ContainsKey(id))
                throw new ArgumentException($"Protein FASTA id '{id}' is not in the GFF file.", nameof(gff));
        }

        Dictionary<string, string>? contigOfGff = null;
        if (contigIds is not null)
        {
            bool suffix = format == AmrAnnotationFormat.Pseudomonasdb;
            contigOfGff = new Dictionary<string, string>(StringComparer.Ordinal);
            var seen = new HashSet<string>(StringComparer.Ordinal);
            foreach (string contig in contigIds)
            {
                string gffId = suffix ? contig[(contig.LastIndexOf('|') + 1)..] : contig;
                if (gffId.Length == 0)
                    throw new ArgumentException($"No contig identifier in '{contig}'.", nameof(contigIds));
                if (lcl && !gffId.StartsWith("lcl|", StringComparison.Ordinal))
                    throw new ArgumentException($"Contig identifier '{contig}' does not start with 'lcl|'.", nameof(contigIds));
                if (!seen.Add(contig) || !contigOfGff.TryAdd(gffId, contig))
                    throw new ArgumentException($"DNA contig identifier '{contig}' is not unique.", nameof(contigIds));
            }

            foreach (var locus in loci.Values.SelectMany(l => l))
            {
                if (!contigOfGff.ContainsKey(locus.Contig))
                    throw new ArgumentException($"GFF contig id '{locus.Contig}' is not in the DNA FASTA file.", nameof(gff));
            }
        }

        var result = new List<AmrCodingSequence>();
        for (int i = 0; i < proteinIds.Count; i++)
        {
            result.AddRange(loci[gffIds[i]]
                .OrderBy(l => l.Contig, StringComparer.Ordinal).ThenBy(l => l.Start).ThenBy(l => l.Stop).ThenBy(l => l.Forward)
                .Distinct()
                .Select(l => new AmrCodingSequence(proteinIds[i], contigOfGff is null ? l.Contig : contigOfGff[l.Contig],
                    l.Start + 1, l.Stop, l.Forward)));
        }

        return result;

        static void RequireUnique(List<string> ids, string message, string parameter)
        {
            var seen = new HashSet<string>(StringComparer.Ordinal);
            foreach (string id in ids)
            {
                if (!seen.Add(id))
                    throw new ArgumentException($"{message}: '{id}'.", parameter);
            }
        }
    }

    // gff_check.cpp: the GFF protein identifier of a protein FASTA defline (genbank / microscope / prodigal)
    private static string GffProteinIdentifier(AmrAnnotationFormat format, string header, string fastaId)
    {
        string Fail(string what) => throw new ArgumentException($"{what} in: >{header}");
        string gffId;
        if (format == AmrAnnotationFormat.Microscope)
        {
            string[] parts = fastaId.Split('|');
            gffId = parts.Length > 1 ? parts[1] : string.Empty;
            gffId = gffId.StartsWith("ID:", StringComparison.Ordinal) ? gffId[3..] : Fail("'ID:' is not found");
        }
        else
        {
            bool genbank = format == AmrAnnotationFormat.Genbank;
            string key = genbank ? "[locus_tag=" : " ID=";
            string line = ">" + header;
            int at = line.IndexOf(key, StringComparison.Ordinal);
            if (at < 0)
                Fail($"'{key}' is not found");
            gffId = line[(at + key.Length)..];
            int end = gffId.IndexOf(genbank ? ']' : ';');
            if (end < 0)
                Fail($"'{(genbank ? ']' : ';')}' is not found after '{key}'");
            gffId = gffId[..end];
        }

        if (gffId.Contains(' '))
            Fail($"'{gffId}' contains a space");
        return gffId.Length > 0 ? gffId : Fail("No protein identifier");
    }

    private readonly record struct GffLocus(string Contig, int Start, int Stop, bool Forward);

    // gff.cpp Annot::Annot: GFF protein identifier -> loci (0-based start)
    private static Dictionary<string, List<GffLocus>> ReadGffLoci(string gff, AmrAnnotationFormat format, bool protMatch, bool lcl)
    {
        var loci = new Dictionary<string, List<GffLocus>>(StringComparer.Ordinal);
        string[] lines = gff.Split('\n');
        for (int number = 1; number <= lines.Length; number++)
        {
            string line = TrimGff(lines[number - 1]);
            if (format is AmrAnnotationFormat.Prokka or AmrAnnotationFormat.Bakta && line == "##FASTA")
                break;
            if (line.Length == 0 || line[0] == '#')
                continue;

            FormatException Error(string message) => new($"GFF line {number}: {message}.");
            var fields = new string[8];
            int from = 0;
            for (int f = 0; f < fields.Length; f++)
            {
                int tab = line.IndexOf('\t', from);
                string field = tab < 0 ? line[from..] : line[from..tab];
                from = tab < 0 ? line.Length : tab + 1;
                fields[f] = Unescape(field, Error);
            }

            string contig = fields[0], type = fields[2], strand = fields[6];
            string attributes = TrimGff(line[from..]);
            if (attributes.Length == 0)
                throw Error("9 fields are expected in each line");
            if (contig.Length == 0)
                throw Error("empty sequence identifier");
            if (contig.Any(c => c is < ' ' or >= (char)127))
                throw Error("non-printable character in the sequence identifier");
            if (type is not ("CDS" or "gene" or "pseudogene") || (format == AmrAnnotationFormat.Pgap && type != "CDS"))
                continue;

            if (!long.TryParse(fields[3], NumberStyles.AllowLeadingSign, CultureInfo.InvariantCulture, out long start))
                throw Error("cannot read start");
            if (start <= 0)
                throw Error("start should be >= 1");
            if (!long.TryParse(fields[4], NumberStyles.AllowLeadingSign, CultureInfo.InvariantCulture, out long stop))
                throw Error("cannot read stop");
            if (stop <= 0)
                throw Error("stop should be >= 1");
            if (start > stop)
                throw Error("start cannot be greater than stop");
            if (stop > int.MaxValue)
                throw Error("stop exceeds the supported contig length");
            if (strand is not ("+" or "-"))
                throw Error("strand should be '+' or '-'");

            bool pseudo = attributes.Contains("pseudo=true", StringComparison.Ordinal)
                || attributes.Contains("gene_biotype=pseudogene", StringComparison.Ordinal) || type == "pseudogene";
            string attribute = format switch
            {
                AmrAnnotationFormat.Genbank => protMatch || pseudo ? "locus_tag=" : "Name=",
                AmrAnnotationFormat.Pgap or AmrAnnotationFormat.Standard => "Name=",
                AmrAnnotationFormat.Pseudomonasdb => "Alias=",
                _ => "ID=",
            };

            string protein = string.Empty, gene = string.Empty, product = string.Empty, locusTag = string.Empty;
            foreach (string part in attributes.Split(';'))
            {
                string s = TrimGff(part);
                if (s.StartsWith(attribute, StringComparison.Ordinal))
                    protein = s[attribute.Length..];
                else if (s.StartsWith("gene=", StringComparison.Ordinal))
                    gene = s[5..];
                else if (s.StartsWith("product=", StringComparison.Ordinal))
                    product = s[8..];
                else if (format == AmrAnnotationFormat.Patric && s.StartsWith("locus_tag=", StringComparison.Ordinal))
                    locusTag = s[10..];
            }

            if (protein.StartsWith('"'))
                protein = protein[1..];
            if (protein.EndsWith('"'))
                protein = protein[..^1];
            if (protein.Length == 0)
                continue;
            if (format == AmrAnnotationFormat.Genbank && protein.Contains(':'))
                protein = protein[(protein.IndexOf(':') + 1)..];
            if (format == AmrAnnotationFormat.Patric)
            {
                if (locusTag.Length > 0)
                    protein += "|" + locusTag;
                if (contig.StartsWith("accn|", StringComparison.Ordinal))
                    contig = contig[5..];
            }

            protein = Unescape(protein, Error);
            Unescape(gene, Error);
            Unescape(product, Error);
            if (format == AmrAnnotationFormat.Pgap)
            {
                protein = PgapAccession(protein, false, Error);
                contig = PgapAccession(contig, lcl, Error);
            }

            if (protein.Length == 0)
                throw Error("empty protein identifier");
            contig = TrimGff(contig);
            if (contig.Length == 0)
                throw Error("empty contig name");
            if (!loci.TryGetValue(protein, out var list))
                loci[protein] = list = [];
            list.Add(new GffLocus(contig, (int)(start - 1), (int)stop, strand == "+"));
        }

        return loci;

        // gff.cpp pgap_accession: "project:accession" -> "gnl|project|accession", "lcl|" for local identifiers
        static string PgapAccession(string accession, bool lcl, Func<string, FormatException> error)
        {
            int at = accession.LastIndexOf(':');
            if (at < 0)
                return lcl ? "lcl|" + accession : accession;
            if (lcl)
                throw error($"accession '{accession}' cannot have 'gnl|' and 'lcl|' at the same time");
            return "gnl|" + accession[..at] + "|" + accession[(at + 1)..];
        }
    }

    // common.cpp trim: ASCII white space
    private static string TrimGff(string s) => s.Trim(' ', '\t', '\n', '\v', '\f', '\r');

    // gff.cpp unescape: common.cpp unPercent (control characters are rejected, an unfinished "%x" at the end is dropped), then trim
    private static string Unescape(string s, Func<string, FormatException> error)
    {
        foreach (char c in s)
        {
            if (c < ' ')
                throw error($"non-printable character: {(int)c}");
        }

        if (!s.Contains('%'))
            return TrimGff(s);

        byte[] source = Encoding.UTF8.GetBytes(s);
        var bytes = new List<byte>(source.Length);
        int digits = -1, value = 0;
        foreach (byte b in source)
        {
            if (digits < 0)
            {
                if (b == '%')
                    (digits, value) = (0, 0);
                else
                    bytes.Add(b);
                continue;
            }

            if (!char.IsAsciiHexDigit((char)b))
                throw error($"bad hexadecimal character: {(char)b}");
            value = (value * 16) + Convert.ToInt32(((char)b).ToString(), 16);
            if (++digits == 2)
            {
                bytes.Add((byte)value);
                digits = -1;
            }
        }

        return TrimGff(Encoding.UTF8.GetString([.. bytes]));
    }
}
