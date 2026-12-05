using System.Globalization;
using System.Text;
using System.Text.RegularExpressions;

namespace Seqeron.Genomics.Chromosome;

// QUAST modes that take extra input beyond the alignments (ablab/quast master): --sv-bed (analyze_misassemblies.py find_all_sv / check_sv),
// -g / --features (genes_parser.py, genome_analyzer.py) and the GFF3 list of extensive misassemblies (analyze_misassemblies.py GFF3Entry).
// --large (QuastOptions.Large), --fragmented and the cs-string based mismatch / indel counts live in GenomeAssemblyAnalyzer.ReferenceMisassembly.cs.
public static partial class GenomeAssemblyAnalyzer
{
    #region Structural variations (--sv-bed)

    /// <summary>One side of a known structural variation (QUAST <c>Mapping(s1, e1, ref, sv_type)</c> of <c>find_all_sv</c>): reference, interval, type.</summary>
    public sealed record SvInterval(string Reference, int Start, int End, string SvType);

    /// <summary>Known structural variations by class (QUAST <c>StructuralVariations</c>): each entry is the pair of breakpoint intervals of one BED row.</summary>
    public sealed class QuastStructuralVariations
    {
        /// <summary>Rows whose two intervals lie on different reference records.</summary>
        public List<(SvInterval, SvInterval)> Translocations { get; } = new();
        /// <summary>Rows of type INV.</summary>
        public List<(SvInterval, SvInterval)> Inversions { get; } = new();
        /// <summary>Rows of type DEL, INS or BND (and the internal <c>QuastDEL</c>).</summary>
        public List<(SvInterval, SvInterval)> Relocations { get; } = new();
        /// <summary>Total number of variations (<c>get_count</c>).</summary>
        public int Count => Translocations.Count + Inversions.Count + Relocations.Count;
    }

    private static readonly Regex NameChars = new(@"[^\w.\-]", RegexOptions.CultureInvariant);

    /// <summary><c>qutils.correct_name</c>: only word characters, '.', '_' and '-' are allowed, anything else becomes '_' (name stripped, at most 255 characters).</summary>
    private static string CorrectName(string name)
    {
        string c = NameChars.Replace(name.Trim(), "_");
        return c.Length > 255 ? c[..255] : c;
    }

    /// <summary>
    /// <c>find_all_sv</c> (<c>--sv-bed</c>): a tab-separated BED-like file with the columns
    /// <c>chr1 start1 end1 chr2 start2 end2 type [...]</c>; <c>#</c> lines are skipped. Rows on different records are translocations, a type containing
    /// <c>INV</c> an inversion, <c>DEL</c> / <c>INS</c> / <c>BND</c> a relocation; other types are ignored (<c>not supported yet</c>). Rows with fewer than
    /// seven columns or non-numeric coordinates are ignored (QUAST ignores the latter, <c>ValueError</c>, and would fail on the former). The type is
    /// taken without its trailing line break.
    /// </summary>
    public static QuastStructuralVariations ParseStructuralVariationsBed(string text)
    {
        ArgumentNullException.ThrowIfNull(text);
        var sv = new QuastStructuralVariations();
        foreach (string raw in text.Split('\n'))
        {
            string line = raw.TrimEnd('\r');
            if (line.StartsWith('#')) continue;
            var fs = line.Split('\t');
            if (fs.Length < 7) continue;
            if (!int.TryParse(fs[1], NumberStyles.Integer, CultureInfo.InvariantCulture, out int s1)
                || !int.TryParse(fs[2], NumberStyles.Integer, CultureInfo.InvariantCulture, out int e1)
                || !int.TryParse(fs[4], NumberStyles.Integer, CultureInfo.InvariantCulture, out int s2)
                || !int.TryParse(fs[5], NumberStyles.Integer, CultureInfo.InvariantCulture, out int e2))
                continue;
            var a1 = new SvInterval(CorrectName(fs[0]), s1, e1, fs[6]);
            var a2 = new SvInterval(CorrectName(fs[3]), s2, e2, fs[6]);
            if (a1.Reference != a2.Reference) sv.Translocations.Add((a1, a2));
            else if (fs[6].Contains("INV", StringComparison.Ordinal)) sv.Inversions.Add((a1, a2));
            else if (fs[6].Contains("DEL", StringComparison.Ordinal) || fs[6].Contains("INS", StringComparison.Ordinal)
                     || fs[6].Contains("BND", StringComparison.Ordinal)) sv.Relocations.Add((a1, a2));
        }
        return sv;
    }

    #endregion

    #region Misassembly GFF3

    /// <summary>
    /// The extensive misassemblies as QUAST writes them (<c>GFF3Entry.__str__</c>): tab-separated
    /// <c>contig  QUAST  possible_assembly_error  start  end  .  .  .  Name=Extensive misassembly;type=…[;Note=…]</c>, one line each (no header).
    /// </summary>
    public static string FormatMisassembliesGff(IReadOnlyList<QuastMisassemblyEvent> events)
    {
        ArgumentNullException.ThrowIfNull(events);
        var sb = new StringBuilder();
        foreach (var e in events)
        {
            sb.Append(e.Contig).Append("\tQUAST\tpossible_assembly_error\t")
              .Append(e.Start.ToString(CultureInfo.InvariantCulture)).Append('\t').Append(e.End.ToString(CultureInfo.InvariantCulture))
              .Append("\t.\t.\t.\tName=Extensive misassembly;type=").Append(e.Type);
            if (e.Note.Length > 0) sb.Append(";Note=").Append(e.Note);
            sb.Append('\n');
        }
        return sb.ToString();
    }

    #endregion

    #region Genomic features (-g / --features)

    /// <summary>A reference feature (QUAST <c>Gene</c>): reference record, 1-based inclusive interval, optional id.</summary>
    public sealed record QuastFeature(string Reference, int Start, int End, string? Id = null);

    /// <summary>Format of a <c>--features</c> file (<c>genes_parser.get_genes_from_file</c>).</summary>
    public enum QuastFeatureFormat
    {
        /// <summary>QUAST's detection by the first non-comment line: TXT (<c>seqname id start end</c>) first, then GFF.</summary>
        Auto,
        /// <summary>GFF (9 columns, feature type filter).</summary>
        Gff,
        /// <summary>BED (start/end swapped to min/max; QUAST selects it by the file extension).</summary>
        Bed,
        /// <summary>Plain text <c>seqname gene_id start end</c>.</summary>
        Txt,
    }

    private static readonly Regex TxtPattern = new(@"^(?<seqname>\S+)\s+(?<gene_id>.+)\s+(?<start>\d+)\s+(?<end>\d+)$",
        RegexOptions.IgnoreCase | RegexOptions.CultureInvariant);
    private static readonly Regex GffPattern = new(
        @"^(?<seqname>\S+)\s+\S+\s+(?<feature>\S+)\s+(?<start>\d+)\s+(?<end>\d+)\s+\S+\s+(?<strand>[\+\-\.]?)\s+\S+\s+(?<attributes>.+)$",
        RegexOptions.IgnoreCase | RegexOptions.CultureInvariant);

    /// <summary>
    /// <c>genes_parser.get_genes_from_file</c> for the GFF, BED and TXT formats (the NCBI gene-list format is not parsed): the features of a file
    /// as intervals. <paramref name="featureType"/> selects one GFF feature type (case-insensitive, QUAST <c>--features CDS:file</c>), <c>"all"</c> takes
    /// every row. BED rows with non-numeric coordinates (comments, <c>track</c> lines) are skipped.
    /// </summary>
    public static IReadOnlyList<QuastFeature> ParseQuastFeatures(string text, string featureType = "all", QuastFeatureFormat format = QuastFeatureFormat.Auto)
    {
        ArgumentNullException.ThrowIfNull(text);
        ArgumentNullException.ThrowIfNull(featureType);
        var lines = text.Split('\n').Select(l => l.TrimEnd('\r')).ToList();
        if (format == QuastFeatureFormat.Auto)
        {
            string first = lines.FirstOrDefault(l => l.Trim().Length > 0 && !l.StartsWith('#'))?.TrimEnd() ?? "";
            if (TxtPattern.IsMatch(first)) format = QuastFeatureFormat.Txt;
            else if (GffPattern.IsMatch(first)) format = QuastFeatureFormat.Gff;
            else return Array.Empty<QuastFeature>();
        }
        var genes = new List<QuastFeature>();
        foreach (string raw in lines)
        {
            string line = raw.TrimEnd();
            switch (format)
            {
                case QuastFeatureFormat.Bed:
                {
                    var fs = line.Split((char[]?)null, StringSplitOptions.RemoveEmptyEntries);
                    if (fs.Length < 3 || !int.TryParse(fs[1], NumberStyles.Integer, CultureInfo.InvariantCulture, out int s)
                        || !int.TryParse(fs[2], NumberStyles.Integer, CultureInfo.InvariantCulture, out int e)) break;
                    genes.Add(new QuastFeature(CorrectName(fs[0]), Math.Min(s, e), Math.Max(s, e), fs.Length > 3 ? fs[3] : null));
                    break;
                }
                case QuastFeatureFormat.Txt:
                {
                    var m = TxtPattern.Match(line);
                    if (!m.Success) break;
                    int s = int.Parse(m.Groups["start"].Value, CultureInfo.InvariantCulture), e = int.Parse(m.Groups["end"].Value, CultureInfo.InvariantCulture);
                    genes.Add(new QuastFeature(CorrectName(m.Groups["seqname"].Value), Math.Min(s, e), Math.Max(s, e), m.Groups["gene_id"].Value));
                    break;
                }
                default:
                {
                    var m = GffPattern.Match(line);
                    if (!m.Success) break;
                    if (!featureType.Equals("all", StringComparison.OrdinalIgnoreCase)
                        && !m.Groups["feature"].Value.Equals(featureType, StringComparison.OrdinalIgnoreCase)) break;
                    string? id = null;
                    foreach (string attr in m.Groups["attributes"].Value.Split(';'))
                    {
                        int eq = attr.IndexOf('=');
                        if (eq > 0 && attr[..eq].Equals("id", StringComparison.OrdinalIgnoreCase)) id = attr[(eq + 1)..];
                    }
                    genes.Add(new QuastFeature(CorrectName(m.Groups["seqname"].Value),
                        int.Parse(m.Groups["start"].Value, CultureInfo.InvariantCulture), int.Parse(m.Groups["end"].Value, CultureInfo.InvariantCulture), id));
                    break;
                }
            }
        }
        return genes;
    }

    #endregion
}
