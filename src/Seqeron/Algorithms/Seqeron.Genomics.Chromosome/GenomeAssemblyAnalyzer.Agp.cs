using System.Globalization;
using System.Text;

namespace Seqeron.Genomics.Chromosome;

// AGP v2.1 text writer for AnalyzeScaffolds results (R3-WP4b, A20-15c).
// Source opened (neutral User-Agent): NCBI "AGP Specification v2.1" (www.ncbi.nlm.nih.gov/genbank/genome_agp_specification/) and its four
//   example pages (/genbank/agp/genome_agp_scaffold_from_contig_wgs, _chr_from_scaffold_wgs, _chr_from_contig_wgs, _chr_from_contig_bac):
//   columns 1-9 (object, object_beg, object_end, part_number, component_type, component_id | gap_length, component_beg | gap_type,
//   component_end | linkage, orientation | linkage evidence), accepted values of 7b / 8b / 9b, the gap-type x linkage table of
//   "Describing breaks and continuity", the validation rules (1-based inclusive coordinates, parts start at 1, sequential non-overlapping object
//   ranges, positive gap lengths, U gaps of length 100, an object must not start or end with a gap) and the example lines.
public static partial class GenomeAssemblyAnalyzer
{
    /// <summary>AGP v2.1 accepted column-7b gap types.</summary>
    public static readonly IReadOnlyList<string> AgpGapTypes =
        ["scaffold", "contig", "centromere", "short_arm", "heterochromatin", "telomere", "repeat", "contamination"];

    /// <summary>AGP v2.1 accepted column-9b linkage-evidence values (several may be joined with ';').</summary>
    public static readonly IReadOnlyList<string> AgpLinkageEvidenceTypes =
    [
        "na", "paired-ends", "align_genus", "align_xgenus", "align_trnscpt", "within_clone", "clone_contig", "map", "pcr",
        "proximity_ligation", "strobe", "unspecified",
    ];

    private static readonly HashSet<string> AgpBiologicalGapTypes = new(StringComparer.Ordinal) { "centromere", "short_arm", "heterochromatin", "telomere" };

    /// <summary>
    /// Writes the scaffold structure of <see cref="AnalyzeScaffolds"/> as an AGP v2.1 file (NCBI AGP specification): one object per scaffold,
    /// components of type <c>W</c> (WGS contig, column 6a = the contig name <c>{id}_contig{n}</c>, component coordinates 1..length,
    /// orientation <c>+</c> — a contig is laid out on the scaffold's plus strand), and gap lines of component type <c>N</c> (specified
    /// size) or <c>U</c> (unknown size: <see cref="GapInfo.AgpComponentType"/>, length exactly <see cref="AgpUnknownGapLength"/>) with the
    /// caller's gap type (column 7b), linkage (8b) and linkage evidence (9b). Coordinates are 1-based inclusive; part numbers
    /// start at 1 for every object; lines are tab-separated and end with <c>\n</c>.
    /// </summary>
    /// <remarks>
    /// <b>Why 7b / 8b / 9b are required parameters:</b> the specification defines no default for them and a FASTA carries no linkage
    /// evidence (see ASSEMBLY-GAPS-001 B-1), so the caller states them. Validation follows the specification's "Describing breaks and
    /// continuity" table: <c>scaffold</c>, <c>repeat</c> and <c>contamination</c> gaps are within-scaffold (linkage yes); <c>contig</c>,
    /// <c>repeat</c> and the biological types (<c>centromere</c>, <c>short_arm</c>, <c>heterochromatin</c>, <c>telomere</c>) break the scaffold
    /// (linkage no); <c>contig</c> + yes, <c>scaffold</c> + no, <c>contamination</c> + no and a biological type + yes are invalid. Evidence
    /// <c>na</c> is used exactly when linkage is <c>no</c>; a <c>contamination</c> gap carries <c>unspecified</c>.
    /// A scaffold that starts or ends with a gap is refused unless the gap type is biological (the specification: a contig or scaffold object must
    /// not start or end with a gap line, a chromosome frequently starts or ends with telomere / short_arm gaps); an empty scaffold is always refused.
    /// </remarks>
    /// <param name="scaffolds">Scaffold structures (from <see cref="AnalyzeScaffolds"/>).</param>
    /// <param name="gapType">Column 7b of every gap line: one of <see cref="AgpGapTypes"/>.</param>
    /// <param name="linkage">Column 8b: evidence of linkage across the gaps (<c>yes</c> / <c>no</c>).</param>
    /// <param name="linkageEvidence">Column 9b: <see cref="AgpLinkageEvidenceTypes"/>, several joined with ';'.</param>
    /// <param name="includeVersionPragma">Start with the <c>##agp-version 2.1</c> pragma line (recommended by the specification).</param>
    /// <exception cref="ArgumentNullException">An argument is null.</exception>
    /// <exception cref="ArgumentException">A value outside the accepted sets, an invalid combination, or a scaffold that cannot be written.</exception>
    public static string FormatAgp(
        IEnumerable<ScaffoldStructure> scaffolds, string gapType, bool linkage, string linkageEvidence, bool includeVersionPragma = true)
    {
        ArgumentNullException.ThrowIfNull(scaffolds);
        ArgumentNullException.ThrowIfNull(gapType);
        ArgumentNullException.ThrowIfNull(linkageEvidence);
        ValidateAgpGapColumns(gapType, linkage, linkageEvidence);

        string yesNo = linkage ? "yes" : "no";
        var sb = new StringBuilder();
        if (includeVersionPragma) sb.Append("##agp-version\t2.1\n");
        foreach (var s in scaffolds)
        {
            var parts = new List<(int Start, int End, bool IsGap, string Id, int Length, string Type)>();
            foreach (var c in s.Contigs) parts.Add((c.Start, c.End, false, c.ContigId, c.End - c.Start + 1, "W"));
            foreach (var g in s.Gaps) parts.Add((g.Start, g.End, true, "", g.Length, g.AgpComponentType));
            parts.Sort((a, b) => a.Start.CompareTo(b.Start));
            if (parts.Count == 0 || (!AgpBiologicalGapTypes.Contains(gapType) && (parts[0].IsGap || parts[^1].IsGap)))
                throw new ArgumentException(
                    $"Scaffold '{s.ScaffoldId}' is empty or starts or ends with a gap; an AGP contig/scaffold object must begin and end with a component " +
                    "(only chromosomes start or end with the biological gap types).", nameof(scaffolds));
            for (int i = 1; i < parts.Count; i++)
                if (parts[i].Start != parts[i - 1].End + 1)
                    throw new ArgumentException($"Scaffold '{s.ScaffoldId}' has overlapping or non-contiguous parts.", nameof(scaffolds));

            int part = 0;
            foreach (var p in parts)
            {
                part++;
                sb.Append(s.ScaffoldId).Append('\t')
                  .Append((p.Start + 1).ToString(CultureInfo.InvariantCulture)).Append('\t')
                  .Append((p.End + 1).ToString(CultureInfo.InvariantCulture)).Append('\t')
                  .Append(part.ToString(CultureInfo.InvariantCulture)).Append('\t')
                  .Append(p.Type).Append('\t');
                if (p.IsGap)
                    sb.Append(p.Length.ToString(CultureInfo.InvariantCulture)).Append('\t').Append(gapType).Append('\t')
                      .Append(yesNo).Append('\t').Append(linkageEvidence).Append('\n');
                else
                    sb.Append(p.Id).Append("\t1\t").Append(p.Length.ToString(CultureInfo.InvariantCulture)).Append("\t+\n");
            }
        }

        return sb.ToString();
    }

    private static void ValidateAgpGapColumns(string gapType, bool linkage, string linkageEvidence)
    {
        if (!AgpGapTypes.Contains(gapType))
            throw new ArgumentException($"gapType '{gapType}' is not an AGP v2.1 gap type ({string.Join(", ", AgpGapTypes)}).", nameof(gapType));
        bool allowed = gapType switch
        {
            "scaffold" or "contamination" => linkage,
            "contig" => !linkage,
            "repeat" => true,
            _ => !linkage && AgpBiologicalGapTypes.Contains(gapType),
        };
        if (!allowed)
            throw new ArgumentException(
                $"gap type '{gapType}' with linkage '{(linkage ? "yes" : "no")}' is an invalid AGP v2.1 combination " +
                "(scaffold/contamination need yes; contig and the biological types need no; repeat takes either).", nameof(linkage));

        var tokens = linkageEvidence.Split(';');
        foreach (var t in tokens)
            if (!AgpLinkageEvidenceTypes.Contains(t))
                throw new ArgumentException(
                    $"linkageEvidence '{t}' is not an AGP v2.1 linkage evidence type ({string.Join(", ", AgpLinkageEvidenceTypes)}).", nameof(linkageEvidence));
        if (tokens.Contains("na") && tokens.Length > 1)
            throw new ArgumentException("'na' cannot be combined with other linkage evidence.", nameof(linkageEvidence));
        if (!linkage && linkageEvidence != "na")
            throw new ArgumentException("With linkage 'no' the linkage evidence must be 'na'.", nameof(linkageEvidence));
        if (linkage && linkageEvidence == "na")
            throw new ArgumentException("With linkage 'yes' the linkage evidence cannot be 'na'.", nameof(linkageEvidence));
        if (gapType == "contamination" && linkageEvidence != "unspecified")
            throw new ArgumentException("A contamination gap carries the linkage evidence 'unspecified'.", nameof(linkageEvidence));
    }
}
