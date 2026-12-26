using System.Globalization;

namespace Seqeron.Genomics.Oncology;

/// <content>
/// The result tables of STAR-Fusion (commit b200123): number formats of <c>STAR-Fusion.filter</c>, <c>incorporate_FFPM_into_final_report.pl</c>, <c>append_breakpoint_junction_info.pl</c>, columns of <c>column_exclusions.pl</c> and
/// <c>fusion_to_coding_region_effect.pl</c>, the table by cell of <c>util/sc/starF_partition_final_by_sc.pl</c>, field rules of <c>DelimParser.pm</c>, with which the later scripts of STAR-Fusion read the tables. BSD 3-clause licence (Broad Institute).
/// </content>
public static partial class OncologyAnalyzer
{
    #region STAR-Fusion: the output tables (ONCO-FUSION-001)

    /// <summary>Options of <see cref="WriteStarFusionOutput"/>.</summary>
    /// <param name="Abridged">Without the columns <c>JunctionReads</c> and <c>SpanningFrags</c>: <c>fusion_predictions.abridged.tsv</c>.</param>
    /// <param name="IncludeFfpm">
    /// Whether the table has the column <c>FFPM</c>. STAR-Fusion leaves it out when the number of fragments of the sample is not known (<see cref="FusionFilterOptions.TotalRnaSeqFragments"/> = 0). <see langword="null"/> (default) = when a call has the value, or there
    /// are no calls.
    /// </param>
    /// <param name="CodingEffects">
    /// <c>--examine_coding_effect</c>: ten more columns with the effect on the coding sequences, usually together with <paramref name="Abridged"/> (<c>fusion_predictions.abridged.coding_effect.tsv</c>). The function returns the effects to print for a call,
    /// one line each; without any the line has <c>.</c> in these columns. <c>call =&gt; PredictStarFusionCodingEffects(call, annotation, reference).Take(1)</c> prints the best one as the original does, without <c>Take</c> the table is that of <c>--show_all</c>.
    /// </param>
    public sealed record StarFusionOutputOptions(bool Abridged = false, bool? IncludeFfpm = null, Func<FusionCall, IEnumerable<StarFusionCodingEffect>>? CodingEffects = null);

    private static readonly (string Name, Func<FusionCall, FusionCandidate, string?> Value)[] StarFusionColumns =
    [
        (StarFusionNameColumn, (call, _) => call.Gene5Prime + "--" + call.Gene3Prime),
        (StarJunctionReadCountColumn, (call, _) => call.JunctionReads.ToString(CultureInfo.InvariantCulture)),
        (StarSpanningFragCountColumn, (call, _) => call.DiscordantMates.ToString(CultureInfo.InvariantCulture)),
        ("est_J", (call, _) => StarFixed(call.EstimatedJunctionReads, 2)),
        ("est_S", (call, _) => StarFixed(call.EstimatedSpanningFragments, 2)),
        ("SpliceType", (_, c) => StarSpliceType(c)),
        ("LeftGene", (_, c) => LeftGeneOf(c)),
        ("LeftBreakpoint", (call, _) => call.LeftBreakpoint),
        ("RightGene", (_, c) => RightGeneOf(c)),
        ("RightBreakpoint", (call, _) => call.RightBreakpoint),
        (StarJunctionReadsColumn, (_, c) => StarReadNames(c.JunctionReadIds)),
        (StarSpanningFragmentsColumn, (_, c) => StarReadNames(c.SpanningFragmentIds)),
        ("LargeAnchorSupport", (_, c) => c.LargeAnchorSupport == true ? "YES_LDAS" : "NO_LDAS"),
        (StarFfpmColumn, (call, _) => double.IsNaN(call.Ffpm) ? StarNotAvailable : call.Ffpm.ToString("G15", CultureInfo.InvariantCulture).Replace('E', 'e')), // a sum in Perl, printed with %.15g
        ("LeftBreakDinuc", (_, c) => c.LeftBreakDinuc ?? "?"),
        ("LeftBreakEntropy", (_, c) => StarFixed(c.LeftBreakEntropy ?? double.NaN, 4)),
        ("RightBreakDinuc", (_, c) => c.RightBreakDinuc ?? "?"),
        ("RightBreakEntropy", (_, c) => StarFixed(c.RightBreakEntropy ?? double.NaN, 4)),
        ("annots", (_, c) => c.Annotations ?? "."),
    ];

    private static readonly (string Name, Func<StarFusionCodingEffect, string> Value)[] StarCodingEffectColumns =
    [
        ("CDS_LEFT_ID", e => e.LeftCdsId),
        ("CDS_LEFT_RANGE", e => string.Create(CultureInfo.InvariantCulture, $"1-{e.LeftCdsEnd}")),
        ("CDS_RIGHT_ID", e => e.RightCdsId),
        ("CDS_RIGHT_RANGE", e => string.Create(CultureInfo.InvariantCulture, $"{e.RightCdsStart}-{e.RightCdsLength}")),
        ("PROT_FUSION_TYPE", e => e.IsInFrame ? "INFRAME" : "FRAMESHIFT"),
        ("FUSION_MODEL", e => e.Model),
        ("FUSION_CDS", e => e.FusionCds),
        ("FUSION_TRANSL", e => e.FusionProtein),
        ("PFAM_LEFT", e => e.LeftDomains),
        ("PFAM_RIGHT", e => e.RightDomains),
    ];

    private const string StarFusionNameColumn = "#FusionName", StarJunctionReadCountColumn = "JunctionReadCount", StarSpanningFragCountColumn = "SpanningFragCount";
    private const string StarJunctionReadsColumn = "JunctionReads", StarSpanningFragmentsColumn = "SpanningFrags", StarFfpmColumn = "FFPM", StarNotAvailable = "NA";

    /// <summary>
    /// Writes the fusions as STAR-Fusion does: <c>star-fusion.fusion_predictions.tsv</c>, <c>.abridged.tsv</c> or <c>.abridged.coding_effect.tsv</c>, one line per call in the given order, every line with <c>\n</c> at its end.
    /// </summary>
    /// <remarks>
    /// Read names are written in ordinal order (in the original in random order). A value that the candidate does not have is written as the original writes "none": <c>NA</c> for estimated reads (<c>--skip_EM</c>), FFPM and entropies, <c>?</c> for dinucleotides,
    /// <c>.</c> for read names and annotations; a missing breakpoint is an empty field. Tabs and line breaks in a value become spaces.
    /// </remarks>
    /// <param name="writer">Receives the text.</param>
    /// <param name="calls">Result of <see cref="DetectFusions(IEnumerable{FusionCandidate}, FusionDetectionThresholds?, FusionFilterOptions?)"/>.</param>
    /// <param name="options">Options; <see langword="null"/> = the full table.</param>
    /// <exception cref="ArgumentNullException"><paramref name="writer"/> or <paramref name="calls"/> is null.</exception>
    /// <exception cref="ArgumentException">A call has no <see cref="FusionCall.Candidate"/>.</exception>
    public static void WriteStarFusionOutput(TextWriter writer, IEnumerable<FusionCall> calls, StarFusionOutputOptions? options = null)
    {
        ArgumentNullException.ThrowIfNull(writer);
        ArgumentNullException.ThrowIfNull(calls);
        options ??= new StarFusionOutputOptions();
        FusionCall[] rows = [.. calls];
        if (Array.Exists(rows, call => call.Candidate is null))
        {
            throw new ArgumentException($"A call has no {nameof(FusionCall.Candidate)}, which holds the columns of the table.", nameof(calls));
        }

        bool hasFfpm = options.IncludeFfpm ?? (rows.Length == 0 || Array.Exists(rows, call => !double.IsNaN(call.Ffpm)));
        var columns = Array.FindAll(StarFusionColumns, c => c.Name switch
        {
            StarJunctionReadsColumn or StarSpanningFragmentsColumn => !options.Abridged,
            StarFfpmColumn => hasFfpm,
            _ => true
        });

        WriteLine([.. columns.Select(c => c.Name), .. options.CodingEffects is null ? [] : StarCodingEffectColumns.Select(c => c.Name)]);
        foreach (FusionCall call in rows)
        {
            string?[] fields = Array.ConvertAll(columns, c => c.Value(call, call.Candidate!.Value));
            if (options.CodingEffects is not { } codingEffects)
            {
                WriteLine(fields);
                continue;
            }

            StarFusionCodingEffect?[] effects = [.. codingEffects(call)];
            foreach (StarFusionCodingEffect? effect in effects.DefaultIfEmpty())
            {
                WriteLine([.. fields, .. StarCodingEffectColumns.Select(c => effect is null ? "." : c.Value(effect))]);
            }
        }

        // DelimParser::Writer::write_row: "don't allow any delimiters to contaminate the field value", "also avoid newlines"; an undefined value is empty
        void WriteLine(IEnumerable<string?> fields) => writer.Write(string.Join('\t', fields.Select(f => f?.Replace('\t', ' ').Replace('\n', ' '))) + "\n");
    }

    /// <summary>
    /// Writes the fusions of single cells as <c>starF_partition_final_by_sc.pl</c> does from the table of <see cref="WriteStarFusionOutput"/>: one line per cell and fusion with the reads of this cell. The name of a read starts with the barcode of its cell and an
    /// <c>@</c> (<c>&amp;</c> in front of it is ignored), as in <c>ACGTACGT@UMI@read</c>; several reads with one UMI count one by one.
    /// </summary>
    /// <param name="writer">Receives the text.</param>
    /// <param name="calls">Result of <see cref="DetectFusions(IEnumerable{FusionCandidate}, FusionDetectionThresholds?, FusionFilterOptions?)"/>.</param>
    /// <param name="abridged">Without the columns <c>JunctionReads</c> and <c>SpanningFrags</c>.</param>
    /// <exception cref="ArgumentNullException"><paramref name="writer"/> or <paramref name="calls"/> is null.</exception>
    /// <exception cref="ArgumentException">A call has no <see cref="FusionCall.Candidate"/>.</exception>
    public static void WriteStarFusionOutputByCell(TextWriter writer, IEnumerable<FusionCall> calls, bool abridged = false)
    {
        ArgumentNullException.ThrowIfNull(writer);
        using var table = new StringWriter(CultureInfo.InvariantCulture);
        WriteStarFusionOutput(table, calls);
        WriteStarFusionOutputByCell(writer, table.ToString().TrimEnd('\n').Split('\n'), abridged);
    }

    /// <summary>
    /// <c>starF_partition_final_by_sc.pl</c>: divides the lines of <c>star-fusion.fusion_predictions.tsv</c> among the cells. The result has the column <c>Cell</c> behind the first one and none of the columns <c>est_J</c>, <c>est_S</c> and <c>FFPM</c>; the read
    /// columns and their counts are those of the cell. The lines of a cell are sorted by the number of junction reads; a fusion with spanning fragments only is left out in a cell that has a line with junction reads for the same pair of genes.
    /// </summary>
    /// <remarks>Cells and reads are in ordinal order (in the original in the random order of a Perl hash); lines of a cell with equally many junction reads keep the order of the table, as in the original.</remarks>
    /// <param name="writer">Receives the text, every line with <c>\n</c> at its end.</param>
    /// <param name="table">Lines of the full table with its header, without line breaks.</param>
    /// <param name="abridged">
    /// Without the columns <c>JunctionReads</c> and <c>SpanningFrags</c>: <c>star-fusion.fusion_predictions.tsv.samples_deconvolved.abridged.tsv</c>, otherwise <c>.samples_deconvolved.tsv</c>.
    /// </param>
    /// <exception cref="ArgumentNullException">An argument is null.</exception>
    /// <exception cref="ArgumentException">The table has no header or no column <c>JunctionReads</c>, <c>SpanningFrags</c> (they are missing in the abridged table) or <c>#FusionName</c>, or a line has another number of fields.</exception>
    public static void WriteStarFusionOutputByCell(TextWriter writer, IEnumerable<string> table, bool abridged = false)
    {
        ArgumentNullException.ThrowIfNull(writer);
        ArgumentNullException.ThrowIfNull(table);
        string[][] lines = [.. table.Select(line => line.Split('\t'))];
        string[] header = lines.FirstOrDefault() ?? [];
        int junctionReads = Array.IndexOf(header, StarJunctionReadsColumn), spanningFragments = Array.IndexOf(header, StarSpanningFragmentsColumn), name = Array.IndexOf(header, StarFusionNameColumn);
        if (junctionReads < 0 || spanningFragments < 0 || name < 0 || Array.Exists(lines, line => line.Length != header.Length))
        {
            throw new ArgumentException($"The table lacks one of the columns {StarFusionNameColumn}, {StarJunctionReadsColumn} and {StarSpanningFragmentsColumn}, or a line has not as many fields as the header.", nameof(table));
        }

        var rows = new List<(string Cell, int JunctionReads, string[] Fields)>();
        foreach (string[] line in lines.Skip(1))
        {
            ILookup<string, string> junctionByCell = StarReadsByCell(line[junctionReads]), spanningByCell = StarReadsByCell(line[spanningFragments]);
            rows.AddRange(junctionByCell.Concat(spanningByCell).Select(g => g.Key).Distinct().Select(cell =>
            {
                string[] fields = [.. line.Select((field, i) => header[i] switch
                {
                    StarJunctionReadCountColumn => Count(junctionByCell[cell]),
                    StarSpanningFragCountColumn => Count(spanningByCell[cell]),
                    StarJunctionReadsColumn => StarReadNames([.. junctionByCell[cell]]),
                    StarSpanningFragmentsColumn => StarReadNames([.. spanningByCell[cell]]),
                    _ => field
                })];
                return (cell, junctionByCell[cell].Count(), fields);
            }));
        }

        bool IsReadColumn(int column) => header[column] is StarJunctionReadsColumn or StarSpanningFragmentsColumn; // column_exclusions.pl
        bool[] isWritten = [.. header.Select((column, i) => !(abridged && IsReadColumn(i))
            && (i == 0 || !(column.Contains("est_J", StringComparison.Ordinal) || column.Contains("est_S", StringComparison.Ordinal) || column.Contains(StarFfpmColumn, StringComparison.Ordinal))))];
        void WriteLine(string[] fields, string cell) => writer.Write(string.Join('\t', fields.Where((_, i) => isWritten[i]).Take(1).Append(cell).Concat(fields.Where((_, i) => isWritten[i]).Skip(1))) + "\n");
        WriteLine(header, "Cell");
        foreach (var cell in rows.GroupBy(r => r.Cell).OrderBy(g => g.Key, StringComparer.Ordinal))
        {
            // a line without junction reads comes after all with some
            HashSet<string> withJunctionReads = [.. cell.Where(r => r.JunctionReads > 0).Select(r => r.Fields[name])];
            foreach (var row in cell.Where(r => r.JunctionReads > 0 || !withJunctionReads.Contains(r.Fields[name])).OrderByDescending(r => r.JunctionReads))
            {
                WriteLine(row.Fields, row.Cell);
            }
        }

        static string Count(IEnumerable<string> reads) => reads.Count().ToString(CultureInfo.InvariantCulture);
    }

    /// <summary><c>partition_by_cell</c>.</summary>
    private static ILookup<string, string> StarReadsByCell(string reads)
    {
        string[] names = reads is "." or "" ? [] : reads.TrimEnd(',').Split(',');
        return names.Distinct().ToLookup(
            read =>
            {
                string cell = read.Split('@')[0];
                return cell.StartsWith('&') ? cell[1..] : cell;
            }, StringComparer.Ordinal);
    }

    private static string StarSpliceType(FusionCandidate candidate)
    {
        string withJunctionReads = candidate.NonReferenceSplice ? "INCL_NON_REF_SPLICE" : "ONLY_REF_SPLICE";
        return candidate.NoJunctionReadsIdentified ? "NO_JUNCTION_READS_IDENTIFIED" : withJunctionReads;
    }

    private static string StarFixed(double value, int decimals) => double.IsNaN(value) ? StarNotAvailable : value.ToString("F" + decimals, CultureInfo.InvariantCulture);

    private static string StarReadNames(IReadOnlyCollection<string>? names) => names is { Count: > 0 } ? string.Join(',', names.Order(StringComparer.Ordinal)) : ".";

    #endregion
}
