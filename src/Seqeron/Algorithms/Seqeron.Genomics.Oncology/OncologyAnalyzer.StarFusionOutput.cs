using System.Globalization;

namespace Seqeron.Genomics.Oncology;

/// <content>
/// The result tables of STAR-Fusion (commit b200123): number formats of <c>STAR-Fusion.filter</c>, <c>incorporate_FFPM_into_final_report.pl</c>, <c>append_breakpoint_junction_info.pl</c>, columns of <c>column_exclusions.pl</c> and
/// <c>fusion_to_coding_region_effect.pl</c>, field rules of <c>DelimParser.pm</c>, with which the later scripts of STAR-Fusion read the tables. BSD 3-clause licence (Broad Institute).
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
        ("#FusionName", (call, _) => call.Gene5Prime + "--" + call.Gene3Prime),
        ("JunctionReadCount", (call, _) => call.JunctionReads.ToString(CultureInfo.InvariantCulture)),
        ("SpanningFragCount", (call, _) => call.DiscordantMates.ToString(CultureInfo.InvariantCulture)),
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

    private static string StarSpliceType(FusionCandidate candidate)
    {
        string withJunctionReads = candidate.NonReferenceSplice ? "INCL_NON_REF_SPLICE" : "ONLY_REF_SPLICE";
        return candidate.NoJunctionReadsIdentified ? "NO_JUNCTION_READS_IDENTIFIED" : withJunctionReads;
    }

    private static string StarFixed(double value, int decimals) => double.IsNaN(value) ? StarNotAvailable : value.ToString("F" + decimals, CultureInfo.InvariantCulture);

    private static string StarReadNames(IReadOnlyCollection<string>? names) => names is { Count: > 0 } ? string.Join(',', names.Order(StringComparer.Ordinal)) : ".";

    #endregion
}
