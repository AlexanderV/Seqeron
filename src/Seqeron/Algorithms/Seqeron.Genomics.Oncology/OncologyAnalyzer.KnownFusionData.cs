using System.IO.Compression;

namespace Seqeron.Genomics.Oncology;

/// <summary>
/// Bundled known-fusion lists (ONCO-FUSION-002): the files Arriba v2.5.1 ships in <c>database/known_fusions_*.tsv.gz</c>
/// (MIT), whose content comes from the Mitelman Database (CC BY 4.0). Notices: <c>Resources/ARRIBA_NOTICE.txt</c>.
/// </summary>
public static partial class OncologyAnalyzer
{
    /// <summary>Human genome assembly of a bundled coordinate-based list.</summary>
    public enum HumanAssembly
    {
        /// <summary>GRCh38 / hg38.</summary>
        GRCh38,

        /// <summary>GRCh37 / hg19 / hs37d5.</summary>
        GRCh37,
    }

    private static readonly Lazy<IReadOnlyList<string>> KnownFusionLinesGrch38 =
        new(() => ReadBundledKnownFusionLines("arriba_known_fusions_hg38_GRCh38_v2.5.1.tsv.gz"));

    private static readonly Lazy<IReadOnlyList<string>> KnownFusionLinesGrch37 =
        new(() => ReadBundledKnownFusionLines("arriba_known_fusions_hg19_hs37d5_GRCh37_v2.5.1.tsv.gz"));

    private static readonly Lazy<IReadOnlyDictionary<string, string>> MitelmanFusions = new(ParseBundledMitelmanFusions);

    /// <summary>
    /// The lines of Arriba's bundled known-fusion list, unmodified: a comment line <c>#GENE5&lt;TAB&gt;GENE3</c> followed by one or
    /// more lines <c>range5&lt;TAB&gt;range3&lt;TAB&gt;tag</c>. Pass them to <see cref="RecoverArribaKnownFusions"/>.
    /// </summary>
    /// <param name="assembly">Assembly of the coordinates.</param>
    /// <exception cref="ArgumentOutOfRangeException">Unknown <paramref name="assembly"/>.</exception>
    public static IReadOnlyList<string> GetBundledArribaKnownFusionLines(HumanAssembly assembly = HumanAssembly.GRCh38) => assembly switch
    {
        HumanAssembly.GRCh38 => KnownFusionLinesGrch38.Value,
        HumanAssembly.GRCh37 => KnownFusionLinesGrch37.Value,
        _ => throw new ArgumentOutOfRangeException(nameof(assembly), assembly, "Unknown assembly."),
    };

    /// <summary>
    /// The gene pairs of the bundled lists (union of both assemblies, 545 pairs) as a map for <see cref="MatchKnownFusions"/>: HGNC designation
    /// <c>5'::3'</c> → tag (<c>"Mitelman"</c>). Keys compare case-insensitively. The order of the partners is that of the
    /// list (5' first), so the lookup stays directional. Membership means "recorded in the Mitelman Database (2020 selection
    /// by Arriba)", not clinical significance; the list is a snapshot and uses the gene symbols of that release.
    /// </summary>
    public static IReadOnlyDictionary<string, string> GetBundledMitelmanFusions() => MitelmanFusions.Value;

    private static IReadOnlyDictionary<string, string> ParseBundledMitelmanFusions()
    {
        var fusions = new Dictionary<string, string>(StringComparer.OrdinalIgnoreCase);
        // Union: three pairs (NOTCH2::SEC22B, NUP98::WHSC1L1, VGLL4::TMEM40) are present in the GRCh37 file only.
        foreach (IReadOnlyList<string> lines in new[] { KnownFusionLinesGrch38.Value, KnownFusionLinesGrch37.Value })
        {
            for (int i = 0; i + 1 < lines.Count; i++)
            {
                if (lines[i].Length > 0 && lines[i][0] == '#')
                {
                    string[] genes = lines[i][1..].Split('\t');
                    fusions[GetFusionAnnotation(genes[0], genes[1])] = lines[i + 1].Split('\t')[2];
                }
            }
        }

        return fusions.AsReadOnly();
    }

    private static IReadOnlyList<string> ReadBundledKnownFusionLines(string fileName)
    {
        string resource = "Seqeron.Genomics.Oncology.Resources." + fileName;
        using Stream raw = typeof(OncologyAnalyzer).Assembly.GetManifestResourceStream(resource)
            ?? throw new InvalidOperationException($"Bundled resource '{resource}' was not found.");
        using var reader = new StreamReader(new GZipStream(raw, CompressionMode.Decompress));
        var lines = new List<string>();
        while (reader.ReadLine() is { } line)
        {
            lines.Add(line);
        }

        return lines.AsReadOnly();
    }
}
