namespace Seqeron.Genomics.Tests.TestData.AlphaSatellite;

/// <summary>
/// Slices of the CC0 T2T-CHM13v2.0 assembly (UCSC hs1). Each header gives the 0-based half-open coordinates and the
/// annotation of the T2T centromere/satellite track (censat), e.g. <c>hor_7_2(S1C7H1L)</c>: family 1, chromosome 7, live HOR.
/// </summary>
internal static class AlphaSatelliteSlices
{
    private static readonly Lazy<Dictionary<string, string>> Slices = new(Load);

    internal static string Get(string name) => Slices.Value[name];

    /// <summary>A family-resolved consensus monomer of the library.</summary>
    internal static string Consensus(string name) =>
        ChromosomeAnalyzer.LoadSuprachromosomalFamilyReference().Single(m => m.Name == name).Sequence;

    private static Dictionary<string, string> Load()
    {
        using var stream = typeof(AlphaSatelliteSlices).Assembly.GetManifestResourceStream(
            "Seqeron.Genomics.Tests.TestData.AlphaSatellite.chm13_v2_censat_slices.fasta")!;
        using var reader = new StreamReader(stream);
        return reader.ReadToEnd().Split('>', StringSplitOptions.RemoveEmptyEntries)
            .Select(record => record.Split('\n', 2))
            .ToDictionary(r => r[0].Split(' ')[0], r => r[1].Replace("\n", ""));
    }
}
