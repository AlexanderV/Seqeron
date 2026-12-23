using System.ComponentModel;
using ModelContextProtocol.Server;
using Seqeron.Genomics.Metagenomics;

namespace Seqeron.Mcp.Metagenomics.Tools;

// Marker-gene quality control and TETRA signatures: bindings only, the computation is MetagenomicsAnalyzer's.
public partial class MetagenomicsTools
{
    /// <summary>CheckM-style completeness, contamination and strain heterogeneity of a bin.</summary>
    [McpServerTool(Name = "estimate_bin_quality", Title = "Metagenomics — Marker-gene Bin Quality", ReadOnly = true)]
    [Description("CheckM-style completeness, contamination and strain heterogeneity of a genome bin (Parks 2015). Give the bin as exactly one of genes (protein sequences, searched with the marker HMMs; names scaffold_number enable merging of adjacent-gene hits) or markerCounts (copy number per marker; no strain heterogeneity). Markers: the bundled domain-level CC0 Pfam sets (markerSet \"bacteria\" = 6 bac120, \"archaea\" = 35 ar122, \"ribosomal\" = 9) or caller-supplied HMMER3 profiles (hmmProfiles) / collocated sets (markerSets). Not lineage-specific CheckM (no reference-tree placement).")]
    public static BinQualityResult EstimateBinQuality(
        [Description("The bin's predicted proteins (unique gene id + amino-acid sequence).")] IReadOnlyList<ProteinInput>? genes = null,
        [Description("Copy number of each marker found in the bin.")] IReadOnlyList<MarkerCountItem>? markerCounts = null,
        [Description("Bundled set: \"bacteria\" (default), \"archaea\" or \"ribosomal\". Ignored when hmmProfiles (genes) or markerSets (markerCounts) is given.")] string markerSet = "bacteria",
        [Description("genes only: HMMER3 ASCII profile files (contents; each may hold several profiles), replacing the bundled HMMs. Marker id = accession, else name.")] IReadOnlyList<string>? hmmProfiles = null,
        [Description("Collocated marker sets (lists of marker ids). Default: one set per marker.")] IReadOnlyList<IReadOnlyList<string>>? markerSets = null,
        [Description("genes only: merge hits to one marker on consecutive genes (CheckM default true).")] bool mergeAdjacentGenes = true,
        [Description("genes only: content of Pfam-A.hmm.dat, enabling CheckM's best-hit-per-clan filter.")] string? pfamClansText = null,
        [Description("genes only: amino-acid identity above which two copies count as strain variation (CheckM 0.9).")] double aaiStrainThreshold = 0.9,
        [Description("markerCounts only: CheckM --individual_markers (markers scored one by one, not averaged over sets).")] bool individualMarkers = false)
    {
        if (genes is null == markerCounts is null)
            throw new ArgumentException("Supply exactly one of genes or markerCounts.", nameof(genes));

        if (genes is null)
        {
            if (hmmProfiles is not null || pfamClansText is not null)
                throw new ArgumentException("hmmProfiles and pfamClansText need genes.", nameof(hmmProfiles));
            var counts = new Dictionary<string, int>(StringComparer.Ordinal);
            foreach (var c in markerCounts!)
            {
                if (!counts.TryAdd(c.MarkerId, c.Count))
                    throw new ArgumentException($"Duplicate marker id '{c.MarkerId}'.", nameof(markerCounts));
            }

            var sets = markerSets is null ? BundledSets(markerSet) : ToMarkerSets(markerSets);
            var q = MetagenomicsAnalyzer.EstimateBinQualityFromMarkerCounts(sets, counts, individualMarkers);
            return ToBinQuality(q, counts.Select(c => new MarkerCopiesItem(c.Key, c.Value)));
        }

        if (individualMarkers)
            throw new ArgumentException("individualMarkers needs markerCounts.", nameof(individualMarkers));

        IReadOnlyList<MetagenomicsAnalyzer.MarkerHmm> hmms;
        IReadOnlyList<MetagenomicsAnalyzer.MarkerSet> genesSets;
        if (hmmProfiles is null)
        {
            var bundled = BundledSets(markerSet);
            hmms = markerSet.ToLowerInvariant() switch
            {
                "bacteria" => MetagenomicsAnalyzer.LoadBundledBacterialMarkerHmms(),
                "archaea" => MetagenomicsAnalyzer.LoadBundledArchaealMarkerHmms(),
                _ => MetagenomicsAnalyzer.LoadBundledRibosomalMarkerHmms()
            };
            genesSets = markerSets is null ? bundled : ToMarkerSets(markerSets);
        }
        else
        {
            var loaded = new List<MetagenomicsAnalyzer.MarkerHmm>();
            foreach (var text in hmmProfiles)
            {
                // A file may hold several profiles, each closed by a "//" line.
                foreach (var profile in SplitProfiles(text))
                {
                    using var reader = new StringReader(profile);
                    loaded.AddRange(MetagenomicsAnalyzer.LoadMarkerHmms(new[] { reader }));
                }
            }

            hmms = loaded;
            genesSets = markerSets is null
                ? loaded.Select(h => new MetagenomicsAnalyzer.MarkerSet(new[] { h.MarkerId })).ToList()
                : ToMarkerSets(markerSets);
        }

        MetagenomicsAnalyzer.PfamClanInfo? clans = null;
        if (pfamClansText is not null)
        {
            using var clanReader = new StringReader(pfamClansText);
            clans = MetagenomicsAnalyzer.ParsePfamClans(clanReader);
        }

        var assessment = MetagenomicsAnalyzer.AssessBinFromGenes(
            genes.Select(g => (g.GeneId, g.ProteinSequence)), genesSets, hmms,
            new MetagenomicsAnalyzer.MarkerDetectionOptions(clans, mergeAdjacentGenes), aaiStrainThreshold);
        return ToBinQuality(assessment.Quality, assessment.Hits.Select(h => new MarkerCopiesItem(
            h.Key, h.Value.Count, h.Value.SelectMany(hit => hit.GeneIds).ToList())));
    }

    /// <summary>TETRA tetranucleotide z-score signature of a DNA sequence.</summary>
    [McpServerTool(Name = "tetranucleotide_zscores", Title = "Metagenomics — TETRA Z-scores", ReadOnly = true)]
    [Description("TETRA (Teeling 2004) tetranucleotide z-scores of a DNA sequence extended by its reverse complement: all 256 words, expected counts from the 2nd-order Markov model. Words with a non-ACGT symbol are not counted.")]
    public static TetranucleotideZScoresResult TetranucleotideZScores(
        [Description("DNA sequence; join several contigs of one genome with N.")] string sequence)
    {
        var z = MetagenomicsAnalyzer.CalculateTetranucleotideZScores(sequence);
        return new TetranucleotideZScoresResult(z
            .OrderBy(e => e.Key, StringComparer.Ordinal)
            .Select(e => new TetranucleotideZScoreItem(e.Key, e.Value))
            .ToList());
    }

    /// <summary>Pearson correlation of the TETRA z-score signatures of two sequences.</summary>
    [McpServerTool(Name = "tetranucleotide_correlation", Title = "Metagenomics — TETRA Correlation", ReadOnly = true)]
    [Description("Pearson correlation of the TETRA (Teeling 2004) tetranucleotide z-score signatures of two DNA sequences (the TETRA genome-relatedness measure).")]
    public static TetranucleotideCorrelationResult TetranucleotideCorrelation(
        [Description("First DNA sequence.")] string sequenceA,
        [Description("Second DNA sequence.")] string sequenceB)
    {
        double r = MetagenomicsAnalyzer.TetranucleotideZScoreCorrelation(sequenceA, sequenceB);
        return new TetranucleotideCorrelationResult(double.IsNaN(r) ? null : r);
    }

    private static IReadOnlyList<MetagenomicsAnalyzer.MarkerSet> BundledSets(string markerSet) =>
        markerSet.ToLowerInvariant() switch
        {
            "bacteria" => MetagenomicsAnalyzer.BundledBacterialMarkerSets(),
            "archaea" => MetagenomicsAnalyzer.BundledArchaealMarkerSets(),
            "ribosomal" => MetagenomicsAnalyzer.BundledRibosomalMarkerSets(),
            _ => throw new ArgumentException($"Unknown markerSet '{markerSet}': use \"bacteria\", \"archaea\" or \"ribosomal\".", nameof(markerSet))
        };

    private static List<MetagenomicsAnalyzer.MarkerSet> ToMarkerSets(IReadOnlyList<IReadOnlyList<string>> sets) =>
        sets.Select(s => new MetagenomicsAnalyzer.MarkerSet(s)).ToList();

    private static IEnumerable<string> SplitProfiles(string text)
    {
        var profile = new System.Text.StringBuilder();
        using var lines = new StringReader(text);
        while (lines.ReadLine() is { } line)
        {
            profile.Append(line).Append('\n');
            if (line.TrimEnd() == "//")
            {
                yield return profile.ToString();
                profile.Clear();
            }
        }

        if (!string.IsNullOrWhiteSpace(profile.ToString()))
            yield return profile.ToString(); // unterminated: the parser reports it
    }

    private static BinQualityResult ToBinQuality(
        MetagenomicsAnalyzer.BinMarkerQuality q, IEnumerable<MarkerCopiesItem> copies) =>
        new(q.Completeness, q.Contamination, q.StrainHeterogeneity, q.MarkerSetCount, q.MarkerCount, q.MarkersPresent,
            copies.OrderBy(c => c.MarkerId, StringComparer.Ordinal).ToList());
}
