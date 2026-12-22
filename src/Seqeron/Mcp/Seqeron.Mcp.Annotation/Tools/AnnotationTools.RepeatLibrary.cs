using System.ComponentModel;
using ModelContextProtocol.Server;
using Seqeron.Genomics.Annotation;
using Seqeron.Genomics.Infrastructure;

namespace Seqeron.Mcp.Annotation.Tools;

/// <summary>One annotated repeat copy (annotate_repeats_with_library).</summary>
public record RepeatLibraryHitDto(string Name, string RepeatClass, string? Family, string? Accession, string Label,
    int Start, int End, string Strand, int Score, double PercentIdentity, int LibraryStart, int LibraryEnd, int LibraryLength);

/// <summary>Result of annotate_repeats_with_library.</summary>
public record AnnotateRepeatsWithLibraryResult(int LibraryFamilies, IReadOnlyList<RepeatLibraryHitDto> Hits);

/// <summary>
/// MCP tool that annotates repeats against a user-supplied repeat-consensus library file (Dfam-RepeatMasker.lib /
/// Dfam EMBL). The wrapper validates the path and delegates to <see cref="RepeatLibrary"/> and
/// <see cref="RepeatLibraryAnnotator"/>.
/// </summary>
public partial class AnnotationTools
{
    /// <summary>Annotate repeats in a DNA sequence against a locally downloaded repeat-consensus library.</summary>
    [McpServerTool(Name = "annotate_repeats_with_library", Title = "Annotation — Annotate Repeats With Library", ReadOnly = true)]
    [Description("Annotate interspersed repeats in a DNA sequence against a repeat-consensus library file on the server's disk (Dfam-RepeatMasker.lib or Dfam-curated_only-1.embl / Dfam-1.embl, optionally .gz; nothing is downloaded or bundled, Dfam is CC0 1.0). Each consensus is searched on both strands: exact k-mer seeds nominate candidate regions, which are aligned with affine-gap Smith-Waterman-Gotoh; hits scoring >= minScore are returned (family, class, start, end 0-based half-open, strand, score, percent identity, consensus coordinates) after cross_match -masklevel overlap resolution. Defaults follow RepeatMasker's search recipe (match 9, mismatch -12, gapOpen -25, gapExtend -5, minScore 225) but not its GC-dependent matrices: this is a documented analogue, not RepeatMasker.")]
    public static AnnotateRepeatsWithLibraryResult AnnotateRepeatsWithLibrary(
        [Description("DNA sequence to annotate (case-insensitive)")] string dnaSequence,
        [Description("Path to the repeat library file (Dfam-RepeatMasker.lib / Dfam EMBL, optionally .gz); must exist")] string libraryPath,
        [Description("Minimum Smith-Waterman-Gotoh score of a hit (>= 1; default 225 = RepeatMasker -cutoff)")] int minScore = 225,
        [Description("Match score (> 0; default 9)")] int? match = null,
        [Description("Mismatch score (default -12)")] int? mismatch = null,
        [Description("Gap-open score; a gap of length k scores gapOpen + k*gapExtend (default -25)")] int? gapOpen = null,
        [Description("Gap-extend score (default -5)")] int? gapExtend = null,
        [Description("Seed k-mer length 4..12 (default 11)")] int seedLength = 11,
        [Description("Minimum seeds per candidate region (>= 1; default 2)")] int minSeedHits = 2,
        [Description("cross_match -masklevel 0..101: a hit is reported when at least (100 - maskLevel)% of it lies outside higher-scoring hits (default 80)")] int maskLevel = 80)
    {
        if (string.IsNullOrEmpty(dnaSequence))
            throw new ArgumentException("Sequence cannot be null or empty", nameof(dnaSequence));
        if (string.IsNullOrWhiteSpace(libraryPath))
            throw new ArgumentException("libraryPath cannot be null or empty", nameof(libraryPath));
        if (!File.Exists(libraryPath))
            throw new ArgumentException($"Repeat library file not found: '{libraryPath}'", nameof(libraryPath));

        var defaults = new RepeatAnnotationOptions().Scoring;
        var options = new RepeatAnnotationOptions
        {
            MinScore = minScore,
            Scoring = new ScoringMatrix(match ?? defaults.Match, mismatch ?? defaults.Mismatch,
                gapOpen ?? defaults.GapOpen, gapExtend ?? defaults.GapExtend),
            SeedLength = seedLength,
            MinSeedHits = minSeedHits,
            MaskLevel = maskLevel,
        };

        var library = RepeatLibrary.Load(libraryPath);
        var hits = RepeatLibraryAnnotator.AnnotateRepeats(dnaSequence, library, options)
            .Select(h => new RepeatLibraryHitDto(h.Name, h.RepeatClass, h.Family, h.Accession, h.Label, h.Start, h.End,
                h.Strand.ToString(), h.Score, h.PercentIdentity, h.LibraryStart, h.LibraryEnd, h.LibraryLength))
            .ToList();
        return new AnnotateRepeatsWithLibraryResult(library.Count, hits);
    }
}
