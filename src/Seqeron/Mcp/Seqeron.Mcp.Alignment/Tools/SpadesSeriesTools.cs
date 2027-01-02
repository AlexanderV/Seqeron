using System.ComponentModel;
using ModelContextProtocol.Server;
using static Seqeron.Mcp.Alignment.Tools.SpadesInputs;
using Seqeron.Genomics.Alignment;

namespace Seqeron.Mcp.Alignment.Tools;

/// <summary>Result of <c>analyze_spades_series</c>: the three files of <c>spades.py --series-analysis</c>.</summary>
public record SpadesSeriesResultDto(string EdgesFasta, string EdgeProfiles, string EdgeFragmentProfiles, int ProfiledKmers);

public partial class AlignmentTools
{
    [McpServerTool(Name = "analyze_spades_series", Title = "Assembly — SPAdes Series Analysis (spades.py --series-analysis)", ReadOnly = true)]
    [Description("Per-edge abundance profiles across a series of samples, as the SeriesAnalysis stage of SPAdes 3.15.5 (`spades.py --meta --series-analysis <yaml>`): the reads are assembled up to the graph on which pair information is counted and every canonical edge (and every fragmentSize piece) gets, per sample, the winsorised mean of the multiplicities of its k-mers (none when fewer than 70 % of its k-mers have a profile). Returns edges_sqn (FASTA), edges_mpl and edge_fragments_mpl (lines 'id length a1 ... an '). The profiles are either the .kmm / .bpr files of SPAdes' kmer_multiplicity_counter (base64) or per-sample k-mer counts combined by its rules. Verified file for file against spades-core. In memory and single-threaded.")]
    public static SpadesSeriesResultDto AnalyzeSpadesSeries(
        [Description("Reads of the assembled sample: consecutive mates (read 2i, read 2i + 1) of one paired library unless libraries gives readIndices (consecutive mates need an even number of reads, as spades.py).")] string[] reads,
        [Description("k of the multiplicity index (2..128; independent of the assembly k).")] int profileK,
        [Description("min_len of the config: shorter edges and trailing pieces are skipped.")] int minLength,
        [Description("frag_size of the config (> 0).")] int fragmentSize,
        [Description("One object per sample {kmer: count} (counts >= 0; both strands are added up). Give this or kmmBase64 + bprBase64.")] Dictionary<string, long>[]? sampleKmerCounts = null,
        [Description("<kmer_mult>.kmm, base64.")] string? kmmBase64 = null,
        [Description("<kmer_mult>.bpr, base64.")] string? bprBase64 = null,
        [Description("sample_cnt of the config; required with kmmBase64.")] int? sampleCount = null,
        [Description("kmer_multiplicity_counter -s with sampleKmerCounts (default 1): samples that must hold a k-mer.")] int minSamples = 1,
        [Description("kmer_multiplicity_counter -m with sampleKmerCounts (default 5): a k-mer of a single sample needs a larger count.")] int minMultiplicity = 5,
        [Description("Paired-end libraries {insertSize, insertSizeDeviation?, orientation?, readIndices?, type?}; omitted = one FR library of consecutive mates.")] SpadesLibraryInput[]? libraries = null,
        [Description("Strictly increasing odd k sizes of the assembly; omitted = the choice of spades.py for the mode.")] int[]? kSizes = null,
        [Description("spades.py assembly mode: meta (default), default, sc, isolate, plasmid or rnaviral.")] string? mode = "meta")
    {
        RequireItems(reads);
        RequireItems(sampleKmerCounts);
        RequireItems(libraries);
        if (reads is null || reads.Length == 0)
            throw new ArgumentException("At least one read is required.", nameof(reads));
        bool files = kmmBase64 is not null || bprBase64 is not null;
        if (files == (sampleKmerCounts is not null) || (files && (kmmBase64 is null || bprBase64 is null || sampleCount is null)))
            throw new ArgumentException("Give sampleKmerCounts, or kmmBase64 with bprBase64 and sampleCount.", nameof(sampleKmerCounts));
        var assemblyMode = ParseSpadesMode(mode);
        var libs = libraries?.Select(l => ToSpadesLibrary(l, nameof(libraries))).ToList()
            ?? new List<SpadesPairedLibrary> { new(300) };
        try
        {
            var profiles = files
                ? SpadesKmerProfiles.Read(Convert.FromBase64String(kmmBase64!), Convert.FromBase64String(bprBase64!), profileK, sampleCount!.Value)
                : SpadesKmerProfiles.Combine(sampleKmerCounts!, profileK, minSamples, minMultiplicity);
            var graph = SequenceAssembler.AssembleDeBruijnSpadesPairInfo(reads, kSizes, libs, mode: assemblyMode);
            var result = SequenceAssembler.AnalyzeSpadesSeries(graph, profiles, minLength, fragmentSize);
            return new SpadesSeriesResultDto(result.EdgesFasta, result.EdgeProfiles, result.EdgeFragmentProfiles, profiles.Count);
        }
        catch (Exception e) when (e is FormatException or InvalidOperationException or NotSupportedException)
        {
            throw new ArgumentException(e.Message, nameof(reads), e);
        }
    }
}
