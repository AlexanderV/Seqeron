using System.Text.Json.Serialization;

namespace Seqeron.Genomics.Alignment;

// ASSEMBLY-SCAFFOLD-001 P40: the *_OPTIONS variables of the abyss-pe make file. The make file appends each of them after its own arguments, so an option given
// here replaces the value the pipeline variable would set (DISTANCEEST_OPTIONS is the exception: it stands before -l -s -n). Every property is an option of the
// stage program that the port of the stage implements; null keeps what the pipeline passes.

/// <summary><c>ABYSS_OPTIONS</c> (<c>ABYSS</c>, <c>ABYSS-P</c>, <c>abyss-paired-dbg</c>, <c>abyss-bloom-dbg</c>) beyond the pipeline variables.</summary>
public sealed record AbyssPeAbyssStageOptions
{
    /// <summary><c>--no-chastity</c> (false): keep the reads that failed the chastity filter.</summary>
    public bool? Chastity { get; init; }
    /// <summary><c>--no-trim-masked</c> (false): keep the lower-case (masked) ends of the reads.</summary>
    public bool? TrimMasked { get; init; }
}

/// <summary><c>RRESOLVER_OPTIONS</c> (<c>abyss-rresolver-short</c>, <c>B=</c> only).</summary>
public sealed record AbyssPeRResolverStageOptions
{
    /// <summary><c>-t</c>: path support threshold (4).</summary>
    public int? Threshold { get; init; }
    /// <summary><c>-x</c>: r-mers extracted per read (4).</summary>
    public int? Extract { get; init; }
    /// <summary><c>-m</c>: minimum sliding window moves (18).</summary>
    public int? MinTests { get; init; }
    /// <summary><c>-M</c>: maximum sliding window moves (40).</summary>
    public int? MaxTests { get; init; }
    /// <summary><c>-n</c>: maximum branching paths (75).</summary>
    public int? Branching { get; init; }
    /// <summary><c>-R</c>: longest read size used (350).</summary>
    public int? MaxReadSize { get; init; }
    /// <summary><c>-f</c>: Bloom filter memory factor (the make file passes 0.8).</summary>
    public double? BloomFactor { get; init; }
    /// <summary><c>-r</c>: the r values (one per read size).</summary>
    public int[]? RValues { get; init; }
    /// <summary><c>-a</c>: coverage approximation factors.</summary>
    public double[]? ApproxFactors { get; init; }
}

/// <summary><c>FILTERGRAPH_OPTIONS</c> (<c>abyss-filtergraph</c>).</summary>
public sealed record AbyssPeFilterGraphStageOptions
{
    /// <summary><c>-c</c>: minimum mean k-mer coverage.</summary>
    public float? MinCoverage { get; init; }
    /// <summary><c>-C</c>: remove contigs of at least this mean k-mer coverage.</summary>
    public float? MaxCoverage { get; init; }
    /// <summary><c>-l</c>: remove contigs shorter than this.</summary>
    public int? MinLength { get; init; }
    /// <summary><c>-L</c>: remove contigs longer than this.</summary>
    public int? MaxLength { get; init; }
    /// <summary><c>-m</c>: minimum overlap (10).</summary>
    public int? MinOverlap { get; init; }
    /// <summary><c>-T</c>: remove islands shorter than this.</summary>
    public int? IslandLength { get; init; }
    /// <summary><c>-t</c>: remove tips shorter than this.</summary>
    public int? TipLength { get; init; }
    /// <summary><c>--shim</c> / <c>--no-shim</c>.</summary>
    public bool? Shim { get; init; }
    /// <summary><c>--shim-max-degree</c>.</summary>
    public int? ShimMaxDegree { get; init; }
    /// <summary><c>--assemble</c> / <c>--no-assemble</c>.</summary>
    public bool? Assemble { get; init; }
}

/// <summary><c>POPBUBBLES_OPTIONS</c> (<c>PopBubbles</c>).</summary>
public sealed record AbyssPePopBubblesStageOptions
{
    /// <summary><c>-a</c>: maximum branches.</summary>
    public int? MaxBranches { get; init; }
    /// <summary><c>-b</c>: bubble length.</summary>
    public int? BubbleLength { get; init; }
    /// <summary><c>-p</c>: minimum identity.</summary>
    public float? Identity { get; init; }
    /// <summary><c>-c</c>: remove contigs below this mean k-mer coverage.</summary>
    public float? MinCoverage { get; init; }
    /// <summary><c>--scaffold</c>.</summary>
    public bool? Scaffold { get; init; }
}

/// <summary><c>OVERLAP_OPTIONS</c> (<c>Overlap</c>).</summary>
public sealed record AbyssPeOverlapStageOptions
{
    /// <summary><c>-m</c>: minimum overlap (5).</summary>
    public int? MinOverlap { get; init; }
    /// <summary><c>--scaffold</c> / <c>--no-scaffold</c>.</summary>
    public bool? Scaffold { get; init; }
    /// <summary><c>--mask-repeat</c> / <c>--no-merge-repeat</c> (false).</summary>
    public bool? MaskRepeat { get; init; }
}

/// <summary><c>SIMPLEGRAPH_OPTIONS</c> (<c>SimpleGraph</c>); <c>--max-cost</c> is <see cref="AbyssPeOptions.SimpleGraphMaxCost"/>.</summary>
public sealed record AbyssPeSimpleGraphStageOptions
{
    /// <summary><c>-n</c>: minimum number of pairs.</summary>
    public int? MinPairs { get; init; }
    /// <summary><c>-s</c>: minimum seed length.</summary>
    public int? SeedLength { get; init; }
    /// <summary><c>-d</c>: distance error.</summary>
    public int? DistanceError { get; init; }
    /// <summary><c>--scaffold</c> / <c>--no-scaffold</c>.</summary>
    public bool? Scaffold { get; init; }
    /// <summary><c>--extend</c>.</summary>
    public bool? Extend { get; init; }
}

/// <summary><c>MERGEPATHS_OPTIONS</c> (<c>MergePaths</c>).</summary>
public sealed record AbyssPeMergePathsStageOptions
{
    /// <summary><c>-s</c>: minimum seed length.</summary>
    public int? SeedLength { get; init; }
    /// <summary><c>-G</c>: expected genome size.</summary>
    public long? GenomeSize { get; init; }
    /// <summary><c>--greedy</c>.</summary>
    public bool? Greedy { get; init; }
}

/// <summary><c>PATHCONSENSUS_OPTIONS</c> (every <c>PathConsensus</c> run).</summary>
public sealed record AbyssPePathConsensusStageOptions
{
    /// <summary><c>-d</c>: distance error (6).</summary>
    public int? DistanceError { get; init; }
    /// <summary><c>-a</c>: maximum sequences to align.</summary>
    public int? Branches { get; init; }
    /// <summary><c>-p</c>: minimum identity.</summary>
    public float? Identity { get; init; }
}

/// <summary><c>SCAFFOLD_OPTIONS</c> (<c>abyss-scaffold</c>, for the scaffolds and the long scaffolds).</summary>
public sealed record AbyssPeScaffoldStageOptions
{
    /// <summary><c>-n</c>: number of pairs, or a range <c>a-b</c>.</summary>
    public string? N { get; init; }
    /// <summary><c>-s</c>: seed length, or a range <c>a-b</c>.</summary>
    public string? S { get; init; }
    /// <summary><c>--min-gap</c> (50).</summary>
    public int? MinGap { get; init; }
    /// <summary><c>--max-gap</c>.</summary>
    public int? MaxGap { get; init; }
    /// <summary><c>--complex</c>.</summary>
    public bool? Complex { get; init; }
    /// <summary><c>--line</c> instead of the grid search.</summary>
    public bool? LineSearch { get; init; }
}

/// <summary><c>DISTANCEEST_OPTIONS</c>, <c>SCAFFOLD_DE_OPTIONS</c> and the per-library <c>NAME_de</c> (<c>DistanceEst</c>).</summary>
public sealed record AbyssPeDistanceEstStageOptions
{
    /// <summary><c>-q</c>: minimum mapping quality (10).</summary>
    public int? MinMapQuality { get; init; }
    /// <summary><c>--mind</c>: minimum distance.</summary>
    public int? MinDistance { get; init; }
    /// <summary><c>--maxd</c>: maximum distance.</summary>
    public int? MaxDistance { get; init; }
    /// <summary><c>--rf</c> (true) or <c>--fr</c> (false): the library orientation.</summary>
    public bool? ReverseForward { get; init; }
    /// <summary><c>--mle</c>, <c>--median</c> or <c>--mean</c>.</summary>
    [JsonConverter(typeof(JsonStringEnumConverter<AbyssDistanceMethod>))]
    public AbyssDistanceMethod? Method { get; init; }

    /// <summary>These options followed by <paramref name="later"/> (the later one wins).</summary>
    internal AbyssDistanceOptions Apply(AbyssDistanceOptions options) => options with
    {
        MinMapQuality = MinMapQuality ?? options.MinMapQuality,
        MinDistance = MinDistance ?? options.MinDistance,
        MaxDistance = MaxDistance ?? options.MaxDistance,
        ReverseForward = ReverseForward ?? options.ReverseForward,
        Method = Method ?? options.Method,
    };
}

/// <summary><c>MAP_OPTIONS</c> / <c>ALIGNER_OPTIONS</c> of <c>abyss-map</c> (the other aligners take none).</summary>
public sealed record AbyssPeMapStageOptions
{
    /// <summary><c>-l</c>: minimum match length of the alignment only.</summary>
    public int? MinAlign { get; init; }
}

/// <summary><c>FIXMATE_OPTIONS</c> (<c>abyss-fixmate</c>).</summary>
public sealed record AbyssPeFixMateStageOptions
{
    /// <summary><c>-l</c>: minimum alignment length.</summary>
    public int? MinAlign { get; init; }
    /// <summary><c>--all</c>: pass every pair on to <c>DistanceEst</c>.</summary>
    public bool? PrintAll { get; init; }
}

/// <summary><c>LONGSEQDIST_OPTIONS</c> (<c>abyss-longseqdist</c>, <c>long=</c> only).</summary>
public sealed record AbyssPeLongSeqDistStageOptions
{
    /// <summary><c>--min-gap</c> (200).</summary>
    public int? MinGap { get; init; }
}

/// <summary><c>FAC_OPTIONS</c> (<c>abyss-fac</c>).</summary>
public sealed record AbyssPeFacStageOptions
{
    /// <summary><c>-t</c> / <c>-s</c>: shortest sequence counted (500).</summary>
    public int? MinLength { get; init; }
    /// <summary><c>-G</c>: expected genome size.</summary>
    public long? GenomeSize { get; init; }
    /// <summary><c>--count-ambig</c>.</summary>
    public bool? CountAmbiguous { get; init; }
    /// <summary><c>--trim-masked</c>.</summary>
    public bool? TrimMasked { get; init; }
}

/// <summary>The <c>*_OPTIONS</c> variables of <c>abyss-pe</c>. <c>FATOAGP_OPTIONS</c> is <see cref="AbyssPeOptions.Scaftigs"/> and <c>SEALER_OPTIONS</c>
/// <see cref="AbyssPeOptions.Sealer"/>.</summary>
public sealed record AbyssPeStageOptions
{
    /// <summary><c>ABYSS_OPTIONS</c>.</summary>
    public AbyssPeAbyssStageOptions? Abyss { get; init; }
    /// <summary><c>RRESOLVER_OPTIONS</c>.</summary>
    public AbyssPeRResolverStageOptions? RResolver { get; init; }
    /// <summary><c>FILTERGRAPH_OPTIONS</c>.</summary>
    public AbyssPeFilterGraphStageOptions? FilterGraph { get; init; }
    /// <summary><c>POPBUBBLES_OPTIONS</c>.</summary>
    public AbyssPePopBubblesStageOptions? PopBubbles { get; init; }
    /// <summary><c>MAP_OPTIONS</c> / <c>ALIGNER_OPTIONS</c>.</summary>
    public AbyssPeMapStageOptions? Map { get; init; }
    /// <summary><c>FIXMATE_OPTIONS</c>.</summary>
    public AbyssPeFixMateStageOptions? FixMate { get; init; }
    /// <summary><c>DISTANCEEST_OPTIONS</c>.</summary>
    public AbyssPeDistanceEstStageOptions? DistanceEst { get; init; }
    /// <summary><c>SCAFFOLD_DE_OPTIONS</c> (default: <c>DISTANCEEST_OPTIONS</c>).</summary>
    public AbyssPeDistanceEstStageOptions? ScaffoldDistanceEst { get; init; }
    /// <summary><c>OVERLAP_OPTIONS</c>.</summary>
    public AbyssPeOverlapStageOptions? Overlap { get; init; }
    /// <summary><c>SIMPLEGRAPH_OPTIONS</c>.</summary>
    public AbyssPeSimpleGraphStageOptions? SimpleGraph { get; init; }
    /// <summary><c>MERGEPATHS_OPTIONS</c>.</summary>
    public AbyssPeMergePathsStageOptions? MergePaths { get; init; }
    /// <summary><c>PATHCONSENSUS_OPTIONS</c>.</summary>
    public AbyssPePathConsensusStageOptions? PathConsensus { get; init; }
    /// <summary><c>SCAFFOLD_OPTIONS</c>.</summary>
    public AbyssPeScaffoldStageOptions? Scaffold { get; init; }
    /// <summary><c>LONGSEQDIST_OPTIONS</c>.</summary>
    public AbyssPeLongSeqDistStageOptions? LongSeqDist { get; init; }
    /// <summary><c>FAC_OPTIONS</c>.</summary>
    public AbyssPeFacStageOptions? Fac { get; init; }
}
