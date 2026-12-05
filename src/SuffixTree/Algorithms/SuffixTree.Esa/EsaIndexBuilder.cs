using SuffixTree.Esa.External;

namespace SuffixTree.Esa;

/// <summary>Builds the container of a suffix index (ADR-005 section 7.3; work package S2.12).</summary>
public static class EsaIndexBuilder
{
    /// <summary>Builds the container of <paramref name="input"/> at <paramref name="target"/>.</summary>
    /// <param name="input">Where the text comes from.</param>
    /// <param name="target">The container file to make.</param>
    /// <param name="options">The options; null is <see cref="EsaBuildOptions"/> with its defaults.</param>
    /// <param name="progress">Receives the reports of the build; null reports nothing.</param>
    /// <param name="cancellation">Cancels the build.</param>
    /// <returns>What the build made and cost.</returns>
    public static EsaBuildResult Build(IIndexInput input, string target, EsaBuildOptions? options = null, IProgress<EsaBuildProgress>? progress = null, CancellationToken cancellation = default)
        => BuildWith(input, target, options, progress, null, cancellation);

    /// <summary>The facade with the experiment knobs of the internal builder (the tests of the facade families and nothing else use it).</summary>
    internal static EsaBuildResult BuildWith(IIndexInput input, string target, EsaBuildOptions? options, IProgress<EsaBuildProgress>? progress, EsaBuildSeam? seam, CancellationToken cancellation)
    {
        _ = (input, target, options, progress, cancellation, seam);
        throw new NotImplementedException("work package S2.12: the public builder");
    }
}

/// <summary>What the tests of the facade add to a call of <see cref="EsaIndexBuilder.BuildWith"/>: the experiment knobs of the internal builder, and the interval of the reports inside a phase.</summary>
internal sealed record EsaBuildSeam
{
    /// <summary>Changes the options that the facade made for the internal builder (tunings, hooks, guards).</summary>
    internal Func<SesaBuildOptions, SesaBuildOptions>? Experiment { get; init; }

    /// <summary>The least time between two reports inside a phase; null is the interval of the contract (a quarter of a second).</summary>
    internal TimeSpan? ProgressInterval { get; init; }
}
