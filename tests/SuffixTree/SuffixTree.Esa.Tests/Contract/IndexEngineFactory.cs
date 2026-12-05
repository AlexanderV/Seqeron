using SuffixTree.Esa.Tests.External;
using SuffixTree.Esa.Tests.Large;
using SuffixTree.Indexing;

namespace SuffixTree.Esa.Tests.Contract;

/// <summary>
/// A way to build one engine over a text, for the engine conformance suite (<see cref="IndexConformanceTests"/>): the suite is parameterised
/// over these factories, so a new engine joins by adding one entry to <see cref="IndexEngineFactories.All"/>.
/// </summary>
/// <param name="Name">Display name, also the NUnit fixture name.</param>
/// <param name="Create">Builds the index of a text.</param>
/// <param name="Accepts">Whether the engine can hold the text (null: every text); the container of 1b.7f holds code units below 256 only, and the suite skips the other texts for it.</param>
public sealed record IndexEngineFactory(string Name, Func<string, ISuffixIndex> Create, Func<string, bool>? Accepts = null)
{
    /// <summary>Whether <see cref="Create"/> can be called for <paramref name="text"/>.</summary>
    public bool AcceptsText(string text) => Accepts?.Invoke(text) ?? true;

    /// <inheritdoc />
    public override string ToString() => Name;
}

/// <summary>The registered engines. The Ukkonen tree behind a test-only adapter is the oracle engine (L2 of the oracle hierarchy).</summary>
public static class IndexEngineFactories
{
    /// <summary>Every engine the conformance suite runs against.</summary>
    public static IEnumerable<IndexEngineFactory> All { get; } =
    [
        new IndexEngineFactory("ukkonen-adapter", text => new UkkonenIndexAdapter(text)),
        // the enhanced suffix array of work package 1b.5, with each of the three child-table layouts (the default is Tagged)
        new IndexEngineFactory("esa", text => EsaSuffixIndex.Build(text)),
        new IndexEngineFactory("esa-packed", text => EsaSuffixIndex.Build(text, ChildLayoutKind.Packed)),
        new IndexEngineFactory("esa-reference3", text => EsaSuffixIndex.Build(text, ChildLayoutKind.Reference3)),
        // the facade of work package 1b.6 (ISuffixTree + ISuffixTreeNavigation + ISuffixArrayAccess) as a contract engine, default and one other layout
        new IndexEngineFactory("esa-facade", text => EsaSuffixTree.Build(text, null)),
        new IndexEngineFactory("esa-facade-packed", text => EsaSuffixTree.Build(text, ChildLayoutKind.Packed)),
        // work package S2.9: the facade over the in-memory index of a packed text (2 or 3 bits per symbol, no string, no PreparedText); the text holds at most eight letters
        new IndexEngineFactory("esa-packed-text", Packed.PackedTrees.Of, Packed.PackedEngines.Fits),
        // the container reader of work package 1b.7f: the tree reads a SESA file in place (Checked mode, Header validation); the file holds code units below 256 only
        new IndexEngineFactory("esa-file", text => SesaTestFile.FileTree(text), SesaTestFile.IsByteText),
        new IndexEngineFactory("esa-file-trusted", text => SesaTestFile.FileTree(text, psi: false, access: EsaAccessMode.Trusted, level: EsaValidationLevel.Structure), SesaTestFile.IsByteText),
    ];

    /// <summary>
    /// The widths of the stored positions that the container engines are run at (work package S2.1, ADR-005 section 3.7 layer 3): 4 bytes (the container of S1) and 5 bytes (the same container
    /// re-encoded by <see cref="Sesa5Encoder"/>, category <c>Width5</c>; explicit and red against the S1 head until work package S2.7, whose reader opens <c>POS_WIDTH</c> 5: both widths are in the default set since).
    /// </summary>
    public static IReadOnlyList<int> ContainerWidths { get; } = [4, 5];

    /// <summary>The container engines of <see cref="All"/> again at every width of <see cref="ContainerWidths"/> but 4 (the names end in <c>-w5</c>).</summary>
    public static IEnumerable<IndexEngineFactory> WideContainers { get; } = ContainerWidths.Where(w => w != 4).SelectMany(w => new[]
    {
        new IndexEngineFactory($"esa-file-w{w}", text => SesaTestFile.FileTree(text, width: w), SesaTestFile.IsByteText),
        new IndexEngineFactory($"esa-file-trusted-w{w}", text => SesaTestFile.FileTree(text, psi: false, access: EsaAccessMode.Trusted, level: EsaValidationLevel.Structure, width: w), SesaTestFile.IsByteText),
    }).ToArray();

    /// <summary>
    /// The fixtures of the conformance suites: every engine of <see cref="All"/> as before (the same names, the same tests, the default set) and every wide container engine, in the default set and in category <c>Width5</c>
    /// (<c>dotnet test ... --filter Category=Width5</c> runs them alone).
    /// </summary>
    public static IEnumerable<TestFixtureData> WithWidths()
    {
        foreach (IndexEngineFactory factory in All) yield return new TestFixtureData(factory).SetArgDisplayNames(factory.Name);
        foreach (IndexEngineFactory factory in WideContainers)
        {
            TestFixtureData data = new TestFixtureData(factory).SetArgDisplayNames(factory.Name);
            data.Properties.Add("Category", "Width5");
            yield return data;
        }
    }
}
