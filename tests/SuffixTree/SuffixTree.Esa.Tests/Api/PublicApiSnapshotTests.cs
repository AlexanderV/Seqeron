using System.Reflection;
using SuffixTree.Esa.Tests.TestSupport;

namespace SuffixTree.Esa.Tests.Api;

/// <summary>
/// The public-API snapshot of work package S2.6 (ADR-005 sections 3.2 and 6.4: the public surface of S2 is ADDITIVE; the owner's default of 2026-11-19 keeps the <c>int</c> API unchanged): the public and protected surface of the four assemblies of
/// the suffix-tree project (<c>SuffixTree.Core</c>, <c>SuffixTree</c> (the Ukkonen tree), <c>SuffixTree.Persistent</c>, <c>SuffixTree.Esa</c>) written by <see cref="PublicApi"/> is compared with
/// <list type="bullet">
/// <item><c>Api/public_api_s1_head.txt</c>, the frozen surface of the head of S2.5 (<c>cc5b3300</c>, made before any line of S2.6): every line of it must still be there, i.e. no signature, modifier, base type, interface, constant or accessor that existed was removed or changed;</item>
/// <item><c>Api/public_api_additions.txt</c>, the lines that S2 added and the owner can read in one place: the surface that exists now, less the frozen one, must be exactly this list (a new public member is a line added on purpose; a line that is listed and not there is stale).</item>
/// </list>
/// Regenerating (after a deliberate addition): <c>ESA_UPDATE_API_SNAPSHOT=1 dotnet test ... --filter FullyQualifiedName~PublicApiSnapshotTests</c> rewrites the additions list (never the frozen one, which is written only when the file does not exist).
/// </summary>
[TestFixture]
public class PublicApiSnapshotTests
{
    private static readonly Assembly[] Assemblies =
    [
        typeof(ISuffixTree).Assembly,                     // SuffixTree.Core
        typeof(global::SuffixTree.SuffixTree).Assembly,   // SuffixTree (Ukkonen)
        typeof(Persistent.PersistentSuffixTreeFactory).Assembly, // SuffixTree.Persistent
        typeof(EsaSuffixTree).Assembly,                   // SuffixTree.Esa
    ];

    private static string Dir => Path.Combine(CorpusManifest.RepositoryRoot(), "tests", "SuffixTree", "SuffixTree.Esa.Tests", "Api");

    private static string FrozenPath => Path.Combine(Dir, "public_api_s1_head.txt");

    private static string AdditionsPath => Path.Combine(Dir, "public_api_additions.txt");

    private static string[] Read(string path) => File.Exists(path) ? [.. File.ReadAllLines(path).Where(l => l.Length > 0 && !l.StartsWith('#'))] : [];

    private static bool Updating => Environment.GetEnvironmentVariable("ESA_UPDATE_API_SNAPSHOT") == "1";

    private static void EnsureFrozenFile(IReadOnlyList<string> current)
    {
        if (!Updating || File.Exists(FrozenPath)) return;
        File.WriteAllLines(FrozenPath, ["# The public surface of SuffixTree.Core, SuffixTree, SuffixTree.Persistent and SuffixTree.Esa at the head of S2.5 (cc5b3300), before work package S2.6. Frozen: written once by PublicApiSnapshotTests."], new System.Text.UTF8Encoding(false));
        File.AppendAllLines(FrozenPath, current);
    }

    [Test]
    public void NoExistingPublicSignatureIsChangedOrRemoved()
    {
        IReadOnlyList<string> current = PublicApi.Describe(Assemblies);
        EnsureFrozenFile(current);
        string[] frozen = Read(FrozenPath);
        Assert.That(frozen, Is.Not.Empty, "the frozen surface of the S1 head is checked in");
        var now = new HashSet<string>(current, StringComparer.Ordinal);
        string[] lost = [.. frozen.Where(l => !now.Contains(l))];
        Assert.That(lost, Is.Empty, "a public or protected member of the head of S2.5 was changed or removed (the surface is additive only; a change of an existing signature is the owner's decision)");
    }

    [Test]
    public void WhatIsNewInThePublicSurface_IsExactlyTheListOfAdditions()
    {
        IReadOnlyList<string> current = PublicApi.Describe(Assemblies);
        EnsureFrozenFile(current);
        var frozen = new HashSet<string>(Read(FrozenPath), StringComparer.Ordinal);
        string[] added = [.. current.Where(l => !frozen.Contains(l))];
        if (Updating) File.WriteAllLines(AdditionsPath, ["# The public surface that S2 added to the head of S2.5 (everything that is in the assemblies and not in public_api_s1_head.txt). Written by PublicApiSnapshotTests (ESA_UPDATE_API_SNAPSHOT=1); a new line is an addition made on purpose."], new System.Text.UTF8Encoding(false));
        if (Updating) File.AppendAllLines(AdditionsPath, added);
        string[] listed = Read(AdditionsPath);
        Assert.That(added.Except(listed, StringComparer.Ordinal), Is.Empty, "a public member that is not in public_api_additions.txt: a new member must be added to the list on purpose");
        Assert.That(listed.Except(added, StringComparer.Ordinal), Is.Empty, "a line of public_api_additions.txt that is not in the surface: the list is stale");
    }

    [Test]
    public void TheDescriptionIsDeterministic_AndSeesTheKindsOfMember()
    {
        IReadOnlyList<string> a = PublicApi.Describe(Assemblies), b = PublicApi.Describe(Assemblies);
        Assert.That(b, Is.EqualTo(a));
        Assert.That(a, Does.Contain("[SuffixTree.Core] M SuffixTree.ISuffixTreeSearch.CountOccurrences(System.String pattern) : System.Int32 abstract"));
        Assert.That(a, Does.Contain("[SuffixTree.Core] F SuffixTree.SuffixTreeLimits.MaxTextLength : System.Int32 = 1073741823 const"));
        Assert.That(a, Does.Contain("[SuffixTree.Esa] I SuffixTree.Esa.EsaSuffixTree : SuffixTree.Indexing.ISuffixIndex"));
        Assert.That(a, Does.Contain("[SuffixTree.Esa] M SuffixTree.Esa.EsaSuffixTree.Build(System.String text) : SuffixTree.Esa.EsaSuffixTree static"));
        Assert.That(a, Has.Some.StartsWith("[SuffixTree.Esa] P SuffixTree.Esa.EsaOpenOptions.Validation : SuffixTree.Esa.EsaValidationLevel { get init }"));
        Assert.That(a, Has.Some.Contain("(in SuffixTree.Indexing.IndexLocus locus, System.Int32 symbol, out SuffixTree.Indexing.IndexLocus result)"));
    }
}
