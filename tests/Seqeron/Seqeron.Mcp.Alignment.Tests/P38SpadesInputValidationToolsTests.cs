using NUnit.Framework;
using Seqeron.Mcp.Alignment.Tools;

namespace Seqeron.Mcp.Alignment.Tests;

/// <summary>B10 P38: invalid read and library input of the SPAdes tools gives a validation error (<see cref="ArgumentException"/>), as <c>spades.py</c> rejects it.</summary>
[TestFixture]
public class P38SpadesInputValidationToolsTests
{
    private static readonly string[] Placeholder = ["ACGT... (mate 1)", "... (mate 2)"];

    private static string[] Reads()
    {
        var rng = new Random(38);
        var genome = new string(Enumerable.Range(0, 400).Select(_ => "ACGT"[rng.Next(4)]).ToArray());
        return Enumerable.Range(0, 30).Select(i => genome.Substring(i * 10, 100)).ToArray();
    }

    private static IEnumerable<TestCaseData> BadLibraries()
    {
        TestCaseData Case(string name, string message, params SpadesLibraryInput[] libraries) => new TestCaseData(libraries, message).SetName($"BadLibraries_{name}");
        yield return Case("null", "must not be null", default(SpadesLibraryInput)!);
        yield return Case("noInsertSize", "insert size must be positive", new SpadesLibraryInput());
    }

    [TestCaseSource(nameof(BadLibraries))]
    public void EveryToolWithLibraries_RefusesThem(SpadesLibraryInput[] libraries, string message)
    {
        var reads = Reads();
        var calls = new (string Name, TestDelegate Call)[]
        {
            ("rna", () => AlignmentTools.AssembleSpadesRna(reads, libraries)),
            ("correct", () => AlignmentTools.CorrectSpadesContigs([reads[0]], reads, libraries)),
            ("series", () => AlignmentTools.AnalyzeSpadesSeries(reads, 21, 10, 100, [new Dictionary<string, long> { [reads[0][..21]] = 10 }], libraries: libraries)),
            ("pairInfo", () => AlignmentTools.EstimateSpadesPairInfo(reads, [21], libraries)),
            ("distances", () => AlignmentTools.EstimateSpadesDistances(reads, [21], libraries)),
            ("paths", () => AlignmentTools.EstimateSpadesPaths(reads, [21], libraries)),
        };
        foreach (var (name, call) in calls)
            Assert.That(call, Throws.InstanceOf<ArgumentException>().With.Message.Contains(message), name);
    }

    [Test]
    public void Rna_PlaceholderReads_AreAValidationError_NotAnIndexError()
        => Assert.That(() => AlignmentTools.AssembleSpadesRna(Placeholder, [new SpadesLibraryInput(250)]),
            Throws.TypeOf<ArgumentException>().With.Message.Contains("No kmers were extracted from reads"));
}
