using NUnit.Framework;
using Seqeron.Genomics.Chromosome;
using Seqeron.Mcp.Chromosome.Models;
using Seqeron.Mcp.Chromosome.Tools;

namespace Seqeron.Mcp.Chromosome.Tests;

/// <summary>
/// R2-WP6 (A19-26): <c>analyze_reference_alignments</c> (QUAST analysis of caller-supplied alignments) delegates to
/// <see cref="GenomeAssemblyAnalyzer.AnalyzeReferenceAlignments"/>; values are the hand-derived relocation case of the core tests.
/// </summary>
[TestFixture]
public class AnalyzeReferenceAlignmentsTests
{
    private static readonly List<NamedSequence> Reference = new() { new("r", new string('A', 20000)) };
    private static readonly List<NamedSequence> Assembly = new() { new("c", new string('A', 3000)) };

    private static List<GenomeAssemblyAnalyzer.ReferenceAlignment> Alignments() => new()
    {
        new("r", "c", 1, 1500, 1, 1500, 100),
        new("r", "c", 6501, 8000, 1501, 3000, 100),
    };

    [Test]
    public void AnalyzeReferenceAlignments_Relocation_MatchesLibrary()
    {
        var r = ChromosomeTools.AnalyzeReferenceAlignments(Reference, Assembly, Alignments(), circularReference: false);
        var expected = GenomeAssemblyAnalyzer.AnalyzeReferenceAlignments(
            Reference.Select(s => (s.Id, s.Sequence)).ToList(), Assembly.Select(s => (s.Id, s.Sequence)).ToList(), Alignments(),
            new GenomeAssemblyAnalyzer.QuastOptions { CircularReference = false });
        Assert.Multiple(() =>
        {
            Assert.That((r.Relocations, r.Inversions, r.Translocations), Is.EqualTo((1, 0, 0)));
            Assert.That((r.NA50, r.NGA50), Is.EqualTo((1500, 0)));
            Assert.That(r.GenomeFraction, Is.EqualTo(15.0).Within(1e-12));
            Assert.That(r.AlignedBlockLengths, Is.EqualTo(expected.AlignedBlockLengths));
            Assert.That(r.ExtensiveMisassemblies, Is.EqualTo(expected.ExtensiveMisassemblies));
        });
    }

    [Test]
    public void AnalyzeReferenceAlignments_InvalidArguments_SurfaceLibraryExceptions()
    {
        Assert.Throws<ArgumentNullException>(() => ChromosomeTools.AnalyzeReferenceAlignments(null!, Assembly, Alignments()));
        Assert.Throws<ArgumentNullException>(() => ChromosomeTools.AnalyzeReferenceAlignments(Reference, null!, Alignments()));
        Assert.Throws<ArgumentNullException>(() => ChromosomeTools.AnalyzeReferenceAlignments(Reference, Assembly, null!));
        Assert.Throws<ArgumentOutOfRangeException>(() => ChromosomeTools.AnalyzeReferenceAlignments(Reference, Assembly, Alignments(), localMisassemblySize: -1));
        Assert.Throws<ArgumentOutOfRangeException>(() => ChromosomeTools.AnalyzeReferenceAlignments(Reference, Assembly, Alignments(), ambiguityScore: 1.5));
        Assert.Throws<ArgumentException>(() => ChromosomeTools.AnalyzeReferenceAlignments(Reference, Assembly, Alignments(), ambiguityUsage: "most"));
    }
}
