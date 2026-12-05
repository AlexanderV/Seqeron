using NUnit.Framework;
using Seqeron.Genomics.Chromosome;
using Seqeron.Mcp.Chromosome.Models;
using Seqeron.Mcp.Chromosome.Tools;

namespace Seqeron.Mcp.Chromosome.Tests;

/// <summary>
/// R4-WP2 (A21-20): <c>unalignedPartSize</c> (qconfig.unaligned_part_size 500), <c>unalignedMisassemblyThreshold</c>
/// (unaligned_mis_threshold 0.5) and <c>nsBreakThreshold</c> (Ns_break_threshold 10) of <c>evaluate_assembly_reference</c> and
/// <c>analyze_reference_alignments</c> reach <see cref="GenomeAssemblyAnalyzer.QuastOptions"/>; each case changes the report.
/// </summary>
[TestFixture]
public class QuastThresholdForwardingTests
{
    private static readonly List<NamedSequence> Reference = new() { new("r", new string('A', 20000)) };

    // The report holds a list (reference equality in the record): compare every scalar plus the block lengths.
    private static (GenomeAssemblyAnalyzer.ReferenceMisassemblyReport Scalars, string Blocks) Norm(GenomeAssemblyAnalyzer.ReferenceMisassemblyReport r) =>
        (r with { AlignedBlockLengths = Array.Empty<int>(), IndelLengths = null, MisassemblyEvents = null },
         string.Join(",", r.AlignedBlockLengths) + "|" + string.Join(",", r.IndelLengths ?? []) + "|" + r.MisassembliesGff);

    private static GenomeAssemblyAnalyzer.ReferenceMisassemblyReport Library(
        List<NamedSequence> asm, List<GenomeAssemblyAnalyzer.ReferenceAlignment> al, GenomeAssemblyAnalyzer.QuastOptions o) =>
        GenomeAssemblyAnalyzer.AnalyzeReferenceAlignments(
            Reference.Select(s => (s.Id, s.Sequence)).ToList(), asm.Select(s => (s.Id, s.Sequence)).ToList(), al, o);

    [Test]
    public void UnalignedPartSize_Forwarded_AndDefaultIs500()
    {
        var asm = new List<NamedSequence> { new("c", new string('A', 3000)) };
        var al = new List<GenomeAssemblyAnalyzer.ReferenceAlignment> { new("r", "c", 1, 2000, 1, 2000, 100) };   // 1000 unaligned bases
        var d = ChromosomeTools.AnalyzeReferenceAlignments(Reference, asm, al, circularReference: false);
        var small = ChromosomeTools.AnalyzeReferenceAlignments(Reference, asm, al, circularReference: false, unalignedPartSize: 1500);
        var viaEvaluate = ChromosomeTools.EvaluateAssemblyReference(Reference, asm, al, circularReference: false, unalignedPartSize: 1500);
        Assert.Multiple(() =>
        {
            Assert.That(new GenomeAssemblyAnalyzer.QuastOptions().UnalignedPartSize, Is.EqualTo(500));
            Assert.That(d.PartiallyUnalignedContigs, Is.EqualTo(1), "1000 >= 500");
            Assert.That(small.PartiallyUnalignedContigs, Is.EqualTo(0), "1000 < 1500");
            Assert.That(Norm(small), Is.EqualTo(Norm(Library(asm, al, new GenomeAssemblyAnalyzer.QuastOptions { CircularReference = false, UnalignedPartSize = 1500 }))));
            Assert.That(Norm(viaEvaluate), Is.EqualTo(Norm(small)));
        });
    }

    [Test]
    public void UnalignedMisassemblyThreshold_Forwarded_AndDefaultIsHalf()
    {
        var asm = new List<NamedSequence> { new("c", new string('A', 3000)) };
        var al = new List<GenomeAssemblyAnalyzer.ReferenceAlignment>   // relocation, 1000 of 3000 bases aligned (0.33)
        {
            new("r", "c", 1, 500, 1, 500, 100),
            new("r", "c", 6501, 7000, 1501, 2000, 100),
        };
        var d = ChromosomeTools.AnalyzeReferenceAlignments(Reference, asm, al, circularReference: false);
        var low = ChromosomeTools.AnalyzeReferenceAlignments(Reference, asm, al, circularReference: false, unalignedMisassemblyThreshold: 0.3);
        var viaEvaluate = ChromosomeTools.EvaluateAssemblyReference(Reference, asm, al, circularReference: false, unalignedMisassemblyThreshold: 0.3);
        Assert.Multiple(() =>
        {
            Assert.That(new GenomeAssemblyAnalyzer.QuastOptions().UnalignedMisassemblyThreshold, Is.EqualTo(0.5));
            Assert.That(Norm(low), Is.EqualTo(Norm(Library(asm, al, new GenomeAssemblyAnalyzer.QuastOptions { CircularReference = false, UnalignedMisassemblyThreshold = 0.3 }))));
            Assert.That(Norm(d), Is.EqualTo(Norm(Library(asm, al, new GenomeAssemblyAnalyzer.QuastOptions { CircularReference = false }))));
            Assert.That(Norm(d), Is.Not.EqualTo(Norm(low)), "the threshold changes the report");
            Assert.That(Norm(viaEvaluate), Is.EqualTo(Norm(low)));
        });
        Assert.Throws<ArgumentOutOfRangeException>(() => ChromosomeTools.AnalyzeReferenceAlignments(Reference, asm, al, unalignedMisassemblyThreshold: 1.5));
    }

    [Test]
    public void NsBreakThreshold_Forwarded_AndDefaultIs10()
    {
        // 1500 A + 20 N + 1500 A: the 20-N gap is a scaffold gap at threshold 10 (default) and an ordinary relocation at 30.
        var asm = new List<NamedSequence> { new("c", new string('A', 1500) + new string('N', 20) + new string('A', 1500)) };
        var al = new List<GenomeAssemblyAnalyzer.ReferenceAlignment>
        {
            new("r", "c", 1, 1500, 1, 1500, 100),
            new("r", "c", 6501, 8000, 1521, 3020, 100),
        };
        var d = ChromosomeTools.AnalyzeReferenceAlignments(Reference, asm, al, circularReference: false);
        var strict = ChromosomeTools.AnalyzeReferenceAlignments(Reference, asm, al, circularReference: false, nsBreakThreshold: 30);
        var viaEvaluate = ChromosomeTools.EvaluateAssemblyReference(Reference, asm, al, circularReference: false, nsBreakThreshold: 30);
        Assert.Multiple(() =>
        {
            Assert.That(new GenomeAssemblyAnalyzer.QuastOptions().NsBreakThreshold, Is.EqualTo(10));
            Assert.That(Norm(strict), Is.EqualTo(Norm(Library(asm, al, new GenomeAssemblyAnalyzer.QuastOptions { CircularReference = false, NsBreakThreshold = 30 }))));
            Assert.That(Norm(d), Is.EqualTo(Norm(Library(asm, al, new GenomeAssemblyAnalyzer.QuastOptions { CircularReference = false }))));
            Assert.That(Norm(d), Is.Not.EqualTo(Norm(strict)), "the Ns break threshold changes the report");
            Assert.That(Norm(viaEvaluate), Is.EqualTo(Norm(strict)));
        });
    }
}
