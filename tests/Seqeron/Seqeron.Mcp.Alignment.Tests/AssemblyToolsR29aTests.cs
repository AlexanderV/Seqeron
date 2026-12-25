using NUnit.Framework;
using Seqeron.Genomics.Alignment;
using Seqeron.Mcp.Alignment.Tools;

namespace Seqeron.Mcp.Alignment.Tests;

/// <summary>R29a (F2660-F2667): <c>abyss_pe</c> with <c>K=</c> and the further aligners delegates to <see cref="SequenceAssembler.AbyssPeWithLibraries"/>.</summary>
[TestFixture]
public class AssemblyToolsR29aTests
{
    private static (string[] Reads1, string[] Reads2) Library()
    {
        var random = new Random(29);
        var genome = string.Concat(Enumerable.Range(0, 2000).Select(_ => "ACGT"[random.Next(4)]));
        static string Rc(string s) => string.Concat(s.Reverse().Select(c => c switch { 'A' => 'T', 'C' => 'G', 'G' => 'C', _ => 'A' }));
        var starts = Enumerable.Range(0, (2000 - 300) / 3).Select(i => 3 * i).ToList();
        return (starts.Select(i => genome.Substring(i, 80)).ToArray(), starts.Select(i => Rc(genome.Substring(i + 220, 80))).ToArray());
    }

    [TestCase("map", 12, AbyssPeAligner.Map)]
    [TestCase("map-ssq", 0, AbyssPeAligner.MapSsq)]
    [TestCase("bwa", 0, AbyssPeAligner.Bwa)]
    public void AbyssPe_SingleKmerAndAligner_ReturnTheLibraryResult(string aligner, int singleKmer, AbyssPeAligner expected)
    {
        var (reads1, reads2) = Library();
        var tool = AlignmentTools.AbyssPe(reads1, reads2, 31, s: 200, n: 3, singleKmer: singleKmer, aligner: aligner);
        var library = SequenceAssembler.AbyssPe(reads1.Zip(reads2).ToList(), new AbyssPeOptions(31) { S = 200, N = 3, SingleKmer = singleKmer, Aligner = expected });
        Assert.That(tool.Contigs, Is.EqualTo(library.Contigs));
        Assert.That(tool.Scaffolds, Is.EqualTo(library.Scaffolds));
        Assert.That(tool.Stats, Is.EqualTo(library.Stats));
        Assert.That(tool.Contigs, Is.Not.Empty);
    }

    [Test]
    public void AbyssPe_AlignersThatCannotSucceed_Fail()
    {
        var (reads1, reads2) = Library();
        Assert.That(() => AlignmentTools.AbyssPe(reads1, reads2, 31, aligner: "bwasw"), NUnit.Framework.Throws.InvalidOperationException, "the wrapper drops every second read");
        Assert.That(() => AlignmentTools.AbyssPe(reads1, reads2, 31, s: 200, n: 3, aligner: "bowtie2"), NUnit.Framework.Throws.InvalidOperationException, "FASTA reads");
        Assert.That(() => AlignmentTools.AbyssPe(reads1, reads2, 31, aligner: "dida"), NUnit.Framework.Throws.ArgumentException);
    }
}
