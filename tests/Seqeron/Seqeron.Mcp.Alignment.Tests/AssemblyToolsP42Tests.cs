using NUnit.Framework;
using Seqeron.Mcp.Alignment.Tools;

namespace Seqeron.Mcp.Alignment.Tests;

/// <summary>B10 p42: <c>bwa mem</c> option parity of <c>bwa_mem</c> and argument errors / hangs of assembly tools.</summary>
[TestFixture]
public class AssemblyToolsP42Tests
{
    private const string Reference =
        "GGTTTGCCTCGGCACAGTTTGGTAGCCCAAAGACGAGTCACGGTTAGTCTTAAGTTCAACAAGGCCTCGCGGACCCACTTTCCGTCCAGTCACAATATGCGATTTCCTGAGAACCGACGCAGAACTAAGGTTCAGCGACCGGGAGCAACGGGTTTCCGAAAAACACATTGTGTGTAAGTCTGGTCATCAATGTCTTGGCTAAAAACGGCGTTCCGCCTAAAGCAACGGAAGACCTGGACA";

    private const string Read = "CGGTTAGTGTTAAGTTCAACAAGGCCTCGCGGACCCACTTTCCGTCCAGTCACAATATGCTATTTCCTGAGAACCGACGCAGAACTAAGGAGCGACCGGGAGCAACGGGTTTCCGAA";

    private static BwaMemRecordDto Mem(string? readType = null, int matchScore = 1, int? k = null, int? w = null, double? dropRatio = null, int? mismatch = null,
        int? gapOpen = null, int? gapOpenInsertion = null, int? gapExtension = null, int? gapExtensionInsertion = null, int? clip = null, int? clip3 = null) =>
        AlignmentTools.BwaMem(["c"], [Reference], [Read], readType: readType, matchScore: matchScore, minSeedLength: k, bandWidth: w, chainDropRatio: dropRatio,
            mismatchPenalty: mismatch, gapOpen: gapOpen, gapOpenInsertion: gapOpenInsertion, gapExtension: gapExtension, gapExtensionInsertion: gapExtensionInsertion,
            clipPenalty: clip, clipPenalty3: clip3).Records[0];

    // expected values: real bwa 0.7.17 mem on the same reference and read
    [Test]
    public void BwaMem_OptionsAsRealBwa()
    {
        Assert.Multiple(() =>
        {
            Assert.That((Mem().Cigar, Mem().AlignmentScore), Is.EqualTo(("90M3D27M", 98)));
            Assert.That(Mem(mismatch: 7, gapOpen: 9, gapOpenInsertion: 4, gapExtension: 3, gapExtensionInsertion: 2, clip: 20, clip3: 0).AlignmentScore, Is.EqualTo(83));
            Assert.That(Mem(readType: "pacbio", matchScore: 2).AlignmentScore, Is.EqualTo(224), "-A applies together with -x");
            Assert.That(Mem(matchScore: 2, mismatch: 3).AlignmentScore, Is.EqualTo(206), "an explicit -B is not scaled by -A");
            Assert.That(Mem(k: 60).Flag, Is.EqualTo(4));
            Assert.That((Mem(w: 1, dropRatio: 0.9).Cigar, Mem(w: 1, dropRatio: 0.9).AlignmentScore), Is.EqualTo(("90M27S", 80)));
        });
    }

    [Test]
    public void BwaMem_RejectsOutOfRangeScores()
    {
        Assert.Throws<ArgumentOutOfRangeException>(() => Mem(gapExtension: 0));
        Assert.Throws<ArgumentOutOfRangeException>(() => Mem(matchScore: 128));
        Assert.Throws<ArgumentOutOfRangeException>(() => Mem(k: 0));
    }

    [Test]
    public void BwaAln_SeedLengthBeyondTheReadDisablesSeeding()
    {
        var sam = AlignmentTools.BwaAln(["c"], [Reference], [Reference.Substring(40, 60)], seedLength: int.MaxValue);
        Assert.That(sam.Records[0].Position, Is.EqualTo(41));
    }

    [Test]
    public void AssemblyTools_HugeRoundsAndLengthsTerminate()
    {
        var reads = Enumerable.Range(0, 12).Select(i => Reference.Substring(i * 14, 80)).ToArray();
        var idba = AlignmentTools.AssembleIdbaUd(reads, [21, 33], minContigLength: int.MaxValue);
        Assert.That(idba.Assembly.Contigs, Is.Empty);
        var asqg = AlignmentTools.SgaOverlapAsqg(reads, minOverlap: 31);
        var huge = AlignmentTools.AssembleSgaAsqg(asqg.Asqg, minOverlap: 31, trimRounds: int.MaxValue, smoothingRounds: int.MaxValue);
        var normal = AlignmentTools.AssembleSgaAsqg(asqg.Asqg, minOverlap: 31);
        Assert.That(huge.Contigs.Select(c => c.Sequence), Is.EqualTo(normal.Contigs.Select(c => c.Sequence)));
        Assert.That(() => AlignmentTools.AbyssScaffold(["0\t500\t0\t60\t61\n", "0 ;\n"], 25, minPairs: 1, minPairsEnd: int.MaxValue),
            Throws.ArgumentException.With.Message.Contains("-n range"));
    }

    [Test]
    public void AssemblyTools_InputErrorsCarryAMessage()
    {
        Assert.That(() => AlignmentTools.AbyssMap(["a"], ["ACGT"], ">t\n"), Throws.ArgumentException.With.Message.Contains("all empty"));
        var pairs = Enumerable.Range(0, 3).SelectMany(i => new[] { $"r{i}\t99\tc0\t1\t60\t100M\t=\t151\t250\t*\t*", $"r{i}\t147\tc0\t151\t60\t100M\t=\t1\t-250\t*\t*" });
        string[] cross = ["x\t97\tc0\t1\t60\t100M\tc1\t1\t0\t*\t*", "x\t145\tc1\t1\t60\t100M\tc0\t1\t0\t*\t*"];
        Assert.That(() => AlignmentTools.SgaBamToDe([.. new[] { "@SQ\tSN:c1\tLN:430" }, .. pairs, .. cross]),
            Throws.Exception.With.Message.Contains("no @SQ header line"));
        Assert.That(() => AlignmentTools.AbyssScaffold(["0\t500\t0\t60\t61\n", "digraph dist {\n\"0+\" -> \"0-\" [d=-30\n"], 25, minPairs: 1),
            Throws.Exception.With.Message.Contains("dot line"));
        Assert.That(() => AlignmentTools.CleanStringGraph(["ACGT", "ACGT", "AC", "GT"], [new(0, 2, 10, 2)], [1, 1]),
            Throws.InstanceOf<ArgumentException>().With.Message.Contains("overhang"));
    }

    [Test]
    public void AssemblyTools_HugeCorrectionRoundsAndTipLengthTerminate()
    {
        var reads = Enumerable.Range(0, 30).Select(i => Reference.Substring(i * 4, 80)).ToArray();
        var once = AlignmentTools.SgaCorrect(reads, algorithm: "overlap", overlapRounds: 5);
        var huge = AlignmentTools.SgaCorrect(reads, algorithm: "overlap", overlapRounds: int.MaxValue);
        Assert.That(huge.Output, Is.EqualTo(once.Output));
        Assert.That(AlignmentTools.SgaCorrect(reads, kmerRounds: int.MaxValue).Output, Is.EqualTo(AlignmentTools.SgaCorrect(reads).Output));
        Assert.That(() => AlignmentTools.AssembleDeBruijn(reads, kmerSize: 25, engine: "abyss", abyssTrimLength: int.MaxValue), Throws.Nothing);
    }
}
