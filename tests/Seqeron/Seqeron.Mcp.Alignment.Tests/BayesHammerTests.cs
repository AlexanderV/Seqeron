using NUnit.Framework;
using Seqeron.Mcp.Alignment.Tools;

namespace Seqeron.Mcp.Alignment.Tests;

/// <summary>MCP binding of SPAdes BayesHammer (R8-WP3, F754): correct_reads_bayes_hammer delegates to <c>SequenceAssembler.CorrectReadsBayesHammer</c>; assemble_de_bruijn_spades bayesHammer = true equals AssembleDeBruijnSpadesCorrected.</summary>
[TestFixture]
public class BayesHammerTests
{
    private static string Rand(Random rng, int n) => new(Enumerable.Range(0, n).Select(_ => "ACGT"[rng.Next(4)]).ToArray());

    private static (string[] Reads, string?[] Quals) Library(int seed, bool withError)
    {
        var rng = new Random(seed);
        string g = Rand(rng, 160);
        var reads = new List<string>();
        for (int rep = 0; rep < 10; rep++)
            for (int p = 0; p + 60 <= g.Length; p += 10)
                reads.Add(g.Substring(p, 60));
        var quals = reads.Select(r => (string?)new string('I', r.Length)).ToList();
        if (withError)
        {
            var a = reads[5].ToCharArray();
            a[20] = a[20] == 'A' ? 'C' : 'A';
            reads.Add(new string(a));
            var q = new string('I', 60).ToCharArray();
            q[20] = '+';
            quals.Add(new string(q));
        }

        return (reads.ToArray(), quals.ToArray());
    }

    [Test]
    public void SingleReads_DelegateToCore()
    {
        var (reads, quals) = Library(3, true);
        var core = global::Seqeron.Genomics.Alignment.SequenceAssembler.CorrectReadsBayesHammer(reads, quals,
            new global::Seqeron.Genomics.Alignment.BayesHammerOptions { QualityOffset = 33 });
        var tool = AlignmentTools.CorrectReadsBayesHammer(reads, quals, qualityOffset: 33);
        Assert.Multiple(() =>
        {
            Assert.That(tool.SingleReads, Is.EqualTo(core.SingleReads));
            Assert.That(tool.LeftReads, Is.Empty);
            Assert.That(tool.ChangedReads, Is.EqualTo(core.Statistics.ChangedReads).And.EqualTo(1));
            Assert.That(tool.SolidKmers, Is.EqualTo(core.Statistics.SolidKmers));
            Assert.That(tool.IndexedKmers, Is.EqualTo(core.Statistics.IndexedKmers));
            Assert.That(tool.Iterations, Is.EqualTo(1));
        });
    }

    [Test]
    public void PairedLibrary_DelegatesToCore()
    {
        var (reads, quals) = Library(5, false);
        var left = reads.Take(12).ToArray();
        var right = reads.Skip(12).Take(12).ToArray();
        var core = global::Seqeron.Genomics.Alignment.SequenceAssembler.CorrectReadsBayesHammer(left, null, right, null, null, null,
            new global::Seqeron.Genomics.Alignment.BayesHammerOptions { HammerMode = true });
        var tool = AlignmentTools.CorrectReadsBayesHammer(leftReads: left, rightReads: right, hammerMode: true);
        Assert.That(tool.LeftReads, Is.EqualTo(core.LeftReads));
        Assert.That(tool.RightReads, Is.EqualTo(core.RightReads));
        Assert.That(tool.PairIndices, Is.EqualTo(core.PairIndices));
        Assert.That(quals, Has.Length.EqualTo(reads.Length));
    }

    [Test]
    public void AssembleSpades_BayesHammerFlag_EqualsCorrectedAssembly()
    {
        var (reads, quals) = Library(9, true);
        var viaFlag = AlignmentTools.AssembleDeBruijnSpades(reads, [21], bayesHammer: true, qualities: quals, qualityOffset: 33);
        var core = global::Seqeron.Genomics.Alignment.SequenceAssembler.AssembleDeBruijnSpadesCorrected(reads, quals, [21],
            new global::Seqeron.Genomics.Alignment.BayesHammerOptions { QualityOffset = 33 });
        Assert.That(viaFlag.Contigs, Is.EqualTo(core.Contigs));
        var off = AlignmentTools.AssembleDeBruijnSpades(reads, [21]);
        var coreOff = global::Seqeron.Genomics.Alignment.SequenceAssembler.AssembleDeBruijnSpades(reads, [21]);
        Assert.That(off.Contigs, Is.EqualTo(coreOff.Contigs), "default = spades-core, no correction");
    }

    [Test]
    public void InvalidInput_Throws()
    {
        Assert.Throws<ArgumentException>(() => AlignmentTools.CorrectReadsBayesHammer(new[] { "ACGT" }, new string?[] { "BBBB" }));
        Assert.Throws<ArgumentException>(() => AlignmentTools.CorrectReadsBayesHammer(leftReads: new[] { "ACGT" }, rightReads: new[] { "ACGT", "A" }));
        Assert.Throws<ArgumentOutOfRangeException>(() => AlignmentTools.CorrectReadsBayesHammer(new[] { "ACGT" }, maxIterations: 0));
        Assert.That(AlignmentTools.CorrectReadsBayesHammer().SingleReads, Is.Empty);
    }
}
