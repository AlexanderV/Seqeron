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

    /// <summary>R16-WP12 (F1420-F1424): spades.py runs BayesHammer unless --only-assembler and accepts FASTQ only: the default (bayesHammer omitted) is on when qualities are given, off without; false = --only-assembler.</summary>
    [Test]
    public void AssembleSpades_BayesHammerDefault_FollowsTheDriver()
    {
        var (reads, quals) = Library(9, true);
        var explicitOn = AlignmentTools.AssembleDeBruijnSpades(reads, [21], bayesHammer: true, qualities: quals, qualityOffset: 33);
        var byDefault = AlignmentTools.AssembleDeBruijnSpades(reads, [21], qualities: quals, qualityOffset: 33);
        Assert.That(byDefault.Contigs, Is.EqualTo(explicitOn.Contigs), "qualities given: hammer runs by default");
        var coreOff = global::Seqeron.Genomics.Alignment.SequenceAssembler.AssembleDeBruijnSpades(reads, [21]);
        var onlyAssembler = AlignmentTools.AssembleDeBruijnSpades(reads, [21], bayesHammer: false, qualities: quals, qualityOffset: 33);
        Assert.That(onlyAssembler.Contigs, Is.EqualTo(coreOff.Contigs), "--only-assembler");
        Assert.That(AlignmentTools.AssembleDeBruijnSpades(reads, [21]).Contigs, Is.EqualTo(coreOff.Contigs), "FASTA input: no hammer");
    }

    /// <summary>R16-WP12: several libraries with BayesHammer are corrected jointly (one k-mer index) and assembled with every paired library; equals the core call.</summary>
    [Test]
    public void AssembleSpades_SeveralLibraries_AreCorrectedJointly()
    {
        var rng = new Random(790);
        string g = Rand(rng, 500);
        string Rc(string x) => new(x.Reverse().Select(c => c switch { 'A' => 'T', 'C' => 'G', 'G' => 'C', _ => 'A' }).ToArray());
        var reads = new List<string>();
        void Add(int s, int t) { reads.Add(g.Substring(s, 50)); reads.Add(Rc(g.Substring(t - 50, 50))); }
        for (int s = 0; s + 100 <= 250; s += 5) Add(s, s + 100);
        for (int s = 238; s + 100 <= 500; s += 5) Add(s, s + 100);
        reads.Add(g.Substring(100, 50));
        var arr = reads.ToArray();
        var quals = arr.Select(r => (string?)new string('I', r.Length)).ToArray();
        int pairs = (arr.Length - 1) / 2, half = pairs / 2;
        int[] first = Enumerable.Range(0, half).SelectMany(i => new[] { 2 * i, 2 * i + 1 }).ToArray();
        int[] second = Enumerable.Range(half, pairs - half).SelectMany(i => new[] { 2 * i, 2 * i + 1 }).ToArray();
        var tool = AlignmentTools.AssembleDeBruijnSpades(arr, [15], 0.0, 0.0, correctMismatches: false, qualities: quals, qualityOffset: 33, pairedInsertSize: 150, pairedInsertSizeDeviation: 15,
            pairedReadIndices: first, additionalLibraries: [new SpadesLibraryInput(150, 15, "FR", second)]);
        global::Seqeron.Genomics.Alignment.BayesHammerLibrary Lib(int[] idx, bool single = false)
        {
            if (single) return new(Array.Empty<string>(), null, Array.Empty<string>(), null, idx.Select(i => arr[i]).ToArray(), idx.Select(i => quals[i]).ToArray());
            var l = idx.Where((_, i) => i % 2 == 0).ToArray();
            var r = idx.Where((_, i) => i % 2 == 1).ToArray();
            return new(l.Select(i => arr[i]).ToArray(), l.Select(i => quals[i]).ToArray(), r.Select(i => arr[i]).ToArray(), r.Select(i => quals[i]).ToArray());
        }

        var pl = new global::Seqeron.Genomics.Alignment.SpadesPairedLibrary(150, 15);
        var core = global::Seqeron.Genomics.Alignment.SequenceAssembler.AssembleDeBruijnSpadesCorrectedLibraries(
            new[]
            {
                new global::Seqeron.Genomics.Alignment.SpadesHammerLibrary(Lib(first), pl),
                new global::Seqeron.Genomics.Alignment.SpadesHammerLibrary(Lib(second), pl),
                new global::Seqeron.Genomics.Alignment.SpadesHammerLibrary(Lib(new[] { arr.Length - 1 }, true)),
            }, [15], new global::Seqeron.Genomics.Alignment.BayesHammerOptions { QualityOffset = 33 }, 0.0, 0.0, false, 0,
            new global::Seqeron.Genomics.Alignment.SpadesSimplificationOptions { CorrectMismatches = false });
        Assert.That(tool.Contigs, Is.EqualTo(core.Contigs));
        Assert.That(tool.Contigs, Is.Not.Empty);
        Assert.Throws<ArgumentException>(() => AlignmentTools.AssembleDeBruijnSpades(arr, [15], bayesHammer: true, pairedInsertSize: 150, pairedReadIndices: first,
            additionalLibraries: [new SpadesLibraryInput(150, 15, "FR", first)]), "a read in two libraries");
    }

    /// <summary>R32a (F2800, F2802): kmerOrder selects the k-mer numbering; includeFastq returns the corrected FASTQ records (N-padded reads and quality lines) of the core.</summary>
    [Test]
    public void CorrectReadsBayesHammer_Binding_KmerOrderAndFastq()
    {
        var (reads, quals) = Library(3, true);
        var core = global::Seqeron.Genomics.Alignment.SequenceAssembler.CorrectReadsBayesHammer(reads, quals,
            new global::Seqeron.Genomics.Alignment.BayesHammerOptions { QualityOffset = 33, KmerOrder = global::Seqeron.Genomics.Alignment.BayesHammerKmerOrder.Ascending });
        var tool = AlignmentTools.CorrectReadsBayesHammer(reads, quals, qualityOffset: 33, kmerOrder: "Ascending", includeFastq: true);
        Assert.Multiple(() =>
        {
            Assert.That(tool.SingleReads, Is.EqualTo(core.SingleReads));
            Assert.That(tool.Fastq!.SingleReads, Is.EqualTo(core.PaddedSingleReads));
            Assert.That(tool.Fastq!.SingleQualities, Is.EqualTo(core.PaddedSingleQualities));
            Assert.That(tool.Fastq!.LeftReads, Is.Empty);
            Assert.That(AlignmentTools.CorrectReadsBayesHammer(reads, quals, qualityOffset: 33).Fastq, Is.Null);
            Assert.Throws<ArgumentException>(() => AlignmentTools.CorrectReadsBayesHammer(reads, quals, kmerOrder: "sorted"));
        });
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
