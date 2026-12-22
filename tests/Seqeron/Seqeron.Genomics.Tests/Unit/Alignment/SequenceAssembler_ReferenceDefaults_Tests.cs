// ASSEMBLY-OLC-001 / ASSEMBLY-DBG-001 / ASSEMBLY-STRGRAPH-001 / ASSEMBLY-MULTIK-001 — R4-WP2 (A21-13): per-assembler AssemblyParameters defaults.
// Evidence: docs/Evidence/ASSEMBLY-OLC-001-Evidence.md (R4-WP2 addendum).
// Sources (opened as text): SGA jts/sga master src/SGA/overlap.cpp:64-65,94-95 (-e default exact, -m default DEFAULT_MIN_OVERLAP),
//   src/SGA/SGACommon.h:31 (#define DEFAULT_MIN_OVERLAP 45), src/SGA/assemble.cpp usage (no minimum contig length, only -m);
//   Velvet dzerbino/velvet src/run2.c:43,92,580-583 (-min_contig_lgth default -1 / "hash length * 2"; minContigKmerLength = k when < 2k),
//   src/graphStats.c:983 (nodes with getNodeLength < minLength are not exported => contigs of at least k + k - 1 bases);
//   IDBA loneknightpy/idba src/release/idba_ud.cpp:79 (min_contig = 200); ABySS MergeContigs.cpp:97,100 (20 / 0.9).

using static Seqeron.Genomics.Alignment.SequenceAssembler;

namespace Seqeron.Genomics.Tests.Unit.Alignment;

[TestFixture]
public class SequenceAssembler_ReferenceDefaults_Tests
{
    private static string RandomDna(int seed, int n)
    {
        var rng = new Random(seed);
        return new string(Enumerable.Range(0, n).Select(_ => "ACGT"[rng.Next(4)]).ToArray());
    }

    private static AssemblyResult Dbg(string[] reads, AssemblyParameters p) =>
        AssembleDeBruijn(reads, p, includeReverseComplement: true, clipTips: false, removeBubbles: false);

    // No tip removal: reads are shorter than SGA's default tip length 300, which would remove every unitig.
    private static readonly StringGraphOptions NoTips = new() { Layout = StringGraphLayout.CompactUnitig, MinTipLength = 0 };

    private static AssemblyResult Sg(string[] reads, AssemblyParameters? p = null) =>
        AssembleStringGraph(reads, p, options: NoTips);

    [Test]
    public void ResolveOlc_KeepsDocumentedConveniences_AndExplicitValuesWin()
    {
        Assert.Multiple(() =>
        {
            Assert.That(new AssemblyParameters().ResolveOlc(), Is.EqualTo((20, 0.9, 100)));
            Assert.That(new AssemblyParameters(MinOverlap: 5).ResolveOlc(), Is.EqualTo((5, 0.9, 100)));
            Assert.That(new AssemblyParameters(7, 1.0, 31, 1).ResolveOlc(), Is.EqualTo((7, 1.0, 1)));
            Assert.That((OlcDefaultMinOverlap, OlcDefaultMinIdentity, OlcDefaultMinContigLength), Is.EqualTo((20, 0.9, 100)));
        });
    }

    [Test]
    public void ResolveStringGraph_IsSgaOverlapDefaults_45_Exact_NoContigFilter()
    {
        Assert.Multiple(() =>
        {
            Assert.That(new AssemblyParameters().ResolveStringGraph(), Is.EqualTo((45, 1.0, 0)));
            Assert.That(DefaultParameters.ResolveStringGraph(), Is.EqualTo((45, 1.0, 0)));
            // the old 20 / 0.9 / 100 stay reachable explicitly
            Assert.That(new AssemblyParameters(20, 0.9, null, 100).ResolveStringGraph(), Is.EqualTo((20, 0.9, 100)));
            Assert.That(new AssemblyParameters(MinIdentity: 0.95).ResolveStringGraph(), Is.EqualTo((45, 0.95, 0)));
        });
    }

    [TestCase(31, 61)]
    [TestCase(5, 9)]
    [TestCase(2, 3)]
    public void ResolveDeBruijn_MinContigLength_IsVelvetTwoKMinusOne(int k, int expected)
    {
        Assert.Multiple(() =>
        {
            Assert.That(new AssemblyParameters(KmerSize: k).ResolveDeBruijn(), Is.EqualTo((k, expected)));
            Assert.That(VelvetDefaultMinContigLength(k), Is.EqualTo(expected));
            Assert.That(new AssemblyParameters(KmerSize: k, MinContigLength: 100).ResolveDeBruijn(), Is.EqualTo((k, 100)), "the old 100 stays explicit");
            Assert.That(new AssemblyParameters().ResolveDeBruijn(), Is.EqualTo((31, 61)));
        });
    }

    [Test]
    public void AssembleDeBruijn_DefaultMinContigLength_FollowsK()
    {
        string genome = RandomDna(11, 90);
        // k = 11 -> default 21: a 20-base read is dropped, a 21-base read kept; explicit 100 drops both (old default).
        var p = new AssemblyParameters(KmerSize: 11);
        Assert.Multiple(() =>
        {
            Assert.That(Dbg(new[] { genome[..20] }, p).Contigs, Is.Empty);
            Assert.That(Dbg(new[] { genome[..21] }, p).Contigs, Has.Count.EqualTo(1));
            Assert.That(Dbg(new[] { genome[..21] }, new AssemblyParameters(KmerSize: 11, MinContigLength: 100)).Contigs, Is.Empty);
            Assert.That(Dbg(new[] { genome[..21] }, new AssemblyParameters(KmerSize: 11, MinContigLength: 1)).Contigs, Has.Count.EqualTo(1));
        });
    }

    [Test]
    public void AssembleStringGraph_Defaults_AreSgaOverlap45Exact_NoContigFilter()
    {
        string g = RandomDna(21, 220);
        string r1 = g[..120], r2 = g[90..];                       // 30-base overlap < 45
        string r3 = g[..120], r4 = g[60..];                       // 60-base overlap >= 45
        string r4Mismatch = g[60..].Remove(5, 1).Insert(5, g[65] == 'A' ? "C" : "A"); // one mismatch inside the overlap

        Assert.Multiple(() =>
        {
            Assert.That(Sg(new[] { r1, r2 }).Contigs, Has.Count.EqualTo(2), "30 < 45: not joined by default");
            Assert.That(Sg(new[] { r1, r2 }, new AssemblyParameters(20, 0.9, null, 100)).Contigs, Has.Count.EqualTo(1), "old 20/0.9 explicit joins");
            Assert.That(Sg(new[] { r3, r4 }).Contigs, Has.Count.EqualTo(1), "60 >= 45 exact: joined");
            Assert.That(Sg(new[] { r3, r4Mismatch }).Contigs, Has.Count.EqualTo(2), "-e 0: a mismatch breaks the overlap");
            Assert.That(Sg(new[] { r3, r4Mismatch }, new AssemblyParameters(MinIdentity: 0.9)).Contigs, Has.Count.EqualTo(1), "approximate overlap with explicit identity");
            Assert.That(Sg(new[] { g[..30] }).Contigs, Has.Count.EqualTo(1), "sga assemble has no minimum contig length");
            Assert.That(Sg(new[] { g[..30] }, new AssemblyParameters(MinContigLength: 100)).Contigs, Is.Empty);
        });
    }

    /// <summary>R16-WP16: the same defaults on the default SGA route (reads of >= 40 bases survive sga preprocess; no tip trimming, which would remove every island below 300 bases).</summary>
    [Test]
    public void AssembleStringGraph_DefaultSgaRoute_Overlap45Exact_NoContigFilter()
    {
        string g = RandomDna(21, 220);
        string r1 = g[..120], r2 = g[90..];                       // 30-base overlap < 45
        string r3 = g[..120], r4 = g[60..];                       // 60-base overlap >= 45
        string r4Mismatch = g[60..].Remove(5, 1).Insert(5, g[65] == 'A' ? "C" : "A");
        var plain = new StringGraphOptions { MinTipLength = 0 };
        AssemblyResult Sga(string[] reads, AssemblyParameters? p = null) => AssembleStringGraph(reads, p, options: plain);

        Assert.Multiple(() =>
        {
            Assert.That(Sga(new[] { r1, r2 }).Contigs, Has.Count.EqualTo(2), "30 < 45: not joined by default");
            Assert.That(Sga(new[] { r1, r2 }, new AssemblyParameters(20, 0.9, null, 100)).Contigs, Has.Count.EqualTo(1), "explicit 20 / 0.9 joins (sga overlap -m 20 -e 0.1)");
            Assert.That(Sga(new[] { r3, r4 }).Contigs, Has.Count.EqualTo(1), "60 >= 45 exact: joined");
            Assert.That(Sga(new[] { r3, r4Mismatch }).Contigs, Has.Count.EqualTo(2), "-e 0: a mismatch breaks the overlap");
            Assert.That(Sga(new[] { g[..45] }).Contigs, Has.Count.EqualTo(1), "sga assemble has no minimum contig length");
            Assert.That(Sga(new[] { g[..45] }, new AssemblyParameters(MinContigLength: 100)).Contigs, Is.Empty);
            Assert.That(Sga(new[] { g[..30] }).Contigs, Is.Empty, "a read shorter than 40 bases is dropped by sga preprocess");
            Assert.That(AssembleStringGraph(new[] { g[..45] }).Contigs, Is.Empty, "default MinTipLength 300 removes an island of 45 bases (SGTrimVisitor)");
        });
    }

    [Test]
    public void AssembleOlc_Defaults_Unchanged_NoReferenceValueExists()
    {
        string g = RandomDna(31, 200);
        // 30-base overlap >= 20 (OLC convenience): joined; the string graph default (45) would not join it.
        string[] reads = { g[..120], g[90..] };
        Assert.Multiple(() =>
        {
            Assert.That(AssembleOLC(reads).Contigs, Is.EqualTo(new[] { g }));
            Assert.That(Sg(reads).Contigs, Has.Count.EqualTo(2));
        });
    }

    [Test]
    public void AssembleDeBruijnMultiK_DefaultMinContigLength_IsIdba200()
    {
        string g = RandomDna(41, 150);
        Assert.Multiple(() =>
        {
            Assert.That(IdbaDefaultMinContigLength, Is.EqualTo(200));
            Assert.That(AssembleDeBruijnMultiK(new[] { g }, new[] { 21 }).Contigs, Is.Empty, "150 < 200");
            Assert.That(AssembleDeBruijnMultiK(new[] { g }, new[] { 21 }, 100).Contigs, Has.Count.EqualTo(1), "the old 100 stays explicit");
        });
    }
}
