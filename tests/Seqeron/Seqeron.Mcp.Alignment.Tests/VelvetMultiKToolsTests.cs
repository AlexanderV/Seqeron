using NUnit.Framework;
using Seqeron.Genomics.Alignment;
using Seqeron.Mcp.Alignment.Tools;

namespace Seqeron.Mcp.Alignment.Tests;

/// <summary>
/// R14c (F1191): the MCP wrapper of the Pebble run exposes the multi-k driver of velveth (<c>velveth DIR m,M,s</c>: kMax, kStep); every hash length is the single-k run of that k
/// (oracle: real velveth / velvetg 1.2.10, velvet_multik_real_oracle.py).
/// </summary>
[TestFixture]
public class VelvetMultiKToolsTests
{
    private static string[] Reads(int seed)
    {
        var rng = new Random(seed);
        string genome = new(Enumerable.Range(0, 400).Select(_ => "ACGT"[rng.Next(4)]).ToArray());
        var reads = new List<string>();
        for (int p = 0; p + 40 <= genome.Length; p += 5) reads.Add(genome.Substring(p, 40));
        return reads.ToArray();
    }

    [Test]
    public void MultiK_Binding_DelegatesToCore_AndReportsTheLastHashLength()
    {
        var reads = Reads(3);
        var tool = AlignmentTools.ResolveRepeatsWithReadPairs([], 11, null, null, null, extraReads: reads, cleanGraph: true, kMax: 18, kStep: 4);
        var core = SequenceAssembler.ResolveRepeatsWithLibrariesAtHashLengths(reads, [new PebbleLibrary([], null, null)], 11, 18, 4, null, cleanGraph: true);
        Assert.That(tool.HashLengths!.Select(x => x.K), Is.EqualTo(new[] { 11, 15 }));
        Assert.That(tool.HashLengths!.Select(x => x.Contigs), Is.EqualTo(core.Select(x => x.Contigs.ToArray())));
        Assert.That(tool.Contigs, Is.EqualTo(core[^1].Contigs));
        Assert.That(tool.ContigCount, Is.EqualTo(core[^1].Contigs.Count));
    }

    [Test]
    public void SingleK_HasNoHashLengthList()
    {
        var tool = AlignmentTools.ResolveRepeatsWithReadPairs([], 13, null, null, null, extraReads: Reads(4), cleanGraph: true);
        Assert.That(tool.HashLengths, Is.Null);
    }

    [Test]
    public void MultiK_StepWithoutEnd_Throws()
        => Assert.Throws<ArgumentException>(() => AlignmentTools.ResolveRepeatsWithReadPairs([], 11, null, null, null, extraReads: Reads(5), kStep: 4));

    [Test]
    public void MultiK_OnTheOlderModel_Throws()
        => Assert.Throws<ArgumentException>(() => AlignmentTools.ResolveRepeatsWithReadPairs([], 11, null, null, null, extraReads: Reads(5), velvetNodeGraph: false, kMax: 17));

    [Test]
    public void MultiK_EndNotAboveTheFirstHashLength_Throws()
        => Assert.Throws<ArgumentOutOfRangeException>(() => AlignmentTools.ResolveRepeatsWithReadPairs([], 11, null, null, null, extraReads: Reads(5), kMax: 11));

    // ---- F1192: runReport (-exportFiltered yes, -unused_reads yes) ----

    [Test]
    public void RunReport_Binding_DelegatesToCore()
    {
        var reads = Reads(6).Concat(Reads(7).Take(6).Select(r => r[..20] + "A" + r[21..])).ToArray();
        var tool = AlignmentTools.ResolveRepeatsWithReadPairs([], 15, null, null, null, extraReads: reads, cleanGraph: true, coverageCutoff: 2, runReport: true);
        var report = new VelvetRunReport();
        var core = SequenceAssembler.ResolveRepeatsWithLibraries(reads, [new PebbleLibrary([], null, null)], 15, null, cleanGraph: true, coverageCutoff: 2, report: report);
        Assert.That(tool.Contigs, Is.EqualTo(core));
        Assert.That(tool.Report, Is.Not.Null);
        Assert.Multiple(() =>
        {
            Assert.That(tool.Report!.ReadCount, Is.EqualTo(reads.Length));
            Assert.That(tool.Report.UsedReadCount, Is.EqualTo(report.UsedReadCount));
            Assert.That(tool.Report.UnusedReadIds, Is.EqualTo(report.UnusedReadIds));
            Assert.That(tool.Report.LowCoverageContigs, Is.EqualTo(report.LowCoverageContigs));
            Assert.That(tool.Report.HighCoverageContigs, Is.EqualTo(report.HighCoverageContigs));
        });
    }

    [Test]
    public void RunReport_IsOffByDefault()
        => Assert.That(AlignmentTools.ResolveRepeatsWithReadPairs([], 15, null, null, null, extraReads: Reads(8), cleanGraph: true).Report, Is.Null);

    [Test]
    public void RunReport_WithTheMultiKDriverOrTheOlderModel_Throws()
    {
        Assert.Throws<ArgumentException>(() => AlignmentTools.ResolveRepeatsWithReadPairs([], 11, null, null, null, extraReads: Reads(9), kMax: 17, runReport: true));
        Assert.Throws<ArgumentException>(() => AlignmentTools.ResolveRepeatsWithReadPairs([], 11, null, null, null, extraReads: Reads(9), velvetNodeGraph: false, runReport: true));
    }

    [Test]
    public void EmulatePackagedVelvetg_DelegatesToCore_AndIsOffByDefault()
    {
        var reads = new[] { "AAAAAAAAAAAAAAAAAGACTGCGAACGAAATGGGCTAGGCAAATGCTCACTGACGCGTACTGCGCT", "AAAAAAAAAAAAAAAAACTGCGAACGAAATGGGCTAGGCAAATGCTCACTGACGCGTACTGCGCTCT", "GCCAGGAATATAGTTGTTGGAGAGGAAACACGGAGATACGTGGGCAAGAT",
            "AAAAAAAAAAAAAAAAAAAGATAGTTGTTGGAGAGGAAAGACGGAGATACGTGGGCAAGATGTAGAT", "CTTGCCCACGTATCTCCGTGTTTCCTCTCCAACAACTATATTCCTGGCCA", "AAAAAAAAAAAAAAAAAAAAGTTGTTGGAGAGGAAACACGGAGATACGTGGGCAAGATGTAGATACTGTA" };
        var plain = AlignmentTools.ResolveRepeatsWithReadPairs([], 17, null, null, null, extraReads: reads, cleanGraph: true);
        var binary = AlignmentTools.ResolveRepeatsWithReadPairs([], 17, null, null, null, extraReads: reads, cleanGraph: true, emulatePackagedVelvetgUnguardedRead: true);
        Assert.That(plain.Contigs.Select(c => c.Length).OrderBy(x => x), Is.EqualTo(new[] { 59, 64 }));
        Assert.That(binary.Contigs.Select(c => c.Length), Is.EqualTo(new[] { 78 }));
        Assert.Throws<ArgumentException>(() => AlignmentTools.ResolveRepeatsWithReadPairs([], 17, null, null, null, extraReads: reads, velvetNodeGraph: false, emulatePackagedVelvetgUnguardedRead: true));
    }
}
