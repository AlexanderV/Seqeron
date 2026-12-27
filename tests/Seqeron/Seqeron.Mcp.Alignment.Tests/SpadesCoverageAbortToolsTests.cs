using NUnit.Framework;
using Seqeron.Mcp.Alignment.Tools;

namespace Seqeron.Mcp.Alignment.Tests;

/// <summary>F3900: the SPAdes tools report the abort of the reference ("Invalid kmer coverage histogram") instead of returning contigs.</summary>
[TestFixture]
public class SpadesCoverageAbortToolsTests
{
    private static readonly string[] Reads = Enumerable.Repeat("ACGTTGCATGGACCGTAAGCTTGGCATCGAGTCCAGGATATCGCAATGCGTACCGGTTAAGCCTAGGACT", 10).ToArray();

    private static void Aborts(TestDelegate call)
        => Assert.That(Assert.Throws<ArgumentException>(call)!.Message, Does.Contain("Invalid kmer coverage histogram"));

    [Test]
    public void EverySpadesTool_ReportsTheAbort()
    {
        Assert.Multiple(() =>
        {
            Aborts(() => AlignmentTools.AssembleDeBruijnSpades(Reads, [21]));
            Aborts(() => AlignmentTools.AssembleDeBruijnSpades(Reads, [21], disableRepeatResolution: true));
            Aborts(() => AlignmentTools.AssembleDeBruijnSpades(Reads, [21], coverageCutoff: "2"));
            Aborts(() => AlignmentTools.AssembleDeBruijnSpades(Reads, [21], qualities: Reads.Select(r => new string('I', r.Length)).ToArray(), qualityOffset: 33));
            Aborts(() => AlignmentTools.EstimateSpadesPairInfo(Reads, [21], []));
            Aborts(() => AlignmentTools.EstimateSpadesDistances(Reads, [21], []));
            Aborts(() => AlignmentTools.EstimateSpadesPaths(Reads, [21], []));
        });
        Assert.That(AlignmentTools.FitSpadesCoverageModel(reads: Reads, k: 21).Fitted, Is.False);
    }
}
