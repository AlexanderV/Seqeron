// ASSEMBLY-DBG-001 audit round 16 (F3900-F3902): where spades-core aborts on the k-mer coverage histogram, the port fails too; the two-step stages keep the mode.
// Oracle: the apt spades 3.15.5 (`spades.py --only-assembler -t 1`): tools/review/oracles/B10/spades_coverage_abort_real.py -> TestData/Assembly/spades_coverage_abort_real.jsonl.gz.
using System.Text.Json;
using Seqeron.Genomics.Alignment;
using Seqeron.Genomics.Tests.TestData;
using static Seqeron.Genomics.Alignment.SequenceAssembler;

namespace Seqeron.Genomics.Tests.Unit.Alignment;

[TestFixture]
[Category("ASSEMBLY-DBG-001")]
public class SequenceAssembler_SpadesCoverageAbort_F3900_Tests
{
    private static readonly JsonElement[] Rows = OracleData.ReadRows("spades_coverage_abort_real.jsonl").ToArray();

    private static string Canonical(string s)
    {
        string rc = new(s.Reverse().Select(c => c switch { 'A' => 'T', 'C' => 'G', 'G' => 'C', _ => 'A' }).ToArray());
        return string.CompareOrdinal(s, rc) <= 0 ? s : rc;
    }

    private static AssemblyResult Run(IReadOnlyList<string> reads, int[] k, string variant)
        => AssembleDeBruijnSpades(reads, k,
            careful: variant == "careful",
            mode: variant switch { "isolate" => SpadesAssemblyMode.Isolate, "plasmid" => SpadesAssemblyMode.Plasmid, "sc" => SpadesAssemblyMode.SingleCell, _ => SpadesAssemblyMode.Default },
            coverageCutoff: variant switch { "cut2" => SpadesCoverageCutoff.Of(2), "cutauto" => SpadesCoverageCutoff.Auto, _ => null },
            disableRepeatResolution: variant == "norr");

    [Test]
    public void RealBinary_AbortsAndContigs_AreReproduced()
    {
        var failures = new List<string>();
        foreach (var row in Rows)
        {
            string id = $"{row.GetProperty("name").GetString()}/{row.GetProperty("variant").GetString()}";
            var reads = row.GetProperty("reads").EnumerateArray().Select(e => e.GetString()!).ToList();
            var k = row.GetProperty("k").EnumerateArray().Select(e => e.GetInt32()).ToArray();
            bool abort = row.GetProperty("abort").GetBoolean();
            try
            {
                var result = Run(reads, k, row.GetProperty("variant").GetString()!);
                var expected = row.GetProperty("contigs").EnumerateArray().Select(e => Canonical(e.GetString()!)).OrderBy(c => c, StringComparer.Ordinal).ToList();
                if (abort) failures.Add($"{id}: SPAdes aborts, the port returned {result.Contigs.Count} contigs");
                else if (!expected.SequenceEqual(result.Contigs.Select(Canonical).OrderBy(c => c, StringComparer.Ordinal)))
                    failures.Add($"{id}: contigs differ ({expected.Count} real, {result.Contigs.Count} port)");
            }
            catch (InvalidOperationException e)
            {
                if (!abort || !e.Message.Contains("Invalid kmer coverage histogram")) failures.Add($"{id}: {e.Message}");
            }
        }

        Assert.Multiple(() =>
        {
            Assert.That(Rows.Count(r => r.GetProperty("abort").GetBoolean()), Is.GreaterThanOrEqualTo(30), "the corpus keeps its aborting rows");
            Assert.That(failures, Is.Empty);
        });
    }

    // 10 copies of a read: maximal (k+1)-mer coverage 10, CHECK_FATAL_ERROR(cov_.size() > 10); 11 copies pass (real rows copies10 / copies11).
    private const string Read = "ACGTTGCATGGACCGTAAGCTTGGCATCGAGTCCAGGATATCGCAATGCGTACCGGTTAAGCCTAGGACT";

    private static string[] Copies(int n) => Enumerable.Repeat(Read, n).ToArray();

    [Test]
    public void EveryAssemblyEntry_Aborts_AtTenCopies_NotAtEleven()
    {
        var none = Array.Empty<SpadesPairedLibrary>();
        Assert.Multiple(() =>
        {
            var e = Assert.Throws<InvalidOperationException>(() => AssembleDeBruijnSpades(Copies(10), [21]));
            Assert.That(e!.Message, Does.Contain("Invalid kmer coverage histogram").And.Contain("k = 21").And.Contain("coverage 10"));
            Assert.Throws<InvalidOperationException>(() => AssembleDeBruijnSpadesPairInfo(Copies(10), [21], none));
            Assert.Throws<InvalidOperationException>(() => AssembleDeBruijnSpadesDistances(Copies(10), [21], none));
            Assert.Throws<InvalidOperationException>(() => AssembleDeBruijnSpadesPathExtend(Copies(10), [21], none));
            Assert.DoesNotThrow(() => AssembleDeBruijnSpades(Copies(11), [21]));
        });
    }

    [Test]
    public void SuppliedBounds_ReplaceTheModel_UnlessTheCutoffNeedsIt()
    {
        Assert.Multiple(() =>
        {
            Assert.DoesNotThrow(() => AssembleDeBruijnSpades(Copies(3), [21], coverageBound: 0, meanCoverage: 0));
            Assert.Throws<InvalidOperationException>(() => AssembleDeBruijnSpades(Copies(3), [21], coverageBound: 0));
            Assert.Throws<InvalidOperationException>(() => AssembleDeBruijnSpades(Copies(3), [21], meanCoverage: 0));
            Assert.Throws<InvalidOperationException>(() => AssembleDeBruijnSpades(Copies(3), [21], coverageBound: 0, meanCoverage: 0, coverageCutoff: SpadesCoverageCutoff.Auto));
            Assert.DoesNotThrow(() => AssembleDeBruijnSpades(Copies(3), [21], mode: SpadesAssemblyMode.SingleCell), "uneven_depth: no coverage model");
            var earlier = new SpadesSimplificationOptions { AbortOnUnfittableCoverage = false };
            Assert.That(AssembleDeBruijnSpades(Copies(3), [21], options: earlier).Contigs,
                Is.EqualTo(AssembleDeBruijnSpades(Copies(3), [21], coverageBound: 0, meanCoverage: 0).Contigs), "earlier behaviour: bounds 0");
        });
    }

    [Test]
    public void ModelQuery_KeepsReportingNotFitted()
        => Assert.That(FitSpadesKmerCoverageModel(SpadesKmerCoverageHistogram(Copies(3), 21)), Is.EqualTo(SpadesCoverageFit.NotFitted));

    // generateK: k >= read length (70) never runs; without the driver rule the empty k = 71 histogram aborts as spades-core would.
    [Test]
    public void ExplicitK_NotSmallerThanTheReadLength_IsDroppedByTheDriver()
    {
        var reads = Copies(20);
        var only21 = AssembleDeBruijnSpades(reads, [21]);
        Assert.Multiple(() =>
        {
            Assert.That(Read.Length, Is.EqualTo(70));
            Assert.That(AssembleDeBruijnSpades(reads, [21, 71]).Contigs, Is.EqualTo(only21.Contigs));
            Assert.That(AssembleDeBruijnSpades(reads, [71]).Contigs, Is.Empty);
            Assert.That(AssembleDeBruijnSpades(reads, [71], careful: true).TotalReads, Is.EqualTo(20));
            Assert.That(AssembleDeBruijnSpadesPathExtend(reads, [71], Array.Empty<SpadesPairedLibrary>()).Contigs, Is.Empty);
            Assert.Throws<InvalidOperationException>(() => AssembleDeBruijnSpades(reads, [21, 71], options: new SpadesSimplificationOptions { DriverIterationSettings = false }));
        });
    }

    private static (List<string> Reads, SpadesPairedLibrary Library) Pairs(int seed)
    {
        var rng = new Random(seed);
        string g = new(Enumerable.Range(0, 1500).Select(_ => "ACGT"[rng.Next(4)]).ToArray());
        var reads = new List<string>();
        for (int s = 0; s + 300 <= g.Length; s += 4)
        {
            reads.Add(g.Substring(s, 100));
            reads.Add(new string(g.Substring(s + 200, 100).Reverse().Select(c => c switch { 'A' => 'T', 'C' => 'G', 'G' => 'C', _ => 'A' }).ToArray()));
        }

        return (reads, new SpadesPairedLibrary(300));
    }

    private static string Text(SpadesDistanceEstimationResult r)
        => string.Join(";", r.Libraries.Select(l => string.Join(",", l.Clustered) + "|" + string.Join(",", l.Scaffolding)));

    [TestCase(SpadesAssemblyMode.Default)]
    [TestCase(SpadesAssemblyMode.Meta)]
    [TestCase(SpadesAssemblyMode.Rna)]
    [TestCase(SpadesAssemblyMode.SingleCell)]
    public void TwoStepStages_DefaultToTheModeOfThePairInfo(SpadesAssemblyMode mode)
    {
        var (reads, library) = Pairs(3902);
        var info = AssembleDeBruijnSpadesPairInfo(reads, [21], [library], mode: mode);
        var twoStep = EstimateSpadesDistances(info);
        var explicitMode = EstimateSpadesDistances(info, SpadesDistanceEstimationOptions.ForMode(mode));
        var paths = ExtendSpadesPaths(twoStep);
        var explicitPaths = ExtendSpadesPaths(twoStep, SpadesPathExtendOptions.ForMode(mode));
        Assert.Multiple(() =>
        {
            Assert.That(info.Mode, Is.EqualTo(mode));
            Assert.That(info.Libraries.Single().Usable, Is.True);
            Assert.That(Text(twoStep), Is.EqualTo(Text(explicitMode)));
            if (mode == SpadesAssemblyMode.Rna)
                Assert.That(twoStep.Libraries.Single().Scaffolding, Is.Empty, "rna_mode.info scaffolder.cluster_info false");
            Assert.That(paths.Contigs.Select(c => c.Sequence), Is.EqualTo(explicitPaths.Contigs.Select(c => c.Sequence)));
            Assert.That(paths.FilteredPaths.Keys, Is.EquivalentTo(explicitPaths.FilteredPaths.Keys));
        });
    }
}
