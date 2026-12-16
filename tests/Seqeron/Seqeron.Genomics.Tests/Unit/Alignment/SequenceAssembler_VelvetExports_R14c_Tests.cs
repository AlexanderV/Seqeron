// B10 R14c (F1192): the export-only outputs of velvetg on the Velvet node graph - `-exportFiltered yes` (lowCoverageContigs.fa, highCoverageContigs.fa) and `-unused_reads yes`
// (UnusedReads.fa, "using u/n reads") - against the real velveth / velvetg 1.2.10 (apt package velvet 1.2.10+dfsg1-8). Oracle: tools/review/oracles/B10/velvet_exports_real_oracle.py
// (real binaries; frozen velvet_exports_real_oracle.jsonl.gz: 72 assemblies - errors, repeats, low coverage, -max_coverage, paired reads, poly-A - with the real files).

using System.Text.Json;

namespace Seqeron.Genomics.Tests.Unit.Alignment;

[TestFixture]
public class SequenceAssembler_VelvetExports_R14c_Tests
{
    private static string Rc(string s) => string.Concat(s.Reverse().Select(c => c switch { 'A' => 'T', 'C' => 'G', 'G' => 'C', 'T' => 'A', _ => c }));

    private static string Canon(string s) { string r = Rc(s); return string.CompareOrdinal(s, r) <= 0 ? s : r; }

    private static List<JsonElement> Rows() => OracleData.ReadRows("velvet_exports_real_oracle.jsonl");

    private static List<string> Strings(JsonElement e) => e.EnumerateArray().Select(x => x.GetString()!).ToList();

    private static (IReadOnlyList<string> Contigs, VelvetRunReport Report) Run(JsonElement r, bool withReport = true)
    {
        var reads = Strings(r.GetProperty("reads"));
        var libs = new List<PebbleLibrary>();
        if (r.GetProperty("paired").GetBoolean())
            libs.Add(new PebbleLibrary(Enumerable.Range(0, reads.Count / 2).Select(i => (2 * i, 2 * i + 1)).ToList(), r.GetProperty("ins").GetInt32(), r.GetProperty("sd").GetInt32()));
        string cut = r.GetProperty("cut").GetString()!;
        var report = withReport ? new VelvetRunReport() : null;
        var contigs = SequenceAssembler.ResolveRepeatsWithLibraries(reads, libs, r.GetProperty("k").GetInt32(), null, cleanGraph: true, coverageCutoff: cut == "auto" ? 0 : double.Parse(cut),
            autoCoverageCutoff: cut == "auto", coverageMask: 0, maxCoverage: r.GetProperty("maxcov").ValueKind == JsonValueKind.Number ? r.GetProperty("maxcov").GetDouble() : null, report: report, emulatePackagedVelvetgUnguardedRead: true);
        return (contigs, report!);
    }

    [Test]
    public void Corpus_HasTheDocumentedShape()
    {
        var rows = Rows();
        Assert.Multiple(() =>
        {
            Assert.That(rows, Has.Count.EqualTo(72));
            Assert.That(rows.Count(r => r.GetProperty("low").GetArrayLength() > 0), Is.GreaterThanOrEqualTo(15));
            Assert.That(rows.Count(r => r.GetProperty("high").GetArrayLength() > 0), Is.GreaterThanOrEqualTo(7));
            Assert.That(rows.Count(r => r.GetProperty("unused").GetArrayLength() > 0), Is.GreaterThanOrEqualTo(60));
        });
    }

    /// <summary>F1192 (<c>usedReads</c>, <c>exportUnusedReads</c>): the "using u/n reads" line and the ids of UnusedReads.fa equal the real velvetg's on all 72 assemblies.</summary>
    [Test]
    public void ReadUsage_EqualsRealVelvetg()
    {
        foreach (var r in Rows())
        {
            var (_, report) = Run(r);
            string name = r.GetProperty("name").GetString()!;
            Assert.Multiple(() =>
            {
                Assert.That(report.ReadCount, Is.EqualTo(r.GetProperty("total").GetInt32()), name + " total");
                Assert.That(report.UsedReadCount, Is.EqualTo(r.GetProperty("used").GetInt32()), name + " used");
                Assert.That(report.UnusedReadIds, Is.EqualTo(r.GetProperty("unused").EnumerateArray().Select(x => x.GetInt32()).ToList()), name + " unused ids");
            });
        }
    }

    /// <summary>F1192 (<c>-exportFiltered yes</c>): the sequences of lowCoverageContigs.fa (cov cut-off passes, then -long_cov_cutoff) and highCoverageContigs.fa (-max_coverage) equal the real files, node orientation and order of removal included.</summary>
    [Test]
    public void FilteredContigs_EqualTheRealFiles()
    {
        int low = 0, high = 0;
        foreach (var r in Rows())
        {
            var (_, report) = Run(r);
            string name = r.GetProperty("name").GetString()!;
            Assert.That(report.LowCoverageContigs, Is.EqualTo(Strings(r.GetProperty("low"))), name + " low");
            Assert.That(report.HighCoverageContigs, Is.EqualTo(Strings(r.GetProperty("high"))), name + " high");
            low += report.LowCoverageContigs.Count;
            high += report.HighCoverageContigs.Count;
        }

        Assert.Multiple(() =>
        {
            Assert.That(low, Is.GreaterThan(10));
            Assert.That(high, Is.GreaterThan(5));
        });
    }

    /// <summary>The report is a by-product: the contigs equal the real velvetg's with and without it.</summary>
    [Test]
    public void Report_DoesNotChangeTheContigs()
    {
        foreach (var r in Rows().Take(30))
        {
            var expected = Strings(r.GetProperty("contigs"));
            var (with, _) = Run(r);
            var (without, _) = Run(r, withReport: false);
            Assert.That(with, Is.EqualTo(without), r.GetProperty("name").GetString());
            Assert.That(with.Select(c => Canon(c.ToUpperInvariant())).OrderBy(c => c, StringComparer.Ordinal).ToList(), Is.EqualTo(expected), r.GetProperty("name").GetString());
        }
    }

    [Test]
    public void Report_NullIsTheDefault_AndEmptyInputGivesAnEmptyReport()
    {
        var report = new VelvetRunReport();
        SequenceAssembler.ResolveRepeatsWithLibraries([], [], 15, null, report: report);
        Assert.Multiple(() =>
        {
            Assert.That(report.ReadCount, Is.EqualTo(0));
            Assert.That(report.UsedReadCount, Is.EqualTo(0));
            Assert.That(report.UnusedReadIds, Is.Empty);
            Assert.That(report.LowCoverageContigs, Is.Empty);
            Assert.That(report.HighCoverageContigs, Is.Empty);
        });
    }

    // ---- fuzz ----

    [TestCase(1)]
    [TestCase(2)]
    [TestCase(3)]
    public void Fuzz_ReadUsage_IsConsistent(int seed)
    {
        var rng = new Random(seed);
        for (int round = 0; round < 15; round++)
        {
            string genome = new(Enumerable.Range(0, rng.Next(150, 350)).Select(_ => "ACGT"[rng.Next(4)]).ToArray());
            var reads = new List<string>();
            for (int i = rng.Next(20, 60); i > 0; i--)
            {
                int start = rng.Next(0, genome.Length - 40);
                string read = genome.Substring(start, 40);
                if (rng.Next(6) == 0)
                    read = read[..20] + "ACGT"[rng.Next(4)] + read[21..];
                reads.Add(rng.Next(2) == 0 ? read : Rc(read));
            }

            var report = new VelvetRunReport();
            SequenceAssembler.ResolveRepeatsWithLibraries(reads, [], 15, null, cleanGraph: true, coverageCutoff: rng.Next(0, 4), maxCoverage: rng.Next(2) == 0 ? null : rng.Next(3, 12), report: report);
            Assert.Multiple(() =>
            {
                Assert.That(report.ReadCount, Is.EqualTo(reads.Count));
                Assert.That(report.UsedReadCount + report.UnusedReadIds.Count, Is.EqualTo(reads.Count));
                Assert.That(report.UnusedReadIds, Is.Ordered.And.Unique);
                Assert.That(report.UnusedReadIds.All(id => id >= 1 && id <= reads.Count), Is.True);
                Assert.That(report.LowCoverageContigs.Concat(report.HighCoverageContigs).All(c => c.All(ch => ch is 'A' or 'C' or 'G' or 'T' or 'N')), Is.True);
            });
        }
    }
}
