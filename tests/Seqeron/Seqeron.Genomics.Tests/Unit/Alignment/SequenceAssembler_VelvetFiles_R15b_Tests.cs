// B10 R15b (F1252): the output files of velvetg - stats.txt (displayGeneralStatistics), LastGraph / Graph2 (exportGraph), velvet_asm.afg (-amos_file yes, exportAMOSContigs) and
// contig-alignments.psa (-alignments yes, exportLongNodeMappings) - against the REAL velveth / velvetg 1.2.10 (apt package velvet 1.2.10+dfsg1-8), byte for byte.
// Oracle: tools/review/oracles/B10/velvet_files_real_oracle.py (frozen rows velvet_files_real_oracle.jsonl: errors, repeats, paired, two libraries, references, references + long reads, long reads, low coverage).

using System.Text.Json;

namespace Seqeron.Genomics.Tests.Unit.Alignment;

[TestFixture]
public class SequenceAssembler_VelvetFiles_R15b_Tests
{
    private static List<JsonElement> Rows() => OracleData.ReadRows("velvet_files_real_oracle.jsonl");

    private static List<string> Strings(JsonElement e) => e.EnumerateArray().Select(x => x.GetString()!).ToList();

    private static VelvetRunReport Run(JsonElement r, VelvetCleanup cleanup = VelvetCleanup.None)
    {
        var reads = Strings(r.GetProperty("reads"));
        int n1 = 2 * r.GetProperty("pairs1").GetInt32(), n2 = 2 * r.GetProperty("pairs2").GetInt32();
        var libs = new List<PebbleLibrary>();
        if (n1 > 0)
            libs.Add(new PebbleLibrary(Enumerable.Range(0, n1 / 2).Select(i => (2 * i, 2 * i + 1)).ToList(), r.GetProperty("ins1").GetInt32(), r.GetProperty("sd1").GetInt32()));
        if (n2 > 0)
            libs.Add(new PebbleLibrary(Enumerable.Range(0, n2 / 2).Select(i => (n1 + 2 * i, n1 + 2 * i + 1)).ToList(), r.GetProperty("ins2").GetInt32(), r.GetProperty("sd2").GetInt32()));
        var refs = Strings(r.GetProperty("refs"));
        var longs = Strings(r.GetProperty("longs"));
        string cut = r.GetProperty("cut").GetString()!;
        var report = new VelvetRunReport { ExportFiles = true, Cleanup = cleanup, ReferenceHeaders = refs.Count > 0 ? Strings(r.GetProperty("refheaders")) : null };
        SequenceAssembler.ResolveRepeatsWithLibraries(reads, libs, r.GetProperty("k").GetInt32(), null, minContigLength: r.GetProperty("minlen").GetInt32(),
            coverageCutoff: cut == "auto" ? null : double.Parse(cut), autoCoverageCutoff: cut == "auto", references: refs.Count > 0 ? refs : null, longReads: longs.Count > 0 ? longs : null,
            report: report, emulatePackagedVelvetgUnguardedRead: true);
        return report;
    }

    /// <summary>velvetg -clean yes removes Roadmaps and LastGraph, -very_clean yes also Sequences, Graph2 and Graph (run2.c); stats.txt and the other outputs are kept unchanged.</summary>
    [Test]
    public void Cleanup_DropsOnlyTheFilesVelvetgRemoves()
    {
        var row = Rows()[0];
        var all = Run(row);
        var clean = Run(row, VelvetCleanup.Clean);
        var veryClean = Run(row, VelvetCleanup.VeryClean);
        Assert.Multiple(() =>
        {
            Assert.That(all.LastGraphText, Is.Not.Null);
            Assert.That(clean.LastGraphText, Is.Null);
            Assert.That(clean.Graph2Text, Is.EqualTo(all.Graph2Text));
            Assert.That(clean.StatsText, Is.EqualTo(all.StatsText));
            Assert.That(veryClean.LastGraphText, Is.Null);
            Assert.That(veryClean.Graph2Text, Is.Null);
            Assert.That(veryClean.StatsText, Is.EqualTo(all.StatsText));
            Assert.That(veryClean.AmosText, Is.EqualTo(all.AmosText));
        });
    }

    /// <summary>F3806 against real velvetg 1.2.10 (tools/review/oracles/B10/velvet_clean_real_oracle.py, the same 36 assemblies, plus -exportFiltered and -unused_reads): the files
    /// each switch leaves, and every left file except Log byte-identical to the run without a switch.</summary>
    [Test]
    public void Cleanup_EqualsRealVelvetgFileListing()
    {
        var expected = OracleData.ReadRows("velvet_clean_real_oracle.jsonl").ToDictionary(r => r.GetProperty("name").GetString()!);
        Assert.That(expected, Has.Count.EqualTo(36));
        Assert.Multiple(() =>
        {
            foreach (var row in Rows())
            {
                string name = row.GetProperty("name").GetString()!;
                var real = expected[name];
                var plain = Run(row);
                foreach (var (mode, key) in new[] { (VelvetCleanup.Clean, "clean"), (VelvetCleanup.VeryClean, "very_clean") })
                {
                    Assert.That(Strings(real.GetProperty("differ").GetProperty(key)), Is.EqualTo(new[] { "Log" }), name);
                    var files = Strings(real.GetProperty("files").GetProperty(key));
                    var report = Run(row, mode);
                    foreach (var (file, text, plainText) in new[]
                    {
                        ("stats.txt", report.StatsText, plain.StatsText), ("LastGraph", report.LastGraphText, plain.LastGraphText), ("Graph2", report.Graph2Text, plain.Graph2Text),
                        ("velvet_asm.afg", report.AmosText, plain.AmosText), ("contig-alignments.psa", report.AlignmentsText, plain.AlignmentsText),
                    })
                        Assert.That(text, Is.EqualTo(files.Contains(file) ? plainText : null), $"{name} -{key} {file}");
                    Assert.That(report.LowCoverageContigs, Is.EqualTo(plain.LowCoverageContigs), $"{name} -{key} lowCoverageContigs.fa");
                    Assert.That(report.UnusedReadIds, Is.EqualTo(plain.UnusedReadIds), $"{name} -{key} UnusedReads.fa");
                }
            }
        });
    }

    [Test]
    public void Corpus_HasTheDocumentedShape()
    {
        var rows = Rows();
        Assert.Multiple(() =>
        {
            Assert.That(rows, Has.Count.EqualTo(36));
            Assert.That(rows.Count(r => r.GetProperty("pairs2").GetInt32() > 0), Is.GreaterThanOrEqualTo(4));
            Assert.That(rows.Count(r => r.GetProperty("refs").GetArrayLength() > 0), Is.GreaterThanOrEqualTo(12));
            Assert.That(rows.Count(r => r.GetProperty("longs").GetArrayLength() > 0), Is.GreaterThanOrEqualTo(8));
        });
    }

    /// <summary>F1252: stats.txt - ids, lengths, arc counts, long-read coverage, the per-category short coverage and original coverage (CATEGORIES = 2), marker counts and read-start counts per category.</summary>
    [Test]
    public void StatsTxt_EqualsRealVelvetg() => AssertFile("stats", r => r.StatsText);

    /// <summary>F1252: LastGraph - NODE blocks with both coverages per category, the sorted ARC lines, the SEQ blocks of references and long reads, the NR blocks of the read starts.</summary>
    [Test]
    public void LastGraph_EqualsRealVelvetg() => AssertFile("lastgraph", r => r.LastGraphText);

    /// <summary>F1252: Graph2 - the graph after correctGraph (Tour Bus, concatenation, clipTipsHard), before the cut-offs and Pebble.</summary>
    [Test]
    public void Graph2_EqualsRealVelvetg() => AssertFile("graph2", r => r.Graph2Text);

    /// <summary>F1252: velvet_asm.afg - LIB / FRG / RED blocks and the CTG blocks (gap splitting, SCF, TLE of markers and of the read starts of the node and its twin).</summary>
    [Test]
    public void AmosFile_EqualsRealVelvetg() => AssertFile("amos", r => r.AmosText);

    /// <summary>F1252: contig-alignments.psa - the reference mappings of every node, with the coordinate table of the reference headers (plain, name:start-finish, reverse strand).</summary>
    [Test]
    public void ContigAlignments_EqualRealVelvetg()
    {
        int rows = 0;
        foreach (var r in Rows().Where(x => x.GetProperty("refs").GetArrayLength() > 0))
        {
            Assert.That(Run(r).AlignmentsText, Is.EqualTo(r.GetProperty("alignments").GetString()), r.GetProperty("name").GetString());
            rows++;
        }

        Assert.That(rows, Is.GreaterThanOrEqualTo(12));
    }

    private static void AssertFile(string property, Func<VelvetRunReport, string?> text)
    {
        foreach (var r in Rows())
        {
            string? expected = r.GetProperty(property).GetString();
            string name = r.GetProperty("name").GetString()!;
            var actual = text(Run(r));
            Assert.That(actual, Is.EqualTo(expected), $"{name} {property}");
        }
    }
}
