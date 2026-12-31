// ASSEMBLY-DBG-001 F4800- - the output files of spades.py from the main pipeline (AssemblyResult.SpadesFiles): contigs.fasta and scaffolds.fasta (both corrected by the mismatch corrector under
// --careful / --mismatch-correction), before_rr.fasta, assembly_graph.fastg, assembly_graph_with_scaffolds.gfa, contigs.paths, scaffolds.paths (--rna: transcripts.*).
// Sources (ablab/spades v3.15.5, read as text): projects/spades/{pipeline,contig_output_stage}.cpp, io/graph/{gfa_writer,fastg_writer}.cpp, paths/bidirectional_path_io/*.{cpp,hpp},
//   assembly_graph/graph_support/contig_output.hpp, spades_pipeline/stages/{spades_stage,correction_stage}.py.
// Oracle: the apt spades 3.15.5 (-t 1): tools/review/oracles/B10/spades_r40_output_files_real.py -> TestData/Assembly/spades_f4800_output_files_real.jsonl.gz. Files are compared byte for byte.

using System.Text.Json;
using Seqeron.Genomics.Alignment;
using static Seqeron.Genomics.Alignment.SequenceAssembler;

namespace Seqeron.Genomics.Tests.Unit.Alignment;

[TestFixture]
public class SequenceAssembler_SpadesOutputFiles_F4800_Tests
{
    private static readonly JsonElement[] Rows = OracleData.ReadRows("spades_f4800_output_files_real.jsonl").ToArray();

    private static IEnumerable<TestCaseData> Cases() => Rows.Select(r => r.GetProperty("name").GetString()!).Select(n => new TestCaseData(n).SetName($"Real_{n}"));

    private static List<string> Strings(JsonElement row, string name) => row.GetProperty(name).EnumerateArray().Select(x => x.GetString()!).ToList();

    private static AssemblyResult Run(JsonElement row, bool outputFiles)
    {
        var r1 = Strings(row, "r1");
        var r2 = Strings(row, "r2");
        var s = Strings(row, "s");
        var reads = r1.Concat(r2).Concat(s).ToList();
        SpadesPairedLibrary? library = r1.Count == 0 ? null : new SpadesPairedLibrary(280, 20)
        {
            Pairs = Enumerable.Range(0, r1.Count).Select(i => (i, r1.Count + i)).ToList(),
            SingleReadIndices = Enumerable.Range(2 * r1.Count, s.Count).ToList(),
        };
        var mode = row.GetProperty("mode").GetString() switch
        {
            "sc" => SpadesAssemblyMode.SingleCell,
            "plasmid" => SpadesAssemblyMode.Plasmid,
            "rna" => SpadesAssemblyMode.Rna,
            "isolate" => SpadesAssemblyMode.Isolate,
            "meta" => SpadesAssemblyMode.Meta,
            "metaplasmid" => SpadesAssemblyMode.MetaPlasmid,
            "metaviral" => SpadesAssemblyMode.MetaViral,
            "rnaviral" => SpadesAssemblyMode.RnaViral,
            _ => SpadesAssemblyMode.Default,
        };
        var k = row.GetProperty("k").ValueKind == JsonValueKind.Null ? null : row.GetProperty("k").EnumerateArray().Select(x => x.GetInt32()).ToArray();
        SpadesContigLibrary[]? contigLibraries = row.GetProperty("lib_kind").ValueKind == JsonValueKind.Null ? null : new[]
        {
            new SpadesContigLibrary(Strings(row, "lib"), row.GetProperty("lib_kind").GetString() == "pacbio" ? SpadesContigLibraryType.PacBio : SpadesContigLibraryType.Trusted),
        };
        if (row.GetProperty("hammer").GetBoolean())        // spades.py with BayesHammer (--phred-offset 33); the corrector still gets the raw reads
        {
            string?[] Q(List<string> x) => x.Select(q => (string?)new string('I', q.Length)).ToArray();
            var hammer = new BayesHammerOptions { QualityOffset = 33 };
            bool careful = row.GetProperty("careful").GetBoolean(), norr = row.GetProperty("disable_rr").GetBoolean();
            return r1.Count == 0
                ? AssembleDeBruijnSpadesCorrected(s, Q(s), k, hammer, careful: careful, disableRepeatResolution: norr, outputFiles: outputFiles)
                : AssembleDeBruijnSpadesCorrectedPaired(r1, Q(r1), r2, Q(r2), k, new SpadesPairedLibrary(280, 20), s, Q(s), hammer, careful: careful, disableRepeatResolution: norr, outputFiles: outputFiles);
        }

        return AssembleDeBruijnSpades(reads, k, careful: row.GetProperty("careful").GetBoolean(), pairedLibrary: library, mode: mode,
            disableRepeatResolution: row.GetProperty("disable_rr").GetBoolean(), mismatchCorrection: row.GetProperty("mismatch_correction").GetBoolean() ? true : null,
            contigLibraries: contigLibraries, outputFiles: outputFiles);
    }

    [TestCaseSource(nameof(Cases))]
    public void OutputFiles_EqualRealSpadesByteForByte_AndTheResultIsUnchanged(string name)
    {
        var row = Rows.Single(r => r.GetProperty("name").GetString() == name);
        var expected = row.GetProperty("files").EnumerateObject().ToDictionary(p => p.Name, p => p.Value.GetString()!);
        var with = Run(row, outputFiles: true);
        var without = Run(row, outputFiles: false);

        Assert.Multiple(() =>
        {
            Assert.That(with.SpadesFiles!.Files.Keys, Is.EquivalentTo(expected.Keys), "files written");
            foreach (var (file, content) in expected)
                Assert.That(with.SpadesFiles.Files.GetValueOrDefault(file), Is.EqualTo(content), file);
            Assert.That(without.SpadesFiles, Is.Null);
            Assert.That(with.Contigs, Is.EqualTo(without.Contigs), "Contigs do not depend on outputFiles");
            Assert.That((with.N50, with.AssembledReads, with.TotalLength, with.LongestContig), Is.EqualTo((without.N50, without.AssembledReads, without.TotalLength, without.LongestContig)));
        });
    }

    [Test]
    public void Corpus_CoversCorrectedScaffoldsGapsAndEveryFile()
    {
        var corrected = Rows.Count(r => Strings(r, "corrected").Contains("scaffolds"));
        var gapped = Rows.Count(r => r.GetProperty("files").TryGetProperty("scaffolds.fasta", out var f)
            && f.GetString()!.Split('\n').Any(l => !l.StartsWith('>') && l.Contains('N')));
        Assert.Multiple(() =>
        {
            Assert.That(Rows, Has.Length.EqualTo(57));
            Assert.That(corrected, Is.GreaterThanOrEqualTo(8), "rows whose scaffolds.fasta the corrector changed");
            Assert.That(gapped, Is.GreaterThanOrEqualTo(3), "rows with N gaps");
        });
    }

    [Test]
    public void IsolateThroughTheBayesHammerEntryPoints_KeepsContigLibrariesAndRefusesTheCorrector()
    {
        var row = Rows.First(r => r.GetProperty("name").GetString()!.StartsWith("default_careful_gaps_paired", StringComparison.Ordinal));
        var r1 = Strings(row, "r1");
        var r2 = Strings(row, "r2");
        var reads = r1.Concat(r2).ToList();
        var library = new SpadesPairedLibrary(280, 20) { Pairs = Enumerable.Range(0, r1.Count).Select(i => (i, r1.Count + i)).ToList() };
        // a trusted sequence no read covers: it can reach the graph only through the library
        var random = new Random(4800);
        var contigs = new[] { new SpadesContigLibrary(new[] { new string(Enumerable.Range(0, 400).Select(_ => "ACGT"[random.Next(4)]).ToArray()) }, SpadesContigLibraryType.Trusted) };
        var expected = AssembleDeBruijnSpades(reads, null, pairedLibrary: library, mode: SpadesAssemblyMode.Isolate, contigLibraries: contigs);
        var hammer = new SpadesHammerLibrary(new BayesHammerLibrary(r1, null, r2, null), new SpadesPairedLibrary(280, 20));

        var paired = AssembleDeBruijnSpadesCorrectedPaired(r1, null, r2, null, null, new SpadesPairedLibrary(280, 20), mode: SpadesAssemblyMode.Isolate, contigLibraries: contigs);
        var libraries = AssembleDeBruijnSpadesCorrectedLibraries(new[] { hammer }, null, mode: SpadesAssemblyMode.Isolate, contigLibraries: contigs);

        Assert.Multiple(() =>
        {
            Assert.That(expected.Contigs, Is.Not.EqualTo(AssembleDeBruijnSpades(reads, null, pairedLibrary: library, mode: SpadesAssemblyMode.Isolate).Contigs), "the library changes the assembly");
            Assert.That(paired.Contigs, Is.EqualTo(expected.Contigs));
            Assert.That(libraries.Contigs, Is.EqualTo(expected.Contigs));
            Assert.That(() => AssembleDeBruijnSpadesCorrectedPaired(r1, null, r2, null, null, new SpadesPairedLibrary(280, 20), mode: SpadesAssemblyMode.Isolate, mismatchCorrection: true), NUnit.Framework.Throws.ArgumentException);
            Assert.That(() => AssembleDeBruijnSpadesCorrectedLibraries(new[] { hammer }, null, mode: SpadesAssemblyMode.Isolate, mismatchCorrection: true), NUnit.Framework.Throws.ArgumentException);
        });
    }

    [Test]
    public void NoReadsOrNoKStage_WritesNoFiles()
    {
        Assert.Multiple(() =>
        {
            Assert.That(AssembleDeBruijnSpades(Array.Empty<string>(), null, outputFiles: true).SpadesFiles, Is.Null);
            Assert.That(AssembleDeBruijnSpades(new[] { "ACGTACGTACGTACG" }, new[] { 21 }, outputFiles: true).SpadesFiles, Is.Null);
        });
    }
}
