using System.Text.Json;
using NUnit.Framework;
using Seqeron.Genomics.Chromosome;
using Seqeron.Genomics.Tests.Helpers;
using static Seqeron.Genomics.Chromosome.GenomeAssemblyAnalyzer;

namespace Seqeron.Genomics.Tests.Unit.Chromosome;

/// <summary>
/// ASSEMBLY comparison, metaQUAST with supplied references (<c>metaquast.py -R</c>, R33a). Expected values: the combined-reference
/// mode of the Python port <c>tools/review/oracles/B10/quast_misassembly_oracle.py</c> (<c>genmeta 7 160</c>,
/// <c>TestData/Assembly/quast_meta_oracle.jsonl.gz</c>; transcribed from ablab/quast <c>metaquast.py</c>, <c>metautils.py</c>,
/// <c>analyze_contigs.py</c>, <c>analyze_misassemblies.py</c>, <c>best_set_selection.py</c>, <c>save_results.py</c>) and hand cases.
/// </summary>
[TestFixture]
public class GenomeAssemblyAnalyzer_MetaQuast_Tests
{
    private static MetaQuastReference Ref(string name, params (string, string)[] sequences) => new(name, sequences);

    private static ReferenceAlignment A(string reference, string contig, int s1, int e1, int s2, int e2, double idy = 100) =>
        new(reference, contig, s1, e1, s2, e2, idy);

    private static void AssertReport(ReferenceMisassemblyReport r, JsonElement e, string ctx)
    {
        int I(string key) => e.GetProperty(key).GetInt32();
        long L(string key) => e.GetProperty(key).GetInt64();
        Assert.Multiple(() =>
        {
            Assert.That((r.Relocations, r.Inversions, r.Translocations, r.InterspeciesTranslocations), Is.EqualTo((I("reloc"), I("inv"), I("trans"), I("istrans"))), ctx + " misassemblies");
            Assert.That((r.ScaffoldRelocations, r.ScaffoldInversions, r.ScaffoldTranslocations, r.ScaffoldInterspeciesTranslocations),
                Is.EqualTo((I("scf_reloc"), I("scf_inv"), I("scf_trans"), I("scf_istrans"))), ctx + " scaffold misassemblies");
            Assert.That((r.PotentiallyMisassembledContigs, r.PossibleMisassemblies), Is.EqualTo((I("potential"), I("possible"))), ctx + " possible");
            Assert.That((r.LocalMisassemblies, r.ScaffoldGapsExtensive, r.ScaffoldGapsLocal, r.FragmentedMisassemblies),
                Is.EqualTo((I("local"), I("scf_ext"), I("scf_loc"), I("fragmented"))), ctx + " local/scaffold/fragmented");
            Assert.That((r.MisassembledContigs, r.MisassembledContigsLength, r.MisassemblyInternalOverlap), Is.EqualTo((I("mis_contigs"), L("mis_bases"), L("mio"))), ctx + " contigs");
            Assert.That((r.UnalignedContigs, r.PartiallyUnalignedContigs, r.UnalignedBases), Is.EqualTo((I("unaligned"), I("part"), L("full_bases") + L("part_bases"))), ctx + " unaligned");
            Assert.That((r.AmbiguousContigs, r.AmbiguousExtraBases), Is.EqualTo((I("amb"), L("amb_extra"))), ctx + " ambiguous");
            Assert.That((r.AlignedAssemblyBases, r.AlignedReferenceBases, r.GenomeSize), Is.EqualTo((L("aligned_assembly_bases"), L("aligned_ref_bases"), L("genome_size"))), ctx + " bases");
            Assert.That(r.AlignedBlockLengths, Is.EqualTo(e.GetProperty("aligned_lengths").EnumerateArray().Select(x => x.GetInt32()).ToArray()), ctx + " blocks");
            Assert.That((r.NA50, r.LA50, r.NGA50, r.LGA50), Is.EqualTo((I("na50"), I("la50"), I("nga50"), I("lga50"))), ctx + " NA/NGA");
            Assert.That(r.GenomeFraction, Is.EqualTo(e.GetProperty("genome_fraction").GetDouble()).Within(1e-9), ctx + " GF");
            Assert.That(r.DuplicationRatio, Is.EqualTo(e.GetProperty("duplication_ratio").GetDouble()).Within(1e-9), ctx + " dup");
        });
    }

    [Test]
    public void AnalyzeReferencesAlignments_MatchesMetaQuastPort()
    {
        int n = 0;
        using var reader = new StreamReader(OracleData.Open("quast_meta_oracle.jsonl"));
        while (reader.ReadLine() is { } line)
        {
            using var doc = JsonDocument.Parse(line);
            var c = doc.RootElement;
            n++;
            var references = c.GetProperty("refs").EnumerateObject().Select(r => new MetaQuastReference(r.Name,
                r.Value.EnumerateObject().Select(s => (s.Name, new string('A', s.Value.GetInt32()))).ToList())).ToList();
            var assembly = c.GetProperty("contigs").EnumerateArray().Select(e =>
            {
                var chars = new char[e[1].GetInt32()];
                Array.Fill(chars, 'A');
                foreach (var run in e[2].EnumerateArray())
                    for (int i = 0; i < run[1].GetInt32(); i++) chars[run[0].GetInt32() + i] = 'N';
                return (e[0].GetString()!, new string(chars));
            }).ToList();
            var alignments = c.GetProperty("aligns").EnumerateArray().Select(a => A(
                a.GetProperty("ref").GetString()!, a.GetProperty("contig").GetString()!, a.GetProperty("s1").GetInt32(),
                a.GetProperty("e1").GetInt32(), a.GetProperty("s2").GetInt32(), a.GetProperty("e2").GetInt32(), a.GetProperty("idy").GetDouble())).ToList();
            var op = c.GetProperty("opts");
            var options = QuastOptions.Meta with
            {
                CircularReference = op.GetProperty("cyclic").GetBoolean(),
                StrictNA = op.GetProperty("strict_na").GetBoolean(),
                FragmentedReference = op.GetProperty("fragmented").GetBoolean(),
                ExtensiveMisassemblySize = op.GetProperty("ext").GetInt32(),
                LocalMisassemblySize = op.GetProperty("local").GetInt32(),
                ScaffoldGapMaxSize = op.GetProperty("scaffold").GetInt32(),
                MinAlignment = op.GetProperty("min_alignment").GetInt32(),
                UnalignedPartSize = op.GetProperty("unaligned_part").GetInt32(),
            };
            var expected = c.GetProperty("expected");
            var result = AnalyzeReferencesAlignments(references, assembly, alignments, options, c.GetProperty("unique").GetBoolean());
            string ctx = $"case {n}";

            string[] names = expected.GetProperty("references").EnumerateArray().Select(x => x.GetString()!).ToArray();
            Assert.That(result.References, Is.EqualTo(names), ctx);
            AssertReport(result.Combined, expected.GetProperty("combined"), ctx + " combined");
            Assert.That(result.Combined.MisassemblyEvents!.Select(e => $"{e.Contig} {e.Type} {e.Start} {e.End}"),
                Is.EqualTo(expected.GetProperty("combined").GetProperty("events").EnumerateArray().Select(e => $"{e[0].GetString()} {e[1].GetString()} {e[2].GetInt32()} {e[3].GetInt32()}")), ctx + " events");
            int k = 0;
            foreach (var p in expected.GetProperty("per_reference").EnumerateArray())
            {
                var mine = result.PerReference[k++];
                Assert.That(mine.Name, Is.EqualTo(p.GetProperty("name").GetString()), ctx);
                Assert.That(mine.ContigIds, Is.EqualTo(p.GetProperty("contigs").EnumerateArray().Select(x => x.GetString()).ToArray()), ctx + " partition " + mine.Name);
                if (p.GetProperty("report").ValueKind == JsonValueKind.Null) Assert.That(mine.Report, Is.Null, ctx);
                else AssertReport(mine.Report!, p.GetProperty("report"), ctx + " " + mine.Name);
                var e = p.GetProperty("combined");
                int I(string key) => e.GetProperty(key).GetInt32();
                var counts = mine.CombinedCounts;
                Assert.That((counts.Relocations, counts.Translocations, counts.Inversions, counts.InterspeciesTranslocations, counts.LocalMisassemblies),
                    Is.EqualTo((I("reloc"), I("trans"), I("inv"), I("istrans"), I("local"))), ctx + " per-reference " + mine.Name);
                Assert.That((counts.PossibleMisassemblies, counts.PotentiallyMisassembledContigs, counts.ScaffoldGapsExtensive, counts.ScaffoldGapsLocal, counts.FragmentedMisassemblies),
                    Is.EqualTo((I("possible"), I("potential"), I("scf_ext"), I("scf_loc"), I("fragmented"))), ctx + " per-reference possible " + mine.Name);
            }

            Assert.That(result.InterspeciesTranslocationsByPair.Select(r => string.Join(",", r)),
                Is.EqualTo(expected.GetProperty("matrix").EnumerateArray().Select(r => string.Join(",", r.EnumerateArray().Select(x => x.GetInt32())))), ctx + " matrix");
            Assert.That(result.IntergenomicMisassembliesByReference, Is.EqualTo(expected.GetProperty("intergenomic").EnumerateArray().Select(x => x.GetInt32()).ToArray()), ctx);
            Assert.That(result.NotAlignedContigIds, Is.EqualTo(expected.GetProperty("not_aligned").EnumerateArray().Select(x => x.GetString()).ToArray()), ctx + " not aligned");
        }

        Assert.That(n, Is.EqualTo(160));
    }

    [Test]
    public void TwoGenomesInOneContig_IsAnInterspeciesTranslocation_OneGenomeTwoSequences_IsNot()
    {
        string a = new('A', 3000);
        var alignments = new[] { A("x_s1", "c", 1, 1000, 1, 1000), A("y_s1", "c", 1, 1000, 1001, 2000) };
        var two = AnalyzeReferencesAlignments([Ref("x", ("s1", a)), Ref("y", ("s1", a))], [("c", new string('A', 2000))], alignments);
        Assert.Multiple(() =>
        {
            Assert.That((two.Combined.InterspeciesTranslocations, two.Combined.Translocations, two.Combined.ExtensiveMisassemblies), Is.EqualTo((1, 0, 1)));
            Assert.That(two.InterspeciesTranslocationsByPair[0], Is.EqualTo(new[] { 0, 1 }));
            Assert.That(two.IntergenomicMisassembliesByReference, Is.EqualTo(new[] { 1, 1 }));
            // an interspecies translocation counts for both references
            Assert.That(two.PerReference.Select(p => p.CombinedCounts.ExtensiveMisassemblies), Is.EqualTo(new[] { 1, 1 }));
            Assert.That(two.Combined.MisassembliesGff, Does.Contain("type=interspecies translocation"));
            // against one reference alone the other half is unaligned, not misassembled
            Assert.That(two.PerReference.Select(p => (p.Report!.ExtensiveMisassemblies, p.Report.PartiallyUnalignedContigs)), Is.EqualTo(new[] { (0, 1), (0, 1) }));
        });

        var one = AnalyzeReferencesAlignments([Ref("x", ("s1", a), ("s2", a))], [("c", new string('A', 2000))],
            [A("x_s1", "c", 1, 1000, 1, 1000), A("x_s2", "c", 1, 1000, 1001, 2000)]);
        Assert.That((one.Combined.InterspeciesTranslocations, one.Combined.Translocations), Is.EqualTo((0, 1)));
    }

    [Test]
    public void PartiallyUnalignedContig_IsAPossibleMisassembly_OfTheReferenceItAligns()
    {
        var r = AnalyzeReferencesAlignments([Ref("x", ("s", new string('A', 5000))), Ref("y", ("s", new string('A', 5000)))],
            [("c", new string('A', 2000)), ("short", new string('A', 400)), ("other", new string('A', 900))], [A("x_s", "c", 1, 1200, 1, 1200)]);
        Assert.Multiple(() =>
        {
            Assert.That((r.Combined.PotentiallyMisassembledContigs, r.Combined.PossibleMisassemblies), Is.EqualTo((1, 1)));
            Assert.That(r.PerReference[0].CombinedCounts.PossibleMisassemblies, Is.EqualTo(1));
            Assert.That(r.PerReference[0].ContigIds, Is.EqualTo(new[] { "c" }));
            Assert.That(r.PerReference[1].Report, Is.Null, "QUAST skips a reference without aligned contigs");
            Assert.That(r.IntergenomicMisassembliesByReference, Is.EqualTo(new[] { 1, 0 }));
            Assert.That(r.NotAlignedContigIds, Is.EqualTo(new[] { "short", "other" }));
            Assert.That(r.Combined.UnalignedContigs, Is.EqualTo(1), "'short' is below the metaQUAST min contig of 500");
        });
    }

    [Test]
    public void AnalyzeAssemblyAgainstReferences_Nucmer_FindsTheChimera_AndUsesAllAmbiguousAlignments()
    {
        var rng = new Random(33);
        string Seq(int n) => new(Enumerable.Range(0, n).Select(_ => "ACGT"[rng.Next(4)]).ToArray());
        string g1 = Seq(6000), g2 = Seq(6000), shared = Seq(1500);
        var references = new[] { Ref("g1", ("chr", g1 + shared)), Ref("g2", ("chr", shared + g2)) };
        var assembly = new[] { ("chimera", g1[1000..3000] + g2[2000..4000]), ("repeat", shared), ("novel", Seq(800)) };

        var r = AnalyzeAssemblyAgainstReferences(references, assembly);
        var unique = AnalyzeAssemblyAgainstReferences(references, assembly, uniqueMapping: true);

        Assert.Multiple(() =>
        {
            Assert.That(r.SequenceNames.Select(s => s.CombinedName), Is.EqualTo(new[] { "g1_chr", "g2_chr" }));
            Assert.That(r.Combined.InterspeciesTranslocations, Is.EqualTo(1));
            Assert.That((r.Combined.AmbiguousContigs, r.Combined.AmbiguousExtraBases), Is.EqualTo((1, 1500L)));
            Assert.That(r.PerReference[0].ContigIds, Is.EqualTo(new[] { "chimera", "repeat" }));
            Assert.That(r.PerReference[1].ContigIds, Is.EqualTo(new[] { "chimera", "repeat" }));
            Assert.That(r.NotAlignedContigIds, Is.EqualTo(new[] { "novel" }));
            Assert.That(unique.Combined.AmbiguousExtraBases, Is.Zero);
            Assert.That(unique.PerReference.Count(p => p.ContigIds.Contains("repeat")), Is.EqualTo(1), "--unique-mapping keeps one copy");
        });
    }

    [Test]
    public void References_AreValidated()
    {
        var assembly = new[] { ("c", new string('A', 600)) };
        Assert.Multiple(() =>
        {
            Assert.Throws<ArgumentException>(() => AnalyzeAssemblyAgainstReferences([], assembly));
            Assert.Throws<ArgumentException>(() => AnalyzeAssemblyAgainstReferences([Ref("x")], assembly));
            Assert.Throws<ArgumentException>(() => AnalyzeAssemblyAgainstReferences([Ref(" ", ("s", "ACGT"))], assembly));
            Assert.Throws<ArgumentException>(() => AnalyzeAssemblyAgainstReferences([Ref("x", ("s", "ACGT")), Ref("x", ("t", "ACGT"))], assembly));
            Assert.Throws<ArgumentNullException>(() => AnalyzeAssemblyAgainstReferences(null!, assembly));
        });
    }

    [Test]
    public void SequenceNames_AreCorrectedAndMadeUnique()
    {
        var r = AnalyzeReferencesAlignments([Ref("my ref", ("chr|1", new string('A', 600)), ("chr 1", new string('A', 600)))],
            [("c", new string('A', 600))], []);
        Assert.That(r.SequenceNames.Select(s => s.CombinedName), Is.EqualTo(new[] { "my_ref_chr_1", "my_ref_chr_1_1" }));
    }
}
