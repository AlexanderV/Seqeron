using System.Reflection;
using System.Text.Json;
using NUnit.Framework;
using static Seqeron.Genomics.Chromosome.GenomeAssemblyAnalyzer;

namespace Seqeron.Genomics.Tests.Unit.Chromosome;

/// <summary>
/// ASSEMBLY-COMPARE-001 / ASSEMBLY-COMPLETE-001 (R2-WP5, A19-18): QUAST <c>--ambiguity-usage none/one/all</c> and the
/// &gt; 100-alignment speed-up of <c>best_set_selection.py</c> (PSA solid alignments, ambiguity check skipped).
/// Expected values: hand-derived cases (QUAST analyze_contigs.py semantics) and 108 oracle cases of
/// tools/review/oracles/B10/quast_misassembly_oracle.py <c>genamb 21 108</c> (independent Python port of ablab/quast master
/// analyze_contigs.py, best_set_selection.py, save_results.py).
/// </summary>
[TestFixture]
public class GenomeAssemblyAnalyzer_QuastAmbiguity_Tests
{
    private static ReferenceAlignment A(string r, string c, int s1, int e1, int s2, int e2, double idy = 100.0)
        => new(r, c, s1, e1, s2, e2, idy);

    private static ReferenceMisassemblyReport Run(QuastAmbiguityUsage usage, params ReferenceAlignment[] aligns)
        => AnalyzeReferenceAlignments(
            new[] { ("r", new string('A', 20000)) }, new[] { ("c", new string('A', 1000)) }, aligns,
            new QuastOptions { CircularReference = false, AmbiguityUsage = usage });

    // Contig c (1000 bp) maps entirely to two reference copies (r:1-1000 and r:5001-6000), identical score.
    private static readonly ReferenceAlignment[] TwoCopies = { A("r", "c", 1, 1000, 1, 1000), A("r", "c", 5001, 6000, 1, 1000) };

    [Test]
    public void DefaultUsage_IsOne_AsQuast() => Assert.That(new QuastOptions().AmbiguityUsage, Is.EqualTo(QuastAmbiguityUsage.One));

    [Test]
    public void TopAlignments_One_UsesFirstOnly()
    {
        var r = Run(QuastAmbiguityUsage.One, TwoCopies);
        Assert.Multiple(() =>
        {
            Assert.That(r.AmbiguousContigs, Is.EqualTo(1));
            Assert.That(r.AmbiguousContigsLength, Is.EqualTo(1000));
            Assert.That(r.AmbiguousExtraBases, Is.EqualTo(0));
            Assert.That(r.AlignedAssemblyBases, Is.EqualTo(1000));
            Assert.That(r.AlignedReferenceBases, Is.EqualTo(1000));
            Assert.That(r.DuplicationRatio, Is.EqualTo(1.0).Within(1e-12));
        });
    }

    [Test]
    public void TopAlignments_None_SkipsContig_NotCountedUnaligned()
    {
        var r = Run(QuastAmbiguityUsage.None, TwoCopies);
        Assert.Multiple(() =>
        {
            Assert.That(r.AmbiguousContigs, Is.EqualTo(1));
            Assert.That(r.AmbiguousExtraBases, Is.EqualTo(0));   // analyze_contigs.py: only the best-set branch subtracts
            Assert.That(r.UnalignedContigs, Is.EqualTo(0));
            Assert.That(r.AlignedAssemblyBases, Is.EqualTo(0));
            Assert.That(r.AlignedReferenceBases, Is.EqualTo(0));
            Assert.That(r.AlignedBlockLengths, Is.Empty);
        });
    }

    [Test]
    public void TopAlignments_All_CountsEveryCopy_ExtraBasesRaiseDuplicationRatio()
    {
        var r = Run(QuastAmbiguityUsage.All, TwoCopies);
        Assert.Multiple(() =>
        {
            Assert.That(r.AmbiguousExtraBases, Is.EqualTo(1000));
            Assert.That(r.AlignedAssemblyBases, Is.EqualTo(1000));
            Assert.That(r.AlignedReferenceBases, Is.EqualTo(2000));
            Assert.That(r.AlignedBlockLengths, Is.EqualTo(new[] { 1000 }));
            Assert.That(r.GenomeFraction, Is.EqualTo(2000 * 100.0 / 20000).Within(1e-12));
            Assert.That(r.DuplicationRatio, Is.EqualTo((1000 + 1000) / 2000.0).Within(1e-12));
        });
    }

    // Contig of 1000 bp whose two halves each map to two reference places (several equally good sets of alignments).
    private static readonly ReferenceAlignment[] TwoSets =
    {
        A("r", "c", 1, 500, 1, 500), A("r", "c", 501, 1000, 501, 1000),
        A("r", "c", 8001, 8500, 1, 500), A("r", "c", 8501, 9000, 501, 1000),
    };

    [Test]
    public void BestSets_None_SkipsAndSubtractsAlignedBases()
    {
        var r = Run(QuastAmbiguityUsage.None, TwoSets);
        Assert.Multiple(() =>
        {
            Assert.That(r.AmbiguousContigs, Is.EqualTo(1));
            Assert.That(r.AmbiguousExtraBases, Is.EqualTo(-1000));   // -(ctg_len - best_set.uncovered)
            Assert.That(r.AlignedAssemblyBases, Is.EqualTo(0));
            Assert.That(r.AlignedReferenceBases, Is.EqualTo(0));
        });
    }

    [Test]
    public void BestSets_One_And_All_DifferInReferenceCoverage()
    {
        var one = Run(QuastAmbiguityUsage.One, TwoSets);
        var all = Run(QuastAmbiguityUsage.All, TwoSets);
        Assert.Multiple(() =>
        {
            Assert.That(one.AmbiguousContigs, Is.EqualTo(1));
            Assert.That(all.AmbiguousContigs, Is.EqualTo(1));
            Assert.That(one.AlignedReferenceBases, Is.EqualTo(1000));
            Assert.That(all.AlignedReferenceBases, Is.EqualTo(2000));
            Assert.That(one.AmbiguousExtraBases, Is.EqualTo(0));
            Assert.That(all.AmbiguousExtraBases, Is.EqualTo(1000));
            Assert.That(all.AlignedAssemblyBases, Is.EqualTo(one.AlignedAssemblyBases));
        });
    }

    [Test]
    public void NonAmbiguousContig_IsIndependentOfUsage()
    {
        var a = Run(QuastAmbiguityUsage.None, A("r", "c", 1, 1000, 1, 1000));
        var b = Run(QuastAmbiguityUsage.All, A("r", "c", 1, 1000, 1, 1000));
        Assert.That((a.AlignedAssemblyBases, a.AlignedReferenceBases, a.AmbiguousContigs, a.AmbiguousExtraBases, a.DuplicationRatio),
            Is.EqualTo((b.AlignedAssemblyBases, b.AlignedReferenceBases, b.AmbiguousContigs, b.AmbiguousExtraBases, b.DuplicationRatio)));
    }

    [Test]
    public void SpeedUp_AboveHundredAlignments_SkipsAmbiguityCheck_UnlessAll()
    {
        // 102 alignments: two equally good tilings of the contig plus 100 short spurious ones -> ambiguous only when searched.
        var list = new List<ReferenceAlignment> { A("r", "c", 1, 500, 1, 500), A("r", "c", 501, 1000, 501, 1000),
                                                   A("r", "c", 8001, 8500, 1, 500), A("r", "c", 8501, 9000, 501, 1000) };
        for (int i = 0; i < 98; i++) list.Add(A("r", "c", 12000 + 70 * i, 12000 + 70 * i + 69, 100 + (i % 5), 169 + (i % 5), 96.0));
        var one = Run(QuastAmbiguityUsage.One, list.ToArray());
        var all = Run(QuastAmbiguityUsage.All, list.ToArray());
        Assert.Multiple(() =>
        {
            Assert.That(one.AmbiguousContigs, Is.EqualTo(0), "check skipped (QUAST: 'Ambiguity for this contig is not checked for speed up')");
            Assert.That(all.AmbiguousContigs, Is.EqualTo(1));
        });
    }

    [Test]
    public void AmbiguityScore_BelowOne_WidensTopAlignments()
    {
        var aligns = new[] { A("r", "c", 1, 1000, 1, 1000), A("r", "c", 5001, 6000, 1, 1000, 96.0) };
        var strict = AnalyzeReferenceAlignments(new[] { ("r", new string('A', 20000)) }, new[] { ("c", new string('A', 1000)) }, aligns,
            new QuastOptions { CircularReference = false, AmbiguityUsage = QuastAmbiguityUsage.All, AmbiguityScore = 0.99 });
        var loose = AnalyzeReferenceAlignments(new[] { ("r", new string('A', 20000)) }, new[] { ("c", new string('A', 1000)) }, aligns,
            new QuastOptions { CircularReference = false, AmbiguityUsage = QuastAmbiguityUsage.All, AmbiguityScore = 0.95 });
        Assert.That((strict.AmbiguousContigs, loose.AmbiguousContigs), Is.EqualTo((0, 1)));
    }

    [Test]
    public void OracleCases_MatchQuastPort_AllUsages_AndSpeedUp()
    {
        var asm = Assembly.GetExecutingAssembly();
        using var stream = asm.GetManifestResourceStream(
            asm.GetManifestResourceNames().Single(n => n.EndsWith("quast_ambiguity_oracle.jsonl", StringComparison.Ordinal)))!;
        using var reader = new StreamReader(stream);
        int n = 0, heavy = 0;
        string? line;
        while ((line = reader.ReadLine()) is not null)
        {
            if (line.Length == 0) continue;
            using var doc = JsonDocument.Parse(line);
            var c = doc.RootElement;
            n++;
            var reference = c.GetProperty("refs").EnumerateObject().Select(p =>
            {
                var chars = new char[p.Value.GetInt32()];
                Array.Fill(chars, 'A');
                if (c.GetProperty("ref_ns").TryGetProperty(p.Name, out var ns))
                    foreach (var pos in ns.EnumerateArray()) chars[pos.GetInt32() - 1] = 'N';
                return (p.Name, new string(chars));
            }).ToList();
            var assembly = c.GetProperty("contigs").EnumerateArray().Select(e =>
            {
                var chars = new char[e[1].GetInt32()];
                Array.Fill(chars, 'A');
                foreach (var run in e[2].EnumerateArray())
                    for (int i = 0; i < run[1].GetInt32(); i++) chars[run[0].GetInt32() + i] = 'N';
                return (e[0].GetString()!, new string(chars));
            }).ToList();
            var aligns = c.GetProperty("aligns").EnumerateArray().Select(a => new ReferenceAlignment(
                a.GetProperty("ref").GetString()!, a.GetProperty("contig").GetString()!, a.GetProperty("s1").GetInt32(),
                a.GetProperty("e1").GetInt32(), a.GetProperty("s2").GetInt32(), a.GetProperty("e2").GetInt32(),
                a.GetProperty("idy").GetDouble())).ToList();
            if (aligns.GroupBy(a => a.Contig).Any(g => g.Count() > 100)) heavy++;
            var op = c.GetProperty("opts");
            var options = new QuastOptions
            {
                CircularReference = op.GetProperty("cyclic").GetBoolean(),
                StrictNA = op.GetProperty("strict_na").GetBoolean(),
                ExtensiveMisassemblySize = op.GetProperty("ext").GetInt32(),
                LocalMisassemblySize = op.GetProperty("local").GetInt32(),
                ScaffoldGapMaxSize = op.GetProperty("scaffold").GetInt32(),
                MinAlignment = op.GetProperty("min_alignment").GetInt32(),
                AmbiguityScore = op.GetProperty("ambiguity_score").GetDouble(),
                AmbiguityUsage = Enum.Parse<QuastAmbiguityUsage>(op.GetProperty("ambiguity_usage").GetString()!, true),
            };
            var e = c.GetProperty("expected");
            var r = AnalyzeReferenceAlignments(reference, assembly, aligns, options);
            string ctx = $"case {n} ({c.GetProperty("kind").GetString()}, {options.AmbiguityUsage})";
            Assert.Multiple(() =>
            {
                Assert.That(r.Relocations, Is.EqualTo(e.GetProperty("reloc").GetInt32()), ctx + " reloc");
                Assert.That(r.Inversions, Is.EqualTo(e.GetProperty("inv").GetInt32()), ctx + " inv");
                Assert.That(r.Translocations, Is.EqualTo(e.GetProperty("trans").GetInt32()), ctx + " trans");
                Assert.That(r.LocalMisassemblies, Is.EqualTo(e.GetProperty("local").GetInt32()), ctx + " local");
                Assert.That(r.ScaffoldGapsExtensive, Is.EqualTo(e.GetProperty("scf_ext").GetInt32()), ctx + " scf_ext");
                Assert.That(r.ScaffoldGapsLocal, Is.EqualTo(e.GetProperty("scf_loc").GetInt32()), ctx + " scf_loc");
                Assert.That(r.MisassembledContigs, Is.EqualTo(e.GetProperty("mis_contigs").GetInt32()), ctx + " mis_contigs");
                Assert.That(r.MisassembledContigsLength, Is.EqualTo(e.GetProperty("mis_bases").GetInt64()), ctx + " mis_bases");
                Assert.That(r.MisassemblyInternalOverlap, Is.EqualTo(e.GetProperty("mio").GetInt64()), ctx + " mio");
                Assert.That(r.UnalignedContigs, Is.EqualTo(e.GetProperty("unaligned").GetInt32()), ctx + " unaligned");
                Assert.That(r.PartiallyUnalignedContigs, Is.EqualTo(e.GetProperty("part").GetInt32()), ctx + " partial");
                Assert.That(r.UnalignedBases, Is.EqualTo(e.GetProperty("full_bases").GetInt64() + e.GetProperty("part_bases").GetInt64()), ctx + " unaligned bases");
                Assert.That(r.AmbiguousContigs, Is.EqualTo(e.GetProperty("amb").GetInt32()), ctx + " ambiguous");
                Assert.That(r.AmbiguousContigsLength, Is.EqualTo(e.GetProperty("amb_len").GetInt64()), ctx + " ambiguous len");
                Assert.That(r.AmbiguousExtraBases, Is.EqualTo(e.GetProperty("amb_extra").GetInt64()), ctx + " ambiguous extra");
                Assert.That(r.AlignedAssemblyBases, Is.EqualTo(e.GetProperty("aligned_assembly_bases").GetInt64()), ctx + " aligned asm");
                Assert.That(r.AlignedReferenceBases, Is.EqualTo(e.GetProperty("aligned_ref_bases").GetInt64()), ctx + " aligned ref");
                Assert.That(r.AlignedBlockLengths, Is.EqualTo(e.GetProperty("aligned_lengths").EnumerateArray().Select(x => x.GetInt32()).ToArray()), ctx + " blocks");
                Assert.That((r.NA50, r.LA50, r.NGA50, r.LGA50), Is.EqualTo((e.GetProperty("na50").GetInt32(), e.GetProperty("la50").GetInt32(),
                    e.GetProperty("nga50").GetInt32(), e.GetProperty("lga50").GetInt32())), ctx + " NA/NGA");
                Assert.That(r.GenomeFraction, Is.EqualTo(e.GetProperty("genome_fraction").GetDouble()).Within(1e-9), ctx + " GF");
                Assert.That(r.DuplicationRatio, Is.EqualTo(e.GetProperty("duplication_ratio").GetDouble()).Within(1e-9), ctx + " dup");
            });
        }
        Assert.That(n, Is.EqualTo(108));
        Assert.That(heavy, Is.GreaterThanOrEqualTo(50), "cases exercising the > 100-alignment speed-up");
    }
}
