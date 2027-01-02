using System.Text.Json;
using static Seqeron.Genomics.Chromosome.GenomeAssemblyAnalyzer;

namespace Seqeron.Genomics.Tests.Unit.Chromosome;

/// <summary>
/// ASSEMBLY-COMPARE-001 (A14-1): QUAST reference-based evaluation — misassembly classes (relocation, translocation,
/// inversion, local, scaffold gap), aligned blocks, NA50/NGA50/LA50/LGA50, genome fraction, duplication ratio.
/// Expected values: hand-derived cases and 220 random cases of tools/review/oracles/B10/quast_misassembly_oracle.py
/// (independent Python port of ablab/quast analyze_contigs.py, analyze_misassemblies.py, best_set_selection.py,
/// contigs_analyzer.py, save_results.py, aligned_stats.py, N50.py).
/// </summary>
[TestFixture]
public class GenomeAssemblyAnalyzer_QuastMisassembly_Tests
{
    private static ReferenceAlignment A(string r, string c, int s1, int e1, int s2, int e2, double idy = 100.0)
        => new(r, c, s1, e1, s2, e2, idy);

    private static readonly QuastOptions Linear = new() { CircularReference = false };

    private static ReferenceMisassemblyReport Run(int refLen, int ctgLen, QuastOptions? o, params ReferenceAlignment[] aligns)
        => AnalyzeReferenceAlignments(new[] { ("r", new string('A', refLen)) }, new[] { ("c", new string('A', ctgLen)) }, aligns, o);

    [Test]
    public void Relocation_InconsistencyAboveExtensiveSize_IsRelocation()
    {
        // Ref gap 5000, contig gap 0 → inconsistency 5000 > 1000.
        var r = Run(20000, 3000, Linear, A("r", "c", 1, 1500, 1, 1500), A("r", "c", 6501, 8000, 1501, 3000));
        Assert.Multiple(() =>
        {
            Assert.That((r.Relocations, r.Inversions, r.Translocations, r.LocalMisassemblies), Is.EqualTo((1, 0, 0, 0)));
            Assert.That(r.MisassembledContigs, Is.EqualTo(1));
            Assert.That(r.MisassembledContigsLength, Is.EqualTo(3000));
            Assert.That(r.AlignedBlockLengths, Is.EqualTo(new[] { 1500, 1500 }));
            Assert.That((r.NA50, r.LA50), Is.EqualTo((1500, 1)));
            Assert.That(r.AlignedReferenceBases, Is.EqualTo(3000));
            Assert.That(r.GenomeFraction, Is.EqualTo(15.0).Within(1e-12));
            Assert.That(r.DuplicationRatio, Is.EqualTo(1.0).Within(1e-12));
        });
    }

    [Test]
    public void Inversion_OppositeStrandsAdjacentOnReference_IsInversion()
    {
        var r = Run(20000, 3000, Linear, A("r", "c", 1, 1500, 1, 1500), A("r", "c", 1501, 3000, 3000, 1501));
        Assert.That((r.Relocations, r.Inversions, r.Translocations), Is.EqualTo((0, 1, 0)));
    }

    [Test]
    public void Translocation_DifferentReferenceSequences_IsTranslocation()
    {
        var r = AnalyzeReferenceAlignments(
            new[] { ("r", new string('A', 20000)), ("q", new string('A', 20000)) },
            new[] { ("c", new string('A', 3000)) },
            new[] { A("r", "c", 1, 1500, 1, 1500), A("q", "c", 1, 1500, 1501, 3000) }, Linear);
        Assert.That((r.Translocations, r.MisassembledContigs, r.MisassembledContigsLength), Is.EqualTo((1, 1, 3000)));
        Assert.That(r.AlignedReferenceBases, Is.EqualTo(3000));
    }

    [Test]
    public void LocalMisassembly_InconsistencyBetweenLocalAndExtensive_IsLocal()
    {
        // Reference gap 300 (≥ 200, ≤ 1000): local misassembly, one aligned block of 3000.
        var r = Run(20000, 3000, Linear, A("r", "c", 1, 1500, 1, 1500), A("r", "c", 1801, 3300, 1501, 3000));
        Assert.That((r.LocalMisassemblies, r.Relocations, r.MisassembledContigs), Is.EqualTo((1, 0, 0)));
        Assert.That(r.AlignedBlockLengths, Is.EqualTo(new[] { 3000 }));
    }

    [Test]
    public void ShortInconsistency_IsIndelNotMisassembly()
    {
        var r = Run(20000, 3000, Linear, A("r", "c", 1, 1500, 1, 1500), A("r", "c", 1511, 3010, 1501, 3000));
        Assert.That((r.LocalMisassemblies, r.ExtensiveMisassemblies), Is.EqualTo((0, 0)));
    }

    [Test]
    public void ScaffoldGap_NRunWithinGapSize_IsNotAMisassembly()
    {
        string contig = new string('A', 1500) + new string('N', 100) + new string('A', 1500);
        var r = AnalyzeReferenceAlignments(new[] { ("r", new string('A', 20000)) }, new[] { ("c", contig) },
            new[] { A("r", "c", 1, 1500, 1, 1500), A("r", "c", 2101, 3600, 1601, 3100) }, Linear);
        Assert.That((r.Relocations, r.ScaffoldGapsLocal, r.LocalMisassemblies, r.MisassembledContigs), Is.EqualTo((0, 1, 0, 0)));
    }

    [Test]
    public void ScaffoldGap_RelocationWithNRun_CountsAsScaffoldRelocation()
    {
        string contig = new string('A', 1500) + new string('N', 100) + new string('A', 1500);
        var r = AnalyzeReferenceAlignments(new[] { ("r", new string('A', 40000)) }, new[] { ("c", contig) },
            new[] { A("r", "c", 1, 1500, 1, 1500), A("r", "c", 20001, 21500, 1601, 3100) },
            new QuastOptions { CircularReference = false, ScaffoldGapMaxSize = 1000 });
        Assert.That((r.Relocations, r.ScaffoldRelocations, r.ScaffoldGapsExtensive), Is.EqualTo((1, 1, 0)));
    }

    [Test]
    public void CircularReference_WrapAroundDistance_IsNotExtensive()
    {
        // Linear gap 1500 > 1000, but on a circle of 4000 the wrap-around distance is 500 (QUAST cyclic_moment).
        var al = new[] { A("r", "c", 1, 1000, 1, 1000), A("r", "c", 2501, 3500, 1001, 2000) };
        var linear = Run(4000, 2000, Linear, al);
        var circular = Run(4000, 2000, new QuastOptions(), al);
        Assert.Multiple(() =>
        {
            Assert.That(linear.Relocations, Is.EqualTo(1));
            Assert.That((circular.Relocations, circular.LocalMisassemblies), Is.EqualTo((0, 1)));
            Assert.That((linear.NA50, linear.NGA50, linear.LGA50), Is.EqualTo((1000, 1000, 2)));
            Assert.That((circular.NA50, circular.NGA50, circular.LGA50), Is.EqualTo((2000, 2000, 1)));
        });
    }

    [Test]
    public void NA50_UsesAssemblyLength_NGA50_UsesReferenceLength()
    {
        // Two contigs, one full alignment each; blocks 600 and 200, assembly 1000 (contig 2 has an unaligned tail).
        var r = AnalyzeReferenceAlignments(
            new[] { ("r", new string('A', 2000)) },
            new[] { ("a", new string('A', 600)), ("b", new string('A', 400)) },
            new[] { A("r", "a", 1, 600, 1, 600), A("r", "b", 1001, 1200, 1, 200) }, Linear);
        Assert.Multiple(() =>
        {
            Assert.That(r.AlignedBlockLengths, Is.EqualTo(new[] { 600, 200 }));
            Assert.That((r.NA50, r.LA50), Is.EqualTo((600, 1)));        // 600 ≥ 50 % of 1000
            Assert.That((r.NGA50, r.LGA50), Is.EqualTo((0, 0)));        // 800 < 50 % of 2000 → QUAST None
            Assert.That(r.GenomeFraction, Is.EqualTo(40.0).Within(1e-12));
        });
    }

    [Test]
    public void Filters_MinAlignmentAndMinIdentity_DropAlignments()
    {
        var r = Run(5000, 1000, Linear, A("r", "c", 1, 1000, 1, 1000, 94.9));
        Assert.That((r.UnalignedContigs, r.AlignedReferenceBases), Is.EqualTo((1, 0)));
        r = Run(5000, 1000, Linear, A("r", "c", 1, 64, 1, 64));
        Assert.That(r.UnalignedContigs, Is.EqualTo(1));
        r = Run(5000, 1000, Linear, A("r", "c", 1, 1000, 1, 1000, 95.0));
        Assert.That((r.UnalignedContigs, r.AlignedReferenceBases, r.GenomeFraction), Is.EqualTo((0, 1000L, 20.0)));
    }

    [Test]
    public void GenomeSize_ExcludesReferenceNs()
    {
        string reference = new string('A', 900) + new string('N', 100);
        var r = AnalyzeReferenceAlignments(new[] { ("r", reference) }, new[] { ("c", new string('A', 1000)) },
            new[] { A("r", "c", 1, 1000, 1, 1000) }, Linear);
        Assert.That((r.GenomeSize, r.AlignedReferenceBases, r.GenomeFraction), Is.EqualTo((900L, 900L, 100.0)));
    }

    [Test]
    public void Duplication_TwoContigsOnSameRegion_RatioTwo()
    {
        var r = AnalyzeReferenceAlignments(new[] { ("r", new string('A', 5000)) },
            new[] { ("a", new string('A', 1000)), ("b", new string('A', 1000)) },
            new[] { A("r", "a", 1, 1000, 1, 1000), A("r", "b", 1, 1000, 1, 1000) }, Linear);
        Assert.That(r.DuplicationRatio, Is.EqualTo(2.0).Within(1e-12));
    }

    [Test]
    public void OracleCases_MatchQuastPortOn220RandomCases()
    {
        using var doc = JsonDocument.Parse(QuastOracleCases.Json);
        int n = 0;
        foreach (var c in doc.RootElement.EnumerateArray())
        {
            n++;
            var refs = c.GetProperty("refs").EnumerateObject().ToList();
            var reference = refs.Select(p =>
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
            var op = c.GetProperty("opts");
            var options = new QuastOptions
            {
                CircularReference = op.GetProperty("cyclic").GetBoolean(),
                StrictNA = op.GetProperty("strict_na").GetBoolean(),
                ExtensiveMisassemblySize = op.GetProperty("ext").GetInt32(),
                LocalMisassemblySize = op.GetProperty("local").GetInt32(),
                ScaffoldGapMaxSize = op.GetProperty("scaffold").GetInt32(),
                MinAlignment = op.GetProperty("min_alignment").GetInt32(),
            };
            var e = c.GetProperty("expected");
            var r = AnalyzeReferenceAlignments(reference, assembly, aligns, options);
            string ctx = $"case {n}";
            Assert.Multiple(() =>
            {
                Assert.That(r.Relocations, Is.EqualTo(e.GetProperty("reloc").GetInt32()), ctx + " reloc");
                Assert.That(r.Inversions, Is.EqualTo(e.GetProperty("inv").GetInt32()), ctx + " inv");
                Assert.That(r.Translocations, Is.EqualTo(e.GetProperty("trans").GetInt32()), ctx + " trans");
                Assert.That(r.LocalMisassemblies, Is.EqualTo(e.GetProperty("local").GetInt32()), ctx + " local");
                Assert.That(r.ScaffoldGapsExtensive, Is.EqualTo(e.GetProperty("scf_ext").GetInt32()), ctx + " scf_ext");
                Assert.That(r.ScaffoldGapsLocal, Is.EqualTo(e.GetProperty("scf_loc").GetInt32()), ctx + " scf_loc");
                Assert.That(r.ScaffoldRelocations, Is.EqualTo(e.GetProperty("scf_reloc").GetInt32()), ctx + " scf_reloc");
                Assert.That(r.ScaffoldInversions, Is.EqualTo(e.GetProperty("scf_inv").GetInt32()), ctx + " scf_inv");
                Assert.That(r.ScaffoldTranslocations, Is.EqualTo(e.GetProperty("scf_trans").GetInt32()), ctx + " scf_trans");
                Assert.That(r.MisassembledContigs, Is.EqualTo(e.GetProperty("mis_contigs").GetInt32()), ctx + " mis_contigs");
                Assert.That(r.MisassembledContigsLength, Is.EqualTo(e.GetProperty("mis_bases").GetInt64()), ctx + " mis_bases");
                Assert.That(r.MisassemblyInternalOverlap, Is.EqualTo(e.GetProperty("mio").GetInt64()), ctx + " mio");
                Assert.That(r.UnalignedContigs, Is.EqualTo(e.GetProperty("unaligned").GetInt32()), ctx + " unaligned");
                Assert.That(r.PartiallyUnalignedContigs, Is.EqualTo(e.GetProperty("part").GetInt32()), ctx + " partial");
                Assert.That(r.UnalignedBases, Is.EqualTo(e.GetProperty("full_bases").GetInt64() + e.GetProperty("part_bases").GetInt64()), ctx + " unaligned bases");
                Assert.That(r.AmbiguousContigs, Is.EqualTo(e.GetProperty("amb").GetInt32()), ctx + " ambiguous");
                Assert.That(r.AlignedAssemblyBases, Is.EqualTo(e.GetProperty("aligned_assembly_bases").GetInt64()), ctx + " aligned asm");
                Assert.That(r.AlignedReferenceBases, Is.EqualTo(e.GetProperty("aligned_ref_bases").GetInt64()), ctx + " aligned ref");
                Assert.That(r.GenomeSize, Is.EqualTo(e.GetProperty("genome_size").GetInt64()), ctx + " genome size");
                Assert.That(r.AlignedBlockLengths, Is.EqualTo(e.GetProperty("aligned_lengths").EnumerateArray().Select(x => x.GetInt32()).ToArray()), ctx + " blocks");
                Assert.That((r.NA50, r.LA50, r.NGA50, r.LGA50), Is.EqualTo((e.GetProperty("na50").GetInt32(), e.GetProperty("la50").GetInt32(),
                    e.GetProperty("nga50").GetInt32(), e.GetProperty("lga50").GetInt32())), ctx + " NA/NGA");
                Assert.That(r.GenomeFraction, Is.EqualTo(e.GetProperty("genome_fraction").GetDouble()).Within(1e-9), ctx + " GF");
                Assert.That(r.DuplicationRatio, Is.EqualTo(e.GetProperty("duplication_ratio").GetDouble()).Within(1e-9), ctx + " dup");
            });
        }
        Assert.That(n, Is.EqualTo(220));
    }

    private static string Random(int seed, int n)
    {
        var rng = new Random(seed);
        var chars = new char[n];
        for (int i = 0; i < n; i++) chars[i] = "ACGT"[rng.Next(4)];
        return new string(chars);
    }

    [Test]
    public void EndToEnd_NucmerBlocks_NoExtendMode_RelocatedContigIsDetected()
    {
        string reference = Random(11, 6000);
        string contig = reference[..1000] + reference[3500..4500];
        var reference1 = new[] { ("ref", reference) };
        var asm = new[] { ("ctg", contig) };
        var alignments = FindReferenceAlignments(reference1, asm, extend: false);
        Assert.That(alignments, Has.Count.EqualTo(2));
        Assert.That(alignments[0], Is.EqualTo(new ReferenceAlignment("ref", "ctg", 1, 1000, 1, 1000, 100.0)));
        Assert.That(alignments[1], Is.EqualTo(new ReferenceAlignment("ref", "ctg", 3501, 4500, 1001, 2000, 100.0)));

        var r = AnalyzeAssemblyAgainstReference(reference1, asm, Linear, extend: false);
        Assert.That((r.Relocations, r.MisassembledContigs, r.AlignedReferenceBases), Is.EqualTo((1, 1, 2000L)));
        Assert.That((r.NA50, r.NGA50), Is.EqualTo((1000, 0)));
    }

    [Test]
    public void EndToEnd_InvertedBlock_IsInversionAndStrandIsReverse()
    {
        string reference = Random(12, 6000);
        string rc = string.Concat(reference[1000..2000].Reverse().Select(c => c switch { 'A' => 'T', 'C' => 'G', 'G' => 'C', _ => 'A' }));
        string contig = reference[..1000] + rc;
        var alignments = FindReferenceAlignments(new[] { ("ref", reference) }, new[] { ("ctg", contig) }, extend: false);
        // The MUM may extend a few bases over the junction by chance, so check the geometry, not exact ends.
        var inv = alignments[1];
        Assert.That(inv.ContigStart, Is.GreaterThan(inv.ContigEnd), "reverse strand: contig start > end");
        Assert.That(inv.ReferenceStart, Is.InRange(995, 1001));
        Assert.That(inv.ReferenceEnd, Is.InRange(2000, 2006));
        Assert.That(inv.ContigStart, Is.InRange(2000, 2006));
        var r = AnalyzeAssemblyAgainstReference(new[] { ("ref", reference) }, new[] { ("ctg", contig) }, Linear, extend: false);
        Assert.That((r.Inversions, r.Relocations, r.Translocations), Is.EqualTo((1, 0, 0)));
    }

    [Test]
    public void Validation_BadInputs_Throw()
    {
        var refs = new[] { ("r", "ACGTACGTAC") };
        var ctgs = new[] { ("c", "ACGTACGTAC") };
        Assert.Throws<ArgumentNullException>(() => AnalyzeReferenceAlignments(null!, ctgs, Array.Empty<ReferenceAlignment>()));
        Assert.Throws<ArgumentNullException>(() => AnalyzeReferenceAlignments(refs, null!, Array.Empty<ReferenceAlignment>()));
        Assert.Throws<ArgumentNullException>(() => AnalyzeReferenceAlignments(refs, ctgs, null!));
        Assert.Throws<ArgumentException>(() => AnalyzeReferenceAlignments(refs, ctgs, new[] { A("x", "c", 1, 5, 1, 5) }));
        Assert.Throws<ArgumentException>(() => AnalyzeReferenceAlignments(refs, ctgs, new[] { A("r", "x", 1, 5, 1, 5) }));
        Assert.Throws<ArgumentException>(() => AnalyzeReferenceAlignments(refs, ctgs, new[] { A("r", "c", 5, 1, 1, 5) }));
        Assert.Throws<ArgumentException>(() => AnalyzeReferenceAlignments(refs, ctgs, new[] { A("r", "c", 1, 11, 1, 5) }));
        Assert.Throws<ArgumentException>(() => AnalyzeReferenceAlignments(refs, ctgs, new[] { A("r", "c", 1, 5, 1, 5, 0.0) }));
        Assert.Throws<ArgumentException>(() => AnalyzeReferenceAlignments(new[] { ("r", "AC"), ("r", "AC") }, ctgs, Array.Empty<ReferenceAlignment>()));
        Assert.Throws<ArgumentOutOfRangeException>(() => AnalyzeReferenceAlignments(refs, ctgs, Array.Empty<ReferenceAlignment>(), new QuastOptions { LocalMisassemblySize = -1 }));
        Assert.Throws<ArgumentOutOfRangeException>(() => AnalyzeReferenceAlignments(refs, ctgs, Array.Empty<ReferenceAlignment>(), new QuastOptions { AmbiguityScore = 1.5 }));
        foreach (var bad in new[]
        {
            new QuastOptions { AmbiguityScore = 0 }, new QuastOptions { AmbiguityScore = 0.79 }, new QuastOptions { MinIdentity = 79 },
            new QuastOptions { MinIdentity = 101 }, new QuastOptions { LocalMisassemblySize = 5 }, new QuastOptions { ExtensiveMisassemblySize = 199 },
        })
            Assert.Throws<ArgumentOutOfRangeException>(() => AnalyzeReferenceAlignments(refs, ctgs, Array.Empty<ReferenceAlignment>(), bad), bad.ToString());
        Assert.That(new QuastOptions().WithAmbiguityScore(0.9), Is.EqualTo(new QuastOptions { AmbiguityScore = 0.9, AmbiguityUsage = QuastAmbiguityUsage.All }));
        Assert.Throws<ArgumentOutOfRangeException>(() => FindReferenceAlignments(refs, ctgs, identity: 0));
    }

    [Test]
    public void EmptyAssembly_ReportsZeros()
    {
        var r = AnalyzeReferenceAlignments(new[] { ("r", "ACGTACGTAC") }, Array.Empty<(string, string)>(), Array.Empty<ReferenceAlignment>());
        Assert.That((r.NA50, r.NGA50, r.GenomeFraction, r.DuplicationRatio, r.AlignedBlockLengths.Count), Is.EqualTo((0, 0, 0.0, 0.0, 0)));
    }

    // ---- A14-2: stepSize of FindSuspiciousRegions ------------------------------------------

    private static string Mixed(int n)
    {
        long x = 7;
        var chars = new char[n];
        for (int i = 0; i < n; i++)
        {
            x = (x * 1103515245L + 12345L) & 0x7FFFFFFFL;
            chars[i] = "ACGT"[(int)((x >> 16) & 3)];
        }
        return new string(chars);
    }

    private static string WithNs(int length, int nStart, int nLength)
    {
        var chars = Mixed(length).ToCharArray();
        for (int i = nStart; i < nStart + nLength; i++) chars[i] = 'N';
        return new string(chars);
    }

    [Test]
    public void FindSuspiciousRegions_StepSize_ControlsWindowStarts()
    {
        string seq = WithNs(300, 100, 40);
        var input = new[] { ("s", seq) };
        // GC and DUST criteria disabled (deviation ≤ 1 always; DUST level far above any score): only N windows fire.
        var step50 = FindSuspiciousRegions(input, 1.0, 1000, 0.1, 50, 50).ToList();
        var step25 = FindSuspiciousRegions(input, 1.0, 1000, 0.1, 50, 25).ToList();
        var byDefault = FindSuspiciousRegions(input, 1.0, 1000, 0.1, 50).ToList();
        Assert.Multiple(() =>
        {
            Assert.That(step50.Select(r => (r.Start, r.End)), Is.EqualTo(new[] { (100, 149) }));   // N 40/50 = 0.8
            Assert.That(step25.Select(r => (r.Start, r.End)), Is.EqualTo(new[] { (75, 174) }));    // windows 75 (25 N), 100 (40 N), 125 (15 N)
            Assert.That(byDefault, Is.EqualTo(step25));                                              // default step = windowSize / 2
        });
    }

    [Test]
    public void FindSuspiciousRegions_InvalidStepSize_Throws()
    {
        var input = new[] { ("s", "ACGTACGTACGT") };
        Assert.Throws<ArgumentOutOfRangeException>(() => FindSuspiciousRegions(input, 0.15, 2.0, 0.1, 5, 0));
        Assert.Throws<ArgumentOutOfRangeException>(() => FindSuspiciousRegions(input, 0.15, 2.0, 0.1, 5, -3));
    }
}
