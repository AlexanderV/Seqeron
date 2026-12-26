// ASSEMBLY-DBG-001 R34a (F3200) - spades.py --plasmid (plasmidSPAdes 3.15.5): SpadesAssemblyMode.Plasmid / AssembleDeBruijnSpadesPlasmid, real spades.py 3.15.5 (apt) as oracle.
// Source: ablab/spades tag v3.15.5 assembler/src (common/modules/chromosome_remover.cpp, common/assembly_graph/components/connected_component.cpp, common/modules/path_extend/path_extender.hpp,
//         common/modules/path_extend/pipeline/{launcher,extenders_logic}.cpp, projects/spades/{pipeline,contig_output_stage}.cpp, spades_pipeline/stages/spades_stage.py), read as text.
// Oracle: tools/review/oracles/B10/spades_plasmid_real.py.

using System.Text.Json;
using Seqeron.Genomics.Alignment;
using static Seqeron.Genomics.Alignment.SequenceAssembler;
using R11 = Seqeron.Genomics.Tests.Unit.Alignment.SequenceAssembler_DeBruijnSpadesR11_Tests;

namespace Seqeron.Genomics.Tests.Unit.Alignment;

[TestFixture]
public class SequenceAssembler_DeBruijnSpadesR34a_Tests
{
    private static string[] Strings(JsonElement row, string name)
        => row.TryGetProperty(name, out var a) && a.ValueKind == JsonValueKind.Array ? a.EnumerateArray().Select(x => x.GetString()!).ToArray() : Array.Empty<string>();

    private static SpadesPlasmidAssembly Run(JsonElement row)
    {
        var reads = new List<string>();
        var libraries = new List<SpadesPairedLibrary>();
        void Add(string first, string second, SpadesLibraryType type)
        {
            var left = Strings(row, first);
            if (left.Length == 0) return;
            var right = Strings(row, second);
            int at = reads.Count, n = left.Length;
            reads.AddRange(left);
            reads.AddRange(right);
            libraries.Add(new SpadesPairedLibrary(500, 10, type == SpadesLibraryType.PairedEnd ? SpadesLibraryOrientation.ForwardReverse : SpadesLibraryOrientation.ReverseForward,
                Enumerable.Range(0, n).Select(i => (at + i, at + n + i)).ToList(), type));
        }

        Add("r1", "r2", SpadesLibraryType.PairedEnd);
        Add("mp1", "mp2", SpadesLibraryType.MatePairs);
        reads.AddRange(Strings(row, "reads"));
        int[]? ks = row.GetProperty("k").ValueKind == JsonValueKind.Null ? null : row.GetProperty("k").EnumerateArray().Select(x => x.GetInt32()).ToArray();
        if (ks != null) ks = SpadesDriverKSizes(ks, SpadesEstimatedReadLength(reads, libraries)).ToArray();
        SpadesCoverageCutoff? cutoff = row.GetProperty("cutoff").ValueKind == JsonValueKind.Null ? null : SpadesCoverageCutoff.Parse(row.GetProperty("cutoff").GetString()!);
        var trusted = Strings(row, "trusted");
        return AssembleDeBruijnSpadesPlasmid(reads, ks, libraries, row.GetProperty("careful").GetBoolean(), cutoff,
            disableRepeatResolution: row.GetProperty("disable_rr").GetBoolean(),
            contigLibraries: trusted.Length > 0 ? new[] { new SpadesContigLibrary(trusted) } : null);
    }

    private static List<(string Name, string Sequence)> Records(JsonElement row, string name)
        => row.GetProperty(name).ValueKind == JsonValueKind.Null
            ? new()
            : row.GetProperty(name).EnumerateArray().Select(x => (x[0].GetString()!, x[1].GetString()!)).ToList();

    /// <summary>Empty when contigs.fasta and scaffolds.fasta are equal record by record (header, sequence, order).</summary>
    private static string Difference(JsonElement row)
    {
        var got = Run(row);
        var problems = new List<string>();
        foreach (var (file, records) in new[] { ("contigs", got.Contigs), ("scaffolds", got.Scaffolds) })
        {
            var expected = Records(row, file);
            var actual = records.Select(c => (c.Name, c.Sequence)).ToList();
            if (!expected.SequenceEqual(actual))
                problems.Add($"{file}: expected {expected.Count} [{string.Join(' ', expected.Take(4).Select(x => x.Name))}], got {actual.Count} [{string.Join(' ', actual.Take(4).Select(x => x.Name))}]");
        }

        var ks = row.GetProperty("ks").EnumerateArray().Select(x => x.GetInt32()).ToList();
        if (!ks.SequenceEqual(got.KSizes)) problems.Add($"k: expected {string.Join(',', ks)}, got {string.Join(',', got.KSizes)}");
        return string.Join("; ", problems);
    }

    [Test]
    public void Plasmid_RealBinaryRows_HeadersSequencesAndOrderEqual()
    {
        var rows = R11.ResourceRows("spades_r34a_plasmid_real.jsonl");
        var bad = new System.Collections.Concurrent.ConcurrentBag<string>();
        Parallel.ForEach(rows, row =>
        {
            try
            {
                string difference = Difference(row);
                if (difference.Length > 0) bad.Add($"seed {row.GetProperty("seed").GetInt32()}: {difference}");
            }
            catch (Exception e)
            {
                bad.Add($"seed {row.GetProperty("seed").GetInt32()}: {e}");
            }
        });
        Assert.That(bad.OrderBy(x => x, StringComparer.Ordinal), Is.Empty);
    }

    // ------------------------------------------------------------------ rules

    private static string Random(Random rng, int n) => new(Enumerable.Range(0, n).Select(_ => "ACGT"[rng.Next(4)]).ToArray());

    /// <summary>Error-free 100-base reads of one molecule, both strands.</summary>
    private static IEnumerable<string> Reads(Random rng, string molecule, bool circular, int coverage)
    {
        string template = circular ? molecule + molecule[..99] : molecule;
        for (int i = 0; i < molecule.Length * coverage / 100; i++)
        {
            string read = template.Substring(rng.Next(template.Length - 99), 100);
            yield return rng.Next(2) == 0 ? read : R11.Rc(read);
        }
    }

    [Test]
    public void AutoKList_IsThePlasmidList()
    {
        Assert.That(SpadesPlasmidAutoKSizes(100), Is.EqualTo(new[] { 21, 33, 55, 77 }));
        Assert.That(SpadesPlasmidAutoKSizes(150), Is.EqualTo(new[] { 21, 33, 55, 77, 99, 127 }));
        Assert.That(SpadesPlasmidAutoKSizes(251), Is.EqualTo(new[] { 21, 33, 55, 77, 99, 127 }));
        Assert.That(SpadesPlasmidAutoKSizes(75), Is.EqualTo(new[] { 21, 33, 55 }));
        Assert.That(SpadesAutoKSizes(100), Is.EqualTo(new[] { 21, 33, 55 }), "default mode unchanged");
    }

    [Test]
    public void LinearChromosomeIsRemoved_ClosedCircleIsKept_ComponentsAreRankedByLength()
    {
        var rng = new Random(3200);
        string chromosome = Random(rng, 12000), large = Random(rng, 4000), small = Random(rng, 2000);
        var reads = Reads(rng, chromosome, false, 20).Concat(Reads(rng, large, true, 60)).Concat(Reads(rng, small, true, 60)).ToList();
        int[] k = { 21, 33, 55 };

        var got = AssembleDeBruijnSpadesPlasmid(reads, k);
        Assert.That(got.ChromosomeRemoval!.ChromosomeCoverage, Is.GreaterThan(0));
        Assert.That(got.Contigs.Select(c => c.Sequence.Length), Is.EqualTo(new[] { large.Length + 55, small.Length + 55 }), "the two circles, each with the loop overlap k");
        Assert.That(got.Contigs.Select(c => c.ComponentId), Is.EqualTo(new int?[] { 0, 1 }));
        Assert.That(got.Contigs[1].Name, Does.StartWith($"NODE_2_length_{small.Length + 55}_cov_").And.EndsWith("_component_1"));
        Assert.That(AssembleDeBruijnSpades(reads, k, mode: SpadesAssemblyMode.Plasmid).Contigs,
            Is.EquivalentTo(got.Contigs.Select(c => string.CompareOrdinal(c.Sequence, R11.Rc(c.Sequence)) <= 0 ? c.Sequence : R11.Rc(c.Sequence))));

        // the same reads without the mode keep the chromosome and have no component
        var plain = AssembleDeBruijnSpadesPathExtend(reads, k, Array.Empty<SpadesPairedLibrary>());
        Assert.That(plain.Contigs, Has.Count.EqualTo(3));
        Assert.That(plain.Contigs.Select(c => c.ComponentId), Is.All.Null);
        Assert.That(plain.Distances.PairInfo.ChromosomeRemoval, Is.Null);

        // a circular chromosome below 150000 bases has no dead end: its component is skipped by the long-edge removal
        var circular = Reads(rng, chromosome, true, 20).Concat(Reads(rng, small, true, 60)).ToList();
        Assert.That(AssembleDeBruijnSpadesPlasmid(circular, k).Contigs.Select(c => c.Sequence.Length), Is.EqualTo(new[] { chromosome.Length + 55, small.Length + 55 }));
    }

    [Test]
    public void DisableRepeatResolution_ReturnsTheReducedGraphWithoutComponentNames()
    {
        var rng = new Random(3201);
        var reads = Reads(rng, Random(rng, 12000), false, 20).Concat(Reads(rng, Random(rng, 2000), true, 60)).ToList();
        var got = AssembleDeBruijnSpadesPlasmid(reads, new[] { 21, 33 }, disableRepeatResolution: true);
        Assert.That(got.Contigs, Has.Count.EqualTo(1));
        Assert.That(got.Contigs[0].ComponentId, Is.Null);
        Assert.That(got.Contigs[0].Name, Does.Not.Contain("component"));
        Assert.That(got.Scaffolds, Is.Empty);
    }

    [Test]
    public void NoReads_And_EverythingRemoved_AreEmpty()
    {
        Assert.That(AssembleDeBruijnSpadesPlasmid(Array.Empty<string>()).Contigs, Is.Empty);
        // one linear molecule: it is the chromosome, nothing is left, also with a trusted contig to map on the empty graph (F3203)
        var rng = new Random(3202);
        string chromosome = Random(rng, 3000);
        var got = AssembleDeBruijnSpadesPlasmid(Reads(rng, chromosome, false, 20).ToList(), new[] { 21 },
            contigLibraries: new[] { new SpadesContigLibrary(new[] { chromosome[..1000] }) });
        Assert.That(got.Contigs, Is.Empty);
        Assert.That(got.ChromosomeRemoval!.EdgesAfter, Is.Zero);
    }
}
