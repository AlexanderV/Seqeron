using NUnit.Framework;
using Seqeron.Mcp.Alignment.Tools;
using Core = Seqeron.Genomics.Alignment.SequenceAssembler;

namespace Seqeron.Mcp.Alignment.Tests;

/// <summary>
/// R21b (F1520-F1529): the Bowtie 2 heuristic search is the default placement of <c>calculate_coverage</c>, <c>align_read</c>, <c>place_read_pairs</c> and
/// <c>build_scaffold_links_from_pairs</c>; the exhaustive model is the explicit <c>placementMode = 'exhaustive'</c> (<c>'exhaustive-local'</c>),
/// <c>align_read heuristic = false</c> and <c>placement = 'bowtie2-exhaustive'</c>. Oracle: real bowtie2 2.5.2 (tools/review/oracles/B10/bowtie2_default_flip_oracle.py).
/// </summary>
[TestFixture]
public class AssemblyToolsR21bTests
{
    // random 140-base reference (python random.Random(2121)); real bowtie2 2.5.2 aligns ref[10..55)+ref[56..101) as 45M1D45M, AS -8 and leaves the 31-base form unaligned
    private const string Reference = "CAGTAGCTAACAGACATGGCAAGAGTCAGCGAAGAGTCTATGGCTCCGGACTAATGGTACTGAGTTCTGATTCTGGACTGTTAAATACTACCTTTCTTTTCCGCTTAAAGCGATTCCCCACGATGAGTATGGTTAATTCT";

    private static string Rc(string s) => new(s.Reverse().Select(c => c switch { 'A' => 'T', 'C' => 'G', 'G' => 'C', _ => 'A' }).ToArray());

    [Test]
    public void AlignRead_DefaultIsHeuristic_HeuristicFalseAndExhaustiveModeSelectTheOldModel()
    {
        string shortGapped = Reference[10..25] + Reference[26..42]; // 31 bases, deletion in the middle: no 22-base seed fits either half
        Assert.That(AlignmentTools.AlignRead(Reference, shortGapped).Aligned, Is.False, "default = real bowtie2: unaligned");
        Assert.That(AlignmentTools.AlignRead(Reference, shortGapped, heuristic: true).Aligned, Is.False);
        var old = AlignmentTools.AlignRead(Reference, shortGapped, heuristic: false);
        Assert.That(old.Aligned, Is.True);
        Assert.That(old.Cigar, Does.Contain("D"));
        Assert.That(AlignmentTools.AlignRead(Reference, shortGapped, placementMode: "exhaustive").Aligned, Is.True);
        Assert.That(AlignmentTools.AlignRead(Reference, shortGapped, placementMode: "exhaustive").Cigar, Is.EqualTo(old.Cigar));

        string gapped = Reference[10..55] + Reference[56..101];
        var def = AlignmentTools.AlignRead(Reference, gapped);
        Assert.That((def.Aligned, def.Cigar, def.Score, def.Position), Is.EqualTo((true, "45M1D45M", -8, 10)));
        Assert.That(AlignmentTools.AlignRead(Reference, gapped, heuristic: true), Is.EqualTo(def));
        var lib = Core.AlignRead(Reference, gapped, Core.ReadPlacementOptions.EndToEnd)!.Value;
        Assert.That((def.Cigar, def.Score, def.Mapq), Is.EqualTo((lib.Cigar, lib.Score, lib.Mapq)));
    }

    [Test]
    public void CalculateCoverage_DefaultIsHeuristic_ExhaustiveModesAreExplicit()
    {
        string shortGapped = Reference[10..25] + Reference[26..42];
        Assert.That(AlignmentTools.CalculateCoverage(Reference, new[] { shortGapped }, 1).Coverage.Sum(), Is.EqualTo(0), "default: unaligned like real bowtie2");
        var exhaustive = AlignmentTools.CalculateCoverage(Reference, new[] { shortGapped }, 1, placementMode: "exhaustive").Coverage;
        Assert.That(exhaustive.Sum(), Is.EqualTo(31));
        Assert.That(exhaustive, Is.EqualTo(Core.CalculateCoverage(Reference, new[] { shortGapped }, 1, true, placement: Core.ReadPlacementOptions.Exhaustive)));
        Assert.That(AlignmentTools.CalculateCoverage(Reference, new[] { shortGapped }, 1, placementMode: "exhaustive-local").Coverage.Sum(), Is.GreaterThan(0));
        string gapped = Reference[10..55] + Reference[56..101];
        Assert.That(AlignmentTools.CalculateCoverage(Reference, new[] { gapped }, 1).Coverage,
            Is.EqualTo(AlignmentTools.CalculateCoverage(Reference, new[] { gapped }, 1, placementMode: "exhaustive").Coverage), "a seeded gapped read: both models agree");
        Assert.That(AlignmentTools.CalculateCoverage(Reference, new[] { gapped }, 1).Coverage,
            Is.EqualTo(Core.CalculateCoverage(Reference, new[] { gapped }, 1)));
        Assert.Throws<ArgumentException>(() => AlignmentTools.CalculateCoverage(Reference, new[] { gapped }, 1, placementMode: "heuristic"));
    }

    [Test]
    public void PlaceReadPairsAndScaffoldLinks_DefaultIsHeuristic_ExhaustiveIsExplicit()
    {
        var rng = new Random(2121);
        string G(int n) => new(Enumerable.Range(0, n).Select(_ => "ACGT"[rng.Next(4)]).ToArray());
        string a = G(300), b = G(300), genome = a + G(40) + b;
        // the first four pairs carry four spread mismatches in mate 1 (4 x -6 = -24 >= the floor -24.6: valid in the exhaustive model) that leave no exact 22-base seed,
        // so Bowtie 2's seed search (the default) does not align them (F864) while the exhaustive model does
        string Mut(string s, params int[] pos)
        {
            var c = s.ToCharArray();
            foreach (int p in pos) c[p] = c[p] == 'A' ? 'C' : 'A';
            return new string(c);
        }

        var pairs = Enumerable.Range(0, 8).Select(i =>
        {
            int s = 200 + i * 5;
            string left = genome.Substring(s, 40), right = Rc(genome.Substring(s + 250 - 40, 40));
            return new ReadPairDto(i < 4 ? Mut(left, 4, 11, 18, 36) : left, right);
        }).ToArray();
        var def = AlignmentTools.PlaceReadPairs([a, b], pairs);
        var expl = Core.PlaceReadPairs([a, b], pairs.Select(p => (p.Read1, p.Read2)).ToList());
        Assert.That(def.Placements.Length, Is.EqualTo(expl.Count));
        var exh = AlignmentTools.PlaceReadPairs([a, b], pairs, placementMode: "exhaustive");
        var exhLib = Core.PlaceReadPairs([a, b], pairs.Select(p => (p.Read1, p.Read2)).ToList(), Core.ReadPlacementOptions.Exhaustive);
        Assert.That(exh.Placements.Length, Is.EqualTo(exhLib.Count));
        Assert.That((def.Placements.Length, exh.Placements.Length), Is.EqualTo((4, 8)));

        var links = AlignmentTools.BuildScaffoldLinksFromPairs([a, b], pairs, 250, 25, minLinks: 1);
        Assert.That(links.Links.Select(l => l.Weight), Is.EqualTo(Core.BuildScaffoldLinksFromPairs([a, b], pairs.Select(p => (p.Read1, p.Read2)).ToList(), 250, 25, 1).Select(l => l.Weight)));
        Assert.That(AlignmentTools.BuildScaffoldLinksFromPairs([a, b], pairs, 250, 25, minLinks: 1, placement: "sspace").Links.Select(l => l.Weight),
            Is.EqualTo(links.Links.Select(l => l.Weight)));
        var bt2 = AlignmentTools.BuildScaffoldLinksFromPairs([a, b], pairs, 250, 25, minLinks: 1, placement: "bowtie2");
        Assert.That(bt2.Links.Select(l => l.Weight), Is.EqualTo(Core.BuildScaffoldLinksFromPairs([a, b], pairs.Select(p => (p.Read1, p.Read2)).ToList(), 250, 25, 1,
            placement: Core.ReadPlacementOptions.EndToEnd).Select(l => l.Weight)));
        Assert.That((links.Links.Sum(l => l.Weight), bt2.Links.Sum(l => l.Weight)), Is.EqualTo((4, 4)));
        var old = AlignmentTools.BuildScaffoldLinksFromPairs([a, b], pairs, 250, 25, minLinks: 1, placement: "bowtie2-exhaustive");
        Assert.That(old.Links.Select(l => l.Weight), Is.EqualTo(Core.BuildScaffoldLinksFromPairs([a, b], pairs.Select(p => (p.Read1, p.Read2)).ToList(), 250, 25, 1,
            placement: Core.ReadPlacementOptions.Exhaustive).Select(l => l.Weight)));
        Assert.Throws<ArgumentException>(() => AlignmentTools.BuildScaffoldLinksFromPairs([a, b], pairs, 250, 25, placement: "bowtie2-heuristic"));
    }
}
