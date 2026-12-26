using Seqeron.Genomics.Alignment;
using static Seqeron.Genomics.Chromosome.GenomeAssemblyAnalyzer;

namespace Seqeron.Genomics.Tests.Fuzzing;

/// <summary>
/// Fuzz tests for the libstdc++ <c>std::sort</c> helper and the MUMmer sort sites that use it (B10 R16-WP2): random duplicate-heavy inputs never throw,
/// the sort is a deterministic sorted permutation, and repeat-rich nucmer inputs (many clusters tying on the first reference start) keep the delta-filter /
/// dnadiff invariants (filtered sets are subsets of the raw set, outputs deterministic, delta text parses back to the same alignments).
/// </summary>
[TestFixture]
[Category("Fuzzing")]
public class AssemblyStdSortTieOrderFuzzTests
{
    [Test]
    public void LibstdcxxSort_RandomTiedInputs_SortedDeterministicPermutation()
    {
        var rng = new Random(20261216);
        for (int trial = 0; trial < 300; trial++)
        {
            int n = rng.Next(0, 600);
            int keys = rng.Next(1, 40);
            var items = Enumerable.Range(0, n).Select(id => (Key: rng.Next(keys), Id: id)).ToList();
            var a = items.ToList();
            var b = items.ToList();
            LibstdcxxSort.Sort(a, (x, y) => x.Key < y.Key);
            LibstdcxxSort.Sort(b, (x, y) => x.Key < y.Key);
            Assert.That(a, Is.EqualTo(b), $"trial {trial}: deterministic");
            Assert.That(a.Select(x => x.Key), Is.Ordered, $"trial {trial}");
            Assert.That(a.Select(x => x.Id).OrderBy(x => x), Is.EqualTo(Enumerable.Range(0, n)), $"trial {trial}: permutation");
            // descending comparator on an all-equal range stays a permutation and (n <= 16) stable
            var eq = items.Select(x => (Key: 0, x.Id)).ToList();
            LibstdcxxSort.Sort(eq, (x, y) => x.Key > y.Key);
            Assert.That(eq.Select(x => x.Id).OrderBy(x => x), Is.EqualTo(Enumerable.Range(0, n)));
        }
    }

    private static string Dna(Random rng, int n) => new(Enumerable.Range(0, n).Select(_ => "ACGT"[rng.Next(4)]).ToArray());

    private static string Rc(string s) => new(s.Reverse().Select(c => c switch { 'A' => 'T', 'C' => 'G', 'G' => 'C', _ => 'A' }).ToArray());

    [Test]
    public void RepeatRichNucmerInputs_KeepFilterAndFormatInvariants()
    {
        var rng = new Random(20261217);
        for (int trial = 0; trial < 25; trial++)
        {
            var blocks = Enumerable.Range(0, rng.Next(3, 5)).Select(_ => Dna(rng, rng.Next(45, 90))).ToList();
            string reference = string.Concat(blocks.Select(b => b + Dna(rng, rng.Next(5, 25))));
            string query = string.Concat(Enumerable.Range(0, rng.Next(14, 24)).Select(_ =>
            {
                string b = blocks[rng.Next(blocks.Count)];
                return (rng.Next(2) == 0 ? b : Rc(b)) + Dna(rng, rng.Next(0, 15));
            }));
            var refs = new[] { ("r0", reference) };
            var qrys = new[] { ("q0", query) };
            var o = new GenomeAssemblyAnalyzer.NucmerOptions { MinMatch = rng.Next(10, 21), MinCluster = rng.Next(20, 41), MaxGap = 90, BreakLength = new[] { 50, 100, 200 }[rng.Next(3)], MaxMatch = rng.Next(3) == 0 };
            IReadOnlyList<NucmerAlignment> raw = null!;
            Assert.DoesNotThrow(() => raw = NucmerAlign(refs, qrys, o), $"trial {trial}");
            Assert.That(FormatDelta(NucmerAlign(refs, qrys, o)), Is.EqualTo(FormatDelta(raw)), "deterministic");
            var rawKeys = raw.Select(x => (x.ReferenceStart, x.ReferenceEnd, x.QueryStart, x.QueryEnd)).ToHashSet();
            foreach (var fo in new[] { new DeltaFilterOptions { ManyToMany = true }, new DeltaFilterOptions { OneToOne = true }, new DeltaFilterOptions { QueryLis = true }, new DeltaFilterOptions { ReferenceLis = true }, new DeltaFilterOptions { GlobalLis = true } })
            {
                var f = DeltaFilter(raw, fo);
                Assert.That(f.Select(x => (x.ReferenceStart, x.ReferenceEnd, x.QueryStart, x.QueryEnd)).All(rawKeys.Contains), $"trial {trial}: filtered set is a subset");
            }

            var report = Dnadiff(raw, refs, qrys);
            Assert.That(report.ManyToMany.Count, Is.EqualTo(DeltaFilter(raw, new DeltaFilterOptions { ManyToMany = true }).Count), $"trial {trial}");
            var parsed = ParseDeltaFile(FormatDelta(raw));
            Assert.That(ShowCoords(FormatDelta(raw)).Rows, Has.Count.EqualTo(raw.Count), $"trial {trial}: show-coords rows");
            Assert.That(parsed.Records.Sum(r => r.Alignments.Count), Is.EqualTo(raw.Count), $"trial {trial}: delta text parses back");
        }
    }
}
