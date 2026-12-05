using Seqeron.Genomics.Chromosome;
using static Seqeron.Genomics.Chromosome.GenomeAssemblyAnalyzer;

namespace Seqeron.Genomics.Tests.Fuzzing;

/// <summary>
/// Fuzz tests for the QUAST per-base counts and show-snps (B10 R4-WP6): random planted alignments (substitutions, N, IUPAC symbols, single and
/// consecutive indels, forward and reverse contigs) never throw, and the QUAST counts equal the independently produced <see cref="ShowSnps"/> records.
/// </summary>
[TestFixture]
[Category("Fuzzing")]
public class AssemblyQuastEditsFuzzTests
{
    private static string Comp(string s) =>
        new(s.Reverse().Select(c => c switch { 'A' => 'T', 'C' => 'G', 'G' => 'C', 'T' => 'A', 'R' => 'Y', 'Y' => 'R', _ => c }).ToArray());

    [Test]
    public void RandomPlantedAlignments_QuastCountsEqualShowSnpsRecords()
    {
        var rng = new Random(20260131);
        for (int trial = 0; trial < 600; trial++)
        {
            int span = rng.Next(150, 900);
            string r = new(Enumerable.Range(0, span).Select(_ => "ACGT"[rng.Next(4)]).ToArray());
            var delta = new List<int>();
            var contig = new List<char>();
            int cols = 0, refPos = 0;
            while (refPos < span)
            {
                double x = rng.NextDouble();
                bool inner = refPos >= 4 && refPos < span - 4;
                if (!inner || x > 0.12)
                {
                    char c = r[refPos];
                    if (inner && rng.NextDouble() < 0.03) c = "NRYACGT"[rng.Next(7)];
                    contig.Add(c);
                    cols++;
                    refPos++;
                }
                else if (x < 0.05)        // deletion in the contig: the reference base has no contig partner
                {
                    delta.Add(cols + 1);
                    cols = 0;
                    refPos++;
                }
                else                      // insertion in the contig: an extra contig base
                {
                    delta.Add(-(cols + 1));
                    cols = 0;
                    contig.Add("ACGT"[rng.Next(4)]);
                }
            }
            string c0 = new(contig.ToArray());
            bool reverse = rng.Next(3) == 0;
            string asm = reverse ? Comp(c0) : c0;
            var nuc = new NucmerAlignment("r", "c", r.Length, asm.Length, 1, r.Length, reverse ? asm.Length : 1, reverse ? 1 : asm.Length, 0, 0, 0, delta);
            var snps = ShowSnps(new[] { nuc }, new[] { ("r", r) }, new[] { ("c", asm) });
            var alignment = new ReferenceAlignment("r", "c", 1, r.Length, nuc.QueryStart, nuc.QueryEnd, 100.0, delta);
            ReferenceMisassemblyReport rep = null!;
            Assert.DoesNotThrow(() => rep = AnalyzeReferenceAlignments(new[] { ("r", r) }, new[] { ("c", asm) }, new[] { alignment },
                new QuastOptions { CircularReference = false }), $"trial {trial}");
            Assert.That(rep.Mismatches, Is.EqualTo(snps.Count(s => !s.IsIndel)), $"trial {trial}");
            Assert.That((rep.InsertedBases, rep.DeletedBases), Is.EqualTo((snps.LongCount(s => s.IsInsertion), snps.LongCount(s => s.IsDeletion))), $"trial {trial}");
            Assert.That(rep.Indels, Is.LessThanOrEqualTo(snps.Count(s => s.IsIndel)), $"trial {trial}");
            Assert.That(rep.IndelsLength, Is.EqualTo(snps.LongCount(s => s.IsIndel)), $"trial {trial}");
            // FormatShowSnps never throws and has one line per record plus the header
            Assert.That(FormatShowSnps(snps, new ShowSnpsOptions { Context = 2, ShowLength = true }, "r", "c").Count(ch => ch == '\n'), Is.EqualTo(snps.Count + 5), $"trial {trial}");
        }
    }

    [Test]
    public void RandomOptions_NeverThrow_AndPresetIsConsistent()
    {
        var rng = new Random(77);
        for (int trial = 0; trial < 300; trial++)
        {
            var refs = Enumerable.Range(0, rng.Next(1, 3)).Select(i => ($"r{i}", new string('A', rng.Next(2000, 6000)))).ToList();
            var contigs = Enumerable.Range(0, rng.Next(1, 3)).Select(i => ($"c{i}", new string('A', rng.Next(600, 2000)))).ToList();
            var aligns = new List<ReferenceAlignment>();
            foreach (var (cid, cseq) in contigs)
                for (int k = rng.Next(1, 5); k > 0; k--)
                {
                    var (rid, rseq) = refs[rng.Next(refs.Count)];
                    int len = rng.Next(65, Math.Min(rseq.Length, cseq.Length) + 1);
                    int s1 = rng.Next(1, rseq.Length - len + 2), s2 = rng.Next(1, cseq.Length - len + 2);
                    aligns.Add(new(rid, cid, s1, s1 + len - 1, s2, s2 + len - 1, 100.0));
                }
            var o = (rng.Next(3) == 0 ? QuastOptions.Large : new QuastOptions { CircularReference = rng.Next(2) == 0 }) with
            {
                FragmentedReference = rng.Next(3) == 0, FragmentedMaxIndent = rng.Next(0, 300),
                MinContig = rng.Next(0, 1000), AmbiguityUsage = (QuastAmbiguityUsage)rng.Next(3),
                Features = new[] { new QuastFeature("r0", rng.Next(1, 1000), rng.Next(1000, 1900)) },
            };
            Assert.DoesNotThrow(() => AnalyzeReferenceAlignments(refs, contigs, aligns, o), $"trial {trial}");
        }
    }
}
