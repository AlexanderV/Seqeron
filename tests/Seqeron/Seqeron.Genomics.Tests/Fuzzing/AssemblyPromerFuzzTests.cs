using static Seqeron.Genomics.Chromosome.GenomeAssemblyAnalyzer;
using PromerOptions = Seqeron.Genomics.Chromosome.GenomeAssemblyAnalyzer.PromerOptions;

namespace Seqeron.Genomics.Tests.Fuzzing;

/// <summary>
/// Fuzz tests for promer (B10 R4-WP11c): random protein-coding-like references and diverged, indel-carrying, forward or reverse queries with random
/// options never throw, and every anchor / alignment satisfies the structural invariants of the PROMER format (exact amino-acid matches, nucleotide
/// span = 3 x amino-acid span, alignment columns reconcile with the delta, Errors recomputed from the translated frames).
/// </summary>
[TestFixture]
[Category("Fuzzing")]
public class AssemblyPromerFuzzTests
{
    private static string Comp(string s) =>
        new(s.Reverse().Select(c => c switch { 'A' => 'T', 'C' => 'G', 'G' => 'C', 'T' => 'A', _ => c }).ToArray());

    private static string Codons(Random rng, int n) => new(Enumerable.Range(0, 3 * n).Select(_ => "ACGT"[rng.Next(4)]).ToArray());

    private static string Diverge(Random rng, string dna, double rate, double indel)
    {
        var sb = new System.Text.StringBuilder();
        for (int i = 0; i + 3 <= dna.Length; i += 3)
        {
            double x = rng.NextDouble();
            if (x < indel / 2) continue;
            sb.Append(rng.NextDouble() < rate ? Codons(rng, 1) : dna.Substring(i, 3));
            if (x > 1 - indel / 2) sb.Append(Codons(rng, rng.Next(1, 4)));
        }

        return sb.ToString();
    }

    [Test]
    public void RandomInputs_NeverThrow_AndKeepFormatInvariants()
    {
        var rng = new Random(20261205);
        int alignments = 0;
        for (int trial = 0; trial < 150; trial++)
        {
            var refs = Enumerable.Range(0, rng.Next(1, 3)).Select(i => ($"r{i}", Codons(rng, rng.Next(20, 90)))).ToList();
            var qrys = new List<(string, string)>();
            for (int qi = 0; qi < rng.Next(1, 3); qi++)
            {
                string src = refs[rng.Next(refs.Count)].Item2;
                int a = rng.Next(0, Math.Max(1, src.Length / 2)) / 3 * 3;
                string seg = Diverge(rng, src[a..], new[] { 0.0, 0.08, 0.2 }[rng.Next(3)], new[] { 0.0, 0.05, 0.1 }[rng.Next(3)]);
                if (rng.Next(3) == 0) seg = Comp(seg);
                if (rng.Next(4) == 0) seg += "N" + Codons(rng, 3);
                qrys.Add(($"q{qi}", seg));
            }

            var o = new PromerOptions
            {
                MinMatch = rng.Next(3, 7), MinCluster = rng.Next(6, 21), MaxGap = rng.Next(5, 31), BreakLength = new[] { 20, 40, 60 }[rng.Next(3)],
                Matrix = rng.Next(1, 4), MaskLength = rng.Next(0, 9), Extend = rng.Next(5) != 0, Optimize = rng.Next(4) != 0,
                MaxMatch = rng.Next(3) == 0,
            };
            IReadOnlyList<PromerAlignment> got = null!;
            Assert.DoesNotThrow(() => got = PromerAlign(refs, qrys, o), $"trial {trial}");
            Assert.That(PromerAlign(refs, qrys, o).Select(x => x.Delta.Count), Is.EqualTo(got.Select(x => x.Delta.Count)), "deterministic");

            // anchors are exact matches of the lower-cased prepro texts
            string refText = string.Concat(FormatPromerPrepro(refs, true, o.MaskLength).Split('\n').Skip(1)).ToLowerInvariant();
            foreach (var a in FindPromerAnchors(refs, qrys, o))
            {
                string qtext = QueryFrameText(qrys.Single(q => q.Item1 == a.Query), a.QueryFrame, o.MaskLength);
                Assert.That(refText.Substring(a.ReferenceStart - 1, a.Length), Is.EqualTo(qtext.Substring(a.QueryStart - 1, a.Length)), $"trial {trial}");
                Assert.That(a.Length, Is.GreaterThanOrEqualTo(o.MinMatch));
            }

            foreach (var al in got)
            {
                var r = refs.Single(x => x.Item1 == al.Reference);
                var q = qrys.Single(x => x.Item1 == al.Query);
                Assert.That(al.ReferenceLength, Is.EqualTo(r.Item2.Length));
                Assert.That(new[] { al.ReferenceStart, al.ReferenceEnd }, Has.All.InRange(1, r.Item2.Length));
                Assert.That(new[] { al.QueryStart, al.QueryEnd }, Has.All.InRange(1, q.Item2.Length));
                int refAa = (Math.Abs(al.ReferenceEnd - al.ReferenceStart) + 1) / 3, qAa = (Math.Abs(al.QueryEnd - al.QueryStart) + 1) / 3;
                Assert.That((Math.Abs(al.ReferenceEnd - al.ReferenceStart) + 1) % 3, Is.Zero);
                Assert.That((Math.Abs(al.QueryEnd - al.QueryStart) + 1) % 3, Is.Zero);
                int pos = al.Delta.Count(d => d > 0), neg = al.Delta.Count(d => d < 0);
                Assert.That(qAa - refAa, Is.EqualTo(neg - pos), $"trial {trial}: delta reconciles the amino-acid spans");

                // Errors recomputed from the translated frames and the delta
                string a = PromerTranslate(r.Item2.ToLowerInvariant(), FrameOf(al.ReferenceStart, al.ReferenceEnd, al.ReferenceLength));
                string b = PromerTranslate(q.Item2.ToLowerInvariant(), FrameOf(al.QueryStart, al.QueryEnd, al.QueryLength));
                int ai = AaStart(al.ReferenceStart, al.ReferenceEnd, al.ReferenceLength) - 1, bi = AaStart(al.QueryStart, al.QueryEnd, al.QueryLength) - 1;
                int errors = 0, remain = refAa;
                foreach (int d in al.Delta)
                {
                    int run = Math.Abs(d) - 1;
                    for (int k = 0; k < run; k++) if (char.ToUpperInvariant(a[ai++]) != char.ToUpperInvariant(b[bi++])) errors++;
                    errors++;
                    remain -= run;
                    if (d > 0) { ai++; remain--; } else bi++;
                }

                for (int k = 0; k < remain; k++) if (char.ToUpperInvariant(a[ai++]) != char.ToUpperInvariant(b[bi++])) errors++;
                Assert.That(al.Errors, Is.EqualTo(errors), $"trial {trial}: Errors");
                Assert.That(al.SimilarityErrors, Is.GreaterThanOrEqualTo(0));
                alignments++;
            }
        }

        Assert.That(alignments, Is.GreaterThan(100));
    }

    private static string QueryFrameText((string, string) q, int frame, int mask)
    {
        string[] blocks = FormatPromerPrepro([q], false, mask).Split('>', StringSplitOptions.RemoveEmptyEntries);
        string block = blocks[frame - 1];
        return string.Concat(block.Split('\n').Skip(1)).ToLowerInvariant();
    }

    /// <summary>Frame 1..6 of a PROMER coordinate pair (show-coords rule).</summary>
    private static int FrameOf(int start, int end, int len)
    {
        bool rev = start > end;
        int s = rev ? len - start + 1 : start;
        return (rev ? 4 : 1) + (s + 2) % 3;
    }

    /// <summary>1-based amino-acid index of the alignment start inside its frame translation.</summary>
    private static int AaStart(int start, int end, int len)
    {
        bool rev = start > end;
        int s = rev ? len - start + 1 : start;
        return (s + 2) / 3;
    }
}
