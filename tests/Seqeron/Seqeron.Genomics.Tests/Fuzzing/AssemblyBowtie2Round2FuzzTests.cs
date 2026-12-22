using System.Text.RegularExpressions;

namespace Seqeron.Genomics.Tests.Fuzzing;

/// <summary>
/// Fuzz tests for the options added in R16-WP4 (ASSEMBLY-COVER-001, F1350-F1359): presets, <c>-i</c> function types, <c>--nofw</c>, <c>--ignore-quals</c>, <c>--n-ceil</c> forms,
/// random FASTQ qualities and the paired-end flag / XS rules on degenerate and random inputs. The search must be deterministic, well formed (the CIGAR consumes the read) or
/// null, and a pair reported as two unpaired alignments carries the mate-strand flag bits and no XS.
/// </summary>
[TestFixture]
public class AssemblyBowtie2Round2FuzzTests
{
    private static readonly Regex CigarOp = new(@"(\d+)([MIDS])", RegexOptions.Compiled);
    private static readonly string[] Presets = ["very-fast", "fast", "sensitive", "very-sensitive"];
    private static readonly string[] Intervals = ["S,1,1.15", "C,6", "L,3,0.1", "G,5,2", "S,0,2.5", "C,1", "L,0,0"];
    private static readonly string[] NCeils = ["L,0,0.15", "3", "C,5", "0,0.5", "S,1,0.5", "G,2"];

    private static string Random(Random rng, int n, string alphabet) => new(Enumerable.Range(0, n).Select(_ => alphabet[rng.Next(alphabet.Length)]).ToArray());

    private static SequenceAssembler.ReadPlacementOptions Options(Random rng, bool local)
    {
        var h = SequenceAssembler.Bowtie2SearchOptions.Preset(Presets[rng.Next(Presets.Length)], local) with
        {
            IntervalFunction = rng.Next(2) == 0 ? null : SequenceAssembler.Bowtie2SearchOptions.ParseInterval(Intervals[rng.Next(Intervals.Length)], local),
            GlobalSeed = (uint)rng.Next(100),
        };
        return (local ? SequenceAssembler.ReadPlacementOptions.Local : SequenceAssembler.ReadPlacementOptions.EndToEnd) with
        {
            Heuristic = h,
            IgnoreQualities = rng.Next(3) == 0,
            NCeil = rng.Next(2) == 0 ? null : SequenceAssembler.BowtieFunction.ParseNCeil(NCeils[rng.Next(NCeils.Length)]),
            MaxMismatchPenalty = rng.Next(3, 9),
            MinMismatchPenalty = rng.Next(1, 3),
        };
    }

    private static void AssertWellFormed(SequenceAssembler.ReadAlignment a, int readLength, int referenceLength)
    {
        int readCols = 0, refCols = 0;
        foreach (Match m in CigarOp.Matches(a.Cigar))
        {
            int n = int.Parse(m.Groups[1].Value);
            if (m.Groups[2].Value is "M" or "I" or "S") readCols += n;
            if (m.Groups[2].Value is "M" or "D") refCols += n;
        }

        Assert.That(readCols, Is.EqualTo(readLength), a.Cigar);
        Assert.That(a.ReferenceEnd - a.Position, Is.EqualTo(refCols), a.Cigar);
        Assert.That(a.Position, Is.GreaterThanOrEqualTo(0));
        Assert.That(a.ReferenceEnd, Is.LessThanOrEqualTo(referenceLength));
    }

    [Test]
    public void AlignRead_RandomOptions_AreDeterministicAndWellFormed()
    {
        var rng = new Random(1350);
        int aligned = 0;
        for (int i = 0; i < 300; i++)
        {
            string reference = Random(rng, rng.Next(60, 500), rng.Next(4) == 0 ? "ACGTN" : "ACGT");
            int len = rng.Next(20, 70);
            string read = reference.Length > len && rng.Next(3) > 0 ? reference.Substring(rng.Next(reference.Length - len), len) : Random(rng, len, "ACGTN");
            if (rng.Next(2) == 0) read = new string(read.Reverse().Select(c => c switch { 'A' => 'T', 'C' => 'G', 'G' => 'C', 'T' => 'A', _ => c }).ToArray());
            string qual = Random(rng, len, "#5?I+0-&");
            bool local = rng.Next(2) == 0;
            var o = Options(rng, local);
            if (rng.Next(4) == 0) o = o with { Heuristic = o.Heuristic! with { NoForward = true } };
            bool rc = rng.Next(5) > 0;
            SequenceAssembler.ReadAlignment? a = null, b = null;
            Assert.DoesNotThrow(() => a = SequenceAssembler.AlignRead(reference, read, o, rc, qual, 33, "f" + i), $"case {i}");
            Assert.DoesNotThrow(() => b = SequenceAssembler.AlignRead(reference, read, o, rc, qual, 33, "f" + i), $"case {i}");
            Assert.That(b, Is.EqualTo(a), $"deterministic {i}");
            if (a is { } x) { AssertWellFormed(x, len, reference.Length); aligned++; }
        }

        Assert.That(aligned, Is.GreaterThan(80));
    }

    [Test]
    public void AlignReadPair_RandomOptions_FlagsAndXsFollowTheKind()
    {
        var rng = new Random(1353);
        int any = 0;
        for (int i = 0; i < 250; i++)
        {
            string reference = Random(rng, rng.Next(400, 900), "ACGT");
            int l1 = rng.Next(30, 60), l2 = rng.Next(30, 60), frag = rng.Next(Math.Max(l1, l2) + 10, 350);
            int st = rng.Next(reference.Length - frag);
            string f = reference.Substring(st, frag);
            string Rc(string s) => new(s.Reverse().Select(c => c switch { 'A' => 'T', 'C' => 'G', 'G' => 'C', _ => 'A' }).ToArray());
            string m1 = f[..l1], m2 = Rc(f[^l2..]);
            switch (rng.Next(4))
            {
                case 0: m1 = Random(rng, l1, "ACGT"); break;       // unalignable first mate (the F1353 shape)
                case 1: m2 = Random(rng, l2, "ACGT"); break;
                case 2: m2 = Rc(m2); break;                         // same strand: not concordant
            }

            var pe = new SequenceAssembler.Bowtie2PairedEndPolicy { Discordant = rng.Next(2) == 0, Mixed = rng.Next(5) > 0, MaxFragment = rng.Next(150, 500) };
            var o = Options(rng, false);
            SequenceAssembler.PairAlignment? r = null;
            Assert.DoesNotThrow(() => r = SequenceAssembler.AlignReadPair(reference, m1, m2, o, pe, "p" + i, "p" + i, Random(rng, l1, "#5?I+0"), Random(rng, l2, "#5?I+0")), $"case {i}");
            if (r is null) continue;
            any++;
            foreach (var m in new[] { r.Mate1, r.Mate2 })
                if (m is { } x)
                {
                    Assert.That(x.SamFlag & 0x1, Is.EqualTo(1));
                    if (r.Kind == SequenceAssembler.PairAlignmentKind.Unpaired) Assert.That(x.XsReported, Is.False);
                    else Assert.That(x.XsReported, Is.True);
                }

            if (r.Kind == SequenceAssembler.PairAlignmentKind.Unpaired && r.Mate1 is { } a && r.Mate2 is { } b)
            {
                Assert.That(a.SamFlag & 0x20, Is.EqualTo(b.Reverse ? 0x20 : 0));
                Assert.That(b.SamFlag & 0x20, Is.EqualTo(a.Reverse ? 0x20 : 0));
            }
        }

        Assert.That(any, Is.GreaterThan(100));
    }
}
