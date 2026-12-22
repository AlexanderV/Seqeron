using System.Text.RegularExpressions;

namespace Seqeron.Genomics.Tests.Fuzzing;

/// <summary>
/// Fuzz tests for the Bowtie 2 checkpointed backtrace of reads of 2000+ bases (ASSEMBLY-COVER-001, R9-WP2): random mutated reads, N runs, every checkpoint
/// interval 2^1..2^6, square and triangular mini-fills, end-to-end and --local, must resolve to a well-formed alignment (CIGAR consumes the read including soft clips,
/// the span equals the M and D columns, the reported score is the score of the CIGAR recomputed column by column) or to null, never to an exception, a hang
/// or an index error inside the mini-fills.
/// </summary>
[TestFixture]
public class AssemblyBowtie2CheckpointFuzzTests
{
    private static readonly Regex CigarOp = new(@"(\d+)([MIDS])", RegexOptions.Compiled);

    private static string Random(Random rng, int n) => new(Enumerable.Range(0, n).Select(_ => "ACGT"[rng.Next(4)]).ToArray());

    private static string ReverseComplement(string s) =>
        new(s.Reverse().Select(c => c switch { 'A' => 'T', 'C' => 'G', 'G' => 'C', 'T' => 'A', _ => 'N' }).ToArray());

    private static bool Unambiguous(char c) => c is 'A' or 'C' or 'G' or 'T';

    private static int Recompute(string read, bool reverse, string reference, int position, string cigar, int match)
    {
        string oriented = reverse ? ReverseComplement(read) : read;
        int r = 0, f = position, score = 0;
        foreach (Match m in CigarOp.Matches(cigar))
        {
            int n = int.Parse(m.Groups[1].Value);
            switch (m.Groups[2].Value)
            {
                case "S": r += n; break;
                case "M":
                    for (int k = 0; k < n; k++, r++, f++)
                        score += !Unambiguous(oriented[r]) || !Unambiguous(reference[f]) ? -1 : oriented[r] == reference[f] ? match : -6;
                    break;
                case "I": score -= 5 + 3 * n; r += n; break;
                case "D": score -= 5 + 3 * n; f += n; break;
            }
        }

        return score;
    }

    private static string Mutate(Random rng, string source, int mismatches, int indels)
    {
        var s = new List<char>(source);
        for (int k = 0; k < mismatches; k++) s[rng.Next(s.Count)] = "ACGT"[rng.Next(4)];
        for (int k = 0; k < indels; k++)
        {
            int at = rng.Next(10, s.Count - 10);
            if (rng.Next(2) == 0) s.Insert(at, "ACGT"[rng.Next(4)]);
            else s.RemoveAt(at);
        }

        return new string(s.ToArray());
    }

    [Test]
    public void AlignRead_CheckpointedBacktrace_RandomLongReads_AreWellFormed_EveryIntervalAndMiniFillShape()
    {
        var rng = new Random(20269);
        int aligned = 0, total = 0;
        for (int i = 0; i < 48; i++)
        {
            bool local = i % 2 == 1;
            bool tri = i % 4 >= 2;
            int pow2 = 1 + i % 6;
            var options = new SequenceAssembler.ReadPlacementOptions
            {
                Mode = local ? SequenceAssembler.PlacementMode.Local : SequenceAssembler.PlacementMode.EndToEnd,
                Heuristic = new SequenceAssembler.Bowtie2SearchOptions { CheckpointPow2 = pow2, CheckpointTriangles = tri },
            };
            string reference = Random(rng, rng.Next(2300, 3600));
            int len = rng.Next(2000, 2200);
            string core = Mutate(rng, reference.Substring(rng.Next(reference.Length - len - 20), len), rng.Next(0, 25), rng.Next(0, 4));
            string read = local ? Random(rng, rng.Next(0, 40)) + core + Random(rng, rng.Next(0, 40)) : core;
            if (rng.Next(5) == 0)
            {
                var c = read.ToCharArray();
                int nCount = rng.Next(1, 6);
                for (int k = 0; k < nCount; k++)
                {
                    c[rng.Next(c.Length)] = 'N';
                }

                read = new string(c);
            }
            if (rng.Next(2) == 0) read = ReverseComplement(read);
            total++;
            SequenceAssembler.ReadAlignment? a = null;
            Assert.DoesNotThrow(() => a = SequenceAssembler.AlignRead(reference, read, options, true, null, 33, "cf" + i), $"case {i} local {local} tri {tri} pow2 {pow2}");
            if (a is not { } x) continue;
            aligned++;
            int readCols = 0, refCols = 0;
            foreach (Match m in CigarOp.Matches(x.Cigar))
            {
                int n = int.Parse(m.Groups[1].Value);
                if (m.Groups[2].Value is "M" or "I" or "S") readCols += n;
                if (m.Groups[2].Value is "M" or "D") refCols += n;
            }

            Assert.That(readCols, Is.EqualTo(read.Length), $"case {i}: {x.Cigar}");
            Assert.That(x.ReferenceEnd - x.Position, Is.EqualTo(refCols), $"case {i}");
            Assert.That(x.Position, Is.GreaterThanOrEqualTo(0));
            Assert.That(x.ReferenceEnd, Is.LessThanOrEqualTo(reference.Length));
            Assert.That(x.Cigar, Does.Not.Match(@"(^|[^0-9])0[MIDS]"), "no zero-length operation");
            Assert.That(Recompute(read, x.Reverse, reference, x.Position, x.Cigar, local ? 2 : 0), Is.EqualTo(x.Score), $"case {i} local {local} tri {tri} pow2 {pow2}: {x.Cigar}");
        }

        Assert.That(aligned, Is.GreaterThan(total / 2), $"aligned {aligned}/{total}");
    }
}
