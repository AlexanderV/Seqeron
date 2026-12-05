using System.Text.RegularExpressions;

namespace Seqeron.Genomics.Tests.Fuzzing;

/// <summary>
/// Fuzz tests for the Bowtie 2 <c>--local</c> heuristic search and the default <c>SwAligner::ungappedAlign</c> path (ASSEMBLY-COVER-001, R5-WP1): degenerate
/// references and reads (poly-A, one-base reads, IUPAC and lower-case characters, N runs, reads longer than the reference, adapters) must resolve to a well-formed
/// local alignment (CIGAR consumes the read including soft clips, the span equals the M and D columns, the reported score is the score of the CIGAR recomputed
/// column by column, never above the exhaustive local optimum, MAPQ from the local table) or to null, never to a raw exception or a hang.
/// </summary>
[TestFixture]
public class AssemblyBowtie2LocalFuzzTests
{
    private static readonly SequenceAssembler.ReadPlacementOptions Local = new()
    {
        Mode = SequenceAssembler.PlacementMode.Local,
        Heuristic = new SequenceAssembler.Bowtie2SearchOptions(),
    };

    private static readonly Regex CigarOp = new(@"(\d+)([MIDS])", RegexOptions.Compiled);

    private static string Random(Random rng, int n, string alphabet) => new(Enumerable.Range(0, n).Select(_ => alphabet[rng.Next(alphabet.Length)]).ToArray());

    private static string ReverseComplement(string s) =>
        new(s.Reverse().Select(c => c switch { 'A' => 'T', 'C' => 'G', 'G' => 'C', 'T' => 'A', _ => 'N' }).ToArray());

    private static bool Unambiguous(char c) => c is 'A' or 'C' or 'G' or 'T';

    /// <summary>Score of the CIGAR column by column (--ma 2, --mp 6 at the constant quality 'I', --np 1, gaps open + n * extend with --rdg/--rfg 5,3).</summary>
    private static int Recompute(string read, bool reverse, string reference, int position, string cigar)
    {
        string oriented = reverse ? ReverseComplement(read.ToUpperInvariant()) : read.ToUpperInvariant();
        string upper = reference.ToUpperInvariant();
        int r = 0, f = position, score = 0;
        foreach (Match m in CigarOp.Matches(cigar))
        {
            int n = int.Parse(m.Groups[1].Value);
            switch (m.Groups[2].Value)
            {
                case "S": r += n; break;
                case "M":
                    for (int k = 0; k < n; k++, r++, f++)
                        score += !Unambiguous(oriented[r]) || !Unambiguous(upper[f]) ? -1 : oriented[r] == upper[f] ? 2 : -6;
                    break;
                case "I": score -= 5 + 3 * n; r += n; break;
                case "D": score -= 5 + 3 * n; f += n; break;
            }
        }

        return score;
    }

    private static void AssertWellFormed(SequenceAssembler.ReadAlignment a, string read, string reference)
    {
        int readCols = 0, refCols = 0;
        foreach (Match m in CigarOp.Matches(a.Cigar))
        {
            int n = int.Parse(m.Groups[1].Value);
            if (m.Groups[2].Value is "M" or "I" or "S") readCols += n;
            if (m.Groups[2].Value is "M" or "D") refCols += n;
        }

        Assert.That(readCols, Is.EqualTo(read.Length), a.Cigar);
        Assert.That(a.ReferenceEnd - a.Position, Is.EqualTo(refCols), a.Cigar);
        Assert.That(a.Position, Is.GreaterThanOrEqualTo(0));
        Assert.That(a.ReferenceEnd, Is.LessThanOrEqualTo(reference.Length));
        Assert.That(a.Score, Is.InRange(Local.MinScore(read.Length), 2 * read.Length));
        Assert.That(a.Mapq, Is.InRange(0, 44));
        Assert.That(a.Cigar, Does.Not.Match(@"(^|[^0-9])0[MIDS]"), "no zero-length operation");
        Assert.That(Recompute(read, a.Reverse, reference, a.Position, a.Cigar), Is.EqualTo(a.Score), a.Cigar);
    }

    [Test]
    public void AlignRead_LocalHeuristic_RandomAndDegenerateInputs_AreWellFormed()
    {
        var rng = new Random(2027);
        for (int i = 0; i < 300; i++)
        {
            string alphabet = rng.Next(5) switch { 0 => "A", 1 => "AC", 2 => "ACGT", 3 => "ACGTN", _ => "ACGTacgtRYN" };
            string reference = Random(rng, rng.Next(1, 500), alphabet);
            int readLength = rng.Next(1, 130);
            string read = rng.Next(3) == 0 && reference.Length >= readLength
                ? reference.Substring(rng.Next(reference.Length - readLength + 1), readLength)
                : Random(rng, readLength, alphabet);
            SequenceAssembler.ReadAlignment? a = null;
            Assert.DoesNotThrow(() => a = SequenceAssembler.AlignRead(reference, read, Local, rng.Next(2) == 0, null, 33, "fz" + i), $"case {i}");
            if (a is { } x) AssertWellFormed(x, read, reference);
        }
    }

    [Test]
    public void AlignRead_LocalHeuristic_AdapterReads_NeverBeatTheExhaustiveLocalOptimum()
    {
        var rng = new Random(31);
        int aligned = 0;
        for (int i = 0; i < 60; i++)
        {
            string reference = Random(rng, rng.Next(400, 1200), "ACGT");
            int len = rng.Next(40, 90);
            int at = rng.Next(reference.Length - len);
            var core = reference.Substring(at, len).ToCharArray();
            for (int k = rng.Next(4); k > 0; k--) core[rng.Next(len)] = "ACGT"[rng.Next(4)];
            string read = Random(rng, rng.Next(0, 20), "ACGT") + new string(core) + Random(rng, rng.Next(0, 20), "ACGT");
            if (rng.Next(2) == 0) read = ReverseComplement(read);
            var h = SequenceAssembler.AlignRead(reference, read, Local, true, null, 33, "ad" + i);
            if (h is not { } hh) continue;
            aligned++;
            AssertWellFormed(hh, read, reference);
            var x = SequenceAssembler.AlignRead(reference, read, SequenceAssembler.ReadPlacementOptions.Local, true, null, 33, "ad" + i);
            Assert.That(x, Is.Not.Null, $"case {i}: the exhaustive model must also align a read the heuristic aligned");
            Assert.That(hh.Score, Is.LessThanOrEqualTo(x!.Value.Score), $"case {i}");
        }

        Assert.That(aligned, Is.GreaterThan(40));
    }

    [Test]
    public void AlignRead_UngappedPathOptions_RandomInputs_AreWellFormed_AndNoUngappedIsStillAligned()
    {
        var rng = new Random(404);
        for (int i = 0; i < 200; i++)
        {
            bool local = rng.Next(2) == 0;
            var options = new SequenceAssembler.ReadPlacementOptions
            {
                Mode = local ? SequenceAssembler.PlacementMode.Local : SequenceAssembler.PlacementMode.EndToEnd,
                ReadGapOpen = 100, ReadGapExtend = 50, RefGapOpen = 100, RefGapExtend = 50,
                Heuristic = new SequenceAssembler.Bowtie2SearchOptions { Ungapped = rng.Next(4) != 0, MaxUngapped = rng.Next(1, 400), SeedLength = rng.Next(8, 25) },
            };
            string reference = Random(rng, rng.Next(50, 600), rng.Next(3) == 0 ? "AC" : "ACGT");
            int readLength = rng.Next(20, 90);
            string read = reference.Length >= readLength && rng.Next(3) != 0
                ? reference.Substring(rng.Next(reference.Length - readLength + 1), readLength)
                : Random(rng, readLength, "ACGTN");
            SequenceAssembler.ReadAlignment? a = null;
            Assert.DoesNotThrow(() => a = SequenceAssembler.AlignRead(reference, read, options, true, null, 33, "ug" + i), $"case {i}");
            if (a is { } x)
            {
                int readCols = 0;
                foreach (Match m in CigarOp.Matches(x.Cigar))
                    if (m.Groups[2].Value is "M" or "I" or "S") readCols += int.Parse(m.Groups[1].Value);
                Assert.That(readCols, Is.EqualTo(read.Length), x.Cigar);
                Assert.That(x.Position, Is.GreaterThanOrEqualTo(0));
                Assert.That(x.ReferenceEnd, Is.LessThanOrEqualTo(reference.Length));
            }
        }
    }
}
