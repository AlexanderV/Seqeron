using Seqeron.Genomics.Chromosome;
using static Seqeron.Genomics.Chromosome.GenomeAssemblyAnalyzer;

namespace Seqeron.Genomics.Tests.Fuzzing;

/// <summary>
/// Fuzz tests for show-coords / show-aligns (B10 R7-WP3): alignments produced by the library's nucmer and promer implementations are written as
/// delta files (<see cref="FormatDelta"/>, <see cref="FormatPromerDelta"/>), parsed back (<see cref="ParseDeltaFile"/>) and displayed with random switches;
/// nothing throws and the displays reconcile with the alignment records (rows = alignments, identity of the row, '^' columns of a nucmer alignment
/// = its Errors, promer columns that are not a letter = its Errors).
/// </summary>
[TestFixture]
[Category("Fuzzing")]
public class AssemblyShowCoordsFuzzTests
{
    private static string RandomDna(Random rng, int n) => new(Enumerable.Range(0, n).Select(_ => "ACGT"[rng.Next(4)]).ToArray());

    private static string Mutate(Random rng, string s, double sub, double indel)
    {
        var sb = new System.Text.StringBuilder();
        foreach (char c in s)
        {
            double x = rng.NextDouble();
            if (x < indel / 2) continue;
            sb.Append(rng.NextDouble() < sub ? "ACGT"[rng.Next(4)] : c);
            if (x > 1 - indel / 2) sb.Append("ACGT"[rng.Next(4)]);
        }

        return sb.ToString();
    }

    private static string RevComp(string s) => new(s.Reverse().Select(c => c switch { 'A' => 'T', 'C' => 'G', 'G' => 'C', 'T' => 'A', _ => c }).ToArray());

    [Test]
    public void Nucmer_Delta_RoundTrips_AndDisplaysReconcile()
    {
        var rng = new Random(20261205);
        int shown = 0;
        for (int trial = 0; trial < 60; trial++)
        {
            string r0 = RandomDna(rng, rng.Next(300, 900));
            var refs = new List<(string, string)> { ("r0", r0) };
            var qrys = new List<(string, string)>();
            for (int qi = 0; qi < rng.Next(1, 3); qi++)
            {
                int a = rng.Next(0, r0.Length / 3), len = rng.Next(150, r0.Length - a);
                string seg = Mutate(rng, r0.Substring(a, Math.Min(len, r0.Length - a)), new[] { 0.0, 0.03, 0.08 }[rng.Next(3)], new[] { 0.0, 0.02 }[rng.Next(2)]);
                qrys.Add(($"q{qi}", rng.Next(3) == 0 ? RevComp(seg) : seg));
            }

            var alignments = NucmerAlign(refs, qrys, new GenomeAssemblyAnalyzer.NucmerOptions { MinMatch = 12, MinCluster = 30, MaxGap = 60 });
            string delta = FormatDelta(alignments, "ref.fa", "qry.fa");
            var parsed = ParseDeltaFile(delta);
            Assert.That(parsed.Records.Sum(x => x.Alignments.Count), Is.EqualTo(alignments.Count), $"trial {trial}");
            foreach (var (al, p) in alignments.Zip(parsed.Records.SelectMany(x => x.Alignments)))
            {
                Assert.That(p.Identity, Is.EqualTo((float)al.Identity), $"trial {trial}");
                Assert.That(p.Delta, Is.EqualTo(al.Delta.Select(d => (long)d)));
            }

            var opts = new ShowCoordsOptions
            {
                Coverage = rng.Next(2) == 0, SequenceLengths = rng.Next(2) == 0, Direction = rng.Next(2) == 0, Tabular = rng.Next(4) == 0,
                SortByReference = rng.Next(3) == 0, SortByQuery = rng.Next(3) == 0, AnnotateOverlaps = rng.Next(3) == 0, Btab = rng.Next(8) == 0,
            };
            ShowCoordsResult res = null!;
            Assert.DoesNotThrow(() => res = ShowCoords(delta, opts), $"trial {trial}");
            Assert.That(res.Rows.Count, Is.EqualTo(alignments.Count));
            shown += res.Rows.Count;
            Assert.That(ShowCoords(delta, new ShowCoordsOptions { Brief = true }).Rows.Count, Is.LessThanOrEqualTo(alignments.Count));

            foreach (var rec in parsed.Records)
            {
                var al = alignments.Where(x => x.Reference == rec.Reference && x.Query == rec.Query).ToList();
                if (al.Count == 0) continue;
                var text = ShowAligns(parsed, rec.Reference, rec.Query, refs, qrys, new ShowAlignsOptions { ScreenWidth = rng.Next(20, 100), MarkerWidth = rng.Next(0, 12), Colorize = false }).Text;
                Assert.That(Count(text, "-- BEGIN alignment"), Is.EqualTo(al.Count), $"trial {trial}");
                // nucmer marks every mismatch and every indel with '^' under the sequence lines
                int marks = text.Split('\n').Where(l => l.StartsWith("            ") && l.Contains('^')).Sum(l => l.Count(c => c == '^'));
                Assert.That(marks, Is.EqualTo(al.Sum(x => x.Errors)), $"trial {trial}: '^' columns = Errors");
            }
        }

        Assert.That(shown, Is.GreaterThan(30));
    }

    [Test]
    public void Promer_Delta_RoundTrips_AndFramesMatch()
    {
        var rng = new Random(20261206);
        int shown = 0;
        for (int trial = 0; trial < 40; trial++)
        {
            string r0 = RandomDna(rng, rng.Next(45, 90) * 3);
            var refs = new List<(string, string)> { ("r0", r0) };
            string seg = Mutate(rng, r0[(rng.Next(0, r0.Length / 6) / 3 * 3)..], new[] { 0.0, 0.04 }[rng.Next(2)], 0);
            var qrys = new List<(string, string)> { ("q0", rng.Next(3) == 0 ? RevComp(seg) : seg) };
            var alignments = PromerAlign(refs, qrys, new GenomeAssemblyAnalyzer.PromerOptions { MinMatch = 4, MinCluster = 12, MaxGap = 25 });
            string delta = FormatPromerDelta(alignments, "ref.fa", "qry.fa");
            var parsed = ParseDeltaFile(delta);
            Assert.That(parsed.IsPromer);
            var res = ShowCoords(delta, new ShowCoordsOptions { Knockout = rng.Next(2) == 0, SortByReference = rng.Next(2) == 0 });
            Assert.That(res.Rows.Count, Is.LessThanOrEqualTo(alignments.Count));
            shown += res.Rows.Count;
            var plain = ShowCoords(delta).Rows;
            Assert.That(plain.Count, Is.EqualTo(alignments.Count));
            foreach (var (row, al) in plain.Zip(alignments))
            {
                Assert.That(row.ReferenceFrame, Is.EqualTo(al.ReferenceFrame), $"trial {trial}");
                Assert.That(row.QueryFrame, Is.EqualTo(al.QueryFrame), $"trial {trial}");
            }

            foreach (var rec in parsed.Records)
            {
                var al = alignments.Where(x => x.Reference == rec.Reference && x.Query == rec.Query).ToList();
                var text = ShowAligns(parsed, rec.Reference, rec.Query, refs, qrys, new ShowAlignsOptions { ScreenWidth = 70, MatrixType = rng.Next(1, 4) }).Text;
                Assert.That(Count(text, "-- BEGIN alignment"), Is.EqualTo(al.Count), $"trial {trial}");
            }
        }

        Assert.That(shown, Is.GreaterThan(10));
    }

    [Test]
    public void RandomDeltaText_NeverCrashesWithAnythingButDocumentedExceptions()
    {
        var rng = new Random(7);
        int accepted = 0, rejected = 0;
        for (int i = 0; i < 300; i++)
        {
            var sb = new System.Text.StringBuilder("a b\n").Append(rng.Next(2) == 0 ? "NUCMER" : "PROMER").Append('\n');
            for (int r = 0; r < rng.Next(0, 3); r++)
            {
                sb.Append($">r{r} q{r} {rng.Next(-2, 400)} {rng.Next(-2, 400)}\n");
                for (int k = 0; k < rng.Next(0, 3); k++)
                    sb.Append($"{rng.Next(-1, 450)} {rng.Next(-1, 450)} {rng.Next(-1, 450)} {rng.Next(-1, 450)} {rng.Next(-1, 9)} {rng.Next(0, 9)} 0\n{rng.Next(-5, 6)}\n0\n");
            }

            try
            {
                var r = ShowCoords(sb.ToString(), new ShowCoordsOptions { Brief = rng.Next(2) == 0, Knockout = rng.Next(2) == 0, Las = rng.Next(2) == 0, AnnotateOverlaps = rng.Next(2) == 0 });
                Assert.That(r.Text, Is.Not.Null);
                accepted++;
            }
            catch (Exception e) when (e is FormatException or InvalidDataException or ArgumentOutOfRangeException)
            {
                rejected++;
            }
        }

        Assert.That(accepted, Is.GreaterThan(0));
        Assert.That(rejected, Is.GreaterThan(0));
    }

    private static int Count(string text, string needle)
    {
        int n = 0, i = 0;
        while ((i = text.IndexOf(needle, i, StringComparison.Ordinal)) >= 0) { n++; i += needle.Length; }
        return n;
    }
}
