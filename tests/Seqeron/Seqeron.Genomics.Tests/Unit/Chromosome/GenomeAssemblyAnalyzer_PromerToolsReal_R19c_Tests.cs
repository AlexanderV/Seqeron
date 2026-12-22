using System.Globalization;
using System.Text.Json;
using static Seqeron.Genomics.Chromosome.GenomeAssemblyAnalyzer;

namespace Seqeron.Genomics.Tests.Unit.Chromosome;

/// <summary>
/// ASSEMBLY-COMPARE-001 (B10 R19c, F1670-F1689; R20b, F1870-F1879: show-snps / show-aligns of promer deltas, show-tiling, fresh held-out corpora): real MUMmer 3.23 (apt <c>mummer</c>) on the deltas of the real <c>promer</c> (diverged coding-like sequence, 6-frame translation, reverse-complemented queries, codon indels, several
/// references / queries; 100 cases: 3989 show-coords, 1200 show-snps, 512 show-aligns and 3700 show-tiling runs) and the <c>show-tiling</c> corpus (160 nucmer cases of contigs, 37 option sets each). Oracle: tools/review/oracles/B10/mummer_r19c_real_oracle.py. The replay code is that of
/// <see cref="GenomeAssemblyAnalyzer_MummerSuiteReal_R16WP3_Tests"/>.
/// </summary>
[TestFixture]
public class GenomeAssemblyAnalyzer_PromerToolsReal_R19c_Tests
{
    private const string Corpus = "mummer_r19c_promertools_real_oracle.jsonl";

    [Test]
    public void Corpora_HaveTheDocumentedShape()
    {
        var promer = OracleData.ReadRows(Corpus);
        var tiling = OracleData.ReadRows("mummer_r19c_tiling_real_oracle.jsonl");
        Assert.Multiple(() =>
        {
            Assert.That(promer, Has.Count.EqualTo(100));
            Assert.That(promer.Count(r => r.GetProperty("delta").GetString()!.StartsWith("reference.fa query.fa\nPROMER\n")), Is.EqualTo(100));
            Assert.That(promer.Sum(r => r.GetProperty("coords").GetArrayLength()), Is.GreaterThan(3500));
            Assert.That(promer.Sum(r => r.GetProperty("snps").GetArrayLength()), Is.GreaterThan(1000));
            Assert.That(promer.Sum(r => r.GetProperty("aligns").GetArrayLength()), Is.GreaterThan(300));
            Assert.That(promer.Sum(r => r.GetProperty("tiling").GetArrayLength()), Is.GreaterThan(3500));
            Assert.That(tiling, Has.Count.EqualTo(160));
            Assert.That(tiling.Sum(r => r.GetProperty("tiling").GetArrayLength()), Is.GreaterThan(5900));
            Assert.That(tiling.All(r => r.GetProperty("tiling").EnumerateArray().All(t => t.GetProperty("rc").GetInt32() == 0)), Is.True, "show-tiling accepts every option set of the matrix");
        });
    }

    /// <summary>F1670: show-coords on promer deltas (frames, protein coordinates, -k knockout, -c, -l, -T, -H, -B, -d, -b, -o, -r, -q, -I, -L) equals the real show-coords on every run.</summary>
    [Test]
    public void ShowCoords_OnPromerDeltas_MatchesRealBinary()
    {
        var (texts, withRows) = GenomeAssemblyAnalyzer_MummerSuiteReal_R16WP3_Tests.ReplayShowCoords(Corpus);
        Assert.That(texts, Is.GreaterThan(3500));
        Assert.That(withRows, Is.GreaterThan(1500));
    }

    /// <summary>F1671: show-snps on promer deltas (amino acid substitutions, frames, -r -q -C -I -l -T -H -x) equals the real show-snps on every run.</summary>
    [Test]
    public void ShowSnps_OnPromerDeltas_MatchesRealBinary()
    {
        var (texts, records) = GenomeAssemblyAnalyzer_MummerSuiteReal_R16WP3_Tests.ReplayShowSnps(Corpus);
        Assert.That(texts, Is.GreaterThan(1000));
        Assert.That(records, Is.GreaterThan(1000));
    }

    /// <summary>F1672: show-aligns on promer deltas (amino acid alignment, BLOSUM45/62/80 match line) equals the real show-aligns on every run.</summary>
    [Test]
    public void ShowAligns_OnPromerDeltas_MatchesRealBinary()
    {
        var (texts, ok) = GenomeAssemblyAnalyzer_MummerSuiteReal_R16WP3_Tests.ReplayShowAligns(Corpus);
        Assert.That(texts, Is.GreaterThan(300));
        Assert.That(ok, Is.GreaterThan(200));
    }

    private static ShowTilingOptions TilingArgs(IReadOnlyList<string> args, out string? pseudo, out string? tigr, out string? unusable)
    {
        pseudo = tigr = unusable = null;
        var o = new ShowTilingOptions();
        var queue = new Queue<string>(args);
        while (queue.Count > 0)
        {
            string a = queue.Dequeue();
            switch (a)
            {
                case "-a": o = o with { PrintAlignments = true }; break;
                case "-c": o = o with { Circular = true }; break;
                case "-x": o = o with { PrintXml = true, CommandLine = "show-tiling " + string.Join(' ', args) + " out.delta" }; break;
                case "-g": o = o with { MaxGap = long.Parse(queue.Dequeue(), CultureInfo.InvariantCulture) }; break;
                case "-i": o = o with { MinIdentity = double.Parse(queue.Dequeue(), CultureInfo.InvariantCulture) }; break;
                case "-l": o = o with { MinContigLength = long.Parse(queue.Dequeue(), CultureInfo.InvariantCulture) }; break;
                case "-v": o = o with { MinCoverage = double.Parse(queue.Dequeue(), CultureInfo.InvariantCulture) }; break;
                case "-V": o = o with { MinCoverageDifference = double.Parse(queue.Dequeue(), CultureInfo.InvariantCulture) }; break;
                case "-R": o = o with { RandomSeed = 0 }; break;
                case "-p": pseudo = queue.Dequeue(); break;
                case "-t": tigr = queue.Dequeue(); break;
                case "-u": unusable = queue.Dequeue(); break;
                default: throw new ArgumentException("unknown show-tiling argument " + a);
            }
        }

        return o;
    }

    private static string WithoutDate(string xml) => System.Text.RegularExpressions.Regex.Replace(xml, "        DATE = \"[^\"]*\"", "        DATE = \"\"");

    /// <summary>Replays the show-tiling runs of a corpus (stdout and the -p / -t / -u files); returns the number of runs and of runs that placed a contig.</summary>
    internal static (int Runs, int WithTiles) ReplayShowTiling(string corpus)
    {
        var fails = new List<string>();
        int runs = 0, withTiles = 0;
        foreach (var (row, i) in OracleData.ReadRows(corpus).Select((r, i) => (r, i)))
        {
            var qrys = GenomeAssemblyAnalyzer_MummerSuiteReal_R16WP3_Tests.Recs(row.GetProperty("qrys"));
            var delta = ParseDeltaFile(row.GetProperty("delta").GetString()!);
            foreach (var run in row.GetProperty("tiling").EnumerateArray())
            {
                var args = run.GetProperty("args").EnumerateArray().Select(a => a.GetString()!).ToList();
                var o = TilingArgs(args, out string? p, out string? t, out string? u);
                var got = ShowTiling(delta, p is null ? null : qrys, o);
                var files = run.GetProperty("files");
                string? Expected(string name) => files.GetProperty(name).ValueKind == JsonValueKind.Null ? null : files.GetProperty(name).GetString();
                string expOut = run.GetProperty("out").GetString()!;
                string gotOut = got.Text;
                if (o.PrintXml) { expOut = WithoutDate(expOut); gotOut = WithoutDate(gotOut); }
                runs++;
                if (got.Tiles.Count > 0) withTiles++;
                bool ok = gotOut == expOut
                    && (p is null || got.PseudoMolecule == Expected("pseudo.fa"))
                    && (t is null || got.ContigList == Expected("tigr.txt"))
                    && (u is null || got.Unusable == Expected("unusable.txt"));
                if (!ok)
                    fails.Add($"case {i} args {string.Join(' ', args)}\nexpected:\n{expOut}\ngot:\n{gotOut}\nfiles p/t/u: {p is null || got.PseudoMolecule == Expected("pseudo.fa")} {t is null || got.ContigList == Expected("tigr.txt")} {u is null || got.Unusable == Expected("unusable.txt")}"
                        + (t is not null && got.ContigList != Expected("tigr.txt") ? $"\n-t expected:\n{Expected("tigr.txt")}\ngot:\n{got.ContigList}" : "")
                        + (u is not null && got.Unusable != Expected("unusable.txt") ? $"\n-u expected:\n{Expected("unusable.txt")}\ngot:\n{got.Unusable}" : "")
                        + (p is not null && got.PseudoMolecule != Expected("pseudo.fa") ? $"\n-p expected:\n{Expected("pseudo.fa")}\ngot:\n{got.PseudoMolecule}" : ""));
            }
        }

        Assert.That(fails, Is.Empty, $"show-tiling: {fails.Count} mismatches of {runs}, first: " + string.Join("\n---\n", fails.Take(2)));
        return (runs, withTiles);
    }

    /// <summary>F1673: show-tiling on the real nucmer deltas of contigs (5920 runs: -a -c -x -g -i -l -v -V and the -p / -t / -u files) equals the real binary.</summary>
    [Test]
    public void ShowTiling_OnNucmerDeltas_MatchesRealBinary()
    {
        var (runs, withTiles) = ReplayShowTiling("mummer_r19c_tiling_real_oracle.jsonl");
        Assert.That(runs, Is.GreaterThan(5900));
        Assert.That(withTiles, Is.GreaterThan(4000));
    }

    /// <summary>F1673: show-tiling on the real promer deltas (3700 runs; syntenic-extent coverage, unlimited -g) equals the real binary.</summary>
    [Test]
    public void ShowTiling_OnPromerDeltas_MatchesRealBinary()
    {
        var (runs, withTiles) = ReplayShowTiling(Corpus);
        Assert.That(runs, Is.GreaterThan(3600));
        Assert.That(withTiles, Is.GreaterThan(500));
    }

    /// <summary>
    /// R20b: fresh real runs that were never used to fit the port (oracle seeds 2001 / 2002: 300 nucmer cases of contigs, 120 promer cases; mummer 3.23 from apt): show-tiling on both,
    /// and show-coords / show-snps / show-aligns on the promer deltas equal the real binary.
    /// </summary>
    [Test]
    public void FreshRealRuns_R20b_MatchRealBinary()
    {
        var (tilingRuns, tilingWith) = ReplayShowTiling("mummer_r20b_tiling_real_oracle.jsonl");
        var (promerRuns, promerWith) = ReplayShowTiling("mummer_r20b_promertools_real_oracle.jsonl");
        var (coords, _) = GenomeAssemblyAnalyzer_MummerSuiteReal_R16WP3_Tests.ReplayShowCoords("mummer_r20b_promertools_real_oracle.jsonl");
        var (snps, snpRecords) = GenomeAssemblyAnalyzer_MummerSuiteReal_R16WP3_Tests.ReplayShowSnps("mummer_r20b_promertools_real_oracle.jsonl");
        var (aligns, alignsOk) = GenomeAssemblyAnalyzer_MummerSuiteReal_R16WP3_Tests.ReplayShowAligns("mummer_r20b_promertools_real_oracle.jsonl");
        Assert.Multiple(() =>
        {
            Assert.That((tilingRuns, tilingWith > 8000), Is.EqualTo((11100, true)));
            Assert.That((promerRuns, promerWith > 1000), Is.EqualTo((4440, true)));
            Assert.That(coords, Is.GreaterThan(4000));
            Assert.That(snps, Is.GreaterThan(1300));
            Assert.That(snpRecords, Is.GreaterThan(1000));
            Assert.That(aligns, Is.GreaterThan(300));
            Assert.That(alignsOk, Is.GreaterThan(200));
        });
    }

    /// <summary>
    /// F1873: <c>show-tiling -R</c> seeds the C generator with <c>srand(time(NULL))</c>. Each recorded real run carries the wall-clock seconds [t0, t1] around the process; the glibc generator of the port with
    /// the seed of one of those seconds reproduces the stdout, the -p and the -t file (240 real runs over 60 nucmer --maxmatch cases with repeated reference segments and contigs matching several copies).
    /// </summary>
    [Test]
    public void ShowTiling_RandomRepeats_ReproducesTheRealRun_ForTheSeedOfItsStartSecond()
    {
        int runs = 0, seedMatters = 0;
        foreach (var (row, i) in OracleData.ReadRows("mummer_r20b_random_real_oracle.jsonl").Select((r, i) => (r, i)))
        {
            var qrys = GenomeAssemblyAnalyzer_MummerSuiteReal_R16WP3_Tests.Recs(row.GetProperty("qrys"));
            var delta = ParseDeltaFile(row.GetProperty("delta").GetString()!);
            foreach (var run in row.GetProperty("runs").EnumerateArray())
            {
                var args = run.GetProperty("args").EnumerateArray().Select(a => a.GetString()!).ToList();
                var o = TilingArgs(args, out _, out _, out _);
                string expected = run.GetProperty("out").GetString()!;
                string? expPseudo = run.GetProperty("files").GetProperty("pseudo.fa").GetString();
                string? expTigr = run.GetProperty("files").GetProperty("tigr.txt").GetString();
                bool matched = false;
                bool farDiffers = false;
                for (long t = run.GetProperty("t0").GetInt64(); t <= run.GetProperty("t1").GetInt64() + 1; t++)
                {
                    var got = ShowTiling(delta, qrys, o with { RandomSeed = (uint)t });
                    matched |= got.Text == expected && got.PseudoMolecule == expPseudo && got.ContigList == expTigr;
                }

                Assert.That(matched, Is.True, $"case {i} args {string.Join(' ', args)}");
                for (int k = 1; k <= 60; k++)
                    farDiffers |= ShowTiling(delta, qrys, o with { RandomSeed = (uint)(run.GetProperty("t0").GetInt64() + k * 997) }).Text != expected;
                runs++;
                if (farDiffers) seedMatters++;
            }
        }

        Assert.That(runs, Is.EqualTo(240));
        Assert.That(seedMatters, Is.GreaterThan(30), "runs whose output changes with the seed (the other seeds do not reproduce the real run)");
    }

    [Test]
    public void ShowTiling_Corpus_FollowsTheDocumentedPlacementRule_OfTheDefaultOutput()
    {
        // default output, one aligned contig per line: start = S1 - (Q1 - 1) (reverse: S1 - (len - Q1')), end = start + len - 1, gap = next start - end - 1 (last: reference length - end), coverage = aligned / len
        int checkedLines = 0;
        foreach (var row in OracleData.ReadRows("mummer_r19c_tiling_real_oracle.jsonl"))
        {
            var run = row.GetProperty("tiling").EnumerateArray().First(t => t.GetProperty("args").EnumerateArray().All(a => a.GetString() is "-p" or "-t" or "-u" or "pseudo.fa" or "tigr.txt" or "unusable.txt"));
            var lines = run.GetProperty("out").GetString()!.Split('\n', StringSplitOptions.RemoveEmptyEntries);
            var tiles = new List<(string Ref, long Start, long End, long Gap, long Len, string Id)>();
            string refId = "";
            foreach (var line in lines)
            {
                if (line.StartsWith('>'))
                {
                    refId = line[1..].Split(' ')[0];
                    continue;
                }

                var f = line.Split('\t');
                tiles.Add((refId, long.Parse(f[0]), long.Parse(f[1]), long.Parse(f[2]), long.Parse(f[3]), f[7]));
            }

            foreach (var group in tiles.GroupBy(t => t.Ref))
            {
                var ordered = group.ToList();
                for (int i = 0; i + 1 < ordered.Count; i++)
                    Assert.That(ordered[i].Gap, Is.EqualTo(ordered[i + 1].Start - ordered[i].End - 1), $"{group.Key} {ordered[i].Id}");
                foreach (var t in ordered)
                {
                    Assert.That(t.End - t.Start + 1, Is.EqualTo(t.Len), $"{t.Id}: a tile spans the whole contig");
                    checkedLines++;
                }
            }
        }

        Assert.That(checkedLines, Is.GreaterThan(1000));
    }
}
