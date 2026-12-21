using System.Text.Json;
using static Seqeron.Genomics.Chromosome.GenomeAssemblyAnalyzer;

namespace Seqeron.Genomics.Tests.Unit.Chromosome;

/// <summary>
/// ASSEMBLY-COMPARE-001 (B10 R19c, F1670-F1689): real MUMmer 3.23 (apt <c>mummer</c>) on the deltas of the real <c>promer</c> (diverged coding-like sequence, 6-frame translation, reverse-complemented queries, codon indels, several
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

    /// <summary>F1671 (OPEN, DOABLE): the real show-snps reports the amino acid substitutions of a promer delta (<c>[P1] [SUB] [P2] | [BUFF] [DIST] | [R] [Q] | [FRM]</c>); the port models nucleotide deltas only and refuses a PROMER delta.</summary>
    [Test]
    public void ShowSnps_OnPromerDeltas_IsNotModelled_OpenDifference()
    {
        var row = OracleData.ReadRows(Corpus).First(r => r.GetProperty("delta").GetString()!.Contains("\n>") && r.GetProperty("snps")[0].GetProperty("out").GetString()!.Contains("[SUB]"));
        Assert.That(row.GetProperty("snps")[0].GetProperty("out").GetString(), Does.Contain("[FRM]"));
        var records = GenomeAssemblyAnalyzer_MummerSuiteReal_R16WP3_Tests.Recs(row.GetProperty("refs"));
        var queries = GenomeAssemblyAnalyzer_MummerSuiteReal_R16WP3_Tests.Recs(row.GetProperty("qrys"));
        var alignments = GenomeAssemblyAnalyzer_MummerSuiteReal_R16WP3_Tests.FromDelta(ParseDeltaFile(row.GetProperty("delta").GetString()!));
        Assert.Throws<ArgumentException>(() => ShowSnps(alignments, records, queries, new ShowSnpsOptions()));
    }

    /// <summary>F1672 (OPEN, DOABLE): the real show-aligns prints the amino acid alignment of a promer delta with the BLOSUM62 match line ('+' for positive); the port prints nucleotide alignments only.</summary>
    [Test]
    public void ShowAligns_OnPromerDeltas_IsNotModelled_OpenDifference()
    {
        var row = OracleData.ReadRows(Corpus).First(r => r.GetProperty("aligns").EnumerateArray().Any(a => a.GetProperty("rc").GetInt32() == 0 && a.GetProperty("out").GetString()!.Contains("-- BEGIN alignment")));
        var run = row.GetProperty("aligns").EnumerateArray().First(a => a.GetProperty("rc").GetInt32() == 0 && a.GetProperty("out").GetString()!.Contains("-- BEGIN alignment"));
        string expected = run.GetProperty("out").GetString()!;
        Assert.That(expected, Does.Contain("BEGIN alignment ["));
        var refs = GenomeAssemblyAnalyzer_MummerSuiteReal_R16WP3_Tests.Recs(row.GetProperty("refs"));
        var qrys = GenomeAssemblyAnalyzer_MummerSuiteReal_R16WP3_Tests.Recs(row.GetProperty("qrys"));
        string? got = null;
        try
        {
            got = ShowAligns(row.GetProperty("delta").GetString()!, run.GetProperty("ref").GetString()!, run.GetProperty("qry").GetString()!, refs, qrys, new ShowAlignsOptions { Mummer323Layout = true }).Text;
        }
        catch (ArgumentException)
        {
            // a refusal is also "not modelled"
        }

        Assert.That(got, Is.Not.EqualTo(expected));
    }

    /// <summary>F1673 (OPEN, DOABLE): <c>show-tiling</c> is not in the port; the real outputs of 160 nucmer cases and 100 promer cases (23 + 14 option sets each; -a, -c, -g, -i, -l, -v, -V, -x, -p, -t, -u) are frozen for it. Facts read from them are in the hand-off
    /// document docs/Validation/review-2026-09/B10-R19c-show-tiling-handoff.md.</summary>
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
