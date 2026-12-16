// B10 R10-WP11 (F900-F909): the Tandem Repeats Finder port against the REAL trf 4.09.1 binary (apt package trf 4.09.1-6, `trf file M X D PM PI Minscore MaxPeriod -h -d`).
// Oracle: tools/review/oracles/B10/trf_real_oracle.py. Frozen: trf_real_oracle.jsonl, 240 sequences (160 arrays with 1-60 base units and 0-25 % divergence under
// seven parameter sets, plus 80 with N runs, lowercase, units up to 300 bases, MaxPeriod up to 2000) and the data rows of the real .dat output. The port is TRF 4.10.0; the rows
// (indices, period, copies, consensus size, %matches, %indels, score, base composition, entropy, consensus, repeat text) must be identical.

using System.Reflection;
using System.Text.Json;

namespace Seqeron.Genomics.Tests.Unit.Chromosome;

[TestFixture]
public class GenomeAssemblyAnalyzer_TrfRealBinary_R10WP11_Tests
{
    private static IEnumerable<(string Name, string Seq, int[] P, List<string> Rows)> Cases()
    {
        var asm = Assembly.GetExecutingAssembly();
        using var stream = asm.GetManifestResourceStream(asm.GetManifestResourceNames().Single(n => n.EndsWith("trf_real_oracle.jsonl", StringComparison.Ordinal)))!;
        using var reader = new StreamReader(stream);
        string? line;
        while ((line = reader.ReadLine()) is not null)
        {
            if (line.Length == 0) continue;
            using var doc = JsonDocument.Parse(line);
            var r = doc.RootElement;
            yield return (r.GetProperty("name").GetString()!, r.GetProperty("seq").GetString()!,
                r.GetProperty("params").EnumerateArray().Select(e => e.GetInt32()).ToArray(),
                r.GetProperty("rows").EnumerateArray().Select(e => e.GetString()!).ToList());
        }
    }

    private static List<string> Port(string name, string seq, int[] p)
    {
        var tp = new TandemRepeatsFinderParameters
        {
            MatchWeight = p[0], MismatchPenalty = p[1], IndelPenalty = p[2], MatchProbability = p[3], IndelProbability = p[4], MinScore = p[5], MaxPeriod = p[6],
        };
        var repeats = RepeatFinder.FindApproximateTandemRepeats(seq, tp, 1).ToList();
        string text = RepeatFinder.FormatTrfDatLines(seq, repeats, name, tp);
        return text.Split('\n').Where(l => System.Text.RegularExpressions.Regex.IsMatch(l, @"^\d+ \d+ \d+ ")).ToList();
    }

    /// <summary>Every row the real binary reports is reported by the port with identical fields, and the port reports no other row.</summary>
    [Test]
    public void DatRows_AreIdenticalToRealTrf()
    {
        int cases = 0, rows = 0, orderOnly = 0;
        foreach (var (name, seq, p, real) in Cases())
        {
            var got = Port(name, seq, p);
            Assert.That(got, Is.EquivalentTo(real), $"{name} {string.Join(' ', p)}");
            if (!got.SequenceEqual(real)) orderOnly++;
            cases++;
            rows += real.Count;
        }

        Assert.That(cases, Is.EqualTo(240));
        Assert.That(rows, Is.EqualTo(263));
        // 4.09.1 and 4.10.0 order three arrays that share their start differently in one sequence of the corpus (c113): the only order difference (F900).
        Assert.That(orderOnly, Is.LessThanOrEqualTo(1));
    }
}
