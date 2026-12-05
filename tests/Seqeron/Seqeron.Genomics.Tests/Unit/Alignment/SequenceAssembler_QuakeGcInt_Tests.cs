// ASSEMBLY-CORRECT-001 — R4-WP11a (A21-38: Quake --int and --gc)
// Evidence: docs/Evidence/ASSEMBLY-CORRECT-001-Evidence.md   TestSpec: tests/TestSpecs/ASSEMBLY-CORRECT-001.md
// Source: github.com/davek44/Quake bin/quake.py, bin/cov_model.py (model_cutoff, model_q_gc_cutoffs), bin/cov_model.r,
//         src/count-kmers.cpp, src/correct.cpp (load_AT_cutoffs), src/bithash.cpp (tab_file_load with a cut-off vector) — read as text.
// Oracle: tools/review/oracles/B10/quake_gc_int_oracle.py (independent transcription; the R BFGS `vmmin`, dzeta and the correction
//         engine come from quake_oracle.py). Rows: quake_int_counts (24), quake_int_model (40, 14 of them R failures),
//         quake_gc_model (14 k=7 spectra), quake_gc_correct (60), quake_int_correct (40).

using System.Reflection;
using System.Text.Json;
using Seqeron.Genomics.Alignment;

namespace Seqeron.Genomics.Tests.Unit.Alignment;

[TestFixture]
public class SequenceAssembler_QuakeGcInt_Tests
{
    private static List<JsonElement> Rows(string name)
    {
        var asm = Assembly.GetExecutingAssembly();
        using var stream = asm.GetManifestResourceStream(
            asm.GetManifestResourceNames().Single(n => n.EndsWith(name, StringComparison.Ordinal)))!;
        using var reader = new StreamReader(stream);
        var rows = new List<JsonElement>();
        string? line;
        while ((line = reader.ReadLine()) is not null)
            if (line.Length > 0) rows.Add(JsonDocument.Parse(line).RootElement.Clone());
        return rows;
    }

    private static List<string> Strs(JsonElement e) => e.EnumerateArray().Select(x => x.GetString()!).ToList();

    // ---- count-kmers.cpp (--int) -------------------------------------------------------------------------------------

    [Test]
    public void CountKmersQuake_MatchesOracle_24Cases()
    {
        var rows = Rows("quake_int_counts.jsonl");
        Assert.That(rows, Has.Count.EqualTo(24));
        foreach (var (c, i) in rows.Select((c, i) => (c, i)))
        {
            var got = SequenceAssembler.CountKmersQuake(Strs(c.GetProperty("reads")), c.GetProperty("k").GetInt32());
            var expected = c.GetProperty("counts").EnumerateArray().ToDictionary(x => x[0].GetString()!, x => x[1].GetInt64());
            Assert.That(got.OrderBy(kv => kv.Key, StringComparer.Ordinal).ToList(),
                Is.EqualTo(expected.OrderBy(kv => kv.Key, StringComparer.Ordinal).ToList()), $"case {i}");
        }
    }

    [Test]
    public void CountKmersQuake_HandWorked_CanonicalAndNSkipped()
    {
        // ACGTN ACGT: windows of k=3 over ACGTACGT (N breaks): ACG,CGT,GTA,TAC,ACG,CGT -> canonical ACG (=CGT) x4, GTA(=TAC) x2
        var got = SequenceAssembler.CountKmersQuake(["ACGTACGT"], 3);
        Assert.That(got["ACG"], Is.EqualTo(4));
        Assert.That(got["GTA"], Is.EqualTo(2));
        var withN = SequenceAssembler.CountKmersQuake(["ACNGT"], 3);
        Assert.That(withN, Is.Empty);
    }

    // ---- cov_model.r (--int) ----------------------------------------------------------------------------------------------

    [Test]
    public void EstimateQuakeCutoffInteger_MatchesOracle_40Cases()
    {
        int fits = 0, failures = 0, strict = 0;
        var rows = Rows("quake_int_model.jsonl");
        Assert.That(rows, Has.Count.EqualTo(40));
        foreach (var (c, i) in rows.Select((c, i) => (c, i)))
        {
            var counts = c.GetProperty("hist").EnumerateArray()
                .SelectMany(h => Enumerable.Repeat((double)h[0].GetInt64(), (int)h[1].GetInt64())).ToList();
            if (c.GetProperty("error").ValueKind != JsonValueKind.Null)
            {
                Assert.Throws<InvalidOperationException>(() => SequenceAssembler.EstimateQuakeCutoffInteger(counts), $"case {i} must fail like R");
                failures++;
                continue;
            }

            var m = SequenceAssembler.EstimateQuakeCutoffInteger(counts);
            Assert.That(m.Cutoff, Is.EqualTo(c.GetProperty("cutoff").GetDouble()), $"case {i} cutoff");
            var p = c.GetProperty("params").EnumerateArray().Select(x => x.GetDouble()).ToArray();
            // The model has no bound on p.e / u.v (cov_model.r): on a degenerate surface BFGS leaves (0,1) / positive means and the two
            // transcriptions end at different points of a flat valley (same cut-off 1); well-posed fits agree to the printed digits.
            bool wellPosed = p[1] is > 0 and < 1 && p[3] > 0;
            if (wellPosed)
            {
                double nll = c.GetProperty("nll").GetDouble();
                Assert.That(m.NegativeLogLikelihood, Is.EqualTo(nll).Within(1e-6 * Math.Abs(nll) + 1e-6), $"case {i} nll");
                Assert.That(m.ErrorProbability, Is.EqualTo(p[1]).Within(1e-4), $"case {i} p.e");
                Assert.That(m.Mean, Is.EqualTo(p[3]).Within(1e-3 + 1e-4 * Math.Abs(p[3])), $"case {i} u.v");
                strict++;
            }
            else Assert.That(m.ErrorProbability is <= 0 or >= 1 || m.Mean <= 0, Is.True, $"case {i} degenerate in both");
            Assert.That(m.ErrorScale, Is.EqualTo(1.0));
            fits++;
        }

        Assert.That(strict, Is.GreaterThanOrEqualTo(18), "well-posed fits equal the oracle to the printed digits");
        Assert.That(fits, Is.GreaterThanOrEqualTo(20));
        Assert.That(failures, Is.GreaterThanOrEqualTo(5), "R failures (non-finite finite-difference value, NA est.cov) are reproduced");
        Assert.That(fits + failures, Is.EqualTo(40));
    }

    [Test]
    public void EstimateQuakeCutoffInteger_Validation()
    {
        Assert.Throws<ArgumentException>(() => SequenceAssembler.EstimateQuakeCutoffInteger([]));
        Assert.Throws<ArgumentException>(() => SequenceAssembler.EstimateQuakeCutoffInteger([1.5, 2]));
        Assert.Throws<ArgumentException>(() => SequenceAssembler.EstimateQuakeCutoffInteger([0, 2]));
        // a single histogram row: R's `hc[2]` is NA in the while condition
        Assert.Throws<InvalidOperationException>(() => SequenceAssembler.EstimateQuakeCutoffInteger([5, 5, 5]));
    }

    // ---- model_q_gc_cutoffs (--gc) ----------------------------------------------------------------------------------------

    private static string[] AllCanonical(int k)
    {
        var set = new SortedSet<string>(StringComparer.Ordinal);
        int n = 1 << (2 * k);
        for (int v = 0; v < n; v++)
        {
            var ch = new char[k];
            for (int i = 0; i < k; i++) ch[k - 1 - i] = "ACGT"[(v >> (2 * i)) & 3];
            string s = new(ch);
            string rc = new(s.Reverse().Select(b => b switch { 'A' => 'T', 'C' => 'G', 'G' => 'C', _ => 'A' }).ToArray());
            set.Add(string.CompareOrdinal(s, rc) <= 0 ? s : rc);
        }

        return set.ToArray();
    }

    [Test]
    public void EstimateQuakeCutoffPerAt_MatchesOracle_14Spectra()
    {
        var kmers = AllCanonical(7);
        var rows = Rows("quake_gc_model.jsonl");
        Assert.That(rows, Has.Count.EqualTo(14));
        int ok = 0, failed = 0;
        foreach (var (c, i) in rows.Select((c, i) => (c, i)))
        {
            var vals = c.GetProperty("counts").EnumerateArray().Select(x => x.GetDouble()).ToArray();
            Assert.That(vals.Length, Is.EqualTo(kmers.Length));
            var counts = new Dictionary<string, double>(StringComparer.Ordinal);
            for (int j = 0; j < kmers.Length; j++) counts[kmers[j]] = vals[j];
            if (c.GetProperty("error").ValueKind != JsonValueKind.Null)
            {
                Assert.Throws<InvalidOperationException>(() => SequenceAssembler.EstimateQuakeCutoffPerAt(counts, 7), $"case {i}");
                failed++;
                continue;
            }

            var got = SequenceAssembler.EstimateQuakeCutoffPerAt(counts, 7);
            var expected = c.GetProperty("cutoffs").EnumerateArray().Select(x => x.GetDouble()).ToArray();
            Assert.That(got, Has.Length.EqualTo(8));
            for (int a = 0; a < 8; a++) Assert.That(got[a], Is.EqualTo(expected[a]).Within(0.011), $"case {i} AT {a}");
            Assert.That(got[0], Is.EqualTo(got[1]), "extreme bin duplicated (quake: at in [1,k-1])");
            Assert.That(got[6], Is.EqualTo(got[7]));
            ok++;
        }

        Assert.That(ok, Is.GreaterThanOrEqualTo(10));
        Assert.That(ok + failed, Is.EqualTo(14));
    }

    [Test]
    public void EstimateQuakeCutoffPerAt_EmptyBinOrWrongLength_Throws()
    {
        Assert.Throws<InvalidOperationException>(() => SequenceAssembler.EstimateQuakeCutoffPerAt(new Dictionary<string, double> { ["AAAAA"] = 3 }, 5));
        Assert.Throws<ArgumentException>(() => SequenceAssembler.EstimateQuakeCutoffPerAt(new Dictionary<string, double> { ["AAA"] = 3 }, 5));
        Assert.Throws<ArgumentOutOfRangeException>(() => SequenceAssembler.EstimateQuakeCutoffPerAt(new Dictionary<string, double>(), 2));
    }

    // ---- correction ---------------------------------------------------------------------------------------------------------

    private static void CheckCorrection(string file, int expectedCases, Func<JsonElement, SequenceAssembler.QuakeOptions> options)
    {
        int cases = 0, changed = 0;
        var rows = Rows(file);
        Assert.That(rows, Has.Count.EqualTo(expectedCases));
        foreach (var c in rows)
        {
            var reads = Strs(c.GetProperty("reads"));
            var quals = Strs(c.GetProperty("quals"));
            var got = SequenceAssembler.ErrorCorrectReadsQuake(reads, quals, c.GetProperty("k").GetInt32(), options(c));
            var expected = c.GetProperty("out").EnumerateArray().ToList();
            Assert.That(got.Reads, Has.Count.EqualTo(expected.Count), $"case {cases} output count");
            Assert.That(got.TrustedKmers, Is.EqualTo(c.GetProperty("trusted").GetInt32()), $"case {cases} trusted k-mers");
            for (int i = 0; i < expected.Count; i++)
            {
                Assert.That(got.Reads[i].Index, Is.EqualTo(expected[i][0].GetInt32()), $"case {cases} read {i} index");
                Assert.That(got.Reads[i].Sequence, Is.EqualTo(expected[i][1].GetString()), $"case {cases} read {i} sequence");
                Assert.That(got.Reads[i].Quality, Is.EqualTo(expected[i][2].GetString()), $"case {cases} read {i} quality");
                if (got.Reads[i].Sequence != reads[got.Reads[i].Index]) changed++;
            }

            cases++;
        }

        Assert.That(changed, Is.GreaterThan(300), "the corpus exercises corrections");
    }

    [Test]
    public void ErrorCorrectReadsQuake_PerAtCutoffs_MatchesOracle_60Cases() =>
        CheckCorrection("quake_gc_correct.jsonl", 60, c => new SequenceAssembler.QuakeOptions
        {
            AtCutoffs = c.GetProperty("atCutoffs").EnumerateArray().Select(x => x.GetDouble()).ToArray(),
            LearnErrorModel = c.GetProperty("learn").GetBoolean(),
            KeepUncorrected = c.GetProperty("keep").GetBoolean(),
        });

    [Test]
    public void ErrorCorrectReadsQuake_IntegerCounts_MatchesOracle_40Cases() =>
        CheckCorrection("quake_int_correct.jsonl", 40, c => new SequenceAssembler.QuakeOptions
        {
            IntegerCounts = true,
            Cutoff = c.GetProperty("cutoff").GetDouble(),
            LearnErrorModel = c.GetProperty("learn").GetBoolean(),
            KeepUncorrected = c.GetProperty("keep").GetBoolean(),
        });

    [Test]
    public void ErrorCorrectReadsQuake_PerAtResult_ReportsCutoffs_AndModelFailureThrows()
    {
        var reads = new List<string> { "ACGTACGTACGTAGCTAGCTAGGATCCGATCGATCG" };
        var quals = new List<string> { new string('I', reads[0].Length) };
        var cut = Enumerable.Repeat(1.0, 7).ToArray();
        var r = SequenceAssembler.ErrorCorrectReadsQuake(reads, quals, 6, new SequenceAssembler.QuakeOptions { AtCutoffs = cut, MinReadLength = 10 });
        Assert.That(r.AtCutoffs, Is.EqualTo(cut));
        Assert.That(r.Cutoff, Is.EqualTo(0));
        Assert.Throws<InvalidOperationException>(() =>
            SequenceAssembler.ErrorCorrectReadsQuake(reads, quals, 6, new SequenceAssembler.QuakeOptions { PerAtCutoffs = true }));
        Assert.Throws<ArgumentException>(() =>
            SequenceAssembler.ErrorCorrectReadsQuake(reads, quals, 6, new SequenceAssembler.QuakeOptions { AtCutoffs = [1.0, 2.0] }));
        Assert.Throws<ArgumentException>(() =>
            SequenceAssembler.ErrorCorrectReadsQuake(reads, quals, 6, new SequenceAssembler.QuakeOptions { AtCutoffs = cut, IntegerCounts = true }));
    }

    [Test]
    public void ErrorCorrectReadsQuake_PerAtCutoffs_EqualScalarWhenAllEqual()
    {
        // a constant AT vector is the scalar -c mode
        var rng = new Random(5);
        string genome = new(Enumerable.Range(0, 120).Select(_ => "ACGT"[rng.Next(4)]).ToArray());
        var reads = new List<string>();
        for (int c = 0; c < 8; c++) for (int s = 0; s + 40 <= genome.Length; s += 4) reads.Add(genome.Substring(s, 40));
        var quals = reads.Select(r => new string('I', r.Length)).ToList();
        var scalar = SequenceAssembler.ErrorCorrectReadsQuake(reads, quals, 9, new SequenceAssembler.QuakeOptions { Cutoff = 3 });
        var perAt = SequenceAssembler.ErrorCorrectReadsQuake(reads, quals, 9, new SequenceAssembler.QuakeOptions { AtCutoffs = Enumerable.Repeat(3.0, 10).ToArray() });
        Assert.That(perAt.TrustedKmers, Is.EqualTo(scalar.TrustedKmers));
        Assert.That(perAt.Reads.Select(r => r.Sequence), Is.EqualTo(scalar.Reads.Select(r => r.Sequence)));
    }
}
