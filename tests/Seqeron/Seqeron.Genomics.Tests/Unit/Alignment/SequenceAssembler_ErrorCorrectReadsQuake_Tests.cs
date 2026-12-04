// ASSEMBLY-CORRECT-001 — R1-WP21b (A9-6: Quake q-mer error correction)
// Evidence: docs/Evidence/ASSEMBLY-CORRECT-001-Evidence.md
// TestSpec: tests/TestSpecs/ASSEMBLY-CORRECT-001.md
// Source: Kelley, Schatz & Salzberg (2010) Genome Biology 11:R116; github.com/davek44/Quake src/count-qmers.cpp,
//         bin/cov_model.py, bin/cov_model_qmer.r, src/correct.cpp, src/Read.cpp, src/edit.cpp (read in full).
// Oracle: tools/review/oracles/B10/quake_oracle.py (transcription; vmmin = R optim BFGS, reproduces R's documented
//         Rosenbrock result 0.9998044 0.9996084 / 3.827383e-08); rows embedded as quake_correct_oracle.jsonl (40 cases)
//         and quake_model_oracle.jsonl (3 coverage-model fits).

using System.Globalization;
using System.Reflection;
using System.Text.Json;
using Seqeron.Genomics.Alignment;

namespace Seqeron.Genomics.Tests.Unit.Alignment;

[TestFixture]
public class SequenceAssembler_ErrorCorrectReadsQuake_Tests
{
    private static IEnumerable<JsonElement> ResourceRows(string name)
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

    private static string Q(int phred, int n) => new string((char)(33 + phred), n);

    // ---- q-mer counts (count-qmers.cpp) ----------------------------------------------------------------------------------

    [Test]
    public void CountQmers_WeightIsProductOfBaseProbabilities()
    {
        // Q10 -> 1 - 10^-1 = .9 ; Q20 -> .99 ; Q30 -> .999 ; read ACGTA, k = 3 (Q30 everywhere except base 2 at Q10)
        string qual = "??" + "+" + "??"; // '?' = Q30, '+' = Q10
        var counts = SequenceAssembler.CountQmers(["ACGTA"], [qual], 3);
        // ACG = .999*.999*.9, CGT = .999*.9*.999 (its own reverse complement ACG!), GTA = .9*.999*.999 (rc TAC)
        Assert.That(counts["ACG"], Is.EqualTo(Math.Round(.999 * .999 * .9 * 2, 6)).Within(2e-6));
        Assert.That(counts["GTA"], Is.EqualTo(Math.Round(.9 * .999 * .999, 6)).Within(1e-6));
        Assert.That(counts.ContainsKey("CGT"), Is.False, "CGT is the reverse complement of ACG and shares its key");
        Assert.That(counts.ContainsKey("TAC"), Is.False);
    }

    [Test]
    public void CountQmers_SkipsNonAcgtAndLowWeightOccurrences()
    {
        var counts = SequenceAssembler.CountQmers(["ACNGTA"], [Q(40, 6)], 3);
        Assert.That(counts.Keys.OrderBy(x => x), Is.EqualTo(new[] { "GTA" }), "only the k-mer clear of the N is counted");
        // Q0 everywhere: p = .25 per base, .25^7 = 6.1e-5 <= 1e-4 is dropped, .25^6 = 2.4e-4 is kept
        Assert.That(SequenceAssembler.CountQmers(["ACGTACG"], [Q(0, 7)], 7), Is.Empty);
        Assert.That(SequenceAssembler.CountQmers(["ACGTAC"], [Q(0, 6)], 6).Single().Value, Is.EqualTo(0.000244).Within(1e-6));
    }

    [Test]
    public void CountQmers_Phred64Offset()
    {
        var a = SequenceAssembler.CountQmers(["ACGTAC"], [Q(30, 6)], 4, 33);
        var b = SequenceAssembler.CountQmers(["ACGTAC"], [new string((char)(64 + 30), 6)], 4, 64);
        Assert.That(b, Is.EqualTo(a));
    }

    // ---- coverage model (cov_model_qmer.r) -------------------------------------------------------------------------------

    [Test]
    public void EstimateQuakeCutoff_MatchesOracleFits()
    {
        int cases = 0;
        foreach (var c in ResourceRows("quake_model_oracle.jsonl"))
        {
            var reads = c.GetProperty("reads").EnumerateArray().Select(x => x.GetString()!).ToList();
            var quals = c.GetProperty("quals").EnumerateArray().Select(x => x.GetString()!).ToList();
            var counts = SequenceAssembler.CountQmers(reads, quals, c.GetProperty("k").GetInt32());
            Assert.That(counts.Count, Is.EqualTo(c.GetProperty("n_counts").GetInt32()));
            var ordered = counts.OrderBy(kv => kv.Key, StringComparer.Ordinal).Select(kv => kv.Value).ToList();
            var model = SequenceAssembler.EstimateQuakeCutoff(ordered);
            Assert.That(model.NegativeLogLikelihood, Is.EqualTo(c.GetProperty("nll").GetDouble()).Within(1e-4 * Math.Abs(c.GetProperty("nll").GetDouble())), $"case {cases} nll");
            Assert.That(model.Cutoff, Is.EqualTo(c.GetProperty("cutoff").GetDouble()).Within(0.011), $"case {cases} cutoff");
            var p = c.GetProperty("params").EnumerateArray().Select(x => x.GetDouble()).ToArray();
            Assert.That(model.ErrorProbability, Is.EqualTo(p[1]).Within(5e-3), $"case {cases} p.e");
            Assert.That(model.Mean, Is.EqualTo(p[4]).Within(0.05), $"case {cases} u.v");
            cases++;
        }

        Assert.That(cases, Is.EqualTo(3));
    }

    [Test]
    public void EstimateQuakeCutoff_NoErrorPeak_Throws()
    {
        // flat histogram: no valley followed by a >1.5x peak
        var flat = Enumerable.Range(1, 60).SelectMany(v => Enumerable.Repeat((double)v, 10)).ToList();
        Assert.Throws<InvalidOperationException>(() => SequenceAssembler.EstimateQuakeCutoff(flat));
        Assert.Throws<ArgumentException>(() => SequenceAssembler.EstimateQuakeCutoff([]));
    }

    // ---- correction (Read.cpp) -------------------------------------------------------------------------------------------

    [Test]
    public void ErrorCorrectReadsQuake_MatchesOracle_AllCases()
    {
        int cases = 0, changed = 0, trimmed = 0;
        foreach (var c in ResourceRows("quake_correct_oracle.jsonl"))
        {
            var reads = c.GetProperty("reads").EnumerateArray().Select(x => x.GetString()!).ToList();
            var quals = c.GetProperty("quals").EnumerateArray().Select(x => x.GetString()!).ToList();
            var options = new SequenceAssembler.QuakeOptions
            {
                Cutoff = c.GetProperty("cutoff").GetDouble(),
                LearnErrorModel = c.GetProperty("learn").GetBoolean(),
                KeepUncorrected = c.GetProperty("keep").GetBoolean(),
            };
            var got = SequenceAssembler.ErrorCorrectReadsQuake(reads, quals, c.GetProperty("k").GetInt32(), options);
            var expected = c.GetProperty("out").EnumerateArray().ToList();
            Assert.That(got.Reads.Count, Is.EqualTo(expected.Count), $"case {cases} output count");
            Assert.That(got.TrustedKmers, Is.EqualTo(c.GetProperty("trusted").GetInt32()), $"case {cases} trusted k-mers");
            for (int i = 0; i < expected.Count; i++)
            {
                Assert.That(got.Reads[i].Index, Is.EqualTo(expected[i][0].GetInt32()), $"case {cases} read {i} index");
                Assert.That(got.Reads[i].Sequence, Is.EqualTo(expected[i][1].GetString()), $"case {cases} read {i} sequence");
                Assert.That(got.Reads[i].Quality, Is.EqualTo(expected[i][2].GetString()), $"case {cases} read {i} quality");
                if (got.Reads[i].Sequence != reads[got.Reads[i].Index]) changed++;
                if (got.Reads[i].Sequence.Length < reads[got.Reads[i].Index].Length) trimmed++;
            }

            cases++;
        }

        Assert.That(cases, Is.EqualTo(40));
        Assert.That(changed, Is.GreaterThan(1000), "the corpus exercises corrections");
        Assert.That(trimmed, Is.GreaterThan(30), "the corpus exercises trimming");
    }

    private static (List<string> reads, List<string> quals, string genome) CleanCoverage(int copies = 12)
    {
        const string genome = "GATTACCAGTCAGGCTAATCGGATCCGTAATGCCTAGGATCCAGTTGACCATGGCATTCGAGCTA";
        var reads = new List<string>();
        var quals = new List<string>();
        for (int c = 0; c < copies; c++)
            for (int s = 0; s + 40 <= genome.Length; s += 5)
            {
                reads.Add(genome.Substring(s, 40));
                quals.Add(Q(35, 40));
            }

        return (reads, quals, genome);
    }

    [Test]
    public void ErrorCorrectReadsQuake_FixesLowQualitySubstitution_AndMarksQuality()
    {
        var (reads, quals, genome) = CleanCoverage();
        string clean = genome.Substring(10, 40);
        char[] bad = clean.ToCharArray();
        bad[18] = bad[18] == 'A' ? 'C' : 'A';
        char[] q = Q(35, 40).ToCharArray();
        q[18] = (char)(33 + 4); // low-quality call
        reads.Add(new string(bad));
        quals.Add(new string(q));

        var result = SequenceAssembler.ErrorCorrectReadsQuake(reads, quals, 8,
            new SequenceAssembler.QuakeOptions { Cutoff = 3, LearnErrorModel = false });

        var last = result.Reads.Single(r => r.Index == reads.Count - 1);
        Assert.That(last.Sequence, Is.EqualTo(clean));
        Assert.That(last.Status, Is.EqualTo(SequenceAssembler.QuakeReadStatus.Corrected));
        Assert.That(last.Quality[18], Is.EqualTo('#'), "corrected base gets Phred 2 as in Quake output_read");
        Assert.That(result.Reads.Where(r => r.Index < reads.Count - 1).All(r => r.Status == SequenceAssembler.QuakeReadStatus.Validated), Is.True);
    }

    [Test]
    public void ErrorCorrectReadsQuake_ShortReadIsRemoved_UnlessKeepUncorrected()
    {
        var (reads, quals, _) = CleanCoverage(6);
        reads.Add("ACGTACGT");
        quals.Add(Q(30, 8));
        var drop = SequenceAssembler.ErrorCorrectReadsQuake(reads, quals, 8, new SequenceAssembler.QuakeOptions { Cutoff = 3 });
        Assert.That(drop.Reads.Any(r => r.Index == reads.Count - 1), Is.False);
        var keep = SequenceAssembler.ErrorCorrectReadsQuake(reads, quals, 8, new SequenceAssembler.QuakeOptions { Cutoff = 3, KeepUncorrected = true });
        var kept = keep.Reads.Single(r => r.Index == reads.Count - 1);
        Assert.That(kept.Status, Is.EqualTo(SequenceAssembler.QuakeReadStatus.Removed));
        Assert.That(kept.Sequence, Is.EqualTo("ACGTACGT"));
    }

    [Test]
    public void ErrorCorrectReadsQuake_UncorrectableTail_IsTrimmedToTheUntrustedKmer()
    {
        // random 40-mer unrelated to the genome appended: nothing makes its k-mers trusted -> trimmed before its first untrusted k-mer
        var (reads, quals, genome) = CleanCoverage();
        string junk = string.Concat(genome.AsSpan(0, 25), "TTTTTTTTTTTTTTT"); // first 25 bases genuine, last 15 not seen anywhere
        reads.Add(junk);
        quals.Add(Q(35, 40));
        var r = SequenceAssembler.ErrorCorrectReadsQuake(reads, quals, 8, new SequenceAssembler.QuakeOptions { Cutoff = 3, LearnErrorModel = false, MinReadLength = 10 })
            .Reads.Single(x => x.Index == reads.Count - 1);
        Assert.That(r.Sequence.Length, Is.LessThan(40));
        Assert.That(junk.StartsWith(r.Sequence, StringComparison.Ordinal), Is.True);
        Assert.That(r.Status, Is.EqualTo(SequenceAssembler.QuakeReadStatus.Trimmed));
    }

    [Test]
    public void ErrorCorrectReadsQuake_BwaTrimOfLowQualityTail()
    {
        var (reads, quals, genome) = CleanCoverage();
        char[] q = Q(35, 40).ToCharArray();
        for (int i = 34; i < 40; i++) q[i] = '#'; // Q2 tail: BWA trim with -t 3 cuts it
        reads.Add(genome.Substring(0, 40));
        quals.Add(new string(q));
        var r = SequenceAssembler.ErrorCorrectReadsQuake(reads, quals, 8, new SequenceAssembler.QuakeOptions { Cutoff = 3, LearnErrorModel = false })
            .Reads.Single(x => x.Index == reads.Count - 1);
        Assert.That(r.Sequence, Is.EqualTo(genome.Substring(0, 34)));
        Assert.That(r.Status, Is.EqualTo(SequenceAssembler.QuakeReadStatus.Trimmed));
    }

    [Test]
    public void ErrorCorrectReadsQuake_ModelCutoff_IsUsedWhenNoExplicitCutoff()
    {
        var row = ResourceRows("quake_model_oracle.jsonl").First();
        var reads = row.GetProperty("reads").EnumerateArray().Select(x => x.GetString()!).Take(900).ToList();
        var quals = row.GetProperty("quals").EnumerateArray().Select(x => x.GetString()!).Take(900).ToList();
        var result = SequenceAssembler.ErrorCorrectReadsQuake(reads, quals, row.GetProperty("k").GetInt32(),
            new SequenceAssembler.QuakeOptions { LearnErrorModel = false });
        Assert.That(result.Cutoff, Is.GreaterThan(0).And.LessThanOrEqualTo(25));
        Assert.That(result.Reads, Is.Not.Empty);
    }

    [Test]
    public void ErrorCorrectReadsQuake_Validation()
    {
        Assert.Throws<ArgumentException>(() => SequenceAssembler.ErrorCorrectReadsQuake(["ACGT"], [], 3));
        Assert.Throws<ArgumentException>(() => SequenceAssembler.ErrorCorrectReadsQuake(["ACGT"], ["III"], 3));
        Assert.Throws<ArgumentOutOfRangeException>(() => SequenceAssembler.ErrorCorrectReadsQuake(["ACGT"], ["IIII"], 2));
        Assert.Throws<ArgumentOutOfRangeException>(() => SequenceAssembler.ErrorCorrectReadsQuake(["ACGT"], ["IIII"], 3,
            new SequenceAssembler.QuakeOptions { Cutoff = -1 }));
        Assert.Throws<ArgumentException>(() => SequenceAssembler.ErrorCorrectReadsQuake(["ACGT"], ["I I "], 3));
        Assert.Throws<ArgumentOutOfRangeException>(() => SequenceAssembler.CountQmers(["ACGT"], ["IIII"], 0));
        Assert.That(SequenceAssembler.ErrorCorrectReadsQuake([], [], 5, new SequenceAssembler.QuakeOptions { Cutoff = 1 }).Reads, Is.Empty);
        // lower case input is accepted and returned upper-cased
        var (reads, quals, genome) = CleanCoverage(4);
        reads.Add(genome.Substring(3, 40).ToLowerInvariant());
        quals.Add(Q(35, 40));
        var res = SequenceAssembler.ErrorCorrectReadsQuake(reads, quals, 8, new SequenceAssembler.QuakeOptions { Cutoff = 3 });
        Assert.That(res.Reads.Single(r => r.Index == reads.Count - 1).Sequence, Is.EqualTo(genome.Substring(3, 40)));
        Assert.That(CultureInfo.InvariantCulture, Is.Not.Null);
    }
}
