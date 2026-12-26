using System.Globalization;
using NUnit.Framework;
using Seqeron.Genomics.Alignment;

namespace Seqeron.Genomics.Tests.Unit.Alignment;

/// <summary>
/// ALIGN-MULTI-001 (audit A2-19c-rna, B09 WP86 / WP89, F377 / F380): the port of CONTRAfold 2.02 (<c>contrafold predict</c>), the program that <c>mafft --contrafold</c> runs. Its output is checked against the real program (built from contrafold_v2_02.tar.gz, <c>-O3 -DNDEBUG</c>, linux/amd64) in two ways:
/// the 111 probe sequences of run 4 of the Docker package (<c>contrafold_probes_oracle.tsv.gz</c>: 1 - 338 letters, planted stems, N, one T) run directly through <c>contrafold predict IN --posteriors 0.01 OUT</c> and <c>contrafold predict IN</c> - the output file and the standard output must be equal
/// character for character - and the properties that every table of posterior probabilities of the model has (they would break if the inside / outside recursions, the parameter mapping or the float polynomials of <c>LogSpace.hpp</c> were wrong).
/// </summary>
[TestFixture]
[Category("Alignment")]
[Category("ALIGN-MULTI-001")]
public class ContrafoldProgram_Tests
{
    private static List<(int Left, int Right, double P)> Pairs(string text)
    {
        var list = new List<(int, int, double)>();
        foreach (var line in text.Split('\n', StringSplitOptions.RemoveEmptyEntries))
        {
            var f = line.Split(' ');
            int i = int.Parse(f[0], CultureInfo.InvariantCulture);
            foreach (var token in f.Skip(2))
            {
                var kv = token.Split(':');
                list.Add((i, int.Parse(kv[0], CultureInfo.InvariantCulture), double.Parse(kv[1], CultureInfo.InvariantCulture)));
            }
        }
        return list;
    }

    private static readonly Lazy<List<(string Id, string Seq, string Posteriors, string Predict)>> Probes = new(() =>
    {
        using var stream = TestDataResource.Open("Seqeron.Genomics.Tests.TestData.Alignment.contrafold_probes_oracle.tsv") ?? throw new InvalidOperationException("contrafold_probes_oracle.tsv missing");
        using var reader = new StreamReader(stream, System.Text.Encoding.UTF8);
        var list = new List<(string, string, string, string)>();
        string? line;
        while ((line = reader.ReadLine()) is not null)
        {
            if (line.Length == 0)
                continue;
            var f = line.Split('\t');
            list.Add((f[0], SequenceAligner_MafftPartTree_Tests.Unescape(f[1]), SequenceAligner_MafftPartTree_Tests.Unescape(f[2]), SequenceAligner_MafftPartTree_Tests.Unescape(f[3])));
        }
        return list;
    });

    [Test]
    public void Probes_Shape()
    {
        var p = Probes.Value;
        Assert.Multiple(() =>
        {
            Assert.That(p, Has.Count.EqualTo(111));
            Assert.That(p.Select(x => x.Seq.Length).Min(), Is.EqualTo(1));
            Assert.That(p.Select(x => x.Seq.Length).Max(), Is.EqualTo(338));
            Assert.That(p.Count(x => x.Seq.Contains('N')), Is.EqualTo(8));
            Assert.That(p.Count(x => x.Seq.Contains('T')), Is.EqualTo(1));
            Assert.That(p.Count(x => x.Posteriors.Contains(':')), Is.GreaterThan(80), "most probes have pairs above the cutoff 0.01");
        });
    }

    /// <summary>The output file of <c>contrafold predict IN --posteriors 0.01 OUT</c>: the inside / outside algorithm in single precision with the polynomial <c>Fast_Exp</c> / <c>Fast_LogExpPlusOne</c>, the six significant digits of the stream, the letters of the input (T read and printed as U).</summary>
    [Test]
    public void Posteriors_EqualTheRealProgram_OnAll111Probes()
    {
        var failures = Probes.Value.Where(p => ContrafoldProgram.PredictPosteriors(p.Seq, 0.01) != p.Posteriors).Select(p => p.Id + " (" + p.Seq.Length + ")").ToList();
        Assert.That(failures, Is.Empty, string.Join(", ", failures));
    }

    /// <summary>The standard output of <c>contrafold predict IN</c> (no output option, default <c>--gamma 6</c>): the header, the sequence, <c>&gt;structure</c> and the maximum expected accuracy structure.</summary>
    [Test]
    public void PredictedStructure_EqualsTheRealProgram_OnAll111Probes()
    {
        var failures = Probes.Value.Where(p => ContrafoldProgram.PredictStructure(p.Seq) != p.Predict).Select(p => p.Id + " (" + p.Seq.Length + ")").ToList();
        Assert.That(failures, Is.Empty, string.Join(", ", failures));
    }

    [Test]
    public void PredictedStructure_OfTheProbes_IsAPlausibleNestedStructure()
    {
        // recomputed from the recorded standard output of the real program: balanced parentheses, one structure line of the length of the sequence
        foreach (var p in Probes.Value)
        {
            var lines = p.Predict.Split('\n');
            Assert.That(lines[0], Is.EqualTo(">in"));
            Assert.That(lines[2], Is.EqualTo(">structure"));
            Assert.That(lines[3], Has.Length.EqualTo(p.Seq.Length), p.Id);
            Assert.That(lines[3].Count(c => c == '('), Is.EqualTo(lines[3].Count(c => c == ')')), p.Id);
        }
        Assert.That(Probes.Value.Count(p => p.Predict.Contains('(')), Is.GreaterThan(80));
    }

    [Test]
    public void LargerGamma_PairsMoreOften_AndTheStructureIsDeterministic()
    {
        const string seq = "GGGCGCAAAGCGCCCUUUGGGAAACCCAAAGGGGAAAUCCCCAAGGGCUUUGCCC";
        int Pairs(double g) => ContrafoldProgram.PredictStructure(seq, g).Split('\n')[3].Count(c => c == '(');
        Assert.Multiple(() =>
        {
            Assert.That(Pairs(0.25), Is.LessThanOrEqualTo(Pairs(6)));
            Assert.That(Pairs(6), Is.LessThanOrEqualTo(Pairs(1024)));
            Assert.That(ContrafoldProgram.PredictStructure(seq), Is.EqualTo(ContrafoldProgram.PredictStructure(seq, ContrafoldProgram.DefaultGamma)));
            Assert.Throws<ArgumentOutOfRangeException>(() => ContrafoldProgram.PredictStructure(seq, 0));
            Assert.Throws<ArgumentOutOfRangeException>(() => ContrafoldProgram.PredictStructure(seq, -1));
        });
    }

    [Test]
    public void Output_HasOneLinePerNucleotide_WithTheLetterAndOnlyLaterPartners()
    {
        const string seq = "GGGGAAAAGCCCCUUUUGGGGAAAAAGCCCC";
        string text = ContrafoldProgram.PredictPosteriors(seq);
        var lines = text.Split('\n', StringSplitOptions.RemoveEmptyEntries);
        Assert.Multiple(() =>
        {
            Assert.That(text, Does.EndWith("\n"));
            Assert.That(lines, Has.Length.EqualTo(seq.Length));
            for (int i = 0; i < lines.Length; i++)
                Assert.That(lines[i], Does.StartWith((i + 1).ToString(CultureInfo.InvariantCulture) + " " + seq[i]));
            Assert.That(Pairs(text), Is.All.Matches<(int Left, int Right, double P)>(p => p.Right > p.Left && p.Right <= seq.Length && p.P >= 0.01 && p.P <= 1.0));
            Assert.That(Pairs(text), Is.Not.Empty);
        });
    }

    [Test]
    public void Posteriors_OfOnePosition_SumToAtMostOne()
    {
        string seq = "GGGCGCAAAGCGCCCUUUGGGAAACCCAAAGGGGAAAUCCCC";
        var pairs = Pairs(ContrafoldProgram.PredictPosteriors(seq, 0.0001));
        var total = new double[seq.Length + 2];
        foreach (var (l, r, p) in pairs)
        {
            total[l] += p;
            total[r] += p;
        }
        Assert.That(total.Max(), Is.LessThanOrEqualTo(1.0 + 1e-3));
    }

    /// <summary>The inside pass and the outside pass compute the same partition coefficient (the log of the sum over all structures of the weights of the model) in two different orders: they agree only when both recursions are right.</summary>
    [TestCase(40, 1)]
    [TestCase(65, 2)]
    [TestCase(90, 3)]
    [TestCase(130, 4)]
    [TestCase(25, 5)]
    public void InsideAndOutside_GiveTheSamePartitionCoefficient(int length, int seed)
    {
        var rng = new Random(seed);
        var sb = new System.Text.StringBuilder();
        for (int i = 0; i < length; i++)
            sb.Append(rng.Next(25) == 0 ? 'N' : "ACGU"[rng.Next(4)]);
        var engine = new ContrafoldProgram.Engine(sb.ToString());
        engine.ComputeInside();
        engine.ComputeOutside();
        engine.ComputePosterior();
        Assert.Multiple(() =>
        {
            Assert.That(engine.OutsideLogPartition, Is.EqualTo(engine.InsideLogPartition).Within(1e-3 * Math.Max(1.0, Math.Abs(engine.InsideLogPartition))));
            for (int i = 1; i <= length; i++)
            {
                float total = 0f;
                for (int j = 1; j <= length; j++)
                    total += i < j ? engine.Posterior(i, j) : j < i ? engine.Posterior(j, i) : 0f;
                Assert.That(total, Is.LessThanOrEqualTo(1.0f + 2e-2f), "position " + i);
            }
        });
    }

    [Test]
    public void ComplementaryStem_IsTheMostProbableStructure()
    {
        // a perfect hairpin: the outermost pair of the stem is among the pairs and its probability is high
        const string seq = "GGGGGCAAAAGCCCCC";
        var pairs = Pairs(ContrafoldProgram.PredictPosteriors(seq));
        var best = pairs.OrderByDescending(p => p.P).First();
        Assert.Multiple(() =>
        {
            Assert.That(best.P, Is.GreaterThan(0.5));
            Assert.That(pairs.Any(p => p.Left == 1 && p.Right == seq.Length), Is.True);
            // only the six allowed pairs (A-U, G-C, G-U): no pair of two equal letters
            Assert.That(pairs, Is.All.Matches<(int Left, int Right, double P)>(p => "AU UA GC CG GU UG".Contains(string.Concat(seq[p.Left - 1], seq[p.Right - 1]), StringComparison.Ordinal)));
        });
    }

    [Test]
    public void UnknownLetters_PairWithNothing()
    {
        var pairs = Pairs(ContrafoldProgram.PredictPosteriors("GGGGANNNNCCCCCNNNN"));
        Assert.That(pairs, Is.All.Matches<(int Left, int Right, double P)>(p => p.Left is not (6 or 7 or 8 or 9) && p.Right is not (6 or 7 or 8 or 9 or 15 or 16 or 17 or 18)));
        Assert.That(Pairs(ContrafoldProgram.PredictPosteriors("GGGGAAAACCCC")), Is.Not.Empty);
    }

    /// <summary><c>SStruct::FilterSequence</c> (SStruct.cpp): <c>t</c> becomes <c>u</c> (the case is kept), every other letter becomes <c>n</c>, <c>.</c> becomes <c>-</c>; run 4 probe p110 (one T) shows the program printing U and pairing the letter.</summary>
    [Test]
    public void T_IsReadAsU_AsTheProgramDoes()
    {
        string withT = ContrafoldProgram.PredictPosteriors("GGGGAAAATTTT");
        string withU = ContrafoldProgram.PredictPosteriors("GGGGAAAAUUUU");
        Assert.Multiple(() =>
        {
            Assert.That(withT, Is.EqualTo(withU));
            Assert.That(Pairs(withT), Is.Not.Empty);
            Assert.That(withT, Does.Contain("9 U"));
            Assert.That(ContrafoldProgram.PredictPosteriors("ggggaaaatttt"), Does.Contain("9 u"));
            Assert.That(ContrafoldProgram.PredictStructure("GGGGAAAATTTT"), Does.StartWith(">in\nGGGGAAAAUUUU\n>structure\n"));
        });
    }

    [TestCase("ACGUacgu", "ACGUacgu")]
    [TestCase("ACGTacgt", "ACGUacgu")]
    [TestCase("ARYNxZ", "ANNNnN")]
    [TestCase("AC.GU", "AC-GU")]
    [TestCase(" AC\tG\nU ", "ACGU")]
    public void FilterSequence_FollowsSStruct(string input, string expected) => Assert.That(ContrafoldProgram.FilterSequence(input), Is.EqualTo(expected));

    [TestCase("AC1GU")]
    [TestCase("AC*GU")]
    [TestCase("---")]
    [TestCase("   ")]
    public void FilterSequence_RefusesWhatTheProgramRefuses(string input) => Assert.Throws<ArgumentException>(() => ContrafoldProgram.FilterSequence(input));

    [Test]
    public void Cutoff_FiltersTheTable()
    {
        const string seq = "GGGCGCAAAGCGCCCUUUGGGAAACCCAAAGGGGAAAUCCCC";
        var loose = Pairs(ContrafoldProgram.PredictPosteriors(seq, 0.01));
        var tight = Pairs(ContrafoldProgram.PredictPosteriors(seq, 0.5));
        Assert.Multiple(() =>
        {
            Assert.That(tight.Count, Is.LessThan(loose.Count));
            Assert.That(tight, Is.All.Matches<(int Left, int Right, double P)>(p => p.P >= 0.5));
        });
    }

    [Test]
    public void Deterministic_AndLowerCaseEqualsUpperCase()
    {
        const string seq = "GGGCGCAAAGCGCCCUUUGGGAAACCC";
        Assert.That(Pairs(ContrafoldProgram.PredictPosteriors(seq.ToLowerInvariant())), Is.EqualTo(Pairs(ContrafoldProgram.PredictPosteriors(seq))));
        string first = ContrafoldProgram.PredictPosteriors(seq);
        string second = ContrafoldProgram.PredictPosteriors(seq);
        Assert.That(second, Is.EqualTo(first));
    }

    [TestCase("")]
    public void ZeroLength_IsRefused(string seq) => Assert.Throws<ArgumentException>(() => ContrafoldProgram.PredictPosteriors(seq));

    [Test]
    public void SingleNucleotide_GivesOneLineWithoutPairs() => Assert.That(ContrafoldProgram.PredictPosteriors("G"), Is.EqualTo("1 G\n"));
}
