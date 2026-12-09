using System.Globalization;
using System.IO.Compression;
using NUnit.Framework;
using Seqeron.Genomics.Alignment;
using Seqeron.Mcp.Alignment.Tools;

namespace Seqeron.Mcp.Alignment.Tests;

/// <summary>
/// contrafold_predict (B09 WP104, F395): the program contrafold of CONTRAfold 2.02 (<c>contrafold predict IN [--gamma G]</c> and <c>contrafold predict IN --posteriors CUTOFF OUT</c>) behind the tool. The tool is a wrapper over
/// <see cref="ContrafoldProgram"/>: on the 111 probe sequences of the real program that the library tests already hold (<c>contrafold_probes_oracle.tsv.gz</c>, B09 F377 / F380) the text of the tool equals the recorded output of the real program AND the direct call;
/// the parameters, the pairs and the refusals are those of the program.
/// </summary>
[TestFixture]
public class ContrafoldPredictTests
{
    private sealed record Probe(string Id, string Sequence, string Posteriors, string Structure);

    private static string RepositoryRoot()
    {
        for (var dir = new DirectoryInfo(AppContext.BaseDirectory); dir is not null; dir = dir.Parent)
            if (File.Exists(Path.Combine(dir.FullName, "Seqeron.sln")))
                return dir.FullName;
        throw new DirectoryNotFoundException("Seqeron.sln not found above " + AppContext.BaseDirectory);
    }

    private static string Unescape(string s) => s.Replace("\\n", "\n").Replace("\\t", "\t").Replace("\\r", "\r").Replace("\\\\", "\\");

    private static readonly Lazy<List<Probe>> Probes = new(() =>
    {
        string path = Path.Combine(RepositoryRoot(), "tests", "Seqeron", "Seqeron.Genomics.Tests", "TestData", "Alignment", "contrafold_probes_oracle.tsv.gz");
        using var reader = new StreamReader(new GZipStream(File.OpenRead(path), CompressionMode.Decompress));
        var list = new List<Probe>();
        string? line;
        while ((line = reader.ReadLine()) is not null)
        {
            if (line.Length == 0)
                continue;
            string[] f = line.Split('\t');
            list.Add(new Probe(f[0], Unescape(f[1]), Unescape(f[2]), Unescape(f[3])));
        }

        return list;
    });

    /// <summary>The tool results on every probe, computed once (the inside / outside algorithm of the longest probes takes seconds).</summary>
    private static readonly Lazy<Dictionary<string, (ContrafoldPredictResultDto Mea, ContrafoldPredictResultDto Posteriors)>> ToolResults = new(() =>
        Probes.Value.ToDictionary(p => p.Id, p => (AlignmentTools.ContrafoldPredict(p.Sequence), AlignmentTools.ContrafoldPredict(p.Sequence, mode: "posteriors"))));

    /// <summary>The probes on which the tool is also compared with a direct call of the library (the library tests compare the direct call with the real program on all of them).</summary>
    private static IEnumerable<Probe> DirectProbes => Probes.Value.Where(p => p.Sequence.Length <= 80);

    [Test]
    public void Oracle_IsTheRecordOfTheRealProgram()
    {
        Assert.That(Probes.Value, Has.Count.EqualTo(111));
    }

    [Test]
    public void Mea_EqualsTheRealProgram_AndTheDirectCall_OnAll111Probes()
    {
        var failures = new List<string>();
        foreach (var p in Probes.Value)
        {
            var r = ToolResults.Value[p.Id].Mea;
            if (r.Mode != "mea" || r.Output != p.Structure || r.Pairs is not null)
                failures.Add(p.Id);
            string[] lines = p.Structure.Split('\n');
            if (r.Sequence != lines[1] || r.Structure != lines[3])
                failures.Add(p.Id + " lines");
        }

        Assert.That(failures, Is.Empty, string.Join(", ", failures));
    }

    [Test]
    public void Mea_And_Posteriors_EqualTheDirectCall_OnTheProbesUpToLength80()
    {
        var direct = DirectProbes.ToList();
        Assert.That(direct, Has.Count.GreaterThan(40));
        var failures = direct.Where(p => ToolResults.Value[p.Id].Mea.Output != ContrafoldProgram.PredictStructure(p.Sequence)
            || ToolResults.Value[p.Id].Posteriors.Output != ContrafoldProgram.PredictPosteriors(p.Sequence, 0.01)).Select(p => p.Id).ToList();
        Assert.That(failures, Is.Empty, string.Join(", ", failures));
    }

    [Test]
    public void Posteriors_EqualTheRealProgram_OnAll111Probes()
    {
        var failures = new List<string>();
        foreach (var p in Probes.Value)
        {
            var r = ToolResults.Value[p.Id].Posteriors;
            if (r.Mode != "posteriors" || r.Output != p.Posteriors || r.Structure is not null)
                failures.Add(p.Id);
        }

        Assert.That(failures, Is.Empty, string.Join(", ", failures));
    }

    [Test]
    public void Posteriors_Pairs_AreTheParsedOutputFile()
    {
        foreach (var p in Probes.Value)
        {
            var r = ToolResults.Value[p.Id].Posteriors;
            var expected = new List<ContrafoldPairDto>();
            foreach (string line in p.Posteriors.Split('\n', StringSplitOptions.RemoveEmptyEntries))
            {
                string[] f = line.Split(' ');
                foreach (string token in f.Skip(2))
                {
                    string[] kv = token.Split(':');
                    expected.Add(new ContrafoldPairDto(int.Parse(f[0], CultureInfo.InvariantCulture), int.Parse(kv[0], CultureInfo.InvariantCulture), double.Parse(kv[1], CultureInfo.InvariantCulture)));
                }
            }

            Assert.That(r.Pairs, Is.EqualTo(expected), p.Id);
            Assert.That(r.Sequence, Has.Length.EqualTo(p.Posteriors.Split('\n', StringSplitOptions.RemoveEmptyEntries).Length), p.Id);
        }

        Assert.That(Probes.Value.Count(p => ToolResults.Value[p.Id].Posteriors.Pairs!.Length > 0), Is.GreaterThan(80));
    }

    [Test]
    public void Gamma_Cutoff_AndName_ArePassedToTheProgram()
    {
        const string seq = "GGGCGCAAAGCGCCCUUUGGGAAACCCAAAGGGGAAAUCCCCAAGGGCUUUGCCC";
        Assert.Multiple(() =>
        {
            foreach (double gamma in new[] { 0.25, 1, 6, 1024 })
                Assert.That(AlignmentTools.ContrafoldPredict(seq, gamma: gamma).Output, Is.EqualTo(ContrafoldProgram.PredictStructure(seq, gamma)), "gamma " + gamma);
            Assert.That(AlignmentTools.ContrafoldPredict(seq).Output, Is.EqualTo(ContrafoldProgram.PredictStructure(seq, ContrafoldProgram.DefaultGamma, "in")), "the default gamma of the program is 6");
            Assert.That(AlignmentTools.ContrafoldPredict(seq, name: "hairpin 1").Output, Is.EqualTo(ContrafoldProgram.PredictStructure(seq, 6, "hairpin 1")).And.StartWith(">hairpin 1\n"));
            foreach (double cutoff in new[] { 0.0001, 0.01, 0.5, 0.99 })
                Assert.That(AlignmentTools.ContrafoldPredict(seq, mode: "posteriors", cutoff: cutoff).Output, Is.EqualTo(ContrafoldProgram.PredictPosteriors(seq, cutoff)), "cutoff " + cutoff);
            int Pairs(double g) => AlignmentTools.ContrafoldPredict(seq, gamma: g).Structure!.Count(c => c == '(');
            Assert.That(Pairs(0.25), Is.LessThanOrEqualTo(Pairs(6)));
            Assert.That(Pairs(6), Is.LessThanOrEqualTo(Pairs(1024)));
            Assert.That(AlignmentTools.ContrafoldPredict(seq, mode: "posteriors", cutoff: 0.99).Pairs!.Length, Is.LessThan(AlignmentTools.ContrafoldPredict(seq, mode: "posteriors", cutoff: 0.0001).Pairs!.Length));
        });
    }

    [Test]
    public void Sequence_IsFilteredAsTheProgramDoes()
    {
        // T is read as U, white space is dropped, '.' is a gap, a letter that is not ACGU is the unknown symbol printed as n in its case
        var r = AlignmentTools.ContrafoldPredict("GGGG AAAA\nCCCC.tn x", "mea");
        Assert.Multiple(() =>
        {
            Assert.That(r.Sequence, Is.EqualTo("GGGGAAAACCCC-unn"));
            Assert.That(r.Structure, Has.Length.EqualTo(r.Sequence.Length));
        });
    }

    [Test]
    public void Refusals_AreTheOnesOfTheProgram()
    {
        Assert.Multiple(() =>
        {
            Assert.Throws<ArgumentException>(() => AlignmentTools.ContrafoldPredict(""), "Zero-length sequence read.");
            Assert.Throws<ArgumentException>(() => AlignmentTools.ContrafoldPredict(" \n\t"), "white space only is a zero-length sequence");
            Assert.Throws<ArgumentException>(() => AlignmentTools.ContrafoldPredict("GGGG1CCCC"), "a digit is an unexpected character");
            Assert.Throws<ArgumentException>(() => AlignmentTools.ContrafoldPredict("GGGG*CCCC", "posteriors"), "an unexpected character in the other mode too");
            Assert.Throws<ArgumentException>(() => AlignmentTools.ContrafoldPredict("GGGGÄCCCC"), "a character above 127");
            Assert.Throws<ArgumentException>(() => AlignmentTools.ContrafoldPredict("-.-"), "a sequence without a letter is a consensus structure line for the program");
            Assert.Throws<ArgumentNullException>(() => AlignmentTools.ContrafoldPredict(null!));
            Assert.Throws<ArgumentOutOfRangeException>(() => AlignmentTools.ContrafoldPredict("GGGGAAAACCCC", gamma: 0), "the program asserts gamma > 0");
            Assert.Throws<ArgumentOutOfRangeException>(() => AlignmentTools.ContrafoldPredict("GGGGAAAACCCC", gamma: -1), "the sweep of a negative gamma is not offered");
            Assert.Throws<ArgumentOutOfRangeException>(() => AlignmentTools.ContrafoldPredict("GGGGAAAACCCC", gamma: double.NaN));
        });
    }

    [Test]
    public void Parameters_OfTheOtherMode_AreRefusedAndNotIgnored()
    {
        const string seq = "GGGGAAAACCCC";
        Assert.Multiple(() =>
        {
            Assert.Throws<ArgumentException>(() => AlignmentTools.ContrafoldPredict(seq, "posteriors", gamma: 6), "gamma belongs to mea");
            Assert.Throws<ArgumentException>(() => AlignmentTools.ContrafoldPredict(seq, "posteriors", name: "x"), "name belongs to mea");
            Assert.Throws<ArgumentException>(() => AlignmentTools.ContrafoldPredict(seq, "mea", cutoff: 0.01), "cutoff belongs to posteriors");
            Assert.Throws<ArgumentException>(() => AlignmentTools.ContrafoldPredict(seq, "mea", name: "a\nb"), "a header is one line");
            Assert.Throws<ArgumentException>(() => AlignmentTools.ContrafoldPredict(seq, "mea", name: "a\rb"));
            Assert.Throws<ArgumentOutOfRangeException>(() => AlignmentTools.ContrafoldPredict(seq, "posteriors", cutoff: double.NaN));
            Assert.Throws<ArgumentOutOfRangeException>(() => AlignmentTools.ContrafoldPredict(seq, "posteriors", cutoff: double.PositiveInfinity));
        });
    }

    [Test]
    public void UnknownMode_IsRefused()
    {
        var e = Assert.Throws<ArgumentException>(() => AlignmentTools.ContrafoldPredict("GGGGAAAACCCC", mode: "viterbi"));
        Assert.That(e!.Message, Does.Contain("'mea' or 'posteriors'"));
        Assert.Throws<ArgumentException>(() => AlignmentTools.ContrafoldPredict("GGGGAAAACCCC", mode: "MEA"), "the mode names are case-sensitive");
    }
}
