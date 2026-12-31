// DISORDER-PRED-001 — DISOPRED 3.1 (audit R6-A7, A7.2, F244-F246).
// Evidence: docs/Evidence/DISORDER-PRED-001-Evidence.md (DISOPRED3); TestSpec: tests/TestSpecs/DISORDER-PRED-001.md
// Source: Jones & Cozzetto 2015 Bioinformatics 31:857-863; programs and run_disopred.pl of github.com/psipred/disopred (v3.1; restricted licence: weights and the
//   dso_lib library are not distributable, so the committed data are SYNTHETIC data of the real topology).
// Oracle: disopred2, diso_neu_net, diso_neighb, combine and svm-predict compiled from that source and driven by run_disopred.pl with the PSI-BLAST step replaced by
//   a given profile (tools/review/oracles/B15/disopred3/gen_disopred3_oracle.py): TestData/Disorder/Disopred3/{data,mtx,oracle}.
//   * oracle/<id>.diso2 .nndiso .dnb .diso .pbdat: the five output files of the pipeline, compared column by column (every intermediate text is a rounded value that the next
//     program reads back, so each stage is checked against its own file).
//   * oracle_real/: the same programs with the REAL trained data/ directory (third-party, restricted): tested when SEQERON_DISOPRED_DATA points at the distribution's data/.

using System.Globalization;
using Seqeron.Genomics.Analysis;

namespace Seqeron.Genomics.Tests.Unit.Analysis;

[TestFixture]
public class DisorderPredictor_Disopred3_Tests
{
    private static string _root = null!;
    private static DisorderPredictor.Disopred3Data _data = null!;
    private static readonly string[] Cases = ["q14", "q30", "q120", "q30n", "q250n"];

    [OneTimeSetUp]
    public void Extract()
    {
        _root = Path.Combine(Path.GetTempPath(), "seqeron-disopred3-" + Guid.NewGuid().ToString("N"));
        var assembly = typeof(DisorderPredictor_Disopred3_Tests).Assembly;
        foreach (string name in assembly.GetManifestResourceNames().Where(n => n.StartsWith("Disopred3/", StringComparison.Ordinal)))
        {
            string path = Path.Combine(_root, name["Disopred3/".Length..].Replace('\\', '/'));
            Directory.CreateDirectory(Path.GetDirectoryName(path)!);
            using var input = assembly.GetManifestResourceStream(name)!;
            using var output = File.Create(path);
            input.CopyTo(output);
        }
        _data = DisorderPredictor.Disopred3Data.Load(Path.Combine(_root, "data"), Path.Combine(_root, "data", "dso_lib"));
    }

    [OneTimeTearDown]
    public void Cleanup() => Directory.Delete(_root, true);

    private static string Path_(params string[] parts) => Path.Combine([_root, .. parts]);

    private static DisorderPredictor.Disopred3Profile Profile(string id) =>
        DisorderPredictor.Disopred3Profile.Parse(File.ReadAllText(Path_("mtx", id + ".mtx")));

    // The residue rows of an output file of the programs: tokens of every line that starts with a space and has a digit in column 5.
    private static List<string[]> Rows(string path) =>
        File.ReadAllLines(path).Where(l => l.Length > 5 && l[0] == ' ' && char.IsDigit(l[4])).Select(l => l.Split(' ', StringSplitOptions.RemoveEmptyEntries)).ToList();

    private static double D(string s) => double.Parse(s, CultureInfo.InvariantCulture);

    private static void AssertMatches(string id, string oracleDir, DisorderPredictor.Disopred3Data data, int rate = 5, string diso2File = "diso2")
    {
        var profile = Profile(id);
        var result = DisorderPredictor.PredictDisopred3(profile, data, rate);
        string stem = Path.Combine(oracleDir, id);
        int n = profile.Length;

        var diso2 = Rows(stem + "." + diso2File);
        var nn = Rows(stem + ".nndiso");
        var dnb = Rows(stem + ".dnb");
        var diso = Rows(stem + ".diso");
        var pb = File.ReadAllLines(stem + ".pbdat").Where(l => !l.StartsWith('#')).Select(l => l.Split(' ', StringSplitOptions.RemoveEmptyEntries)).ToList();
        Assert.That(new[] { diso2.Count, nn.Count, dnb.Count, diso.Count, pb.Count }, Is.All.EqualTo(n), id);

        for (int i = 0; i < n; i++)
        {
            string at = $"{id} residue {i + 1}";
            Assert.That(diso2[i][1], Is.EqualTo(profile.Sequence[i].ToString()), at);
            Assert.That(result.Disopred2Score[i], Is.EqualTo(D(diso2[i][3])), at + " DISOPRED2 score");
            Assert.That(result.Disopred2SmoothedScore[i], Is.EqualTo(D(diso2[i][4])), at + " DISOPRED2 smoothed");
            Assert.That(result.Disopred2Disordered[i], Is.EqualTo(diso2[i][2] == "*"), at + " DISOPRED2 call");
            Assert.That(result.NeuralNetworkScore[i], Is.EqualTo(nn[i][2] == "." ? -D(nn[i][3]) : D(nn[i][3])), at + " network");
            Assert.That(result.NearestNeighbourScore[i], Is.EqualTo(dnb[i][2] == "." ? -int.Parse(dnb[i][3], CultureInfo.InvariantCulture) : int.Parse(dnb[i][3], CultureInfo.InvariantCulture)), at + " nearest neighbour");
            Assert.That(result.DisorderScore[i], Is.EqualTo(D(diso[i][3])), at + " combined score");
            Assert.That(result.Disordered[i], Is.EqualTo(diso[i][2] == "*"), at + " combined call");
            Assert.That(result.ProteinBindingStates[i].ToString(), Is.EqualTo(pb[i][2]), at + " protein-binding state");
            if (pb[i][3] == "NA") Assert.That(result.ProteinBindingScore[i], Is.Null, at);
            else Assert.That(result.ProteinBindingScore[i], Is.EqualTo(D(pb[i][3])), at + " protein-binding score");
        }
    }

    [TestCaseSource(nameof(Cases))]
    public void SyntheticData_EqualsTheAuthorsProgramsCompiledFromSource(string id) => AssertMatches(id, Path_("oracle"), _data);

    [TestCase("q30", 1)]
    [TestCase("q30", 10)]
    [TestCase("q250n", 1)]
    [TestCase("q250n", 10)]
    public void FalsePositiveRate_ChangesOnlyTheDisopred2Call(string id, int rate)
    {
        var profile = Profile(id);
        var at5 = DisorderPredictor.PredictDisopred3(profile, _data, 5);
        var atRate = DisorderPredictor.PredictDisopred3(profile, _data, rate);
        var oracle = Rows(Path_("oracle", $"{id}.rate{rate}.diso2"));
        for (int i = 0; i < profile.Length; i++)
            Assert.That(atRate.Disopred2Disordered[i], Is.EqualTo(oracle[i][2] == "*"), $"{id} rate {rate} residue {i + 1}");
        Assert.That(atRate.DisorderScore, Is.EqualTo(at5.DisorderScore), "the combined score does not depend on the rate");
        Assert.That(atRate.Disopred2Disordered.Count(b => b), rate == 1 ? Is.LessThanOrEqualTo(at5.Disopred2Disordered.Count(b => b)) : Is.GreaterThanOrEqualTo(at5.Disopred2Disordered.Count(b => b)));
    }

    [Test]
    public void RealTrainedData_EqualTheAuthorsProgramsCompiledFromSource()
    {
        string? dir = Environment.GetEnvironmentVariable("SEQERON_DISOPRED_DATA");
        if (string.IsNullOrEmpty(dir) || !Directory.Exists(dir))
            Assert.Ignore("SEQERON_DISOPRED_DATA (DISOPRED 3.1 data/ directory) not set; the trained data are third-party (restricted licence) and not stored.");
        var real = DisorderPredictor.Disopred3Data.Load(dir, Path_("data", "dso_lib"), Path_("data", "dso.lst"));
        foreach (string id in new[] { "q30", "q120n" })
            AssertMatches(id, Path_("oracle_real"), real);
    }

    [Test]
    public void Oracle_DiscriminatesOrderedDisorderedAndProteinBindingResidues()
    {
        string all(string ext, int column) => string.Concat(Cases.SelectMany(c => Rows(Path_("oracle", c + "." + ext)).Select(r => r[column])));
        Assert.That(all("diso", 2), Does.Contain("*").And.Contain("."));
        Assert.That(all("diso2", 2), Does.Contain("*").And.Contain("."));
        Assert.That(all("nndiso", 2), Does.Contain("*").And.Contain("."));
        Assert.That(all("dnb", 2), Does.Contain("*").And.Contain("."));
        string states = string.Concat(Cases.SelectMany(c => File.ReadAllLines(Path_("oracle", c + ".pbdat")).Where(l => !l.StartsWith('#')).Select(l => l.Split(' ', StringSplitOptions.RemoveEmptyEntries)[2])));
        Assert.That(states, Does.Contain("^").And.Contain("-").And.Contain("."));
        Assert.That(Cases.Select(c => Profile(c).Length), Does.Contain(14), "the shortest accepted sequence");
    }

    [Test]
    public void SingleSequenceProfile_IsTheSeq2MtxText()
    {
        foreach (var (id, seq) in new[] { ("q14", "MKTAYIAKQRQISF"), ("q30", "GSHMLEDPAKRQLLKAVGDGSWTEELQKHY") })
        {
            var profile = DisorderPredictor.Disopred3Profile.FromSequence(seq);
            Assert.That(profile.ToMtxText(), Is.EqualTo(File.ReadAllText(Path_("mtx", id + ".mtx")).ReplaceLineEndings("\n")), id);
            Assert.That(DisorderPredictor.Disopred3Profile.Parse(profile.ToMtxText()).Sequence, Is.EqualTo(seq));
        }
        // the single-sequence profile is accepted by the whole pipeline and is the profile of q14 / q30 in the oracle
        var r = DisorderPredictor.PredictDisopred3(DisorderPredictor.Disopred3Profile.FromSequence("mktayiakqrqisf"), _data);
        Assert.That(r.Sequence, Is.EqualTo("MKTAYIAKQRQISF"));
        Assert.That(r.DisorderScore, Is.EqualTo(DisorderPredictor.PredictDisopred3(Profile("q14"), _data).DisorderScore));
    }

    [Test]
    public void ProteinBindingStep_CanBeSkipped()
    {
        var r = DisorderPredictor.PredictDisopred3(Profile("q30"), _data, 5, proteinBinding: false);
        Assert.That(r.ProteinBindingStates, Is.Empty);
        Assert.That(r.ProteinBindingScore, Has.All.Null);
        Assert.That(r.DisorderScore, Is.EqualTo(DisorderPredictor.PredictDisopred3(Profile("q30"), _data).DisorderScore));
    }

    [Test]
    public void Deterministic_AndLibraryHasTheSixSyntheticEntries()
    {
        Assert.That(_data.LibraryEntries, Is.EqualTo(6));
        var a = DisorderPredictor.PredictDisopred3(Profile("q120"), _data);
        var b = DisorderPredictor.PredictDisopred3(Profile("q120"), _data);
        Assert.That(b.DisorderScore, Is.EqualTo(a.DisorderScore));
        Assert.That(b.ProteinBindingStates, Is.EqualTo(a.ProteinBindingStates));
    }

    [Test]
    public void Guards()
    {
        Assert.Throws<ArgumentNullException>(() => DisorderPredictor.PredictDisopred3(null!, _data));
        Assert.Throws<ArgumentNullException>(() => DisorderPredictor.PredictDisopred3(Profile("q14"), null!));
        Assert.Throws<ArgumentOutOfRangeException>(() => DisorderPredictor.PredictDisopred3(Profile("q14"), _data, 0));
        Assert.Throws<ArgumentOutOfRangeException>(() => DisorderPredictor.PredictDisopred3(Profile("q14"), _data, 11));
        Assert.Throws<ArgumentNullException>(() => DisorderPredictor.Disopred3Profile.Parse(null!));
        Assert.Throws<ArgumentNullException>(() => DisorderPredictor.Disopred3Profile.FromSequence(null!));
        Assert.Throws<ArgumentException>(() => DisorderPredictor.Disopred3Profile.FromSequence("MKTAYIAKQRQIS"));        // 13 residues
        Assert.Throws<ArgumentException>(() => DisorderPredictor.Disopred3Profile.FromSequence("MKTAYIAKQRQISF1"));
        Assert.Throws<ArgumentException>(() => DisorderPredictor.Disopred3Data.Load("", "x"));
        Assert.Throws<ArgumentException>(() => DisorderPredictor.Disopred3Data.Load("x", " "));
    }

    [Test]
    public void ProfileParse_RejectsMalformedText()
    {
        string good = File.ReadAllText(Path_("mtx", "q14.mtx"));
        Assert.Throws<FormatException>(() => DisorderPredictor.Disopred3Profile.Parse(""));
        Assert.Throws<FormatException>(() => DisorderPredictor.Disopred3Profile.Parse("abc\nMKTAYIAKQRQISF\n"));
        Assert.Throws<FormatException>(() => DisorderPredictor.Disopred3Profile.Parse(good.Replace("14\nMKT", "13\nMKT")), "line count must be n + 14");
        Assert.Throws<FormatException>(() => DisorderPredictor.Disopred3Profile.Parse(good[..good.LastIndexOf('\n', good.Length - 2)] + "\n"), "a missing row");
        Assert.Throws<FormatException>(() => DisorderPredictor.Disopred3Profile.Parse(good.Replace("MKTAYIAKQRQISF", "MKTAYIAKQRQIS1")));
        Assert.Throws<FormatException>(() => DisorderPredictor.Disopred3Profile.Parse(good.Replace("MKTAYIAKQRQISF", "MKTAYIAKQRQIS")));
        string short13 = "13\nMKTAYIAKQRQIS\n" + string.Concat(Enumerable.Repeat("0\n", 12)) + string.Concat(Enumerable.Repeat("-32768  0  \n", 13));
        Assert.Throws<FormatException>(() => DisorderPredictor.Disopred3Profile.Parse(short13), "fewer than 14 residues");
        // a row with too few values is rejected where the network programs read it
        var lines = good.Split('\n').ToList();
        lines[20] = "-32768  100  ";
        var broken = DisorderPredictor.Disopred3Profile.Parse(string.Join('\n', lines));
        Assert.Throws<FormatException>(() => DisorderPredictor.PredictDisopred3(broken, _data));
    }

    private static string Copy()
    {
        string dir = Path.Combine(_root, "copy-" + Guid.NewGuid().ToString("N"));
        Directory.CreateDirectory(dir);
        foreach (string f in Directory.GetFiles(Path_("data"))) File.Copy(f, Path.Combine(dir, Path.GetFileName(f)));
        return dir;
    }

    [TestCase("Nweights.dat")]
    [TestCase("Mweights.dat")]
    [TestCase("Cweights.dat")]
    [TestCase("2weights.dat")]
    [TestCase("linScale.dat")]
    [TestCase("weights.dat.nmr_nonpdb")]
    [TestCase("weights_comb.dat")]
    public void Load_RejectsMissingTruncatedAndNonNumericFiles(string file)
    {
        string dir = Copy();
        string text = File.ReadAllText(Path.Combine(dir, file));
        File.WriteAllText(Path.Combine(dir, file), text[..(text.Length / 2)]);
        Assert.Throws<FormatException>(() => DisorderPredictor.Disopred3Data.Load(dir, Path_("data", "dso_lib")), "truncated");
        File.WriteAllText(Path.Combine(dir, file), "x " + text);
        Assert.Throws<FormatException>(() => DisorderPredictor.Disopred3Data.Load(dir, Path_("data", "dso_lib")), "non-numeric");
        File.Delete(Path.Combine(dir, file));
        Assert.Throws<FileNotFoundException>(() => DisorderPredictor.Disopred3Data.Load(dir, Path_("data", "dso_lib")), "missing");
    }

    [Test]
    public void Load_RejectsMalformedProteinBindingModel()
    {
        string dir = Copy();
        File.WriteAllText(Path.Combine(dir, "ProtBind_IDR_Model.dat"), File.ReadAllText(Path.Combine(dir, "ProtBind_IDR_Model.dat")).Replace("rbf", "linear"));
        Assert.Throws<FormatException>(() => DisorderPredictor.Disopred3Data.Load(dir, Path_("data", "dso_lib")));
    }

    [Test]
    public void Library_SkipsCommentsDropsEntriesWithAWrongResidueCount_AndRejectsBadFiles()
    {
        string dir = Copy();
        string lib = Path.Combine(dir, "lib");
        Directory.CreateDirectory(lib);
        foreach (string f in Directory.GetFiles(Path_("data", "dso_lib"))) File.Copy(f, Path.Combine(lib, Path.GetFileName(f)));
        // (a comment is a token starting with # - the reference reads the list word by word, so "# two words" would list the second word)
        // a header that promises more residues than the file has: the entry is dropped, not an error
        string syn0 = File.ReadAllText(Path.Combine(lib, "syn0.dso"));
        File.WriteAllText(Path.Combine(lib, "short.dso"), System.Text.RegularExpressions.Regex.Replace(syn0, "^syn0 len \\d+", "short len 999"));
        File.WriteAllText(Path.Combine(dir, "dso.lst"), "#comment\nsyn0\nshort\nsyn1\n");
        var data = DisorderPredictor.Disopred3Data.Load(dir, lib);
        Assert.That(data.LibraryEntries, Is.EqualTo(2));
        // a listed file that does not exist
        File.WriteAllText(Path.Combine(dir, "dso.lst"), "syn0\nabsent\n");
        Assert.Throws<FileNotFoundException>(() => DisorderPredictor.Disopred3Data.Load(dir, lib));
        // a bad header and a bad consensus record
        File.WriteAllText(Path.Combine(lib, "badhead.dso"), "x y\n");
        File.WriteAllText(Path.Combine(dir, "dso.lst"), "badhead\n");
        Assert.Throws<FormatException>(() => DisorderPredictor.Disopred3Data.Load(dir, lib));
        File.WriteAllText(Path.Combine(lib, "badrow.dso"), "badrow len 1\n    1A *       1 2 3\n");
        File.WriteAllText(Path.Combine(dir, "dso.lst"), "badrow\n");
        Assert.Throws<FormatException>(() => DisorderPredictor.Disopred3Data.Load(dir, lib));
        // an empty library cannot predict
        File.WriteAllText(Path.Combine(dir, "dso.lst"), "#onlyacomment\n");
        var empty = DisorderPredictor.Disopred3Data.Load(dir, lib);
        Assert.Throws<InvalidOperationException>(() => DisorderPredictor.PredictDisopred3(Profile("q14"), empty));
    }

    [Test]
    public void ExplicitLibraryList_IsUsedInPlaceOfDsoLst()
    {
        string dir = Copy();
        string list = Path.Combine(dir, "my.lst");
        File.WriteAllText(list, "syn0\nsyn1\nsyn2\n");
        Assert.That(DisorderPredictor.Disopred3Data.Load(dir, Path_("data", "dso_lib"), list).LibraryEntries, Is.EqualTo(3));
    }
}
