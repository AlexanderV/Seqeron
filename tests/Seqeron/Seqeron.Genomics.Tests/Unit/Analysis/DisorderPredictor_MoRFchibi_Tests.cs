// DISORDER-MORF-001 — MoRFchibi 2.0 (MC2) CNN ensemble (audit A20)
// Evidence: docs/Evidence/DISORDER-MORF-001-Evidence.md (section MoRFchibi 2.0)
// TestSpec: tests/TestSpecs/DISORDER-MORF-001.md
// Source: NawarMalhis/MC2 (lib.py score_ensemble / get_features_p / assemble_features_one / smooth, models.py C3F2, Bayes.py
//         bayes_evidence), Malhis et al., MoRFchibi 2.0.
//
// The trained weights (Models/MM0..3.cnn, 29 MB) and tables (Stuff/*.tsv) of MC2 are not redistributable (the repository has no
// licence) and are far too large to store; the locked values are therefore produced by running the UNMODIFIED MC2 lib.py
// (torch 2.16 CPU, numpy float32) with SYNTHETIC parameters of identical shape and format:
//   weights  (((i*37 + s*101 + m*53) % 211) - 105) / DIV[s]    (s = storage 0..9 in state_dict order, m = model 0..3,
//            float32), DIV = 400,2000,600,2000,800,2000,2500,2000,60,2000;  the zip/pickle container is a genuine torch.save file
//            (data.pkl embedded, the raw storages regenerated here)
//   P.tsv    ((i*3 + j*5) % 17 - 8)/3.0  (2 decimals);   LNPPI.tsv ((t*7 + r*11) % 23 + 20)*3.1 (4 decimals), tracks
//            Linker,IDR,PDB,P_bind,N_bind, the IDR/W line omitted (exercises the default 50.0);   priors 0.1485 0.1728 0.1662 0.167
// Parity on the real MC2 files (p53, α-synuclein, ...) is recorded in the Evidence (max |Δ| 4.8e-7).

using System.Globalization;
using Seqeron.Genomics.Tests.Helpers;

namespace Seqeron.Genomics.Tests.Unit.Analysis;

[TestFixture]
public class DisorderPredictor_MoRFchibi_Tests
{
    private static DisorderPredictor.MoRFchibiParameters Parameters() =>
        DisorderPredictor.MoRFchibiParameters.Load(
            Enumerable.Range(0, 4).Select(m => (Stream)Mc2SyntheticFiles.ModelZip(m)).ToArray(),
            new StringReader(Mc2SyntheticFiles.PotentialTable()), new StringReader(Mc2SyntheticFiles.CountTable()),
            new StringReader(Mc2SyntheticFiles.PriorTable));

    private static readonly Lazy<DisorderPredictor.MoRFchibiParameters> Shared = new(Parameters);

    private static IEnumerable<string[]> Oracle()
    {
        using var s = new StreamReader(new MemoryStream(Mc2SyntheticFiles.ResourceBytes("mc2_synth_oracle.tsv")));
        for (string? line = s.ReadLine(); line != null; line = s.ReadLine())
            if (line.Length > 0 && line[0] != '#') yield return line.Split('\t');
    }

    private static IEnumerable<string> Names() => Oracle().Select(r => r[0]);

    [TestCaseSource(nameof(Names))]
    public void Scores_MatchMc2Reference(string name)
    {
        var row = Oracle().First(r => r[0] == name);
        var expected = row[2].Split(',').Select(s => double.Parse(s, CultureInfo.InvariantCulture)).ToArray();
        var actual = DisorderPredictor.PredictMoRFchibi(row[1], Shared.Value);
        Assert.That(actual, Has.Length.EqualTo(row[1].Length));
        Assert.That(expected, Has.Length.EqualTo(row[1].Length));
        for (int i = 0; i < expected.Length; i++)
            Assert.That(actual[i], Is.EqualTo(expected[i]).Within(2e-6), $"{name}[{i}]");
    }

    [Test]
    public void LowercaseInput_IsUpperCased()
    {
        var row = Oracle().First(r => r[0] == "S37");
        Assert.That(DisorderPredictor.PredictMoRFchibi(row[1].ToLowerInvariant(), Shared.Value),
            Is.EqualTo(DisorderPredictor.PredictMoRFchibi(row[1], Shared.Value)));
    }

    [Test]
    public void SingleResidue_ScoreFollowsBayesEvidenceOfModelOutputs()
    {
        // 1 residue -> one window; the reference value is locked by the oracle (S1); here the length contract.
        var one = DisorderPredictor.PredictMoRFchibi("M", Shared.Value);
        Assert.That(one, Has.Length.EqualTo(1));
    }

    [Test]
    public void Contracts()
    {
        Assert.Throws<ArgumentNullException>(() => DisorderPredictor.PredictMoRFchibi("MKV", null!));
        Assert.Throws<ArgumentException>(() => DisorderPredictor.PredictMoRFchibi("", Shared.Value));
        // lib.get_features_p indexes p_dict[seq[0]] (KeyError for a non-standard first residue)
        Assert.Throws<ArgumentException>(() => DisorderPredictor.PredictMoRFchibi("XMKV", Shared.Value));
        Assert.Throws<ArgumentException>(() => DisorderPredictor.MoRFchibiParameters.LoadFromDirectory(""));
        Assert.Throws<FormatException>(() => DisorderPredictor.MoRFchibiParameters.Load(
            new[] { (Stream)Mc2SyntheticFiles.ModelZip(0) }, new StringReader(Mc2SyntheticFiles.PotentialTable()), new StringReader(Mc2SyntheticFiles.CountTable()), new StringReader(Mc2SyntheticFiles.PriorTable)));
        Assert.Throws<FormatException>(() => DisorderPredictor.MoRFchibiParameters.Load(
            Enumerable.Range(0, 4).Select(m => (Stream)Mc2SyntheticFiles.ModelZip(m)).ToArray(),
            new StringReader(Mc2SyntheticFiles.PotentialTable()), new StringReader(Mc2SyntheticFiles.CountTable()), new StringReader("0\t0.1\n")));
        Assert.Throws<FormatException>(() => DisorderPredictor.MoRFchibiParameters.Load(
            Enumerable.Range(0, 4).Select(m => (Stream)Mc2SyntheticFiles.ModelZip(m)).ToArray(),
            new StringReader(Mc2SyntheticFiles.PotentialTable()), new StringReader("PDB\tA\t1\n"), new StringReader(Mc2SyntheticFiles.PriorTable)));
    }

    [Test]
    public void CorruptCheckpoint_Throws()
    {
        var bad = new byte[] { 0x80, 0x02, 0xFF, (byte)'.' };
        Assert.Throws<FormatException>(() => DisorderPredictor.MoRFchibiParameters.Load(
            new[] { Mc2SyntheticFiles.ModelZip(0, bad), Mc2SyntheticFiles.ModelZip(1), Mc2SyntheticFiles.ModelZip(2), Mc2SyntheticFiles.ModelZip(3) },
            new StringReader(Mc2SyntheticFiles.PotentialTable()), new StringReader(Mc2SyntheticFiles.CountTable()), new StringReader(Mc2SyntheticFiles.PriorTable)));
        Assert.Throws<FormatException>(() => DisorderPredictor.MoRFchibiParameters.Load(
            new[] { (Stream)new MemoryStream(new byte[] { 1, 2, 3 }), Mc2SyntheticFiles.ModelZip(1), Mc2SyntheticFiles.ModelZip(2), Mc2SyntheticFiles.ModelZip(3) },
            new StringReader(Mc2SyntheticFiles.PotentialTable()), new StringReader(Mc2SyntheticFiles.CountTable()), new StringReader(Mc2SyntheticFiles.PriorTable)));
    }
}
