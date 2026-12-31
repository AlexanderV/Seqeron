// DISORDER-PRED-001 — metapredict BiLSTM disorder predictor (audit R3-A10)
// Evidence: docs/Evidence/DISORDER-PRED-001-Evidence.md (section metapredict); TestSpec: tests/TestSpecs/DISORDER-PRED-001.md
// Source: idptools/metapredict 3.1.1 (MIT) backend/{encode_sequence,architectures,predictor}.py; Emenecker et al. 2021 Biophys J 120:4312.
//
// The real networks are third-party trained weights and are not stored in the repository. The locked values come from running the
// UNMODIFIED metapredict architectures.py (torch 2.16 CPU, float32) on SYNTHETIC seeded networks of the real architectures
// (V1 5x1 legacy-pickle file, V2 10x2 zip state dict, V3 LayerNorm network in a pytorch-lightning-style checkpoint with optimizer,
// loop and hyper-parameter entries; tools/review/oracles/B15/metapredict/gen_oracle.py). Parity on the real V1/V2/V3 files
// (max |diff| recorded in the Evidence) was run locally from the PyPI sdist.

using System.Globalization;
using Seqeron.Genomics.Analysis;

namespace Seqeron.Genomics.Tests.Unit.Analysis;

[TestFixture]
public class DisorderPredictor_Metapredict_Tests
{
    private static byte[] Resource(string name)
    {
        var asm = typeof(DisorderPredictor_Metapredict_Tests).Assembly;
        string resource = asm.GetManifestResourceNames().Single(n => n.EndsWith(name, StringComparison.Ordinal));
        using var s = asm.GetManifestResourceStream(resource)!;
        using var ms = new MemoryStream();
        s.CopyTo(ms);
        return ms.ToArray();
    }

    private static DisorderPredictor.MetapredictNetwork Network(DisorderPredictor.MetapredictVersion v)
    {
        string file = v switch
        {
            DisorderPredictor.MetapredictVersion.V1 => "metapredict_synth_v1.pt",
            DisorderPredictor.MetapredictVersion.V2 => "metapredict_synth_v2.pt",
            _ => "metapredict_synth_v3.ckpt",
        };
        return DisorderPredictor.MetapredictNetwork.Load(new MemoryStream(Resource(file)), v);
    }

    private static readonly Dictionary<DisorderPredictor.MetapredictVersion, DisorderPredictor.MetapredictNetwork> Networks =
        Enum.GetValues<DisorderPredictor.MetapredictVersion>().ToDictionary(v => v, Network);

    private static IEnumerable<string[]> Oracle()
    {
        using var s = new StreamReader(new MemoryStream(Resource("metapredict_synth_oracle.tsv")));
        for (string? line = s.ReadLine(); line != null; line = s.ReadLine())
            if (line.Length > 0 && line[0] != '#') yield return line.Split('\t');
    }

    private static IEnumerable<string> Cases() => Oracle().Select(r => r[1] + ":" + r[0]);

    private static string[] Row(string key) => Oracle().First(r => r[1] + ":" + r[0] == key);

    private static DisorderPredictor.MetapredictVersion Ver(string v) => Enum.Parse<DisorderPredictor.MetapredictVersion>(v);

    [TestCaseSource(nameof(Cases))]
    public void RawOutputs_MatchTorchReference(string key)
    {
        var row = Row(key);
        var expected = row[3].Split(',').Select(s => double.Parse(s, CultureInfo.InvariantCulture)).ToArray();
        var actual = DisorderPredictor.PredictMetapredict(row[2], Networks[Ver(row[1])], normalized: false);
        Assert.That(actual, Has.Length.EqualTo(row[2].Length));
        for (int i = 0; i < expected.Length; i++)
            Assert.That(actual[i], Is.EqualTo(expected[i]).Within(1e-6), $"{key}[{i}]");
    }

    [TestCaseSource(nameof(Cases))]
    public void NormalizedOutputs_AreClippedToUnitInterval(string key)
    {
        var row = Row(key);
        var expected = row[3].Split(',').Select(s => Math.Clamp(double.Parse(s, CultureInfo.InvariantCulture), 0, 1)).ToArray();
        var actual = DisorderPredictor.PredictMetapredict(row[2], Networks[Ver(row[1])]);
        for (int i = 0; i < expected.Length; i++)
            Assert.That(actual[i], Is.EqualTo(expected[i]).Within(1e-6), $"{key}[{i}]");
    }

    [Test]
    public void Clip_IsExercisedByTheOracle()
    {
        var all = Oracle().SelectMany(r => r[3].Split(',').Select(s => double.Parse(s, CultureInfo.InvariantCulture))).ToArray();
        Assert.That(all.Min(), Is.LessThan(0));
        Assert.That(all.Max(), Is.GreaterThan(1));
    }

    [Test]
    public void LowercaseInput_IsUpperCased()
    {
        var net = Networks[DisorderPredictor.MetapredictVersion.V3];
        Assert.That(DisorderPredictor.PredictMetapredict("acdefghiklmn", net),
            Is.EqualTo(DisorderPredictor.PredictMetapredict("ACDEFGHIKLMN", net)));
    }

    [Test]
    public void ArchitectureIsReadFromTheFile()
    {
        var v1 = Networks[DisorderPredictor.MetapredictVersion.V1];
        var v2 = Networks[DisorderPredictor.MetapredictVersion.V2];
        var v3 = Networks[DisorderPredictor.MetapredictVersion.V3];
        Assert.That((v1.HiddenSize, v1.LayerCount), Is.EqualTo((5, 1)));
        Assert.That((v2.HiddenSize, v2.LayerCount), Is.EqualTo((10, 2)));
        Assert.That((v3.HiddenSize, v3.LayerCount), Is.EqualTo((12, 2)));
        Assert.That(new[] { v1.DefaultThreshold, v2.DefaultThreshold, v3.DefaultThreshold }, Is.EqualTo(new[] { 0.42, 0.5, 0.5 }));
    }

    [Test]
    public void SingleResidueSequence_ReturnsOneScore() =>
        Assert.That(DisorderPredictor.PredictMetapredict("M", Networks[DisorderPredictor.MetapredictVersion.V2]), Has.Length.EqualTo(1));

    [TestCase("")]
    [TestCase(null)]
    public void EmptySequence_Throws(string? seq) =>
        Assert.That(() => DisorderPredictor.PredictMetapredict(seq!, Networks[DisorderPredictor.MetapredictVersion.V1]), NUnit.Framework.Throws.InstanceOf<ArgumentException>());

    [TestCase("ACDXK")]
    [TestCase("AC*")]
    [TestCase("ACD\u017fK")]   // R6-A8: U+017F is not 'S' (Python upper() folds it, the library convention does not)
    [TestCase("ACDBK")]
    public void NonStandardResidue_Throws(string seq) =>
        Assert.That(() => DisorderPredictor.PredictMetapredict(seq, Networks[DisorderPredictor.MetapredictVersion.V1]), NUnit.Framework.Throws.InstanceOf<ArgumentException>().With.Message.Contains("Invalid amino acid"));

    [Test]
    public void NullNetwork_Throws() =>
        Assert.That(() => DisorderPredictor.PredictMetapredict("ACD", null!), NUnit.Framework.Throws.TypeOf<ArgumentNullException>());

    [Test]
    public void V3File_LoadedAsV2_IsRejected() =>
        Assert.That(() => DisorderPredictor.MetapredictNetwork.Load(new MemoryStream(Resource("metapredict_synth_v3.ckpt")), DisorderPredictor.MetapredictVersion.V2),
            NUnit.Framework.Throws.TypeOf<FormatException>());

    [Test]
    public void V2File_LoadedAsV3_IsRejected() =>
        Assert.That(() => DisorderPredictor.MetapredictNetwork.Load(new MemoryStream(Resource("metapredict_synth_v2.pt")), DisorderPredictor.MetapredictVersion.V3),
            NUnit.Framework.Throws.TypeOf<FormatException>());

    [Test]
    public void GarbageFile_ThrowsFormatException() =>
        Assert.That(() => DisorderPredictor.MetapredictNetwork.Load(new MemoryStream(new byte[] { 1, 2, 3, 4, 5, 6, 7, 8 }), DisorderPredictor.MetapredictVersion.V1),
            NUnit.Framework.Throws.TypeOf<FormatException>());

    [Test]
    public void LoadFromPath_ResolvesDefaultFileNameInDirectory()
    {
        string dir = Path.Combine(Path.GetTempPath(), "mp_" + Guid.NewGuid().ToString("N"));
        string nets = Path.Combine(dir, "metapredict", "backend", "networks");
        Directory.CreateDirectory(nets);
        try
        {
            File.WriteAllBytes(Path.Combine(nets, DisorderPredictor.MetapredictNetwork.DefaultFileName(DisorderPredictor.MetapredictVersion.V2)), Resource("metapredict_synth_v2.pt"));
            var net = DisorderPredictor.MetapredictNetwork.LoadFromPath(dir, DisorderPredictor.MetapredictVersion.V2);
            Assert.That(net.HiddenSize, Is.EqualTo(10));
            Assert.That(() => DisorderPredictor.MetapredictNetwork.LoadFromPath(dir, DisorderPredictor.MetapredictVersion.V1), NUnit.Framework.Throws.TypeOf<FileNotFoundException>());
        }
        finally { Directory.Delete(dir, true); }
    }

    [Test]
    public void DefaultFileNames_MatchMetapredictNetworkParameters()
    {
        Assert.That(DisorderPredictor.MetapredictNetwork.DefaultFileName(DisorderPredictor.MetapredictVersion.V1), Is.EqualTo("meta_predict_disorder_100e_v1.pt"));
        Assert.That(DisorderPredictor.MetapredictNetwork.DefaultFileName(DisorderPredictor.MetapredictVersion.V2), Is.EqualTo("metameta_2_7_22_nl2_hs20_b32_V3.pt"));
        Assert.That(DisorderPredictor.MetapredictNetwork.DefaultFileName(DisorderPredictor.MetapredictVersion.V3), Is.EqualTo("epoch099_val_loss1107.08.ckpt"));
    }
}
