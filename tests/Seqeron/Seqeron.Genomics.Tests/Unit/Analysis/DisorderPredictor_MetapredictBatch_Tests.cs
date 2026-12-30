// DISORDER-PRED-001 — metapredict predict_all, percent_disorder, predict_disorder_fasta, predict_pLDDT_fasta (audit R5-A10)
// Evidence: docs/Evidence/DISORDER-PRED-001-Evidence.md (section metapredict batch); TestSpec: tests/TestSpecs/DISORDER-PRED-001.md
// Source: idptools/metapredict 3.1.1 (MIT) meta.py; protfasta 0.1.28 read_fasta(invalid_sequence_action).
// Locked values: tools/review/oracles/B15/metapredict/gen_all_oracle.py = the UNMODIFIED metapredict.meta functions run with the five SYNTHETIC
// seeded networks of the earlier oracles (only predictor.get_model replaced): metapredict_synth_{all,percent,fasta}_oracle.tsv, metapredict_synth_fasta.fasta.

using System.Globalization;
using Seqeron.Genomics.Analysis;

namespace Seqeron.Genomics.Tests.Unit.Analysis;

[TestFixture]
public class DisorderPredictor_MetapredictBatch_Tests
{
    private static byte[] Resource(string name)
    {
        var asm = typeof(DisorderPredictor_MetapredictBatch_Tests).Assembly;
        string resource = asm.GetManifestResourceNames().Single(n => n.EndsWith(name, StringComparison.Ordinal));
        using var s = asm.GetManifestResourceStream(resource)!;
        using var ms = new MemoryStream();
        s.CopyTo(ms);
        return ms.ToArray();
    }

    private static IEnumerable<string[]> Rows(string name)
    {
        using var s = new StreamReader(new MemoryStream(Resource(name)));
        for (string? line = s.ReadLine(); line != null; line = s.ReadLine())
            if (line.Length > 0 && line[0] != '#') yield return line.Split('\t');
    }

    private static double[] Doubles(string csv) => csv.Split(',').Select(v => double.Parse(v, CultureInfo.InvariantCulture)).ToArray();

    private static DisorderPredictor.MetapredictNetwork Disorder(string v) => DisorderPredictor.MetapredictNetwork.Load(
        new MemoryStream(Resource($"metapredict_synth_{v.ToLowerInvariant()}." + (v == "V3" ? "ckpt" : "pt"))), Enum.Parse<DisorderPredictor.MetapredictVersion>(v));

    private static DisorderPredictor.MetapredictNetwork Plddt(string v) => DisorderPredictor.MetapredictNetwork.Load(
        new MemoryStream(Resource(v == "V1" ? "metapredict_synth_plddt_v1.pt" : "metapredict_synth_plddt_v2.ckpt")), Enum.Parse<DisorderPredictor.PlddtVersion>(v));

    private static readonly Dictionary<string, DisorderPredictor.MetapredictNetwork> D = new[] { "V1", "V2", "V3" }.ToDictionary(v => v, Disorder);
    private static readonly Dictionary<string, DisorderPredictor.MetapredictNetwork> P = new[] { "V1", "V2" }.ToDictionary(v => v, Plddt);
    private static DisorderPredictor.MetapredictNetworkSet Set => new(D["V1"], D["V2"], D["V3"], P["V1"], P["V2"]);

    private static void AssertClose(double[] actual, double[] expected, double tol, string what)
    {
        Assert.That(actual, Has.Length.EqualTo(expected.Length), what);
        for (int i = 0; i < expected.Length; i++) Assert.That(actual[i], Is.EqualTo(expected[i]).Within(tol), $"{what}[{i}]");
    }

    // ---------------------------------------------------------------- predict_all

    private static IEnumerable<string> AllCases() => Rows("metapredict_synth_all_oracle.tsv").Select(r => r[0]);

    [TestCaseSource(nameof(AllCases))]
    public void PredictAll_MatchesMetapredictPredictAll(string name)
    {
        var row = Rows("metapredict_synth_all_oracle.tsv").First(r => r[0] == name);
        var all = DisorderPredictor.PredictMetapredictAll(row[1], Set);
        // float32 reference vs double evaluation, then 4-decimal rounding: a value within 1e-6 of a rounding tie can move one 1e-4 step
        AssertClose(all.PlddtV1, Doubles(row[2]), 1.1e-4, name + " pLDDT V1");
        AssertClose(all.PlddtV2, Doubles(row[3]), 1.1e-4, name + " pLDDT V2");
        AssertClose(all.DisorderV1, Doubles(row[4]), 1.1e-4, name + " V1");
        AssertClose(all.DisorderV2, Doubles(row[5]), 1.1e-4, name + " V2");
        AssertClose(all.DisorderV3, Doubles(row[6]), 1.1e-4, name + " V3");
    }

    [Test]
    public void PredictAll_EqualsTheSingleNetworkCalls()
    {
        const string s = "MQIFVKTLTGKTITLEVEPSDTIENVK";
        var all = DisorderPredictor.PredictMetapredictAll(s, Set);
        Assert.That(all.DisorderV2, Is.EqualTo(DisorderPredictor.PredictMetapredict(s, D["V2"]).Select(DisorderPredictor.RoundToFourDecimalsSingle).ToArray()));
        Assert.That(all.PlddtV2, Is.EqualTo(DisorderPredictor.PredictPlddt(s, P["V2"], returnDecimals: true, roundValues: true)));
        var raw = DisorderPredictor.PredictMetapredictAll(s, Set, roundValues: false);
        Assert.That(raw.DisorderV3, Is.EqualTo(DisorderPredictor.PredictMetapredict(s, D["V3"])));
    }

    [Test]
    public void PredictAll_RejectsBadInput()
    {
        Assert.Throws<ArgumentException>(() => DisorderPredictor.PredictMetapredictAll("", Set));
        Assert.Throws<ArgumentException>(() => DisorderPredictor.PredictMetapredictAll("MKVB", Set));
        Assert.Throws<ArgumentException>(() => DisorderPredictor.PredictMetapredictAll("MKV", new DisorderPredictor.MetapredictNetworkSet(P["V1"], D["V2"], D["V3"], P["V1"], P["V2"])));
    }

    // ---------------------------------------------------------------- percent_disorder

    private static IEnumerable<string> PercentCases() => Rows("metapredict_synth_percent_oracle.tsv").Select(r => $"{r[0]}:{r[1]}:{r[2]}:{r[3]}");

    [TestCaseSource(nameof(PercentCases))]
    public void PercentDisorder_MatchesMetapredictPercentDisorder(string key)
    {
        var row = Rows("metapredict_synth_percent_oracle.tsv").First(r => $"{r[0]}:{r[1]}:{r[2]}:{r[3]}" == key);
        double? thr = row[3] == "default" ? null : double.Parse(row[3], CultureInfo.InvariantCulture);
        var mode = row[2] == "threshold" ? DisorderPredictor.PercentDisorderMode.Threshold : DisorderPredictor.PercentDisorderMode.DisorderDomains;
        double expected = double.Parse(row[5], CultureInfo.InvariantCulture);
        double actual = DisorderPredictor.PercentDisorder(row[4], D[row[1]], thr, mode);
        // a score within float32 error (1e-6) of the threshold or of a rounding tie would move one residue (100 / n); the oracle sequences are not that close
        Assert.That(actual, Is.EqualTo(expected).Within(1e-9), key);
    }

    [Test]
    public void PercentDisorder_OracleSpansZeroPartialAndFull()
    {
        var values = Rows("metapredict_synth_percent_oracle.tsv").Select(r => double.Parse(r[5], CultureInfo.InvariantCulture)).ToArray();
        Assert.That(values.Any(v => v == 0), Is.True);
        Assert.That(values.Any(v => v == 100), Is.True);
        Assert.That(values.Count(v => v > 0 && v < 100), Is.GreaterThan(30));
        Assert.That(Rows("metapredict_synth_percent_oracle.tsv").Any(r => r[2] == "disorder_domains" && double.Parse(r[5], CultureInfo.InvariantCulture) is > 0 and < 100), Is.True);
    }

    [Test]
    public void PercentDisorder_Guards()
    {
        Assert.Throws<ArgumentException>(() => DisorderPredictor.PercentDisorder("", D["V2"]));
        Assert.Throws<ArgumentException>(() => DisorderPredictor.PercentDisorder("MKV", P["V1"]));
        Assert.Throws<ArgumentOutOfRangeException>(() => DisorderPredictor.PercentDisorder("MKV", D["V2"], 1.5));
        Assert.Throws<ArgumentOutOfRangeException>(() => DisorderPredictor.PercentDisorder("MKV", D["V2"], double.NaN));
        Assert.Throws<ArgumentOutOfRangeException>(() => DisorderPredictor.PercentDisorder("MKV", D["V2"], null, (DisorderPredictor.PercentDisorderMode)7));
    }

    // ---------------------------------------------------------------- FASTA batch

    private static (string, string)[] FastaRecords()
    {
        // read as a protein FASTA: header = whole line after '>', sequence lines joined
        var records = new List<(string, string)>();
        string? header = null; var seq = new System.Text.StringBuilder();
        foreach (string line in System.Text.Encoding.UTF8.GetString(Resource("metapredict_synth_fasta.fasta")).Split('\n'))
        {
            if (line.StartsWith('>'))
            {
                if (header != null) records.Add((header, seq.ToString()));
                header = line[1..];
                seq.Clear();
            }
            else
            {
                seq.Append(line.Trim('\r'));
            }
        }
        if (header != null) records.Add((header, seq.ToString()));
        return records.ToArray();
    }

    private static IEnumerable<string> FastaCases() => Rows("metapredict_synth_fasta_oracle.tsv").Select(r => $"{r[1]}:{r[2]}:{r[0]}");

    [TestCaseSource(nameof(FastaCases))]
    public void Fasta_MatchesMetapredictFastaFunctions(string key)
    {
        var row = Rows("metapredict_synth_fasta_oracle.tsv").First(r => $"{r[1]}:{r[2]}:{r[0]}" == key);
        var records = row[2] == "disorder"
            ? DisorderPredictor.PredictMetapredictFasta(FastaRecords(), D[row[1]])
            : DisorderPredictor.PredictPlddtFasta(FastaRecords(), P[row[1]]);
        var got = records.Single(r => r.Header == row[0]);
        Assert.That(got.Sequence, Is.EqualTo(row[3]));
        AssertClose(got.Scores, Doubles(row[4]), row[2] == "disorder" ? 1.1e-4 : 3e-4, key);
    }

    [Test]
    public void Fasta_OracleCoversAllRecordsAndOrder()
    {
        Assert.That(Rows("metapredict_synth_fasta_oracle.tsv").Count(), Is.EqualTo(4 * 5));
        var records = DisorderPredictor.PredictMetapredictFasta(FastaRecords(), D["V2"]);
        Assert.That(records.Select(r => r.Header), Is.EqualTo(FastaRecords().Select(r => r.Item1)));
        Assert.That(records[0].Header, Is.EqualTo("sp|TEST1|messy one OS=Homo sapiens"));
        Assert.That(records[1].Sequence, Is.EqualTo("AGNQCEKRAAGGPSW"));   // protfasta convert: X->G B->N Z->Q U->C, '-' and ' ' deleted
    }

    [Test]
    public void InvalidSequenceActions_FollowProtfasta()
    {
        // protfasta 0.1.28 read_fasta on ">a mkvlX-  >b ACDE1  >c AC DE" gave: ignore {a: MKVLX-, b: ACDE1, c: 'AC DE'}; remove {};
        // convert-ignore {MKVLG, ACDE1, ACDE}; convert-remove {a: MKVLG, c: ACDE}; fail / convert (b: '1' remains) -> error
        var input = new[] { ("a", "mkvlX-"), ("b", "ACDE1"), ("c", "AC DE") };
        Assert.That(DisorderPredictor.PrepareFastaRecords(input, DisorderPredictor.InvalidSequenceAction.Ignore), Is.EqualTo(new[] { ("a", "MKVLX-"), ("b", "ACDE1"), ("c", "AC DE") }));
        Assert.That(DisorderPredictor.PrepareFastaRecords(input, DisorderPredictor.InvalidSequenceAction.Remove), Is.Empty);
        Assert.That(DisorderPredictor.PrepareFastaRecords(input, DisorderPredictor.InvalidSequenceAction.ConvertIgnore), Is.EqualTo(new[] { ("a", "MKVLG"), ("b", "ACDE1"), ("c", "ACDE") }));
        Assert.That(DisorderPredictor.PrepareFastaRecords(input, DisorderPredictor.InvalidSequenceAction.ConvertRemove), Is.EqualTo(new[] { ("a", "MKVLG"), ("c", "ACDE") }));
        Assert.Throws<FormatException>(() => DisorderPredictor.PrepareFastaRecords(input, DisorderPredictor.InvalidSequenceAction.Fail));
        Assert.Throws<FormatException>(() => DisorderPredictor.PrepareFastaRecords(input, DisorderPredictor.InvalidSequenceAction.Convert));
    }

    [Test]
    public void Fasta_ProtfastaErrors()
    {
        // protfasta: duplicate header, header without sequence, conversion that leaves nothing -> ProtfastaException
        Assert.Throws<FormatException>(() => DisorderPredictor.PrepareFastaRecords(new[] { ("a", "AC"), ("a", "DE") }));
        Assert.Throws<FormatException>(() => DisorderPredictor.PrepareFastaRecords(new[] { ("a", "") }));
        Assert.Throws<FormatException>(() => DisorderPredictor.PrepareFastaRecords(new[] { ("a", "*") }));
        Assert.That(DisorderPredictor.PrepareFastaRecords(new[] { ("a", "AC"), ("b", "AC") }), Has.Count.EqualTo(2));   // identical sequences are fine (duplicate_sequence_action='ignore')
        Assert.Throws<ArgumentNullException>(() => DisorderPredictor.PrepareFastaRecords(null!));
        Assert.Throws<ArgumentException>(() => DisorderPredictor.PredictMetapredictFasta(new[] { ("a", "MKVB") }, D["V2"], invalidSequenceAction: DisorderPredictor.InvalidSequenceAction.Ignore));
    }
}
