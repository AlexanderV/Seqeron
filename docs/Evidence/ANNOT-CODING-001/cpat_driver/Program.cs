// usage: train  SETS_DIR OUT_MODEL.txt OUT_TRAIN_REPORT.json [ORGANISM=human]
//        score  MODEL.txt|<built-in name: human, mouse, fly, zebrafish> FASTA OUT.tsv    (best-ORF coding probability, CPAT defaults; one row per transcript)
using System.Globalization;
using System.Text.Json;
using Seqeron.Genomics.Annotation;
using static Seqeron.Genomics.Annotation.GenomeAnnotator;

static IEnumerable<(string Id, string Seq)> ReadFasta(string path)
{
    string? id = null; var sb = new System.Text.StringBuilder();
    foreach (var line in File.ReadLines(path))
    {
        if (line.StartsWith('>')) { if (id != null) yield return (id, sb.ToString()); id = line[1..]; sb.Clear(); }
        else sb.Append(line.Trim());
    }
    if (id != null) yield return (id, sb.ToString());
}

if (args[0] == "train")
{
    string dir = args[1];
    var codingMrna = ReadFasta(Path.Combine(dir, "train_coding_mrna.fa")).Select(r => r.Seq).ToList();
    var codingCds = ReadFasta(Path.Combine(dir, "train_coding_cds.fa")).Select(r => r.Seq).ToList();
    var noncoding = ReadFasta(Path.Combine(dir, "train_noncoding.fa")).Select(r => r.Seq).ToList();
    var r = CpatModel.Train(codingMrna, noncoding, codingCds);
    var m = r.Model;
    var lines = new List<string> { "# CPAT-style logistic model trained by Seqeron CpatModel.Train; provenance in cpat_" + (args.Length > 4 ? args[4] : "human") + "_model.LICENSE.md" };
    lines.AddRange(m.ToModelText());
    File.WriteAllLines(args[2], lines);
    var rep = new
    {
        codingSamples = r.CodingSamples, noncodingSamples = r.NoncodingSamples, deviance = r.Deviance, iterations = r.Iterations, converged = r.Converged,
        trainSensitivity = r.Sensitivity, trainSpecificity = r.Specificity, cutoff = m.CodingProbabilityCutoff,
        intercept = m.Intercept, mrna = m.MrnaLengthCoefficient, orf = m.OrfLengthCoefficient, fickett = m.FickettCoefficient, hexamer = m.HexamerCoefficient,
    };
    File.WriteAllText(args[3], JsonSerializer.Serialize(rep, new JsonSerializerOptions { WriteIndented = true }));
    Console.WriteLine(JsonSerializer.Serialize(rep));
}
else if (args[0] == "score")
{
    var model = CpatModel.BuiltInNames.Contains(args[1], StringComparer.OrdinalIgnoreCase) ? CpatModel.BuiltIn(args[1]) : CpatModel.ParseModel(File.ReadAllLines(args[1]));
    var recs = ReadFasta(args[2]).ToList();
    var res = new string[recs.Count];
    Parallel.For(0, recs.Count, i =>
    {
        var (cands, best) = PredictCodingProbabilityWithBest(recs[i].Seq, model);
        res[i] = best < 0 ? $"{recs[i].Id}\tNA\t0" : $"{recs[i].Id}\t{cands[best].CodingProbability.ToString("R", CultureInfo.InvariantCulture)}\t{cands[best].OrfLength}";
    });
    File.WriteAllLines(args[3], res);
}
