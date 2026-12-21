// usage: train   GENOMES.tsv GENOME_DIR OUT_MODELS.txt [maxParallel=3]   train one model per role=train genome (RefSeq FASTA, gz), write the model text
//        predict CONTIGS.fa MODELS.txt|builtin OUT.tsv                     metagenomic gene finding per contig: contig, start, end, strand (1-based), left_partial, right_partial, model, score
//        gzip    IN OUT                                                    gzip a file (embedded-resource form of the models)
using System.Globalization;
using System.IO.Compression;
using Seqeron.Genomics.Annotation;

static IEnumerable<(string Id, string Seq)> ReadFasta(Stream s)
{
    using var r = new StreamReader(s);
    string? id = null; var sb = new System.Text.StringBuilder();
    string? line;
    while ((line = r.ReadLine()) is not null)
    {
        if (line.StartsWith('>')) { if (id != null) yield return (id, sb.ToString()); id = line[1..].Split(' ')[0]; sb.Clear(); }
        else sb.Append(line.Trim());
    }
    if (id != null) yield return (id, sb.ToString());
}

static IEnumerable<(string Id, string Seq)> ReadFastaFile(string path) =>
    path.EndsWith(".gz") ? ReadFasta(new GZipStream(File.OpenRead(path), CompressionMode.Decompress)) : ReadFasta(File.OpenRead(path));

static int TableOf(string organism) =>
    organism.StartsWith("Mycoplasm") || organism.StartsWith("Ureaplasma") || organism.StartsWith("Spiroplasma") || organism.StartsWith("Mesoplasma") ? 4 : 11;

if (args[0] == "train")
{
    var rows = File.ReadAllLines(args[1]).Skip(1).Select(l => l.Split('\t')).Where(f => f[0] == "train").ToList();
    int par = args.Length > 4 ? int.Parse(args[4]) : 3;
    var blocks = new (int Table, double Gc, string Acc, IReadOnlyList<string> Lines)[rows.Count];
    Parallel.For(0, rows.Count, new ParallelOptions { MaxDegreeOfParallelism = par }, i =>
    {
        var f = rows[i]; string acc = f[2], org = f[4]; int table = TableOf(org);
        var recs = ReadFastaFile(Path.Combine(args[2], acc + "_genomic.fna.gz")).Select(r => r.Seq.ToUpperInvariant()).ToList();
        var sw = System.Diagnostics.Stopwatch.StartNew();
        var m = GenomeAnnotator.TrainRbsModel(recs, table);
        int total = recs.Sum(r => r.Length);
        string desc = $"{org}; {recs.Count} record(s), {total} nt; GC {m.TrainingGcContent * 100:F1}%; translation table {table}; SD {(m.UsesShineDalgarno ? "yes" : "no")}";
        blocks[i] = (table, m.TrainingGcContent, acc, m.ToModelText(acc, desc));
        Console.Error.WriteLine($"{acc} {org}: trained in {sw.Elapsed.TotalSeconds:F0} s ({desc})");
    });
    var lines = new List<string> { "# Seqeron built-in metagenomic models: one Prodigal-trained model per RefSeq genome (see prodigal_meta_models.LICENSE.md)" };
    foreach (var b in blocks.OrderByDescending(b => b.Table).ThenBy(b => b.Gc).ThenBy(b => b.Acc, StringComparer.Ordinal)) lines.AddRange(b.Lines);
    File.WriteAllLines(args[3], lines);
}
else if (args[0] == "predict")
{
    IReadOnlyList<RbsModel> models;
    if (args[2] == "builtin") models = GenomeAnnotator.BuiltInMetagenomicModels;
    else models = RbsModel.ParseModels(File.ReadAllLines(args[2]));
    var recs = ReadFastaFile(args[1]).ToList();
    var res = new string[recs.Count][];
    Parallel.For(0, recs.Count, new ParallelOptions { MaxDegreeOfParallelism = 4 }, i =>
    {
        var p = GenomeAnnotator.PredictGenesMetagenomic(recs[i].Seq, "g", models);
        res[i] = p.Genes.Select(g =>
        {
            string part = g.Attributes["partial"];
            return string.Join('\t', recs[i].Id, (g.Start + 1).ToString(), g.End.ToString(), g.Strand.ToString(), part[0].ToString(), part[1].ToString(),
                g.Attributes["model"], p.PathScore.ToString("F2", CultureInfo.InvariantCulture));
        }).ToArray();
    });
    File.WriteAllLines(args[3], new[] { "contig\tstart\tend\tstrand\tleft_partial\tright_partial\tmodel\tscore" }.Concat(res.SelectMany(x => x)));
}
else if (args[0] == "gzip")
{
    using var src = File.OpenRead(args[1]);
    using var dst = new GZipStream(File.Create(args[2]), CompressionLevel.SmallestSize);
    src.CopyTo(dst);
}
