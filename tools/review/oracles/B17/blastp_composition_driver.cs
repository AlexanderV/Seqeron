#:project ../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Alignment/Seqeron.Genomics.Alignment.csproj
#:property PublishAot=false
#:property TreatWarningsAsErrors=false
#:property RunAnalyzers=false
// Prints BlastProteinSearch HSPs (blastp -outfmt '6 sseqid evalue bitscore qstart qend sstart send') of every query of
// args[0] against args[1]; args[2] = E-value cut-off.
using Seqeron.Genomics.Alignment;

static List<(string Id, string Seq)> Read(string path)
{
    var list = new List<(string, string)>();
    foreach (var line in File.ReadLines(path))
    {
        if (line.StartsWith('>')) list.Add((line[1..], ""));
        else list[^1] = (list[^1].Item1, list[^1].Item2 + line);
    }
    return list;
}

var subjects = Read(args[1]);
var database = new BlastProteinSearch.Database(subjects.Select(s => s.Seq).ToList());
foreach (var (id, sequence) in Read(args[0]))
    foreach (var h in database.Search(sequence, new BlastProteinSearch.Options { MaxEValue = double.Parse(args[2]) }))
        Console.WriteLine($"{id} {subjects[h.SubjectIndex].Id} {h.EValue:G3} {h.BitScore:F1} {h.QueryStart + 1} {h.QueryEnd + 1} {h.SubjectStart + 1} {h.SubjectEnd + 1}");
