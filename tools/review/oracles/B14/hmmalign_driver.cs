// C# side of hmmalign_oracle.py (PROTMOTIF-HMM-001, AlignSequence). Run by the oracle:
//   dotnet run -c Release hmmalign_driver.cs -- cases.jsonl results.jsonl
// Each input line is {"hmm": path, "seqs": [..]}; each output line is the list of results (null or [from,to,hmmFrom,hmmTo,path,target,pp,columns]).
#:project ../../../../src/Seqeron/Algorithms/Seqeron.Genomics.Analysis/Seqeron.Genomics.Analysis.csproj
#:property PublishAot=false
#:property TreatWarningsAsErrors=false
#:property RunAnalyzers=false
using System.Text.Json;
using Seqeron.Genomics.Analysis;

using var output = new StreamWriter(args[1]);
foreach (string line in File.ReadLines(args[0]))
{
    var root = JsonDocument.Parse(line).RootElement;
    var hmm = Plan7ProfileHmm.Parse(File.ReadAllText(root.GetProperty("hmm").GetString()!));
    var rows = root.GetProperty("seqs").EnumerateArray().Select(s =>
    {
        var a = hmm.AlignSequence(s.GetString()!);
        return a is null
            ? null
            : new object[] { a.AlignmentStart, a.AlignmentEnd, a.HmmFrom, a.HmmTo, a.StatePath, a.AlignedTarget, a.PosteriorProbabilities, a.MatchColumns };
    }).ToList();
    output.WriteLine(JsonSerializer.Serialize(rows));
}
