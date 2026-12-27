// ASSEMBLY-TRIM-001 round 16 (F2556, F4054): paired --revcomp with --info-file / --info-file-paired and --action lowercase (cutadapt 5.2; no apt binary has paired --revcomp).
// Oracle: tools/review/oracles/B10/cutadapt_paired_revcomp_info_oracle.py (5.2's PairedReverseComplementer call order over the installed cutadapt 4.4 AdapterCutter and InfoFileWriter).

using System.Text.Json;
using Seqeron.Genomics.Alignment;
using Seqeron.Genomics.Tests.Helpers;
using static Seqeron.Genomics.Alignment.SequenceAssembler;

namespace Seqeron.Genomics.Tests.Unit.Alignment;

[TestFixture]
public class SequenceAssembler_CutadaptPairedRevcompInfo_Tests
{
    private static List<SequencingRead> Reads(JsonElement row, string name)
        => row.GetProperty(name).EnumerateArray().Select(r => new SequencingRead(r[0].GetString()!, r[1].GetString()!, r[2].GetString()!)).ToList();

    private static string Records(IEnumerable<SequencingRead> reads) => string.Join("\n", reads.Select(x => $"{x.Name} {x.Sequence} {x.Quality}"));

    [Test]
    public void RecordsAndBothInfoFiles_EqualCutadapt52()
    {
        var rows = OracleData.ReadRows("cutadapt_paired_revcomp_info_oracle.jsonl");
        Assert.That(rows, Has.Count.EqualTo(400));
        var differences = new List<string>();
        for (int i = 0; i < rows.Count; i++)
        {
            var row = rows[i];
            var first = new List<IAdapterSpec>();
            var second = new List<IAdapterSpec>();
            foreach (var a in row.GetProperty("adapters").EnumerateArray())
            {
                string option = a[0].GetString()!;
                (option is "-a" or "-g" ? first : second).AddRange(ParseAdapters(a[1].GetString()!, option is "-a" or "-A" ? AdapterOption.Back : AdapterOption.Front));
            }

            var result = RunCutadaptPipeline(Reads(row, "r1"), Reads(row, "r2"), new CutadaptPipelineOptions
            {
                Adapters1 = first, Adapters2 = second, Action = Enum.Parse<AdapterAction>(row.GetProperty("action").GetString()!, true),
                Times = row.GetProperty("times").GetInt32(), ReverseComplement = true, WriteInfo = true, WriteInfoPaired = true,
            });
            if (Records(result.Reads.Select(p => p.Read1)) != Records(Reads(row, "out1")) || Records(result.Reads.Select(p => p.Read2!.Value)) != Records(Reads(row, "out2")))
                differences.Add($"row {i}: records");
            if (result.InfoText != row.GetProperty("info1").GetString()) differences.Add($"row {i}: info file");
            if (result.PairedInfoText != row.GetProperty("info2").GetString()) differences.Add($"row {i}: paired info file");
        }

        Assert.That(rows.Count(r => r.GetProperty("action").GetString() == "lowercase" && r.GetProperty("adapters").GetArrayLength() == 1), Is.GreaterThan(30));
        Assert.That(differences, Is.Empty, string.Join("\n", differences.Take(15)));
    }

    /// <summary>F4054: only -a is given; --revcomp on a pair searches both reads with it, and cutadapt upper-cases every read it searches under --action lowercase.</summary>
    [Test]
    public void Lowercase_MateWithoutAdaptersOfItsOwn_IsUpperCased()
    {
        var result = RunCutadaptPipeline(new[] { new SequencingRead("r", "ccccccccccGATTACAGATTACA", new string('I', 24)) }, new[] { new SequencingRead("r", "ttttgggg", "IIIIIIII") },
            new CutadaptPipelineOptions { Adapters1 = ParseAdapters("GATTACAGATTACA", AdapterOption.Back), Action = AdapterAction.Lowercase, ReverseComplement = true });
        Assert.That(result.Reads[0].Read1.Sequence, Is.EqualTo("CCCCCCCCCCgattacagattaca"));
        Assert.That(result.Reads[0].Read2!.Value.Sequence, Is.EqualTo("TTTTGGGG"));
    }
}
