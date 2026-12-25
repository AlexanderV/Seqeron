// ASSEMBLY-COVER-001 R32d (audit item D9): tied placements of 2-6 base reads against references with N / IUPAC codes, default AlignRead (end-to-end and --local).
// Oracle: tools/review/oracles/B10/bowtie2_short_ties_real_oracle.py (apt bowtie2 2.5.2). The rows differ (46 of 2400) when the suffix array orders the end of the text
// before the bases (the defect fixed by F2662).

using System.Text.Json;
using Seqeron.Genomics.Alignment;
using Seqeron.Genomics.Tests.Helpers;

namespace Seqeron.Genomics.Tests.Unit.Alignment;

[TestFixture]
public class SequenceAssembler_Bowtie2ShortTies_R32d_Tests
{
    [Test]
    public void AlignRead_VeryShortTiedReads_EqualRealBowtie2()
    {
        int reads = 0;
        var differ = new List<string>();
        foreach (var row in OracleData.ReadRows("bowtie2_short_ties_real_oracle.jsonl"))
        {
            var options = row.GetProperty("mode").GetString() == "local"
                ? SequenceAssembler.ReadPlacementOptions.Local : SequenceAssembler.ReadPlacementOptions.EndToEnd;
            string reference = row.GetProperty("ref").GetString()!;
            foreach (var r in row.GetProperty("reads").EnumerateArray())
            {
                var got = SequenceAssembler.AlignRead(reference, r[1].GetString()!, options, true, r[2].GetString(), readName: r[0].GetString());
                reads++;
                string expected = r[3].GetInt32() == 0 ? "*"
                    : $"{r[3].GetInt32()} {r[4].GetBoolean()} {r[5].GetString()} {r[6].GetInt32()} {(r[7].ValueKind == JsonValueKind.Null ? "" : r[7].GetInt32().ToString())} {r[8].GetInt32()}";
                string actual = got is not { } h ? "*" : $"{h.Position + 1} {h.Reverse} {h.Cigar} {h.Score} {h.SecondBestScore} {h.Mapq}";
                if (actual != expected) differ.Add($"{r[0]}: {expected} / {actual}");
            }
        }

        Assert.That(reads, Is.GreaterThanOrEqualTo(2400));
        Assert.That(differ, Is.Empty);
    }
}
