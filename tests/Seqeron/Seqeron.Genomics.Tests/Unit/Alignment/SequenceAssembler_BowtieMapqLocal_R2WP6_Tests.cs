// B10 R2-WP6 (A19-20, F313): the Bowtie 2 LOCAL-mode MAPQ table of SequenceAssembler.BowtieMapq2(..., options) was a hand transcription.
// Oracle: tools/review/oracles/B10/bowtie2_local_mapq_oracle.py extracts the `// Local alignment` branch of BowtieMapq2 from the fetched
// bowtie2 unique.h TEXT (raw.githubusercontent.com/BenLangmead/bowtie2/master/unique.h), transliterates it to Python by strict regexes
// ((double)0.8f literals rounded to float32) and evaluates a grid of (best, second-best, scMin, perfect) values incl. every threshold
// boundary +-1. The C++ was neither compiled nor run. Frozen in TestData/Assembly/bowtie2_local_mapq_oracle.jsonl.

using System.Reflection;
using System.Text.Json;

namespace Seqeron.Genomics.Tests.Unit.Alignment;

[TestFixture]
public class SequenceAssembler_BowtieMapqLocal_R2WP6_Tests
{
    private static IEnumerable<(int Best, int? Second, int ScMin, int Perfect, int Mapq)> Rows()
    {
        var asm = Assembly.GetExecutingAssembly();
        using var stream = asm.GetManifestResourceStream(
            asm.GetManifestResourceNames().Single(n => n.EndsWith("bowtie2_local_mapq_oracle.jsonl", StringComparison.Ordinal)))!;
        using var reader = new StreamReader(stream);
        string? line;
        while ((line = reader.ReadLine()) is not null)
        {
            if (line.Length == 0) continue;
            using var doc = JsonDocument.Parse(line);
            var r = doc.RootElement;
            var sec = r.GetProperty("second");
            yield return (r.GetProperty("best").GetInt32(), sec.ValueKind == JsonValueKind.Null ? null : sec.GetInt32(),
                r.GetProperty("scMin").GetInt32(), r.GetProperty("perfect").GetInt32(), r.GetProperty("mapq").GetInt32());
        }
    }

    [Test]
    public void BowtieMapq2_LocalMode_MatchesUniqueHGrid()
    {
        int n = 0;
        var seen = new HashSet<int>();
        foreach (var (best, second, scMin, perfect, mapq) in Rows())
        {
            // perfect score = readLength x match bonus (1) and minimum score = constant function C,scMin,0 reproduce an arbitrary (scMin, perfect).
            var options = new SequenceAssembler.ReadPlacementOptions
            {
                Mode = SequenceAssembler.PlacementMode.Local,
                MatchBonus = 1,
                ScoreMin = new SequenceAssembler.BowtieFunction('C', scMin, 0),
            };
            Assert.That(SequenceAssembler.BowtieMapq2(best, second, perfect, options), Is.EqualTo(mapq),
                $"best={best} second={second} scMin={scMin} perfect={perfect}");
            seen.Add(mapq);
            n++;
        }

        Assert.That(n, Is.GreaterThan(8000));
        Assert.That(seen.Count, Is.GreaterThanOrEqualTo(28), "the grid reaches (almost) every local MAPQ value");
    }
}
