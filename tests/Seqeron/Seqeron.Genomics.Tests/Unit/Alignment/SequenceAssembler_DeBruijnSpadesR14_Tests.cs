// ASSEMBLY-DBG-001 R14 (F1120-F1159) - SPAdes RepeatResolution / PathExtend for paired-end libraries on top of the DistanceEstimation indices.
// Evidence: docs/Evidence/ASSEMBLY-DBG-001-Evidence.md (R14 addendum); TestSpec: tests/TestSpecs/ASSEMBLY-DBG-001.md
// Oracles: tools/review/oracles/B10/spades_pe_oracle.py + spades_ssw_oracle.py (independent transcription) and the real spades 3.15.5 binary (final contigs.fasta / scaffolds.fasta).

using Seqeron.Genomics.Alignment;
using static Seqeron.Genomics.Alignment.SequenceAssembler;
using R11 = Seqeron.Genomics.Tests.Unit.Alignment.SequenceAssembler_DeBruijnSpadesR11_Tests;

namespace Seqeron.Genomics.Tests.Unit.Alignment;

[TestFixture]
public class SequenceAssembler_DeBruijnSpadesR14_Tests
{
    private static string Canonical(string s)
    {
        string r = new string(s.Reverse().Select(c => c switch { 'A' => 'T', 'C' => 'G', 'G' => 'C', 'T' => 'A', _ => c }).ToArray());
        return string.CompareOrdinal(s, r) <= 0 ? s : r;
    }

    [Test]
    public void PathExtend_RealBinaryRows_FinalContigsEqual()
    {
        int rows = 0, differ = 0;
        var report = new List<string>();
        foreach (var row in R11.ResourceRows("spades_r13_de_real.jsonl"))
        {
            var res = AssembleDeBruijnSpadesPathExtend(R11.Reads(row), R11.Ks(row), R11.Libraries(row), null, null, false, new SpadesSimplificationOptions { CorrectMismatches = true });
            var got = res.Contigs.Select(c => Canonical(c.Sequence)).OrderBy(x => x, StringComparer.Ordinal).ToList();
            var want = row.GetProperty("contigs").EnumerateArray().Select(x => Canonical(x.GetString()!)).OrderBy(x => x, StringComparer.Ordinal).ToList();
            rows++;
            if (!got.SequenceEqual(want))
            {
                differ++;
                report.Add($"row {row.GetProperty("id").GetInt32()} ({row.GetProperty("mode").GetString()}): got [{string.Join(",", got.Select(x => x.Length))}] want [{string.Join(",", want.Select(x => x.Length))}]");
            }
        }

        Assert.That(differ, Is.Zero, string.Join("\n", report));
        Assert.That(rows, Is.GreaterThanOrEqualTo(32));
    }
}
