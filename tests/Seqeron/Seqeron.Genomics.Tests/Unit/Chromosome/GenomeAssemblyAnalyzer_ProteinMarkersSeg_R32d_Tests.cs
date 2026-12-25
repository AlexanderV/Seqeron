// R32d (B14 request): composition-based statistics of the protein marker search filter the subject window with the SEG variant of tblastn (SegCompatibility.BlastPlus) by default.
// Oracle: tools/review/oracles/B10/tblastn_seg_marker_oracle.py (apt ncbi-blast+ tblastn, -seg no -evalue 10, -comp_based_stats 2).

using Seqeron.Genomics.Alignment;
using Seqeron.Genomics.Chromosome;
using Seqeron.Genomics.Tests.Helpers;

namespace Seqeron.Genomics.Tests.Unit.Chromosome;

[TestFixture]
public class GenomeAssemblyAnalyzer_ProteinMarkersSeg_R32d_Tests
{
    [Test]
    public void FindProteinMarkerHits_Default_EqualsTblastn_NoneDiffers()
    {
        int cases = 0, plusDiffers = 0, noneDiffers = 0;
        foreach (var row in OracleData.ReadRows("tblastn_seg_marker_oracle.jsonl"))
        {
            var real = row.GetProperty("hits").EnumerateArray()
                .Select(h => (Qs: h[0].GetInt32() - 1, Qe: h[1].GetInt32() - 1, Ss: h[2].GetInt32() - 1, Se: h[3].GetInt32() - 1, Bits: h[4].GetDouble()))
                .OrderBy(h => h).ToList();
            var assembly = new[] { ("s", row.GetProperty("s").GetString()!) };
            bool Same(SegCompatibility seg)
            {
                var got = GenomeAssemblyAnalyzer.FindProteinMarkerHits(row.GetProperty("q").GetString()!, assembly, maxEValue: 10, segCompatibility: seg)
                    .Where(h => h.Strand == '+').Select(h => (Qs: h.MarkerStart, Qe: h.MarkerEnd, Ss: h.Start, Se: h.End, Bits: h.BitScore)).OrderBy(h => h).ToList();
                // tblastn prints the bit score rounded
                return got.Count == real.Count && got.Zip(real).All(z => (z.First.Qs, z.First.Qe, z.First.Ss, z.First.Se) == (z.Second.Qs, z.Second.Qe, z.Second.Ss, z.Second.Se)
                    && Math.Abs(z.First.Bits - z.Second.Bits) <= 1.0);
            }

            cases++;
            if (!Same(SegCompatibility.BlastPlus)) plusDiffers++;
            if (!Same(SegCompatibility.None)) noneDiffers++;
        }

        Assert.That(cases, Is.GreaterThanOrEqualTo(200));
        Assert.That(plusDiffers, Is.Zero);
        Assert.That(noneDiffers, Is.GreaterThan(cases / 4), "the corpus must separate the two SEG variants");
    }
}
