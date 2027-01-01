// ASSEMBLY-STRINGGRAPH-001 R32d: the sga preprocess switches (primer check on by default, --dust, -q, -f, -h, -m).
// Sources read as text (jts/sga master): SGA/preprocess.cpp (processRead, softClip, countLowQuality), Util/PrimerScreen.cpp, Util/Util.cpp (calculateDustScore).
// Oracle: tools/review/oracles/B10/sga_preprocess_real_oracle.py (apt sga 0.10.15).

using Seqeron.Genomics.Alignment;
using Seqeron.Genomics.Tests.Helpers;
using static Seqeron.Genomics.Alignment.SequenceAssembler;

namespace Seqeron.Genomics.Tests.Unit.Alignment;

[TestFixture]
public class SequenceAssembler_SgaPreprocess_R32d_Tests
{
    [Test]
    public void SgaPreprocess_EqualsRealSgaPreprocess()
    {
        int cases = 0, reads = 0, kept = 0;
        foreach (var row in OracleData.ReadRows("sga_preprocess_real_oracle.jsonl"))
        {
            var o = row.GetProperty("options");
            var options = new SgaPreprocessOptions
            {
                MinLength = o.GetProperty("minLength").GetInt32(), PrimerCheck = o.GetProperty("primerCheck").GetBoolean(),
                // the oracle passes --dust-threshold only for the dust rows (the option alone switches the filter on)
                DustFilter = o.GetProperty("dustFilter").GetBoolean(), DustThreshold = o.GetProperty("dustFilter").GetBoolean() ? o.GetProperty("dustThreshold").GetDouble() : null,
                QualityTrim = o.GetProperty("qualityTrim").GetInt32(), QualityFilter = o.GetProperty("qualityFilter").GetInt32(),
                HardClip = o.GetProperty("hardClip").GetInt32(),
            };
            var input = row.GetProperty("reads").EnumerateArray()
                .Select(r => new SgaRead(r[0].GetString()!, r[1].GetString()!) { Quality = r[2].GetString() }).ToList();
            var expected = row.GetProperty("kept").EnumerateArray().Select(r => (r[0].GetString()!, r[1].GetString()!, r[2].GetString()!)).ToList();
            var got = SgaPreprocess(input, options).Select(r => (r.Id, r.Sequence, r.Quality!)).ToList();
            Assert.That(got, Is.EqualTo(expected), row.GetProperty("name").GetString());
            cases++;
            reads += input.Count;
            kept += got.Count;
        }

        Assert.That(cases, Is.GreaterThanOrEqualTo(300));
        Assert.That(kept, Is.InRange(reads / 10, reads * 9 / 10));
    }

    [Test]
    public void PrimerCheck_IsOnByDefault_AlsoInAssembleStringGraph()
    {
        var rng = new Random(32);
        // a 100-base "genome" read that starts like the PCR-free primer B
        string read = "GATCGGAAGAGCGG" + new string(Enumerable.Range(0, 86).Select(_ => "ACGT"[rng.Next(4)]).ToArray());
        var input = new[] { new SgaRead("p", read) };
        Assert.That(SgaPreprocess(input), Is.Empty);
        Assert.That(SgaPreprocess(input, new SgaPreprocessOptions { PrimerCheck = false }), Has.Count.EqualTo(1));
        var noTips = new StringGraphOptions { MinTipLength = 0 };
        Assert.That(AssembleStringGraph(new[] { read }, options: noTips).Contigs, Is.Empty);
        var off = noTips with { Preprocess = new SgaPreprocessOptions { PrimerCheck = false } };
        Assert.That(AssembleStringGraph(new[] { read }, options: off).Contigs, Is.EqualTo(new[] { read }));
    }

    [Test]
    public void SgaPreprocess_InvalidInput_Throws()
    {
        var bad = new[] { new SgaRead("a", "ACGT") { Quality = "III" } };
        Assert.Throws<ArgumentException>(() => SgaPreprocess(bad));
        Assert.Throws<ArgumentException>(() => SgaPreprocess(new[] { new SgaRead("a", "ACGT") { Quality = "III~" } }));
        Assert.Throws<ArgumentOutOfRangeException>(() => SgaPreprocess(bad, new SgaPreprocessOptions { QualityTrim = -1 }));
        Assert.Throws<ArgumentOutOfRangeException>(() => SgaPreprocess(bad, new SgaPreprocessOptions { DustThreshold = double.NaN }));
        Assert.Throws<ArgumentNullException>(() => SgaPreprocess(bad, (SgaPreprocessOptions)null!));
    }
}
