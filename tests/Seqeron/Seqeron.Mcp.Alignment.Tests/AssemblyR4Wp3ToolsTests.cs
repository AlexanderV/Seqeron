using NUnit.Framework;
using Seqeron.Genomics.Alignment;
using Seqeron.Mcp.Alignment.Tools;

namespace Seqeron.Mcp.Alignment.Tests;

/// <summary>
/// R4-WP3 (A21-21) tools: <c>find_adapter_match</c>, <c>protein_local_align</c>, <c>blast_evalue</c>, <c>blast_karlin_p_to_e</c>.
/// Sourced values: BLAST+ blast_stat.c BLOSUM62 11/1 row (lambda 0.267, K 0.041, H 0.14, alpha 1.9, beta -30), bit score
/// (lambda S - ln K)/ln 2 = 43.12818987177933 for S = 100, BLAST_KarlinPtoE = -ln(1 - p) (ncbi_math.c), BLOSUM62 W/W = 11,
/// cutadapt 5.2 Aligner.locate (a full adapter occurrence). Everything else is asserted equal to the wrapped core call.
/// </summary>
[TestFixture]
public class AssemblyR4Wp3ToolsTests
{
    [Test]
    public void FindAdapterMatch_Binding_FullOccurrence()
    {
        var r = AlignmentTools.FindAdapterMatch("ACGTACGTAGATCGGAAGAGC", [new AdapterInput("AGATCGGAAGAGC")]);
        Assert.That(r.Match, Is.Not.Null);
        Assert.Multiple(() =>
        {
            Assert.That(r.Match!.AdapterIndex, Is.EqualTo(0));
            Assert.That(r.Match.Errors, Is.EqualTo(0));
            Assert.That(r.Match.ReadStart, Is.EqualTo(8));
            Assert.That(r.Match.ReadStop, Is.EqualTo(21));
        });
    }

    [Test]
    public void FindAdapterMatch_Binding_NoAdapter_IsNull_AndCutadaptNotation()
    {
        Assert.Multiple(() =>
        {
            Assert.That(AlignmentTools.FindAdapterMatch("CCCCCCCCCC", [new AdapterInput("AGATCGGAAGAGC")]).Match, Is.Null);
            var r = AlignmentTools.FindAdapterMatch("ACGTACGTAGATCGGAAGAGC", [], cutadaptAdapters: ["-a AGATCGGAAGAGC"]);
            Assert.That(r.Match!.ReadStart, Is.EqualTo(8));
            Assert.Throws<ArgumentException>(() => AlignmentTools.FindAdapterMatch(null!, [new AdapterInput("ACGT")]));
            Assert.Throws<ArgumentException>(() => AlignmentTools.FindAdapterMatch("ACGT", null!));
        });
    }

    [Test]
    public void ProteinLocalAlign_Binding_SelfAlignmentOfW()
    {
        // BLOSUM62 W/W = 11: four identical columns score 44.
        var r = AlignmentTools.ProteinLocalAlign("WWWW", "WWWW");
        Assert.Multiple(() =>
        {
            Assert.That(r.Score, Is.EqualTo(44));
            Assert.That(r.Identities, Is.EqualTo(4));
            Assert.That(r.Columns, Is.EqualTo(4));
            Assert.That(r.Identity, Is.EqualTo(1.0));
            Assert.That((r.QueryStart, r.QueryEnd, r.SubjectStart, r.SubjectEnd), Is.EqualTo((0, 3, 0, 3)));
        });
        var core = ProteinAligner.LocalAlignAffine("MKVLAAGIVGLLLA", "AAGIVGKK", 10, 2);
        var w = AlignmentTools.ProteinLocalAlign("MKVLAAGIVGLLLA", "AAGIVGKK", 10, 2);
        Assert.That((w.Score, w.QueryStart, w.QueryEnd, w.SubjectStart, w.SubjectEnd, w.Identities, w.Positives, w.Columns),
            Is.EqualTo((core.Score, core.QueryStart, core.QueryEnd, core.SubjectStart, core.SubjectEnd, core.Identities, core.Positives, core.Columns)));
        Assert.Throws<ArgumentException>(() => AlignmentTools.ProteinLocalAlign(null!, "A"));
        Assert.Throws<ArgumentOutOfRangeException>(() => AlignmentTools.ProteinLocalAlign("A", "A", -1));
    }

    [Test]
    public void BlastEvalue_Binding_ParametersBitScoreAndEValue()
    {
        var r = AlignmentTools.BlastEvalue(100, 300, 1_000_000, 1000);
        var p = BlastStatistics.GetBlosum62GappedParameters();
        Assert.Multiple(() =>
        {
            Assert.That((r.Lambda, r.K, r.H, r.Alpha, r.Beta), Is.EqualTo((0.267, 0.041, 0.14, 1.9, -30.0)));
            Assert.That(r.BitScore, Is.EqualTo(43.12818987177933).Within(1e-12));
            Assert.That(r.EValue, Is.EqualTo(BlastStatistics.EValue(100, p, 300, 1_000_000, 1000)));
            Assert.That(r.LengthAdjustment, Is.EqualTo(BlastStatistics.ComputeLengthAdjustment(p, 300, 1_000_000, 1000)));
            Assert.That(r.SpougeEValue, Is.Null);
        });
    }

    [Test]
    public void BlastEvalue_Binding_SpougeAndValidation()
    {
        var r = AlignmentTools.BlastEvalue(60, 250, 3_000_000, 1, subjectLength: 40_000);
        Assert.Multiple(() =>
        {
            Assert.That(r.SpougeEValue, Is.EqualTo(BlastStatistics.SpougeEValue(60, BlastStatistics.GetBlosum62SpougeParameters(), 250, 40_000, 3_000_000)));
            Assert.That(r.SpougeEValue, Is.GreaterThan(0));
            Assert.Throws<ArgumentException>(() => AlignmentTools.BlastEvalue(60, 250, 3_000_000, gapOpen: 5, gapExtend: 5));
            Assert.Throws<ArgumentOutOfRangeException>(() => AlignmentTools.BlastEvalue(60, 0, 3_000_000));
            Assert.Throws<ArgumentOutOfRangeException>(() => AlignmentTools.BlastEvalue(60, 250, 3_000_000, subjectLength: 0));
        });
    }

    [Test]
    public void BlastKarlinPToE_Binding_MinusLogOneMinusP()
    {
        Assert.Multiple(() =>
        {
            Assert.That(AlignmentTools.BlastKarlinPToE(0.5).EValue, Is.EqualTo(Math.Log(2)).Within(1e-15));
            Assert.That(AlignmentTools.BlastKarlinPToE(1e-20).EValue, Is.EqualTo(1e-20).Within(1e-34), "tiny p keeps its precision (BLAST_Log1p)");
            Assert.That(AlignmentTools.BlastKarlinPToE(1.0).EValue, Is.EqualTo(int.MaxValue));
            Assert.That(AlignmentTools.BlastKarlinPToE(1.5).EValue, Is.EqualTo(int.MinValue));
            Assert.That(AlignmentTools.BlastKarlinPToE(0.0).EValue, Is.EqualTo(0.0));
        });
    }
}
