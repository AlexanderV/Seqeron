using NUnit.Framework;
using Seqeron.Mcp.Annotation.Tools;

namespace Seqeron.Mcp.Annotation.Tests;

[TestFixture]
public class CodingPotentialTests
{
    private static readonly Dictionary<string, double> Coding = new() { ["ATGAAA"] = 8, ["AAACCC"] = 2 };
    private static readonly Dictionary<string, double> Noncoding = new() { ["ATGAAA"] = 2, ["AAACCC"] = 4 };

    [Test]
    public void CodingPotential_Schema_ValidatesCorrectly()
    {
        Assert.DoesNotThrow(() => AnnotationTools.CodingPotential("ATGAAACCC", Coding, Noncoding));
        Assert.Throws<ArgumentException>(() => AnnotationTools.CodingPotential("", Coding, Noncoding));
        Assert.Throws<ArgumentException>(() => AnnotationTools.CodingPotential(null!, Coding, Noncoding));
    }

    [Test]
    public void CodingPotential_TwoInFrameHexamers_ReturnsMeanLogRatio()
    {
        // Mirrors GenomeAnnotator_CalculateCodingPotential_Tests M1.
        // ATGAAA: ln(8/2)=1.3862943611...; AAACCC: ln(2/4)=-0.6931471805...; mean=0.34657359027997264.
        var result = AnnotationTools.CodingPotential("ATGAAACCC", Coding, Noncoding);
        Assert.That(result.Score, Is.EqualTo(0.34657359027997264).Within(1e-10));
    }

    [Test]
    public void CodingPotential_SingleHexamerBothTables_ReturnsNaturalLogRatio()
    {
        // Mirrors M2: ln(4/1) = ln 4 = 1.3862943611198906.
        var coding = new Dictionary<string, double> { ["ATGAAA"] = 4 };
        var noncoding = new Dictionary<string, double> { ["ATGAAA"] = 1 };
        var result = AnnotationTools.CodingPotential("ATGAAA", coding, noncoding);
        Assert.That(result.Score, Is.EqualTo(1.3862943611198906).Within(1e-10));
    }

    [Test]
    public void CodingPotential_CodingAndNoncodingOnly_ContributePlusMinusOne()
    {
        // Mirrors M3/M4: coding-only -> +1, noncoding-only -> -1 for a single hexamer.
        var codingOnly = AnnotationTools.CodingPotential(
            "ATGAAA",
            new Dictionary<string, double> { ["ATGAAA"] = 5 },
            new Dictionary<string, double> { ["ATGAAA"] = 0 });
        var noncodingOnly = AnnotationTools.CodingPotential(
            "ATGAAA",
            new Dictionary<string, double> { ["ATGAAA"] = 0 },
            new Dictionary<string, double> { ["ATGAAA"] = 5 });

        Assert.Multiple(() =>
        {
            Assert.That(codingOnly.Score, Is.EqualTo(1.0).Within(1e-10));
            Assert.That(noncodingOnly.Score, Is.EqualTo(-1.0).Within(1e-10));
        });
    }

    [Test]
    public void CodingPotential_SequenceShorterThanHexamer_ReturnsZero()
    {
        // Mirrors M7: len < wordSize -> 0.
        var result = AnnotationTools.CodingPotential(
            "ATGAA",
            new Dictionary<string, double> { ["ATGAA"] = 5 },
            new Dictionary<string, double> { ["ATGAA"] = 5 });
        Assert.That(result.Score, Is.EqualTo(0.0));
    }

    [Test]
    public void CodingPotential_NoScorableHexamer_ReturnsMinusOne()
    {
        // CPAT FrameKmer.kmer_ratio returns -1 when no in-frame hexamer is scored (F11).
        var result = AnnotationTools.CodingPotential("GGGGGGCCC", Coding, Noncoding);
        Assert.That(result.Score, Is.EqualTo(-1.0));
    }

    [Test]
    public void FickettScore_DelegatesToGenomeAnnotator()
    {
        const string seq = "TTATATTTTCCACCCAACATCGTGCACATTAGGCTCACCGCGCCCTACGG";
        var fickett1982 = AnnotationTools.FickettScore(seq);
        var cpat = AnnotationTools.FickettScore(seq, "cpat");
        Assert.Multiple(() =>
        {
            Assert.That(fickett1982.Score, Is.EqualTo(0.8787), "exact Fickett 1982 TESTCODE");
            Assert.That(fickett1982.Call, Is.EqualTo("NoOpinion"));
            Assert.That(cpat.Score, Is.EqualTo(0.8847), "CPAT fickett_value");
        });
        Assert.Throws<ArgumentException>(() => AnnotationTools.FickettScore(""));
        Assert.Throws<ArgumentException>(() => AnnotationTools.FickettScore(seq, "other"));
    }

    [Test]
    public void FickettScan_MatchesEmbossWindowLayout()
    {
        string seq = string.Concat(Enumerable.Repeat("ATGGCCAAGTTT", 20)); // 240 nt
        var result = AnnotationTools.FickettScan(seq);
        // EMBOSS loop pos + 200 < 240 → pos 0, 3, ..., 39 → 14 windows.
        Assert.That(result.Windows, Has.Count.EqualTo(14));
        Assert.That(result.Windows[0].Start, Is.EqualTo(0));
        Assert.That(result.Windows[13].End, Is.EqualTo(239));
        Assert.Throws<ArgumentOutOfRangeException>(() => AnnotationTools.FickettScan(seq, windowSize: 100));
    }

    // GENCODE v50 held-out transcript ENST00000646158.1 (501 nt); CPAT 3.0.5 cpat CLI with the hexamer table of the built-in model and an
    // R make_logitModel glm of the same training set: best ORF + 1..501 (501 nt), Fickett 1.1654, Hexamer 0.26273384059353, probability 0.813600835423126.
    private const string BuiltInOracleTranscript =
        "ATGCACGGAGCCCCCCGGCTGACCTTTCCCTGTGCCAGTGAGTACCTGTGGCATGCAAGGGAGAAAGCCTATCAGGACCACAGGAGAAAGGTCCAGAGCGCCCAGCCGCTGGTAGACACCCGCGCCCCGCTGACGTTCCGCCATCTCCACCTGAAACTCAAGAGGCTGAAGCTGGAGGAGGAACGGCTCTCCGTCATCGAGAGGGACAACCGCCTGCTCCTGGAGAAGGTGGCCTCTGTCATGAGGACCAGGGGACAGACTGACAGCAAAAACAACTCCAAGCACAGGAGTCTGCACAGGGGGAAGAGAGAACAGGAACTTCGCAGAGTGCGGAAGAAAACACGGCCATTCTGGAAGGAATCACACACTCAGAACCATGGTATGGAGCTCAAAGGTGGTGTGAAGACTGGGGCAGGGCTGAGAAGTCCCGGGTGCTGGTGTGGAATCTCCCTGGAGACAGCAGATACGCCTAGCAAAAAGCAGGAAGTGAAACTGGATTAG";

    [Test]
    public void CpatCodingProbability_BuiltInModel_DelegatesToLibraryModel()
    {
        var r = AnnotationTools.CpatCodingProbability(BuiltInOracleTranscript, builtInModel: "human");
        var best = r.Candidates[r.BestIndex];
        Assert.Multiple(() =>
        {
            Assert.That((best.Strand, best.Frame, best.Start, best.End, best.OrfLength), Is.EqualTo(("+", 1, 1, 501, 501)));
            Assert.That(best.FickettScore, Is.EqualTo(1.1654).Within(1e-12));
            Assert.That(best.HexamerScore, Is.EqualTo(0.26273384059353).Within(1e-12));
            Assert.That(best.CodingProbability, Is.EqualTo(0.813600835423126).Within(1e-11));
            Assert.That(best.IsCoding, Is.True, "cutoff 0.38966");
        });
        var library = Seqeron.Genomics.Annotation.GenomeAnnotator.PredictCodingProbabilityWithBest(
            BuiltInOracleTranscript, Seqeron.Genomics.Annotation.GenomeAnnotator.CpatModel.BuiltIn("human"));
        Assert.That(best.CodingProbability, Is.EqualTo(library.Candidates[library.BestIndex].CodingProbability));
    }

    // F68: held-out transcripts ENSMUST00000031531.15 (GENCODE vM39) and FBtr0072880|FBgn0052304 (Ensembl 116 BDGP6.54); CPAT 3.0.5 cpat CLI with the hexamer table of the
    // built-in model and an R make_logitModel glm of the same training set.
    private const string MouseOracleTranscript = "ACCGGAAGTTCTCGCCGGGACTTCTGCTAAACCATTGCTGGCTTAGTTGCTCCCTGAAACCGCTTTCTGGCGCTGCTGGTGGGGTGAGCGCTGGTTGCCGAGGGTTTCGGTCCCAACTGCTGTCAGTAGTGATCCAGCCATCCCCAGTCCTGCGCCGTCGGGGCTCCCCGCCTCCGCTGAAGAACGGGACCATGGAAGACAAACCACTGGTAGTATCTAAACAGAAGACAGAAGTGGTGTGCGGTGTGCCCACCCAGGTGGTCTGCACGGCCTTCAGCAGCCACATCCTAGTTGTGGTGACCCAGTTCGGGAAGATGGGTACGCTAGTGTCCTTGGAGCCCAGCAATGTGGCCAATGACATCAGCAAGCCAGTGCTCACCACGAGAGTCCTCCTCGGGCAGGACGAGCCTCTCATCCATGTCTTTGCAAAGAACCTGGTAGCATTTGTGTCGCAAGAAGCAGGAAACAGAGCCGTCCTGCTGGCCATGGCTGTGAAAGACAAGAGCATGGAGAGGCTCAAGGCATTGAAGGAAGTGATCCGGCTGTGCCAGGTGTGGTGACCTGCCGTTAGCAGTGCCAGACACAGACGTATGGACGCTCGGTGAGCGGGGCCTTTGAGACCCATCTTTCCAGCGCCAGGAGAGAGCTCATTCCAGGGCCTTTAGTCCTCAAAGCTGGAAACAGCACTCAAGTCTCAGGGACTCTCCCTGCGTGGCTACTGTGTTCTGCCTTGGGCACTGGAGCGGGGCTGGGCTGCAGCAGCTGCATCCACTGAGTGGAAATGAGCGGCCGGTTATGAGGACAAGTAATCCTGGGTGTGCAGGAGCACTTGTGGGAAGATTTTTTTATTAAAAATAAATCTAAAGTACTTGGCTGGCCTTCTCAGTGA";
    private const string FlyOracleTranscript = "AAAGTTTGCAACATGGATTCATCTCGCCTGATTATCTGCCTCCTAACTTTTCTGTTGTTTCAAACGGGAAAAGGGTTGGGGAACGGCAGTTATCTGGAGCTCAGATTGGATGCAGCTGCTGAATCCTGTCCAGATGATTACTACTTTAACGAAACTATCCAAGCCTGCGTATCTACAGACACTACCAGCTGTACCAATCACCAAATCGGCAAATGTCCGATGGCCACAGAAATGGACGAGTTTTGCGTGTGCAAAGATAAGCACCTTCAGATCTGGAAATGCCCTGAAGGAACCTACTTCGATGCCAACCGATTGGTCTGCCGGGTGGGAAGCGTTGAGTGCCAGGACGATTATACTCCATCCCCATGTCCTAACAGCACGGCAAGCGATGTCTTCTGCCTCTGCATCGATGGCAAATGGCATCTTAACTACTGTCCAACGGGCTTTACCTTTGATGACGAGCTGCAGATTTGCCTGAACACAGGATCTGATGACGACGAGTTGCCCAGTTCGTCTGGAAAGTGCCAGCGGCTTGGATTGTTTGGTGATCCCGCTGACTGCTCTGGGTACTATCATTGTCGCGAAAAGGGCAGTGATATTGAGTATTTCAGATGCTCGGTAGGAACCATCTTCAATCTAATTTCCTTTGCGTGCGTTACTGGAACTTGTTGACCCAACATATTATAGTTATTGTAGCTAGCCTATCTTGGAATAAAACTGATTAAAACTGATT";

    // F76: held-out transcript ENSDART00000164626.2 (Ensembl 116 GRCz11); CPAT 3.0.5 cpat CLI with the hexamer table of the built-in zebrafish model and an R make_logitModel glm of the same training set.
    private const string ZebrafishOracleTranscript = "CCTACAGTGACGAAAACAGACCCGCTCAGCAGCGTGCCGAATACTCGATCTGGGACATTTGAAGCCTCAGAATGGTGTTGGGGCGGATATTTCACGCGTTAATAAACAACGCTCAGGTGGTGGAAAAACTGGCGGAGTCTCGACCCATCCGACGTGCAGCTCAGATCACGGCCTTCGCCATCACTAAAGCGCAGATCGCCGGCAGAGAGGCCTCCACAAAGCTGCTCCGCTCCGAAACTCTCCAGCAGATCCGCAAGGAGAGCGCACAGATGCCGGGAGACGTGCAGGAGTTGCGCCGCAGGGCCACCAGACTACGGGACACCTTCGTGAAGGAGGTCCGAGAGGGAGTGAGGGACGCAAACCGGCAGATTAAAGACAGAAAGTGACGGATGAAGTGCAATATGAGGACAGTGCCATTAAAGACTCCATGGAGAATGATCGATTTAAATGAGTGACACTGAAAACATGACGTTGATTCTGTGAATGAAAGTGCAATGATGTTTGAATGAAATAAAGTTGATCAAGGTTATGCCACA";

    [Test]
    public void CpatCodingProbability_BuiltInMouseAndFly_DelegateToLibraryModels()
    {
        foreach (var (name, seq, orf, fick, hex, prob) in new[]
        {
            ("mouse", MouseOracleTranscript, 369, 1.2278, 0.368772180446481, 0.816348033956784),
            ("fly", FlyOracleTranscript, 660, 0.8728, 0.107326665327202, 0.93416974225235),
            ("zebrafish", ZebrafishOracleTranscript, 315, 1.0497, 0.534513755584134, 0.828418393857941),
        })
        {
            var r = AnnotationTools.CpatCodingProbability(seq, builtInModel: name);
            var best = r.Candidates[r.BestIndex];
            Assert.Multiple(() =>
            {
                Assert.That(best.OrfLength, Is.EqualTo(orf), name);
                Assert.That(best.FickettScore, Is.EqualTo(fick).Within(1e-12), name);
                Assert.That(best.HexamerScore, Is.EqualTo(hex).Within(1e-12), name);
                Assert.That(best.CodingProbability, Is.EqualTo(prob).Within(1e-10), name);
            });
            var library = Seqeron.Genomics.Annotation.GenomeAnnotator.PredictCodingProbabilityWithBest(
                seq, Seqeron.Genomics.Annotation.GenomeAnnotator.CpatModel.BuiltIn(name));
            Assert.That(best.CodingProbability, Is.EqualTo(library.Candidates[library.BestIndex].CodingProbability), name);
        }
    }

    [Test]
    public void CpatCodingProbability_BuiltInModel_ArgumentContract()
    {
        var table = new Dictionary<string, double> { ["AAAAAA"] = 1 };
        Assert.Throws<ArgumentException>(() => AnnotationTools.CpatCodingProbability(BuiltInOracleTranscript, builtInModel: "rat"));
        Assert.Throws<ArgumentException>(() => AnnotationTools.CpatCodingProbability(BuiltInOracleTranscript, intercept: 1, builtInModel: "human"));   // both
        Assert.Throws<ArgumentException>(() => AnnotationTools.CpatCodingProbability(BuiltInOracleTranscript));                                         // neither
        Assert.Throws<ArgumentException>(() => AnnotationTools.CpatCodingProbability(BuiltInOracleTranscript, table, table, 0, 0, 0, 0, 0));          // cutoff missing
        Assert.Throws<ArgumentException>(() => AnnotationTools.CpatCodingProbability("", builtInModel: "human"));
    }

    [Test]
    public void CpatCodingProbability_DelegatesAndReportsBest()
    {
        // Synthetic table: coding/non-coding = 2 for every hexamer → hexamer score ln 2 for any ORF.
        var coding = new Dictionary<string, double>();
        var noncoding = new Dictionary<string, double>();
        const string b = "ACGT";
        for (int i = 0; i < 4096; i++)
        {
            var c = new char[6];
            for (int p = 0, v = i; p < 6; p++, v /= 4) c[5 - p] = b[v % 4];
            coding[new string(c)] = 2; noncoding[new string(c)] = 1;
        }
        string orf = "ATG" + string.Concat(Enumerable.Repeat("GCC", 40)) + "TAA"; // 126 nt
        string seq = "CC" + orf + "GG";
        var r = AnnotationTools.CpatCodingProbability(seq, coding, noncoding,
            -7.8284881840360567, -5.4831277888113823e-05, 1.1187815405519514e-02, 3.4471695641643225, 6.0682759241106110, 0.364);
        Assert.That(r.Candidates, Has.Count.EqualTo(1));
        var o = r.Candidates[0];
        double fickett = Seqeron.Genomics.Annotation.GenomeAnnotator.CalculateFickettScore(orf,
            Seqeron.Genomics.Annotation.GenomeAnnotator.FickettTableSet.Cpat);
        double eta = -7.8284881840360567 - 5.4831277888113823e-05 * 130 + 1.1187815405519514e-02 * 126
            + 3.4471695641643225 * fickett + 6.0682759241106110 * Math.Log(2);
        Assert.Multiple(() =>
        {
            Assert.That((o.Strand, o.Frame, o.Start, o.End, o.OrfLength, o.MrnaLength), Is.EqualTo(("+", 3, 3, 128, 126, 130)));
            Assert.That(o.HexamerScore, Is.EqualTo(Math.Log(2)).Within(1e-15));
            Assert.That(o.CodingProbability, Is.EqualTo(1 / (1 + Math.Exp(-eta))).Within(1e-15));
            Assert.That(r.BestIndex, Is.EqualTo(0));
        });
        Assert.That(AnnotationTools.CpatCodingProbability("ACGT", coding, noncoding, 0, 0, 0, 0, 0, 0.5).BestIndex, Is.EqualTo(-1));
    }

    [Test]
    public void CodingPotential_WordAndStepSize_EqualLibraryAndDefaultsUnchanged()
    {
        const string seq = "ATGAAACCCATGAAAGG";
        Assert.That(AnnotationTools.CodingPotential(seq, Coding, Noncoding).Score,
            Is.EqualTo(global::Seqeron.Genomics.Annotation.GenomeAnnotator.CalculateCodingPotential(seq, Coding, Noncoding)));

        // 3-mers with step 1 over a 3-mer table: hand-checkable (ATG: ln(6/2), TGA absent from both -> skipped).
        var c3 = new Dictionary<string, double> { ["ATG"] = 6, ["AAA"] = 2 };
        var n3 = new Dictionary<string, double> { ["ATG"] = 2, ["AAA"] = 4 };
        foreach (var (w, st) in new[] { (3, 3), (3, 1), (6, 1), (6, 6) })
        {
            var tool = AnnotationTools.CodingPotential(seq, c3, n3, w, st).Score;
            Assert.That(tool, Is.EqualTo(global::Seqeron.Genomics.Annotation.GenomeAnnotator.CalculateCodingPotential(seq, c3, n3, w, st)), $"w={w} s={st}");
        }
        Assert.That(AnnotationTools.CodingPotential("ATGAAA", c3, n3, 3, 3).Score,
            Is.EqualTo((Math.Log(3.0) + Math.Log(0.5)) / 2).Within(1e-12));
    }

    [Test]
    public void CodingPotential_NonPositiveWordOrStep_Throws()
    {
        Assert.Throws<ArgumentOutOfRangeException>(() => AnnotationTools.CodingPotential("ATGAAACCC", Coding, Noncoding, 0, 3));
        Assert.Throws<ArgumentOutOfRangeException>(() => AnnotationTools.CodingPotential("ATGAAACCC", Coding, Noncoding, 6, 0));
        Assert.Throws<ArgumentOutOfRangeException>(() => AnnotationTools.CodingPotential("ATGAAACCC", Coding, Noncoding, -6, 3));
    }
}
