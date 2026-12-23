using NUnit.Framework;
using Seqeron.Genomics.IO;

namespace Seqeron.Genomics.Tests.Unit.IO;

/// <summary>
/// B20 / F72: one <see cref="QualityEncoding"/> and one <see cref="FastqRecord"/> for the IO layer, and
/// strict Phred decoding behind <c>CharToPhred</c> / <c>QualityStringToPhred</c> / <c>PhredToChar</c> /
/// <c>PhredToQualityString</c>. Expected values come from the specification only: Phred definition
/// Q = -10 log10 P, Cock et al. (2010) offsets and ranges (Sanger/Phred+33: ASCII 33-126, Q 0-93;
/// Illumina 1.3+/Phred+64: ASCII 64-126, Q 0-62), and Biopython 1.88 <c>SeqIO</c> (fastq / fastq-illumina)
/// as an independent oracle (literals below were produced by it).
/// </summary>
[TestFixture]
public class QualityEncoding_FastqRecord_Unification_Tests
{
    #region One type each

    [Test]
    public void IoAssembly_HasExactlyOneQualityEncoding_AndOneFastqRecord()
    {
        var types = typeof(FastqParser).Assembly.GetTypes();

        Assert.That(types.Count(t => t.Name == "QualityEncoding"), Is.EqualTo(1), "no nested duplicate enum");
        Assert.That(types.Count(t => t.Name == "FastqRecord"), Is.EqualTo(1), "no nested duplicate record");
        Assert.That(typeof(FastqParser).GetNestedTypes().Select(t => t.Name), Does.Not.Contain("QualityEncoding").And.Not.Contain("FastqRecord"));
        Assert.That(typeof(QualityScoreAnalyzer).GetNestedTypes().Select(t => t.Name), Does.Not.Contain("QualityEncoding").And.Not.Contain("FastqRecord"));
    }

    [Test]
    public void ParserAndAnalyzer_ExchangeTheSameRecordType()
    {
        const string text = "@r1 d\nACGT\n+\nIIII\n";

        FastqRecord fromParser = FastqParser.Parse(text).Single();
        FastqRecord fromAnalyzer = QualityScoreAnalyzer.ParseFastq(text.TrimEnd().Split('\n')).Single();

        Assert.That(fromAnalyzer.Id, Is.EqualTo(fromParser.Id));
        Assert.That(fromAnalyzer.Description, Is.EqualTo("d"));
        Assert.That(fromAnalyzer.Sequence, Is.EqualTo(fromParser.Sequence));
        Assert.That(fromAnalyzer.QualityString, Is.EqualTo(fromParser.QualityString));
        Assert.That(fromAnalyzer.QualityScores, Is.EqualTo(new[] { 40, 40, 40, 40 }));

        // A parser record can be filtered / written by the analyzer and vice versa.
        Assert.That(QualityScoreAnalyzer.FilterReads(new[] { fromParser }, minMeanQuality: 30).Count(), Is.EqualTo(1));
        Assert.That(FastqParser.ToFastqString(fromAnalyzer), Does.StartWith("@r1 d\nACGT\n+\nIIII"));
    }

    #endregion

    #region FastqRecord.FromQualityString

    [Test]
    public void FromQualityString_DecodesScores_BiopythonOracle()
    {
        // Biopython 1.88 SeqIO.parse(.., 'fastq') of "!5I~hhJ#" -> [0, 20, 40, 93, 71, 71, 41, 2]
        var r = FastqRecord.FromQualityString("r1", "d one", "ACGTACGT", "!5I~hhJ#");

        Assert.That(r.QualityScores, Is.EqualTo(new[] { 0, 20, 40, 93, 71, 71, 41, 2 }));
        Assert.That(r.Id, Is.EqualTo("r1"));
        Assert.That(r.Description, Is.EqualTo("d one"));
        Assert.That(r.QualityString, Is.EqualTo("!5I~hhJ#"));
    }

    [Test]
    public void FromQualityString_NullDescription_IsEmpty()
        => Assert.That(FastqRecord.FromQualityString("r", null, "A", "I").Description, Is.Empty);

    [Test]
    public void FromQualityString_Phred64_DecodesWithOffset64()
    {
        // Biopython fastq-illumina "@Ah~" -> [0, 1, 40, 62]
        var r = FastqRecord.FromQualityString("a", null, "ACGT", "@Ah~", QualityEncoding.Phred64);
        Assert.That(r.QualityScores, Is.EqualTo(new[] { 0, 1, 40, 62 }));
    }

    [Test]
    public void FromQualityString_CharacterOutsideRange_Throws()
    {
        // ' ' (32) is below Phred+33's range; ';' (59) is below Phred+64's range.
        Assert.Throws<ArgumentOutOfRangeException>(() => FastqRecord.FromQualityString("r", null, "A", " "));
        Assert.Throws<ArgumentOutOfRangeException>(() => FastqRecord.FromQualityString("r", null, "A", ";", QualityEncoding.Phred64));
    }

    [Test]
    public void FromQualityString_MatchesParserRecordFieldForField()
    {
        var parsed = FastqParser.Parse("@x y z\nACGT\n+\n5#I0\n").Single();
        var built = FastqRecord.FromQualityString("x", "y z", "ACGT", "5#I0");

        Assert.That(built.Id, Is.EqualTo(parsed.Id));
        Assert.That(built.Description, Is.EqualTo(parsed.Description));
        Assert.That(built.Sequence, Is.EqualTo(parsed.Sequence));
        Assert.That(built.QualityString, Is.EqualTo(parsed.QualityString));
        Assert.That(built.QualityScores, Is.EqualTo(parsed.QualityScores));
    }

    #endregion

    #region Strict single-character / string decoders (offsets and ranges, Cock et al. 2010)

    [Test]
    public void CharToPhred_Phred33_EveryValidCharacter_IsAsciiMinus33()
    {
        for (int ascii = 33; ascii <= 126; ascii++)
            Assert.That(QualityScoreAnalyzer.CharToPhred((char)ascii), Is.EqualTo(ascii - 33), $"ASCII {ascii}");
    }

    [Test]
    public void CharToPhred_Phred64_EveryValidCharacter_IsAsciiMinus64()
    {
        for (int ascii = 64; ascii <= 126; ascii++)
            Assert.That(QualityScoreAnalyzer.CharToPhred((char)ascii, QualityEncoding.Phred64), Is.EqualTo(ascii - 64), $"ASCII {ascii}");
    }

    [TestCase(32, QualityEncoding.Phred33)]
    [TestCase(127, QualityEncoding.Phred33)]
    [TestCase(0, QualityEncoding.Phred33)]
    [TestCase(63, QualityEncoding.Phred64)]
    [TestCase(33, QualityEncoding.Phred64)]
    [TestCase(127, QualityEncoding.Phred64)]
    public void CharToPhred_OutsideRange_Throws(int ascii, QualityEncoding encoding)
        => Assert.Throws<ArgumentOutOfRangeException>(() => QualityScoreAnalyzer.CharToPhred((char)ascii, encoding));

    [Test]
    public void CharToPhred_Auto_IsReadAsPhred33()
        => Assert.That(QualityScoreAnalyzer.CharToPhred('I', QualityEncoding.Auto), Is.EqualTo(40));

    [TestCase(-1, QualityEncoding.Phred33)]
    [TestCase(94, QualityEncoding.Phred33)]
    [TestCase(-1, QualityEncoding.Phred64)]
    [TestCase(63, QualityEncoding.Phred64)]
    public void PhredToChar_ScoreOutsideRange_Throws(int score, QualityEncoding encoding)
        => Assert.Throws<ArgumentOutOfRangeException>(() => QualityScoreAnalyzer.PhredToChar(score, encoding));

    [Test]
    public void PhredToChar_BoundaryScores()
    {
        Assert.That(QualityScoreAnalyzer.PhredToChar(0), Is.EqualTo('!'));
        Assert.That(QualityScoreAnalyzer.PhredToChar(93), Is.EqualTo('~'));
        Assert.That(QualityScoreAnalyzer.PhredToChar(0, QualityEncoding.Phred64), Is.EqualTo('@'));
        Assert.That(QualityScoreAnalyzer.PhredToChar(62, QualityEncoding.Phred64), Is.EqualTo('~'));
    }

    [TestCase(QualityEncoding.Phred33, 93)]
    [TestCase(QualityEncoding.Phred64, 62)]
    public void EveryScore_RoundTrips_ThroughChar_AndThroughString(QualityEncoding encoding, int maxScore)
    {
        var all = Enumerable.Range(0, maxScore + 1).ToArray();

        foreach (int q in all)
            Assert.That(QualityScoreAnalyzer.CharToPhred(QualityScoreAnalyzer.PhredToChar(q, encoding), encoding), Is.EqualTo(q));

        string s = QualityScoreAnalyzer.PhredToQualityString(all, encoding);
        Assert.That(s, Has.Length.EqualTo(all.Length));
        Assert.That(QualityScoreAnalyzer.QualityStringToPhred(s, encoding), Is.EqualTo(all));
        Assert.That(QualityScoreAnalyzer.PhredToQualityString(QualityScoreAnalyzer.QualityStringToPhred(s, encoding), encoding), Is.EqualTo(s));
    }

    [Test]
    public void QualityStringToPhred_IsTheCanonicalDecoder()
    {
        const string q = "!5I~hhJ#";
        Assert.That(QualityScoreAnalyzer.QualityStringToPhred(q), Is.EqualTo(QualityScoreAnalyzer.ParseQualityString(q)));
        Assert.That(QualityScoreAnalyzer.QualityStringToPhred(q), Is.EqualTo(new[] { 0, 20, 40, 93, 71, 71, 41, 2 }));
    }

    [Test]
    public void QualityStringToPhred_EmptyAndNull_YieldNoScores()
    {
        Assert.That(QualityScoreAnalyzer.QualityStringToPhred(""), Is.Empty);
        Assert.That(QualityScoreAnalyzer.QualityStringToPhred(null!), Is.Empty);
    }

    [Test]
    public void QualityStringToPhred_InvalidCharacter_ThrowsWithPosition()
    {
        var ex = Assert.Throws<ArgumentOutOfRangeException>(() => QualityScoreAnalyzer.QualityStringToPhred("II I"));
        Assert.That(ex!.Message, Does.Contain("index 2"));
    }

    [Test]
    public void QualityStringToPhred_Auto_ResolvesPerString()
    {
        // 'J' (74) is Q41 under Phred+33 (Illumina 1.8+ ceiling) -> any char above it with no char below 64 is Phred+64
        Assert.That(QualityScoreAnalyzer.QualityStringToPhred("hhhh", QualityEncoding.Auto), Is.EqualTo(new[] { 40, 40, 40, 40 }));
        Assert.That(QualityScoreAnalyzer.QualityStringToPhred("IIII", QualityEncoding.Auto), Is.EqualTo(new[] { 40, 40, 40, 40 }));
    }

    [Test]
    public void PhredToQualityString_InvalidScoreOrNull_Throws()
    {
        Assert.Throws<ArgumentOutOfRangeException>(() => QualityScoreAnalyzer.PhredToQualityString(new[] { 10, 94 }));
        Assert.Throws<ArgumentOutOfRangeException>(() => QualityScoreAnalyzer.PhredToQualityString(new[] { -1 }));
        Assert.Throws<ArgumentNullException>(() => QualityScoreAnalyzer.PhredToQualityString(null!));
        Assert.That(QualityScoreAnalyzer.PhredToQualityString(Array.Empty<int>()), Is.Empty);
    }

    [Test]
    public void PhredToQualityString_AcceptsLazyEnumerable()
        => Assert.That(QualityScoreAnalyzer.PhredToQualityString(Enumerable.Range(0, 3).Select(i => i * 20)), Is.EqualTo("!5I"));

    [Test]
    public void ConsumersOfStrictDecoder_RejectMalformedQuality()
    {
        // Phred definition: a character that is not a valid Phred+33 score is not a quality value.
        Assert.Throws<ArgumentOutOfRangeException>(() => QualityScoreAnalyzer.CalculateExpectedErrors("I I"));
        Assert.Throws<ArgumentOutOfRangeException>(() => QualityScoreAnalyzer.MaskLowQualityBases("ACG", "I I"));
        Assert.Throws<ArgumentOutOfRangeException>(() => QualityScoreAnalyzer.GetQualityDistribution("I I"));
        Assert.Throws<ArgumentOutOfRangeException>(() =>
            QualityScoreAnalyzer.FilterReads(new[] { new FastqRecord("r", "", "AC", "I ", new[] { 40, -1 }) }, minMeanQuality: 1).ToList());
    }

    #endregion

    #region Lenient decoding is a separate, named behaviour

    [Test]
    public void DecodeQualityStringLenient_IsPlainOffsetArithmetic_NoRangeCheck()
    {
        Assert.That(QualityScoreAnalyzer.DecodeQualityStringLenient("\0 I~\u00ff"),
            Is.EqualTo(new[] { -33, -1, 40, 93, 255 - 33 }));
        Assert.That(QualityScoreAnalyzer.DecodeQualityStringLenient("\0h", QualityEncoding.Phred64),
            Is.EqualTo(new[] { -64, 40 }));
        Assert.That(QualityScoreAnalyzer.DecodeQualityStringLenient(""), Is.Empty);
        Assert.That(QualityScoreAnalyzer.DecodeQualityStringLenient(null!), Is.Empty);
    }

    [Test]
    public void DecodeQualityStringLenient_AgreesWithStrictDecoder_OnEveryValidString()
    {
        var rng = new Random(72_001);
        foreach (var enc in new[] { QualityEncoding.Phred33, QualityEncoding.Phred64 })
        {
            int lo = enc == QualityEncoding.Phred64 ? 64 : 33;
            for (int i = 0; i < 300; i++)
            {
                string s = new(Enumerable.Range(0, rng.Next(1, 40)).Select(_ => (char)rng.Next(lo, 127)).ToArray());
                Assert.That(QualityScoreAnalyzer.DecodeQualityStringLenient(s, enc),
                    Is.EqualTo(QualityScoreAnalyzer.ParseQualityString(s, enc)));
            }
        }
    }

    [Test]
    public void DecodeQualityStringLenient_Auto_ResolvesLikeStrict()
        => Assert.That(QualityScoreAnalyzer.DecodeQualityStringLenient("hhhh", QualityEncoding.Auto), Is.EqualTo(new[] { 40, 40, 40, 40 }));

    [Test]
    public void CalculateStatistics_StaysTotalOnOutOfAlphabetText_ValidInputUnchanged()
    {
        // Documented tolerance: statistics never throw on arbitrary text.
        var junk = QualityScoreAnalyzer.CalculateStatistics("\0 I", QualityEncoding.Phred33);
        Assert.That(junk.TotalBases, Is.EqualTo(3));
        Assert.That(junk.MinQuality, Is.EqualTo(-33));
        Assert.That(junk.MaxQuality, Is.EqualTo(40));

        // Valid input: Q = 0, 20, 40 -> mean 20, exactly as the Phred definition gives.
        var ok = QualityScoreAnalyzer.CalculateStatistics("!5I", QualityEncoding.Phred33);
        Assert.That(ok.MeanQuality, Is.EqualTo(20.0).Within(1e-12));
        Assert.That(ok.BasesAboveQ20, Is.EqualTo(2));
        Assert.That(ok.BasesAboveQ30, Is.EqualTo(1));

        var multi = QualityScoreAnalyzer.CalculateStatistics(new[] { "!5I", "\0" }, QualityEncoding.Phred33);
        Assert.That(multi.TotalBases, Is.EqualTo(4));
        Assert.That(multi.MinQuality, Is.EqualTo(-33));
    }

    #endregion

    #region Conversion (Biopython oracle) and metamorphic properties

    [Test]
    public void ConvertEncoding_Phred33ToPhred64_MatchesBiopythonFastqIllumina()
    {
        // Biopython: convert "!5I?>=<#" fastq -> fastq-illumina gives "@Th^]\[B"
        Assert.That(QualityScoreAnalyzer.ConvertEncoding("!5I?>=<#", QualityEncoding.Phred33, QualityEncoding.Phred64), Is.EqualTo("@Th^]\\[B"));
        Assert.That(QualityScoreAnalyzer.ConvertEncoding("@Th^]\\[B", QualityEncoding.Phred64, QualityEncoding.Phred33), Is.EqualTo("!5I?>=<#"));
    }

    [Test]
    public void ConvertEncoding_ScoreAbove62_IsNotRepresentableInPhred64()
    {
        // Cock et al. 2010: Phred+64 holds Q 0-62. Biopython truncates (with a data-loss warning);
        // this library refuses rather than silently change a quality.
        Assert.Throws<ArgumentOutOfRangeException>(() => QualityScoreAnalyzer.ConvertEncoding("I~", QualityEncoding.Phred33, QualityEncoding.Phred64));
    }

    [Test]
    public void ConvertEncoding_PreservesPhredScores_AndRoundTrips_RandomStrings()
    {
        var rng = new Random(72_002);
        for (int i = 0; i < 500; i++)
        {
            var scores = Enumerable.Range(0, rng.Next(0, 50)).Select(_ => rng.Next(0, 63)).ToArray();
            string s33 = QualityScoreAnalyzer.ToQualityString(scores, QualityEncoding.Phred33);
            string s64 = QualityScoreAnalyzer.ConvertEncoding(s33, QualityEncoding.Phred33, QualityEncoding.Phred64);

            Assert.That(QualityScoreAnalyzer.ParseQualityString(s64, QualityEncoding.Phred64), Is.EqualTo(scores), "Phred scores invariant");
            Assert.That(QualityScoreAnalyzer.ConvertEncoding(s64, QualityEncoding.Phred64, QualityEncoding.Phred33), Is.EqualTo(s33), "round trip");
            Assert.That(s64.Select((c, k) => c - s33[k]), Is.All.EqualTo(31), "offsets differ by 64 - 33");
        }
    }

    [Test]
    public void ParseWriteParse_IsIdentity_ForBothEncodings_AndMatchesBiopythonScores()
    {
        const string sanger = "@r1 d one\nACGTACGT\n+\n!5I~hhJ#\n@r2\nTTGA\n+r2\n0123\n";
        var recs = FastqParser.Parse(sanger, QualityEncoding.Phred33).ToList();

        // Biopython: r1 [0,20,40,93,71,71,41,2]; r2 [15,16,17,18]
        Assert.That(recs[0].QualityScores, Is.EqualTo(new[] { 0, 20, 40, 93, 71, 71, 41, 2 }));
        Assert.That(recs[1].QualityScores, Is.EqualTo(new[] { 15, 16, 17, 18 }));
        Assert.That(recs[0].Description, Is.EqualTo("d one"));

        var again = FastqParser.Parse(string.Concat(recs.Select(FastqParser.ToFastqString)), QualityEncoding.Phred33).ToList();
        Assert.That(again.Select(r => (r.Id, r.Description, r.Sequence, r.QualityString)),
            Is.EqualTo(recs.Select(r => (r.Id, r.Description, r.Sequence, r.QualityString))));
        Assert.That(again.Select(r => r.QualityScores.ToArray()), Is.EqualTo(recs.Select(r => r.QualityScores.ToArray())));
    }

    [Test]
    public void Parse_Phred64File_MatchesBiopythonFastqIllumina()
    {
        // Biopython fastq-illumina: a -> [0,1,40,62], b -> [40,40]
        var recs = FastqParser.Parse("@a\nACGT\n+\n@Ah~\n@b\nAC\n+\nhh\n", QualityEncoding.Phred64).ToList();
        Assert.That(recs[0].QualityScores, Is.EqualTo(new[] { 0, 1, 40, 62 }));
        Assert.That(recs[1].QualityScores, Is.EqualTo(new[] { 40, 40 }));
    }

    [Test]
    public void Parse_SameInput_ParserAndAnalyzerAgree_RandomRecords()
    {
        var rng = new Random(72_003);
        for (int i = 0; i < 100; i++)
        {
            var sb = new System.Text.StringBuilder();
            int n = rng.Next(1, 6);
            for (int r = 0; r < n; r++)
            {
                int len = rng.Next(1, 30); // zero-length records are covered by the parser tests (a trailing empty quality line cannot survive line splitting)
                sb.Append('@').Append("id").Append(r).Append(r % 2 == 0 ? " some desc" : "").Append('\n');
                sb.Append(new string(Enumerable.Range(0, len).Select(_ => "ACGT"[rng.Next(4)]).ToArray())).Append("\n+\n");
                sb.Append(new string(Enumerable.Range(0, len).Select(_ => (char)rng.Next(33, 127)).ToArray())).Append('\n');
            }
            var viaParser = FastqParser.Parse(sb.ToString(), QualityEncoding.Phred33).ToList();
            var viaAnalyzer = QualityScoreAnalyzer.ParseFastq(sb.ToString().TrimEnd('\n').Split('\n')).ToList();

            Assert.That(viaAnalyzer.Select(r => (r.Id, r.Description, r.Sequence, r.QualityString)),
                Is.EqualTo(viaParser.Select(r => (r.Id, r.Description, r.Sequence, r.QualityString))));
            foreach (var r in viaParser)
                Assert.That(r.QualityScores.Count, Is.EqualTo(r.Sequence.Length), "one score per base");
        }
    }

    [Test]
    public void ErrorProbability_PhredDefinition_RoundTripsThroughScores()
    {
        // Q = -10 log10 P: P = 10^(-Q/10) -> Q (rounded) for every representable Q.
        for (int q = 0; q <= 93; q++)
            Assert.That(FastqParser.ErrorProbabilityToPhred(QualityScoreAnalyzer.PhredToErrorProbability(q)), Is.EqualTo(q), $"Q{q}");
        Assert.That(QualityScoreAnalyzer.PhredToErrorProbability(10), Is.EqualTo(0.1).Within(1e-15));
        Assert.That(QualityScoreAnalyzer.PhredToErrorProbability(20), Is.EqualTo(0.01).Within(1e-15));
        Assert.That(QualityScoreAnalyzer.PhredToErrorProbability(30), Is.EqualTo(0.001).Within(1e-15));
    }

    #endregion
}
