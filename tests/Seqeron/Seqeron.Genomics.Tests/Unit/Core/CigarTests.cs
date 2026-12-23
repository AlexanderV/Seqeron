using Seqeron.Genomics.Core;

namespace Seqeron.Genomics.Tests.Unit.Core;

/// <summary>
/// SAMv1 §1.4 grammar <c>\*|([0-9]+[MIDNSHP=X])+</c>, §1.4.6 operation table and clipping rules, §4.2 28-bit
/// lengths. Operations and lengths were compared with pysam 0.24.1 (htslib).
/// </summary>
[TestFixture]
[Category("Core")]
public class CigarTests
{
    [Test]
    public void Parse_AllOperations_WithQueryAndReferenceLengths()
    {
        var operations = Cigar.Parse("5H3S10M2I4D100N1P7=2X3S5H");

        Assert.Multiple(() =>
        {
            Assert.That(string.Concat(operations), Is.EqualTo("5H3S10M2I4D100N1P7=2X3S5H"));
            Assert.That(Cigar.QueryLength(operations), Is.EqualTo(3 + 10 + 2 + 7 + 2 + 3));  // pysam infer_query_length
            Assert.That(Cigar.ReferenceLength(operations), Is.EqualTo(10 + 4 + 100 + 7 + 2)); // pysam reference_length
            Assert.That(Cigar.HasValidClipping(operations), Is.True);
        });
    }

    [Test]
    public void Parse_Unavailable_HasNoOperations() => Assert.That(Cigar.Parse("*"), Is.Empty);

    [TestCase("")]
    [TestCase("M")]
    [TestCase("10")]
    [TestCase("10m")]
    [TestCase("10Z")]
    [TestCase("5B")]            // htslib extension, not in SAMv1
    [TestCase("+1M")]
    [TestCase(" 1M")]
    [TestCase("1M ")]
    [TestCase("**")]
    [TestCase("268435456M")]    // htslib: "CIGAR length too long"
    [TestCase("99999999999999999999M")]
    public void Parse_NotACigar_Fails(string cigar)
    {
        Assert.Multiple(() =>
        {
            Assert.That(Cigar.TryParse(cigar, out var operations, out var error), Is.False);
            Assert.That(operations, Is.Empty);
            Assert.That(error, Is.Not.Null);
            Assert.Throws<FormatException>(() => Cigar.Parse(cigar));
        });
    }

    [TestCase("268435455M")]
    [TestCase("0M")]
    [TestCase("1M1M")]
    public void Parse_GrammarLimits_Succeed(string cigar) => Assert.That(string.Concat(Cigar.Parse(cigar)), Is.EqualTo(cigar));

    [TestCase("5H5S5M5S5H", true)]
    [TestCase("3S", true)]
    [TestCase("5H", true)]
    [TestCase("5M5H5M", false)]
    [TestCase("5M5S5M", false)]
    [TestCase("5S5H5M", false)]
    public void ClippingPlacement_FollowsTheSpecification(string cigar, bool valid) =>
        Assert.That(Cigar.HasValidClipping(Cigar.Parse(cigar)), Is.EqualTo(valid));
}
