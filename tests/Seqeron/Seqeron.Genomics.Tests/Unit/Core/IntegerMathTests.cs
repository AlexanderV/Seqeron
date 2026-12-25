using Seqeron.Genomics.Infrastructure;

namespace Seqeron.Genomics.Tests.Unit.Core;

[TestFixture]
public class IntegerMathTests
{
    // Definition: 0 <= r < m and value - r divisible by m (Python's % for a positive modulus gives the same values).
    [TestCase(0L, 7, 0)]
    [TestCase(9L, 7, 2)]
    [TestCase(-1L, 7, 6)]
    [TestCase(-7L, 7, 0)]
    [TestCase(-8L, 7, 6)]
    [TestCase(long.MinValue, 7, 6)]
    [TestCase(long.MaxValue, int.MaxValue, 1)]
    [TestCase(-1L, int.MaxValue, 2147483646)]
    public void NonNegativeRemainder_IsLeastNonNegativeResidue(long value, int modulus, int expected) =>
        Assert.That(IntegerMath.NonNegativeRemainder(value, modulus), Is.EqualTo(expected));

    [TestCase(0)]
    [TestCase(-3)]
    public void NonNegativeRemainder_NonPositiveModulus_Throws(int modulus) =>
        Assert.Throws<ArgumentOutOfRangeException>(() => IntegerMath.NonNegativeRemainder(1, modulus));

    // Oracle: Python 3 `a // b` (floor division) for every sign combination, exact multiples included.
    [TestCase(7L, 2L, 3L)]
    [TestCase(-7L, 2L, -4L)]
    [TestCase(7L, -2L, -4L)]
    [TestCase(-7L, -2L, 3L)]
    [TestCase(-1L, 7L, -1L)]
    [TestCase(0L, 5L, 0L)]
    [TestCase(6L, 3L, 2L)]
    [TestCase(-6L, 3L, -2L)]
    [TestCase(6L, -3L, -2L)]
    [TestCase(-6L, -3L, 2L)]
    [TestCase(-8L, 200L, -1L)]
    [TestCase(4611686018427387904L, 3L, 1537228672809129301L)]
    [TestCase(-4611686018427387904L, 7L, -658812288346769701L)]
    public void FloorDivide_EqualsPythonFloorDivision(long value, long divisor, long expected) =>
        Assert.That(IntegerMath.FloorDivide(value, divisor), Is.EqualTo(expected));

    [Test]
    public void FloorDivide_ZeroDivisor_Throws() =>
        Assert.Throws<DivideByZeroException>(() => IntegerMath.FloorDivide(1, 0));
}
