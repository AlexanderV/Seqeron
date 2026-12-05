namespace SuffixTree.Esa.Tests.Views;

/// <summary>The checked bridges to the 32-bit engine (work package S2.3): the boundary at <see cref="int.MaxValue"/> and the numbers that a narrowing cast would wrap (2^32 + 1 is 1 as a 32-bit number).</summary>
[TestFixture]
public class IntBridgeTests
{
    [Test]
    public void Length_TakesEveryIntegerFromZeroToIntMaxValue_AndNothingAbove()
    {
        Assert.That(IntBridge.Length(0, "x"), Is.EqualTo(0));
        Assert.That(IntBridge.Length(1, "x"), Is.EqualTo(1));
        Assert.That(IntBridge.Length(int.MaxValue - 1, "x"), Is.EqualTo(int.MaxValue - 1));
        Assert.That(IntBridge.Length(int.MaxValue, "x"), Is.EqualTo(int.MaxValue));
        foreach (long length in new[] { int.MaxValue + 1L, (1L << 32) - 1, 1L << 32, (1L << 32) + 1, (1L << 33) + 5, long.MaxValue, -1, -2, int.MinValue, long.MinValue })
        {
            Assert.That(() => IntBridge.Length(length, "the thing"), Throws.TypeOf<NotSupportedException>().With.Message.Contains("the thing").And.Message.Contains(length.ToString(System.Globalization.CultureInfo.InvariantCulture)), $"length {length}");
        }
    }

    [Test]
    public void Value_TakesEveryIntegerFromZeroToIntMaxValue_AndNothingAbove()
    {
        Assert.That(IntBridge.Value(0, "x"), Is.EqualTo(0));
        Assert.That(IntBridge.Value(int.MaxValue - 1, "x"), Is.EqualTo(int.MaxValue - 1));
        Assert.That(IntBridge.Value(int.MaxValue, "x"), Is.EqualTo(int.MaxValue));
        foreach (long value in new[] { int.MaxValue + 1L, (1L << 32) - 1, 1L << 32, (1L << 32) + 1, (1L << 33) + 5, long.MaxValue, -1, -2, int.MinValue, long.MinValue })
        {
            Assert.That(() => IntBridge.Value(value, "the entry"), Throws.TypeOf<InvalidDataException>().With.Message.Contains("the entry").And.Message.Contains("damaged"), $"value {value}");
        }
    }

    /// <summary>S2.6 (review row R10): an array of more than <see cref="Array.MaxLength"/> entries fits an int and is still no array; the length of one is refused by name at the limit and one above it, and the check allocates nothing.</summary>
    [Test]
    public void ArrayLength_TakesEveryLengthUpToArrayMaxLength_AndNothingAbove()
    {
        Assert.That(IntBridge.ArrayLength(0, "x"), Is.EqualTo(0));
        Assert.That(IntBridge.ArrayLength(1, "x"), Is.EqualTo(1));
        Assert.That(IntBridge.ArrayLength(Array.MaxLength - 1L, "x"), Is.EqualTo(Array.MaxLength - 1));
        Assert.That(IntBridge.ArrayLength(Array.MaxLength, "x"), Is.EqualTo(Array.MaxLength), "the largest array: no allocation is made here");
        foreach (long length in new[] { Array.MaxLength + 1L, Array.MaxLength + 56L, int.MaxValue, int.MaxValue + 1L, 1L << 32, long.MaxValue, -1, int.MinValue, long.MinValue })
        {
            Assert.That(() => IntBridge.ArrayLength(length, "the thing"), Throws.TypeOf<NotSupportedException>().With.Message.Contains("the thing").And.Message.Contains(length.ToString(System.Globalization.CultureInfo.InvariantCulture)).And.Message.Contains(Array.MaxLength.ToString(System.Globalization.CultureInfo.InvariantCulture)), $"length {length}");
        }
    }

    /// <summary>S2.6: the guard of a string made from a text of a container (<see cref="IndexLimits.MaxString"/>) at the limit and one above it, without making a string.</summary>
    [Test]
    public void RequireStringLength_AcceptsTheLimit_AndRefusesOneAbove_ByTheTable()
    {
        IndexLimits.RequireStringLength(0);
        IndexLimits.RequireStringLength(1);
        IndexLimits.RequireStringLength(IndexLimits.MaxString - 1);
        IndexLimits.RequireStringLength(IndexLimits.MaxString);
        foreach (long length in new[] { IndexLimits.MaxString + 1, IndexLimits.MaxString + 32, int.MaxValue, 1L << 33, long.MaxValue })
        {
            Assert.That(() => IndexLimits.RequireStringLength(length), Throws.TypeOf<NotSupportedException>().With.Message.Contains($"{length} symbols").And.Message.Contains($"MaxString = {IndexLimits.MaxString}"), $"length {length}");
        }
    }
}
