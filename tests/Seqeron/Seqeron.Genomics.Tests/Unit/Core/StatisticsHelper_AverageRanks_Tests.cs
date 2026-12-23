// StatisticsHelper.AverageRanks — R rank(x), added for the TMM normalisation (TRANS-EXPR-001).

using Seqeron.Genomics.Infrastructure;

namespace Seqeron.Genomics.Tests.Unit.Core;

[TestFixture]
public class StatisticsHelper_AverageRanks_Tests
{
    [Test]
    public void AverageRanks_MatchesR()
    {
        Assert.Multiple(() =>
        {
            Assert.That(StatisticsHelper.AverageRanks([3, 1, 3, 2]), Is.EqualTo(new[] { 3.5, 1, 3.5, 2 }));
            Assert.That(StatisticsHelper.AverageRanks([7, 7, 7]), Is.EqualTo(new double[] { 2, 2, 2 }));
            Assert.That(StatisticsHelper.AverageRanks([]), Is.Empty);
            Assert.Throws<ArgumentNullException>(() => StatisticsHelper.AverageRanks(null!));
            Assert.Throws<ArgumentException>(() => StatisticsHelper.AverageRanks([1, double.NaN]));
        });
    }
}
