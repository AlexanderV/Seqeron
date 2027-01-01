// F6209: -D 0 / -R 0 through the align_read / align_read_pair tools, as bowtie2 accepts them.
using NUnit.Framework;
using Seqeron.Mcp.Alignment.Tools;

namespace Seqeron.Mcp.Alignment.Tests;

[TestFixture]
public class Bowtie2ZeroEffortMcpTests
{
    private const string Reference = "ACGTACGGTCAGTTAGCCATGGATCCGATTACAGGCTTAACCGGTT";

    [Test]
    public void AlignReadAndPair_AcceptZeroFailStreakAndReseeds()
    {
        string read = Reference.Substring(5, 30);

        var single = AlignmentTools.AlignRead(Reference, read, failStreak: 0, reseeds: 0);
        var pair = AlignmentTools.AlignReadPair(Reference, read, read, failStreak: 0, reseeds: 0);

        Assert.That(single.Aligned, Is.True);
        Assert.That(pair, Is.Not.Null);
        Assert.That(() => AlignmentTools.AlignRead(Reference, read, reseeds: -1), NUnit.Framework.Throws.ArgumentException);
    }
}
