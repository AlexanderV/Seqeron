using NUnit.Framework;
using Seqeron.Mcp.Analysis.Tools;

namespace Seqeron.Mcp.Analysis.Tests;

/// <summary>
/// Tests for the <c>reversal_distance</c> MCP tool.
/// Expected values from GRIMM 2.01 / breadth-first search, NOT the wrapper output.
/// </summary>
[TestFixture]
public class ReversalDistanceTests
{
    [Test]
    public void ReversalDistance_Schema_ValidatesCorrectly()
    {
        Assert.DoesNotThrow(() => AnalysisTools.ReversalDistance(new[] { 1, 2, 3 }, new[] { 3, 2, 1 }));
        Assert.Throws<ArgumentException>(() => AnalysisTools.ReversalDistance(null!, new[] { 1 }));
        Assert.Throws<ArgumentException>(() => AnalysisTools.ReversalDistance(new[] { 1 }, null!));
        Assert.Throws<ArgumentException>(() => AnalysisTools.ReversalDistance(new[] { 1, 2 }, new[] { 1 }));
    }

    [Test]
    public void ReversalDistance_Binding_InvokesSuccessfully()
    {
        // Identical permutations -> distance 0.
        var same = AnalysisTools.ReversalDistance(new[] { 1, 2, 3, 4 }, new[] { 1, 2, 3, 4 }).Distance;
        Assert.That(same, Is.EqualTo(0));

        // Full reversal -> 1 reversal.
        var reversed = AnalysisTools.ReversalDistance(new[] { 1, 2, 3, 4 }, new[] { 4, 3, 2, 1 }).Distance;
        Assert.That(reversed, Is.EqualTo(1));
    }

    [Test]
    public void ReversalDistance_ExactValueAboveTheBreakpointBound()
    {
        var d = AnalysisTools.ReversalDistance(new[] { 2, 3, 1, 6, 5, 4 }, new[] { 1, 2, 3, 4, 5, 6 }).Distance;
        Assert.That(d, Is.EqualTo(3));
    }

    [Test]
    public void ReversalDistance_Signed_IsHannenhalliPevznerDistance()
    {
        var d = AnalysisTools.ReversalDistance(
            new[] { -2, -3, 1, 6, -5, -4 }, new[] { 1, 2, 3, 4, 5, 6 }, signed: true).Distance;
        Assert.That(d, Is.EqualTo(4));
    }
}
