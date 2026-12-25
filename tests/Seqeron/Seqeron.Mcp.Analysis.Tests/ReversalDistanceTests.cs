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

    // Circle [3,4,1,2] is the identity read from gene 3; linearly it needs reversals.
    [Test]
    public void ReversalDistance_Circular_RotationIsTheSameGenome()
    {
        int[] p = [3, 4, 1, 2], identity = [1, 2, 3, 4];
        Assert.That(AnalysisTools.ReversalDistance(p, identity, circular: true).Distance, Is.EqualTo(0));
        Assert.That(AnalysisTools.ReversalDistance(p, identity, signed: true, circular: true).Distance, Is.EqualTo(0));
    }

    [Test]
    public void ReversalDistance_Signed_Scenario_HasOptimalLengthAndEndsAtPermutation2()
    {
        int[] p = [-2, -3, 1, 6, -5, -4], identity = [1, 2, 3, 4, 5, 6];
        var result = AnalysisTools.ReversalDistance(p, identity, signed: true, includeScenario: true);

        Assert.That(result.Scenario, Has.Length.EqualTo(4));
        Assert.That(result.Scenario![^1].Genome, Is.EqualTo(identity));
        Assert.That(AnalysisTools.ReversalDistance(p, identity, signed: true).Scenario, Is.Null);
    }

    // Breadth-first search: d([2,3,1,6,5,4]) = 3.
    [TestCase(false)]
    [TestCase(true)]
    public void ReversalDistance_Unsigned_Scenario_HasOptimalLengthAndEndsAtPermutation2(bool circular)
    {
        int[] p = [2, 3, 1, 6, 5, 4], identity = [1, 2, 3, 4, 5, 6];
        var result = AnalysisTools.ReversalDistance(p, identity, circular: circular, includeScenario: true);

        Assert.That(result.Distance, Is.EqualTo(AnalysisTools.ReversalDistance(p, identity, circular: circular).Distance));
        Assert.That(result.Scenario, Has.Length.EqualTo(result.Distance));
        if (!circular)
        {
            Assert.That(result.Distance, Is.EqualTo(3));
            Assert.That(result.Scenario![^1].Genome, Is.EqualTo(identity));
        }
    }
}
