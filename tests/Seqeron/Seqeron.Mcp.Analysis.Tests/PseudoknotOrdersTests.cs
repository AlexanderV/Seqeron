using NUnit.Framework;
using Seqeron.Mcp.Analysis.Tools;

namespace Seqeron.Mcp.Analysis.Tests;

/// <summary>
/// Tests for the <c>pseudoknot_orders</c> MCP tool (RNA-PSEUDOKNOT-001). Expected values: biotite
/// <c>structure.pseudoknots</c> docstring example ("ABCbac": orders [0 0 1], "(([))]") and ViennaRNA 2.7.2
/// <c>RNA.db_from_ptable</c> on the same pair table.
/// </summary>
[TestFixture]
public class PseudoknotOrdersTests
{
    private static BasePairItem Bp(int p1, int p2) => new(p1, p2, 'G', 'C', "WatsonCrick");

    [Test]
    public void PseudoknotOrders_Schema_ValidatesCorrectly()
    {
        Assert.DoesNotThrow(() => AnalysisTools.PseudoknotOrders(Array.Empty<BasePairItem>(), 0));
        Assert.Throws<ArgumentException>(() => AnalysisTools.PseudoknotOrders(new[] { Bp(0, 5), Bp(5, 8) }, 10));
        Assert.Throws<ArgumentException>(() => AnalysisTools.PseudoknotOrders(new[] { Bp(0, 5) }, 5));
    }

    [Test]
    public void PseudoknotOrders_Binding_InvokesSuccessfully()
    {
        var r = AnalysisTools.PseudoknotOrders(new[] { Bp(0, 4), Bp(1, 3), Bp(2, 5) }, 6);
        Assert.Multiple(() =>
        {
            Assert.That(r.Orders, Is.EqualTo(new[] { 0, 0, 1 }));
            Assert.That(r.OrderDotBracket, Is.EqualTo("(([))]"));
            Assert.That(r.DotBracket, Is.EqualTo("(([))]"));
        });

        // Larger 3' stem kept at order 0 (maximum nested subset); ViennaRNA's 5'→3' passes open the 5' pair first.
        var u = AnalysisTools.PseudoknotOrders(new[] { Bp(0, 6), Bp(2, 10), Bp(3, 9), Bp(4, 8) }, 12);
        Assert.Multiple(() =>
        {
            Assert.That(u.Orders, Is.EqualTo(new[] { 1, 0, 0, 0 }));
            Assert.That(u.OrderDotBracket, Is.EqualTo("[.(((.].)))."));
            Assert.That(u.DotBracket, Is.EqualTo("(.[[[.).]]]."));
        });
    }

    // F21 counterexample: iterated "maximise order 0" needs 4 orders, the exact minimum is 3 layers.
    [Test]
    public void PseudoknotOrders_MinimumLayers_ExactWhereOrdersAreAnUpperBound()
    {
        var r = AnalysisTools.PseudoknotOrders(
            new[] { Bp(0, 4), Bp(1, 12), Bp(2, 6), Bp(3, 10), Bp(8, 13), Bp(9, 14) }, 15);
        var pairs = new[] { (0, 4), (1, 12), (2, 6), (3, 10), (8, 13), (9, 14) };
        Assert.Multiple(() =>
        {
            Assert.That(r.Orders.Max() + 1, Is.EqualTo(4));
            Assert.That(r.MinimumLayers, Is.EqualTo(3));
            Assert.That(r.MinimumLayerAssignment, Has.Length.EqualTo(6));
            Assert.That(r.MinimumLayerAssignment.Max(), Is.EqualTo(2));
            for (int a = 0; a < 6; a++)
                for (int b = a + 1; b < 6; b++)
                {
                    bool cross = (pairs[a].Item1 < pairs[b].Item1 && pairs[b].Item1 < pairs[a].Item2 && pairs[a].Item2 < pairs[b].Item2)
                              || (pairs[b].Item1 < pairs[a].Item1 && pairs[a].Item1 < pairs[b].Item2 && pairs[b].Item2 < pairs[a].Item2);
                    if (cross) Assert.That(r.MinimumLayerAssignment[a], Is.Not.EqualTo(r.MinimumLayerAssignment[b]));
                }
            var h = AnalysisTools.PseudoknotOrders(new[] { Bp(0, 4), Bp(1, 3), Bp(2, 5) }, 6);
            Assert.That(h.MinimumLayers, Is.EqualTo(2));
            Assert.That(AnalysisTools.PseudoknotOrders(Array.Empty<BasePairItem>(), 0).MinimumLayers, Is.EqualTo(0));
        });
    }
}
