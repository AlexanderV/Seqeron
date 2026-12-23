using NUnit.Framework;
using Seqeron.Mcp.Analysis.Tools;

namespace Seqeron.Mcp.Analysis.Tests;

/// <summary>
/// Tests for the <c>find_signal_peptide_cleavage_sites</c> MCP tool. Expected values: the published EMBOSS sigcleave
/// report for ACH2_DROME (nine hits above 3.5; mature start = last residue of the reported span + 1).
/// </summary>
[TestFixture]
public class FindSignalPeptideCleavageSitesTests
{
    private const string Ach2Drome = PredictSignalPeptideTests.Ach2Drome;

    [Test]
    public void FindSignalPeptideCleavageSites_Schema_ValidatesCorrectly()
    {
        Assert.DoesNotThrow(() => AnalysisTools.FindSignalPeptideCleavageSites(Ach2Drome));
        Assert.Throws<ArgumentException>(() => AnalysisTools.FindSignalPeptideCleavageSites(""));
        Assert.Throws<ArgumentException>(() => AnalysisTools.FindSignalPeptideCleavageSites(null!));
        Assert.Throws<ArgumentOutOfRangeException>(() => AnalysisTools.FindSignalPeptideCleavageSites(Ach2Drome, searchLength: 0));
    }

    [Test]
    public void FindSignalPeptideCleavageSites_Binding_EqualsSigcleaveReport()
    {
        var items = AnalysisTools.FindSignalPeptideCleavageSites(Ach2Drome).Items;

        Assert.That(items.Select(i => (i.CleavagePosition, Math.Round(i.Score, 3))), Is.EqualTo(new[]
        {
            (42, 13.739), (39, 12.135), (41, 10.465), (541, 7.360), (343, 6.981),
            (37, 5.057), (44, 4.026), (540, 3.751), (321, 3.632),
        }));
        Assert.That(items[3].WindowSequence, Is.EqualTo("FLWLFMIASLVGTFV"));
        Assert.That(items[3].SignalSequence, Is.EqualTo(Ach2Drome[..540]));
    }

    // The same report restricted by score, by position and by the zero-count rule.
    [Test]
    public void FindSignalPeptideCleavageSites_ForwardsOptions()
    {
        const string rnas7 = PredictSignalPeptideTests.Rnas7;
        // OmpA (P0A910, first 40 residues): sigcleave -prokaryote gives 17.007 at mature start 22.
        const string ompA = "MKKTAIAIAVALAGFATVAQAAPKDNTWYTGAKLGWSQYH";

        Assert.Multiple(() =>
        {
            Assert.That(AnalysisTools.FindSignalPeptideCleavageSites(Ach2Drome, minWeight: 10).Items.Select(i => i.CleavagePosition),
                Is.EqualTo(new[] { 42, 39, 41 }));
            Assert.That(AnalysisTools.FindSignalPeptideCleavageSites(Ach2Drome, searchLength: 40).Items.Select(i => i.CleavagePosition),
                Is.EqualTo(new[] { 39, 37 }));
            Assert.That(AnalysisTools.FindSignalPeptideCleavageSites(rnas7, searchLength: 40).Items[0].CleavagePosition, Is.EqualTo(29));
            Assert.That(AnalysisTools.FindSignalPeptideCleavageSites(rnas7, searchLength: 40, originalZeroCounts: true).Items[0].CleavagePosition,
                Is.EqualTo(23));
            var best = AnalysisTools.FindSignalPeptideCleavageSites(ompA, prokaryote: true, minWeight: 7.5).Items[0];
            Assert.That(best.CleavagePosition, Is.EqualTo(22));
            Assert.That(best.Score, Is.EqualTo(17.007).Within(5.1e-4));
        });
    }

    // sigcleave -minweight 0: 5.635, 3.449 and 1.146 for residues 1->3, 2->4 and 3->5.
    [Test]
    public void FindSignalPeptideCleavageSites_ForwardsTruncatedWindows()
    {
        const string protein = "LLLAADEKRSTNQGHPDEKR";
        Assert.Multiple(() =>
        {
            Assert.That(AnalysisTools.FindSignalPeptideCleavageSites(protein, minWeight: 0, truncatedWindows: true).Items
                .Select(i => (i.CleavagePosition, Math.Round(i.Score, 3))), Is.EqualTo(new[] { (4, 5.635), (5, 3.449), (6, 1.146) }));
            Assert.That(AnalysisTools.FindSignalPeptideCleavageSites(protein, minWeight: 0).Items, Is.Empty);
        });
    }

    [Test]
    public void FindSignalPeptideCleavageSites_NaNMinWeight_IsRejected() =>
        Assert.That(() => AnalysisTools.FindSignalPeptideCleavageSites(Ach2Drome, minWeight: double.NaN),
            Throws.InstanceOf<ArgumentOutOfRangeException>());
}
