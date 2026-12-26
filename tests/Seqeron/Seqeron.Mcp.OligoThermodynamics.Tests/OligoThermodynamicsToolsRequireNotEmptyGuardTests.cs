// SPDX-License-Identifier: GPL-2.0-or-later
// Tests of the MCP server Seqeron.Mcp.OligoThermodynamics (Primer3-style primer / probe design, ntthal); licensed under the GNU General Public License, version 2 or (at your option) any later version (see LICENSE in the server project).
using NUnit.Framework;
using Seqeron.Mcp.OligoThermodynamics.Tools;

namespace Seqeron.Mcp.OligoThermodynamics.Tests;

/// <summary>
/// Characterisation of every null-or-empty text guard of the primer and probe wrappers of this server (B02 R13 for the
/// tools that lived in <c>Seqeron.Mcp.MolTools</c> before WP80 moved them here; merged from master in B09 WP112h2). Each guard calls
/// the shared <c>MolToolsTools.RequireNotEmpty</c>: the exception is an <see cref="System.ArgumentException"/> (never an
/// <see cref="System.ArgumentNullException"/>), its message begins with the wrapper's own label text and its <c>ParamName</c> is the MCP parameter
/// name. One case per guard site, exercised with both <c>""</c> and <c>null</c>.
/// </summary>
[TestFixture]
public class OligoThermodynamicsToolsRequireNotEmptyGuardTests
{
    private static IEnumerable<TestCaseData> GuardSites()
    {
        yield return new TestCaseData(
            (System.Action<string?>)(v => OligoThermodynamicsTools.design_primers(v!, 100, 150)),
            "Template cannot be null or empty.", "template").SetName("design_primers/template");
        yield return new TestCaseData(
            (System.Action<string?>)(v => OligoThermodynamicsTools.evaluate_primer(v!, 0, true)),
            "Sequence cannot be null or empty.", "sequence").SetName("evaluate_primer/sequence");
        yield return new TestCaseData(
            (System.Action<string?>)(v => OligoThermodynamicsTools.primer_dimer(v!, "AAAA")),
            "First primer cannot be null or empty.", "primer1").SetName("primer_dimer/primer1");
        yield return new TestCaseData(
            (System.Action<string?>)(v => OligoThermodynamicsTools.primer_dimer("AAAA", v!)),
            "Second primer cannot be null or empty.", "primer2").SetName("primer_dimer/primer2");
        yield return new TestCaseData(
            (System.Action<string?>)(v => OligoThermodynamicsTools.generate_primer_candidates(v!, 0, 60)),
            "Template cannot be null or empty.", "template").SetName("generate_primer_candidates/template");
        yield return new TestCaseData(
            (System.Action<string?>)(v => OligoThermodynamicsTools.design_probes(v!)),
            "Target sequence cannot be null or empty.", "target_sequence").SetName("design_probes/target_sequence");
        yield return new TestCaseData(
            (System.Action<string?>)(v => OligoThermodynamicsTools.design_tiling_probes(v!, 50, 10)),
            "Target sequence cannot be null or empty.", "target_sequence").SetName("design_tiling_probes/target_sequence");
        yield return new TestCaseData(
            (System.Action<string?>)(v => OligoThermodynamicsTools.design_antisense_probes(v!)),
            "mRNA sequence cannot be null or empty.", "mrna_sequence").SetName("design_antisense_probes/mrna_sequence");
        yield return new TestCaseData(
            (System.Action<string?>)(v => OligoThermodynamicsTools.design_molecular_beacon(v!, 20, 5)),
            "Target sequence cannot be null or empty.", "target_sequence").SetName("design_molecular_beacon/target_sequence");
        yield return new TestCaseData(
            (System.Action<string?>)(v => OligoThermodynamicsTools.design_probes_primer3(v!)),
            "Template sequence cannot be null or empty.", "template").SetName("design_probes_primer3/template");
        yield return new TestCaseData(
            (System.Action<string?>)(v => OligoThermodynamicsTools.analyze_oligo(v!)),
            "Sequence cannot be null or empty.", "sequence").SetName("analyze_oligo/sequence");
    }

    [TestCaseSource(nameof(GuardSites))]
    public void Wrapper_RejectsAnEmptyText_WithItsOwnMessageAndParamName(
        System.Action<string?> call, string expectedMessagePrefix, string expectedParamName)
    {
        var ex = Assert.Throws<System.ArgumentException>(() => call(string.Empty));

        Assert.Multiple(() =>
        {
            Assert.That(ex!.Message, Does.StartWith(expectedMessagePrefix));
            Assert.That(ex.ParamName, Is.EqualTo(expectedParamName));
        });
    }

    [TestCaseSource(nameof(GuardSites))]
    public void Wrapper_RejectsANullText_WithItsOwnMessageAndParamName(
        System.Action<string?> call, string expectedMessagePrefix, string expectedParamName)
    {
        var ex = Assert.Throws<System.ArgumentException>(() => call(null));

        Assert.Multiple(() =>
        {
            Assert.That(ex!.Message, Does.StartWith(expectedMessagePrefix));
            Assert.That(ex.ParamName, Is.EqualTo(expectedParamName));
        });
    }
}
