using NUnit.Framework;
using Seqeron.Mcp.MolTools.Tools;

namespace Seqeron.Mcp.MolTools.Tests;

// MRNA-SIGNAL-001 MCP wrapper (research-grade, alpha, not for clinical or diagnostic use).
[TestFixture]
public class MrnaSignalInsertTests
{
    private const string Payload = "NLVPMVATVGILGFVFTL";

    [Test]
    public void MrnaSignalInsert_Schema_ValidatesCorrectly()
    {
        Assert.DoesNotThrow(() => MolToolsTools.mrna_signal_insert(Payload, "SEC"));
        Assert.Throws<ArgumentException>(() => MolToolsTools.mrna_signal_insert("", "SEC"));
        Assert.Throws<ArgumentException>(() => MolToolsTools.mrna_signal_insert(null!, "SEC"));
        Assert.Throws<ArgumentException>(() => MolToolsTools.mrna_signal_insert(Payload, ""));
        Assert.Throws<ArgumentException>(() => MolToolsTools.mrna_signal_insert(Payload, "Bogus"));
        Assert.Throws<ArgumentException>(() => MolToolsTools.mrna_signal_insert("NLV*PM", "tPA"));
    }

    [Test]
    public void MrnaSignalInsert_Binding_MatchesOracleConstructs()
    {
        // Oracle construct rows (mrna_signal_oracle.py): SEC+MITD length 99, payload 27..44, MITD 45..99.
        var sec = MolToolsTools.mrna_signal_insert(Payload, "sec");
        Assert.That(sec.Protein, Has.Length.EqualTo(99));
        Assert.That((sec.SignalPeptideLength, sec.PayloadStart, sec.PayloadEnd, sec.MitdStart, sec.MitdEnd), Is.EqualTo((26, 27, 44, (int?)45, (int?)99)));

        // tPA without MITD: length 40, payload 23..40.
        var tpa = MolToolsTools.mrna_signal_insert(Payload, "tPA", add_mitd: false);
        Assert.That(tpa.Protein, Is.EqualTo("MDAMKRGLCCVLLLCGAVFVSP" + Payload));
        Assert.That((tpa.PayloadStart, tpa.PayloadEnd, tpa.MitdStart, tpa.MitdEnd), Is.EqualTo((23, 40, (int?)null, (int?)null)));
    }
}
