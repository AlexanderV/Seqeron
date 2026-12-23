using NUnit.Framework;
using Seqeron.Mcp.MolTools.Models;
using Seqeron.Mcp.MolTools.Tools;

namespace Seqeron.Mcp.MolTools.Tests;

// MRNA-CODON-STRUCT-001 MCP wrappers (research-grade, alpha, not for clinical or diagnostic use).
// Expected values come from the definitions of Zhang et al. 2023 (eq. 3, 5), the LinearDesign README examples and the oracle rows of the
// unit (docs/Evidence/MRNA-CODON-STRUCT-001-Evidence.md), not from the code.
[TestFixture]
public class MrnaCodonStructureToolsTests
{
    private const string Bases = "UCAG";

    // Hand table: every codon frequency 1 except AAG = 3, so w(AAA) = 1/3 and every other family member is 1 (single-member and uniform families).
    private static CodonUsageTableInput HandTable()
    {
        var f = new Dictionary<string, double>();
        foreach (char a in Bases)
            foreach (char b in Bases)
                foreach (char c in Bases)
                    f[$"{a}{b}{c}"] = 1.0;
        f["AAG"] = 3.0;
        return new CodonUsageTableInput(null, "hand", f);
    }

    [Test]
    public void MrnaCodonDesign_Schema_ValidatesCorrectly()
    {
        var t = HandTable();
        Assert.DoesNotThrow(() => MolToolsTools.mrna_codon_design("MK", t));
        Assert.Throws<ArgumentException>(() => MolToolsTools.mrna_codon_design("", t));
        Assert.Throws<ArgumentException>(() => MolToolsTools.mrna_codon_design(null!, t));
        Assert.Throws<ArgumentException>(() => MolToolsTools.mrna_codon_design("MXK", t));
        Assert.Throws<ArgumentException>(() => MolToolsTools.mrna_codon_design("M*K", t));
        Assert.Throws<ArgumentNullException>(() => MolToolsTools.mrna_codon_design("MK", null!));
        Assert.Throws<ArgumentException>(() => MolToolsTools.mrna_codon_design("MK", new CodonUsageTableInput(Preset: "Mouse")));
        Assert.Throws<ArgumentOutOfRangeException>(() => MolToolsTools.mrna_codon_design("MK", t, double.NaN));
        Assert.Throws<ArgumentOutOfRangeException>(() => MolToolsTools.mrna_codon_design("MK", t, 0.0, 0));
        Assert.Throws<ArgumentException>(() => MolToolsTools.mrna_codon_design(new string('A', 1334), t));
    }

    [Test]
    public void MrnaCodonDesign_Binding_MatchesHandComputation()
    {
        // Objective = Mfe - lambda * sum ln w; MK has no structure (Mfe 0): lambda 1 -> AUGAAG (sum 0); lambda -1 -> AUGAAA (objective -ln 3).
        var pos = MolToolsTools.mrna_codon_design("mk", HandTable(), 1.0);
        Assert.That((pos.Protein, pos.Sequence, pos.Structure, pos.Mfe, pos.BeamSize), Is.EqualTo(("MK", "AUGAAG", "......", 0.0, (int?)null)));
        Assert.That(pos.Cai, Is.EqualTo(1.0).Within(1e-12));
        Assert.That(pos.Objective, Is.EqualTo(0.0).Within(1e-12));

        var neg = MolToolsTools.mrna_codon_design("MK", HandTable(), -1.0, 5);
        Assert.That(neg.Sequence, Is.EqualTo("AUGAAA"));
        Assert.That(neg.SumLogAdaptiveness, Is.EqualTo(Math.Log(1.0 / 3.0)).Within(1e-12));
        Assert.That(neg.Objective, Is.EqualTo(-Math.Log(3.0)).Within(1e-12));
        Assert.That(neg.Cai, Is.EqualTo(Math.Sqrt(1.0 / 3.0)).Within(1e-12));
        Assert.That(neg.BeamSize, Is.EqualTo(5));
    }

    [Test]
    public void MrnaCodonDesign_Binding_PresetTableAndStop()
    {
        // Human preset, K: AAG is the more frequent synonymous codon, so a large lambda picks it; the stop codon is scored (3 codons).
        var d = MolToolsTools.mrna_codon_design("MK*", new CodonUsageTableInput(Preset: "Human"), 50.0);
        Assert.That(d.Sequence, Does.StartWith("AUGAAG"));
        Assert.That(d.Sequence, Has.Length.EqualTo(9));
        Assert.That(new[] { "UAA", "UAG", "UGA" }, Does.Contain(d.Sequence[6..]));
    }

    [Test]
    public void MrnaCodonMfe_Schema_ValidatesCorrectly()
    {
        Assert.DoesNotThrow(() => MolToolsTools.mrna_codon_mfe("GGGAAAACCC"));
        Assert.Throws<ArgumentException>(() => MolToolsTools.mrna_codon_mfe(null!));
        Assert.Throws<ArgumentException>(() => MolToolsTools.mrna_codon_mfe("GGGXAAA"));
        Assert.Throws<ArgumentException>(() => MolToolsTools.mrna_codon_mfe(new string('A', 6001)));
    }

    [Test]
    public void MrnaCodonMfe_Binding_MatchesOracleRows()
    {
        // Oracle readme rows (ViennaRNA 2.8.0 dangles = 0) and D3: every 6-mer has MFE 0.
        var a = MolToolsTools.mrna_codon_mfe("AUGAACGAUACGGAGGCGAUC");
        Assert.That((a.Mfe, a.Length), Is.EqualTo((-1.1, 21)));
        Assert.That(MolToolsTools.mrna_codon_mfe("augccaaacacccuggcaugcccc").Mfe, Is.EqualTo(-6.0));
        Assert.That(MolToolsTools.mrna_codon_mfe("ATGCCAAACACCCTGGCATGCCCC").Mfe, Is.EqualTo(-6.0), "T is read as U");
        Assert.That(MolToolsTools.mrna_codon_mfe("GCGAAC").Mfe, Is.EqualTo(0.0));
        Assert.That(MolToolsTools.mrna_codon_mfe("").Mfe, Is.EqualTo(0.0));
    }

    [Test]
    public void MrnaCodonScore_Schema_ValidatesCorrectly()
    {
        var t = HandTable();
        Assert.DoesNotThrow(() => MolToolsTools.mrna_codon_score("AUGAAA", t));
        Assert.Throws<ArgumentException>(() => MolToolsTools.mrna_codon_score("", t));
        Assert.Throws<ArgumentException>(() => MolToolsTools.mrna_codon_score("AUGAA", t));
        Assert.Throws<ArgumentOutOfRangeException>(() => MolToolsTools.mrna_codon_score("AUGAAA", t, double.PositiveInfinity));
        Assert.Throws<ArgumentNullException>(() => MolToolsTools.mrna_codon_score("AUGAAA", null!));
    }

    [Test]
    public void MrnaCodonScore_Binding_MatchesHandComputation()
    {
        // AUG (w 1) AAA (w 1/3): sum ln w = -ln 3, CAI = exp(-ln 3 / 2) over BOTH codons (Met included), MFE 0, objective = -lambda * sum.
        var r = MolToolsTools.mrna_codon_score("ATGAAA", HandTable(), 2.0);
        Assert.That(r.Codons, Is.EqualTo(2));
        Assert.That(r.Mfe, Is.EqualTo(0.0));
        Assert.That(r.SumLogAdaptiveness, Is.EqualTo(-Math.Log(3.0)).Within(1e-12));
        Assert.That(r.Cai, Is.EqualTo(Math.Sqrt(1.0 / 3.0)).Within(1e-12));
        Assert.That(r.Objective, Is.EqualTo(2.0 * Math.Log(3.0)).Within(1e-12));
        Assert.That(r.Lambda, Is.EqualTo(2.0));
    }

    [Test]
    public void MrnaCodonCountCodings_Schema_ValidatesCorrectly()
    {
        Assert.DoesNotThrow(() => MolToolsTools.mrna_codon_count_codings("MK"));
        Assert.Throws<ArgumentException>(() => MolToolsTools.mrna_codon_count_codings(null!));
        Assert.Throws<ArgumentException>(() => MolToolsTools.mrna_codon_count_codings("MXK"));
    }

    [Test]
    public void MrnaCodonCountCodings_Binding_MatchesDegeneracySum()
    {
        // MNDTEAI = 1 x 2 x 2 x 4 x 2 x 4 x 3 = 384 (hand count, TestSpec D1); M K * = 1 x 2 x 3 = 6; empty = 1 coding (log10 = 0).
        var a = MolToolsTools.mrna_codon_count_codings("mndteai");
        Assert.That((a.Log10Codings, a.Residues), Is.EqualTo((Math.Log10(384.0), 7)).Within(1e-9));
        Assert.That(MolToolsTools.mrna_codon_count_codings("MK*").Log10Codings, Is.EqualTo(Math.Log10(6.0)).Within(1e-12));
        Assert.That(MolToolsTools.mrna_codon_count_codings("").Log10Codings, Is.EqualTo(0.0));
    }
}
