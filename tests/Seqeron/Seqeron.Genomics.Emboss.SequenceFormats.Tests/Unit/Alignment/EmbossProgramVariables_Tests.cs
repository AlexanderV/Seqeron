// SPDX-License-Identifier: GPL-2.0-or-later
// Tests of the port of EMBOSS 6.6.0 (the GNU General Public License, version 2 or later).
// Part of Seqeron.Genomics.Emboss.SequenceFormats, licensed under the GNU General Public License, version 2 or (at your option) any later version (see LICENSE in the project directory).
// This file is NOT covered by the MIT licence of the other Seqeron assemblies.
using Seqeron.Genomics.Emboss.SequenceFormats;

namespace Seqeron.Genomics.Tests.Unit.Alignment;

/// <summary>
/// B09 WP112n (F460, F461; R15-12p, R15-12q): the minimal reading <c>-squick</c> of the Swiss-Prot reader and the variable references <c>$(name)</c> in the values of the command line. The texts are those of the installed EMBOSS 6.6.0 programs
/// (the sets <c>acdsquick_*</c> and <c>acdvar_*</c> of EmbossPrograms_Oracle_Tests compare 400 runs of each group byte for byte).
/// </summary>
[TestFixture]
public class EmbossProgramVariables_Tests
{
    private const string Swiss =
        "ID   TEST_X    Reviewed;    8 AA.\nAC   P12345; Q99999;\nDE   RecName: Full=Test protein alpha; Short=TPA;\nDE            EC=1.1.1.1;\nDE   AltName: Full=Other name;\n"
        + "GN   Name=abc;\nOS   Homo sapiens (Human).\nOC   Eukaryota; Metazoa.\nCC   -!- FUNCTION: Something.\nKW   Kinase.\nSQ   SEQUENCE   8 AA;  1000 MW;  ABCD CRC64;\n     ACDEFGHI\n//\n";

    private static readonly IReadOnlyDictionary<string, string> Input = new Dictionary<string, string> { ["in.sw"] = Swiss };

    private static EmbossRunResult Revseq(params string[] args) => EmbossProgramRunner.Run("revseq", ["-sequence", "in.sw", .. args, "-outseq", "stdout"], Input);

    [Test]
    public void Squick_ReadsTheSimpleDescriptionOfTheSwissProtEntry()
    {
        var full = EmbossProgramRunner.Run("degapseq", ["-sequence", "in.sw", "-outseq", "stdout"], Input);
        var quick = EmbossProgramRunner.Run("degapseq", ["-sequence", "in.sw", "-squick", "-outseq", "stdout"], Input);
        Assert.That(full.Stdout, Is.EqualTo(">TEST_X P12345 Test protein alpha (TPA) (1.1.1.1) (Other name)\nACDEFGHI\n"));
        Assert.That(quick.Stdout, Is.EqualTo(">TEST_X P12345 Test protein alpha\nACDEFGHI\n"));
    }

    [Test]
    public void Squick_PolydotFeatureTable_TypeIsThatOfEachSequence()
    {
        // the minimal reader leaves the type of the Swiss-Prot sequence open, so the feature table made by ajFeattableNewSeq takes it from the residues (here nucleotides, a protein table is made when the type is open and the residues are protein); installed polydot: the table is written, status 0
        const string entries = "ID   AAA    Reviewed;    20 AA.\nSQ   SEQUENCE   20 AA;  1000 MW;  ABCD CRC64;\n     GGGATCTGGT GCATTTGTAT\n//\n"
            + "ID   BBB    Reviewed;    19 AA.\nSQ   SEQUENCE   19 AA;  1000 MW;  ABCD CRC64;\n     TTTGGATCTG GTGCATTCC\n//\n";
        var r = EmbossAnyProgramRunner.Run("polydot", ["-sequences", "in.dat", "-wordsize", "8", "-gap", "40", "-dumpfeat", "-outfeat", "swiss::f.out", "-graph", "none", "-squick"],
            new Dictionary<string, string> { ["in.dat"] = entries }, new EmbossRunEnvironment());
        Assert.That(r.ExitCode, Is.EqualTo(0));
        Assert.That(r.Files["f.out"], Is.EqualTo("FT   REGION        2     15       BBB.\nFT   REGION        4     17       AAA.\n"));
    }

    [TestCase("-squick")]
    [TestCase("-sq")]
    [TestCase("-squick1")]
    public void Squick_Spellings_AreTheSameFlag(string spelling)
    {
        var r = EmbossProgramRunner.Run("degapseq", ["-sequence", "in.sw", spelling, "-outseq", "stdout"], Input);
        Assert.That(r.Stdout, Is.EqualTo(">TEST_X P12345 Test protein alpha\nACDEFGHI\n"));
    }

    [Test]
    public void Variable_NoSuchItem_DiesOnTheLineOfTheItem()
    {
        var r = Revseq("-sbegin", "$(nosuch)");
        Assert.That(r.ExitCode, Is.EqualTo(1));
        Assert.That(r.Stderr, Is.EqualTo("Error: File /usr/share/EMBOSS/acd/revseq.acd line 14: Failed to resolve variable 'nosuch'\n\n"));
        Assert.That(r.Stdout, Is.Empty);
    }

    [TestCase("$(sbegin)", "sbegin")]
    [TestCase("$(osformat)", "osformat")]
    public void Variable_ItemNotYetDefined_Dies(string value, string name)
    {
        var r = Revseq("-sbegin", value);
        Assert.That(r.ExitCode, Is.EqualTo(1));
        Assert.That(r.Stderr, Is.EqualTo($"Error: File /usr/share/EMBOSS/acd/revseq.acd line 14: Variable '{name}' not yet defined\n\n"));
    }

    [Test]
    public void Variable_AmbiguousAbbreviation_WarnsFirst()
    {
        var r = Revseq("-sbegin", "$(s)");
        Assert.That(r.ExitCode, Is.EqualTo(1));
        Assert.That(r.Stderr, Is.EqualTo(
            "Warning: ambiguous item s (stdout,sbegin,send,sreverse,sask,snucleotide,sprotein,slower,supper,scircular,squick,sformat,sdbname,sid,sequence)\n"
            + "Error: File /usr/share/EMBOSS/acd/revseq.acd line 14: Failed to resolve variable 's'\n\n"));
    }

    [Test]
    public void Variable_NotAReference_IsAnOrdinaryValue()
    {
        var r = Revseq("-sbegin", "$ (x)");
        Assert.That(r.ExitCode, Is.EqualTo(1));
        Assert.That(r.Stderr, Is.EqualTo("Error: Invalid integer value '$ (x)'\nDied: revseq terminated: Bad value for '-sbegin' with -auto defined\n"));
    }

    [Test]
    public void Variable_AttributeValueOfTheAcdFile_IsRefused()
    {
        // the substitution of the substitution of an attribute that holds a value of the ACD file (default, minimum ...) needs those values: row R15-12t2 (the values of the processed items and the functions are F465)
        Assert.Throws<NotSupportedException>(() => Revseq("-send", "$(sbegin.default)"));
    }
}
