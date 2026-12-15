// SPDX-License-Identifier: GPL-2.0-or-later
// Tests of the port of EMBOSS 6.6.0 (the GNU General Public License, version 2 or later).
// Part of Seqeron.Genomics.Emboss.SequenceFormats, licensed under the GNU General Public License, version 2 or (at your option) any later version (see LICENSE in the project directory).
// This file is NOT covered by the MIT licence of the other Seqeron assemblies.
using System.Text;
using NUnit.Framework;
using Seqeron.Genomics.Emboss.SequenceFormats;

namespace Seqeron.Genomics.Tests.Unit.Alignment;

/// <summary>
/// The codon usage file formats of <c>makenucseq -codonfile</c> (B09 WP112d, F451). The files are hand-made tables in which only the codon CAG occurs (count 7 / 1000 per thousand), so that every
/// sequence the program makes is cagcagcag... whatever the random numbers are; each text was also run through the installed EMBOSS 6.6.0 <c>makenucseq</c>, which reads it in the format named. The oracle rows
/// of the sets <c>makenucseq.codonformats</c> (EmbossPrograms_Oracle_Tests) compare the formats on random tables byte for byte.
/// </summary>
[TestFixture]
public class EmbossCodonUsageFormats_Tests
{
    private static readonly string[] Codons = [.. from a in "ACGT" from b in "ACGT" from c in "ACGT" select $"{a}{b}{c}"];

    // the code table in the order TCAG (the order of the staden and cutg layouts)
    private const string Code = "FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG";
    private const string Tcag = "TCAG";

    private static char Aa(string codon) => Code[(Tcag.IndexOf(codon[0]) * 16) + (Tcag.IndexOf(codon[1]) * 4) + Tcag.IndexOf(codon[2])];

    private static int Count(string codon) => codon == "CAG" ? 7 : 0;

    private static string Emboss() => "#Codon AA Fraction Frequency Number\nCAG Q 1.000 1000.000 7\n";

    private static string Gcg() => "!!CODON_FREQUENCY 1.0\n\nAmAcid  Codon     Number    /1000     Fraction   ..\n\nGln CAG 7.00 1000.00 1.00\n";

    private static string Cutg() => "x [d]: 1 CDS's (7 codons)\n--\nfields\n--\n\nCAG 1000.0( 7)  UCU 0.0( 0) UAU 0.0( 0) UGU 0.0( 0)\n";

    private static string Cutgaa() => "x [d]: 1 CDS's (7 codons)\n--\nfields\n--\n\nCAG Q 1.00 1000.0 ( 7)  UCU S 0.0 0.0 ( 0) UAU Y 0.0 0.0 ( 0) UGU C 0.0 0.0 ( 0)\n";

    private static string Spsum() => "x: 1\n" + string.Join(' ', Enumerable.Range(0, 64).Select(i => i == 43 ? 7 : 0)) + "\n";

    private static string Codehop()
    {
        var sb = new StringBuilder();
        for (int i = 0; i < 64; i++)
            sb.Append(Codons[i] == "CAG" ? "1.000000" : "0.000000").Append("\t-- [").Append(i.ToString().PadLeft(2)).Append("] ").Append(Codons[i].Replace('T', 'U')).Append('\n');
        return sb.ToString();
    }

    private static string Staden()
    {
        var sb = new StringBuilder();
        foreach (char first in Tcag)
        {
            sb.Append("      ===========================================\n");
            foreach (char third in Tcag)
                sb.Append("      ").Append(string.Join(' ', Tcag.Select(second => $"{Aa($"{first}{second}{third}")} {first}{second}{third} {Count($"{first}{second}{third}")}"))).Append('\n');
        }

        return sb.Append("      ===========================================\n").ToString();
    }

    public static IEnumerable<TestCaseData> FormatsWithTheirTexts()
    {
        yield return new TestCaseData("emboss", Emboss());
        yield return new TestCaseData("cut", Emboss());
        yield return new TestCaseData("gcg", Gcg());
        yield return new TestCaseData("cherry", Gcg());
        yield return new TestCaseData("transterm", Gcg());
        yield return new TestCaseData("cutg", Cutg());
        yield return new TestCaseData("cutgaa", Cutgaa());
        yield return new TestCaseData("spsum", Spsum());
        yield return new TestCaseData("codehop", Codehop());
        yield return new TestCaseData("staden", Staden());
        yield return new TestCaseData("numstaden", Staden());
    }

    private static EmbossRunResult Make(string codonFile, string? format, IReadOnlyDictionary<string, string>? files = null, EmbossRunEnvironment? env = null)
    {
        var all = new Dictionary<string, string>(files ?? new Dictionary<string, string>());
        var args = new List<string> { "-amount", "1", "-length", "9", "-codonfile", codonFile };
        if (format is not null)
            args.AddRange(["-format", format]);
        args.AddRange(["-outseq", "stdout"]);
        return EmbossProgramRunner.Run("makenucseq", args, all, env ?? new EmbossRunEnvironment());
    }

    [TestCaseSource(nameof(FormatsWithTheirTexts))]
    public void Makenucseq_CodonFileInNamedFormat_MakesTheCodonOfTheFile(string format, string text)
    {
        var r = Make("usage.dat", format, new Dictionary<string, string> { ["usage.dat"] = text });
        Assert.That(r.ExitCode, Is.Zero, r.Stderr);
        Assert.That(r.Stdout, Is.EqualTo(">EMBOSS_001\ncagcagcag\n"));
    }

    [TestCaseSource(nameof(FormatsWithTheirTexts))]
    public void Makenucseq_CodonFileWithoutFormat_IsFoundByTryingTheFormats(string format, string text)
    {
        // the formats tried are emboss gcg cutg spsum codehop staden: cut, cherry, transterm, cutgaa and numstaden files are read by the layout they share with one of them
        _ = format;
        var r = Make("usage.dat", null, new Dictionary<string, string> { ["usage.dat"] = text });
        Assert.That(r.ExitCode, Is.Zero, r.Stderr);
        Assert.That(r.Stdout, Is.EqualTo(">EMBOSS_001\ncagcagcag\n"));
    }

    [Test]
    public void Makenucseq_CodonFileInAnotherFormat_Dies()
    {
        var r = Make("usage.dat", "gcg", new Dictionary<string, string> { ["usage.dat"] = Spsum() });
        Assert.That(r.ExitCode, Is.EqualTo(1));
        Assert.That(r.Stderr, Is.EqualTo("Error: Unable to read codon usage 'usage.dat'\nDied: makenucseq terminated: Bad value for '-codonfile' with -auto defined\n"));
    }

    [TestCase("EMBOSS")]
    [TestCase("Cut")]
    [TestCase("x")]
    public void Makenucseq_FormatNameNotInTheTable_Dies(string format)
    {
        // the names of the formats are compared as typed (lower case)
        var r = Make("usage.dat", format, new Dictionary<string, string> { ["usage.dat"] = Emboss() });
        Assert.That(r.ExitCode, Is.EqualTo(1));
        Assert.That(r.Stderr, Does.StartWith("Error: Unable to read codon usage 'usage.dat'\n"));
    }

    [Test]
    public void Makenucseq_DirectoryOfTheInstallationAsFormatPrefix_StopsTheProgramAsTheLibraryDoes()
    {
        // 'gcg::file' leaves the file name empty: the directory CODONS/ is opened and read (ajfileio.c: Is a directory)
        var r = Make("gcg::usage.dat", null, new Dictionary<string, string> { ["usage.dat"] = Gcg() });
        Assert.That(r.ExitCode, Is.EqualTo(1));
        Assert.That(r.Stderr, Is.EqualTo("\n   EMBOSS An error in ajfileio.c at line 289:\nError reading from file '/usr/share/EMBOSS/data/CODONS/' ferror:1 21: Is a directory\n\n"));
    }

    [Test]
    public void Makenucseq_PrefixThatIsNoFormat_ReadsNothing()
    {
        var r = Make("Cut::usage.dat", null, new Dictionary<string, string> { ["usage.dat"] = Emboss() });
        Assert.That(r.ExitCode, Is.EqualTo(1));
        Assert.That(r.Stderr, Does.StartWith("Error: Unable to read codon usage 'Cut::usage.dat'\n"));
    }

    [Test]
    public void Makenucseq_FileOfTheDataDirectory_IsReadInTheEmbossFormatOnly()
    {
        // the 249 tables of CODONS/ are the emboss (cusp) format; every other format fails on them; the clock is fixed so that the sequences are those of the installed program
        var env = new EmbossRunEnvironment(Microseconds: 7);
        var ok = Make("Ehum.cut", null, null, env);
        Assert.That(ok.ExitCode, Is.Zero, ok.Stderr);
        Assert.That(ok.Stdout, Does.StartWith(">EMBOSS_001\n"));
        var wrong = Make("Ehum.cut", "gcg");
        Assert.That(wrong.ExitCode, Is.EqualTo(1));
        Assert.That(wrong.Stderr, Does.StartWith("Error: Unable to read codon usage 'Ehum.cut'"));
        var index = Make("Cut.index", null);
        Assert.That(index.ExitCode, Is.EqualTo(1));
        Assert.That(Make("CODONS/Eecoli.cut", "cut").ExitCode, Is.Zero);
    }

    [Test]
    public void Makenucseq_HumanTableWithTheClockOfTheRecordedRun_EqualsTheInstalledProgram()
    {
        var args = new List<string> { "-amount", "2", "-length", "30", "-codonfile", "Ehum.cut", "-outseq", "stdout" };
        var r = EmbossProgramRunner.Run("makenucseq", args, new Dictionary<string, string>(), new EmbossRunEnvironment(Microseconds: 7));
        Assert.That(r.Stdout, Is.EqualTo(">EMBOSS_001\nctcagcgacgccctgatacgccatggtcga\n>EMBOSS_002\natcaggaaagtatcctgtcctgtggccacc\n"));
    }

    [Test]
    public void CodonUsage_FormatNames_AreTheElevenFormatsOfTheLibrary()
    {
        Assert.That(EmbossCodonUsage.FormatNames, Is.EqualTo(new[] { "emboss", "cut", "gcg", "cutg", "cutgaa", "spsum", "cherry", "transterm", "codehop", "staden", "numstaden" }));
    }
}
