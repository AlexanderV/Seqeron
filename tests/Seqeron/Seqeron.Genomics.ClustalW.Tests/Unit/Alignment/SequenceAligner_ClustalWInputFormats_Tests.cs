// SPDX-License-Identifier: LGPL-3.0-or-later
// Derived from ClustalW 2.1 (http://www.clustal.org/), Copyright (C) Des Higgins, Julie Thompson, Toby Gibson; LGPL-3.0-or-later.
// Part of Seqeron.Genomics.ClustalW, licensed under the GNU Lesser General Public License, version 3 or (at your option) any later version (see LICENSE in the project directory).
// This file is NOT covered by the MIT licence of the other Seqeron assemblies.
using Seqeron.Genomics.ClustalW;

namespace Seqeron.Genomics.Tests.Unit.Alignment;

/// <summary>
/// ALIGN-MULTI-001 (audit A2-14g, B09 WP105 / F396): the input-format readers of ClustalW 2.1 (<c>FileReader::checkInfile</c> and the file parsers: Pearson / FASTA, NBRF / PIR, GCG MSF, RSF, EMBL / Swiss-Prot,
/// CLUSTAL, GDE) and the refusal of the formats it cannot read (PHYLIP, NEXUS), compared with the installed <c>clustalw</c> byte for byte (the announced format, the sequence list, the converted file, the trees, the
/// error text and the exit status). Oracle: TestData/Alignment/clustalw_input_formats_oracle.jsonl.gz, 300 files per reader with random layout variations and damaged files, each run twice by the program with
/// identical results (scripts/alignment/generate_clustalw_input_formats_oracle.py).
/// </summary>
[TestFixture]
[Category("Alignment")]
[Category("ALIGN-MULTI-001")]
public class SequenceAligner_ClustalWInputFormats_Tests
{
    private static readonly Lazy<List<ClustalWProgramOracleRow>> Oracle = new(() => ClustalWProgramOracle.Load("clustalw_input_formats_oracle.jsonl"));

    [TestCase("pearson")]
    [TestCase("pir")]
    [TestCase("msf")]
    [TestCase("rsf")]
    [TestCase("embl")]
    [TestCase("clustal")]
    [TestCase("gde")]
    [TestCase("phylip")]
    [TestCase("nexus")]
    public void Reader_ReproducesTheProgram_ByteForByte(string group)
    {
        var rows = Oracle.Value.Where(r => r.Group == group).ToList();
        Assert.That(rows, Has.Count.GreaterThanOrEqualTo(300), "at least 300 files per reader");
        var failures = rows.Select(ClustalWProgramOracle.Compare).Where(m => m != null).ToList();
        Assert.That(failures, Is.Empty, $"{failures.Count} of {rows.Count} files differ; first:\n{string.Join("\n\n", failures.Take(3))}");
    }

    [Test]
    public void ProfileFiles_InTheOtherFormats_ReproduceTheProgram_WithTheirFeatureTablesAndMasks()
    {
        // -PROFILE1 / -PROFILE2 files in RSF (feature lines), EMBL / Swiss-Prot (FT / GM lines), MSF, PIR and FASTA: the structure masks they carry change the gap penalties and are written
        var all = ClustalWProgramOracle.Load("clustalw_profile_formats_oracle.jsonl");
        var rows = all.Where(r => r.Group == "profile").ToList();
        Assert.That(rows, Has.Count.GreaterThanOrEqualTo(300));
        var failures = rows.Select(ClustalWProgramOracle.Compare).Where(m => m != null).ToList();
        Assert.That(failures, Is.Empty, $"{failures.Count} of {rows.Count} profile pairs differ; first:\n{string.Join("\n\n", failures.Take(3))}");
        Assert.That(rows.Count(r => r.ExitCode == 0), Is.GreaterThan(200), "most pairs are aligned");
    }

    [Test]
    public void Align_OfPirPearsonRsfEmblFiles_WritesTheTitlesOfThePirEntries()
    {
        var rows = ClustalWProgramOracle.Load("clustalw_profile_formats_oracle.jsonl").Where(r => r.Group == "align").ToList();
        Assert.That(rows, Has.Count.GreaterThanOrEqualTo(100));
        var failures = rows.Select(ClustalWProgramOracle.Compare).Where(m => m != null).ToList();
        Assert.That(failures, Is.Empty, $"{failures.Count} of {rows.Count} files differ; first:\n{string.Join("\n\n", failures.Take(3))}");
        Assert.That(rows.Count(r => r.Out.Values.Any(v => v.Contains(">P1;", StringComparison.Ordinal) || v.Contains(">DL;", StringComparison.Ordinal))), Is.GreaterThan(20), "PIR output with titles");
    }

    [Test]
    public void Oracle_ReadsEveryFormat_AndRefusesTheOthers()
    {
        var rows = Oracle.Value;
        Assert.Multiple(() =>
        {
            foreach (string format in new[] { "Pearson", "PIR", "MSF", "RSF", "EMBL", "CLUSTAL", "GDE" })
                Assert.That(rows.Count(r => r.Stdout.Contains($"Sequence format is {format}\n", StringComparison.Ordinal)), Is.GreaterThan(150), $"files announced as {format}");
            // PHYLIP and NEXUS have no reader in the program
            foreach (string group in new[] { "phylip", "nexus" })
                Assert.That(rows.Where(r => r.Group == group).All(r => r.ExitCode == 255 && r.Stderr.Contains("No sequences in file. No alignment!", StringComparison.Ordinal)), Is.True, group);
            Assert.That(rows.Count(r => r.Stderr.Contains("Empty sequences found", StringComparison.Ordinal)), Is.GreaterThan(5));
            Assert.That(rows.Count(r => r.Stderr.Contains("Multiple sequences found with same name", StringComparison.Ordinal)), Is.GreaterThan(5));
        });
    }

    [Test]
    public void Reader_Pir_KeepsTheTitleLine_ForThePirOutput()
    {
        var r = ClustalWInputReader.Read(">P1;one\nthe title\nACGT*\n>P1;two\n\nACGA*\n");
        Assert.Multiple(() =>
        {
            Assert.That(r.Format, Is.EqualTo("PIR"));
            Assert.That(r.Sequences.Select(s => s.Title), Is.EqualTo(new[] { "the title", "" }));
            Assert.That(r.Sequences.Select(s => s.Name), Is.EqualTo(new[] { "one", "two" }));
        });
    }

    [Test]
    public void Reader_RefusesAnUnreadableFormat_WithTheProgramsMessage()
    {
        var ex = Assert.Throws<ClustalWInputException>(() => ClustalWInputReader.Read("#NEXUS\nbegin data;\nend;\n"));
        Assert.Multiple(() =>
        {
            Assert.That(ex!.Problem, Is.EqualTo(ClustalWInputProblem.NoSequencesInFile));
            Assert.That(ex.StderrText, Does.Contain("No sequences in file. No alignment!"));
        });
    }
}
