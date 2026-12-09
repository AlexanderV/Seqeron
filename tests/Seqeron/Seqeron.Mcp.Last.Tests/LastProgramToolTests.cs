// SPDX-License-Identifier: GPL-3.0-or-later
// Wrapper of the LAST 1256 port (GPL-3.0-or-later).
// Part of Seqeron.Mcp.Last, licensed under the GNU General Public License, version 3 or (at your option) any later version (see LICENSE in the project directory).
// This file is NOT covered by the MIT licence of the other Seqeron assemblies.
using System.IO.Compression;
using System.Text;
using System.Text.Json;
using System.Text.RegularExpressions;
using NUnit.Framework;
using Seqeron.Genomics.Last;
using Seqeron.Mcp.Last.Tools;

namespace Seqeron.Mcp.Last.Tests;

/// <summary>
/// The tools <c>lastdb</c> and <c>lastal</c> (B09 WP104, F395): the programs of LAST 1256 behind <see cref="LastPrograms"/>. On every call that the 204 runs of the user's Docker package made with the real programs
/// (<c>last_calls_oracle.tsv.gz</c> of the library tests, 827 lastdb and 724 lastal calls) the tools return the recorded standard output, standard error and status, and on a sample the direct call of the library gives the same result;
/// the files of the virtual working directory, the refusals and the error paths are those of the programs.
/// </summary>
[TestFixture]
public sealed class LastProgramToolTests
{
    private sealed record Call(string Set, int Index, string Program, string[] Arguments, Dictionary<string, string> Files, string StandardOutput, string StandardError, int ExitCode);

    private static string RepositoryRoot()
    {
        for (var dir = new DirectoryInfo(AppContext.BaseDirectory); dir is not null; dir = dir.Parent)
            if (File.Exists(Path.Combine(dir.FullName, "Seqeron.sln")))
                return dir.FullName;
        throw new DirectoryNotFoundException("Seqeron.sln not found above " + AppContext.BaseDirectory);
    }

    /// <summary>The escapes of the oracle files: a backslash followed by n, t or r, or by the character itself.</summary>
    private static string Unescape(string s)
    {
        var sb = new StringBuilder(s.Length);
        int i = 0;
        while (i < s.Length)
        {
            if (s[i] != '\\' || i + 1 >= s.Length)
            {
                sb.Append(s[i++]);
                continue;
            }

            char n = s[i + 1];
            sb.Append(n switch { 'n' => '\n', 't' => '\t', 'r' => '\r', _ => n });
            i += 2;
        }

        return sb.ToString();
    }

    private static readonly Lazy<IReadOnlyList<Call>> Calls = new(() =>
    {
        string path = Path.Combine(RepositoryRoot(), "tests", "Seqeron", "Seqeron.Genomics.Last.Tests", "TestData", "Alignment", "last_calls_oracle.tsv.gz");
        using var reader = new StreamReader(new GZipStream(File.OpenRead(path), CompressionMode.Decompress));
        var list = new List<Call>();
        string? line;
        while ((line = reader.ReadLine()) is not null)
        {
            if (line.Length == 0)
                continue;
            string[] f = line.Split('\t');
            list.Add(new Call(f[0], int.Parse(f[1]), f[2], JsonSerializer.Deserialize<string[]>(Unescape(f[3]))!, JsonSerializer.Deserialize<Dictionary<string, string>>(Unescape(f[4]))!, Unescape(f[5]), Unescape(f[6]), int.Parse(f[7])));
        }

        return list;
    });

    /// <summary>The database of a lastal call is made by the lastdb call that precedes it in the run: <c>lastdb NAME NAME</c> reading the file NAME of the call.</summary>
    private static Dictionary<string, string> WithDatabase(Call c)
    {
        string db = c.Arguments[^2];
        var made = LastTools.Lastdb([db, db], c.Files);
        Assert.That(made.ExitCode, Is.Zero, c.Set + " lastdb " + db);
        var files = new Dictionary<string, string>(c.Files);
        foreach (var (name, text) in made.Files)
            files[name] = text;
        return files;
    }

    [Test]
    public void Oracle_IsComplete()
    {
        Assert.Multiple(() =>
        {
            Assert.That(Calls.Value.Count(c => c.Program == "lastdb"), Is.EqualTo(827));
            Assert.That(Calls.Value.Count(c => c.Program == "lastal"), Is.EqualTo(724));
            Assert.That(Calls.Value.Count(c => c.ExitCode != 0), Is.EqualTo(8), "the recorded refusals of the real program (a gap extension cost of 0)");
        });
    }

    [Test]
    public void Lastdb_EveryOracleCall_EqualsTheRealProgram()
    {
        var bad = new List<string>();
        foreach (var c in Calls.Value.Where(c => c.Program == "lastdb"))
        {
            var r = LastTools.Lastdb(c.Arguments, c.Files);
            if (r.ExitCode != c.ExitCode || r.Stdout != c.StandardOutput || r.Stderr != c.StandardError)
                bad.Add(c.Set + "#" + c.Index);
        }

        Assert.That(bad, Is.Empty, string.Join(", ", bad.Take(20)));
    }

    [Test]
    public void Lastal_EveryOracleCall_EqualsTheRealProgram()
    {
        var bad = new List<string>();
        foreach (var c in Calls.Value.Where(c => c.Program == "lastal"))
        {
            var r = LastTools.Lastal(c.Arguments, WithDatabase(c));
            if (r.ExitCode != c.ExitCode || r.Stdout != c.StandardOutput || r.Stderr != c.StandardError)
                bad.Add(c.Set + "#" + c.Index);
        }

        Assert.That(bad, Is.Empty, bad.Count + " calls differ: " + string.Join(", ", bad.Take(20)));
    }

    [Test]
    public void Tools_EqualTheDirectCallOfTheLibrary_OnASampleOfTheOracleCalls()
    {
        var bad = new List<string>();
        int compared = 0;
        foreach (var c in Calls.Value.Where(c => c.Program == "lastal" && c.Index % 7 == 2).Take(80))
        {
            // direct: the working directory is a plain dictionary, the program path the one of the oracle
            var dir = new Dictionary<string, string>(c.Files);
            string db = c.Arguments[^2];
            var direct = new LastPrograms();
            direct.Run("/opt/last/bin/lastdb", [db, db], dir);
            var expected = direct.Run("/opt/last/bin/lastal", c.Arguments, dir);
            var viaTool = LastTools.Lastal(c.Arguments, WithDatabase(c));
            compared++;
            if (viaTool.ExitCode != expected.ExitCode || viaTool.Stdout != expected.StandardOutput || viaTool.Stderr != expected.StandardError)
                bad.Add(c.Set + "#" + c.Index);
        }

        Assert.That(compared, Is.GreaterThan(40));
        Assert.That(bad, Is.Empty);
        foreach (var c in Calls.Value.Where(c => c.Program == "lastdb").Take(60))
        {
            var dir = new Dictionary<string, string>(c.Files);
            var expected = new LastPrograms().Run("/opt/last/bin/lastdb", c.Arguments, dir);
            var viaTool = LastTools.Lastdb(c.Arguments, c.Files);
            Assert.That((viaTool.ExitCode, viaTool.Stdout, viaTool.Stderr), Is.EqualTo((expected.ExitCode, expected.StandardOutput, expected.StandardError)), c.Set + "#" + c.Index);
            foreach (var (name, text) in viaTool.Files)
                Assert.That(dir[name], Is.EqualTo(text), "the file " + name + " of the direct call");
        }
    }

    private static Call FirstAlignedCall() => Calls.Value.First(c => c.Program == "lastal" && c.ExitCode == 0 && Regex.IsMatch(c.StandardOutput, @"\n\d+\t\d+\t") && c.Files.Count == 3);

    [Test]
    public void Lastdb_ReturnsTheFourDatabaseFiles_AndLeavesTheCallersFilesAlone()
    {
        var call = Calls.Value.First(c => c.Program == "lastdb" && c.Files.Count == 1 && c.Files.Values.Single().Length > 100);
        var files = new Dictionary<string, string>(call.Files);
        var r = LastTools.Lastdb(call.Arguments, files);
        string db = call.Arguments[0];
        Assert.Multiple(() =>
        {
            Assert.That(r.ExitCode, Is.Zero);
            Assert.That(r.Files.Keys, Is.EquivalentTo(new[] { db + ".prj", db + ".tis", db + ".ssp", db + ".des" }));
            Assert.That(r.Files[db + ".prj"], Does.StartWith("version=1256\nalphabet=ACGT\nnumofsequences="));
            Assert.That(r.Files[db + ".des"], Does.StartWith("0\n"), "the names of the sequences of the file");
            Assert.That(files, Is.EqualTo(call.Files), "the dictionary of the caller is not changed: the files of the run are returned");
            Assert.That(LastTools.Lastal(["-m", "10", "-e", "5", db, db], new Dictionary<string, string>(r.Files) { [db] = call.Files.Values.Single() }).ExitCode, Is.Zero, "the returned files are the database lastal reads");
        });
    }

    [Test]
    public void LastdbThenLastal_FindsTheAlignmentsOfTheQuery_AndWritesNoFile()
    {
        var call = FirstAlignedCall();
        var r = LastTools.Lastal(call.Arguments, WithDatabase(call));
        Assert.Multiple(() =>
        {
            Assert.That(r.ExitCode, Is.Zero);
            Assert.That(r.Stdout, Is.EqualTo(call.StandardOutput));
            Assert.That(r.Stdout, Does.StartWith("# LAST version 1256\n"));
            Assert.That(r.Stdout, Does.Contain("\n# score\tname1\tstart1\talnSize1\tstrand1\tseqSize1\tname2\tstart2\talnSize2\tstrand2\tseqSize2\tblocks\n"), "-f 0 is the TAB format");
            Assert.That(r.Stderr, Is.Empty);
            Assert.That(r.Files, Is.Empty, "lastal writes nothing");
            // the MAF format of the same call
            string[] maf = [.. call.Arguments];
            maf[Array.IndexOf(maf, "-f") + 1] = "MAF";
            var rm = LastTools.Lastal(maf, WithDatabase(call));
            Assert.That(rm.ExitCode, Is.Zero);
            Assert.That(rm.Stdout, Does.Contain("\na score=").And.Contain("\ns "));
        });
    }

    [Test]
    public void Lastal_ReadsTheQueryFromStdin_WhenNoQueryFileIsGiven()
    {
        var call = FirstAlignedCall();
        var files = WithDatabase(call);
        string query = call.Files.Keys.First(k => k.StartsWith("_q", StringComparison.Ordinal));
        string[] withoutQuery = call.Arguments.Take(call.Arguments.Length - 1).ToArray();
        var viaStdin = LastTools.Lastal(withoutQuery, files, stdin: call.Files[query]);
        Assert.Multiple(() =>
        {
            Assert.That(viaStdin.ExitCode, Is.Zero);
            Assert.That(viaStdin.Stdout, Does.StartWith("# LAST version 1256\n"));
            // the same query as a named file gives the same alignments (the header lines name the query file)
            var viaFile = LastTools.Lastal(call.Arguments, files);
            var rows = viaFile.Stdout.Split('\n').Where(l => l.Length > 0 && l[0] != '#').ToList();
            Assert.That(rows, Is.Not.Empty);
            Assert.That(viaStdin.Stdout.Split('\n').Where(l => l.Length > 0 && l[0] != '#'), Is.EqualTo(rows));
        });
    }

    [Test]
    public void Version_AndHelp_AreTheProgramsOwnText()
    {
        Assert.Multiple(() =>
        {
            Assert.That(LastTools.Lastal(["-V"]).Stdout, Is.EqualTo("lastal 1256\n"));
            Assert.That(LastTools.Lastal(["--version"]).Stdout, Is.EqualTo("lastal 1256\n"));
            Assert.That(LastTools.Lastdb(["-V"]).Stdout, Is.EqualTo("lastdb 1256\n"));
            Assert.That(LastTools.Lastdb(["-h"]).Stdout, Does.StartWith("Usage: /opt/last/bin/lastdb [options] output-name fasta-sequence-file(s)\n"));
            Assert.That(LastTools.Lastal(["-h"]).Stdout, Does.StartWith("Usage:"));
        });
    }

    [Test]
    public void Refusals_AreReturnedAsTheMessageAndStatusOfTheProgram()
    {
        var call = FirstAlignedCall();
        var files = WithDatabase(call);
        string db = call.Arguments[^2];
        string query = call.Arguments[^1];
        var unported = LastTools.Lastdb(["-p", "db", "x.fa"], new Dictionary<string, string> { ["x.fa"] = ">a\nACGT\n" });
        var missingInput = LastTools.Lastdb(["db", "nothing.fa"]);
        var noArguments = LastTools.Lastdb([]);
        var unknownOption = LastTools.Lastdb(["-Z", "db", "x.fa"], new Dictionary<string, string> { ["x.fa"] = ">a\nACGT\n" });
        var noDatabase = LastTools.Lastal(["missing", query], files);
        var badValue = LastTools.Lastal(["-e", "x", db, query], files);
        var zeroGap = LastTools.Lastal(["-b", "0", db, query], files);
        var unportedAl = LastTools.Lastal(["-T", "1", db, query], files);
        var unportedJ = LastTools.Lastal(["-j", "0", db, query], files);
        var blast = LastTools.Lastal(["-f", "BlastTab", db, query], files);
        var protein = LastTools.Lastal(["-F", "15", db, query], files);
        var noThreshold = LastTools.Lastal([db, query], files);
        Assert.Multiple(() =>
        {
            Assert.That(unported.ExitCode, Is.EqualTo(1));
            Assert.That(unported.Stderr, Is.EqualTo("/opt/last/bin/lastdb: option -p is not ported (protein and other alphabets, seeds, volumes, masking, strands)\n"));
            Assert.That(unported.Files, Is.Empty, "a refused run writes no database");
            Assert.That(missingInput.ExitCode, Is.EqualTo(1));
            Assert.That(missingInput.Stderr, Is.EqualTo("/opt/last/bin/lastdb: can't open file: nothing.fa\n"));
            Assert.That(noArguments.ExitCode, Is.EqualTo(1));
            Assert.That(noArguments.Stderr, Does.StartWith("/opt/last/bin/lastdb: please give me an output name and sequence file(s)"));
            Assert.That(unknownOption.ExitCode, Is.EqualTo(1));
            Assert.That(unknownOption.Stderr, Is.EqualTo("/opt/last/bin/lastdb: invalid option -- 'Z'\n/opt/last/bin/lastdb: bad option\n"));
            Assert.That(noDatabase.ExitCode, Is.EqualTo(1));
            Assert.That(noDatabase.Stderr, Is.EqualTo("/opt/last/bin/lastal: can't open file: missing.prj\n"));
            Assert.That(badValue.ExitCode, Is.EqualTo(1));
            Assert.That(badValue.Stderr, Is.EqualTo("/opt/last/bin/lastal: can't interpret: x\n"));
            Assert.That(zeroGap.Stderr, Is.EqualTo("/opt/last/bin/lastal: gap extension cost must be > 0\n"), "the refusal that the real program gave in the oracle");
            Assert.That(new[] { unportedAl, unportedJ, blast, protein }.Select(x => x.ExitCode), Is.All.EqualTo(1));
            Assert.That(unportedAl.Stderr, Is.EqualTo("/opt/last/bin/lastal: option -T 1 (overlap alignments) is not ported\n"));
            Assert.That(unportedJ.Stderr, Is.EqualTo("/opt/last/bin/lastal: option -j 0 (match counts) is not ported\n"));
            Assert.That(blast.Stderr, Is.EqualTo("/opt/last/bin/lastal: output formats BlastTab and BlastTab+ are not ported\n"));
            Assert.That(protein.Stderr, Does.Contain("option -F is not ported"));
            Assert.That(noThreshold.ExitCode, Is.EqualTo(1));
            Assert.That(noThreshold.Stderr, Is.EqualTo("/opt/last/bin/lastal: can't calculate E-values.\nTo proceed without E-values, set a score threshold with option -e.\n"), "the E-values of gapped alignments are not ported: -e is required");
        });
    }

    [Test]
    public void FunnyLookingDna_IsWarnedAboutOnStandardError()
    {
        var r = LastTools.Lastdb(["db", "p.fa"], new Dictionary<string, string> { ["p.fa"] = ">protein\n" + new string('M', 120) + "\n" });
        Assert.Multiple(() =>
        {
            Assert.That(r.ExitCode, Is.Zero, "a warning, not a refusal");
            Assert.That(r.Stderr, Is.EqualTo("/opt/last/bin/lastdb: that's some funny-lookin DNA\n"));
            Assert.That(r.Files, Has.Count.EqualTo(4));
        });
    }

    [Test]
    public void Arguments_AreValidated_AndCancellationIsHonoured()
    {
        using var cancelled = new CancellationTokenSource();
        cancelled.Cancel();
        Assert.Multiple(() =>
        {
            Assert.Throws<ArgumentNullException>(() => LastTools.Lastdb(null!));
            Assert.Throws<ArgumentNullException>(() => LastTools.Lastal(null!));
            Assert.Throws<ArgumentException>(() => LastTools.Lastdb(["db", null!]));
            Assert.Throws<ArgumentException>(() => LastTools.Lastal([null!]));
            Assert.Throws<OperationCanceledException>(() => LastTools.Lastdb(["db", "x.fa"], new Dictionary<string, string> { ["x.fa"] = ">a\nACGT\n" }, cancelled.Token));
            Assert.Throws<OperationCanceledException>(() => LastTools.Lastal(["db", "x.fa"], null, null, cancelled.Token));
        });
    }
}
