using System.Text;
using System.Text.Json;
using NUnit.Framework;
using Seqeron.Genomics.Alignment;

namespace Seqeron.Genomics.Tests.Unit.Alignment;

/// <summary>
/// ALIGN-MULTI-001 (audit A2-19c-dash, B09 WP91, F382): <c>mafft</c> with ONE input sequence. The run of part 4 of <c>handoff/A2-19c-dash</c> with <c>--dash --excludehomologs --merge</c> on a single query left one sequence in a <c>--seedtable</c> run, which the port had treated like a plain run; the installed
/// mafft 7.505-1 (<c>scripts/alignment/gen_mafft_single_oracle.py</c>, 160 command lines: plain, <c>--seedtable</c>, every strategy, <c>--reorder</c>, <c>--anysymbol</c>, <c>--auto</c>, <c>--parttree</c>, three sequences) shows what each program of the chain does: <c>disttbfast</c> / <c>tbfast</c> /
/// <c>splittbfast</c> echo their options and write the sequence back with "Warning: Only 1 sequence found.", <c>dndpre</c> and <c>splittbfast</c> refuse it, <c>--reorder</c> finds no file <c>order</c> (status 1, no output). <c>--treeout</c> / <c>--distout</c> end with a <c>cp</c> message that names the random
/// temporary directory (8 lines; two runs differ): equal but for the ten random characters (B09 WP117; refused before).
/// </summary>
[TestFixture]
[Parallelizable(ParallelScope.Children)]
[Category("Alignment")]
[Category("ALIGN-MULTI-001")]
public class SequenceAligner_MafftSingleSequence_Tests
{
    private sealed record Case(string Id, string[] Args, string Input, Dictionary<string, string> Files, int Rc, string Stdout, string Stderr, bool Nondet);

    private static readonly Lazy<List<Case>> Data = new(() =>
    {
        using var stream = TestDataResource.Open("Seqeron.Genomics.Tests.TestData.Alignment.mafft_single_sequence_oracle.jsonl") ?? throw new InvalidOperationException("oracle resource missing");
        using var reader = new StreamReader(stream, Encoding.UTF8);
        var list = new List<Case>();
        string? line;
        while ((line = reader.ReadLine()) is not null)
        {
            if (line.Length == 0)
                continue;
            using var doc = JsonDocument.Parse(line);
            var r = doc.RootElement;
            list.Add(new Case(r.GetProperty("id").GetString()!, r.GetProperty("args").EnumerateArray().Select(a => a.GetString()!).ToArray(), r.GetProperty("input").GetString()!,
                r.GetProperty("files").EnumerateObject().ToDictionary(p => p.Name, p => p.Value.GetString()!), r.GetProperty("rc").GetInt32(), r.GetProperty("stdout").GetString()!, r.GetProperty("stderr").GetString()!, r.GetProperty("nondet").GetBoolean()));
        }
        return list;
    });

    public static IEnumerable<TestCaseData> Cases() => Data.Value.Select(c => new TestCaseData(c.Id).SetArgDisplayNames(c.Id + " " + string.Join(' ', c.Args)));

    [Test]
    public void Oracle_Shape()
    {
        Assert.That(Data.Value, Has.Count.EqualTo(160));
        Assert.That(Data.Value.Count(c => c.Nondet), Is.EqualTo(8), "the lines with --treeout / --distout");
        Assert.That(Data.Value.Count(c => c.Rc == 1), Is.GreaterThan(30), "the programs that refuse a single sequence, --reorder");
        Assert.That(Data.Value.Count(c => c.Args.Contains("--seedtable")), Is.GreaterThan(40));
    }

    [TestCaseSource(nameof(Cases))]
    public void OneSequence_EqualsTheInstalledMafft(string id)
    {
        var c = Data.Value.Single(x => x.Id == id);
        var files = new Dictionary<string, string>(c.Files) { ["in.fa"] = c.Input };
        var r = MafftProgram.Run([.. c.Args, "in.fa"], MafftInstallation.Debian, files);
        // --treeout / --distout: the message of cp names the temporary directory, ten random characters that the port writes as XXXXXXXXXX
        string expected = c.Stderr;
        if (c.Nondet)
        {
            Assert.That(c.Stderr, Does.Contain("cannot stat '/tmp/mafft."), "the installed program names a random temporary directory");
            expected = System.Text.RegularExpressions.Regex.Replace(c.Stderr, @"/tmp/mafft\.\w{10}/", "/tmp/mafft.XXXXXXXXXX/");
        }
        Assert.Multiple(() =>
        {
            Assert.That(r.ExitCode, Is.EqualTo(c.Rc));
            Assert.That(r.Stdout, Is.EqualTo(c.Stdout));
            Assert.That(r.Stderr, Is.EqualTo(expected));
        });
    }
}
