using System.Text;
using System.Text.Json;
using NUnit.Framework;
using Seqeron.Genomics.Alignment;

namespace Seqeron.Genomics.Tests.Unit.Alignment;

/// <summary>
/// ALIGN-MULTI-001 (audit A2-19c-dash, B09 WP91, F382): <c>mafft --originalseqonly</c> = <c>f2cl -d</c> with <c>--clustalout</c> / <c>--phylipout</c>. <c>f2cl</c> drops the templates (<c>&gt;DASH|...</c>), removes the columns that only gaps remain in (<c>commongappick</c>), and its writers loop up
/// to the OLD width: a row that was shortened prints the characters that stand behind its new end (the original characters of the row, <c>%.60s</c> / <c>%.10s</c> from the offset; the marks of <c>setmark_clustal</c> are computed over them too). Oracle: the installed <c>f2cl</c> of
/// mafft 7.505-1 (<c>scripts/alignment/gen_f2cl_dash_oracle.py</c>, 288 outputs of 72 seeded alignments; valgrind: no invalid or uninitialised access; repeated runs byte-equal), because the five sets of the Docker package never shrink (none of them has a column that only the templates fill).
/// </summary>
[TestFixture]
[Parallelizable(ParallelScope.Children)]
[Category("Alignment")]
[Category("ALIGN-MULTI-001")]
public class SequenceAligner_MafftF2clDash_Tests
{
    private sealed record Case(string Id, string[] Flags, string Input, string Out);

    private static readonly Lazy<List<Case>> Data = new(() =>
    {
        using var stream = TestDataResource.Open("Seqeron.Genomics.Tests.TestData.Alignment.f2cl_dash_oracle.jsonl") ?? throw new InvalidOperationException("oracle resource missing: f2cl_dash_oracle.jsonl");
        using var reader = new StreamReader(stream, Encoding.UTF8);
        var list = new List<Case>();
        string? line;
        while ((line = reader.ReadLine()) is not null)
        {
            if (line.Length == 0)
                continue;
            using var doc = JsonDocument.Parse(line);
            var r = doc.RootElement;
            list.Add(new Case(r.GetProperty("id").GetString()!, r.GetProperty("flags").EnumerateArray().Select(x => x.GetString()!).ToArray(), r.GetProperty("input").GetString()!, r.GetProperty("out").GetString()!));
        }
        return list;
    });

    public static IEnumerable<TestCaseData> Cases() => Data.Value.Select(c => new TestCaseData(c.Id).SetArgDisplayNames(c.Id));

    private static string F2cl(Case c)
    {
        var names = new List<string>();
        var rows = new List<string>();
        foreach (string block in c.Input.Split('>', StringSplitOptions.RemoveEmptyEntries))
        {
            var lines = block.Split('\n', StringSplitOptions.RemoveEmptyEntries);
            names.Add(lines[0]);
            rows.Add(string.Concat(lines.Skip(1)));
        }
        bool nuc = SequenceAligner.MafftEngine.GuessNucleotide(rows.Select(r => r.Replace("-", "", StringComparison.Ordinal)).ToList(), new MafftOptions());
        int namelen = int.Parse(c.Flags[Array.IndexOf(c.Flags, "-n") + 1], System.Globalization.CultureInfo.InvariantCulture);
        bool extended = c.Flags.Contains("-E");
        bool clustal = !c.Flags.Contains("-y") && !c.Flags.Contains("-f");
        bool phylip = c.Flags.Contains("-y");
        (names, rows) = MafftProgramIo.DropTemplates(names, rows, clustal || phylip);
        if (clustal)
            return MafftProgramIo.Clustal(null, names, rows, namelen, nuc, extended);
        return phylip ? MafftProgramIo.Phylip(names, rows, namelen) : MafftProgramIo.Fasta(names, rows);
    }

    [Test]
    public void Oracle_Shape()
    {
        Assert.That(Data.Value, Has.Count.EqualTo(288));
        // the rows are shortened (a column that only the templates fill) in most of the cases: the part that is the subject of the refusal in F379
        int shortened = 0;
        foreach (var c in Data.Value)
        {
            var originals = c.Input.Split('>', StringSplitOptions.RemoveEmptyEntries).Select(b => b.Split('\n', StringSplitOptions.RemoveEmptyEntries)).Where(l => !l[0].StartsWith("DASH|", StringComparison.Ordinal) && !l[0].Contains("_numo_e_DASH|", StringComparison.Ordinal))
                .Select(l => string.Concat(l.Skip(1))).ToList();
            if (originals.Count > 0 && Enumerable.Range(0, originals[0].Length).Any(i => originals.All(r => r[i] == '-')))
                shortened++;
        }
        Assert.That(shortened, Is.GreaterThan(200));
    }

    [TestCaseSource(nameof(Cases))]
    public void OriginalSeqOnly_EqualsF2cl(string id)
    {
        var c = Data.Value.Single(x => x.Id == id);
        Assert.That(F2cl(c), Is.EqualTo(c.Out));
    }
}
