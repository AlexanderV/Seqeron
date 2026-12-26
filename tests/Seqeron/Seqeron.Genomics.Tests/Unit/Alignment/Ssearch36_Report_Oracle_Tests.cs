using System.Text.Json;
using System.Text.RegularExpressions;
using NUnit.Framework;
using Seqeron.Genomics.Alignment;

namespace Seqeron.Genomics.Tests.Unit.Alignment;

/// <summary>
/// ALIGN-MULTI-001 (B09 WP114g, rows R15-14f and R15-14l): the PRINTED REPORT of <c>ssearch36</c> 36.3.8i (the whole standard output and standard error of <c>ssearch36 -T 1 [options] query library</c>) against the installed program
/// (scripts/alignment/generate_ssearch36_report_oracle.py: libfaketime frozen at a microsecond reading, every row run twice and equal after masking the CPU-time fields, valgrind on every ~100th row and on every refused row).
/// Sets: p1 protein, alignment formats (<c>-m 0 .. 5, 7, A, 10</c>) with the display options; p2 protein, tabular and summary formats (<c>-m 8, 8C, 8CC, 8CD, 8CB.., 9, 9c, 9C, 9B, 9d, 9D, 9i, 9I</c>, two <c>-m</c> options);
/// p3 protein, scoring and statistics options (<c>-s -f -g -z -k -Z -F -E -H -M -v -N -w -d -b -a</c>); n1 nucleotide formats and strands (<c>-3 -i -U</c>); n2 nucleotide scoring, matrix files and statistics; m1 libraries of 15 .. 60 sequences
/// with repeated domains, several alignments of one sequence and <c>gi|</c> / <c>sp|</c> / long titles; l1 / l2 (row R15-14l) protein / nucleotide libraries read with <c>-N n</c> (the reader's sequence length: piece size and chain length), <c>@C:n</c> coordinate comments in the titles of query and library and lower-case residues, plus the <c>-N</c> values with which the program never ends or dies (refused). A row the program does not answer deterministically (it crashes: the null pointer of a <c>gi|</c> title without a second <c>|</c>
/// in the list of scores) is a refused row: the port must refuse it.
/// B09 WP114n adds the sets o1 (HTML <c>-m 6</c>, lav <c>-m 11</c>, BLAST <c>-m B</c> / <c>-m BB</c> with the display options), o2 (the files of <c>-O</c> and <c>-m F</c>: the text of every file the program wrote is compared too), z6 (<c>-z 6</c>: the
/// "statistics method: 6 not yet supported" warnings and the reports of the length-and-composition fit; the runs that never end are refused), f1 (libraries in GenBank / EMBL / PIR / GCG / NBRF with the type suffix and the <c>file:start-stop</c> subsets of
/// query and library) and x1 (protein matrix files, matrix names with offsets and <c>-MS</c>, a missing matrix file, <c>-r</c> on a protein query, <c>-S</c> on upper-case data; the exit status 1 of validate_params is compared too).
/// B09 WP114o adds the sets s1 / s2 (<c>-S</c>: lower-case residues, the extended alphabets of protein and nucleotides, hyphens and stars in the query, the all-lower-case-query warning), w1 (two outputs that name one file: <c>-O f</c> with <c>-m "F6 f"</c>, several <c>-m F</c> with one name; the
/// text of every file is compared) and b1 (a library subset <c>file:start-stop</c> that starts behind the end of a sequence: negative lengths, the bytes of the next header in the chain buffer, the unsigned database length; every row ran under valgrind, the rows with an error are the proof
/// of the refusals). The runs of the new sets use the CPU-time shim (<c>times_zero.c</c>): every printed CPU time is 0.000.
/// </summary>
[TestFixture]
[Category("Alignment")]
[Category("ALIGN-MULTI-001")]
public class Ssearch36_Report_Oracle_Tests
{
    private const int MinimumMeasuredRows = 320;

    private sealed record Row(string Set, int Id, string Kind, List<string> Argv, Dictionary<string, string> Files, string Query, string Library, int Usec, bool Refused, int Rc, string StdOut, string StdErr, string Valgrind,
        string QueryArg, string LibraryArg, Dictionary<string, string> OutFiles)
    {
        public string Label => $"{Set} {Id} {string.Join(' ', Argv)} ({Kind})";
    }

    private static readonly System.Collections.Concurrent.ConcurrentDictionary<string, List<Row>> Cache = new();

    private static List<Row> Rows(string set) => Cache.GetOrAdd(set, Load);

    private static List<Row> Load(string set)
    {
        string name = $"Seqeron.Genomics.Tests.TestData.Alignment.ssearch36_report_{set}.jsonl";
        using var stream = TestDataResource.Open(name) ?? throw new InvalidOperationException(name + " not embedded");
        using var reader = new StreamReader(stream);
        var libraries = new Dictionary<string, string>();
        var rows = new List<Row>();
        string? line;
        while ((line = reader.ReadLine()) is not null)
        {
            if (line.Length == 0)
                continue;
            using var doc = JsonDocument.Parse(line);
            var e = doc.RootElement;
            if (e.TryGetProperty("libraries", out var libs))
            {
                foreach (var lib in libs.EnumerateObject())
                    libraries[lib.Name] = lib.Value.GetString()!;
                continue;
            }

            var files = new Dictionary<string, string>();
            if (e.TryGetProperty("files", out var f))
            {
                foreach (var p in f.EnumerateObject())
                    files[p.Name] = p.Value.GetString()!;
            }

            var outFiles = new Dictionary<string, string>();
            if (e.TryGetProperty("out_files", out var of))
            {
                foreach (var p in of.EnumerateObject())
                    outFiles[p.Name] = p.Value.GetString()!;
            }

            rows.Add(new Row(e.GetProperty("set").GetString()!, e.GetProperty("id").GetInt32(), e.GetProperty("kind").GetString()!, e.GetProperty("argv").EnumerateArray().Select(x => x.GetString()!).ToList(), files,
                e.GetProperty("query").GetString()!, libraries[e.GetProperty("lib_name").GetString()!], e.GetProperty("usec").GetInt32(), e.GetProperty("status").GetString() == "refused", e.GetProperty("rc").GetInt32(),
                e.GetProperty("stdout").GetString()!, e.GetProperty("stderr").GetString()!, e.GetProperty("valgrind").GetString()!,
                e.TryGetProperty("q_arg", out var qa) ? qa.GetString()! : "q.fa", e.TryGetProperty("l_arg", out var la) ? la.GetString()! : "l.fa", outFiles));
        }

        return rows;
    }

    private static readonly string[] Sets = ["p1", "p2", "p3", "n1", "n2", "m1", "l1", "l2", "o1", "o2", "z6", "f1", "x1", "s1", "s2", "w1", "b1"];

    public static IEnumerable<string> AllSets() => Sets;

    private static string Mask(string s) => Regex.Replace(s, @"(Scan time:|Display time:)\s+[0-9.]+", "$1 X");

    private static Ssearch36Result Run(Row r)
    {
        var files = new Dictionary<string, string>(r.Files) { ["q.fa"] = r.Query, ["l.fa"] = r.Library };
        var argv = new List<string> { "/usr/bin/ssearch36", "-T", "1" };
        argv.AddRange(r.Argv);
        argv.Add(r.QueryArg);
        argv.Add(r.LibraryArg);
        return Ssearch36Report.Run(new Ssearch36Request { Argv = argv, Files = files, Microseconds = r.Usec });
    }

    [TestCaseSource(nameof(AllSets))]
    public void Corpus_HasAtLeast320MeasuredRows_AndEveryRefusedRowHasAProof(string set)
    {
        var rows = Rows(set);
        var refused = rows.Where(r => r.Refused).ToList();
        Assert.That(rows.Count - refused.Count, Is.GreaterThanOrEqualTo(MinimumMeasuredRows), $"set {set}");
        Assert.That(refused.Where(r => r.Rc == 0 && !r.Valgrind.StartsWith("exit", StringComparison.Ordinal) && !r.Valgrind.StartsWith("skipped: the run does not end", StringComparison.Ordinal)).Select(r => r.Label), Is.Empty, "a refused row needs the failure of the program as proof (status, valgrind)");
        Assert.That(rows.Where(r => !r.Refused && !r.Valgrind.Equals("not run", StringComparison.Ordinal)).All(r => r.Valgrind == "clean" || r.Valgrind.StartsWith("exit 99", StringComparison.Ordinal)), Is.True);
        Assert.That(rows.Select(r => r.Argv.Contains("-m") ? r.Argv[r.Argv.IndexOf("-m") + 1] : "0").Distinct().Count(), Is.GreaterThanOrEqualTo(3), "a set exercises several output formats");
    }

    // measured rows: the port prints what the program prints, byte for byte (the CPU-time numbers are masked); refused rows: the port refuses
    private static void Compare(string set, int every)
    {
        var bad = new List<string>();
        int measured = 0, equal = 0, index = 0;
        foreach (var r in Rows(set))
        {
            if (r.Refused)
            {
                try
                {
                    Run(r);
                    bad.Add($"{r.Label}: the program fails on this row but the port printed a report");
                }
                catch (NotSupportedException)
                {
                }

                continue;
            }

            if (index++ % every != 0)
                continue;
            measured++;
            try
            {
                var got = Run(r);
                bool files = got.OutputFiles.Count == r.OutFiles.Count && r.OutFiles.All(f => got.OutputFiles.TryGetValue(f.Key, out string? text) && Mask(text) == f.Value);
                if (Mask(got.StdOut) == r.StdOut && got.StdErr == r.StdErr && got.ExitCode == r.Rc && files)
                    equal++;
                else
                    bad.Add($"{r.Label}: {FirstDifference(r.StdOut, Mask(got.StdOut))} / stderr real '{r.StdErr}' port '{got.StdErr}' / exit {r.Rc} {got.ExitCode} / files {files}");
            }
            catch (NotSupportedException ex) when (r.Valgrind.StartsWith("exit 99", StringComparison.Ordinal))
            {
                _ = ex;
                equal++;
            }
            catch (NotSupportedException ex)
            {
                bad.Add($"{r.Label}: refused without proof: {ex.Message[..Math.Min(ex.Message.Length, 200)]}");
            }
        }

        Assert.That(bad, Is.Empty, $"set {set}: measured {measured}, equal {equal}");
        Assert.That(equal, Is.EqualTo(measured));
        Assert.That(equal, Is.GreaterThan(0));
    }

    private static string FirstDifference(string expected, string actual)
    {
        string[] a = expected.Split('\n'), b = actual.Split('\n');
        for (int i = 0; i < Math.Max(a.Length, b.Length); i++)
        {
            string x = i < a.Length ? a[i] : "<end>", y = i < b.Length ? b[i] : "<end>";
            if (x != y)
                return $"line {i + 1}: real '{x[..Math.Min(x.Length, 160)]}' port '{y[..Math.Min(y.Length, 160)]}'";
        }

        return "equal";
    }

    [TestCaseSource(nameof(AllSets))]
    public void Report_EqualsSsearch36_OnEveryEighthMeasuredRow_AndEveryRefusedRow(string set) => Compare(set, 8);

    [TestCaseSource(nameof(AllSets))]
    [Explicit("All measured rows of the set (about 5 000 rows in the 13 sets); run once per change of the port")]
    public void Report_EqualsSsearch36_OnEveryRow(string set) => Compare(set, 1);
}
