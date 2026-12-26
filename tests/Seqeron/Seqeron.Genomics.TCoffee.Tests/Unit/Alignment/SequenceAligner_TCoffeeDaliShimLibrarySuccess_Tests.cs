// SPDX-License-Identifier: GPL-2.0-or-later
// Derived from T-Coffee 13.41 (https://github.com/cbcrg/tcoffee), Copyright (C) Centre National de la Recherche Scientifique (CNRS), Cedric Notredame; GPL-2.0-or-later.
// Part of Seqeron.Genomics.TCoffee, licensed under the GNU General Public License, version 2 or (at your option) any later version (see LICENSE in the project directory).
// This file is NOT covered by the MIT licence of the other Seqeron assemblies.
using Seqeron.Genomics.TCoffee;
using System.Text.Json;
using System.Text.RegularExpressions;
using NUnit.Framework;
using Seqeron.Genomics.Alignment;

namespace Seqeron.Genomics.Tests;

/// <summary>
/// ALIGN-MULTI-001 (audit A2-12b, B09 WP102, F393): the LIBRARY of the SUCCESS path of <c>dali_pair</c> of T-Coffee 13.41 against the run <c>./run.sh lib3</c> of the package <c>A2-12b-s7-dali-shim</c>
/// (TestData/Alignment/tcoffee_dali_shim_library_success_oracle.tsv.gz, scripts/alignment/convert_tcoffee_dali_shim_returned.py --lib-success): the REAL t_coffee with the REAL DaliLite 3.3 behind the shim (Query / Sbjct lines of the program's own
/// <c>index.html</c> on the standard output) on 20 sets of the first run (17 with a Query / Sbjct block + 3 controls), per set four t_coffee runs (full run with <c>-out_lib</c>, <c>-lib_only -out_lib</c>, and two controls with the command of the first run),
/// every set twice (equal in both runs; set 18 only after the merge ignores the <c>! CPU</c> footer of the library text, see <see cref="DaliPair_ShimmedDaliLite33_TheOnlyNondeterministicSetDiffersInTheCpuFooterOnly"/>).
/// Unlike the lib run of WP99 (<see cref="SequenceAligner_TCoffeeDaliShimLibrary_Tests"/>, empty structure files: the FAILURE path) every DaliLite call here exited 0 with extracts of at least 4065 bytes.
/// HONEST LIMIT: no real DaliLite release prints Query / Sbjct to the standard output; this verifies the glue of t_coffee and the port with real DaliLite results moved to the standard output by the shim.
/// </summary>
[TestFixture]
public class SequenceAligner_TCoffeeDaliShimLibrarySuccess_Tests
{
    private const string ResourceName = "Seqeron.Genomics.Tests.TestData.Alignment.tcoffee_dali_shim_library_success_oracle.tsv";

    private static readonly Lazy<List<SequenceAligner_TCoffeeSapDaliRuns_Tests.Row>> LibRows = new(() =>
    {
        using var stream = TestDataResource.Open(ResourceName) ?? throw new InvalidOperationException($"Embedded oracle '{ResourceName}' not found.");
        using var reader = new StreamReader(stream);
        var list = new List<SequenceAligner_TCoffeeSapDaliRuns_Tests.Row>();
        string? line;
        while ((line = reader.ReadLine()) is not null)
        {
            if (line.Length == 0 || line[0] == '#') continue;
            var f = line.Split('\t');                      // idx flags seqs rows extra   (rows = the final alignment of the run WITH -out_lib)
            list.Add(new("12", "s7libok", int.Parse(f[0]), f[1], f[2].Split('|'), f[3], JsonDocument.Parse(f[4]).RootElement.Clone()));
        }

        return list;
    });

    private static readonly string[] Variants = ["full", "only", "ctl", "leak"];

    private static IEnumerable<JsonElement> Calls(SequenceAligner_TCoffeeSapDaliRuns_Tests.Row r, string variant) => r.Extra.GetProperty(variant).GetProperty("calls").EnumerateArray();

    private static string[][] Blocks(SequenceAligner_TCoffeeSapDaliRuns_Tests.Row r, string variant) =>
        Calls(r, variant).Select(c => c.GetProperty("block").EnumerateArray().Select(l => l.GetString()!).ToArray()).ToArray();

    private static string Entry(TCoffeeLibraryEntry e) => $"{e.SeqA}:{e.PosA + 1}:{e.SeqB}:{e.PosB + 1}:{e.Weight}:{e.Count}";

    /// <summary>The library text without the footer line <c>! CPU &lt;ms&gt;</c> (t_coffee's CPU time of the run: not content).</summary>
    private static string WithoutCpuFooter(string text) => Regex.Replace(text, @"(?m)^! CPU \d+\s*$", "! CPU N");

    /// <summary>
    /// The LIBRARY of the success path: for every recorded set the library file t_coffee 13.41 wrote with the real DaliLite 3.3 (library entries made from the printed Query / Sbjct alignments, weight = 10 x identity, merged with the
    /// TM-align entries where the set has <c>TMalign_pair</c>) equals the library of the port FED WITH the shim output of every call, for the full run (<c>-out_lib</c> beside the alignment) AND for <c>-lib_only -out_lib</c>; the two texts are equal
    /// but for the CPU footer. The one set that stops (the control 5: four structures, six calls without a block, no library entry) wrote no file in either run: the port has no entry and aborts. The constants are what the run showed.
    /// </summary>
    [Test]
    public void DaliPair_ShimmedDaliLite33_LibraryOfTheSuccessPathEqualsThePortLibrary()
    {
        var failures = new List<string>();
        int sets = 0, libraries = 0, entries = 0, noFile = 0, setsWithBlock = 0;
        foreach (var r in LibRows.Value)
        {
            sets++;
            if (Blocks(r, "full").Any(b => b.Length > 0)) setsWithBlock++;
            var texts = new List<string?>();
            foreach (var name in new[] { "full", "only" })
            {
                var v = r.Extra.GetProperty(name);
                var options = SequenceAligner_TCoffeeSapDaliRuns_Tests.Options(r, TCoffeePairMethod.DaliPair, SequenceAligner_TCoffeeDaliShimLibrary_Tests.ShimOutputs(r, v));
                var got = TCoffeeAligner.TCoffeeProgramLibraryEntries(r.Seqs, options).Select(Entry).OrderBy(x => x, StringComparer.Ordinal).ToArray();
                texts.Add(v.GetProperty("lib").ValueKind == JsonValueKind.Null ? null : v.GetProperty("lib").GetString());
                if (texts[^1] is null)
                {
                    noFile++;
                    Assert.That(v.GetProperty("rc").GetInt32(), Is.EqualTo(1), "no file = the program stopped");
                    if (got.Length != 0) failures.Add($"{SequenceAligner_TCoffeeSapDaliRuns_Tests.Describe(r)} [{name}]: t_coffee wrote no library (status 1), the port has {got.Length} entries");
                    continue;
                }

                Assert.That(v.GetProperty("rc").GetInt32(), Is.EqualTo(0));
                var expected = SequenceAligner_TCoffeeDaliShimLibrary_Tests.ParseLibraryFile(texts[^1]!);
                libraries++;
                entries += expected.Length;
                if (!got.SequenceEqual(expected)) failures.Add($"{SequenceAligner_TCoffeeSapDaliRuns_Tests.Describe(r)} [{name}]: only ours {string.Join(',', got.Except(expected).Take(5))}; only the program's {string.Join(',', expected.Except(got).Take(5))}");
            }

            Assert.That(texts[0] is null ? null : WithoutCpuFooter(texts[0]!), Is.EqualTo(texts[1] is null ? null : WithoutCpuFooter(texts[1]!)), $"{SequenceAligner_TCoffeeSapDaliRuns_Tests.Describe(r)}: the library of the full run and of -lib_only");
        }

        Assert.That(failures, Is.Empty, $"{failures.Count} differences; first: {failures.FirstOrDefault()}");
        Assert.That((sets, setsWithBlock, libraries, entries, noFile), Is.EqualTo((20, 17, 38, 11020, 2)), "20 sets = 17 with a block + 3 controls");
    }

    /// <summary>
    /// The final alignment of every recorded set equals the port FED WITH the shim output of every call: 19 alignments byte for byte and 1 stop (exit status 1, the port's <see cref="TCoffeeAbortedException"/>, the recorded standard error of both
    /// t_coffee runs = <see cref="TCoffeeAbortedException.NoMethodStandardError"/> of the echoed command line). The two control runs (the command of the first run, switches hidden / left in the environment) give the same final alignment
    /// and the same exit status as the full run, with the same Query / Sbjct block in every call.
    /// </summary>
    [Test]
    public void DaliPair_ShimmedDaliLite33_FinalAlignmentsAndStopsEqualThePort_ControlsEqualTheFullRun()
    {
        var failures = new List<string>();
        int alignments = 0, stops = 0;
        foreach (var r in LibRows.Value)
        {
            var full = r.Extra.GetProperty("full");
            string? got = null, message = null;
            try { got = SequenceAligner_TCoffeeSapDaliRuns_Tests.Run(r, SequenceAligner_TCoffeeSapDaliRuns_Tests.Options(r, TCoffeePairMethod.DaliPair, SequenceAligner_TCoffeeDaliShimLibrary_Tests.ShimOutputs(r, full))); }
            catch (TCoffeeAbortedException ex) { message = ex.Message; }
            foreach (var name in new[] { "ctl", "leak" })
            {
                var c = r.Extra.GetProperty(name);
                Assert.That(c.GetProperty("rows").GetString(), Is.EqualTo(r.Rows), $"{SequenceAligner_TCoffeeSapDaliRuns_Tests.Describe(r)} [{name}]");
                Assert.That(c.GetProperty("rc").GetInt32(), Is.EqualTo(r.Failed ? 1 : 0));
                Assert.That(Blocks(r, name), Is.EqualTo(Blocks(r, "full")).AsCollection, $"{SequenceAligner_TCoffeeSapDaliRuns_Tests.Describe(r)} [{name}]: the same DaliLite output in every call");
            }

            if (r.Failed)
            {
                stops++;
                Assert.That(r.Rows, Is.EqualTo("FAIL:1"), SequenceAligner_TCoffeeSapDaliRuns_Tests.Describe(r));
                foreach (var name in new[] { "full", "only" })
                {
                    Assert.That(r.Extra.GetProperty(name).GetProperty("rc").GetInt32(), Is.EqualTo(1));
                    var command = name == "full"
                        ? $"t_coffee -seq <p> -template_file <p> -n_core 1 -no_warning -outfile <p> -output fasta_aln {r.Flags.Replace(',', ' ')} -out_lib <p> "
                        : $"t_coffee -seq <p> -template_file <p> -n_core 1 -no_warning -lib_only -out_lib <p> {r.Flags.Replace(',', ' ')} ";
                    Assert.That(r.Extra.GetProperty(name).GetProperty("stop").GetString(), Is.EqualTo(TCoffeeAbortedException.NoMethodStandardError(command)), $"{SequenceAligner_TCoffeeSapDaliRuns_Tests.Describe(r)} [{name}]");
                }

                if (message is null) failures.Add($"{SequenceAligner_TCoffeeSapDaliRuns_Tests.Describe(r)}: t_coffee stopped with status 1, the port aligned to {got}");
                else Assert.That(message, Does.Contain(TCoffeeAbortedException.NoMethodMessage));
                continue;
            }

            alignments++;
            if (got != r.Rows) failures.Add($"{SequenceAligner_TCoffeeSapDaliRuns_Tests.Describe(r)}: got {got ?? message} expected {r.Rows}");
        }

        Assert.That(failures, Is.Empty, $"{failures.Count} of {LibRows.Value.Count} sets differ; first: {failures.FirstOrDefault()}");
        Assert.That((alignments, stops), Is.EqualTo((19, 1)));
    }

    /// <summary>
    /// <c>-out_lib</c> does not change the alignment, and DaliLite repeats itself: every set of the library run has the same set (flags, sequences, structures, TM-align texts), the same final alignment AND the Query / Sbjct block of every call of the same set
    /// of the first run (<c>tcoffee_dali_shim_oracle.tsv.gz</c>, idx = position in the job list), in all four t_coffee runs of the set (the merge step of the package asserted the same on the raw outputs: REFERENCE line).
    /// </summary>
    [Test]
    public void DaliPair_ShimmedDaliLite33_LibraryRunsKeepTheAlignmentsOfTheFirstRun()
    {
        var first = SequenceAligner_TCoffeeDaliShim_Tests.ShimRows.Value.ToDictionary(r => r.Index);
        int blocks = 0;
        foreach (var r in LibRows.Value)
        {
            var twin = first[r.Index];
            Assert.That((r.Flags, string.Join("|", r.Seqs), r.Extra.GetProperty("pdb").ToString(), r.Rows), Is.EqualTo((twin.Flags, string.Join("|", twin.Seqs), twin.Extra.GetProperty("pdb").ToString(), twin.Rows)), SequenceAligner_TCoffeeSapDaliRuns_Tests.Describe(r));
            Assert.That(r.Extra.TryGetProperty("tm", out var tm) ? tm.ToString() : null, Is.EqualTo(twin.Extra.TryGetProperty("tm", out var tm0) ? tm0.ToString() : null), "the TM-align texts of the generator");
            var expected = twin.Extra.GetProperty("calls").EnumerateArray().Select(c => c.GetProperty("block").EnumerateArray().Select(l => l.GetString()!).ToArray()).ToArray();
            foreach (var name in Variants)
                Assert.That(Blocks(r, name), Is.EqualTo(expected).AsCollection, $"{SequenceAligner_TCoffeeSapDaliRuns_Tests.Describe(r)} [{name}]");
            blocks += expected.Count(b => b.Length > 0);
        }

        Assert.That(LibRows.Value.Select(r => r.Index), Is.EqualTo(new[] { 0, 1, 2, 5, 11, 14, 18, 28, 29, 37, 38, 40, 42, 44, 45, 46, 47, 48, 53, 58 }));
        Assert.That(blocks, Is.EqualTo(48), "all 48 calls with a Query / Sbjct block of the first run belong to these 20 sets");
    }

    /// <summary>
    /// HEALTH of the run (what the dead runs of WP99 / WP100 lacked): in each of the four kinds of run all 124 DaliLite calls of the 20 sets exited 0, 48 of them wrote a Query / Sbjct block, none was empty-handed
    /// (<c>pdb1.pdb</c> / <c>pdb2.pdb</c> of at least 4065 bytes, not the 1 byte of the dead runs), every shim log agrees with the wrapper log (the converter asserted it), and the shim found its <c>index.html</c> in every call.
    /// </summary>
    [Test]
    public void DaliPair_ShimmedDaliLite33_LibraryRunHealth_EveryCallWorkedWithFullSizeStructures()
    {
        foreach (var name in Variants)
        {
            var calls = LibRows.Value.SelectMany(r => Calls(r, name)).ToList();
            Assert.That(calls, Has.Count.EqualTo(124), name);
            Assert.That(calls.Count(c => c.GetProperty("rc").GetInt32() != 0), Is.EqualTo(0), $"{name}: every DaliLite call exited 0");
            Assert.That(calls.Count(c => c.GetProperty("block").GetArrayLength() > 0), Is.EqualTo(48), $"{name}: calls with a Query / Sbjct block");
            Assert.That(calls.Select(c => c.GetProperty("args").GetString()).Distinct(), Is.EqualTo(new[] { "-pairwise pdb1.pdb pdb2.pdb" }));
            Assert.That(calls.Select(c => c.GetProperty("index_state").GetString()).Distinct(), Is.EqualTo(new[] { "read" }), $"{name}: DaliLite wrote its index.html in every call");
            Assert.That(calls.SelectMany(c => c.GetProperty("pdb_bytes").EnumerateArray().Select(e => e.GetInt32())).Min(), Is.EqualTo(4065), $"{name}: the smallest extract t_coffee handed to DaliLite");
            Assert.That(calls.SelectMany(c => c.GetProperty("unmatched").EnumerateArray()), Is.Empty, $"{name}: every Query / Sbjct line of index.html has the printable shape");
        }

        foreach (var r in LibRows.Value)
            foreach (var name in new[] { "full", "only" })
                Assert.That(Calls(r, name).Count(), Is.EqualTo(SequenceAligner_TCoffeeSapDaliRuns_Tests.UsablePairList(r).Count), $"{SequenceAligner_TCoffeeSapDaliRuns_Tests.Describe(r)}: one call per pair of usable structures");
    }

    /// <summary>
    /// The one set that the merge of the archive listed as nondeterministic (set 18, six sequences, fifteen DaliLite calls) differs between its two runs in exactly one library line: <c>! CPU 160</c> against <c>! CPU 0</c> in the <c>-lib_only</c> run
    /// of run a: t_coffee writes its CPU time in milliseconds as the footer of the library. Every other line, the final alignment and every DaliLite call are equal, and the other 75 library texts of both runs carry <c>! CPU 0</c> (the recorded
    /// run a: 37 times, once 160). So DaliLite is deterministic here and the line is no content; the port's library has no such line (it compares entries).
    /// </summary>
    [Test]
    public void DaliPair_ShimmedDaliLite33_TheOnlyNondeterministicSetDiffersInTheCpuFooterOnly()
    {
        var cpu = LibRows.Value.SelectMany(r => new[] { "full", "only" }.Select(n => (r.Index, Name: n, Text: r.Extra.GetProperty(n).GetProperty("lib").GetString())))
            .Where(x => x.Text is not null).Select(x => (x.Index, x.Name, Footer: Regex.Match(x.Text!, @"(?m)^! CPU (\d+)\s*$").Groups[1].Value)).ToList();
        Assert.That(cpu, Has.Count.EqualTo(38));
        Assert.That(cpu.Where(x => x.Footer != "0").Select(x => (x.Index, x.Name, x.Footer)), Is.EqualTo(new[] { (18, "only", "160") }));
        var set18 = LibRows.Value.Single(r => r.Index == 18);
        var full = set18.Extra.GetProperty("full").GetProperty("lib").GetString()!;
        var only = set18.Extra.GetProperty("only").GetProperty("lib").GetString()!;
        Assert.That(only, Is.Not.EqualTo(full));
        Assert.That(WithoutCpuFooter(only), Is.EqualTo(WithoutCpuFooter(full)));
        Assert.That(Calls(set18, "full").Count(), Is.EqualTo(15));
        Assert.That(set18.Seqs, Has.Length.EqualTo(6));
    }

    /// <summary>The recorded provenance: the pre-fixed package (variable MODE unset), the archive's merge (19 of 20 equal, one nondeterministic by its CPU footer), the fixed merge over the raw runs (20 of 20), LEAK / REFERENCE lines and the digests of the first run.</summary>
    [Test]
    public void DaliPair_ShimmedDaliLite33_LibraryRunProvenanceIsRecorded()
    {
        using var stream = TestDataResource.Open(ResourceName)!;
        using var reader = new StreamReader(stream);
        var comments = new List<string>();
        string? line;
        while ((line = reader.ReadLine()) is not null && line.StartsWith("# ", StringComparison.Ordinal)) comments.Add(line);
        string text = string.Join('\n', comments);
        Assert.That(text, Does.Contain("archive MERGE: 20 sets, 19 equal in both runs (18 alignments, 1 stops), 1 nondeterministic"));
        Assert.That(text, Does.Contain("fixed merge (lib_norm) of the raw runs, MERGE: 20 sets, 20 equal in both runs (19 alignments, 1 stops), 0 nondeterministic"));
        Assert.That(text, Does.Contain("archive REFERENCE: 19 of 19 kept sets equal the run without -out_lib").And.Contain("fixed merge (lib_norm) of the raw runs, REFERENCE: 20 of 20 kept sets equal the run without -out_lib"));
        Assert.That(text, Does.Contain("fixed merge (lib_norm) of the raw runs, LEAK: 20 of 20 kept sets"));
        Assert.That(text, Does.Contain("MODE=<unset>"));
        foreach (var kind in new[] { "ctl", "full", "leak", "only" })
            Assert.That(text, Does.Contain($"HEALTH {kind} run: 124 DaliLite calls, 0 with a return code != 0, 48 with a Query / Sbjct block, smallest extract 4065 bytes"));
        Assert.That(text, Does.Contain("recorded: 20 sets (19 alignments, 1 stops)"));
        Assert.That(text, Does.Contain("t_coffee: PROGRAM: T-COFFEE Version_13.41.0.28bdc39"));
        Assert.That(text, Does.Contain("shim: 39ad83cd5f3020c10d13b37de413845a3abb165ab738e3da74775e4d25c68d23"));
        Assert.That(text, Does.Contain("DaliLite tarball: 85f6dd8d2218d2027920576f9ca304354d9e8959bf99f82db2eb1c4a75ef81e6"));
    }
}
