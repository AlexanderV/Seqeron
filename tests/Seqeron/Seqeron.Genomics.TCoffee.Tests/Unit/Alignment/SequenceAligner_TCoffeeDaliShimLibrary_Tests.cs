// SPDX-License-Identifier: GPL-2.0-or-later
// Derived from T-Coffee 13.41 (https://github.com/cbcrg/tcoffee), Copyright (C) Centre National de la Recherche Scientifique (CNRS), Cedric Notredame; GPL-2.0-or-later.
// Part of Seqeron.Genomics.TCoffee, licensed under the GNU General Public License, version 2 or (at your option) any later version (see LICENSE in the project directory).
// This file is NOT covered by the MIT licence of the other Seqeron assemblies.
using Seqeron.Genomics.TCoffee;
using System.Text.Json;
using NUnit.Framework;
using Seqeron.Genomics.Alignment;

namespace Seqeron.Genomics.Tests;

/// <summary>
/// ALIGN-MULTI-001 (audit A2-12b, B09 WP100, F391): the LIBRARY run of the package <c>A2-12b-s7-dali-shim</c> (<c>./run.sh lib</c>, TestData/Alignment/tcoffee_dali_shim_library_oracle.tsv.gz,
/// scripts/alignment/convert_tcoffee_dali_shim_returned.py --lib): the real t_coffee 13.41 with <c>-out_lib</c> (the full run) and <c>-lib_only -out_lib</c> on 20 sets of the first run, each set twice (equal in both).
/// <para>
/// WHAT THE RUN IS (proven by its own data, WP100): NOT the success path of <c>dali_pair</c>. In this run t_coffee gave EMPTY structure files (<c>pdb1.pdb</c>, <c>pdb2.pdb</c> of 1 byte) to its structure aligners: all 248 DaliLite calls
/// exited 255 (<c>pdb1.pdb is list not a PDB file</c>), TMalign of the <c>TMalign_pair</c> sets failed with a Fortran "End of file". The first run (<c>tcoffee_dali_shim_oracle.tsv.gz</c>, 272 of 272 calls exit 0 with files of at least
/// 3793 bytes, Query / Sbjct blocks in 48 calls) stands untouched. What the lib run is: an oracle of t_coffee (and of the port) with failing structure aligners, with the library text of the program for it.
/// </para>
/// </summary>
[TestFixture]
public class SequenceAligner_TCoffeeDaliShimLibrary_Tests
{
    private static readonly Lazy<List<SequenceAligner_TCoffeeSapDaliRuns_Tests.Row>> LibRows = new(() =>
    {
        const string name = "Seqeron.Genomics.Tests.TestData.Alignment.tcoffee_dali_shim_library_oracle.tsv";
        using var stream = TestDataResource.Open(name) ?? throw new InvalidOperationException($"Embedded oracle '{name}' not found.");
        using var reader = new StreamReader(stream);
        var list = new List<SequenceAligner_TCoffeeSapDaliRuns_Tests.Row>();
        string? line;
        while ((line = reader.ReadLine()) is not null)
        {
            if (line.Length == 0 || line[0] == '#') continue;
            var f = line.Split('\t');                      // idx flags seqs rows extra   (rows = the final alignment of the run WITH -out_lib)
            list.Add(new("12", "s7lib", int.Parse(f[0]), f[1], f[2].Split('|'), f[3], JsonDocument.Parse(f[4]).RootElement.Clone()));
        }

        return list;
    });

    private static readonly string[] Variants = ["full", "only"];

    /// <summary>The standard output of DaliLite of every call of one t_coffee run of a set, as the glue reads it (the k-th call = the k-th usable pair, one worker): the Query / Sbjct lines the shim appended (none in the failure-path run of WP99: every call failed; the success-path run of WP102, <see cref="SequenceAligner_TCoffeeDaliShimLibrarySuccess_Tests"/>, feeds them).</summary>
    internal static Dictionary<(int, int), string> ShimOutputs(SequenceAligner_TCoffeeSapDaliRuns_Tests.Row r, JsonElement variant)
    {
        var calls = variant.GetProperty("calls").EnumerateArray().Select(c => string.Concat(c.GetProperty("block").EnumerateArray().Select(l => l.GetString() + "\n"))).ToList();
        var pairs = SequenceAligner_TCoffeeSapDaliRuns_Tests.UsablePairList(r);
        Assert.That(calls, Has.Count.EqualTo(pairs.Count), $"{SequenceAligner_TCoffeeSapDaliRuns_Tests.Describe(r)}: one DaliLite call per pair of usable structures");
        var outputs = new Dictionary<(int, int), string>();
        for (int k = 0; k < calls.Count; k++) outputs[pairs[k]] = calls[k];
        return outputs;
    }

    /// <summary>The options of the port for one t_coffee run of the lib run: <c>dali_pair</c> is installed and fed with what the shim printed; <c>TMalign_pair</c> FAILED in that run, so the port gets no TM-align text (the texts of the data are the generator's own TMalign, never read by t_coffee).</summary>
    private static TCoffeeProgramOptions PortOptions(SequenceAligner_TCoffeeSapDaliRuns_Tests.Row r, JsonElement variant) =>
        TCoffeeProgramOptions.FromCommandLine(r.Flags) with
        {
            StructureTemplates = r.Pdb,
            StructureAlignerOutputs = new Dictionary<TCoffeePairMethod, IReadOnlyDictionary<(int First, int Second), string>> { [TCoffeePairMethod.DaliPair] = ShimOutputs(r, variant) },
        };

    /// <summary>The library file t_coffee wrote ("! TC_LIB_FORMAT_01", the number of sequences, one "name length residues" line per sequence, then "# a b" (1-based sequences) and the lines "p q weight count" (1-based residues), "! SEQ_1_TO_N") as "a:p:b:q:weight:count" with 0-based sequences, ordinal order.</summary>
    internal static string[] ParseLibraryFile(string text)
    {
        var list = new List<string>();
        (int A, int B)? cur = null;
        foreach (var raw in text.Split('\n'))
        {
            var l = raw.Trim();
            if (l.StartsWith('#')) { var t = l[1..].Split(' ', StringSplitOptions.RemoveEmptyEntries); cur = (int.Parse(t[0]), int.Parse(t[1])); }
            else if (l.Length > 0 && !l.StartsWith('!') && cur is { } c)
            {
                var t = l.Split(' ', StringSplitOptions.RemoveEmptyEntries);
                if (t.Length >= 4 && char.IsDigit(t[0][0])) list.Add($"{c.A - 1}:{t[0]}:{c.B - 1}:{t[1]}:{t[2]}:{t[3]}");
            }
        }

        return list.OrderBy(x => x, StringComparer.Ordinal).ToArray();
    }

    private static string CommandLine(SequenceAligner_TCoffeeSapDaliRuns_Tests.Row r, string variant) =>
        variant == "full"
            ? $"t_coffee -seq <p> -template_file <p> -n_core 1 -no_warning -outfile <p> -output fasta_aln {r.Flags.Replace(',', ' ')} -out_lib <p> "
            : $"t_coffee -seq <p> -template_file <p> -n_core 1 -no_warning -lib_only -out_lib <p> {r.Flags.Replace(',', ' ')} ";

    /// <summary>
    /// PINS the proven difference between the lib run and the first run (the diagnosis of WP100): in the lib run every DaliLite call of every set and of both t_coffee runs exited 255 with a pdb1.pdb and pdb2.pdb of 1 byte and wrote no Query /
    /// Sbjct line (248 calls), while the 272 calls of the first run exited 0 (<see cref="SequenceAligner_TCoffeeDaliShim_Tests"/>); the same 20 sets, flags and structures. The 16 sets whose final alignment differs from the first run are the ones whose
    /// first-run row used a DaliLite block or a TM-align result (0, 11, 14, 18, 28, 29, 38 and the 9 TMalign sets; the first run's row of 44, 45, 53 also used a block); the 4 that equal it (1, 2, 5, 37) did not depend on one. The 11 <c>dali_pair</c>-only
    /// sets equal the row of run 10, the run in which DaliLite worked but printed nothing to the standard output (the same as DaliLite failing: no library entry from it); the 9 <c>TMalign_pair,dali_pair</c> sets do not (TMalign worked in run 10).
    /// </summary>
    [Test]
    public void DaliPair_ShimLibraryRun_EveryStructureAlignerCallFailedOnEmptyFiles_ProvenDifferenceFromTheFirstRun()
    {
        var first = SequenceAligner_TCoffeeDaliShim_Tests.ShimRows.Value.ToDictionary(r => r.Index);
        var run10 = SequenceAligner_TCoffeeSapDaliRuns_Tests.Section("s4f").ToDictionary(r => r.Index);
        int calls = 0, tmalignSets = 0;
        var differsFromFirst = new List<int>();
        var equalsFirst = new List<int>();
        foreach (var r in LibRows.Value)
        {
            var twin = first[r.Index];
            Assert.That((r.Flags, string.Join("|", r.Seqs), r.Extra.GetProperty("pdb").ToString()), Is.EqualTo((twin.Flags, string.Join("|", twin.Seqs), twin.Extra.GetProperty("pdb").ToString())), "the same set as in the first run");
            foreach (var name in Variants)
                foreach (var c in r.Extra.GetProperty(name).GetProperty("calls").EnumerateArray())
                {
                    calls++;
                    Assert.That(c.GetProperty("args").GetString(), Is.EqualTo("-pairwise pdb1.pdb pdb2.pdb"));
                    Assert.That(c.GetProperty("rc").GetInt32(), Is.EqualTo(255), "DaliLite: pdb1.pdb is list not a PDB file");
                    Assert.That(c.GetProperty("pdb_bytes").EnumerateArray().Select(e => e.GetInt32()), Is.EqualTo(new[] { 1, 1 }), "the extracts t_coffee handed to DaliLite are empty (one newline)");
                    Assert.That(c.GetProperty("block").GetArrayLength(), Is.EqualTo(0));
                    Assert.That(c.GetProperty("index_state").GetString(), Is.EqualTo("absent"), "no index.html: DaliLite did not align");
                }

            Assert.That(SequenceAligner_TCoffeeDaliShim_Tests.ShimRows.Value.First(x => x.Index == r.Index).Extra.GetProperty("calls").EnumerateArray().Select(c => c.GetProperty("rc").GetInt32()),
                Is.All.EqualTo(0), "the first run: every call exited 0");
            if (r.Flags.Contains("TMalign_pair", StringComparison.Ordinal))
            {
                tmalignSets++;
                if (r.Index == 40)      // the key lines of the standard error keep the Fortran message only where the tail of 6000 characters that the run recorded still holds it (set 40 stops early, so it does)
                    Assert.That(r.Extra.GetProperty("full").GetProperty("err").EnumerateArray().Select(e => e.GetString()), Does.Contain("Fortran runtime error: End of file"), "t_coffee's own TMalign failed on the empty extract");
                Assert.That(r.Rows, Is.Not.EqualTo(run10[r.Index].Rows), "TMalign worked in run 10, not in the lib run");
            }
            else Assert.That(r.Rows, Is.EqualTo(run10[r.Index].Rows), "DaliLite without stdout alignment (run 10) = DaliLite failing (lib run)");

            (r.Rows == twin.Rows ? equalsFirst : differsFromFirst).Add(r.Index);
        }

        Assert.That((LibRows.Value.Count, calls, tmalignSets), Is.EqualTo((20, 248, 9)));
        Assert.That(equalsFirst, Is.EqualTo(new[] { 1, 2, 5, 37 }));
        Assert.That(differsFromFirst, Is.EqualTo(new[] { 0, 11, 14, 18, 28, 29, 38, 40, 42, 44, 45, 46, 47, 48, 53, 58 }));
    }

    /// <summary>
    /// The final alignment of the run WITH <c>-out_lib</c> equals the port fed with what the structure aligners gave in that run (DaliLite: no alignment in any call; TMalign: failed): 11 alignments byte for byte and 9 stops (exit status 1,
    /// the port's <see cref="TCoffeeAbortedException"/>, the recorded standard error of both t_coffee runs = <see cref="TCoffeeAbortedException.NoMethodStandardError"/> of the echoed command line). Independent of the first run.
    /// </summary>
    [Test]
    public void DaliPair_ShimLibraryRun_FinalAlignmentsAndStopsEqualThePortWithFailingStructureAligners()
    {
        var failures = new List<string>();
        int alignments = 0, stops = 0;
        foreach (var r in LibRows.Value)
        {
            string? got = null, message = null;
            try { got = SequenceAligner_TCoffeeSapDaliRuns_Tests.Run(r, PortOptions(r, r.Extra.GetProperty("full"))); } catch (TCoffeeAbortedException ex) { message = ex.Message; }
            if (r.Failed)
            {
                stops++;
                Assert.That(r.Rows, Is.EqualTo("FAIL:1"), SequenceAligner_TCoffeeSapDaliRuns_Tests.Describe(r));
                foreach (var name in Variants)
                {
                    Assert.That(r.Extra.GetProperty(name).GetProperty("rc").GetInt32(), Is.EqualTo(1));
                    Assert.That(r.Extra.GetProperty(name).GetProperty("stop").GetString(), Is.EqualTo(TCoffeeAbortedException.NoMethodStandardError(CommandLine(r, name))), $"{SequenceAligner_TCoffeeSapDaliRuns_Tests.Describe(r)} [{name}]");
                }

                if (message is null) failures.Add($"{SequenceAligner_TCoffeeSapDaliRuns_Tests.Describe(r)}: t_coffee stopped with status 1, the port aligned to {got}");
                else Assert.That(message, Does.Contain(TCoffeeAbortedException.NoMethodMessage));
                continue;
            }

            alignments++;
            if (got != r.Rows) failures.Add($"{SequenceAligner_TCoffeeSapDaliRuns_Tests.Describe(r)}: got {got ?? message} expected {r.Rows}");
        }

        Assert.That(failures, Is.Empty, $"{failures.Count} of {LibRows.Value.Count} sets differ; first: {failures.FirstOrDefault()}");
        Assert.That((alignments, stops), Is.EqualTo((11, 9)));
    }

    /// <summary>
    /// The LIBRARY file t_coffee 13.41 wrote (<c>-out_lib</c> beside the alignment, and <c>-lib_only -out_lib</c>: the two texts are equal in all 11 sets that wrote one) equals the library of the port for the same run
    /// (<see cref="TCoffeeAligner.TCoffeeProgramLibraryEntries"/>: the library the alignment is made from, here with failing DaliLite / TMalign: the entries of the pairs with a structure-less sequence and of the sequence-only methods). 22 libraries,
    /// 6832 entries; the 9 sets that stop wrote no file in either run (18 runs): the port has no entry there either.
    /// </summary>
    [Test]
    public void DaliPair_ShimLibraryRun_LibraryFileEqualsThePortLibrary()
    {
        var failures = new List<string>();
        int libraries = 0, entries = 0, noFile = 0;
        foreach (var r in LibRows.Value)
        {
            var texts = new List<string?>();
            foreach (var name in Variants)
            {
                var v = r.Extra.GetProperty(name);
                var got = TCoffeeAligner.TCoffeeProgramLibraryEntries(r.Seqs, PortOptions(r, v)).Select(e => $"{e.SeqA}:{e.PosA + 1}:{e.SeqB}:{e.PosB + 1}:{e.Weight}:{e.Count}").OrderBy(x => x, StringComparer.Ordinal).ToArray();
                texts.Add(v.GetProperty("lib").ValueKind == JsonValueKind.Null ? null : v.GetProperty("lib").GetString());
                if (texts[^1] is null)
                {
                    noFile++;
                    Assert.That(v.GetProperty("rc").GetInt32(), Is.EqualTo(1), "no file = the program stopped");
                    if (got.Length != 0) failures.Add($"{SequenceAligner_TCoffeeSapDaliRuns_Tests.Describe(r)} [{name}]: t_coffee wrote no library, the port has {got.Length} entries");
                    continue;
                }

                var expected = ParseLibraryFile(texts[^1]!);
                libraries++;
                entries += expected.Length;
                if (!got.SequenceEqual(expected)) failures.Add($"{SequenceAligner_TCoffeeSapDaliRuns_Tests.Describe(r)} [{name}]: only ours {string.Join(',', got.Except(expected).Take(5))}; only the program's {string.Join(',', expected.Except(got).Take(5))}");
            }

            Assert.That(texts[0], Is.EqualTo(texts[1]), $"{SequenceAligner_TCoffeeSapDaliRuns_Tests.Describe(r)}: the library of the full run and of -lib_only");
        }

        Assert.That(failures, Is.Empty, $"{failures.Count} differences; first: {failures.FirstOrDefault()}");
        Assert.That((libraries, entries, noFile), Is.EqualTo((22, 6832, 18)));
    }

    /// <summary>The library of a program run without structures is the primary library of <see cref="TCoffeeAligner.TCoffeePrimaryLibraryEntries"/> for the same methods (one library builder, no second implementation); fewer than two sequences and a stop give no entry.</summary>
    [Test]
    public void TCoffeeProgramLibraryEntries_WithoutStructures_EqualsThePrimaryLibraryOfTheSameMethods()
    {
        string[] seqs = ["MKVLAAGIVGLLLAQP", "MKVLAGIVGLLAQPW", "MKILAAGVGLLLQP"];
        foreach (var methods in new[] { new[] { TCoffeePairMethod.ProbaPair }, new[] { TCoffeePairMethod.SlowPair, TCoffeePairMethod.LalignIdPair } })
        {
            var expected = TCoffeeAligner.TCoffeePrimaryLibraryEntries(seqs, methods);
            var got = TCoffeeAligner.TCoffeeProgramLibraryEntries(seqs, new TCoffeeProgramOptions { Methods = methods });
            Assert.That(got, Is.Not.Empty);
            Assert.That(got, Is.EqualTo(expected));
        }

        Assert.That(TCoffeeAligner.TCoffeeProgramLibraryEntries(["MKVL"]), Is.Empty);
        Assert.That(TCoffeeAligner.TCoffeeProgramLibraryEntries([]), Is.Empty);
    }

    /// <summary>The recorded provenance of the lib run: the merge, the finding about the empty files, and the digests of the first run (the same image).</summary>
    [Test]
    public void DaliPair_ShimLibraryRun_ProvenanceIsRecorded()
    {
        using var stream = TestDataResource.Open("Seqeron.Genomics.Tests.TestData.Alignment.tcoffee_dali_shim_library_oracle.tsv")!;
        using var reader = new StreamReader(stream);
        var comments = new List<string>();
        string? line;
        while ((line = reader.ReadLine()) is not null && line.StartsWith("# ", StringComparison.Ordinal)) comments.Add(line);
        string text = string.Join('\n', comments);
        Assert.That(text, Does.Contain("20 of 20 sets are equal in both runs").And.Contain("MERGE: 20 sets, 20 equal in both runs (11 alignments, 9 stops), 0 nondeterministic"));
        Assert.That(text, Does.Contain("248 of 248 DaliLite calls").And.Contain("exited with status 255").And.Contain("1 byte each").And.Contain("NOT the success path"));
        Assert.That(text, Does.Contain("t_coffee: PROGRAM: T-COFFEE Version_13.41.0.28bdc39"));
        Assert.That(text, Does.Contain("shim: 39ad83cd5f3020c10d13b37de413845a3abb165ab738e3da74775e4d25c68d23"));
        Assert.That(LibRows.Value.Select(r => r.Index), Is.EqualTo(new[] { 0, 1, 2, 5, 11, 14, 18, 28, 29, 37, 38, 40, 42, 44, 45, 46, 47, 48, 53, 58 }));
    }
}
