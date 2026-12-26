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
/// ALIGN-MULTI-001 (audit A2-12b, B09 WP98, F389): the SUCCESS path of <c>dali_pair</c> of T-Coffee 13.41 (<c>tc_generic_method.pl</c> <c>seq2pdb_pair</c>: <c>DaliLite -pairwise pdb1.pdb pdb2.pdb &gt;tmp1</c>, <c>Query</c> / <c>Sbjct</c> of the standard output,
/// <c>result.aln</c>, library entries, final alignment) against the run <c>A2-12b-s7-dali-shim</c> of the user's Docker package (TestData/Alignment/tcoffee_dali_shim_oracle.tsv.gz, scripts/alignment/convert_tcoffee_dali_shim_returned.py): the REAL t_coffee with the REAL
/// DaliLite 3.3 behind the shim <c>dali_shim.py</c>, which runs DaliLite unchanged and appends the <c>Query</c> / <c>Sbjct</c> lines of the program's own <c>index.html</c> to the standard output. Every one of the 60 sets was run twice and was identical in both runs.
/// HONEST LIMIT: no real DaliLite release prints <c>Query</c> / <c>Sbjct</c> to the standard output; this verifies the glue of t_coffee and the port with real DaliLite results moved to the standard output by the shim, not a DaliLite that does so itself.
/// </summary>
[TestFixture]
public class SequenceAligner_TCoffeeDaliShim_Tests
{
    internal static readonly Lazy<List<SequenceAligner_TCoffeeSapDaliRuns_Tests.Row>> ShimRows = new(() =>
    {
        const string name = "Seqeron.Genomics.Tests.TestData.Alignment.tcoffee_dali_shim_oracle.tsv";
        using var stream = TestDataResource.Open(name) ?? throw new InvalidOperationException($"Embedded oracle '{name}' not found.");
        using var reader = new StreamReader(stream);
        var list = new List<SequenceAligner_TCoffeeSapDaliRuns_Tests.Row>();
        string? line;
        while ((line = reader.ReadLine()) is not null)
        {
            if (line.Length == 0 || line[0] == '#') continue;
            var f = line.Split('\t');                      // idx flags seqs rows extra
            list.Add(new("12", "s7", int.Parse(f[0]), f[1], f[2].Split('|'), f[3], JsonDocument.Parse(f[4]).RootElement.Clone()));
        }

        return list;
    });

    private sealed record ShimCall(string Args, int Rc, string Out, string RealOut, string Err, string[] Block, string[] Unmatched, string IndexState);

    private static List<ShimCall> ShimCalls(SequenceAligner_TCoffeeSapDaliRuns_Tests.Row r) => r.Extra.GetProperty("calls").EnumerateArray()
        .Select(c => new ShimCall(c.GetProperty("args").GetString()!, c.GetProperty("rc").GetInt32(), c.GetProperty("out").GetString()!, c.GetProperty("real_out").GetString()!, c.GetProperty("err").GetString()!,
            c.GetProperty("block").EnumerateArray().Select(e => e.GetString()!).ToArray(), c.GetProperty("unmatched").EnumerateArray().Select(e => e.GetString()!).ToArray(), c.GetProperty("index_state").GetString()!)).ToList();

    /// <summary>What the shim gave on the standard output for each usable pair of a set, keyed like the pair jobs of the program (the k-th call = the k-th usable pair x &lt; y, one worker).</summary>
    private static Dictionary<(int, int), string> ShimOutputs(SequenceAligner_TCoffeeSapDaliRuns_Tests.Row r)
    {
        var shim = ShimCalls(r);
        var pairs = SequenceAligner_TCoffeeSapDaliRuns_Tests.UsablePairList(r);
        Assert.That(shim, Has.Count.EqualTo(pairs.Count), $"{SequenceAligner_TCoffeeSapDaliRuns_Tests.Describe(r)}: one DaliLite call per pair of usable structures");
        var outputs = new Dictionary<(int, int), string>();
        for (int k = 0; k < shim.Count; k++) outputs[pairs[k]] = shim[k].Out;
        return outputs;
    }

    /// <summary>
    /// Every recorded row (the 60 sets, equal in two runs) equals the port FED WITH the standard output of the shim of every call: 48 alignments byte for byte (the final alignment t_coffee wrote after the library entries of the printed
    /// Query / Sbjct blocks) and 12 stops (exit status 1) that are the port's <see cref="TCoffeeAbortedException"/>. The constants are what the run showed.
    /// </summary>
    [Test]
    public void DaliPair_ShimmedDaliLite33_EveryRowEqualsThePortFedWithTheShimOutputOfEveryCall()
    {
        var rows = ShimRows.Value;
        var failures = new List<string>();
        int alignments = 0, stops = 0, calls = 0, withQuery = 0, setsWithBlock = 0, setsReached = 0, withLowercase = 0;
        foreach (var r in rows)
        {
            var shim = ShimCalls(r);
            var outputs = ShimOutputs(r);
            bool anyBlock = false, anyAccepted = false;
            foreach (var c in shim)
            {
                calls++;
                Assert.That(c.Args, Is.EqualTo("-pairwise pdb1.pdb pdb2.pdb"), SequenceAligner_TCoffeeSapDaliRuns_Tests.Describe(r));
                Assert.That(c.Rc, Is.EqualTo(0), "the real DaliLite returns 0, the shim passes it on");
                Assert.That(c.IndexState, Is.EqualTo("read"));
                Assert.That(c.Unmatched, Is.Empty, "every Query / Sbjct line of index.html has the printable shape");
                Assert.That(c.Out, Is.EqualTo(c.RealOut + string.Concat(c.Block.Select(l => l + "\n"))), "the shim adds nothing but its block lines");
                anyBlock |= c.Block.Length > 0;
                if (TCoffeeAligner.TCoffeeDaliLiteAlignment(c.Out) is { } rowsOfCall)
                {
                    withQuery++;
                    anyAccepted = true;
                    Assert.That(rowsOfCall.RowA, Has.Length.EqualTo(rowsOfCall.RowB.Length), "one chunk of one alignment: equal rows");
                    if ((rowsOfCall.RowA + rowsOfCall.RowB).Any(char.IsLower)) withLowercase++;      // lowercase = residues outside the structural equivalence, accepted by the glue
                }
            }

            if (anyBlock) setsWithBlock++;
            if (anyAccepted) setsReached++;
            string? got = null, message = null;
            try { got = SequenceAligner_TCoffeeSapDaliRuns_Tests.Run(r, SequenceAligner_TCoffeeSapDaliRuns_Tests.Options(r, TCoffeePairMethod.DaliPair, outputs)); } catch (TCoffeeAbortedException ex) { message = ex.Message; }
            if (r.Failed)
            {
                stops++;
                Assert.That(r.Rows, Is.EqualTo("FAIL:1"), SequenceAligner_TCoffeeSapDaliRuns_Tests.Describe(r));
                Assert.That(r.Err, Does.Contain(TCoffeeAbortedException.NoMethodMessage), SequenceAligner_TCoffeeSapDaliRuns_Tests.Describe(r));
                if (message is null) failures.Add($"{SequenceAligner_TCoffeeSapDaliRuns_Tests.Describe(r)}: t_coffee stopped with status 1, the port aligned to {got}");
                else Assert.That(message, Does.Contain(TCoffeeAbortedException.NoMethodMessage), SequenceAligner_TCoffeeSapDaliRuns_Tests.Describe(r));
                Assert.That(r.Extra.GetProperty("stop").GetString(),
                    Is.EqualTo(TCoffeeAbortedException.NoMethodStandardError("t_coffee -seq <p> -template_file <p> -n_core 1 -no_warning -outfile <p> -output fasta_aln -method dali_pair ")), "the recorded standard error of the stop");
                continue;
            }

            alignments++;
            if (got != r.Rows) failures.Add($"{SequenceAligner_TCoffeeSapDaliRuns_Tests.Describe(r)}: got {got ?? message} expected {r.Rows}");
        }

        Assert.That(failures, Is.Empty, $"{failures.Count} of {rows.Count} sets differ; first: {failures.FirstOrDefault()}");
        Assert.That((rows.Count, alignments, stops, calls, withQuery, setsWithBlock, setsReached, withLowercase), Is.EqualTo((60, 48, 12, 272, 48, 17, 17, 43)));
        TestContext.Out.WriteLine($"s7: {rows.Count} sets: {alignments} alignments equal byte for byte, {stops} stops reproduced, {calls} DaliLite calls, {withQuery} with Query / Sbjct on the shim's standard output ({withLowercase} with lowercase letters), in {setsWithBlock} sets");
    }

    /// <summary>
    /// The structures and DaliLite are the ones of run 10 (same generator, seeds, full-backbone files): a set in which no call wrote a block gives the row of run 10 (the success path is not reached), and the shim changes only the sets with a block:
    /// of the 17 sets with a block 10 give another row than in run 10 (7 alignments that now use the DaliLite alignment, and the 3 sets 18, 29, 38 that stopped without any library entry and now reach an alignment: 48 alignments instead of 45, 12 stops instead of 15).
    /// </summary>
    [Test]
    public void DaliPair_ShimmedDaliLite33_OnlyTheSetsWithABlockDifferFromRun10()
    {
        var run10 = SequenceAligner_TCoffeeSapDaliRuns_Tests.Section("s4f").ToList();
        var changed = new List<int>();
        var newlyAligned = new List<int>();
        var withBlock = new List<int>();
        foreach (var r in ShimRows.Value)
        {
            var twin = run10[r.Index];
            Assert.That((r.Flags, string.Join("|", r.Seqs)), Is.EqualTo((twin.Flags, string.Join("|", twin.Seqs))), "the same set as in run 10");
            Assert.That(r.Extra.GetProperty("pdb").ToString(), Is.EqualTo(twin.Extra.GetProperty("pdb").ToString()), "the same structures as in run 10");
            if (ShimCalls(r).Any(c => c.Block.Length > 0)) withBlock.Add(r.Index);
            else Assert.That(r.Rows, Is.EqualTo(twin.Rows), SequenceAligner_TCoffeeSapDaliRuns_Tests.Describe(r));
            if (r.Rows == twin.Rows) continue;
            changed.Add(r.Index);
            if (twin.Failed) newlyAligned.Add(r.Index);
        }

        Assert.That(withBlock, Is.EqualTo(new[] { 0, 2, 11, 14, 18, 28, 29, 37, 38, 42, 44, 45, 46, 47, 48, 53, 58 }), "the 17 sets in which DaliLite wrote Query / Sbjct blocks (run 10: the same 17)");
        Assert.That(changed, Is.EqualTo(new[] { 0, 11, 14, 18, 28, 29, 38, 44, 45, 53 }));
        Assert.That(newlyAligned, Is.EqualTo(new[] { 18, 29, 38 }), "the sets that stopped with an empty library in run 10 and now reach an alignment");
        Assert.That(ShimRows.Value.Count(r => !r.Failed), Is.EqualTo(run10.Count(r => !r.Failed) + newlyAligned.Count));
    }

    /// <summary>
    /// The recorded facts of the run: the smoke test of the package ran the two real structures that ship in the DaliLite tarball through the shim (24 Query and 24 Sbjct lines), the merge kept 60 of 60 sets, the shim and the DaliLite tarball are the files
    /// whose digests the run printed. The package's <c>selftest_shim.py</c> and the shim rule test of <see cref="SequenceAligner_TCoffeeSapDaliRuns_Tests"/> lock the shim's own behaviour.
    /// </summary>
    [Test]
    public void DaliPair_ShimmedDaliLite33_RunProvenanceIsRecorded()
    {
        const string header = "# ";
        using var stream = TestDataResource.Open("Seqeron.Genomics.Tests.TestData.Alignment.tcoffee_dali_shim_oracle.tsv")!;
        using var reader = new StreamReader(stream);
        var comments = new List<string>();
        string? line;
        while ((line = reader.ReadLine()) is not null && line.StartsWith(header, StringComparison.Ordinal)) comments.Add(line);
        string text = string.Join('\n', comments);
        Assert.That(text, Does.Contain("60 of 60 sets are equal in both runs").And.Contain("0 differ"));
        Assert.That(text, Does.Contain("shim: 39ad83cd5f3020c10d13b37de413845a3abb165ab738e3da74775e4d25c68d23"));
        Assert.That(text, Does.Contain("DaliLite tarball: 85f6dd8d2218d2027920576f9ca304354d9e8959bf99f82db2eb1c4a75ef81e6"));
        Assert.That(text, Does.Contain("t_coffee: PROGRAM: T-COFFEE Version_13.41.0.28bdc39"));
        Assert.That(text, Does.Contain("smoke: rc=0; lines starting with Query: 24; with Sbjct: 24"));
    }
}
