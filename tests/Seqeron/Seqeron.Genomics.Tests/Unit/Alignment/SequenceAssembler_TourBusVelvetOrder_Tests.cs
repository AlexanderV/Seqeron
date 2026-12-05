// ASSEMBLY-DBG-001 R4-WP8 (A21-29) - Tour Bus deviations 1-4 of De_Bruijn_Graph_Assembly.md section 5.4: the exact Velvet Fibonacci heap and
// signed-id order, the palindromic fold, the unequal-length remap with node splitting, and the node / twin model.
// Evidence: docs/Evidence/ASSEMBLY-DBG-001-Evidence.md (R4-WP8 addendum); TestSpec: tests/TestSpecs/ASSEMBLY-DBG-001.md
// Source: Velvet 1.2.10 (dzerbino/velvet) src/dfib.c, dfibHeap.c, fib.c, fibHeap.c, correctedGraph.c (determineEligibleStartingPoints,
//         initializeTodoLists, tourBus, tourBusArc, cleanUpRedundancy, remapNodeOntoNeighbour, remapBackOfNodeOntoNeighbour,
//         foldSymmetricalNode, remapNodeTimesOntoTargetNode, remapNodeFibHeapReferencesOntoNode), graph.c (splitNodeDescriptor).
// Oracle: tools/review/oracles/B10/tourbus_oracle.py (independent Python transcription of the heap and of the Tour Bus on simulated
//         read sets with SNP / indel / palindromic bubbles and equal-coverage ties), embedded as TestData/Assembly/tourbus_oracle.jsonl
//         and TestData/Assembly/dfib_heap_oracle.jsonl.

using System.Reflection;
using System.Text.Json;
using static Seqeron.Genomics.Alignment.SequenceAssembler;

namespace Seqeron.Genomics.Tests.Unit.Alignment;

[TestFixture]
public class SequenceAssembler_TourBusVelvetOrder_Tests
{
    private static List<JsonElement> Rows(string suffix)
    {
        var asm = Assembly.GetExecutingAssembly();
        using var stream = asm.GetManifestResourceStream(
            asm.GetManifestResourceNames().Single(n => n.EndsWith(suffix, StringComparison.Ordinal)))!;
        using var reader = new StreamReader(stream);
        var rows = new List<JsonElement>();
        string? line;
        while ((line = reader.ReadLine()) is not null)
            if (line.Length > 0) rows.Add(JsonDocument.Parse(line).RootElement.Clone());
        return rows;
    }

    [Test]
    public void VelvetFibHeap_OperationLogs_MatchTheDfibTranscription_150Sequences()
    {
        var rows = Rows("dfib_heap_oracle.jsonl");
        Assert.That(rows, Has.Count.GreaterThanOrEqualTo(100));
        int ties = 0;
        foreach (var row in rows)
        {
            var heap = new VelvetFibHeap();
            var handles = new List<VelvetFibHeap.Entry>();
            var got = new List<int>();
            var seenKeys = new HashSet<double>();
            foreach (var op in row.GetProperty("ops").EnumerateArray())
            {
                switch (op[0].GetString())
                {
                    case "i":
                        if (!seenKeys.Add(op[1].GetDouble())) ties++;
                        handles.Add(heap.Insert(op[1].GetDouble(), op[2].GetInt32()));
                        break;
                    case "x":
                        got.Add(heap.ExtractMin());
                        break;
                    case "r":
                        heap.ReplaceKey(handles[op[1].GetInt32()], op[2].GetDouble());
                        break;
                    case "d":
                        got.Add(handles[op[1].GetInt32()].Data);
                        heap.Delete(handles[op[1].GetInt32()]);
                        break;
                }
            }

            int x;
            while ((x = heap.ExtractMin()) >= 0) got.Add(x);
            Assert.That(got, Is.EqualTo(row.GetProperty("out").EnumerateArray().Select(v => v.GetInt32()).ToList()), row.ToString());
        }

        Assert.That(ties, Is.GreaterThan(500), "the logs must contain many equal keys: they are what the structure decides");
    }

    [Test]
    public void VelvetFibHeap_EqualKeys_LeaveInTheOrderOfTheConsolidatedRootList()
    {
        // dfib.c, by hand: dfh_insertrootlist puts every new element right after the root, so the root ring is 0 4 3 2 1; extracting 0
        // consolidates the ring into one tree rooted at 4 (the last element, dfh_heaplink makes the earlier root the child of the later one for equal keys), hence 0, 4, then its children.
        // A FIFO would give 0,1,2,3,4. The values equal the Python transcription of dfib.c.
        var heap = new VelvetFibHeap();
        for (int i = 0; i < 5; i++) heap.Insert(1.0, i);
        var order = Enumerable.Range(0, 5).Select(_ => heap.ExtractMin()).ToList();
        Assert.That(order, Is.EqualTo(new[] { 0, 4, 3, 2, 1 }));
        Assert.That(heap.ExtractMin(), Is.EqualTo(-1));
    }

    [Test]
    public void VelvetFibHeap_Delete_IsReplaceKeyIntMinThenExtract()
    {
        var heap = new VelvetFibHeap();
        var entries = Enumerable.Range(0, 6).Select(i => heap.Insert(i % 2, i)).ToList();
        heap.Delete(entries[3]);
        Assert.That(Enumerable.Range(0, 5).Select(_ => heap.ExtractMin()).ToList(), Is.EqualTo(new[] { 2, 0, 4, 1, 5 }));
    }

    [Test]
    public void VelvetFibHeap_IncreasingAKey_IsRefused()
    {
        var heap = new VelvetFibHeap();
        var e = heap.Insert(1.0, 0);
        Assert.That(() => heap.ReplaceKey(e, 2.0), NUnit.Framework.Throws.InvalidOperationException);
    }

    [Test]
    public void TourBus_VelvetOrderFoldAndSplit_MatchesIndependentOracle_240Cases()
    {
        var rows = Rows("tourbus_oracle.jsonl");
        Assert.That(rows, Has.Count.GreaterThanOrEqualTo(200));
        int changedByBubbles = 0, changedVsPreviousModel = 0;
        var mismatches = new List<string>();
        int rowIndex = -1;
        foreach (var row in rows)
        {
            rowIndex++;
            var reads = row.GetProperty("reads").EnumerateArray().Select(x => x.GetString()!).ToList();
            int k = row.GetProperty("k").GetInt32();
            var result = AssembleDeBruijn(reads, new AssemblyParameters(KmerSize: k, MinContigLength: row.GetProperty("minContig").GetInt32()),
                includeReverseComplement: row.GetProperty("rc").GetBoolean(), clipTips: row.GetProperty("clip").GetBoolean(),
                minTipLength: 0, coverageCutoff: row.GetProperty("cov").GetDouble(), autoCoverageCutoff: row.GetProperty("auto").GetBoolean(),
                removeBubbles: true, maxBubbleLength: row.GetProperty("maxLen").GetInt32(), maxBubbleDivergence: row.GetProperty("div").GetDouble(),
                maxBubbleGaps: row.GetProperty("gaps").GetInt32(), arcsFromReadAdjacencyOnly: false,
                explicitTourBus: false);      // R4-WP8b: this corpus locks the (retained) unitig-graph model of the Tour Bus
            var exp = row.GetProperty("exp");
            var want = exp.GetProperty("contigs").EnumerateArray().Select(x => x.GetString()!).OrderBy(s => s, StringComparer.Ordinal).ToList();
            if (!result.Contigs.OrderBy(s => s, StringComparer.Ordinal).SequenceEqual(want) || result.AssembledReads != exp.GetProperty("assembled").GetInt32())
                mismatches.Add($"#{rowIndex} k={k} rc={row.GetProperty("rc").GetBoolean()} clip={row.GetProperty("clip").GetBoolean()} cov={row.GetProperty("cov").GetDouble()} auto={row.GetProperty("auto").GetBoolean()} " +
                    $"len={row.GetProperty("maxLen").GetInt32()} div={row.GetProperty("div").GetDouble()} gaps={row.GetProperty("gaps").GetInt32()} got={result.Contigs.Count} want={want.Count}");
            var noBubble = row.GetProperty("expNoBubble").GetProperty("contigs").EnumerateArray().Select(x => x.GetString()!).OrderBy(s => s, StringComparer.Ordinal).ToList();
            if (!noBubble.SequenceEqual(want)) changedByBubbles++;
            if (row.GetProperty("changedVsPreviousModel").GetBoolean()) changedVsPreviousModel++;
        }

        Assert.That(mismatches, Is.Empty, string.Join("\n", mismatches.Take(12)));
        Assert.That(changedByBubbles, Is.GreaterThan(40), "the Tour Bus must change the contigs of a good share of the cases");
        Assert.That(changedVsPreviousModel, Is.GreaterThanOrEqualTo(5), "cases where the exact heap order / fold / split differs from the unitig-model approximation");
    }

    [Test]
    public void TourBus_EqualCoverageSnp_ResultDoesNotDependOnReadOrder()
    {
        // Two haplotypes at equal depth: the Dijkstra times tie, the heap decides. The k-mer set is order independent, so is the contig set.
        const string genome = "GGATCACAGTCTACACTGCTCACTCCAACCCCGGCCCCTGAGTCCGAGGAGAGGGTGCTT";
        const string variant = "GGATCACAGTCTACACTGCTCACTCCAACCACGGCCCCTGAGTCCGAGGAGAGGGTGCTT";
        string[] Tiles(string s) => Enumerable.Range(0, (s.Length - 24) / 6 + 1).Select(i => s.Substring(i * 6, 24)).Append(s[^24..]).ToArray();
        var reads = Tiles(genome).Concat(Tiles(variant)).ToList();
        var forward = AssembleDeBruijn(reads, new AssemblyParameters(KmerSize: 7, MinContigLength: 1), includeReverseComplement: true, arcsFromReadAdjacencyOnly: false, explicitTourBus: false);
        var reversed = AssembleDeBruijn(Enumerable.Reverse(reads).ToList(), new AssemblyParameters(KmerSize: 7, MinContigLength: 1), includeReverseComplement: true, arcsFromReadAdjacencyOnly: false, explicitTourBus: false);
        Assert.That(forward.Contigs.OrderBy(s => s, StringComparer.Ordinal), Is.EqualTo(reversed.Contigs.OrderBy(s => s, StringComparer.Ordinal)));
    }
}
