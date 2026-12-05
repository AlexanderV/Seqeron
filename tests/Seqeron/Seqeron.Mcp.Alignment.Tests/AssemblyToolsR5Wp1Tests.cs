using NUnit.Framework;
using Seqeron.Mcp.Alignment.Tools;

namespace Seqeron.Mcp.Alignment.Tests;

/// <summary>R5-WP1 (F660-F669): <c>align_read</c> with <c>heuristic: true</c> and <c>placementMode: "local"</c> (Bowtie 2 --local heuristic search).</summary>
[TestFixture]
public class AssemblyToolsR5Wp1Tests
{
    private static string RandomRef(int n, int seed)
    {
        var rng = new Random(seed);
        return new string(Enumerable.Range(0, n).Select(_ => "ACGT"[rng.Next(4)]).ToArray());
    }

    [Test]
    public void AlignRead_LocalHeuristic_SoftClipsTheFlanks_AndMatchesTheLibrary()
    {
        string reference = RandomRef(1200, 7);
        string read = "TTTTTTTTTT" + reference.AsSpan(500, 60).ToString() + "GGGGGGGGGG";
        var r = AlignmentTools.AlignRead(reference, read, placementMode: "local", heuristic: true, readName: "x/1");
        Assert.Multiple(() =>
        {
            Assert.That(r.Aligned, Is.True);
            Assert.That(r.Position, Is.EqualTo(500));
            Assert.That(r.ReferenceEnd, Is.EqualTo(560));
            Assert.That(r.Cigar, Is.EqualTo("10S60M10S"));
            Assert.That(r.Score, Is.EqualTo(120));
        });
        var direct = global::Seqeron.Genomics.Alignment.SequenceAssembler.AlignRead(reference, read,
            new global::Seqeron.Genomics.Alignment.SequenceAssembler.ReadPlacementOptions
            {
                Mode = global::Seqeron.Genomics.Alignment.SequenceAssembler.PlacementMode.Local,
                Heuristic = new global::Seqeron.Genomics.Alignment.SequenceAssembler.Bowtie2SearchOptions(),
            }, true, null, 33, "x/1");
        Assert.That((r.Position, r.ReferenceEnd, r.Cigar, r.Score, r.Mapq), Is.EqualTo((direct!.Value.Position, direct.Value.ReferenceEnd, direct.Value.Cigar, direct.Value.Score, direct.Value.Mapq)));
    }

    [Test]
    public void AlignReadPair_Local_SoftClipsMates_AndTlenCountsTheClippedBases()
    {
        string reference = RandomRef(2000, 5);
        string frag = reference.Substring(400, 300);
        // The adapter bases are chosen to mismatch the reference next to the fragment, so the local alignment must clip them exactly.
        string Mismatching(int start, int count) => new(Enumerable.Range(start, count).Select(i => reference[i] == 'A' ? 'C' : 'A').ToArray());
        string m1 = Mismatching(392, 8) + frag[..50];       // 8 adapter bases before the aligned part
        string m2 = Rc(frag[^50..] + Mismatching(700, 10)); // 10 adapter bases past the fragment end (reverse strand: clipped on the right in reference orientation)
        var r = AlignmentTools.AlignReadPair(reference, m1, m2, "p/1", "p/2", placementMode: "local");
        Assert.Multiple(() =>
        {
            Assert.That(r.Aligned, Is.True);
            Assert.That(r.Kind, Is.EqualTo("concordant"));
            Assert.That(r.Mate1!.Position, Is.EqualTo(400));
            Assert.That(r.Mate1.Cigar, Is.EqualTo("8S50M"));
            Assert.That(r.Mate2!.Position, Is.EqualTo(650));
            Assert.That(r.Mate2.Cigar, Is.EqualTo("50M10S"));
            // fragment over the extended coordinates: from 400 - 8 to 700 + 10
            Assert.That((r.Mate1.TemplateLength, r.Mate2.TemplateLength), Is.EqualTo((318, -318)));
        });
        Assert.Throws<ArgumentException>(() => AlignmentTools.AlignReadPair(reference, m1, m2, placementMode: "ungapped"));
    }

    private static string Rc(string s) => new(s.Reverse().Select(c => c switch { 'A' => 'T', 'C' => 'G', 'G' => 'C', 'T' => 'A', _ => 'N' }).ToArray());

    [Test]
    public void AlignRead_LocalHeuristic_SeedPolicyOptions_AreAccepted_AndValidated()
    {
        string reference = RandomRef(900, 3);
        string read = reference.Substring(200, 60);
        Assert.DoesNotThrow(() => AlignmentTools.AlignRead(reference, read, placementMode: "local", heuristic: true, seedLength: 25, seedIntervalCoefficient: 2.0));
        Assert.Throws<ArgumentException>(() => AlignmentTools.AlignRead(reference, read, placementMode: "local", heuristic: true, seedLength: 40));
    }
}
