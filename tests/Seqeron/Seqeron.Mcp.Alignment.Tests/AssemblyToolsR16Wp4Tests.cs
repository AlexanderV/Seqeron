using NUnit.Framework;
using Seqeron.Mcp.Alignment.Tools;

namespace Seqeron.Mcp.Alignment.Tests;

/// <summary>R16-WP4 (F1350-F1359): <c>align_read</c> / <c>align_read_pair</c> preset, <c>-i</c> function, <c>--nofw</c>, <c>--ignore-quals</c> and <c>--n-ceil</c> options delegate to the library (compared with the real bowtie2 2.5.2 in the Genomics tests).</summary>
[TestFixture]
public class AssemblyToolsR16Wp4Tests
{
    private static string RandomRef(int n, int seed)
    {
        var rng = new Random(seed);
        return new string(Enumerable.Range(0, n).Select(_ => "ACGT"[rng.Next(4)]).ToArray());
    }

    private static string Rc(string s) => new(s.Reverse().Select(c => c switch { 'A' => 'T', 'C' => 'G', 'G' => 'C', _ => 'A' }).ToArray());

    [TestCase("very-fast")]
    [TestCase("fast")]
    [TestCase("very-sensitive")]
    [TestCase("very-sensitive-local")]
    public void AlignRead_Preset_EqualsTheLibraryPreset(string preset)
    {
        string reference = RandomRef(1500, 3);
        string read = reference.Substring(300, 70);
        read = read.Remove(35, 1).Insert(35, read[35] == 'A' ? "C" : "A");
        bool local = preset.EndsWith("-local", StringComparison.Ordinal);
        var r = AlignmentTools.AlignRead(reference, read, placementMode: local ? "local" : "end-to-end", heuristic: true, readName: "r1", preset: preset);
        var direct = global::Seqeron.Genomics.Alignment.SequenceAssembler.AlignRead(reference, read,
            (local ? global::Seqeron.Genomics.Alignment.SequenceAssembler.ReadPlacementOptions.Local : global::Seqeron.Genomics.Alignment.SequenceAssembler.ReadPlacementOptions.EndToEnd) with
            {
                Heuristic = global::Seqeron.Genomics.Alignment.SequenceAssembler.Bowtie2SearchOptions.Preset(preset, local),
            }, true, null, 33, "r1");
        Assert.That(r.Aligned, Is.True);
        Assert.That((r.Position, r.Cigar, r.Score, r.Mapq), Is.EqualTo((direct!.Value.Position, direct.Value.Cigar, direct.Value.Score, direct.Value.Mapq)));
    }

    [Test]
    public void AlignRead_SeedIntervalFunction_AndNoForward_AreAppliedAndValidated()
    {
        string reference = RandomRef(1500, 5);
        string read = reference.Substring(200, 60);
        var fw = AlignmentTools.AlignRead(reference, read, heuristic: true, readName: "r2", seedInterval: "C,6");
        Assert.That(fw.Aligned, Is.True);
        Assert.That(fw.Reverse, Is.False);
        var noFw = AlignmentTools.AlignRead(reference, read, heuristic: true, readName: "r2", noForward: true);
        Assert.That(noFw.Aligned, Is.False, "the forward strand is excluded and the read has no reverse-complement locus");
        var rc = AlignmentTools.AlignRead(reference, Rc(read), heuristic: true, readName: "r2", noForward: true);
        Assert.That((rc.Aligned, rc.Reverse), Is.EqualTo((true, true)));
        Assert.Throws<ArgumentException>(() => AlignmentTools.AlignRead(reference, read, heuristic: true, seedInterval: "Q,1"));
        Assert.Throws<ArgumentException>(() => AlignmentTools.AlignRead(reference, read, heuristic: true, preset: "ultra"));
    }

    [Test]
    public void AlignRead_NCeilOneTokenForm_IsLinear_LikeTheRealBinary()
    {
        string reference = RandomRef(1500, 7);
        var chars = reference.Substring(100, 50).ToCharArray();
        chars[10] = 'N'; chars[30] = 'N';
        string read = new(chars);
        Assert.That(AlignmentTools.AlignRead(reference, read, heuristic: true, nCeil: "C,1", readName: "n").Aligned, Is.True, "C,1 = L,C,1 = 0 + 1*length: two N columns pass");
        Assert.That(AlignmentTools.AlignRead(reference, read, heuristic: true, nCeil: "C,1,0", readName: "n").Aligned, Is.False, "the three-token form C,1,0 is the constant 1");
    }

    [Test]
    public void AlignReadPair_Preset_UnpairedMates_CarryMateStrandFlag_AndNoXs()
    {
        string reference = RandomRef(3000, 11);
        string frag = reference.Substring(500, 300);
        string m1 = frag[..60];
        string m2 = frag[^60..]; // same strand as mate 1: not concordant, each mate unique -> discordant by default
        var d = AlignmentTools.AlignReadPair(reference, m1, m2, "p", "p", preset: "fast");
        Assert.That(d.Kind, Is.EqualTo("discordant"));
        var u = AlignmentTools.AlignReadPair(reference, m1, m2, "p", "p", discordant: false, preset: "very-sensitive");
        Assert.That(u.Kind, Is.EqualTo("unpaired"));
        Assert.That(u.Mate1!.SecondBestScore, Is.Null);
        Assert.That(u.Mate2!.SecondBestScore, Is.Null);
        Assert.That(u.Mate1.SamFlag & 0x20, Is.EqualTo(u.Mate2.Reverse ? 0x20 : 0));
        Assert.That(u.Mate2.SamFlag & 0x20, Is.EqualTo(u.Mate1.Reverse ? 0x20 : 0));
        Assert.Throws<ArgumentException>(() => AlignmentTools.AlignReadPair(reference, m1, m2, preset: "ultra"));
    }
}
