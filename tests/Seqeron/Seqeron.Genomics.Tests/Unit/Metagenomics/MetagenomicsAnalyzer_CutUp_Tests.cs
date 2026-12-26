using NUnit.Framework;
using Seqeron.Genomics.Metagenomics;

namespace Seqeron.Genomics.Tests.Unit.Metagenomics;

/// <summary>
/// <c>cut_up_fasta.py</c> and <c>merge_cutup_clustering.py</c> of CONCOCT 1.1.0 (META-BIN-001). Every expected value is
/// the output of the unmodified script on the same input; <c>tools/review/oracles/B17/concoct_cutup_oracle.py</c>.
/// </summary>
[TestFixture]
public class MetagenomicsAnalyzer_CutUp_Tests
{
    private static readonly (string, string)[] Contigs =
    {
        ("c1", "ACGTACGTACGTACGTACGTACG"),
        ("c2", "AAAACCCCGG"),
        ("c3", "GGGGGGGGGGG"),
    };

    [TestCase(5, 0, false, "ACGTA CGTAC GTACG TACGT ACG|AAAAC CCCGG|GGGGG GGGGG G", "0-5 5-10 10-15 15-20 20-23|0-5 5-10|0-5 5-10 10-11")]
    [TestCase(5, 0, true, "ACGTA CGTAC GTACG TACGTACG|AAAAC CCCGG|GGGGG GGGGGG", "0-5 5-10 10-15 15-23|0-5 5-10|0-5 5-11")]
    [TestCase(10, 4, false, "ACGTACGTAC GTACGTACGT ACGTACGTAC GTACG|AAAACCCCGG|GGGGGGGGGG GGGGG", "0-10 10-20 20-30 30-35|0-10|0-10 10-15")]
    [TestCase(5, 2, true, "ACGTA TACGT GTACG CGTAC ACGTA TACGT GTACG|AAAAC ACCCCGG|GGGGG GGGGG GGGGG", "0-5 5-10 10-15 15-20 20-25 25-30 30-35|0-5 5-12|0-5 5-10 10-15")]
    public void CutUpContigs_MatchesTheScript(int chunk, int overlap, bool mergeLast, string parts, string bed)
    {
        var chunks = MetagenomicsAnalyzer.CutUpContigs(Contigs, chunk, overlap, mergeLast).ToList();
        var groups = chunks.GroupBy(c => c.OriginalContigId).ToList();

        Assert.Multiple(() =>
        {
            Assert.That(string.Join("|", groups.Select(g => string.Join(" ", g.Select(c => c.Sequence)))), Is.EqualTo(parts));
            Assert.That(string.Join("|", groups.Select(g => string.Join(" ", g.Select(c => $"{c.BedStart}-{c.BedEnd}")))), Is.EqualTo(bed));
            Assert.That(chunks.Select(c => c.ContigId), Is.EqualTo(chunks.Select(c => $"{c.OriginalContigId}.concoct_part_{c.Part}")));
            Assert.That(chunks.Select(c => c.Start), Is.EqualTo(chunks.Select(c => c.Part * (chunk - overlap))));
        });
    }

    [Test]
    public void CutUpContigs_DefaultsAreThoseOfTheScript()
    {
        // cut_up_fasta.py without options (-c 1999 -o 1900) on a 4000 bp contig: 41 parts, 99 bp apart.
        var chunks = MetagenomicsAnalyzer.CutUpContigs(new[] { ("d", string.Concat(Enumerable.Repeat("ACGT", 1000))) }).ToList();

        Assert.Multiple(() =>
        {
            Assert.That(chunks, Has.Count.EqualTo(41));
            Assert.That(chunks.Take(3).Select(c => c.Sequence.Length), Is.All.EqualTo(1999));
            Assert.That(chunks.TakeLast(3).Select(c => c.Sequence.Length), Is.EqualTo(new[] { 238, 139, 40 }));
            Assert.That(chunks[1].Start, Is.EqualTo(99));
            Assert.That(chunks[1].BedStart, Is.EqualTo(1999), "the script writes chunk_size * part");
        });
    }

    [Test]
    public void ToCutUpBed_WritesTheBedFileOfTheScript()
    {
        var chunks = MetagenomicsAnalyzer.CutUpContigs(new[] { Contigs[2] }, 5, 0);

        Assert.That(MetagenomicsAnalyzer.ToCutUpBed(chunks), Is.EqualTo(
            "c3\t0\t5\tc3.concoct_part_0\nc3\t5\t10\tc3.concoct_part_1\nc3\t10\t11\tc3.concoct_part_2\n"));
    }

    [Test]
    public void CutUpContigs_InvalidArguments_Throw()
    {
        Assert.Throws<ArgumentNullException>(() => MetagenomicsAnalyzer.CutUpContigs(null!));
        Assert.Throws<ArgumentOutOfRangeException>(() => MetagenomicsAnalyzer.CutUpContigs(Contigs, 0, -1));
        Assert.Throws<ArgumentOutOfRangeException>(() => MetagenomicsAnalyzer.CutUpContigs(Contigs, 5, 5));
        Assert.Throws<ArgumentNullException>(() => MetagenomicsAnalyzer.CutUpContigs(new[] { ("x", (string)null!) }).ToList());
    }

    [Test]
    public void MergeCutupClustering_MatchesTheScript()
    {
        var lines = new (string, int)[]
        {
            ("a.concoct_part_0", 3), ("a.concoct_part_1", 5), ("a.concoct_part_2", 5), ("b", 1),
            ("c.concoct_part_0", 7), ("c.concoct_part_1", 2),
            // "d" without a suffix is a part of its own, different from d.concoct_part_0.
            ("d.concoct_part_0", 4), ("d", 9), ("d.concoct_part_1", 9),
        };

        var merge = MetagenomicsAnalyzer.MergeCutupClustering(
            lines.Select(l => new MetagenomicsAnalyzer.ConcoctAssignment(l.Item1, l.Item2)));

        Assert.Multiple(() =>
        {
            Assert.That(merge.Assignments.Select(a => (a.ContigId, a.ClusterId)),
                Is.EqualTo(new[] { ("a", 5), ("b", 1), ("c", 7), ("d", 9) }));
            Assert.That(merge.Conflicts.Select(c => (c.ContigId, c.ChosenClusterId,
                    string.Join(",", c.Votes.Select(v => $"{v.ClusterId}:{v.Parts}")))),
                Is.EqualTo(new[] { ("a", 5, "3:1,5:2"), ("c", 7, "7:1,2:1"), ("d", 9, "4:1,9:2") }));
        });
        Assert.Throws<ArgumentNullException>(() => MetagenomicsAnalyzer.MergeCutupClustering(null!));
    }
}
