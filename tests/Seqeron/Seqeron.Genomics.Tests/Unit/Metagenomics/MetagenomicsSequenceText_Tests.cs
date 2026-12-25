using Seqeron.Genomics.Analysis;
using Seqeron.Genomics.Metagenomics;

namespace Seqeron.Genomics.Tests.Unit.Metagenomics;

/// <summary>
/// The helpers shared after the B17 duplication sweep. Reference values:
/// <c>tools/review/oracles/B17/dedup_sweep_oracle.py</c>.
/// </summary>
[TestFixture]
public class MetagenomicsSequenceText_Tests
{
    private const string Fasta = "skipped\n> a b\tc\r\nAC GT\n\n;x\nTT\n>empty\n>d\te f \n  GG  ";

    [Test]
    public void FastaRecords_WholeDefinitionLine_KeepsSequenceLinesAsTheyAre()
    {
        var records = SequenceText.FastaRecords(Fasta, title => title).ToList();

        Assert.That(records, Is.EqualTo(new[] { (" a b\tc", "AC GT;xTT"), ("empty", ""), ("d\te f", "GG") }));
    }

    [Test]
    public void FastaRecords_HeaderSelector_NamesEachRecord()
    {
        // The AMRFinderPlus (blank or tab) and PointFinder (blank only) rules.
        Assert.That(SequenceText.FastaRecords(">d\te f\nA", t => t.Split([' ', '\t'], 2)[0]).Single().Header, Is.EqualTo("d"));
        Assert.That(SequenceText.FastaRecords(">d\te f\nA", t => t.Split(' ')[0]).Single().Header, Is.EqualTo("d\te"));
        Assert.That(SequenceText.FastaRecords("ACGT", t => t), Is.Empty);
    }

    [Test]
    public void MaskNonAcgt_UpperCasesAsciiAndMasksTheRest()
    {
        Assert.Multiple(() =>
        {
            Assert.That(SequenceText.MaskNonAcgt("acgtuUn-\u017f", 'N'), Is.EqualTo("ACGTNNNNN"));
            Assert.That(SequenceText.MaskNonAcgt("acgtuUn-\u017f", 'X', uracilAsT: true), Is.EqualTo("ACGTTTXXX"));
        });
    }

    [TestCase(0UL, 0UL)]
    [TestCase(1UL, 0xb456bcfc34c2cb2cUL)]
    [TestCase(0x0123456789abcdefUL, 0x87cbfbfe89022ceaUL)]
    [TestCase(ulong.MaxValue, 0x64b5720b4b825f21UL)]
    public void MurmurHash3Fmix64_MatchesTheReferenceFinaliser(ulong key, ulong expected)
        => Assert.That(KmerAnalyzer.MurmurHash3Fmix64(key), Is.EqualTo(expected));

    // F94: U+017F upper-cases to 'S' under the invariant culture; it is not a nucleotide code.
    [Test]
    public void KmaMapReads_NonAsciiLongS_IsNotReadAsS()
    {
        string template = "ATGGCTAGCAAGGAGCGTATCGACGTTCTGAACGGTGCCATTCTGGACAAGTAA";
        var reads = new[] { new MetagenomicsAnalyzer.KmaRead(template[..30] + "\u017f" + template[31..]) };

        Assert.That(() => MetagenomicsAnalyzer.KmaMapReads(new[] { ("t", template) }, reads),
            NUnit.Framework.Throws.ArgumentException);
        Assert.That(() => MetagenomicsAnalyzer.KmaMapReads(
                new[] { ("t", template[..30] + "\u017f" + template[31..]) },
                new[] { new MetagenomicsAnalyzer.KmaRead(template) }),
            NUnit.Framework.Throws.ArgumentException);
    }
}
