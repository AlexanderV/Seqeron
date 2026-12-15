// B10 R10-WP1 (A22-7, F802): Bowtie2ReadSeed (Bowtie2Heuristic.cs:191) and BayesHammer read normalisation (BayesHammer.cs:907) fold with the
// ASCII-only SequenceCase. A non-ASCII look-alike (U+017F 'ſ' -> 'S' under the invariant fold) is an unknown base, exactly like N.

namespace Seqeron.Genomics.Tests.Unit.Alignment;

[TestFixture]
public class SequenceAssembler_NonAsciiFold_R10WP1_Tests
{
    [Test]
    public void Bowtie2ReadSeed_LowerCaseEqualsUpper_NonAsciiEqualsN()
    {
        Assert.Multiple(() =>
        {
            Assert.That(SequenceAssembler.Bowtie2ReadSeed("r", "acgtacgt"), Is.EqualTo(SequenceAssembler.Bowtie2ReadSeed("r", "ACGTACGT")));
            Assert.That(SequenceAssembler.Bowtie2ReadSeed("r", "ACGT\u017FCGT"), Is.EqualTo(SequenceAssembler.Bowtie2ReadSeed("r", "ACGTNCGT")));
            Assert.That(SequenceAssembler.Bowtie2ReadSeed("r", "ACGT\u212ACGT"), Is.EqualTo(SequenceAssembler.Bowtie2ReadSeed("r", "ACGTNCGT")));
        });
    }

    [Test]
    public void BayesHammer_LowerCaseAndNonAsciiReads_NormaliseAsUpperAndN()
    {
        var o = new BayesHammerOptions();
        var lower = SequenceAssembler.CorrectReadsBayesHammer(["acgtacgtacgtacgtacgtacgtacgtacgt"], null, o);
        var upper = SequenceAssembler.CorrectReadsBayesHammer(["ACGTACGTACGTACGTACGTACGTACGTACGT"], null, o);
        var odd = SequenceAssembler.CorrectReadsBayesHammer(["ACGT\u017FCGTACGTACGTACGTACGTACGTACGT"], null, o);
        var withN = SequenceAssembler.CorrectReadsBayesHammer(["ACGTNCGTACGTACGTACGTACGTACGTACGT"], null, o);
        Assert.Multiple(() =>
        {
            Assert.That(upper.GetAllReads(), Is.Not.Empty);
            Assert.That(lower.GetAllReads(), Is.EqualTo(upper.GetAllReads()));
            Assert.That(odd.GetAllReads(), Is.EqualTo(withN.GetAllReads()));
        });
    }
}
