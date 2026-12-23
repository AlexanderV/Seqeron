using Seqeron.Genomics.Annotation;
using NUnit.Framework;
using static Seqeron.Genomics.Annotation.VariantAnnotator;

namespace Seqeron.Genomics.Tests.Unit.Annotation;

/// <summary>
/// Incomplete CDS (GFF3 phase, cds_start_NF / cds_end_NF) and inconsistent CDS bounds. Expected values are the
/// output of Ensembl VEP release/115 (<c>--gff --fasta --tab</c>) for the same models and variants.
/// </summary>
[TestFixture]
[Category("Annotation")]
public class VariantAnnotator_CdsPhase_Tests
{
    // Exons 11-20 and 31-40.
    private const string Plus = "CCCCCCCCCCAGCTGAACGTGTAAGTCCAGATGGCTAAGGCCCCCCCCCC";
    private const string Atg = "CCCCCCCCCCATGGCTGAACGTAAGTCCAGATGGCTAAGGCCCCCCCCCC";

    private static readonly (int, int)[] Exons = [(11, 20), (31, 40)];

    private static Transcript Model(char strand, int cdsStart, int cdsEnd, int phase = 0, bool startNotFound = false) =>
        new("T", "G", "N", "1", 11, 40, strand, Exons, [], cdsStart, cdsEnd)
        {
            CdsPhase = phase,
            CdsStartNotFound = startNotFound
        };

    private static string Reverse(string s) =>
        new(s.Reverse().Select(c => c switch { 'A' => 'T', 'C' => 'G', 'G' => 'C', _ => 'A' }).ToArray());

    private static FunctionalImpact Predict(Transcript transcript, string reference, int position, string refAllele, string alt) =>
        PredictFunctionalImpact(
            new VariantAnnotator.Variant("1", position, refAllele, alt, ClassifyVariant(refAllele, alt)), transcript, reference);

    [TestCase(1, 11, "A", "G", "coding_sequence_variant", 3, 1, "X", "nnA/nnG")]
    [TestCase(1, 12, "G", "A", "missense_variant", 4, 2, "A/T", "Gct/Act")]
    [TestCase(1, 14, "T", "C", "synonymous_variant", 6, 2, "A", "gcT/gcC")]
    [TestCase(1, 14, "TG", "T", "frameshift_variant", 7, 3, "E/X", "Gaa/aa")]
    [TestCase(1, 31, "A", "G", "missense_variant,splice_region_variant", 13, 5, "M/V", "Atg/Gtg")]
    [TestCase(2, 12, "G", "A", "coding_sequence_variant", 3, 1, "X", "naG/naA")]
    [TestCase(2, 13, "C", "T", "synonymous_variant", 4, 2, "L", "Ctg/Ttg")]
    public void PlusStrandPhase_PadsTheFirstCodonAsVep(int phase, int position, string refAllele, string alt,
        string terms, int cds, int protein, string aminoAcids, string codons)
    {
        var impact = Predict(Model('+', 11, 38, phase, true), Plus, position, refAllele, alt);

        Assert.Multiple(() =>
        {
            Assert.That(string.Join(",", impact.Consequences.Select(So)), Is.EqualTo(terms));
            Assert.That(impact.CdsPosition, Is.EqualTo(cds));
            Assert.That(impact.ProteinPosition, Is.EqualTo(protein));
            Assert.That(impact.AminoAcids, Is.EqualTo(aminoAcids));
            Assert.That(impact.Codons, Is.EqualTo(codons));
        });
    }

    [TestCase(40, "T", "C", 3, 1, "nnA/nnG")]
    [TestCase(37, "A", "G", 6, 2, "gcT/gcC")]
    public void MinusStrandPhase_PadsTheFivePrimeEnd(int position, string refAllele, string alt,
        int cds, int protein, string codons)
    {
        var impact = Predict(Model('-', 13, 40, 1, true), Reverse(Plus), position, refAllele, alt);

        Assert.Multiple(() =>
        {
            Assert.That(impact.CdsPosition, Is.EqualTo(cds));
            Assert.That(impact.ProteinPosition, Is.EqualTo(protein));
            Assert.That(impact.Codons, Is.EqualTo(codons));
        });
    }

    [TestCase(false, ConsequenceType.StartLost)]
    [TestCase(true, ConsequenceType.MissenseVariant)]
    public void CdsStartNotFound_SuppressesStartLost(bool notFound, ConsequenceType expected)
    {
        var impact = Predict(Model('+', 11, 38, startNotFound: notFound), Atg, 12, "T", "C");

        Assert.That(impact.Consequences, Is.EqualTo(new[] { expected }));
    }

    // Position 25 is intronic: such bounds used to turn the transcript non-coding without notice.
    [TestCase(25, 38)]
    [TestCase(11, 25)]
    [TestCase(38, 11)]
    public void CdsBoundOutsideTheExons_Throws(int cdsStart, int cdsEnd)
    {
        var transcript = Model('+', cdsStart, cdsEnd);

        Assert.Throws<ArgumentException>(() => Predict(transcript, Plus, 12, "G", "A"));
    }

    [Test]
    public void OneCdsBoundOnly_OrInvalidPhase_OrInconsistentCodingExons_Throws()
    {
        var half = new Transcript("T", "G", "N", "1", 11, 40, '+', Exons, [], 11, null);
        var badPhase = Model('+', 11, 38, 3);
        var badCodingExons = new Transcript("T", "G", "N", "1", 11, 40, '+', Exons, [(11, 20), (31, 40)], 11, 38);

        Assert.Multiple(() =>
        {
            Assert.Throws<ArgumentException>(() => Predict(half, Plus, 12, "G", "A"));
            Assert.Throws<ArgumentException>(() => Predict(badPhase, Plus, 12, "G", "A"));
            Assert.Throws<ArgumentException>(() => Predict(badCodingExons, Plus, 12, "G", "A"));
        });
    }

    // PVS1 reads the messenger in the annotated frame: a stop in the last exon of a phase-1 CDS is not NMD.
    [Test]
    public void AssessPvs1_IncompleteFivePrimeEnd_ReadsInAnnotatedFrame()
    {
        // Phase 1: the codons are nnA GCT GAA CG..; G15T makes GAA into TAA.
        var transcript = Model('+', 11, 40, 1, true);
        var synonymous = AssessPvs1(new VariantAnnotator.Variant("1", 14, "T", "C", VariantAnnotator.VariantType.SNV), transcript, Plus);
        var stop = AssessPvs1(new VariantAnnotator.Variant("1", 15, "G", "T", VariantAnnotator.VariantType.SNV), transcript, Plus);

        Assert.Multiple(() =>
        {
            Assert.That(synonymous.Strength, Is.Null);
            Assert.That(stop.Strength, Is.Not.Null);
            Assert.That(stop.NmdPredicted, Is.False);
        });
    }

    private static string So(ConsequenceType term) => string.Concat(term.ToString()
        .Select((c, i) => char.IsUpper(c) ? (i > 0 ? "_" : "") + char.ToLowerInvariant(c) : c.ToString()));
}
