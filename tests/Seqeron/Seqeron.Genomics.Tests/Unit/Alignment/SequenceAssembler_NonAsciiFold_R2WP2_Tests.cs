// B10 R2-WP2 (A19-11, F273): char.ToUpperInvariant / ToLowerInvariant on sequence characters were replaced by the canonical ASCII-only
// SequenceCase.ToUpperAscii / ToLowerAscii. U+017F 'ſ' upper-cases to 'S' and U+212A KELVIN SIGN lower-cases to 'k' under the invariant
// culture; EMBOSS / ABySS / BLAST compare residue characters exactly, so a non-ASCII character is an unknown residue, never S or K.
// One test per site (OverlapAlignment x4, ProteinAligner x2, GappedOverlapConsensus, Quake decode); Chromosome sites are in
// GenomeAssemblyAnalyzer_NonAsciiFold_R2WP2_Tests.

namespace Seqeron.Genomics.Tests.Unit.Alignment;

[TestFixture]
public class SequenceAssembler_NonAsciiFold_R2WP2_Tests
{
    private const char LongS = 'ſ';
    private const char Kelvin = 'K';

    // OverlapAlignment.cs:223 IupacMask -- ASCII-only: S = {C,G} = 6, K = {G,T} = 12; the non-ASCII look-alikes are not IUPAC symbols.
    [Test]
    public void IupacMask_NonAsciiLookAlikes_AreNotIupacSymbols()
    {
        Assert.Multiple(() =>
        {
            Assert.That(OverlapAlignment.IupacMask('s'), Is.EqualTo(6));
            Assert.That(OverlapAlignment.IupacMask(LongS), Is.EqualTo(0), "old fold: 'ſ' -> 'S' -> 6");
            Assert.That(OverlapAlignment.IupacMask('k'), Is.EqualTo(12));
            Assert.That(OverlapAlignment.IupacMask(Kelvin), Is.EqualTo(0));
        });
    }

    // OverlapAlignment.cs:237 AreCompatible -- ABySS isMatch: equal ignoring ASCII case; 'ſ' vs 'S' must not match.
    [Test]
    public void AreCompatible_LongSVersusS_IsFalse_AsciiCaseStillMatches()
    {
        Assert.Multiple(() =>
        {
            Assert.That(OverlapAlignment.AreCompatible('S', LongS), Is.False);
            Assert.That(OverlapAlignment.AreCompatible(LongS, 'S'), Is.False);
            Assert.That(OverlapAlignment.AreCompatible('s', 'S'), Is.True);
        });
    }

    // OverlapAlignment.cs:269-270 EdnaFullScore -- EMBOSS EDNAFULL S/S = -1; 'ſ' is outside the matrix and scores the minimum -4.
    [Test]
    public void EdnaFullScore_LongS_IsOutsideMatrix()
    {
        Assert.Multiple(() =>
        {
            Assert.That(OverlapAlignment.EdnaFullScore('s', 'S'), Is.EqualTo(-1));
            Assert.That(OverlapAlignment.EdnaFullScore(LongS, 'S'), Is.EqualTo(-4));
            Assert.That(OverlapAlignment.EdnaFullScore('S', LongS), Is.EqualTo(-4));
        });
    }

    // ProteinAligner.cs:146 identity count: an 'ſ' column is an unknown residue (X), not an identity with S.
    // W x4 + X/S + W x4: the mismatch column is inside the best local alignment (8 x 11 - 1 > 44); identities 8 (control 's': 9).
    [Test]
    public void LocalAlignAffine_LongSAgainstS_IsNotAnIdentity()
    {
        var withLongS = ProteinAligner.LocalAlignAffine("WWWW" + LongS + "WWWW", "WWWWSWWWW");
        var control = ProteinAligner.LocalAlignAffine("WWWWsWWWW", "WWWWSWWWW");

        Assert.Multiple(() =>
        {
            Assert.That(withLongS.Columns, Is.EqualTo(9));
            Assert.That(withLongS.Identities, Is.EqualTo(8));
            Assert.That(control.Identities, Is.EqualTo(9));
        });
    }

    // ProteinAligner.cs:74 BuildIndex lower-case labels: ASCII lower-case of every label still scores like its upper-case.
    [Test]
    public void Score_LowerCaseResidues_StillIndexed_NonAsciiIsX()
    {
        Assert.Multiple(() =>
        {
            Assert.That(ProteinAligner.Score('w', 'W'), Is.EqualTo(11));
            Assert.That(ProteinAligner.Score(LongS, 'S'), Is.EqualTo(ProteinAligner.Score('X', 'S')));
        });
    }

    // GappedOverlap.cs:204-213 consensus: S vs 'ſ' is a mismatch with an unknown symbol -> N (old fold: both 'S' -> "ASA");
    // a gap column keeps the base, lower-cased by ASCII rules only (the Kelvin sign is not turned into 'k').
    [Test]
    public void GappedOverlapConsensus_NonAsciiLookAlikes_AreNotFolded()
    {
        Assert.Multiple(() =>
        {
            Assert.That(SequenceAssembler.GappedOverlapConsensus("ASA", "A" + LongS + "A"), Is.EqualTo("ANA"));
            Assert.That(SequenceAssembler.GappedOverlapConsensus("-", Kelvin.ToString()), Is.EqualTo(Kelvin.ToString()));
            Assert.That(SequenceAssembler.GappedOverlapConsensus("-", "K"), Is.EqualTo("k"));
            Assert.That(SequenceAssembler.GappedOverlapConsensus("AsA", "ASA"), Is.EqualTo("AsA"), "lower-case is per column");
        });
    }

    // Quake.cs:103 read decoding: ASCII upper-casing only. QualitySequence does not validate the alphabet, so 'ſ' reaches the k-mer table as
    // itself (old fold: 'S'); Quake's reverse complement writes N for any non-ACGT symbol, so the windows of "ACſT" (k = 2) are
    // AC (rc GT), Cſ (rc NG), ſT (rc AN) -> canonical keys AC, AN, Cſ (old fold: AC, AN, CS).
    [Test]
    public void CountQmers_LongSInRead_IsNotFoldedToS_LowerCaseAcgtAccepted()
    {
        var counts = SequenceAssembler.CountQmers(new[] { "AC" + LongS + "T" }, new[] { "IIII" }, 2);
        var lower = SequenceAssembler.CountQmers(new[] { "acgt" }, new[] { "IIII" }, 2);

        Assert.Multiple(() =>
        {
            Assert.That(counts.Keys.OrderBy(x => x, StringComparer.Ordinal), Is.EqualTo(new[] { "AC", "AN", "C" + LongS }));
            Assert.That(lower.Keys.OrderBy(x => x, StringComparer.Ordinal), Is.EqualTo(new[] { "AC", "CG" }));
        });
    }
}
