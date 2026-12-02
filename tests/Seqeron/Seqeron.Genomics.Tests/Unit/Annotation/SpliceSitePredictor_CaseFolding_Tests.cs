using System.Globalization;
using Seqeron.Genomics.Annotation;
using NUnit.Framework;

namespace Seqeron.Genomics.Tests;

/// <summary>
/// Differential regression (review 2026-09 B11 R2-2): sequence normalisation goes through the canonical
/// ASCII-only <c>SequenceCase</c>, so a non-ASCII character whose Unicode case mapping lands on an ASCII letter
/// (U+0131 'ı' → 'I', U+017F 'ſ' → 'S', U+212A Kelvin sign, U+0130 'İ') is an unknown character exactly like '?'
/// and never reads as a nucleotide / IUPAC code.
/// </summary>
[TestFixture]
public class SpliceSitePredictor_CaseFolding_Tests
{
    private const string Exon = "CAGGAAGCCACAGGCAAGGCTGCA";
    private const string Intron = "GTAAGTATTTTCCCCTTTTTTTTTTTTTTTTTTCTTCCCCCAAAAAAACCCCCCCCTTTTTTTTTTCAG";
    private const string Tail = "GTCCTGGAGGAAGTCCTGAAGAACTGA";

    private const string Gene = Exon + Intron + Tail;

    private static string Run(Func<string> f)
    {
        try { return f(); }
        catch (Exception e) { return e.GetType().Name; }
    }

    private static string Snapshot(string s)
    {
        string F(double d) => d.ToString("R", CultureInfo.InvariantCulture);
        string donors = string.Join(";", SpliceSitePredictor.FindDonorSites(s, 0.0).Select(x => $"{x.Position}:{x.Type}:{F(x.Score)}"));
        string acceptors = string.Join(";", SpliceSitePredictor.FindAcceptorSites(s, 0.0).Select(x => $"{x.Position}:{x.Type}:{F(x.Score)}"));
        string introns = string.Join(";", SpliceSitePredictor.PredictIntrons(s).Select(x => $"{x.Start}-{x.End}:{F(x.Score)}"));
        string alt = string.Join(";", SpliceSitePredictor.DetectAlternativeSplicing(s).Select(x => $"{x.Type}:{x.Position}"));
        return string.Join("|", donors, acceptors, introns, alt);
    }

    [TestCase('ı')] // dotless i
    [TestCase('ſ')] // long s
    [TestCase('K')] // Kelvin sign
    [TestCase('İ')] // capital I with dot above
    public void NonAsciiCaseFoldingCharacter_IsTreatedLikeAnyUnknownCharacter(char c)
    {
        for (int pos = 0; pos < Gene.Length; pos += 7)
        {
            string withUnicode = Gene.Remove(pos, 1).Insert(pos, c.ToString());
            string withQuestion = Gene.Remove(pos, 1).Insert(pos, "?");
            Assert.That(Run(() => Snapshot(withUnicode)), Is.EqualTo(Run(() => Snapshot(withQuestion))),
                $"U+{(int)c:X4} at {pos}");
        }
    }

    [Test]
    public void AsciiCaseAndTU_AreStillNormalised()
    {
        Assert.That(Snapshot(Gene.ToLowerInvariant()), Is.EqualTo(Snapshot(Gene)));
        Assert.That(Snapshot(Gene.Replace('T', 'U')), Is.EqualTo(Snapshot(Gene)));
    }
}
