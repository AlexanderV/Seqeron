using NUnit.Framework;
using Seqeron.Mcp.Analysis.Tools;

namespace Seqeron.Mcp.Analysis.Tests;

/// <summary>
/// Tests for the <c>find_degenerate_motif</c> MCP tool.
/// Expected results derived from the IUPAC matching rules in MotifFinder.FindDegenerateMotif
/// (R = A/G, etc.), matched-sequence and score 1.0. NOT the wrapper's output.
/// </summary>
[TestFixture]
public class FindDegenerateMotifTests
{
    [Test]
    public void FindDegenerateMotif_Schema_ValidatesCorrectly()
    {
        Assert.DoesNotThrow(() => AnalysisTools.FindDegenerateMotif("AGGTAG", "RGG"));
        Assert.Throws<ArgumentException>(() => AnalysisTools.FindDegenerateMotif("", "RGG"));
        Assert.Throws<ArgumentException>(() => AnalysisTools.FindDegenerateMotif("AUGC", "RGG")); // U is not an IUPAC DNA code
        // Invalid IUPAC code in the pattern throws.
        Assert.Throws<ArgumentException>(() => AnalysisTools.FindDegenerateMotif("ACGT", "AZ"));
    }

    [Test]
    public void FindDegenerateMotif_Binding_InvokesSuccessfully()
    {
        // "AGGTAG", motif "RGG" (R = A/G): only position 0 "AGG" matches.
        var one = AnalysisTools.FindDegenerateMotif("AGGTAG", "RGG").Items;
        Assert.That(one, Has.Length.EqualTo(1));
        Assert.Multiple(() =>
        {
            Assert.That(one[0].Position, Is.EqualTo(0));
            Assert.That(one[0].MatchedSequence, Is.EqualTo("AGG"));
            Assert.That(one[0].Pattern, Is.EqualTo("RGG"));
            Assert.That(one[0].Score, Is.EqualTo(1.0).Within(1e-12));
        });

        // "ACG", motif "N" (any base): matches every position 0,1,2.
        var any = AnalysisTools.FindDegenerateMotif("ACG", "N").Items;
        Assert.That(any.Select(m => m.Position), Is.EqualTo(new[] { 0, 1, 2 }));
    }
}

/// <summary>
/// Review 2026-09 register R11 (B05): <c>find_degenerate_motif</c> accepts IUPAC-ambiguous sequences and
/// matches them with Biopython 1.89 <c>Bio.SeqUtils.nt_search</c>'s rule (regex built from the MOTIF's
/// <c>IUPACData.ambiguous_dna_values</c>; the sequence is literal, so a sequence N matches nothing, not even a
/// motif N). Expected values are nt_search output (oracle script recorded in B05.md F-entry), not the wrapper's.
/// </summary>
[TestFixture]
public class FindDegenerateMotifIupacSequenceTests
{
    private static int[] Positions(string sequence, string motif)
        => AnalysisTools.FindDegenerateMotif(sequence, motif).Items.Select(m => m.Position).ToArray();

    // nt_search(seq.upper(), motif.upper())[1:] — Biopython 1.89.
    [TestCase("nnnGAATTCnnnGGATCCNNN", "GAATTC", new[] { 3 })]          // the R11 repro (was "Invalid DNA sequence")
    [TestCase("ACNGT", "N", new[] { 0, 1, 3, 4 })]                       // sequence N is not matched by motif N
    [TestCase("nnnGAATTCnnnGGATCCNNN", "NNN", new[] { 3, 4, 5, 6, 12, 13, 14, 15 })]
    [TestCase("ACGRTTNACG", "RYN", new[] { 0, 7 })]                      // sequence R is not matched by motif R
    [TestCase("acgtNNacgt", "acgt", new[] { 0, 6 })]
    [TestCase("GATNNNNATC", "GATNNNNATC", new int[0])]                   // Bio.Restriction (BsaBI '.' regex) would match; nt_search does not
    [TestCase("AgTYSGYVKCAKABAA", "HG", new[] { 0 })]
    [TestCase("BVAATaTGGYVCCnGGSTCGBTTBCtGcGBMVGAYAKGAA", "DCg", new[] { 17, 26 })]
    public void IupacSequence_MatchesBiopythonNtSearch(string sequence, string motif, int[] expected)
    {
        Assert.That(Positions(sequence, motif), Is.EqualTo(expected));
    }

    [Test]
    public void IupacSequence_MatchedSequenceIsUpperCasedWindow()
    {
        var items = AnalysisTools.FindDegenerateMotif("nnnGAATTCnnn", "gaattc").Items;
        Assert.That(items, Has.Length.EqualTo(1));
        Assert.Multiple(() =>
        {
            Assert.That(items[0].Position, Is.EqualTo(3));
            Assert.That(items[0].MatchedSequence, Is.EqualTo("GAATTC"));
            Assert.That(items[0].Pattern, Is.EqualTo("GAATTC"));
            Assert.That(items[0].Score, Is.EqualTo(1.0));
        });
    }

    [TestCase("ACGU", 3, 'U')]       // U is RNA, not an IUPAC DNA code
    [TestCase("AC-GT", 2, '-')]      // gaps are not IUPAC DNA codes
    [TestCase("ACXGT", 2, 'X')]      // X is not in ambiguous_dna_letters
    [TestCase("AC GT", 2, ' ')]
    public void NonIupacSequenceCharacter_StillThrows_WithSymbolAndPosition(string sequence, int index, char symbol)
    {
        var ex = Assert.Throws<ArgumentException>(() => AnalysisTools.FindDegenerateMotif(sequence, "N"));
        Assert.That(ex!.Message, Does.StartWith($"Invalid IUPAC DNA symbol '{symbol}' at position {index}"));
        Assert.That(ex.ParamName, Is.EqualTo("sequence"));
    }

    /// <summary>
    /// 5000 LCG-generated (sequence over ACGT + 11 ambiguity codes, mixed case, length 0..40; motif length 1..6)
    /// cases; Biopython 1.89 nt_search(seq.upper(), motif.upper()) gives 7136 positions in 1684 non-empty results,
    /// SHA-256 over "p1,p2,...;" per case = cda6dab6...9939. Empty sequences are skipped by the tool's
    /// non-empty precondition, so they are hashed as the empty result nt_search returns.
    /// </summary>
    [Test]
    public void RandomIupacCases_MatchBiopythonNtSearchDigest()
    {
        const string seqAlphabet = "ACGTACGTACGTACGTRYSWKMBDHVNacgtn";
        const string patAlphabet = "ACGTRYSWKMBDHVNacgtn";
        ulong x = 20261222UL;
        int Next(int n)
        {
            x = unchecked(x * 6364136223846793005UL + 1442695040888963407UL);
            return (int)((x >> 33) % (ulong)n);
        }

        using var sha = System.Security.Cryptography.SHA256.Create();
        var buffer = new System.Text.StringBuilder();
        int total = 0, nonEmpty = 0;
        for (int c = 0; c < 5000; c++)
        {
            int sl = Next(41), pl = 1 + Next(6);
            var seq = new string(Enumerable.Range(0, sl).Select(_ => seqAlphabet[Next(seqAlphabet.Length)]).ToArray());
            var pat = new string(Enumerable.Range(0, pl).Select(_ => patAlphabet[Next(patAlphabet.Length)]).ToArray());
            int[] pos = seq.Length == 0 ? [] : Positions(seq, pat);
            total += pos.Length;
            if (pos.Length > 0) nonEmpty++;
            buffer.Append(string.Join(",", pos)).Append(';');
        }

        var digest = Convert.ToHexString(sha.ComputeHash(System.Text.Encoding.ASCII.GetBytes(buffer.ToString()))).ToLowerInvariant();
        Assert.Multiple(() =>
        {
            Assert.That(total, Is.EqualTo(7136));
            Assert.That(nonEmpty, Is.EqualTo(1684));
            Assert.That(digest, Is.EqualTo("cda6dab65ca3963edc7a81b709194ddc548f1a5be0bf5e198d2ef6c5236b9939"));
        });
    }

    /// <summary>Pure-ACGT input: the tool's output is identical to the pre-R11 DnaSequence path (differential).</summary>
    [Test]
    public void PureAcgtInput_IdenticalToDnaSequenceOverload()
    {
        var rng = new Random(11);
        const string bases = "ACGTacgt";
        const string codes = "ACGTRYSWKMBDHVNacgtn";
        for (int c = 0; c < 2000; c++)
        {
            var seq = new string(Enumerable.Range(0, 1 + rng.Next(60)).Select(_ => bases[rng.Next(bases.Length)]).ToArray());
            var pat = new string(Enumerable.Range(0, 1 + rng.Next(6)).Select(_ => codes[rng.Next(codes.Length)]).ToArray());
            var expected = global::Seqeron.Genomics.Analysis.MotifFinder
                .FindDegenerateMotif(new global::Seqeron.Genomics.Core.DnaSequence(seq), pat)
                .Select(m => (m.Position, m.MatchedSequence, m.Pattern, m.Score)).ToArray();
            var actual = AnalysisTools.FindDegenerateMotif(seq, pat).Items
                .Select(m => (m.Position, m.MatchedSequence, m.Pattern, m.Score)).ToArray();
            Assert.That(actual, Is.EqualTo(expected), $"{seq} / {pat}");
        }
    }
}
