// SPDX-License-Identifier: GPL-2.0-or-later
// Tests of the port of EMBOSS 6.6.0 (the GNU General Public License, version 2 or later).
// Part of Seqeron.Genomics.Emboss.SequenceFormats, licensed under the GNU General Public License, version 2 or (at your option) any later version (see LICENSE in the project directory).
// This file is NOT covered by the MIT licence of the other Seqeron assemblies.
// (B05 test of master, moved here by the B09 merge of origin/master: EMBOSS cons now lives in EmbossConsensus of this assembly;
// the expected length is that of the rows as the EMBOSS reader keeps them, see the comment in the test.)
namespace Seqeron.Genomics.Tests.Fuzzing;

/// <summary>
/// Heavy-tier fuzz test for the B05 reopened pass (docs/Validation/review-2026-09/B05.md F36, F37, B05-R1/R2/R3): random rows -
/// ACGT, lower case, IUPAC codes, N, U, gaps, punctuation, control characters, non-ASCII letters incl. the invariant-fold
/// look-alikes U+017F / U+212A / U+0131 / U+0130, surrogates - fed to
/// <see cref="EmbossConsensus.GenerateEmbossConsensus(IEnumerable{string}, bool, ConsensusResidueType, float?, int, float?, IReadOnlyList{float}?)"/>
/// must either give a well-formed result or throw a documented exception (ArgumentException and subtypes). Fixed seed.
/// </summary>
[TestFixture]
[Category("Fuzzing")]
[Category("Matching")]
public class B05ReopenedEmbossConsensusFuzzTests
{
    private const string Pool = "ACGTACGTACGTacgtNnRYSWKMBDHVrysw-.~*?UuXx \t\0|1\u017F\u212A\u0131\u0130\u00E9\u03B1\uD800\uDC00\uFFFF";

    private static string RandomString(Random rng, int length, string pool) =>
        new(Enumerable.Range(0, length).Select(_ => pool[rng.Next(pool.Length)]).ToArray());

    [Test]
    public void GenerateEmbossConsensus_RandomRows_OnlyDocumentedExceptions()
    {
        var rng = new Random(37_004);
        int ok = 0;
        for (int trial = 0; trial < 3000; trial++)
        {
            int nseqs = rng.Next(0, 7);
            bool pad = rng.Next(2) == 0;
            int len = rng.Next(0, 25);
            string pool = rng.Next(3) == 0 ? Pool : "ACGTNacgtn-.~*?ARNDCQEGHILKMFPSTWYVBZXJOU";
            var rows = Enumerable.Range(0, nseqs)
                .Select(_ => RandomString(rng, pad && rng.Next(2) == 0 ? rng.Next(0, len + 1) : len, pool)).ToList();
            if (nseqs > 0 && rng.Next(40) == 0) rows[rng.Next(nseqs)] = null!;
            var type = (ConsensusResidueType)rng.Next(-1, 4);
            float? plurality = rng.Next(6) switch { 0 => null, 1 => float.NaN, 2 => float.PositiveInfinity, _ => rng.Next(-2, 8) };
            float? setcase = rng.Next(6) switch { 0 => null, 1 => float.NaN, _ => rng.Next(-2, 8) };
            int identity = rng.Next(-1, 5);
            IReadOnlyList<float>? weights = rng.Next(3) switch
            {
                0 => null,
                1 => Enumerable.Range(0, nseqs).Select(_ => (float)rng.Next(0, 4)).ToArray(),
                _ => Enumerable.Range(0, rng.Next(0, 8)).Select(_ => rng.Next(5) == 0 ? float.NaN : (float)rng.NextDouble() * 3 - 0.5f).ToArray(),
            };
            try
            {
                string cons = EmbossConsensus.GenerateEmbossConsensus(rows, pad, type, plurality, identity, setcase, weights);
                ok++;
                // The consensus has one symbol per column of the longest row AS THE EMBOSS READER KEEPS IT (ajSeqRead: digits,
                // blanks and control characters vanish, so a raw string of 15 characters can be a row of 12); the MIT copy of
                // master's test compared with the raw length, because its rows were not read through that reader.
                int expectedLen = rows.Count == 0 ? 0 : EmbossConsensus.ReadEmbossRows(rows.ToList()).Max(r => r.Length);
                Assert.That(cons.Length, Is.EqualTo(expectedLen));
                Assert.That(cons.All(c => c < 128), Is.True, "consensus symbols are ASCII");
            }
            catch (ArgumentException)
            {
            }
        }
        Assert.That(ok, Is.GreaterThan(100));
    }
}
