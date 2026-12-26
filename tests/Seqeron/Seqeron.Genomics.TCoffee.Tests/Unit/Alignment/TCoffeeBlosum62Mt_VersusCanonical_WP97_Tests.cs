// SPDX-License-Identifier: GPL-2.0-or-later
// Part of the test project of Seqeron.Genomics.TCoffee (GNU General Public License, version 2 or (at your option) any later version); not covered by the MIT licence of the other Seqeron assemblies.
// B09 WP97 F388 (answer to B10-to-B09-requests item 5): the T-Coffee 13.41 vector blosum62mt (matrices.h; 23 letters abcdefghiklmnpqrstvwxyz, triangle of 276 cells) is the canonical
// SubstitutionMatrix.Blosum62 (EBLOSUM62) cell for cell, so TcMatrixTables.Blosum62Mt is derived from it instead of a second literal. The SHA-256 below is that of the 276 values of the former literal (the
// script transcription of matrices.h), so the derivation is pinned against the T-Coffee data and not against itself.

using System.Security.Cryptography;
using System.Text;
using NUnit.Framework;
using Seqeron.Genomics.Infrastructure;
using Seqeron.Genomics.TCoffee;

namespace Seqeron.Genomics.Tests.Unit.Alignment;

[TestFixture]
public class TCoffeeBlosum62Mt_VersusCanonical_WP97_Tests
{
    [Test]
    public void Blosum62Mt_EqualsCanonicalBlosum62_OnAll276Cells()
    {
        const string alphabet = "abcdefghiklmnpqrstvwxyz";
        var canonical = SubstitutionMatrix.Blosum62;
        Assert.That(TcMatrixTables.Blosum62Mt, Has.Length.EqualTo(276));
        for (int a = 0; a < alphabet.Length; a++)
            for (int b = 0; b <= a; b++)
                Assert.That(TcMatrixTables.Blosum62Mt[(a * a + a) / 2 + b],
                    Is.EqualTo(canonical.GetScore(char.ToUpperInvariant(alphabet[a]), char.ToUpperInvariant(alphabet[b]))), $"{alphabet[a]}{alphabet[b]}");
    }

    [Test]
    public void Blosum62Mt_IsTheTranscriptionOfMatricesH_ByHashOfTheFormerLiteral()
    {
        string hash = Convert.ToHexString(SHA256.HashData(Encoding.ASCII.GetBytes(string.Join(',', TcMatrixTables.Blosum62Mt)))).ToLowerInvariant();
        Assert.That(hash, Is.EqualTo("0bb0572cc6515cf2136bf5dc732c69ad473fbdd377224e73e9b5af546a1c2760"));
    }
}
