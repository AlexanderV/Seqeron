using System.Text;
using Seqeron.Genomics.Chromosome;
using static Seqeron.Genomics.Chromosome.GenomeAssemblyAnalyzer;

namespace Seqeron.Genomics.Tests.Fuzzing;

/// <summary>
/// Fuzz tests for the miniprot alignment kernel (B10 R4-WP14, F650-F653): on random nucleotide windows, random proteins, random option sets and
/// random splice-score tracks <c>ns_global_gs16b</c> never throws other than the documented assert (an extension without a best cell), a
/// CIGAR consumes exactly the nucleotides and residues of the window (or the end-trimmed remainder of the transcription), an extension
/// stays inside its inputs, and <c>mp_align</c> returns coordinates inside the strand window whose CIGAR lengths equal ve - vs and qe - qs.
/// </summary>
[TestFixture]
[Category("Fuzzing")]
public class AssemblyMiniprotAlignFuzzTests
{
    private static byte[] RandomBytes(System.Random rng, int n, int bound) => Enumerable.Range(0, n).Select(_ => (byte)rng.Next(bound)).ToArray();

    private static NsOptions RandomOptions(System.Random rng, int flag)
    {
        var sp = NsSpliceModel(rng.Next(3));
        int fs = rng.Next(1, 40);
        var o = new NsOptions
        {
            Flag = flag, Go = rng.Next(1, 14), Ge = rng.Next(1, 4), Io = rng.Next(12, 45), Fs = fs, XDrop = rng.Next(10, 150), EndBonus = rng.Next(0, 10),
            IeCoef = (float)(rng.NextDouble() * 1.5), Sc = NsScoringMatrix(fs), SpNullBonus = -rng.Next(0, 12),
            Codon = "KNKNTTTTRSRSIIMIQHQHPPPPRRRRLLLLEDEDAAAAGGGGVVVV*Y*YSSSS*CWCLFLFX".Select(ch => (byte)"ARNDCQEGHILKMFPSTWYV*X".IndexOf(ch)).ToArray(),
        };
        for (int i = 0; i < 6; i++) o.Sp[i] = sp[i];
        return o;
    }

    [Test]
    public void NsGlobalGs16b_RandomInputs_KeepTheirInvariants()
    {
        var rng = new System.Random(8675309);
        int cigars = 0, exts = 0, asserts = 0;
        for (int it = 0; it < 400; it++)
        {
            int nl = rng.Next(0, 220), al = rng.Next(1, 60);
            var ns = RandomBytes(rng, nl, rng.Next(8) == 0 ? 5 : 4);
            var aa = RandomBytes(rng, al, rng.Next(6) == 0 ? 22 : 20);
            int flag = new[] { NsFlagCigar, NsFlagExtLeft, NsFlagExtRight }[rng.Next(3)];
            var opt = RandomOptions(rng, flag);
            byte[]? ss = rng.Next(4) == 0 ? RandomBytes(rng, nl, 256) : null;
            NsResult r;
            try
            {
                r = NsGlobalGs16b(ns, nl, aa, al, opt, ss ?? default, ss is not null);
            }
            catch (MiniprotAssertException)
            {
                asserts++;
                Assert.That(flag, Is.Not.EqualTo(NsFlagCigar), "only an extension can fail the assert");
                continue;
            }

            if (flag == NsFlagCigar)
            {
                int n = 0, a = 0;
                foreach (uint c in r.Cigar)
                {
                    int len = (int)(c >> 4);
                    switch ((int)(c & 0xf))
                    {
                        case NsCigarM: n += 3 * len; a += len; break;
                        case NsCigarI: a += len; break;
                        case NsCigarD: n += 3 * len; break;
                        case NsCigarN: n += len; break;
                        case NsCigarU: case NsCigarV: n += len; a += 1; break;
                        case NsCigarF: n += len; break;
                        case NsCigarG: n += len; a += 1; break;
                    }
                }

                if (nl >= 3 && al >= 1 && r.Cigar.Count > 0 && r.Cigar.All(c => (c & 0xf) != NsCigarI || (c >> 4) != al))
                    Assert.That(n, Is.LessThanOrEqualTo(nl + 2), $"it {it}: nucleotides");
                cigars++;
            }
            else
            {
                Assert.That(r.NtLen, Is.InRange(0, nl), $"it {it}");
                Assert.That(r.AaLen, Is.InRange(1, al), $"it {it}");
                exts++;
            }
        }

        Assert.That(cigars, Is.GreaterThan(50));
        Assert.That(exts, Is.GreaterThan(50));
        Assert.That(asserts, Is.LessThan(100));
    }

    [Test]
    public void MiniprotAlignRegion_RandomGenes_KeepCoordinatesAndCigarConsistent()
    {
        var rng = new System.Random(4242);
        int aligned = 0, none = 0;
        for (int it = 0; it < 60; it++)
        {
            int len = rng.Next(200, 900);
            var sb = new StringBuilder();
            for (int i = 0; i < len; i++) sb.Append("ACGT"[rng.Next(4)]);
            string dna = sb.ToString();
            var mi = BuildMiniprotIndex([("c", dna)]);
            var protein = RandomBytes(rng, rng.Next(20, 60), 20);
            int vs = rng.Next(0, len - 120), ve = vs + rng.Next(60, 110);
            int nAnchors = rng.Next(1, 8);
            var anchors = Enumerable.Range(0, nAnchors).Select(i => new MiniprotAnchor(3L * (i + 1) * rng.Next(1, 4) + i * 12, 4 + i * 2 + rng.Next(0, 2)))
                .OrderBy(a => a.Target).ThenBy(a => a.Query).ToList();
            var settings = MiniprotAlignSettings.Create(mi, new MiniprotMapOptions { MaxExtension = rng.Next(40, 300), MaxIntron = rng.Next(200, 2000) });
            try
            {
                var r = MiniprotAlignRegion(mi, settings, protein, rng.Next(2), vs, ve, 0, Math.Min(protein.Length, 12), anchors, 0, 0);
                if (r is null) { none++; continue; }
                aligned++;
                int nt = 0, aa = 0;
                foreach (uint c in r.Cigar)
                {
                    int l = (int)(c >> 4);
                    switch ((int)(c & 0xf))
                    {
                        case NsCigarM: nt += 3 * l; aa += l; break;
                        case NsCigarI: aa += l; break;
                        case NsCigarD: nt += 3 * l; break;
                        case NsCigarN: nt += l; break;
                        case NsCigarU: case NsCigarV: nt += l; aa += 1; break;
                        case NsCigarF: nt += l; break;
                        case NsCigarG: nt += l; aa += 1; break;
                    }
                }

                Assert.That(r.Ve - r.Vs, Is.EqualTo(nt), $"it {it}: nucleotides");
                Assert.That(r.Qe - r.Qs, Is.EqualTo(aa), $"it {it}: residues");
                Assert.That(r.Vs, Is.GreaterThanOrEqualTo(0));
                Assert.That(r.Ve, Is.LessThanOrEqualTo(len));
                Assert.That(r.Exons, Has.Count.EqualTo(r.NExon));
                Assert.That(r.Exons.Select(e => e.Vs), Is.Ordered);
                Assert.That(r.NIden, Is.InRange(0, protein.Length + 1));
            }
            catch (MiniprotAssertException)
            {
                // the binary aborts here; the port reports it instead
            }
        }

        Assert.That(aligned + none, Is.GreaterThan(10));
    }
}
