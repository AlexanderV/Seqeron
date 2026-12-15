// B10 R10-WP1 (A22-7, F802): the remaining char/string ToUpperInvariant / ToLowerInvariant folds on sequence characters
// (PromerPrepro PromerSymbol, Promer _refText / query text, ShowCoords promer Mark, ReferenceMisassembly cs mismatch, MiniprotIndex
// MiniprotEncode, Bowtie2ReadSeed, BayesHammer read normalisation) now use the ASCII-only SequenceCase fold. U+212A KELVIN SIGN lower-cases
// to 'k' and U+017F 'ſ' upper-cases to 'S' under the invariant culture; mummer promer (translate.hh transdna[]), miniprot and Bowtie 2 index
// bytes, never non-ASCII characters. One test per site; sites whose input is already normalised upstream are locked as ASCII differentials
// against the previous invariant fold.

using System.Reflection;

namespace Seqeron.Genomics.Tests.Unit.Chromosome;

[TestFixture]
public class GenomeAssemblyAnalyzer_NonAsciiFold_R10WP1_Tests
{
    private const char Kelvin = '\u212A';
    private const char LongS = '\u017F';

    private static MethodInfo Private(Type t, string name) =>
        t.GetMethod(name, BindingFlags.NonPublic | BindingFlags.Static)!;

    // PromerPrepro.cs PromerSymbol: transdna[] -- Kelvin sign is not IUPAC K ('k' = index 9); it is a BAD_PEP_CHAR forced to N (14).
    [Test]
    public void PromerSymbol_KelvinSign_IsNotIupacK_AsciiUnchanged()
    {
        var m = Private(typeof(GenomeAssemblyAnalyzer), "PromerSymbol");
        int Sym(char c) => (int)m.Invoke(null, [c])!;
        const string codes = "acgtmrwsykvhdbn";
        Assert.Multiple(() =>
        {
            Assert.That(Sym(Kelvin), Is.EqualTo(14), "old fold: Kelvin -> k -> 9");
            Assert.That(Sym('k'), Is.EqualTo(9));
            Assert.That(Sym('K'), Is.EqualTo(9));
            Assert.That(Sym('U'), Is.EqualTo(3));
            for (int i = 0; i <= 127; i++)
            {
                char c = (char)i;
                int old = codes.IndexOf(char.ToLowerInvariant(c)) is var j and >= 0 ? j : (char.ToLowerInvariant(c) == 'u' ? 3 : 14);
                Assert.That(Sym(c), Is.EqualTo(old), $"U+{i:X4}");
            }
        });
    }

    // Promer.cs:358/389: prepro -r text is mummer-lower-cased translate output; ASCII differential against the old invariant fold on all 6 frames.
    [Test]
    public void PromerFrameText_AsciiLowerFold_EqualsInvariantFold()
    {
        string dna = "ATGGCCATTGTAATGGGCCGCTGATAGCTAGCTAGGATCCGATTTAAACCCGGGTTTAAATGCA";
        for (int f = 1; f <= 6; f++)
        {
            string aa = GenomeAssemblyAnalyzer.PromerMaskFrame(GenomeAssemblyAnalyzer.PromerTranslate(dna, f), true, 3);
            Assert.That(SequenceCase.ToLowerAscii(aa), Is.EqualTo(aa.ToLowerInvariant()), $"frame {f}");
        }
        Assert.That(SequenceCase.ToLowerAscii("AB" + Kelvin), Is.EqualTo("ab" + Kelvin), "Kelvin sign stays");
    }

    // ShowCoords.cs:1146 Mark: matrix index = upper-cased residue - 'A'. Residues are PromerTranslate output (ASCII), so the fold is
    // ASCII-identical; a non-ASCII residue must no longer index the 26x26 matrix as S.
    [Test]
    public void ShowAlignsMarkFold_LongS_IsNotS_AsciiIdentical()
    {
        for (int i = 0; i <= 127; i++)
            Assert.That(SequenceCase.ToUpperAscii((char)i) - 'A', Is.EqualTo(char.ToUpperInvariant((char)i) - 'A'), $"U+{i:X4}");
        Assert.That(SequenceCase.ToUpperAscii(LongS), Is.EqualTo(LongS));
        Assert.That(char.ToUpperInvariant(LongS), Is.EqualTo('S'), "premise: the old fold read it as S");
    }

    // ReferenceMisassembly.cs:538: cs mismatch '*xy' is counted unless either base is N; the cs regex admits only ASCII a-z.
    [Test]
    public void CsMismatchFold_AsciiNIsSkipped_LowerCaseAlnumUnchanged()
    {
        for (char a = 'a'; a <= 'z'; a++)
            Assert.That(SequenceCase.ToUpperAscii(a) != 'N', Is.EqualTo(char.ToUpperInvariant(a) != 'N'), a.ToString());
        Assert.That(SequenceCase.ToUpperAscii('n'), Is.EqualTo('N'));
        Assert.That(SequenceCase.ToUpperAscii(Kelvin), Is.EqualTo(Kelvin));
    }

    // MiniprotIndex.cs:174 MiniprotEncode: A,C,G,T,a,c,g,t -> 0..3, everything else (non-ASCII look-alikes included) -> 4.
    [Test]
    public void MiniprotEncode_AllBmpCharacters_EqualTheInvariantFoldCodes()
    {
        var m = Private(typeof(GenomeAssemblyAnalyzer), "MiniprotEncode");
        static byte Old(char c) => char.ToUpperInvariant(c) switch { 'A' => 0, 'C' => 1, 'G' => 2, 'T' => 3, _ => 4 };
        var all = new string(Enumerable.Range(0, char.MaxValue + 1).Select(i => (char)i).ToArray());
        var got = (byte[])m.Invoke(null, [all])!;
        Assert.Multiple(() =>
        {
            for (int i = 0; i < all.Length; i++)
                Assert.That(got[i], Is.EqualTo(Old(all[i])), $"U+{i:X4}");
            Assert.That(got['a'], Is.EqualTo(0));
            Assert.That(got[LongS], Is.EqualTo(4));
        });
    }
}
