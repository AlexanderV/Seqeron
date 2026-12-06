// B09 WP97 F388 (answer to B10-to-B09-requests item 5): every BLOSUM62 table in the MIT assemblies compared cell by cell with the canonical
// SubstitutionMatrix.Blosum62 (EBLOSUM62 = Biopython BLOSUM62, Infrastructure). The copies that are byte-equal on their own alphabet were replaced by a derivation from the canonical
// matrix (no second literal): ProteinAligner (24 x 24), MafftDashBlosum (22 x 22), the MUSCLE guide-distance table (20 x 20), MiniprotNasw (22 x 22, its own letter order), the MUMmer promer BLOSUM45 / BLOSUM62 (26 x 26: the 23 NCBI letters are canonical, J and U read as X, O as the stop with O/O = 4 as in sw_alignscore.hh).
// The promer BLOSUM80 stays a literal: it is not the canonical BLOSUM80 (NCBI 1/2-bit units vs the registry's matrix, 562 cells differ), so there is nothing byte-equal to reuse.
// MHCflurry's table (amino_acid.py BLOSUM62_MATRIX, the X column / row are the source's own 0/1 one-hot padding) is equal on the 20 x 20 amino-acid block and deliberately different
// on X (source data of the pretrained network), so it is a derivation of the block with the X row / column set as in the source.
// Canonical-vs-copy equality is pinned here; the GPL-assembly copies (T-Coffee blosum62mt, ClustalW blosum62mt2 = 2 x BLOSUM62) are pinned in their own test projects.

using System.Reflection;
using System.Security.Cryptography;
using System.Text;
using Seqeron.Genomics.Alignment;
using Seqeron.Genomics.Chromosome;
using Seqeron.Genomics.Infrastructure;
using Seqeron.Genomics.Oncology;

namespace Seqeron.Genomics.Tests.Unit.Alignment;

[TestFixture]
public class Blosum62_CopiesInventory_WP97_Tests
{
    private const BindingFlags All = BindingFlags.NonPublic | BindingFlags.Public | BindingFlags.Static;
    private static readonly SubstitutionMatrix Canonical = SubstitutionMatrix.Blosum62;

    [Test]
    public void ProteinAligner_Score_EqualsCanonical_OnAllLabelPairs_AndUnknownReadsAsX()
    {
        foreach (char a in ProteinAligner.Labels)
            foreach (char b in ProteinAligner.Labels)
            {
                Assert.That(ProteinAligner.Score(a, b), Is.EqualTo(Canonical.GetScore(a, b)), $"{a}{b}");
                Assert.That(ProteinAligner.Score(char.ToLowerInvariant(a), b), Is.EqualTo(Canonical.GetScore(a, b)));
            }

        Assert.That(ProteinAligner.Score('J', 'A'), Is.EqualTo(Canonical.GetScore('X', 'A')));
        Assert.That(ProteinAligner.Score('ſ', 'S'), Is.EqualTo(Canonical.GetScore('X', 'S')), "non-ASCII reads as X, not as S");
    }

    [Test]
    public void MafftDashBlosum_EqualsCanonical_OnItsTwentyTwoLetters_AndZeroOutside()
    {
        const string order = "ARNDCQEGHILKMFPSTWYVBZ";
        foreach (char a in order)
            foreach (char b in order)
                Assert.That(MafftDashBlosum.Score(a, b), Is.EqualTo((double)Canonical.GetScore(a, b)), $"{a}{b}");
        Assert.That(MafftDashBlosum.Score('X', 'A'), Is.Zero);
        Assert.That(MafftDashBlosum.Score('A', '*'), Is.Zero);
        Assert.That(MafftDashBlosum.Max, Is.EqualTo(11.0));
    }

    [Test]
    public void MuscleGuideDistanceTable_EqualsCanonical()
    {
        var engine = typeof(SequenceAligner).GetNestedType("MuscleEngine", BindingFlags.NonPublic)!;
        var table = (int[,])engine.GetField("MuscleBlosum62", All | BindingFlags.Instance)!.GetValue(null)!;
        const string order = "ACDEFGHIKLMNPQRSTVWY";
        Assert.That(table.GetLength(0), Is.EqualTo(20));
        for (int i = 0; i < 20; i++)
            for (int j = 0; j < 20; j++)
                Assert.That(table[i, j], Is.EqualTo(Canonical.GetScore(order[i], order[j])), $"{order[i]}{order[j]}");
    }

    [Test]
    public void MiniprotNasw_Table_EqualsCanonical_ExceptTheStopRowOfMiniprot()
    {
        const string order = "ARNDCQEGHILKMFPSTWYV*X";
        var m = GenomeAssemblyAnalyzer.NsScoringMatrix(frameshift: 0);
        for (int i = 0; i < 22; i++)
            for (int j = 0; j < 22; j++)
            {
                if (order[i] == '*' || order[j] == '*') continue; // ns_set_stop_sc rewrites the stop row / column
                Assert.That((int)m[i * 22 + j], Is.EqualTo(Canonical.GetScore(order[i], order[j])), $"{order[i]}{order[j]}");
            }

        Assert.That((int)m[20 * 22 + 20], Is.EqualTo(Canonical.GetScore('*', '*')));
    }

    [Test]
    public void MhcflurryTable_EqualsCanonical_OnTheTwentyAminoAcids_AndOneHotOnX()
    {
        var table = (sbyte[][])typeof(MhcflurryAffinityPredictor).GetField("Blosum62", BindingFlags.NonPublic | BindingFlags.Static)!.GetValue(null)!;
        string order = MhcflurryAffinityPredictor.AminoAcidOrder;
        Assert.That(order, Is.EqualTo("ACDEFGHIKLMNPQRSTVWYX"));
        for (int i = 0; i < 21; i++)
            for (int j = 0; j < 21; j++)
            {
                int expected = i == 20 || j == 20 ? (i == j ? 1 : 0) : Canonical.GetScore(order[i], order[j]);
                Assert.That((int)table[i][j], Is.EqualTo(expected), $"{order[i]}{order[j]}");
            }
    }

    // The equality tests above compare the derived tables with their own source; this pins the derivation against the DATA of the former literals:
    // SHA-256 of their values (row-major, comma separated) as they were transcribed from NCBI blast_stat.c / dash_client.go / MUSCLE distfunc.cpp / miniprot / mhcflurry amino_acid.py.
    private static string Hash(IEnumerable<int> values) =>
        Convert.ToHexString(SHA256.HashData(Encoding.ASCII.GetBytes(string.Join(',', values)))).ToLowerInvariant();

    private static T Field<T>(Type owner, string name) => (T)owner.GetField(name, All | BindingFlags.Instance)!.GetValue(null)!;

    [Test]
    public void DerivedTables_HaveTheValuesOfTheFormerLiterals()
    {
        var protein = Field<sbyte[,]>(typeof(ProteinAligner), "Blosum62");
        Assert.That(Hash(protein.Cast<sbyte>().Select(v => (int)v)), Is.EqualTo("40e3f2fbde3daa5d83aacb4dab8f14a278ff6a2dacd886a015d3e99095bd3320"), "ProteinAligner 24 x 24");

        var mafft = Field<int[][]>(typeof(SequenceAligner).Assembly.GetType("Seqeron.Genomics.Alignment.MafftDashBlosum")!, "Table");
        Assert.That(Hash(mafft.SelectMany(r => r)), Is.EqualTo("d7a1e94e1d4244bb135148722eb5c37399ede5d3b08e4ec95666c9497656b084"), "MafftDashBlosum 22 x 22");

        var engine = typeof(SequenceAligner).GetNestedType("MuscleEngine", BindingFlags.NonPublic)!;
        Assert.That(Hash(Field<int[,]>(engine, "MuscleBlosum62").Cast<int>()), Is.EqualTo("69bdc6753a7c7a1e3996b541170f295566b5d66226b5bcbf938101d33a5609fc"), "MUSCLE 20 x 20");

        Assert.That(Hash(Field<int[]>(typeof(GenomeAssemblyAnalyzer), "NsBlosum62")), Is.EqualTo("251cafc136314e2c63cd93fc7234711967323375d269f374b6846c51da429cd5"), "miniprot 22 x 22");

        var promer = Field<int[][]>(typeof(GenomeAssemblyAnalyzer), "PromerMatrices");
        Assert.That(Hash(promer[1]), Is.EqualTo("fa54ab38a9d9f7ecee2c6c4e51b42f583ef4610b93c0ab1c3ea0404390002769"), "promer BLOSUM45 26 x 26");
        Assert.That(Hash(promer[2]), Is.EqualTo("d6c30ca43e99080fe671f039e4b7cff1b742e412f3376013c01158ced7a5a8f8"), "promer BLOSUM62 26 x 26");

        var mhc = Field<sbyte[][]>(typeof(MhcflurryAffinityPredictor), "Blosum62");
        Assert.That(Hash(mhc.SelectMany(r => r).Select(v => (int)v)), Is.EqualTo("9f349ef6e86ecc8fc0ce822f5b2c971d571c817bc928d55fe22a0a02f97ada7e"), "mhcflurry 21 x 21");
    }
}
