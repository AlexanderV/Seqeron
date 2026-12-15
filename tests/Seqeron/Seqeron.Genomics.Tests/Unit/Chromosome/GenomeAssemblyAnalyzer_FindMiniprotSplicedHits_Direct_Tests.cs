using NUnit.Framework;
using Seqeron.Genomics.Alignment;
using Seqeron.Genomics.Chromosome;
using static Seqeron.Genomics.Chromosome.GenomeAssemblyAnalyzer;

namespace Seqeron.Genomics.Tests.Unit.Chromosome;

/// <summary>
/// ASSEMBLY-COMPLETE-001 (R10-WP12, A22-10): the public <see cref="GenomeAssemblyAnalyzer.FindMiniprotSplicedHits"/> overload tested directly
/// against planted-gene ground truth (exon coordinates known by construction, 3 exons / 2 GT-AG introns, both strands) and against the
/// <see cref="GenomeAssemblyAnalyzer.FindSplicedProteinHits"/> dispatch. The miniprot DP / chaining layers themselves are locked by the
/// miniprot_*_oracle corpora (R4-WP14, F650-F653); no miniprot binary is installable here.
/// </summary>
[TestFixture]
public class GenomeAssemblyAnalyzer_FindMiniprotSplicedHits_Direct_Tests
{
    private const int Flank = 500, Exon1 = 120, Intron1 = 64, Exon2 = 136, Intron2 = 84, Exon3 = 104;

    private static (string Protein, string Contig) PlantedGene(int seed)
    {
        var rng = new Random(seed);
        const string aaLetters = "ACDEFGHIKLMNPQRSTVWY";
        string protein = "M" + new string(Enumerable.Range(0, 119).Select(_ => aaLetters[rng.Next(20)]).ToArray());
        var table = new Dictionary<char, string>();
        foreach (string c in Enumerable.Range(0, 64).Select(i => new string(["ACGT"[i >> 4], "ACGT"[(i >> 2) & 3], "ACGT"[i & 3]])))
            table.TryAdd(GeneticCode.Standard.Translate(c), c);
        string cds = string.Concat(protein.Select(a => table[a]));
        string Rand(int n) => new(Enumerable.Range(0, n).Select(_ => "ACGT"[rng.Next(4)]).ToArray());
        string gene = cds[..Exon1] + "GT" + Rand(Intron1 - 4) + "AG" + cds[Exon1..(Exon1 + Exon2)] + "GT" + Rand(Intron2 - 4) + "AG" + cds[(Exon1 + Exon2)..];
        return (protein, Rand(Flank) + gene + Rand(Flank));
    }

    private static string ReverseComplement(string s)
    {
        var map = new Dictionary<char, char> { ['A'] = 'T', ['C'] = 'G', ['G'] = 'C', ['T'] = 'A' };
        return new string(s.Reverse().Select(c => map[c]).ToArray());
    }

    private static readonly MiniprotIndexOptions Index = new() { MinAaLength = 20, ModBit = 0 };
    private static readonly MiniprotMapOptions Map = new() { MaxIntron = 3000, Kmer2 = 4 };

    [TestCase(11)]
    [TestCase(23)]
    [TestCase(41)]
    public void ForwardStrand_ReportsTheThreePlantedExons_AndEqualsTheSplicedSearchDispatch(int seed)
    {
        var (protein, contig) = PlantedGene(seed);
        var hits = FindMiniprotSplicedHits(protein, [("chr", contig)], indexOptions: Index, mapOptions: Map);
        Assert.That(hits, Has.Count.EqualTo(1));
        var h = hits[0];
        int e1 = Flank, e2 = e1 + Exon1 + Intron1, e3 = e2 + Exon2 + Intron2;
        Assert.That(h.Exons.Select(e => (e.Start, e.End)), Is.EqualTo(new[] { (e1, e1 + Exon1 - 1), (e2, e2 + Exon2 - 1), (e3, e3 + Exon3 - 1) }));
        Assert.That(h.Introns, Is.EqualTo(new[] { "GT-AG", "GT-AG" }));
        Assert.That(h.Hit.SequenceId, Is.EqualTo("chr"));
        Assert.That(h.Hit.Strand, Is.EqualTo('+'));
        Assert.That((h.Hit.Start, h.Hit.End), Is.EqualTo((e1, e3 + Exon3 - 1)));
        Assert.That((h.Hit.MarkerStart, h.Hit.MarkerEnd), Is.EqualTo((0, protein.Length - 1)));
        Assert.That(h.Hit.Identity, Is.EqualTo(1.0).Within(1e-12));
        Assert.That(h.Frameshifts, Is.EqualTo(0));
        Assert.That(h.StopCodons, Is.EqualTo(0));
        // identical protein: BLOSUM62 diagonal sum minus the two introns (gap/intron terms): score above half of the diagonal
        Assert.That(h.Score, Is.GreaterThan(protein.Length * 3));

        var viaDispatch = FindSplicedProteinHits(protein, [("chr", contig)], search: SplicedSearch.Miniprot, miniprotIndex: Index, miniprotMap: Map);
        Assert.That(viaDispatch, Is.EqualTo(hits).Using<SplicedProteinHit>((a, b) =>
            a.Score == b.Score && a.DpMax == b.DpMax && a.Hit == b.Hit && a.Exons.SequenceEqual(b.Exons) && a.Introns.SequenceEqual(b.Introns)));
    }

    [Test]
    public void ReverseStrand_MirrorsTheForwardCoordinates()
    {
        var (protein, contig) = PlantedGene(11);
        string rc = ReverseComplement(contig);
        var hits = FindMiniprotSplicedHits(protein, [("chr", rc)], indexOptions: Index, mapOptions: Map);
        Assert.That(hits, Has.Count.EqualTo(1));
        var h = hits[0];
        int last = rc.Length - 1;
        int e1 = Flank, e2 = e1 + Exon1 + Intron1, e3 = e2 + Exon2 + Intron2;
        // forward-strand coordinates of the mirrored exons, in marker order (exon 1 is the right-most)
        Assert.That(h.Exons.Select(e => (e.Start, e.End)), Is.EqualTo(new[]
        {
            (last - (e1 + Exon1 - 1), last - e1), (last - (e2 + Exon2 - 1), last - e2), (last - (e3 + Exon3 - 1), last - e3),
        }));
        Assert.That(h.Hit.Strand, Is.EqualTo('-'));
        Assert.That(h.Introns, Is.EqualTo(new[] { "GT-AG", "GT-AG" }));
    }

    [Test]
    public void MultiContigAssembly_ReportsOnlyTheContigThatCarriesTheGene()
    {
        var (protein, contig) = PlantedGene(23);
        var rng = new Random(5);
        string decoy = new(Enumerable.Range(0, 1500).Select(_ => "ACGT"[rng.Next(4)]).ToArray());
        var hits = FindMiniprotSplicedHits(protein, [("decoy", decoy), ("gene", contig)], indexOptions: Index, mapOptions: Map);
        Assert.That(hits.Select(x => x.Hit.SequenceId).Distinct(), Is.EqualTo(new[] { "gene" }));
    }

    [Test]
    public void UnrelatedAssembly_YieldsNoHits()
    {
        var (protein, _) = PlantedGene(11);
        var rng = new Random(9);
        string decoy = new(Enumerable.Range(0, 3000).Select(_ => "ACGT"[rng.Next(4)]).ToArray());
        Assert.That(FindMiniprotSplicedHits(protein, [("decoy", decoy)], indexOptions: Index, mapOptions: Map), Is.Empty);
    }

    [Test]
    public void InvalidArguments_AreRejected()
    {
        var (protein, contig) = PlantedGene(11);
        Assert.Throws<ArgumentNullException>(() => FindMiniprotSplicedHits(null!, [("c", contig)]));
        Assert.Throws<ArgumentNullException>(() => FindMiniprotSplicedHits(protein, null!));
        Assert.Throws<ArgumentException>(() => FindMiniprotSplicedHits("MK1V", [("c", contig)]), "non-letter in the marker");
        Assert.Throws<ArgumentException>(() => FindMiniprotSplicedHits("", [("c", contig)]), "empty marker");
        Assert.Throws<ArgumentOutOfRangeException>(() => FindMiniprotSplicedHits(protein, [("c", contig)], minIntron: 0));
    }
}
