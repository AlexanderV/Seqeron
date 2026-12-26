using NUnit.Framework;
using Seqeron.Genomics.Core;
using Seqeron.Genomics.Metagenomics;
using static Seqeron.Genomics.Metagenomics.MetagenomicsAnalyzer;

namespace Seqeron.Genomics.Tests.Metamorphic;

/// <summary>
/// Metamorphic relations of the resistance search paths added in the B17 review: acquired genes in assemblies (F18-F21,
/// F81), PointFinder chromosomal mutations (F68) and KMA read mapping (F72). No expected value is computed by the
/// code under test: each test compares two runs whose results the reference tools' definitions make equal.
/// </summary>
[TestFixture]
[Category("Metamorphic")]
public class MetagenomicsResistanceSearchMetamorphicTests
{
    private static string Dna(Random random, int length)
        => new([.. Enumerable.Range(0, length).Select(_ => "ACGT"[random.Next(4)])]);

    private static string ReverseComplement(string s) => DnaSequence.GetReverseComplementString(s);

    private static string Substitute(Random random, string s, int count)
    {
        var bases = s.ToCharArray();
        foreach (int i in Enumerable.Range(0, s.Length).OrderBy(_ => random.Next()).Take(count))
            bases[i] = "ACGT"[("ACGT".IndexOf(bases[i]) + 1 + random.Next(3)) % 4];
        return new string(bases);
    }

    // ---- acquired genes ----

    private static (List<(string, string)> Contigs, List<(string, string, string, string)> Genes) Assembly(int seed)
    {
        var random = new Random(seed);
        var genes = Enumerable.Range(0, 4)
            .Select(i => ($"g{i}", Dna(random, 240 + random.Next(200)), $"gene{i}", i < 2 ? "classA" : "classB")).ToList();
        var contigs = genes.Select((g, i) =>
                ($"c{i}", Dna(random, 150) + Substitute(random, g.Item2, random.Next(5)) + Dna(random, 150)))
            .ToList();
        return (contigs, genes);
    }

    private static List<string> Rows(IEnumerable<ResistanceHit> hits)
        => hits.Select(h => $"{h.ContigId}|{h.ResistanceGene}|{h.AntibioticClass}|{h.PercentIdentity:R}|{h.Coverage:R}")
            .Order(StringComparer.Ordinal).ToList();

    /// <summary>A contig and its reverse complement carry the same genes with the same identity and coverage (blastn
    /// searches both strands).</summary>
    [TestCase(11)]
    [TestCase(12)]
    [TestCase(13)]
    public void AcquiredGenes_ReverseComplementedAndReorderedContigs_GiveTheSameHits(int seed)
    {
        var (contigs, genes) = Assembly(seed);
        var direct = Rows(FindAntibioticResistanceGenes(contigs, genes));
        var flipped = Rows(FindAntibioticResistanceGenes(
            contigs.AsEnumerable().Reverse().Select(c => (c.Item1, ReverseComplement(c.Item2))), genes));

        Assert.That(direct, Has.Count.EqualTo(4));
        Assert.That(flipped, Is.EqualTo(direct));
    }

    /// <summary>cgecore searches and selects one database per antibiotic class (F81): the hits of a class do not depend
    /// on which genes the other classes hold, not even when another class has a near-identical gene.</summary>
    [TestCase(21)]
    [TestCase(22)]
    [TestCase(23)]
    public void AcquiredGenes_GenesOfAnotherClass_DoNotChangeAClassesHits(int seed)
    {
        var (contigs, genes) = Assembly(seed);
        var random = new Random(seed + 1);
        var classA = genes.Where(g => g.Item4 == "classA").ToList();
        var alone = Rows(FindAntibioticResistanceGenes(contigs, classA));

        var others = genes.Where(g => g.Item4 != "classA")
            .Append(("twin", Substitute(random, genes[0].Item2, 3), "twin", "classB")).ToList();
        var together = Rows(FindAntibioticResistanceGenes(contigs, classA.Concat(others)).Where(h => h.AntibioticClass == "classA"));

        Assert.That(alone, Has.Count.EqualTo(2));
        Assert.That(together, Is.EqualTo(alone));
    }

    // ---- PointFinder ----

    // An open reading frame without stop codons before the last one.
    private static string Orf(Random random, int codons)
    {
        var sense = new List<string>();
        while (sense.Count < codons - 2)
        {
            string codon = Dna(random, 3);
            if (codon is not ("TAA" or "TAG" or "TGA"))
                sense.Add(codon);
        }

        return "ATG" + string.Concat(sense) + "TAA";
    }

    private static PointFinderDatabase Points(string gene) => PointFinderDatabase.Parse(
        "orfX\n",
        "#Gene_accession\tTypeGene\tMutation ID\tCodon_pos\tRef_nuc\tRef_codon\tRes_codon\tClass\tPhenotype\tPMID\tMechanism of resistance\tNotes\tRequired mutation\t% abundance mutation required\n" +
        "orfX_1_A.1\tAA\tMET-1\t1\tATG\tM\tL\tQuinolone\tCiprofloxacin\t1\tTarget modification\t\t\t\n",
        new Dictionary<string, string> { ["orfX"] = $">orfX_1_A.1\n{gene}\n" },
        antibioticClassesTxt: "Quinolone\tUnknown Quinolone\tCiprofloxacin\n");

    private static List<string> Variants(PointFinderResult result)
        => result.Variants.Select(v => $"{v.Name}|{v.ReferenceCodon}>{v.VariantCodon}|{v.ReferenceStart}-{v.ReferenceEnd}|{v.IsKnown}")
            .ToList();

    /// <summary>The reference gene itself carries no mutation; one substituted sense codon is reported exactly once, at
    /// its codon, and the same on either strand of the contig.</summary>
    [TestCase(31, 7)]
    [TestCase(32, 40)]
    [TestCase(33, 66)]
    public void PointFinder_OneSubstitutedCodon_IsTheOnlyVariant_OnBothStrands(int seed, int codon)
    {
        var random = new Random(seed);
        string gene = Orf(random, 80);
        var database = Points(gene);
        var options = new PointFinderOptions { IncludeUnknownMutations = true };
        string flank = Dna(random, 90);

        Assert.That(FindPointMutations([("c", flank + gene + flank)], database, options).Variants, Is.Empty);

        string original = gene.Substring(3 * (codon - 1), 3);
        string replacement = new[] { "TGG", "AAA", "GAT", "CAT" }
            .First(c => new DnaSequence(c).Sequence != original && Translate(c) != Translate(original));
        string mutant = gene[..(3 * (codon - 1))] + replacement + gene[(3 * codon)..];
        string contig = flank + mutant + flank;

        var forward = Variants(FindPointMutations([("c", contig)], database, options));
        var reverse = Variants(FindPointMutations([("c", ReverseComplement(contig))], database, options));

        Assert.That(forward, Has.Count.EqualTo(1));
        Assert.That(forward[0], Does.Contain($"p.{Translate(original)}{codon}{Translate(replacement)}"));
        Assert.That(reverse, Is.EqualTo(forward));
    }

    private static string Translate(string codon) => GeneticCode.Standard.Translate(codon).ToString();

    // ---- KMA read mapping ----

    private static List<KmaRead> Tile(string sequence, int length, int step)
        => Enumerable.Range(0, (sequence.Length - length) / step + 1)
            .Select(i => new KmaRead(sequence.Substring(i * step, length)))
            .Append(new KmaRead(sequence[^length..])).ToList();

    private static List<string> Rows(IEnumerable<KmaHit> hits)
        => hits.Select(h => $"{h.Template}|{h.Score}|{h.TemplateIdentity:R}|{h.TemplateCoverage:R}|{h.Depth:R}|{h.Consensus}")
            .Order(StringComparer.Ordinal).ToList();

    /// <summary>Error-free reads that cover a template assemble to the template itself; the result does not depend on the
    /// order or the sequencing strand of the reads.</summary>
    [TestCase(41)]
    [TestCase(42)]
    public void KmaMapReads_ReadOrderAndStrand_DoNotChangeTheAssembly(int seed)
    {
        var random = new Random(seed);
        var templates = Enumerable.Range(0, 3).Select(i => ($"t{i}", Dna(random, 400))).ToList();
        var reads = templates.Take(2).SelectMany(t => Tile(t.Item2, 100, 17)).ToList();

        var direct = KmaMapReads(templates, reads);
        var shuffled = KmaMapReads(templates, reads.OrderBy(_ => random.Next()).ToList());
        var mixed = KmaMapReads(templates,
            reads.Select((r, i) => i % 2 == 0 ? new KmaRead(ReverseComplement(r.Sequence)) : r).ToList());

        Assert.That(direct.Select(h => h.Template).Order(), Is.EqualTo(new[] { "t0", "t1" }));
        Assert.That(direct.Select(h => h.Consensus), Is.EquivalentTo(templates.Take(2).Select(t => t.Item2)));
        Assert.That(direct.Select(h => (h.TemplateIdentity, h.TemplateCoverage)), Has.All.EqualTo((100.0, 100.0)));
        Assert.That(Rows(shuffled), Is.EqualTo(Rows(direct)));
        Assert.That(Rows(mixed), Is.EqualTo(Rows(direct)));
    }
}
