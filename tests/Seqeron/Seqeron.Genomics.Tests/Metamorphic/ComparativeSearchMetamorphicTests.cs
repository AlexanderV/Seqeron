using Gene = Seqeron.Genomics.Analysis.ComparativeGenomics.Gene;

namespace Seqeron.Genomics.Tests.Metamorphic;

/// <summary>
/// Metamorphic tests of the homology searches of <see cref="ComparativeGenomics"/>: reciprocal best hits of protein
/// and nucleotide alignments, HSP combination, and the native <c>ssearch</c> / <c>fasta</c> / <c>tfasty</c> ports
/// with the Tettelin conservation rule. Relations: self-search finds itself; reciprocity is symmetric in the two
/// genomes; ids are only labels; both strands of DNA are searched; <c>-m 8</c> text round-trips.
/// </summary>
[TestFixture]
[Category("Metamorphic")]
public class ComparativeSearchMetamorphicTests
{
    private const string AminoAcids = "ACDEFGHIKLMNPQRSTVWY";

    private static string Text(Random random, string alphabet, int length) =>
        new(Enumerable.Range(0, length).Select(_ => alphabet[random.Next(alphabet.Length)]).ToArray());

    private static string Mutate(Random random, string s, string alphabet, int substitutions)
    {
        var chars = s.ToCharArray();
        for (int i = 0; i < substitutions; i++)
            chars[random.Next(chars.Length)] = alphabet[random.Next(alphabet.Length)];
        return new string(chars);
    }

    private static Gene Gene(string id, string sequence) => new(id, "c", 0, sequence.Length, '+', sequence);

    private static string ReverseComplement(string s) =>
        new(s.Reverse().Select(c => c switch { 'A' => 'T', 'T' => 'A', 'C' => 'G', 'G' => 'C', _ => c }).ToArray());

    // One codon per amino acid (standard code).
    private static string BackTranslate(string protein)
    {
        string[] codons = ["GCT", "TGT", "GAT", "GAA", "TTT", "GGT", "CAT", "ATT", "AAA", "CTG",
                           "ATG", "AAT", "CCG", "CAG", "CGT", "TCT", "ACC", "GTG", "TGG", "TAT"];
        return string.Concat(protein.Select(a => codons[AminoAcids.IndexOf(a)]));
    }

    private static (List<Gene> A, List<Gene> B) Proteomes(Random random, string alphabet, int length, int substitutions)
    {
        var a = Enumerable.Range(0, 5).Select(i => Gene($"a{i}", Text(random, alphabet, length + (7 * i)))).ToList();
        var b = a.Select((g, i) => Gene($"b{i}", Mutate(random, g.Sequence!, alphabet, substitutions))).ToList();
        return (a, b);
    }

    private static IEnumerable<(string, string)> Ids(IEnumerable<ComparativeGenomics.OrthologPair> pairs) =>
        pairs.Select(p => (p.Gene1Id, p.Gene2Id));

    [Test]
    public void ProteinRbh_FindsTheCopies_IsSymmetric_AndIgnoresDatabaseOrder()
    {
        var random = new Random(1840);
        var (a, b) = Proteomes(random, AminoAcids, 90, 12);
        var expected = Enumerable.Range(0, 5).Select(i => ($"a{i}", $"b{i}")).ToList();

        var forward = ComparativeGenomics.FindOrthologsByAlignment(a, b).ToList();
        Ids(forward).Should().BeEquivalentTo(expected);
        forward.Should().OnlyContain(p => p.Identity > 0.5 && p.Identity <= 1 && p.Coverage > 0.5 && p.Coverage <= 1);
        Ids(ComparativeGenomics.FindOrthologsByAlignment(b, a)).Should().BeEquivalentTo(expected.Select(p => (p.Item2, p.Item1)));
        Ids(ComparativeGenomics.FindOrthologsByAlignment(a, b.AsEnumerable().Reverse().ToList()))
            .Should().BeEquivalentTo(expected);

        var self = ComparativeGenomics.SearchProteinHits(a, a, algorithm: ComparativeGenomics.ProteinSearchAlgorithm.Exhaustive);
        foreach (var gene in a)
        {
            var best = self.First(h => h.QueryId == gene.Id);
            best.SubjectId.Should().Be(gene.Id);
            best.Identities.Should().Be(best.AlignmentColumns);
        }

        var groups = ComparativeGenomics.FindInParanoidGroups(a, b);
        groups.Should().HaveCount(5);
    }

    [Test]
    public void NucleotideRbh_IsStrandFree_AndSymmetric()
    {
        var random = new Random(1841);
        var (a, b) = Proteomes(random, "ACGT", 200, 8);
        var expected = Enumerable.Range(0, 5).Select(i => ($"a{i}", $"b{i}")).ToList();
        var flipped = b.Select(g => Gene(g.Id, ReverseComplement(g.Sequence!))).ToList();

        Ids(ComparativeGenomics.FindOrthologsByNucleotideAlignment(a, b)).Should().BeEquivalentTo(expected);
        Ids(ComparativeGenomics.FindOrthologsByNucleotideAlignment(a, flipped)).Should().BeEquivalentTo(expected);
        Ids(ComparativeGenomics.FindOrthologsByNucleotideAlignment(flipped, a))
            .Should().BeEquivalentTo(expected.Select(p => (p.Item2, p.Item1)));
    }

    [Test]
    public void Searches_DegenerateInput()
    {
        var gene = Gene("a", "MKVLAW");
        ComparativeGenomics.SearchProteinHits([], [gene]).Should().BeEmpty();
        ComparativeGenomics.SearchProteinHits([gene], []).Should().BeEmpty();
        ComparativeGenomics.SearchProteinHits([gene with { Sequence = null }], [gene]).Should().BeEmpty();
        ComparativeGenomics.SearchNucleotideHits([Gene("n", "NNNNNNNNNNNNNNNNNNNNNNNN")], [Gene("m", "ACGT")]).Should().BeEmpty();
        ComparativeGenomics.SearchNucleotideHits([Gene("n", "?? !!")], []).Should().BeEmpty();

        foreach (var bad in new Action[]
                 {
                     () => ComparativeGenomics.SearchProteinHits([gene], [gene], maxEValue: 0),
                     () => ComparativeGenomics.SearchNucleotideHits([gene], [gene], maxEValue: double.NaN),
                     () => ComparativeGenomics.FindOrthologsByAlignment([gene], [gene], minCoverage: 1.5),
                     () => ComparativeGenomics.FindOrthologsByNucleotideAlignment([gene], [gene], minCoverage: double.NaN),
                     () => ComparativeGenomics.CombineHighScoringPairs([], -1),
                 })
        {
            bad.Should().Throw<ArgumentOutOfRangeException>();
        }

        Action repeated = () => ComparativeGenomics.FindOrthologsByAlignment([gene, gene], [gene]);
        repeated.Should().Throw<ArgumentException>();
    }

    [Test]
    public void CombineHighScoringPairs_IsIdempotent_AndMonotoneInTheScoreCutoff()
    {
        var random = new Random(1842);
        for (int trial = 0; trial < 200; trial++)
        {
            var hits = Enumerable.Range(0, random.Next(8)).Select(_ =>
            {
                int qs = random.Next(100), ss = random.Next(100), length = 5 + random.Next(40);
                return new ComparativeGenomics.HomologyHit(
                    "q" + random.Next(2), "s" + random.Next(2), 10 + random.Next(100), 1e-5, 200, 200,
                    length, length, length, length, length / 2, length)
                { QueryStart = qs, SubjectStart = ss };
            }).ToList();

            var once = ComparativeGenomics.CombineHighScoringPairs(hits);
            once.Select(h => (h.QueryId, h.SubjectId)).Should().OnlyHaveUniqueItems()
                .And.BeEquivalentTo(hits.Select(h => (h.QueryId, h.SubjectId)).Distinct());
            foreach (var h in once)
            {
                var pair = hits.Where(x => x.QueryId == h.QueryId && x.SubjectId == h.SubjectId).ToList();
                h.BitScore.Should().BeInRange(pair[0].BitScore, pair.Sum(x => x.BitScore));
            }

            ComparativeGenomics.CombineHighScoringPairs(once).Select(h => h.BitScore)
                .Should().Equal(once.Select(h => h.BitScore));
            ComparativeGenomics.CombineHighScoringPairs(hits, 60).Should().Equal(once.Where(h => h.BitScore >= 60));
        }
    }

    [Test]
    public void FastaPorts_FindTheSource_OnBothStrands_AndRoundTripThroughM8()
    {
        var random = new Random(1843);
        string protein = Text(random, AminoAcids, 120);
        string gene = BackTranslate(protein);
        string genome = Text(random, "ACGT", 300) + gene + Text(random, "ACGT", 300);
        var query = Gene("p", protein);
        var dnaQuery = Gene("p", gene);
        var forward = Gene("chr", genome);
        var reverse = Gene("chr", ReverseComplement(genome));

        var ssearch = ComparativeGenomics.SearchProteinsSsearch([query], [Gene("s", protein), Gene("t", Text(random, AminoAcids, 120))]);
        ssearch[0].SubjectId.Should().Be("s");
        ssearch[0].PercentIdentity.Should().Be(100);
        ssearch[0].AlignmentLength.Should().Be(120);

        var fasta = ComparativeGenomics.SearchDnaFasta([dnaQuery], [forward]);
        var fastaReverse = ComparativeGenomics.SearchDnaFasta([dnaQuery], [reverse]);
        fasta[0].PercentIdentity.Should().Be(100);
        (fasta[0].QueryStart, fasta[0].QueryEnd, fasta[0].SubjectStart, fasta[0].SubjectEnd).Should().Be((1, 360, 301, 660));
        fastaReverse[0].Score.Should().Be(fasta[0].Score);
        fastaReverse[0].QueryStart.Should().BeGreaterThan(fastaReverse[0].QueryEnd, "reverse strand");

        var tfasty = ComparativeGenomics.SearchTranslatedDnaTfasty([query], [forward]);
        var tfastyReverse = ComparativeGenomics.SearchTranslatedDnaTfasty([query], [reverse]);
        tfasty[0].PercentIdentity.Should().Be(100);
        tfasty[0].SubjectStart.Should().Be(301);
        tfastyReverse[0].Score.Should().Be(tfasty[0].Score);
        tfastyReverse[0].SubjectStart.Should().BeGreaterThan(tfastyReverse[0].SubjectEnd, "reverse strand");

        var all = ssearch.Concat(fasta).Concat(tfastyReverse).ToList();
        var parsed = ComparativeGenomics.ParseFastaTabularAlignments(
            "# comment\n" + string.Join("\n", all.Select(a => a.ToTabularLine())) + "\n");
        parsed.Should().HaveCount(all.Count);
        parsed.Zip(all).Should().OnlyContain(p => p.First.QueryId == p.Second.QueryId
            && p.First.QueryStart == p.Second.QueryStart && p.First.QueryEnd == p.Second.QueryEnd);

        var conserved = ComparativeGenomics.FindConservedGenesFromAlignments(
            [query], [dnaQuery], [], [], [], otherProteins: [Gene("s", protein)], otherGenome: [reverse]);
        conserved.Should().ContainSingle().Which.Searches.Should().Be(
            ComparativeGenomics.ConservationSearches.ProteinVsProteins
            | ComparativeGenomics.ConservationSearches.GeneVsGenome
            | ComparativeGenomics.ConservationSearches.ProteinVsGenome);
    }

    [Test]
    public void FastaPorts_DegenerateAndMalformedInput()
    {
        var protein = Gene("p", "MKVLAWDERTYHQNSPGCIF");
        var dna = Gene("d", "ACGTTGCAAGGTCCATGCAAGTGCATGCAT");

        ComparativeGenomics.SearchProteinsSsearch([], [protein]).Should().BeEmpty();
        ComparativeGenomics.SearchProteinsSsearch([protein], []).Should().BeEmpty();
        ComparativeGenomics.SearchDnaFasta([], [dna]).Should().BeEmpty();
        ComparativeGenomics.SearchDnaFasta([dna], []).Should().BeEmpty();
        ComparativeGenomics.SearchTranslatedDnaTfasty([], [dna]).Should().BeEmpty();
        ComparativeGenomics.SearchTranslatedDnaTfasty([protein], []).Should().BeEmpty();

        foreach (var bad in new Action[]
                 {
                     () => ComparativeGenomics.SearchProteinsSsearch([protein with { Sequence = "" }], [protein]),
                     () => ComparativeGenomics.SearchProteinsSsearch([protein], [protein with { Sequence = "MK?L" }]),
                     () => ComparativeGenomics.SearchDnaFasta([dna with { Sequence = null }], [dna]),
                     () => ComparativeGenomics.SearchDnaFasta([dna], [dna with { Sequence = "AC1T" }]),
                     () => ComparativeGenomics.SearchTranslatedDnaTfasty([protein with { Sequence = "" }], [dna]),
                     () => ComparativeGenomics.SearchTranslatedDnaTfasty([protein], [dna with { Sequence = "" }]),
                 })
        {
            bad.Should().Throw<ArgumentException>();
        }

        foreach (var text in new[] { "a\tb", "q\ts\tx\t1\t0\t0\t1\t1\t1\t1\t1\t1", new string('\t', 12) + "x" })
        {
            Action parse = () => ComparativeGenomics.ParseFastaTabularAlignments(text);
            parse.Should().Throw<FormatException>();
        }

        ComparativeGenomics.ParseFastaTabularAlignments("\n#x\n").Should().BeEmpty();
    }

    [Test]
    public void Ani_IsFreeOfReferenceStrandAndRecordOrder_AndReciprocalIsSymmetric()
    {
        var random = new Random(1844);
        string a = Text(random, "ACGT", 2000);
        string b = Mutate(random, a, "ACGT", 40);
        double ani = ComparativeGenomics.CalculateANI(a, b, 500);
        ani.Should().BeInRange(0.9, 1);

        ComparativeGenomics.CalculateANI(a, ReverseComplement(b), 500).Should().BeApproximately(ani, 1e-12);
        ComparativeGenomics.CalculateAniForContigs([a], [b[..1000], b[1000..]], 500).Should().BeApproximately(
            ComparativeGenomics.CalculateAniForContigs([a], [b[1000..], b[..1000]], 500), 1e-12);
        ComparativeGenomics.CalculateReciprocalAni(a, b, 500).Should().Be(ComparativeGenomics.CalculateReciprocalAni(b, a, 500));
        ComparativeGenomics.CalculateReciprocalAniForContigs([a], [b], 500)
            .Should().Be(ComparativeGenomics.CalculateReciprocalAni(a, b, 500));
        ComparativeGenomics.CalculateReciprocalAniForContigs([""], [b]).Should().Be(0);
    }
}
