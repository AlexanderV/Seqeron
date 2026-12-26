using System.Text;

using NUnit.Framework;

using Seqeron.Genomics.Analysis;

using static Seqeron.Genomics.Analysis.ComparativeGenomics;

namespace Seqeron.Genomics.Tests.Unit.Analysis;

/// <summary>
/// COMPGEN-COMPARE-001: native tfasty36 translated search (search (iii) of Tettelin et al. 2005). Every expected line is the
/// <c>-m 8</c> output of <c>tfasty36 -T 1</c> (FASTA 36.3.8i built from the source with the shuffle seed fixed to 1; the
/// regression-statistics case needs no seed and gives the same lines with the Debian binary). The sequences come from a
/// fixed multiplicative generator so that the same inputs can be rebuilt outside.
/// </summary>
[TestFixture]
public class ComparativeGenomics_Tfasty_Tests
{
    private sealed class Lcg(long seed)
    {
        private const string Residues = "ACDEFGHIKLMNPQRSTVWY";
        private static readonly string[] Codons = ["GCT", "TGC", "GAT", "GAA", "TTC", "GGT", "CAC", "ATC", "AAA", "CTG", "ATG", "AAC", "CCG", "CAG", "CGT", "TCT", "ACC", "GTT", "TGG", "TAC"];
        private long _x = seed;

        public int Next(int n)
        {
            _x = _x * 48271 % 2147483647;
            return (int)(_x % n);
        }

        public string Dna(int n)
        {
            var s = new StringBuilder(n);
            for (int i = 0; i < n; i++) s.Append("ACGT"[Next(4)]);
            return s.ToString();
        }

        public string Protein(int n)
        {
            var s = new StringBuilder(n);
            for (int i = 0; i < n; i++) s.Append(Residues[Next(20)]);
            return s.ToString();
        }

        public string Mutate(string protein, int percent)
        {
            var o = protein.ToCharArray();
            for (int i = 0; i < o.Length; i++)
            {
                if (Next(100) < percent) o[i] = Residues[Next(20)];
            }

            return new string(o);
        }

        public static string Encode(string protein) => string.Concat(protein.Select(c => Codons[Residues.IndexOf(c)]));
    }

    private static string ReverseComplement(string s) =>
        new(s.Reverse().Select(c => "TGCAN"["ACGTN".IndexOf(c)]).ToArray());

    private static Gene Sequence(string id, string s) => new(id, "g", 0, s.Length, '+', s);

    private static string[] Lines(IReadOnlyList<Gene> queries, IReadOnlyList<Gene> library, TfastySearchOptions? options = null) =>
        SearchTranslatedDnaTfasty(queries, library, options).Select(a => a.ToTabularLine()).ToArray();

    // Homologs with frameshifts, a changed stop, both strands, two copies, N; fewer than 500 results (codon shuffles).
    private static (Gene[] Queries, Gene[] Library) SmallLibrary()
    {
        var r = new Lcg(5);
        string p = r.Protein(130), s = r.Protein(32);
        string d = Lcg.Encode(r.Mutate(p, 15));
        string shifted = r.Dna(61) + d[..100] + d[101..220] + "A" + d[220..] + r.Dna(47);
        string reverse = r.Dna(40) + ReverseComplement(Lcg.Encode(r.Mutate(p, 40))) + r.Dna(35);
        string parts = r.Dna(30) + Lcg.Encode(p[..60]) + r.Dna(400) + Lcg.Encode(r.Mutate(p[70..], 10)) + r.Dna(20);
        string stop = r.Dna(50) + Lcg.Encode(s[..16]) + "TAA" + Lcg.Encode(s[17..]) + "NNNN" + r.Dna(44);
        return ([Sequence("p", p), Sequence("s", s)],
            [Sequence("shifted", shifted), Sequence("reverse", reverse), Sequence("parts", parts), Sequence("stop", stop),
             Sequence("other", r.Dna(600))]);
    }

    // 260 library sequences: E() from the regression of the library scores, no shuffles.
    private static (Gene[] Queries, Gene[] Library) LargeLibrary()
    {
        var r = new Lcg(17);
        string p = r.Protein(90);
        var library = new List<Gene>();
        for (int i = 0; i < 260; i++)
        {
            string x = r.Dna(150 + r.Next(300));
            if (i == 7) x = x[..40] + Lcg.Encode(r.Mutate(p, 30)) + x[40..];
            if (i == 201) x = x[..25] + ReverseComplement(Lcg.Encode(r.Mutate(p, 55))) + x[25..];
            library.Add(Sequence($"s{i}", x));
        }

        return ([Sequence("p", p)], [.. library]);
    }

    // One library sequence read in two pieces of 149,988 nt that overlap by 450 nt, with a homolog inside the overlap.
    private static (Gene[] Queries, Gene[] Library) LongSequence()
    {
        var r = new Lcg(23);
        string p = r.Protein(80);
        string x = r.Dna(149_600) + Lcg.Encode(r.Mutate(p, 10)) + r.Dna(3_000) + Lcg.Encode(r.Mutate(p, 20)) + r.Dna(500);
        return ([Sequence("p", p)], [Sequence("chr", x)]);
    }

    [Test]
    public void SmallLibrary_FrameshiftsBothStrandsAndShortQuery_AsTfasty36()
    {
        var (queries, library) = SmallLibrary();
        string[] expected =
        [
            "p\tshifted\t82.58\t132\t21\t2\t1\t130\t62\t448\t1.4e-66\t237.1",
            "p\treverse\t67.97\t128\t41\t0\t2\t129\t427\t47\t4.7e-51\t185.4",
            "p\tparts\t100.00\t60\t0\t0\t1\t60\t31\t207\t1.5e-38\t144.6",
            "p\tparts\t84.13\t63\t10\t0\t68\t130\t602\t787\t2.5e-32\t124.0",
            "p\tother\t42.11\t19\t10\t1\t103\t120\t371\t420\t0.24\t20.6",
            "p\treverse\t41.18\t17\t10\t1\t12\t28\t63\t113\t0.5\t19.1",
            "p\tstop\t52.63\t19\t8\t3\t46\t65\t87\t38\t0.57\t17.7",
            "p\tother\t100.00\t3\t0\t0\t49\t51\t148\t143\t0.77\t18.8",
            "p\tparts\t25.00\t60\t45\t3\t24\t83\t662\t477\t1\t18.8",
            "p\tshifted\t25.00\t36\t27\t1\t29\t65\t319\t215\t1.1\t18.0",
            "p\tstop\t60.00\t5\t2\t0\t8\t12\t67\t78\t2\t15.6",
            "s\tstop\t96.88\t32\t1\t0\t1\t32\t51\t143\t6.8e-20\t78.6",
            "s\tother\t29.17\t24\t17\t4\t1\t28\t524\t592\t0.3\t18.3",
            "s\tstop\t36.84\t19\t12\t0\t7\t25\t72\t19\t0.64\t15.5",
            "s\treverse\t38.46\t13\t8\t0\t14\t26\t266\t301\t1.4\t15.5",
            "s\tother\t35.71\t14\t9\t0\t15\t28\t267\t229\t1.7\t15.5",
            "s\tparts\t30.43\t23\t16\t0\t7\t29\t108\t173\t1.8\t15.8",
        ];

        Assert.That(Lines(queries, library), Is.EqualTo(expected));
    }

    [Test]
    public void LargeLibrary_RegressionStatistics_AsTfasty36()
    {
        var (queries, library) = LargeLibrary();
        string[] expected =
        [
            "p\ts7\t77.78\t90\t20\t0\t1\t90\t41\t307\t6.2e-32\t127.2",
            "p\ts201\t47.73\t88\t46\t0\t3\t90\t289\t29\t4e-16\t74.6",
        ];

        Assert.That(Lines(queries, library), Is.EqualTo(expected));
    }

    [Test]
    public void LongLibrarySequence_ReadInOverlappingPieces_AsTfasty36()
    {
        var (queries, library) = LongSequence();
        string[] expected =
        [
            "p\tchr\t91.14\t79\t7\t0\t2\t80\t149604\t149837\t2.8e-52\t190.5",
            "p\tchr\t78.75\t80\t17\t0\t1\t80\t152841\t153077\t2.1e-41\t154.4",
            "p\tchr\t91.14\t79\t7\t0\t2\t80\t149604\t149837\t1.1e-50\t190.5",
            "p\tchr\t32.14\t28\t19\t0\t30\t57\t152953\t152873\t0.025\t24.6",
            "p\tchr\t36.84\t19\t12\t0\t3\t21\t153413\t153360\t0.0011\t29.2",
            "p\tchr\t23.73\t59\t44\t2\t22\t80\t151449\t151280\t0.0046\t27.1",
            "p\tchr\t28.57\t42\t30\t1\t24\t66\t149828\t149706\t0.0095\t26.0",
            "p\tchr\t19.44\t36\t29\t0\t9\t44\t149684\t149580\t0.015\t25.3",
            "p\tchr\t38.46\t13\t8\t0\t10\t22\t150142\t150107\t0.02\t25.0",
            "p\tchr\t27.27\t44\t32\t0\t7\t50\t2882\t2754\t0.05\t28.8",
        ];

        Assert.That(Lines(queries, library), Is.EqualTo(expected));
    }

    // tfasty36 lists a library sequence of one nucleotide with empty alignments on both strands.
    [Test]
    public void OneNucleotideSequence_EmptyAlignments_AsTfasty36()
    {
        var r = new Lcg(3);
        string[] expected =
        [
            "q\ts\t-100.00\t0\t0\t0\t1\t0\t1\t-3\t0.85\t5.0",
            "q\ts\t-100.00\t0\t0\t0\t1\t0\t1\t5\t0.85\t5.0",
        ];

        Assert.That(Lines([Sequence("q", r.Protein(60))], [Sequence("s", "A")]), Is.EqualTo(expected));
    }

    [Test]
    public void TettelinRule_WithOtherGenome_AddsTheTranslatedSearchOfTheProteins()
    {
        var r = new Lcg(41);
        string protein = r.Protein(120), absent = r.Protein(100);
        // The genome carries a 30 % diverged copy of the protein with one frameshift.
        string copy = Lcg.Encode(r.Mutate(protein, 30));
        Gene[] proteins = [Sequence("moved", protein), Sequence("absent", absent)];
        Gene[] genome = [Sequence("chr", r.Dna(200) + copy[..180] + "G" + copy[180..] + r.Dna(150))];
        Gene[] otherProteins = [Sequence("b1", r.Protein(110))];

        var result = FindConservedGenesFromAlignments(proteins, [], [], [], [], otherProteins: otherProteins,
            otherGenome: genome);

        Assert.That(result.Select(g => (g.GeneId, g.Searches)).ToArray(), Is.EqualTo(new[]
        {
            ("moved", ConservationSearches.ProteinVsGenome),
            ("absent", ConservationSearches.None),
        }));
        Assert.Throws<ArgumentException>(
            () => FindConservedGenesFromAlignments(proteins, [], [], [], [], tfastyOptions: new TfastySearchOptions()));
    }

    [Test]
    public void InvalidInput_Throws()
    {
        Gene[] query = [Sequence("q", "MKVLAWGHST")], library = [Sequence("s", "ACGTACGTACGT")];
        Assert.Multiple(() =>
        {
            Assert.Throws<ArgumentNullException>(() => SearchTranslatedDnaTfasty(null!, library));
            Assert.Throws<ArgumentNullException>(() => SearchTranslatedDnaTfasty(query, null!));
            Assert.Throws<ArgumentException>(() => SearchTranslatedDnaTfasty([Sequence("q", "")], library));
            Assert.Throws<ArgumentException>(() => SearchTranslatedDnaTfasty([Sequence("q", "MK1")], library));
            Assert.Throws<ArgumentException>(() => SearchTranslatedDnaTfasty(query, [Sequence("s", "")]));
            Assert.Throws<ArgumentException>(() => SearchTranslatedDnaTfasty(query, [Sequence("s", "ACGE")]));
            Assert.Throws<ArgumentException>(() => SearchTranslatedDnaTfasty([Sequence("q", new string('A', 40001))], library));
            Assert.Throws<ArgumentOutOfRangeException>(
                () => SearchTranslatedDnaTfasty(query, library, new TfastySearchOptions { MaxEValue = 0 }));
            Assert.Throws<ArgumentOutOfRangeException>(
                () => SearchTranslatedDnaTfasty(query, library, new TfastySearchOptions { ShuffleSeed = 0 }));
            Assert.That(SearchTranslatedDnaTfasty(query, []), Is.Empty);
        });
    }
}
