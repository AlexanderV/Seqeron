using System.Text;

using NUnit.Framework;

using Seqeron.Genomics.Analysis;

using static Seqeron.Genomics.Analysis.ComparativeGenomics;

namespace Seqeron.Genomics.Tests.Unit.Analysis;

/// <summary>
/// COMPGEN-COMPARE-001: native fasta36 DNA search (search (ii) of Tettelin et al. 2005). Every expected line is the
/// <c>-m 8</c> output of <c>fasta36 -n -T 1</c> (FASTA 36.3.8i built from the source with the shuffle seed fixed to 1; the
/// library of the regression-statistics and long-sequence cases needs no seed and gives the same lines with the Debian
/// binary). The sequences come from a fixed multiplicative generator so that the same inputs can be rebuilt outside.
/// </summary>
[TestFixture]
public class ComparativeGenomics_FastaDna_Tests
{
    private sealed class Lcg(long seed)
    {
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

        public string Mutate(string s, int percent)
        {
            var o = s.ToCharArray();
            for (int i = 0; i < o.Length; i++)
            {
                if (Next(100) < percent) o[i] = "ACGT"[Next(4)];
            }

            return new string(o);
        }
    }

    private static string ReverseComplement(string s) =>
        new(s.Reverse().Select(c => "TGCAN"["ACGTN".IndexOf(c)]).ToArray());

    private static Gene Sequence(string id, string dna) => new(id, "g", 0, dna.Length, '+', dna);

    private static string[] Lines(IReadOnlyList<Gene> queries, IReadOnlyList<Gene> library) =>
        SearchDnaFasta(queries, library).Select(a => a.ToTabularLine()).ToArray();

    // Four query-related subjects and one unrelated: fewer than 500 results, E() from shuffles of the last one.
    private static (Gene[] Queries, Gene[] Library) SmallLibrary()
    {
        var r = new Lcg(11);
        string q = r.Dna(240), g = r.Dna(180);
        string direct = r.Dna(60) + r.Mutate(q, 8) + r.Dna(70);
        string reverse = r.Dna(40) + ReverseComplement(r.Mutate(q, 15)) + r.Dna(30);
        string parts = r.Dna(50) + r.Mutate(q[..100], 5) + r.Dna(300) + r.Mutate(q[140..], 5) + r.Dna(20);
        string other = r.Dna(500);
        string geneHomolog = r.Dna(33) + r.Mutate(g, 10)[..90] + "ACGTAC" + r.Mutate(g, 10)[96..];
        return ([Sequence("q", q), Sequence("g", g)],
            [Sequence("direct", direct), Sequence("reverse", reverse), Sequence("parts", parts), Sequence("other", other),
             Sequence("genehom", geneHomolog)]);
    }

    [Test]
    public void SmallLibrary_BothStrandsIndelAndTwoQueries_AsFasta36()
    {
        var (queries, library) = SmallLibrary();
        string[] expected =
        [
            "q\tdirect\t94.58\t240\t13\t0\t1\t240\t61\t300\t1.7e-108\t376.8",
            "q\treverse\t92.08\t240\t19\t0\t240\t1\t41\t280\t5.8e-103\t358.5",
            "q\tparts\t98.00\t100\t2\t0\t1\t100\t51\t150\t6.2e-47\t172.4",
            "q\tparts\t88.89\t126\t14\t4\t111\t240\t425\t550\t2.5e-46\t170.3",
            "q\tgenehom\t84.62\t13\t2\t0\t165\t177\t100\t112\t0.035\t23.7",
            "q\tparts\t83.33\t12\t2\t0\t25\t14\t64\t75\t0.11\t22.0",
            "q\tother\t100.00\t8\t0\t0\t9\t16\t56\t63\t0.11\t22.0",
            "q\tdirect\t58.33\t48\t20\t1\t61\t14\t37\t85\t0.11\t22.0",
            "q\treverse\t100.00\t8\t0\t0\t12\t19\t262\t269\t0.11\t22.0",
            "q\tgenehom\t90.91\t11\t1\t0\t99\t89\t185\t195\t0.11\t22.0",
            "q\tother\t85.00\t20\t3\t1\t44\t25\t480\t500\t0.36\t20.3",
            "g\tgenehom\t91.11\t180\t16\t0\t1\t180\t34\t213\t2.8e-69\t246.1",
            "g\tparts\t91.67\t12\t1\t0\t35\t24\t276\t287\t0.011\t24.9",
            "g\treverse\t91.67\t12\t1\t0\t78\t67\t105\t116\t0.034\t23.3",
            "g\tdirect\t90.91\t11\t1\t0\t104\t114\t329\t339\t0.034\t23.3",
            "g\tparts\t100.00\t9\t0\t0\t71\t79\t479\t487\t0.034\t23.3",
            "g\tdirect\t90.91\t11\t1\t0\t108\t98\t355\t365\t0.099\t21.7",
            "g\treverse\t90.00\t10\t1\t0\t81\t90\t135\t144\t0.099\t21.7",
            "g\tother\t100.00\t7\t0\t0\t155\t161\t258\t264\t0.29\t20.2",
            "g\tother\t85.71\t14\t2\t0\t37\t24\t409\t422\t0.29\t20.2",
            "g\tgenehom\t100.00\t7\t0\t0\t169\t163\t196\t202\t0.29\t20.2",
        ];

        Assert.That(Lines(queries, library), Is.EqualTo(expected));
    }

    [Test]
    public void ShortQueries_SmallerWordSizes_AsFasta36()
    {
        var r = new Lcg(12);
        string q1 = r.Dna(18), q2 = r.Dna(45); // ktup 1 and 2
        string s1 = r.Dna(30) + q1 + r.Dna(30);
        string s2 = r.Dna(20) + ReverseComplement(r.Mutate(q2, 6)) + r.Dna(25);
        string[] expected =
        [
            "a\ts1\t100.00\t18\t0\t0\t1\t18\t31\t48\t1.3e-07\t35.0",
            "a\ts3\t81.82\t11\t2\t0\t18\t8\t59\t69\t0.12\t15.2",
            "a\ts3\t88.89\t9\t1\t0\t1\t9\t45\t53\t0.15\t14.8",
            "a\ts2\t66.67\t15\t5\t0\t16\t2\t13\t27\t0.64\t12.6",
            "a\ts2\t100.00\t5\t0\t0\t10\t14\t31\t35\t0.99\t11.8",
            "a\ts1\t72.73\t11\t3\t0\t12\t2\t20\t30\t1\t11.8",
            "b\ts2\t100.00\t45\t0\t0\t45\t1\t21\t65\t1.3e-17\t69.5",
            "b\ts2\t70.59\t17\t5\t0\t21\t37\t29\t45\t0.25\t15.4",
            "b\ts3\t87.50\t8\t1\t0\t34\t41\t3\t10\t1.2\t12.8",
            "b\ts1\t87.50\t8\t1\t0\t27\t20\t5\t12\t1.3\t12.8",
            "b\ts3\t100.00\t6\t0\t0\t21\t16\t45\t50\t1.5\t12.5",
            "b\ts1\t75.00\t12\t3\t0\t19\t30\t23\t34\t1.5\t12.5",
        ];

        Assert.That(Lines([Sequence("a", q1), Sequence("b", q2)], [Sequence("s1", s1), Sequence("s2", s2), Sequence("s3", r.Dna(80))]),
            Is.EqualTo(expected));
    }

    [Test]
    public void LargeLibrary_RegressionStatistics_AsFasta36()
    {
        var r = new Lcg(13);
        string q = r.Dna(300);
        var library = new List<Gene>();
        for (int i = 0; i < 320; i++)
        {
            string x = r.Dna(100 + r.Next(500));
            if (i % 40 == 3)
            {
                int p = r.Next(x.Length);
                int from = r.Next(100), to = 200 + r.Next(100);
                string m = r.Mutate(q[from..to], 4 + i / 16);
                x = x[..p] + (i % 80 == 43 ? ReverseComplement(m) : m) + x[p..];
            }

            library.Add(Sequence($"s{i}", x));
        }

        string[] expected =
        [
            "q\ts3\t94.26\t244\t14\t3\t6\t251\t131\t375\t3.1e-82\t295.8",
            "q\ts43\t94.71\t227\t12\t0\t264\t38\t243\t469\t1.2e-79\t287.2",
            "q\ts203\t85.77\t260\t37\t0\t271\t12\t354\t613\t1.2e-74\t270.6",
            "q\ts83\t90.05\t211\t21\t0\t15\t225\t39\t249\t3.2e-66\t242.6",
            "q\ts123\t84.51\t226\t35\t3\t283\t57\t113\t340\t5.6e-59\t218.5",
            "q\ts283\t84.08\t201\t32\t0\t206\t6\t208\t408\t8.5e-54\t201.3",
            "q\ts163\t94.37\t142\t8\t0\t73\t214\t198\t339\t3.2e-47\t179.5",
            "q\ts243\t86.27\t153\t21\t0\t96\t248\t490\t642\t4.8e-42\t162.3",
        ];

        Assert.That(Lines([Sequence("q", q)], library), Is.EqualTo(expected));
    }

    [Test]
    public void LongSequence_ReadInOverlappingPieces_AsFasta36()
    {
        var r = new Lcg(14);
        string q = r.Dna(200);
        var x = r.Dna(400000).ToCharArray();
        // Homologs at the first piece boundary (149,990), on both strands, and in the third piece.
        foreach (var (position, m) in new[]
                 {
                     (149700, r.Mutate(q, 3)), (149900, ReverseComplement(r.Mutate(q, 10))), (320000, r.Mutate(q, 20)),
                 })
        {
            m.CopyTo(0, x, position, m.Length);
        }

        string[] expected =
        [
            "q\tchr\t99.00\t200\t2\t0\t1\t200\t149701\t149900\t5.3e-75\t273.0",
            "q\tchr\t93.50\t200\t13\t0\t200\t1\t149901\t150100\t4.3e-67\t246.7",
            "q\tchr\t87.50\t200\t25\t0\t1\t200\t320001\t320200\t1.8e-58\t218.1",
            "q\tchr\t94.44\t90\t5\t0\t200\t111\t149901\t149990\t6.6e-29\t119.9",
            "q\tchr\t98.33\t60\t1\t0\t141\t200\t149841\t149900\t8.4e-20\t89.6",
            "q\tchr\t68.42\t38\t12\t1\t101\t64\t331607\t331645\t0.13\t29.1",
        ];

        Assert.That(Lines([Sequence("q", q)], [Sequence("chr", new string(x))]), Is.EqualTo(expected));
    }

    [Test]
    public void CaseAndUracil_DoNotChangeTheResult()
    {
        var (queries, library) = SmallLibrary();
        var rna = queries.Select(q => q with { Sequence = q.Sequence!.ToLowerInvariant().Replace('t', 'u') }).ToArray();

        Assert.That(Lines(rna, library), Is.EqualTo(Lines(queries, library)));
    }

    [Test]
    public void EValueLimit_RestrictsTheReportedSequences()
    {
        var (queries, library) = SmallLibrary();

        var strict = SearchDnaFasta(queries, library, new FastaDnaSearchOptions { MaxEValue = 1e-20 });

        Assert.That(strict.Select(a => (a.QueryId, a.SubjectId)).Distinct(),
            Is.EquivalentTo(new[] { ("q", "direct"), ("q", "reverse"), ("q", "parts"), ("g", "genehom") }));
    }

    [Test]
    public void TabularRowsOfDegenerateStatistics_AreReadAndAnEmptyAlignmentNeverQualifies()
    {
        // Rows as printed by fasta36 (FASTA 36.3.8i) when the shuffle statistics degenerate.
        var rows = ParseFastaTabularAlignments("q\ts\t-100.00\t0\t0\t0\t1\t0\t1\t0\t2\t-inf\nq\ts\t100.00\t6\t0\t0\t1\t6\t60\t65\t0\tinf");

        var result = FindConservedGenesFromAlignments([], [Sequence("q", "ACGTACGT")], [], rows, [], minPercentIdentity: 0);

        Assert.That(rows.Select(r => r.BitScore), Is.EqualTo(new[] { double.NegativeInfinity, double.PositiveInfinity }));
        Assert.That(result.Single().Searches, Is.EqualTo(ConservationSearches.GeneVsGenome));
    }

    [Test]
    public void EmptyInputs_GiveNoAlignments()
    {
        var (queries, library) = SmallLibrary();

        Assert.That(SearchDnaFasta([], library), Is.Empty);
        Assert.That(SearchDnaFasta(queries, []), Is.Empty);
    }

    [Test]
    public void InvalidArguments_Throw()
    {
        var one = new[] { Sequence("a", "ACGTACGTAC") };

        Assert.Throws<ArgumentNullException>(() => SearchDnaFasta(null!, one));
        Assert.Throws<ArgumentNullException>(() => SearchDnaFasta(one, null!));
        Assert.Throws<ArgumentException>(() => SearchDnaFasta([Sequence("e", "")], one));
        Assert.Throws<ArgumentException>(() => SearchDnaFasta(one, [Sequence("p", "ACGTEF")]));
        Assert.Throws<ArgumentException>(() => SearchDnaFasta([Sequence("long", new string('A', 40001))], one));
        Assert.Throws<ArgumentOutOfRangeException>(
            () => SearchDnaFasta(one, one, new FastaDnaSearchOptions { MaxEValue = 0 }));
        Assert.Throws<ArgumentOutOfRangeException>(
            () => SearchDnaFasta(one, one, new FastaDnaSearchOptions { ShuffleSeed = 0 }));
    }

    [Test]
    public void ConservedGenes_GeneFoundInTheOtherGenomeByTheNativeDnaSearch()
    {
        var (queries, library) = SmallLibrary();

        var result = FindConservedGenesFromAlignments([], queries, [], [], [], otherGenome: library);

        Assert.That(result.Select(r => (r.GeneId, r.Searches)), Is.EqualTo(new[]
        {
            ("q", ConservationSearches.GeneVsGenome), ("g", ConservationSearches.GeneVsGenome),
        }));
        var unrelated = FindConservedGenesFromAlignments([], queries, [], [], [], otherGenome: [library[3]]);
        Assert.That(unrelated.Select(r => r.Conserved), Is.All.False);
        Assert.Throws<ArgumentException>(
            () => FindConservedGenesFromAlignments([], queries, [], [], [], fastaOptions: new FastaDnaSearchOptions()));
    }
}
