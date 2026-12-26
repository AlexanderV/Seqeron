using NUnit.Framework;
using Seqeron.Genomics.Analysis;
using static Seqeron.Genomics.Analysis.ComparativeGenomics;

namespace Seqeron.Genomics.Tests.Unit.Analysis;

/// <summary>
/// Native ssearch (<see cref="ComparativeGenomics.SearchProteinsSsearch"/>, COMPGEN-COMPARE-001) against FASTA 36.3.8i.
/// The sequences come from a Park-Miller generator, so the reference inputs are reproducible. The large-library rows are
/// the output of the Debian package binary (<c>ssearch36 -q -m 8 -T 1</c>); the small-library rows need FASTA's clock seed
/// fixed and are the output of the same source built with the seed read from the environment (seed 33).
/// </summary>
[TestFixture]
public class ComparativeGenomics_Ssearch_Tests
{
    private static readonly string[] LargeLibraryRows =
    {
        "q0\ts40\t79.82\t109\t22\t56\t8\t120\t7\t167\t1.1e-26\t109.5",
        "q0\ts3\t63.03\t119\t44\t7\t1\t120\t21\t145\t3.7e-23\t97.8",
        "q0\ts246\t24.49\t98\t74\t20\t7\t115\t4\t110\t4.3\t20.8",
        "q0\ts452\t32.31\t65\t44\t20\t37\t102\t8\t91\t5.5\t20.5",
        "q0\ts55\t28.97\t107\t76\t22\t1\t119\t7\t123\t6.1\t20.5",
        "q0\ts462\t24.49\t49\t37\t9\t48\t96\t3\t60\t6.3\t19.3",
        "q0\ts368\t28.07\t57\t41\t9\t50\t106\t85\t150\t6.3\t20.5",
        "q0\ts510\t22.22\t54\t42\t5\t65\t120\t33\t89\t6.6\t20.0",
        "q0\ts306\t23.33\t60\t46\t8\t26\t91\t16\t77\t7.4\t20.3",
        "q0\ts516\t26.83\t41\t30\t12\t48\t100\t9\t49\t7.5\t19.2",
        "q0\ts228\t32.76\t58\t39\t11\t62\t119\t54\t122\t8\t20.1",
        "q0\ts105\t45.83\t24\t13\t6\t92\t117\t7\t34\t8.3\t18.5",
        "q0\ts96\t38.64\t44\t27\t4\t68\t112\t23\t69\t8.7\t20.0",
        "q0\ts170\t28.85\t52\t37\t11\t39\t101\t20\t71\t9.5\t19.6",
        "q1\ts111\t56.25\t64\t28\t6\t5\t71\t5\t71\t1.3e-08\t47.7",
        "q1\ts514\t29.63\t27\t19\t0\t19\t45\t8\t34\t1.9\t19.7",
        "q1\ts206\t30.00\t50\t35\t9\t22\t74\t36\t91\t2.7\t21.0",
        "q1\ts59\t38.30\t47\t29\t9\t16\t65\t55\t107\t4\t20.2",
        "q1\ts195\t34.38\t32\t21\t3\t23\t55\t30\t63\t8.1\t19.1",
        "q1\ts508\t33.33\t33\t22\t6\t19\t56\t108\t141\t8.4\t19.4",
        "q1\ts394\t56.25\t16\t7\t3\t8\t23\t45\t63\t8.5\t19.2",
        "q1\ts253\t31.11\t45\t31\t6\t5\t50\t9\t58\t9.2\t18.8",
        "q1\ts496\t32.00\t25\t17\t1\t22\t46\t61\t86\t9.5\t18.5",
    };

    private static readonly string[] SmallLibraryRows =
    {
        "q0\ts1\t79.82\t109\t22\t56\t8\t120\t7\t167\t1.1e-24\t97.7",
        "q0\ts0\t63.03\t119\t44\t7\t1\t120\t21\t145\t1.5e-21\t87.3",
        "q0\ts4\t28.57\t49\t35\t11\t40\t99\t54\t102\t4.4\t15.4",
        "q0\ts14\t29.41\t17\t12\t0\t20\t36\t77\t93\t4.6\t15.6",
        "q0\ts3\t28.21\t39\t28\t5\t28\t71\t10\t48\t7\t14.7",
        "q0\ts9\t25.53\t47\t35\t5\t25\t71\t67\t118\t7.9\t14.5",
        "q1\ts2\t56.25\t64\t28\t6\t5\t71\t5\t71\t2.2e-08\t41.8",
        "q1\ts9\t30.00\t50\t35\t9\t22\t74\t36\t91\t0.23\t19.4",
        "q1\ts0\t47.62\t21\t11\t7\t14\t35\t118\t144\t2.6\t15.9",
        "q1\ts14\t30.30\t33\t23\t3\t23\t58\t104\t136\t5.2\t14.7",
        "q1\ts7\t47.62\t21\t11\t5\t3\t27\t55\t76\t6.9\t14.1",
        "q1\ts1\t38.10\t21\t13\t9\t27\t56\t66\t86\t7.8\t14.1",
        "q1\ts10\t47.37\t19\t10\t2\t25\t45\t20\t38\t8.9\t12.4",
    };

    private const string Residues = "ACDEFGHIKLMNPQRSTVWY";

    private static (Gene[] Queries, Gene[] Large, Gene[] Small) Sequences()
    {
        long state = 1;
        int Next(int n)
        {
            state = 16807 * state % 2147483647;
            return (int)(state % n);
        }

        string Random(int length) => new(Enumerable.Range(0, length).Select(_ => Residues[Next(20)]).ToArray());

        string Mutate(string text, int substitutionPercent, int indelPercent)
        {
            var result = new System.Text.StringBuilder();
            foreach (char c in text)
            {
                int r = Next(100);
                if (r < indelPercent) continue;
                if (r < 2 * indelPercent)
                {
                    result.Append(Residues[Next(20)]).Append(c);
                    continue;
                }

                result.Append(Next(100) < substitutionPercent ? Residues[Next(20)] : c);
            }

            return result.ToString();
        }

        string[] queries = { Random(120), Random(75) };
        var library = new List<string>();
        for (int i = 0; i < 520; i++)
        {
            if (i == 3) library.Add(Random(20) + Mutate(queries[0], 30, 3) + Random(15));
            else if (i == 40) library.Add(Mutate(queries[0][..60], 10, 2) + Random(50) + Mutate(queries[0][60..], 45, 2));
            else if (i == 111) library.Add(Mutate(queries[1], 55, 4));
            else library.Add(Random(40 + Next(120)));
        }

        static Gene[] Genes(string prefix, IEnumerable<string> sequences) =>
            sequences.Select((s, i) => new Gene(prefix + i, "g", 0, s.Length, '+', s)).ToArray();

        var small = new[] { library[3], library[40], library[111] }.Concat(library.Skip(200).Take(12));
        return (Genes("q", queries), Genes("s", library), Genes("s", small));
    }

    [Test]
    public void LibraryOf520_RegressionStatistics_MatchesSsearch36()
    {
        var (queries, large, _) = Sequences();

        var rows = SearchProteinsSsearch(queries, large).Select(a => a.ToTabularLine());

        Assert.That(rows, Is.EqualTo(LargeLibraryRows));
    }

    [Test]
    public void LibraryOf15_ShuffleStatistics_MatchesSsearch36WithTheSameSeed()
    {
        var (queries, _, small) = Sequences();

        var rows = SearchProteinsSsearch(queries, small, new SsearchOptions { ShuffleSeed = 33 })
            .Select(a => a.ToTabularLine());

        Assert.That(rows, Is.EqualTo(SmallLibraryRows));
    }

    [Test]
    public void UAgainstStopIsAnIdentity_AndAZeroScoreSequenceIsListedEmpty_AsSsearch36()
    {
        var query = new[] { new Gene("q", "g", 0, 21, '+', "wwhhmmwwyyUwwhhmmwwyy") };
        var library = new[]
        {
            new Gene("s", "g", 0, 21, '+', "WWHHMMWWYY*WWHHMMWWYY"),
            new Gene("t", "g", 0, 5, '+', "PPPPP"),
        };

        var rows = SearchProteinsSsearch(query, library);

        // ssearch36 -m 8 lines without the seed-dependent E() and bit score.
        Assert.That(rows.Select(a => string.Join('\t', a.ToTabularLine().Split('\t').Take(10))), Is.EqualTo(new[]
        {
            "q\ts\t100.00\t21\t0\t0\t1\t21\t1\t21",
            "q\tt\t-100.00\t0\t0\t0\t1\t0\t1\t0",
        }));
        Assert.That(rows[0].ToFastaAlignment().PercentIdentity, Is.EqualTo(100.0));
    }

    [Test]
    public void EmptyLibrary_GivesNoAlignments_AndInvalidInputIsRejected()
    {
        var one = new[] { new Gene("g", "g", 0, 4, '+', "MKVL") };
        var bad = new[] { new Gene("g", "g", 0, 4, '+', "MK1L") };

        Assert.That(SearchProteinsSsearch(one, Array.Empty<Gene>()), Is.Empty);
        Assert.Throws<ArgumentNullException>(() => SearchProteinsSsearch(null!, one));
        Assert.Throws<ArgumentNullException>(() => SearchProteinsSsearch(one, null!));
        Assert.Throws<ArgumentException>(() => SearchProteinsSsearch(bad, one));
        Assert.Throws<ArgumentException>(() => SearchProteinsSsearch(one, bad));
        Assert.Throws<ArgumentOutOfRangeException>(
            () => SearchProteinsSsearch(one, one, new SsearchOptions { GapExtend = 0 }));
        Assert.Throws<ArgumentOutOfRangeException>(
            () => SearchProteinsSsearch(one, one, new SsearchOptions { MaxEValue = 0 }));
        Assert.Throws<ArgumentOutOfRangeException>(
            () => SearchProteinsSsearch(one, one, new SsearchOptions { ShuffleSeed = 0 }));
    }

    [Test]
    public void GapCostsSeedAndQueryLengthAreBounded()
    {
        var one = new[] { new Gene("g", "g", 0, 4, '+', "MKVL") };
        var longQuery = new[] { new Gene("g", "g", 0, 40001, '+', new string('M', 40001)) };

        foreach (var options in new SsearchOptions[]
        {
            new() { GapOpen = -1 }, new() { GapOpen = 32768 }, new() { GapOpen = int.MaxValue },
            new() { GapExtend = 32768 }, new() { GapExtend = int.MaxValue }, new() { ShuffleSeed = int.MaxValue },
        })
            Assert.Throws<ArgumentOutOfRangeException>(() => SearchProteinsSsearch(one, one, options), options.ToString());

        Assert.Throws<ArgumentException>(() => SearchProteinsSsearch(longQuery, one));
        Assert.Throws<ArgumentOutOfRangeException>(
            () => SearchDnaFasta(one, one, new FastaDnaSearchOptions { ShuffleSeed = int.MaxValue }));
        Assert.Throws<ArgumentOutOfRangeException>(
            () => SearchTranslatedDnaTfasty(one, one, new TfastySearchOptions { ShuffleSeed = int.MaxValue }));
    }

    // A gap cost no alignment can pay: the 6-residue deletion splits the alignment into ungapped ones, at the largest
    // accepted costs as at costs of 300 (the coordinates ssearch36 -p -f -300 prints for such a pair).
    [Test]
    public void LargestGapCosts_GiveUngappedAlignments()
    {
        var (queries, _, _) = Sequences();
        string q = queries[0].Sequence![..80];
        var query = new[] { new Gene("q", "g", 0, 80, '+', q) };
        var library = new[]
        {
            new Gene("a", "g", 0, 80, '+', q),
            new Gene("b", "g", 0, 74, '+', q.Remove(30, 6)),
        };

        static IEnumerable<string> Coordinates(IEnumerable<SsearchAlignment> rows) =>
            rows.Select(a => string.Join('\t', a.ToTabularLine().Split('\t').Take(10)));

        var largest = SearchProteinsSsearch(query, library, new SsearchOptions { GapOpen = 32767, GapExtend = 32767 });

        Assert.That(Coordinates(largest).Take(2), Is.EqualTo(new[]
        {
            "q\ta\t100.00\t80\t0\t0\t1\t80\t1\t80",
            "q\tb\t100.00\t44\t0\t0\t37\t80\t31\t74",
        }));
        Assert.That(largest.All(a => a.GapResidues == 0), Is.True);
    }

    // ssearch36 -p on poly-alanine against itself prints one row. Without -p, ssearch36 takes the query for DNA (more
    // than 85 % A C G T U N) and adds an empty reverse-strand row, which the DNA search of this port prints as fasta36 -n.
    [Test]
    public void PolyAlanine_IsAProteinForSsearch_AndTheDnaSearchListsBothStrands()
    {
        var query = new[] { new Gene("q", "g", 0, 36, '+', new string('A', 36)) };

        Assert.That(SearchProteinsSsearch(query, query).Select(a => a.ToTabularLine()), Is.EqualTo(new[]
        {
            "q\tq\t100.00\t36\t0\t0\t1\t36\t1\t36\t7.1e-24\t87.2",
        }));
        Assert.That(SearchDnaFasta(query, query).Select(a => a.ToTabularLine()), Is.EqualTo(new[]
        {
            "q\tq\t100.00\t36\t0\t0\t1\t36\t1\t36\t3.5e-24\t88.2",
            "q\tq\t-100.00\t0\t0\t0\t36\t37\t1\t0\t1\t-17.1",
        }));
    }

    [Test]
    public void TettelinRule_RunsTheProteinSearchNatively()
    {
        var (queries, large, _) = Sequences();
        var proteins = queries.Select(q => q with { Sequence = q.Sequence + "*" }).ToArray();
        var none = Array.Empty<FastaAlignment>();

        var result = FindConservedGenesFromAlignments(proteins, Array.Empty<Gene>(), none, none, none,
            otherProteins: large);

        // q0: 79.82% over 113 of 120 residues; q1: 56.25% over 67 of 75 (rows above).
        Assert.That(result, Is.EqualTo(new[]
        {
            new GeneConservation("q0", ConservationSearches.ProteinVsProteins),
            new GeneConservation("q1", ConservationSearches.ProteinVsProteins),
        }));
        Assert.That(FindConservedGenesFromAlignments(proteins, Array.Empty<Gene>(), none, none, none,
            otherProteins: large.Skip(200).ToArray()).Any(r => r.Conserved), Is.False);
        Assert.Throws<ArgumentException>(() => FindConservedGenesFromAlignments(
            proteins, Array.Empty<Gene>(), none, none, none, ssearchOptions: new SsearchOptions()));
    }
}
