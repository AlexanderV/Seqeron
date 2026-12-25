using NUnit.Framework;
using Seqeron.Genomics.Analysis;
using static Seqeron.Genomics.Analysis.ComparativeGenomics;

namespace Seqeron.Genomics.Tests.Unit.Analysis;

/// <summary>
/// Tettelin et al. (2005, PNAS 102:13950) gene conservation from the three FASTA searches (COMPGEN-COMPARE-001).
/// The alignments are real output of FASTA 36.3.8i (Debian package fasta3): <c>ssearch36 -m 8 -q A.faa B.faa</c>,
/// <c>fasta36 -m 8 -q A.fna B.fna</c>, <c>tfasty36 -m 8 -q A.faa B.fna</c> on a constructed strain pair. The expected
/// sets were obtained independently by applying the paper's rule (one alignment, identity >= 50%, aligned query span >= 50%
/// of the protein / gene length) to those files in Python.
/// </summary>
[TestFixture]
public class ComparativeGenomics_TettelinConservation_Tests
{
    private static readonly (string Id, string Sequence)[] ProteinsA =
    {
        ("annotated", "MFWDKESRSPHESAPQYARKIWEMAAAVAPHQATIRSVINIIRLAQVEGLEMTQTHLLWSTPWCSIPQGNVNDRTEGTPNSASCLYWWPG"),
        ("unannotated", "MGTIAHVVIPTNWNRKVYAPTFTVHQCSNWVHTQSNQNAVVYYMRYAIGVWGDVKCDDARAKIKEYGNLDGGKTGKLRMSSEALPMQHKE"),
        ("frameshift", "MKTHYQAIAPFCGRTQVITRITAPWMQCLFHCLDDLLGQWKFAVCWHWRGYTCPHNEHWQWHSEPLTSAMYPLAGHMWFMQHKEPVNVSV"),
        ("diverged", "MIDCDFGGVHKMYTKNMMELIYSFWVEMCQDPFFMEYWPDWVIWDKNLWVERKECLAYADQECHIWQGERGIGEQPVLVKSMEHMCAALY"),
        ("absent", "MMRPMPDDMYREKHYVSNKGVHLHINDKDRDWMIPLCMGMWLIMEVYWYDIIAIPDKVDDAALNSSFETMDTGGFFMLETYLFHFVCMYV"),
        ("short", "MHGLQVGCIKDRQVKVRVRAPMGKSAQWACNWFWFFKKPWPGYDISAGTMTRIIMSSIQMVYKICDTNGTHLLLVNGRYDEYTWPGFKQH"),
    };

    private static readonly (string Id, string Sequence)[] GenesA =
    {
        ("annotated", "ATGTTTTGGGACAAGGAGAGTCGCAGTCCTCATGAGAGCGCTCCACAATATGCTCGGAAAATCTGGGAGATGGCAGCGGCCGTGGCCCCTCACCAGGCTACAATCCGCTCGGTTATTAACATAATTCGTCTGGCCCAGGTCGAAGGATTGGAAATGACACAGACGCATCTACTTTGGTCGACTCCCTGGTGTTCAATTCCTCAAGGTAACGTCAATGACAGAACAGAGGGAACACCTAATTCGGCGTCATGCCTATACTGGTGGCCTGGGTAA"),
        ("unannotated", "ATGGGGACCATAGCTCACGTCGTGATACCGACAAATTGGAATCGAAAAGTGTACGCGCCAACTTTCACCGTACATCAGTGTAGCAACTGGGTCCATACTCAGTCAAACCAGAATGCGGTAGTGTATTACATGCGATATGCGATTGGAGTTTGGGGTGATGTCAAATGCGACGACGCCAGAGCCAAAATCAAGGAATATGGAAACCTAGATGGCGGAAAGACAGGCAAGCTACGGATGTCGTCAGAGGCCCTTCCCATGCAGCACAAGGAATAA"),
        ("frameshift", "ATGAAGACCCATTATCAGGCCATAGCACCGTTTTGTGGCAGGACGCAGGTAATCACCCGTATAACCGCACCTTGGATGCAGTGCCTCTTTCATTGTTTAGATGATCTGTTAGGGCAGTGGAAGTTTGCCGTTTGTTGGCATTGGCGGGGGTATACCTGTCCACACAACGAACACTGGCAGTGGCATTCCGAACCTTTAACTTCGGCAATGTACCCCCTCGCCGGCCATATGTGGTTTATGCAGCACAAAGAACCGGTAAATGTTAGTGTTTAA"),
        ("diverged", "ATGATAGATTGTGACTTTGGGGGTGTCCATAAGATGTACACCAAGAACATGATGGAGCTGATATATTCCTTTTGGGTAGAGATGTGCCAGGATCCGTTTTTCATGGAGTATTGGCCCGATTGGGTGATTTGGGATAAGAACTTATGGGTTGAAAGAAAAGAGTGTCTCGCGTATGCAGATCAGGAGTGTCACATTTGGCAAGGAGAGAGGGGCATCGGGGAACAGCCTGTGTTGGTCAAGTCAATGGAGCATATGTGCGCTGCACTGTATTAA"),
        ("absent", "ATGATGCGACCGATGCCTGACGACATGTATCGTGAGAAGCACTACGTATCAAACAAGGGTGTTCATCTTCACATCAATGACAAGGACCGGGACTGGATGATACCTTTGTGTATGGGAATGTGGCTTATAATGGAGGTATACTGGTATGATATTATCGCCATACCCGATAAAGTGGATGATGCAGCTTTGAACTCTAGCTTTGAAACCATGGACACTGGAGGGTTCTTTATGCTAGAGACCTACCTCTTCCATTTCGTTTGCATGTATGTTTAA"),
        ("short", "ATGCACGGGTTACAGGTGGGTTGCATCAAAGATCGACAAGTTAAGGTAAGAGTAAGAGCGCCGATGGGGAAGTCCGCGCAATGGGCATGTAACTGGTTCTGGTTCTTCAAAAAACCTTGGCCGGGATACGACATCAGCGCGGGAACGATGACTCGGATCATTATGTCCTCTATTCAGATGGTCTACAAGATCTGCGACACAAACGGAACGCATCTGCTCCTCGTGAATGGTCGCTATGATGAATATACTTGGCCCGGGTTTAAGCAACATTAA"),
    };

    // Strain B predicts proteins only for b_annotated, b_diverged and the truncated b_short.
    private static readonly string SsearchOutput = string.Join("\n",
        "annotated\tb_annotated\t100.00\t90\t0\t0\t1\t90\t1\t90\t1.1e-57\t203.8",
        "annotated\tb_short\t25.00\t12\t9\t0\t77\t88\t23\t34\t1.5\t12.2",
        "annotated\tb_diverged\t29.41\t17\t12\t0\t52\t68\t17\t33\t2\t12.8",
        "unannotated\tb_diverged\t31.43\t35\t24\t12\t24\t67\t1\t38\t0.3\t16.3",
        "unannotated\tb_short\t50.00\t14\t7\t3\t16\t30\t17\t32\t1.9\t11.7",
        "unannotated\tb_annotated\t21.43\t14\t11\t0\t13\t26\t3\t16\t2.2\t12.6",
        "frameshift\tb_short\t45.45\t22\t12\t11\t16\t48\t13\t34\t0.51\t14.0",
        "frameshift\tb_diverged\t40.00\t15\t9\t1\t37\t51\t54\t69\t1.1\t14.0",
        "frameshift\tb_annotated\t26.47\t34\t25\t1\t15\t48\t53\t87\t1.9\t13.0",
        "diverged\tb_diverged\t48.89\t90\t46\t0\t1\t90\t1\t90\t1.4e-17\t70.6",
        "diverged\tb_annotated\t21.05\t38\t30\t3\t42\t82\t1\t38\t0.75\t14.8",
        "diverged\tb_short\t20.83\t24\t19\t0\t43\t66\t9\t32\t3\t9.5",
        "absent\tb_diverged\t41.67\t12\t7\t2\t38\t51\t54\t65\t0.79\t14.7",
        "absent\tb_annotated\t50.00\t6\t3\t0\t32\t37\t59\t64\t1.5\t13.5",
        "absent\tb_short\t33.33\t12\t8\t3\t28\t42\t24\t35\t2.1\t11.3",
        "short\tb_short\t100.00\t35\t0\t0\t1\t35\t1\t35\t3.6e-18\t71.1",
        "short\tb_annotated\t80.00\t5\t1\t0\t82\t86\t86\t90\t1.6\t13.3",
        "short\tb_diverged\t39.13\t23\t14\t6\t18\t46\t50\t72\t1.8\t13.1");

    private static readonly string FastaOutput = string.Join("\n",
        "annotated\tB\t100.00\t273\t0\t0\t1\t273\t121\t393\t2.1e-100\t350.1",
        "annotated\tB\t62.22\t45\t17\t0\t168\t124\t244\t288\t0.0024\t27.7",
        "unannotated\tB\t100.00\t273\t0\t0\t273\t1\t514\t786\t4.3e-83\t292.6",
        "unannotated\tB\t93.33\t15\t1\t0\t256\t270\t1142\t1156\t0.0066\t26.2",
        "frameshift\tB\t100.00\t271\t0\t2\t1\t273\t907\t1177\t1.1e-93\t327.8",
        "frameshift\tB\t93.33\t15\t1\t0\t252\t238\t517\t531\t0.0055\t26.5",
        "diverged\tB\t58.91\t258\t106\t5\t14\t273\t1310\t1570\t8.1e-18\t75.8",
        "diverged\tB\t76.19\t21\t5\t1\t268\t247\t155\t175\t0.062\t22.9",
        "absent\tB\t70.97\t31\t9\t2\t4\t34\t530\t562\t0.012\t25.4",
        "absent\tB\t92.31\t13\t1\t0\t71\t59\t1326\t1338\t0.024\t24.3",
        "short\tB\t100.00\t105\t0\t0\t1\t105\t1691\t1795\t1.5e-40\t151.3",
        "short\tB\t60.00\t30\t12\t0\t176\t147\t1402\t1431\t0.047\t23.4");

    private static readonly string TfastyOutput = string.Join("\n",
        "annotated\tB\t100.00\t90\t0\t0\t1\t90\t121\t387\t3.7e-54\t194.9",
        "annotated\tB\t32.20\t59\t40\t5\t7\t68\t772\t951\t0.011\t23.8",
        "annotated\tB\t24.14\t29\t22\t0\t42\t70\t288\t205\t0.066\t21.3",
        "unannotated\tB\t100.00\t90\t0\t0\t1\t90\t786\t520\t4.5e-58\t207.9",
        "unannotated\tB\t31.91\t47\t31\t7\t6\t51\t1568\t1415\t0.0026\t26.0",
        "unannotated\tB\t100.00\t5\t0\t0\t86\t90\t1142\t1153\t0.034\t22.2",
        "frameshift\tB\t97.83\t92\t0\t2\t1\t90\t907\t1171\t1.4e-50\t183.0",
        "frameshift\tB\t34.55\t55\t34\t6\t25\t79\t502\t661\t0.0017\t26.6",
        "frameshift\tB\t100.00\t5\t0\t0\t80\t84\t531\t520\t0.096\t20.7",
        "diverged\tB\t48.89\t90\t46\t0\t1\t90\t1298\t1564\t1e-22\t90.5",
        "diverged\tB\t35.29\t17\t10\t1\t29\t44\t1111\t1068\t0.074\t21.1",
        "absent\tB\t44.44\t9\t5\t0\t1\t9\t268\t245\t0.061\t21.4",
        "absent\tB\t45.45\t11\t6\t0\t33\t43\t1112\t1141\t0.076\t21.1",
        "short\tB\t87.80\t41\t5\t0\t1\t41\t1691\t1810\t3.7e-25\t98.6",
        "short\tB\t24.59\t61\t46\t1\t16\t76\t1445\t1627\t0.00038\t28.8",
        "short\tB\t58.33\t12\t5\t8\t22\t41\t173\t205\t0.0069\t24.6",
        "short\tB\t31.43\t35\t24\t2\t7\t41\t380\t487\t0.0069\t24.6",
        "short\tB\t42.86\t28\t16\t5\t10\t37\t571\t476\t0.12\t20.4",
        "short\tB\t41.67\t12\t7\t0\t1\t12\t99\t67\t0.062\t21.4");

    private const ConservationSearches All = ConservationSearches.ProteinVsProteins
        | ConservationSearches.GeneVsGenome | ConservationSearches.ProteinVsGenome;

    private static Gene[] ToGenes((string Id, string Sequence)[] rows) =>
        rows.Select((r, i) => new Gene(r.Id, "A", i * 1000, i * 1000 + r.Sequence.Length, '+', r.Sequence)).ToArray();

    private static IReadOnlyList<GeneConservation> Run(string ssearch, string fasta, string tfasty) =>
        FindConservedGenesFromAlignments(ToGenes(ProteinsA), ToGenes(GenesA), ParseFastaTabularAlignments(ssearch),
            ParseFastaTabularAlignments(fasta), ParseFastaTabularAlignments(tfasty));

    [Test]
    public void ThreeSearches_Fasta36Output_MatchesIndependentApplicationOfTheRule()
    {
        var result = Run(SsearchOutput, FastaOutput, TfastyOutput);

        Assert.That(result, Is.EqualTo(new[]
        {
            new GeneConservation("annotated", All),
            new GeneConservation("unannotated", ConservationSearches.GeneVsGenome | ConservationSearches.ProteinVsGenome),
            new GeneConservation("frameshift", ConservationSearches.GeneVsGenome | ConservationSearches.ProteinVsGenome),
            // 48.89% amino-acid identity (ssearch, tfasty) but 58.91% over 258 of 273 nt.
            new GeneConservation("diverged", ConservationSearches.GeneVsGenome),
            new GeneConservation("absent", ConservationSearches.None),
            // 35 of 90 codons survive: 100% identity over less than half of the gene.
            new GeneConservation("short", ConservationSearches.None),
        }));
        Assert.That(result.Count(r => r.Conserved), Is.EqualTo(4));
    }

    [Test]
    public void ProteinSearchAlone_MissesGenesWithoutAPredictedProtein()
    {
        var result = Run(SsearchOutput, "", "");

        Assert.That(result.Where(r => r.Conserved).Select(r => r.GeneId), Is.EqualTo(new[] { "annotated" }));
    }

    [Test]
    public void Thresholds_AreInclusive_AndOneAlignmentMustMeetBoth()
    {
        var proteins = new[] { new Gene("g", "A", 0, 30, '+', "MKVLAWGHST*") };   // 10 residues, '*' not counted
        var genes = new[] { new Gene("g", "A", 0, 30, '+', "ATGAAAGTTCTGGCTTGGGGTCACTCTACCTAA") }; // 33 nt
        ConservationSearches Searches(string ssearch = "", string fasta = "") => FindConservedGenesFromAlignments(
            proteins, genes, ParseFastaTabularAlignments(ssearch), ParseFastaTabularAlignments(fasta),
            Array.Empty<FastaAlignment>()).Single().Searches;
        static string Row(double identity, int start, int end) => string.Create(System.Globalization.CultureInfo.InvariantCulture,
            $"g\th\t{identity}\t9\t0\t0\t{start}\t{end}\t1\t9\t1e-3\t20\n");

        Assert.That(Searches(Row(50, 1, 5)), Is.EqualTo(ConservationSearches.ProteinVsProteins), "exactly 50% / 50%");
        Assert.That(Searches(Row(49.99, 1, 10)), Is.EqualTo(ConservationSearches.None));
        Assert.That(Searches(Row(100, 1, 4)), Is.EqualTo(ConservationSearches.None));
        Assert.That(Searches(Row(100, 1, 4) + Row(100, 5, 8) + Row(40, 1, 10)), Is.EqualTo(ConservationSearches.None),
            "alignments are not added up");
        Assert.That(Searches(fasta: Row(60, 17, 1)), Is.EqualTo(ConservationSearches.GeneVsGenome), "reverse strand: 17/33");
        Assert.That(Searches(fasta: Row(60, 1, 16)), Is.EqualTo(ConservationSearches.None), "16/33");
    }

    [Test]
    public void Parse_SkipsCommentLines_AndRejectsOtherFormats()
    {
        var parsed = ParseFastaTabularAlignments("# FASTA 36.3.8i\n# Fields: query id, ...\n\n"
            + "g1\tchr\t100.00\t150\t0\t0\t1\t150\t3453\t3007\t1.5e-94\t331.6\r\n");

        Assert.That(parsed, Is.EqualTo(new[] { new FastaAlignment("g1", "chr", 100, 1, 150, 1.5e-94, 331.6) }));
        Assert.Throws<FormatException>(() => ParseFastaTabularAlignments("g1\tchr\t100"));
        Assert.Throws<ArgumentNullException>(() => ParseFastaTabularAlignments(null!));
    }

    [Test]
    public void InvalidInput_Throws()
    {
        var one = new[] { new Gene("g", "A", 0, 9, '+', "MKV") };
        var none = Array.Empty<FastaAlignment>();
        var unknown = new[] { new FastaAlignment("x", "h", 100, 1, 3, 0, 1) };
        var outside = new[] { new FastaAlignment("g", "h", 100, 1, 4, 0, 1) };

        Assert.Throws<ArgumentException>(() => FindConservedGenesFromAlignments(one, one, unknown, none, none));
        Assert.Throws<ArgumentException>(() => FindConservedGenesFromAlignments(one, one, none, outside, none));
        Assert.Throws<ArgumentException>(() => FindConservedGenesFromAlignments(
            new[] { one[0], one[0] }, one, none, none, none));
        Assert.Throws<ArgumentException>(() => FindConservedGenesFromAlignments(
            new[] { new Gene("g", "A", 0, 9, '+') }, one, none, none, none));
        Assert.Throws<ArgumentNullException>(() => FindConservedGenesFromAlignments(one, one, null!, none, none));
        Assert.Throws<ArgumentOutOfRangeException>(() => FindConservedGenesFromAlignments(
            one, one, none, none, none, minPercentIdentity: 101));
        Assert.Throws<ArgumentOutOfRangeException>(() => FindConservedGenesFromAlignments(
            one, one, none, none, none, minCoverage: double.NaN));
    }
}
