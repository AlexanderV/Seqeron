using System.Globalization;
using NUnit.Framework;
using Seqeron.Genomics.Metagenomics;
using static Seqeron.Genomics.Metagenomics.MetagenomicsAnalyzer;

namespace Seqeron.Genomics.Tests.Unit.Metagenomics;

/// <summary>
/// Resistance detection from reads (META-RESIST-001, B17 WP22): KMA read mapping, ResFinder acquired genes and
/// PointFinder. Every expected value is the output of ResFinder 4.7.3 run with read input and <c>kma</c> 1.4.14 (or of
/// <c>kma</c> itself) on the data below, produced by tools/review/oracles/B17/kma_fixture.py (random databases and
/// reads: kma_oracle.py, kma_resfinder_oracle.py). The PointFinder database is that of
/// <see cref="MetagenomicsAnalyzer_PointFinder_Tests"/>.
/// </summary>
[TestFixture]
public class MetagenomicsAnalyzer_ReadResistance_Tests
{
    private static readonly (string GeneId, string Sequence, string Name, string AntibioticClass)[] Acquired =
    {
        ("qnrX_1_FIX010", "ATGTAGCGCAGGATTTACCCGTGTCTACTCGTGCATAAGGCAGGCGTGGCCAGAGTGCTGCCATGACTGGTATCCAACGACTAAGGGGTCACTTGGTCTTCTGACTCGGCAAATGTATACCCAATTCGTGGAAATTAGTCAAGTTAACCAGTTTCGCATCTACCATTCGCTTATTGCCTGACGTCGATATGGGGTATTTATCACGTTAGGTTGAAGCTAAATGCTTGCGACGGCCGTCCTCGAAGGGATCTGACGTCAACTAAAAGTACCTTGCATTCATTAACGACGAACTACCACTAA", "qnrX", "quinolone"),
        ("qnrX_2_FIX011", "ATGTAGCGCAGGATTTACCCTTGTCTACTCGTGCATAAGGCAGGCGTGGCCAGAGTGCTGCCATGACTGGAATCCAACGACTAAGGGGTCACTTGGTCTTCTGACTCGGCAAATGTATACCCAATTCGTGGAAATTAGTCAAGTTAACCATTTTCGCATCTACCATTCGCTTATTGCCTGACGTCGATATGGGGTATTTAACACGTTAGGTTGAAGCTAAATGCTTGCGACGGCCGTCCTCGAAGGGATCTGACGTCAACAAAAAGTACCTTGCATTCATTAACGACGAACTACCACTAA", "qnrX", "quinolone"),
        ("ermY_1_FIX020", "ATGGTAACTACCTTTGTTAAGCGCTTCTGAAAGGCAACTTATTTTCGCACGGTGTCGTCCGGCACGAGCGCCAGCGGTAGGCCCTCTTTTGAGGGCTGTGATGGTCGAGCCAAGTGGATGCAGGGAAGAGCTTTGCACCGCTATGGTACAACAGAACTTTCATAGGACAAGTCATGCCCATGAATTGCTTAACTTCATAGATCATTATCCGGATAGCTGCAGCTGGCACTACCCCACTAG", "ermY", "macrolide"),
    };

    private static readonly string[] AcquiredContigs = { "TAGCAGGCCATCCGTTCCCCGGTCGCTGAGTTCGGTAAAGTCTCGAACGGCAATTCACGTGCCAGCGAAGTCTGTCGACTCTCGTGCGGACATCACGCCGCTTGATGCTAAACTTGTATGCCCTGAGCAATGGGAAGCAGACATGGGCTCATGTAGCGCAGGATTTACCCGTGTCTACTCGTGCATAAGGAAGGCGTGGCCAGAGTGCTGCCATGACTGGTATCCAACGACTAAGGGGTCACTTGGTCTTCTGACTCGGCAAATGTATACCCAATTCGTGGAAATTAGTCAAGTTAACCAGTTTCGCATCTACCATTCGCTTATTGCCTGACGTCGATATGGGGTATTTATCACGTTAGGTTGAAGCTAAATGCTTGCGACGGCCGTCCTCGAAGGGATCTGACGTCAACTAAAAGTACCTTGCATTCATTAACGACGAACTACCACTAAGACCCGGTCCCAAATACTTTTACAGGAGCACTCCAGCTGTTTCTTATCCACCCCTCGCGGCACAAACTGTGTAAAGTTGTATAACATCACTCGGGGCAGTCTCAACTAGTGCCTTGGGGGAGATACCCGTCCATTAGTTTAGTAGAGTCC", "TCGAGGAAGTAAATTAACGCCTTAATCTCAGAGCAGATTGGATTGAATTGCAAAGTTTATATACCCTTGATGCACGCGATGTGATCTAACTTACCCGAGCATTCTATGTGACTCATGTGAGGCCGCCGAACTATCCGGTGCCCTCCGTCGATGGTAACTACCTTTGTTAAGCGCTTCTGAAAGGCAACTTATTTTCGCACGGTGTCGTCCGGCACGAGCGCCAGCGGTAGGCCCTCTTTTGAGGGCTGTGATGGTCGAGCCAAGTGGATGCAGGGAAGAGCTTTGCACCGCTATGGTACAACAGAACTTTCATAGGACAAGTCATGCCCATGAATTGCTTTCGATTTGTGATTGAGTGCCGTCGCGGAAAATTCGGTTGTTCGTATTCATCTACCTCCTGCTGATCGCGCAGGATTAACGGTATGGCCCCTCCTGACCCAAGCACCTCCTGAAGACAATCCGGCTTGGGACCGTGGGAGTGGCCAAATCC" };

    private static readonly Dictionary<string, string[]> Contigs = new()
    {
        ["frameshift"] = new[] { "CCCTATTTAGCGAACTTACTTAATATTACAGTGGTTTAATACCACTCTCAGGGACACGTGATGAAAACCGTGCTGCAGGCGATCCGTAACATGTCGGACAAAACCCTGGTGGAAATCCGTGGTCACCAGAACCCGTGGGCTGCTACTTCGTGCTGTCGACCGACGGTAACAAAGAAATGCGTCTGGCGCAGATCACCTACCACTGGTGCCCGTTCTCGGTGAACGACGGTAAACGTGAACTGCAGACCATCTACGCGCACATGAAATGGTGTTTGAACCCCACGAGGGCACATCACGCTTTCTAGACTAGCCCAGCTTTCACTTCGTGA" },
        ["inframe_deletion"] = new[] { "CCCTATTTAGCGAACTTACTTAATATTACAGTGGTTTAATACCACTCTCAGGGACACGTGATGAAAACCGTGCTGCAGGCGATCCGTAACATGTCGGACAAAACCCTGGTGGAAATCCGTGGTCAGAACCCGTGGGCGTGCTACTTCGTGCTGTCGACCGACGGTAACAAAGAAATGCGTCTGGCGCAGATCACCTACCACTGGTGCCCGTTCTCGGTGAACGACGGTAAACGTGAACTGCAGACCATCTACGCGCACATGAAATGGTGTTTGAACCCCACGAGGGCACATCACGCTTTCTAGACTAGCCCAGCTTTCACTTCGTGA" },
        ["promoter"] = new[] { "CCCTATTTAGCGAACTTACTTAATATTACAGTGGTTTAATACCACTCTCAGGGACACGTGTACCTAGGGGTTCAACCAAAGGAGATTCTTACATGTCACCATAGGAACCGCGTACATCGCGAAACAGCGTCAGATCTCGTTCGTGAAATCGCACTTCTCGCGTCAGCTGGAAGAACGTCTGGGTCTGATCGAAGTGCAGGCGCCGATCCTGTCGCGTGTGGGTGACGGTACCCAGGACAACCTGTCGGGTGCGGAAAAAGCGGTGCAGGTGAAAGTGAAAGCGCTGCCGGACGCGCAGTTCGAAGTGGTGTGTTTGAACCCCACGAGGGCACATCACGCTTTCTAGACTAGCCCAGCTTTCACTTCGTGA" },
        ["required_present"] = new[] { "CCCTATTTAGCGAACTTACTTAATATTACAGTGGTTTAATACCACTCTCAGGGACACGTGATGAAAACCGTGCTGCAGGCGATCCGTAACATGTCGGGTAAAATCCTGGTGGAAATCCGTGGTCACCAGAACCCGTGGGCGTGCTACTTCGTGCTGTCGACCGACGGTAACAAAGAAATGCGTCTGGCGCAGATCACCTACCACTGGTGCCCGTTCTCGGTGAACGACGGTAAACGTGAACTGCAGACCATCTACGCGCACATGAAATGGTGTTTGAACCCCACGAGGGCACATCACGCTTTCTAGACTAGCCCAGCTTTCACTTCGTGA" },
        ["rna"] = new[] { "CCCTATTTAGCGAACTTACTTAATATTACAGTGGTTTAATACCACTCTCAGGGACACGTGAAGAAATACAAGGCGGGCGGGACACCGGGGTATATTAATGTCAGCACCGACGTCATATAGGATACTTTGCTATGAGACGCGTTCCTAGATCGCCGAGTTGTGTATTAGACAGGTTCAGGCATACGGGACACAAAATACCGGGCAATGCTATTGCAGTATCTGATCAGAGTATCGCAAGTCAGTTAGGAGGAGTATTTCGATCTTCAAAGCCCGTTTACGATCAGCTAGCAATGGTAGTTTGTTTGAACCCCACGAGGGCACATCACGCTTTCTAGACTAGCCCAGCTTTCACTTCGTGA" },
        ["substitutions"] = new[] { "CCCTATTTAGCGAACTTACTTAATATTACAGTGGTTTAATACCACTCTCAGGGACACGTGATGAAAACCGTGCTGCAGGCGATCCGTAACATGCTGGACAAAACCCTGTGGGAAATCCGTGGTCACCAGAACCCGTGGGCGTGCTACTTCGTGCTGTCGACCGACGGTAACAAAGAAATGCGTCTGGCGCAGATCACCTACCACTGGTGCCCGTTCTCGGTGAACGACGGTAAACGTGAACTGCAGACCATCTACGCGCACATGAAATGGTGTTTGAACCCCACGAGGGCACATCACGCTTTCTAGACTAGCCCAGCTTTCACTTCGTGA" },
    };

    // Single-end: 100 bp every 9 bp, every second read reverse complemented. Paired: the two 80 bp ends of 220 bp
    // fragments every 11 bp. All qualities 'I'.
    private static (List<KmaRead> Reads, List<KmaRead>? Mates) Tile(IEnumerable<string> sources, bool paired)
    {
        var reads = new List<KmaRead>();
        var mates = paired ? new List<KmaRead>() : null;
        static KmaRead Read(string s) => new(s, new string('I', s.Length));
        static string Reverse(string s) => Seqeron.Genomics.Core.DnaSequence.GetReverseComplementString(s);
        foreach (var source in sources)
        {
            if (mates is not null)
            {
                for (int start = 0; start + 220 <= source.Length; start += 11)
                {
                    string fragment = source.Substring(start, 220);
                    reads.Add(Read(fragment[..80]));
                    mates.Add(Read(Reverse(fragment)[..80]));
                }

                continue;
            }

            for (int i = 0, start = 0; start + 100 <= source.Length; i++, start += 9)
            {
                string read = source.Substring(start, 100);
                reads.Add(Read(i % 2 == 1 ? Reverse(read) : read));
            }
        }

        return (reads, mates);
    }

    // Nanopore style: 300 bp every 3 bp with one deleted base, one inserted A and every 11th base complemented in a tenth
    // of the reads; quality '5' (Q20), and '*' (Q9, dropped by -ont) for every seventh read.
    private static List<KmaRead> LongReads(IEnumerable<string> sources)
    {
        static string Reverse(string s) => Seqeron.Genomics.Core.DnaSequence.GetReverseComplementString(s);
        var reads = new List<KmaRead>();
        foreach (var source in sources)
        {
            for (int i = 0, start = 0; start + 300 <= source.Length; i++, start += 3)
            {
                string read = source.Substring(start, 300);
                if (i % 10 == 3)
                    read = string.Concat(read.Select((c, j) => j % 11 == 5 ? Reverse(c.ToString()) : c.ToString()));
                read = read.Remove(i * 53 % 280 + 10, 1).Insert(i * 91 % 280 + 10, "A");
                if (i % 2 == 1)
                    read = Reverse(read);
                reads.Add(new KmaRead(read, new string(i % 7 == 6 ? '*' : '5', read.Length)));
            }
        }

        return reads;
    }

    private static string Region(string id, double identity, double coverage, double depth, int start, int end, int length)
        => string.Create(CultureInfo.InvariantCulture, $"{id} {identity:F2} {coverage:F2} {depth:F2} {start}-{end} {length}");

    private static IEnumerable<TestCaseData> Cases()
    {
        yield return new TestCaseData("substitutions", "se", false, 126,
            new string[] { "qnrX_1_FIX010 99.67 100.00 10.13 1-301 300", "ermY_1_FIX020 83.33 89.17 7.01 1-215 214" },
            new string[] { "geneA_1_FIX001.1 98.10 100.00 9.43 1-211 210" },
            new string[] { "geneA;;1;;FIX001.1_12_l p.S12L 12-12" },
            new string[] { "ciprofloxacin", "nalidixic acid" },
            "Mutation\tNucleotide change\tAmino acid change\tResistance\tPMID\ngeneA p.S12L\tTCG -> CTG\tS -> L\tNalidixic Acid, Ciprofloxacin\t111",
            "Chromosomal point mutations - Results\nSpecies: fixture\nGenes: geneA, rnaB, geneC-promoter-size-40bp\nMapping methode: kma\n\n\nKnown Mutations\n\ngeneA\nMutation\tNucleotide change\tAmino acid change\tResistance\tPMID\ngeneA p.S12L\tTCG -> CTG\tS -> L\tNalidixic Acid, Ciprofloxacin\t111\n\nexcluded\n\nrnaB\nNo hit found\n\ngeneC-promoter\nNo hit found\n").SetName("Reads_substitutions_se_default");
        yield return new TestCaseData("substitutions", "se", true, 126,
            new string[] { "qnrX_1_FIX010 99.67 100.00 10.13 1-301 300", "ermY_1_FIX020 83.33 89.17 7.01 1-215 214" },
            new string[] { "geneA_1_FIX001.1 98.10 100.00 9.43 1-211 210" },
            new string[] { "geneA;;1;;FIX001.1_12_l p.S12L 12-12", "geneA;;1;;FIX001.1_17_w p.V17W 17-17" },
            new string[] { "ciprofloxacin", "nalidixic acid" },
            "Mutation\tNucleotide change\tAmino acid change\tResistance\tPMID\ngeneA p.S12L\tTCG -> CTG\tS -> L\tNalidixic Acid, Ciprofloxacin\t111\ngeneA p.V17W\tGTG -> TGG\tV -> W\tUnknown\t-",
            "Chromosomal point mutations - Results\nSpecies: fixture\nGenes: geneA, rnaB, geneC-promoter-size-40bp\nMapping methode: kma\n\n\nKnown Mutations\n\ngeneA\nMutation\tNucleotide change\tAmino acid change\tResistance\tPMID\ngeneA p.S12L\tTCG -> CTG\tS -> L\tNalidixic Acid, Ciprofloxacin\t111\n\nexcluded\n\nrnaB\nNo hit found\n\ngeneC-promoter\nNo hit found\n\n\nUnknown Mutations \n\ngeneA\nMutation\tNucleotide change\tAmino acid change\ngeneA p.V17W\tGTG -> TGG\tV -> W\n").SetName("Reads_substitutions_se_unknown");
        yield return new TestCaseData("required_present", "pe", false, 71,
            new string[] { "qnrX_1_FIX010 99.67 100.00 13.03 1-301 300", "ermY_1_FIX020 80.83 84.17 9.01 1-203 202" },
            new string[] { "geneA_1_FIX001.1 98.57 100.00 6.43 1-211 210" },
            new string[] { "geneA;;1;;FIX001.1_13_g p.D13G 13-13", "geneA;;1;;FIX001.1_15_i p.T15I 15-15" },
            new string[] { "ampicillin", "nalidixic acid" },
            "Mutation\tNucleotide change\tAmino acid change\tResistance\tPMID\ngeneA p.D13G\tGAC -> GGT\tD -> G\tNalidixic Acid\t333\ngeneA p.T15I\tACC -> ATC\tT -> I\tAmpicillin\t444",
            "Chromosomal point mutations - Results\nSpecies: fixture\nGenes: geneA, rnaB, geneC-promoter-size-40bp\nMapping methode: kma\n\n\nKnown Mutations\n\ngeneA\nMutation\tNucleotide change\tAmino acid change\tResistance\tPMID\ngeneA p.D13G\tGAC -> GGT\tD -> G\tNalidixic Acid\t333\ngeneA p.T15I\tACC -> ATC\tT -> I\tAmpicillin\t444\n\nexcluded\n\nrnaB\nNo hit found\n\ngeneC-promoter\nNo hit found\n").SetName("Reads_required_present_pe_default");
        yield return new TestCaseData("frameshift", "se", true, 126,
            new string[] { "qnrX_1_FIX010 99.67 100.00 10.13 1-301 300", "ermY_1_FIX020 83.33 89.17 7.01 1-215 214" },
            new string[] { "geneA_1_FIX001.1 99.52 99.52 9.68 1-211 210" },
            new string[] { "geneA;;1;;FIX001.1_28_a p.C28A 28-28", "geneA;;1;;FIX001.1_28_g p.A27A - Frameshift 27-28", "geneA;;1;;FIX001.1_29_t p.Y29T 29-29", "geneA;;1;;FIX001.1_30_s p.F30S 30-30", "geneA;;1;;FIX001.1_31_c p.V31C 31-31", "geneA;;1;;FIX001.1_32_c p.L32C 32-32", "geneA;;1;;FIX001.1_33_r p.S33R 33-33", "geneA;;1;;FIX001.1_34_p p.T34P 34-34", "geneA;;1;;FIX001.1_35_t p.D35T 35-35", "geneA;;1;;FIX001.1_36_v p.G36V 36-36", "geneA;;1;;FIX001.1_37_t p.N37T 37-37", "geneA;;1;;FIX001.1_39_k p.E39K 39-39", "geneA;;1;;FIX001.1_40_c p.M40C 40-40", "geneA;;1;;FIX001.1_41_v p.R41V 41-41", "geneA;;1;;FIX001.1_42_w p.L42W 42-42", "geneA;;1;;FIX001.1_43_r p.A43R 43-43", "geneA;;1;;FIX001.1_44_r p.Q44R 44-44", "geneA;;1;;FIX001.1_45_s p.I45S 45-45", "geneA;;1;;FIX001.1_46_p p.T46P 46-46", "geneA;;1;;FIX001.1_47_t p.Y47T 47-47", "geneA;;1;;FIX001.1_48_t p.H48T 48-48", "geneA;;1;;FIX001.1_49_g p.W49G 49-49", "geneA;;1;;FIX001.1_50_a p.C50A 50-50", "geneA;;1;;FIX001.1_51_r p.P51R 51-51", "geneA;;1;;FIX001.1_52_s p.F52S 52-52", "geneA;;1;;FIX001.1_53_r p.S53R 53-53", "geneA;;1;;FIX001.1_54_* p.V54* - Premature stop codon 54-54" },
            Array.Empty<string>(),
            "Mutation\tNucleotide change\tAmino acid change\tResistance\tPMID\ngeneA p.A27A - Frameshift\tGCG -> GC-T\tA -> A\tUnknown\t-\ngeneA p.C28A\tTGC -> GCT\tC -> A\tUnknown\t-\ngeneA p.Y29T\tTAC -> ACT\tY -> T\tUnknown\t-\ngeneA p.F30S\tTTC -> TCG\tF -> S\tUnknown\t-\ngeneA p.V31C\tGTG -> TGC\tV -> C\tUnknown\t-\ngeneA p.L32C\tCTG -> TGT\tL -> C\tUnknown\t-\ngeneA p.S33R\tTCG -> CGA\tS -> R\tUnknown\t-\ngeneA p.T34P\tACC -> CCG\tT -> P\tUnknown\t-\ngeneA p.D35T\tGAC -> ACG\tD -> T\tUnknown\t-\ngeneA p.G36V\tGGT -> GTA\tG -> V\tUnknown\t-\ngeneA p.N37T\tAAC -> ACA\tN -> T\tUnknown\t-\ngeneA p.E39K\tGAA -> AAA\tE -> K\tUnknown\t-\ngeneA p.M40C\tATG -> TGC\tM -> C\tUnknown\t-\ngeneA p.R41V\tCGT -> GTC\tR -> V\tUnknown\t-\ngeneA p.L42W\tCTG -> TGG\tL -> W\tUnknown\t-\ngeneA p.A43R\tGCG -> CGC\tA -> R\tUnknown\t-\ngeneA p.Q44R\tCAG -> AGA\tQ -> R\tUnknown\t-\ngeneA p.I45S\tATC -> TCA\tI -> S\tUnknown\t-\ngeneA p.T46P\tACC -> CCT\tT -> P\tUnknown\t-\ngeneA p.Y47T\tTAC -> ACC\tY -> T\tUnknown\t-\ngeneA p.H48T\tCAC -> ACT\tH -> T\tUnknown\t-\ngeneA p.W49G\tTGG -> GGT\tW -> G\tUnknown\t-\ngeneA p.C50A\tTGC -> GCC\tC -> A\tUnknown\t-\ngeneA p.P51R\tCCG -> CGT\tP -> R\tUnknown\t-\ngeneA p.F52S\tTTC -> TCT\tF -> S\tUnknown\t-\ngeneA p.S53R\tTCG -> CGG\tS -> R\tUnknown\t-\ngeneA p.V54* - Premature stop codon\tGTG -> TGA\tV -> *\tR, I, F, A, M, P, I, C, I, N\t-",
            "Chromosomal point mutations - Results\nSpecies: fixture\nGenes: geneA, rnaB, geneC-promoter-size-40bp\nMapping methode: kma\n\n\nKnown Mutations\n\ngeneA\nMutation\tNucleotide change\tAmino acid change\tResistance\tPMID\ngeneA p.V54* - Premature stop codon\tGTG -> TGA\tV -> *\tR, I, F, A, M, P, I, C, I, N\t-\n\nexcluded\n\nrnaB\nNo hit found\n\ngeneC-promoter\nNo hit found\n\n\nUnknown Mutations \n\ngeneA\nMutation\tNucleotide change\tAmino acid change\ngeneA p.A27A - Frameshift\tGCG -> GC-T\tA -> A\ngeneA p.C28A\tTGC -> GCT\tC -> A\ngeneA p.Y29T\tTAC -> ACT\tY -> T\ngeneA p.F30S\tTTC -> TCG\tF -> S\ngeneA p.V31C\tGTG -> TGC\tV -> C\ngeneA p.L32C\tCTG -> TGT\tL -> C\ngeneA p.S33R\tTCG -> CGA\tS -> R\ngeneA p.T34P\tACC -> CCG\tT -> P\ngeneA p.D35T\tGAC -> ACG\tD -> T\ngeneA p.G36V\tGGT -> GTA\tG -> V\ngeneA p.N37T\tAAC -> ACA\tN -> T\ngeneA p.E39K\tGAA -> AAA\tE -> K\ngeneA p.M40C\tATG -> TGC\tM -> C\ngeneA p.R41V\tCGT -> GTC\tR -> V\ngeneA p.L42W\tCTG -> TGG\tL -> W\ngeneA p.A43R\tGCG -> CGC\tA -> R\ngeneA p.Q44R\tCAG -> AGA\tQ -> R\ngeneA p.I45S\tATC -> TCA\tI -> S\ngeneA p.T46P\tACC -> CCT\tT -> P\ngeneA p.Y47T\tTAC -> ACC\tY -> T\ngeneA p.H48T\tCAC -> ACT\tH -> T\ngeneA p.W49G\tTGG -> GGT\tW -> G\ngeneA p.C50A\tTGC -> GCC\tC -> A\ngeneA p.P51R\tCCG -> CGT\tP -> R\ngeneA p.F52S\tTTC -> TCT\tF -> S\ngeneA p.S53R\tTCG -> CGG\tS -> R\n").SetName("Reads_frameshift_se_unknown");
        yield return new TestCaseData("inframe_deletion", "se", false, 126,
            new string[] { "qnrX_1_FIX010 99.67 100.00 10.13 1-301 300", "ermY_1_FIX020 83.33 89.17 7.01 1-215 214" },
            new string[] { "geneA_1_FIX001.1 98.57 98.57 9.61 1-211 210" },
            Array.Empty<string>(),
            Array.Empty<string>(),
            "Mutation\tNucleotide change\tAmino acid change\tResistance\tPMID",
            "Chromosomal point mutations - Results\nSpecies: fixture\nGenes: geneA, rnaB, geneC-promoter-size-40bp\nMapping methode: kma\n\n\nKnown Mutations\n\ngeneA\nNo known mutations found in geneA\n\nexcluded\n\nrnaB\nNo hit found\n\ngeneC-promoter\nNo hit found\n").SetName("Reads_inframe_deletion_se_default");
        yield return new TestCaseData("rna", "se", true, 129,
            new string[] { "qnrX_1_FIX010 99.67 100.00 10.13 1-301 300", "ermY_1_FIX020 83.33 89.17 7.01 1-215 214" },
            new string[] { "rnaB_1_FIX002.1 99.17 99.58 9.79 1-241 240" },
            new string[] { "rnaB;;1;;FIX002.1_100_g r.100A>G 100-100", "rnaB;;1;;FIX002.1_151_a r.151delA 151-151" },
            new string[] { "erythromycin" },
            "Mutation\tNucleotide change\tAmino acid change\tResistance\tPMID\nrnaB r.100A>G\tA -> G\tA -> G\tErythromycin\t666\nrnaB r.151delA\tdel -> A\tdel -> A\tUnknown\t-",
            "Chromosomal point mutations - Results\nSpecies: fixture\nGenes: geneA, rnaB, geneC-promoter-size-40bp\nMapping methode: kma\n\n\nKnown Mutations\n\nrnaB\nMutation\tNucleotide change\tAmino acid change\tResistance\tPMID\nrnaB r.100A>G\tA -> G\tA -> G\tErythromycin\t666\n\nexcluded\n\ngeneA\nNo hit found\n\ngeneC-promoter\nNo hit found\n\n\nUnknown Mutations \n\nrnaB\nMutation\tNucleotide change\tAmino acid change\nrnaB r.151delA\tdel -> A\tdel -> A\n").SetName("Reads_rna_se_unknown");
        yield return new TestCaseData("promoter", "pe", true, 74,
            new string[] { "qnrX_1_FIX010 99.67 100.00 13.03 1-301 300", "ermY_1_FIX020 80.83 84.17 9.01 1-203 202" },
            new string[] { "geneC-promoter_1_FIX003.1 98.40 100.00 7.36 1-251 250" },
            new string[] { "geneC-promoter;;1;;FIX003.1_-12_t n.-12C>T -12--12", "geneC-promoter;;1;;FIX003.1_1_i p.M1I 1-1", "geneC-promoter;;1;;FIX003.1_2_g p.K2G 2-2" },
            new string[] { "ampicillin", "cefotaxime" },
            "Mutation\tNucleotide change\tAmino acid change\tResistance\tPMID\ngeneC-promoter n.-12C>T\tC -> T\tPromoter mutations\tAmpicillin, Cefotaxime\t777\ngeneC-promoter p.M1I\tATG -> ATA\tM -> I\tUnknown\t-\ngeneC-promoter p.K2G\tAAA -> GGA\tK -> G\tUnknown\t-",
            "Chromosomal point mutations - Results\nSpecies: fixture\nGenes: geneA, rnaB, geneC-promoter-size-40bp\nMapping methode: kma\n\n\nKnown Mutations\n\ngeneC-promoter\nMutation\tNucleotide change\tAmino acid change\tResistance\tPMID\ngeneC-promoter n.-12C>T\tC -> T\tPromoter mutations\tAmpicillin, Cefotaxime\t777\n\nexcluded\n\ngeneA\nNo hit found\n\nrnaB\nNo hit found\n\ngeneC-promoter\nNo hit found\n\n\nUnknown Mutations \n\ngeneC-promoter\nMutation\tNucleotide change\tAmino acid change\ngeneC-promoter p.M1I\tATG -> ATA\tM -> I\ngeneC-promoter p.K2G\tAAA -> GGA\tK -> G\n").SetName("Reads_promoter_pe_unknown");
        yield return new TestCaseData("substitutions", "ont", true, 176,
            new string[] { "qnrX_1_FIX010 99.67 100.00 39.02 1-301 300", "ermY_1_FIX020 87.50 96.67 39.05 1-241 240" },
            new string[] { "geneA_1_FIX001.1 98.10 100.00 9.00 1-211 210" },
            new string[] { "geneA;;1;;FIX001.1_12_l p.S12L 12-12", "geneA;;1;;FIX001.1_17_w p.V17W 17-17" },
            new string[] { "ciprofloxacin", "nalidixic acid" },
            "Mutation\tNucleotide change\tAmino acid change\tResistance\tPMID\ngeneA p.S12L\tTCG -> ctg\tS -> L\tNalidixic Acid, Ciprofloxacin\t111\ngeneA p.V17W\tGTG -> tgg\tV -> W\tUnknown\t-",
            "Chromosomal point mutations - Results\nSpecies: fixture\nGenes: geneA, rnaB, geneC-promoter-size-40bp\nMapping methode: kma\n\n\nKnown Mutations\n\ngeneA\nMutation\tNucleotide change\tAmino acid change\tResistance\tPMID\ngeneA p.S12L\tTCG -> ctg\tS -> L\tNalidixic Acid, Ciprofloxacin\t111\n\nexcluded\n\nrnaB\nNo hit found\n\ngeneC-promoter\nNo hit found\n\n\nUnknown Mutations \n\ngeneA\nMutation\tNucleotide change\tAmino acid change\ngeneA p.V17W\tGTG -> tgg\tV -> W\n").SetName("Reads_substitutions_ont_unknown");
        yield return new TestCaseData("rna", "ont", false, 185,
            new string[] { "qnrX_1_FIX010 99.67 100.00 39.02 1-301 300", "ermY_1_FIX020 87.50 96.67 39.05 1-241 240" },
            new string[] { "rnaB_1_FIX002.1 99.17 99.58 16.93 1-241 240" },
            new string[] { "rnaB;;1;;FIX002.1_100_g r.100A>G 100-100" },
            new string[] { "erythromycin" },
            "Mutation\tNucleotide change\tAmino acid change\tResistance\tPMID\nrnaB r.100A>G\tA -> G\tA -> G\tErythromycin\t666",
            "Chromosomal point mutations - Results\nSpecies: fixture\nGenes: geneA, rnaB, geneC-promoter-size-40bp\nMapping methode: kma\n\n\nKnown Mutations\n\nrnaB\nMutation\tNucleotide change\tAmino acid change\tResistance\tPMID\nrnaB r.100A>G\tA -> G\tA -> G\tErythromycin\t666\n\nexcluded\n\ngeneA\nNo hit found\n\ngeneC-promoter\nNo hit found\n").SetName("Reads_rna_ont_default");
    }

    [TestCaseSource(nameof(Cases))]
    public void ReadInput_EqualsResFinder(string scenario, string mode, bool unknown, int readCount, string[] acquired,
        string[] regions, string[] variants, string[] resistant, string results, string table)
    {
        var sources = Contigs[scenario].Concat(AcquiredContigs).ToList();
        bool nanopore = mode == "ont";
        var (reads, mates) = Tile(sources, mode == "pe");
        if (nanopore)
            reads = LongReads(sources);
        Assert.That(reads, Has.Count.EqualTo(readCount));

        var genes = FindAntibioticResistanceGenesInReads(reads, mates, Acquired, identityThreshold: 0.75,
            options: new KmaOptions { Nanopore = nanopore });
        var point = FindPointMutationsInReads(reads, mates, MetagenomicsAnalyzer_PointFinder_Tests.Database(),
            new PointFinderOptions { IncludeUnknownMutations = unknown, Species = "fixture", Nanopore = nanopore });

        Assert.Multiple(() =>
        {
            Assert.That(genes.Select(g => Region(g.ReferenceId, 100 * g.PercentIdentity, 100 * g.Coverage, g.Depth,
                g.ReferenceStart, g.ReferenceEnd, g.AlignmentLength)), Is.EquivalentTo(acquired));
            Assert.That(point.Regions.Select(r => Region(r.ReferenceId, r.PercentIdentity, r.Coverage, r.Depth!.Value,
                r.ReferenceStart, r.ReferenceEnd, r.AlignmentLength)), Is.EquivalentTo(regions));
            Assert.That(point.Variants.Select(v => $"{v.ReferenceId} {v.Name} {v.ReferenceStart}-{v.ReferenceEnd}"),
                Is.EquivalentTo(variants));
            Assert.That(point.Phenotypes.Where(p => p.Resistant).Select(p => p.Antibiotic), Is.EquivalentTo(resistant));
            Assert.That(point.Results, Is.EqualTo(results));
            Assert.That(point.Table, Is.EqualTo(table));
        });
    }

    [Test]
    public void KmaMapReads_EqualsKma()
    {
        var (reads, _) = Tile(AcquiredContigs, false);
        var hits = KmaMapReads(Acquired.Where(g => g.AntibioticClass == "quinolone").Select(g => (g.GeneId, g.Sequence)), reads);

        // The columns of kma's .res file.
        Assert.That(hits.Select(h => string.Create(CultureInfo.InvariantCulture,
                $"{h.Template} {h.Score} {h.Expected} {h.TemplateLength} {h.TemplateIdentity:F2} {h.TemplateCoverage:F2} {h.QueryIdentity:F2} {h.QueryCoverage:F2} {h.Depth:F2} {h.QValue:F2} {h.PValue:0.0e+00}")),
            Is.EqualTo(new string[] { "qnrX_1_FIX010 3009 0 300 99.67 100.00 99.67 100.00 10.13 3009.00 1.0e-26" }));
    }

    [Test]
    public void ReadInput_InvalidArguments_Throw()
    {
        var database = MetagenomicsAnalyzer_PointFinder_Tests.Database();
        var reads = new[] { new KmaRead("ACGTACGTACGTACGTACGT") };
        Assert.Multiple(() =>
        {
            Assert.That(() => KmaMapReads(null!, reads), NUnit.Framework.Throws.ArgumentNullException);
            Assert.That(() => KmaMapReads(new[] { ("a", AcquiredContigs[0]) }, reads, Array.Empty<KmaRead>()),
                NUnit.Framework.Throws.ArgumentException);
            Assert.That(() => FindAntibioticResistanceGenesInReads(reads, null, Acquired, identityThreshold: 1.5),
                NUnit.Framework.Throws.TypeOf<ArgumentOutOfRangeException>());
            Assert.That(() => FindPointMutationsInReads(reads, null, database, new PointFinderOptions { Genes = new[] { "nope" } }),
                NUnit.Framework.Throws.ArgumentException);
            Assert.That(FindAntibioticResistanceGenesInReads(Array.Empty<KmaRead>(), null, Acquired), Is.Empty);
        });
    }
}
