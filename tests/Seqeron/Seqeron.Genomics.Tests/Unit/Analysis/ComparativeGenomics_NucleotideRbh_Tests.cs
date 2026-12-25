using Seqeron.Genomics.Analysis;
using static Seqeron.Genomics.Analysis.ComparativeGenomics;

namespace Seqeron.Genomics.Tests.Unit.Analysis;

/// <summary>
/// Nucleotide (BLASTN) reciprocal best hits, COMPGEN-RBH-001. Every expected HSP is the output of NCBI BLAST+ 2.12.0
/// <c>makeblastdb -dbtype nucl</c> + <c>blastn -task blastn -evalue 1e-6 -outfmt "6 qseqid sseqid score bitscore
/// evalue nident length qstart qend sstart send"</c> (DUST on unless stated).
/// </summary>
[TestFixture]
public class ComparativeGenomics_NucleotideRbh_Tests
{
    private const string G1 =
        "TCATACGGAGGTATATGTACATGAAAAGCGATTGGTACATGACTGATATTTTGACGTCTACACTATTGACGACATTTTGACTTAAATACCTACTAAATAG" +
        "CTGGCCTAGCCCAGAAAATGGTATCCCGTATCCTTTCTTTTTCGTGGCTCGGGCAGACTATGGGAAGGGTCATAGGTAGA";
    private const string G2 =
        "CGTAGACTTAAATATTTTGTGGAGTCGACGTCCAGTCGGAGAGTCGCGAGTACAAGTGCCATCGCAACCGGGTTGTGCTTCTCTAGTCTGAACTGGTCAC" +
        "TACCCATCTACAGGCAGATCGCAAGCCGTGGGTAGGGATTCTAGAAGGCA";
    private const string H1 =
        "TCATACGGTGATATATGTAAGTGAAAAGCGATTGGTACATGACCGATATTTTGACGTCTCCACTATTGACCACAGTCTCACTTTAATACCTATTATATAG" +
        "CTGGCCCAGCCCAGAAAATGGTATCCCGTCTCCTTTCTGTTACGCACGGGCACACTTTGGGTGGGGTCATAGGTAGA";
    private const string H1Paralog =
        "TAATACTGAGGTAAAACTACATGAAACGCAATAGATGAAGGATATATTAACGTATTCCACATTGGCGGCATTTTGACCCACATACCTACTACACAGATGG" +
        "CCTAGCGAAGAATATTGTGGCCCATATCCTTTGTCTTTTGTGGCTCGGGCGGACTTTGGGAAGAGTCATAGGTAGA";
    private const string H2ReverseStrand =
        "TGCTTTCTAGGATCCCTACCCACGGCTTGAGATCTGCCTGTAGAGGGGTAGTGTCTAGTTCAGACTAGAGAAGCACAACCCGGTAGCGATGGCACTTGTA" +
        "CTCGCGACTCTCCGACTGGTCGTCGACTCAACAAAATATTTAAGTCTACG";
    private const string Unrelated =
        "GAGACCGCGAAGTCACCCAGAAATGAGCCGCCACCGTGATCCGCTCAATTCTCAGCAGTTGCGTTTAATAGGGCCTGTCAACTACACCCCTACCCCAGCT" +
        "GTCAAGGCAGCTTTTCTTCTGATAGTCAGCGTCCCCATCCACATTTACTATTCACAAGACCTGGGTAACA";
    private const string L1 =
        "GAGTTGTGTAAGCTGCCTTAATGCCAGGCTCAGCGTGCGACGATATCTGAAAAGCGCTTGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGC" +
        "AGCAGCAGCAGCAGGAGAAGGACAAGCGTGACGATCGAGACCGTTCTGCTCCACAAGTAAACCTGGCTAAATAC";
    private const string L2 =
        "TTCGCGTTTCAGAAGTGCCCAAATGAGCGTGGATACAATGCATGTGAGTGGATGGGGTACCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGCAGC" +
        "AGCAGCAGCAGCAGTATTGCTATTAACCGAATGTCCGGCTGACCGCATATGAAGGTCCCCAGGGAATGAGTCGT";
    private const string A02 =
        "ATTTAGTTGATAGCATATATGACTGTTCTGTACTGGTAAAAATTGGATTCACCTTACATTTTTTAGTTAGACAAAATCAGATAGGCCGCTCGCCCGTTCA" +
        "TAATATGAATTTGATCGTCAAGAGACGTCAGTACCAGTTTCTTGGTGGAATCTAGTTAGCATTGATCAATTAAGTCAATATCCAGGCATCTTTCAGAAAA" +
        "ACTGTAATGCTGTTATTAAGTAAGTGTAGCCTTGCACTTTATGATAAGTCGAGATTCTGGTATTTCGTCGGACAGAACGTATCAACTGATACATATTCCT" +
        "AGTCGATATCACTTTTGCTTCACAATC";
    private const string B02 =
        "GATTGTGAAACAAACGCAACTCATACTGCCTAGGCCTCGGCTACCAGCAGCTTGGCGGCTTTTTGTCGGACGACTCAGAATGACCTTGCATGAGGTGCAT" +
        "AGATACTTGCTCATAACATTATTGCTATAGTGCAAGAAGGAGGGATCTTGACTTAATGGACTTATGAGAATAACCCCAGAGATTTGTACTGACTTCTCGG" +
        "GTATCAATGGCATATGGCAGGAACGGGCGAGCGGGGGACCTGATTATCTCGTACCAATGTAATGTTAAATCTACTTTTACGACTACGGCACAGTCTGGAC" +
        "ACTCTCTGATGCAATT";
    private const string B03 =
        "TTATATTGCAAAGTATATATGAGAGCAGTGTCCTAGTAGCAAAAATGGGGTTCACCTGACCTTTTCTACTTAGACAAAATCAGATTTTCCGCTTGCCTAT" +
        "TCATAATTAAATTTGGAAATATCCGTCTGAGGGACCCCTGTGGCTCCGGAGGTTTGCGCGCTTGAATAAACTCAGGATGCAGGCATCTTTCAGGTATAAT" +
        "GATATATTAATTACGTGTAGTATCGCACTGTGTGAACACGTTAAGTCGAGAATCTCATGCCTTGCCCGACTGAACGTAGGCACTGCAACCTTTTCTTAGT" +
        "CGAGATTCTCTTTCGTCAGAAAC";

    private static Gene G(string id, string sequence) => new(id, "g", 0, sequence.Length, '+', sequence);

    private static readonly Gene[] Genome1 = [G("g1", G1), G("g2", G2)];

    private static readonly Gene[] Genome2 =
        [G("h1p", H1Paralog), G("h1", H1), G("h2", H2ReverseStrand), G("x", Unrelated)];

    private static void AssertHit(HomologyHit hit, string query, string subject, double bits, double eValue,
        int identities, int columns, int querySpan, int subjectSpan)
    {
        Assert.Multiple(() =>
        {
            Assert.That((hit.QueryId, hit.SubjectId), Is.EqualTo((query, subject)));
            // BLAST+ prints bit scores of 100 and more as integers.
            Assert.That(hit.BitScore, Is.EqualTo(bits).Within(bits > 99.9 ? 1.0 : 0.05));
            Assert.That(hit.EValue, Is.EqualTo(eValue).Within(eValue * 0.005));
            Assert.That((hit.Identities, hit.AlignmentColumns), Is.EqualTo((identities, columns)));
            Assert.That((hit.QueryMatchSpan, hit.SubjectMatchSpan), Is.EqualTo((querySpan, subjectSpan)));
            Assert.That((hit.QueryMatchLength, hit.SubjectMatchLength), Is.EqualTo((querySpan, subjectSpan)));
        });
    }

    [Test]
    public void SearchNucleotideHits_GappedAndReverseStrandHits_EqualBlastn()
    {
        var hits = SearchNucleotideHits(Genome1, Genome2, 1e-6);

        Assert.That(hits, Has.Count.EqualTo(3));
        AssertHit(hits[0], "g1", "h1", 211, 4.64e-59, 155, 180, 180, 177);
        AssertHit(hits[1], "g1", "h1p", 136, 8.40e-37, 137, 178, 178, 174);
        AssertHit(hits[2], "g2", "h2", 231, 4.08e-65, 141, 150, 150, 150);
        Assert.That((hits[0].QueryLength, hits[0].SubjectLength), Is.EqualTo((G1.Length, H1.Length)));
    }

    // Query and record with IUPAC ambiguity codes and N runs. The word finder and the preliminary extension see the
    // record as makeblastdb packs it (ambiguities replaced by CRandom(length) draws). Oracle: BLAST+ 2.12.0,
    // blastn -task blastn -evalue 1e-6 -dust "20 64 1" -soft_masking true.
    [Test]
    public void SearchNucleotideHits_AmbiguousDatabaseRecord_EqualsBlastn()
    {
        const string query =
            "CCATCNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNGGCAGGCGCTCGCGGTCTCGGGTTGCATCTTGCMCGCGGA" +
            "GGAACTGGCCAGTGAGCCCTCACGTGGTCGTTAACACATCCATCCACCGGGGGTTGCACTCTGTGCTTTACGACGGATTCSCCCTGCGTG" +
            "ACCRCTGGCGCAGTCTGAGATTGGTCGAVAACATGAGGCGTCGCCAGCGTACGCACAGACAGATTCTCTCGACAGAGGGCCCCCGCGAAC" +
            "AGCTCGCACGGCGGTGCATCCGGGCTCGTGGAAGTCCGGGAACGTTGATGCGGTGTAGCACTACATTTCCTAGTGCCCAGAGAACCCGGC" +
            "KCGCCAACATTAAGAGTAACCT";
        const string record =
            "AGAHTTACTCTTCATGTTGAAGCGGGCCGGGTTCTCTGABCACTAGGAAATGAAGTGCTCCTTHMAKCGCGTCAAKGNTCHCGGACTTNN" +
            "NNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNGARAGBANCTGTCTGTDCGBCGCTGVCGACGCCTTCAGTC" +
            "ASCTTANCGACWARTCTCAMACTGNGCCAMGDTCNCGCAGGGGGATKCGNCGTAAAGKCAGAGTRCAACCCHCGGTGGATTGGARMGTGA" +
            "TAACMBCCANGTBGAGGGKMCACTGGCCHGTTNCTCCGCWCKCAAGATNNAACCCGNGACCGCCAGCGHCTGCCRCCACAAGCCCGCAGT" +
            "GCVCCWTVCATTGGGGTCGTACGCTCGCWGATGG";

        var hits = SearchNucleotideHits([new Gene("q", "a", 0, query.Length, '+', query)],
            [new Gene("s0", "b", 0, record.Length, '+', record)], 1e-6);

        Assert.That(hits, Has.Count.EqualTo(2));
        AssertHit(hits[0], "q", "s0", 149, 1.77e-40, 156, 208, 200, 204);
        AssertHit(hits[1], "q", "s0", 77.0, 9.17e-19, 67, 84, 78, 84);
    }

    [Test]
    public void FindOrthologsByNucleotideAlignment_ReturnsReciprocalBestHitsOfBlastn()
    {
        var pairs = FindOrthologsByNucleotideAlignment(Genome1, Genome2).OrderBy(p => p.Gene1Id).ToList();

        Assert.That(pairs.Select(p => (p.Gene1Id, p.Gene2Id)), Is.EqualTo(new[] { ("g1", "h1"), ("g2", "h2") }));
        Assert.Multiple(() =>
        {
            Assert.That(pairs[0].Identity, Is.EqualTo(155.0 / 180).Within(1e-12));
            Assert.That(pairs[0].AlignmentLength, Is.EqualTo(180));
            Assert.That(pairs[0].Coverage, Is.EqualTo(180.0 / G1.Length).Within(1e-12).Or
                .EqualTo(177.0 / H1.Length).Within(1e-12));
            Assert.That(pairs[1].Identity, Is.EqualTo(141.0 / 150).Within(1e-12));
            Assert.That(pairs[1].Coverage, Is.EqualTo(1.0));
        });
    }

    [Test]
    public void FindOrthologsByNucleotideAlignment_EValueAndCoverageFilters()
    {
        Assert.Multiple(() =>
        {
            // g1-h1 has E 4.64e-59 / 2.26e-59, g2-h2 E 4.08e-65 / 2.02e-65.
            Assert.That(FindOrthologsByNucleotideAlignment(Genome1, Genome2, maxEValue: 1e-60)
                .Select(p => p.Gene1Id), Is.EqualTo(new[] { "g2" }));
            // blast_rbh.py accepts a coverage of 0-100 % only; at 1 only fully covered pairs stay.
            Assert.That(FindOrthologsByNucleotideAlignment(Genome1, Genome2, minCoverage: 1),
                Is.EqualTo(FindOrthologsByNucleotideAlignment(Genome1, Genome2).Where(p => p.Coverage >= 1)));
            Assert.Throws<ArgumentOutOfRangeException>(
                () => FindOrthologsByNucleotideAlignment(Genome1, Genome2, minCoverage: 1.01));
            Assert.That(FindOrthologsByNucleotideAlignment(Genome1, []), Is.Empty);
        });
    }

    [Test]
    public void SearchNucleotideHits_DustSoftMasking_LowComplexityWordsDoNotSeed()
    {
        var query = new[] { G("l1", L1) };
        var database = new[] { G("l2", L2) };

        var unfiltered = SearchNucleotideHits(query, database, 1e-6, dust: false);

        Assert.That(unfiltered, Has.Count.EqualTo(4));
        AssertHit(unfiltered[0], "l1", "l2", 98.7, 5.41e-26, 54, 54, 54, 54);
        AssertHit(unfiltered[1], "l1", "l2", 95.1, 6.59e-25, 52, 52, 52, 52);
        AssertHit(unfiltered[2], "l1", "l2", 94.2, 2.30e-24, 53, 54, 54, 54);
        AssertHit(unfiltered[3], "l1", "l2", 89.7, 2.80e-23, 52, 54, 54, 54);
        Assert.That(SearchNucleotideHits(query, database, 1e-6), Is.Empty);
    }

    // Two HSPs of the pair: of the alignments BLAST traces back, those sharing an end point with a better one are cut
    // and re-scored, so no third alignment is reported.
    [Test]
    public void SearchNucleotideHits_HspsOfADivergedPair_EqualBlastn()
    {
        var hits = SearchNucleotideHits([G("a02", A02)], [G("b02", B02), G("b03", B03)], 1e-6)
            .Where(h => h.SubjectId == "b03").ToList();

        Assert.That(hits, Has.Count.EqualTo(2));
        Assert.That(hits.Select(h => (h.Identities, h.AlignmentColumns, h.QueryMatchSpan, h.SubjectMatchSpan)),
            Is.EqualTo(new[] { (80, 105, 102, 104), (101, 148, 142, 142) }), string.Join("; ", hits.Select(h => $"{h.BitScore} {h.EValue}")));
    }

    // Low-complexity input without DUST: every diagonal is a candidate. BLAST+ 2.12.0 blastn -task blastn -dust no
    // lists 799 HSPs for 20,000 A against itself; min_diag_separation 50 keeps the alignments 50 diagonals apart.
    [Test]
    [CancelAfter(120_000)]
    public void SearchNucleotideHits_LongHomopolymerAgainstItself_EqualsBlastn()
    {
        var gene = new Gene("a", "a", 0, 20_000, '+', new string('A', 20_000));

        var hits = SearchNucleotideHits([gene], [gene], dust: false);

        Assert.Multiple(() =>
        {
            Assert.That(hits, Has.Count.EqualTo(799));
            Assert.That(hits.Take(3).Select(h => (h.Identities, h.AlignmentColumns)),
                Is.EqualTo(new[] { (20_000, 20_000), (19_950, 19_950), (19_950, 19_950) }));
            Assert.That(hits.All(h => h.Identities == h.AlignmentColumns), Is.True);
        });
    }

    // Tandem repeats (trinucleotide run against its reverse complement). BLAST+ 2.12.0 blastn -task blastn -dust no
    // lists seven HSPs; the alignments that share a start or an end are purged as
    // Blast_HSPListPurgeHSPsWithCommonEndpoints does, and the cut-off rest is re-scored as NCBI does.
    [Test]
    public void SearchNucleotideHits_TandemRepeatCommonEndpoints_EqualBlastn()
    {
        const string query =
            "TACTTTAAATAAGAAATTTTAACTCAAAAATAAATCATAATCTATTTACGAACATGTTACTTGAGTTATAATTTTCATTAGTTATACATCAATAAAAAAT" +
            "TATATAGTATTAATAACACTATTCTTAGTGATTAGAGTTTTTAGTTAAAACTTAACCATCCAGTAATTGTTTTATTTAAGTATCCAATGATAATTTAAAG" +
            "AATATAAACTTTTTATAACTTATATCTTAGATATCTGAGTGTGATTTTTCAAATCAATATTAAGCAAAAGAAAATACATATAACTAAACATTTATATTTA" +
            "TGTTAAGAAGTAATATGCAAGAATTCTTTTAAATACTACATAAATTTTTCCAATCCTTATAATACGAATGTTAACGCTTAAAATGTTTTGTATAGCTTCA" +
            "TTACCAGCAGCAGCAGCAGCCGCAGCAGCACCATTAGCAGCAGCATCAGCAGCAGCAGCCGCAGCAGCAGCATCATAAGCAGCAGTAGCAGCAGCAGAAG" +
            "CAGCGGGAGCACCAGCAACAGCAGCGGCATCAGCAGCAGCAGCAGCAGCTGCAGCAGCGTCGTCGTCGTCGTCGTCGTCGTCTTCGTCGTCGGTCGTCGT" +
            "CGTCGTCGTCGTCGTCGTCGTCGACGTCGGTCGTCTTCGTCGTCGTCGTCGGCGTCGTCGTCGTCGTCGTCGTCGTCGCCGTTCCCTCGTCGTCGTCGTA" +
            "GTCGTCGTCCTCGTCGTCGTCGTCGTCGTCGTC";
        const string record =
            "GACGGCGACGACGACGACGACGAGGACGACGACTACGACGACGACGAGGGAACGGCGACGACGACGAAGACGACGACGACGCCGACGACGACGACGAAGA" +
            "CGACCGACGTCGACGACGACGACGACGACGACGACGACGACCGACGACGAAGACGACGACGACGACGACGACGACGCTGGTGCAGCTGCTGCTGCTGCTG" +
            "CTGATGCCGCTGCTGTTGCTGGTGCTCCCGATGCTTCTGCTGATGCTACTGCTGCTTATGATGCTGCTGCTTCGGCTGTTGCTGCTGATGCTGCTGCTAA" +
            "TGGTGCTGCTGCGGCTGCTTCTGCTGCTGGTAATGAAGCTATACAAAACATTTTAAGCGTTAACATTCGTATTATAAGGATTGGAAAAATTTATGTAGTA" +
            "TTTAAATGAATTCTTGCATATTACTTCTTAACATAAATATAAATGTTTAGTTATATGTATTTTCTTTTGCTTAATATTGATTTGAAAAATCACACTCAGA" +
            "TATCTAAGATATAAGTTATAAAAAGTTTATATTCTTTAAATTATCATTGGATACTTAAATAAAACAATTACTGGATGGTTAAGTTTTAACCAAAAACTCT" +
            "AATCACTAAGAATAGTGTTATTAATACTATATAATTTGTTATTGATGTATAAGTAATGAAAATTATAACTCAACTAACATGTTCGTAAATAGATTATGAT" +
            "TTATTTTTGACTTAAAATTTCTTATTTAAAGTA";

        var hits = SearchNucleotideHits(
            [new Gene("q", "a", 0, query.Length, '+', query)], [new Gene("s", "b", 0, record.Length, '+', record)],
            dust: false);

        // identities, alignment columns, query span, subject span
        Assert.That(hits.Select(h => (h.Identities, h.AlignmentColumns, h.QueryMatchSpan, h.SubjectMatchSpan)),
            Is.EqualTo(new[]
            {
                (719, 733, 733, 733), (186, 265, 251, 261), (72, 85, 85, 82), (59, 74, 74, 74), (53, 70, 70, 70),
                (18, 19, 19, 19), (13, 13, 13, 13),
            }));
    }

    // A record over BLAST+'s chunk size (MAX_DBSEQ_LEN 5,000,000) with a mutated copy of a 7-letter tandem repeat
    // straddling the first chunk boundary. The expected list is BLAST+ 2.12.0 blastn -task blastn -dust no -evalue 1e-6
    // on the same sequences; searching the record in one piece gives a different one.
    [Test]
    public void SearchNucleotideHits_RecordLongerThanTheChunkSize_EqualsBlastn()
    {
        uint state = 12;
        int Next()
        {
            state = (state * 1103515245u + 12345u) & 0x7FFFFFFF;
            return (int)(state >> 16);
        }

        string Random(int length) => string.Create(length, 0, (span, _) =>
        {
            for (int i = 0; i < span.Length; i++)
                span[i] = "ACGT"[Next() % 4];
        });

        string unit = Random(7), left = Random(20);
        string repeat = string.Concat(Enumerable.Repeat(unit, 600 / 7 + 1))[..600];
        string query = left + repeat + Random(20);
        char[] copy = query.ToCharArray();
        for (int i = 0; i < copy.Length; i++)
        {
            if (Next() % 100 < 8)
                copy[i] = "ACGT"[Next() % 4];
        }

        char[] record = Random(5_001_000).ToCharArray();
        copy.CopyTo(record, 4_999_900 - copy.Length / 2);

        var hits = SearchNucleotideHits(
            [new Gene("q", "a", 0, query.Length, '+', query)],
            [new Gene("s", "b", 0, record.Length, '+', new string(record))], 1e-6, dust: false);

        // identities, alignment columns (query and subject spans are equal: no gaps)
        Assert.That(hits.Select(h => (h.Identities, h.AlignmentColumns)), Is.EquivalentTo(new[]
        {
            (601, 640), (471, 499), (461, 492), (421, 443), (379, 408), (362, 380), (280, 303), (265, 276), (263, 275),
            (226, 247), (211, 219), (176, 191), (157, 163), (125, 136), (114, 124), (101, 107), (58, 65), (46, 51),
        }));
    }

    [Test]
    public void FindOrthologsByNucleotideAlignment_InvalidInput_Throws()
    {
        Assert.Multiple(() =>
        {
            Assert.Throws<ArgumentNullException>(() => FindOrthologsByNucleotideAlignment(null!, Genome2));
            Assert.Throws<ArgumentNullException>(() => SearchNucleotideHits(Genome1, null!));
            Assert.Throws<ArgumentException>(
                () => FindOrthologsByNucleotideAlignment([G("g1", G1), G("g1", G2)], Genome2));
        });
    }
}
