// COMPGEN-ORTHO-001 — alignment-based reciprocal best hits and InParanoid groups.
// Evidence: docs/Evidence/COMPGEN-ORTHO-001-Evidence.md
// Sources: Moreno-Hagelsieb & Latimer (2008) Bioinformatics 24:319 (bit-score ranking, E <= 1e-6, >= 50% coverage);
//          Remm, Storm & Sonnhammer (2001) J Mol Biol 314:1041 and InParanoid 4.1 (in-paralog rules and defaults).
// Reference values: NCBI BLAST+ 2.12.0 blastp -use_sw_tback -comp_based_stats 0..3 (default 2); golden cases from
// tools/review/oracles/B18/blastp_comp_based_stats_oracle.py.

using System.IO.Compression;
using System.Text.Json;
using Seqeron.Genomics.Alignment;
using static Seqeron.Genomics.Analysis.ComparativeGenomics;

namespace Seqeron.Genomics.Tests.Unit.Analysis;

[TestFixture]
public class ComparativeGenomics_AlignmentOrthology_Tests
{
    // P1 = 80 residues; Q1 = P1 with every 5th residue substituted (no shared 5-mer, 80% identity); O1 unrelated.
    private const string P1 = "MSKGEELFTGVVPILVELDGDVNGHKFSVSGEGEGDATYGKLTLKFICTTGKLPVPWPTLVTTFSYGVQCFSRYPDHMKQ";
    private const string Q1 = "MSKGDELFTAVVPIMVELDADVNGYKFSVTGEGEADATYAKLTLRFICTSGKLPIPWPTMVTTFTYGVQSFSRYADHMKE";
    private const string O1 = "MAHHHHHHVGTGSNDDDDKSPMGYRDPMSDNPRRWQWCCNNAPLLQRSTAVWYHIKMFEDCPQNGA";

    private static Gene Protein(string id, string sequence) => new(id, "g", 0, sequence.Length, '+', sequence);

    private static HomologyHit Hit(string q, string s, double bits, double eValue = 1e-20, int span = 100)
        => new(q, s, bits, eValue, 100, 100, span, span, span, span);

    // blastp: raw score, E-value (3 significant digits) and 64/80 identities of P1 against Q1 per -comp_based_stats.
    [TestCase(BlastCompositionAdjustment.Mode.None, 361, 8.61e-52)]
    [TestCase(BlastCompositionAdjustment.Mode.ScaleMatrix, 356, 5.27e-51)]
    [TestCase(BlastCompositionAdjustment.Mode.Conditional, 367, 1.21e-52)]
    [TestCase(BlastCompositionAdjustment.Mode.Unconditional, 367, 1.21e-52)]
    public void SearchProteinHits_MatchesBlastp(BlastCompositionAdjustment.Mode mode, int score, double eValue)
    {
        var hit = SearchProteinHits(
            new[] { Protein("p1", P1) }, new[] { Protein("q1", Q1), Protein("o1", O1) }, compositionBasedStatistics: mode)
            .Single(h => h.SubjectId == "q1");

        Assert.Multiple(() =>
        {
            Assert.That(hit.BitScore, Is.EqualTo(Bits(score)).Within(1e-9));
            Assert.That(hit.EValue, Is.EqualTo(eValue).Within(0.005 * eValue));
            Assert.That(hit.Identities, Is.EqualTo(64));
            Assert.That(hit.AlignmentColumns, Is.EqualTo(80));
            Assert.That(hit.QueryMatchSpan, Is.EqualTo(80));
        });
    }

    [Test]
    public void SearchProteinHits_DefaultIsBlastpCompositionBasedStats2()
    {
        var hit = SearchProteinHits(new[] { Protein("p1", P1) }, new[] { Protein("q1", Q1), Protein("o1", O1) })
            .Single(h => h.SubjectId == "q1");

        Assert.That(hit.BitScore, Is.EqualTo(Bits(367)).Within(1e-9));
    }

    // Every pair blastp 2.12.0 reports for the golden protein sets (biased and low-complexity compositions, X U B Z J O,
    // near-identical copies, long gaps) is found by the default search (blastp seeding, -use_sw_tback) with the score, E-value
    // and alignment extent of its best HSP (any of equally scoring ones is accepted).
    [Test]
    public void SearchProteinHits_ReproducesBlastpCompositionBasedStatistics()
    {
        using var stream = typeof(ComparativeGenomics_AlignmentOrthology_Tests).Assembly.GetManifestResourceStream(
            "Seqeron.Genomics.Tests.TestData.Orthology.blastp_comp_based_stats.jsonl.gz")!;
        using var reader = new StreamReader(new GZipStream(stream, CompressionMode.Decompress));

        var failures = new List<string>();
        int checkedHits = 0, caseIndex = 0;
        while (reader.ReadLine() is { } line)
        {
            var json = JsonDocument.Parse(line).RootElement;
            var q = json.GetProperty("q").EnumerateArray().Select((e, i) => Protein($"q{i}", e.GetString()!)).ToArray();
            var db = json.GetProperty("db").EnumerateArray().Select((e, i) => Protein($"db{i}", e.GetString()!)).ToArray();

            for (int mode = 0; mode < 4; mode++)
            {
                var ours = SearchProteinHits(q, db, 10, (BlastCompositionAdjustment.Mode)mode)
                    .GroupBy(h => (h.QueryId, h.SubjectId))
                    .ToDictionary(g => g.Key, g => g.First()); // hits are in decreasing bit score order
                foreach (var expected in json.GetProperty("hits")[mode].EnumerateArray())
                {
                    checkedHits++;
                    var key = ($"q{expected[0].GetInt32()}", $"db{expected[1].GetInt32()}");
                    double eValue = expected[3].GetDouble();
                    if (!ours.TryGetValue(key, out var hit))
                    {
                        failures.Add($"case {caseIndex} mode {mode} {key}: missing");
                        continue;
                    }

                    bool sameEValue = Math.Abs(hit.EValue - eValue) <= PrintedEValueTolerance(eValue);
                    bool sameAlignment = expected[4].EnumerateArray().Any(a =>
                        hit.QueryMatchSpan == a[0].GetInt32() && hit.SubjectMatchSpan == a[1].GetInt32() &&
                        hit.AlignmentColumns == a[2].GetInt32() && hit.Identities == a[3].GetInt32());
                    if (Math.Abs(hit.BitScore - Bits(expected[2].GetInt32())) > 1e-9 || !sameEValue || !sameAlignment)
                        failures.Add($"case {caseIndex} mode {mode} {key}: {hit} != {expected}");
                }
            }

            caseIndex++;
        }

        Assert.Multiple(() =>
        {
            Assert.That(checkedHits, Is.GreaterThan(300));
            Assert.That(failures, Is.Empty);
        });
    }

    // Half a unit of the last digit blastp prints: 0.0 below 1e-180, %.0e below 1e-99, %.2e below 9e-4, then 3, 2, 1, 0 decimals.
    private static double PrintedEValueTolerance(double eValue) => eValue switch
    {
        0 => 1e-179,
        < 1e-99 => 0.51 * Math.Pow(10, Math.Floor(Math.Log10(eValue))),
        < 9e-4 => 0.0051 * Math.Pow(10, Math.Floor(Math.Log10(eValue))),
        < 0.1 => 0.00051,
        < 1 => 0.0051,
        < 10 => 0.051,
        _ => 0.51,
    };

    private static double Bits(int score) => (0.267 * score - Math.Log(0.041)) / Math.Log(2);

    // Multi = two unrelated 60/50-residue blocks around 60 random residues. S holds mutated copies of both blocks in the same
    // order, W in swapped order, both 400 residues apart.
    private const string MultiQuery =
        "ILYILLDLKSRERSFAVVMKNALADCAIHTLKLMIQVVTFECEASGTGVTADYIVGAKSQFSVAKPQGADGRQYLLVLVKSAKPAYNINI" +
        "KAVGLKGQMLQPEAQANPGWPAVVAYHIVQREVPRQRASDLIDPNKRGDQVSETDGTKRVDQSEEARLCKGIVILTDNYS";
    private const string MultiS =
        "ILYKLLDLKSREWSFAVVMKQALFDCAISTLKLMIQTLTFEEEGSGTGVTADYIVGAKSLQDPVDVTKGRAVCFQSKEDPACLTKQYDAQ" +
        "IADGLNGWVMFLNAAYFVAKIPEVALPWPFSYGFWTGSTLKGLKRKVTPGPLHTRPAKICFIKYQAEFDNYMHWEMDHSYTGLENITTPV" +
        "QNIQDGKIETVIAATAPLESANIASCNAKIKMSVFDIDAIPDQEFLKPGSYRYPNIKYGLTSVIMDPSKPDWVVLSEYTERHLSIASASD" +
        "ESNNLPTFVIVRDLEPKLTLEGTWDTVLLDLLKAVLGSLIFALGVYQIRHSWIEDKYNSADCFEGKRPRLQDLHGGLNDKKLTKTCPSYE" +
        "EYDVTNCPQRTGSRGFADFYVRLPLFDARALLLNDDTVYRAVISEILHKAFTDIPGDNLAWSFTKGKLVSQYPSSGWTFSSGPAEIAGKK" +
        "CVMEMLLGVKRELRRQRASDLIDPNKRGDQVPETDETARRDQSEEARLCKGIVILTDNYE";
    private const string MultiW =
        "REVSRQRISDLIDPTKRGDQVSETDGTKRVDPSEERRLCKGIVILTDNYEQDPVDVTKGRAVCFQSKEDPACLTKQYDAQIADGLNGWVM" +
        "FLNAAYFVAKIPEVALPWPFSYGFWTGSTLKGLKRKVTPGPLHTRPAKICFIKYQAEFDNYMHWEMDHSYTGLENITTPVQNIQDGKIET" +
        "VIAATAPLESANIASCNAKIKMSVFDIDAIPDQEFLKPGSYRYPNIKYGLTSVIMDPSKPDWVVLSEYTERHLSIASASDESNNLPTFVI" +
        "VRDLEPKLTLEGTWDTVLLDLLKAVLGSLIFALGVYQIRHSWIEDKYNSADCFEGKRPRLQDLHGGLNDKKLTKTCPSYEEYDVTNCPQR" +
        "TGSRGFADFYVRLPLFDARALLLNDDTVYRAVISEILHKAFTDIPGDNLAWSFTKGKLVSQYPSSGWTFSSGPAEIAGKKCVMEMLLGVK" +
        "ILYILLDLKSRERSFAVVMKNALADCAIHTLKLGIQVFTFECEASGTGVTADYIVGAKYQ";

    private static string Row(HomologyHit h) => string.Create(System.Globalization.CultureInfo.InvariantCulture,
        $"{h.SubjectId} {Math.Round(h.BitScore, 1)} q{h.QueryStart + 1}-{h.QueryStart + h.QueryMatchSpan} s{h.SubjectStart + 1}-{h.SubjectStart + h.SubjectMatchSpan} {h.Identities}/{h.AlignmentColumns}");

    private static IEnumerable<string> MultiSearch(ProteinSearchAlgorithm algorithm, double maxEValue = 1e-6) =>
        SearchProteinHits(
                new[] { Protein("q", MultiQuery) }, new[] { Protein("s", MultiS), Protein("w", MultiW) },
                maxEValue, algorithm: algorithm)
            .Select(Row);

    // blastp 2.12.0 (outfmt 6, default -comp_based_stats 2): every HSP, with the X-drop traceback and with -use_sw_tback (bit scores of 100 or more printed truncated).
    [TestCase(ProteinSearchAlgorithm.Blastp)]
    [TestCase(ProteinSearchAlgorithm.BlastpSmithWaterman)]
    [TestCase(ProteinSearchAlgorithm.Exhaustive)]
    public void SearchProteinHits_ReportsEveryHspAsBlastp(ProteinSearchAlgorithm algorithm)
    {
        Assert.That(MultiSearch(algorithm), Is.EqualTo(new[]
        {
            "w 115.9 q1-60 s451-510 57/60",
            "s 98.2 q1-59 s1-59 50/59",
            "w 92.8 q121-169 s1-49 44/49",
            "s 92.4 q119-169 s459-509 44/51",
        }));
    }

    // blast_parser.pl: non-overlapping HSPs in the same order on both sequences are summed (S); the second HSP of W is in the
    // other order and is skipped. Bit scores are printed with one decimal.
    [Test]
    public void CombineHighScoringPairs_AsInParanoidBlastParser()
    {
        var hits = SearchProteinHits(
            new[] { Protein("q", MultiQuery) }, new[] { Protein("s", MultiS), Protein("w", MultiW) },
            1e-6, algorithm: ProteinSearchAlgorithm.Blastp);

        var combined = CombineHighScoringPairs(hits, 40);

        Assert.That(combined.Select(h => (h.SubjectId, h.BitScore, h.QueryMatchSpan, h.SubjectMatchSpan,
                h.QueryMatchLength, h.SubjectMatchLength, h.Identities, h.AlignmentColumns)),
            Is.EqualTo(new[]
            {
                ("s", Math.Round(hits.Where(h => h.SubjectId == "s").Sum(h => h.BitScore), 1), 169, 509, 110, 110, 94, 110),
                ("w", Math.Round(hits.First(h => h.SubjectId == "w").BitScore, 1), 60, 60, 60, 60, 57, 60),
            }));
    }

    // blast_parser.pl _check_overlap_linear: at most 5 % of the shorter segment may overlap; the same query start overlaps.
    [TestCase(96, 1)]  // overlap of 4 of 80 residues = 5 %: summed
    [TestCase(95, 0)]  // 5 of 80: skipped
    [TestCase(0, 0)]
    public void CombineHighScoringPairs_OverlapLimit(int secondStart, int summed)
    {
        HomologyHit Hsp(double bits, int start, int length) =>
            new("q", "s", bits, 1e-9, 500, 500, length, length, length, length) { QueryStart = start, SubjectStart = start };

        var combined = CombineHighScoringPairs(new[] { Hsp(100.04, 0, 100), Hsp(50.04, secondStart, 80) }).Single();

        Assert.That(combined.BitScore, Is.EqualTo(summed == 1 ? 150.1 : 100.0));
    }

    [Test]
    public void CombineHighScoringPairs_AppliesCutoffToTheSumAndKeepsHitsWithoutCoordinates()
    {
        HomologyHit Hsp(string s, double bits, int start) =>
            new("q", s, bits, 1e-3, 500, 500, 20, 20, 20, 20) { QueryStart = start, SubjectStart = start };

        var combined = CombineHighScoringPairs(
            new[] { Hsp("a", 25, 0), Hsp("a", 24, 100), Hsp("b", 39.96, 0), Hit("q", "c", 30), Hit("q", "c", 20) }, 40);

        Assert.That(combined.Select(h => (h.SubjectId, h.BitScore)), Is.EqualTo(new[] { ("a", 49.0), ("c", 30.0) }));
    }

    [Test]
    public void FindInParanoidGroupsFromHits_SumsTheHspsOfAPair()
    {
        HomologyHit[] Hsps(string q, string s, double bits) => new[]
        {
            new HomologyHit(q, s, bits, 1e-9, 200, 200, 100, 100, 100, 100) { QueryStart = 0, SubjectStart = 0 },
            new HomologyHit(q, s, bits, 1e-9, 200, 200, 100, 100, 100, 100) { QueryStart = 100, SubjectStart = 100 },
        };

        // Each HSP covers 50 % of the sequences; the pair scores 2 x 60 = 120.
        var group = FindInParanoidGroupsFromHits(
            new[] { "a" }, new[] { "b" }, Hsps("a", "b", 60), Hsps("b", "a", 60), Hsps("a", "a", 90), Hsps("b", "b", 90)).Single();

        Assert.That(group.Score, Is.EqualTo(120));
    }

    // blastp 2.12.0 -use_sw_tback -evalue 10: "-seg no" and "-seg yes -soft_masking true" give 293 over q1-65 (65/65);
    // hard masking ("-seg yes") stops at the low-complexity tail (194, q1-39). The all-low-complexity pair has no hit once
    // its words are not seeded (-seg no: 120, 52/52).
    [TestCase(ProteinSearchAlgorithm.Blastp)]
    [TestCase(ProteinSearchAlgorithm.BlastpSmithWaterman)]
    public void SearchProteinHits_SoftMasking_AsBlastp(ProteinSearchAlgorithm algorithm)
    {
        const string Unique = "MKTAYIAKQRQISFVKSHFSRQLEERLGLIEVQAPILSR";
        const string Low = "PQQPQQPQQQPPQQPQPQQPQQPPQQ";
        var mixed = new[] { Protein("m", Unique + Low) };
        var low = new[] { Protein("l", Low + Low) };

        var soft = SearchProteinHits(mixed, mixed, algorithm: algorithm, softMasking: true).Single();

        Assert.Multiple(() =>
        {
            Assert.That(soft.AlignmentColumns, Is.EqualTo(65));
            Assert.That(soft.Identities, Is.EqualTo(65));
            Assert.That(SearchProteinHits(low, low, algorithm: algorithm).Single().AlignmentColumns, Is.EqualTo(52));
            Assert.That(SearchProteinHits(low, low, algorithm: algorithm, softMasking: true), Is.Empty);
            // The reciprocal best hits soft mask by default (Moreno-Hagelsieb & Latimer 2008: -F "m S" -s T).
            Assert.That(FindOrthologsByAlignment(low, low, algorithm: algorithm), Is.Empty);
            Assert.That(FindOrthologsByAlignment(low, low, algorithm: algorithm, softMasking: false).Count(), Is.EqualTo(1));
        });
    }

    // blastp 2.12.0 (outfmt 6 length nident = 75 72, with and without -use_sw_tback): U-U and X-X are identities, O-J,
    // J-O and X-U are not.
    [TestCase(ProteinSearchAlgorithm.Blastp)]
    [TestCase(ProteinSearchAlgorithm.BlastpSmithWaterman)]
    [TestCase(ProteinSearchAlgorithm.Exhaustive)]
    public void SearchProteinHits_CountsIdentitiesOfTheInputLetters_AsBlastp(ProteinSearchAlgorithm algorithm)
    {
        var hit = SearchProteinHits(
            new[] { Protein("q", "MKTAYIAKQRQISFVKSHFSRQLEERLGLIEVQAPILSRVGDGTQDNLSGAEKAVQVKVKALPDUOJXXWHEFYE") },
            new[] { Protein("s", "MKTAYIAKQRQISFVKSHFSRQLEERLGLIEVQAPILSRVGDGTQDNLSGAEKAVQVKVKALPDUJOXUWHEFYE") },
            algorithm: algorithm).Single();

        Assert.That((hit.AlignmentColumns, hit.Identities), Is.EqualTo((75, 72)));
    }

    // blastn 2.12.0 -task blastn -dust "20 64 1" -soft_masking true -evalue 1e-5: one HSP each. The IUPAC codes of the query
    // lower lambda, so the gap trigger is 27 raw instead of 28 (Blast_ScoreBlkKbpUngappedCalc); with the values of an
    // unambiguous query the seed is dropped.
    [TestCase("GAAAGATGGTCGTCAMACTGAACGGCCTGRTACGGGCAGAGAMCKGGGCCTAACK",
        "GAAGATGGTCGTCAAAATGACGTCTAGGCACGGCAGAGAGCTGGGCCTAACT", "43.7", 52, 50, 52, 41)]
    [TestCase("AAGTATTGACAGTCGTCGHTTGCTGTGASCTCGGATGGGATGGGGGTGCGTAAG",
        "ACAATAGACATTGGTCATTTGCTGTCTACCTCGGTCGGGATGGGGGTCCCTAGG", "35.6", 43, 44, 44, 34)]
    public void SearchNucleotideHits_UsesTheQueryCompositionKarlinBlock_AsBlastn(
        string query, string subject, string bitScore, int querySpan, int subjectSpan, int columns, int identities)
    {
        var hit = SearchNucleotideHits(new[] { Protein("q", query) }, new[] { Protein("s", subject) }, 1e-5).Single();

        Assert.Multiple(() =>
        {
            Assert.That(hit.BitScore.ToString("F1", System.Globalization.CultureInfo.InvariantCulture), Is.EqualTo(bitScore));
            Assert.That((hit.QueryMatchSpan, hit.SubjectMatchSpan, hit.AlignmentColumns, hit.Identities),
                Is.EqualTo((querySpan, subjectSpan, columns, identities)));
        });
    }

    // blast_parser.pl: the segment coverage reads the summed HSP lengths, not the span from the first to the last HSP, also
    // after the HSPs have been combined once.
    [Test]
    public void FindInParanoidGroupsFromHits_SegmentCoverageReadsSummedLengthsOfCombinedHits()
    {
        IReadOnlyList<HomologyHit> Combined(string q, string s) => CombineHighScoringPairs(new[]
        {
            new HomologyHit(q, s, 60, 1e-9, 200, 200, 20, 20, 20, 20) { QueryStart = 0, SubjectStart = 0 },
            new HomologyHit(q, s, 60, 1e-9, 200, 200, 20, 20, 20, 20) { QueryStart = 180, SubjectStart = 180 },
        });

        var combined = Combined("a", "b").Single();
        var groups = FindInParanoidGroupsFromHits(
            new[] { "a" }, new[] { "b" }, Combined("a", "b"), Combined("b", "a"), Combined("a", "a"), Combined("b", "b"));

        Assert.Multiple(() =>
        {
            Assert.That(CombineHighScoringPairs(new[] { combined }).Single(), Is.EqualTo(combined));
            Assert.That((combined.QueryMatchSpan, combined.QueryMatchLength), Is.EqualTo((200, 40)));
            Assert.That(groups, Is.Empty); // 40 of 200 residues < 25 %
        });
    }

    [Test]
    public void UnknownSearchAlgorithm_Throws()
    {
        var one = new[] { Protein("a", P1) };
        var unknown = (ProteinSearchAlgorithm)3;
        Assert.Multiple(() =>
        {
            Assert.Throws<ArgumentOutOfRangeException>(() => SearchProteinHits(one, one, algorithm: unknown));
            Assert.Throws<ArgumentOutOfRangeException>(() => FindOrthologsByAlignment(one, one, algorithm: unknown));
            Assert.Throws<ArgumentOutOfRangeException>(
                () => FindInParanoidGroups(one, one, new InParanoidOptions { SearchAlgorithm = unknown }));
            Assert.Throws<ArgumentOutOfRangeException>(() => CombineHighScoringPairs([], -1));
        });
    }

    [Test]
    public void FindOrthologsByAlignment_DivergedProteins_FoundWhereKmerRankingFindsNothing()
    {
        var g1 = new[] { Protein("p1", P1) };
        var g2 = new[] { Protein("q1", Q1), Protein("o1", O1) };

        var pair = FindOrthologsByAlignment(g1, g2).Single();

        Assert.Multiple(() =>
        {
            Assert.That(FindOrthologs(g1, g2), Is.Empty, "no shared 5-mer");
            Assert.That((pair.Gene1Id, pair.Gene2Id), Is.EqualTo(("p1", "q1")));
            Assert.That(pair.Identity, Is.EqualTo(0.8).Within(1e-12));
            Assert.That(pair.Coverage, Is.EqualTo(1.0));
            Assert.That(pair.AlignmentLength, Is.EqualTo(80));
        });
    }

    [Test]
    public void FindOrthologsFromHits_AppliesEValueCoverageAndBitScoreThenEValueRanking()
    {
        // Moreno-Hagelsieb & Latimer: E <= 1e-6; aligned fraction >= 0.5 of either protein; bit score, then E-value.
        var forward = new[]
        {
            Hit("a", "weakE", 500, eValue: 1e-5),
            Hit("a", "short", 400, span: 49),
            Hit("a", "x", 100, eValue: 1e-20),
            Hit("a", "y", 100, eValue: 1e-30),
        };
        var backward = new[] { Hit("weakE", "a", 500), Hit("short", "a", 400), Hit("x", "a", 100), Hit("y", "a", 100) };

        var pair = FindOrthologsFromHits(forward, backward).Single();

        Assert.That((pair.Gene1Id, pair.Gene2Id), Is.EqualTo(("a", "y")));
    }

    // InParanoid: seed a1-b1 scores 100, self score 200. a2: s(a1,a2)=150 >= best inter-species score of a1 and of a2
    // => in-paralog with confidence (150-100)/(200-100) = 0.5. a3: s(a1,a3)=80 < 100 => out-paralog, excluded.
    // a4: s(a1,a4)=102 => confidence 0.02 < 0.05, not reported.
    private static IReadOnlyList<InParanoidGroup> Cluster(InParanoidOptions? options = null) =>
        FindInParanoidGroupsFromHits(
            new[] { "a1", "a2", "a3", "a4" },
            new[] { "b1" },
            new[] { Hit("a1", "b1", 100) },
            new[] { Hit("b1", "a1", 100) },
            new[] { Hit("a1", "a1", 200), Hit("a1", "a2", 150), Hit("a1", "a4", 102), Hit("a1", "a3", 80) },
            new[] { Hit("b1", "b1", 200) },
            options);

    [Test]
    public void InParanoid_InParalogConfidenceAndOutParalogExclusion()
    {
        var group = Cluster().Single();

        Assert.Multiple(() =>
        {
            Assert.That((group.Score, group.SeedA, group.SeedB), Is.EqualTo((100, "a1", "b1")));
            Assert.That(group.MembersA, Is.EqualTo(new[] { new InParalog("a1", 1.0), new InParalog("a2", 0.5) }));
            Assert.That(group.MembersB, Is.EqualTo(new[] { new InParalog("b1", 1.0) }));
            Assert.That(Cluster(new InParanoidOptions { ConfidenceCutoff = 0 }).Single().MembersA.Select(m => m.GeneId),
                Is.EqualTo(new[] { "a1", "a2", "a4" }));
        });
    }

    [TestCase(50.0, 75)]  // both directions: (100 + 50) / 2
    [TestCase(30.0, -1)]  // reverse hit below 40 bits is no hit at all: no mutual best hit
    public void InParanoid_SymmetrisesInterSpeciesScores(double reverseBits, int expectedScore)
    {
        var groups = FindInParanoidGroupsFromHits(
            new[] { "a1" }, new[] { "b1" },
            new[] { Hit("a1", "b1", 100) }, new[] { Hit("b1", "a1", reverseBits) },
            new[] { Hit("a1", "a1", 200) }, new[] { Hit("b1", "b1", 200) });

        Assert.That(groups.Select(g => g.Score),
            Is.EqualTo(expectedScore < 0 ? Array.Empty<int>() : new[] { expectedScore }));
    }

    [Test]
    public void InParanoid_MergesEquallyScoringSeedPairs()
    {
        // a1 hits b1 and b2 equally (grey zone 0): two seed pairs sharing a1 form one group.
        var groups = FindInParanoidGroupsFromHits(
            new[] { "a1" }, new[] { "b1", "b2" },
            new[] { Hit("a1", "b1", 100), Hit("a1", "b2", 100) },
            new[] { Hit("b1", "a1", 100), Hit("b2", "a1", 100) },
            new[] { Hit("a1", "a1", 200) },
            new[] { Hit("b1", "b1", 200), Hit("b1", "b2", 90), Hit("b2", "b2", 200), Hit("b2", "b1", 90) });

        Assert.That(groups.Single().MembersB.Select(m => (m.GeneId, m.Confidence)),
            Is.EqualTo(new[] { ("b1", 1.0), ("b2", 1.0) }));
    }

    [TestCase(150.0, 1)]
    [TestCase(151.0, 0)]
    public void InParanoid_OutgroupRejectsSeedPairOnlyAbove50Bits(double outgroupBits, int expectedGroups)
    {
        var groups = FindInParanoidGroupsFromHits(
            new[] { "a1" }, new[] { "b1" },
            new[] { Hit("a1", "b1", 100) }, new[] { Hit("b1", "a1", 100) },
            new[] { Hit("a1", "a1", 200) }, new[] { Hit("b1", "b1", 200) },
            hitsAOutgroup: new[] { Hit("a1", "c1", outgroupBits) });

        Assert.That(groups, Has.Count.EqualTo(expectedGroups));
    }

    [Test]
    public void FindInParanoidGroups_FromSequences_GroupsRecentDuplicate()
    {
        // p1' differs from P1 in one residue: closer to P1 than the ortholog Q1 is => in-paralog of P1.
        string duplicate = P1.Remove(10, 1).Insert(10, "A");
        var groups = FindInParanoidGroups(
            new[] { Protein("p1", P1), Protein("p1dup", duplicate) },
            new[] { Protein("q1", Q1), Protein("o1", O1) });

        var group = groups.Single();
        Assert.Multiple(() =>
        {
            Assert.That(group.MembersA.Select(m => m.GeneId), Is.EqualTo(new[] { "p1", "p1dup" }));
            Assert.That(group.MembersB.Select(m => m.GeneId), Is.EqualTo(new[] { "q1" }));
        });
    }

    [Test]
    public void FindInParanoidGroups_TwoPass_ScoresOfTheSecondPassAreUnadjusted()
    {
        // InParanoid 4.1 do_blast_2pass: -C3 selects the pairs, -C0 -FF scores them (P1-Q1: blastp 361 -> 143.67 bits,
        // self hits of P1 and Q1 likewise unadjusted); one pass (-C2) scores P1-Q1 with 367 -> 145.98 bits.
        var a = new[] { Protein("p1", P1) };
        var b = new[] { Protein("q1", Q1), Protein("o1", O1) };

        Assert.Multiple(() =>
        {
            Assert.That(FindInParanoidGroups(a, b).Single().Score, Is.EqualTo(144));
            Assert.That(FindInParanoidGroups(a, b, new InParanoidOptions { TwoPassBlast = false }).Single().Score,
                Is.EqualTo(146));
        });
    }

    [Test]
    public void AlignmentOrthology_NullAndDuplicateArguments_Throw()
    {
        var one = new[] { Protein("a", P1) };
        var none = Array.Empty<HomologyHit>();
        Assert.Multiple(() =>
        {
            Assert.Throws<ArgumentNullException>(() => FindOrthologsByAlignment(null!, one));
            Assert.Throws<ArgumentNullException>(() => FindOrthologsFromHits(none, null!));
            Assert.Throws<ArgumentNullException>(() => SearchProteinHits(one, null!));
            Assert.Throws<ArgumentOutOfRangeException>(
                () => SearchProteinHits(one, one, compositionBasedStatistics: (BlastCompositionAdjustment.Mode)4));
            Assert.Throws<ArgumentOutOfRangeException>(
                () => FindOrthologsByAlignment(one, one, compositionBasedStatistics: (BlastCompositionAdjustment.Mode)(-1)));
            Assert.Throws<ArgumentNullException>(() => FindInParanoidGroups(one, null!));
            Assert.Throws<ArgumentException>(() => FindInParanoidGroupsFromHits(
                new[] { "a", "a" }, new[] { "b" }, none, none, none, none));
        });
    }

    [Test]
    public void KmerRanking_IsCaseInsensitive()
    {
        var pair = FindOrthologs(
            new[] { Protein("a", "ACGTACGTACGTAC") }, new[] { Protein("b", "acgtacgtacgtac") }).Single();

        Assert.That((pair.Identity, pair.Coverage), Is.EqualTo((1.0, 1.0)));
    }

    // BLAST+ 2.12.0: "expect value or cutoff score must be greater than zero"; identity and coverage cutoffs are fractions.
    [Test]
    public void Cutoffs_OutOfRange_Throw()
    {
        var one = new[] { Protein("a", P1) };
        var none = Array.Empty<HomologyHit>();
        Assert.Multiple(() =>
        {
            foreach (double e in new[] { 0, -1, double.NaN })
            {
                Assert.Throws<ArgumentOutOfRangeException>(() => SearchProteinHits(one, one, e));
                Assert.Throws<ArgumentOutOfRangeException>(() => SearchNucleotideHits(one, one, e));
                Assert.Throws<ArgumentOutOfRangeException>(() => FindOrthologsByAlignment(one, one, e));
                Assert.Throws<ArgumentOutOfRangeException>(() => FindOrthologsByNucleotideAlignment(one, one, e));
                Assert.Throws<ArgumentOutOfRangeException>(() => FindOrthologsFromHits(none, none, e));
            }

            foreach (double f in new[] { -0.1, 1.5, double.NaN })
            {
                Assert.Throws<ArgumentOutOfRangeException>(() => FindOrthologsByAlignment(one, one, minCoverage: f));
                Assert.Throws<ArgumentOutOfRangeException>(() => FindOrthologsFromHits(none, none, minCoverage: f));
                Assert.Throws<ArgumentOutOfRangeException>(() => FindReciprocalBestHits(one, one, f));
                Assert.Throws<ArgumentOutOfRangeException>(() => FindReciprocalBestHits(one, one, 0.3, f));
                Assert.Throws<ArgumentOutOfRangeException>(() => FindParalogs(one, f));
                Assert.Throws<ArgumentOutOfRangeException>(() => CompareGenomes(one, one, f));
                Assert.Throws<ArgumentOutOfRangeException>(() => CalculateANI("ACGT", "ACGT", minIdentity: f));
                Assert.Throws<ArgumentOutOfRangeException>(() => CalculateReciprocalAni("", "", minAlignableFraction: f));
                Assert.Throws<ArgumentOutOfRangeException>(() => FindInParanoidGroups(
                    one, one, new InParanoidOptions { SequenceOverlapCutoff = f }));
            }

            Assert.Throws<ArgumentOutOfRangeException>(() => FindInParanoidGroupsFromHits(
                new[] { "a" }, new[] { "b" }, none, none, none, none, new InParanoidOptions { BitScoreCutoff = double.NaN }));
        });
    }

}
