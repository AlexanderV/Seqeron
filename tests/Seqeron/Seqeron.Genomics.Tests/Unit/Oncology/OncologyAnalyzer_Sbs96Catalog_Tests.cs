// ONCO-SIG-001 / -004 (B23 review, WP22, F111-F118). The expected catalogs, counts and skip reasons of the oracle
// test were produced by the unmodified SigProfilerMatrixGenerator 1.6.0 (convertVCF + catalogue_generator_single +
// matrix_generator, python 3.13) on random variants and random short contigs; the generator is
// TestData/Oncology/sigprofiler_sbs96_oracle.py and the stored file TestData/Oncology/sigprofiler_sbs96_oracle.txt.gz.
// TestSpec: tests/TestSpecs/ONCO-SIG-001.md   Evidence: docs/Evidence/ONCO-SIG-001-Evidence.md

using System.Collections.Frozen;
using System.Globalization;
using System.IO.Compression;
using System.Text;
using Seqeron.Genomics.IO;

namespace Seqeron.Genomics.Tests.Unit.Oncology;

[TestFixture]
public class OncologyAnalyzer_Sbs96Catalog_Tests
{
    private const string OracleResource = "Seqeron.Genomics.Tests.TestData.Oncology.sigprofiler_sbs96_oracle.txt.gz";

    private sealed record OracleCase(
        int Number,
        bool Adjacent,
        Dictionary<string, string> Reference,
        List<(string Contig, int Position, string ReferenceAllele, string AlternateAllele)> Variants,
        int Analyzed,
        int? Skipped,
        Dictionary<string, int> Why,
        Dictionary<string, int> Catalog,
        Dictionary<string, int> Pentanucleotides,
        string[]? Classified);

    private static readonly IReadOnlyDictionary<string, OncologyAnalyzer.Sbs96SkipReason> ReasonByName =
        new Dictionary<string, OncologyAnalyzer.Sbs96SkipReason>(StringComparer.Ordinal)
        {
            ["unsupported-contig"] = OncologyAnalyzer.Sbs96SkipReason.UnsupportedContig,
            ["unrecognised-reference"] = OncologyAnalyzer.Sbs96SkipReason.UnrecognisedReferenceAllele,
            ["unrecognised-alternate"] = OncologyAnalyzer.Sbs96SkipReason.UnrecognisedAlternateAllele,
            ["reference-equals-alternate"] = OncologyAnalyzer.Sbs96SkipReason.ReferenceEqualsAlternate,
            ["duplicate"] = OncologyAnalyzer.Sbs96SkipReason.DuplicateSubstitution,
            ["out-of-range"] = OncologyAnalyzer.Sbs96SkipReason.PositionOutOfRange,
            ["reference-mismatch"] = OncologyAnalyzer.Sbs96SkipReason.ReferenceMismatch,
            ["ambiguous-context"] = OncologyAnalyzer.Sbs96SkipReason.AmbiguousContext,
        }.ToFrozenDictionary(StringComparer.Ordinal);

    private static List<OracleCase> LoadOracle()
    {
        using Stream raw = typeof(OncologyAnalyzer_Sbs96Catalog_Tests).Assembly.GetManifestResourceStream(OracleResource)
            ?? throw new InvalidOperationException($"Embedded resource '{OracleResource}' not found.");
        using var reader = new StreamReader(new GZipStream(raw, CompressionMode.Decompress));
        var cases = new List<OracleCase>();
        OracleCase? current = null;
        string? line;
        while ((line = reader.ReadLine()) != null)
        {
            string[] fields = line.Split(' ', StringSplitOptions.RemoveEmptyEntries);
            if (fields.Length == 0)
            {
                continue;
            }

            switch (fields[0])
            {
                case "CASE":
                    current = new OracleCase(
                        int.Parse(fields[1], CultureInfo.InvariantCulture),
                        fields.Length > 2 && fields[2] == "ADJ",
                        new Dictionary<string, string>(StringComparer.Ordinal),
                        [],
                        0,
                        null,
                        new Dictionary<string, int>(StringComparer.Ordinal),
                        new Dictionary<string, int>(StringComparer.Ordinal),
                        new Dictionary<string, int>(StringComparer.Ordinal),
                        null);
                    cases.Add(current);
                    break;
                case "REF":
                    current!.Reference[fields[1]] = fields[2];
                    break;
                case "VAR":
                    current!.Variants.Add((
                        fields[1], int.Parse(fields[2], CultureInfo.InvariantCulture), fields[3], fields[4]));
                    break;
                case "ANALYZED":
                    current = current! with { Analyzed = int.Parse(fields[1], CultureInfo.InvariantCulture) };
                    cases[^1] = current;
                    break;
                case "SKIPPED":
                    current = current! with { Skipped = int.Parse(fields[1], CultureInfo.InvariantCulture) };
                    cases[^1] = current;
                    break;
                case "WHY":
                    current!.Why[fields[1]] = int.Parse(fields[2], CultureInfo.InvariantCulture);
                    break;
                case "CAT":
                case "PENTA":
                    Dictionary<string, int> counts = fields[0] == "CAT" ? current!.Catalog : current!.Pentanucleotides;
                    foreach (string field in fields.Skip(1))
                    {
                        string[] parts = field.Split(':');
                        counts[parts[0]] = int.Parse(parts[1], CultureInfo.InvariantCulture);
                    }

                    break;
                case "SEQ":
                    current = current! with { Classified = fields[1..] };
                    cases[^1] = current;
                    break;
                default:
                    throw new InvalidOperationException($"Unknown oracle record '{fields[0]}'.");
            }
        }

        return cases;
    }

    private static Func<string, long, long, string?> ReferenceOf(IReadOnlyDictionary<string, string> contigs)
        => (contig, start, end) =>
        {
            if (!contigs.TryGetValue(contig, out string? bases))
            {
                return null;
            }

            if (start > bases.Length)
            {
                return string.Empty;
            }

            long last = Math.Min(end, bases.Length);
            return bases.Substring((int)start - 1, (int)(last - start + 1));
        };

    [Test]
    public void Build96ContextCatalog_FromVariants_MatchesSigProfilerMatrixGenerator()
    {
        List<OracleCase> cases = LoadOracle();
        Assert.That(cases, Has.Count.GreaterThan(400), "the stored oracle must hold the generated cases");
        int withReasons = 0;
        foreach (OracleCase oracle in cases)
        {
            OncologyAnalyzer.Sbs96CatalogBuild build = OncologyAnalyzer.Build96ContextCatalog(
                oracle.Variants, ReferenceOf(oracle.Reference));

            var nonZero = build.Catalog.Where(entry => entry.Value != 0)
                .ToDictionary(entry => entry.Key, entry => entry.Value, StringComparer.Ordinal);
            Assert.That(nonZero, Is.EquivalentTo(oracle.Catalog), $"case {oracle.Number}: channels");
            Assert.That(build.Catalog, Has.Count.EqualTo(OncologyAnalyzer.Sbs96ChannelCount));
            Assert.That(build.Substitutions, Is.EqualTo(oracle.Analyzed), $"case {oracle.Number}: total_analyzed");
            Assert.That(build.Catalog.Values.Sum(), Is.EqualTo(oracle.Analyzed));

            if (oracle.Skipped is not { } skipped)
            {
                continue; // adjacent substitutions: the doublet branch of the original also logs and counts
            }

            withReasons++;
            int counted = build.SkippedByReason
                .Where(entry => entry.Key != OncologyAnalyzer.Sbs96SkipReason.NotASingleBaseSubstitution)
                .Sum(entry => entry.Value);
            Assert.That(counted, Is.EqualTo(skipped), $"case {oracle.Number}: skipped_count");
            foreach ((string name, int expected) in oracle.Why)
            {
                build.SkippedByReason.TryGetValue(ReasonByName[name], out int actual);
                Assert.That(actual, Is.EqualTo(expected), $"case {oracle.Number}: {name}");
            }

            Assert.That(
                build.Skipped.Count(s => s.Reason != OncologyAnalyzer.Sbs96SkipReason.NotASingleBaseSubstitution),
                Is.EqualTo(skipped), $"case {oracle.Number}: reported variants");
        }

        Assert.That(withReasons, Is.GreaterThan(250), "most cases compare the skip reasons as well");
    }

    /// <summary>
    /// The SBS1536 matrix of the same runs and the lines of the seqinfo files, which give the channel of every counted substitution.
    /// The program stops when it writes those lines for neighbours beyond the end of a contig; such a case has no SEQ record.
    /// </summary>
    [Test]
    public void Build1536ContextCatalog_FromVariants_MatchesSigProfilerMatrixGenerator()
    {
        int classified = 0, counted = 0;
        foreach (OracleCase oracle in LoadOracle())
        {
            Func<string, long, long, string?> reference = ReferenceOf(oracle.Reference);
            OncologyAnalyzer.Sbs1536CatalogBuild build = OncologyAnalyzer.Build1536ContextCatalog(oracle.Variants, reference);
            OncologyAnalyzer.Sbs96CatalogBuild narrow = OncologyAnalyzer.Build96ContextCatalog(oracle.Variants, reference);

            Assert.That(build.Catalog, Has.Count.EqualTo(OncologyAnalyzer.Sbs1536ChannelCount));
            Assert.That(
                build.Catalog.Where(entry => entry.Value != 0), Is.EquivalentTo(oracle.Pentanucleotides), $"case {oracle.Number}: channels");
            Assert.That(OncologyAnalyzer.CollapseToSbs96(build.Catalog), Is.EquivalentTo(narrow.Catalog), $"case {oracle.Number}: collapsed");
            Assert.That(build.Substitutions, Is.EqualTo(oracle.Analyzed));
            Assert.That(build.Skipped, Is.EqualTo(narrow.Skipped));
            Assert.That(build.SkippedByReason, Is.EquivalentTo(narrow.SkippedByReason));
            Assert.That(build.Classified, Is.EqualTo(narrow.Classified));
            if (oracle.Classified is not { } lines)
            {
                continue;
            }

            classified++;
            counted += lines.Length;
            Assert.That(
                build.Classified.Select(v => $"{v.Contig}:{v.Position}:{v.PentanucleotideChannel}"), Is.EquivalentTo(lines), $"case {oracle.Number}: seqinfo");
        }

        Assert.Multiple(() =>
        {
            Assert.That(classified, Is.EqualTo(1_129));
            Assert.That(counted, Is.GreaterThan(1_000));
        });
    }

    [Test]
    public void Build1536ContextCatalog_AcceptsVariantRecordsAndRejectsNull()
    {
        var reference = new Dictionary<string, string>(StringComparer.Ordinal) { ["1"] = "ACGTACGTACGT" };
        OncologyAnalyzer.Sbs1536CatalogBuild build = OncologyAnalyzer.Build1536ContextCatalog(
            [
                new Seqeron.Genomics.Annotation.VariantAnnotator.Variant(
                    "1", 5, "A", "G", Seqeron.Genomics.Annotation.VariantAnnotator.VariantType.SNV),
            ],
            ReferenceOf(reference));

        Assert.Multiple(() =>
        {
            Assert.That(build.Catalog["CG[T>C]AC"], Is.EqualTo(1), "A>G at 1:5 (context GT_CG) folds to CG[T>C]AC");
            Assert.That(build.Classified.Single(), Is.EqualTo(new OncologyAnalyzer.ClassifiedSbsVariant("1", 5, 'A', 'G', "CG[T>C]AC")));
            Assert.Throws<ArgumentNullException>(() => OncologyAnalyzer.Build1536ContextCatalog(
                (IEnumerable<(string, int, string, string)>)null!, (_, _, _) => "ACGTA"));
            Assert.Throws<ArgumentNullException>(() => OncologyAnalyzer.Build1536ContextCatalog(
                (IEnumerable<Seqeron.Genomics.Annotation.VariantAnnotator.Variant>)null!, (_, _, _) => "ACGTA"));
            Assert.Throws<ArgumentNullException>(() => OncologyAnalyzer.Build1536ContextCatalog([("1", 5, "A", "G")], null!));
        });
    }

    [Test]
    public void Build96ContextCatalog_CountsBothBasesOfAnAdjacentPairAndOfADoublet()
    {
        // GRCh37-style synthetic contig; the original counts a doublet in the DBS catalog AND in SBS96.
        var reference = new Dictionary<string, string>(StringComparer.Ordinal) { ["1"] = "AACCGGTTAACCGGTT" };
        OncologyAnalyzer.Sbs96CatalogBuild adjacent = OncologyAnalyzer.Build96ContextCatalog(
            [("1", 5, "G", "T"), ("1", 6, "G", "T")], ReferenceOf(reference));
        Assert.That(adjacent.Substitutions, Is.EqualTo(2));
        Assert.That(adjacent.Catalog["C[C>A]G"], Is.EqualTo(1), "G>T at 5 (context C_G) folds to C[C>A]G");
        Assert.That(adjacent.Catalog["A[C>A]C"], Is.EqualTo(1), "G>T at 6 (context G_T) folds to A[C>A]C");

        OncologyAnalyzer.Sbs96CatalogBuild doublet = OncologyAnalyzer.Build96ContextCatalog(
            [("1", 5, "GG", "TT")], ReferenceOf(reference));
        Assert.That(doublet.Substitutions, Is.EqualTo(2), "convertVCF splits a two-base substitution into two");
        Assert.That(doublet.Catalog["C[C>A]G"], Is.EqualTo(1));
        Assert.That(doublet.Catalog["A[C>A]C"], Is.EqualTo(1));
    }

    [Test]
    public void Build96ContextCatalog_ReportsEveryReasonOfTheOriginal()
    {
        var reference = new Dictionary<string, string>(StringComparer.Ordinal)
        {
            ["1"] = "ACGTACGTACGT",
            ["2"] = "ACNTACGTACGT",
        };
        (string, int, string, string)[] variants =
        [
            ("ZZ", 5, "C", "T"),        // unsupported contig
            ("1", 5, "c", "T"),         // lower-case reference allele
            ("1", 5, "A", "t"),         // lower-case alternate allele
            ("1", 5, "A", "A"),         // reference equals alternate
            ("1", 5, "A", "G"),         // counted
            ("1", 5, "A", "G"),         // duplicate of the line before
            ("1", 2, "C", "T"),         // position < 3
            ("1", 12, "T", "C"),        // last base of the contig
            ("1", 5, "G", "T"),         // reference mismatch (genome has A)
            ("2", 5, "A", "G"),         // N two bases away
            ("1", 5, "AC", "-"),        // deletion
            ("1", 5, "A", "G,T"),       // multi-allelic
        ];

        OncologyAnalyzer.Sbs96CatalogBuild build =
            OncologyAnalyzer.Build96ContextCatalog(variants, ReferenceOf(reference));

        Assert.That(build.Substitutions, Is.EqualTo(1));
        Assert.That(build.Catalog["G[T>C]A"], Is.EqualTo(1), "A>G at 1:5 (context T_C) folds to G[T>C]A");
        var expected = new Dictionary<OncologyAnalyzer.Sbs96SkipReason, int>
        {
            [OncologyAnalyzer.Sbs96SkipReason.UnsupportedContig] = 1,
            [OncologyAnalyzer.Sbs96SkipReason.UnrecognisedReferenceAllele] = 1,
            [OncologyAnalyzer.Sbs96SkipReason.UnrecognisedAlternateAllele] = 1,
            [OncologyAnalyzer.Sbs96SkipReason.ReferenceEqualsAlternate] = 1,
            [OncologyAnalyzer.Sbs96SkipReason.DuplicateSubstitution] = 1,
            [OncologyAnalyzer.Sbs96SkipReason.PositionOutOfRange] = 2,
            [OncologyAnalyzer.Sbs96SkipReason.ReferenceMismatch] = 1,
            [OncologyAnalyzer.Sbs96SkipReason.AmbiguousContext] = 1,
            [OncologyAnalyzer.Sbs96SkipReason.NotASingleBaseSubstitution] = 2,
        };
        Assert.That(build.SkippedByReason, Is.EquivalentTo(expected));
        Assert.That(build.Skipped, Has.Count.EqualTo(11));
        Assert.That(build.Skipped[0].Contig, Is.EqualTo("ZZ"));
    }

    [Test]
    public void Build96ContextCatalog_AcceptsTheVariantRecordOfTheAnnotationLayer()
    {
        var reference = new Dictionary<string, string>(StringComparer.Ordinal) { ["1"] = "ACGTACGTACGT" };
        OncologyAnalyzer.Sbs96CatalogBuild build = OncologyAnalyzer.Build96ContextCatalog(
            [
                new Seqeron.Genomics.Annotation.VariantAnnotator.Variant(
                    "1", 5, "A", "G", Seqeron.Genomics.Annotation.VariantAnnotator.VariantType.SNV),
            ],
            ReferenceOf(reference));
        Assert.That(build.Catalog["G[T>C]A"], Is.EqualTo(1));
        Assert.That(build.Substitutions, Is.EqualTo(1));
    }

    private static IndexedFasta Fasta(params string[] contigs)
    {
        byte[] file = Encoding.ASCII.GetBytes(string.Concat(contigs.Select((bases, i) => $">chr{i + 1}\n{bases}\n")));
        return new IndexedFasta(new MemoryStream(file), IndexedFasta.BuildIndex(new MemoryStream(file)));
    }

    /// <summary>
    /// The reference of the documentation, an indexed FASTA file (F195): it throws for an unknown contig and for a start below 1. The reasons are those of SigProfilerMatrixGenerator: the contig is looked up first, then the alleles
    /// are checked, then <c>start &lt; 3</c> and an index behind the end of the contig give "The position is out of range".
    /// </summary>
    [TestCase("chr1", 7, "G", "A", null)]
    [TestCase("chr1", 3, "A", "G", null)]
    [TestCase("chr1", 10, "T", "A", null)]
    [TestCase("chrUn", 7, "G", "A", OncologyAnalyzer.Sbs96SkipReason.UnsupportedContig)]
    [TestCase("chrUn", 0, "G", "A", OncologyAnalyzer.Sbs96SkipReason.UnsupportedContig)]
    [TestCase("chr1", 2, "G", "A", OncologyAnalyzer.Sbs96SkipReason.PositionOutOfRange)]
    [TestCase("chr1", 1, "G", "A", OncologyAnalyzer.Sbs96SkipReason.PositionOutOfRange)]
    [TestCase("chr1", 0, "G", "A", OncologyAnalyzer.Sbs96SkipReason.PositionOutOfRange)] // POS 0 is the telomere in VCF
    [TestCase("chr1", 0, "G", "G", OncologyAnalyzer.Sbs96SkipReason.ReferenceEqualsAlternate)]
    [TestCase("chr1", 0, "G", "GA", OncologyAnalyzer.Sbs96SkipReason.NotASingleBaseSubstitution)]
    [TestCase("chr1", -5, "G", "A", OncologyAnalyzer.Sbs96SkipReason.PositionOutOfRange)]
    [TestCase("chr1", int.MinValue, "G", "A", OncologyAnalyzer.Sbs96SkipReason.PositionOutOfRange)]
    [TestCase("chr1", 11, "T", "A", OncologyAnalyzer.Sbs96SkipReason.PositionOutOfRange)]
    [TestCase("chr1", 13, "T", "A", OncologyAnalyzer.Sbs96SkipReason.PositionOutOfRange)]
    [TestCase("chr1", int.MaxValue - 1, "T", "A", OncologyAnalyzer.Sbs96SkipReason.PositionOutOfRange)]
    [TestCase("chr1", int.MaxValue, "T", "A", OncologyAnalyzer.Sbs96SkipReason.PositionOutOfRange)]
    public void ContextCatalogs_WithIndexedFasta_SkipWhatTheReferenceDoesNotHave(string contig, int position, string reference, string alternate, OncologyAnalyzer.Sbs96SkipReason? reason)
    {
        IndexedFasta fasta = Fasta("CGATTAGCCTGA");
        (string, int, string, string)[] variants = [("chr1", 5, "T", "C"), (contig, position, reference, alternate), ("chr1", 9, "C", "A")];

        OncologyAnalyzer.Sbs96CatalogBuild build = OncologyAnalyzer.Build96ContextCatalog(variants, (name, start, end) => fasta.Fetch(name, start, end));
        OncologyAnalyzer.Sbs1536CatalogBuild build1536 = OncologyAnalyzer.Build1536ContextCatalog(variants, (name, start, end) => fasta.Fetch(name, start, end));

        Assert.Multiple(() =>
        {
            Assert.That(build.Skipped.Select(s => (s.Contig, s.Position, s.Reason)), Is.EqualTo(reason is { } why ? [(contig, position, why)] : Array.Empty<(string, int, OncologyAnalyzer.Sbs96SkipReason)>()));
            Assert.That(build.Substitutions, Is.EqualTo(reason is null ? 3 : 2));
            Assert.That(build.Classified.Select(c => c.PentanucleotideChannel), Does.Contain("AT[T>C]AG").And.Contains("GC[C>A]TG"));
            Assert.That(build1536.Classified, Is.EqualTo(build.Classified));
            Assert.That(build1536.Skipped, Is.EqualTo(build.Skipped));
        });
    }

    /// <summary>The two halves of a two-base substitution are looked at one by one, also at the ends of a contig and of the numbers.</summary>
    [TestCase(2, "GA", "CC", new[] { 3 })]
    [TestCase(0, "GA", "CC", new int[0])]
    [TestCase(10, "TG", "AA", new[] { 10 })]
    [TestCase(int.MaxValue, "TG", "AA", new int[0])]
    public void Build96ContextCatalog_TwoBaseSubstitutionAtTheEnds(int position, string reference, string alternate, int[] counted)
    {
        IndexedFasta fasta = Fasta("CGATTAGCCTGA");
        OncologyAnalyzer.Sbs96CatalogBuild build = OncologyAnalyzer.Build96ContextCatalog([("chr1", position, reference, alternate)], (name, start, end) => fasta.Fetch(name, start, end));
        Assert.That(build.Classified.Select(c => c.Position), Is.EqualTo(counted));
        Assert.That(build.Skipped.Select(s => (s.Position, s.Reason)), Is.EqualTo(Enumerable.Repeat((position, OncologyAnalyzer.Sbs96SkipReason.PositionOutOfRange), 2 - counted.Length)));
    }

    /// <summary>The callback is never asked for a start below 1; a failure that does not mean "no such contig" reaches the caller.</summary>
    [Test]
    public void Build96ContextCatalog_AsksForPositionsOfTheContigOnly()
    {
        var asked = new List<(long Start, long End)>();
        OncologyAnalyzer.Build96ContextCatalog([("1", -1, "A", "G"), ("1", 0, "A", "G"), ("1", 2, "A", "G"), ("1", 3, "A", "G"), ("1", int.MaxValue, "A", "G")], (_, start, end) =>
        {
            asked.Add((start, end));
            return start > 5 ? "" : "ACATA"[((int)start - 1)..(int)Math.Min(end, 5)];
        });
        Assert.That(asked, Has.All.Matches<(long Start, long End)>(a => a.Start >= 1 && a.Start <= a.End));
        Assert.That(asked, Does.Contain((1L, 5L)).And.Contains((int.MaxValue - 2L, int.MaxValue + 2L)));
        Assert.Throws<InvalidDataException>(() => OncologyAnalyzer.Build96ContextCatalog([("1", 5, "A", "G")], (_, _, _) => throw new InvalidDataException()));
    }

    [Test]
    public void Build96ContextCatalog_ReferenceWithUnusualAnswers_SkipsWithReason()
    {
        // bases behind every position: the second half of a two-base substitution would lie behind the largest position a variant can have
        OncologyAnalyzer.Sbs96CatalogBuild endless = OncologyAnalyzer.Build96ContextCatalog([("1", int.MaxValue, "CC", "TT")], (_, start, end) => new string('C', (int)(end - start + 1)));
        Assert.That(endless.Classified.Select(v => v.Position), Is.EqualTo(new[] { int.MaxValue }));
        Assert.That(endless.Skipped.Select(v => v.Reason), Is.EqualTo(new[] { OncologyAnalyzer.Sbs96SkipReason.PositionOutOfRange }));

        // the contig is found at first and not for the context
        OncologyAnalyzer.Sbs96CatalogBuild lost = OncologyAnalyzer.Build96ContextCatalog([("1", 5, "C", "T")], (_, start, end) => start == end ? "C" : throw new KeyNotFoundException());
        Assert.That(lost.Skipped.Select(v => v.Reason), Is.EqualTo(new[] { OncologyAnalyzer.Sbs96SkipReason.UnsupportedContig }));
    }

    [Test]
    public void Build96ContextCatalog_RejectsNullArguments()
    {
        Assert.Throws<ArgumentNullException>(() => OncologyAnalyzer.Build96ContextCatalog(
            (IEnumerable<(string, int, string, string)>)null!, (_, _, _) => "ACGTA"));
        Assert.Throws<ArgumentNullException>(() => OncologyAnalyzer.Build96ContextCatalog(
            [("1", 5, "A", "G")], null!));
        Assert.Throws<ArgumentException>(() => OncologyAnalyzer.Build96ContextCatalog(
            [("1", 5, null!, "G")], (_, _, _) => "ACGTA"));
    }

    [Test]
    public void CatalogNormalisationAndGreedyFit_ChainWithoutConversion()
    {
        var reference = new Dictionary<string, string>(StringComparer.Ordinal)
        {
            ["1"] = string.Concat(Enumerable.Repeat("ACGTTGCA", 30)),
        };
        var variants = new List<(string, int, string, string)>();
        for (int position = 3; position < 200; position += 4)
        {
            char at = reference["1"][position - 1];
            variants.Add(("1", position, at.ToString(), at == 'A' ? "G" : "A"));
        }

        // The documented chain: variants -> catalog -> fractions -> greedy fit, all without a cast.
        OncologyAnalyzer.Sbs96CatalogBuild build =
            OncologyAnalyzer.Build96ContextCatalog(variants, ReferenceOf(reference));
        IReadOnlyDictionary<string, double> fractions =
            OncologyAnalyzer.NormalizeToTrinucleotideFrequencies(build.Catalog);
        Assert.That(fractions.Values.Sum(), Is.EqualTo(1.0).Within(1e-12));

        IReadOnlyList<IReadOnlyList<double>> signatures =
        [
            OncologyAnalyzer.EnumerateSbs96Channels().Select(_ => 1.0 / 96.0).ToArray(),
            OncologyAnalyzer.ToChannelVector(fractions),
        ];
        OncologyAnalyzer.GreedySignatureFitResult greedy =
            OncologyAnalyzer.FitSignaturesGreedy(build.Catalog, signatures);
        Assert.That(greedy.Weights[1], Is.GreaterThan(0.9), "the sample's own profile takes nearly all weight");

        OncologyAnalyzer.SignatureFitResult nnls = OncologyAnalyzer.FitSignatures(
            OncologyAnalyzer.ToChannelVector(build.Catalog).Select(c => (double)c).ToArray(), signatures);
        Assert.That(nnls.ReconstructionCosineSimilarity, Is.GreaterThan(0.99));
    }

    [Test]
    public void ChannelVectors_RoundTripAndAlignByLabel()
    {
        IReadOnlyList<string> plotOrder = OncologyAnalyzer.EnumerateSbs96Channels();
        IReadOnlyList<string> fileOrder = OncologyAnalyzer.EnumerateSbs96ChannelsInFileOrder();
        Assert.That(fileOrder, Is.EquivalentTo(plotOrder));
        Assert.That(fileOrder, Is.Ordered.Using<string>(StringComparer.Ordinal));
        Assert.That(fileOrder[0], Is.EqualTo("A[C>A]A"));
        Assert.That(fileOrder[^1], Is.EqualTo("T[T>G]T"));
        Assert.That(fileOrder, Is.Not.EqualTo(plotOrder).AsCollection, "the two orders differ");

        var catalog = new Dictionary<string, double>(StringComparer.Ordinal);
        for (int k = 0; k < plotOrder.Count; k++)
        {
            catalog[plotOrder[k]] = k;
        }

        IReadOnlyList<double> inFileOrder = OncologyAnalyzer.ToChannelVector(catalog, fileOrder);
        IReadOnlyDictionary<string, double> back = OncologyAnalyzer.ToLabelledCatalog(inFileOrder, fileOrder);
        Assert.That(back, Is.EquivalentTo(catalog));
        Assert.That(inFileOrder[0], Is.EqualTo(catalog["A[C>A]A"]));

        Assert.Throws<ArgumentException>(() => OncologyAnalyzer.ToChannelVector(
            new Dictionary<string, double> { ["A[C>A]A"] = 1.0 }));
        Assert.Throws<ArgumentException>(() => OncologyAnalyzer.ToLabelledCatalog([1.0, 2.0]));
    }

    [Test]
    public void ReadSignatureMatrix_ReadsTheCosmicLayoutAndFitsByLabel()
    {
        string[] lines =
        [
            "Type\tSBS1\tSBS5",
            "A[C>A]A\t0.25\t0.5",
            "A[C>A]C\t0.75\t0.5",
        ];
        IReadOnlyList<OncologyAnalyzer.LabelledSignatureColumn> columns =
            OncologyAnalyzer.ReadSignatureMatrix(lines);
        Assert.That(columns.Select(c => c.Name), Is.EqualTo(new[] { "SBS1", "SBS5" }).AsCollection);
        Assert.That(columns[0].Values["A[C>A]C"], Is.EqualTo(0.75));

        var sample = new Dictionary<string, double>(StringComparer.Ordinal)
        {
            ["A[C>A]A"] = 10.0,
            ["A[C>A]C"] = 30.0,
        };
        OncologyAnalyzer.SignatureFitResult fit = OncologyAnalyzer.FitSignatures(
            sample, [.. columns.Select(c => c.Values)]);
        Assert.That(fit.Exposures[0], Is.EqualTo(40.0).Within(1e-9), "the sample is 40 x SBS1");
        Assert.That(fit.Exposures[1], Is.EqualTo(0.0).Within(1e-9));

        Assert.Throws<FormatException>(() => OncologyAnalyzer.ReadSignatureMatrix(["Type\tSBS1", "A[C>A]A\tx"]));
        Assert.Throws<FormatException>(() => OncologyAnalyzer.ReadSignatureMatrix(["Type"]));
        Assert.Throws<FormatException>(() => OncologyAnalyzer.ReadSignatureMatrix(
            ["Type\tSBS1", "A[C>A]A\t1", "A[C>A]A\t2"]));
    }

    [Test]
    public void ClassifyMutationalProcess_RejectsNonFiniteExposuresAndOverflowingTotals()
    {
        Assert.Throws<ArgumentException>(() => OncologyAnalyzer.ClassifyMutationalProcess(
            [("SBS1", double.PositiveInfinity), ("SBS2", 1.0)]));
        Assert.Throws<ArgumentException>(() => OncologyAnalyzer.ClassifyMutationalProcess(
            [("SBS1", double.MaxValue), ("SBS2", double.MaxValue)]));

        OncologyAnalyzer.MutationalProcessClassification ok = OncologyAnalyzer.ClassifyMutationalProcess(
            [("SBS1", 1.0), ("SBS2", 1.0)]);
        Assert.That(ok.DominantProcess, Is.EqualTo(OncologyAnalyzer.MutationalProcess.Aging));
    }

    [Test]
    public void GetMutationalProcess_KnowsTheLabelsOfOlderCosmicReleases()
    {
        Assert.Multiple(() =>
        {
            Assert.That(OncologyAnalyzer.GetMutationalProcess("SBS7"),
                Is.EqualTo(OncologyAnalyzer.MutationalProcess.UltravioletLight));
            Assert.That(OncologyAnalyzer.GetMutationalProcess("SBS10"),
                Is.EqualTo(OncologyAnalyzer.MutationalProcess.PolymeraseProofreadingDeficiency));
            Assert.That(OncologyAnalyzer.GetMutationalProcess("SBS22"),
                Is.EqualTo(OncologyAnalyzer.MutationalProcess.AristolochicAcid));
            Assert.That(OncologyAnalyzer.GetMutationalProcess("Signature.1"),
                Is.EqualTo(OncologyAnalyzer.MutationalProcess.Aging));
            Assert.That(OncologyAnalyzer.GetMutationalProcess("Signature 7"),
                Is.EqualTo(OncologyAnalyzer.MutationalProcess.UltravioletLight));
            Assert.That(OncologyAnalyzer.GetMutationalProcess("Signature_13"),
                Is.EqualTo(OncologyAnalyzer.MutationalProcess.Apobec));
            Assert.That(OncologyAnalyzer.GetMutationalProcess("signature.29"),
                Is.EqualTo(OncologyAnalyzer.MutationalProcess.TobaccoChewing));

            // v2 signatures whose aetiology the COSMIC v2 catalogue leaves open stay unmapped.
            Assert.That(OncologyAnalyzer.GetMutationalProcess("Signature.5"),
                Is.EqualTo(OncologyAnalyzer.MutationalProcess.Unknown));
            Assert.That(OncologyAnalyzer.GetMutationalProcess("Signature.10"),
                Is.EqualTo(OncologyAnalyzer.MutationalProcess.Unknown));
            Assert.That(OncologyAnalyzer.GetMutationalProcess("SBS40"),
                Is.EqualTo(OncologyAnalyzer.MutationalProcess.Unknown));
        });

        OncologyAnalyzer.MutationalProcessClassification classification =
            OncologyAnalyzer.ClassifyMutationalProcess([("Signature.7", 3.0), ("Signature.1", 1.0)]);
        Assert.That(classification.DominantProcess,
            Is.EqualTo(OncologyAnalyzer.MutationalProcess.UltravioletLight));
    }

    [Test]
    public void TrinucleotideTables_CannotBeChangedByACast()
    {
        Assert.That(OncologyAnalyzer.ExomeTrinucleotideCounts, Is.Not.InstanceOf<Dictionary<string, long>>());
        Assert.That(OncologyAnalyzer.GenomeTrinucleotideCounts, Is.Not.InstanceOf<Dictionary<string, long>>());
        Assert.That(OncologyAnalyzer.ExomeTrinucleotideCounts, Has.Count.EqualTo(32));
        Assert.That(OncologyAnalyzer.GenomeTrinucleotideCounts, Has.Count.EqualTo(32));
        Assert.That(OncologyAnalyzer.ExomeTrinucleotideCounts["ACA"], Is.EqualTo(1749730L));
        Assert.That(OncologyAnalyzer.SignatureLabelAliases, Is.Not.InstanceOf<Dictionary<string, string>>());
    }

    [Test]
    public void NormalizeToTrinucleotideFrequencies_NormalisesThePresentChannelsAsDeconstructSigsDoes()
    {
        // getTriContextFraction divides by the row sum of the columns it is given; whichSignatures is where a
        // missing channel is refused ("Check column names on input file").
        var partial = new Dictionary<string, int>(StringComparer.Ordinal)
        {
            ["A[C>A]A"] = 1,
            ["A[C>A]C"] = 3,
        };
        IReadOnlyDictionary<string, double> fractions =
            OncologyAnalyzer.NormalizeToTrinucleotideFrequencies(partial);
        Assert.That(fractions, Has.Count.EqualTo(2));
        Assert.That(fractions["A[C>A]A"], Is.EqualTo(0.25).Within(1e-12));

        Assert.Throws<ArgumentException>(
            () => OncologyAnalyzer.FitSignaturesGreedy(
                partial, [OncologyAnalyzer.EnumerateSbs96Channels().Select(_ => 1.0 / 96.0).ToArray()]),
            "a catalog that does not cover the signatures is refused where the reference refuses it");
    }

    [Test]
    public void BootstrapRefits_RejectNonFiniteSignatures()
    {
        int[] catalog = [.. Enumerable.Repeat(1, 4)];
        IReadOnlyList<IReadOnlyList<double>> broken = [[0.25, 0.25, 0.25, double.NaN]];
        Assert.Throws<ArgumentException>(() => OncologyAnalyzer.BootstrapExposureReplicates(
            catalog, broken, 3, 1, OncologyAnalyzer.BootstrapResampling.Multinomial,
            RandomStream.DotNet, null, OncologyAnalyzer.BootstrapRefit.SumConstrainedLeastSquares));
        Assert.Throws<ArgumentException>(() => OncologyAnalyzer.BootstrapExposures(catalog, broken, 3));
    }

    [Test]
    public void BootstrapExposures_AcceptARealValuedCatalogWithTheTruncatedTotal()
    {
        IReadOnlyList<IReadOnlyList<double>> signatures = [[0.5, 0.5, 0.0, 0.0], [0.0, 0.0, 0.5, 0.5]];
        int[] integral = [10, 10, 30, 30];
        double[] asDoubles = [10.0, 10.0, 30.0, 30.0];

        IReadOnlyList<IReadOnlyList<double>> fromInt = OncologyAnalyzer.ResampleCatalogs(integral, 5, 7);
        IReadOnlyList<IReadOnlyList<double>> fromDouble = OncologyAnalyzer.ResampleCatalogs(asDoubles, 5, 7);
        Assert.That(fromDouble, Is.EqualTo(fromInt).AsCollection, "an integral catalog resamples identically");

        // MSA run_NNLS.py: int(col_sum) mutations are drawn, so a catalog whose total is below 1 gives zeros.
        IReadOnlyList<IReadOnlyList<double>> tiny =
            OncologyAnalyzer.ResampleCatalogs([0.1, 0.2, 0.3, 0.2], 3, 7);
        Assert.That(tiny.SelectMany(r => r), Is.All.Zero);

        IReadOnlyList<IReadOnlyList<double>> fractional =
            OncologyAnalyzer.ResampleCatalogs([1.5, 1.5, 4.5, 4.5], 200, 11);
        Assert.That(fractional.Select(r => r.Sum()).Max(), Is.EqualTo(12.0),
            "12 = int(12.0) draws per multinomial replicate");

        OncologyAnalyzer.SignatureExposureBootstrap bootstrap =
            OncologyAnalyzer.BootstrapExposureReplicates(asDoubles, signatures, 50, 3);
        Assert.That(bootstrap.PointEstimate[0], Is.EqualTo(20.0).Within(1e-9), "10 + 10 counts over a 0.5/0.5 signature");
        Assert.That(bootstrap.Exposures[1], Has.Count.EqualTo(50));

        IReadOnlyList<OncologyAnalyzer.ExposureConfidenceInterval> intervals =
            OncologyAnalyzer.BootstrapExposures(asDoubles, signatures, 50, 0.95, 3);
        Assert.That(intervals[0].PointEstimate, Is.EqualTo(20.0).Within(1e-9));
        Assert.That(intervals[0].Lower, Is.LessThanOrEqualTo(intervals[0].Upper));
        Assert.Throws<ArgumentException>(() => OncologyAnalyzer.BootstrapExposures(
            [double.NaN, 1.0, 1.0, 1.0], signatures, 5));
        Assert.Throws<ArgumentOutOfRangeException>(() => OncologyAnalyzer.BootstrapExposures(
            asDoubles, signatures, 5, 0.0));
    }
}
