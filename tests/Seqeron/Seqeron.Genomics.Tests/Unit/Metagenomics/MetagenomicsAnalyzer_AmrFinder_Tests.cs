using System.Globalization;
using System.IO.Compression;
using Seqeron.Genomics.Alignment;
using Seqeron.Genomics.Metagenomics;
using Throws = NUnit.Framework.Throws;

namespace Seqeron.Genomics.Tests.Unit.Metagenomics;

/// <summary>
/// AMRFinderPlus classification and curated cut-offs (META-RESIST-001, B17 WP20). Expected reports and search rows are the
/// output of the unmodified <c>amrfinder</c> / BLAST+ 2.12.0 / HMMER 3.4 on the fixture (database 2026-10-29.1, records
/// only of the listed references): tools/review/oracles/B17/amrfinder_fixture.py.
/// </summary>
[TestFixture]
public class MetagenomicsAnalyzer_AmrFinder_Tests
{
    private static MetagenomicsAnalyzer.AmrFinderDatabase _database = null!;

    [OneTimeSetUp]
    public void LoadDatabase() => _database = MetagenomicsAnalyzer.AmrFinderDatabase.Parse(Text("fam.tsv"), Text("AMRProt.fa"), Library());

    private static Stream Open(string name)
        => typeof(MetagenomicsAnalyzer_AmrFinder_Tests).Assembly
            .GetManifestResourceStream($"Seqeron.Genomics.Tests.TestData.AmrFinder.{name}")
            ?? throw new InvalidOperationException($"Missing embedded resource {name}.");

    private static string Text(string name)
    {
        using var reader = new StreamReader(Open(name));
        return reader.ReadToEnd().Replace("\r", string.Empty);
    }

    private static string Library()
    {
        using var reader = new StreamReader(new GZipStream(Open("AMR.LIB.gz"), CompressionMode.Decompress));
        return reader.ReadToEnd();
    }

    private static string[][] Rows(string name, char separator = '\t')
        => Text(name).Split('\n', StringSplitOptions.RemoveEmptyEntries)
            .Select(l => l.Split(separator, StringSplitOptions.RemoveEmptyEntries)).ToArray();

    private static int Int(string s) => int.Parse(s, CultureInfo.InvariantCulture);

    private static double Real(string s) => double.Parse(s, CultureInfo.InvariantCulture);

    private static List<(string Id, string Sequence)> Fasta(string name)
    {
        var lines = Text(name).Split('\n', StringSplitOptions.RemoveEmptyEntries);
        var records = new List<(string, string)>();
        for (int i = 0; i + 1 < lines.Length; i += 2)
            records.Add((lines[i][1..], lines[i + 1]));
        return records;
    }

    private static List<MetagenomicsAnalyzer.AmrCodingSequence> Loci()
        => Rows("loci.tsv").Select(f => new MetagenomicsAnalyzer.AmrCodingSequence(f[0], f[1], Int(f[2]), Int(f[3]), f[4] == "+"))
            .ToList();

    private static List<MetagenomicsAnalyzer.AmrAlignment> Blast(string name)
        => Rows(name).Select(f => new MetagenomicsAnalyzer.AmrAlignment(f[0], f[1], Int(f[2]), Int(f[3]), Int(f[4]), Int(f[5]),
            Int(f[6]), Int(f[7]), f[8], f[9])).ToList();

    private static List<MetagenomicsAnalyzer.AmrHmmHit> HmmHits()
    {
        var domains = new Dictionary<(string, string), (double Score, int Length, int From, int To)>();
        foreach (var f in Rows("hmmsearch.domtbl", ' '))
        {
            if (!domains.TryGetValue((f[0], f[4]), out var d) || d.Score <= Real(f[13]))
                domains[(f[0], f[4])] = (Real(f[13]), Int(f[2]), Int(f[17]), Int(f[18]));
        }

        return Rows("hmmsearch.tbl", ' ').Select(f =>
        {
            var d = domains.GetValueOrDefault((f[0], f[3]));
            return new MetagenomicsAnalyzer.AmrHmmHit(f[0], f[3], Real(f[5]), Real(f[8]), d.Length, d.From, d.To);
        }).ToList();
    }

    private static string Report(IReadOnlyList<MetagenomicsAnalyzer.AmrFinderHit> hits, bool withContigs)
        => MetagenomicsAnalyzer.ToAmrFinderTsv(hits, withContigs, printNode: true);

    private static readonly MetagenomicsAnalyzer.AmrFinderOptions Plus = new() { Plus = true };

    // ---- the whole pipeline: the library's blastp / tblastn / hmmsearch and the classification ----

    [Test]
    public void FindAmrElements_Proteins_EqualsAmrFinderReport()
    {
        var hits = MetagenomicsAnalyzer.FindAmrElements(_database, Fasta("prot.fa"), options: Plus);

        Assert.That(Report(hits, false), Is.EqualTo(Text("expected_prot.tsv")));
    }

    [Test]
    public void FindAmrElements_DefaultScope_IsCoreOnlyAsAmrFinderWithoutPlus()
    {
        var hits = MetagenomicsAnalyzer.FindAmrElements(_database, Fasta("prot.fa"));

        Assert.That(Report(hits, false), Is.EqualTo(Text("expected_prot_core.tsv")));
    }

    [Test]
    public void FindAmrElements_IdentMinAndCoverageMin_EqualsAmrFinderReport()
    {
        var options = new MetagenomicsAnalyzer.AmrFinderOptions { Plus = true, MinIdentity = 0.95, MinPartialCoverage = 0.8 };

        var hits = MetagenomicsAnalyzer.FindAmrElements(_database, Fasta("prot.fa"), options: options);

        Assert.That(Report(hits, false), Is.EqualTo(Text("expected_prot_options.tsv")));
    }

    [Test]
    public void FindAmrElements_Contigs_EqualsAmrFinderReport()
    {
        var hits = MetagenomicsAnalyzer.FindAmrElements(_database, proteins: null, Fasta("dna.fa"), options: Plus);

        Assert.That(Report(hits, true), Is.EqualTo(Text("expected_dna.tsv")));
    }

    [Test]
    public void FindAmrElements_ProteinsContigsAndAnnotation_EqualsAmrFinderReport()
    {
        var loci = Loci();
        var located = loci.Select(l => l.ProteinId).ToHashSet();
        var proteins = Fasta("prot.fa").Where(p => located.Contains(p.Id)).ToList();

        var hits = MetagenomicsAnalyzer.FindAmrElements(_database, proteins, Fasta("dna.fa"), loci, Plus);

        Assert.That(Report(hits, true), Is.EqualTo(Text("expected_both.tsv")));
    }

    // ---- amr_report on the BLAST+ / HMMER output ----

    [Test]
    public void ClassifyAmrHits_BlastAndHmmerOutput_EqualsAmrFinderReport()
    {
        var hits = MetagenomicsAnalyzer.ClassifyAmrHits(_database, Blast("blastp.tsv"), null, HmmHits(), Plus);

        Assert.That(Report(hits, false), Is.EqualTo(Text("expected_prot.tsv")));
    }

    [Test]
    public void ClassifyAmrHits_TblastnOutput_EqualsAmrFinderReport()
    {
        var hits = MetagenomicsAnalyzer.ClassifyAmrHits(_database, null, Blast("tblastn.tsv"), null, Plus,
            contigLengths: Fasta("dna.fa").ToDictionary(c => c.Id, c => c.Sequence.Length));

        Assert.That(Report(hits, true), Is.EqualTo(Text("expected_dna.tsv")));
    }

    [Test]
    public void ClassifyAmrHits_CuratedRuleAndMethods()
    {
        var hits = MetagenomicsAnalyzer.ClassifyAmrHits(_database, Blast("blastp.tsv"), null, HmmHits(), Plus)
            .ToDictionary(h => h.ProteinId!);

        Assert.Multiple(() =>
        {
            // 95.10 % identity is below the curated 98 % of aac(3)-IIa: the hit is named at the parent node
            Assert.That(hits["p06_curated_parent"].ElementSymbol, Is.EqualTo("aac(3)-II"));
            Assert.That(hits["p06_curated_parent"].Identity, Is.EqualTo(95.10).Within(0.005));
            // 89.72 % identity fails the default 90 %; only the HMM of the parent family passes its trusted cutoffs
            Assert.That(hits["p07_hmm"].Method, Is.EqualTo("HMM"));
            Assert.That(hits["p07_hmm"].HmmAccession, Is.EqualTo("NF000384.1"));
            Assert.That(hits["p01_allele"].Method, Is.EqualTo("ALLELEP"));
            Assert.That(hits["p03_blast"].ElementSymbol, Is.EqualTo("blaTEM"));
            Assert.That(hits["p04_partial"].Method, Is.EqualTo("PARTIALP"));
            Assert.That(hits["p04_partial"].Coverage, Is.EqualTo(59.79).Within(0.005));
            Assert.That(hits["p05_stop"].Method, Is.EqualTo("INTERNAL_STOP"));
            Assert.That(hits["p08_fusion"].HierarchyNode, Is.EqualTo("aac(6')-Ie::aph(2'')-Ia"));
            Assert.That(hits["p09_stx"].Scope, Is.EqualTo("plus"));
            Assert.That(hits, Does.Not.ContainKey("p11_none"));
        });
    }

    // ---- the searches against BLAST+ ----

    [Test]
    public void BlastProteinSearch_WordSizeFive_EqualsBlastpFastRows()
    {
        var database = new BlastProteinSearch.Database([.. _database.References.Select(r => r.Sequence)]);
        var options = new BlastProteinSearch.Options
        {
            CompositionBasedStatistics = BlastCompositionAdjustment.Mode.None,
            WordSize = 5,
            CompressedAlphabet = true,
            EffectiveDatabaseLength = 10000,
            MaxEValue = 1e-10,
            MaxTargetSequences = 10000,
        };

        var actual = Fasta("prot.fa").SelectMany(p => database.Search(p.Sequence, options).Select(h =>
            $"{_database.References[h.SubjectIndex].Id}\t{p.Id}\t{h.SubjectStart + 1}\t{h.SubjectEnd + 1}\t"
            + $"{_database.References[h.SubjectIndex].Sequence.Length}\t{h.QueryStart + 1}\t{h.QueryEnd + 1}\t{p.Sequence.Length}\t"
            + $"{h.AlignedSubject}\t{h.AlignedQuery}"));

        Assert.That(actual, Is.EquivalentTo(Text("blastp.tsv").Split('\n', StringSplitOptions.RemoveEmptyEntries)));
    }

    [Test]
    public void BlastTranslatedSearch_EqualsTblastnFastRows()
    {
        var contigs = Fasta("dna.fa");
        var references = _database.References;
        var options = new BlastTranslatedSearch.Options
        {
            MaxEValue = 1e-10,
            Threshold = 100,
            TwoHitWindow = 15,
            EffectiveDatabaseLength = 10000,
            MaxTargetSequences = 10000,
            GeneticCodeTable = 11,
        };

        var actual = BlastTranslatedSearch.Search([.. references.Select(r => r.Sequence)], [.. contigs.Select(c => c.Sequence)], options)
            .Select(h => $"{references[h.QueryIndex].Id}\t{contigs[h.SubjectIndex].Id}\t{h.QueryStart + 1}\t{h.QueryEnd + 1}\t"
                + $"{references[h.QueryIndex].Sequence.Length}\t{h.SubjectStart}\t{h.SubjectEnd}\t"
                + $"{contigs[h.SubjectIndex].Sequence.Length}\t{h.AlignedQuery}\t{h.AlignedSubject}");

        Assert.That(actual, Is.EquivalentTo(Text("tblastn.tsv").Split('\n', StringSplitOptions.RemoveEmptyEntries)));
    }

    [Test]
    public void BlastSearches_RejectInvalidSettings()
    {
        Assert.Multiple(() =>
        {
            // blastp: "Word-size must be less than 8"; the sizes 2 - 7 are accepted.
            Assert.That(() => BlastProteinSearch.Search("MKVLAAGG", ["MKVLAAGG"], new() { WordSize = 8 }),
                Throws.InstanceOf<NotSupportedException>());
            Assert.That(() => BlastProteinSearch.Search("MKVLAAGG", ["MKVLAAGG"], new() { EffectiveDatabaseLength = 0 }),
                Throws.InstanceOf<ArgumentOutOfRangeException>());
            Assert.That(() => BlastTranslatedSearch.Search(["MKVLAAGG"], ["ATGAAA"], new() { EffectiveDatabaseLength = 0 }),
                Throws.InstanceOf<ArgumentOutOfRangeException>());
            Assert.That(BlastTranslatedSearch.Search([], ["ATGAAA"]), Is.Empty);
            Assert.That(BlastTranslatedSearch.Search(["MKVLAAGG"], [""]), Is.Empty);
        });
    }

    // ---- input validation ----

    [Test]
    public void AmrFinder_RejectsInvalidInput()
    {
        var protein = new List<(string Id, string Sequence)> { ("a", "MKVLAAGG") };
        Assert.Multiple(() =>
        {
            Assert.That(() => MetagenomicsAnalyzer.FindAmrElements(_database, null), Throws.ArgumentException);
            Assert.That(() => MetagenomicsAnalyzer.FindAmrElements(_database, protein, protein), Throws.ArgumentException,
                "annotation required");
            Assert.That(() => MetagenomicsAnalyzer.FindAmrElements(_database, [.. protein, .. protein]), Throws.ArgumentException,
                "duplicate id");
            Assert.That(() => MetagenomicsAnalyzer.FindAmrElements(_database, protein, options: new() { MinIdentity = 1.5 }),
                Throws.InstanceOf<ArgumentOutOfRangeException>());
            Assert.That(() => MetagenomicsAnalyzer.FindAmrElements(_database, protein, options: new() { MinPartialCoverage = 0.95 }),
                Throws.InstanceOf<ArgumentOutOfRangeException>());
            var noLibrary = MetagenomicsAnalyzer.AmrFinderDatabase.Parse(Text("fam.tsv"), Text("AMRProt.fa"));
            Assert.That(() => MetagenomicsAnalyzer.FindAmrElements(noLibrary, protein), Throws.ArgumentException);
            Assert.That(() => MetagenomicsAnalyzer.AmrFinderDatabase.Parse("a\tmissing_parent\n", string.Empty),
                Throws.InstanceOf<FormatException>());
            Assert.That(() => MetagenomicsAnalyzer.AmrFinderDatabase.Parse(Text("fam.tsv"), ">bad_header\nMK*\n"),
                Throws.InstanceOf<FormatException>());
        });
    }

    [Test]
    public void FindAmrElements_ProteinWithMoreThanTwentyX_IsSkippedAsByFastaCheck()
    {
        var bleO = _database.References.First(r => r.FamilyId == "bleO").Sequence.TrimEnd('*');
        var proteins = new List<(string Id, string Sequence)>
        {
            ("dashes", bleO.Insert(20, "--")),
            ("manyX", bleO + new string('X', 21)),
        };

        var hits = MetagenomicsAnalyzer.FindAmrElements(_database, proteins);

        Assert.That(hits.Select(h => (h.ProteinId, h.Method)), Is.EqualTo(new[] { ((string?)"dashes", "EXACTP") }));
    }
}
