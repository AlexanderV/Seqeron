using Seqeron.Genomics.Metagenomics;
using Format = Seqeron.Genomics.Metagenomics.MetagenomicsAnalyzer.AmrAnnotationFormat;

namespace Seqeron.Genomics.Tests.Unit.Metagenomics;

/// <summary>
/// <c>amrfinder -g</c> / <c>--annotation_format</c> / <c>--pgap</c> (META-RESIST-001, B17 WP27). The expected reports are the
/// output of the unmodified <c>amrfinder</c> 4.2.22 on the GFF files of TestData/AmrGff
/// (tools/review/oracles/B17/amrfinder_gff_oracle.py).
/// </summary>
[TestFixture]
public class MetagenomicsAnalyzer_AmrGff_Tests
{
    private static string Text(string name)
    {
        using var reader = new StreamReader(typeof(MetagenomicsAnalyzer_AmrGff_Tests).Assembly
            .GetManifestResourceStream($"Seqeron.Genomics.Tests.TestData.{name}")
            ?? throw new InvalidOperationException($"Missing embedded resource {name}."));
        return reader.ReadToEnd().Replace("\r", string.Empty);
    }

    private static Dictionary<string, string> Fasta(string name)
        => Text($"AmrFinder.{name}").Split('>', StringSplitOptions.RemoveEmptyEntries)
            .Select(r => r.Split('\n', StringSplitOptions.RemoveEmptyEntries))
            .ToDictionary(l => l[0].Split(' ')[0], l => string.Concat(l.Skip(1)));

    private static string[] FirstWords(IEnumerable<(string Header, string Sequence)> records)
        => records.Select(r => r.Header.Split(' ')[0]).ToArray();

    [TestCase("bakta")]
    [TestCase("genbank")]
    [TestCase("microscope")]
    [TestCase("patric")]
    [TestCase("pgap")]
    [TestCase("prodigal")]
    [TestCase("prokka")]
    [TestCase("pseudomonasdb")]
    [TestCase("rast")]
    [TestCase("standard")]
    public void ReadAmrGff_AnnotationFormat_GivesTheAmrFinderReport(string name)
    {
        var database = MetagenomicsAnalyzer.AmrFinderDatabase.Parse(Text("AmrFinder.fam.tsv"), Text("AmrFinder.AMRProt.fa"), Library());
        var proteinSequences = Fasta("prot.fa");
        var contigSequences = Fasta("dna.fa");
        var records = Text($"AmrGff.{name}.ids").Split('\n', StringSplitOptions.RemoveEmptyEntries).Select(l => l.Split('\t')).ToList();
        var proteins = records.Where(f => f[0] == "P").Select(f => (Header: f[1], Sequence: proteinSequences[f[2]])).ToList();
        var contigs = records.Where(f => f[0] == "C").Select(f => (Header: f[1], Sequence: contigSequences[f[2]])).ToList();
        string[] args = Text($"AmrGff.{name}.args").Split((char[]?)null, StringSplitOptions.RemoveEmptyEntries);

        var annotation = MetagenomicsAnalyzer.ReadAmrGff(Text($"AmrGff.{name}.gff"), proteins, contigs,
            MetagenomicsAnalyzer.ParseAmrAnnotationFormat(args[0]), args.Contains("--pgap"));
        var report = MetagenomicsAnalyzer.FindAmrReport(database,
            FirstWords(proteins).Zip(proteins, (id, p) => (id, p.Sequence)).ToList(),
            FirstWords(contigs).Zip(contigs, (id, c) => (id, c.Sequence)).ToList(), annotation);

        Assert.That(MetagenomicsAnalyzer.ToAmrFinderTsv(report.Hits, true, printNode: true),
            Is.EqualTo(Text($"AmrGff.{name}.expected.tsv")));
    }

    private static string Library()
    {
        using var reader = new StreamReader(new System.IO.Compression.GZipStream(typeof(MetagenomicsAnalyzer_AmrGff_Tests).Assembly
            .GetManifestResourceStream("Seqeron.Genomics.Tests.TestData.AmrFinder.AMR.LIB.gz")!,
            System.IO.Compression.CompressionMode.Decompress));
        return reader.ReadToEnd();
    }

    private static readonly (string, string)[] OneProtein = [("p1 description", "MKV")];
    private static readonly (string, string)[] OneContig = [("c1", "ACGTACGTAC")];

    private static string Row(string attributes, string type = "CDS", string start = "1", string stop = "9", string strand = "+",
        string contig = "c1") => string.Join('\t', contig, "src", type, start, stop, ".", strand, "0", attributes) + "\n";

    [Test]
    public void ReadAmrGff_PercentEncodingProjectPrefixAndDuplicateRows_GiveOneLocus()
    {
        // gff.cpp: unPercent, "Name=project:accession" -> accession (genbank), the gene and CDS rows of one locus are one element of the Set
        string gff = Row("ID=g;Name=PRJ:p%31", "gene") + Row("Name=p1;note=x") + Row("Name=other", "tRNA");

        var loci = MetagenomicsAnalyzer.ReadAmrGff(gff, OneProtein, OneContig);

        Assert.That(loci, Is.EqualTo(new[] { new MetagenomicsAnalyzer.AmrCodingSequence("p1", "c1", 1, 9, true) }));
    }

    [Test]
    public void ReadAmrGff_PgapProjectAccessions_BecomeGnlIdentifiers()
    {
        var loci = MetagenomicsAnalyzer.ReadAmrGff(Row("Name=prj:p1", strand: "-", contig: "prj:c1"),
            [("gnl|prj|p1", "MKV")], [("gnl|prj|c1", "ACGTACGTAC")], Format.Genbank, pgap: true);

        Assert.That(loci, Is.EqualTo(new[] { new MetagenomicsAnalyzer.AmrCodingSequence("gnl|prj|p1", "gnl|prj|c1", 1, 9, false) }));
    }

    [Test]
    public void ReadAmrGff_Errors_AsGffCheck()
    {
        void Throws<T>(string gff, Format format = Format.Genbank, bool pgap = false, (string, string)[]? proteins = null)
            where T : Exception
            => Assert.Throws<T>(() => MetagenomicsAnalyzer.ReadAmrGff(gff, proteins ?? OneProtein, OneContig, format, pgap), gff);

        string good = Row("Name=p1");
        Throws<FormatException>(Row("Name=p1", strand: "."));
        Throws<FormatException>(Row("Name=p1", start: "0"));
        Throws<FormatException>(Row("Name=p1", start: "10"));
        Throws<FormatException>(Row("Name=p1", stop: "9x"));
        Throws<FormatException>(Row(string.Empty));
        Throws<FormatException>(Row("Name=p%G1"));
        Throws<FormatException>(Row("Name=p1", contig: "%20"));
        Throws<ArgumentException>(Row("Name=p2"));
        Throws<ArgumentException>(Row("Name=p1", contig: "c2"));
        Throws<ArgumentException>(good, Format.Prokka, pgap: true);
        Throws<ArgumentException>(good, proteins: [("p1", "MKV"), ("p1 again", "MKV")]);
        Throws<ArgumentException>(Row("ID=1"), Format.Prodigal); // the defline has no " ID="
        Throws<ArgumentException>(Row("ID=1"), Format.Microscope);
        Assert.Throws<ArgumentException>(() => MetagenomicsAnalyzer.ParseAmrAnnotationFormat("GenBank"));
    }
}
