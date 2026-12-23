// HLA-DB-001 — shared inputs of the IPD-IMGT/HLA allele-database reader tests (B29, phase U4).
// Evidence: docs/Evidence/HLA-DB-001-Evidence.md
// TestSpec: tests/TestSpecs/HLA-DB-001.md (§4 fixture paragraph, Appendix A)
// Source: IPD-IMGT/HLA release files, README / Manual / wmda README (https://ftp.ebi.ac.uk/pub/databases/ipd/imgt/hla/);
//         hla.alleles.org "Naming Alleles" (https://hla.alleles.org/pages/nomenclature/naming_alleles/).
// Oracle: tools/review/oracles/B29/hla_db_fixture_oracle.py (generator of the SYNTHETIC fixtures under
//         TestData/Hla/, independent of the C# code; `--check` fails when the committed bytes drift).
// Research-grade, alpha, not for clinical or diagnostic use.
//
// This file holds no test. Every literal below is transcribed from TestSpec Appendix A (the fixture hand
// computations) or copied from the committed fixture bytes; nothing is taken from the C# implementation.

namespace Seqeron.Genomics.Tests.Unit.Oncology;

internal static class HlaAlleleDatabaseTestData
{
    internal const string ReleaseVersionFile = "release_version.txt";
    internal const string AlleleListFile = "Allelelist.txt";
    internal const string GroupGFile = "hla_nom_g.txt";
    internal const string GroupPFile = "hla_nom_p.txt";
    internal const string NomenclatureFile = "hla_nom.txt";
    internal const string ProteinFastaFile = "hla_prot.fasta";
    internal const string NucleotideFastaFile = "hla_nuc.fasta";
    internal const string GenomicFastaFile = "hla_gen.fasta";
    internal const string DatFile = "hla.dat";
    internal const string PseudoFastaFile = "hla_prot_pseudo.fasta";
    internal const string ChecksumFile = "md5checksum.txt";

    /// <summary>The ten files listed by the fixture <c>md5checksum.txt</c> (Appendix A, md5).</summary>
    internal static readonly string[] ChecksummedFiles =
    [
        AlleleListFile, DatFile, GenomicFastaFile, NomenclatureFile, GroupGFile, GroupPFile,
        NucleotideFastaFile, ProteinFastaFile, PseudoFastaFile, ReleaseVersionFile,
    ];

    /// <summary>Peptide P1 (70 aa) of HLA99001 (Appendix A, "CDS and exon arithmetic").</summary>
    internal const string Peptide1 = "MKTAYIAKQRQISFVKSHFSRQLEEDLGLIEGPAGWHNPDCVTTMSRYLDGIPQLKGAWYRVNEHFSTDP";

    /// <summary>The 19-aa truncated protein of the null allele HLA99002 (Appendix A).</summary>
    internal const string NullAllelePeptide = "MKTAYIAKQRQISFVKSHF";

    /// <summary>The 28-aa partial peptide P3 of HLA99011 (Appendix A, "Partial HLA99011").</summary>
    internal const string PartialPeptide = "GSHSMRYFVTSVSRPGRGEPRFIAVGYV";

    /// <summary>The 20-aa peptide P5 of the MICA-style entry HLA99009 (Appendix A).</summary>
    internal const string MicaPeptide = "MRLLPALLCLVLGTAAQVSA";

    /// <summary>The 213-nt CDS of HLA99001: one codon per P1 residue + TAA (Appendix A), as the hla_nuc record (60 + 60 + 60 + 33).</summary>
    internal const string Cds1 =
        "ATGAAAACTGCTTATATTGCTAAACAACGTCAAATTTCTTTTGTTAAATCTCATTTTTCT" +
        "CGTCAATTAGAAGAAGATTTAGGTTTAATTGAAGGTCCTGCTGGTTGGCATAATCCTGAT" +
        "TGTGTTACTACTATGTCTCGTTATTTAGATGGTATTCCTCAATTAAAAGGTGCTTGGTAT" +
        "CGTGTTAATGAACATTTTTCTACTGATCCTTAA";

    /// <summary>The 63-nt CDS of the MICA-style entry HLA99009 (hla_nuc record, 60 + 3).</summary>
    internal const string MicaCds =
        "ATGCGTTTATTACCTGCTTTATTATGTTTAGTTTTAGGTACTGCTGCTCAAGTTTCTGCT" +
        "TAA";

    /// <summary>The 37 mature A*02:01 positions of the pseudosequence (TestSpec M47, PSEUDO).</summary>
    internal static readonly int[] Positions37 =
    [
        7, 9, 24, 45, 59, 62, 63, 66, 67, 69, 70, 73, 74, 76, 77, 80, 81, 84, 91, 95, 97, 99, 102, 114, 116, 118,
        143, 147, 150, 152, 156, 158, 159, 163, 167, 171, 199,
    ];

    /// <summary>Pseudosequence of the synthetic reference HLA99101 (Appendix A).</summary>
    internal const string ReferencePseudosequence = "MCLEDVMEGVWSWKASPPNCCLQFDKVHGSQKDTDWT";

    /// <summary>Opens an embedded fixture as text.</summary>
    internal static StreamReader Open(string fileName) => new(OracleData.Open(fileName));

    /// <summary>The fixture text.</summary>
    internal static string Text(string fileName) => OracleData.ReadAllText(fileName);

    /// <summary>The same text with CRLF line ends (S1, ASSUMPTION A7).</summary>
    internal static string ToCrlf(string text) => text.Replace("\n", "\r\n");

    /// <summary>A six-line `#` header as in every IPD-IMGT/HLA list file (Evidence IMGT-2), synthetic content.</summary>
    internal static string Header6(string fileName) =>
        $"# file: {fileName}\n# date: 2099-01-01\n# version: IPD-IMGT/HLA 3.99.0\n# origin: synthetic\n# repository: synthetic\n# author: synthetic\n";

    /// <summary>All AlleleID,Allele rows of the fixture list file.</summary>
    internal static IReadOnlyList<HlaAlleleListEntry> FixtureAlleleList()
    {
        using StreamReader reader = Open(AlleleListFile);
        return HlaAlleleDatabase.ParseAlleleList(reader, out _);
    }

    /// <summary>Protein / nuc / genomic FASTA fixture records.</summary>
    internal static List<HlaSequenceRecord> FixtureFasta(string fileName)
    {
        using StreamReader reader = Open(fileName);
        return HlaAlleleDatabase.ParseFasta(reader).ToList();
    }

    /// <summary>The seven hla.dat fixture entries, in file order.</summary>
    internal static List<HlaDatEntry> FixtureDat()
    {
        using StreamReader reader = Open(DatFile);
        return HlaAlleleDatabase.ParseDat(reader).ToList();
    }

    /// <summary>The cross-file database assembled from every fixture file (TestSpec M45).</summary>
    internal static HlaAlleleDatabase BuildFixtureDatabase()
    {
        IReadOnlyList<HlaAlleleListEntry> list = FixtureAlleleList();
        IReadOnlyList<HlaGroupLine> g;
        using (StreamReader reader = Open(GroupGFile))
            g = HlaAlleleDatabase.ParseGroupFile(reader, out _);
        IReadOnlyList<HlaGroupLine> p;
        using (StreamReader reader = Open(GroupPFile))
            p = HlaAlleleDatabase.ParseGroupFile(reader, out _);
        return HlaAlleleDatabase.Build(
            list, g, p,
            protein: FixtureFasta(ProteinFastaFile),
            cds: FixtureFasta(NucleotideFastaFile),
            genomic: FixtureFasta(GenomicFastaFile),
            dat: FixtureDat());
    }

    /// <summary>Parses inline allele-list text (header-less lines are fine, S3).</summary>
    internal static IReadOnlyList<HlaAlleleListEntry> ParseList(string text)
    {
        using var reader = new StringReader(text);
        return HlaAlleleDatabase.ParseAlleleList(reader, out _);
    }

    /// <summary>The names of the alleles listed in a G/P line as full list names (<c>GENE*member</c>).</summary>
    internal static string[] FullMembers(HlaGroupLine line) =>
        line.Members.Select(m => line.Gene + "*" + m).ToArray();

    /// <summary>Builds one hla.dat entry from its parts (inline malformed / unusual inputs, M36, M44).</summary>
    /// <param name="id">AlleleID.</param>
    /// <param name="sequence">Lower-case residues; the SQ block is written in 60-nt lines of six groups of ten.</param>
    /// <param name="featureLines">The `FT` lines after <c>FH</c>, verbatim.</param>
    /// <param name="terminator">The terminating line (normally <c>//</c>); null leaves it out.</param>
    internal static string DatEntry(string id, string sequence, IEnumerable<string> featureLines, string? terminator = "//")
    {
        var sb = new System.Text.StringBuilder();
        sb.Append("ID   ").Append(id).Append("; SV 1; standard; DNA; HUM; ").Append(sequence.Length).Append(" BP.\n");
        sb.Append("XX\nAC   ").Append(id).Append(";\nXX\nSV   ").Append(id).Append(".1\nXX\n");
        sb.Append("DT   01-JAN-2099 (Rel. 3.99.0, Created, Version 1)\nXX\n");
        sb.Append("DE   HLA-A*90:99:01:01, Human MHC Class I sequence\nXX\n");
        sb.Append("FH   Key             Location/Qualifiers\nFH\n");
        foreach (string line in featureLines)
            sb.Append(line).Append('\n');
        sb.Append("SQ   Sequence ").Append(sequence.Length).Append(" BP; 0 A; 0 C; 0 G; 0 T; 0 other;\n");
        for (int start = 0; start < sequence.Length; start += 60)
        {
            string chunk = sequence.Substring(start, Math.Min(60, sequence.Length - start));
            var groups = new List<string>();
            for (int g = 0; g < chunk.Length; g += 10)
                groups.Add(chunk.Substring(g, Math.Min(10, chunk.Length - g)));
            sb.Append("     ").Append(string.Join(' ', groups).PadRight(65)).Append((start + chunk.Length).ToString().PadLeft(10)).Append('\n');
        }

        if (terminator is not null)
            sb.Append(terminator).Append('\n');
        return sb.ToString();
    }

    /// <summary>Asserts that the exception message names the 1-based line (ASSUMPTION A6).</summary>
    internal static void AssertNamesLine(Exception ex, int line, string because)
    {
        Assert.That(ex.Message, Does.Match($@"(?i)\bline {line}\b"),
            $"{because}: FormatException message must contain the 1-based line number {line} (TestSpec ASSUMPTION A6), was: {ex.Message}");
    }

    /// <summary>Counts the residues of one kind (used for the SQ header base counts of M34).</summary>
    internal static int CountOf(string sequence, char residue) => sequence.Count(c => c == residue);
}
