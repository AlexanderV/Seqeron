// NEO-PROTEIN-001 — Mutant protein builder: BuildWildType / BuildProteome (research-grade, alpha, not for clinical or diagnostic use)
// Evidence: docs/Evidence/NEO-PROTEIN-001-Evidence.md
// TestSpec: tests/TestSpecs/NEO-PROTEIN-001.md
// Source: Ensembl release 116 / GRCh38.p14 GTF, cDNA, peptide and chromosome FASTA (Dataset D1; MANE Select BRAF, KRAS, TP53, HBA2).
//         https://ftp.ensembl.org/pub/release-116/
//         GFF3 specification v1.26 (CDS phase = bases to skip at the 5' end of the feature; minus strand = descending exons, reverse complement).
//         https://github.com/The-Sequence-Ontology/Specifications/blob/master/gff3.md
//         GENCODE / Ensembl GTF format and tags (stop_codon outside CDS; cds_start_NF, cds_end_NF).
//         https://www.gencodegenes.org/pages/data_format.html
//         NCBI genetic codes, table 1 (standard) and table 2 (vertebrate mitochondrial).
//         https://www.ncbi.nlm.nih.gov/Taxonomy/Utils/wprintgc.cgi?chapter=tgencodes
//         varcode 15.14.1 translate(): non-AUG annotated start codons are normalised to Met. https://pypi.org/project/varcode/
//         Ensembl VEP TranscriptVariationAllele.pm: trailing partial codon is not translated. https://github.com/Ensembl/ensembl-variation
// Oracle: tools/review/oracles/B30/neo_protein_oracle.py (corpus rows genome_equals_cdna / genome_translation_equals_ensembl_peptide = true for all transcripts).

using static Seqeron.Genomics.Tests.Helpers.NeoProteinOracleData;

namespace Seqeron.Genomics.Tests.Unit.Oncology;

[TestFixture]
public class MutantProteinBuilder_BuildWildType_Tests
{
    private static string Pad(int n) => new('C', n);

    private static WildTypeTranscript BuildSynthetic(string contig, string sequence, string gtf, GeneticCode? code = null) =>
        MutantProteinBuilder.BuildWildType(LoadSingle(gtf), FetchFrom(contig, sequence), code);

    #region BuildWildType(TranscriptModel, Func<string,int,int,string>, GeneticCode?)

    // M1 - four MANE transcripts assembled from genome slices + GTF: CDS+stop 2301 / 567 / 1182 / 429 nt, protein 766 / 188 / 393 / 142 aa.
    [TestCase("BRAF", 2301, 766)]
    [TestCase("KRAS", 567, 188)]
    [TestCase("TP53", 1182, 393)]
    [TestCase("HBA2", 429, 142)]
    public void BuildWildType_ManeTranscript_HasSpecifiedLengths(string gene, int cdsWithStopLength, int proteinLength)
    {
        var wt = WildType(gene);

        Assert.That(wt.CdsWithStop.Length, Is.EqualTo(cdsWithStopLength), $"{gene}: CDS+stop length (TestSpec M1, Evidence D1 / S6 pt 2)");
        Assert.That(wt.Cds.Length, Is.EqualTo(cdsWithStopLength - 3), $"{gene}: CDS without the stop codon");
        Assert.That(wt.Protein.Length, Is.EqualTo(proteinLength), $"{gene}: protein length without terminal stop (Ensembl 116 peptide)");
        Assert.That(wt.Protein, Is.EqualTo(Transcripts[gene].Protein), $"{gene}: protein equals the Ensembl peptide of the model row (INV-1)");
        Assert.That(wt.TranscriptId, Is.EqualTo(Transcripts[gene].Transcript), $"{gene}: transcript id of the model");
        Assert.That(wt.Complete, Is.True, $"{gene}: start and stop codon annotated -> complete");
        Assert.That(wt.Warning, Is.Null.Or.Empty, $"{gene}: complete MANE transcript carries no warning");
    }

    // M1 - INV-2: the spliced exons equal the Ensembl cDNA record; 5'UTR + CDS+stop + 3'UTR = cDNA.
    [TestCase("BRAF")]
    [TestCase("KRAS")]
    [TestCase("TP53")]
    [TestCase("HBA2")]
    public void BuildWildType_ManeTranscript_CdsAndUtrReassembleEnsemblCdna(string gene)
    {
        var wt = WildType(gene);
        var row = Transcripts[gene];

        Assert.That(row.Cdna, Does.EndWith(wt.CdsWithStop + wt.ThreePrimeUtr),
            $"{gene}: CDS+stop followed by the 3'UTR (transcript sense) is the 3' end of the Ensembl cDNA record (INV-2)");
        Assert.That(wt.ThreePrimeUtr.Length, Is.EqualTo(row.ThreePrimeUtrLength), $"{gene}: 3'UTR length of the model row");
        Assert.That(wt.Cds + wt.CdsWithStop[^3..], Is.EqualTo(wt.CdsWithStop), $"{gene}: CdsWithStop = Cds + stop codon");
        Assert.That(wt.Cds, Does.StartWith("ATG"), $"{gene}: CDS begins with the initiator codon");
    }

    // M1 - hand-checked residues of Dataset D1: KRAS CDS 1-60 and protein 1-30.
    [Test]
    public void BuildWildType_Kras_FirstCodonsMatchEvidence()
    {
        var wt = WildType("KRAS");

        Assert.That(wt.Cds, Does.StartWith("ATGACTGAATATAAACTTGTGGTAGTTGGAGCTGGTGGCGTAGGCAAGAGTGCCTTGACG"),
            "Evidence D1: KRAS CDS 1-60 (minus strand, 4 CDS parts joined in descending genomic order and reverse-complemented)");
        Assert.That(wt.Protein, Does.StartWith("MTEYKLVVVGAGGVGKSALTIQLIQNHFVD"), "Evidence D1: KRAS protein 1-30");
        Assert.That(wt.Cds.Substring(33, 6), Is.EqualTo("GGTGGC"), "Evidence D1: codon 12 = c.34-36 GGT, codon 13 = c.37-39 GGC");
    }

    // M1 - hand-checked residues of Dataset D1: BRAF residues 590-610 and HBA2 codons 135-142 + stop.
    [Test]
    public void BuildWildType_BrafAndHba2_HotspotNeighbourhoodMatchesEvidence()
    {
        Assert.That(WildType("BRAF").Protein.Substring(589, 21), Is.EqualTo("VKIGDFGLATVKSRWSGSHQF"),
            "Evidence D1: BRAF protein 590-610 (V600 is residue 11 of the slice)");
        var hba2 = WildType("HBA2");
        Assert.That(hba2.Protein, Does.EndWith("TVLTSKYR"), "Evidence D1: HBA2 codons 135-142 = TVLTSKYR");
        Assert.That(hba2.CdsWithStop, Does.EndWith("ACCGTGCTGACCTCCAAATACCGTTAA"),
            "Evidence D1: codons 135-142 ACC GTG CTG ACC TCC AAA TAC CGT then stop TAA (c.427-429, GTF stop_codon outside the CDS)");
        Assert.That(WildType("TP53").Protein.Substring(209, 7), Is.EqualTo("NTFRHSV"), "Evidence D1: TP53 protein 210-216");
    }

    // M20 - synthetic transcripts SYN1 (plus, 2 exons, phase 0/1), SYN2 (minus, phase 0/2), SYN3 (contig MT, table 2) from the genome slice.
    [TestCase("SYN1", 60, 19, 20)]
    [TestCase("SYN2", 66, 21, 15)]
    [TestCase("SYN3", 54, 17, 12)]
    public void BuildWildType_SyntheticTranscript_EqualsCorpusRow(string gene, int cdsWithStopLength, int proteinLength, int utrLength)
    {
        var wt = WildType(gene);
        var row = Transcripts[gene];

        Assert.That(wt.Protein, Is.EqualTo(row.Protein), $"{gene}: protein equals the corpus row");
        Assert.That(wt.Protein.Length, Is.EqualTo(proteinLength), $"{gene}: protein length of the corpus row");
        Assert.That(wt.CdsWithStop.Length, Is.EqualTo(cdsWithStopLength), $"{gene}: CDS+stop length of the corpus row");
        Assert.That(wt.ThreePrimeUtr.Length, Is.EqualTo(utrLength), $"{gene}: 3'UTR length of the corpus row");
        Assert.That(row.Cdna, Does.EndWith(wt.CdsWithStop + wt.ThreePrimeUtr), $"{gene}: spliced exons reassemble the cDNA of the corpus row (INV-2)");
    }

    // M20 / INV-10 - SYN3 sits on contig MT: its annotated stop codon AGA is a stop only in table 2.
    [Test]
    public void BuildWildType_MitochondrialSyn3_UsesTable2StopCodon()
    {
        var wt = WildType("SYN3");

        Assert.That(wt.CdsWithStop[^3..], Is.EqualTo("AGA"), "SYN3 stop codon c.52-54 = AGA (stop in NCBI table 2 only)");
        Assert.That(wt.Complete, Is.True, "table 2 accepts AGA as the stop of the annotated CDS");
        Assert.That(wt.Protein, Is.EqualTo("MPFVARVPFDRDPAVSI"), "corpus protein of SYN3 (varcode, table 2)");
        Assert.That(MutantProteinBuilder.BuildWildType(Model("SYN3"), Fetch, GeneticCode.VertebrateMitochondrial), Is.EqualTo(wt),
            "an explicit table 2 equals the default selected by the MT contig name");
    }

    // INV-10 - table 2 is selected for contigs MT, chrM and M: TGA = Trp, ATA = Met (CDS ATG TGA ATA CCC + stop AGA = M W M P).
    [TestCase("MT")]
    [TestCase("chrM")]
    [TestCase("M")]
    public void BuildWildType_MitochondrialContigNames_UseTable2(string contig)
    {
        string sequence = Pad(9) + "ATGTGAATACCC" + "AGA" + Pad(8);
        string gtf = SyntheticGtf(contig, "TX_MT", '+', (1, 32), new[] { (1, 32) }, new[] { (10, 21, 0) }, (10, 12), (22, 24));

        var wt = BuildSynthetic(contig, sequence, gtf);

        Assert.That(wt.Protein, Is.EqualTo("MWMP"), $"{contig}: table 2 translates TGA as Trp (W) and ATA as Met (M) (NCBI table 2)");
        Assert.That(wt.CdsWithStop, Is.EqualTo("ATGTGAATACCCAGA"), $"{contig}: CDS + stop codon AGA");
    }

    // INV-10 (control) - the same bases on a nuclear contig are table 1: TGA is a stop inside the CDS, no "MWMP" protein.
    [Test]
    public void BuildWildType_NuclearContig_DoesNotUseTable2()
    {
        string sequence = Pad(9) + "ATGTGAATACCC" + "AGA" + Pad(8);
        string gtf = SyntheticGtf("C7", "TX_NUC", '+', (1, 32), new[] { (1, 32) }, new[] { (10, 21, 0) }, (10, 12), (22, 24));

        var wt = BuildSynthetic("C7", sequence, gtf);

        Assert.That(wt.Protein, Is.Not.EqualTo("MWMP"), "table 1: TGA is a stop codon, never Trp (NCBI table 1)");
    }

    // S1 - non-zero first CDS phase 2 with tag cds_start_NF: the first 2 bases are skipped, protein starts at the first complete codon.
    [Test]
    public void BuildWildType_FirstPhase2_PlusStrand_SkipsPhaseBases()
    {
        string sequence = Pad(9) + "GT" + "AAACCCTTTGGGCAC" + "TAA" + Pad(6);
        string gtf = SyntheticGtf("T1", "TX_P2", '+', (1, 35), new[] { (1, 35) }, new[] { (10, 26, 2) }, null, (27, 29), null, "cds_start_NF");

        var wt = BuildSynthetic("T1", sequence, gtf);

        Assert.That(wt.Protein, Is.EqualTo("KPFGH"), "phase 2 = skip 2 bases (S5 pt 3); AAA CCC TTT GGG CAC = K P F G H (table 1)");
        Assert.That(wt.Cds, Is.EqualTo("AAACCCTTTGGGCAC"), "CDS starts after the skipped bases");
        Assert.That(wt.CdsWithStop, Does.EndWith("TAA"), "stop codon feature 27-29 follows the CDS");
        Assert.That(wt.Warning, Is.Not.Null.And.Not.Empty, "S1: cds_start_NF / non-zero first phase is reported in Warning");
        Assert.That(wt.Complete, Is.False, "start codon not annotated (cds_start_NF) -> not complete");
    }

    // S1 - first CDS phase 1: one base skipped.
    [Test]
    public void BuildWildType_FirstPhase1_PlusStrand_SkipsPhaseBases()
    {
        string sequence = Pad(9) + "G" + "AAACCCTTTGGGCAC" + "TAA" + Pad(6);
        string gtf = SyntheticGtf("T1", "TX_P1", '+', (1, 34), new[] { (1, 34) }, new[] { (10, 25, 1) }, null, (26, 28), null, "cds_start_NF");

        var wt = BuildSynthetic("T1", sequence, gtf);

        Assert.That(wt.Protein, Is.EqualTo("KPFGH"), "phase 1 = skip 1 base (S5 pt 3)");
        Assert.That(wt.Warning, Is.Not.Null.And.Not.Empty, "S1: Warning set for a non-zero first phase");
    }

    // S1 - the same transcript on the minus strand (contig = reverse complement, features reflected): phase counts from the 5' end in transcript sense.
    [Test]
    public void BuildWildType_FirstPhase2_MinusStrand_SkipsPhaseBases()
    {
        string transcriptSense = Pad(9) + "GT" + "AAACCCTTTGGGCAC" + "TAA" + Pad(6);
        string forward = ReverseComplement(transcriptSense);
        string gtf = SyntheticGtf("T1", "TX_P2M", '-', (1, 35), new[] { (1, 35) }, new[] { (10, 26, 2) }, null, (7, 9), null, "cds_start_NF");

        var wt = BuildSynthetic("T1", forward, gtf);

        Assert.That(wt.Protein, Is.EqualTo("KPFGH"), "minus strand: 5' end of the CDS feature is its End; phase 2 skips 2 bases there (S5 pt 3)");
    }

    // S2 - cds_end_NF without stop codon, CDS length 16 (not a multiple of 3): the trailing partial codon (1 nt) is dropped.
    [Test]
    public void BuildWildType_CdsEndNotFound_DropsTrailingPartialCodon()
    {
        string sequence = Pad(9) + "ATGAAACCCTTTGGGC" + Pad(15);
        string gtf = SyntheticGtf("T1", "TX_ENDNF", '+', (1, 40), new[] { (1, 40) }, new[] { (10, 25, 0) }, (10, 12), null, null, "cds_end_NF");

        var wt = BuildSynthetic("T1", sequence, gtf);

        Assert.That(wt.Protein, Is.EqualTo("MKPFG"), "ATG AAA CCC TTT GGG = M K P F G; the lone C is a partial codon (VEP: not translated)");
        Assert.That(wt.Complete, Is.False, "S2: no stop codon, partial last codon -> Complete == false");
        Assert.That(wt.Warning, Is.Not.Null.And.Not.Empty, "S2: the incomplete CDS end is reported");
    }

    // C4 - partial codon of 2 nt at the transcript end: dropped, no 'X' residue in the protein (VEP appends X to the peptide; the builder keeps residues only).
    [Test]
    public void BuildWildType_TwoNucleotidePartialCodon_ProteinHasNoX()
    {
        string sequence = Pad(9) + "ATGAAACCCTTTGGGCA" + Pad(14);
        string gtf = SyntheticGtf("T1", "TX_ENDNF2", '+', (1, 40), new[] { (1, 40) }, new[] { (10, 26, 0) }, (10, 12), null, null, "cds_end_NF");

        var wt = BuildSynthetic("T1", sequence, gtf);

        Assert.That(wt.Protein, Is.EqualTo("MKPFG"), "2-nt remainder CA is not a codon; INV-11: only residue letters in produced proteins");
        Assert.That(wt.Complete, Is.False, "partial terminal codon -> Complete == false");
    }

    // S3 - annotated non-ATG start codon (TTG, CTG) is translated as Met when the start_codon feature is annotated (varcode translate(), S8 pt 1).
    [TestCase("TTG")]
    [TestCase("CTG")]
    public void BuildWildType_NonAtgAnnotatedStart_FirstResidueIsMet(string startCodon)
    {
        string sequence = Pad(9) + startCodon + "AAACCCTTT" + "TAA" + Pad(8);
        string gtf = SyntheticGtf("T1", "TX_NONATG", '+', (1, 32), new[] { (1, 32) }, new[] { (10, 21, 0) }, (10, 12), (22, 24));

        var wt = BuildSynthetic("T1", sequence, gtf);

        Assert.That(wt.Protein, Is.EqualTo("MKPF"), $"{startCodon} at an annotated start is normalised to Met (varcode 15.14.1 translate()); then AAA CCC TTT = K P F");
    }

    // C5 - fetch returning lower-case bases is upper-cased: same wild type (input robustness, A10).
    [TestCase("BRAF")]
    [TestCase("KRAS")]
    [TestCase("TP53")]
    [TestCase("HBA2")]
    public void BuildWildType_LowerCaseFetch_GivesSameWildType(string gene)
    {
        var lower = MutantProteinBuilder.BuildWildType(Model(gene), FetchLowerCase);

        Assert.That(lower, Is.EqualTo(WildType(gene)), $"{gene}: bases are upper-cased before translation (C5)");
        Assert.That(lower.Cds, Does.Not.Match("[a-z]"), $"{gene}: no lower-case base survives");
    }

    // S11 - determinism: repeated calls give equal wild types.
    [TestCase("KRAS")]
    [TestCase("SYN2")]
    public void BuildWildType_RepeatedCalls_AreEqual(string gene)
    {
        var a = MutantProteinBuilder.BuildWildType(Model(gene), Fetch);
        var b = MutantProteinBuilder.BuildWildType(Model(gene), Fetch);

        Assert.That(b, Is.EqualTo(a), "S11: WildTypeTranscript is a value-equal record");
    }

    // M17 - null arguments throw ArgumentNullException.
    [Test]
    public void BuildWildType_NullArguments_Throw()
    {
        Assert.Throws<ArgumentNullException>(() => MutantProteinBuilder.BuildWildType(null!, Fetch), "M17: null model");
        Assert.Throws<ArgumentNullException>(() => MutantProteinBuilder.BuildWildType(Model("KRAS"), null!), "M17: null fetch delegate");
    }

    #endregion

    #region BuildProteome(IEnumerable<TranscriptModel>, Func<string,int,int,string>, GeneticCode?)

    // S7 - four MANE transcripts give four proteins keyed by transcript id (gap item 41).
    [Test]
    public void BuildProteome_FourManeTranscripts_EqualsModelRowProteins()
    {
        var models = new[] { "BRAF", "KRAS", "TP53", "HBA2" }.Select(Model).ToList();

        var proteome = MutantProteinBuilder.BuildProteome(models, Fetch);

        Assert.That(proteome, Has.Count.EqualTo(4), "S7: 4 MANE transcripts -> 4 proteins");
        foreach (var gene in new[] { "BRAF", "KRAS", "TP53", "HBA2" })
            Assert.That(proteome[Transcripts[gene].Transcript], Is.EqualTo(Transcripts[gene].Protein), $"{gene}: protein of the model row (Ensembl 116 peptide)");
    }

    // S7 - a transcript without CDS is skipped (no entry, no exception).
    [Test]
    public void BuildProteome_TranscriptWithoutCds_IsSkipped()
    {
        var kras = Model("KRAS");
        var noCds = kras with
        {
            Transcript = kras.Transcript with { TranscriptId = "ENST_NOCDS" },
            CdsParts = Array.Empty<(int Start, int End, int Phase)>(),
            StartCodon = null,
            StopCodon = null,
        };

        var proteome = MutantProteinBuilder.BuildProteome(new[] { kras, noCds }, Fetch);

        Assert.That(proteome.Keys, Is.EqualTo(new[] { "ENST00000311936" }), "S7: transcript without CDS skipped");
    }

    // M17 - null arguments throw ArgumentNullException.
    [Test]
    public void BuildProteome_NullArguments_Throw()
    {
        Assert.Throws<ArgumentNullException>(() => MutantProteinBuilder.BuildProteome(null!, Fetch), "M17: null models");
        Assert.Throws<ArgumentNullException>(() => MutantProteinBuilder.BuildProteome(new[] { Model("KRAS") }, null!), "M17: null fetch delegate");
    }

    #endregion
}
