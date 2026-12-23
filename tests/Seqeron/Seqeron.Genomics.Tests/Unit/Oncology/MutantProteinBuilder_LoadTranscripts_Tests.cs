// NEO-PROTEIN-001 — Mutant protein builder: LoadTranscripts / SelectTranscript (research-grade, alpha, not for clinical or diagnostic use)
// Evidence: docs/Evidence/NEO-PROTEIN-001-Evidence.md
// TestSpec: tests/TestSpecs/NEO-PROTEIN-001.md
// Source: GFF3 specification v1.26 (phase, stop codon inside the CDS, Parent= hierarchy).
//         https://github.com/The-Sequence-Ontology/Specifications/blob/master/gff3.md
//         GENCODE / Ensembl GTF format and tags (stop_codon outside CDS, tag, transcript_support_level).
//         https://www.gencodegenes.org/pages/data_format.html ; https://ftp.ensembl.org/pub/release-116/
//         pVACtools top_score_filter.py: --transcript-prioritization-strategy canonical, mane_select, tsl.
//         https://github.com/griffithlab/pVACtools (Hundal J et al. 2020, doi:10.1158/2326-6066.CIR-19-0401)
//         MANE Select (Morales J et al. 2022, doi:10.1038/s41586-022-04558-8).
// Oracle: tools/review/oracles/B30/neo_protein_oracle.py (varcode 15.14.1 + pyensembl 2.47.0, Ensembl 116); corpora in
//         tests/Seqeron/Seqeron.Genomics.Tests/TestData/NeoProteinOracle/ (model rows hold the Ensembl GTF lines of BRAF, KRAS, TP53, HBA2).

using static Seqeron.Genomics.Tests.Helpers.NeoProteinOracleData;

namespace Seqeron.Genomics.Tests.Unit.Oncology;

[TestFixture]
public class MutantProteinBuilder_LoadTranscripts_Tests
{
    private static readonly string[] AllGenes = { "BRAF", "KRAS", "TP53", "HBA2", "SYN1", "SYN2", "SYN3" };

    private static TranscriptModel LoadGff3(string gene) =>
        LoadSingleFrom(GffParser.Parse(ToGff3(Transcripts[gene].GtfLines), GffParser.GffFormat.GFF3));

    private static TranscriptModel LoadSingleFrom(IEnumerable<GffParser.GffRecord> records) =>
        MutantProteinBuilder.LoadTranscripts(records).Single();

    private static int CdsPartsLength(TranscriptModel m) => m.CdsParts.Sum(p => p.End - p.Start + 1);

    #region LoadTranscripts(IEnumerable<GffRecord>)

    // M2 / S5 pt 3 - the KRAS GTF (Ensembl 116, minus strand) is read into the documented transcript fields.
    [Test]
    public void LoadTranscripts_KrasGtf_ReadsTranscriptFields()
    {
        var model = Model("KRAS");

        Assert.That(model.Transcript.TranscriptId, Is.EqualTo("ENST00000311936"), "transcript_id attribute of the Ensembl 116 GTF line");
        Assert.That(model.Transcript.GeneId, Is.EqualTo("ENSG00000133703"), "gene_id attribute");
        Assert.That(model.Transcript.GeneName, Is.EqualTo("KRAS"), "gene_name attribute");
        Assert.That(model.Transcript.Chromosome, Is.EqualTo("12"), "column 1 of the GTF line");
        Assert.That(model.Transcript.Strand, Is.EqualTo('-'), "column 7 of the GTF line");
        Assert.That(model.Transcript.Start, Is.EqualTo(25205246), "transcript feature start (1-based, closed interval, S5 pt 1)");
        Assert.That(model.Transcript.End, Is.EqualTo(25250929), "transcript feature end");
        Assert.That(model.Biotype, Is.EqualTo("protein_coding"), "transcript_biotype attribute");
        Assert.That(model.Tags, Does.Contain("MANE_Select").And.Contain("Ensembl_canonical"),
            "Evidence D1: all four transcripts carry tag MANE_Select and Ensembl_canonical (repeated GTF tag attribute)");
        Assert.That(model.TranscriptSupportLevel, Does.StartWith("1"),
            "transcript_support_level \"1 (assigned to previous version 7)\" in the Ensembl 116 GTF");
    }

    // M2 - the five exons of KRAS-202 (GTF exon features, genomic order irrespective of strand).
    [Test]
    public void LoadTranscripts_KrasGtf_ReadsExons()
    {
        var exons = Model("KRAS").Transcript.Exons.OrderBy(e => e.Start).ToList();

        Assert.That(exons, Is.EqualTo(new List<(int, int)>
        {
            (25205246, 25209911), (25225614, 25225773), (25227234, 25227412), (25245274, 25245395), (25250751, 25250929),
        }), "exon features of ENST00000311936 in the Ensembl 116 GTF (corpus row KRAS)");
    }

    // M2 / S1 - CDS parts keep their genomic interval and GTF phase verbatim (S5 pt 3: phase = bases to skip at the 5' end).
    [Test]
    public void LoadTranscripts_KrasGtf_CdsPartsKeepPhase()
    {
        var parts = Model("KRAS").CdsParts.OrderBy(p => p.Start).Select(p => (p.Start, p.End, p.Phase)).ToList();

        Assert.That(parts, Is.EqualTo(new List<(int, int, int)>
        {
            (25209798, 25209911, 0), (25225614, 25225773, 1), (25227234, 25227412, 0), (25245274, 25245384, 0),
        }), "CDS features of ENST00000311936 (column 8 phase) in the Ensembl 116 GTF; exon 4 carries phase 1");
    }

    // M2 - start_codon and stop_codon features are kept; the stop codon is a feature outside the CDS in a GTF (S6 pt 2).
    [Test]
    public void LoadTranscripts_KrasGtf_ReadsStartAndStopCodon()
    {
        var model = Model("KRAS");

        Assert.That(model.StartCodon, Is.EqualTo((25245382, 25245384)), "start_codon feature (inside the first CDS exon, S6 pt 2)");
        Assert.That(model.StopCodon, Is.EqualTo((25209795, 25209797)), "stop_codon feature, 3 bases directly 3' of the last CDS part");
        Assert.That(model.CdsStartNotFound, Is.False, "no cds_start_NF tag on KRAS-202");
        Assert.That(model.CdsEndNotFound, Is.False, "no cds_end_NF tag on KRAS-202");
    }

    // M2 / S6 pt 2 - GTF CDS excludes the stop codon: CDS parts add up to the CDS+stop length minus 3 (Evidence S6 pt 2).
    [TestCaseSource(nameof(AllGenes))]
    public void LoadTranscripts_Gtf_CdsPartsExcludeStopCodon(string gene)
    {
        var model = Model(gene);

        Assert.That(CdsPartsLength(model), Is.EqualTo(Transcripts[gene].CdsWithStopLength - 3),
            $"GTF CDS features of {gene} exclude the stop codon (Ensembl/GENCODE convention, S6 pt 2)");
        Assert.That(model.StopCodon, Is.Not.Null, $"{gene}: the separate stop_codon feature is kept");
    }

    // M2 / S5 pt 4 - GFF3 CDS includes the stop codon: CDS parts add up to the CDS+stop length.
    [TestCaseSource(nameof(AllGenes))]
    public void LoadTranscripts_Gff3_CdsPartsIncludeStopCodon(string gene)
    {
        var model = LoadGff3(gene);

        Assert.That(CdsPartsLength(model), Is.EqualTo(Transcripts[gene].CdsWithStopLength),
            $"GFF3 v1.26 canonical gene note 5: the stop codon is part of the CDS ({gene})");
    }

    // M2 - GFF3 CDS parts keep Parent-linked intervals and phase; stop codon inside the last part (SYN1, plus strand).
    [Test]
    public void LoadTranscripts_Gff3Syn1_CdsPartsAndPhase()
    {
        var parts = LoadGff3("SYN1").CdsParts.OrderBy(p => p.Start).Select(p => (p.Start, p.End, p.Phase)).ToList();

        Assert.That(parts, Is.EqualTo(new List<(int, int, int)> { (36, 82, 0), (113, 125, 1) }),
            "SYN1 corpus GTF CDS 36-82 phase 0 and 113-122 phase 1 + stop codon 123-125 inside the CDS (GFF3 note 5)");
    }

    // M2 - the same transcript from GTF (stop_codon feature) and from GFF3 (stop inside CDS): identical wild-type assembly.
    [TestCaseSource(nameof(AllGenes))]
    public void LoadTranscripts_GtfAndGff3_GiveIdenticalWildType(string gene)
    {
        var gtf = Model(gene);
        var gff3 = LoadGff3(gene);

        var wtGtf = MutantProteinBuilder.BuildWildType(gtf, Fetch);
        var wtGff3 = MutantProteinBuilder.BuildWildType(gff3, Fetch);

        Assert.That(wtGff3.Protein, Is.EqualTo(wtGtf.Protein), $"{gene}: GFF3 and GTF give the same protein (S5 pt 4, S6 pt 2)");
        Assert.That(wtGff3.Cds, Is.EqualTo(wtGtf.Cds), $"{gene}: same CDS without stop");
        Assert.That(wtGff3.CdsWithStop, Is.EqualTo(wtGtf.CdsWithStop), $"{gene}: same CDS with stop");
        Assert.That(wtGff3.ThreePrimeUtr, Is.EqualTo(wtGtf.ThreePrimeUtr), $"{gene}: same 3'UTR (the bases after the stop codon in transcript sense)");
        Assert.That(wtGtf.Protein, Is.EqualTo(Transcripts[gene].Protein), $"{gene}: protein equals the Ensembl peptide of the model row (INV-1)");
        Assert.That(wtGtf.Protein, Does.Not.Contain("*"), $"{gene}: the produced protein has no stop symbol");
        string lastCodon = wtGtf.CdsWithStop[^3..];
        Assert.That(lastCodon, gene == "SYN3" ? Is.AnyOf("AGA", "AGG") : Is.AnyOf("TAA", "TAG", "TGA"),
            $"{gene}: CdsWithStop ends with a stop codon of its table (table 1; table 2 on MT: AGA/AGG, S8)");
    }

    // S6 - end to end: the effect of a variant is the same on a GFF3-loaded model (stop-loss needs the 3'UTR after the stop).
    [TestCase("D2-01")]
    [TestCase("D2-09")]
    [TestCase("D2-13")]
    [TestCase("D2-14")]
    [TestCase("D2-15")]
    [TestCase("D2-16")]
    [TestCase("S-SYN1-stoploss")]
    [TestCase("S-SYN2-stoploss")]
    public void LoadTranscripts_Gff3Model_ReproducesCorpusRow(string id)
    {
        var row = Row(id);
        var model = LoadGff3(row.Gene);
        var wt = MutantProteinBuilder.BuildWildType(model, Fetch);

        var result = MutantProteinBuilder.ApplyVariant(ToVariant(row), model, wt);

        Assert.That(Mismatches(row, result), Is.Empty, $"{id} on a GFF3 model equals the varcode/spec corpus row (S6 pt 2, S5 pt 4)");
    }

    // M2 - transcripts without a CDS are skipped (non-coding transcript: exons only).
    [Test]
    public void LoadTranscripts_TranscriptWithoutCds_IsSkipped()
    {
        string nonCoding = string.Join('\n',
            GtfLine("12", "gene", 100, 900, '+', "ENST_LNC"),
            GtfLine("12", "transcript", 100, 900, '+', "ENST_LNC"),
            GtfLine("12", "exon", 100, 300, '+', "ENST_LNC"),
            GtfLine("12", "exon", 500, 900, '+', "ENST_LNC")) + "\n";

        var models = MutantProteinBuilder.LoadTranscripts(GffParser.Parse(nonCoding + Gtf("KRAS"), GffParser.GffFormat.GTF));

        Assert.That(models.Select(m => m.Transcript.TranscriptId), Is.EqualTo(new[] { "ENST00000311936" }),
            "TestSpec section 2: transcripts without CDS are skipped");
    }

    // M2 - several transcripts in one record set give one model each.
    [Test]
    public void LoadTranscripts_TwoGenes_GiveTwoModels()
    {
        var models = MutantProteinBuilder.LoadTranscripts(GffParser.Parse(Gtf("KRAS") + Gtf("BRAF"), GffParser.GffFormat.GTF));

        Assert.That(models.Select(m => m.Transcript.TranscriptId).OrderBy(x => x, StringComparer.Ordinal),
            Is.EqualTo(new[] { "ENST00000311936", "ENST00000646891" }), "one model per transcript carrying a CDS");
    }

    // S1 / S2 - cds_start_NF and cds_end_NF tags set the not-found flags (S6 pt 3 tags table).
    [Test]
    public void LoadTranscripts_CdsStartNfAndEndNfTags_SetFlags()
    {
        string startNf = SyntheticGtf("T1", "TX_STARTNF", '+', (1, 35), new[] { (1, 35) }, new[] { (10, 26, 2) }, null, (27, 29), null, "cds_start_NF");
        string endNf = SyntheticGtf("T1", "TX_ENDNF", '+', (1, 35), new[] { (1, 35) }, new[] { (10, 25, 0) }, (10, 12), null, null, "cds_end_NF");

        var s = LoadSingle(startNf);
        var e = LoadSingle(endNf);

        Assert.That(s.CdsStartNotFound, Is.True, "tag cds_start_NF: the coding region start could not be confirmed (GENCODE tags)");
        Assert.That(s.CdsEndNotFound, Is.False, "no cds_end_NF tag on this transcript");
        Assert.That(e.CdsEndNotFound, Is.True, "tag cds_end_NF: the coding region end could not be confirmed (GENCODE tags)");
        Assert.That(e.CdsStartNotFound, Is.False, "no cds_start_NF tag on this transcript");
        Assert.That(s.CdsParts.Single().Phase, Is.EqualTo(2), "first CDS part keeps phase 2 (S5 pt 3)");
    }

    // M17 - null argument contract.
    [Test]
    public void LoadTranscripts_Null_ThrowsArgumentNullException()
    {
        Assert.Throws<ArgumentNullException>(() => MutantProteinBuilder.LoadTranscripts(null!),
            "M17: null arguments throw ArgumentNullException");
    }

    // M17 - empty input gives no model (no exception).
    [Test]
    public void LoadTranscripts_NoRecords_ReturnsEmpty()
    {
        var models = MutantProteinBuilder.LoadTranscripts(Array.Empty<GffParser.GffRecord>());

        Assert.That(models, Is.Empty, "no record, no transcript");
    }

    #endregion

    #region SelectTranscript(IEnumerable<TranscriptModel>, string)

    private static IReadOnlyList<TranscriptModel> FourTranscripts()
    {
        static string Tx(string tid, string tsl, params string[] tags) =>
            SyntheticGtf("C1", tid, '+', (1, 30), new[] { (1, 30) }, new[] { (4, 21, 0) }, (4, 6), (22, 24), tsl, tags);

        string gtf = Tx("T_MANE", "3", "MANE_Select") + Tx("T_CANON", "2", "Ensembl_canonical") + Tx("T_TSL1", "1") + Tx("T_NA", "NA");
        return MutantProteinBuilder.LoadTranscripts(GffParser.Parse(gtf, GffParser.GffFormat.GTF));
    }

    private static string? Pick(IEnumerable<TranscriptModel> candidates, string? policy = null) =>
        (policy is null ? MutantProteinBuilder.SelectTranscript(candidates) : MutantProteinBuilder.SelectTranscript(candidates, policy))?.Transcript.TranscriptId;

    // S5 - policy mane_select picks the transcript carrying tag MANE_Select (S6 pt 3, S7).
    [Test]
    public void SelectTranscript_ManeSelect_PicksManeTag()
    {
        Assert.That(Pick(FourTranscripts(), "mane_select"), Is.EqualTo("T_MANE"), "MANE Select tag (S7, GENCODE tags)");
    }

    // S5 - the default policy of the signature is mane_select.
    [Test]
    public void SelectTranscript_DefaultPolicy_IsManeSelect()
    {
        Assert.That(Pick(FourTranscripts()), Is.EqualTo("T_MANE"), "TestSpec section 2: policy = \"mane_select\" by default");
    }

    // S5 - policy canonical picks the Ensembl_canonical transcript (S2 pt 10, S6 pt 3).
    [Test]
    public void SelectTranscript_Canonical_PicksEnsemblCanonicalTag()
    {
        Assert.That(Pick(FourTranscripts(), "canonical"), Is.EqualTo("T_CANON"), "pVACtools 'canonical' = Ensembl canonical transcript (S2 pt 10)");
    }

    // S5 - policy tsl picks the best transcript support level (TSL 1 is the best, NA the worst; GENCODE tags).
    [Test]
    public void SelectTranscript_Tsl_PicksBestSupportLevel()
    {
        Assert.That(Pick(FourTranscripts(), "tsl"), Is.EqualTo("T_TSL1"), "transcript_support_level 1 is the highest support (GENCODE data format page)");
    }

    // S5 - default order canonical, mane_select, tsl: the first criterion with a hit wins (S2 pt 10).
    [Test]
    public void SelectTranscript_PriorityList_UsesFirstCriterionWithAHit()
    {
        var all = FourTranscripts();

        Assert.That(Pick(all, "canonical,mane_select,tsl"), Is.EqualTo("T_CANON"), "pVACtools default order: canonical first");
        Assert.That(Pick(all.Where(m => m.Transcript.TranscriptId != "T_CANON"), "canonical,mane_select,tsl"), Is.EqualTo("T_MANE"),
            "no canonical transcript -> mane_select");
        Assert.That(Pick(all.Where(m => m.Transcript.TranscriptId is "T_TSL1" or "T_NA"), "canonical,mane_select,tsl"), Is.EqualTo("T_TSL1"),
            "neither canonical nor MANE -> tsl");
    }

    // S5 - no candidate satisfies the policy: null.
    [Test]
    public void SelectTranscript_NoCandidateMatches_ReturnsNull()
    {
        var onlyNa = FourTranscripts().Where(m => m.Transcript.TranscriptId == "T_NA").ToList();

        Assert.That(Pick(onlyNa, "mane_select"), Is.Null, "TestSpec section 2: null if none");
        Assert.That(Pick(Array.Empty<TranscriptModel>(), "mane_select"), Is.Null, "empty candidate list gives null");
    }

    // M17 - null candidates.
    [Test]
    public void SelectTranscript_NullCandidates_ThrowsArgumentNullException()
    {
        Assert.Throws<ArgumentNullException>(() => MutantProteinBuilder.SelectTranscript(null!), "M17: null arguments throw ArgumentNullException");
    }

    #endregion
}
