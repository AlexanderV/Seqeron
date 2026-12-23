// NEO-PROTEIN-001 — Mutant protein builder: ApplyVariant (SNV/MNV on the transcript; effect status, mutant protein, HGVS p. name)
//                    (research-grade, alpha, not for clinical or diagnostic use)
// Evidence: docs/Evidence/NEO-PROTEIN-001-Evidence.md
// TestSpec: tests/TestSpecs/NEO-PROTEIN-001.md
// Source: HGVS Nomenclature, protein recommendations (substitution, extension, delins, summary). https://hgvs-nomenclature.org/stable/recommendations/protein/substitution/
//         Ensembl VEP logic: TranscriptVariationAllele.pm (L1912 synonymous "=", L1915-1926 stop-loss extTer, L2161-2164 start-lost "?") and
//         VariationEffect.pm. https://github.com/Ensembl/ensembl-variation
//         pVACtools fasta_generator.py / input_file_converter.py (reference-allele sanity exit, consequence filter). https://github.com/griffithlab/pVACtools
//         varcode 15.14.1 + pyensembl 2.47.0 (oracle). https://pypi.org/project/varcode/
//         GFF3 v1.26 / Ensembl GTF (phase, minus strand, stop codon). NCBI genetic codes 1 and 2.
//         Hb Constant Spring cross-check (HBA2 p.Ter143GlnextTer31, 31 residues added): https://globin.bx.psu.edu/html/huisman/thals/VI-a.html
// Oracle: tools/review/oracles/B30/neo_protein_oracle.py; corpora TestData/NeoProteinOracle/neo_protein_{model,genome,variants}.jsonl.gz
//         (rows D2-01..D2-26 = Evidence Dataset D2, X-27..X-35, X-TP53-split-*, X-BRAF-split-*, S-SYN*; 162 syn_mito rows).
//         Where varcode and the spec differ (A7-A9) the SPEC form is the expected value (recorded per row in varcode_vs_spec).

using System.Text.RegularExpressions;
using static Seqeron.Genomics.Tests.Helpers.NeoProteinOracleData;

namespace Seqeron.Genomics.Tests.Unit.Oncology;

[TestFixture]
public class MutantProteinBuilder_ApplyVariant_Tests
{
    private static string Pad(int n) => new('C', n);

    private static IEnumerable<string> CuratedIds() => Curated.Select(r => r.Id);

    private static IEnumerable<string> D2Ids() => Curated.Where(r => r.Id.StartsWith("D2-", StringComparison.Ordinal)).Select(r => r.Id);

    private static IEnumerable<string> ProteinChangingSnvIds() =>
        Curated.Where(r => r.IsSnv && r.Contig != "MT" && r.ExpectedStatus is MutantProteinStatus.Ok or MutantProteinStatus.Synonymous or MutantProteinStatus.Nonsense).Select(r => r.Id);

    private static IEnumerable<string> SynMitoIds() => SynMito.Select(r => r.Id);

    private static IEnumerable<string> VarcodeVsSpecIds() => Variants.Where(r => r.VarcodeVsSpec.Count > 0).Select(r => r.Id);

    private static int DifferingResidues(string a, string b) => a.Zip(b, (x, y) => x != y).Count(d => d);

    // Every base changed (A->C, C->G, G->T, T->A): a deterministic allele that differs from the input at every position.
    private static string Different(string bases) => new(bases.Select(b => b switch { 'A' => 'C', 'C' => 'G', 'G' => 'T', _ => 'A' }).ToArray());

    private static string RefAt(string contig, int pos)
    {
        try
        {
            return Fetch(contig, pos, pos);
        }
        catch (ArgumentOutOfRangeException)
        {
            return "A";
        }
    }

    private static void AssertMatchesCorpus(string id, string because)
    {
        var row = Row(id);
        Assert.That(Mismatches(row, Apply(row)), Is.Empty, $"{id}: {because}");
    }

    #region ApplyVariant(Variant, TranscriptModel, WildTypeTranscript, GeneticCode?)

    // M3 - BRAF V600E (c.1799T>A, VCF 7:140753336 A>T, minus strand): Ok, p.Val600Glu, one residue changed.
    [Test]
    public void ApplyVariant_BrafV600E_MissensePVal600Glu()
    {
        var row = Row("D2-01");
        var r = Apply(row);
        var wt = WildType("BRAF").Protein;

        Assert.That(r.Status, Is.EqualTo(MutantProteinStatus.Ok), "Evidence D2 #1: varcode Substitution p.V600E");
        Assert.That(r.HgvsProtein, Is.EqualTo("p.Val600Glu"), "S1 pt 1: three-letter substitution");
        Assert.That(r.HgvsProteinOneLetter, Is.EqualTo("p.V600E"), "one-letter form");
        Assert.That(r.ProteinPosition, Is.EqualTo(600), "codon 600 (c.1798-1800 GTG>GAG)");
        Assert.That(r.MutantProtein!.Length, Is.EqualTo(766), "Evidence D2 #1: mutant length 766");
        Assert.That(r.MutantProtein[599], Is.EqualTo('E'), "residue 600 is Glu");
        Assert.That(wt[599], Is.EqualTo('V'), "wild-type residue 600 is Val");
        Assert.That(DifferingResidues(wt, r.MutantProtein), Is.EqualTo(1), "INV-5: a SNV changes exactly one residue");
        Assert.That(r.MutantProtein.Substring(594), Does.StartWith("FGLATEKSRWSGSHQFEQLSGSILWMAPEVIRMQDKNPYSFQSDV"),
            "Evidence D2 #1: varcode slice from residue 595");
        Assert.That(r.WildTypeProtein, Is.EqualTo(wt), "wild-type protein is reported");
        Assert.That(Mismatches(row, r), Is.Empty, "D2-01 equals the corpus row");
    }

    // M4 - KRAS G12D / G12C, split-codon and exon-boundary rows (D2-02, D2-03, D2-22..D2-26): names of Evidence D2.
    [TestCase("D2-02", "p.Gly12Asp", "p.G12D", MutantProteinStatus.Ok)]
    [TestCase("D2-03", "p.Gly12Cys", "p.G12C", MutantProteinStatus.Ok)]
    [TestCase("D2-22", "p.Arg97Lys", "p.R97K", MutantProteinStatus.Ok)]
    [TestCase("D2-23", "p.Arg97Ser", "p.R97S", MutantProteinStatus.Ok)]
    [TestCase("D2-24", "p.Arg97=", "p.R97=", MutantProteinStatus.Synonymous)]
    [TestCase("D2-25", "p.Glu37Asp", "p.E37D", MutantProteinStatus.Ok)]
    [TestCase("D2-26", "p.Asp38Asn", "p.D38N", MutantProteinStatus.Ok)]
    public void ApplyVariant_KrasHotspotAndJunctionRows_MatchEvidence(string id, string name, string oneLetter, MutantProteinStatus status)
    {
        var row = Row(id);
        var r = Apply(row);

        Assert.That(r.Status, Is.EqualTo(status), $"{id}: Evidence D2 / S5 pt 3 (codon split across an exon-exon junction, first/last base of a CDS exon)");
        Assert.That(r.HgvsProtein, Is.EqualTo(name), $"{id}: HGVS p. name of Evidence D2");
        Assert.That(r.HgvsProteinOneLetter, Is.EqualTo(oneLetter), $"{id}: one-letter name");
        Assert.That(r.MutantProtein!.Length, Is.EqualTo(188), $"{id}: KRAS mutant length 188 (Evidence D2)");
        Assert.That(Mismatches(row, r), Is.Empty, $"{id} equals the corpus row");
    }

    // M4 - KRAS G12D / G12C mutant protein slices of Evidence D2 #2 and #3 (residues 7-51).
    [TestCase("D2-02", "VVVGADGVGKSALTIQLIQNHFVDEYDPTIEDSYRKQVVIDGETC")]
    [TestCase("D2-03", "VVVGACGVGKSALTIQLIQNHFVDEYDPTIEDSYRKQVVIDGETC")]
    public void ApplyVariant_KrasG12_MutantSliceMatchesEvidence(string id, string slice7To51)
    {
        var r = Apply(Row(id));

        Assert.That(r.MutantProtein!.Substring(6, 45), Is.EqualTo(slice7To51), $"{id}: Evidence D2 slice 7-51 of the mutant protein");
    }

    // M5 - TP53 hotspots R175H, R248Q, R273H: Ok, length 393, one residue changed.
    [TestCase("D2-04", "p.Arg175His", 175)]
    [TestCase("D2-05", "p.Arg248Gln", 248)]
    [TestCase("D2-06", "p.Arg273His", 273)]
    public void ApplyVariant_Tp53Hotspots_Missense(string id, string name, int position)
    {
        var r = Apply(Row(id));
        var wt = WildType("TP53").Protein;

        Assert.That(r.Status, Is.EqualTo(MutantProteinStatus.Ok), $"{id}: Evidence D2 #4-6");
        Assert.That(r.HgvsProtein, Is.EqualTo(name), $"{id}: HGVS name of Evidence D2");
        Assert.That(r.ProteinPosition, Is.EqualTo(position), $"{id}: codon position");
        Assert.That(r.MutantProtein!.Length, Is.EqualTo(393), $"{id}: TP53 length 393");
        Assert.That(DifferingResidues(wt, r.MutantProtein), Is.EqualTo(1), $"{id}: INV-5 exactly one residue differs");
        Assert.That(wt[position - 1], Is.EqualTo('R'), $"{id}: wild-type residue is Arg");
    }

    // M6 - nonsense R213* (c.637C>T, CGA>TGA) is a substitution to Ter, never fs; mutant = WT[..212].
    [Test]
    public void ApplyVariant_Tp53R213Nonsense_TerSubstitution()
    {
        var r = Apply(Row("D2-07"));
        var wt = WildType("TP53").Protein;

        Assert.That(r.Status, Is.EqualTo(MutantProteinStatus.Nonsense), "Evidence D2 #7: varcode PrematureStop p.R213*");
        Assert.That(r.HgvsProtein, Is.EqualTo("p.Arg213Ter"), "S1 pt 1: nonsense is a substitution p.Arg213Ter");
        Assert.That(r.HgvsProteinOneLetter, Is.EqualTo("p.R213*"), "one-letter form uses *");
        Assert.That(r.MutantProtein, Is.EqualTo(wt.Substring(0, 212)), "INV-4: mutant = WT[..p-1] (length 212)");
        Assert.That(r.MutantProtein, Does.Not.Contain("*"), "INV-11: no stop symbol in the produced protein");
        Assert.That(MutantProteinBuilder.GenerateMutantPeptides(r), Is.Empty, "S2 pt 2/6: a stop gain produces no mutant window");
    }

    // M6 - MNV nonsense (c.34_36GGT>TGA): p.Gly12Ter, length 11.
    [Test]
    public void ApplyVariant_KrasMnvNonsense_Gly12Ter()
    {
        var r = Apply(Row("D2-20"));

        Assert.That(r.Status, Is.EqualTo(MutantProteinStatus.Nonsense), "Evidence D2 #20: varcode PrematureStop p.G12*");
        Assert.That(r.HgvsProtein, Is.EqualTo("p.Gly12Ter"), "S1 pt 1");
        Assert.That(r.MutantProtein!.Length, Is.EqualTo(11), "INV-4: WT[..11]");
        Assert.That(r.MutantProtein, Is.EqualTo(WildType("KRAS").Protein.Substring(0, 11)), "mutant is the wild-type prefix");
        Assert.That(MutantProteinBuilder.GenerateMutantPeptides(r), Is.Empty, "no windows for a nonsense variant");
    }

    // M7 - synonymous KRAS c.36T>C (GGT>GGC): p.Gly12=, mutant == WT, no windows.
    [Test]
    public void ApplyVariant_KrasSynonymous_Gly12Equals()
    {
        var r = Apply(Row("D2-08"));

        Assert.That(r.Status, Is.EqualTo(MutantProteinStatus.Synonymous), "Evidence D2 #8: varcode Silent p.G12=");
        Assert.That(r.HgvsProtein, Is.EqualTo("p.Gly12="), "S1 pt 3 / S3 pt 6: codon-level silent change (A3: no p.(=))");
        Assert.That(r.MutantProtein, Is.EqualTo(WildType("KRAS").Protein), "INV-3: synonymous keeps the protein");
        Assert.That(MutantProteinBuilder.GenerateMutantPeptides(r), Is.Empty, "no mutant windows for a synonymous change");
    }

    // M8 - retained stop codon: p.Ter<n>= (VEP rule, A7), mutant == WT. D2-09 BRAF TGA>TAA, X-30 HBA2 TAA>TAG, X-31 TP53 MNV TGA>TAG.
    [TestCase("D2-09", "p.Ter767=", "p.*767=", 767)]
    [TestCase("X-30", "p.Ter143=", "p.*143=", 143)]
    [TestCase("X-31", "p.Ter394=", "p.*394=", 394)]
    public void ApplyVariant_StopRetained_TerEquals(string id, string name, string oneLetter, int position)
    {
        var row = Row(id);
        var r = Apply(row);

        Assert.That(r.Status, Is.EqualTo(MutantProteinStatus.StopRetained), $"{id}: Evidence D2 #9 / S3 pt 4 (stop_retained_variant)");
        Assert.That(r.HgvsProtein, Is.EqualTo(name), $"{id}: VEP names a retained stop ref.start.'=' (L1912); varcode's 'p.{position}=' is NOT used (A7)");
        Assert.That(r.HgvsProteinOneLetter, Is.EqualTo(oneLetter), $"{id}: one-letter form");
        Assert.That(r.ProteinPosition, Is.EqualTo(position), $"{id}: position of the stop = protein length + 1");
        Assert.That(r.MutantProtein, Is.EqualTo(WildType(row.Gene).Protein), $"{id}: INV-3 mutant == WT");
        Assert.That(MutantProteinBuilder.GenerateMutantPeptides(r), Is.Empty, $"{id}: pVACseq drops stop_retained, no windows");
    }

    // M9 - start loss: p.Met1?, no mutant protein inferred (D2-10..12 plus X-27 HBA2 plus strand, X-28, X-29 MNV over the whole start codon).
    [TestCase("D2-10")]
    [TestCase("D2-11")]
    [TestCase("D2-12")]
    [TestCase("X-27")]
    [TestCase("X-28")]
    [TestCase("X-29")]
    public void ApplyVariant_StartCodonVariant_StartLostMet1Unknown(string id)
    {
        var row = Row(id);
        var r = Apply(row);

        Assert.That(r.Status, Is.EqualTo(MutantProteinStatus.StartLost), $"{id}: S3 pt 2 (start_lost), Evidence D2 #10-12");
        Assert.That(r.HgvsProtein, Is.EqualTo("p.Met1?"), $"{id}: S1 pt 4 / VEP L2161-2164: the consequence of an initiation-codon change is unknown (never p.0?)");
        Assert.That(r.HgvsProteinOneLetter, Is.EqualTo("p.M1?"), $"{id}: one-letter form");
        Assert.That(r.ProteinPosition, Is.EqualTo(1), $"{id}: position 1");
        Assert.That(r.MutantProtein, Is.Null, $"{id}: INV-3 / varcode start_loss.py: no new initiation site is inferred (A2)");
        Assert.That(MutantProteinBuilder.GenerateMutantPeptides(r), Is.Empty, $"{id}: pVACseq drops start_lost, no windows");
        Assert.That(Mismatches(row, r), Is.Empty, $"{id} equals the corpus row");
    }

    // M10 - stop-loss read-through into the 3'UTR (Evidence D2 #13-16, X-32, X-33): name, extension k = residues added, tail.
    [TestCase("D2-13", "p.Ter143GlnextTer31", 31, "QAGASVAVPPARWASQRALLPSLHRPFLVFE", 173, 142)]
    [TestCase("D2-14", "p.Ter189GlnextTer8", 8, "QIQFVLFS", 196, 188)]
    [TestCase("D2-15", "p.Ter767ArgextTer3", 3, "RNK", 769, 766)]
    [TestCase("D2-16", "p.Ter394ArgextTer9", 9, "RHSPLLVPH", 402, 393)]
    [TestCase("X-32", "p.Ter143ArgextTer31", 31, "RAGASVAVPPARWASQRALLPSLHRPFLVFE", 173, 142)]
    [TestCase("X-33", "p.Ter143LeuextTer31", 31, "LAGASVAVPPARWASQRALLPSLHRPFLVFE", 173, 142)]
    public void ApplyVariant_StopLoss_ReadsThroughIntoThreePrimeUtr(string id, string name, int extension, string tail, int mutantLength, int wtLength)
    {
        var row = Row(id);
        var r = Apply(row);

        Assert.That(r.Status, Is.EqualTo(MutantProteinStatus.StopLost), $"{id}: Evidence D2 (varcode StopLoss)");
        Assert.That(r.HgvsProtein, Is.EqualTo(name), $"{id}: S1 pt 6 + VEP _stop_loss_extra_AA: k = first_stop_index - 1 - ref_len (A1)");
        Assert.That(r.ExtensionLength, Is.EqualTo(extension), $"{id}: k = residues added (Hb Constant Spring: 31, S10)");
        Assert.That(r.MutantProtein!.Length, Is.EqualTo(mutantLength), $"{id}: INV-6 length = WT length + k");
        Assert.That(r.MutantProtein.Length, Is.EqualTo(wtLength + extension), $"{id}: INV-6 len(mutant) = len(WT) + ExtensionLength");
        Assert.That(r.MutantProtein.Substring(wtLength), Is.EqualTo(tail), $"{id}: tail from the stop position (Evidence D2)");
        Assert.That(r.MutantProtein.Substring(0, wtLength), Is.EqualTo(WildType(row.Gene).Protein), $"{id}: the wild-type protein is a prefix");
        Assert.That(r.MutantProtein, Does.Not.Contain("*"), $"{id}: INV-11");
        Assert.That(MutantProteinBuilder.GenerateMutantPeptides(r), Is.Empty, $"{id}: pVACseq drops stop_lost, no windows");
    }

    // M11 - 3'UTR without an in-frame stop: extTer?, ExtensionLength null, mutant = WT + the UTR read-through truncated to a multiple of 3 (A8).
    [TestCase("S-SYN1-stoploss", "p.Ter20GlnextTer?", "QTAPKFK", 26, 19)]
    [TestCase("S-SYN3-stoploss", "p.Ter18ArgextTer?", "RPTPV", 22, 17)]
    public void ApplyVariant_StopLossWithoutInFrameUtrStop_ExtTerUnknown(string id, string name, string tail, int mutantLength, int wtLength)
    {
        var row = Row(id);
        var r = Apply(row);

        Assert.That(r.Status, Is.EqualTo(MutantProteinStatus.StopLost), $"{id}: stop codon disrupted");
        Assert.That(r.HgvsProtein, Is.EqualTo(name), $"{id}: VEP _stop_loss_extra_AA returns undef without a stop -> extTer? (S1 pt 6, S3 pt 9)");
        Assert.That(r.ExtensionLength, Is.Null, $"{id}: no count when no in-frame stop exists");
        Assert.That(r.MutantProtein!.Length, Is.EqualTo(mutantLength), $"{id}: varcode consumes the 3'UTR truncated to a multiple of 3 (S4 pt 1, A8)");
        Assert.That(r.MutantProtein.Substring(wtLength), Is.EqualTo(tail), $"{id}: corpus tail (oracle SYN1/SYN3)");
        Assert.That(r.MutantProtein.Substring(0, wtLength), Is.EqualTo(WildType(row.Gene).Protein), $"{id}: WT prefix");
    }

    // M12 - MNV: two consecutive changed residues are one delins (S1 pt 9); a synonymous neighbour does not enter the name.
    [TestCase("D2-17", "p.Gly12_Gly13delinsAspSer", "p.G12_G13delinsDS")]
    [TestCase("D2-18", "p.Gly12Asp", "p.G12D")]
    [TestCase("D2-19", "p.Gly13Ser", "p.G13S")]
    [TestCase("D2-21", "p.Val600Lys", "p.V600K")]
    public void ApplyVariant_Mnv_NamedPerHgvsRules(string id, string name, string oneLetter)
    {
        var row = Row(id);
        var r = Apply(row);
        var wt = WildType(row.Gene).Protein;

        Assert.That(r.Status, Is.EqualTo(MutantProteinStatus.Ok), $"{id}: Evidence D2 #17-21");
        Assert.That(r.HgvsProtein, Is.EqualTo(name), $"{id}: HGVS delins / substitution rule (S1 pt 9); varcode's 'p.GG12DS' is not used (A9)");
        Assert.That(r.HgvsProteinOneLetter, Is.EqualTo(oneLetter), $"{id}: one-letter form");
        Assert.That(r.MutantProtein!.Length, Is.EqualTo(wt.Length), $"{id}: MNV keeps the protein length");
        Assert.That(Mismatches(row, r), Is.Empty, $"{id} equals the corpus row");
    }

    // M12 - the MNV GGT GGC > GAC AGC changes exactly the two consecutive residues 12 and 13 (INV-5 delins).
    [Test]
    public void ApplyVariant_KrasMnvDelins_ChangesTwoConsecutiveResidues()
    {
        var r = Apply(Row("D2-17"));
        var wt = WildType("KRAS").Protein;

        var changed = Enumerable.Range(0, wt.Length).Where(i => wt[i] != r.MutantProtein![i]).ToList();

        Assert.That(changed, Is.EqualTo(new[] { 11, 12 }), "INV-5: residues 12 and 13 (0-based 11 and 12) change");
        Assert.That(r.MutantProtein!.Substring(11, 2), Is.EqualTo("DS"), "GAC = Asp, AGC = Ser (Evidence D2 #17)");
    }

    // M13 - reference allele mismatch: the VCF REF replaced by bases that differ from the genome at every position (pVACseq exits on a reference mismatch).
    [TestCaseSource(nameof(D2Ids))]
    public void ApplyVariant_WrongReferenceAllele_ReferenceMismatch(string id)
    {
        var row = Row(id);
        string wrongRef = Different(row.Ref);

        var r = MutantProteinBuilder.ApplyVariant(ToVariant(row.Contig, row.Pos, wrongRef, Different(wrongRef)), Model(row.Gene), WildType(row.Gene));

        Assert.That(r.Status, Is.EqualTo(MutantProteinStatus.ReferenceMismatch), $"{id}: S2 corner case 2 - REF {wrongRef} differs from the fetched genome {row.Ref}");
        Assert.That(r.MutantProtein, Is.Null, $"{id}: no mutant protein for a mismatching reference");
        Assert.That(r.Message, Is.Not.Null.And.Not.Empty, $"{id}: the message names the problem");
    }

    // M13 - the REF taken from the wrong strand (reverse complement of the forward-strand allele) is a mismatch.
    [TestCaseSource(nameof(D2Ids))]
    public void ApplyVariant_ReferenceFromWrongStrand_ReferenceMismatch(string id)
    {
        var row = Row(id);
        string wrongStrandRef = ReverseComplement(row.Ref);
        Assert.That(wrongStrandRef, Is.Not.EqualTo(row.Ref), $"{id}: precondition - the allele is not its own reverse complement, so a strand error is detectable");

        var r = MutantProteinBuilder.ApplyVariant(ToVariant(row.Contig, row.Pos, wrongStrandRef, Different(wrongStrandRef)), Model(row.Gene), WildType(row.Gene));

        Assert.That(r.Status, Is.EqualTo(MutantProteinStatus.ReferenceMismatch), $"{id}: D2 notes / S5 - forward-strand alleles are compared with the genome; reverse-complement REF {wrongStrandRef} is wrong");
        Assert.That(r.MutantProtein, Is.Null, $"{id}: no mutant protein");
    }

    // M13 - the message names the expected and the found base (HBA2 plus strand: no strand ambiguity; genome T, supplied G).
    [Test]
    public void ApplyVariant_ReferenceMismatch_MessageNamesExpectedAndFoundBase()
    {
        var r = MutantProteinBuilder.ApplyVariant(ToVariant("16", 173598, "G", "C"), Model("HBA2"), WildType("HBA2"));

        Assert.That(r.Status, Is.EqualTo(MutantProteinStatus.ReferenceMismatch), "genome base at 16:173598 is T (Evidence D2 #13), supplied REF is G");
        Assert.That(r.Message, Does.Match(@"\bT\b").And.Match(@"\bG\b"), "the message names the expected genome base T and the found VCF base G (M13)");
    }

    // M14 (a) - minus-strand synthetic transcript SYN2 equals the corpus rows.
    [TestCase("S-SYN2-stoploss", "p.Ter22GlnextTer3", MutantProteinStatus.StopLost)]
    [TestCase("S-SYN2-missense", "p.Gly3Arg", MutantProteinStatus.Ok)]
    public void ApplyVariant_MinusStrandSyn2_EqualsCorpus(string id, string name, MutantProteinStatus status)
    {
        var row = Row(id);
        var r = Apply(row);

        Assert.That(r.Status, Is.EqualTo(status), $"{id}: S5 pt 3 minus strand");
        Assert.That(r.HgvsProtein, Is.EqualTo(name), $"{id}: corpus name (varcode + spec)");
        Assert.That(Mismatches(row, r), Is.Empty, $"{id} equals the corpus row");
    }

    // M14 (b) / INV-7 - mirror construction: the corpus transcript on the reverse-complemented contig with the opposite strand,
    // alleles reverse-complemented, yields the status, protein and HGVS names of the corpus rows (SYN3 is mirrored to contig chrM to keep table 2).
    [TestCase("SYN1", "SYN1R")]
    [TestCase("SYN2", "SYN2R")]
    [TestCase("SYN3", "chrM")]
    public void ApplyVariant_MirroredTranscript_GivesIdenticalResult(string gene, string mirrorContig)
    {
        var (gtf, fetch, length) = Mirror(gene, mirrorContig);
        var model = LoadSingle(gtf);
        var wt = MutantProteinBuilder.BuildWildType(model, fetch);
        var rows = Variants.Concat(Sweep).Where(r => r.Gene == gene).ToList();
        var failures = new List<string>();

        foreach (var row in rows)
        {
            string reference = ReverseComplement(row.Ref);
            string alternate = ReverseComplement(row.Alt);
            int mirroredPos = length + 1 - (row.Pos + row.Ref.Length - 1);
            var result = MutantProteinBuilder.ApplyVariant(ToVariant(mirrorContig, mirroredPos, reference, alternate), model, wt);
            failures.AddRange(Mismatches(row, result));
        }

        Assert.That(rows, Is.Not.Empty, "corpus rows of the mirrored gene");
        Assert.That(wt.Protein, Is.EqualTo(Transcripts[gene].Protein), $"{gene}: mirrored wild type equals the corpus protein (INV-7)");
        Assert.That(failures, Is.Empty, $"{gene}: strand symmetry on {rows.Count} corpus rows (INV-7, S5 strand)");
    }

    // M15 / INV-9 - consistency with VariantAnnotator.PredictFunctionalImpact (VEP semantics) for missense / synonymous / nonsense SNVs.
    [TestCaseSource(nameof(ProteinChangingSnvIds))]
    public void ApplyVariant_AgreesWithPredictFunctionalImpact(string id)
    {
        var row = Row(id);
        var model = Model(row.Gene);
        var (reference, start) = ReferenceWindow(row.Contig);
        var impact = VariantAnnotator.PredictFunctionalImpact(ToVariant(row), model.Transcript, reference, start);
        var r = Apply(row);
        var m = Regex.Match(row.HgvsP1, @"^p\.([A-Z*])(\d+)([A-Z*=])$");
        Assert.That(m.Success, Is.True, $"{id}: one-letter name of the corpus parses");
        string expectedAminoAcids = m.Groups[3].Value == "=" ? m.Groups[1].Value : $"{m.Groups[1].Value}/{m.Groups[3].Value}";
        var expectedConsequence = row.ExpectedStatus switch
        {
            MutantProteinStatus.Ok => VariantAnnotator.ConsequenceType.MissenseVariant,
            MutantProteinStatus.Nonsense => VariantAnnotator.ConsequenceType.StopGained,
            _ => VariantAnnotator.ConsequenceType.SynonymousVariant,
        };

        // VEP lists every term of a variant, most severe first (S3 VariationEffect.pm): a synonymous change within 3 bases of an exon edge is
        // "splice_region_variant,synonymous_variant", so the head term is the splice-region one and the coding class is among the terms.
        Assert.That(impact.Consequences, Does.Contain(expectedConsequence), $"{id}: VEP consequence class among the terms (S3)");
        Assert.That(impact.ProteinPosition, Is.EqualTo(row.ProteinPosition), $"{id}: protein position agrees with the oracle");
        Assert.That(r.ProteinPosition, Is.EqualTo(impact.ProteinPosition), $"{id}: builder and annotator agree on the protein position (INV-9)");
        Assert.That(impact.AminoAcids, Is.EqualTo(expectedAminoAcids), $"{id}: ref/alt amino acids agree with the oracle (INV-9)");
    }

    // M17 - a variant on another contig is NotCoding, no exception (A10: contig names are compared ordinally).
    [TestCase("7")]
    [TestCase("chr12")]
    public void ApplyVariant_OtherContig_NotCoding(string contig)
    {
        var r = MutantProteinBuilder.ApplyVariant(ToVariant(contig, 25245350, "C", "T"), Model("KRAS"), WildType("KRAS"));

        Assert.That(r.Status, Is.EqualTo(MutantProteinStatus.NotCoding), $"M17 / A10: contig '{contig}' is not the transcript contig '12'");
        Assert.That(r.MutantProtein, Is.Null, "no mutant protein for a non-coding variant (S3)");
    }

    // M17 / C1 - 5'UTR, 3'UTR and intron positions of the real genes are NotCoding (S3: non-coding consequences carry no peptide).
    [TestCase("KRAS", 25250800, "5'UTR (exon 1)")]
    [TestCase("KRAS", 25245390, "5'UTR (exon 2, upstream of the start codon)")]
    [TestCase("KRAS", 25209000, "3'UTR")]
    [TestCase("KRAS", 25240000, "intron")]
    [TestCase("KRAS", 1, "far outside the transcript")]
    [TestCase("BRAF", 140924800, "5'UTR")]
    [TestCase("BRAF", 140732000, "3'UTR")]
    [TestCase("BRAF", 140737000, "intron")]
    [TestCase("TP53", 7676610, "5'UTR")]
    [TestCase("TP53", 7668500, "3'UTR")]
    [TestCase("TP53", 7670000, "intron")]
    [TestCase("HBA2", 172890, "5'UTR")]
    [TestCase("HBA2", 173650, "3'UTR")]
    [TestCase("HBA2", 173050, "intron")]
    public void ApplyVariant_UtrIntronOrOutsideTranscript_NotCoding(string gene, int pos, string region)
    {
        string contig = Transcripts[gene].Contig;
        string reference = RefAt(contig, pos);
        string alternate = reference == "A" ? "C" : "A";

        var r = MutantProteinBuilder.ApplyVariant(ToVariant(contig, pos, reference, alternate), Model(gene), WildType(gene));

        Assert.That(r.Status, Is.EqualTo(MutantProteinStatus.NotCoding), $"{gene}:{pos} {region} - no coding consequence (S3, C1)");
        Assert.That(r.MutantProtein, Is.Null, $"{gene}:{pos} {region} - no mutant protein");
        Assert.That(MutantProteinBuilder.GenerateMutantPeptides(r), Is.Empty, $"{gene}:{pos} {region} - no windows");
    }

    // M17 - an indel (REF and ALT lengths differ) is Unsupported here (NEO-FRAMESHIFT-001 / NEO-INFRAME-001 handle indels).
    [Test]
    public void ApplyVariant_Deletion_Unsupported()
    {
        var variant = new VariantAnnotator.Variant("12", 25245349, "ACC", "A", VariantAnnotator.VariantType.Deletion);

        var r = MutantProteinBuilder.ApplyVariant(variant, Model("KRAS"), WildType("KRAS"));

        Assert.That(r.Status, Is.EqualTo(MutantProteinStatus.Unsupported), "M17: indels are out of scope of the SNV/MNV builder");
        Assert.That(r.MutantProtein, Is.Null, "no mutant protein for an indel");
    }

    // M17 - an insertion is Unsupported as well.
    [Test]
    public void ApplyVariant_Insertion_Unsupported()
    {
        var variant = new VariantAnnotator.Variant("12", 25245349, "A", "AT", VariantAnnotator.VariantType.Insertion);

        var r = MutantProteinBuilder.ApplyVariant(variant, Model("KRAS"), WildType("KRAS"));

        Assert.That(r.Status, Is.EqualTo(MutantProteinStatus.Unsupported), "M17: REF/ALT length differ");
    }

    // M17 - null arguments throw ArgumentNullException (both overloads).
    [Test]
    public void ApplyVariant_NullArguments_Throw()
    {
        var variant = ToVariant(Row("D2-01"));

        Assert.Throws<ArgumentNullException>(() => MutantProteinBuilder.ApplyVariant(variant, null!, WildType("BRAF")), "M17: null model (canonical overload)");
        Assert.Throws<ArgumentNullException>(() => MutantProteinBuilder.ApplyVariant(variant, null!, Fetch), "M17: null model (delegate overload)");
        Assert.Throws<ArgumentNullException>(() => MutantProteinBuilder.ApplyVariant(variant, Model("BRAF"), (Func<string, int, int, string>)null!), "M17: null fetch delegate");
    }

    // M18 - every curated corpus row, exact: status, position, both names, extension, mutant protein.
    [TestCaseSource(nameof(CuratedIds))]
    public void ApplyVariant_CuratedRow_EqualsOracle(string id)
    {
        AssertMatchesCorpus(id, "status, protein position, HGVS (three- and one-letter), extension length and mutant protein equal varcode 15.14.1 + spec naming");
    }

    // M18 - the corpus has the documented size (45 curated rows incl. the 26 Evidence D2 rows).
    [Test]
    public void ApplyVariant_Corpus_HasDocumentedCuratedRows()
    {
        Assert.That(Curated.Count(), Is.EqualTo(45), "TestSpec section 4: 45 curated rows");
        Assert.That(D2Ids().Count(), Is.EqualTo(26), "Evidence D2 rows D2-01..D2-26");
        Assert.That(Variants.Count, Is.EqualTo(207), "TestSpec section 4: 207 rows in neo_protein_variants");
    }

    // M21 - mitochondrial table 2: all 162 syn_mito rows (every SNV of the SYN3 CDS) equal the corpus.
    [Test]
    public void ApplyVariant_MitochondrialTable2_AllSyn3SnvsEqualOracle()
    {
        var rows = SynMito.ToList();
        var failures = rows.SelectMany(row => Mismatches(row, Apply(row))).ToList();

        Assert.That(rows, Has.Count.EqualTo(162), "TestSpec section 4: 162 syn_mito rows");
        Assert.That(failures, Is.Empty, "M21: status / name / protein of every SYN3 SNV equal the varcode table-2 oracle (S8, S4 pt 4)");
    }

    // M21 / INV-10 - hand-picked table-2 consequences with their codon arithmetic.
    [TestCase("S-SYN3-c10G>A", MutantProteinStatus.Ok, "p.Val4Met", "GTA>ATA: ATA is Met in table 2")]
    [TestCase("S-SYN3-c51C>A", MutantProteinStatus.Ok, "p.Ile17Met", "ATC>ATA: ATA is Met in table 2")]
    [TestCase("S-SYN3-c52A>T", MutantProteinStatus.StopLost, "p.Ter18TrpextTer?", "AGA>TGA: TGA is Trp in table 2, so the stop is lost")]
    [TestCase("S-SYN3-c54A>G", MutantProteinStatus.StopRetained, "p.Ter18=", "AGA>AGG: AGG is a stop in table 2")]
    [TestCase("S-SYN3-c3G>A", MutantProteinStatus.StartLost, "p.Met1?", "ATG>ATA: HGVS/VEP start_lost (A9), not varcode's AlternateStartCodon")]
    [TestCase("S-SYN3-c1A>G", MutantProteinStatus.StartLost, "p.Met1?", "ATG>GTG: HGVS/VEP start_lost (A9), not varcode's AlternateStartCodon")]
    public void ApplyVariant_MitochondrialCodonRules_Table2(string id, MutantProteinStatus status, string name, string codonArithmetic)
    {
        var r = Apply(Row(id));

        Assert.That(r.Status, Is.EqualTo(status), $"{id}: {codonArithmetic} (NCBI table 2)");
        Assert.That(r.HgvsProtein, Is.EqualTo(name), $"{id}: {codonArithmetic}");
        Assert.That(Mismatches(Row(id), r), Is.Empty, $"{id} equals the corpus row");
    }

    // M22 - rows where varcode and the spec differ: the SPEC form is returned, never varcode's own string.
    [TestCaseSource(nameof(VarcodeVsSpecIds))]
    public void ApplyVariant_VarcodeVsSpecRow_ReturnsSpecForm(string id)
    {
        var row = Row(id);
        var r = Apply(row);

        Assert.That(r.HgvsProtein, Is.EqualTo(row.HgvsP), $"{id}: SPEC form (A7-A9) - {string.Join(" | ", row.VarcodeVsSpec)}");
        Assert.That(r.HgvsProtein, Is.Not.EqualTo(row.VarcodeDescription), $"{id}: varcode's string '{row.VarcodeDescription}' is not returned");
        Assert.That(r.Status, Is.EqualTo(row.ExpectedStatus), $"{id}: status of the corpus row");
    }

    // M22 - the corpus flags 26 rows (13 curated, 13 mitochondrial); the three characteristic differences are pinned literally.
    [Test]
    public void ApplyVariant_VarcodeVsSpec_PinnedForms()
    {
        Assert.That(VarcodeVsSpecIds().Count(), Is.EqualTo(26), "rows with a non-empty varcode_vs_spec in neo_protein_variants");
        Assert.That(Apply(Row("D2-09")).HgvsProtein, Is.EqualTo("p.Ter767=").And.Not.EqualTo("p.767="), "A7: retained stop keeps the Ter residue (VEP L1912)");
        Assert.That(Apply(Row("D2-17")).HgvsProtein, Is.EqualTo("p.Gly12_Gly13delinsAspSer").And.Not.EqualTo("p.GG12DS"), "A9: delins (HGVS), not varcode's ComplexSubstitution string");
        Assert.That(Apply(Row("D2-13")).HgvsProtein, Does.EndWith("extTer31").And.Not.Contain("(stop-loss)"), "A1/A8: extension count printed, not the whole tail");
        Assert.That(Apply(Row("S-SYN3-c1A>G")).Status, Is.EqualTo(MutantProteinStatus.StartLost), "A9: table-2 ATG>GTG is start-lost (varcode: AlternateStartCodon)");
    }

    // S4 - a seleno-tagged transcript (in-frame TGA coding Sec): Unsupported with a message, never a silently wrong protein (A5).
    [Test]
    public void ApplyVariant_SelenocysteineTranscript_Unsupported()
    {
        string sequence = Pad(9) + "ATGTGAAAACCC" + "TAA" + Pad(8);
        string gtf = SyntheticGtf("T1", "TX_SEC", '+', (1, 32), new[] { (1, 32) }, new[] { (10, 21, 0) }, (10, 12), (22, 24), null, "seleno")
                     + GtfLine("T1", "Selenocysteine", 13, 15, '+', "TX_SEC", "0");
        var variant = ToVariant("T1", 16, "A", "G");

        var r = MutantProteinBuilder.ApplyVariant(variant, LoadSingle(gtf), FetchFrom("T1", sequence));

        Assert.That(r.Status, Is.EqualTo(MutantProteinStatus.Unsupported), "S4: seleno tag / Selenocysteine feature (A5, varcode selenocysteine.py, pVACseq 'U' skip)");
        Assert.That(r.MutantProtein, Is.Null, "S4: no protein is produced");
        Assert.That(r.Message, Is.Not.Null.And.Not.Empty, "S4: Unsupported carries a message");
    }

    // S4 - an internal stop codon in the wild-type CDS (no seleno tag): Unsupported (pVACseq skips WT proteins with an internal stop).
    [Test]
    public void ApplyVariant_InternalStopInWildType_Unsupported()
    {
        string sequence = Pad(9) + "ATGTGAAAACCC" + "TAA" + Pad(8);
        string gtf = SyntheticGtf("T1", "TX_INTSTOP", '+', (1, 32), new[] { (1, 32) }, new[] { (10, 21, 0) }, (10, 12), (22, 24));
        var variant = ToVariant("T1", 16, "A", "G");

        var r = MutantProteinBuilder.ApplyVariant(variant, LoadSingle(gtf), FetchFrom("T1", sequence));

        Assert.That(r.Status, Is.EqualTo(MutantProteinStatus.Unsupported), "S4 / S2 pt 3: WT with an internal stop is skipped by pVACseq");
        Assert.That(r.MutantProtein, Is.Null, "no protein from a transcript with an internal stop");
        Assert.That(r.Message, Is.Not.Null.And.Not.Empty, "message explains the limit");
    }

    // S2 - cds_end_NF: a variant in the trailing partial codon is neither missense nor stop-lost; a variant in a complete codon still works.
    [Test]
    public void ApplyVariant_VariantInTrailingPartialCodon_IsNotMissenseOrStopLost()
    {
        string sequence = Pad(9) + "ATGAAACCCTTTGGGC" + Pad(15);
        string gtf = SyntheticGtf("T1", "TX_ENDNF", '+', (1, 40), new[] { (1, 40) }, new[] { (10, 25, 0) }, (10, 12), null, null, "cds_end_NF");
        var model = LoadSingle(gtf);
        var fetch = FetchFrom("T1", sequence);

        var partial = MutantProteinBuilder.ApplyVariant(ToVariant("T1", 25, "C", "T"), model, fetch);
        var complete = MutantProteinBuilder.ApplyVariant(ToVariant("T1", 19, "T", "A"), model, fetch);

        Assert.That(partial.Status, Is.AnyOf(MutantProteinStatus.Unsupported, MutantProteinStatus.NotCoding),
            "S2 / S3 pt 8: partial_codon is excluded from missense and stop_lost (VEP incomplete_terminal_codon_variant)");
        Assert.That(complete.Status, Is.EqualTo(MutantProteinStatus.Ok), "TTT>ATT in complete codon 4 is missense");
        Assert.That(complete.HgvsProtein, Is.EqualTo("p.Phe4Ile"), "TTT = Phe, ATT = Ile (table 1)");
        Assert.That(complete.MutantProtein, Is.EqualTo("MKPIG"), "M K P I G");
    }

    // S9 - an explicit GeneticCode overrides the contig default: GTA>ATA on SYN3 (contig MT) is Val4Met under the default table 2, Val4Ile under table 1.
    [Test]
    public void ApplyVariant_ExplicitStandardCodeOnMitochondrialContig_ChangesResult()
    {
        var row = Row("S-SYN3-c10G>A");

        var byDefault = Apply(row);
        var table1 = Apply(row, GeneticCode.Standard);
        var table2 = Apply(row, GeneticCode.VertebrateMitochondrial);

        Assert.That(byDefault.HgvsProtein, Is.EqualTo("p.Val4Met"), "default for contig MT is table 2: ATA = Met (S8)");
        Assert.That(table2, Is.EqualTo(byDefault), "explicit table 2 equals the default of the MT contig");
        Assert.That(table1.Status, Is.EqualTo(MutantProteinStatus.Ok), "table 1: missense");
        Assert.That(table1.HgvsProtein, Is.EqualTo("p.Val4Ile"), "S9: explicit code 1 changes the result; GTA = Val, ATA = Ile in table 1 (NCBI table 1)");
        Assert.That(table1.MutantProtein![3], Is.EqualTo('I'), "residue 4 is Ile under table 1");
        Assert.That(table1.MutantProtein, Is.Not.EqualTo(byDefault.MutantProtein), "the mutant proteins differ");
    }

    // S11 - determinism: repeated calls give equal results.
    [TestCase("D2-01")]
    [TestCase("D2-13")]
    [TestCase("D2-17")]
    public void ApplyVariant_RepeatedCalls_AreEqual(string id)
    {
        var a = Apply(Row(id));
        var b = Apply(Row(id));

        Assert.That(b, Is.EqualTo(a), $"{id}: S11 identical results for identical input");
    }

    // S11 - determinism: loading and assembling twice yields value-equal wild types and field-equal models.
    [Test]
    public void LoadAndBuild_Twice_GiveEqualModelFieldsAndWildType()
    {
        var m1 = LoadSingle(Gtf("TP53"));
        var m2 = LoadSingle(Gtf("TP53"));

        Assert.That(m2.Transcript.TranscriptId, Is.EqualTo(m1.Transcript.TranscriptId), "S11: transcript id");
        Assert.That(m2.CdsParts, Is.EqualTo(m1.CdsParts), "S11: CDS parts");
        Assert.That(m2.Transcript.Exons, Is.EqualTo(m1.Transcript.Exons), "S11: exons");
        Assert.That(m2.StartCodon, Is.EqualTo(m1.StartCodon), "S11: start codon");
        Assert.That(m2.StopCodon, Is.EqualTo(m1.StopCodon), "S11: stop codon");
        Assert.That(m2.Tags, Is.EquivalentTo(m1.Tags), "S11: tags");
        Assert.That(MutantProteinBuilder.BuildWildType(m2, Fetch), Is.EqualTo(MutantProteinBuilder.BuildWildType(m1, Fetch)), "S11: wild type is value-equal");
    }

    // C1 - covered by ApplyVariant_UtrIntronOrOutsideTranscript_NotCoding (5'UTR / 3'UTR / intron of BRAF, KRAS, TP53, HBA2).

    // C2 - multi-allelic input: ParseVcfVariant (neighbour) rejects a comma ALT, so the builder only ever receives single-allele variants.
    [Test]
    public void ParseVcfVariant_MultiAllelicAlt_Throws()
    {
        Assert.Throws<ArgumentException>(() => VariantAnnotator.ParseVcfVariant("12", 25245350, ".", "C", "T,A"),
            "C2: VariantAnnotator.ParseVcfVariant documents ArgumentException for a multi-allelic ALT (split the record first)");
    }

    // C3 - start loss with an in-frame downstream Met (BRAF has internal Met): still p.Met1?, no new start inferred (A2).
    [Test]
    public void ApplyVariant_StartLossWithDownstreamMet_StillMet1Unknown()
    {
        var wt = WildType("BRAF").Protein;
        var r = Apply(Row("D2-10"));

        Assert.That(wt.IndexOf('M', 1), Is.GreaterThan(0), "precondition: BRAF has an in-frame Met downstream of the start");
        Assert.That(r.Status, Is.EqualTo(MutantProteinStatus.StartLost), "C3 / A2");
        Assert.That(r.HgvsProtein, Is.EqualTo("p.Met1?"), "no p.Met1ext, no new initiation site inferred");
        Assert.That(r.MutantProtein, Is.Null, "C3: MutantProtein == null");
    }

    // C5 - fetch returning lower-case bases is upper-cased: same result as with upper-case bases (A10).
    [TestCase("D2-01")]
    [TestCase("D2-13")]
    [TestCase("D2-17")]
    [TestCase("X-30")]
    public void ApplyVariant_LowerCaseFetch_GivesSameResult(string id)
    {
        var row = Row(id);

        var r = MutantProteinBuilder.ApplyVariant(ToVariant(row), Model(row.Gene), FetchLowerCase);

        Assert.That(r, Is.EqualTo(Apply(row)), $"{id}: C5 input robustness");
        Assert.That(Mismatches(row, r), Is.Empty, $"{id}: equals the corpus row");
    }

    #endregion

    #region ApplyVariant(Variant, TranscriptModel, Func<string,int,int,string>, GeneticCode?)

    // Delegation (1-2 tests) - the fetch overload builds the wild type, then equals the canonical overload.
    [TestCase("D2-01")]
    [TestCase("D2-13")]
    public void ApplyVariant_FetchOverload_EqualsCanonicalOverload(string id)
    {
        var row = Row(id);

        var viaFetch = MutantProteinBuilder.ApplyVariant(ToVariant(row), Model(row.Gene), Fetch);

        Assert.That(viaFetch, Is.EqualTo(Apply(row)), $"{id}: delegate overload = BuildWildType + canonical overload");
        Assert.That(Mismatches(row, viaFetch), Is.Empty, $"{id}: equals the corpus row");
    }

    #endregion
}
