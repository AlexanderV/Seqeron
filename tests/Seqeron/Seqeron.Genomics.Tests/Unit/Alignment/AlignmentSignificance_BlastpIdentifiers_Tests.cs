using Seqeron.Genomics.Alignment;

namespace Seqeron.Genomics.Tests.Unit.Alignment;

/// <summary>
/// B09 WP114i (F507 ff., WP114h leftover L1): the sequence identifiers and titles of <c>blastp -parse_deflines</c> (and of the identifiers that the program reads without it) proven against NCBI BLAST+ 2.12.0
/// (<c>scripts/alignment/generate_blastp_identifier_oracle.py</c>: 20 groups x 320 cases, every case run twice and byte-compared; one group per typed identifier <c>bbs bbm gim gibbsq nat pat pgp tpg tpe tpd</c>,
/// the classic types, chains, titles, ranges and the bare accessions of the accession table that the program was MEASURED to apply: <c>generate_blast_accession_table.py</c>). The oracle is the output of the program on our own
/// inputs; no table text of the toolkit is copied.
/// </summary>
[TestFixture]
[Category("Alignment")]
[Category("ALIGN-MULTI-001")]
public class AlignmentSignificance_BlastpIdentifiers_Tests
{
    private const int Stride = 6;

    private const string Resource = "Seqeron.Genomics.Tests.TestData.Alignment.blastp_identifier_oracle";

    private static readonly Lazy<BlastpOracleHarness> Data = new(() => BlastpOracleHarness.Load(Resource));

    private static readonly string[] Groups =
    [
        "identifier_bbs", "identifier_bbm", "identifier_gim", "identifier_gibbsq", "identifier_nat", "identifier_pat", "identifier_pgp", "identifier_tpg", "identifier_tpe", "identifier_tpd",
        "identifier_classic", "identifier_chains", "identifier_titles", "identifier_ranges", "identifier_acc_protein", "identifier_acc_nucleotide", "identifier_acc_refseq", "identifier_acc_special",
        "identifier_acc_forms", "identifier_refusals",
    ];

    [Test]
    public void Corpus_Has20Groups_320CasesEach_NoCaseIsNondeterministic()
    {
        var corpus = Data.Value;
        Assert.That(corpus.Cases, Has.Count.EqualTo(Groups.Length * 320));
        var groups = corpus.Cases.GroupBy(c => c.Group).ToDictionary(g => g.Key, g => g.Count());
        Assert.That(groups.Keys, Is.EquivalentTo(Groups));
        Assert.That(groups.Values, Is.All.EqualTo(320));
        Assert.That(corpus.Cases.Count(c => c.Determinism == "0"), Is.Zero, "every case was run twice and the two reports are byte-equal");
        Assert.That(corpus.Cases.Count(c => c.Status == "ok"), Is.GreaterThan(5000));
        Assert.That(corpus.Cases.Count(c => c.SubjectMode), Is.GreaterThan(3000), "-subject FASTA runs");
        Assert.That(corpus.Cases.Count(c => !c.SubjectMode), Is.GreaterThan(1000), "makeblastdb database runs");
    }

    [TestCaseSource(nameof(Groups))]
    public void Group_StridedCases_AreEqualToBlastp(string group)
    {
        var (failures, counts) = Data.Value.CompareAll(Data.Value.Sample(group, Stride));
        Assert.That(failures, Is.Empty, $"{group}: every {Stride}th case of the group and every refused case, all HSP rows and the identifiers, titles and accessions of the program");
        Assert.That(counts.GetValueOrDefault(BlastpOracleHarness.Kind.DeclinedIdentifier), Is.Zero);
    }

    [Test]
    [Explicit("All cases of the corpus: dotnet test --filter FullyQualifiedName~EveryCase_IsEqualToBlastp")]
    public void EveryCase_IsEqualToBlastp()
    {
        var (failures, counts) = Data.Value.CompareAll(Data.Value.Cases);
        Assert.That(failures, Is.Empty);
        Assert.That(counts.GetValueOrDefault(BlastpOracleHarness.Kind.DeclinedIdentifier), Is.Zero);
        TestContext.Out.WriteLine(string.Join(", ", counts.Select(x => $"{x.Key} {x.Value}")));
    }

    [Test]
    public void RefusedCases_AreRefusedByTheEngine()
    {
        var refused = Data.Value.Cases.Where(c => c.Status == "refused").ToList();
        Assert.That(refused, Is.Not.Empty);
        Assert.That(Data.Value.CompareAll(refused).Failures, Is.Empty);
    }

    // ---------------------------------------------------------------- the pieces (every value below was measured from the program)

    [TestCase("bbs|12 x", "bbs|12", "12")]
    [TestCase("bbm|12 x", "bbm|12", "12")]
    [TestCase("gibbsq|12 x", "gibbsq|12", "gibbsq|12")]
    [TestCase("gi|007 x", "gi|7", "gi|7")]
    public void NumericIdentifiers_AreNormalised(string defline, string fastaId, string label)
    {
        var p = BlastDefline.Parse(defline);
        Assert.That((p.FastaId, p.Label), Is.EqualTo((fastaId, label)));
    }

    [Test]
    public void PatentIdentifiers_PrintCountryNumberAndSequence()
    {
        var p = BlastDefline.Parse("pat|US|123|4 x");
        Assert.That((p.FastaId, p.Label, p.Title), Is.EqualTo(("pat|US|123|4", "US123_4", "x")));
        Assert.That(BlastDefline.Parse("pgp|EP|55|2 y").FastaId, Is.EqualTo("pat|EP|55|2"));
        Assert.That(BlastDefline.Parse("pat|US|123|4").Title, Is.EqualTo("Sequence 4 from Patent US 123"));
    }

    [Test]
    public void ThirdPartyIdentifiers_GetTheTpaMarkerInTheTitle()
    {
        Assert.That(BlastDefline.Parse("tpg|BK000001.1|NAME some protein").Title, Is.EqualTo("TPA: some protein"));
        Assert.That(BlastDefline.Parse("tpe|BN000001.1|NAME").Title, Is.EqualTo("TPA: unnamed protein product"));
    }

    [Test]
    public void GimIdentifier_IsNoSequenceTheProgramCanResolve()
    {
        // a query whose best identifier is gim: answered without hits (title "No definition line") unless it is the first query of the run, which the program refuses
        var p = BlastDefline.Parse("gim|12 x");
        Assert.That((p.Label, p.Title, p.Unresolved), Is.EqualTo(("gim|12", "No definition line", true)));
        Assert.Throws<ArgumentException>(() => BlastDefline.Parse("gim|5 x", 1, true));
        Assert.That(BlastDefline.Parse("gi|7|gim|5 x").FastaId, Is.EqualTo("gi|7"));
        const string residues = "MKTAYIAKQRQISFVKSHFSRQLEERLGLIEVQAPILSRVGDGTQDNLSGAEKAVQVKVKALPDAQFEVVHSLAKWK";
        var subjects = new[] { ("s1", residues) };
        Assert.Throws<ArgumentException>(() => BlastpRun.RunDefined([("gim|5 x", residues)], subjects, true, new BlastpArguments { ParseDeflines = true }));
        var second = BlastpRun.RunDefined([("q1", residues), ("gim|5 x", residues)], subjects, true, new BlastpArguments { ParseDeflines = true });
        Assert.That(second[1].Rows, Is.Empty);
    }

    [Test]
    public void SameIdentifierTwiceInOneQueryDefline_DropsThatQuery()
    {
        // the program skips a query whose own identifiers repeat (all queries dropped: "Empty CBlastQueryVector")
        Assert.That(BlastDefline.Parse("gb|nnn|GB|nnn").Duplicate, Is.True);
        const string residues = "MKTAYIAKQRQISFVKSHFSRQLEERLGLIEVQAPILSRVGDGTQDNLSGAEKAVQVKVKALPDAQFEVVHSLAKWK";
        Assert.Throws<ArgumentException>(() => BlastpRun.RunDefined([("gb|nnn|GB|nnn", residues)], [("s1", residues)], true, new BlastpArguments { ParseDeflines = true }));
    }

    [Test]
    public void BareAccessions_AreReadWithTheMeasuredTable()
    {
        Assert.That(BlastDefline.Parse("NP_043960.1 x").FastaId, Is.EqualTo("ref|NP_043960.1|"));
        Assert.That(BlastDefline.Parse("AAB12345.1 x").FastaId, Is.EqualTo("gb|AAB12345.1|"));
        Assert.That(BlastDefline.Parse("plainword x").FastaId, Is.EqualTo("plainword"));
        Assert.That(BlastDefline.Parse("P12345 x").FastaId, Is.EqualTo("sp|P12345|"));
    }

    [TestCase("CAAEAA000000123", "tpe|CAAEAA000000123|")]
    [TestCase("CAADSF000000007", "tpe|CAADSF000000007|")]
    [TestCase("CAADSE000000007", "emb|CAADSE000000007|")]
    [TestCase("CAAGJW999999999", "tpe|CAAGJW999999999|")]
    [TestCase("CAAGJX000000007", "emb|CAAGJX000000007|")]
    public void BareAccessions_PrefixRangesOfTheTable_AreTypedByTheRange(string word, string fastaId) =>
        Assert.That(BlastDefline.Parse(word + " x").FastaId, Is.EqualTo(fastaId)); // measured from blastp (WP114j: the 92 WGS prefix ranges of the exhaustive scan)

    [TestCase("tpe|AJ000100| x", BlastMolecule.Unknown)]
    [TestCase("tpe|AJ003248| x", BlastMolecule.Unknown)]
    [TestCase("tpe|AJ003249| x", BlastMolecule.Nucleotide)]
    [TestCase("tpe|AJ013072| x", BlastMolecule.Nucleotide)]
    [TestCase("tpe|AJ013073| x", BlastMolecule.Unknown)]
    [TestCase("tpe|AJ223808| x", BlastMolecule.Nucleotide)]
    [TestCase("tpe|AJ252067| x", BlastMolecule.Nucleotide)]
    public void ThirdPartyEmblAccession_TakesItsMoleculeFlagFromTheNumberRunsOfTheTable(string defline, BlastMolecule molecule) =>
        Assert.That(BlastDefline.Parse(defline).Molecule, Is.EqualTo(molecule)); // measured from blastp: the flag of an EMBL accession read as tpe| changes inside one EMBL range (WP114j, --merge-tpe)

    [Test]
    public void GpipeIdentifier_TakesTheMoleculeFlagOfAnAccessionWithoutTypeOfItsOwn()
    {
        // measured: gpp|ZZ12345678| is a nucleotide record (the table row has a flag and no type), gpp|AB123456.1| is not (AB is a GenBank row: misidentified)
        Assert.That(BlastDefline.Parse("gpp|ZZ12345678| x").Molecule, Is.EqualTo(BlastMolecule.Nucleotide));
        Assert.That(BlastDefline.Parse("gpp|AB123456.1| x").Molecule, Is.EqualTo(BlastMolecule.Unknown));
    }

    [TestCase("pdb|9ZZ9|B|pdb|1abc|", "9ZZ9_B", "Chain B")]
    [TestCase("pdb|9ZZ9|B|pdb|1abc|C", "9ZZ9_B", "Chain C")]
    [TestCase("pdb|1abc|C|pdb|9ZZ9|B", "1abc_C", "Chain B")]
    [TestCase("pdb|1abc|C|pdb|9ZZ9|", "1abc_C", "Chain C")]
    public void TwoPdbIdentifiers_TheTitleTakesTheLastChainThatIsSet(string defline, string queryId, string title)
    {
        // measured (CDeflineGenerator keeps the chain of the last PDB identifier that has one): the label is that of the best-ranked identifier, the title of a defline without one comes from the chain
        const string residues = "MKVLAAGIVGLLLAQPSTAEEKLLNNHHRRQQWWEEYYTTPPNNKKDDSS";
        var run = BlastpRun.Run([(defline, residues)], [("lcl|s1 subject", residues)], true, new BlastpArguments { ParseDeflines = true, CompBasedStats = 0 });
        Assert.That(run[0].QueryId, Is.EqualTo(queryId));
        Assert.That(run[0].QueryDef, Is.EqualTo(title));
    }

    [TestCase("a &amp; b", "a & b")]
    [TestCase("x &lt;y&gt; &quot;z&quot;", "x <y> \"z&quot")]
    [TestCase("tail,;~ ", "tail")]
    [TestCase("a   b", "a b")]
    [TestCase("&eacute;&nbsp;&copy; z", "\u00e9\u00a0\u00a9 z")]
    [TestCase("&#65;&#x42; z", "AB z")]
    [TestCase("&bogus; z", "&bogus; z")]
    public void Titles_AreDecodedAndCleaned(string title, string expected) =>
        Assert.That(BlastDefline.Parse("id1 " + title).Title, Is.EqualTo(expected));

    [Test]
    public void EntityAtTheEndOfTheTitle_IsNotDecoded_BecauseTheTrailingStripComesFirst()
    {
        // measured: the program strips ",;~ " before it decodes the entities, so the semicolon of a trailing entity is stripped first
        Assert.That(BlastDefline.Parse("id1 x &amp;").Title, Is.EqualTo("x &amp"));
    }

    [Test]
    public void EntitiesOfMoreThanLatin1_AreRefusedWhenTheProgramWritesThem()
    {
        // the XML writer of the program fails at a character above 255: exit 0 with a truncated report, which the oracle records as refused
        const string residues = "MKTAYIAKQRQISFVKSHFSRQLEERLGLIEVQAPILSRVGDGTQDNLSGAEKAVQVKVKALPDAQFEVVHSLAKWK";
        Assert.That(BlastDefline.Parse("id1 a &#300; b").UnprintableTitle, Is.True);
        Assert.Throws<ArgumentException>(() => BlastpRun.RunDefined([("id1 a &#300; b", residues)], [("s1", residues)], true, new BlastpArguments { ParseDeflines = true }));
        Assert.That(BlastDefline.Parse("id1 a &Xi; b").Title, Is.EqualTo("a &Xi; b"));
    }

    [Test]
    public void TitleEndingWithNulEntity_IsCutThere()
    {
        Assert.That(BlastDefline.Parse("id1 x &#0; y").Title, Is.EqualTo("x "));
    }

    [Test]
    public void Ranges_MakeAGeneratedLocalIdentifier()
    {
        var p = BlastDefline.Parse("seq1:5-20 desc", 3, false);
        Assert.That(p.Label, Is.EqualTo("Query_3"));
        var s = BlastDefline.Parse("seq1:5-20 desc", 3, true);
        Assert.That(s.Accession, Is.EqualTo("Subject_3"));
    }

    [Test]
    public void LimitsOfTheProgram_AreRefused()
    {
        Assert.Throws<ArgumentException>(() => BlastDefline.Parse("lcl|" + new string('a', 60)));
        Assert.Throws<ArgumentException>(() => BlastDefline.Parse("gb|" + new string('A', 40) + "|"));
        Assert.Throws<ArgumentException>(() => BlastDefline.Parse("gi|99999999999999999999 x"));
    }

    [TestCase("|")]
    [TestCase("||")]
    [TestCase("|a")]
    [TestCase("[a")]
    public void LocalIdentifierStartingWithAnIllegalCharacter_IsRefused(string word) =>
        Assert.Throws<ArgumentException>(() => BlastDefline.Parse(word + " x"));

    [TestCase("a|")]
    [TestCase("bbs|")]
    [TestCase("x[")]
    public void OnlyTheFirstCharacterOfALocalIdentifierIsChecked(string word) =>
        Assert.DoesNotThrow(() => BlastDefline.Parse(word + " x"));

    [TestCase("NC_000001.1 x")]
    [TestCase("NM_000001.1 x")]
    [TestCase("NR_000001.1 x")]
    public void RefseqChromosomeMrnaAndNcrnaWithoutDescription_HaveNoDefinitionLine(string defline)
    {
        // measured over all two-letter prefixes and 1 .. 12 digits: only these accession kinds print "No definition line" for an empty default title
        Assert.That(BlastDefline.Parse(defline.Split(' ')[0]).Title, Is.EqualTo("No definition line"));
    }

    [Test]
    public void HtmlEntities_DecodeTheLatin1NamesAndMarkTheRest()
    {
        Assert.That(BlastHtmlEntities.Decode("&eacute;&nbsp;&copy;"), Is.EqualTo("\u00e9\u00a0\u00a9"));
        Assert.That(BlastHtmlEntities.Decode("&#65;&#x42;"), Is.EqualTo("AB"));
        Assert.That(BlastHtmlEntities.Decode("&bogus;"), Is.EqualTo("&bogus;"));
        Assert.That(BlastHtmlEntities.Decode("&#0;"), Is.EqualTo("\0"));
    }

    [Test]
    public void AccessionGuide_IdentifiesTheMeasuredFormats()
    {
        Assert.That(BlastAccessionGuide.Identify("NP_043960")?.Tag, Is.EqualTo("ref"));
        Assert.That(BlastAccessionGuide.Identify("U12345")?.Tag, Is.EqualTo("gb"));
        Assert.That(BlastAccessionGuide.Identify("zzzzzz"), Is.Null);
        Assert.That(BlastAccessionGuide.Identify("U12345")?.Molecule, Is.EqualTo(BlastMolecule.Nucleotide));
        Assert.That(BlastAccessionGuide.Identify("AAB12345")?.Molecule, Is.EqualTo(BlastMolecule.Protein));
    }

    [Test]
    public void NucleotideIdentifier_DropsTheLettersThatAreNoNucleotideCode()
    {
        // gb|U12345| is a nucleotide record: the program removes the letters that are no nucleotide code (E, F, I, L, O, P, Q, X, Z) and prints the length after the drop
        const string residues = "MKTAYIAKQRQISFVKSHFSRQLEERLGLIEVQAPILSRVGDGTQDNLSGAEKAVQVKVKALPDAQFEVVHSLAKWKRQTLGQHDFSAGEGLYTHMKALRPDEDRLSPLHSVYVDQWDWERVMGDGERQFSTLKSTVEAIWAGIKATEAAV";
        var subjects = new[] { ("s1", "MKTAYIAKQRQISFVKSHFSRQLEERLGLIEVQAPILSRVG") };
        var nucleotide = BlastpRun.RunDefined([("gb|U12345| x", residues)], subjects, true, new BlastpArguments { ParseDeflines = true }).Single();
        Assert.That(nucleotide.QueryLength, Is.EqualTo(residues.Count(c => "ABCDGHKMNRSTUVWYabcdghkmnrstuvwy".Contains(c, StringComparison.Ordinal))));
        var protein = BlastpRun.RunDefined([("sp|P12345| x", residues)], subjects, true, new BlastpArguments { ParseDeflines = true }).Single();
        Assert.That(protein.QueryLength, Is.EqualTo(residues.Length));
    }
}
