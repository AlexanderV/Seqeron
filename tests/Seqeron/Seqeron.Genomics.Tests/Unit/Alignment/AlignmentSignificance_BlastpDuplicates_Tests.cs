using Seqeron.Genomics.Alignment;

namespace Seqeron.Genomics.Tests.Unit.Alignment;

/// <summary>
/// B09 WP114j (F513 ff., WP114i leftover L1): an identifier shared by two sequences of one <c>blastp -parse_deflines</c> run (a query and a subject, two subjects, two queries) proven against NCBI BLAST+ 2.12.0
/// (<c>scripts/alignment/generate_blastp_duplicate_oracle.py</c>: 12 groups x 320 cases, every case run twice and byte-compared). The object manager of the toolkit resolves a sequence by its identifier, so the later sequence
/// is read from the first one: its residues in the search, its title, length and residues in the report; an unequal length ends in a <c>CSeqVector_CI</c> error. The oracle is the output of the program on our own inputs.
/// </summary>
[TestFixture]
[Category("Alignment")]
[Category("ALIGN-MULTI-001")]
public class AlignmentSignificance_BlastpDuplicates_Tests
{
    private const int Stride = 5;

    private const string Resource = "Seqeron.Genomics.Tests.TestData.Alignment.blastp_duplicate_oracle";

    private static readonly Lazy<BlastpOracleHarness> Data = new(() => BlastpOracleHarness.Load(Resource));

    private static readonly string[] Groups =
    [
        "dup_qs", "dup_ss", "dup_qq_subject", "dup_qq_db", "dup_db_ordid", "dup_text_forms", "dup_other_forms", "dup_chains", "dup_lengths", "dup_options", "dup_near", "dup_errors",
    ];

    [Test]
    public void Corpus_Has12Groups_320CasesEach_NoCaseIsNondeterministic()
    {
        var corpus = Data.Value;
        Assert.That(corpus.Cases, Has.Count.EqualTo(Groups.Length * 320));
        var groups = corpus.Cases.GroupBy(c => c.Group).ToDictionary(g => g.Key, g => g.Count());
        Assert.That(groups.Keys, Is.EquivalentTo(Groups));
        Assert.That(groups.Values, Is.All.EqualTo(320));
        Assert.That(corpus.Cases.Count(c => c.Determinism == "0"), Is.Zero, "every case was run twice and the two reports are byte-equal");
        Assert.That(corpus.Cases.Count(c => c.Status == "ok"), Is.GreaterThan(3000));
        Assert.That(corpus.Cases.Count(c => c.SubjectMode), Is.GreaterThan(2000), "-subject FASTA runs");
        Assert.That(corpus.Cases.Count(c => !c.SubjectMode), Is.GreaterThan(500), "makeblastdb database runs");
    }

    [TestCaseSource(nameof(Groups))]
    public void Group_StridedCases_AreEqualToBlastp(string group)
    {
        var (failures, counts) = Data.Value.CompareAll(Data.Value.Sample(group, Stride));
        Assert.That(failures, Is.Empty, $"{group}: every {Stride}th case of the group and every refused case, all HSP rows, the identifiers, titles, accessions and lengths of the program");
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

    private const string First = "MKVLAAGIVGLLLAQPSTAEEKLLNNHHRRQQWWEEYYTTPPNNKKDDSS";
    private const string Second = "MKVLAAGIVGWWWAQPSTAEEKLLNNHHRRQQWWEEYYTTPPNNKKDDSS";

    private static readonly BlastpArguments Arguments = new() { ParseDeflines = true, CompBasedStats = 0 };

    [Test]
    public void SameIdentifier_QueryAndSubject_TheSubjectIsPrintedFromTheQuery()
    {
        var run = BlastpRun.Run([("same first query", First)], [("same second", Second)], true, Arguments);
        Assert.That(run, Has.Count.EqualTo(1));
        var row = run[0].Rows.Single();
        Assert.That((row.HitId, row.HitDef, row.HitLength), Is.EqualTo(("same", "first query", First.Length)));
        // the identity count is made on the residues the report shows (the query against itself), the score is that of the subject's own residues
        Assert.That(row.Hsp.Identities, Is.EqualTo(row.Hsp.Columns));
    }

    [Test]
    public void SameIdentifier_TwoQueries_TheSecondIterationIsTheFirst()
    {
        var run = BlastpRun.Run([("same first", First), ("same second", First[..30])], [("subj subject", First)], true, Arguments);
        Assert.That(run.Select(i => (i.QueryId, i.QueryDef, i.QueryLength)), Is.All.EqualTo(("same", "first", First.Length)));
    }

    [Test]
    public void SameIdentifier_TwoQueries_ALongerSecondQueryIsAnErrorIteration()
    {
        var run = BlastpRun.Run([("same first", First[..30]), ("same second", First)], [("subj subject", First)], true, Arguments);
        Assert.That(run[1].Rows, Is.Empty);
        Assert.That(run[1].Message, Does.Contain("CSeqVector_CI: cannot locate segment at 30"));
    }

    [Test]
    public void SameIdentifier_TwoSubjects_ALongerSecondSubjectRefusesTheRun()
    {
        var e = Assert.Throws<ArgumentException>(() => BlastpRun.Run([("q query", First)], [("same a", First[..30]), ("same b", First)], true, Arguments));
        Assert.That(e!.Message, Does.Contain("cannot locate segment at 30"));
    }

    [Test]
    public void SameIdentifier_TwoSubjects_OfEqualsTheSecondIsNamedUnlessTheFirstIsTheFirstOfItsKind()
    {
        // measured: gb|ACCESSION| holders resolve to the second one when only other kinds of subject stand in front of the first
        string[] titles = ["t0", "t1"];
        string[] subjects = [First, Second];
        string Named(params (string Defline, string Sequence)[] before)
        {
            var list = before.Concat(subjects.Select((x, k) => ($"gb|AB123456.1| {titles[k]}", x))).ToList();
            var run = BlastpRun.Run([("lcl|query", First)], list, true, Arguments);
            return run[0].Rows.First(r => r.HitDef.StartsWith('t')).HitDef;
        }

        Assert.That(Named(), Is.EqualTo("t0"), "the first subject of the run");
        Assert.That(Named(("lcl|other", Second)), Is.EqualTo("t1"), "a subject of another kind in front");
        Assert.That(Named(("dbj|AJ234567.1|", Second)), Is.EqualTo("t0"), "a subject of the same kind in front");
        Assert.That(Named(("sp|P11111|", Second)), Is.EqualTo("t1"), "a swiss-prot subject is of another kind");
    }

    [Test]
    public void SameIdentifier_PatentTitle_IsWrittenFromTheSubjectsSpelling()
    {
        var run = BlastpRun.Run([("pat|US|RE12|0", First)], [("pat|us|RE12|0", Second)], true, Arguments);
        Assert.That(run[0].QueryId, Is.EqualTo("USRE12_0"));
        Assert.That(run[0].QueryDef, Is.EqualTo("Sequence 0 from Patent us RE12"));
        Assert.That(run[0].Rows.Single().HitDef, Is.EqualTo("Sequence 0 from Patent us RE12"));
    }

    [Test]
    public void SameIdentifier_QueryLoc_AnErrorOnlyWhenTheRangeEndsBehindTheFirstQuery()
    {
        var args = new BlastpArguments { ParseDeflines = true, CompBasedStats = 0, QueryLoc = "4-20" };
        var run = BlastpRun.Run([("same first", First[..30]), ("same second", First)], [("subj subject", First)], true, args);
        Assert.That(run[1].Message, Is.Null.Or.EqualTo("No hits found").Or.Not.Contain("cannot locate"), "the range 4-20 lies inside the first query");
        Assert.That(run[1].QueryLength, Is.EqualTo(17), "the length is that of the range");
        args = new BlastpArguments { ParseDeflines = true, CompBasedStats = 0, QueryLoc = "4-40" };
        run = BlastpRun.Run([("same first", First[..30]), ("same second", First)], [("subj subject", First)], true, args);
        Assert.That(run[1].Message, Does.Contain("cannot locate segment at 27"), "the range 4-40 cut to the first query: 4-30");
    }

    [Test]
    public void SameIdentifier_AlignmentBehindTheShownSequence_ComparesTheRowsAsStrings()
    {
        // the second holder of the accession is the one the report shows (a subject of another kind stands in front of the first holder); it is one residue shorter than the sequence the search ran on, so the alignment ends behind the
        // shown sequence: the subject row of the report is the shown residues padded with gaps, and the identities are the columns where the two rows are equal
        string[] holders = [First, First[..^1]];
        var subjects = new List<(string Defline, string Sequence)> { ("lcl|other", Second) };
        subjects.AddRange(holders.Select((x, k) => ($"gb|AB123456.1| t{k}", x)));
        var hits = BlastpRun.Run([("lcl|query", First)], subjects, true, Arguments)[0].Rows.Where(r => r.HitAccession == "AB123456").Select(r => r.Hsp).ToList();
        // both subjects are shown as the second holder (49 residues): the first one is searched as its 50 residues and its last column meets the padding, the second one fills the 49
        Assert.That(hits.Select(h => (h.SubjectEnd + 1, h.Identities)), Is.EqualTo(new[] { (First.Length, First.Length - 1), (First.Length - 1, First.Length - 1) }));
    }

    [Test]
    public void SameIdentifier_ErrorIteration_MessageTrimsTheTitle()
    {
        var run = BlastpRun.Run([("pir||S12345  spaced   out ", First[..30]), ("pir||S12345  spaced   out ", First)], [("subj subject", First)], false, Arguments);
        Assert.That(run[1].Message, Is.EqualTo("S12345 spaced   out:  S12345 spaced   out: CSeqVector_CI: cannot locate segment at 30  No hits found"));
    }

    [Test]
    public void SameIdentifier_LowerCaseMask_IsThatOfTheOwnLettersWhileTheResiduesAreTheFirstOnes()
    {
        var args = new BlastpArguments { ParseDeflines = true, CompBasedStats = 0, LowercaseMasking = true };
        string masked = First[..8].ToLowerInvariant() + First[8..];
        var plain = BlastpRun.Run([("same first", First), ("same second", masked)], [("subj subject", First)], true, args);
        Assert.That(plain[1].Rows[0].Hsp.QueryStart, Is.GreaterThan(plain[0].Rows[0].Hsp.QueryStart), "the second query is masked where its own letters are lower case");
    }
}
