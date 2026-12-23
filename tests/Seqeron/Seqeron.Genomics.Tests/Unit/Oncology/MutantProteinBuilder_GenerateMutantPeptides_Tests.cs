// NEO-PROTEIN-001 — Mutant protein builder: GenerateMutantPeptides (mutant / wild-type peptide windows spanning the changed residues)
//                    (research-grade, alpha, not for clinical or diagnostic use)
// Evidence: docs/Evidence/NEO-PROTEIN-001-Evidence.md  (Dataset D3 = pVACtools window rule worked cases)
// TestSpec: tests/TestSpecs/NEO-PROTEIN-001.md
// Source: pVACtools fasta_generator.py get_wildtype_subsequence, pipeline.py (flank = k - 1; clamped windows are shifted, not shortened;
//         stop gain ends the mutant window) - https://github.com/griffithlab/pVACtools ; Hundal J et al. (2020) Cancer Immunol Res 8(3):409-420,
//         https://doi.org/10.1158/2326-6066.CIR-19-0401
//         Window length range inherited from OncologyAnalyzer.GenerateNeoantigenPeptides (A6): default 8..14, pVACseq default 8..11.
// Oracle: tools/review/oracles/B30/neo_protein_oracle.py - columns pvac_windows (pVACtools rule) and spanning_windows (every k-mer overlapping the changed
//         residue(s)), computed from the varcode mutant protein; 21 rows incl. D2-01 (BRAF V600E).

using static Seqeron.Genomics.Tests.Helpers.NeoProteinOracleData;

namespace Seqeron.Genomics.Tests.Unit.Oncology;

[TestFixture]
public class MutantProteinBuilder_GenerateMutantPeptides_Tests
{
    private static IEnumerable<string> RowsWithWindows() => Variants.Where(r => r.SpanningWindows.Count > 0).Select(r => r.Id);

    private static IEnumerable<string> SingleResidueRowsWithWindows() =>
        Variants.Where(r => r.SpanningWindows.Count > 0 && r.FirstChanged == r.LastChanged).Select(r => r.Id);

    private static IEnumerable<string> RowsWithoutWindows() => Curated.Where(r => r.ExpectedStatus != MutantProteinStatus.Ok).Select(r => r.Id);

    private static List<(int Length, int Start, string Mut, string Wt)> Normalize(IEnumerable<OncologyAnalyzer.NeoantigenPeptide> peptides) =>
        peptides.Select(p => (p.Length, p.StartPosition, p.MutantPeptide, p.WildTypePeptide)).OrderBy(t => t.Length).ThenBy(t => t.StartPosition).ToList();

    private static MutantProteinResult OkResult(string wt, string mutant, int position) =>
        new(Status: MutantProteinStatus.Ok, MutantProtein: mutant, WildTypeProtein: wt, ProteinPosition: position,
            HgvsProtein: string.Empty, HgvsProteinOneLetter: string.Empty, ExtensionLength: null, Message: string.Empty);

    #region GenerateMutantPeptides(MutantProteinResult, int, int)

    // M16 - the corpus rows with windows (21 incl. D2-01): GenerateMutantPeptides(result, 8, 11) equals the corpus spanning_windows for k = 8..11.
    [TestCaseSource(nameof(RowsWithWindows))]
    public void GenerateMutantPeptides_CorpusRow_EqualsSpanningWindows(string id)
    {
        var row = Row(id);
        var result = Apply(row);
        var expected = row.SpanningWindows
            .SelectMany(kv => kv.Value.Select(w => (Length: kv.Key, Start: w.Start1, Mut: w.Mut, Wt: w.Wt)))
            .OrderBy(t => t.Length).ThenBy(t => t.Start).ToList();

        var peptides = MutantProteinBuilder.GenerateMutantPeptides(result, 8, 11);

        Assert.That(Normalize(peptides), Is.EqualTo(expected), $"{id}: every k-mer overlapping the changed residue(s), k = 8..11 (S2 pt 4-6, oracle spanning_windows)");
    }

    // M16 - single-residue changes: the mutation offset is the 0-based offset of the changed residue within the window.
    [TestCaseSource(nameof(SingleResidueRowsWithWindows))]
    public void GenerateMutantPeptides_SingleResidueRow_MutationOffsetIsPositionInWindow(string id)
    {
        var row = Row(id);
        var peptides = MutantProteinBuilder.GenerateMutantPeptides(Apply(row), 8, 11);

        Assert.That(peptides, Is.Not.Empty, $"{id}: an Ok result produces windows");
        foreach (var p in peptides)
        {
            Assert.That(p.MutationOffset, Is.EqualTo(row.FirstChanged!.Value - (p.StartPosition - 1)), $"{id}: offset of residue {row.FirstChanged + 1} in the window starting at {p.StartPosition}");
            Assert.That(p.MutantPeptide[p.MutationOffset], Is.Not.EqualTo(p.WildTypePeptide[p.MutationOffset]), $"{id}: the mutated residue differs from the wild type");
        }
    }

    // M16 / INV-8 - windows equal protein substrings and differ only at the changed residues (all rows with windows).
    [TestCaseSource(nameof(RowsWithWindows))]
    public void GenerateMutantPeptides_CorpusRow_WindowsAreProteinSubstrings(string id)
    {
        var row = Row(id);
        var result = Apply(row);
        var peptides = MutantProteinBuilder.GenerateMutantPeptides(result, 8, 11);

        foreach (var p in peptides)
        {
            Assert.That(result.MutantProtein!.Substring(p.StartPosition - 1, p.Length), Is.EqualTo(p.MutantPeptide), $"{id} k={p.Length}: mutant window is a substring of the mutant protein");
            Assert.That(result.WildTypeProtein!.Substring(p.StartPosition - 1, p.Length), Is.EqualTo(p.WildTypePeptide), $"{id} k={p.Length}: wild-type window sits at the same coordinates");
            Assert.That(p.MutantPeptide, Is.Not.EqualTo(p.WildTypePeptide), $"{id} k={p.Length}: pVACseq keeps only k-mers that differ from the wild type");
            Assert.That(p.StartPosition, Is.GreaterThanOrEqualTo(1), $"{id}: window inside the protein");
            Assert.That(p.StartPosition + p.Length - 1, Is.LessThanOrEqualTo(result.MutantProtein!.Length), $"{id}: window inside the protein");
        }
    }

    // M16 / Evidence D3 - pVACtools window rule: the differing k-mers of the (2k-1)-residue pVAC window are contained in the produced windows.
    [TestCaseSource(nameof(RowsWithWindows))]
    public void GenerateMutantPeptides_CorpusRow_ContainsPvacWindowKmers(string id)
    {
        var row = Row(id);
        var peptides = MutantProteinBuilder.GenerateMutantPeptides(Apply(row), 8, 11);

        Assert.That(row.PvacWindows, Has.Count.EqualTo(4), $"{id}: corpus holds pVAC windows for k = 8..11");
        foreach (var w in row.PvacWindows)
        {
            for (int i = 0; i + w.K <= w.MutWindow.Length; i++)
            {
                string mut = w.MutWindow.Substring(i, w.K);
                string wt = w.WtWindow.Substring(i, w.K);
                if (mut == wt)
                    continue;
                Assert.That(peptides.Any(p => p.Length == w.K && p.StartPosition == w.WtWindowStart1 + i && p.MutantPeptide == mut && p.WildTypePeptide == wt), Is.True,
                    $"{id}: pVAC window k={w.K} k-mer at {w.WtWindowStart1 + i} ({mut}/{wt}) is among the windows (S2 pt 4-6)");
            }
        }
    }

    // M16 / Evidence D3 - BRAF V600E, k = 9: 9 windows starting at 592..600; first IGDFGLATE / IGDFGLATV at offset 8, last EKSRWSGSH / VKSRWSGSH at offset 0.
    [Test]
    public void GenerateMutantPeptides_BrafV600E_K9_HandChecked()
    {
        var peptides = MutantProteinBuilder.GenerateMutantPeptides(Apply(Row("D2-01")), 9, 9);

        Assert.That(peptides, Has.Count.EqualTo(9), "k = 9: every window of length 9 that contains residue 600 (9 windows)");
        Assert.That(peptides.Select(p => p.StartPosition), Is.EqualTo(Enumerable.Range(592, 9)), "starts 592..600 (Evidence D3: V600E, k = 9)");
        var first = peptides.Single(p => p.StartPosition == 592);
        Assert.That(first.MutantPeptide, Is.EqualTo("IGDFGLATE"), "Evidence D3: mutant window IGDFGLATE");
        Assert.That(first.WildTypePeptide, Is.EqualTo("IGDFGLATV"), "Evidence D3: wild-type window IGDFGLATV");
        Assert.That(first.MutationOffset, Is.EqualTo(8), "residue 600 is the 9th residue of the window starting at 592");
        var last = peptides.Single(p => p.StartPosition == 600);
        Assert.That(last.MutantPeptide, Is.EqualTo("EKSRWSGSH"), "residues 600-608 of the mutant (Evidence D3 window IGDFGLATEKSRWSGSH, positions 9-17)");
        Assert.That(last.WildTypePeptide, Is.EqualTo("VKSRWSGSH"), "residues 600-608 of the wild type (Evidence D3 window IGDFGLATVKSRWSGSH)");
        Assert.That(last.MutationOffset, Is.EqualTo(0), "residue 600 is the first residue of the window starting at 600");
        Assert.That(peptides.Select(p => p.Length).Distinct(), Is.EqualTo(new[] { 9 }), "all windows have length 9");
    }

    // M16 / Evidence D3 - the 17-residue pVAC window IGDFGLATEKSRWSGSH (offset 8) tiles into windows that are all produced.
    [Test]
    public void GenerateMutantPeptides_BrafV600E_PvacSeventeenMerTilesIntoProducedWindows()
    {
        var peptides = MutantProteinBuilder.GenerateMutantPeptides(Apply(Row("D2-01")), 9, 9);
        const string mutWindow = "IGDFGLATEKSRWSGSH";
        const string wtWindow = "IGDFGLATVKSRWSGSH";

        for (int i = 0; i + 9 <= mutWindow.Length; i++)
        {
            int start = 592 + i;
            Assert.That(peptides.Any(p => p.StartPosition == start && p.MutantPeptide == mutWindow.Substring(i, 9) && p.WildTypePeptide == wtWindow.Substring(i, 9)), Is.True,
                $"Evidence D3: tiling window {i + 1} of the 17-mer (start {start}) is produced");
        }
    }

    // M16 - default length range 8..14 (A6): 8 + 9 + ... + 14 = 77 windows for an interior single-residue change; each k has k windows.
    [Test]
    public void GenerateMutantPeptides_DefaultRange_InteriorSubstitutionGivesKWindowsPerLength()
    {
        var peptides = MutantProteinBuilder.GenerateMutantPeptides(Apply(Row("D2-01")));

        Assert.That(peptides, Has.Count.EqualTo(77), "A6: lengths 8..14; an interior residue is spanned by k windows of length k (8+9+10+11+12+13+14)");
        foreach (var group in peptides.GroupBy(p => p.Length))
            Assert.That(group.Count(), Is.EqualTo(group.Key), $"k = {group.Key}: exactly k windows span an interior residue");
        Assert.That(peptides.Min(p => p.Length), Is.EqualTo(8), "default minLength 8");
        Assert.That(peptides.Max(p => p.Length), Is.EqualTo(14), "default maxLength 14");
    }

    // M6 / M7 / M8 / M9 / M10 / M17 - nothing but an Ok result produces windows (nonsense, synonymous, stop-retained, start-lost, stop-lost, ...).
    [TestCaseSource(nameof(RowsWithoutWindows))]
    public void GenerateMutantPeptides_NonOkStatus_ReturnsEmpty(string id)
    {
        var result = Apply(Row(id));

        Assert.That(result.Status, Is.Not.EqualTo(MutantProteinStatus.Ok), $"{id}: precondition");
        Assert.That(MutantProteinBuilder.GenerateMutantPeptides(result), Is.Empty,
            $"{id}: status {result.Status} -> no windows (pVACseq drops start_lost, stop_retained, synonymous, stop_gained, stop_lost; S2 pt 2)");
    }

    // M17 - NotCoding and ReferenceMismatch results produce no windows.
    [Test]
    public void GenerateMutantPeptides_NotCodingAndReferenceMismatch_ReturnEmpty()
    {
        var notCoding = MutantProteinBuilder.ApplyVariant(ToVariant("12", 25240000, "A", "C"), Model("KRAS"), WildType("KRAS"));
        var mismatch = MutantProteinBuilder.ApplyVariant(ToVariant("16", 173598, "G", "C"), Model("HBA2"), WildType("HBA2"));

        Assert.That(notCoding.Status, Is.EqualTo(MutantProteinStatus.NotCoding), "precondition: KRAS intron");
        Assert.That(mismatch.Status, Is.EqualTo(MutantProteinStatus.ReferenceMismatch), "precondition: wrong REF");
        Assert.That(MutantProteinBuilder.GenerateMutantPeptides(notCoding), Is.Empty, "M17: NotCoding gives no windows");
        Assert.That(MutantProteinBuilder.GenerateMutantPeptides(mismatch), Is.Empty, "M17: ReferenceMismatch gives no windows");
    }

    // M16 - the changed residues of a delins (two consecutive residues): every window holds at least one changed residue and equals the corpus windows.
    [Test]
    public void GenerateMutantPeptides_KrasDelins_WindowsSpanBothChangedResidues()
    {
        var result = Apply(Row("D2-17"));

        var peptides = MutantProteinBuilder.GenerateMutantPeptides(result, 8, 8);

        Assert.That(peptides, Has.Count.EqualTo(9), "k = 8: starts 5..13 contain residue 12 or 13 (k + 1 windows for two consecutive changed residues)");
        Assert.That(peptides.Min(p => p.StartPosition), Is.EqualTo(5), "first window ends at residue 12");
        Assert.That(peptides.Max(p => p.StartPosition), Is.EqualTo(13), "last window starts at residue 13");
    }

    // S10 - variant at residue 3 (<= 7) of the short corpus proteins SYN1 (19 aa), SYN2 (21 aa), SYN3 (17 aa): windows keep length k and shift, never shorten.
    [TestCase("S-SYN1-missense")]
    [TestCase("S-SYN2-missense")]
    [TestCase("S-SYN3-missense")]
    public void GenerateMutantPeptides_NearNTerminus_WindowsKeepLengthAndStartAtOne(string id)
    {
        var row = Row(id);
        var peptides = MutantProteinBuilder.GenerateMutantPeptides(Apply(row), 8, 11);

        Assert.That(row.ProteinPosition, Is.EqualTo(3), $"{id}: precondition - residue 3");
        foreach (int k in new[] { 8, 9, 10, 11 })
        {
            var ofK = peptides.Where(p => p.Length == k).OrderBy(p => p.StartPosition).ToList();
            Assert.That(ofK.Select(p => p.StartPosition), Is.EqualTo(new[] { 1, 2, 3 }), $"{id} k={k}: windows must contain residue 3 and cannot start before residue 1 (S2 pt 5)");
            Assert.That(ofK.Select(p => p.MutationOffset), Is.EqualTo(new[] { 2, 1, 0 }), $"{id} k={k}: offset of residue 3 in windows starting at 1, 2, 3");
            Assert.That(ofK.All(p => p.MutantPeptide.Length == k && p.WildTypePeptide.Length == k), Is.True, $"{id} k={k}: clamped windows keep length k (shifted, not shortened)");
        }
    }

    // S10 - hand computation, last 7 residues: SYN1 (19 aa) residue 18 (Ser -> Ala): k = 8 starts 11, 12 (offsets 7, 6); k = 9 starts 10, 11 (offsets 8, 7).
    [Test]
    public void GenerateMutantPeptides_NearCTerminus_HandComputedWindows()
    {
        string wt = Transcripts["SYN1"].Protein;
        string mutant = string.Concat(wt.AsSpan(0, 17), "A", wt.AsSpan(18));
        Assert.That(wt.Substring(9, 10), Is.EqualTo("YSIFTGLFSC"), "precondition: residues 10-19 of SYN1");

        var peptides = MutantProteinBuilder.GenerateMutantPeptides(OkResult(wt, mutant, 18), 8, 9);

        Assert.That(Normalize(peptides), Is.EqualTo(new List<(int, int, string, string)>
        {
            (8, 11, "SIFTGLFA", "SIFTGLFS"),
            (8, 12, "IFTGLFAC", "IFTGLFSC"),
            (9, 10, "YSIFTGLFA", "YSIFTGLFS"),
            (9, 11, "SIFTGLFAC", "SIFTGLFSC"),
        }), "S10 / S2 pt 5: windows containing residue 18 that fit in the 19-residue protein");
        Assert.That(peptides.Where(p => p.Length == 8).OrderBy(p => p.StartPosition).Select(p => p.MutationOffset), Is.EqualTo(new[] { 7, 6 }), "offsets for k = 8");
        Assert.That(peptides.Where(p => p.Length == 9).OrderBy(p => p.StartPosition).Select(p => p.MutationOffset), Is.EqualTo(new[] { 8, 7 }), "offsets for k = 9");
    }

    // S10 - hand computation, last residue of KRAS (188): exactly one window per k, the one ending at residue 188, offset k - 1.
    [Test]
    public void GenerateMutantPeptides_LastResidue_OneWindowPerLengthEndingAtProteinEnd()
    {
        string wt = Transcripts["KRAS"].Protein;
        char replacement = wt[187] == 'W' ? 'Y' : 'W';
        string mutant = wt.Substring(0, 187) + replacement;

        var peptides = MutantProteinBuilder.GenerateMutantPeptides(OkResult(wt, mutant, 188), 8, 11);

        Assert.That(peptides, Has.Count.EqualTo(4), "one window of each length 8..11 can contain the last residue");
        foreach (var p in peptides)
        {
            Assert.That(p.StartPosition, Is.EqualTo(188 - p.Length + 1), $"k={p.Length}: the window ends at residue 188");
            Assert.That(p.MutationOffset, Is.EqualTo(p.Length - 1), $"k={p.Length}: the changed residue is the last of the window");
            Assert.That(p.MutantPeptide, Is.EqualTo(wt.Substring(188 - p.Length, p.Length - 1) + replacement), $"k={p.Length}: mutant window");
            Assert.That(p.WildTypePeptide, Is.EqualTo(wt.Substring(188 - p.Length, p.Length)), $"k={p.Length}: wild-type window");
        }
    }

    // S11 - determinism: repeated calls give the same windows.
    [Test]
    public void GenerateMutantPeptides_RepeatedCalls_AreEqual()
    {
        var result = Apply(Row("D2-01"));

        var first = Normalize(MutantProteinBuilder.GenerateMutantPeptides(result, 8, 11));
        var second = Normalize(MutantProteinBuilder.GenerateMutantPeptides(result, 8, 11));

        Assert.That(second, Is.EqualTo(first), "S11: deterministic");
    }

    // A6 - length range validation is inherited from GenerateNeoantigenPeptides: min < 1 and max < min are rejected.
    [Test]
    public void GenerateMutantPeptides_InvalidLengthRange_Throws()
    {
        var result = Apply(Row("D2-01"));

        Assert.Catch<ArgumentException>(() => MutantProteinBuilder.GenerateMutantPeptides(result, 0, 11), "minLength must be at least 1 (inherited, A6)");
        Assert.Catch<ArgumentException>(() => MutantProteinBuilder.GenerateMutantPeptides(result, 11, 8), "maxLength must be >= minLength (inherited, A6)");
    }

    #endregion
}
