// MRNA-ASSEMBLE-001 - Junction neo-epitope screen of a string-of-beads construct (research-grade, alpha, not for clinical or diagnostic use)
// Evidence: docs/Evidence/MRNA-ASSEMBLE-001-Evidence.md
// TestSpec: tests/TestSpecs/MRNA-ASSEMBLE-001.md
// Oracle:   tools/review/oracles/B32/mrna_assemble_oracle.py (independent Python / Biopython 1.89; no C# output is an expected value)
//           -> TestData/MrnaAssemble/mrna_assemble_oracle.jsonl.gz
// Source: Schubert B, Kohlbacher O (2016) Genome Med 8:9 (windows spanning e_i + spacer + e_j; N-1 spacers; spacer length 0 legal). https://doi.org/10.1186/s13073-016-0263-6
// Rule R9 of the Evidence file: count = max(0, L+S+R-k+1) - max(0, L-k+1) - max(0, R-k+1); report only, flag = also inside a planned epitope.
// Coordinates: ScreenJunctions reports Start in PAYLOAD coordinates (0 = first residue of the first epitope); the oracle and Assemble(...).Junctions
// report protein coordinates (signal included), i.e. oracle start = ScreenJunctions Start + signal length.

using static Seqeron.Genomics.Tests.Unit.Annotation.MrnaConstructAssembler_OracleRows;

namespace Seqeron.Genomics.Tests.Unit.Annotation;

[TestFixture]
public class MrnaConstructAssembler_ScreenJunctions_Tests
{
    private static List<(int Junction, int Start, string Peptide, bool Flag)> OracleWindows(System.Text.Json.JsonElement row, int k, int shift) =>
        row.GetProperty("junctionKmers").GetProperty(k.ToString(System.Globalization.CultureInfo.InvariantCulture)).EnumerateArray()
            .Select(r => (r.GetProperty("junction").GetInt32(), r.GetProperty("start").GetInt32() - shift, r.GetProperty("peptide").GetString()!, r.GetProperty("inPlannedEpitope").GetBoolean()))
            .OrderBy(t => t.Item1).ThenBy(t => t.Item2).ToList();

    private static List<(int Junction, int Start, string Peptide, bool Flag)> Screened(string name, int k)
    {
        var row = Worked(name);
        return MrnaConstructAssembler.ScreenJunctions(Strs(row, "epitopes"), Strs(row, "linkers"), [k])
            .Select(j => (j.Junction, j.Start, j.Peptide, j.InPlannedEpitope))
            .OrderBy(t => t.Junction).ThenBy(t => t.Start).ToList();
    }

    #region ScreenJunctions - counts (M12)

    // M12 / D4 - the 24 formula cases: left A x L, linker G x S, right C x R.
    [Test]
    public void ScreenJunctions_FormulaCases_MatchTheOracleCounts()
    {
        var cases = OfKind("junction_count_formula").Single().GetProperty("cases").EnumerateArray().ToList();
        Assert.That(cases, Has.Count.EqualTo(24), "D4");
        foreach (var c in cases)
        {
            int l = c.GetProperty("left").GetInt32(), s = c.GetProperty("linker").GetInt32(), r = c.GetProperty("right").GetInt32(), k = c.GetProperty("k").GetInt32();
            int hand = Math.Max(0, l + s + r - k + 1) - Math.Max(0, l - k + 1) - Math.Max(0, r - k + 1);
            var got = MrnaConstructAssembler.ScreenJunctions([new string('A', l), new string('C', r)], [new string('G', s)], [k]);
            Assert.Multiple(() =>
            {
                Assert.That(got, Has.Count.EqualTo(c.GetProperty("count").GetInt32()), $"L={l} S={s} R={r} k={k}: oracle count");
                Assert.That(got, Has.Count.EqualTo(hand), $"L={l} S={s} R={r} k={k}: hand formula (R9)");
                Assert.That(got.All(j => j.K == k && j.Junction == 0), Is.True, "k and junction index recorded");
            });
        }
    }

    // M12 - hand-checkable anchors of D4: (9,3,9,9) = 11, (9,2,9,9) = 10, (9,0,9,9) = 8, (9,3,9,10) = 12.
    [TestCase(9, 3, 9, 9, 11)]
    [TestCase(9, 2, 9, 9, 10)]
    [TestCase(9, 0, 9, 9, 8)]
    [TestCase(9, 3, 9, 10, 12)]
    public void ScreenJunctions_HandAnchors(int l, int s, int r, int k, int count) =>
        Assert.That(MrnaConstructAssembler.ScreenJunctions([new string('A', l), new string('C', r)], [new string('G', s)], [k]), Has.Count.EqualTo(count),
            "Evidence D4 hand values");

    // M12 - W1 (21 windows at k = 9 = 11 + 10), W2 (36), W4 (16 = 8 + 8) and the k = 8 / 10 counts of the oracle; windows equal the oracle one by one.
    [TestCase(W1, 8, 19)]
    [TestCase(W1, 9, 21)]
    [TestCase(W1, 10, 23)]
    [TestCase(W2, 9, 36)]
    [TestCase(W2, 8, 34)]
    [TestCase(W2, 10, 38)]
    [TestCase(W4, 9, 16)]
    [TestCase(W4, 8, 14)]
    [TestCase(W4, 10, 18)]
    public void ScreenJunctions_WorkedExamples_WindowsEqualTheOracle(string name, int k, int count)
    {
        var row = Worked(name);
        int signal = Str(row, "signal").Length;
        var expected = OracleWindows(row, k, signal);
        var got = Screened(name, k);
        Assert.Multiple(() =>
        {
            Assert.That(expected, Has.Count.EqualTo(count), $"{name} k={k}: oracle count");
            Assert.That(got, Has.Count.EqualTo(count), $"{name} k={k}: count");
            Assert.That(got, Is.EqualTo(expected), $"{name} k={k}: (junction, start, peptide, flag) of every window equals the oracle");
        });
    }

    // M12 - W1 first window LLEEVLLLH: protein index 23 (= signal 22 + 1), payload index 1 (hand: window starts one residue into KLLEEVLLL).
    [Test]
    public void ScreenJunctions_W1_FirstWindowIsLleevllLh()
    {
        var got = Screened(W1, 9);
        var oracle = OracleWindows(Worked(W1), 9, 0);
        Assert.Multiple(() =>
        {
            Assert.That(got[0].Peptide, Is.EqualTo("LLEEVLLLH"), "hand: KLLEEVLLL|HDH -> first spanning 9-mer starts at residue 2");
            Assert.That(got[0].Start, Is.EqualTo(1), "payload coordinate");
            Assert.That(oracle[0].Start, Is.EqualTo(23), "oracle protein coordinate = 22 + 1 (M12)");
            Assert.That(oracle[0].Peptide, Is.EqualTo("LLEEVLLLH"), "oracle peptide");
        });
    }

    // M12 / R9 - the Assemble result carries the same windows in protein coordinates (default JunctionK = [9], A7).
    [Test]
    [Category("Assumption")]
    public void Assemble_Junctions_AreTheScreenInProteinCoordinates()
    {
        var row = Worked(W1);
        var c = AssembleSupplied(W1);
        var got = c.Junctions.Select(j => (j.Junction, j.Start, j.Peptide, j.InPlannedEpitope)).OrderBy(t => t.Junction).ThenBy(t => t.Start).ToList();
        Assert.Multiple(() =>
        {
            Assert.That(got, Is.EqualTo(OracleWindows(row, 9, 0)), "A7: default k = 9; protein coordinates as in the oracle");
            Assert.That(c.Junctions.All(j => j.K == 9), Is.True, "k recorded");
        });
    }

    // M12 - several k at once: the union of the single-k results.
    [Test]
    public void ScreenJunctions_MultipleK_IsTheUnionOfSingleK()
    {
        var row = Worked(W1);
        var all = MrnaConstructAssembler.ScreenJunctions(Strs(row, "epitopes"), Strs(row, "linkers"), [8, 9, 10]);
        Assert.Multiple(() =>
        {
            Assert.That(all, Has.Count.EqualTo(19 + 21 + 23), "oracle counts at k = 8, 9, 10");
            foreach (int k in new[] { 8, 9, 10 })
                Assert.That(all.Count(j => j.K == k), Is.EqualTo(OracleWindows(row, k, 0).Count), $"k={k}");
        });
    }

    #endregion

    #region ScreenJunctions - flag and N = 1 (M13)

    // M13 - W4 without spacers: the window FGHIKLMNP spanning junction 0 equals a planned epitope (the third) and is flagged (D2 W4, corner case 8); P index 26, payload index 4.
    [Test]
    public void ScreenJunctions_W4_WindowRecreatingAnEpitopeIsFlagged()
    {
        var row = Worked(W4);
        var win = OracleWindows(row, 9, 0).Single(t => t.Peptide == "FGHIKLMNP");
        var got = Screened(W4, 9);
        Assert.Multiple(() =>
        {
            Assert.That(win.Start, Is.EqualTo(26), "M13: protein index 26 (22 + 4)");
            Assert.That(win.Flag, Is.True, "oracle flag");
            Assert.That(got.Single(t => t.Peptide == "FGHIKLMNP").Start, Is.EqualTo(4), "hand: ACDE|FGHIK|LMNP -> payload index 4");
            Assert.That(got.Single(t => t.Peptide == "FGHIKLMNP").Flag, Is.True, "R9: also inside the planned epitope FGHIKLMNP");
            Assert.That(got.Count(t => t.Flag), Is.EqualTo(OracleWindows(row, 9, 0).Count(t => t.Flag)).And.EqualTo(1), "only that window is flagged");
        });
    }

    // M13 - k = 8: FGHIKLMN and GHIKLMNP are both substrings of the planned third epitope.
    [Test]
    public void ScreenJunctions_W4_K8_TwoWindowsAreFlagged()
    {
        var got = Screened(W4, 8);
        var flagged = got.Where(t => t.Flag).Select(t => t.Peptide).OrderBy(p => p, StringComparer.Ordinal).ToList();
        Assert.That(flagged, Is.EqualTo(new[] { "FGHIKLMN", "GHIKLMNP" }), "M13: both 8-mers lie inside FGHIKLMNP");
    }

    // M13 - the flag never changes the construct: W4 assembles to the oracle CDS and stays valid.
    [Test]
    public void Assemble_W4_FlaggedJunctionDoesNotChangeTheConstruct()
    {
        var c = AssembleSupplied(W4);
        Assert.Multiple(() =>
        {
            Assert.That(c.Junctions.Any(j => j.InPlannedEpitope), Is.True, "a window is flagged");
            Assert.That(c.Cds, Is.EqualTo(Str(Worked(W4), "cds")), "R9: report only, the CDS is untouched");
            Assert.That(c.IsValid, Is.True, "INV-10: no Error");
            Assert.That(c.PlannedProtein, Is.EqualTo(Str(Worked(W4), "plannedProtein")), "protein untouched");
        });
    }

    // M13 / INV-10 - N = 1: no junction.
    [Test]
    public void ScreenJunctions_SingleEpitope_ReturnsNothing() =>
        Assert.That(MrnaConstructAssembler.ScreenJunctions(["NLVPMVATV"], [], [9]), Is.Empty, "N = 1 gives none");

    // the screen delegates window generation to MrnaLinkerLibrary.GetJunctionKmers (Smoke): same peptides in the same order.
    [Test]
    public void ScreenJunctions_Peptides_EqualTheLinkerLibraryWindows()
    {
        var got = MrnaConstructAssembler.ScreenJunctions(["KLLEEVLLL", "ALADGVQKV"], ["HDH"], [9]);
        var lib = MrnaLinkerLibrary.GetJunctionKmers("KLLEEVLLL", "HDH", "ALADGVQKV", 9);
        Assert.That(got.Select(j => (j.Start, j.Peptide)), Is.EqualTo(lib.Select(w => (w.Start, w.Peptide))), "delegation: library windows, unmodified");
    }

    #endregion

    #region ScreenJunctions - argument contracts

    [Test]
    public void ScreenJunctions_ArgumentContracts()
    {
        Assert.Multiple(() =>
        {
            Assert.That(() => MrnaConstructAssembler.ScreenJunctions(null!, [], [9]), NUnit.Framework.Throws.InstanceOf<ArgumentNullException>(), "null epitopes");
            Assert.That(() => MrnaConstructAssembler.ScreenJunctions(["AAA"], null!, [9]), NUnit.Framework.Throws.InstanceOf<ArgumentNullException>(), "null linkers");
            Assert.That(() => MrnaConstructAssembler.ScreenJunctions(["AAA"], [], null!), NUnit.Framework.Throws.InstanceOf<ArgumentNullException>(), "null ks");
            Assert.That(() => MrnaConstructAssembler.ScreenJunctions(["AAAA", "CCCC"], [], [9]), NUnit.Framework.Throws.InstanceOf<ArgumentException>(), "N = 2 needs one linker");
            Assert.That(() => MrnaConstructAssembler.ScreenJunctions(["AAAA", "CCCX"], ["G"], [9]), NUnit.Framework.Throws.InstanceOf<ArgumentException>(), "residue X");
            Assert.That(() => MrnaConstructAssembler.ScreenJunctions(["AAAA", "CCCC"], ["G"], [0]), NUnit.Framework.Throws.InstanceOf<ArgumentOutOfRangeException>(), "k = 0");
            Assert.That(() => MrnaConstructAssembler.ScreenJunctions([], [], [9]), NUnit.Framework.Throws.InstanceOf<ArgumentException>(), "empty list");
        });
    }

    #endregion
}
