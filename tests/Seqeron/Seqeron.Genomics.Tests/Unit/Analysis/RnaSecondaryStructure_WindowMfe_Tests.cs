// RNA-MFE-001 — all-window MFE read-out: RnaSecondaryStructure.CalculateWindowMfe
// Evidence: docs/Evidence/RNA-MFE-001-Evidence.md (section "All-window MFE read-out"); TestSpec: tests/TestSpecs/RNA-MFE-001.md (WM-001 ... WM-012).
// Oracles: (a) the canonical independent fold CalculateMfeStructure(window).FreeEnergy (the window folded as its own
// sequence) to 1e-9; (b) ViennaRNA 2.7.2 (Python RNA, md.dangles = 2, 37 C) loaded with the NNDB-precision Turner 2004
// parameter file of RnaSecondaryStructure_ViennaParity_Tests, on sequences without two equal neighbouring bases (the
// bulge-degeneracy term of NNDB is the one place where the NNDB-precision file and ViennaRNA differ).

using System.Diagnostics;
using static Seqeron.Genomics.Analysis.RnaSecondaryStructure;

namespace Seqeron.Genomics.Tests.Unit.Analysis;

[TestFixture]
public class RnaSecondaryStructure_WindowMfe_Tests
{
    private static string Random(Random rng, int n, int kind)
    {
        // kind 0 uniform, 1 GC-rich, 2 G/U-rich (frequent GGG and G.U closures: exercises the GU-closure window-start patch)
        string alphabet = kind switch { 0 => "ACGU", 1 => "GGGCCCAU", _ => "GGGGUUUAC" };
        var c = new char[n];
        for (int i = 0; i < n; i++) c[i] = alphabet[rng.Next(alphabet.Length)];
        return new string(c);
    }

    private static string Normalise(string s) => s.ToUpperInvariant().Replace('T', 'U');

    private static void AssertWindowsEqualIndependentFolds(string seq, int min, int max, int step, int stride = 1,
        int minLoop = 3, double temperature = 310.15)
    {
        string norm = Normalise(seq);
        var windows = CalculateWindowMfe(seq, min, max, step, minLoop, temperature).ToList();

        var expectedKeys = new List<(int, int)>();
        for (int st = 0; st < norm.Length; st += step)
            for (int len = min; len <= max && st + len <= norm.Length; len++)
                expectedKeys.Add((st, len));
        Assert.That(windows.Select(w => (w.Start, w.Length)), Is.EqualTo(expectedKeys), "window set / order");

        for (int k = 0; k < windows.Count; k += stride)
        {
            var w = windows[k];
            string window = norm.Substring(w.Start, w.Length);
            Assert.That(w.Sequence, Is.EqualTo(window));
            Assert.That(w.End, Is.EqualTo(w.Start + w.Length - 1));
            double independent = CalculateMfeStructure(window, minLoop, temperature).FreeEnergy;
            Assert.That(w.FreeEnergy, Is.EqualTo(independent).Within(1e-9),
                $"window ({w.Start},{w.Length}) of {norm}");
        }
    }

    // WM-001: 300 random sequences of 30-250 nt (RNA/DNA/lower case, uniform / GC-rich / G,U-rich) and several
    // (min, max, step): every window energy equals the independent fold; the traced structure re-evaluates to it.
    [Test]
    public void RandomSequences_EveryWindowEqualsIndependentFold()
    {
        var rng = new Random(20261209);
        (int Min, int Max, int Step)[] combos = [(10, 25, 1), (20, 40, 3), (30, 30, 1), (8, 60, 11), (3, 12, 2), (25, 45, 5)];
        for (int t = 0; t < 300; t++)
        {
            int n = rng.Next(30, 251);
            string seq = Random(rng, n, t % 3);
            if (t % 5 == 1) seq = seq.Replace('U', 'T');
            if (t % 7 == 2) seq = seq.ToLowerInvariant();
            var (min, max, step) = combos[t % combos.Length];
            // the large combos only on a thinner sample of windows to keep the fast tier fast
            AssertWindowsEqualIndependentFolds(seq, min, max, step, stride: max >= 40 ? 9 : 1);
        }
    }

    // WM-002: the lazily traced structure of a window is its MFE fold: energy equal, and the structure re-evaluates
    // (loop-by-loop Turner sum) to exactly that energy. Dot-bracket identical to the independent fold.
    [Test]
    public void Structure_IsTheWindowFold_AndReEvaluatesToItsEnergy()
    {
        var rng = new Random(77);
        for (int t = 0; t < 40; t++)
        {
            string seq = Random(rng, rng.Next(60, 140), t % 3);
            foreach (var w in CalculateWindowMfe(seq, 25, 45, 17))
            {
                var fold = w.Structure;
                string window = Normalise(seq).Substring(w.Start, w.Length);
                Assert.That(fold.Sequence, Is.EqualTo(window));
                Assert.That(fold.FreeEnergy, Is.EqualTo(w.FreeEnergy).Within(1e-9));
                Assert.That(CalculateFreeEnergy(window, fold.DotBracket), Is.EqualTo(w.FreeEnergy).Within(1e-9));
                Assert.That(fold.DotBracket, Is.EqualTo(CalculateMfeStructure(window).DotBracket));
            }
        }
    }

    // WM-003: GU-closure hairpin rule (GG before a G.U closing pair) reads two bases 5' of the pair; a window that
    // starts inside the GG run must not see them. Each window of a G-run / U-closed hairpin equals the independent fold.
    [TestCase("GGGGAAAAUUU")]
    [TestCase("CGGGGAAAAUGGGGAAAAUGGG")]
    [TestCase("GGGGGGAAAAUUUUUUGGGGGAAAUUUU")]
    [TestCase("AAGGGGAAAAUCCCUUGGGGAAAAUCC")]
    public void GuClosureHairpinRule_WindowStartInsideGgRun(string seq)
    {
        AssertWindowsEqualIndependentFolds(seq, 5, seq.Length, 1);
    }

    // WM-004: the rule is real — the same hairpin folds differently with and without the two 5' G.
    [Test]
    public void GuClosureHairpinRule_IsSensitiveToTheWindowStart()
    {
        double full = CalculateMfeStructure("GGGGAAAAU").FreeEnergy;
        double cut = CalculateMfeStructure("GGAAAAU").FreeEnergy;
        var all = CalculateWindowMfe("GGGGAAAAU", 7, 9).ToDictionary(w => (w.Start, w.Length), w => w.FreeEnergy);
        Assert.That(all[(0, 9)], Is.EqualTo(full).Within(1e-9));
        Assert.That(all[(2, 7)], Is.EqualTo(cut).Within(1e-9));
    }

    // WM-005: ViennaRNA 2.7.2 (NNDB-precision parameter file, d2, 37 C) energy of each window (sequence, start, length, kcal/mol).
    private static readonly (string Seq, int Start, int Length, double Vienna)[] ViennaCases =
    [
        ("GCUGCUGUCUACUAUACACGAUCUGAGUGCGCGCAGUAGUGUACAGCACUACUAUGAUCUAGUAGUCUAUAUCGUGAUAGCAUACGUCUCAGUGUGAGUGCUGCGAGAGAUAC", 13, 58, -15.00),
        ("ACUCAUCGACGAGUCAUGCGCGCUACUGUCAUCAUGCGUGUGCGAUACACACUGCGAUGUGAUAUCUAGAUACUAGCGCUGCAUGCGAUCUGUACACGAGAGUGCUGUGCUGCACUAUGUAGCGAGUGAGAGUACGCGCUCGAUGAGAUCUGCGAUA", 13, 42, -9.31),
        ("GUGUCGCGCUAGCUGCUCUGUGCAGAGACUCGAUCAUAGAGCAGAUGCGCAGAGUAUACUCGAGUCAGUGCUCGAGAUCAUACUCUGCUAUGAGCAUC", 0, 66, -23.42),
        ("CUGCUAUGCUAUAUACUCAUACGUAGAGCUGCGCUCGUCGUAUAGCUGAUGCUAUGAGAUAGAUCAUACAUAGCUGUGAGCAGUCGCGCGAU", 10, 63, -14.38),
        ("CACUGAGUCGCAUGCAGAGUGAUAUGAUACUCUGACGAUGUCUCACUCAUCACACGAGCAGACUCGUAGCUCUAUACACUGUCGUAGUCGUGUCACGUGUCUCGAGU", 11, 71, -17.09),
        ("CGCUACGCGUAGAUGCUAUCGCGAUAGUCAUAGCAGUGUCACUGUCGCGAGCUCUCACACUCACUGCUAGCUAUGUCGUGCAGUGACUGACUGUCAGAGCUCGUGACUCUCAUGACAUAGUGUCGACAGUCUAUCUCGUAGUGUGUGAUCAUAGUCUGCACUCGACGCGUGAUACUCUCUCGCACUCACUCA", 55, 116, -34.59),
        ("CGAUACUCACGACUGCAUCUACUGCAUGACACGCAUGCAUGUAGAGCGUAGUGCACUCUAUGCGUCAGCAUCGAGAGCAUCGAGCUGAGUCAGCAUGACUACGCAUCACUCGUAUACGUAUCUAUAGCGAUGCACU", 37, 83, -27.35),
        ("GUAUCGUGUGAGAUCUCGUAGUGUGCUACACGCUAGAGAGUAUGCUGAUGUACUCUGACACACUCACAUGACAUCUCUAGAUCAUGACGCACAUCUCGUAUACUAUAUAGUGACGUCGCAGAGAUAUGACGCAUGCGAGAUAGCUCUGUAUACUCAUCGUAGAUAUGUG", 37, 127, -29.32),
        ("UGUGAUACAGAUAGCUAGACGCUCGUGUCGCGCAGCACGACUAUACGAGCACAUCAGUCACGUGCGCUCGCUACUCACUGACUCGCAUCUAUCGCGUACGUGCAUACUAUCUAUCUGUCUAUGCUGUGCUGCAUGUGUCGUGCAUGCGAGAGUACAGUCAUACUCUCUCGUCAUCAGACACUAGCACGUCGUCUCGUCU", 70, 81, -24.46),
        ("CAGCUGUGCACGUGCGCAGCUGUGCACUCUAUCUCUCAUCAUGCUGAUACGACGUCGCAUCUACAUACUACGUCACAUACAGAGUCGCUGACAUAGAGUGCAGCAGCGUAGUGAUAUGUACAUCAUAUAUCUACGCACUGUAUAGACGUCUCUACAGCACAGAUCAUCAUAU", 114, 41, -1.74),
        ("CGAGCAUGACUGAGACUACGCUACGCAGUCACGUGCGCACGAUCUGUAUAUGACUACAUGACUGUGUAGAGUCUGUCGUCGAUCGUGCGCGCGCUAG", 4, 80, -26.01),
        ("GCGCGACUCUAUAGAUAGACGCGACAUCGCGAUACAGCUCUGACUAUGUGCGCGCGUGUCUAGCGCAGACAGUCGCUAGCUACUGCGUGCUGAGACACGACUAGACGCUGACUG", 74, 39, -8.07),
        ("AUGCAUACAGAGUCAGAUCGAUGUAGCACGUAUAUAUGCACGAGAGCUCAUGAUAGACUACUCGUACAUGAGCUCGACAUCAGCGAUCGUACAUCGCUGCUCGUGCACAGUGCGAUCUACAGCAUGAGCUCGUCAGCAGACAGCGCACUCAGAGAGUAUGCGACGCGAUGCGCGCUGU", 114, 57, -11.47),
        ("UCUAGAGUGCGCUACGUCACACACAGAGCUAGCAGAGCUGUGAUGA", 2, 44, -9.60),
        ("UAGUCACUACACAGAUCGAGUGUGCGUCGAGAGUGCUCUGUAUGCUAGACAGCAUGAGAUGA", 18, 30, -7.70),
        ("UACAUAUACACAGUGACUCGCAUGUGAGAUACUCGAGCGCUACACACGAGCUGACAGACAGCACAGUACGACACAGUACUCACGAGAUCGCGUGUGAUGUGAGCUCGCGAGUGAGUACAGUCUCACUGCGUAUGUGCACUCGACGACA", 42, 50, -9.45),
        ("CGCGCACUGACACACAUGAGUCGCUGUCGAGAUGAUAGUCUAUGCACUCUCUGUCAGCUACUACAUAGUGUGAGAGAGCUCAGCGAGAGACAGAC", 17, 67, -16.39),
        ("CUGACGUAUACUGCGCUGUCAUCUCACACGCACGUCAGUA", 4, 35, -6.00),
        ("UGCAGAGAUGCACAUGUGAGAUACUAUGAGUCUAUGACGUAUCUCAUAGUCUGAGUCAGAUCAUAUGAGACUCUACGUGAGUGCAUGCAUCUGAGUAUAUGCAUGUGUCAUACAGACGUGCUGCACAGCUACUCGCAGACUGAGUAUGCUCGAGCGCAGCUCGCGAGAUGCGAUGCUCUCG", 34, 119, -37.17),
        ("AUGUCACUCGUCGACAGAUGCAGACAGUACUGUGCGCGCUGCUAUACGAUAUAUAUGUGUACGCGAUGUGCGACUAUGUCUGCAUGCACAUCGAUCUCAUCGUAGUCAUCUACAGCGCAU", 24, 61, -15.15),
        ("AUCACAGACAUACAGUACUACACUAUGUCGUGAGCUGUGUCUCACGUAGAUAUACGCGUGAGUCAUAUAGACGCGCUGCGUCGUGUCUCACAGAUCACGAUGCGUACUCACUCAGUCGACUGUCAUAU", 9, 69, -17.27),
        ("ACUGAUAUGAUCGAGUAGAGACAUCAUGCGCUCUACUGAUCAUGCGUCUGUCUAUCGAUAGUGAGUAGCUGCAGACUGACGAUGACGUCAGACGUGACAUCGAGAGCGUCACACAUGCUCGACAUCUAUACGUACGAGCUACAUCUGUGCAUGCGUCUGUCACAUCGACACGUGAGCGACGAUG", 99, 42, -8.20),
        ("GUGAUAGCUGCGUGUACGCGACAGAGUACGUACUGCUCGCGUCUCGCUGUGCGCAGUACAGCAUGCAUAGUCGCUCGCUAUCUCUAUACAGCACGUAGCGAGUAUCAGACACAGUAUA", 0, 74, -26.78),
        ("UAUCUGUCAUCAUGAGUCGACUACGUCACAUGAGUGCGCUAGCUCGAGUGACUCGUGAGCAGAGUCUAGACUACUAGCACGACUCACAUAUGUCACUGCUAUAUAGCAUCUAGCGAGUACUGAGCUGACG", 0, 109, -32.01),
        ("CAGAUCUACUGCAGUGACAUAUAGAGCUGCAGUCGAGCUAUGAGUGCUAUGACUCAUGAUCAGCGUGUAUCAGUCUCGUCGAGCUGCGCGUCUCGACUACUGCUGAGAUGCACACUCGCAUGCGUGACGCUAGAGCGCUCAGCGUGUAGAGUAUGUGUGAUGCUGCAGCAUGUGAGCGAU", 74, 58, -21.57),
        ("UGUGUACUACUGACGCAUAUACGCACAUCAUAGAUGCACUCACGAUGAGACGAGCACACAUAGAUAUGCACAUCUGCGCAUAGUGCGCGUGAUAUAUCAUGUCACUGUACGCA", 9, 99, -22.40),
        ("CGUGAGAUCGUGUCUGCUGUGCUCUGACGCAGUAUCUCACUGUCUCAUCGACUAUAUGUGUCACAGUGCUGAUACUAGAGCAGCUAUAGUCAGAUAUACUAGAUACGA", 47, 56, -12.22),
        ("UGAUCGAUAUAUACAGAUCAUAGAGAUACAUGCGAUGCUACGUGACGCUCAGUACGCU", 21, 36, -5.21),
        ("GUACUCACUGAUCGCUGCGUAGCGUGCAUAGCUCAGCAGCAUGAUGACGCACGACAGUCAUGAUACAUAUAGACACAUGAGAUGCUACUACACGUCGAGCAUCUGACACUACAGCUACAUGU", 36, 38, -6.75),
        ("CAGUACGUGUGUAGUACUCGACAGCAUAGUCGAGCUACGACGACUACAUCGUCAUAGAGCUAGUGUACUGCGAGUCUCACAUCAGUACAUCACAGCUCGUCUAGUCUGCGCAGACGCGCUC", 0, 85, -27.91),
        ("CACAUAUAGACGACACACGUGCAUCUGAUGACUCGUCUAUAUCAGCUGUAUGACGCUCUGUAC", 16, 34, -6.26),
        ("UGACACUGUACGCGCGCGUAGAUGUCGCUCAGACGUGUACGUACUGAGAGACUGAUCGCUGUGUGACUGUGCUAGCAGUCGCACGUGCUGCGUCUAUAGAUACUACAGAGAGUGAGAUAUCACACAGUGUGCAUACAUGAUAUGUACAGUACACAUGUGAUCUACAUCGUCAGACAUGAUCUGUCAGAUAUCUGAUG", 70, 86, -20.96),
        ("UAUAUACAGUACAGCACACACUACAUAGAUGUACAGUGAUAGUGCUGUGCGUAUCUCGUCGUCACGAUGCGCGACGCAGAGCUGUGUCGAGUAGACUCGUAGAUGCACUAUGUAUACGUGUGUCAUGAGAUGCUCAGCGCAUCUCACGA", 15, 119, -42.36),
        ("AGUACUGUCUAUGAGUACUGUGUCUGAGCAGCUGAGUGAUACGACUGCGUCAGCUCUGCUGUGACUAUGAUGCAGCU", 13, 30, -3.75),
        ("CGCAGACGCGUGUGAGUAUAUCGAUGCGCUAUACGAGUACUAGACAGCGCAGUGAGAGAUGAGCUAUGUAGCAGCACUCUACAGAG", 2, 78, -16.62),
        ("GAGCGACGCUGCUCGUAUAGACAGUGCGUCUGCAGCAUCAGUACUAGUGUCUAGUAGACUGUAUCGCAUCGUGUACAG", 8, 56, -13.55),
        ("AGCGAUAUAGACGUCUAGUGUGUACGAGUGACAUGAUAGUACUGUCACUCUAGUAGCACUAUAGCGCGCAGAUCACUGUCUACUCGUACUAGCGAGUGCGUGUCUGAGAGCGUGCGACUGCGUCGAGA", 1, 124, -43.46),
        ("CAUACUCUGAGUCACUGAUCUCGACGUGCAUCUACUACUAGCGCACGAUGAGAGCUCGUCGCUCAUAGUAGAUCAUGUCUACUCUCAUCAGUCGAGAGCAGACUGCACGCAGCGUACUCACACGUCUGCGU", 43, 34, -5.88),
        ("GUCUGUCUACAGAUAGCAGUCACUAUGCUGCAGUAGUGACGCAGAGCUGAGCUGUAGCGAC", 10, 30, -9.46),
        ("AUGUGUACUGAUAGUGACGAGCUGUAUCGUAGCGACAGUAUCGCACGCACGACUAUGAGCGUCAUCAGUGAUAGAUGAGCAUAGUGUACAUAUAUCAUCACGUCAGUGCACUAUGCAGUAUGAUCGCUGUGACAGCUCACAUGCGAGAUAGUAGAGCAGUACGCUCAGCUAUCUCACACGUAUACGAUGUCACGUCGUC", 79, 86, -24.15),
        ("CAGCAGCAUGAUAGAUGCGCAGAUGCUACGACUACAUGUAGUCUAGUAUACGUACAUAUCUACUGCGACUACUCGAUGACUCGCACUGCGUACAUGCUCGCACGAUCGAUGCUCGUAUACAUAUCUCAGUCUGCGAGCUAUAGUCUACGUCUCACUCACAGUCACAU", 55, 83, -18.34),
        ("ACACGAGCGUAGCAUAGUCACGAUCUGCGUAUAUGCUAUCAUGUAUCAUACGCGUCGUACUAGUACGCA", 24, 45, -12.39),
        ("ACUAUACGCAUAUAGAUGCUCUCAGCUACAUAGAUGAUGUAGUACGUAUA", 1, 49, -10.50),
        ("AUCUGACGUGCACAUGUCUAUCGUGACGCACAUACUAGUAUGCGUCUAUGAGAGUACUCAUGAGCAGCUGAUAUGCGCGCGUCAUGCUGACACACGAGCUAUAGCGUCA", 15, 89, -29.63),
        ("GCAUAGAUCGCGUCUGACAGAGCGUCAGUCGUGUCACUCAGAGUCUCGUCAGCUACGACGAGAUCGCAGCUCAUAGCAGAUCUAGACAUAGUACACAUAGCACAUACGAUAGUAUAGUGUCGUGAGAUAUGACACGCGUGUAGAUGCUGCGCUGA", 100, 32, -6.56),
        ("ACUCGUACAGCUCUACACAGACGACAGACGCGCAGAUCACAGUGCGACGCAGCAUCGC", 3, 47, -6.80),
        ("UCAGACAUGCGAGAUCGCGCACGCGACACUGCUAGAGCUGCUAGCAUGAGCUCUCAUAUGCUCUAGUGCUAGUCAGCGUCAUAUC", 3, 79, -30.06),
        ("UCAGAUCACGUCGAGUGCAUAGACGACGCUGUGCAGACGCUACUCUGUCGUCGUGCAGACGUGAUAUGACGAUGUGAGACUCGAUCAGUGAUCACACGAGU", 16, 56, -19.37),
        ("UCACAUCACGCGUACUGCAUCUGAGUAUACUAGAGUCGCUGCAUAUGUCACGUCUACACUACGCAUCGCGCUAUACUAGAGAGAUAGCUCUACAUGUAGCGAUGAUCGAGUCG", 8, 54, -7.11),
        ("AGCAUGUGACGUAGUGCAGUGCAGAGUGAUCGUGACUCACGCGAUCUGCGCUGUGUGCUAUAGUAGACACAGAGUAGAUCUGAGUCGCAGCACGA", 8, 86, -34.75),
        ("UCUCACGUCGCAUGUAGAUACGUCAUAGUGAGUCACGCAUG", 1, 39, -6.69),
        ("AGACGUGACUCAGUCGUAUGUGUCUGACGACUACACGUGCUCGCGUAGUACAGCGUAUAUGACGCGAGUCUGACUAUGACAUAGCGUAGAUC", 23, 46, -13.95),
        ("ACUCGUAGUGUGAGACUGCAGACGCACGUCUGAUGACGCGACGAUGCUCUGCAUGUCUCGACGACUGAGAGACAGCAUCGCGCAGAUCUGCGCUCAUCAGCACUGCUAGCGUCUAUCUGCGAUGAUGUACUGAUCAUCUACACUCUGCAUCAGACUGACGAGAUGCAGUGUAGUGCUAUCAUGACUCAU", 4, 42, -12.31),
        ("AGCUCUGUCUACACAUAUGCAUAUAUCAGUCUCAUCUCUACGAGCAUGUGCACGCGUGAUGCGAUGUGCUAUGUGCACGAGCAGACAGUCUGUCGCUAUGUAGC", 32, 33, -4.74),
        ("GAGAUACGUGUCGCACGCGCACACUGACUAUGCAUAUCGCAUGCACUCUCUCGAUCAGAUAGCUAUAGCGAGAGCUGUCUCGCGACGAGUGACUCGUCACGCAGUACAUGAUGAGUAUACU", 8, 53, -6.29),
        ("UAUCACGCAUGAGCAGAGUCUCUGCUGAGCACUCACGAGAUCAGAUGUCGCGUCACACUAUAUGAGUGCGCAGCUAGACGACAGCGUAGAUGCUACGAUGUCAGCAUACACGCUGUAUGAGAGUGCUCAGAGUCGUC", 1, 130, -46.94),
        ("GCUGAGUACGUGUCGCGCGCACUGCGCGAUACGUGACGAGCUAUGUA", 8, 32, -17.27),
        ("AUGAGCAUAUAUGACGUCUAUGUACUCUAUAUAGCAUCGUAGUGUGACAUGUAUAUGAUAUCGCGAGCUCGCGCUGUACUCUCUACAUACGCGUCUAUAGUGUACAGUGCGCGAUCGAUAGACUACUCAGCAGACUCGACGCUACGUCGUGCAGUGAUGAGCGUCAGUAUAGAGACUCGUCACUAUAC", 9, 50, -7.57),
        ("UAGACUGCUGUCGUGAUCAGCGAUGAUGUGAGCGCGUAGCACACUACUCUAGUCUCUAUCGCUCUGCGCGCGACGUACAGACUAUGACAUAUGCUCAGCUACUAGAGUGCAUGUGCGUGAUAUCGCUGUAUACUCUGUACACAUCUGAGCGAGUAUACUAUGUACAU", 68, 88, -20.78),
        ("CGCUCUCUACACAUAUGCAUAUAUCGCACUACUCGAGUGAGCGCUAGAUCUCUCUGACUCGUGUCGAUGUGCAGUACAUCUACGACAUGCAGUCAGUC", 26, 47, -9.40),
        ("UGUGUCGACACACAUGCUGCGCAUCUCAUAGACGACACUCUACGCGAGUAGCUGUAUCAUACAGAGUAGAUACUACUCAUACUAUCAGUCUCACGUCAGAUAUCUGAUCGUGCUCAGAUCAUGAGAGCUGUGUCGUCUAGCAGUAUGAUGUGUGUCGCUGUGUGAUGUGUAGAGCGCUGUGACUAUCGCAU", 39, 80, -19.46),
        ("GCACAUGCAUGUGAGUAUCUGAGCACUCACGCGCAUAGUGAGUGCUCUGAGUCACAGUCUAGUCUACGUGCUGUGACUAGCGUCUACUCUCGACAUAGCUG", 3, 60, -25.23),
        ("ACUACAUGCGUCACGACAGCAGACAUACAUGCACUCUGUAUGCUGAGACGCUCAGCGCAGCGCAUGCAUCUAUAGCGUCGUAUGAGCAUACUGCGUAUGAGCUCUCAUGACGAUCGUGUAGUCGCUCAGUCGCGCUGUAUAGUAGAGCGACAGCGCUCAGAGAGCAGAUAUCU", 7, 130, -46.84),
        ("AGAUACUAUCACGACUAUACAUCGUGAUACAGUGCAUGUG", 4, 36, -8.24),
        ("GCGCUACACGUACUCUCAUCGUAUAUACGCUCUGACUCAUACAGUGUCAGUGCGUCACUGUACUGUAUCACUAGUAUGAGCGAGAGAUCUGCGACGUAGAGUAGCGAGCGCUGUACAUCUCUAUCGAUGAU", 19, 38, -12.85),
        ("AGCACUAGAUCUCGCAGACUGCGUCAUGACAGUAGUACUCGAUCACGCUAUAGCUAUACACUCUCUAUAGUCUCACACACGAGCGUGCGUGUCGCGUCUAGUGUGCUGCAUAUAGCGACAGUCGAGUGCAGAGUAGUCGAGUGCAGACGUAUACGAUA", 22, 105, -32.99),
        ("CAGACUACUGCUGCGCGAUACAGUGAUGCAGCAGCGUAUCACGUAUCUAGACUGUAGUGCUCUGCAUCUAUGCUAUGAGUAGUACAUACACAUGCAGAGUAGAUGUGCGUGUCGUGUAGCUCUGCUACGUCAGAUCGCUCGAGA", 62, 71, -20.24),
        ("UAUACGAUGCAUACAGAGCUAUGCACGCUGCUCUCGCUAUACUAUACAGAUCACGUCGCUCACAUGCAUCUGCAUGAUAUAUGUAGACAGUAGUAGUGUGAUGUAUCGCAGUGU", 53, 53, -15.38),
        ("CAUGAUGUCGUCGCUAGCUGUCGAGCUGUGUGUCUCUGCGUCGUGCUACUGUCACACAUCAUCGCGUGCAGUGCACUGAUCAGAUCUACGCAGUCAUGUAGUAUCU", 44, 60, -12.84),
        ("CGUCAUACGCACAGACGAGAUAGACACUAUCGCGUGAGUCUACUCGCGACGUGACAUGUAUGUAGCGUACGUCACGAUCUCGUACAUAGCUACUGUCGCUGUAUGCUAGUACGCAGCUGACUAGA", 19, 87, -24.37),
        ("GACGUGACAGUCGCUACUCUCUCACUAUGAGAUCGCGUGCUCUACGAUGUCAUACUCAGUCGCGCACAGUGAUAUACUACACACGAUCUACUGCUAGUAUCGACGACUCUGACGUAUAGCACUCAUCAUGUAGCUACACAUGUAGUAGCAUCGUGUAUGAGAUCAGACGCUCAUACAUCUCAGCAUCUACUCGUACAC", 59, 77, -12.89),
        ("AGUAGUAUGAGACUAUCGUCGCUGUGCUGUAGCGCACAGUACUACUCGUGCUGUGUGAGUGUAUCACGCGAUAUAGUACGAUCUACGAGAGACU", 51, 33, -7.93),
        ("GACUCUCAGUCGCAGAUGAGACAGCUGAGAUCUAUACAUGUACAUCAGUAUAGAGCUGUGACAUCGACGUGACUGAUCGAUCUGACAGUGCGCGUGCGAUAGCGACUAUGCAUCGCAGCAUGAGACGUGUAUCAGAUCGUCACGUCAGUCGUACACACGCUAUGUAUAUAUGUGCUCGUGC", 87, 30, -9.68),
        ("UGUCGUGUCGCGUCUCGUCUAGCUACAUCUACGAGUGUACUCUCACGCAGUGAGUGUCUACGAGAGAUGACACAGCAUGUCAGCUGUCGACAGAGAUCUACAGUCGAGCUGCUCAGCGUAGAUCUCGUGUGCUCAGAUGAGAGAGAUGUAGCUCUGACACGAUGAUACGUCUACGUAGUAUGUACGCAGACGACGCACA", 137, 45, -6.97),
        ("CAGAGCUGCGCUAUGAUCUGCACUACGCACUCAUGAUACGACAGUCUGCACACUGCACGC", 6, 54, -8.23),
        ("CGAUCGCGAUGAGUCUACUACAGCACGUGACGCGAGCACAUAUGUCGUCGACACUACGAUCGCUCGUGCUCUACACUCUCACACAUCUAUCAGCUGUGCAUACGACUCGACUGCACGCUCGAGUAGCAGUCUACGAGUAUAUAGCAGCGACGCUCAUAUAGAGAGUCUGU", 5, 40, -6.47),
        ("CGCAUGAGCGAUGCGCGUAGCUCACAUCUCGCUAUGUCUCGAUGUGAUCGACGUGAGUAUCAUGAGUCGCGUGUAGCGAUACUGCUCGCUCACUCAGCACGCUCGUACAGUACUAGAGACGUGUGACAUAGUCGACGCGAGACGAUGACACGCAG", 0, 83, -26.09),
        ("AGUACUAUGAUCGCGCAUAUCUGAGUAGAGACUGAUCUCUAUAGAUAGAUACACGUAGCACUCGUGUGAUCAUCUAUGAUCGCAGUCUAGCAGCGUGUGUAUAUCUACAUCUAUAGUCUAGACGCGACGUCGAGUCACAUACACAUAGACUACUCAGCGAGCGAUCGCAGAGAUCAGUCUACGCAGCGU", 20, 126, -38.60),
        ("CAUACUCUCGUAGCGAGUCUAUGACAUAUCACUCAGUCACAUACAUAGCGAGCGCAGUAGUCGCGACAUCAGCUAUC", 33, 40, -4.87),
        ("CGAGAUACGUAGACUCACAUCUCUGAGAGAUCAUACGCAUGCAGAGUCAUGAGCG", 1, 47, -6.49),
        ("CGAGUCACACGUAUCUGUCUACGUGAUCGUAGUGAUAUAGCUCGACGUGUCAGAGCUAUCUCGACUGCAGAGCGCACACAUCGCGACAGCUAUCAGAUAGAUCAUCGUAGAGUGACUGCAGAGUCUAUGAUCGUAGUGUGUCAGAGAUGCGCGUGU", 12, 117, -34.61),
        ("AUCGUACGUACUAUCUAGCGUGUACACGAUCAGAUGCACGAUCUGCUAUCAUGACUAGUCUAUCGUAGCAUGUCUGACGCGCGCAUACUGAGAUAGCAU", 28, 64, -16.33),
        ("AUGUCGUCUGAUCUAGCUAUCUCUAGUCGUGAUCAGCGCUCAGCACGUCAGCGACUCGCAUCUCGCA", 1, 66, -16.51),
        ("GACAGUCUCGCUGAGUGCGUCAGUGACAGUAUGAUGACUCAUAGUCUAUAGUAGUGCGCAGCGAGUCACUAGUGAGUGACAUCAGUCGUGCUCAGCUGAGCAUGAGAUACAGUCGUCGAGUCACGCACACGAUCGACUCUGUA", 47, 89, -27.98),
        ("AUAGCACGUCUCACGUCUAGUCUAGCAGCAGCGUGUCGAUGUACUCACUAGUAGAUCGACGCGAGCUACAUACUCAGACUGAGACUCGAGAUCGAUAUAGCAGUC", 2, 96, -36.77),
        ("ACUGCGAUCGCGAUAUAGUAGCUACUAUAGCGAGCAGCUGACAGACAUCGACAGCGCUCACUGAUGAUAUACGUGACAGUGCUCAUGUGAGCUGUCGCGCUACUGUGACAUAUCGCGCUACAUGACGCACGUGUCGUGCGC", 7, 110, -39.84),
        ("CAUAGAUCACUACUAGAUAGUCAUGCAUCGUCGUCUAUCGCGUAGACAGAUGUCGCUCUGUGCGUCAUCUAUGUAUGAGUGUAUCGCGCAGCUCAGAUAUAUACGACUCGAGCAUCACGUACAUCUCGAGUAUCUGCUGCACAUGCUCGUCAUAGA", 4, 41, -8.39),
        ("CUGUAGCAUGUCUGACACGUCAGUGCUCUGACAGAGCUGCACUAGACUCGACUCUGCUGUAGUGCUGAUGUCGCUGACUGCAGAGCGUCACAUCGCGUGAUAGAG", 6, 92, -31.18),
        ("GAGCAGUAUAUCGACGACUAGAGCGCGCAUCAGCACGUACGACUCAGCGUGC", 1, 47, -5.44),
        ("GACAUCUCGCGAGAUCGCUGACGUGAGAGCUAUCGUCAUGCAGAUAUGCUAUGCUGCAGUGCAUCUGCAGAGCGCUACAUAUAUCACGAGCGCAUCUAGUACAGAUACGUAUCAGAGUAUGACAGUGUCAGACUAGUCGUACAGCGAUAUAGACACGAUGUGUAGCAGACUGUA", 24, 128, -40.10),
        ("GUGUGAUGCACUCGUGAUGUGACAUGCACGUAUGUCAGACAUACAUCUGCUCUAUGUGUGUCACAGCAGACAGUAUCUGCGAGCAUAGAGUAGCGUAGACAGAGCUAGCUAGUGUGUCUCUCACAGAUAGACUG", 69, 49, -8.33),
        ("UGCGACUGUAUAUGACUCAUACAUAGCUGUACGUGCACGCUAGCUAGAGUAGCAUAGUCUGCUCUCGCUACGACAUCUGCAUGCGUCUGAGCGAGUACAUGCUGUAUGUAGCACAUACUGAUCACAUGAUGACAGUGAUAUGUACACUGUGACUCGUCGACAUCGAUCGUGACAGUGCUACUC", 42, 80, -22.43),
        ("AGUGUCUAUGCGCAUCGAGUCUCGUCUAGCAUGAGUGCUCAUACUACUCGUAUACAUCGACGAUCGCGAUCGCU", 3, 61, -12.43),
        ("GUGUAGCUGUGCUAGCAGACUAUGUCGUAGAGACUAGUAUCGUGACUAUACGUCGCUGCGACGAUAUAUAGCGAGUAGAGUGAUGAUACAUCACGCAUGUGCUAUCUCAUCGUAUACACGACGAG", 13, 105, -29.15),
        ("GUAGUGAUAGUGUCGUAUAGUACGUCGAUGCAUACGAGCUGCA", 6, 33, -6.30),
        ("AGACAGCGACAUGUACACGUGUGUAUCUGCUGCGUACAUACACAGCAGAGAUCGAUAGACACGAUAUACUCGAGAGAGACGAUGCAGCUCUAUAGUACAUAGCGCAGAGAGCUGCAGUGCUGUAUGACUCAGACGACG", 30, 90, -21.44),
        ("AUAGCGCUGCAUGAGAUGCGUGAUGUGAUGCAUCGCAUAUACUAGUAUCGCGUAUAGUCUCGAGUCUGUGUGUCUACUGUGUAGAUCA", 1, 74, -21.77),
        ("GAGUGUCGAUACUCUAUCUGAGAUAGAUAUAUGAUAGUCACGAUCGCGUGCACUCAGAUCGUAGCACAUCUAGCUGCAGCAGCGAUAUCGACUCACGCUAGAGCGUGAUAGCGUGUCUGCUGUAUCG", 19, 79, -16.97),
        ("UGCGUCGCUCACUGAGAGAGUAGCUCACGAGUCGAGCGUACGUACGAUAGCGAGAGUCGUCGCGUAUAUGUCAGAUAUCGUGUGCUACUGCGAGUGCUAUGUCGUGUGUGCUCAUAGAGUCUGCGUAGCUCUCUAUGUACUAGUAUGUCU", 35, 105, -32.11),
        ("UAGUCAUAUAUACGCGCGAUGAGAUAUACGUAGUACGAUCUAUAUACUGCUGACGUCACUCGCAUGACAUCACUAUCACAUGUAUAUCUAG", 0, 91, -16.35),
    ];

    [Test]
    public void ViennaRna_WindowEnergies_100Windows()
    {
        Assert.That(ViennaCases, Has.Length.EqualTo(100));
        foreach (var (seq, start, length, vienna) in ViennaCases)
        {
            var w = CalculateWindowMfe(seq, length, length).Single(x => x.Start == start);
            Assert.That(w.FreeEnergy, Is.EqualTo(vienna).Within(1e-6), $"window {start}+{length} of {seq}");
        }
    }

    // WM-006: sanity value of the NNDB hairpin: GGGAAAACCC = ((( .... ))) = -2.02 (ViennaRNA fold, same parameters).
    [Test]
    public void Sanity_GGGAAAACCC_Minus202()
    {
        var w = CalculateWindowMfe("GGGAAAACCC", 10, 10).Single();
        Assert.That(w.FreeEnergy, Is.EqualTo(-2.02).Within(1e-9));
        Assert.That(w.Structure.DotBracket, Is.EqualTo("(((....)))"));
    }

    // WM-007: temperature rescaling (20 C and 60 C) is applied to every window.
    [TestCase(293.15)]
    [TestCase(333.15)]
    public void Temperature_IsAppliedToEveryWindow(double kelvin)
    {
        var rng = new Random(5);
        for (int t = 0; t < 12; t++)
            AssertWindowsEqualIndependentFolds(Random(rng, rng.Next(40, 120), t % 3), 12, 30, 4, temperature: kelvin);
    }

    // WM-008: windows at both sequence ends, windows longer than the sequence skipped (not clamped), min = max = length,
    // step that does not divide the range.
    [Test]
    public void SequenceEnds_AndOverlongWindows()
    {
        string seq = "GGGCGCUUCGGCGCCCAAAGCCCGAUAGGGCUUUC";
        var ws = CalculateWindowMfe(seq, 10, 100).ToList();
        Assert.That(ws.Min(w => w.Length), Is.EqualTo(10));
        Assert.That(ws.Max(w => w.Length), Is.EqualTo(seq.Length));
        Assert.That(ws.Any(w => w.Start == 0 && w.End == seq.Length - 1), Is.True, "whole sequence is a window");
        Assert.That(ws.Any(w => w.Start == seq.Length - 10 && w.End == seq.Length - 1), Is.True, "last 10-mer");
        Assert.That(ws.All(w => w.End < seq.Length));
        AssertWindowsEqualIndependentFolds(seq, 10, 100, 1);
        AssertWindowsEqualIndependentFolds(seq, 7, 20, 6);
        Assert.That(CalculateWindowMfe(seq, seq.Length, seq.Length).Single().FreeEnergy,
            Is.EqualTo(CalculateMfeStructure(seq).FreeEnergy).Within(1e-9));
    }

    // WM-009: windows too short to hold a pair (< minLoop + 2) have energy 0; minLoopSize < 3 is clamped to 3.
    [Test]
    public void ShortWindows_AndMinLoopClamp()
    {
        var ws = CalculateWindowMfe("GGGAAAACCC", 1, 10).ToList();
        Assert.That(ws.Where(w => w.Length < 5).Select(w => w.FreeEnergy), Is.All.EqualTo(0.0));
        var a = CalculateWindowMfe("GGGAAAACCCGGGAAAACCC", 5, 15, 1, minLoopSize: 0).Select(w => w.FreeEnergy);
        var b = CalculateWindowMfe("GGGAAAACCCGGGAAAACCC", 5, 15, 1, minLoopSize: 3).Select(w => w.FreeEnergy);
        Assert.That(a, Is.EqualTo(b));
        AssertWindowsEqualIndependentFolds("GGGAAAACCCGGGAAAACCCAUGCUAGC", 4, 16, 1, minLoop: 5);
    }

    // WM-010: unknown bases (N) are treated as in CalculateMfeStructure; DNA/lower case equals RNA/upper case.
    [Test]
    public void UnknownBases_DnaAndCase()
    {
        string rna = "GGGANNACCCGGAAUUGCNNAAGCAUUCC";
        AssertWindowsEqualIndependentFolds(rna, 6, 18, 1);
        var a = CalculateWindowMfe(rna, 8, 14).Select(w => w.FreeEnergy).ToList();
        var b = CalculateWindowMfe(rna.Replace('U', 'T').ToLowerInvariant(), 8, 14).Select(w => w.FreeEnergy).ToList();
        Assert.That(b, Is.EqualTo(a));
    }

    // WM-011: contracts.
    [Test]
    public void Contracts()
    {
        Assert.That(CalculateWindowMfe(null!, 5, 10), Is.Empty);
        Assert.That(CalculateWindowMfe("", 5, 10), Is.Empty);
        Assert.That(CalculateWindowMfe("GGGAAACCC", 10, 20), Is.Empty, "sequence shorter than minWindow");
        Assert.That(CalculateWindowMfe("GGGAAACCCGGG", 8, 7), Is.Empty, "max < min");
        // arguments are validated when the method is called, not when the result is enumerated
        Assert.Throws<ArgumentOutOfRangeException>(() => CalculateWindowMfe("GGGAAACCC", 0, 5));
        Assert.Throws<ArgumentOutOfRangeException>(() => CalculateWindowMfe("GGGAAACCC", -1, 5));
        Assert.Throws<ArgumentOutOfRangeException>(() => CalculateWindowMfe("GGGAAACCC", 3, 5, step: 0));
        Assert.Throws<ArgumentOutOfRangeException>(() => CalculateWindowMfe("GGGAAACCC", 3, 5, temperature: 0));
        Assert.Throws<ArgumentOutOfRangeException>(() => CalculateWindowMfe("GGGAAACCC", 3, 5, temperature: -5));
        Assert.Throws<ArgumentOutOfRangeException>(() => CalculateWindowMfe("GGGAAACCC", 3, 5, temperature: double.NaN));
        Assert.Throws<ArgumentOutOfRangeException>(() => CalculateWindowMfe("GGGAAACCC", 3, 5, temperature: double.PositiveInfinity));
    }

    // WM-012: sequences longer than one table chunk (1024 nt) are folded in overlapping chunks; windows around the
    // chunk boundary equal the independent folds.
    [Test]
    public void LongSequence_ChunkBoundary()
    {
        var rng = new Random(31);
        string seq = Random(rng, 1500, 2);
        var ws = CalculateWindowMfe(seq, 8, 20, 1).ToList();
        Assert.That(ws, Has.Count.EqualTo(Enumerable.Range(0, 1500).Sum(st => Math.Max(0, Math.Min(20, 1500 - st) - 8 + 1))));
        foreach (var w in ws.Where(w => w.Start is >= 980 and <= 1040 || w.Start >= 1490 || w.Start < 3))
            Assert.That(w.FreeEnergy, Is.EqualTo(CalculateMfeStructure(w.Sequence).FreeEnergy).Within(1e-9), $"({w.Start},{w.Length})");
    }

    private static void AssertStructureIsIndependentFold(WindowMfe w, string where)
    {
        var expected = CalculateMfeStructure(w.Sequence);
        var actual = w.Structure;
        Assert.That(actual.Sequence, Is.EqualTo(expected.Sequence), where);
        Assert.That(actual.DotBracket, Is.EqualTo(expected.DotBracket), where);
        Assert.That(actual.BasePairs, Is.EqualTo(expected.BasePairs), where);
        Assert.That(actual.FreeEnergy, Is.EqualTo(expected.FreeEnergy), where);
    }

    // WM-014: the structure of EVERY window (read while the enumeration is on the window's start: traced from the shared
    // DP tables) equals CalculateMfeStructure(window) exactly — pairs, dot-bracket, energy (tie-breaking included) — on
    // 300 random sequences (uniform / GC-rich / G,U-rich: exterior d2 terms at both window ends, the special GU-closure
    // rule of the two window-start rows) and window ranges incl. windows shorter than a hairpin.
    [Test]
    public void StructureTracedFromSharedTables_EqualsIndependentFold_AllWindows()
    {
        var rng = new Random(20261221);
        (int Min, int Max, int Step)[] combos = [(4, 22, 3), (10, 30, 5), (18, 18, 1), (6, 14, 1), (25, 40, 9)];
        for (int t = 0; t < 300; t++)
        {
            string seq = Random(rng, rng.Next(24, 110), t % 3);
            var (min, max, step) = combos[t % combos.Length];
            foreach (var w in CalculateWindowMfe(seq, min, max, step))
                AssertStructureIsIndependentFold(w, $"({w.Start},{w.Length}) of {seq}");
        }
    }

    // WM-014b: the same on sequences longer than the chunk side (chunk boundaries) and with a longer window range.
    [Test]
    public void StructureTracedFromSharedTables_ChunkBoundaryAndLongWindows()
    {
        var rng = new Random(5);
        string seq = Random(rng, 1300, 2);
        foreach (var w in CalculateWindowMfe(seq, 30, 60, 1).Where(w => w.Start is >= 970 and <= 1000 or < 2 or >= 1295))
            AssertStructureIsIndependentFold(w, $"({w.Start},{w.Length})");
        foreach (var w in CalculateWindowMfe(Random(rng, 150, 0), 60, 100, 7))
            AssertStructureIsIndependentFold(w, $"({w.Start},{w.Length})");
    }

    // WM-015: laziness and staleness. A window kept past its start (ToList, or after the enumeration was disposed)
    // still gives the identical structure (independent refold); reading twice returns the cached instance; reading
    // some windows early and others late mixes both paths with the same result; abandoned enumeration is safe.
    [Test]
    public void Structure_ReadAfterEnumerationMovedOn_IsIdentical_AndCached()
    {
        var rng = new Random(9);
        string seq = Random(rng, 70, 2);
        var early = new List<(WindowMfe W, string Db)>();
        var all = new List<WindowMfe>();
        foreach (var w in CalculateWindowMfe(seq, 12, 28, 2))
        {
            all.Add(w);
            if (w.Length % 3 == 0) early.Add((w, w.Structure.DotBracket));
        }
        foreach (var (w, db) in early)
            Assert.That(w.Structure.DotBracket, Is.EqualTo(db));
        foreach (var w in all)
        {
            AssertStructureIsIndependentFold(w, $"({w.Start},{w.Length})");
            var a = w.Structure; var b = w.Structure; Assert.That(ReferenceEquals(a.BasePairs, b.BasePairs), "cached");
        }

        using (var e = CalculateWindowMfe(seq, 12, 28, 2).GetEnumerator())
        {
            Assert.That(e.MoveNext());
            var first = e.Current;
            Assert.That(e.MoveNext());
            AssertStructureIsIndependentFold(first, "abandoned"); // still on the same start
        }
    }

    // WM-016: reading a window's structure must not disturb the enumeration (energies / windows after it unchanged).
    [Test]
    public void Structure_ReadDuringEnumeration_DoesNotChangeLaterWindows()
    {
        var rng = new Random(13);
        string seq = Random(rng, 90, 2);
        var plain = CalculateWindowMfe(seq, 10, 35, 1).Select(w => (w.Start, w.Length, w.FreeEnergy)).ToList();
        var withReads = new List<(int, int, double)>();
        foreach (var w in CalculateWindowMfe(seq, 10, 35, 1))
        {
            _ = w.Structure;
            withReads.Add((w.Start, w.Length, w.FreeEnergy));
        }
        Assert.That(withReads, Is.EqualTo(plain));
    }

    // WM-013 (benchmark, run manually): all windows of a 600-nt sequence, L in [60,100], vs the sum of independent folds.
    [Test, Explicit("Benchmark — run manually; timings are recorded in docs/Evidence/RNA-MFE-001-Evidence.md")]
    public void Benchmark_AllWindows_n600_L60to100()
    {
        string seq = Random(new Random(1), 600, 0);
        var sw = Stopwatch.StartNew();
        int count = CalculateWindowMfe(seq, 60, 100).Count();
        double all = sw.Elapsed.TotalSeconds;

        sw.Restart();
        int sample = 0;
        string norm = Normalise(seq);
        for (int st = 0; st <= 500; st += 25)
            for (int len = 60; len <= 100; len += 10) { CalculateMfeStructure(norm.Substring(st, len)); sample++; }
        double perFold = sw.Elapsed.TotalSeconds / sample;
        TestContext.Out.WriteLine($"windows={count} allWindows={all:F2}s independentSample={perFold * 1000:F1} ms/fold -> {perFold * count:F1}s total; ratio={all / (perFold * count):F3}");
        Assert.That(all, Is.LessThan(perFold * count * 0.5));
    }

    // WM-017: a step at or beyond the sequence length yields only start 0; start + step must not overflow.
    [TestCase(int.MaxValue)]
    [TestCase(int.MaxValue - 1)]
    [TestCase(1000)]
    public void CalculateWindowMfe_HugeStep_YieldsOnlyFirstStart(int step)
    {
        const string seq = "GGGAAACCCGGGAAACCC";
        var windows = RnaSecondaryStructure.CalculateWindowMfe(seq, 5, 10, step).ToList();

        Assert.That(windows.Select(w => (w.Start, w.Length)),
            Is.EqualTo(Enumerable.Range(5, 6).Select(len => (0, len))));
    }
}
